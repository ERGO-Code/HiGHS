// Native Apple Metal backend for the HiPDLP GPU path (METAL_GPU=ON).
//
// Objective-C++ (ARC) implementation of pdlp/metal/metal_linalg.h. Sources
// and steps:
//   1. Double-float arithmetic (a value is an unevaluated float pair hi+lo):
//      two_sum is Knuth's error-free sum (D. E. Knuth, The Art of Computer
//      Programming, vol. 2, 1969, section 4.2.2), quick_two_sum Dekker's
//      fast sum for |a| >= |b| and two_prod the error-free product (T. J.
//      Dekker, "A floating-point technique for extending the available
//      precision", Numer. Math. 18, 1971), here through fma; df add/mul/div
//      follow the double-double scheme of J. R. Shewchuk, "Adaptive
//      precision floating-point arithmetic and fast robust geometric
//      predicates", Discrete Comput. Geom. 18, 1997, section 2. The df64 CSR
//      SpMV kernels spmv_tpr4_list_df and spmv_warp_list_df were tuned on an
//      Apple M3. Both gain inf-safe add/mul here: HiGHS bounds are +-inf,
//      and an inf hi word would otherwise turn the lo word, then the value,
//      into NaN.
//   2. SpMV dispatch: rows of length <= 32 go to the thread-per-row kernel
//      (four df accumulators), longer rows to the simdgroup-per-row kernel;
//      either list may be empty, so the same pair covers "all short", "all
//      long" and the hybrid case. A^T y uses the CSR of A^T (= CSC of A).
//   3. The PDHG kernels are hand-written MSL twins of pdlp/hipdlp/pdhg.cu,
//      same formulas; MSL has no 64-bit atomics, so the reductions (dot,
//      convergence sums) write one df partial per threadgroup and the host
//      adds the partials in double.
//   4. The library is compiled with safe math (no fast math): fast math
//      reassociates the error-free transforms away and leaves fp32 accuracy.
//   5. One process-wide context (device, queue, one open command buffer):
//      the shim is not reentrant, so one HiPDLP solve may run at a time per
//      process. Two Highs objects solving with solver=hipdlp on two threads
//      at once would interleave their dispatches.
//   6. Errors: a failed command buffer sets a sticky error that every later
//      copy, reduction and synchronize returns (GPU_CHECK then stops, as on
//      CUDA); a kernel library that fails to compile leaves the context
//      without a device, so HiPDLP reports "no device" instead of exiting.

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <cmath>
#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <map>
#include <vector>

#include "HConfig.h"
// The indirect command buffer replay (metalIcb*) is compiled in by default;
// define HIGHERS_METAL_ICB=0 to build the pipelines without ICB support.
#ifndef HIGHERS_METAL_ICB
#define HIGHERS_METAL_ICB 1
#endif
#include "util/HighsInt.h"
#include "pdlp/hipdlp/pdhg_kernels.hpp"
#include "pdlp/metal/metal_linalg.h"

static const char* kMetalSource = R"MSL(
#include <metal_stdlib>
using namespace metal;
typedef float2 df;
constant float kGpuInf = 1e20f;

inline df two_sum(float a, float b) {
  float s = a + b;
  float bp = s - a;
  return df(s, (a - (s - bp)) + (b - bp));
}
inline df quick_two_sum(float a, float b) {
  float s = a + b;
  return df(s, b - (s - a));
}
inline df df_add(df a, df b) {
  df s = two_sum(a.x, b.x);
  if (!isfinite(s.x)) return df(s.x, 0.f);
  s.y += a.y + b.y;
  return quick_two_sum(s.x, s.y);
}
inline df df_sub(df a, df b) { return df_add(a, -b); }
inline df df_mul(df a, df b) {
  float p = a.x * b.x;
  if (!isfinite(p)) return df(p, 0.f);
  float e = fma(a.x, b.x, -p) + (a.x * b.y + a.y * b.x);
  return quick_two_sum(p, e);
}
inline df df_div(df a, df b) {
  float q1 = a.x / b.x;
  if (!isfinite(q1)) return df(q1, 0.f);
  df r = df_sub(a, df_mul(df(q1, 0.f), b));
  return quick_two_sum(q1, r.x / b.x);
}
inline bool df_lt(df a, df b) { return a.x < b.x || (a.x == b.x && a.y < b.y); }
inline df df_max(df a, df b) { return df_lt(a, b) ? b : a; }
inline df df_min(df a, df b) { return df_lt(b, a) ? b : a; }
inline df df_from_int(int k) {
  float hi = float(k);
  return df(hi, float(k - int(hi)));
}

// simdgroup then threadgroup sum of a df; the result is valid in thread 0.
// Both halves move in the shuffle, else the lo words are lost.
inline df simd_df_sum(df a) {
  for (ushort off = 16; off > 0; off >>= 1)
    a = df_add(a, df(simd_shuffle_down(a.x, off), simd_shuffle_down(a.y, off)));
  return a;
}
inline df tg_df_sum(df a, threadgroup df* sh, uint sid, uint lane, uint nsimd) {
  a = simd_df_sum(a);
  if (lane == 0) sh[sid] = a;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  df r = df(0.f);
  if (sid == 0) r = simd_df_sum(lane < nsimd ? sh[lane] : df(0.f));
  threadgroup_barrier(mem_flags::mem_threadgroup);
  return r;
}

kernel void spmv_tpr4_list_df(device const int* rp, device const int* ci, device const df* v,
                              device const df* x, device df* y, device const int* rows,
                              constant int& nr, uint gid [[thread_position_in_grid]]) {
  if (gid >= (uint)nr) return;
  int r = rows[gid];
  int k = rp[r], len = rp[r + 1] - k;
  df a0 = df(0.f), a1 = a0, a2 = a0, a3 = a0;
  for (; len >= 4; k += 4, len -= 4) {
    a0 = df_add(a0, df_mul(v[k], x[ci[k]]));
    a1 = df_add(a1, df_mul(v[k + 1], x[ci[k + 1]]));
    a2 = df_add(a2, df_mul(v[k + 2], x[ci[k + 2]]));
    a3 = df_add(a3, df_mul(v[k + 3], x[ci[k + 3]]));
  }
  for (; len > 0; k++, len--) a0 = df_add(a0, df_mul(v[k], x[ci[k]]));
  y[r] = df_add(df_add(a0, a1), df_add(a2, a3));
}

kernel void spmv_warp_list_df(device const int* rp, device const int* ci, device const df* v,
                              device const df* x, device df* y, device const int* rows,
                              constant int& nr, uint gid [[thread_position_in_grid]],
                              uint lane [[thread_index_in_simdgroup]]) {
  uint slot = gid / 32;
  if (slot >= (uint)nr) return;
  int r = rows[slot];
  int k = rp[r], len = rp[r + 1] - k, l = (int)lane;
  df a0 = df(0.f), a1 = a0, a2 = a0, a3 = a0;
  for (; len >= 128; k += 128, len -= 128) {
    int b0 = k + l, b1 = b0 + 32, b2 = b0 + 64, b3 = b0 + 96;
    a0 = df_add(a0, df_mul(v[b0], x[ci[b0]]));
    a1 = df_add(a1, df_mul(v[b1], x[ci[b1]]));
    a2 = df_add(a2, df_mul(v[b2], x[ci[b2]]));
    a3 = df_add(a3, df_mul(v[b3], x[ci[b3]]));
  }
  if (len >= 64) {
    int b0 = k + l, b1 = b0 + 32;
    a0 = df_add(a0, df_mul(v[b0], x[ci[b0]]));
    a1 = df_add(a1, df_mul(v[b1], x[ci[b1]]));
    k += 64; len -= 64;
  }
  if (len >= 32) { int b0 = k + l; a0 = df_add(a0, df_mul(v[b0], x[ci[b0]])); k += 32; len -= 32; }
  if (l < len) { int b0 = k + l; a0 = df_add(a0, df_mul(v[b0], x[ci[b0]])); }
  df a = simd_df_sum(df_add(df_add(a0, a1), df_add(a2, a3)));
  if (lane == 0) y[r] = a;
}

kernel void copy_u32(device uint* dst, device const uint* src, constant int& n,
                     uint i [[thread_position_in_grid]]) {
  if (i < (uint)n) dst[i] = src[i];
}

struct VecArgs { int n; df alpha; };
kernel void axpy_df(device const df* x, device df* y, constant VecArgs& a,
                    uint i [[thread_position_in_grid]]) {
  if (i < (uint)a.n) y[i] = df_add(y[i], df_mul(a.alpha, x[i]));
}
kernel void scal_df(device df* x, constant VecArgs& a, uint i [[thread_position_in_grid]]) {
  if (i < (uint)a.n) x[i] = df_mul(a.alpha, x[i]);
}
// kernelScaleVector: out = in * scale
kernel void scale_df(device df* out, device const df* in, constant VecArgs& a,
                     uint i [[thread_position_in_grid]]) {
  if (i < (uint)a.n) out[i] = df_mul(in[i], a.alpha);
}

kernel void dot_partial_df(device const df* x, device const df* y, device df* part,
                           constant int& n, uint i [[thread_position_in_grid]],
                           uint tg [[threadgroup_position_in_grid]],
                           uint nthreads [[threads_per_grid]],
                           uint sid [[simdgroup_index_in_threadgroup]],
                           uint lane [[thread_index_in_simdgroup]],
                           uint nsimd [[simdgroups_per_threadgroup]]) {
  threadgroup df sh[32];
  df acc = df(0.f);
  for (uint k = i; k < (uint)n; k += nthreads) acc = df_add(acc, df_mul(x[k], y[k]));
  acc = tg_df_sum(acc, sh, sid, lane, nsimd);
  if (sid == 0 && lane == 0) part[tg] = acc;
}

// kernelUpdateX: x_new = proj_[l,u](x_old + step * (aty - c))
struct StepArgs { int n; df step; };
kernel void update_x(device df* x_new, device const df* x_old, device const df* aty,
                     device const df* c, device const df* lo, device const df* up,
                     constant StepArgs& a, uint i [[thread_position_in_grid]]) {
  if (i >= (uint)a.n) return;
  df t = df_add(x_old[i], df_mul(a.step, df_sub(aty[i], c[i])));
  x_new[i] = df_max(lo[i], df_min(t, up[i]));
}
// kernelUpdateY: y = y_old + step * (b - 2 A x_new + A x_old), projected
// onto y >= 0 for inequality rows
kernel void update_y(device df* y_new, device const df* y_old, device const df* ax_old,
                     device const df* ax_new, device const df* b, device const uchar* eq,
                     constant StepArgs& a, uint i [[thread_position_in_grid]]) {
  if (i >= (uint)a.n) return;
  df res = df_sub(df_add(b[i], ax_old[i]), df_mul(df(2.f, 0.f), ax_new[i]));
  df u = df_add(y_old[i], df_mul(a.step, res));
  y_new[i] = eq[i] ? u : df_max(df(0.f), u);
}
// kernelUpdateAverages: x_sum += w x, y_sum += w y
struct AvgArgs { int n_cols; int n_rows; df w; };
kernel void update_averages(device df* xs, device df* ys, device const df* x,
                            device const df* y, constant AvgArgs& a,
                            uint i [[thread_position_in_grid]]) {
  if (i < (uint)a.n_cols) xs[i] = df_add(xs[i], df_mul(a.w, x[i]));
  if (i < (uint)a.n_rows) ys[i] = df_add(ys[i], df_mul(a.w, y[i]));
}

// kernelCheckPrimal: partials [feas_sq, dual_obj] per threadgroup
struct CheckArgs { int n; int has_scale; int halpern; };
kernel void check_primal(device df* part, device const df* ax, device const df* y,
                         device const df* b, device const df* rs, device const uchar* eq,
                         constant CheckArgs& a, uint i [[thread_position_in_grid]],
                         uint tg [[threadgroup_position_in_grid]],
                         uint nthreads [[threads_per_grid]],
                         uint sid [[simdgroup_index_in_threadgroup]],
                         uint lane [[thread_index_in_simdgroup]],
                         uint nsimd [[simdgroups_per_threadgroup]]) {
  threadgroup df sh[32];
  df feas = df(0.f), dobj = df(0.f);
  for (uint k = i; k < (uint)a.n; k += nthreads) {
    df bk = b[k];
    if (fabs(bk.x) < kGpuInf) dobj = df_add(dobj, df_mul(bk, y[k]));
    df r = df_sub(ax[k], bk);
    if (!eq[k]) r = df_min(df(0.f), r);
    if (a.has_scale) r = df_mul(r, rs[k]);
    feas = df_add(feas, df_mul(r, r));
  }
  feas = tg_df_sum(feas, sh, sid, lane, nsimd);
  dobj = tg_df_sum(dobj, sh, sid, lane, nsimd);
  if (sid == 0 && lane == 0) { part[2 * tg] = feas; part[2 * tg + 1] = dobj; }
}

// kernelCheckDual: partials [dual_feas_sq, primal_obj, dual_obj_part]
kernel void check_dual(device df* part, device df* sp, device df* sn,
                       device const df* aty, device const df* x, device const df* c,
                       device const df* lo, device const df* up, device const df* cs,
                       constant CheckArgs& a, uint i [[thread_position_in_grid]],
                       uint tg [[threadgroup_position_in_grid]],
                       uint nthreads [[threads_per_grid]],
                       uint sid [[simdgroup_index_in_threadgroup]],
                       uint lane [[thread_index_in_simdgroup]],
                       uint nsimd [[simdgroups_per_threadgroup]]) {
  threadgroup df sh[32];
  df feas = df(0.f), pobj = df(0.f), dobj = df(0.f);
  for (uint k = i; k < (uint)a.n; k += nthreads) {
    df l = lo[k], u = up[k];
    pobj = df_add(pobj, df_mul(c[k], x[k]));
    df dres = df_sub(c[k], aty[k]);
    df s_pos = df(0.f), s_neg = df(0.f);
    if (a.halpern) {
      df raw = sp[k];
      s_pos = df_max(df(0.f), raw);
      s_neg = df_max(df(0.f), -raw);
    } else {
      if (l.x > -kGpuInf) s_pos = df_max(df(0.f), dres);
      if (u.x < kGpuInf) s_neg = df_max(df(0.f), -dres);
    }
    sp[k] = s_pos;
    sn[k] = s_neg;
    df eff = df_add(df_sub(dres, s_pos), s_neg);
    if (a.has_scale) eff = df_mul(eff, cs[k]);
    feas = df_add(feas, df_mul(eff, eff));
    if (l.x > -kGpuInf) dobj = df_add(dobj, df_mul(l, s_pos));
    if (u.x < kGpuInf) dobj = df_sub(dobj, df_mul(u, s_neg));
  }
  feas = tg_df_sum(feas, sh, sid, lane, nsimd);
  pobj = tg_df_sum(pobj, sh, sid, lane, nsimd);
  dobj = tg_df_sum(dobj, sh, sid, lane, nsimd);
  if (sid == 0 && lane == 0) {
    part[3 * tg] = feas; part[3 * tg + 1] = pobj; part[3 * tg + 2] = dobj;
  }
}

// Halpern anchor blend, kernelHalpernBlend:
// cur = w (rho refl + (1 - rho) cur) + (1 - w) anchor, w = k / (k + 1)
struct HalpArgs { int n; int major; int blend; int k_offset; df rho; };
inline df halpern_blend(df cur, df refl, df anchor, int k, df rho) {
  df kd = df_from_int(k);
  df w = df_div(kd, df_add(kd, df(1.f, 0.f)));
  df one = df(1.f, 0.f);
  df blended = df_add(df_mul(rho, refl), df_mul(df_sub(one, rho), cur));
  return df_add(df_mul(w, blended), df_mul(df_sub(one, w), anchor));
}
kernel void halpern_blend_k(device df* cur, device const df* refl, device const df* anchor,
                            device const int* hit, constant HalpArgs& a,
                            uint i [[thread_position_in_grid]]) {
  if (i >= (uint)a.n) return;
  cur[i] = halpern_blend(cur[i], refl[i], anchor[i], hit[0] + a.k_offset, a.rho);
}

// kernelHalpernPrimal{Minor,Major}, optionally with the blend fused in
kernel void halpern_primal(device df* cur, device df* pdhg, device df* refl,
                           device const df* dp, device const df* c, device const df* lb,
                           device const df* ub, device const df* step, device df* slack,
                           device const df* anchor, device const int* hit,
                           constant HalpArgs& a, uint i [[thread_position_in_grid]]) {
  if (i >= (uint)a.n) return;
  df s = step[0];
  df xc = cur[i];
  df t = df_sub(xc, df_mul(s, df_sub(c[i], dp[i])));
  df p = df_max(lb[i], df_min(t, ub[i]));
  df r = df_sub(df_mul(df(2.f, 0.f), p), xc);
  refl[i] = r;
  if (a.major) {
    pdhg[i] = p;
    slack[i] = df_div(df_sub(p, t), s);
  }
  if (a.blend) cur[i] = halpern_blend(xc, r, anchor[i], hit[0] + a.k_offset, a.rho);
}

// kernelHalpernDual{Minor,Major}, optionally with the blend fused in
kernel void halpern_dual(device df* cur, device df* pdhg, device df* refl,
                         device const df* pp, device const df* b, device const uchar* eq,
                         device const df* step, device const df* anchor,
                         device const int* hit, constant HalpArgs& a,
                         uint i [[thread_position_in_grid]]) {
  if (i >= (uint)a.n) return;
  df s = step[0];
  df yc = cur[i];
  df u = df_add(yc, df_mul(s, df_sub(b[i], pp[i])));
  df p = eq[i] ? u : df_max(df(0.f), u);
  df r = df_sub(df_mul(df(2.f, 0.f), p), yc);
  refl[i] = r;
  if (a.major) pdhg[i] = p;
  if (a.blend) cur[i] = halpern_blend(yc, r, anchor[i], hit[0] + a.k_offset, a.rho);
}
)MSL";

namespace {

struct alignas(8) Df {  // MSL float2 is 8-byte aligned
  float hi, lo;
};
static_assert(sizeof(Df) == sizeof(double), "df64 must be 8 bytes");

Df toDf(double d) {
  Df r;
  r.hi = (float)d;
  r.lo = std::isfinite(r.hi) ? (float)(d - (double)r.hi) : 0.f;
  return r;
}
double fromDf(const Df& v) { return (double)v.hi + (double)v.lo; }

struct Ctx {
  id<MTLDevice> dev = nil;
  id<MTLCommandQueue> queue = nil;
  id<MTLLibrary> lib = nil;
  id<MTLCommandBuffer> cb = nil;
  id<MTLComputeCommandEncoder> enc = nil;
  id<MTLBuffer> dummy = nil;
  id<MTLBuffer> partials = nil;
  NSMutableDictionary<NSString*, id<MTLComputePipelineState>>* pso = nil;
  std::map<uintptr_t, id<MTLBuffer>> allocs;
  metalError_t last_error = 0;
  double gpu_seconds = 0;
  long command_buffers = 0;
  long dispatches = 0;
  // Recorded table of one interval's dispatches, Metal's counterpart of
  // the CUDA graph in pdhg.cu. Recording bakes each command's pipeline,
  // buffers and argument bytes, so a table is valid only while those stay put:
  // alloc_gen counts device allocations, and a table recorded at another
  // generation is stale and must be recorded again.
  id<MTLIndirectCommandBuffer> icb = nil;
  id<MTLBuffer> icb_argbuf = nil;  // one slot per recorded command
  // Every buffer the table binds, argbuf included: an executed table's
  // resources are neither made resident nor hazard-tracked by the encoder
  // unless declared with useResources before executeCommandsInBuffer.
  std::vector<id<MTLResource>> icb_resources;
  int icb_capacity = 0;
  int icb_commands = 0;
  bool icb_recording = false;
  bool icb_ready = false;
  bool icb_overflow = false;
  unsigned long alloc_gen = 0;
  unsigned long icb_gen = 0;
};

Ctx* makeCtx() {
  Ctx* c = new Ctx();
  @autoreleasepool {
    c->dev = MTLCreateSystemDefaultDevice();
    if (!c->dev) return c;
    c->queue = [c->dev newCommandQueue];
    MTLCompileOptions* opts = [MTLCompileOptions new];
#if defined(__MAC_OS_X_VERSION_MAX_ALLOWED) && \
    __MAC_OS_X_VERSION_MAX_ALLOWED >= 150000
    if (@available(macOS 15.0, *)) {
      opts.mathMode = MTLMathModeSafe;
    } else {
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
      opts.fastMathEnabled = NO;
#pragma clang diagnostic pop
    }
#else
    // An older SDK has no mathMode (the aarch64-apple-darwin20 cross build);
    // fast math off is what safe math means here.
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
    opts.fastMathEnabled = NO;
#pragma clang diagnostic pop
#endif
    NSError* err = nil;
    c->lib = [c->dev newLibraryWithSource:@(kMetalSource) options:opts error:&err];
    if (!c->lib) {
      fprintf(stderr, "Metal: kernel library failed to compile: %s\n",
              err ? err.localizedDescription.UTF8String : "?");
      c->queue = nil;
      c->dev = nil;  // reported as "no device" by metalGetDeviceCount
      return c;
    }
    // The reductions and the warp SpMV assume a SIMD group of exactly
    // kSimdWidth lanes (shuffle offsets 16..1, gid / 32, sh[32]). Apple
    // GPUs have it; another width would give wrong sums with no error, so
    // such a device is reported as "no device" and HiPDLP runs on the CPU.
    {
      const NSUInteger kSimdWidth = 32;
      id<MTLFunction> f = [c->lib newFunctionWithName:@"dot_partial_df"];
      id<MTLComputePipelineState> p =
          f ? [c->dev newComputePipelineStateWithFunction:f error:&err] : nil;
      if (!p || p.threadExecutionWidth != kSimdWidth) {
        fprintf(stderr,
                "Metal: SIMD-group width %lu, kernels need %lu; GPU not used\n",
                (unsigned long)(p ? p.threadExecutionWidth : 0),
                (unsigned long)kSimdWidth);
        c->lib = nil;
        c->queue = nil;
        c->dev = nil;  // reported as "no device" by metalGetDeviceCount
        return c;
      }
    }
    c->pso = [NSMutableDictionary new];
    c->dummy = [c->dev newBufferWithLength:16 options:MTLResourceStorageModeShared];
  }
  return c;
}

// Built once; a function-local static is initialised thread-safely (C++11).
Ctx& ctx() {
  static Ctx* c = makeCtx();
  return *c;
}

id<MTLComputePipelineState> pipeline(const char* name) {
  Ctx& c = ctx();
  NSString* key = @(name);
  id<MTLComputePipelineState> p = c.pso[key];
  if (p) return p;
  NSError* err = nil;
  id<MTLFunction> f = [c.lib newFunctionWithName:key];
  if (f) {
    // supportIndirectCommandBuffers is what lets a recorded ICB table replay
    // this kernel; recording a pipeline built without it crashes the driver
    // inside setComputePipelineState, with no error code.
    MTLComputePipelineDescriptor* d = [MTLComputePipelineDescriptor new];
    d.computeFunction = f;
#if HIGHERS_METAL_ICB
    if (@available(macOS 11.0, *)) d.supportIndirectCommandBuffers = YES;
#endif
    p = [c.dev newComputePipelineStateWithDescriptor:d
                                          options:0
                                       reflection:nil
                                            error:&err];
  }
  if (!p) {
    fprintf(stderr, "Metal: no pipeline for kernel %s\n", name);
    exit(EXIT_FAILURE);
  }
  c.pso[key] = p;
  return p;
}

// Buffer holding a device pointer (pointers may point inside an allocation).
void bufferOf(const void* ptr, id<MTLBuffer>* buf, NSUInteger* offset) {
  Ctx& c = ctx();
  if (!ptr) {
    *buf = c.dummy;
    *offset = 0;
    return;
  }
  uintptr_t a = (uintptr_t)ptr;
  auto it = c.allocs.upper_bound(a);
  if (it != c.allocs.begin()) {
    --it;
    if (a < it->first + it->second.length) {
      *buf = it->second;
      *offset = a - it->first;
      return;
    }
  }
  fprintf(stderr, "Metal: %p is not a device pointer\n", ptr);
  exit(EXIT_FAILURE);
}

void flush() {
  Ctx& c = ctx();
  if (!c.cb) return;
  // The pool drains the autoreleased objects the commit creates: a CLI
  // thread has no run loop, so they would otherwise live until it exits.
  @autoreleasepool {
    [c.enc endEncoding];
    [c.cb commit];
    [c.cb waitUntilCompleted];
    if (c.cb.status == MTLCommandBufferStatusError) {
      fprintf(stderr, "Metal: command buffer failed: %s\n",
              c.cb.error.localizedDescription.UTF8String);
      c.last_error = 1;
    }
    c.gpu_seconds += c.cb.GPUEndTime - c.cb.GPUStartTime;
    c.command_buffers++;
    c.enc = nil;
    c.cb = nil;
  }
}

// Remember a buffer the recorded table binds, once (the table binds a few
// dozen distinct buffers, so a linear scan is cheap).
void noteIcbResource(Ctx& c, id<MTLBuffer> b) {
  for (id<MTLResource> r : c.icb_resources)
    if (r == b) return;
  c.icb_resources.push_back(b);
}

// Append one dispatch to the recording table. An indirect
// compute command has no setBytes, so the argument bytes go into a 32-byte
// slot of icb_argbuf, bound after the kernel's own buffers.
void recordCommand(const char* name, size_t threads,
                   std::initializer_list<const void*> bufs, const void* args,
                   size_t arg_bytes, size_t tg) {
  Ctx& c = ctx();
  if (c.icb_commands >= c.icb_capacity) {
    c.icb_overflow = true;
    return;
  }
  id<MTLIndirectComputeCommand> cmd =
      [c.icb indirectComputeCommandAtIndex:(NSUInteger)c.icb_commands];
  if (!cmd) {
    c.icb_overflow = true;
    return;
  }
  [cmd setComputePipelineState:pipeline(name)];
  NSUInteger index = 0;
  for (const void* p : bufs) {
    id<MTLBuffer> b;
    NSUInteger off;
    bufferOf(p, &b, &off);
    noteIcbResource(c, b);
    [cmd setKernelBuffer:b offset:off atIndex:index++];
  }
  if (arg_bytes) {
    // All argument structs live in one backing buffer, one 32-byte slot per
    // command, so the table references a single extra resource however long
    // the interval is (a table of ~100 commands with one buffer per command
    // diverges: the driver keeps only a bounded set of referenced resources).
    const NSUInteger slot = 32;
    if (c.icb_argbuf == nil || c.icb_argbuf.length < (NSUInteger)c.icb_capacity * slot) {
      c.icb_argbuf = [c.dev newBufferWithLength:(NSUInteger)c.icb_capacity * slot
                                        options:MTLResourceStorageModeShared];
    }
    if (c.icb_argbuf == nil || arg_bytes > slot) {
      c.icb_overflow = true;
      return;
    }
    noteIcbResource(c, c.icb_argbuf);
    memcpy((char*)c.icb_argbuf.contents + (NSUInteger)c.icb_commands * slot, args,
           arg_bytes);
    [cmd setKernelBuffer:c.icb_argbuf
                  offset:(NSUInteger)c.icb_commands * slot
                 atIndex:index];
  }
  [cmd concurrentDispatchThreadgroups:MTLSizeMake((threads + tg - 1) / tg, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
  // Dependent dispatches need the barrier; without it the table has no
  // ordering at all (results diverge without it).
  if ([cmd respondsToSelector:@selector(setBarrier)]) [cmd setBarrier];
  c.icb_commands++;
}

// Encode one dispatch of `threads` threads (rounded up to whole threadgroups
// of `tg`) with the given buffers at indices 0.. and the argument struct after
// them. The encoder is serial, so each dispatch sees the previous one's writes.
// While a table is being recorded the dispatch is recorded, not executed.
void launch(const char* name, size_t threads, std::initializer_list<const void*> bufs,
            const void* args, size_t arg_bytes, size_t tg = 256) {
  if (threads == 0) return;
  Ctx& c = ctx();
  if (c.icb_recording) {
    @autoreleasepool {
      recordCommand(name, threads, bufs, args, arg_bytes, tg);
    }
    return;
  }
  // One pool per dispatch: the command buffer, encoder (both kept alive by
  // the strong Ctx members) and key strings are autoreleased, and a long
  // solve encodes millions of dispatches.
  @autoreleasepool {
    if (!c.cb) {
      c.cb = [c.queue commandBufferWithUnretainedReferences];
      c.enc = [c.cb computeCommandEncoder];
    }
    [c.enc setComputePipelineState:pipeline(name)];
    NSUInteger index = 0;
    for (const void* p : bufs) {
      id<MTLBuffer> b;
      NSUInteger off;
      bufferOf(p, &b, &off);
      [c.enc setBuffer:b offset:off atIndex:index++];
    }
    [c.enc setBytes:args length:arg_bytes atIndex:index];
    [c.enc dispatchThreadgroups:MTLSizeMake((threads + tg - 1) / tg, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
    c.dispatches++;
  }
}

// Threadgroups for a grid-stride reduction, and room for their partials.
int reductionGroups(int n, int per_group) {
  int g = (n + 255) / 256;
  g = g < 1 ? 1 : (g > 256 ? 256 : g);
  Ctx& c = ctx();
  size_t need = (size_t)2 * g * per_group * sizeof(Df);  // two reductions
  if (!c.partials || c.partials.length < need) {
    flush();
    if (c.partials) c.allocs.erase((uintptr_t)c.partials.contents);
    c.alloc_gen++;  // a recorded table may bind the old partials: stale now
    c.partials = [c.dev newBufferWithLength:need options:MTLResourceStorageModeShared];
    c.allocs[(uintptr_t)c.partials.contents] = c.partials;
  }
  return g;
}
Df* partials() { return (Df*)ctx().partials.contents; }

double sumPartials(const Df* p, int count, int stride) {
  double s = 0;
  for (int k = 0; k < count; k++) s += fromDf(p[(size_t)k * stride]);
  return s;
}

struct VecArgs {
  int n;
  Df alpha;
};
struct StepArgs {
  int n;
  Df step;
};
struct AvgArgs {
  int n_cols;
  int n_rows;
  Df w;
};
struct CheckArgs {
  int n;
  int has_scale;
  int halpern;
};
struct HalpArgs {
  int n;
  int major;
  int blend;
  int k_offset;
  Df rho;
};

}  // namespace

struct metalDnVec {
  int64_t size;
  void* values;
};

struct metalSpMat {
  int rows;
  const int* row_ptr;
  const int* col_ind;
  const double* values;
  std::vector<int> short_rows, long_rows;
  int* d_short = nullptr;
  int* d_long = nullptr;
};

metalError_t metalGetDeviceCount(int* count) {
  *count = ctx().dev ? 1 : 0;
  return 0;
}

metalError_t metalGetDeviceProperties(metalDeviceProp* prop, int) {
  Ctx& c = ctx();
  if (!c.dev) return 1;
  snprintf(prop->name, sizeof(prop->name), "%s", c.dev.name.UTF8String);
  prop->totalGlobalMem = (size_t)c.dev.recommendedMaxWorkingSetSize;
  return 0;
}

const char* metalGetErrorString(metalError_t err) {
  return err == 0 ? "no error" : "Metal device or command buffer error";
}

metalError_t metalGetLastError() { return ctx().last_error; }

metalError_t metalSynchronize() {
  flush();
  return ctx().last_error;
}

void metalStats(double* gpu_seconds, long* command_buffers, long* dispatches) {
  Ctx& c = ctx();
  *gpu_seconds = c.gpu_seconds;
  *command_buffers = c.command_buffers;
  *dispatches = c.dispatches;
}

// -- recorded table of one interval's dispatches (indirect command buffer) --
// The minor-step loop of pdhg.cc is the same sequence of dispatches every
// outer iteration, with only device-buffer contents changing in between: that
// is exactly what MTLIndirectCommandBuffer replays, and it is Metal's
// equivalent of the CUDA graph pdhg.cu captures. Recording bakes each
// command's pipeline, buffer bindings and argument bytes, so a table stays
// valid only while those are unchanged: an allocation or a free bumps
// alloc_gen and the next execute reports the table stale.
static const int kIcbUnsupported = -1;

bool metalIcbBegin(int max_commands) {
  Ctx& c = ctx();
  if (!c.dev || max_commands <= 0) return false;
  if (c.icb_capacity == kIcbUnsupported) return false;
  // Recording resets command slots a command buffer may still be executing.
  flush();
  @autoreleasepool {
    if (c.icb == nil || c.icb_capacity < max_commands) {
      MTLIndirectCommandBufferDescriptor* desc =
          [MTLIndirectCommandBufferDescriptor new];
      desc.commandTypes = MTLIndirectCommandTypeConcurrentDispatch;
      desc.inheritPipelineState = NO;
      desc.inheritBuffers = NO;
      // maxKernelBufferBindCount defaults to 0, and recording a kernel buffer
      // past it walks off the driver's slot array: the crash lands later, in
      // setComputePipelineState. Our widest kernel binds 10 buffers + args.
      desc.maxKernelBufferBindCount = 16;
      desc.maxKernelThreadgroupMemoryBindCount = 0;
      // ICBs take MTLResourceOptions; private storage is what works here.
      // Shared storage: the table is encoded from the CPU, and the Metal
      // validation layer rejects CPU access to a private-storage table
      // (MTL_DEBUG_LAYER=1 aborts in indirectComputeCommandAtIndex).
      id<MTLIndirectCommandBuffer> icb =
          [c.dev newIndirectCommandBufferWithDescriptor:desc
                                        maxCommandCount:(NSUInteger)max_commands
                                                options:MTLResourceStorageModeShared];
      if (!icb) {
        fprintf(stderr,
                "Metal: no indirect command buffer on this device; the "
                "minor-step loop stays unrecorded\n");
        c.icb_capacity = kIcbUnsupported;
        return false;
      }
      c.icb = icb;
      c.icb_capacity = max_commands;
    }
    // An ICB arrives with uninitialized commands; recording without a reset
    // crashes in the driver.
    [c.icb resetWithRange:NSMakeRange(0, (NSUInteger)c.icb_capacity)];
    c.icb_commands = 0;
    c.icb_resources.clear();
    c.icb_overflow = false;
    c.icb_ready = false;
    c.icb_recording = true;
  }
  return true;
}

bool metalIcbEnd() {
  Ctx& c = ctx();
  c.icb_recording = false;
  if (c.icb_overflow || c.icb_commands == 0) {
    // Nothing recorded that can be replayed: the caller runs the interval
    // plainly. A partially recorded table is discarded, never executed.
    if (c.icb_overflow) {
      fprintf(stderr,
              "Metal: interval needs more than %d commands; not recorded\n",
              c.icb_capacity);
      // The interval does not change between outer iterations, so
      // it would overflow again: stop recording for this process instead of
      // re-recording (and re-printing) every outer iteration.
      c.icb_capacity = kIcbUnsupported;
    }
    c.icb_ready = false;
    return false;
  }
  c.icb_ready = true;
  c.icb_gen = c.alloc_gen;

  return true;
}

bool metalIcbExecute() {
  Ctx& c = ctx();
  if (!c.icb_ready || c.icb == nil) return false;
  if (c.icb_gen != c.alloc_gen) {  // a device buffer came or went: stale
    c.icb_ready = false;
    return false;
  }
  if (!c.cb) {
    c.cb = [c.queue commandBufferWithUnretainedReferences];
    c.enc = [c.cb computeCommandEncoder];
  }
  // Declare what the table binds, so the encoder makes it resident and orders
  // it, and fence the table against the plain dispatches before and after it
  // (the serial encoder's implicit ordering covers only what it binds itself).
  [c.enc useResources:c.icb_resources.data()
                count:(NSUInteger)c.icb_resources.size()
                usage:MTLResourceUsageRead | MTLResourceUsageWrite];
  [c.enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
  [c.enc executeCommandsInBuffer:c.icb
                       withRange:NSMakeRange(0, (NSUInteger)c.icb_commands)];
  [c.enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
  c.dispatches += c.icb_commands;
  return true;
}


metalError_t metalMallocBytes(void** ptr, size_t bytes) {
  Ctx& c = ctx();
  if (!c.dev) return 1;
  c.alloc_gen++;  // a recorded table may hold this address range: stale now
  id<MTLBuffer> b = [c.dev newBufferWithLength:(bytes < 16 ? 16 : bytes)
                                       options:MTLResourceStorageModeShared];
  if (!b) return 1;
  *ptr = b.contents;
  c.allocs[(uintptr_t)b.contents] = b;
  return 0;
}

metalError_t metalFree(void* ptr) {
  if (!ptr) return 0;
  flush();
  Ctx& c = ctx();
  c.alloc_gen++;  // a recorded table may still bind what this frees: stale now
  // Drop the table's strong references too, or the freed buffers (the matrix
  // and every iterate) stay allocated until the next Metal solve re-records.
  c.icb_resources.clear();
  c.icb_ready = false;
  return c.allocs.erase((uintptr_t)ptr) ? 0 : 1;
}

metalError_t metalMemset(void* ptr, int value, size_t bytes) {
  flush();
  memset(ptr, value, bytes);
  return ctx().last_error;
}

metalError_t metalMemcpyBytes(void* dst, const void* src, size_t bytes, int kind,
                              bool df64) {
  if (kind == metalMemcpyDeviceToDevice && bytes % 4 == 0) {
    int n = (int)(bytes / 4);
    launch("copy_u32", n, {dst, src}, &n, sizeof(n));
    return ctx().last_error;
  }
  flush();
  if (!df64) {
    memcpy(dst, src, bytes);
  } else if (kind == metalMemcpyHostToDevice) {
    const double* s = (const double*)src;
    Df* d = (Df*)dst;
    for (size_t k = 0; k < bytes / sizeof(double); k++) d[k] = toDf(s[k]);
  } else {
    const Df* s = (const Df*)src;
    double* d = (double*)dst;
    for (size_t k = 0; k < bytes / sizeof(double); k++) d[k] = fromDf(s[k]);
  }
  // Sticky: a failed command buffer must stop the solve at the next copy,
  // never let it read stale results.
  return ctx().last_error;
}

metalError_t metalDaxpy(metalHandle_t, int n, const double* alpha, const double* x,
                        int incx, double* y, int incy) {
  if (incx != 1 || incy != 1) return 1;
  VecArgs a{n, toDf(*alpha)};
  launch("axpy_df", n, {x, y}, &a, sizeof(a));
  return 0;
}

metalError_t metalDscal(metalHandle_t, int n, const double* alpha, double* x,
                        int incx) {
  if (incx != 1) return 1;
  VecArgs a{n, toDf(*alpha)};
  launch("scal_df", n, {x}, &a, sizeof(a));
  return 0;
}

metalError_t metalDdot(metalHandle_t, int n, const double* x, int incx,
                       const double* y, int incy, double* result) {
  if (incx != 1 || incy != 1) return 1;
  int g = reductionGroups(n, 1);
  launch("dot_partial_df", (size_t)g * 256, {x, y, partials()}, &n, sizeof(n));
  flush();
  *result = sumPartials(partials(), g, 1);
  return ctx().last_error;
}

metalError_t metalDnrm2(metalHandle_t h, int n, const double* x, int incx,
                        double* result) {
  // shortcut: unscaled sum of squares, so |x_i| above ~1e19 overflows the
  // float exponent; scale by max|x_i| first if PDLP iterates ever get there.
  metalError_t e = metalDdot(h, n, x, incx, x, incx, result);
  *result = std::sqrt(*result);
  return e;
}

metalError_t metalCreateCsr(metalSpMat** mat, int64_t rows, int64_t, int64_t,
                            void* row_ptr, void* col_ind, void* values, int, int,
                            int, int) {
  static_assert(sizeof(HighsInt) == sizeof(int),
                "METAL_GPU needs 32-bit HighsInt (HIGHSINT64 off)");
  flush();
  metalSpMat* m = new metalSpMat();
  m->rows = (int)rows;
  m->row_ptr = (const int*)row_ptr;
  m->col_ind = (const int*)col_ind;
  m->values = (const double*)values;
  // The row pointers are already on the (shared) device: split the rows into
  // the thread-per-row and simdgroup-per-row lists once.
  for (int r = 0; r < m->rows; r++)
    (m->row_ptr[r + 1] - m->row_ptr[r] <= 32 ? m->short_rows : m->long_rows).push_back(r);
  if (metalMalloc(&m->d_short, m->short_rows.size() * sizeof(int)) ||
      metalMalloc(&m->d_long, m->long_rows.size() * sizeof(int)))
    return 1;
  memcpy(m->d_short, m->short_rows.data(), m->short_rows.size() * sizeof(int));
  memcpy(m->d_long, m->long_rows.data(), m->long_rows.size() * sizeof(int));
  *mat = m;
  return 0;
}

metalError_t metalDestroySpMat(metalSpMat* mat) {
  if (!mat) return 0;
  metalFree(mat->d_short);
  metalFree(mat->d_long);
  delete mat;
  return 0;
}

metalError_t metalCreateDnVec(metalDnVec** vec, int64_t size, void* values, int) {
  *vec = new metalDnVec{size, values};
  return 0;
}

metalError_t metalSetDnVecValues(metalDnVec* vec, void* values) {
  vec->values = values;
  return 0;
}

metalError_t metalDestroyDnVec(metalDnVec* vec) {
  delete vec;
  return 0;
}

metalError_t metalSpMV(metalHandle_t, int op, const void* alpha, metalSpMat* m,
                       metalDnVec* x, const void* beta, metalDnVec* y, int, int,
                       void*) {
  // Only y = A x is implemented: pdhg.cc never asks for anything else.
  if (op != 0 || *(const double*)alpha != 1.0 || *(const double*)beta != 0.0)
    return 1;
  int ns = (int)m->short_rows.size(), nl = (int)m->long_rows.size();
  launch("spmv_tpr4_list_df", ns,
         {m->row_ptr, m->col_ind, m->values, x->values, y->values, m->d_short}, &ns,
         sizeof(ns));
  launch("spmv_warp_list_df", (size_t)nl * 32,
         {m->row_ptr, m->col_ind, m->values, x->values, y->values, m->d_long}, &nl,
         sizeof(nl));
  return 0;
}

metalError_t metalSpMVBufferSize(metalHandle_t, int, const void*, metalSpMat*,
                                 metalDnVec*, const void*, metalDnVec*, int, int,
                                 size_t* size) {
  *size = 16;
  return 0;
}

metalError_t metalSpMVPreprocess(metalHandle_t, int, const void*, metalSpMat*,
                                 metalDnVec*, const void*, metalDnVec*, int, int,
                                 void*) {
  return 0;
}

void metalHalpernPrimal(bool major, double* cur, double* pdhg, double* refl,
                        const double* dual_product, const double* obj,
                        const double* lb, const double* ub, const double* step,
                        double* dual_slack, const double* anchor,
                        const int* halpern_iteration, int k_offset, double rho,
                        int n) {
  HalpArgs a{n, major, anchor != nullptr, k_offset, toDf(rho)};
  launch("halpern_primal", n,
         {cur, pdhg, refl, dual_product, obj, lb, ub, step, dual_slack, anchor,
          halpern_iteration},
         &a, sizeof(a));
}

void metalHalpernDual(bool major, double* cur, double* pdhg, double* refl,
                      const double* primal_product, const double* rhs,
                      const bool* is_equality, const double* step,
                      const double* anchor, const int* halpern_iteration,
                      int k_offset, double rho, int n) {
  HalpArgs a{n, major, anchor != nullptr, k_offset, toDf(rho)};
  launch("halpern_dual", n,
         {cur, pdhg, refl, primal_product, rhs, is_equality, step, anchor,
          halpern_iteration},
         &a, sizeof(a));
}

// pdhg_kernels.hpp wrappers: same arguments as the CUDA/HIP ones in pdhg.cu.
extern "C" {

void launchKernelUpdateX_wrapper(double* d_x_new, const double* d_x_old,
                                 const double* d_aty, const double* d_cost,
                                 const double* d_lower, const double* d_upper,
                                 double primal_step, int n_cols, gpuStream_t) {
  StepArgs a{n_cols, toDf(primal_step)};
  launch("update_x", n_cols, {d_x_new, d_x_old, d_aty, d_cost, d_lower, d_upper}, &a,
         sizeof(a));
}

void launchKernelUpdateY_wrapper(double* d_y_new, const double* d_y_old,
                                 const double* d_ax_old, const double* d_ax_new,
                                 const double* d_row_lower, const bool* d_is_equality,
                                 double dual_step, int n_rows, gpuStream_t) {
  StepArgs a{n_rows, toDf(dual_step)};
  launch("update_y", n_rows,
         {d_y_new, d_y_old, d_ax_old, d_ax_new, d_row_lower, d_is_equality}, &a,
         sizeof(a));
}

void launchKernelUpdateAverages_wrapper(double* d_x_sum, double* d_y_sum,
                                        const double* d_x_current,
                                        const double* d_y_current, double weight,
                                        int n_cols, int n_rows, gpuStream_t) {
  AvgArgs a{n_cols, n_rows, toDf(weight)};
  launch("update_averages", n_cols > n_rows ? n_cols : n_rows,
         {d_x_sum, d_y_sum, d_x_current, d_y_current}, &a, sizeof(a));
}

void launchKernelScaleVector_wrapper(double* d_out, const double* d_in, double scale,
                                     int n, gpuStream_t) {
  VecArgs a{n, toDf(scale)};
  launch("scale_df", n, {d_out, d_in}, &a, sizeof(a));
}

void launchCheckConvergenceKernels_wrapper(
    double* d_results, double* d_slack_pos, double* d_slack_neg, const double* d_x,
    const double* d_y, const double* d_ax, const double* d_aty,
    const double* d_col_cost, const double* d_row_lower, const double* d_col_lower,
    const double* d_col_upper, const bool* d_is_equality, const double* d_col_scale,
    const double* d_row_scale, int n_cols, int n_rows, bool use_halpern_slack,
    gpuStream_t) {
  int g = reductionGroups(n_rows > n_cols ? n_rows : n_cols, 3);
  Df* part = partials();
  Df* part_dual = part + 2 * g;  // after the primal kernel's 2 * g partials
  CheckArgs ap{n_rows, d_row_scale != nullptr, 0};
  launch("check_primal", (size_t)g * 256,
         {part, d_ax, d_y, d_row_lower, d_row_scale, d_is_equality}, &ap, sizeof(ap));
  CheckArgs ad{n_cols, d_col_scale != nullptr, use_halpern_slack};
  launch("check_dual", (size_t)g * 256,
         {part_dual, d_slack_pos, d_slack_neg, d_aty, d_x, d_col_cost, d_col_lower,
          d_col_upper, d_col_scale},
         &ad, sizeof(ad));
  flush();
  // A failed buffer leaves stale partials (often a previous dot product's),
  // which could read as feasible: leave d_results untouched, and the sticky
  // error stops the solve at the copy that reads them back.
  if (ctx().last_error) return;
  // [PRIMAL_FEAS, DUAL_FEAS, PRIMAL_OBJ, DUAL_OBJ], as pdhg.cu accumulates them
  double r[4] = {sumPartials(part, g, 2), sumPartials(part_dual, g, 3),
                 sumPartials(part_dual + 1, g, 3),
                 sumPartials(part + 1, g, 2) + sumPartials(part_dual + 2, g, 3)};
  metalMemcpy(d_results, r, sizeof(r), metalMemcpyHostToDevice);
}

void launchKernelHalpernPrimalMinor_wrapper(
    const double* d_current_primal, double* d_reflected_primal, const double* d_dual_product,
    const double* d_objective, const double* d_var_lb, const double* d_var_ub,
    const double* d_step_size, int n, gpuStream_t) {
  metalHalpernPrimal(false, const_cast<double*>(d_current_primal), nullptr, d_reflected_primal,
                     d_dual_product, d_objective, d_var_lb, d_var_ub, d_step_size,
                     nullptr, nullptr, nullptr, 0, 0.0, n);
}

void launchKernelHalpernPrimalMajor_wrapper(
    const double* d_current_primal, double* d_pdhg_primal, double* d_reflected_primal,
    const double* d_dual_product, const double* d_objective, const double* d_var_lb,
    const double* d_var_ub, const double* d_step_size, int n, double* d_dual_slack,
    gpuStream_t) {
  metalHalpernPrimal(true, const_cast<double*>(d_current_primal), d_pdhg_primal, d_reflected_primal,
                     d_dual_product, d_objective, d_var_lb, d_var_ub, d_step_size,
                     d_dual_slack, nullptr, nullptr, 0, 0.0, n);
}

void launchKernelHalpernDualMinor_wrapper(const double* d_current_dual,
                                          double* d_reflected_dual,
                                          const double* d_primal_product,
                                          const double* d_rhs, const bool* d_is_equality,
                                          const double* d_step_size, int n,
                                          gpuStream_t) {
  metalHalpernDual(false, const_cast<double*>(d_current_dual), nullptr, d_reflected_dual, d_primal_product,
                   d_rhs, d_is_equality, d_step_size, nullptr, nullptr, 0, 0.0, n);
}

void launchKernelHalpernDualMajor_wrapper(const double* d_current_dual, double* d_pdhg_dual,
                                          double* d_reflected_dual,
                                          const double* d_primal_product,
                                          const double* d_rhs, const bool* d_is_equality,
                                          const double* d_step_size, int n,
                                          gpuStream_t) {
  metalHalpernDual(true, const_cast<double*>(d_current_dual), d_pdhg_dual, d_reflected_dual,
                   d_primal_product, d_rhs, d_is_equality, d_step_size, nullptr,
                   nullptr, 0, 0.0, n);
}

void launchKernelHalpernBlend_wrapper(double* d_current, const double* d_reflected,
                                      const double* d_initial,
                                      const int* d_halpern_iteration, int k_offset,
                                      double reflection_coeff, int n, gpuStream_t) {
  HalpArgs a{n, 0, 1, k_offset, toDf(reflection_coeff)};
  launch("halpern_blend_k", n, {d_current, d_reflected, d_initial, d_halpern_iteration},
         &a, sizeof(a));
}

}  // extern "C"
