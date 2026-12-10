// Metal kernels of the Apple GPU backend of HiPDLP.
//
// Metal Shading Language has no double type, but HiPDLP keeps its data as
// IEEE doubles. The device buffers therefore hold the raw bits of doubles
// (ulong), and each kernel decodes them into a float-float ("df64") pair,
// computes with float-float arithmetic, and encodes the result back. This
// gives about 48 bits of precision, against 53 for double, and the exponent
// range of float. The host side never sees the float-float format.
//
// The float-float algorithms need IEEE-exact float arithmetic: the library
// must be compiled with fast math disabled (see metal_backend.mm).
//
// The source is compiled at run time. The host sets HIGHS_INDEX_T to the type
// of HighsInt, so that the CSR arrays are read as they are stored.

#include <metal_stdlib>
using namespace metal;

#ifndef HIGHS_INDEX_T
#define HIGHS_INDEX_T int
#endif
typedef HIGHS_INDEX_T idx_t;

// ============================================================================
// Float-float ("df64") arithmetic. x is the high part, y the low part.
// ============================================================================
typedef float2 df64;

inline df64 quick_two_sum(float a, float b) {
  float s = a + b;
  float e = b - (s - a);
  return df64(s, e);
}

inline df64 two_sum(float a, float b) {
  float s = a + b;
  float v = s - a;
  float e = (a - (s - v)) + (b - v);
  return df64(s, e);
}

inline df64 two_prod(float a, float b) {
  float p = a * b;
  float e = fma(a, b, -p);
  return df64(p, e);
}

// Infinities and NaNs make the low part NaN: keep it zero so that they
// propagate like with doubles. The operations check the high part before
// normalising, since normalising with a NaN low part loses the infinity.
inline df64 df_fix(df64 r) { return isfinite(r.x) ? r : df64(r.x, 0.0f); }

inline df64 df_add(df64 a, df64 b) {
  df64 s = two_sum(a.x, b.x);
  if (!isfinite(s.x)) return df64(s.x, 0.0f);
  df64 t = two_sum(a.y, b.y);
  s.y += t.x;
  s = quick_two_sum(s.x, s.y);
  s.y += t.y;
  s = quick_two_sum(s.x, s.y);
  return df_fix(s);
}

inline df64 df_sub(df64 a, df64 b) { return df_add(a, -b); }

inline df64 df_mul(df64 a, df64 b) {
  df64 p = two_prod(a.x, b.x);
  if (!isfinite(p.x)) return df64(p.x, 0.0f);
  p.y = fma(a.x, b.y, fma(a.y, b.x, p.y));
  p = quick_two_sum(p.x, p.y);
  return df_fix(p);
}

// a * b + c
inline df64 df_fma(df64 a, df64 b, df64 c) { return df_add(df_mul(a, b), c); }

inline df64 df_div(df64 a, df64 b) {
  float q1 = a.x / b.x;
  if (!isfinite(q1)) return df64(q1, 0.0f);
  df64 r = df_sub(a, df_mul(df64(q1, 0.0f), b));
  float q2 = r.x / b.x;
  r = df_sub(r, df_mul(df64(q2, 0.0f), b));
  float q3 = r.x / b.x;
  df64 q = quick_two_sum(q1, q2);
  q = df_add(q, df64(q3, 0.0f));
  return df_fix(q);
}

inline df64 df_abs(df64 a) { return a.x < 0.0f ? -a : a; }

inline bool df_lt(df64 a, df64 b) {
  return a.x < b.x || (a.x == b.x && a.y < b.y);
}

// As fmin / fmax: a NaN argument is ignored
inline df64 df_min(df64 a, df64 b) {
  if (isnan(a.x)) return b;
  if (isnan(b.x)) return a;
  return df_lt(b, a) ? b : a;
}

inline df64 df_max(df64 a, df64 b) {
  if (isnan(a.x)) return b;
  if (isnan(b.x)) return a;
  return df_lt(a, b) ? b : a;
}

inline df64 df_from_int(int k) {
  float hi = float(k);
  return df64(hi, float(k - int(hi)));
}

// ============================================================================
// Conversion between the bits of an IEEE double and df64
// ============================================================================
constant ulong kMantissaMask = 0xFFFFFFFFFFFFFul;

inline df64 df_from_bits(ulong bits) {
  const uint biased = uint(bits >> 52) & 0x7FFu;
  const float sgn = (bits >> 63) != 0 ? -1.0f : 1.0f;
  if (biased == 0x7FFu)
    return df64((bits & kMantissaMask) != 0 ? NAN : sgn * INFINITY, 0.0f);
  // Zero, and double subnormals, which are far below the range of float
  if (biased == 0u) return df64(sgn * 0.0f, 0.0f);
  const int e = int(biased) - 1023;
  if (e > 127) return df64(sgn * INFINITY, 0.0f);
  const ulong m = (bits & kMantissaMask) | (1ul << 52);
  // The top 24 bits of the significand are exact in hi; the remaining 29
  // bits are rounded to 24 in lo
  const float hi = ldexp(float(uint(m >> 29)), e - 23);
  const float lo = ldexp(float(uint(m & 0x1FFFFFFFul)), e - 52);
  return df_fix(quick_two_sum(sgn * hi, sgn * lo));
}

// Position of the leading one of a non-zero ulong
inline int leading_bit(ulong v) {
  const uint high = uint(v >> 32);
  return high != 0 ? 63 - int(clz(high)) : 31 - int(clz(uint(v)));
}

inline ulong df_to_bits(df64 a) {
  if (isnan(a.x)) return 0x7FF8000000000000ul;
  a = quick_two_sum(a.x, a.y);
  const uint hb = as_type<uint>(a.x);
  const ulong sign = ulong(hb >> 31) << 63;
  if (isinf(a.x)) return sign | 0x7FF0000000000000ul;
  if (a.x == 0.0f) return sign;

  // |hi| = hm * 2^hexp and |lo| = lm * 2^lexp
  const uint he = (hb >> 23) & 0xFFu;
  ulong hm = hb & 0x7FFFFFu;
  int hexp = -149;
  if (he != 0) {
    hm |= 0x800000u;
    hexp = int(he) - 150;
  }
  const uint lb = as_type<uint>(a.y);
  const uint le = (lb >> 23) & 0xFFu;
  ulong lm = lb & 0x7FFFFFu;
  int lexp = -149;
  if (le != 0) {
    lm |= 0x800000u;
    lexp = int(le) - 150;
  }

  // Exact sum hi + lo as an integer in units of 2^(hexp - kShift). Since
  // |lo| <= ulp(hi) / 2, the bits of lo below 2^(hexp - kShift) are beyond
  // double precision.
  const int kShift = 30;
  ulong v = hm << kShift;
  if (lm != 0) {
    const int sh = lexp - (hexp - kShift);
    ulong l = 0;
    if (sh >= 0)
      l = lm << min(sh, kShift);
    else if (sh > -64)
      l = lm >> (-sh);
    v = ((hb ^ lb) >> 31) == 0 ? v + l : v - l;
  }

  // Round v to a 53-bit significand
  int p = leading_bit(v);
  ulong mant;
  if (p > 52) {
    const int shift = p - 52;
    mant = v >> shift;
    const ulong rem = v & ((1ul << shift) - 1);
    const ulong halfway = 1ul << (shift - 1);
    if (rem > halfway || (rem == halfway && (mant & 1ul) != 0)) mant++;
    if (mant == (1ul << 53)) {
      mant >>= 1;
      p++;
    }
  } else {
    mant = v << (52 - p);
  }
  // Within the range of normal doubles, since hi is a float
  const long biased = long(p + hexp - kShift + 1023);
  return sign | (ulong(biased) << 52) | (mant & kMantissaMask);
}

inline df64 ld(device const ulong* p, uint i) { return df_from_bits(p[i]); }
inline void st(device ulong* p, uint i, df64 v) { p[i] = df_to_bits(v); }

// ============================================================================
// Reductions: each threadgroup writes K partial sums (as doubles) to
// partials[group * K + k]; the host adds them up in double.
// ============================================================================
inline df64 simd_df_sum(df64 v, uint simd_width) {
  for (ushort offset = ushort(simd_width / 2); offset > 0; offset >>= 1) {
    const df64 other =
        df64(simd_shuffle_down(v.x, offset), simd_shuffle_down(v.y, offset));
    v = df_add(v, other);
  }
  return v;
}

#define MAX_SIMDGROUPS 32

template <int K>
inline void threadgroup_reduce_store(thread df64* v,
                                     threadgroup df64* scratch,
                                     device ulong* partials, uint group,
                                     uint lane, uint simd_id, uint n_simd,
                                     uint simd_width) {
  for (int k = 0; k < K; k++) v[k] = simd_df_sum(v[k], simd_width);
  if (lane == 0)
    for (int k = 0; k < K; k++) scratch[simd_id * K + k] = v[k];
  threadgroup_barrier(mem_flags::mem_threadgroup);
  if (simd_id == 0) {
    for (int k = 0; k < K; k++) {
      df64 t = lane < n_simd ? scratch[lane * K + k] : df64(0.0f);
      v[k] = simd_df_sum(t, simd_width);
    }
    if (lane == 0)
      for (int k = 0; k < K; k++) partials[group * K + k] = df_to_bits(v[k]);
  }
}

#define REDUCTION_ATTRIBUTES                                    \
  uint gid [[thread_position_in_grid]],                         \
      uint grid_size [[threads_per_grid]],                      \
      uint group [[threadgroup_position_in_grid]],              \
      uint lane [[thread_index_in_simdgroup]],                  \
      uint simd_id [[simdgroup_index_in_threadgroup]],          \
      uint n_simd [[simdgroups_per_threadgroup]],               \
      uint simd_width [[threads_per_simdgroup]]

// ============================================================================
// Utility kernels
// ============================================================================
struct FillArgs {
  uint n;
  uint value;
};

kernel void fill_bytes(device uchar* p [[buffer(0)]],
                       constant FillArgs& a [[buffer(1)]],
                       uint gid [[thread_position_in_grid]]) {
  if (gid < a.n) p[gid] = uchar(a.value);
}

// ============================================================================
// BLAS level 1
// ============================================================================
struct AxpyArgs {
  df64 alpha;
  uint n;
};

// y = alpha * x + y
kernel void blas_axpy(device const ulong* x [[buffer(0)]],
                      device ulong* y [[buffer(1)]],
                      constant AxpyArgs& a [[buffer(2)]],
                      uint gid [[thread_position_in_grid]]) {
  if (gid < a.n) st(y, gid, df_fma(a.alpha, ld(x, gid), ld(y, gid)));
}

// x = alpha * x
kernel void blas_scal(device ulong* x [[buffer(0)]],
                      constant AxpyArgs& a [[buffer(1)]],
                      uint gid [[thread_position_in_grid]]) {
  if (gid < a.n) st(x, gid, df_mul(a.alpha, ld(x, gid)));
}

struct DotArgs {
  uint n;
};

// Partial sums of x . y (x . x for a norm)
kernel void blas_dot_partials(device const ulong* x [[buffer(0)]],
                              device const ulong* y [[buffer(1)]],
                              device ulong* partials [[buffer(2)]],
                              constant DotArgs& a [[buffer(3)]],
                              REDUCTION_ATTRIBUTES) {
  threadgroup df64 scratch[MAX_SIMDGROUPS];
  df64 sum[1] = {df64(0.0f)};
  for (uint i = gid; i < a.n; i += grid_size)
    sum[0] = df_fma(ld(x, i), ld(y, i), sum[0]);
  threadgroup_reduce_store<1>(sum, scratch, partials, group, lane, simd_id,
                              n_simd, simd_width);
}

// ============================================================================
// Sparse matrix-vector product y = A * x, with A in CSR format. The values of
// A are converted to df64 once, when the matrix is created. Rows are split
// by length when the matrix is created: short rows get one thread each, long
// rows one SIMD-group each, so that a few dense rows do not leave one thread
// with most of the work.
// ============================================================================
struct SpmvArgs {
  uint n_rows;  // Rows in the list
};

// Graded unroll: four independent df64 accumulators, so the dependency
// chain through df_fma (several dependent float ops each) is broken into
// four parallel chains; the row loop is unrolled by 4 for the tail.
kernel void spmv_csr_short_rows(device const idx_t* row_ptr [[buffer(0)]],
                                device const idx_t* col_ind [[buffer(1)]],
                                device const df64* values [[buffer(2)]],
                                device const ulong* x [[buffer(3)]],
                                device ulong* y [[buffer(4)]],
                                device const uint* rows [[buffer(5)]],
                                constant SpmvArgs& a [[buffer(6)]],
                                uint gid [[thread_position_in_grid]]) {
  if (gid >= a.n_rows) return;
  const uint row = rows[gid];
  df64 s0 = df64(0.0f), s1 = s0, s2 = s0, s3 = s0;
  const idx_t end = row_ptr[row + 1];
  idx_t k = row_ptr[row];
  for (; k + 4 <= end; k += 4) {
    s0 = df_fma(values[k], ld(x, uint(col_ind[k])), s0);
    s1 = df_fma(values[k + 1], ld(x, uint(col_ind[k + 1])), s1);
    s2 = df_fma(values[k + 2], ld(x, uint(col_ind[k + 2])), s2);
    s3 = df_fma(values[k + 3], ld(x, uint(col_ind[k + 3])), s3);
  }
  for (; k < end; k++) s0 = df_fma(values[k], ld(x, uint(col_ind[k])), s0);
  st(y, row, df_add(df_add(s0, s1), df_add(s2, s3)));
}

// The warp kernel is graded 128/64/32/tail: each lane keeps four independent
// accumulators covering 128 nonzeros per iteration, so long rows do not
// serialize on one df_fma chain.
kernel void spmv_csr_long_rows(device const idx_t* row_ptr [[buffer(0)]],
                               device const idx_t* col_ind [[buffer(1)]],
                               device const df64* values [[buffer(2)]],
                               device const ulong* x [[buffer(3)]],
                               device ulong* y [[buffer(4)]],
                               device const uint* rows [[buffer(5)]],
                               constant SpmvArgs& a [[buffer(6)]],
                               uint gid [[thread_position_in_grid]],
                               uint lane [[thread_index_in_simdgroup]],
                               uint simd_width [[threads_per_simdgroup]]) {
  const uint slot = gid / simd_width;
  // A whole SIMD-group shares the row, so it leaves or stays together
  if (slot >= a.n_rows) return;
  const uint row = rows[slot];
  idx_t k = row_ptr[row];
  idx_t len = row_ptr[row + 1] - k;
  const idx_t l = idx_t(lane);
  df64 a0 = df64(0.0f), a1 = a0, a2 = a0, a3 = a0;
  for (; len >= 128; k += 128, len -= 128) {
    const idx_t b0 = k + l, b1 = b0 + 32, b2 = b0 + 64, b3 = b0 + 96;
    a0 = df_fma(values[b0], ld(x, uint(col_ind[b0])), a0);
    a1 = df_fma(values[b1], ld(x, uint(col_ind[b1])), a1);
    a2 = df_fma(values[b2], ld(x, uint(col_ind[b2])), a2);
    a3 = df_fma(values[b3], ld(x, uint(col_ind[b3])), a3);
  }
  if (len >= 64) {
    const idx_t b0 = k + l, b1 = b0 + 32;
    a0 = df_fma(values[b0], ld(x, uint(col_ind[b0])), a0);
    a1 = df_fma(values[b1], ld(x, uint(col_ind[b1])), a1);
    k += 64; len -= 64;
  }
  if (len >= 32) {
    const idx_t b0 = k + l;
    a0 = df_fma(values[b0], ld(x, uint(col_ind[b0])), a0);
    k += 32; len -= 32;
  }
  if (l < len) {
    const idx_t b0 = k + l;
    a0 = df_fma(values[b0], ld(x, uint(col_ind[b0])), a0);
  }
  const df64 sum = simd_df_sum(df_add(df_add(a0, a1), df_add(a2, a3)), simd_width);
  if (lane == 0) st(y, row, sum);
}

// ============================================================================
// PDHG kernels: the same arithmetic as pdhg.cu
// ============================================================================
struct StepArgs {
  df64 step;
  uint n;
};

// x_new = proj_[l, u](x_old + step * (aty - c))
kernel void update_x(device ulong* x_new [[buffer(0)]],
                     device const ulong* x_old [[buffer(1)]],
                     device const ulong* aty [[buffer(2)]],
                     device const ulong* cost [[buffer(3)]],
                     device const ulong* lower [[buffer(4)]],
                     device const ulong* upper [[buffer(5)]],
                     constant StepArgs& a [[buffer(6)]],
                     uint i [[thread_position_in_grid]]) {
  if (i >= a.n) return;
  const df64 x = df_fma(a.step, df_sub(ld(aty, i), ld(cost, i)), ld(x_old, i));
  st(x_new, i, df_min(df_max(x, ld(lower, i)), ld(upper, i)));
}

kernel void update_y(device ulong* y_new [[buffer(0)]],
                     device const ulong* y_old [[buffer(1)]],
                     device const ulong* ax_old [[buffer(2)]],
                     device const ulong* ax_new [[buffer(3)]],
                     device const ulong* rhs [[buffer(4)]],
                     device const uchar* is_equality [[buffer(5)]],
                     constant StepArgs& a [[buffer(6)]],
                     uint j [[thread_position_in_grid]]) {
  if (j >= a.n) return;
  const df64 residual = df_fma(df64(-2.0f, 0.0f), ld(ax_new, j),
                               df_add(ld(rhs, j), ld(ax_old, j)));
  const df64 update = df_fma(a.step, residual, ld(y_old, j));
  st(y_new, j, is_equality[j] ? update : df_max(df64(0.0f), update));
}

struct AveragesArgs {
  df64 weight;
  uint n_cols;
  uint n_rows;
};

kernel void update_averages(device ulong* x_sum [[buffer(0)]],
                            device ulong* y_sum [[buffer(1)]],
                            device const ulong* x_next [[buffer(2)]],
                            device const ulong* y_next [[buffer(3)]],
                            constant AveragesArgs& a [[buffer(4)]],
                            uint i [[thread_position_in_grid]]) {
  if (i < a.n_cols)
    st(x_sum, i, df_fma(a.weight, ld(x_next, i), ld(x_sum, i)));
  if (i < a.n_rows)
    st(y_sum, i, df_fma(a.weight, ld(y_next, i), ld(y_sum, i)));
}

struct ScaleArgs {
  df64 scale;
  uint n;
};

kernel void scale_vector(device ulong* out [[buffer(0)]],
                         device const ulong* in [[buffer(1)]],
                         constant ScaleArgs& a [[buffer(2)]],
                         uint i [[thread_position_in_grid]]) {
  if (i < a.n) st(out, i, df_mul(ld(in, i), a.scale));
}

// ============================================================================
// Convergence check
// ============================================================================
struct CheckArgs {
  df64 gpu_inf;
  uint n;
  uint has_scale;
  uint use_halpern_slack;
};

// Partials: [primal feasibility squared, dual objective]
kernel void check_primal(device ulong* partials [[buffer(0)]],
                         device const ulong* ax [[buffer(1)]],
                         device const ulong* y [[buffer(2)]],
                         device const ulong* row_lower [[buffer(3)]],
                         device const ulong* row_scale [[buffer(4)]],
                         device const uchar* is_equality [[buffer(5)]],
                         constant CheckArgs& a [[buffer(6)]],
                         REDUCTION_ATTRIBUTES) {
  threadgroup df64 scratch[MAX_SIMDGROUPS * 2];
  df64 sum[2] = {df64(0.0f), df64(0.0f)};
  for (uint i = gid; i < a.n; i += grid_size) {
    const df64 b = ld(row_lower, i);
    if (df_lt(df_abs(b), a.gpu_inf)) sum[1] = df_fma(b, ld(y, i), sum[1]);
    df64 residual = df_sub(ld(ax, i), b);
    if (!is_equality[i]) residual = df_min(df64(0.0f), residual);
    if (a.has_scale) residual = df_mul(residual, ld(row_scale, i));
    sum[0] = df_fma(residual, residual, sum[0]);
  }
  threadgroup_reduce_store<2>(sum, scratch, partials, group, lane, simd_id,
                              n_simd, simd_width);
}

// Partials: [dual feasibility squared, primal objective, dual objective]
// slack_pos is the raw Halpern slack on input when use_halpern_slack is set
kernel void check_dual(device ulong* partials [[buffer(0)]],
                       device ulong* slack_pos [[buffer(1)]],
                       device ulong* slack_neg [[buffer(2)]],
                       device const ulong* aty [[buffer(3)]],
                       device const ulong* x [[buffer(4)]],
                       device const ulong* cost [[buffer(5)]],
                       device const ulong* col_lower [[buffer(6)]],
                       device const ulong* col_upper [[buffer(7)]],
                       device const ulong* col_scale [[buffer(8)]],
                       constant CheckArgs& a [[buffer(9)]],
                       REDUCTION_ATTRIBUTES) {
  threadgroup df64 scratch[MAX_SIMDGROUPS * 3];
  df64 sum[3] = {df64(0.0f), df64(0.0f), df64(0.0f)};
  const df64 zero = df64(0.0f);
  for (uint i = gid; i < a.n; i += grid_size) {
    const df64 c = ld(cost, i);
    const df64 l = ld(col_lower, i);
    const df64 u = ld(col_upper, i);
    const bool has_lower = df_lt(-a.gpu_inf, l);
    const bool has_upper = df_lt(u, a.gpu_inf);
    sum[1] = df_fma(c, ld(x, i), sum[1]);
    const df64 dual_residual = df_sub(c, ld(aty, i));

    df64 s_pos = zero;
    df64 s_neg = zero;
    if (a.use_halpern_slack) {
      const df64 raw_slack = ld(slack_pos, i);
      s_pos = df_max(zero, raw_slack);
      s_neg = df_max(zero, -raw_slack);
    } else {
      if (has_lower) s_pos = df_max(zero, dual_residual);
      if (has_upper) s_neg = df_max(zero, -dual_residual);
    }
    st(slack_pos, i, s_pos);
    st(slack_neg, i, s_neg);

    df64 effective = df_add(df_sub(dual_residual, s_pos), s_neg);
    if (a.has_scale) effective = df_mul(effective, ld(col_scale, i));
    sum[0] = df_fma(effective, effective, sum[0]);
    if (has_lower) sum[2] = df_fma(l, s_pos, sum[2]);
    if (has_upper) sum[2] = df_fma(-u, s_neg, sum[2]);
  }
  threadgroup_reduce_store<3>(sum, scratch, partials, group, lane, simd_id,
                              n_simd, simd_width);
}

// ============================================================================
// Halpern mode. The step size is read from device memory, so that a recorded
// graph picks up its current value.
// ============================================================================
struct CountArgs {
  uint n;
};

// HalpernArgs extends CountArgs with the blend inputs, so the anchor blend
// can be fused into the primal/dual half-steps (one launch per half-step
// instead of a separate halpern_blend pass over both vectors).
struct HalpernArgs {
  uint n;
  df64 rho;
  df64 one_minus_rho;
  int k_offset;
  int blend;  // 1: also write current = blend(cur, reflected, anchor)
};

// current = w * (rho * reflected + (1 - rho) * current) + (1 - w) * anchor
// with w = k / (k + 1)
inline df64 halpern_blend_df(df64 cur, df64 refl, df64 anchor, int k,
                             df64 rho, df64 one_minus_rho) {
  const df64 w = df_div(df_from_int(k), df_from_int(k + 1));
  const df64 blended = df_add(df_mul(rho, refl), df_mul(one_minus_rho, cur));
  return df_add(df_mul(w, blended),
                df_mul(df_sub(df64(1.0f, 0.0f), w), anchor));
}

inline df64 halpern_primal_temp(device const ulong* current,
                                device const ulong* dual_product,
                                device const ulong* objective, df64 step,
                                uint i) {
  return df_fma(-step, df_sub(ld(objective, i), ld(dual_product, i)),
                ld(current, i));
}

kernel void halpern_primal_minor(device ulong* current [[buffer(0)]],
                                 device ulong* reflected [[buffer(1)]],
                                 device const ulong* dual_product [[buffer(2)]],
                                 device const ulong* objective [[buffer(3)]],
                                 device const ulong* var_lb [[buffer(4)]],
                                 device const ulong* var_ub [[buffer(5)]],
                                 device const ulong* step_size [[buffer(6)]],
                                 device const ulong* anchor [[buffer(7)]],
                                 device const int* halpern_iteration [[buffer(8)]],
                                 constant HalpernArgs& a [[buffer(9)]],
                                 uint i [[thread_position_in_grid]]) {
  if (i >= a.n) return;
  const df64 step = ld(step_size, 0);
  const df64 cur = ld(current, i);
  const df64 temp =
      halpern_primal_temp(current, dual_product, objective, step, i);
  const df64 proj = df_max(ld(var_lb, i), df_min(temp, ld(var_ub, i)));
  const df64 refl = df_fma(df64(2.0f, 0.0f), proj, -cur);
  st(reflected, i, refl);
  if (a.blend)
    st(current, i,
       halpern_blend_df(cur, refl, ld(anchor, i),
                        halpern_iteration[0] + a.k_offset, a.rho,
                        a.one_minus_rho));
}

kernel void halpern_primal_major(device ulong* current [[buffer(0)]],
                                 device ulong* pdhg [[buffer(1)]],
                                 device ulong* reflected [[buffer(2)]],
                                 device const ulong* dual_product [[buffer(3)]],
                                 device const ulong* objective [[buffer(4)]],
                                 device const ulong* var_lb [[buffer(5)]],
                                 device const ulong* var_ub [[buffer(6)]],
                                 device const ulong* step_size [[buffer(7)]],
                                 device ulong* dual_slack [[buffer(8)]],
                                 device const ulong* anchor [[buffer(9)]],
                                 device const int* halpern_iteration [[buffer(10)]],
                                 constant HalpernArgs& a [[buffer(11)]],
                                 uint i [[thread_position_in_grid]]) {
  if (i >= a.n) return;
  const df64 step = ld(step_size, 0);
  const df64 inv_step = df_div(df64(1.0f, 0.0f), step);
  const df64 cur = ld(current, i);
  const df64 temp =
      halpern_primal_temp(current, dual_product, objective, step, i);
  const df64 proj = df_max(ld(var_lb, i), df_min(temp, ld(var_ub, i)));
  st(pdhg, i, proj);
  st(dual_slack, i, df_mul(df_sub(proj, temp), inv_step));
  const df64 refl = df_fma(df64(2.0f, 0.0f), proj, -cur);
  st(reflected, i, refl);
  if (a.blend)
    st(current, i,
       halpern_blend_df(cur, refl, ld(anchor, i),
                        halpern_iteration[0] + a.k_offset, a.rho,
                        a.one_minus_rho));
}

inline df64 halpern_dual_pdhg(device const ulong* current,
                              device const ulong* primal_product,
                              device const ulong* rhs,
                              device const uchar* is_equality, df64 step,
                              uint i) {
  const df64 update = df_fma(step, df_sub(ld(rhs, i), ld(primal_product, i)),
                             ld(current, i));
  return is_equality[i] ? update : df_max(df64(0.0f), update);
}

kernel void halpern_dual_minor(device ulong* current [[buffer(0)]],
                               device ulong* reflected [[buffer(1)]],
                               device const ulong* primal_product [[buffer(2)]],
                               device const ulong* rhs [[buffer(3)]],
                               device const uchar* is_equality [[buffer(4)]],
                               device const ulong* step_size [[buffer(5)]],
                               device const ulong* anchor [[buffer(6)]],
                               device const int* halpern_iteration [[buffer(7)]],
                               constant HalpernArgs& a [[buffer(8)]],
                               uint i [[thread_position_in_grid]]) {
  if (i >= a.n) return;
  const df64 cur = ld(current, i);
  const df64 pdhg = halpern_dual_pdhg(current, primal_product, rhs,
                                      is_equality, ld(step_size, 0), i);
  const df64 refl = df_fma(df64(2.0f, 0.0f), pdhg, -cur);
  st(reflected, i, refl);
  if (a.blend)
    st(current, i,
       halpern_blend_df(cur, refl, ld(anchor, i),
                        halpern_iteration[0] + a.k_offset, a.rho,
                        a.one_minus_rho));
}

kernel void halpern_dual_major(device ulong* current [[buffer(0)]],
                               device ulong* pdhg_out [[buffer(1)]],
                               device ulong* reflected [[buffer(2)]],
                               device const ulong* primal_product [[buffer(3)]],
                               device const ulong* rhs [[buffer(4)]],
                               device const uchar* is_equality [[buffer(5)]],
                               device const ulong* step_size [[buffer(6)]],
                               device const ulong* anchor [[buffer(7)]],
                               device const int* halpern_iteration [[buffer(8)]],
                               constant HalpernArgs& a [[buffer(9)]],
                               uint i [[thread_position_in_grid]]) {
  if (i >= a.n) return;
  const df64 cur = ld(current, i);
  const df64 pdhg = halpern_dual_pdhg(current, primal_product, rhs,
                                      is_equality, ld(step_size, 0), i);
  st(pdhg_out, i, pdhg);
  const df64 refl = df_fma(df64(2.0f, 0.0f), pdhg, -cur);
  st(reflected, i, refl);
  if (a.blend)
    st(current, i,
       halpern_blend_df(cur, refl, ld(anchor, i),
                        halpern_iteration[0] + a.k_offset, a.rho,
                        a.one_minus_rho));
}

struct BlendArgs {
  df64 rho;
  df64 one_minus_rho;
  int k_offset;
  uint n;
};

// current = w * (rho * reflected + (1 - rho) * current) + (1 - w) * initial
// with w = k / (k + 1)
kernel void halpern_blend(device ulong* current [[buffer(0)]],
                          device const ulong* reflected [[buffer(1)]],
                          device const ulong* initial [[buffer(2)]],
                          device const int* halpern_iteration [[buffer(3)]],
                          constant BlendArgs& a [[buffer(4)]],
                          uint i [[thread_position_in_grid]]) {
  if (i >= a.n) return;
  const int k = halpern_iteration[0] + a.k_offset;
  const df64 weight = df_div(df_from_int(k), df_from_int(k + 1));
  const df64 one_minus_weight = df_sub(df64(1.0f, 0.0f), weight);
  const df64 blended = df_add(df_mul(a.rho, ld(reflected, i)),
                              df_mul(a.one_minus_rho, ld(current, i)));
  st(current, i, df_add(df_mul(weight, blended),
                        df_mul(one_minus_weight, ld(initial, i))));
}
