// PDHG kernel launchers of the Metal backend of HiPDLP: the counterpart of
// pdhg.cu for CUDA / HIP. The kernels are in pdhg_kernels.metal.

#include <cstdio>
#include <cstdlib>

#include "metal_context.h"
#include "pdhg_kernels.hpp"

using namespace hipdlp_metal;

namespace {

// Same threshold as in pdhg.cu
const double kGpuInf = 1e20;

// The argument structs mirror those of pdhg_kernels.metal
struct StepArgs {
  Df64 step;
  uint32_t n;
};
struct AveragesArgs {
  Df64 weight;
  uint32_t n_cols;
  uint32_t n_rows;
};
struct ScaleArgs {
  Df64 scale;
  uint32_t n;
};
struct CheckArgs {
  Df64 gpu_inf;
  uint32_t n;
  uint32_t has_scale;
  uint32_t use_halpern_slack;
};
struct CountArgs {
  uint32_t n;
};
struct BlendArgs {
  Df64 rho;
  Df64 one_minus_rho;
  int32_t k_offset;
  uint32_t n;
};
struct HalpernArgs {
  uint32_t n;
  Df64 rho;
  Df64 one_minus_rho;
  int32_t k_offset;
  int32_t blend;
};
static_assert(sizeof(StepArgs) == 16, "StepArgs must match the kernels");
static_assert(sizeof(AveragesArgs) == 16, "AveragesArgs must match the kernels");
static_assert(sizeof(ScaleArgs) == 16, "ScaleArgs must match the kernels");
static_assert(sizeof(CheckArgs) == 24, "CheckArgs must match the kernels");
static_assert(sizeof(CountArgs) == 4, "CountArgs must match the kernels");
static_assert(sizeof(BlendArgs) == 24, "BlendArgs must match the kernels");
static_assert(sizeof(HalpernArgs) == 32, "HalpernArgs must match the kernels");

uint32_t count(int n) { return static_cast<uint32_t>(n > 0 ? n : 0); }

// Launches a kernel on n threads: the pointers are bound to buffers 0, 1, ...
// and the arguments to the next one. As in pdhg.cu, a failed launch stops.
template <typename Args, typename... Ptrs>
void launchKernel(const char* kernel, int n, gpuStream_t stream,
                  const Args& args, const Ptrs*... ptrs) {
  if (n <= 0) return;
  MetalContext& context = MetalContext::get();
  std::lock_guard<std::recursive_mutex> lock(context.mutex);
  DispatchBuilder builder(context, kernel, groupsFor(n));
  NSUInteger index = 0;
  const int bind[] = {0, (builder.buffer(index++, ptrs), 0)...};
  (void)bind;
  builder.bytes(index, args).submit(stream);
  GPU_CHECK(metalGetLastError());
}

}  // namespace

extern "C" {

void launchKernelUpdateX_wrapper(double* d_x_new, const double* d_x_old,
                                 const double* d_aty, const double* d_cost,
                                 const double* d_lower, const double* d_upper,
                                 double primal_step, int n_cols,
                                 gpuStream_t stream) {
  launchKernel("update_x", n_cols, stream,
               StepArgs{toDf64(primal_step), count(n_cols)}, d_x_new, d_x_old,
               d_aty, d_cost, d_lower, d_upper);
}

void launchKernelUpdateY_wrapper(double* d_y_new, const double* d_y_old,
                                 const double* d_ax_old, const double* d_ax_new,
                                 const double* d_row_lower,
                                 const bool* d_is_equality, double dual_step,
                                 int n_rows, gpuStream_t stream) {
  launchKernel("update_y", n_rows, stream,
               StepArgs{toDf64(dual_step), count(n_rows)}, d_y_new, d_y_old,
               d_ax_old, d_ax_new, d_row_lower, d_is_equality);
}

void launchKernelUpdateAverages_wrapper(double* d_x_sum, double* d_y_sum,
                                        const double* d_x_current,
                                        const double* d_y_current,
                                        double weight, int n_cols, int n_rows,
                                        gpuStream_t stream) {
  launchKernel("update_averages", std::max(n_cols, n_rows), stream,
               AveragesArgs{toDf64(weight), count(n_cols), count(n_rows)},
               d_x_sum, d_y_sum, d_x_current, d_y_current);
}

void launchKernelScaleVector_wrapper(double* d_out, const double* d_in,
                                     double scale, int n, gpuStream_t stream) {
  launchKernel("scale_vector", n, stream, ScaleArgs{toDf64(scale), count(n)},
               d_out, d_in);
}

// Unlike pdhg.cu, this waits for the GPU: the partial sums are added up on the
// host in double. The caller reads d_results straight away anyway.
void launchCheckConvergenceKernels_wrapper(
    double* d_results, double* d_slack_pos, double* d_slack_neg,
    const double* d_x, const double* d_y, const double* d_ax,
    const double* d_aty, const double* d_col_cost, const double* d_row_lower,
    const double* d_col_lower, const double* d_col_upper,
    const bool* d_is_equality, const double* d_col_scale,
    const double* d_row_scale, int n_cols, int n_rows, bool use_halpern_slack,
    gpuStream_t stream) {
  MetalContext& context = MetalContext::get();
  std::lock_guard<std::recursive_mutex> lock(context.mutex);
  // The results are read on the host, so they cannot be part of a graph
  if (stream != nullptr && stream->capturing)
    GPU_CHECK(metalErrorStreamCapture);
  double primal[2] = {0.0, 0.0};
  double dual[3] = {0.0, 0.0, 0.0};
  const Df64 gpu_inf = toDf64(kGpuInf);

  if (n_rows > 0) {
    const NSUInteger groups = reductionGroupsFor(n_rows);
    CheckArgs args{gpu_inf, count(n_rows), d_row_scale != nullptr, 0};
    DispatchBuilder(context, "check_primal", groups)
        .partials(0)
        .buffer(1, d_ax)
        .buffer(2, d_y)
        .buffer(3, d_row_lower)
        .buffer(4, d_row_scale)
        .buffer(5, d_is_equality)
        .bytes(6, args)
        .submit(stream);
    GPU_CHECK(metalGetLastError());
    GPU_CHECK(sumPartials(context, groups, 2, primal));
  }
  if (n_cols > 0) {
    const NSUInteger groups = reductionGroupsFor(n_cols);
    CheckArgs args{gpu_inf, count(n_cols), d_col_scale != nullptr,
                   use_halpern_slack ? 1u : 0u};
    DispatchBuilder(context, "check_dual", groups)
        .partials(0)
        .buffer(1, d_slack_pos)
        .buffer(2, d_slack_neg)
        .buffer(3, d_aty)
        .buffer(4, d_x)
        .buffer(5, d_col_cost)
        .buffer(6, d_col_lower)
        .buffer(7, d_col_upper)
        .buffer(8, d_col_scale)
        .bytes(9, args)
        .submit(stream);
    GPU_CHECK(metalGetLastError());
    GPU_CHECK(sumPartials(context, groups, 3, dual));
  }
  // Same layout as pdhg.cu
  d_results[0] = primal[0];
  d_results[1] = dual[0];
  d_results[2] = dual[1];
  d_results[3] = primal[1] + dual[2];
}

void launchKernelHalpernPrimalMinor_wrapper(
    const double* d_current_primal, double* d_reflected_primal,
    const double* d_dual_product, const double* d_objective,
    const double* d_var_lb, const double* d_var_ub, const double* d_step_size,
    int n, gpuStream_t stream) {
  const HalpernArgs a{count(n), Df64{0.0f, 0.0f}, Df64{0.0f, 0.0f}, 0, 0};
  launchKernel("halpern_primal_minor", n, stream, a, d_current_primal,
               d_reflected_primal, d_dual_product, d_objective, d_var_lb,
               d_var_ub, d_step_size, static_cast<const double*>(nullptr), static_cast<const int*>(nullptr));
}

void launchKernelHalpernPrimalMajor_wrapper(
    const double* d_current_primal, double* d_pdhg_primal,
    double* d_reflected_primal, const double* d_dual_product,
    const double* d_objective, const double* d_var_lb, const double* d_var_ub,
    const double* d_step_size, int n, double* d_dual_slack,
    gpuStream_t stream) {
  const HalpernArgs a{count(n), Df64{0.0f, 0.0f}, Df64{0.0f, 0.0f}, 0, 0};
  launchKernel("halpern_primal_major", n, stream, a, d_current_primal,
               d_pdhg_primal, d_reflected_primal, d_dual_product, d_objective,
               d_var_lb, d_var_ub, d_step_size, d_dual_slack, static_cast<const double*>(nullptr), static_cast<const int*>(nullptr));
}

void launchKernelHalpernDualMinor_wrapper(const double* d_current_dual,
                                          double* d_reflected_dual,
                                          const double* d_primal_product,
                                          const double* d_rhs,
                                          const bool* d_is_equality,
                                          const double* d_step_size, int n,
                                          gpuStream_t stream) {
  const HalpernArgs a{count(n), Df64{0.0f, 0.0f}, Df64{0.0f, 0.0f}, 0, 0};
  launchKernel("halpern_dual_minor", n, stream, a, d_current_dual,
               d_reflected_dual, d_primal_product, d_rhs, d_is_equality,
               d_step_size, static_cast<const double*>(nullptr), static_cast<const int*>(nullptr));
}

void launchKernelHalpernDualMajor_wrapper(
    const double* d_current_dual, double* d_pdhg_dual, double* d_reflected_dual,
    const double* d_primal_product, const double* d_rhs,
    const bool* d_is_equality, const double* d_step_size, int n,
    gpuStream_t stream) {
  const HalpernArgs a{count(n), Df64{0.0f, 0.0f}, Df64{0.0f, 0.0f}, 0, 0};
  launchKernel("halpern_dual_major", n, stream, a, d_current_dual, d_pdhg_dual,
               d_reflected_dual, d_primal_product, d_rhs, d_is_equality,
               d_step_size, static_cast<const double*>(nullptr), static_cast<const int*>(nullptr));
}

void launchKernelHalpernBlend_wrapper(double* d_current,
                                      const double* d_reflected,
                                      const double* d_initial,
                                      const int* d_halpern_iteration,
                                      int k_offset, double reflection_coeff,
                                      int n, gpuStream_t stream) {
  launchKernel("halpern_blend", n, stream,
               BlendArgs{toDf64(reflection_coeff),
                         toDf64(1.0 - reflection_coeff), k_offset, count(n)},
               d_current, d_reflected, d_initial, d_halpern_iteration);
}

}  // extern "C"

// Fused Halpern half-steps: the anchor blend runs inside the kernel, so a
// step is A^T y, one primal kernel, A x, one dual kernel (4 dispatches).
void metalHalpernPrimalFused(bool major, double* current, double* pdhg,
                             double* reflected, const double* dual_product,
                             const double* objective, const double* var_lb,
                             const double* var_ub, const double* step_size,
                             double* dual_slack, const double* anchor,
                             const int* halpern_iteration, int k_offset,
                             double rho, int n, gpuStream_t stream) {
  const HalpernArgs a{count(n), toDf64(rho), toDf64(1.0 - rho), k_offset, 1};
  if (major)
    launchKernel("halpern_primal_major", n, stream, a, current, pdhg,
                 reflected, dual_product, objective, var_lb, var_ub, step_size,
                 dual_slack, anchor, halpern_iteration);
  else
    launchKernel("halpern_primal_minor", n, stream, a, current, reflected,
                 dual_product, objective, var_lb, var_ub, step_size, anchor,
                 halpern_iteration);
}

void metalHalpernDualFused(bool major, double* current, double* pdhg,
                           double* reflected, const double* primal_product,
                           const double* rhs, const bool* is_equality,
                           const double* step_size, const double* anchor,
                           const int* halpern_iteration, int k_offset,
                           double rho, int n, gpuStream_t stream) {
  const HalpernArgs a{count(n), toDf64(rho), toDf64(1.0 - rho), k_offset, 1};
  if (major)
    launchKernel("halpern_dual_major", n, stream, a, current, pdhg, reflected,
                 primal_product, rhs, is_equality, step_size, anchor,
                 halpern_iteration);
  else
    launchKernel("halpern_dual_minor", n, stream, a, current, reflected,
                 primal_product, rhs, is_equality, step_size, anchor,
                 halpern_iteration);
}
