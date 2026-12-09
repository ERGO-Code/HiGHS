/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file pdlp/metal/metal_linalg.h
 * @brief Native Apple Metal backend for the HiPDLP GPU path (METAL_GPU=ON).
 *
 * Contributed by Roberto Avanzi <roberto.avanzi@gmail.com>
 * (https://github.com/mocenigo) under the MIT license.
 *
 * C++ interface of the backend.
 *
 * The subset of the CUDA runtime, cuBLAS and cuSPARSE that pdhg.cc uses,
 * mapped onto the gpu* names by pdlp/hipdlp/gpu_backend.hpp. Device
 * vectors of double are stored as double-float; gpuMemcpy converts, chosen
 * from the host pointer's type.
 */
#ifndef PDLP_METAL_METAL_LINALG_H_
#define PDLP_METAL_METAL_LINALG_H_

#include <cstddef>
#include <cstdint>
#include <type_traits>

typedef int metalError_t;
typedef void* metalHandle_t;
struct metalSpMat;
struct metalDnVec;

enum metalMemcpyKind {
  metalMemcpyHostToDevice = 1,
  metalMemcpyDeviceToHost = 2,
  metalMemcpyDeviceToDevice = 3
};

struct metalDeviceProp {
  char name[256];
  size_t totalGlobalMem;
};

// Runtime
metalError_t metalGetDeviceCount(int* count);
metalError_t metalGetDeviceProperties(metalDeviceProp* prop, int device);
const char* metalGetErrorString(metalError_t err);
metalError_t metalGetLastError();
metalError_t metalSynchronize();
metalError_t metalMallocBytes(void** ptr, size_t bytes);
template <typename T>
metalError_t metalMalloc(T** ptr, size_t bytes) {
  return metalMallocBytes((void**)ptr, bytes);
}
metalError_t metalFree(void* ptr);
metalError_t metalMemset(void* ptr, int value, size_t bytes);
metalError_t metalMemcpyBytes(void* dst, const void* src, size_t bytes,
                              int kind, bool df64);
template <typename D, typename S>
metalError_t metalMemcpy(D* dst, const S* src, size_t bytes, int kind) {
  typedef typename std::remove_cv<S>::type HostS;
  typedef typename std::remove_cv<D>::type HostD;
  const bool df64 =
      (kind == metalMemcpyHostToDevice && std::is_same<HostS, double>::value) ||
      (kind == metalMemcpyDeviceToHost && std::is_same<HostD, double>::value);
  return metalMemcpyBytes((void*)dst, (const void*)src, bytes, kind, df64);
}
// Accumulated MTLCommandBuffer GPUEndTime - GPUStartTime, and counts.
void metalStats(double* gpu_seconds, long* command_buffers, long* dispatches);

// BLAS subset (unit stride only; scalars are host pointers, as in cuBLAS)
metalError_t metalDaxpy(metalHandle_t, int n, const double* alpha,
                        const double* x, int incx, double* y, int incy);
metalError_t metalDdot(metalHandle_t, int n, const double* x, int incx,
                       const double* y, int incy, double* result);
metalError_t metalDnrm2(metalHandle_t, int n, const double* x, int incx,
                        double* result);
metalError_t metalDscal(metalHandle_t, int n, const double* alpha, double* x,
                        int incx);

// Sparse subset: CSR y = A x with alpha 1, beta 0 (all pdhg.cc needs). A^T y
// runs on A's column-wise copy, which pdhg.cc already hands over as CSR of A^T.
metalError_t metalCreateCsr(metalSpMat** mat, int64_t rows, int64_t cols,
                            int64_t nnz, void* row_ptr, void* col_ind,
                            void* values, int, int, int, int);
metalError_t metalDestroySpMat(metalSpMat* mat);
metalError_t metalCreateDnVec(metalDnVec** vec, int64_t size, void* values,
                              int);
metalError_t metalSetDnVecValues(metalDnVec* vec, void* values);
metalError_t metalDestroyDnVec(metalDnVec* vec);
metalError_t metalSpMV(metalHandle_t, int op, const void* alpha,
                       metalSpMat* mat, metalDnVec* x, const void* beta,
                       metalDnVec* y, int, int, void*);
metalError_t metalSpMVBufferSize(metalHandle_t, int, const void*, metalSpMat*,
                                 metalDnVec*, const void*, metalDnVec*, int,
                                 int, size_t* size);
metalError_t metalSpMVPreprocess(metalHandle_t, int, const void*, metalSpMat*,
                                 metalDnVec*, const void*, metalDnVec*, int,
                                 int, void*);

// Halpern half-steps with the anchor blend fused in (anchor != nullptr), so
// one PDHG iteration is A^T y, one n-kernel, A x, one m-kernel. With anchor ==
// nullptr they are exactly the kernelHalpern{Primal,Dual}{Minor,Major} steps.
void metalHalpernPrimal(bool major, double* cur, double* pdhg, double* refl,
                        const double* dual_product, const double* obj,
                        const double* lb, const double* ub, const double* step,
                        double* dual_slack, const double* anchor,
                        const int* halpern_iteration, int k_offset, double rho,
                        int n);
void metalHalpernDual(bool major, double* cur, double* pdhg, double* refl,
                      const double* primal_product, const double* rhs,
                      const bool* is_equality, const double* step,
                      const double* anchor, const int* halpern_iteration,
                      int k_offset, double rho, int n);

#endif  // PDLP_METAL_METAL_LINALG_H_
