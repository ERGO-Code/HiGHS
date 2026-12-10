#pragma once

// A minimal CUDA-like runtime, BLAS and sparse API on top of Apple Metal, for
// the Metal backend of HiPDLP. gpu_backend.hpp maps the gpu* names onto it.
//
// Only what HiPDLP needs is provided:
//  * Device memory is shared (unified) memory. A device pointer is the CPU
//    address of a Metal buffer, so copies are plain memcpy after the GPU work
//    queued so far has completed.
//  * Work is queued in order on a single command queue. Every copy, memset,
//    free and BLAS reduction waits for the queued work first, so the
//    "asynchronous" copy and memset behave like their synchronous versions.
//  * BLAS and SpMV support unit strides, and SpMV y = A * x only (alpha = 1,
//    beta = 0); other arguments return an error status.
//  * A "graph" records the kernels launched on a capturing stream and replays
//    them, with the pointers and values they were launched with.
//  * Arithmetic is float-float (about 48 bits): see pdhg_kernels.metal.

#include <cstddef>
#include <cstdint>

enum metalError_t {
  metalSuccess = 0,
  metalErrorNoDevice,
  metalErrorMemoryAllocation,
  metalErrorInvalidValue,
  metalErrorLaunchFailure,
  metalErrorCompilation,
  metalErrorStreamCapture,
  metalErrorNotSupported,
};

enum metalMemcpyKind {
  metalMemcpyHostToDevice,
  metalMemcpyDeviceToHost,
  metalMemcpyDeviceToDevice,
};

enum metalStreamCaptureMode { metalStreamCaptureModeGlobal };

enum metalStatus_t {
  METAL_STATUS_SUCCESS = 0,
  METAL_STATUS_NOT_SUPPORTED,
  METAL_STATUS_INVALID_VALUE,
  METAL_STATUS_EXECUTION_FAILED,
};

enum metalSparseOperation_t {
  METAL_OPERATION_NON_TRANSPOSE,
  METAL_OPERATION_TRANSPOSE,
};
enum metalIndexType_t { METAL_INDEX_32I, METAL_INDEX_64I };
enum metalIndexBase_t { METAL_INDEX_BASE_ZERO };
enum metalDataType_t { METAL_R_64F };
enum metalSpMVAlg_t { METAL_SPMV_ALG_DEFAULT, METAL_SPMV_CSR_ALG2 };

struct MetalStream;
struct MetalGraph;
struct MetalBlasContext;
struct MetalSparseContext;
struct MetalSpMat;
struct MetalDnVec;
typedef MetalStream* metalStream_t;
typedef MetalGraph* metalGraph_t;
typedef MetalGraph* metalGraphExec_t;
typedef MetalBlasContext* metalBlasHandle_t;
typedef MetalSparseContext* metalSparseHandle_t;
typedef MetalSpMat* metalSpMatDescr_t;
typedef MetalDnVec* metalDnVecDescr_t;

struct metalDeviceProp {
  char name[256];
  size_t totalGlobalMem;
};

// Runtime
metalError_t metalMallocBytes(void** ptr, size_t size);
template <typename T>
inline metalError_t metalMalloc(T** ptr, size_t size) {
  return metalMallocBytes(reinterpret_cast<void**>(ptr), size);
}
metalError_t metalFree(void* ptr);
metalError_t metalMemcpy(void* dst, const void* src, size_t size,
                         metalMemcpyKind kind);
metalError_t metalMemset(void* ptr, int value, size_t size);
metalError_t metalMemsetAsync(void* ptr, int value, size_t size,
                              metalStream_t stream);
metalError_t metalStreamCreate(metalStream_t* stream);
metalError_t metalStreamDestroy(metalStream_t stream);
metalError_t metalStreamSynchronize(metalStream_t stream);
metalError_t metalDeviceSynchronize();
metalError_t metalGetLastError();
const char* metalGetErrorString(metalError_t error);
metalError_t metalGetDeviceCount(int* count);
metalError_t metalGetDeviceProperties(metalDeviceProp* prop, int device);

// Graphs
metalError_t metalStreamBeginCapture(metalStream_t stream,
                                     metalStreamCaptureMode mode);
metalError_t metalStreamEndCapture(metalStream_t stream, metalGraph_t* graph);
metalError_t metalGraphInstantiate(metalGraphExec_t* exec, metalGraph_t graph,
                                   void* error_node, char* log_buffer,
                                   size_t buffer_size);
metalError_t metalGraphDestroy(metalGraph_t graph);
metalError_t metalGraphLaunch(metalGraphExec_t exec, metalStream_t stream);
metalError_t metalGraphExecDestroy(metalGraphExec_t exec);

// BLAS: the scalars are host pointers
metalStatus_t metalBlasCreate(metalBlasHandle_t* handle);
metalStatus_t metalBlasDestroy(metalBlasHandle_t handle);
metalStatus_t metalBlasSetStream(metalBlasHandle_t handle,
                                 metalStream_t stream);
metalStatus_t metalBlasDdot(metalBlasHandle_t handle, int n, const double* x,
                            int incx, const double* y, int incy,
                            double* result);
metalStatus_t metalBlasDnrm2(metalBlasHandle_t handle, int n, const double* x,
                             int incx, double* result);
metalStatus_t metalBlasDaxpy(metalBlasHandle_t handle, int n,
                             const double* alpha, const double* x, int incx,
                             double* y, int incy);
metalStatus_t metalBlasDscal(metalBlasHandle_t handle, int n,
                             const double* alpha, double* x, int incx);

// Sparse
metalStatus_t metalSparseCreate(metalSparseHandle_t* handle);
metalStatus_t metalSparseDestroy(metalSparseHandle_t handle);
metalStatus_t metalSparseSetStream(metalSparseHandle_t handle,
                                   metalStream_t stream);
metalStatus_t metalSparseCreateCsr(metalSpMatDescr_t* mat, int64_t rows,
                                   int64_t cols, int64_t nnz, void* row_ptr,
                                   void* col_ind, void* values,
                                   metalIndexType_t row_ptr_type,
                                   metalIndexType_t col_ind_type,
                                   metalIndexBase_t base,
                                   metalDataType_t value_type);
metalStatus_t metalSparseDestroySpMat(metalSpMatDescr_t mat);
metalStatus_t metalSparseCreateDnVec(metalDnVecDescr_t* vec, int64_t size,
                                     void* values, metalDataType_t value_type);
metalStatus_t metalSparseDestroyDnVec(metalDnVecDescr_t vec);
metalStatus_t metalSparseDnVecSetValues(metalDnVecDescr_t vec, void* values);
metalStatus_t metalSparseSpMV_bufferSize(
    metalSparseHandle_t handle, metalSparseOperation_t op, const void* alpha,
    metalSpMatDescr_t mat, metalDnVecDescr_t x, const void* beta,
    metalDnVecDescr_t y, metalDataType_t compute_type, metalSpMVAlg_t alg,
    size_t* buffer_size);
metalStatus_t metalSparseSpMV_preprocess(
    metalSparseHandle_t handle, metalSparseOperation_t op, const void* alpha,
    metalSpMatDescr_t mat, metalDnVecDescr_t x, const void* beta,
    metalDnVecDescr_t y, metalDataType_t compute_type, metalSpMVAlg_t alg,
    void* buffer);
metalStatus_t metalSparseSpMV(metalSparseHandle_t handle,
                              metalSparseOperation_t op, const void* alpha,
                              metalSpMatDescr_t mat, metalDnVecDescr_t x,
                              const void* beta, metalDnVecDescr_t y,
                              metalDataType_t compute_type, metalSpMVAlg_t alg,
                              void* buffer);
const char* metalSparseGetErrorString(metalStatus_t status);

// Halpern half-steps with the anchor blend fused in (blend = 1 in the
// kernels), so one PDHG iteration is A^T y, one n-kernel, A x, one m-kernel:
// 4 dispatches instead of 6. Defined in pdhg_metal.mm.
void metalHalpernPrimalFused(bool major, double* current, double* pdhg,
                             double* reflected, const double* dual_product,
                             const double* objective, const double* var_lb,
                             const double* var_ub, const double* step_size,
                             double* dual_slack, const double* anchor,
                             const int* halpern_iteration, int k_offset,
                             double rho, int n, metalStream_t stream);
void metalHalpernDualFused(bool major, double* current, double* pdhg,
                           double* reflected, const double* primal_product,
                           const double* rhs, const bool* is_equality,
                           const double* step_size, const double* anchor,
                           const int* halpern_iteration, int k_offset,
                           double rho, int n, metalStream_t stream);
