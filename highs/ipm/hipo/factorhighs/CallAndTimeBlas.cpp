#include "CallAndTimeBlas.h"

#include "DataCollector.h"
#include "DenseFact.h"
#include "FactorHighsSettings.h"
#include "HighsExternalApi.h"
#include "Timing.h"
#include "ipm/hipo/auxiliary/Auxiliary.h"

#ifdef HIPO_BLAS_CHECK
#include <immintrin.h>

#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#endif

namespace hipo {

// macros to interface with CBlas
#define TRANS(x) (x) == 'N' ? CblasNoTrans : CblasTrans
#define UPLO(x) (x) == 'U' ? CblasUpper : CblasLower
#define DIAG(x) (x) == 'N' ? CblasNonUnit : CblasUnit
#define SIDE(x) (x) == 'L' ? CblasLeft : CblasRight

#ifdef HIPO_BLAS_CHECK
// DEBUG (temporary): each BLAS call goes through hipo_check_call
// (BlasCheck.asm), which reports the registers that the call did not preserve,
// although the Windows x64 calling convention requires it. The kGuard doubles
// after the output are also compared before and after the call, to detect
// writes past it; another thread writing there gives a false report, so run
// with one thread for this part. Reports go to stderr, at most kMaxReports of
// them.

extern "C" void hipo_check_call(void (*thunk)(void*), void* ctx,
                                std::uint64_t* out,
                                const std::uint64_t* sentinels);

namespace {

const int kGuard = 8;
const int kMaxReports = 100;
const char* const kRegName[18] = {"xmm6",  "xmm7",  "xmm8",  "xmm9",  "xmm10",
                                  "xmm11", "xmm12", "xmm13", "xmm14", "xmm15",
                                  "rbx",   "rbp",   "rsi",   "rdi",   "r12",
                                  "r13",   "r14",   "r15"};

// values loaded into the registers before each call: [0..19] xmm6-xmm15, two
// qwords each, [20..27] the general registers
const std::uint64_t* sentinels() {
  static const struct Values {
    std::uint64_t v[28];
    Values() {
      for (int r = 0; r < 10; ++r) {
        v[2 * r] = 0x5EAD5EAD00000A00ull + 6 + r;
        v[2 * r + 1] = 0x5EAD5EAD00000B00ull + 6 + r;
      }
      for (int g = 0; g < 8; ++g) v[20 + g] = 0x5EAD5EAD00000C00ull + g;
    }
  } values;
  return values.v;
}

// guard: the kGuard doubles after the output, or nullptr if there is no output
void checkedCall(void (*thunk)(void*), void* ctx, const double* guard,
                 const char* call) {
  static std::atomic<int> reports{0};
  static std::atomic<bool> announced{false};
  if (!announced.exchange(true))
    std::fprintf(stderr, "HIPO BLAS CHECK: active\n");

  double guard_before[kGuard];
  if (guard) std::memcpy(guard_before, guard, sizeof(guard_before));

  std::uint64_t out[29] = {};
  const unsigned mxcsr = _mm_getcsr();
  hipo_check_call(thunk, ctx, out, sentinels());

  const std::uint64_t* s = sentinels();
  std::string issues;
  for (int r = 0; r < 10; ++r)
    if (out[2 * r] != s[2 * r] || out[2 * r + 1] != s[2 * r + 1])
      issues += std::string(" ") + kRegName[r];
  for (int g = 0; g < 8; ++g)
    if (out[20 + g] != s[20 + g]) issues += std::string(" ") + kRegName[10 + g];
  // only the control bits must be preserved, the status flags (0-5) may change
  if ((static_cast<unsigned>(out[28]) ^ mxcsr) & 0xFFC0u) issues += " mxcsr";
  if (guard && std::memcmp(guard_before, guard, sizeof(guard_before)) != 0)
    issues += " memory-after-output";

  if (!issues.empty() && reports.fetch_add(1) < kMaxReports)
    std::fprintf(stderr, "HIPO BLAS CHECK %s:%s\n", call, issues.c_str());
}

// end of a strided vector of length len, or of an m x n matrix with leading
// dimension ld; nullptr if empty
const double* vectorEnd(const double* x, Int len, Int inc) {
  if (len <= 0) return nullptr;
  return x + 1 + (Int64)(len - 1) * (inc < 0 ? -inc : inc);
}
const double* matrixEnd(const double* x, Int m, Int n, Int ld) {
  if (m <= 0 || n <= 0) return nullptr;
  return x + (Int64)ld * (n - 1) + m;
}

struct GemvCall {
  CBLAS_TRANSPOSE trans;
  Int m, n;
  double alpha;
  const double* A;
  Int lda;
  const double* x;
  Int incx;
  double beta;
  double* y;
  Int incy;
};
void gemvThunk(void* p) {
  const GemvCall& c = *static_cast<const GemvCall*>(p);
  HighsExtras::blas::dgemv(CblasColMajor, c.trans, c.m, c.n, c.alpha, c.A,
                           c.lda, c.x, c.incx, c.beta, c.y, c.incy);
}

struct TrsvCall {
  CBLAS_UPLO uplo;
  CBLAS_TRANSPOSE trans;
  CBLAS_DIAG diag;
  Int n;
  const double* A;
  Int lda;
  double* x;
  Int incx;
};
void trsvThunk(void* p) {
  const TrsvCall& c = *static_cast<const TrsvCall*>(p);
  HighsExtras::blas::dtrsv(CblasColMajor, c.uplo, c.trans, c.diag, c.n, c.A,
                           c.lda, c.x, c.incx);
}

struct GemmCall {
  CBLAS_TRANSPOSE ta, tb;
  Int m, n, k;
  double alpha;
  const double* A;
  Int lda;
  const double* B;
  Int ldb;
  double beta;
  double* C;
  Int ldc;
};
void gemmThunk(void* p) {
  const GemmCall& c = *static_cast<const GemmCall*>(p);
  HighsExtras::blas::dgemm(CblasColMajor, c.ta, c.tb, c.m, c.n, c.k, c.alpha,
                           c.A, c.lda, c.B, c.ldb, c.beta, c.C, c.ldc);
}

struct TrsmCall {
  CBLAS_SIDE side;
  CBLAS_UPLO uplo;
  CBLAS_TRANSPOSE trans;
  CBLAS_DIAG diag;
  Int m, n;
  double alpha;
  const double* A;
  Int lda;
  double* B;
  Int ldb;
};
void trsmThunk(void* p) {
  const TrsmCall& c = *static_cast<const TrsmCall*>(p);
  HighsExtras::blas::dtrsm(CblasColMajor, c.side, c.uplo, c.trans, c.diag, c.m,
                           c.n, c.alpha, c.A, c.lda, c.B, c.ldb);
}

}  // namespace
#endif

// level 2

void callAndTime_dgemv(char trans, Int m, Int n, double alpha, const double* A,
                       Int lda, const double* x, Int incx, double beta,
                       double* y, Int incy, DataCollector& data) {
  HIPO_CLOCK_CREATE_3;
#ifdef HIPO_BLAS_CHECK
  GemvCall c{TRANS(trans), m, n, alpha, A, lda, x, incx, beta, y, incy};
  char call[160];
  std::snprintf(
      call, sizeof(call),
      "dgemv(trans %c, m %d, n %d, lda %d, incx %d, beta %g, incy %d)", trans,
      (int)m, (int)n, (int)lda, (int)incx, beta, (int)incy);
  checkedCall(gemvThunk, &c, vectorEnd(y, trans == 'N' ? m : n, incy), call);
#else
  HighsExtras::blas::dgemv(CblasColMajor, TRANS(trans), m, n, alpha, A, lda, x,
                           incx, beta, y, incy);
#endif
  HIPO_CLOCK_STOP(3, data, kTimeBlas_gemv);
}

void callAndTime_dtrsv(char uplo, char trans, char diag, Int n, const double* A,
                       Int lda, double* x, Int incx, DataCollector& data) {
  HIPO_CLOCK_CREATE_3;
#ifdef HIPO_BLAS_CHECK
  TrsvCall c{UPLO(uplo), TRANS(trans), DIAG(diag), n, A, lda, x, incx};
  char call[160];
  std::snprintf(call, sizeof(call),
                "dtrsv(uplo %c, trans %c, diag %c, n %d, lda %d, incx %d)",
                uplo, trans, diag, (int)n, (int)lda, (int)incx);
  checkedCall(trsvThunk, &c, vectorEnd(x, n, incx), call);
#else
  HighsExtras::blas::dtrsv(CblasColMajor, UPLO(uplo), TRANS(trans), DIAG(diag),
                           n, A, lda, x, incx);
#endif
  HIPO_CLOCK_STOP(3, data, kTimeBlas_trsv);
}

// level 3

void callAndTime_dgemm(char transa, char transb, Int m, Int n, Int k,
                       double alpha, const double* A, Int lda, const double* B,
                       Int ldb, double beta, double* C, Int ldc,
                       DataCollector& data) {
  HIPO_CLOCK_CREATE_3;
#ifdef HIPO_BLAS_CHECK
  GemmCall c{TRANS(transa), TRANS(transb), m, n,  k, alpha, A, lda, B,
             ldb,           beta,          C, ldc};
  char call[160];
  std::snprintf(call, sizeof(call),
                "dgemm(transa %c, transb %c, m %d, n %d, k %d, lda %d, ldb %d, "
                "beta %g, ldc %d)",
                transa, transb, (int)m, (int)n, (int)k, (int)lda, (int)ldb,
                beta, (int)ldc);
  checkedCall(gemmThunk, &c, matrixEnd(C, m, n, ldc), call);
#else
  HighsExtras::blas::dgemm(CblasColMajor, TRANS(transa), TRANS(transb), m, n, k,
                           alpha, A, lda, B, ldb, beta, C, ldc);
#endif
  HIPO_CLOCK_STOP(3, data, kTimeBlas_gemm);
}

void callAndTime_dtrsm(char side, char uplo, char trans, char diag, Int m,
                       Int n, double alpha, const double* A, Int lda, double* B,
                       Int ldb, DataCollector& data) {
  HIPO_CLOCK_CREATE_3;
#ifdef HIPO_BLAS_CHECK
  TrsmCall c{SIDE(side), UPLO(uplo), TRANS(trans), DIAG(diag), m,  n,
             alpha,      A,          lda,          B,          ldb};
  char call[160];
  std::snprintf(
      call, sizeof(call),
      "dtrsm(side %c, uplo %c, trans %c, diag %c, m %d, n %d, lda %d, "
      "ldb %d)",
      side, uplo, trans, diag, (int)m, (int)n, (int)lda, (int)ldb);
  checkedCall(trsmThunk, &c, matrixEnd(B, m, n, ldb), call);
#else
  HighsExtras::blas::dtrsm(CblasColMajor, SIDE(side), UPLO(uplo), TRANS(trans),
                           DIAG(diag), m, n, alpha, A, lda, B, ldb);
#endif
  HIPO_CLOCK_STOP(3, data, kTimeBlas_trsm);
}

}  // namespace hipo
