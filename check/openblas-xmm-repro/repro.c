/*
 * Reproducer: on Windows x64, cblas_dgemm of OpenBLAS (clang-cl build,
 * DYNAMIC_ARCH, AVX512 cores such as SkylakeX or Cooperlake) does not preserve
 * xmm6-xmm15, which the Windows x64 calling convention requires a callee to
 * preserve. A caller compiled by MSVC with optimisation keeps live values in
 * these registers across the call, and gets them back corrupted.
 *
 * Each dgemm call goes through check_call (check_call.asm), which loads known
 * values into the registers that must be preserved, calls dgemm, and records
 * what the registers hold afterwards. The program sweeps small shapes, prints
 * the calls that did not preserve a register, and returns 1 if there was any.
 *
 * Build (in a Visual Studio x64 developer prompt):
 *   ml64 /nologo /c check_call.asm
 *   cl /nologo /O2 /MD repro.c check_call.obj openblas.lib
 * Run with OPENBLAS_CORETYPE=Haswell to compare with the AVX2 kernels.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

/* declared here, so that no OpenBLAS header is needed */
enum CBLAS_ORDER { CblasRowMajor = 101, CblasColMajor = 102 };
enum CBLAS_TRANSPOSE { CblasNoTrans = 111, CblasTrans = 112 };
void cblas_dgemm(enum CBLAS_ORDER order, enum CBLAS_TRANSPOSE transa,
                 enum CBLAS_TRANSPOSE transb, int m, int n, int k, double alpha,
                 const double* A, int lda, const double* B, int ldb,
                 double beta, double* C, int ldc);
char* openblas_get_config(void);
char* openblas_get_corename(void);

void check_call(void (*thunk)(void*), void* ctx, uint64_t* out,
                const uint64_t* sentinels);

typedef struct {
  enum CBLAS_TRANSPOSE transa;
  int m, n, k;
  double alpha;
  const double* A;
  int lda;
  const double* B;
  int ldb;
  double beta;
  double* C;
  int ldc;
} Gemm;

/* only forwards the call, so it has no reason to use xmm6-xmm15 itself */
static void gemm_thunk(void* p) {
  const Gemm* g = (const Gemm*)p;
  cblas_dgemm(CblasColMajor, g->transa, CblasNoTrans, g->m, g->n, g->k,
              g->alpha, g->A, g->lda, g->B, g->ldb, g->beta, g->C, g->ldc);
}

static const char* const reg_name[18] = {
    "xmm6",  "xmm7",  "xmm8",  "xmm9",  "xmm10", "xmm11",
    "xmm12", "xmm13", "xmm14", "xmm15", "rbx",   "rbp",
    "rsi",   "rdi",   "r12",   "r13",   "r14",   "r15"};

#define MAX_DIM 64

int main(void) {
  uint64_t sentinels[28];
  for (int r = 0; r < 10; ++r) {
    sentinels[2 * r] = 0x5EAD5EAD00000A00ull + 6 + r;
    sentinels[2 * r + 1] = 0x5EAD5EAD00000B00ull + 6 + r;
  }
  for (int g = 0; g < 8; ++g) sentinels[20 + g] = 0x5EAD5EAD00000C00ull + g;

  printf("OpenBLAS config: %s\n", openblas_get_config());
  printf("OpenBLAS core:   %s\n", openblas_get_corename());

  double* A = (double*)malloc(sizeof(double) * MAX_DIM * MAX_DIM);
  double* B = (double*)malloc(sizeof(double) * MAX_DIM * MAX_DIM);
  double* C = (double*)malloc(sizeof(double) * MAX_DIM * MAX_DIM);
  if (!A || !B || !C) return 2;

  int calls = 0, bad_calls = 0;
  unsigned bad_regs = 0; /* union over all calls, bit i for reg_name[i] */

  /* C (m x n) = C - op(A) * B, with op(A) k x m transposed (A stored k x m),
     or m x k (A stored m x k); B stored k x n; leading dimensions as small as
     possible, as in HiPO. n is m (square, as in the reported calls) or not. */
  for (int t = 0; t < 2; ++t) {
    const enum CBLAS_TRANSPOSE transa = t == 0 ? CblasTrans : CblasNoTrans;
    for (int m = 1; m <= 48; ++m) {
      const int ns[3] = {m, m / 2 + 1, m + 7};
      for (int in = 0; in < 3; ++in) {
        const int n = ns[in];
        for (int k = 1; k <= 32; ++k) {
          for (int i = 0; i < MAX_DIM * MAX_DIM; ++i) {
            A[i] = 1.0 + (i % 7) * 0.25;
            B[i] = 2.0 - (i % 5) * 0.125;
            C[i] = 0.5 * (i % 3);
          }
          Gemm g = {transa, m, n,   k, -1.0, A, transa == CblasTrans ? k : m,
                    B,      k, 1.0, C, m};
          uint64_t out[29] = {0};
          check_call(gemm_thunk, &g, out, sentinels);
          ++calls;

          unsigned regs = 0;
          for (int r = 0; r < 10; ++r)
            if (out[2 * r] != sentinels[2 * r] ||
                out[2 * r + 1] != sentinels[2 * r + 1])
              regs |= 1u << r;
          for (int q = 0; q < 8; ++q)
            if (out[20 + q] != sentinels[20 + q]) regs |= 1u << (10 + q);
          if (!regs) continue;

          if (bad_calls < 30) {
            printf(
                "dgemm(transa %c, transb N, m %d, n %d, k %d, lda %d, "
                "ldb %d, beta 1, ldc %d): changed",
                transa == CblasTrans ? 'T' : 'N', m, n, k, g.lda, g.ldb, g.ldc);
            for (int r = 0; r < 18; ++r)
              if (regs & (1u << r)) printf(" %s", reg_name[r]);
            printf("\n");
          }
          ++bad_calls;
          bad_regs |= regs;
        }
      }
    }
  }

  printf("%d of %d dgemm calls did not preserve registers", bad_calls, calls);
  if (bad_regs) {
    printf(":");
    for (int r = 0; r < 18; ++r)
      if (bad_regs & (1u << r)) printf(" %s", reg_name[r]);
  }
  printf("\n");

  free(A);
  free(B);
  free(C);
  return bad_calls ? 1 : 0;
}
