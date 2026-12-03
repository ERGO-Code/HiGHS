#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "CallAndTimeBlas.h"
#include "DataCollector.h"
#include "DenseFact.h"
#include "DgemmParallel.h"
#include "HighsExternalApi.h"
#include "ReturnValues.h"
#include "ScratchArena.h"
#include "Swaps.h"
#include "ipm/hipo/auxiliary/Auxiliary.h"
#include "parallel/HighsParallel.h"
#include "util/stringutil.h"

namespace hipo {

// Sizes below which dense operations use loops instead of BLAS
struct SmallSizes {
  Int64 schur_work;
  Int trsm_cols;
  Int64 trsm_work;
};

const SmallSizes kSmallSizesDefault{kSmallSchurWork, kSmallTrsmCols,
                                    kSmallTrsmWork};
const SmallSizes kSmallSizesApple{kSmallSchurWorkApple, kSmallTrsmColsApple,
                                  kSmallTrsmWorkApple};

static const SmallSizes& smallSizes() {
  // the provider does not change, so it is checked once
  static const bool apple =
      HighsExtras::blas::getInfo() &&
      is_substring_case(HighsExtras::blas::getInfo()->provider, "apple");
  return apple ? kSmallSizesApple : kSmallSizesDefault;
}

// DEBUG (temporary): the environment variable HIPO_SMALL_KERNELS disables small
// kernels, as a list containing notrsm, nodots, noaxpys, or none for all
struct SmallKernels {
  bool trsm = true;
  bool dots = true;
  bool axpys = true;
};

static const SmallKernels& smallKernels() {
  static const SmallKernels kernels = [] {
    SmallKernels k;
    const char* env = std::getenv("HIPO_SMALL_KERNELS");
    if (env) {
      const std::string v(env);
      const bool none = v.find("none") != std::string::npos;
      k.trsm = !none && v.find("notrsm") == std::string::npos;
      k.dots = !none && v.find("nodots") == std::string::npos;
      k.axpys = !none && v.find("noaxpys") == std::string::npos;
    }
    std::fprintf(stderr, "HIPO_SMALL_KERNELS: trsm %d dots %d axpys %d\n",
                 k.trsm, k.dots, k.axpys);
    return k;
  }();
  return kernels;
}

// As dtrsm('L', 'U', 'T', 'U', jb, M, 1.0, D, jb, R, jb), by forward
// substitution on each row of R
static void solveSmall(Int jb, Int M, const double* D, double* R) {
  for (Int m = 0; m < M; ++m) {
    double* x = &R[(Int64)jb * m];
    for (Int t = 1; t < jb; ++t) {
      const double* d = &D[(Int64)jb * t];
      double s = x[t];
      for (Int q = 0; q < t; ++q) s -= d[q] * x[q];
      x[t] = s;
    }
  }
}

// Both compute Q(r, c) -= sum_t P(c, t) * R(r, t), as dgemm('T', 'N', ncol,
// nrow, jb, -1.0, P, jb, R, jb, 1.0, Q, ncol); P, R, Q are stored by rows.

// One dot product of row c of P and row r of R per entry of Q.
// Pro: no copy, each entry written once. Con: the sum does not vectorise.
static void updateByDots(Int ncol, Int nrow, Int jb, const double* P,
                         const double* R, double* Q) {
  for (Int r = 0; r < nrow; ++r) {
    const double* R_row = &R[(Int64)jb * r];
    double* Q_row = &Q[(Int64)ncol * r];
    for (Int c = 0; c < ncol; ++c) {
      const double* P_row = &P[(Int64)jb * c];
      double dot = 0.0;
      for (Int t = 0; t < jb; ++t) dot += P_row[t] * R_row[t];
      Q_row[c] -= dot;
    }
  }
}

// One axpy per row of Q and pivot t, with column t of P transposed into Pt.
// Pro: vectorises along the row. Con: copies P, rewrites each row jb times.
static void updateByAxpys(Int ncol, Int nrow, Int jb, const double* P,
                          const double* R, double* Q, double* Pt) {
  const double* P_cols = P;
  if (jb > 1) {
    for (Int c = 0; c < ncol; ++c)
      for (Int t = 0; t < jb; ++t)
        Pt[c + (Int64)ncol * t] = P[t + (Int64)jb * c];
    P_cols = Pt;
  }
  for (Int r = 0; r < nrow; ++r) {
    const double* R_row = &R[(Int64)jb * r];
    double* Q_row = &Q[(Int64)ncol * r];
    for (Int t = 0; t < jb; ++t) {
      const double R_rt = R_row[t];
      const double* P_col = &P_cols[(Int64)ncol * t];
      for (Int c = 0; c < ncol; ++c) Q_row[c] -= R_rt * P_col[c];
    }
  }
}

// Factorisation with "hybrid formats".

Int denseFactFH(Int n, Int k, double* A, double* B, const Int* pivot_sign,
                const double* static_reg, double thresh, double* totalreg,
                double* unreg_pivots, Int* swaps, double* pivot_2x2,
                ScratchArena& scratch, DataCollector& data,
                const FHoptions& options) {
  // ===========================================================================
  // Partial blocked factorisation
  // Matrices A and B are in format FH
  // BLAS calls: dgemm, dtrsm
  // ===========================================================================

  HIPO_CLOCK_CREATE_2;

  // check input
  if (n < 0 || k < 0 || !A || (k < n && !B)) return kRetInvalidInput;

  // quick return
  if (n == 0) return kRetOk;

  const Int nb = options.nb;

  // number of blocks of columns
  const Int n_blocks = (k - 1) / nb + 1;

  // size of blocks
  const Int diag_size = nb * nb;
  const Int full_size = nb * nb;

  // Scratch buffers, uninitialised. The buffers are declared before any
  // parallel gemm, so they outlive its tasks.
  // copy of block column, fully written before being read
  ScratchBuffer<double> T(scratch, (Int64)n * std::min(nb, k));
  // copies of pivot signs and static regularisation of a block, which the
  // kernel swaps together with the pivots
  ScratchBuffer<Int> pivot_sign_current(scratch, std::min(nb, k));
  ScratchBuffer<double> static_reg_current(scratch, std::min(nb, k));

  // number of rows/columns in the Schur complement
  const Int ns = n - k;

  // number of blocks in Schur complement
  const Int s_blocks = (ns - 1) / nb + 1;

  // ===========================================================================
  // LOOP OVER BLOCKS
  // ===========================================================================
  for (Int j = 0; j < n_blocks; ++j) {
    // Check every 8 blocks, skipping single-block fronts, to keep it cheap
    if (j % 8 == 1 && options.stopRequested()) return kRetGeneric;

    // j is the index of the block column

    HIPO_CLOCK_START(2);

    // jb is the number of columns
    const Int jb = std::min(nb, k - nb * j);

    // size of current block could be smaller than diag_size and full_size
    const Int this_diag_size = jb * jb;
    const Int this_full_size = nb * jb;

    // diagonal block j
    const Int64 D_pos = diagStart(n, nb, j);
    double* D = &A[D_pos];

    // number of rows left below block j
    const Int M = n - nb * j - jb;

    // block of columns below diagonal block j
    const Int64 R_pos = D_pos + this_diag_size;
    double* R = &A[R_pos];

    // ===========================================================================
    // FACTORISE DIAGONAL BLOCK
    // ===========================================================================
    double* regul_current = &totalreg[j * nb];
    double* unreg_pivots_current = &unreg_pivots[j * nb];
    std::copy_n(&pivot_sign[j * nb], jb, pivot_sign_current.data());
    std::copy_n(&static_reg[j * nb], jb, static_reg_current.data());
    Int* swaps_current = &swaps[j * nb];
    double* pivot_2x2_current = &pivot_2x2[j * nb];
    Int info = denseFactK('U', jb, D, jb, pivot_sign_current.data(),
                          static_reg_current.data(), thresh, regul_current,
                          unreg_pivots_current, swaps_current,
                          pivot_2x2_current, scratch, data, options);
    if (info != 0) return info;

    if (options.pivoting) {
      // unswap regularisation and pivots, to keep them with original ordering
      permuteWithSwaps(regul_current, swaps_current, jb, true);
      permuteWithSwaps(unreg_pivots_current, swaps_current, jb, true);
    }

    if (M > 0) {
      // ===========================================================================
      // SOLVE COLUMNS
      // ===========================================================================
      // Each row of R is processed on its own: swap its columns, solve it with
      // D, copy it into T and solve it with the pivots. So the rows of a large
      // block are split among tasks.

      // with jb = 1, D is unit triangular of size 1 and the solve does nothing;
      // the choice depends on all of R, so that it does not change with the
      // split
      const SmallSizes& small = smallSizes();
      const bool solve_with_D = jb > 1;
      const bool solve_small =
          smallKernels().trsm &&
          (jb <= small.trsm_cols || (Int64)jb * jb * M <= small.trsm_work);

      // scaling of each column by its pivot; 2x2 pivots are scaled by 1 here
      // and solved separately
      ScratchBuffer<double> col_scale(scratch, jb);
      bool has_2x2 = false;
      for (Int col = 0; col < jb;) {
        if (pivot_2x2_current[col] == 0.0) {
          col_scale[col] = D[col + jb * col];
          ++col;
        } else {
          col_scale[col] = 1.0;
          col_scale[col + 1] = 1.0;
          has_2x2 = true;
          col += 2;
        }
      }

      // process rows [first, last) of R
      auto solve_rows = [&](Int first, Int last) {
        const Int rows = last - first;
        double* R_rows = &R[(Int64)jb * first];
        double* T_rows = &T[(Int64)jb * first];

        if (options.pivoting) applySwaps(swaps_current, rows, jb, R_rows);

        if (solve_with_D) {
          if (solve_small)
            solveSmall(jb, rows, D, R_rows);
          else
            callAndTime_dtrsm('L', 'U', 'T', 'U', jb, rows, 1.0, D, jb, R_rows,
                              jb, data);
        }

        // solve with 1x1 pivots
        for (Int i = 0; i < rows; ++i) {
          double* R_row = &R_rows[(Int64)jb * i];
          double* T_row = &T_rows[(Int64)jb * i];
          for (Int col = 0; col < jb; ++col) {
            const double x = R_row[col];
            T_row[col] = x;
            R_row[col] = x * col_scale[col];
          }
        }
        if (!has_2x2) return;

        // solve with 2x2 pivots
        for (Int i = 0; i < rows; ++i) {
          double* R_row = &R_rows[(Int64)jb * i];
          for (Int col = 0; col < jb; ++col) {
            const double i_off = pivot_2x2_current[col];
            if (i_off == 0.0) continue;
            const double i_d1 = D[col + jb * col];
            const double i_d2 = D[col + 1 + jb * (col + 1)];
            const double x1 = R_row[col];
            const double x2 = R_row[col + 1];
            R_row[col] = x1 * i_d1 + i_off * x2;
            R_row[col + 1] = x2 * i_d2 + i_off * x1;
            ++col;
          }
        }
      };

      // split the rows if there is enough work, as in dgemmParallel
      if (options.parallel_node && jb >= nb / 2 &&
          M >= kBlockParallelThreshold * nb)
        highs::parallel::for_each(0, M, solve_rows, kBlockGrainSize * nb);
      else
        solve_rows(0, M);

      // ===========================================================================
      // UPDATE FRONTAL
      // ===========================================================================
      Int64 offset{};

      // go through remaining blocks of columns
      for (Int jj = j + 1; jj < n_blocks; ++jj) {
        // number of columns in block jj
        const Int col_jj = std::min(nb, k - nb * jj);

        // number of rows in block jj
        const Int row_jj = n - nb * jj;

        const double* P = &T[offset];
        double* Q = &A[diagStart(n, nb, jj)];
        const double* Rjj = &R[offset];

        // perform gemm (potentially) in parallel
        if (options.parallel_node)
          dgemmParallel(P, Rjj, Q, col_jj, jb, row_jj, nb, data);
        else
          callAndTime_dgemm('T', 'N', col_jj, row_jj, jb, -1.0, P, jb, Rjj, jb,
                            1.0, Q, col_jj, data);

        offset += jb * col_jj;
      }
      HIPO_CLOCK_STOP(2, data, kTimeDenseFact_main);

      // ===========================================================================
      // UPDATE SCHUR COMPLEMENT
      // ===========================================================================
      HIPO_CLOCK_START(2);
      if (k < n) {
        Int64 B_offset{};

        // small updates use loops: dots if few columns compared to pivots
        const bool by_dots = jb > 1 && ns <= 2 * jb;
        const bool small_update =
            (jb == 1 || (Int64)jb * ns * ns <= smallSizes().schur_work) &&
            (by_dots ? smallKernels().dots : smallKernels().axpys);
        const bool need_Pt = small_update && !by_dots && jb > 1;
        ScratchBuffer<double> Pt(scratch,
                                 need_Pt ? (Int64)jb * std::min(nb, ns) : 0);

        // go through blocks of columns of the Schur complement
        for (Int sb = 0; sb < s_blocks; ++sb) {
          // number of rows of the block
          const Int nrow = ns - nb * sb;

          // number of columns of the block
          const Int ncol = std::min(nb, nrow);

          const double* P = &T[offset];
          double* Q = &B[B_offset];
          const double* Rjj = &R[offset];

          // perform gemm (potentially) in parallel
          if (small_update && by_dots)
            updateByDots(ncol, nrow, jb, P, Rjj, Q);
          else if (small_update)
            updateByAxpys(ncol, nrow, jb, P, Rjj, Q, Pt.data());
          else if (options.parallel_node)
            dgemmParallel(P, Rjj, Q, ncol, jb, nrow, nb, data);
          else
            callAndTime_dgemm('T', 'N', ncol, nrow, jb, -1.0, P, jb, Rjj, jb,
                              1.0, Q, ncol, data);

          B_offset += nrow * ncol;
          offset += jb * ncol;
        }
      }
      HIPO_CLOCK_STOP(2, data, kTimeDenseFact_schur);
    }
  }

  return kRetOk;
}

}  // namespace hipo
