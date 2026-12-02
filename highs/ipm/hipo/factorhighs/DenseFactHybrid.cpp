#include <algorithm>

#include "CallAndTimeBlas.h"
#include "DataCollector.h"
#include "DenseFact.h"
#include "DgemmParallel.h"
#include "ReturnValues.h"
#include "ScratchArena.h"
#include "Swaps.h"
#include "ipm/hipo/auxiliary/Auxiliary.h"

namespace hipo {

// Factorisation with "hybrid formats".

Int denseFactFH(char format, Int n, Int k, double* A, double* B,
                const Int* pivot_sign, const double* static_reg, double thresh,
                double* totalreg, double* unreg_pivots, Int* swaps,
                double* pivot_2x2, ScratchArena& scratch, DataCollector& data,
                const FHoptions& options) {
  // ===========================================================================
  // Partial blocked factorisation
  // Matrix A is in format FH
  // Matrix B is in format FP, if format == 'P'
  //                       FH, if format == 'H'
  // BLAS calls: daxpy, dgemm, dtrsm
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

  // buffer for full-format of block of columns of Schur complement
  std::vector<double> schur_buf;
  if (format == 'P') schur_buf.resize(ns * nb);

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
    double max_in_R = -1.0;
    if (jb == 1) {
      for (Int64 i = 0; i < M * jb; ++i)
        max_in_R = std::max(max_in_R, std::abs(R[i]));
    }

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
      // swap columns in R
      applySwaps(swaps_current, M, jb, R);

      // unswap regularisation and pivots, to keep them with original ordering
      permuteWithSwaps(regul_current, swaps_current, jb, true);
      permuteWithSwaps(unreg_pivots_current, swaps_current, jb, true);
    }

    if (M > 0) {
      // ===========================================================================
      // SOLVE COLUMNS
      // ===========================================================================
      // solve block R with D
      // with jb = 1, D is unit triangular of size 1 and the solve does nothing
      if (jb > 1)
        callAndTime_dtrsm('L', 'U', 'T', 'U', jb, M, 1.0, D, jb, R, jb, data);

      // make copy of partially solved columns
      std::copy_n(R, (Int64)jb * M, T.data());

      // solve block R with pivots
      Int step = 1;
      for (Int col = 0; col < jb; col += step) {
        if (pivot_2x2_current[col] == 0.0) {
          // 1x1 pivots
          step = 1;
          const double d = D[col + jb * col];
          for (Int i = 0; i < M; ++i) R[col + (Int64)i * jb] *= d;
        } else {
          // 2x2 pivots
          step = 2;

          // columns affected
          double* c1 = &R[col];
          double* c2 = &R[col + 1];

          // inverse of 2x2 pivot
          double i_d1 = D[col + jb * col];
          double i_d2 = D[col + 1 + jb * (col + 1)];
          double i_off = pivot_2x2_current[col];

          // copy of original col1, fully written before being read
          ScratchBuffer<double> c1_temp(scratch, M);
          for (Int i = 0; i < M; ++i) c1_temp[i] = c1[(Int64)i * jb];

          // solve col and col+1
          for (Int i = 0; i < M; ++i) c1[(Int64)i * jb] *= i_d1;
          callAndTime_daxpy(M, i_off, c2, jb, c1, jb, data);
          for (Int i = 0; i < M; ++i) c2[(Int64)i * jb] *= i_d2;
          callAndTime_daxpy(M, i_off, c1_temp.data(), 1, c2, jb, data);
        }
      }

      // check entries of L
      /*double max_in_R = -1.0;
      for (Int64 i = 0; i < M * jb; ++i) {
        max_in_R = std::max(max_in_R, std::abs(R[i]));
      }
      if (max_in_R > 1e8) printf("%.1e, %5d %5d\n", max_in_R, jb, M);*/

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
          dgemmParallel(P, Rjj, Q, col_jj, jb, row_jj, nb, 1.0, data);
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

        // go through blocks of columns of the Schur complement
        for (Int sb = 0; sb < s_blocks; ++sb) {
          // number of rows of the block
          const Int nrow = ns - nb * sb;

          // number of columns of the block
          const Int ncol = std::min(nb, nrow);

          const double* P = &T[offset];
          double* Q = format == 'P' ? schur_buf.data() : &B[B_offset];
          const double* Rjj = &R[offset];

          // beta is 0 to avoid initialising schur_buf if format=='P'
          double beta = format == 'P' ? 0.0 : 1.0;

          // perform gemm (potentially) in parallel
          if (options.parallel_node)
            dgemmParallel(P, Rjj, Q, ncol, jb, nrow, nb, beta, data);
          else
            callAndTime_dgemm('T', 'N', ncol, nrow, jb, -1.0, P, jb, Rjj, jb,
                              beta, Q, ncol, data);

          if (format == 'P') {
            // schur_buf contains Schur complement in hybrid format (with full
            // diagonal blocks). Store it by columns in B (with full diagonal
            // blocks).
            for (Int buf_row = 0; buf_row < nrow; ++buf_row) {
              const Int N = ncol;
              callAndTime_daxpy(N, 1.0, &schur_buf[buf_row * ncol], 1,
                                &B[B_offset + buf_row], nrow, data);
            }
          }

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
