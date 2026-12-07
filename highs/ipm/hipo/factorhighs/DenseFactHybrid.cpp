#include <algorithm>

#include "DataCollector.h"
#include "DenseFact.h"
#include "DenseKernels.h"
#include "ReturnValues.h"
#include "ScratchArena.h"
#include "Swaps.h"
#include "ipm/hipo/auxiliary/Auxiliary.h"

namespace hipo {

// Factorisation with "hybrid formats".

Int denseFactFH(Int n, Int k, double* A, double* B, const Int* pivot_sign,
                const double* static_reg, double thresh, double* totalreg,
                double* unreg_pivots, Int* swaps, double* pivot_2x2,
                ScratchArena& scratch, DataCollector& data,
                const FHoptions& options, bool parallel_node) {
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

  DenseKernels kernels(nb, ns, parallel_node, data, scratch);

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

      kernels.setBlock(jb, M);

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

        kernels.solveRows(rows, D, R_rows);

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

      kernels.paralleliseRows(solve_rows);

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

        kernels.updateFrontal(col_jj, row_jj, P, Rjj, Q);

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
          double* Q = &B[B_offset];
          const double* Rjj = &R[offset];

          kernels.updateSchur(ncol, nrow, P, Rjj, Q);

          B_offset += nrow * ncol;
          offset += jb * ncol;
        }
      }

      // the updates of this block column finish before the next one starts
      kernels.waitUpdates();
      HIPO_CLOCK_STOP(2, data, kTimeDenseFact_schur);
    }
  }

  return kRetOk;
}

}  // namespace hipo
