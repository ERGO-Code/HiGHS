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
  // Two copies of the block column, each fully written before being read, used
  // by alternate block columns: the next block column is processed while the
  // updates of the current one, which read its copy, run. Without node
  // parallelism nothing runs meanwhile, and one copy is enough.
  ScratchBuffer<double> T0(scratch, (Int64)n * std::min(nb, k));
  ScratchBuffer<double> T1(scratch,
                           parallel_node ? (Int64)n * std::min(nb, k) : 0);
  // copies of pivot signs and static regularisation of a block, which the
  // kernel swaps together with the pivots
  ScratchBuffer<Int> pivot_sign_current(scratch, std::min(nb, k));
  ScratchBuffer<double> static_reg_current(scratch, std::min(nb, k));

  // number of rows/columns in the Schur complement
  const Int ns = n - k;

  // number of blocks in Schur complement
  const Int s_blocks = (ns - 1) / nb + 1;

  DenseKernels kernels(nb, ns, parallel_node, data, scratch);

  // Block column j has jb(j) columns: the diagonal block D(j), and R(j) below
  // it, with M(j) rows.
  auto jb = [&](Int j) { return std::min(nb, k - nb * j); };
  auto D = [&](Int j) { return &A[diagStart(n, nb, j)]; };
  auto R = [&](Int j) { return D(j) + (Int64)jb(j) * jb(j); };
  auto M = [&](Int j) { return n - nb * j - jb(j); };
  auto T = [&](Int j) {
    return parallel_node && j % 2 == 1 ? T1.data() : T0.data();
  };

  // ===========================================================================
  // PROCESS BLOCK COLUMN: factorise the diagonal block of block column j and
  // solve the rows below it, keeping a copy in T before the solve with the
  // pivots
  // ===========================================================================
  auto process_block_column = [&](Int j) -> Int {
    // the diagonal kernel has its own time scope
    HIPO_TIME_SCOPE(data, kTimeFactoriseRowSolve);
    const Int jb_j = jb(j);
    const Int M_j = M(j);
    double* D_j = D(j);
    double* R_j = R(j);

    double* regul_current = &totalreg[j * nb];
    double* unreg_pivots_current = &unreg_pivots[j * nb];
    std::copy_n(&pivot_sign[j * nb], jb_j, pivot_sign_current.data());
    std::copy_n(&static_reg[j * nb], jb_j, static_reg_current.data());
    Int* swaps_current = &swaps[j * nb];
    double* pivot_2x2_current = &pivot_2x2[j * nb];
    Int info = denseFactK('U', jb_j, D_j, jb_j, pivot_sign_current.data(),
                          static_reg_current.data(), thresh, regul_current,
                          unreg_pivots_current, swaps_current,
                          pivot_2x2_current, scratch, data, options);
    if (info != 0) return info;

    if (options.pivoting) {
      // unswap regularisation and pivots, to keep them with original ordering
      permuteWithSwaps(regul_current, swaps_current, jb_j, true);
      permuteWithSwaps(unreg_pivots_current, swaps_current, jb_j, true);
    }

    if (M_j == 0) return kRetOk;

    // Each row of R is processed on its own: swap its columns, solve it with
    // D, copy it into T and solve it with the pivots. So the rows of a large
    // block are split among tasks.

    kernels.setBlock(jb_j, M_j);

    // scaling of each column by its pivot; 2x2 pivots are scaled by 1 here
    // and solved separately
    ScratchBuffer<double> col_scale(scratch, jb_j);
    bool has_2x2 = false;
    for (Int col = 0; col < jb_j;) {
      if (pivot_2x2_current[col] == 0.0) {
        col_scale[col] = D_j[col + jb_j * col];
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
      double* R_rows = &R_j[(Int64)jb_j * first];
      double* T_rows = T(j) + (Int64)jb_j * first;

      if (options.pivoting) applySwaps(swaps_current, rows, jb_j, R_rows);

      kernels.solveRows(rows, D_j, R_rows);

      // solve with 1x1 pivots
      for (Int i = 0; i < rows; ++i) {
        double* R_row = &R_rows[(Int64)jb_j * i];
        double* T_row = &T_rows[(Int64)jb_j * i];
        for (Int col = 0; col < jb_j; ++col) {
          const double x = R_row[col];
          T_row[col] = x;
          R_row[col] = x * col_scale[col];
        }
      }
      if (!has_2x2) return;

      // solve with 2x2 pivots
      for (Int i = 0; i < rows; ++i) {
        double* R_row = &R_rows[(Int64)jb_j * i];
        for (Int col = 0; col < jb_j; ++col) {
          const double i_off = pivot_2x2_current[col];
          if (i_off == 0.0) continue;
          const double i_d1 = D_j[col + jb_j * col];
          const double i_d2 = D_j[col + 1 + jb_j * (col + 1)];
          const double x1 = R_row[col];
          const double x2 = R_row[col + 1];
          R_row[col] = x1 * i_d1 + i_off * x2;
          R_row[col + 1] = x2 * i_d2 + i_off * x1;
          ++col;
        }
      }
    };

    kernels.paralleliseRows(solve_rows);
    return kRetOk;
  };

  // ===========================================================================
  // UPDATE FRONTAL: block column j updates block column jj > j of the front.
  // ===========================================================================
  auto update_column = [&](Int j, Int jj) {
    HIPO_TIME_SCOPE(data, kTimeFactoriseUpdateFrontal);
    const Int64 offset = (Int64)jb(j) * nb * (jj - j - 1);
    kernels.updateFrontal(jb(jj), n - nb * jj, T(j) + offset, R(j) + offset,
                          D(jj));
  };

  // ===========================================================================
  // UPDATE SCHUR COMPLEMENT: block column j updates the Schur complement
  // ===========================================================================
  auto update_schur = [&](Int j) {
    HIPO_TIME_SCOPE(data, kTimeFactoriseUpdateSchur);
    // rows of R(j) and T from the start of the Schur complement: after the
    // columns of the front to the right of block column j
    Int64 offset = (Int64)jb(j) * (k - nb * j - jb(j));
    Int64 B_offset{};

    // go through blocks of columns of the Schur complement
    for (Int sb = 0; sb < s_blocks; ++sb) {
      // number of rows of the block
      const Int nrow = ns - nb * sb;

      // number of columns of the block
      const Int ncol = std::min(nb, nrow);

      kernels.updateSchur(ncol, nrow, T(j) + offset, R(j) + offset,
                          &B[B_offset]);

      B_offset += (Int64)nrow * ncol;
      offset += (Int64)jb(j) * ncol;
    }
  };

  // ===========================================================================
  // LOOP OVER BLOCKS
  // ===========================================================================

  if (Int info = process_block_column(0)) return info;

  for (Int j = 0; j < n_blocks; ++j) {
    // Check every 8 blocks, skipping single-block fronts, to keep it cheap
    if (j % 8 == 1 && options.stopRequested()) return kRetGeneric;

    // Look-ahead: block column j first updates block column j + 1. Updates to
    // block columns j+2 and beyond run while block column j+1 is processed.

    if (M(j) > 0) {
      // Update the next block column, before it is processed
      if (j + 1 < n_blocks) {
        update_column(j, j + 1);
        kernels.waitUpdates();
      }

      // Update the other block columns. These run while the next block is
      // processed
      for (Int jj = j + 2; jj < n_blocks; ++jj) update_column(j, jj);
      if (k < n) update_schur(j);
    }

    // Process the next block column, while the updates of block column j run
    if (j + 1 < n_blocks) {
      if (Int info = process_block_column(j + 1)) return info;
    }

    // the updates of block column j finish before block column j + 1 updates
    kernels.waitUpdates();
  }

  return kRetOk;
}

}  // namespace hipo
