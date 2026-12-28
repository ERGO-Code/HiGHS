#ifndef FACTORHIGHS_DENSE_KERNELS_H
#define FACTORHIGHS_DENSE_KERNELS_H

#include "DataCollector.h"
#include "FactorHighsSettings.h"
#include "ScratchArena.h"
#include "ipm/hipo/auxiliary/IntConfig.h"
#include "parallel/HighsParallel.h"

namespace hipo {

// Sizes below which dense operations use loops instead of BLAS
struct SmallSizes {
  Int64 schur_work;
  Int trsm_cols;
  Int64 trsm_work;
};

// Kernels of denseFactFH: loops for small sizes, BLAS otherwise, with the rows
// split among tasks if large. The sizes depend on the BLAS provider. The
// kernels are chosen for each block of pivots by setBlock.
//
// The operations, with P, R, Q stored by rows:
// - solveRows: as dtrsm('L', 'U', 'T', 'U', jb, rows, 1.0, D, jb, R, jb).
// - updateFrontal, updateSchur: Q -= P^T R, as dgemm('T', 'N', ncol, nrow, jb,
//   -1.0, P, jb, R, jb, 1.0, Q, ncol); in the Schur complement, small updates
//   use loops.

// Set x[0, size) to zero, split among tasks if parallel and large
void zeroFill(double* x, Int64 size, bool parallel, DataCollector& data);

class DenseKernels {
  enum class Solve { kNone, kLoops, kBlas };
  enum class Update { kDots, kAxpys, kGemm };

  const SmallSizes& small_;
  const Int nb_;
  const Int ns_;
  const bool parallel_node_;
  DataCollector& data_;

  // transpose of P, for the axpys
  ScratchBuffer<double> Pt_;

  // tasks of the updates of the current block column, see waitUpdates
  highs::parallel::TaskGroup update_tg_;
  Int pending_tasks_{};

  // choices for the current block
  Int jb_{};
  Int M_{};
  Solve solve_{Solve::kNone};
  bool split_rows_{};
  Update schur_update_{Update::kGemm};

  // item is the time category of the update
  void gemm(Int ncol, Int nrow, const double* P, const double* R, double* Q,
            TimeItems item);

 public:
  // ns is the size of the Schur complement
  DenseKernels(Int nb, Int ns, bool parallel_node, DataCollector& data,
               ScratchArena& scratch);

  // choose the kernels for a block of jb pivots with M rows below
  void setBlock(Int jb, Int M);

  // run f(first, last) on rows [first, last) of the M rows, split among tasks
  // if there is enough work; the choice of solve does not depend on the split
  template <typename F>
  void paralleliseRows(F&& f) const {
    if (split_rows_) {
      HIPO_TIME_SCOPE(data_, kTimeFactoriseWaitNode);
      highs::parallel::for_each(
          0, M_,
          [&](Int first, Int last) {
            HIPO_TIME_SCOPE(data_, kTimeFactoriseRowSolve);
            f(first, last);
          },
          kBlockGrainSize * nb_);
    } else
      f(0, M_);
  }

  void solveRows(Int rows, const double* D, double* R) const;

  // The updates of the frontal matrix and of the Schur complement by the
  // current block column. A large gemm is split into tasks of rows, which run
  // while the next updates are spawned: call waitUpdates once all the updates
  // of the block column are spawned, before the next block column.
  void updateFrontal(Int ncol, Int nrow, const double* P, const double* R,
                     double* Q);
  void updateSchur(Int ncol, Int nrow, const double* P, const double* R,
                   double* Q);
  void waitUpdates();
  void cancelUpdates() { update_tg_.cancel(); }
};

}  // namespace hipo

#endif
