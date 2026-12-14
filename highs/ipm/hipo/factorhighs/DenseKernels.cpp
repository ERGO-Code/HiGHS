#include "DenseKernels.h"

#include <algorithm>
#include <cassert>
#include <cstring>

#include "CallAndTimeBlas.h"
#include "HighsExternalApi.h"
#include "util/stringutil.h"

namespace hipo {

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

void zeroFill(double* x, Int64 size, bool parallel, DataCollector& data) {
  if (size <= 0) return;
  if (!parallel || size < kParallelSetupMinSize) {
    std::memset(x, 0, size * sizeof(double));
    return;
  }
  const Int chunks = (Int)((size - 1) / kParallelZeroChunk + 1);
  HIPO_TIME_SCOPE(data, kTimeFactoriseWaitNode);
  highs::parallel::for_each(0, chunks, [&](Int first, Int last) {
    HIPO_TIME_SCOPE(data, kTimeFactorisePrepare);
    const Int64 begin = first * kParallelZeroChunk;
    const Int64 end = std::min(size, last * kParallelZeroChunk);
    std::memset(x + begin, 0, (end - begin) * sizeof(double));
  });
}

DenseKernels::DenseKernels(Int nb, Int ns, bool parallel_node,
                           DataCollector& data, ScratchArena& scratch)
    : small_{smallSizes()},
      nb_{nb},
      ns_{ns},
      parallel_node_{parallel_node},
      data_{data},
      // the axpys need ns > 2 jb >= 4 and jb ns^2 <= schur_work, with jb < ns
      Pt_{scratch, ns > 4 && 2 * (Int64)ns * ns <= small_.schur_work
                       ? (Int64)ns * ns
                       : 0} {}

void DenseKernels::setBlock(Int jb, Int M) {
  jb_ = jb;
  M_ = M;

  // the choice depends on all the M rows, so that it does not change with the
  // split
  if (jb <= 1)
    solve_ = Solve::kNone;
  else if (jb <= small_.trsm_cols || (Int64)jb * jb * M <= small_.trsm_work)
    solve_ = Solve::kLoops;
  else
    solve_ = Solve::kBlas;
  split_rows_ =
      parallel_node_ && jb >= nb_ / 2 && M >= kBlockParallelThreshold * nb_;

  // dots if few columns compared to pivots
  const bool small_schur =
      jb == 1 || (Int64)jb * ns_ * ns_ <= small_.schur_work;
  if (!small_schur)
    schur_update_ = Update::kGemm;
  else if (jb > 1 && ns_ <= 2 * jb)
    schur_update_ = Update::kDots;
  else
    schur_update_ = Update::kAxpys;
}

void DenseKernels::solveRows(Int rows, const double* D, double* R) const {
  if (solve_ == Solve::kLoops)
    solveSmall(jb_, rows, D, R);
  else if (solve_ == Solve::kBlas)
    callAndTime_dtrsm('L', 'U', 'T', 'U', jb_, rows, 1.0, D, jb_, R, jb_,
                      data_);
}

void DenseKernels::gemm(Int ncol, Int nrow, const double* P, const double* R,
                        double* Q, TimeItems item) {
  if (!(parallel_node_ && ncol >= nb_ / 2 && jb_ >= nb_ / 2 &&
        nrow >= kBlockParallelThreshold * nb_)) {
    callAndTime_dgemm('T', 'N', ncol, nrow, jb_, -1.0, P, jb_, R, jb_, 1.0, Q,
                      ncol, data_);
    return;
  }

  // One task for each block of rows, synced by waitUpdates. The tasks may run
  // after the next block column has called setBlock, which changes jb_, so they
  // use copies taken here instead of the members. The sizes are copied as int
  // (they are small), so that a task fits in the storage of the scheduler also
  // with 64-bit integers.
  const int jb = jb_;
  const int ncol_task = ncol;
  DataCollector* data = &data_;
  const Int rows_per_task = kBlockGrainSize * nb_;
  for (Int first = 0; first < nrow; first += rows_per_task) {
    const int rows = std::min(rows_per_task, nrow - first);
    const double* R_rows = &R[(Int64)jb_ * first];
    double* Q_rows = &Q[(Int64)ncol * first];
    update_tg_.spawn([=]() {
      HIPO_TIME_SCOPE(*data, item);
      callAndTime_dgemm('T', 'N', ncol_task, rows, jb, -1.0, P, jb, R_rows, jb,
                        1.0, Q_rows, ncol_task, *data);
    });
    if (++pending_tasks_ >= kBlockMaxPendingTasks) waitUpdates();
  }
}

void DenseKernels::waitUpdates() {
  HIPO_TIME_SCOPE(data_, kTimeFactoriseWaitNode);
  update_tg_.taskWait();
  pending_tasks_ = 0;
}

void DenseKernels::updateFrontal(Int ncol, Int nrow, const double* P,
                                 const double* R, double* Q) {
  gemm(ncol, nrow, P, R, Q, kTimeFactoriseUpdateFrontal);
}

void DenseKernels::updateSchur(Int ncol, Int nrow, const double* P,
                               const double* R, double* Q) {
  if (schur_update_ == Update::kDots)
    updateByDots(ncol, nrow, jb_, P, R, Q);
  else if (schur_update_ == Update::kAxpys) {
    assert(jb_ <= 1 || (Int64)ncol * jb_ <= Pt_.size());
    updateByAxpys(ncol, nrow, jb_, P, R, Q, Pt_.data());
  } else
    gemm(ncol, nrow, P, R, Q, kTimeFactoriseUpdateSchur);
}

}  // namespace hipo
