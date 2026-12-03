#include "HybridHybridFormatHandler.h"

#include <algorithm>
#include <cassert>
#include <cstring>

#include "DataCollector.h"
#include "DenseFact.h"
#include "ScratchArena.h"
#include "ipm/hipo/auxiliary/Auxiliary.h"

namespace hipo {

HybridHybridFormatHandler::HybridHybridFormatHandler(
    const Symbolic& S, Int sn, DataCollector& data, double* frontal,
    double* clique_ptr, const FHoptions& FH_opt,
    const FactoriseOutputs& outputs)
    : FormatHandler(S, sn, frontal, clique_ptr, FH_opt, outputs),
      data_{data},
      nb_{FH_opt_.nb} {
  // initialise frontal; the clique needs no initialisation, since the dense
  // factorisation writes it
  initFrontal();
}

Int64 HybridHybridFormatHandler::frontalSize(Int ldf, Int sn_size, Int nb) {
  // the last block of columns has last_jb columns
  const Int n_blocks = (sn_size - 1) / nb + 1;
  const Int last_jb = sn_size - (n_blocks - 1) * nb;
  return diagStart(ldf, nb, n_blocks - 1) +
         (Int64)(ldf - (n_blocks - 1) * nb) * last_jb;
}

void HybridHybridFormatHandler::initFrontal() {
  // frontal_ points to the storage of the supernode within the factor, which
  // Factorise allocates; here it is only initialised.
  const Int64 frontal_size = frontalSize(ldf_, sn_size_, nb_);
  std::memset(frontal_, 0, frontal_size * sizeof(double));
}

void HybridHybridFormatHandler::assembleOriginal(const Int* ptr, const Int* src,
                                                 const double* vals) {
  const Int sn_begin = S_->snStart(sn_);

  // j is the column within the frontal matrix
  for (Int j = 0; j < sn_size_; ++j) {
    const Int block = j / nb_;
    const Int block_row = block * nb_;
    const Int jb = std::min(nb_, sn_size_ - block_row);

    double* column = &frontal_[diagStart(ldf_, nb_, block) + (j - block_row)];

    for (Int el = ptr[sn_begin + j]; el < ptr[sn_begin + j + 1]; ++el) {
      // row within the frontal matrix
      const Int i = S_->relindCols(el);
      column[(Int64)jb * (i - block_row)] = vals[src[el]];
    }
  }
}

Int HybridHybridFormatHandler::denseFactorise(double reg_thresh,
                                              const double* static_reg,
                                              ScratchArena& scratch) {
  // either clique is valid, or clique is not needed
  assert(clique_ptr_ || ldf_ == sn_size_);

  // find the position within pivot_sign corresponding to this supernode
  Int sn_start = S_->snStart(sn_);
  const Int* pivot_sign = &S_->pivotSign().data()[sn_start];

  return denseFactFH(ldf_, sn_size_, frontal_, clique_ptr_, pivot_sign,
                     static_reg, reg_thresh, reg_, unreg_pivots_, swaps_,
                     pivot_2x2_, scratch, data_, FH_opt_);
}

HybridHybridFormatHandler::Target HybridHybridFormatHandler::frontalTarget()
    const {
  Target target;
  target.data = frontal_;
  target.first = 0;
  target.rows = ldf_;
  target.cols = sn_size_;
  return target;
}

HybridHybridFormatHandler::Target HybridHybridFormatHandler::cliqueTarget()
    const {
  Target target;
  target.data = clique_ptr_;
  target.first = sn_size_;
  target.rows = ldc_;
  target.cols = ldc_;
  return target;
}

Int HybridHybridFormatHandler::splitIntoSegments(Int child_sn, Int col_start,
                                                 Int col_end,
                                                 const Target& target,
                                                 Segment* segments) const {
  // Split the columns col_start to col_end - 1 of the child clique, which form
  // one of its blocks, that go into the target, into segments, and return
  // their number.
  Int num_segments = 0;
  Int col = col_start;
  while (col < col_end) {
    const Int col_target = S_->relindClique(child_sn, col) - target.first;

    // The columns that go into the frontal matrix come first, then those that
    // go into the clique.
    if (col_target < 0) {
      ++col;
      continue;
    }
    if (col_target >= target.cols) break;

    const Int target_block = col_target / nb_;
    Segment& segment = segments[num_segments++];
    segment.child_first_col = col - col_start;
    segment.target_block_row = target_block * nb_;
    segment.target_first_col = col_target - segment.target_block_row;
    segment.target_block_start = diagStart(target.rows, nb_, target_block);
    segment.target_jb = std::min(nb_, target.cols - segment.target_block_row);

    // A run of consecutive columns of the target, cut where the block of the
    // child or of the target ends, after which the memory is not contiguous.
    segment.length =
        std::min({S_->consecutiveSums(child_sn, col), col_end - col,
                  segment.target_jb - segment.target_first_col});
    col += segment.length;
  }
  return num_segments;
}

void HybridHybridFormatHandler::assembleChildInto(const Target& target,
                                                  Int child_sn,
                                                  const double* child_data,
                                                  Int child_size,
                                                  ScratchArena& scratch) {
  // Assemble the child clique into the target by blocks of columns, and within
  // a block by rows, since both store a block by rows. The columns of a block
  // are split into segments once, and every row of the block uses them.
  ScratchBuffer<Segment> segments(scratch, nb_);

  const Int blocks = (child_size - 1) / nb_ + 1;

  // go through the blocks of columns of the child sn
  for (Int block = 0; block < blocks; ++block) {
    const Int64 block_start = S_->cliqueBlockStart(child_sn, block);
    const Int col_start = block * nb_;
    const Int col_end = std::min(col_start + nb_, child_size);
    const Int child_jb = col_end - col_start;

    // the columns after those that go into the target go into the clique, so
    // no later block has any
    if (S_->relindClique(child_sn, col_start) - target.first >= target.cols)
      break;

    const Int num_segments = splitIntoSegments(child_sn, col_start, col_end,
                                               target, segments.data());
    if (num_segments == 0) continue;

    // go through the rows of the block
    for (Int row = col_start; row < child_size; ++row) {
      const Int row_target = S_->relindClique(child_sn, row) - target.first;

      // a row that goes into the frontal matrix has no entries in columns that
      // go into the clique
      if (row_target < 0) continue;

      // number of columns of the block stored in this row (due to lower
      // triangular format)
      const Int row_length_in_block = std::min(row + 1, col_end) - col_start;

      const double* child_row =
          &child_data[block_start + (Int64)child_jb * (row - col_start)];

      for (Int s = 0; s < num_segments; ++s) {
        const Segment& segment = segments[s];
        if (segment.child_first_col >= row_length_in_block) break;
        const Int length = std::min(
            segment.length, row_length_in_block - segment.child_first_col);

        const double* x = child_row + segment.child_first_col;
        double* y =
            &target.data[segment.target_block_start + segment.target_first_col +
                         (Int64)segment.target_jb *
                             (row_target - segment.target_block_row)];
        for (Int k = 0; k < length; ++k) y[k] += x[k];
      }
    }
  }
}

static Int childCliqueSize(const Symbolic& S, Int child_sn) {
  const Int child_sn_size = S.snStart(child_sn + 1) - S.snStart(child_sn);
  return S.ptr(child_sn + 1) - S.ptr(child_sn) - child_sn_size;
}

void HybridHybridFormatHandler::assembleChildFrontal(Int child_sn,
                                                     const double* child_data,
                                                     ScratchArena& scratch) {
  HIPO_CLOCK_CREATE_2;
  assembleChildInto(frontalTarget(), child_sn, child_data,
                    childCliqueSize(*S_, child_sn), scratch);
  HIPO_CLOCK_STOP(2, data_, kTimeFactoriseAssembleChildrenFrontal);
}

void HybridHybridFormatHandler::assembleChildClique(Int child_sn,
                                                    const double* child_data,
                                                    ScratchArena& scratch) {
  HIPO_CLOCK_CREATE_2;
  assembleChildInto(cliqueTarget(), child_sn, child_data,
                    childCliqueSize(*S_, child_sn), scratch);
  HIPO_CLOCK_STOP(2, data_, kTimeFactoriseAssembleChildrenClique);
}

}  // namespace hipo