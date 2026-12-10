#include "HybridHybridFormatHandler.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <new>

#include "DataCollector.h"
#include "DenseFact.h"
#include "DenseKernels.h"
#include "ScratchArena.h"
#include "ipm/hipo/auxiliary/Auxiliary.h"

namespace hipo {

HybridHybridFormatHandler::HybridHybridFormatHandler(
    const Symbolic& S, Int sn, DataCollector& data, double* frontal,
    double* clique_ptr, const FHoptions& FH_opt,
    const FactoriseOutputs& outputs, bool parallel)
    : FormatHandler(S, sn, frontal, clique_ptr, FH_opt, outputs),
      data_{data},
      nb_{FH_opt_.nb},
      parallel_{parallel} {
  // initialise frontal; Factorise zeroes the clique when it takes it
  HIPO_TIME_SCOPE(data_, kTimeFactorisePrepare);
  initFrontal();
}

Int64 HybridHybridFormatHandler::frontalEntries(Int ldf, Int sn_size, Int nb) {
  return blockedEntries(ldf, sn_size, nb);
}

void HybridHybridFormatHandler::initFrontal() {
  // frontal_ points to the storage of the supernode within the factor, which
  // Factorise allocates; here it is only initialised.
  zeroFill(frontal_, frontalEntries(ldf_, sn_size_, nb_), parallel_, data_);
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
                                              ScratchArena& scratch,
                                              bool parallel_node) {
  // either clique is valid, or clique is not needed
  assert(clique_ptr_ || ldf_ == sn_size_);

  // find the position within pivot_sign corresponding to this supernode
  Int sn_start = S_->snStart(sn_);
  const Int* pivot_sign = &S_->pivotSign().data()[sn_start];

  return denseFactFH(ldf_, sn_size_, frontal_, clique_ptr_, pivot_sign,
                     static_reg, reg_thresh, reg_, unreg_pivots_, swaps_,
                     pivot_2x2_, scratch, data_, FH_opt_, parallel_node);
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

void HybridHybridFormatHandler::assembleChildInto(
    const Target& target, Int child_sn, const double* child_data,
    Int child_size, ScratchArena& scratch, TimeItems item) {
  // Assemble the child clique into the target by blocks of columns, and within
  // a block by rows, since both store a block by rows. The columns of a block
  // are split into segments once, and every row of the block uses them.
  // Different columns of the child go into different columns of the target, so
  // the blocks of a large child are split among tasks.
  const Int blocks = (child_size - 1) / nb_ + 1;
  const Int64 child_entries = (Int64)child_size * (child_size + 1) / 2;
  if (parallel_ && blocks > 1 && child_entries >= kParallelSetupMinSize) {
    // A failed allocation must not leave a task, which may have been stolen;
    // it is thrown again on this thread
    std::atomic<bool> failed{false};
    {
      HIPO_TIME_SCOPE(data_, kTimeFactoriseWaitNode);
      highs::parallel::for_each(0, blocks, [&](Int first, Int last) {
        HIPO_TIME_SCOPE(data_, item);
        try {
          assembleChildBlocks(target, child_sn, child_data, child_size, scratch,
                              first, last);
        } catch (const std::bad_alloc&) {
          failed.store(true, std::memory_order_relaxed);
        }
      });
    }
    if (failed.load(std::memory_order_relaxed)) throw std::bad_alloc();
  } else {
    assembleChildBlocks(target, child_sn, child_data, child_size, scratch, 0,
                        blocks);
  }
}

void HybridHybridFormatHandler::assembleChildBlocks(
    const Target& target, Int child_sn, const double* child_data,
    Int child_size, ScratchArena& scratch, Int first_block,
    Int last_block) const {
  ScratchBuffer<Segment> segments(scratch, nb_);

  // go through the blocks of columns of the child sn
  for (Int block = first_block; block < last_block; ++block) {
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

void HybridHybridFormatHandler::assembleChild(Int child_sn,
                                              const double* child_data,
                                              ScratchArena& scratch) {
  const Int child_begin = S_->snStart(child_sn);
  const Int child_end = S_->snStart(child_sn + 1);
  const Int child_sn_size = child_end - child_begin;
  const Int child_clique_size =
      S_->ptr(child_sn + 1) - S_->ptr(child_sn) - child_sn_size;

  {
    HIPO_TIME_SCOPE(data_, kTimeFactoriseAssembleChildrenFrontal);
    assembleChildInto(frontalTarget(), child_sn, child_data, child_clique_size,
                      scratch, kTimeFactoriseAssembleChildrenFrontal);
  }
  {
    HIPO_TIME_SCOPE(data_, kTimeFactoriseAssembleChildrenClique);
    assembleChildInto(cliqueTarget(), child_sn, child_data, child_clique_size,
                      scratch, kTimeFactoriseAssembleChildrenClique);
  }
}

}  // namespace hipo