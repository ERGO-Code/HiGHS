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
  // initialise frontal; the clique is initialised where it is stored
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

void HybridHybridFormatHandler::assembleFrontal(Int i, Int j, double val) {
  Int block_id = j / nb_;
  Int ldb = ldf_ - block_id * nb_;
  Int i_in_block = i - block_id * nb_;
  Int j_in_block = j - block_id * nb_;
  frontal_[diagStart(ldf_, nb_, block_id) + i_in_block + ldb * j_in_block] =
      val;
}

void HybridHybridFormatHandler::assembleFrontalMultiple(
    Int num, const double* child_data, Int child_size, Int child_sn, Int row_c,
    Int col_c, Int row_f, Int col_f) {
  const Int block_child_id = col_c / nb_;
  const Int jb_child = std::min(nb_, child_size - nb_ * block_child_id);
  const Int row_c_local = row_c - block_child_id * nb_;
  const Int col_c_local = col_c - block_child_id * nb_;
  const Int64 start_block_child =
      S_->cliqueBlockStart(child_sn, block_child_id);

  Int block_frontal_id = col_f / nb_;
  Int ldb = ldf_ - block_frontal_id * nb_;
  Int row_f_local = row_f - block_frontal_id * nb_;
  Int col_f_local = col_f - block_frontal_id * nb_;
  const Int64 diag_start = diagStart(ldf_, nb_, block_frontal_id);

  const double* x =
      &child_data[start_block_child + col_c_local + jb_child * row_c_local];
  double* y = &frontal_[diag_start + row_f_local + ldb * col_f_local];
  for (Int k = 0; k < num; ++k) y[k] += x[(Int64)k * jb_child];
}

Int HybridHybridFormatHandler::denseFactorise(double reg_thresh,
                                              const double* static_reg,
                                              ScratchArena& scratch) {
  Int status;

  // either clique is valid, or clique is not needed
  assert(clique_ptr_ || ldf_ == sn_size_);

  status = denseFactFP2FH(frontal_, ldf_, sn_size_, nb_, scratch, data_);
  if (status) return status;

  // find the position within pivot_sign corresponding to this supernode
  Int sn_start = S_->snStart(sn_);
  const Int* pivot_sign = &S_->pivotSign().data()[sn_start];

  status = denseFactFH('H', ldf_, sn_size_, frontal_, clique_ptr_, pivot_sign,
                       static_reg, reg_thresh, reg_, unreg_pivots_, swaps_,
                       pivot_2x2_, scratch, data_, FH_opt_);

  return status;
}

Int HybridHybridFormatHandler::splitIntoSegments(
    Int child_sn, Int col_start, Int col_end, CliqueSegment* segments) const {
  // Split columns col_start to col_end - 1 of the child clique, which form one
  // of its blocks, into segments, and return their number.
  Int num_segments = 0;
  Int col = col_start;
  while (col < col_end) {
    const Int col_clique = S_->relindClique(child_sn, col) - sn_size_;

    // the columns that go into frontal come first, and are assembled there
    if (col_clique < 0) {
      ++col;
      continue;
    }

    const Int clique_block = col_clique / nb_;
    CliqueSegment& segment = segments[num_segments++];
    segment.child_first_col = col - col_start;
    segment.clique_first_col = col_clique - clique_block * nb_;
    segment.clique_block_start = S_->cliqueBlockStart(sn_, clique_block);
    segment.clique_block_row = clique_block * nb_;
    segment.clique_jb = std::min(nb_, ldc_ - clique_block * nb_);

    // A run of consecutive columns of the clique, cut where the block of the
    // child or of the clique ends, after which the memory is not contiguous.
    segment.length =
        std::min({S_->consecutiveSums(child_sn, col), col_end - col,
                  segment.clique_jb - segment.clique_first_col});
    col += segment.length;
  }
  return num_segments;
}

void HybridHybridFormatHandler::assembleClique(const double* child_data,
                                               Int child_size, Int child_sn,
                                               ScratchArena& scratch) {
  // Assemble the child clique into the current clique by blocks of columns,
  // and within a block by rows, since both cliques store a block by rows. The
  // columns of a block are split into segments once, and every row of the
  // block uses them.
  ScratchBuffer<CliqueSegment> segments(scratch, nb_);

  const Int blocks = (child_size - 1) / nb_ + 1;

  // go through the blocks of columns of the child sn
  for (Int block = 0; block < blocks; ++block) {
    const Int64 block_start = S_->cliqueBlockStart(child_sn, block);
    const Int col_start = block * nb_;
    const Int col_end = std::min(col_start + nb_, child_size);
    const Int child_jb = col_end - col_start;

    const Int num_segments =
        splitIntoSegments(child_sn, col_start, col_end, segments.data());

    // go through the rows of the block
    for (Int row = col_start; row < child_size; ++row) {
      const Int row_clique = S_->relindClique(child_sn, row) - sn_size_;

      // the rows that go into frontal are in columns assembled there
      if (row_clique < 0) continue;

      // number of columns of the block stored in this row (due to lower
      // triangular format)
      const Int row_length_in_block = std::min(row + 1, col_end) - col_start;

      const double* child_row =
          &child_data[block_start + (Int64)child_jb * (row - col_start)];

      for (Int s = 0; s < num_segments; ++s) {
        const CliqueSegment& segment = segments[s];
        if (segment.child_first_col >= row_length_in_block) break;
        const Int length = std::min(
            segment.length, row_length_in_block - segment.child_first_col);

        const double* x = child_row + segment.child_first_col;
        double* y =
            &clique_ptr_[segment.clique_block_start + segment.clique_first_col +
                         (Int64)segment.clique_jb *
                             (row_clique - segment.clique_block_row)];
        for (Int k = 0; k < length; ++k) y[k] += x[k];
      }
    }
  }
}

void HybridHybridFormatHandler::assembleChild(Int child_sn,
                                              const double* child_data,
                                              ScratchArena& scratch) {
  HIPO_CLOCK_CREATE;

  const Int child_begin = S_->snStart(child_sn);
  const Int child_end = S_->snStart(child_sn + 1);
  const Int child_sn_size = child_end - child_begin;
  const Int child_clique_size =
      S_->ptr(child_sn + 1) - S_->ptr(child_sn) - child_sn_size;

  // ASSEMBLE INTO FRONTAL
  HIPO_CLOCK_START(2);
  // go through the columns of the contribution of the child
  for (Int col = 0; col < child_clique_size; ++col) {
    // relative index of column in the frontal matrix
    Int col_f = S_->relindClique(child_sn, col);

    if (col_f < sn_size_) {
      // assemble into frontal

      // go through the rows of the contribution of the child
      Int row = col;
      while (row < child_clique_size) {
        // relative index of the entry in the matrix frontal
        const Int row_f = S_->relindClique(child_sn, row);

        // how many entries to sum
        const Int consecutive = S_->consecutiveSums(child_sn, row);

        assembleFrontalMultiple(consecutive, child_data, child_clique_size,
                                child_sn, row, col, row_f, col_f);

        row += consecutive;
      }
    } else
      break;
  }
  HIPO_CLOCK_STOP(2, data_, kTimeFactoriseAssembleChildrenFrontal);

  // ASSEMBLE INTO CLIQUE
  HIPO_CLOCK_START(2);
  assembleClique(child_data, child_clique_size, child_sn, scratch);
  HIPO_CLOCK_STOP(2, data_, kTimeFactoriseAssembleChildrenClique);
}

}  // namespace hipo