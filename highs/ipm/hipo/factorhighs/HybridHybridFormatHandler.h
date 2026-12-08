#ifndef FACTORHIGHS_HYBRID_HYBRID_FORMAT_H
#define FACTORHIGHS_HYBRID_HYBRID_FORMAT_H

#include "DataCollector.h"
#include "FormatHandler.h"

namespace hipo {

class HybridHybridFormatHandler final : public FormatHandler {
  DataCollector& data_;
  const Int nb_;
  // split the zeroing of the frontal matrix and the assembly of large child
  // cliques among tasks
  const bool parallel_;

  // A matrix that a child clique is assembled into: the frontal matrix or the
  // clique. Both are stored in format FH: in blocks of nb_ columns, each block
  // by rows from its diagonal down, with block b starting at
  // diagStart(rows, nb_, b).
  struct Target {
    double* data;
    Int first;  // index of its first row and column within the front
    Int rows;
    Int cols;
  };

  // A segment is made of consecutive columns of a block of the child clique,
  // which go into consecutive columns of one block of the target. A row adds
  // it with one loop, since it is contiguous in both.
  struct Segment {
    Int child_first_col;
    Int target_first_col;
    Int length;
    Int64 target_block_start;
    Int target_block_row;
    Int target_jb;
  };

  Target frontalTarget() const;
  Target cliqueTarget() const;
  Int splitIntoSegments(Int child_sn, Int col_start, Int col_end,
                        const Target& target, Segment* segments) const;
  // assemble blocks [first_block, last_block) of the columns of the child
  void assembleChildBlocks(const Target& target, Int child_sn,
                           const double* child_data, Int child_size,
                           ScratchArena& scratch, Int first_block,
                           Int last_block) const;
  void assembleChildInto(const Target& target, Int child_sn,
                         const double* child_data, Int child_size,
                         ScratchArena& scratch, TimeItems item);

 public:
  // number of entries of the frontal matrix of a supernode with sn_size
  // columns and ldf rows, stored in blocks of nb columns
  static Int64 frontalEntries(Int ldf, Int sn_size, Int nb);

  HybridHybridFormatHandler(const Symbolic& S, Int sn, DataCollector& data,
                            double* frontal, double* clique_ptr,
                            const FHoptions& FH_opt,
                            const FactoriseOutputs& outputs, bool parallel);

  void initFrontal() override;
  void assembleOriginal(const Int* ptr, const Int* src,
                        const double* vals) override;
  void assembleChild(Int child_sn, const double* child,
                     ScratchArena& scratch) override;
  Int denseFactorise(double reg_thresh, const double* static_reg,
                     ScratchArena& scratch, bool parallel_node) override;
};

}  // namespace hipo

#endif