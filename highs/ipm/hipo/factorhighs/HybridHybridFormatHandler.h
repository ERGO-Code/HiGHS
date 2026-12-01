#ifndef FACTORHIGHS_HYBRID_HYBRID_FORMAT_H
#define FACTORHIGHS_HYBRID_HYBRID_FORMAT_H

#include "DataCollector.h"
#include "FormatHandler.h"

namespace hipo {

class HybridHybridFormatHandler final : public FormatHandler {
  DataCollector& data_;
  const Int nb_;

  // A segment is made of consecutive columns of a block of the child clique,
  // which go into consecutive columns of one block of the clique. A row adds
  // it with one loop, since it is contiguous in both cliques.
  struct CliqueSegment {
    Int child_first_col;
    Int clique_first_col;
    Int length;
    Int64 clique_block_start;
    Int clique_block_row;
    Int clique_jb;
  };

  void assembleFrontalMultiple(Int num, const double* child, Int nc,
                               Int child_sn, Int row, Int col, Int i, Int j);
  void assembleClique(const double* child, Int nc, Int child_sn,
                      ScratchArena& scratch);
  Int splitIntoSegments(Int child_sn, Int col_start, Int col_end,
                        CliqueSegment* segments) const;

 public:
  // number of entries of the frontal matrix of a supernode with sn_size
  // columns and ldf rows, stored in blocks of nb columns
  static Int64 frontalSize(Int ldf, Int sn_size, Int nb);

  HybridHybridFormatHandler(const Symbolic& S, Int sn, DataCollector& data,
                            double* frontal, double* clique_ptr,
                            const FHoptions& FH_opt,
                            const FactoriseOutputs& outputs);

  void initFrontal() override;
  void assembleFrontal(Int i, Int j, double val) override;
  void assembleChild(Int child_sn, const double* child,
                     ScratchArena& scratch) override;
  Int denseFactorise(double reg_thresh, const double* static_reg,
                     ScratchArena& scratch) override;
};

}  // namespace hipo

#endif