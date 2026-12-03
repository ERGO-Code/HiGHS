#ifndef FACTORHIGHS_FORMAT_HANDLER_H
#define FACTORHIGHS_FORMAT_HANDLER_H

#include "FactorHighsOptions.h"
#include "FactorHighsSettings.h"
#include "Symbolic.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

class ScratchArena;

// Outputs of the factorisation, one entry per column of the whole matrix
struct FactoriseOutputs {
  double* reg;
  double* unreg_pivots;
  Int* swaps;
  double* pivot_2x2;
};

// Interface class to handle different formats of dense matrices during the
// factorise phase. The storage of the frontal matrix and of the clique of the
// supernode is given; a format decides how the entries are laid out in it.
// Any implementation of a specific format needs to define:
// - initFrontal: to set to zero the entries of the frontal matrix.
// - assembleOriginal: to set the entries of the original matrix in the columns
//                of the supernode.
// - assembleChildFrontal: to sum the clique of a child supernode into the
//                frontal matrix, before the dense factorisation.
// - assembleChildClique: to sum the clique of a child supernode into the
//                clique, after the dense factorisation.
// - denseFactorise: to perform the dense partial factorisation of frontal,
//                writing the Schur complement in clique.
// and, as a static function, since Factorise lays out the factor before any
// handler exists:
// - frontalSize: the number of entries of the frontal matrix of a supernode.

class FormatHandler {
 protected:
  // symbolic object
  const Symbolic* S_;

  // supernode being processed
  const Int sn_{};

  // size of the supernode
  const Int sn_size_{};

  // size of the front
  const Int ldf_{};

  // size of the clique
  const Int ldc_{};

  const FHoptions& FH_opt_;

  // storage of the supernode within the factor
  double* frontal_ = nullptr;

  // storage of the clique, given by Factorise; nullptr if the clique is empty
  double* clique_ptr_ = nullptr;

  // Outputs of the supernode, written in place in the range of the supernode
  // within the vectors of the whole matrix.
  double* reg_ = nullptr;
  double* unreg_pivots_ = nullptr;
  Int* swaps_ = nullptr;
  double* pivot_2x2_ = nullptr;

 public:
  FormatHandler(const Symbolic& S, Int sn, double* frontal, double* clique_ptr,
                const FHoptions& FH_opt, const FactoriseOutputs& outputs)
      : S_{&S},
        sn_{sn},
        sn_size_{S_->snStart(sn_ + 1) - S_->snStart(sn_)},
        ldf_{(Int)(S_->ptr(sn_ + 1) - S_->ptr(sn_))},
        ldc_{ldf_ - sn_size_},
        FH_opt_{FH_opt},
        frontal_{frontal},
        clique_ptr_{clique_ptr},
        reg_{outputs.reg + S_->snStart(sn_)},
        unreg_pivots_{outputs.unreg_pivots + S_->snStart(sn_)},
        swaps_{outputs.swaps + S_->snStart(sn_)},
        pivot_2x2_{outputs.pivot_2x2 + S_->snStart(sn_)} {}

  // avoid copies
  FormatHandler(const FormatHandler&) = delete;
  FormatHandler& operator=(const FormatHandler&) = delete;

  // virtual destructor
  virtual ~FormatHandler() = default;

  // =================================================================
  // Pure virtual functions.
  // These need to be defined by any derived class.
  // =================================================================
  virtual void initFrontal() = 0;
  virtual void assembleOriginal(const Int* ptr, const Int* src,
                                const double* vals) = 0;
  virtual void assembleChildFrontal(Int child_sn, const double* child,
                                    ScratchArena& scratch) = 0;
  virtual void assembleChildClique(Int child_sn, const double* child,
                                   ScratchArena& scratch) = 0;
  virtual Int denseFactorise(double reg_thresh, const double* static_reg,
                             ScratchArena& scratch) = 0;
};

}  // namespace hipo

#endif
