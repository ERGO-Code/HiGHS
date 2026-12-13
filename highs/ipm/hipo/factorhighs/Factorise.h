#ifndef FACTORHIGHS_FACTORISE_H
#define FACTORHIGHS_FACTORISE_H

#include <atomic>
#include <cmath>

#include "FactorHighsOptions.h"
#include "FactoriseMemory.h"
#include "Numeric.h"
#include "Symbolic.h"
#include "ipm/hipo/auxiliary/IntConfig.h"
#include "ipm/hipo/auxiliary/Logger.h"
#include "parallel/HighsParallel.h"

namespace hipo {

class Factorise {
 public:
  // pattern of the matrix to factorise, permuted; managed outside of
  // Factorise, so that it is built once for each symbolic factorisation
  PermutedMatrix& matrix_;

  // values of the input matrix, read through matrix_.src(); owned by the
  // caller, valid during the factorisation
  const double* val_input_;
  Int n_{};

  // symbolic factorisation
  const Symbolic& S_;

  // numerical factorisation, which receives the result
  Numeric& num_;
  Int64 num_bytes_{};

  // generated elements, aka Schur complements, when the tree is processed in
  // parallel. Managed outside of Factorise, so that it can be reused for all
  // ipm iterations.
  ParallelCliques& cliques_;

  // columns of L, stored as dense supernodes
  // This memory is managed outside of Factorise, so that it can be reused for
  // all ipm iterations.
  FactorStorage& factor_;

  // one norm of the original matrix, sets the dynamic regularisation threshold
  double M_norm1_{};

  // The outputs below are the vectors of the Numeric object, written in place,
  // so that their memory is reused by all factorisations.

  // swaps of columns for each supernode, ordered locally within a block, one
  // entry per column
  std::vector<Int>& swaps_;

  // Information about 2x2 pivots, one entry per column.
  // If pivot_2x2[i] == 0, 1x1 pivot was used.
  // If pivot_2x2[i] != 0, 2x2 pivot was used and pivot_2x2[i] stores
  //  the off-diagonal pivot entry (of the 2x2 inverse).
  std::vector<double>& pivot_2x2_;

  // regularisation
  std::vector<double>& total_reg_;

  // 1x1 pivots before regularisation, infinite for 2x2 pivots
  std::vector<double>& unreg_pivots_;

  // static regularisation of each pivot, permuted. Managed outside of
  // Factorise, so that it can be reused for all ipm iterations.
  std::vector<double>& static_reg_;

  // flag to stop computation
  std::atomic<bool> flag_stop_{false};

  // the computation stopped because the memory limit was reached
  std::atomic<bool> out_of_memory_{false};

  // the input is not compatible with the symbolic factorisation
  bool invalid_input_ = false;

  const Logger& logger_;
  DataCollector& data_;
  const FHoptions& FH_opt_;

  // stacks of cliques, see FactoriseMemory
  std::vector<CliqueStack>& stacks_;

  // scratch memory of the dense kernels, managed outside of Factorise
  ScratchArena& scratch_;

  // all the memory of the factorisation, to check it against the limit
  const FactoriseMemory& memory_;

  // true if holding extra_bytes more would exceed the memory limit
  bool exceedsMemoryLimit(Int64 extra_bytes) const;

  enum class NodeKind { kSerial, kSingle, kGroupMember, kGroupHead };
  struct NodeContext {
    NodeKind kind;
    CliqueStack* stack;
    Int group;
    highs::parallel::TaskGroup* children_tg;

    bool single() const { return kind == NodeKind::kSingle; }
    bool inGroup() const {
      return kind == NodeKind::kGroupMember || kind == NodeKind::kGroupHead;
    }
    bool cliqueOnStack() const {
      return kind == NodeKind::kSerial || kind == NodeKind::kGroupMember;
    }
  };

  double* getClique(Int sn, const NodeContext& node, bool parallel);
  const double* getChildClique(Int child_sn, const NodeContext& node);
  void freeChildClique(Int child_sn, const NodeContext& node);

  void processTreeSerial();
  bool initGroupStacks();
  void processTreeParallel();
  void processTask(Int sn);
  void processSingleChain(Int top);
  void processGroup(Int group);
  void processSupernode(Int sn, const NodeContext& node);
  void processSupernodeTask(Int sn, const NodeContext& node);

 public:
  Factorise(const Symbolic& S, Numeric& num, Int n, Int nz, const Int* rows,
            const Int* ptr, const double* val, FactoriseMemory& memory,
            const FHoptions& FH_opt, const Logger& logger, DataCollector& data);

  // see ReturnValues.h
  Int run();
};

}  // namespace hipo

#endif
