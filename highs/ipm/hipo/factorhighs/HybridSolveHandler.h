#ifndef FACTORHIGHS_HYBRID_SOLVE_HANDLER_H
#define FACTORHIGHS_HYBRID_SOLVE_HANDLER_H

#include "ScratchArena.h"
#include "SolveHandler.h"

namespace hipo {

// Pivoting information of the factorisation, one entry per column; supernode sn
// owns the entries from snStart(sn).
struct FactorPivots {
  const std::vector<Int>& swaps;
  // any_swaps[snStart(sn) + j] is nonzero if block j of supernode sn has a swap
  const std::vector<char>& any_swaps;
  const std::vector<double>& pivot_2x2;
};

class HybridSolveHandler final : public SolveHandler {
  const std::vector<Int>& swaps_;
  const std::vector<char>& any_swaps_;
  const std::vector<double>& pivot_2x2_;

  // gemv workspaces come from the arena; they never live across a taskWait,
  // so each thread holds at most one at a time
  ScratchArena& scratch_;

  mutable std::vector<std::vector<Int>> task_rows_;
  mutable std::vector<std::vector<double>> task_vals_;

  void processForwardTask(Int task, double* x) const;
  void processBackwardTask(Int task, double* x) const;

  void processForwardSn(Int sn, double* x, double* work, Int task = -1,
                        Int end_col_in_task = -1) const;
  void processBackwardSn(Int sn, double* x, double* work) const;
  void processDiagSn(Int sn, double* x) const;

 public:
  void forwardSolve(double* x) const override;
  void backwardSolve(double* x) const override;
  void diagSolve(double* x) const override;
  void inertia(Int& pos, Int& neg, Int& zero, double tol) const override;
  Int64 heldBytes() const override;

  HybridSolveHandler(const Symbolic& S, const FactorStorage& factor,
                     const FactorPivots& pivots, DataCollector& data,
                     const FHoptions& options, ScratchArena& scratch);
};

}  // namespace hipo

#endif