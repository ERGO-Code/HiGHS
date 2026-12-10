#ifndef FACTORHIGHS_SOLVE_HANDLER_H
#define FACTORHIGHS_SOLVE_HANDLER_H

#include <vector>

#include "DataCollector.h"
#include "FactorHighsOptions.h"
#include "FactorStorage.h"
#include "Symbolic.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

// Interface class to handle different formats of dense matrices during the
// solve phase.
// Any implementation of a specific format needs to define:
// - forwardSolve  : to perform the solve with matrix L
// - backwardSolve : to perform the solve with matrix L^T
// - diagSolve     : to perform the solve with matrix D

class SolveHandler {
 protected:
  const Symbolic& S_;
  const FactorStorage& factor_;
  DataCollector& data_;

  const FHoptions& options_;

 public:
  SolveHandler(const Symbolic& S, const FactorStorage& factor,
               DataCollector& data, const FHoptions& options)
      : S_{S}, factor_{factor}, data_{data}, options_{options} {}

  // avoid copies
  SolveHandler(const SolveHandler&) = delete;
  SolveHandler& operator=(const SolveHandler&) = delete;

  // virtual destructor
  virtual ~SolveHandler() = default;

  // =================================================================
  // Pure virtual functions.
  // These need to be defined by any derived class.
  // =================================================================
  virtual void forwardSolve(double* x) const = 0;
  virtual void backwardSolve(double* x) const = 0;
  virtual void diagSolve(double* x) const = 0;

  virtual void inertia(Int& pos, Int& neg, Int& zero, double tol) const = 0;

  // memory held, in bytes
  virtual Int64 heldBytes() const { return 0; }
};

}  // namespace hipo

#endif