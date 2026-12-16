#ifndef HIPO_DIAGNOSTICS_H
#define HIPO_DIAGNOSTICS_H

#include <sstream>
#include <vector>

#include "IterationHistory.h"
#include "IterationReport.h"
#include "Model.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

struct Iterate;

struct Diagnostics {
  const Model& model;

  // outcome of the residual reduction test in the last kBadResWindow
  // iterations: bit i is set if the test failed i iterations ago
  Int bad_res_history{};

  // quantities measured by the progress test
  enum ProgressQuantity {
    kPinf,
    kDinf,
    kMu,
    kDrop,
    kGap,
    kNumProgressQuantities
  };

  // a quantity at the current iteration
  struct ProgressInput {
    const char* name;
    double value;    // value whose decrease counts as progress
    bool above_tol;  // whether the quantity still needs to decrease
    bool available;  // whether it is measured at this iteration
  };

  // data for progress test, for each quantity:
  // - values in the last kProgressMaxIter + 1 iterations in which the quantity
  //   was available, oldest first;
  // - whether the quantity was above its tolerance in the same iterations;
  // - best value and the iteration at which it was set.
  std::vector<double> progress_history[kNumProgressQuantities];
  std::vector<HighsBool> above_tol_history[kNumProgressQuantities];
  double progress_ref[kNumProgressQuantities]{kHighsInf, kHighsInf, kHighsInf,
                                              kHighsInf, kHighsInf};
  Int progress_iter[kNumProgressQuantities]{};

  // data for frozen test, in the last kProgressMaxIter + 1 iterations, oldest
  // first
  struct FrozenPoint {
    double pinf, dinf, pdgap;
  };
  std::vector<FrozenPoint> frozen_history;

  explicit Diagnostics(const Model& model_input);

  // ===================================================================================
  // Detect stagnation and add to report:
  // - kBadResReduction, if residualReductionTest failed in at least
  //   kBadResMaxIter of the last kBadResWindow iterations, and neither pinf
  //   nor dinf passed the window part of progressTest;
  // - kLargeResIncrease, if residualReductionTest found a residual increased
  //   by more than a factor kResReductionLargeIncrease;
  // - kNoProgress and kOscillation, if the window and best-value parts of
  //   progressTest failed;
  // - kNoProgress, if frozenTest found the iterate not moving.
  // Must be called after the step, while it.delta still holds the direction.
  // ===================================================================================
  void stagnation(const Iterate& it, Int iter, double feas_tol, double opt_tol,
                  double crossover_tol, IterationReport& report,
                  std::stringstream& log_stream);

  // ===================================================================================
  // Add kDivergence to report if mu is larger than its best value by a factor
  // kDivergeTol, or, after iteration 5, an objective is larger than the other
  // by a factor kDivergeTol^2.
  // ===================================================================================
  void divergence(const Iterate& it, Int iter, IterationReport& report) const;

  // ===================================================================================
  // Detect numerical trouble in the linear solves and factorisation of the last
  // iteration, from its record, and add to report:
  // - kVeryInaccurateSolve, if cw_error > kVeryInaccurateSolveTol, otherwise
  //   kInaccurateSolve, if cw_error > kInaccurateSolveTol;
  // - kWrongInertia, if at least max(kWrongInertiaMinPivots,
  //   kWrongInertiaFraction * num_pivots) 1x1 pivots have the wrong sign, or
  //   the inertia is off by as much;
  // - kAbsorbed, if a row or column has its residual absorbed by the
  //   regularisation;
  // - kManyNearFree, for LPs, if there are more nearly free columns than rows
  //   (near optimality, up to m basic columns are nearly free).
  // ===================================================================================
  void numerical(const Iterate& it, IterationReport& report,
                 std::stringstream& log_stream) const;

  // ===================================================================================
  // Add kPoorCentrality to report if more than a fraction
  // kPoorCentralityFraction of the products xj * zj / mu are outside
  // [kSmallProduct, kLargeProduct] and a stepsize is below
  // kPoorCentralityAlpha.
  // ===================================================================================
  void centrality(const Iterate& it, IterationReport& report,
                  std::stringstream& log_stream) const;

  // ===================================================================================
  // Check that the step reduced the residuals by at least a fraction of what
  // the stepsizes predict:
  //  ||rk_new|| <= max( (1 - eta * alpha) * ||rk_old||, floor )
  // with alpha_primal for k=1,2,3 and alpha_dual for k=4. Stepsizes and norms
  // before and after the step are taken from record; an iteration abandoned
  // before the step has zero stepsizes and is skipped.
  // Sets large_increase if a residual increased by more than a factor
  // kResReductionLargeIncrease.
  // Must be called after the step, while it.delta still holds the direction.
  // ===================================================================================
  bool residualReductionTest(const Iterate& it, const IterationRecord& record,
                             double feas_tol, bool& large_increase,
                             std::stringstream& log_stream) const;

  // ===================================================================================
  // Check progress of these quantities:
  // - pinf and dinf, above feas_tol;
  // - mu, measuring the gap, while pdgap is above opt_tol;
  // - infeas_drop, when it is computed, above crossover_tol;
  // - pdgap at points with pinf and dinf below kProgressGapFeasFactor times
  //   feas_tol, above opt_tol, once its window is full; its window restarts
  //   at any other point.
  // A quantity is tracked if it is above its tolerance, or was at the start of
  // its window; if none is, all are tracked. The test fails if no tracked
  // quantity passes:
  // - the window test: at some point in the last kProgressMaxIter iterations,
  //   it was smaller by a factor kProgressFactor than kProgressMaxIter
  //   iterations ago, or
  // - the best test: it improved its best value by a factor kProgressFactor
  //   in the last kProgressBestMaxIter iterations (this detects quantities
  //   that oscillate).
  // History and best values are recorded for every available quantity, tracked
  // or not, and are reset only by clear(), apart from the pdgap window.
  // Sets no_window_progress and no_best_progress if the two tests failed, and
  // feas_progress if pinf or dinf passed the window test.
  // ===================================================================================
  bool progressTest(const Iterate& it, Int iter, double feas_tol,
                    double opt_tol, double crossover_tol,
                    bool& no_window_progress, bool& no_best_progress,
                    bool& feas_progress, std::stringstream& log_stream);

  // steps of progressTest: record quantity k, choose the tracked quantities,
  // run the two tests on quantity k
  void recordProgress(Int k, const ProgressInput& input, Int iter);
  void trackedQuantities(const ProgressInput* input, bool* tracked) const;
  bool windowPassed(Int k) const;
  bool bestPassed(Int k, Int iter) const;

  // ===================================================================================
  // Check if the iterate is not moving: in the last kProgressMaxIter
  // iterations, pinf, dinf and pdgap each changed by less than a fraction
  // kFrozenTol of their largest value. mu can keep falling at such a point,
  // e.g. while Theta diverges, so progressTest does not detect it.
  // ===================================================================================
  bool frozenTest(const Iterate& it, std::stringstream& log_stream);

  // ===================================================================================
  // Clear the data used by the tests. The windows of the progress test restart
  // from iteration iter.
  // ===================================================================================
  void clear(Int iter);
};

}  // namespace hipo

#endif
