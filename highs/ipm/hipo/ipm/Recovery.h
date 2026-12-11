#ifndef HIPO_RECOVERY_H
#define HIPO_RECOVERY_H

#include <limits>
#include <vector>

#include "IterationReport.h"
#include "Parameters.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

enum class RecoveryAction {
  kNone,
  kDropBadPivots,
  kIncreaseReg,
  kDecreaseLocalReg,
  kDecreaseReg,
  kUndoDecreaseReg,
  kRecentre,
  kSwitchFactorisation,
  kTerminate,
};

// Properties of each action.
//
// Escalation chains, following next:
//   numerical issues:     drop   -> reg+ -> switch -> --------> stop
//   stagnation:           centre ---------> switch -> (reg+) -> stop
//   absorbed rows/cols:   lreg-
//
// Primal regularisation scale:
//   reg+      x kRegIncreaseFactor, Rp and Rd, at most kMaxRegChanges times
//               1 -> 1e2 -> 1e4
//   reg-      / kRegDecreaseFactor, Rp only, after kCleanIterBeforeRegDecrease
//             clean iterations or while dinf lags mu, while a reg-undo is
//             left; stops at 1
//               1e4 -> 1e3 -> 1e2 -> 1e1 -> 1
//   reg-undo  x kRegDecreaseFactor, Rp only, if I or W, or no step of at least
//             kRegUndoAlpha, follows a reg-; at most kMaxRegUndos times
//               reverts the last reg-, e.g. 1e2 -> 1e3
struct ActionProperties {
  const char* name;
  bool reset_to_best;
  Int max_times;
  RecoveryAction next;
};

inline ActionProperties actionProperties(RecoveryAction action) {
  // each row and column has a floor on its regularisation, so lreg- needs no
  // limit; reg- stops at the base scale, so it needs no limit.
  const Int no_limit = std::numeric_limits<Int>::max();
  switch (action) {
    case RecoveryAction::kNone:
      return {"none", false, 0, RecoveryAction::kNone};
    case RecoveryAction::kDropBadPivots:
      return {"drop", false, 1, RecoveryAction::kIncreaseReg};
    case RecoveryAction::kIncreaseReg:
      return {"reg+", false, kMaxRegChanges,
              RecoveryAction::kSwitchFactorisation};
    case RecoveryAction::kDecreaseLocalReg:
      return {"lreg-", false, no_limit, RecoveryAction::kNone};
    case RecoveryAction::kDecreaseReg:
      return {"reg-", false, no_limit, RecoveryAction::kNone};
    case RecoveryAction::kUndoDecreaseReg:
      return {"reg-undo", false, kMaxRegUndos, RecoveryAction::kNone};
    case RecoveryAction::kRecentre:
      return {"centre", false, 1, RecoveryAction::kSwitchFactorisation};
    case RecoveryAction::kSwitchFactorisation:
      return {"switch", true, 1, RecoveryAction::kTerminate};
    case RecoveryAction::kTerminate:
      return {"stop", true, 1, RecoveryAction::kNone};
  }
  return {"?", false, 0, RecoveryAction::kNone};
}

// Actions that the current linear solver allows.
struct SolverCapabilities {
  bool can_switch = false;
  bool can_drop_pivots = false;
  bool can_decrease_reg = false;
};

// Keeps track of the actions chosen to recover from the issues detected, and
// decides which action to take next.
struct Recovery {
  // ===================================================================================
  // Choose the action for the issues in report, record it in proposed_actions
  // and return it; Solver::applyAction applies it.
  // Each issue enters the chain of actions (see ActionProperties) at an entry,
  // and the first action from there that capabilities allow and that is not
  // used up (chosen max_times already) is chosen. Entries, in decreasing order
  // of priority; the first issue with an action available is acted upon:
  //  1. after reg-, with no reg+ or reg-undo since: I or W, or no step of at
  //     least kRegUndoAlpha since reg-: reg-undo;
  //  2. stagnation, with I or W in the last kActionNumericalWindow iterations:
  //     drop; I or W in that window with a step below kShortStepAlpha counts
  //     as stagnation, but cannot lead to stop;
  //  3. stagnation: centre with C and without L, otherwise switch; reg+ is
  //     tried before stop;
  //  4. I or W without stagnation: drop only, since changing the regularisation
  //     can stop an ipm that is still progressing;
  //  5. After reg+, enough clean iterations, or dinf lagging mu (see
  //     Solver::sigmaInfeasLag): reg-, while a reg-undo is still available to
  //     protect it.
  //  6. A: lreg-.
  // F is not acted upon here: Solver::shortStepGuard deals with nearly free
  // columns when they block the step.
  // No action is chosen within kActionPatience iterations of the previous one;
  // lreg- only delays another lreg-.
  // Only the actions whose properties say so (switch, stop) reset to the best
  // iterate.
  // ===================================================================================
  struct ProposedAction {
    RecoveryAction action;
    Int iter;
    bool reset_to_best;
  };
  ProposedAction proposeAction(const IterationReport& report,
                               const SolverCapabilities& capabilities);
  std::vector<ProposedAction> proposed_actions;

 private:
  // last iteration with I or W
  bool numerical_trouble_seen = false;
  Int last_numerical_trouble_iter = 0;
  Int streak_of_clean_iter = 0;

  // a step of at least kRegUndoAlpha since the last reg-
  bool long_step_since_decrease = true;

  // capabilities allow action and it is not used up
  bool available(RecoveryAction action,
                 const SolverCapabilities& capabilities) const;

  // first action from entry along the chain that capabilities allow and that
  // is not used up; kNone if there is none
  RecoveryAction firstAvailable(RecoveryAction entry,
                                const SolverCapabilities& capabilities) const;

  // fewer than kActionPatience iterations since the previous action that
  // delays action; lreg- only delays another lreg-
  bool waitingForPreviousAction(Int iter, RecoveryAction action) const;

  Int timesProposed(RecoveryAction action) const;

  // the most recent of reg+, reg- and reg-undo; kNone if none was proposed
  RecoveryAction lastRegChange() const;
};

}  // namespace hipo

#endif
