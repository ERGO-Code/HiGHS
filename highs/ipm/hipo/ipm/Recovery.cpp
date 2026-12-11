#include "Recovery.h"

namespace hipo {

static bool allowedBy(RecoveryAction action,
                      const SolverCapabilities& capabilities) {
  if (action == RecoveryAction::kSwitchFactorisation)
    return capabilities.can_switch;
  if (action == RecoveryAction::kDropBadPivots)
    return capabilities.can_drop_pivots;
  if (action == RecoveryAction::kDecreaseReg)
    return capabilities.can_decrease_reg;
  return true;
}

Int Recovery::timesProposed(RecoveryAction action) const {
  Int count = 0;
  for (const ProposedAction& proposed : proposed_actions)
    if (proposed.action == action) ++count;
  return count;
}

RecoveryAction Recovery::lastRegChange() const {
  for (auto p = proposed_actions.rbegin(); p != proposed_actions.rend(); ++p)
    if (p->action == RecoveryAction::kIncreaseReg ||
        p->action == RecoveryAction::kDecreaseReg ||
        p->action == RecoveryAction::kUndoDecreaseReg)
      return p->action;
  return RecoveryAction::kNone;
}

bool Recovery::available(RecoveryAction action,
                         const SolverCapabilities& capabilities) const {
  return allowedBy(action, capabilities) &&
         timesProposed(action) < actionProperties(action).max_times;
}

RecoveryAction Recovery::firstAvailable(
    RecoveryAction entry, const SolverCapabilities& capabilities) const {
  for (RecoveryAction action = entry; action != RecoveryAction::kNone;
       action = actionProperties(action).next) {
    if (available(action, capabilities)) return action;
  }
  return RecoveryAction::kNone;
}

// I or W: the linear solver is in trouble
static bool hasNumericalTrouble(const IterationReport& report) {
  return report.has(IssueType::kVeryInaccurateSolve) ||
         report.has(IssueType::kWrongInertia);
}

bool Recovery::waitingForPreviousAction(Int iter, RecoveryAction action) const {
  for (auto p = proposed_actions.rbegin(); p != proposed_actions.rend(); ++p) {
    if (iter - p->iter >= kActionPatience) return false;

    // p is within the window
    if (p->action != RecoveryAction::kDecreaseLocalReg ||
        action == RecoveryAction::kDecreaseLocalReg)
      return true;
  }
  return false;
}

Recovery::ProposedAction Recovery::proposeAction(
    const IterationReport& report, const SolverCapabilities& capabilities) {
  const Int iter = report.iter;

  if (hasNumericalTrouble(report)) {
    numerical_trouble_seen = true;
    last_numerical_trouble_iter = iter;
  }
  const bool recent_numerical_trouble =
      numerical_trouble_seen &&
      iter - last_numerical_trouble_iter < kActionNumericalWindow;

  if (report.clean())
    ++streak_of_clean_iter;
  else
    streak_of_clean_iter = 0;

  if (report.alpha_min >= kRegUndoAlpha) long_step_since_decrease = true;

  // Issues in decreasing order of priority; the first one for which an action
  // can be chosen is acted upon.
  RecoveryAction action = RecoveryAction::kNone;

  // 1: reg- brought numerical trouble, or made the steps collapse
  const bool undo_decrease =
      (hasNumericalTrouble(report) || !long_step_since_decrease) &&
      lastRegChange() == RecoveryAction::kDecreaseReg &&
      available(RecoveryAction::kUndoDecreaseReg, capabilities);

  // 2, 3: stagnation. Recentring helps only if the point is poorly centred,
  // and L is too urgent for it. Numerical trouble with a short step counts as
  // stagnation, without waiting for N.
  const bool short_step_trouble =
      recent_numerical_trouble && report.alpha_min < kShortStepAlpha;
  if (undo_decrease) {
    action = RecoveryAction::kUndoDecreaseReg;
  } else if (report.stagnation() || short_step_trouble) {
    const bool try_recentre = report.has(IssueType::kPoorCentrality) &&
                              !report.has(IssueType::kLargeResIncrease);
    RecoveryAction entry = RecoveryAction::kSwitchFactorisation;
    if (recent_numerical_trouble)
      entry = RecoveryAction::kDropBadPivots;
    else if (try_recentre)
      entry = RecoveryAction::kRecentre;
    action = firstAvailable(entry, capabilities);

    // try reg+ before stop, e.g. for stagnation without numerical trouble when
    // switch is unavailable or used up
    if (action == RecoveryAction::kTerminate &&
        available(RecoveryAction::kIncreaseReg, capabilities))
      action = RecoveryAction::kIncreaseReg;

    // a short step alone is not enough to stop
    if (action == RecoveryAction::kTerminate && !report.stagnation())
      action = RecoveryAction::kNone;
  } else if (hasNumericalTrouble(report)) {
    // 4: numerical trouble without stagnation. The ipm is still progressing,
    // and changing the regularisation can stop it, but bad pivots can be
    // dropped.
    if (available(RecoveryAction::kDropBadPivots, capabilities))
      action = RecoveryAction::kDropBadPivots;
  }

  // 5: regularisation was increased and iterations have been clean for some
  // time, so decrease regularisation, only if reg-undo can still revert it
  if (action == RecoveryAction::kNone &&
      timesProposed(RecoveryAction::kIncreaseReg) > 0 &&
      streak_of_clean_iter >= kCleanIterBeforeRegDecrease) {
    if (available(RecoveryAction::kDecreaseReg, capabilities) &&
        available(RecoveryAction::kUndoDecreaseReg, capabilities))
      action = RecoveryAction::kDecreaseReg;
  }

  // 6: absorbed rows or columns
  if (action == RecoveryAction::kNone && report.has(IssueType::kAbsorbed))
    action = firstAvailable(RecoveryAction::kDecreaseLocalReg, capabilities);

  if (action != RecoveryAction::kNone && waitingForPreviousAction(iter, action))
    action = RecoveryAction::kNone;

  const ProposedAction proposed{action, iter,
                                actionProperties(action).reset_to_best};
  if (action != RecoveryAction::kNone) proposed_actions.push_back(proposed);

  if (action == RecoveryAction::kIncreaseReg ||
      action == RecoveryAction::kUndoDecreaseReg)
    streak_of_clean_iter = 0;
  if (action == RecoveryAction::kDecreaseReg) long_step_since_decrease = false;

  return proposed;
}

}  // namespace hipo
