/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HighsSolve.cpp
 * @brief Class-independent utilities for HiGHS
 */

#include "HighsExternalApi.h"
#include "ipm/IpxWrapper.h"
#include "lp_data/HighsSolutionDebug.h"
#include "mip/HighsMipSolver.h"
#include "model/HighsHessianUtils.h"
#include "pdlp/CupdlpWrapper.h"
#include "pdlp/HiPdlpWrapper.h"
#include "qpsolver/QpAsmWrapper.h"
#include "simplex/HApp.h"
#include "util/HighsSolverSelect.h"
#include "util/HighsUndoStack.h"

// Calls solve(), returning its status. Any exception is logged and
// converted to kError, with model_status set accordingly
template <typename Solve>
HighsStatus solveCatchCall(const HighsLogOptions& log_options,
                           const char* solve_string,
                           HighsModelStatus& model_status, Solve&& solve) {
  try {
    return solve();
  } catch (const std::exception& exception) {
    model_status = handleExceptionIsOom(log_options, solve_string, exception)
                       ? HighsModelStatus::kMemoryLimit
                       : HighsModelStatus::kSolveError;
  } catch (const HighsTask::Interrupt&) {
    highsLogDev(log_options, HighsLogType::kError,
                "HighsTask interrupt when solving with %s\n", solve_string);
    model_status = HighsModelStatus::kSolveError;
  } catch (...) {
    highsLogUser(log_options, HighsLogType::kError, "Unknown exception in %s\n",
                 solve_string);
    model_status = HighsModelStatus::kSolveError;
  }
  return HighsStatus::kError;
}

// Automatic solver selection. When called from Highs::run,
// solver_object.lp_ is the presolved LP (if presolve has reduced it).
// Solve by recursion, so that the IPM fallback and clean-up logic in
// solveLp is shared with explicit solver choices. HiPO falls back to
// IPX if it's not available.
static HighsStatus solveLpWithSelection(HighsLpSolverObject& solver_object) {
  HighsOptions& options = solver_object.options_;
  const HighsLp& lp = solver_object.lp_;
  // Highs::run skips presolve if there is a basis, on the basis that
  // solver = "choose" will use it, so simplex must be used. If a basis is
  // required, IPM only yields one via crossover. An LP without constraints
  // is solved directly. In these cases there's nothing to select
  const bool use_simplex = solver_object.basis_.useful ||
                           (options.solver_select_require_basis &&
                            options.run_crossover == kHighsOffString) ||
                           !lp.num_row_ || lp.numNz() == 0;
  HighsSolverSelect selected_solver =
      use_simplex ? HighsSolverSelect::kDualSimplex
                  : selectSolver(lp, static_cast<SolverSelectStrategy>(
                                         options.solver_select_strategy));
  if (selected_solver == HighsSolverSelect::kHipo &&
      !HighsExternalApi::isAvailable<HighsExtras::hipo>())
    selected_solver = HighsSolverSelect::kIpx;
  const bool selected_ipm = selected_solver != HighsSolverSelect::kDualSimplex;

  // Restore the user's options however this returns, even by an exception
  HighsUndoStack options_undo;
  options_undo.save(options.solver);
  // With IPX to fall back on, HiPO shouldn't try what won't fit in memory
  options_undo.set(options.hipo_limit_to_available_memory, true);
  auto solveWith = [&](const std::string& solver) {
    options.solver = solver;
    return solveLp(solver_object);
  };
  const std::string& selected_solver_string =
      selected_solver == HighsSolverSelect::kIpx    ? kIpxString
      : selected_solver == HighsSolverSelect::kHipo ? kHipoString
                                                    : kSimplexString;
  if (!use_simplex)
    highsLogUser(options.log_options, HighsLogType::kInfo,
                 "Solver selection (strategy %d) chose \"%s\"\n",
                 int(options.solver_select_strategy),
                 selected_solver_string.c_str());
  const HighsInt simplex_iteration_count =
      solver_object.highs_info_.simplex_iteration_count;
  HighsStatus status = solveWith(selected_solver_string);

  // IPX needs far less memory than HiPO, whose factorisation can fill in
  if (selected_solver == HighsSolverSelect::kHipo &&
      solver_object.model_status_ == HighsModelStatus::kMemoryLimit) {
    highsLogUser(options.log_options, HighsLogType::kWarning,
                 "Selected HiPO ran out of memory, so use IPX\n");
    status = solveWith(kIpxString);
  }

  // The user didn't ask for IPM, so its failure must not end the solve. It
  // can also end without a basis, as when crossover isn't run. If one is
  // required, simplex must find it and confirm any claim of infeasibility:
  // in the MIP solver, the next LP would otherwise select IPM again, and a
  // node could be pruned with no proof. Presolve assumed that crossover would
  // yield a basis if it's on, so duals from IPM alone can't be trusted either.
  // Without crossover, IPM may not tell unbounded from infeasible, which
  // is only an answer if allow_unbounded_or_infeasible is set. An imprecise
  // IPM result, which solveLp only cleans up when crossover is allowed, is
  // no answer
  const HighsModelStatus model_status = solver_object.model_status_;
  const bool undecided =
      (model_status == HighsModelStatus::kUnboundedOrInfeasible &&
       !options.allow_unbounded_or_infeasible) ||
      model_status == HighsModelStatus::kUnknown;
  const bool claim_needs_basis =
      options.solver_select_require_basis &&
      (model_status == HighsModelStatus::kOptimal ||
       model_status == HighsModelStatus::kInfeasible ||
       model_status == HighsModelStatus::kUnbounded ||
       model_status == HighsModelStatus::kUnboundedOrInfeasible);
  const bool optimal_needs_basis = options.run_crossover == kHighsOnString &&
                                   model_status == HighsModelStatus::kOptimal;
  const bool solved_without_basis =
      undecided || (!solver_object.basis_.valid &&
                    (claim_needs_basis || optimal_needs_basis));
  // With solver_select_require_basis, as in the MIP solver, IPM's
  // iteration limit is a budget, after which simplex continues within the
  // LP's own limit
  const bool used_ipm_budget =
      options.solver_select_require_basis &&
      model_status == HighsModelStatus::kIterationLimit;
  // If solveLp has already cleaned up with simplex, its result stands,
  // rather than run simplex a second time
  const bool simplex_ran = solver_object.highs_info_.simplex_iteration_count >
                           simplex_iteration_count;
  if (selected_ipm && !simplex_ran &&
      (status == HighsStatus::kError || solved_without_basis ||
       used_ipm_budget)) {
    highsLogUser(
        options.log_options, HighsLogType::kWarning,
        "Selected IPM ended with model status \"%s\" and %s basis, so use "
        "simplex\n",
        utilModelStatusToString(model_status).c_str(),
        solver_object.basis_.valid ? "a" : "no");
    status = solveWith(kSimplexString);
  }
  return status;
}

// The method below runs the simplex, IPX, HiPO or PDLP solver on the LP
HighsStatus solveLp(HighsLpSolverObject& solver_object) {
  HighsStatus return_status = HighsStatus::kOk;
  HighsLp& lp = solver_object.lp_;
  HighsStatus call_status;
  HighsOptions& options = solver_object.options_;
  HighsProfiling* profiling = solver_object.profiling_;
  const bool unconstrained = lp.numNz() == 0;
  assert(lp.num_row_ > 0 || unconstrained);

  // The analytic centre calculation always uses IPX
  if (!unconstrained && options.solver == kHighsChooseString &&
      useSolverSelection(options.solver_select_strategy) &&
      !options.run_centring)
    return solveLpWithSelection(solver_object);

  // Reset unscaled model status and solution params - except for
  // iteration counts
  resetModelStatusAndHighsInfo(solver_object);
  highsLogUser(options.log_options, HighsLogType::kInfo,
               (solver_object.message_ + "\n").c_str());
  if (options.highs_debug_level > kHighsDebugLevelMin) {
    // Shouldn't have to check validity of the LP since this is done when it is
    // loaded or modified
    call_status = assessLp(lp, options);
    // If any errors have been found or normalisation carried out,
    // call_status will be ERROR or WARNING, so only valid return is OK.
    assert(call_status == HighsStatus::kOk);
    return_status = interpretCallStatus(options.log_options, call_status,
                                        return_status, "assessLp");
    if (return_status == HighsStatus::kError) return return_status;
  }
  const bool use_only_ipm = useIpm(options.solver) || options.run_centring;
  bool use_hipo = useHipo(options, kSolverString, lp);

  const bool use_ipx = use_only_ipm && !use_hipo;
  // Now actually solve LPs!
  //
  // lambda for solving LP by simplex
  auto simplexSolve = [&]() -> HighsStatus {
    return_status = HighsStatus::kOk;
    call_status = solveCatchCall(options.log_options, "Simplex",
                                 solver_object.model_status_,
                                 [&] { return solveLpSimplex(solver_object); });
    return_status = interpretCallStatus(options.log_options, call_status,
                                        return_status, "solveLpSimplex");
    if (return_status == HighsStatus::kError) return return_status;
    if (!isSolutionRightSize(lp, solver_object.solution_)) {
      highsLogUser(options.log_options, HighsLogType::kError,
                   "Inconsistent solution returned from solver\n");
      return_status = HighsStatus::kError;
    }
    return return_status;
  };
  if (unconstrained) {
    // LP is unconstrained due to having an empty or zero constraint
    // matrix, so solve directly
    return_status = solveUnconstrainedLp(solver_object);
    if (return_status == HighsStatus::kError) return return_status;
  } else if (use_only_ipm || usePdlp(options.solver)) {
    // Use IPM or PDLP
    if (use_only_ipm) {
      // Use IPM to solve the LP
      if (use_hipo) {
        // Use HiPO to solve the LP
        call_status = solveCatchCall(
            options.log_options, "HiPO(LP)", solver_object.model_status_,
            [&] { return solveLpHipo(solver_object); });
        return_status = interpretCallStatus(options.log_options, call_status,
                                            return_status, "solveLpHipo");
      } else if (use_ipx) {
        // Use IPX to solve the LP
        call_status = solveCatchCall(options.log_options, "IPX",
                                     solver_object.model_status_,
                                     [&] { return solveLpIpx(solver_object); });
        return_status = interpretCallStatus(options.log_options, call_status,
                                            return_status, "solveLpIpx");
      }
    } else {
      // Use cuPDLP-C or HiPDLP to solve the LP
      profiling->start(kSubSolverPdlp);
      if (options.solver == kPdlpString) {
        call_status = solveCatchCall(
            options.log_options, "cuPDLP-C", solver_object.model_status_,
            [&] { return solveLpCupdlp(solver_object); });
      } else {
        call_status = solveCatchCall(
            options.log_options, "HiPDLP", solver_object.model_status_,
            [&] { return solveLpHiPdlp(solver_object); });
      }
      profiling->stop(kSubSolverPdlp);
      return_status = interpretCallStatus(options.log_options, call_status,
                                          return_status, "solveLp-Pdlp");
    }
    // Check for error return
    if (return_status == HighsStatus::kError) return return_status;

    // Non-error return requires a primal solution
    assert(solver_object.solution_.value_valid);

    if (useIpm(options.solver) || options.run_centring) {
      // Setting the IPM-specific values of (highs_)info_ has been done in
      // solveLpHipo/Ipx
      const bool unwelcome_ipx_status =
          solver_object.model_status_ == HighsModelStatus::kUnknown ||
          (solver_object.model_status_ ==
               HighsModelStatus::kUnboundedOrInfeasible &&
           !options.allow_unbounded_or_infeasible);
      if (unwelcome_ipx_status) {
        // When performing an analytic centre calculation, the setting
        // of options.run_crossover is ignored, so simplex clean-up is
        // not possible - or desirable, anyway!
        highsLogUser(
            options.log_options, HighsLogType::kWarning,
            "Unwelcome IPX status of %s: basis is %svalid; solution is "
            "%svalid; run_crossover is \"%s\"\n",
            utilModelStatusToString(solver_object.model_status_).c_str(),
            solver_object.basis_.valid ? "" : "not ",
            solver_object.solution_.value_valid ? "" : "not ",
            options.run_centring ? kHighsOffString.c_str()
                                 : options.run_crossover.c_str());
        const bool allow_simplex_cleanup =
            options.run_crossover != kHighsOffString && !options.run_centring;
        if (allow_simplex_cleanup) {
          // IPX has returned a model status that HiGHS would rather
          // avoid, so perform simplex clean-up if crossover was allowed.
          //
          // This is an unusual situation, and the cost will usually be
          // acceptable. Worst case is if crossover wasn't run, in which
          // case there's no basis to start simplex
          //
          // ToDo: Check whether simplex can exploit the primal solution
          // returned by HiPO/IPX
          highsLogUser(options.log_options, HighsLogType::kWarning,
                       "IPM solution is imprecise, so clean up with simplex\n");
          return_status = simplexSolve();
          if (return_status == HighsStatus::kError) return return_status;
        }  // options.run_crossover == kHighsOnString
           // clang-format off
      }  // unwelcome_ipx_status
      // clang-format on
    }
  } else {
    // Use Simplex
    return_status = simplexSolve();
    if (return_status == HighsStatus::kError) return return_status;
  }
  // Analyse the HiGHS (basic) solution
  if (debugHighsLpSolution(solver_object) == HighsDebugStatus::kLogicalError)
    return_status = HighsStatus::kError;
  return return_status;
}

// Solves an unconstrained LP without scaling, setting HighsBasis, HighsSolution
// and HighsInfo
HighsStatus solveUnconstrainedLp(HighsLpSolverObject& solver_object) {
  return (solveUnconstrainedHighsLp(
      solver_object.options_, solver_object.lp_, solver_object.model_status_,
      solver_object.highs_info_, solver_object.solution_, solver_object.basis_,
      solver_object.timer_));
}

// Solves an unconstrained MIP without scaling, setting HighsSolution
// and HighsInfo
HighsStatus solveUnconstrainedMip(HighsMipSolverObject& solver_object) {
  HighsBasis basis;
  return (solveUnconstrainedHighsLp(
      solver_object.options_, solver_object.lp_, solver_object.model_status_,
      solver_object.highs_info_, solver_object.solution_, basis,
      solver_object.timer_));
}

// Solves an unconstrained HighsLp instance without scaling, setting
// HighsSolution and HighsInfo, plus HighsBasis in the case of an LP
HighsStatus solveUnconstrainedHighsLp(const HighsOptions& options,
                                      const HighsLp& lp,
                                      HighsModelStatus& model_status,
                                      HighsInfo& info, HighsSolution& solution,
                                      HighsBasis& basis, HighsTimer& timer) {
  // Aliase to model status and solution parameters
  resetModelStatusAndHighsInfo(model_status, info);

  // Check that the LP really is unconstrained!
  assert(lp.numNz() == 0);
  if (lp.num_row_ > 0) {
    // LP has rows, but should only be here if the constraint matrix
    // is zero
    if (lp.numNz() > 0) return HighsStatus::kError;
  }
  double total = -timer.read();
  const bool is_lp = !lp.isMip();
  const std::string lp_type = is_lp ? "LP" : "MIP";
  const std::string row_string =
      lp.num_row_ == 0 ? ""
                       : " and " + std::to_string(lp.num_row_) + " empty row" +
                             highsIntToPlural(lp.num_row_);
  highsLogUser(options.log_options, HighsLogType::kInfo,
               "Solving an unconstrained %s with %" HIGHSINT_FORMAT
               " column%s%s\n",
               lp_type.c_str(), lp.num_col_,
               highsIntToPlural(lp.num_col_).c_str(), row_string.c_str());
  solution.col_value.assign(lp.num_col_, 0);
  if (is_lp) {
    solution.col_dual.assign(lp.num_col_, 0);
    basis.col_status.assign(lp.num_col_, HighsBasisStatus::kNonbasic);
  } else {
    solution.col_dual.clear();
    basis.col_status.clear();
  }
  // No rows for primal solution, dual solution or basis
  solution.row_value.clear();
  solution.row_dual.clear();
  basis.row_status.clear();

  double primal_feasibility_tolerance = options.primal_feasibility_tolerance;
  double dual_feasibility_tolerance = options.dual_feasibility_tolerance;

  info.num_primal_infeasibilities = 0;
  info.max_primal_infeasibility = 0;
  info.sum_primal_infeasibilities = 0;
  // Count dual infeasibilities for MIP as proxy for unboundedness
  info.num_dual_infeasibilities = 0;
  info.max_dual_infeasibility = 0;
  info.sum_dual_infeasibilities = 0;
  info.max_integrality_violation = 0;

  if (lp.num_row_ > 0) {
    // Assign primal, dual and basis status for rows, checking for
    // infeasibility
    for (HighsInt iRow = 0; iRow < lp.num_row_; iRow++) {
      double primal_infeasibility = 0;
      double lower = lp.row_lower_[iRow];
      double upper = lp.row_upper_[iRow];
      if (lower > primal_feasibility_tolerance) {
        // Lower bound too large for zero activity
        primal_infeasibility = lower;
      } else if (upper < -primal_feasibility_tolerance) {
        // Upper bound too small for zero activity
        primal_infeasibility = -upper;
      }
      solution.row_value.push_back(0);
      if (is_lp) {
        solution.row_dual.push_back(0);
        basis.row_status.push_back(HighsBasisStatus::kBasic);
      }
      if (primal_infeasibility > primal_feasibility_tolerance)
        info.num_primal_infeasibilities++;
      info.sum_primal_infeasibilities += primal_infeasibility;
      info.max_primal_infeasibility =
          std::max(primal_infeasibility, info.max_primal_infeasibility);
    }
  }

  double lower;
  double upper;
  HighsBasisStatus status;
  HighsVarType integrality;
  bool continuous;
  bool integer;
  bool semi_integer;
  bool semi_continuous;
  bool semi_variable;

  auto setLower = [&](double& value) {
    assert(-kHighsInf < lower && lower < kHighsInf);
    if (continuous) {
      value = lower;
      if (is_lp) status = HighsBasisStatus::kLower;
    } else {
      if (integer) {
        value =
            std::min(std::ceil(lower - primal_feasibility_tolerance), upper);
      } else {
        assert(semi_variable);
        // Semi-variable, so set to zero
        value = 0;
      }
    }
  };

  auto setUpper = [&](double& value) {
    assert(-kHighsInf < upper && upper < kHighsInf);
    if (continuous || semi_continuous) {
      value = upper;
      if (is_lp) status = HighsBasisStatus::kUpper;
    } else {
      value = std::max(std::floor(upper + primal_feasibility_tolerance), lower);
    }
  };

  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
    double cost = lp.col_cost_[iCol];
    // For MIPs dual is used as the cost signed according to the
    // objective sense, dual infeasibilities are recorded, and number
    // of dual infeasibilities used to imply unboundedness
    double dual = HighsInt(lp.sense_) * cost;
    // Set value to kHighsInf so not being set can be checked
    double value = kHighsInf;
    lower = lp.col_lower_[iCol];
    upper = lp.col_upper_[iCol];
    integrality = is_lp ? HighsVarType::kContinuous : lp.integrality_[iCol];
    continuous = integrality == HighsVarType::kContinuous;
    integer = integrality == HighsVarType::kInteger;
    semi_integer = integrality == HighsVarType::kSemiInteger;
    semi_continuous = integrality == HighsVarType::kSemiContinuous;
    semi_variable = semi_integer || semi_continuous;
    double primal_infeasibility = 0;
    double dual_infeasibility = -1;
    status = HighsBasisStatus::kNonbasic;
    if (lower > upper) {
      // Inconsistent bounds, so set the variable to lower bound,
      // unless it's infinite. Otherwise set the variable to upper
      // bound, unless it's infinite. Otherwise set the variable to
      // zero.
      if (lower >= kHighsInf) {
        // Lower bound of +inf
        if (upper <= -kHighsInf) {
          // Upper bound of -inf
          value = 0;
          if (is_lp) status = HighsBasisStatus::kZero;
          primal_infeasibility = kHighsInf;
          dual_infeasibility = std::fabs(dual);
        } else {
          // Finite upper bound - since lower exceeds it
          setUpper(value);
          primal_infeasibility = lower - value;
          dual_infeasibility = std::max(dual, 0.);
        }
      } else {
        // Finite lower bound
        setLower(value);
        primal_infeasibility = value - upper;
        dual_infeasibility = std::max(-dual, 0.);
      }
      if (semi_variable) {
        // Simplest to set a semi-variable to zero
        value = 0;
        primal_infeasibility = 0;
        dual_infeasibility = std::max(-dual, 0.);
      }
    } else if (lower <= -kHighsInf && upper >= kHighsInf) {
      // Free column: set to zero and record dual infeasibility
      value = 0;
      if (is_lp) status = HighsBasisStatus::kZero;
      dual_infeasibility = std::fabs(dual);
    } else if (dual >= dual_feasibility_tolerance) {
      // Column with sufficiently positive dual, forcing variable down
      if (lower > -kHighsInf) {
        // Set to this finite lower bound
        setLower(value);
        dual_infeasibility = 0;
      } else {
        // Infinite lower bound so set to (finite) upper bound and
        // record dual infeasibility
        setUpper(value);
        dual_infeasibility = dual;
      }
    } else if (dual <= -dual_feasibility_tolerance) {
      // Column with sufficiently negative dual, forcing variable up
      if (upper < kHighsInf) {
        // Set to this finite upper bound
        setUpper(value);
        dual_infeasibility = 0;
      } else {
        // Infinite upper bound so set to (finite) lower bound and
        // record dual infeasibility
        setLower(value);
        dual_infeasibility = -dual;
      }
    } else {
      // Column with sufficiently small dual: set to lower bound (if
      // finite) otherwise upper bound
      if (lower > -kHighsInf) {
        setLower(value);
      } else {
        setUpper(value);
      }
      dual_infeasibility = std::fabs(dual);
    }
    // Make sure that value has been assigned to a finite value, that
    // dual_infeasibility has been modified from -1, and that (for an
    // LP) status has been modified from HighsBasisStatus::kNonbasic
    assert(-kHighsInf < value && value < kHighsInf);
    assert(dual_infeasibility >= 0);
    if (is_lp) assert(status != HighsBasisStatus::kNonbasic);
    solution.col_value[iCol] = value;
    if (is_lp) {
      solution.col_dual[iCol] = (HighsInt)lp.sense_ * dual;
      basis.col_status[iCol] = status;
    } else if (integer || semi_integer) {
      info.max_integrality_violation =
          std::max(fractionality(value), info.max_integrality_violation);
      // semi-continuous variables are sure to be zero or continuous
    }
    if (primal_infeasibility > primal_feasibility_tolerance)
      info.num_primal_infeasibilities++;
    info.sum_primal_infeasibilities += primal_infeasibility;
    info.max_primal_infeasibility =
        std::max(primal_infeasibility, info.max_primal_infeasibility);
    if (dual_infeasibility > dual_feasibility_tolerance)
      info.num_dual_infeasibilities++;
    info.sum_dual_infeasibilities += dual_infeasibility;
    info.max_dual_infeasibility =
        std::max(dual_infeasibility, info.max_dual_infeasibility);
  }
  info.objective_function_value =
      double(lp.objectiveValueQuad(solution.col_value));

  solution.value_valid = true;
  solution.dual_valid = is_lp;
  basis.valid = is_lp;
  basis.useful = is_lp;
  info.basis_validity = is_lp ? kBasisValidityValid : kBasisValidityInvalid;

  if (info.num_primal_infeasibilities) {
    // Primal infeasible
    model_status = HighsModelStatus::kInfeasible;
    if (is_lp) {
      info.primal_dual_objective_error = kHighsInf;
    } else {
      info.mip_dual_bound = kHighsInf;
      info.mip_gap = kHighsInf;
      info.primal_dual_integral = 1;
    }
  } else if (info.num_dual_infeasibilities) {
    // Dual infeasible => primal unbounded for unconstrained LP/MIP
    model_status = HighsModelStatus::kUnbounded;
    if (is_lp) {
      info.primal_dual_objective_error = kHighsInf;
    } else {
      info.mip_dual_bound = kHighsInf;
      info.mip_gap = kHighsInf;
      info.primal_dual_integral = 1;
    }
  } else {
    model_status = HighsModelStatus::kOptimal;
    if (is_lp) {
      info.primal_dual_objective_error = 0;
    } else {
      info.mip_dual_bound = info.objective_function_value;
      info.mip_gap = 0;
      info.primal_dual_integral = 0;
    }
  }

  if (!is_lp) {
    // Correct info.(num/max/sum)_dual_infeasibilities
    info.num_dual_infeasibilities = kHighsIllegalInfeasibilityCount;
    info.max_dual_infeasibility = kHighsIllegalInfeasibilityCount;
    info.sum_dual_infeasibilities = kHighsIllegalInfeasibilityCount;
    info.num_semi_infeasibilities = 0;
    info.max_semi_infeasibility = 0;
    info.sum_semi_infeasibilities = 0;
  }
  // setSolutionStatus deduces info.primal_solution_status and
  // info.dual_solution_status from info.num_primal_infeasibilities
  // and info.num_dual_infeasibilities
  setSolutionStatus(info);

  info.valid = true;
  if (!is_lp) {
    // Log the result as if obtained using the MIP solver
    const HighsLogOptions& log_options = options.log_options;
    const std::string solution_status =
        info.primal_solution_status == kSolutionStatusFeasible ? "feasible"
                                                               : "infeasible";
    highsLogUser(log_options, HighsLogType::kInfo, "\nSolving report\n");
    if (lp.model_name_.length())
      highsLogUser(log_options, HighsLogType::kInfo, "  Model             %s\n",
                   lp.model_name_.c_str());
    highsLogUser(log_options, HighsLogType::kInfo, "  Status            %s\n",
                 utilModelStatusToString(model_status).c_str());
    highsLogUser(log_options, HighsLogType::kInfo,
                 "  Primal bound      %.12g\n"
                 "  Dual bound        %.12g\n"
                 "  Gap               %g\n",
                 info.objective_function_value, info.mip_dual_bound,
                 info.mip_gap);
    highsLogUser(log_options, HighsLogType::kInfo, "  P-D integral      %.2f\n",
                 info.primal_dual_integral);
    highsLogUser(log_options, HighsLogType::kInfo, "  Solution status   %s\n",
                 solution_status.c_str());
    highsLogUser(log_options, HighsLogType::kInfo,
                 "                    %.12g (objective)\n",
                 info.objective_function_value);
    if (info.max_primal_infeasibility)
      highsLogUser(
          log_options, HighsLogType::kInfo,
          "                    %.12g (variable/constraint bound violation)\n",
          info.max_primal_infeasibility);
    if (info.max_integrality_violation)
      highsLogUser(log_options, HighsLogType::kInfo,
                   "                    %.12g (integrality violation)\n",
                   info.max_integrality_violation);
    total += timer.read();
    highsLogUser(log_options, HighsLogType::kInfo, "  Timing            %.2f\n",
                 total);
    // Mirror the end of HighsMipSolver::solvingReport, since downstream
    // log parsers (e.g. OR-Tools) parse these lines
    highsLogUser(log_options, HighsLogType::kInfo,
                 "  Max sub-MIP depth 0\n"
                 "  Nodes             0\n");
    highsLogUser(log_options, HighsLogType::kInfo, "  Repair LPs        0\n");
    highsLogUser(log_options, HighsLogType::kInfo, "  LP iterations     0\n");
  }
  return HighsStatus::kOk;
}

// Assuming that any user scaling in user_scale_data has been applied,
// determine the model coefficient ranges, assess it for values
// outside the [small, large] range, and give appropriate scaling
// recommendations
void assessExcessiveObjectiveBoundScaling(const HighsOptions& options,
                                          const HighsModel& model,
                                          HighsUserScaleData& user_scale_data) {
  const HighsLogOptions& log_options = options.log_options;
  const HighsLp& lp = model.lp_;
  if (lp.num_col_ == 0 || lp.num_row_ == 0) return;
  std::vector<double> effective_cost = getEffectiveCosts(lp, options);
  const bool user_cost_or_bound_scale =
      user_scale_data.user_objective_scale || user_scale_data.user_bound_scale;
  const double small_objective_coefficient =
      kExcessivelySmallObjectiveCoefficient;
  const double large_objective_coefficient =
      kExcessivelyLargeObjectiveCoefficient;
  const double small_bound = kExcessivelySmallBoundValue;
  const double large_bound = kExcessivelyLargeBoundValue;
  const double large_integer_bound = kExcessivelyLargeIntegerBoundValue;
  std::stringstream message;
  if (user_cost_or_bound_scale) {
    if (user_scale_data.user_objective_scale)
      message << highsFormatToString(" user_objective_scale option value of %d",
                                     user_scale_data.user_objective_scale);
    if (user_scale_data.user_bound_scale) {
      if (user_scale_data.user_objective_scale) message << " and";
      message << highsFormatToString(" user_bound_scale option value of %d",
                                     user_scale_data.user_bound_scale);
    }
    highsLogUser(log_options, HighsLogType::kInfo,
                 "Assessing costs and bounds after applying%s\n",
                 message.str().c_str());
  }
  // Lambda for assessing a finite nonzero
  auto assessFiniteNonzero = [&](const double value, double& min_value,
                                 double& max_value) {
    double abs_value = std::abs(value);
    if (abs_value > 0 && abs_value < kHighsInf) {
      min_value = std::min(abs_value, min_value);
      max_value = std::max(abs_value, max_value);
    }
  };
  double min_continuous_col_cost = kHighsInf;
  double min_noncontinuous_col_cost = kHighsInf;
  double max_continuous_col_cost = -kHighsInf;
  double max_noncontinuous_col_cost = -kHighsInf;
  double min_effective_continuous_col_cost = kHighsInf;
  double min_effective_noncontinuous_col_cost = kHighsInf;
  double max_effective_continuous_col_cost = -kHighsInf;
  double max_effective_noncontinuous_col_cost = -kHighsInf;
  double min_continuous_col_bound = kHighsInf;
  double min_noncontinuous_col_bound = kHighsInf;
  double max_continuous_col_bound = -kHighsInf;
  double max_noncontinuous_col_bound = -kHighsInf;
  double min_continuous_matrix_value = kHighsInf;
  double min_noncontinuous_matrix_value = kHighsInf;
  double max_continuous_matrix_value = -kHighsInf;
  double max_noncontinuous_matrix_value = -kHighsInf;
  const bool is_mip = lp.integrality_.size();
  HighsInt num_continuous_variable = 0;
  HighsInt num_noncontinuous_variable = 0;
  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
    if (is_mip && lp.integrality_[iCol] != HighsVarType::kContinuous) {
      assessFiniteNonzero(lp.col_cost_[iCol], min_noncontinuous_col_cost,
                          max_noncontinuous_col_cost);
      assessFiniteNonzero(effective_cost[iCol],
                          min_effective_noncontinuous_col_cost,
                          max_effective_noncontinuous_col_cost);
      assessFiniteNonzero(lp.col_lower_[iCol], min_noncontinuous_col_bound,
                          max_noncontinuous_col_bound);
      assessFiniteNonzero(lp.col_upper_[iCol], min_noncontinuous_col_bound,
                          max_noncontinuous_col_bound);
      num_noncontinuous_variable++;
    } else {
      assessFiniteNonzero(lp.col_cost_[iCol], min_continuous_col_cost,
                          max_continuous_col_cost);
      assessFiniteNonzero(effective_cost[iCol],
                          min_effective_continuous_col_cost,
                          max_effective_continuous_col_cost);
      assessFiniteNonzero(lp.col_lower_[iCol], min_continuous_col_bound,
                          max_continuous_col_bound);
      assessFiniteNonzero(lp.col_upper_[iCol], min_continuous_col_bound,
                          max_continuous_col_bound);
      num_continuous_variable++;
    }
  }
  double min_col_cost =
      std::min(min_continuous_col_cost, min_noncontinuous_col_cost);
  double max_col_cost =
      std::max(max_continuous_col_cost, max_noncontinuous_col_cost);

  double min_effective_col_cost = std::min(
      min_effective_continuous_col_cost, min_effective_noncontinuous_col_cost);
  double max_effective_col_cost = std::max(
      max_effective_continuous_col_cost, max_effective_noncontinuous_col_cost);

  double min_matrix_value = kHighsInf;
  double max_matrix_value = -kHighsInf;
  const HighsInt num_matrix_nz = lp.numNz();
  for (HighsInt iEl = 0; iEl < num_matrix_nz; iEl++)
    assessFiniteNonzero(lp.a_matrix_.value_[iEl], min_matrix_value,
                        max_matrix_value);

  double min_row_bound = kHighsInf;
  double max_row_bound = -kHighsInf;
  for (HighsInt iRow = 0; iRow < lp.num_row_; iRow++) {
    assessFiniteNonzero(lp.row_lower_[iRow], min_row_bound, max_row_bound);
    assessFiniteNonzero(lp.row_upper_[iRow], min_row_bound, max_row_bound);
  }

  double min_continuous_hessian_value = kHighsInf;
  double max_continuous_hessian_value = -kHighsInf;
  const HighsInt num_hessian_nz = model.hessian_.numNz();
  for (HighsInt iEl = 0; iEl < num_hessian_nz; iEl++)
    assessFiniteNonzero(model.hessian_.value_[iEl],
                        min_continuous_hessian_value,
                        max_continuous_hessian_value);

  // Determine the minimum and maximum overall bounds that can be
  // scaled with user_bound_scale before zeroing extrema due to
  // absence of finite nonzero bounds

  double min_scalable_bound = std::min(min_continuous_col_bound, min_row_bound);
  double max_scalable_bound = std::max(max_continuous_col_bound, max_row_bound);
  if (min_scalable_bound == kHighsInf) min_scalable_bound = 0;
  if (max_scalable_bound == -kHighsInf) max_scalable_bound = 0;

  if (min_col_cost == kHighsInf) min_col_cost = 0;
  if (max_col_cost == -kHighsInf) max_col_cost = 0;
  if (min_effective_col_cost == kHighsInf) min_effective_col_cost = 0;
  if (max_effective_col_cost == -kHighsInf) max_effective_col_cost = 0;
  if (min_continuous_col_bound == kHighsInf) min_continuous_col_bound = 0;
  if (max_continuous_col_bound == -kHighsInf) max_continuous_col_bound = 0;
  if (min_noncontinuous_col_bound == kHighsInf) min_noncontinuous_col_bound = 0;
  if (max_noncontinuous_col_bound == -kHighsInf)
    max_noncontinuous_col_bound = 0;
  if (min_row_bound == kHighsInf) min_row_bound = 0;
  if (max_row_bound == -kHighsInf) max_row_bound = 0;

  double min_hessian_value = min_continuous_hessian_value;
  double max_hessian_value = max_continuous_hessian_value;
  if (min_hessian_value == kHighsInf) min_hessian_value = 0;
  if (max_hessian_value == -kHighsInf) max_hessian_value = 0;

  // Report on the coefficient ranges
  highsLogUser(log_options, HighsLogType::kInfo, "Coefficient ranges:\n");
  if (num_matrix_nz)
    highsLogUser(log_options, HighsLogType::kInfo, "  Matrix  [%5.0e, %5.0e]\n",
                 min_matrix_value, max_matrix_value);
  if (lp.num_col_) {
    highsLogUser(log_options, HighsLogType::kInfo, "  Cost    [%5.0e, %5.0e]\n",
                 min_col_cost, max_col_cost);
    if (min_effective_col_cost != min_col_cost ||
        max_effective_col_cost != max_col_cost)
      highsLogUser(log_options, HighsLogType::kInfo,
                   "  Cost    [%5.0e, %5.0e] (effective)\n",
                   min_effective_col_cost, max_effective_col_cost);
    if (num_hessian_nz)
      highsLogUser(log_options, HighsLogType::kInfo,
                   "  Hessian [%5.0e, %5.0e]\n", min_hessian_value,
                   max_hessian_value);
    if (num_continuous_variable)
      highsLogUser(log_options, HighsLogType::kInfo,
                   "  Bound   [%5.0e, %5.0e]%s\n", min_continuous_col_bound,
                   max_continuous_col_bound,
                   num_noncontinuous_variable > 0 ? " (continuous)" : "");
    if (num_noncontinuous_variable)
      highsLogUser(log_options, HighsLogType::kInfo,
                   "  Bound   [%5.0e, %5.0e]%s\n", min_noncontinuous_col_bound,
                   max_noncontinuous_col_bound,
                   num_continuous_variable > 0 ? " (non-continuous)" : "");
  }
  if (lp.num_row_)
    highsLogUser(log_options, HighsLogType::kInfo, "  RHS     [%5.0e, %5.0e]\n",
                 min_row_bound, max_row_bound);

  // LPs with no columns or no finite nonzero costs will have
  // max_col_cost = 0
  assert(max_col_cost >= 0);
  // LPs with no columns or no finite nonzero bounds will have
  // max_continuous_col_bound = 0 and max_noncontinuous_col_bound = 0
  assert(max_continuous_col_bound >= 0);
  assert(max_noncontinuous_col_bound >= 0);
  // LPs with no rows or no finite nonzero bounds will have
  // max_row_bound = 0
  assert(max_row_bound >= 0);

  const std::string problem =
      user_cost_or_bound_scale ? "User-scaled problem" : "Problem";

  // If the effective costs aren't small or large, don't report costs
  // that are small or large
  if (0 < min_col_cost && min_col_cost < small_objective_coefficient &&
      0 < min_effective_col_cost &&
      min_effective_col_cost < small_objective_coefficient)
    highsLogUser(log_options, HighsLogType::kWarning,
                 "%s has some excessively small costs\n", problem.c_str());
  if (max_col_cost > large_objective_coefficient &&
      max_effective_col_cost > large_objective_coefficient)
    highsLogUser(log_options, HighsLogType::kWarning,
                 "%s has some excessively large costs\n", problem.c_str());

  // If extreme effective costs aren't different from extreme costs,
  // don't report extreme costs
  if (0 < min_effective_col_cost && min_effective_col_cost != min_col_cost &&
      min_effective_col_cost < small_objective_coefficient)
    highsLogUser(log_options, HighsLogType::kWarning,
                 "%s has some excessively small effective costs\n",
                 problem.c_str());
  if (max_effective_col_cost != max_col_cost &&
      max_effective_col_cost > large_objective_coefficient)
    highsLogUser(log_options, HighsLogType::kWarning,
                 "%s has some excessively large effective costs\n",
                 problem.c_str());

  if (0 < min_hessian_value && min_hessian_value < small_objective_coefficient)
    highsLogUser(log_options, HighsLogType::kWarning,
                 "%s has some excessively small Hessian values\n",
                 problem.c_str());
  if (max_hessian_value > large_objective_coefficient)
    highsLogUser(log_options, HighsLogType::kWarning,
                 "%s has some excessively large Hessian values\n",
                 problem.c_str());
  if (0 < min_continuous_col_bound && min_continuous_col_bound < small_bound)
    highsLogUser(log_options, HighsLogType::kWarning,
                 "%s has some excessively small bounds on%s variables\n",
                 problem.c_str(), is_mip ? " continuous" : "");
  if (max_continuous_col_bound > large_bound)
    highsLogUser(log_options, HighsLogType::kWarning,
                 "%s has some excessively large bounds on%s variables\n",
                 problem.c_str(), is_mip ? " continuous" : "");
  if (0 < min_noncontinuous_col_bound &&
      min_noncontinuous_col_bound < small_bound)
    highsLogUser(
        log_options, HighsLogType::kWarning,
        "%s has some excessively small bounds on non-continuous variables\n",
        problem.c_str());
  if (max_noncontinuous_col_bound > large_integer_bound)
    highsLogUser(
        log_options, HighsLogType::kWarning,
        "%s has some excessively large bounds on non-continuous variables\n",
        problem.c_str());
  if (0 < min_row_bound && min_row_bound < small_bound)
    highsLogUser(log_options, HighsLogType::kWarning,
                 "%s has some excessively small bounds on constraints\n",
                 problem.c_str());
  if (max_row_bound > large_bound)
    highsLogUser(log_options, HighsLogType::kWarning,
                 "%s has some excessively large bounds on constraints\n",
                 problem.c_str());

  // Lambda to determine recommended user scaling values
  auto suggestScaling = [&](double min_value, double max_value,
                            double small_value, double large_value) {
    double ratio = 1;
    if (max_value > large_value) {
      // Max scalable value is large, so suggest scaling values down
      // so that the max value is large_value
      ratio = large_value / max_value;
    } else if (0 < max_value && max_value < small_value) {
      // All scalable values are small, so suggest scaling them up so
      // the max value is small_value
      ratio = small_value / max_value;
    }
    assert(ratio);
    return ratio;
  };

  // Lambda to for outward rounding of log
  auto outerRoundedLog = [&](const double value, const HighsInt base) {
    assert(value > 0);
    assert(base == 2 || base == 10);
    HighsInt rounded_log = 0;
    if (base == 2) {
      rounded_log = value < 1 ? std::floor(std::log2(value))
                              : std::ceil(std::log2(value));
    } else {
      rounded_log = value < 1 ? std::floor(std::log10(value))
                              : std::ceil(std::log10(value));
    }
    return rounded_log;
  };
  double suggested_bound_scaling = suggestScaling(
      min_scalable_bound, max_scalable_bound, small_bound, large_bound);
  // Determine the suggested (new) value for user_bound_scale,
  // allowing for the fact that the current value has been applied
  HighsInt dl_user_bound_scale = outerRoundedLog(suggested_bound_scaling, 2);
  user_scale_data.suggested_user_bound_scale =
      user_scale_data.user_bound_scale + dl_user_bound_scale;
  // Determine the order of magnitude of the suggested bound scaling -
  // just for logging
  HighsInt suggested_bound_scale_order_of_magnitude =
      outerRoundedLog(suggested_bound_scaling, 10);
  // Applying the suggested bound scaling requires the costs and
  // matrix columns of non-continuous variables to be scaled, and any
  // Hessian entries are also scaled
  //
  // Determine the corresponding extreme non-continuous costs and
  // update the extreme costs so that objective scaling can be
  // suggested
  double suggested_user_bound_scale_value =
      pow(2.0, user_scale_data.suggested_user_bound_scale);
  min_effective_noncontinuous_col_cost *= suggested_user_bound_scale_value;
  max_effective_noncontinuous_col_cost *= suggested_user_bound_scale_value;
  min_hessian_value /= suggested_user_bound_scale_value;
  max_hessian_value /= suggested_user_bound_scale_value;

  min_effective_col_cost = std::min(min_effective_continuous_col_cost,
                                    min_effective_noncontinuous_col_cost);
  max_effective_col_cost = std::max(max_effective_continuous_col_cost,
                                    max_effective_noncontinuous_col_cost);
  double min_objective_coefficient =
      std::min(min_effective_col_cost, min_continuous_hessian_value);
  double max_objective_coefficient =
      std::max(max_effective_col_cost, max_continuous_hessian_value);
  if (min_objective_coefficient == kHighsInf) min_objective_coefficient = 0;
  if (max_objective_coefficient == -kHighsInf) max_objective_coefficient = 0;

  double suggested_objective_scaling =
      suggestScaling(min_objective_coefficient, max_objective_coefficient,
                     small_objective_coefficient, large_objective_coefficient);
  // Determine the suggested (new) value for user_objective_scale,
  // allowing for the fact that the current value has been applied
  HighsInt dl_user_objective_scale =
      outerRoundedLog(suggested_objective_scaling, 2);
  user_scale_data.suggested_user_objective_scale =
      user_scale_data.user_objective_scale + dl_user_objective_scale;
  // Determine the order of magnitude of the suggested objective scaling -
  // just for logging
  HighsInt suggested_objective_scale_order_of_magnitude =
      outerRoundedLog(suggested_objective_scaling, 10);

  bool warning_issued = false;
  // Only report the order of magnitude scaling if there is no user
  // scaling
  bool order_of_magnitude_message =
      suggested_objective_scale_order_of_magnitude &&
      !user_scale_data.user_objective_scale;
  message.str(std::string());
  if (order_of_magnitude_message)
    message << highsFormatToString(
        "   Consider scaling the objective by 1e%+1d",
        int(suggested_objective_scale_order_of_magnitude));
  if (dl_user_objective_scale) {
    if (!order_of_magnitude_message) {
      message << "   Consider";
    } else {
      message << ", or";
    }
    message << highsFormatToString(
        " setting the user_objective_scale option to %d",
        int(user_scale_data.suggested_user_objective_scale));
  }
  if (order_of_magnitude_message || dl_user_objective_scale) {
    highsLogUser(log_options, HighsLogType::kWarning, "%s\n",
                 message.str().c_str());
    warning_issued = true;
  }

  message.str(std::string());
  order_of_magnitude_message = suggested_bound_scale_order_of_magnitude &&
                               !user_scale_data.user_bound_scale;
  message.str(std::string());
  if (order_of_magnitude_message)
    message << highsFormatToString(
        "   Consider scaling the    bounds by 1e%+1d",
        int(suggested_bound_scale_order_of_magnitude));
  if (dl_user_bound_scale) {
    if (!order_of_magnitude_message) {
      message << "   Consider";
    } else {
      message << ", or";
    }
    message << highsFormatToString(
        " setting the user_bound_scale option to %d",
        int(user_scale_data.suggested_user_bound_scale));
  }
  if (order_of_magnitude_message || dl_user_bound_scale) {
    highsLogUser(log_options, HighsLogType::kWarning, "%s\n",
                 message.str().c_str());
    warning_issued = true;
  }

  // Assess the reationship between extreme objective/bound values and
  // feasibility tolerances
  const bool solve_as_mip = model.isMip() && !options.solve_relaxation;
  HighsKktTolerances tolerances = options.getKktTolerances(solve_as_mip);
  const double use_primal_feasibility_tolerance = tolerances.primal_feasibility;
  const double use_dual_feasibility_tolerance = tolerances.dual_feasibility;

  const double max_objective =
      std::max(max_effective_col_cost, max_hessian_value);
  const double max_bound =
      std::max(max_continuous_col_bound,
               std::max(max_noncontinuous_col_bound, max_row_bound));
  const double primal_ratio = max_bound / use_primal_feasibility_tolerance;
  const double dual_ratio = max_objective / use_dual_feasibility_tolerance;
  const bool primal_fragile = primal_ratio > 1e-1 / kHighsMacheps;
  const bool dual_fragile = dual_ratio > 1e-1 / kHighsMacheps;
  const bool numerically_fragile = primal_fragile || dual_fragile;
  if (numerically_fragile) {
    std::string blanks(problem.length(), ' ');
    if (primal_fragile)
      highsLogUser(log_options, HighsLogType::kWarning,
                   "%s has excessively large ratio (%.1g) between max variable "
                   "or constraint bound"
                   " (%.1g) and primal feasibility tolerance (%.1g)\n",
                   problem.c_str(), primal_ratio, max_bound,
                   use_primal_feasibility_tolerance);
    if (dual_fragile)
      highsLogUser(log_options, HighsLogType::kWarning,
                   "%s has excessively large ratio (%.1g) between max "
                   "objective coefficient"
                   " (%.1g) and dual feasibility tolerance (%.1g)\n",
                   (primal_fragile ? blanks : problem).c_str(), dual_ratio,
                   max_objective, use_dual_feasibility_tolerance);
    highsLogUser(log_options, HighsLogType::kWarning,
                 "   Improve scaling and/or increase tolerance\n");
    warning_issued = true;
  }
  // Give a scary warning to users asking too much of HiGHS!
  if (warning_issued)
    highsLogUser(
        log_options, HighsLogType::kWarning,
        "%s is badly scaled, %swhich may compromise the speed, accuracy "
        "and reliability of solvers in HiGHS\n",
        problem.c_str(),
        numerically_fragile ? "particularly relative to tolerances, " : "");
}

// Decide whether to use the HiPO IPM solver
bool useHipo(const HighsOptions& options,
             const std::string& specific_solver_option, const HighsLp& lp,
             const bool logging) {
  // specific_solver_option wll be "solver", "mip_lp_solver" or
  // "mip_ipm_solver" according to context
  assert(specific_solver_option == kSolverString ||
         specific_solver_option == kMipLpSolverString ||
         specific_solver_option == kMipIpmSolverString);
  const std::string specific_solver_option_value =
      specific_solver_option == kSolverString        ? options.solver
      : specific_solver_option == kMipLpSolverString ? options.mip_lp_solver
                                                     : options.mip_ipm_solver;
  // In the MIP solver there are situations where IPM must be used
  const bool force_ipm = specific_solver_option == kMipIpmSolverString;

  // Initialize to value for valgrind.
  bool use_hipo = false;

  if (specific_solver_option_value == kIpxString) {
    use_hipo = false;
  } else if (specific_solver_option_value == kIpmString ||
             specific_solver_option_value == kHipoString || force_ipm) {
    use_hipo = HighsExternalApi::isAvailable<HighsExtras::hipo>();
  }
  if (options.run_centring) use_hipo = false;
  // Later decide between HiPO and IPX based on LP properties
  if (specific_solver_option == kMipIpmSolverString) return use_hipo;
  // Later decide between simplex, HiPO and IPX based on LP properties
  return use_hipo;
}

HighsStatus solveQp(HighsQpSolverObject& solver_object) {
  HighsModel& model_ = solver_object.model_;
  HighsBasis& basis = solver_object.basis_;
  HighsSolution& solution = solver_object.solution_;
  HighsInfo& info = solver_object.highs_info_;
  HighsOptions& options = solver_object.options_;
  HighsProfiling* profiling = solver_object.profiling_;
  HighsModelStatus& model_status = solver_object.model_status_;

  // Check that the model is column-wise
  HighsLp& lp = model_.lp_;
  assert(model_.lp_.a_matrix_.isColwise());
  HighsHessian& hessian = model_.hessian_;
  HighsInt dim = hessian.dim_;
  if (dim > 0) {
    assert(hessian.format_ == HessianFormat::kTriangular);
    assert(!hessian.isOracle());
  } else {
    assert(hessian.isOracle());
    assert(hessian.oracle_.isValid());
    dim = hessian.oracle_.dim_;
  }
  if (dim != lp.num_col_) {
    highsLogDev(
        options.log_options, HighsLogType::kError,
        "Hessian dimension = %d is incompatible with matrix dimension = %d\n",
        int(dim), int(lp.num_col_));
    model_status = HighsModelStatus::kModelError;
    solution.value_valid = false;
    solution.dual_valid = false;
    return HighsStatus::kError;
  }

  HighsStatus call_status;

  // Choose solver
  bool use_hipo =
      (options.solver == kHipoString || options.solver == kIpmString) &&
      HighsExternalApi::isAvailable<HighsExtras::hipo>();

  if (use_hipo) {
    // Need to convert oracle to an explicit Hessian without an oracle
    const bool was_oracle = hessian.isOracle();
    auto oracle_call = hessian.oracle_.call_;
    if (was_oracle) {
      hessian.formFromOracle();
      hessian.oracle_.call_ = nullptr;
    }
    assert(!hessian.isOracle());
    // Run HiPO
    if (profiling) profiling->start(kSubSolverHipo);
    call_status = solveCatchCall(options.log_options, "HiPO(QP)",
                                 solver_object.model_status_,
                                 [&] { return solveQpHipo(solver_object); });
    if (profiling) profiling->stop(kSubSolverHipo);
    // Restore any oracle call;
    hessian.oracle_.call_ = oracle_call;
    assert(hessian.isOracle() == was_oracle);
  } else {
    // Run the active set QP solver
    if (profiling) profiling->start(kSubSolverQpAsm);
    call_status = solveCatchCall(options.log_options, "active set QP solver",
                                 solver_object.model_status_,
                                 [&] { return solveQpAsm(solver_object); });
    if (profiling) profiling->stop(kSubSolverQpAsm);
  }
  HighsStatus return_status = call_status;
  if (return_status == HighsStatus::kError) return return_status;

  // Get any KKT failures
  getQpKktFailures(options, model_, solution, info);
  info.valid = true;
  if (model_status == HighsModelStatus::kOptimal)
    return checkOptimality("QP", options, info, model_status);
  return return_status;
}

HighsStatus checkOptimality(const std::string& solver_type,
                            const HighsOptions& options, const HighsInfo& info,
                            HighsModelStatus& model_status) {
  // Check for infeasibility measures incompatible with optimality
  assert(model_status == HighsModelStatus::kOptimal);
  // Cannot expect to have no dual_infeasibilities since the QP solver
  // (and, of course, the MIP solver) give no dual information
  if (info.num_primal_infeasibilities == 0 &&
      info.num_dual_infeasibilities <= 0) {
    // Consider semi-continuous infeasibilities
    if (info.num_semi_infeasibilities > 0) {
      highsLogUser(options.log_options, HighsLogType::kError,
                   "%s solver claims optimality, but with num/max/sum %d/%g/%g "
                   "semi-variable infeasibilities: consider solving with "
                   "smaller mip_feasibility_tolerance\n",
                   solver_type.c_str(), int(info.num_semi_infeasibilities),
                   info.max_semi_infeasibility, info.sum_semi_infeasibilities);
      model_status = HighsModelStatus::kSolveError;
      highsLogUser(options.log_options, HighsLogType::kError,
                   "Setting model status to %s\n",
                   utilModelStatusToString(model_status).c_str());
      return HighsStatus::kError;
    }
    return HighsStatus::kOk;
  }
  model_status = HighsModelStatus::kSolveError;
  std::stringstream ss;
  ss.str(std::string());
  ss << highsFormatToString(
      "%s solver claims optimality, but with num/max/sum "
      "primal(%d/%g/%g)",
      solver_type.c_str(), int(info.num_primal_infeasibilities),
      info.max_primal_infeasibility, info.sum_primal_infeasibilities);
  if (info.num_dual_infeasibilities > 0)
    ss << highsFormatToString(
        "and dual(%d/%g/%g)", int(info.num_dual_infeasibilities),
        info.max_dual_infeasibility, info.sum_dual_infeasibilities);
  ss << " infeasibilities\n";
  const std::string report_string = ss.str();
  highsLogUser(options.log_options, HighsLogType::kError, "%s",
               report_string.c_str());
  highsLogUser(options.log_options, HighsLogType::kError,
               "Setting model status to %s\n",
               utilModelStatusToString(model_status).c_str());
  return HighsStatus::kError;
}

HighsStatus solveMip(HighsMipSolverObject& solver_object) {
  HighsStatus return_status = HighsStatus::kOk;
  HighsLp& lp = solver_object.lp_;
  HighsSolution& solution = solver_object.solution_;
  std::vector<HighsObjectiveSolution>& saved_objective_and_solution =
      solver_object.saved_objective_and_solution_;
  HighsInfo& info = solver_object.highs_info_;
  HighsCallback& callback = solver_object.callback_;
  HighsOptions& options = solver_object.options_;
  HighsProfiling* profiling = solver_object.profiling_;
  HighsModelStatus& model_status = solver_object.model_status_;
  const bool unconstrained = lp.numNz() == 0;
  assert(lp.num_row_ > 0 || unconstrained);

  // If the MIP is unconstrained due to having an empty or zero
  // constraint, solve it directly
  if (unconstrained) return solveUnconstrainedMip(solver_object);

  // Run the MIP solver
  HighsUndoStack options_undo;
  //  options_undo.set(options.log_dev_level, kHighsLogDevLevelInfo);
  // Check that the model isn't row-wise
  assert(lp.a_matrix_.format_ != MatrixFormat::kRowwise);
  const bool has_semi_variables = lp.hasSemiVariables();
  HighsLp use_lp;
  if (has_semi_variables) {
    // Replace any semi-variables by a continuous/integer variable and
    // a (temporary) binary. Any initial solution must accommodate this.
    use_lp = withoutSemiVariables(lp, solution,
                                  options.primal_feasibility_tolerance);
  }
  HighsLp& mip = has_semi_variables ? use_lp : lp;
  // For issue-3726-mip unit test, the following lines ensure that
  // solving the MIP yields HighsModelStatus::kOptimal with objective
  // of 13, but without them it yields HighsModelStatus::kInfeasible
  const double objective_bound = options.objective_bound;
  if (options.objective_bound < kHighsInf) {
    highsLogUser(
        options.log_options, HighsLogType::kWarning,
        "The objective_bound option is for the dual simplex solver, and is "
        "currently interpreted incorrectly in the MIP solver\n");
    highsLogUser(options.log_options, HighsLogType::kWarning,
                 "Resetting the objective_bound value of %g to the default of "
                 "%g for the duration of the MIP solve\n",
                 options.objective_bound, kHighsInf);
    options.objective_bound = kHighsInf;
  }
  HighsMipSolver solver(callback, options, mip, solution);
  solver.setProfiling(profiling);
  profiling->start(kSubSolverMip);
  solveCatchCall(options.log_options, "MIP solver", solver.modelstatus_, [&] {
    solver.run();
    return HighsStatus::kOk;
  });
  profiling->stop(kSubSolverMip);
  options_undo.reset();
  // Set the return_status, model status and, for completeness, scaled
  // model status
  return_status = highsStatusFromHighsModelStatus(solver.modelstatus_);
  model_status = solver.modelstatus_;
  // Extract the solution
  if (solver.solution_objective_ != kHighsInf) {
    // There is a primal solution
    solution.col_value = solver.solution_;
    saved_objective_and_solution = solver.saved_objective_and_solution_;
    lp.a_matrix_.productQuad(solution.row_value, solution.col_value);
    solution.value_valid = true;
  } else {
    // There is no primal solution from the MIP solver, but it's
    // possible that a (feasible) start solution - which is used in
    // the constructor of HighsMipSolver, so valid - is not feasible
    // in the reduced space, so clear it
    solution.clear();
  }
  // Check that no modified upper bounds for semi-variables are active
  if (solution.value_valid &&
      activeModifiedUpperBounds(options, lp, solution.col_value)) {
    solution.clear();
    solver.solution_objective_ = kHighsInf;
    model_status = HighsModelStatus::kSolveError;
    return_status = HighsStatus::kError;
  }
  // There is no dual solution: should be so by default
  assert(!solution.dual_valid);
  if (solution.value_valid) {
    // solver.solution_ may include extra binary variables required to
    // convert semi-variables. These are just ignored, but need to make
    // the solution the right size
    solution.col_value.resize(lp.num_col_);
  } else {
    // Without a primal solution, the objective won't be recomputed in
    // getLpKktFailures - which only invalidates the KKT measures in
    // info, so set the objective value (which will be inf)
    assert(solution.col_value.size() == 0);
    assert(solver.solution_objective_ == kHighsInf);
    info.objective_function_value = solver.solution_objective_;
  }
  HighsBasis basis;
  // Get any KKT failures, noting that getKktFailures sets the primal
  // and dual solution status
  getLpKktFailures(options, lp, solution, basis, info);
  // getLpKktFailures computes the objective from the solution in quad
  // precision, and sets info.objective_function_value. Since MIP
  // solver objectives in the original space are computed using quad
  // precision, solver.solution_objective_ should be identical (and
  // has been tested as such for the MIPs in ctest), but use the
  // latter for transparency
  info.objective_function_value = solver.solution_objective_;
  // Set the MIP-specific values of info
  info.mip_node_count = solver.node_count_;
  info.mip_dual_bound = solver.dual_bound_;
  info.mip_gap = solver.gap_;
  info.primal_dual_integral = solver.primal_dual_integral_;
  // Get the number of LP iterations, avoiding overflow if the int64_t
  // value is too large
  int64_t mip_total_lp_iterations = solver.total_lp_iterations_;
  info.simplex_iteration_count = mip_total_lp_iterations > kHighsIInf
                                     ? -1
                                     : HighsInt(mip_total_lp_iterations);
  info.valid = true;
  if (model_status == HighsModelStatus::kOptimal)
    return_status = checkOptimality("MIP", options, info, model_status);
  // Overwrite max infeasibility to include integrality if there is a solution
  if (solver.solution_objective_ != kHighsInf) {
    const double mip_max_bound_violation =
        std::max(solver.row_violation_, solver.bound_violation_);
    const double delta_max_bound_violation =
        std::abs(mip_max_bound_violation - info.max_primal_infeasibility);
    // Possibly report a mis-match between the max bound violation
    // returned by the MIP solver, and the value obtained from the
    // solution
    if (delta_max_bound_violation > 1e-12)
      highsLogDev(options.log_options, HighsLogType::kWarning,
                  "Inconsistent max bound violation: MIP solver (%10.4g); LP "
                  "(%10.4g); Difference of %10.4g\n",
                  mip_max_bound_violation, info.max_primal_infeasibility,
                  delta_max_bound_violation);
    info.max_integrality_violation = solver.integrality_violation_;
    if (info.max_integrality_violation > options.mip_feasibility_tolerance)
      info.primal_solution_status = kSolutionStatusInfeasible;
  }
  return return_status;
}

HighsPostsolveStatus runPostsolve(PresolveComponent& presolve,
                                  const HighsLp& lp,
                                  const HighsOptions& options) {
  const bool have_primal_solution =
      presolve.data_.recovered_solution_.value_valid;
  // Need at least a primal solution
  if (!have_primal_solution)
    return HighsPostsolveStatus::kNoPrimalSolutionError;
  const bool have_dual_solution = presolve.data_.recovered_solution_.dual_valid;
  const HighsInt report_3040_col = -578;
  const bool have_basis = presolve.data_.recovered_basis_.valid;
  presolve.data_.postSolveStack.undo(
      options, presolve.data_.recovered_solution_,
      presolve.data_.recovered_basis_, 0, report_3040_col);
  if (have_basis && !isBasisConsistent(lp, presolve.data_.recovered_basis_)) {
    // Recovered basis was assumed to be consistent, but #3323
    // exposes that in exceptional circumstances it may not be,
    // so check here and return solver error if it is
    // inconsistent
    highsLogUser(options.log_options, HighsLogType::kError,
                 "Highs::runPostsolve: Error in basis after postsolve\n");
    return HighsPostsolveStatus::kBasisError;
  }
  // Compute the row activities
  assert(lp.a_matrix_.isColwise());
  calculateRowValuesQuad(lp, presolve.data_.recovered_solution_);

  if (have_dual_solution && lp.sense_ == ObjSense::kMaximize) {
    // Negate the dual values since lp is a maximization
    for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++)
      presolve.data_.recovered_solution_.col_dual[iCol] *= -1;
    for (HighsInt iRow = 0; iRow < lp.num_row_; iRow++)
      presolve.data_.recovered_solution_.row_dual[iRow] *= -1;
  }

  // Ensure that the postsolve status is used to set
  // presolve.postsolve_status_, as well as being returned
  HighsPostsolveStatus postsolve_status =
      HighsPostsolveStatus::kSolutionRecovered;
  presolve.postsolve_status_ = postsolve_status;
  return postsolve_status;
}
