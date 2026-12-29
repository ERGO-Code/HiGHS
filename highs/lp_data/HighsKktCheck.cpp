/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HighsKktCheck.cpp
 * @brief
 */
#include "lp_data/HighsKktCheck.h"

#include "lp_data/HighsSolution.h"
#include "lp_data/HighsSolve.h"

// Public methods

// KKT check for LP primal-dual solution (where the dual solution may
// be invalid)
HighsKktCheckStatus HighsKktCheck::status(HighsModelStatus& model_status,
                                          const HighsLp& lp,
                                          const HighsSolution& solution,
                                          const std::string& call_message,
                                          HighsKktCheckControl* control) {
  HighsBasis basis;
  return this->status(model_status, lp, solution, basis, call_message, control);
}

// KKT check for QP primal-dual solution (where the dual solution may
// be invalid)
HighsKktCheckStatus HighsKktCheck::status(HighsModelStatus& model_status,
                                          const HighsLp& lp,
                                          const HighsHessian& hessian,
                                          const HighsSolution& solution,
                                          const std::string& call_message,
                                          HighsKktCheckControl* control) {
  assert(hessian.dim());
  std::vector<HighsCDouble> hessian_gradient;
  hessian.productQuad(solution.col_value, hessian_gradient);
  HighsBasis basis;
  return this->status(model_status, lp, hessian_gradient.data(), solution,
                      basis, call_message, control);
}
// KKT check with LP primal-dual-basic solution (where the dual
// solution and basis may be invalid)
HighsKktCheckStatus HighsKktCheck::status(HighsModelStatus& model_status,
                                          const HighsLp& lp,
                                          const HighsSolution& solution,
                                          const HighsBasis& basis,
                                          const std::string& call_message,
                                          HighsKktCheckControl* control) {
  return this->status(model_status, lp, nullptr, solution, basis, call_message,
                      control);
}

std::string HighsKktCheck::statusToString(
    const HighsKktCheckStatus check_status) const {
  switch (check_status) {
    case HighsKktCheckStatus::kNotSet:
      return "Not set";
    case HighsKktCheckStatus::kSatisfied:
      return "Satisfied";
    case HighsKktCheckStatus::kNotSatisfied:
      return "Not satisfied";
    case HighsKktCheckStatus::kError:
      return "Error";
    case HighsKktCheckStatus::kPostsolveOk:
      return "Postsolve OK";
    case HighsKktCheckStatus::kPostsolveWarning:
      return "Postsolve warning";
    case HighsKktCheckStatus::kPostsolveFailure:
      return "Postsolve failure";
  }
  return "Not known";
}

bool HighsKktCheck::statusIsValid(
    const HighsKktCheckStatus kkt_check_status) const {
  if (this->performPostsolve())
    return statusWithPostsolveIsValid(kkt_check_status);
  return statusWithoutPostsolveIsValid(kkt_check_status);
}

bool HighsKktCheck::statusIsError(
    const HighsKktCheckStatus kkt_check_status) const {
  if (this->performPostsolve())
    return statusWithPostsolveIsError(kkt_check_status);
  return statusWithoutPostsolveIsError(kkt_check_status);
}

// Private methods
/*
void HighsKktCheck::clear() {
  original_lp_ = nullptr;
  presolve_ = nullptr;
}
*/

// KKT check with primal-dual-basic solution (where the dual solution
// and basis may be invalid)
HighsKktCheckStatus HighsKktCheck::status(HighsModelStatus& model_status,
                                          const HighsLp& lp,
                                          const HighsCDouble* hessian_gradient,
                                          const HighsSolution& solution,
                                          const HighsBasis& basis,
                                          const std::string& call_message,
                                          HighsKktCheckControl* control) {
  // Report only the statements and warning from this check
  this->optimality_statement_ = "";
  this->postsolve_statement_ = "";
  this->cost_bound_norm_statement_ = "";
  this->postsolve_warning_ = false;

  // Use the default control values if none are supplied
  HighsKktCheckControl default_control;
  if (!control) control = &default_control;

  std::string model_class = hessian_gradient ? "QP " : "LP ";
  std::string presolved = this->original_lp_ ? "Presolved " : "";
  std::string model_type = presolved + model_class;

  auto statusReturn = [&](const HighsKktCheckStatus kkt_check_status) {
    this->optimality_statement_ = model_type + this->optimality_statement_;
    assert(kkt_check_status != HighsKktCheckStatus::kNotSet);
    return kkt_check_status;
  };

  const double max_allowed_tolerance_relative_violation =
      control->max_violation;
  const bool allow_logging = control->allow_logging;
  assert(max_allowed_tolerance_relative_violation > 0);
  const HighsOptions& options = this->options_;
  const HighsKktCheckStatus model_kkt_status =
      this->kktCheck(model_status, this->info_, lp, hessian_gradient, solution,
                     basis, options, call_message, control);

  // Feed back the active cost/bound norms and possibly comment on
  // any user-suppled values
  if (control->cost_norm > 0 && control->bound_norm > 0) {
    this->cost_bound_norm_statement_ = highsFormatToString(
        "Cost/bound norms: user-supplied (%8.3g/%8.3g) "
        "differ from active (%8.3g/%8.3g) "
        "by factors (%8.3g/%8.3g)",
        control->cost_norm, control->bound_norm, this->info_.active_cost_norm,
        this->info_.active_bound_norm,
        control->cost_norm / this->info_.active_cost_norm,
        control->bound_norm / this->info_.active_bound_norm);
    if (allow_logging)
      highsLogUser(options.log_options, HighsLogType::kInfo,
                   "HighsKktCheck::status %s\n",
                   this->cost_bound_norm_statement_.c_str());
    control->cost_norm = this->info_.active_cost_norm;
    control->bound_norm = this->info_.active_bound_norm;
  }
  // Return if the KKT check isn't satisfied, or there is no postsolve
  // to perform (so KKT for the original model can be checked)
  if (model_kkt_status != HighsKktCheckStatus::kSatisfied ||
      !this->performPostsolve())
    return statusReturn(model_kkt_status);

  // KKT satisfied for the presolved problem and there is data to test
  // for the original problem, so check KKT for original problem
  model_type = "Original " + model_class;

  // The HighsBasis parameter is just so that HighsKktCheck::kktCheck
  // can be used with basic solutions - for which there is no presolve
  // or original model data, so cannot reach here
  assert(!basis.valid);

  // No presolve for QP yet, so shouldn't reach here for a QP
  assert(!this->original_hessian_);

  // Perform primal-dual postsolve
  this->presolve_->data_.recovered_solution_ = solution;
  this->presolve_->data_.recovered_basis_.clear();

  HighsPostsolveStatus postsolve_status =
      runPostsolve(*presolve_, *original_lp_, options);

  if (postsolve_status != HighsPostsolveStatus::kSolutionRecovered) {
    // Postsolve can only fail if there is no primal solution (or if
    // there is an error in forming the basis - but this is only
    // primal-dual postsolve)
    assert(!solution.value_valid);
    this->postsolve_statement_ = highsFormatToString(
        "HighsKktCheck::status Postsolve return status: %s\n",
        utilPostsolveStatusToString(postsolve_status).c_str());
    this->optimality_statement_ = "Postsolve failure";
    return statusReturn(HighsKktCheckStatus::kPostsolveFailure);
  }
  const HighsSolution& original_solution =
      this->presolve_->data_.recovered_solution_;
  std::vector<HighsCDouble> original_hessian_gradient;
  HighsCDouble* original_hessian_gradient_p = nullptr;
  // No postsolve for QPs yet, but this is how the KKT check on the
  // original model will be done!
  assert(!this->original_hessian_);
  if (this->original_hessian_) {
    this->original_hessian_->productQuad(original_solution.col_value,
                                         original_hessian_gradient);
    original_hessian_gradient_p = original_hessian_gradient.data();
  }
  // Need separate HighsInfo for both the presolved model and the
  // original model so that increase in relative tolerance violation
  // can be assessed (as a measure of postsolve error), but initialise
  // original_model_info_ in case it's used to overwrite info_;
  this->original_model_info_ = this->info_;
  const HighsKktCheckStatus original_model_kkt_status =
      this->kktCheck(model_status, this->original_model_info_, *original_lp_,
                     original_hessian_gradient_p, original_solution, basis,
                     options, call_message, control);
  if (original_model_kkt_status != HighsKktCheckStatus::kSatisfied) {
    // Determine whether to warn of postsolve error, but if there's no
    // original_model_info_, HighsKktCheckStatus::kPostsolveFailure is
    // returned
    if (this->setPrimalDualPostsolveWarning(control) ==
        HighsKktCheckStatus::kPostsolveFailure) {
      if (allow_logging) highsLogUser(options.log_options, HighsLogType::kError, "%s\n",
				      this->postsolve_statement_);				      
      return statusReturn(HighsKktCheckStatus::kPostsolveFailure);
    }
    // If a warning of postsolve error has been issued, then
    // this->postsolve_warning_ is true, allowing
    // original_model_kkt_status to be returned
    if (this->postsolve_warning_ && allow_logging)
      highsLogUser(options.log_options, HighsLogType::kWarning, "%s\n",
		   this->postsolve_statement_);
  }
  assert(!basis.valid);
  this->info_ = this->original_model_info_;
  return statusReturn(original_model_kkt_status);
}

HighsKktCheckStatus HighsKktCheck::kktCheck(
    HighsModelStatus& model_status, HighsInfo& info, const HighsLp& lp,
    const HighsCDouble* hessian_gradient, const HighsSolution& solution,
    const HighsBasis& basis, const HighsOptions& options,
    const std::string& call_message, HighsKktCheckControl* control) {
  if (!solution.value_valid) return HighsKktCheckStatus::kError;
  const double max_allowed_tolerance_relative_violation =
      control ? control->max_violation : kKktDefaultMaxAllowedRelativeViolation;
  const bool allow_logging = control ? control->allow_logging : true;
  const bool has_dual_values = solution.dual_valid;
  const HighsLogOptions& log_options = options.log_options;

  // Set the solver-dependent tolerances
  const bool solved_as_mip = lp.isMip() && !options.solve_relaxation;
  HighsKktTolerances tolerances = options.getKktTolerances(solved_as_mip);
  const double primal_feasibility_tolerance = tolerances.primal_feasibility;
  const double dual_feasibility_tolerance = tolerances.dual_feasibility;
  const double primal_residual_tolerance = tolerances.primal_residual;
  const double dual_residual_tolerance = tolerances.dual_residual;
  const double optimality_tolerance = tolerances.optimality;

  const bool get_residuals = !basis.valid;
  if (hessian_gradient) {
    getKktFailures(options, lp, hessian_gradient, solution, info,
                   get_residuals);
  } else {
    getLpKktFailures(options, lp, solution, basis, info, nullptr,
                     get_residuals);
  }
  if (model_status == HighsModelStatus::kOptimal && allow_logging)
    reportKktFailures(lp, options, info, call_message);
  // get_residuals is false when there is a valid basis, since
  // residual errors are assumed to be small, so
  // info.num_primal_residual_errors = -1, since they aren't
  // known. Hence don't consider this in identifying unboundedness
  // from HighsModelStatus::kUnboundedOrInfeasible
  if (model_status == HighsModelStatus::kUnboundedOrInfeasible &&
      info.num_primal_infeasibilities == 0 &&
      (!get_residuals || info.num_primal_residual_errors == 0))
    model_status = HighsModelStatus::kUnbounded;
  bool was_optimal = model_status == HighsModelStatus::kOptimal;
  bool kkt_ok = true;
  bool written_optimality_error_header = false;

  auto foundOptimalityError = [&]() {
    kkt_ok = false;
    if (!was_optimal || written_optimality_error_header || !allow_logging)
      return;
    highsLogUser(log_options, HighsLogType::kWarning,
                 "LP solver claims optimality, but with\n");
    written_optimality_error_header = true;
  };

  const bool debug_logging = true;
  double max_primal_tolerance_relative_violation = 0;
  double max_dual_tolerance_relative_violation = 0;
  double primal_dual_objective_tolerance_relative_violation = 0;
  if (basis.valid) {
    if (info.num_primal_infeasibilities > 0) {
      double tolerance_relative_violation =
          info.max_primal_infeasibility / primal_feasibility_tolerance;
      assert(tolerance_relative_violation >= 1);
      max_primal_tolerance_relative_violation =
          std::max(tolerance_relative_violation,
                   max_primal_tolerance_relative_violation);
      foundOptimalityError();
      if (was_optimal && allow_logging)
        highsLogUser(
            log_options, HighsLogType::kWarning,
            "   num/max/sum %6d / %8.3g / %8.3g primal "
            "infeasibilities       (tolerance = %4.0e)\n",
            int(info.num_primal_infeasibilities), info.max_primal_infeasibility,
            info.sum_primal_infeasibilities, primal_feasibility_tolerance);
    }
    if (info.num_dual_infeasibilities > 0) {
      double tolerance_relative_violation =
          info.max_dual_infeasibility / dual_feasibility_tolerance;
      assert(tolerance_relative_violation >= 1);
      max_dual_tolerance_relative_violation = std::max(
          tolerance_relative_violation, max_dual_tolerance_relative_violation);
      foundOptimalityError();
      if (was_optimal && allow_logging)
        highsLogUser(log_options, HighsLogType::kWarning,
                     "   num/max/sum %6d / %8.3g / %8.3g   dual "
                     "infeasibilities       (tolerance = %4.0e)\n",
                     int(info.num_dual_infeasibilities),
                     info.max_dual_infeasibility, info.sum_dual_infeasibilities,
                     dual_feasibility_tolerance);
    }
    // An optimal basic solution has no complementarity violations
    // by construction, and can be assumed to have no relative
    // primal or dual residual errors or meaningful primal dual
    // objective error
    bool unexpected_error_if_optimal = info.num_complementarity_violations != 0;
    HighsCDouble local_dual_objective = 0;
    if (info.primal_dual_objective_error > optimality_tolerance) {
      // Ignore primal-dual objective errors if both objectives are small
      const bool ok_dual_objective = computeDualObjectiveValueQuad(
          nullptr, lp, solution, local_dual_objective);
      assert(ok_dual_objective);
      if (info.objective_function_value * info.objective_function_value >
              optimality_tolerance &&
          double(local_dual_objective * local_dual_objective) >
              optimality_tolerance)
        unexpected_error_if_optimal = true;
    }
    const bool know_residual_errors =
        info.num_primal_residual_errors != kHighsIllegalResidualCount;
    if (know_residual_errors) {
      unexpected_error_if_optimal =
          unexpected_error_if_optimal ||
          info.num_relative_primal_residual_errors != 0 ||
          info.num_relative_dual_residual_errors != 0;
      if (info.num_relative_primal_residual_errors > 0) {
        double tolerance_relative_violation =
            info.max_relative_primal_residual_error / primal_residual_tolerance;
        assert(tolerance_relative_violation >= 1);
        max_primal_tolerance_relative_violation =
            std::max(tolerance_relative_violation,
                     max_primal_tolerance_relative_violation);
      }
      if (info.num_relative_dual_residual_errors > 0) {
        double tolerance_relative_violation =
            info.max_relative_dual_residual_error / dual_residual_tolerance;
        assert(tolerance_relative_violation >= 1);
        max_dual_tolerance_relative_violation =
            std::max(tolerance_relative_violation,
                     max_dual_tolerance_relative_violation);
      }
    }

    if (was_optimal && unexpected_error_if_optimal && allow_logging) {
      highsLogUser(
          log_options, HighsLogType::kWarning,
          "Optimal basic solution has %d complementarity violations and %g "
          "primal dual objective error from primal (dual) objective = %g "
          "(%g)\n",
          int(info.num_complementarity_violations),
          info.primal_dual_objective_error, info.objective_function_value,
          double(local_dual_objective));
      if (know_residual_errors) {
        highsLogUser(
            log_options, HighsLogType::kWarning,
            "   num/max %6d / %8.3g  relative primal residual errors         "
            "(tolerance = %4.0e)\n",
            int(info.num_relative_primal_residual_errors),
            info.max_relative_primal_residual_error, primal_residual_tolerance);
        highsLogUser(
            log_options, HighsLogType::kWarning,
            "   num/max %6d / %8.3g  relative   dual residual errors         "
            "(tolerance = %4.0e)\n",
            int(info.num_relative_dual_residual_errors),
            info.max_relative_dual_residual_error, dual_residual_tolerance);
      }
      assert(info.num_complementarity_violations == 0);
      assert(info.primal_dual_objective_error <= optimality_tolerance);
      if (know_residual_errors) {
        assert(info.num_relative_primal_residual_errors == 0);
        assert(info.num_relative_dual_residual_errors == 0);
      }
    }
    // Infeasibility of the primal and dual solutions based on number
    // of primal/dual infeasibilities should have been set in
    // getKktFailures, but qualify this if the residuals are
    // meaningful
    if (info.num_primal_infeasibilities) {
      assert(info.primal_solution_status == kSolutionStatusInfeasible);
    } else {
      info.primal_solution_status = kSolutionStatusFeasible;
    }
    if (info.num_dual_infeasibilities) {
      assert(info.dual_solution_status == kSolutionStatusInfeasible);
    } else {
      info.dual_solution_status = kSolutionStatusFeasible;
    }
    // Overrule feasibility if large relative tolerance failures have
    // occurred - pretty inconceivable since absolute residuals should
    // be small with a basis
    if (max_primal_tolerance_relative_violation >
        max_allowed_tolerance_relative_violation)
      info.primal_solution_status = kSolutionStatusInfeasible;
    if (max_dual_tolerance_relative_violation >
        max_allowed_tolerance_relative_violation)
      info.dual_solution_status = kSolutionStatusInfeasible;
  } else {
    // A solution without a basis may have primal or dual residual
    // errors, and complementarity errors - due to the convergence
    // being based on relative primal-dual objective error, so test
    // the latter
    if (debug_logging || info.num_primal_infeasibilities > 0) {
      double tolerance_relative_violation = debug_logging ? 1 :
          info.max_primal_infeasibility / primal_feasibility_tolerance;
      assert(tolerance_relative_violation >= 1);
      max_primal_tolerance_relative_violation =
          std::max(tolerance_relative_violation,
                   max_primal_tolerance_relative_violation);
      if (debug_logging || info.num_primal_infeasibilities > 0) {
        foundOptimalityError();
        if (was_optimal && allow_logging)
          highsLogUser(log_options, HighsLogType::kWarning,
                       "   num/max %6d / %8.3g          primal infeasibilities "
                       "(tolerance = %4.0e)\n",
                       int(info.num_primal_infeasibilities),
                       info.max_primal_infeasibility,
                       primal_feasibility_tolerance);
      }
    }
    if (debug_logging || info.num_dual_infeasibilities > 0) {
      double tolerance_relative_violation = debug_logging ? 1 :
          info.max_dual_infeasibility / dual_feasibility_tolerance;
      assert(tolerance_relative_violation >= 1);
      max_dual_tolerance_relative_violation = std::max(
          tolerance_relative_violation, max_dual_tolerance_relative_violation);
      if (debug_logging || info.num_dual_infeasibilities > 0) {
        foundOptimalityError();
        if (was_optimal && allow_logging)
          highsLogUser(log_options, HighsLogType::kWarning,
                       "   num/max %6d / %8.3g            dual infeasibilities "
                       "(tolerance = %4.0e)\n",
                       int(info.num_dual_infeasibilities),
                       info.max_dual_infeasibility,
                       dual_feasibility_tolerance);
      }
    }
    if (debug_logging || info.num_relative_primal_residual_errors > 0) {
      double tolerance_relative_violation = debug_logging ? 1 :
          info.max_relative_primal_residual_error / primal_residual_tolerance;
      assert(tolerance_relative_violation >= 1);
      max_primal_tolerance_relative_violation =
          std::max(tolerance_relative_violation,
                   max_primal_tolerance_relative_violation);
      if (debug_logging || info.num_relative_primal_residual_errors > 0) {
        foundOptimalityError();
        if (was_optimal && allow_logging)
          highsLogUser(log_options, HighsLogType::kWarning,
                       "   num/max %6d / %8.3g relative primal residual errors "
                       "(tolerance = %4.0e)\n",
                       int(info.num_relative_primal_residual_errors),
                       info.max_relative_primal_residual_error,
                       primal_residual_tolerance);
      }
    }
    if (debug_logging || info.num_relative_dual_residual_errors > 0) {
      double tolerance_relative_violation = debug_logging ? 1 :
          info.max_relative_dual_residual_error / dual_residual_tolerance;
      assert(tolerance_relative_violation >= 1);
      max_dual_tolerance_relative_violation = std::max(
          tolerance_relative_violation, max_dual_tolerance_relative_violation);
      if (debug_logging || info.num_relative_dual_residual_errors > 0) {
        foundOptimalityError();
        if (was_optimal && allow_logging)
          highsLogUser(log_options, HighsLogType::kWarning,
                       "   num/max %6d / %8.3g relative   dual residual errors "
                       "(tolerance = %4.0e)\n",
                       int(info.num_relative_dual_residual_errors),
                       info.max_relative_dual_residual_error,
                       dual_residual_tolerance);
      }
    }
    if (debug_logging || info.primal_dual_objective_error > optimality_tolerance) {
      primal_dual_objective_tolerance_relative_violation = debug_logging ? 1 :
          info.primal_dual_objective_error / optimality_tolerance;
      assert(primal_dual_objective_tolerance_relative_violation >= 1);
      foundOptimalityError();
      if (was_optimal && allow_logging)
        highsLogUser(
            log_options, HighsLogType::kWarning,
            "                    %8.3g relative P-D objective error    "
            "(tolerance = %4.0e)\n",
            info.primal_dual_objective_error, optimality_tolerance);
    }
    // Set the primal and dual solution status according to tolerance failure
    if (max_primal_tolerance_relative_violation >
        max_allowed_tolerance_relative_violation) {
      info.primal_solution_status = kSolutionStatusInfeasible;
    } else {
      info.primal_solution_status = kSolutionStatusFeasible;
    }
    if (max_dual_tolerance_relative_violation >
        max_allowed_tolerance_relative_violation) {
      info.dual_solution_status = kSolutionStatusInfeasible;
    } else {
      info.dual_solution_status = kSolutionStatusFeasible;
    }
  }
  double max_tolerance_relative_violation =
      primal_dual_objective_tolerance_relative_violation;
  max_tolerance_relative_violation =
      std::max(max_primal_tolerance_relative_violation,
               max_tolerance_relative_violation);
  max_tolerance_relative_violation = std::max(
      max_dual_tolerance_relative_violation, max_tolerance_relative_violation);

  // Record the maximum relative violation of primal/dual tolerances
  info.max_tolerance_relative_violation = max_tolerance_relative_violation;
  // Validate the condition for max_tolerance_relative_violation being zero
  if (info.num_primal_infeasibilities == 0 &&
      info.num_dual_infeasibilities == 0 &&
      info.primal_dual_objective_error <= optimality_tolerance) {
    const bool know_residual_errors =
        info.num_primal_residual_errors != kHighsIllegalResidualCount;
    const HighsInt num_residual_errors =
        know_residual_errors ? std::max(info.num_primal_residual_errors,
                                        info.num_dual_residual_errors)
                             : 0;
    if (num_residual_errors == 0) assert(debug_logging || max_tolerance_relative_violation == 0);
  }
  // Any values contributing to max_tolerance_relative_violation
  // should only have been computed with violations exceeding the
  // tolerance, so a nonzero value of max_tolerance_relative_violation
  // should be at least 1 (strictly greater than 1 with exact
  // arithmetic, but let's not try too hard...)
  assert(max_tolerance_relative_violation == 0 ||
         max_tolerance_relative_violation >= 1);
  // Default statement
  this->optimality_statement_ = highsFormatToString(
      "Not optimal: relative violation of absolute tolerances is %8.3g",
      max_tolerance_relative_violation);
  // Now see whether optimality is compromised or permitted given the tolerance
  // failures
  if (model_status == HighsModelStatus::kOptimal) {
    if (max_tolerance_relative_violation >
        max_allowed_tolerance_relative_violation) {
      model_status = HighsModelStatus::kUnknown;
      this->optimality_statement_ = highsFormatToString(
          "Model status changed from \"Optimal\" to \"Unknown\""
          " since relative violation of absolute tolerances is %8.3g",
          max_tolerance_relative_violation);
      if (allow_logging) {
        highsLogUser(log_options, HighsLogType::kWarning, "%s\n",
                     this->optimality_statement_.c_str());
        highsLogUser(
            log_options, HighsLogType::kInfo,
            "         Using active cost norm = %8.3g; active bound norm "
            "= %8.3g\n",
            info.active_cost_norm, info.active_bound_norm);
      }
    } else {
      // Relative violations are OK, but only log if they are true
      // violations (ie greater than 1)
      if (max_allowed_tolerance_relative_violation > 1 &&
          max_tolerance_relative_violation > 1) {
        this->optimality_statement_ = highsFormatToString(
            "Model status remains \"Optimal\" since relative violation of "
            "absolute tolerances is no more than %8.3g",
            max_tolerance_relative_violation);
        if (allow_logging)
          highsLogUser(log_options, HighsLogType::kInfo, "%s\n",
                       this->optimality_statement_.c_str());
      } else {
        this->optimality_statement_ =
            "Model status remains \"Optimal\" since absolute tolerances are "
            "satisfied";
      }
    }
  } else if (model_status == HighsModelStatus::kUnknown &&
             max_tolerance_relative_violation <=
                 max_allowed_tolerance_relative_violation) {
    model_status = HighsModelStatus::kOptimal;
    this->optimality_statement_ =
        "Model status changed from \"Unknown\" to \"Optimal\"";
    if (allow_logging)
      highsLogUser(log_options, HighsLogType::kWarning, "%s\n",
                   this->optimality_statement_.c_str());
  }
  info.valid = true;
  return model_status == HighsModelStatus::kOptimal
             ? HighsKktCheckStatus::kSatisfied
             : HighsKktCheckStatus::kNotSatisfied;
}

HighsKktCheckStatus HighsKktCheck::setPrimalDualPostsolveWarning(
    const HighsKktCheckControl* control) {
  assert(control);
  const double postsolve_warning_threshold =
      control->postsolve_warning_threshold;
  this->postsolve_statement_ = "";
  this->postsolve_warning_ = false;
  HighsKktCheckStatus postsolve_status = HighsKktCheckStatus::kNotSet;

  auto setPrimalDualPostsolveWarningReturn = [&]() {
    assert(this->postsolve_statement_ != "");
    assert(postsolve_status != HighsKktCheckStatus::kNotSet);
    return postsolve_status;
  };

  // Without valid info for the original model, no warning can be
  // assessed
  if (!this->original_model_info_.valid) {
    this->postsolve_statement_ =
        "No valid info for the original model, so any primal-dual postsolve "
        "error cannot be assessed";
    postsolve_status = HighsKktCheckStatus::kPostsolveFailure;
    return setPrimalDualPostsolveWarningReturn();
  }
  // Valid info for the reduced model must be valid for it to be
  // sensible to call this method
  assert(this->info_.valid);
  // Cannot expect KKT errors to be less for the original model than
  // the presolved model
  assert(postsolve_warning_threshold >= 1.0);
  // this->original_model_info_.valid
  double reduced_model_max_tolerance_relative_violation =
      this->info_.max_tolerance_relative_violation;
  // The reduced model's maximum relative violation of tolerances is
  // zero if the absolute primal and dual infeasibility tolerances are
  // satisfied, the primal-dual objecive tolerance is satisfied, and
  // (if known) the primal or dual residual errors are within the
  // tolerance
  double original_model_max_tolerance_relative_violation =
      this->original_model_info_.max_tolerance_relative_violation;
  bool issue_postsolve_warning = false;
  if (reduced_model_max_tolerance_relative_violation > 0) {
    issue_postsolve_warning =
        original_model_max_tolerance_relative_violation >
        postsolve_warning_threshold *
            reduced_model_max_tolerance_relative_violation;
  } else {
    // No primal/dual infeasibilities or residual errors in the reduced model
    issue_postsolve_warning = original_model_max_tolerance_relative_violation >
                              postsolve_warning_threshold;
  }
  if (issue_postsolve_warning) {
    this->postsolve_statement_ = highsFormatToString(
        "Relative violation of primal-dual tolerances in the original model "
        "(%8.3g) exceeds that for the presolved model (%8.3g) by a factor of "
        "%8.3g, suggesting error in postsolve\n",
        original_model_max_tolerance_relative_violation,
        reduced_model_max_tolerance_relative_violation,
        original_model_max_tolerance_relative_violation /
            reduced_model_max_tolerance_relative_violation);
    this->postsolve_warning_ = true;
    postsolve_status = HighsKktCheckStatus::kPostsolveWarning;
    return setPrimalDualPostsolveWarningReturn();
  }
  this->postsolve_statement_ = "No primal-dual postsolve error suspected";
  postsolve_status = HighsKktCheckStatus::kPostsolveOk;
  return setPrimalDualPostsolveWarningReturn();
}

bool HighsKktCheck::performPostsolve() const {
  if (this->presolve_) {
    // Postsolve will be performed, so there must be an original
    // HighsLp instance
    assert(this->original_lp_);
    // The original model should not be a QP (yet!)
    assert(!this->original_hessian_);
    return true;
  }
  // Postsolve will not be performed, so there must be no original
  // HighsLp instance
  assert(!this->original_lp_);
  // The original model should not be a QP (yet!)
  assert(!this->original_hessian_);
  return false;
}

/*
void HighsKktCheckControl::clear() {
  this->allow_logging = true;
  this->max_violation = kKktDefaultMaxAllowedRelativeViolation;
  this->postsolve_warning_threshold = kKktDefaultPostsolveWarningThreshold;
  this->cost_norm = -1;
  this->bound_norm = -1;
}
*/

// End of methods in HighsKktCheck class

bool statusWithPostsolveIsValid(const HighsKktCheckStatus kkt_check_status) {
  // Indicates whether kkt_check_status is a valid return when
  // postsolve has been performed
  return kkt_check_status == HighsKktCheckStatus::kSatisfied ||
         kkt_check_status == HighsKktCheckStatus::kNotSatisfied ||
         kkt_check_status == HighsKktCheckStatus::kError ||
         kkt_check_status == HighsKktCheckStatus::kPostsolveFailure;
}

bool statusWithPostsolveIsError(const HighsKktCheckStatus kkt_check_status) {
  // Indicates whether kkt_check_status corresponds to an error when
  // postsolve has been performed
  //
  // Return true iff kkt_check_status is not valid, or it's a valid
  // status corresponding to an error
  return !statusWithPostsolveIsValid(kkt_check_status) ||
         kkt_check_status == HighsKktCheckStatus::kError ||
         kkt_check_status == HighsKktCheckStatus::kPostsolveFailure;
}

bool statusWithoutPostsolveIsValid(const HighsKktCheckStatus kkt_check_status) {
  // Indicates whether kkt_check_status is a valid return when
  // postsolve has not been performed
  return kkt_check_status == HighsKktCheckStatus::kSatisfied ||
         kkt_check_status == HighsKktCheckStatus::kNotSatisfied ||
         kkt_check_status == HighsKktCheckStatus::kError;
}

bool statusWithoutPostsolveIsError(const HighsKktCheckStatus kkt_check_status) {
  // Indicates whether kkt_check_status corresponds to an error when
  // postsolve has not been performed
  //
  // Return true iff kkt_check_status is not valid, or it's a valid
  // status corresponding to an error
  return !statusWithoutPostsolveIsValid(kkt_check_status) ||
         kkt_check_status == HighsKktCheckStatus::kError;
}

// getKktFailures determines at least the KKT data in HighsInfo, and
// possibly data in HighsPrimalDualErrors for solution logging when
// solving LPs.
//
// Need both a generic entry point and generic method to perform KKT
// checking. The former is because we want to just pass a HighsModel
// instance, its solution and basis, and the latter is to avoid code
// duplication. Between the minimal entry point and the inner method,
// there are specific entry points for LP and QP - because a
// HighsModel may not exist at the calling point when solving an
// LP/MIP - and because the basis is only used when computing
// HighsPrimalDualErrors for LPs
//
// Generic entry point is getKktFailures, noting that there are
// default values of nullptr for primal_dual_errors and false for
// get_residuals, since their calculation is not always needed
//
void getKktFailures(const HighsOptions& options, const HighsModel& model,
                    const HighsSolution& solution, const HighsBasis& basis,
                    HighsInfo& info, HighsPrimalDualErrors* primal_dual_errors,
                    const bool get_residuals) {
  if (model.isQp()) {
    getQpKktFailures(options, model, solution, info);
  } else {
    getLpKktFailures(options, model.lp_, solution, basis, info,
                     primal_dual_errors, get_residuals);
  }
}

// Entry point for QPs
void getQpKktFailures(const HighsOptions& options, const HighsModel& model,
                      const HighsSolution& solution, HighsInfo& info) {
  assert(model.isQp());
  vector<HighsCDouble> hessian_gradient;
  model.hessianProductQuad(solution.col_value, hessian_gradient);
  getKktFailures(options, model.lp_, hessian_gradient.data(), solution, info);
}

// Entry point for LPs
void getLpKktFailures(const HighsOptions& options, const HighsLp& lp,
                      const HighsSolution& solution, const HighsBasis& basis,
                      HighsInfo& info,
                      HighsPrimalDualErrors* primal_dual_errors,
                      const bool get_residuals) {
  getKktFailures(options, lp, nullptr, solution, info, get_residuals);
  if (primal_dual_errors != nullptr) {
    getPrimalDualBasisErrors(options, lp, solution, basis, *primal_dual_errors);
    getPrimalDualGlpsolErrors(options, lp, nullptr, solution,
                              *primal_dual_errors);
  }
}

// Inner method
void getKktFailures(const HighsOptions& options, const HighsLp& lp,
                    const HighsCDouble* hessian_gradient,
                    const HighsSolution& solution, HighsInfo& info,
                    const bool get_residuals) {
  double& active_cost_norm = info.active_cost_norm;
  double& active_bound_norm = info.active_bound_norm;

  const bool have_primal_solution = solution.value_valid;
  const bool have_dual_solution = solution.dual_valid;
  const bool have_integrality = (lp.integrality_.size() != 0);

  // Primal/dual solution status on entry can be feasible or
  // infeasible, because it refers to the previous problem solved, so
  // can't check whether something meaningful is being changed
  info.primal_solution_status = kSolutionStatusNone;
  info.dual_solution_status = kSolutionStatusNone;

  // Check that there is no dual solution if there's no primal solution
  assert(have_primal_solution || !have_dual_solution);

  // Invalidate all the KKT measures
  info.invalidateKkt();

  // Without a primal solution, nothing can be done!
  if (!have_primal_solution) return;

  // Set the solver-dependent tolerances
  const bool solved_as_mip = lp.isMip() && !options.solve_relaxation;
  HighsKktTolerances tolerances = options.getKktTolerances(solved_as_mip);
  const double mip_feasibility_tolerance = tolerances.mip_feasibility;
  const double primal_feasibility_tolerance = tolerances.primal_feasibility;
  const double dual_feasibility_tolerance = tolerances.dual_feasibility;
  const double primal_residual_tolerance = tolerances.primal_residual;
  const double dual_residual_tolerance = tolerances.dual_residual;
  const double optimality_tolerance = tolerances.optimality;

  // info are the values computed in this method
  HighsInt& num_primal_infeasibility = info.num_primal_infeasibilities;
  double& max_primal_infeasibility = info.max_primal_infeasibility;
  double& sum_primal_infeasibility = info.sum_primal_infeasibilities;

  HighsInt& num_dual_infeasibility = info.num_dual_infeasibilities;
  double& max_dual_infeasibility = info.max_dual_infeasibility;
  double& sum_dual_infeasibility = info.sum_dual_infeasibilities;

  HighsInt& num_semi_infeasibility = info.num_semi_infeasibilities;
  double& max_semi_infeasibility = info.max_semi_infeasibility;
  double& sum_semi_infeasibility = info.sum_semi_infeasibilities;

  HighsInt& num_relative_primal_infeasibility =
      info.num_relative_primal_infeasibilities;
  double& max_relative_primal_infeasibility =
      info.max_relative_primal_infeasibility;

  HighsInt& num_relative_dual_infeasibility =
      info.num_relative_dual_infeasibilities;
  double& max_relative_dual_infeasibility =
      info.max_relative_dual_infeasibility;

  HighsInt& num_primal_residual_error = info.num_primal_residual_errors;
  double& max_primal_residual_error = info.max_primal_residual_error;

  HighsInt& num_dual_residual_error = info.num_dual_residual_errors;
  double& max_dual_residual_error = info.max_dual_residual_error;

  HighsInt& num_relative_primal_residual_error =
      info.num_relative_primal_residual_errors;
  double& max_relative_primal_residual_error =
      info.max_relative_primal_residual_error;

  HighsInt& num_relative_dual_residual_error =
      info.num_relative_dual_residual_errors;
  double& max_relative_dual_residual_error =
      info.max_relative_dual_residual_error;

  HighsInt& num_complementarity_violation = info.num_complementarity_violations;
  double& max_complementarity_violation = info.max_complementarity_violation;

  double& primal_dual_objective_error = info.primal_dual_objective_error;

  std::vector<double> effective_costs = getEffectiveCosts(lp, options);

  // Can assume that there is a primal solution
  assert(have_primal_solution);

  // There's a primal solution, so check its size and initialise the
  // infeasibility counts
  assert((int)solution.col_value.size() >= lp.num_col_);
  assert((int)solution.row_value.size() >= lp.num_row_);
  num_primal_infeasibility = 0;
  max_primal_infeasibility = 0;
  sum_primal_infeasibility = 0;
  num_semi_infeasibility = 0;
  max_semi_infeasibility = 0;
  sum_semi_infeasibility = 0;
  num_relative_primal_infeasibility = 0;
  max_relative_primal_infeasibility = 0;
  if (get_residuals) {
    num_primal_residual_error = 0;
    max_primal_residual_error = 0;
    num_relative_primal_residual_error = 0;
    max_relative_primal_residual_error = 0;
  }
  if (have_dual_solution) {
    // There's a dual solution, so check its size and initialise the
    // infeasibility counts
    assert((int)solution.col_dual.size() >= lp.num_col_);
    assert((int)solution.row_dual.size() >= lp.num_row_);
    num_dual_infeasibility = 0;
    max_dual_infeasibility = 0;
    sum_dual_infeasibility = 0;
    num_relative_dual_infeasibility = 0;
    max_relative_dual_infeasibility = 0;
    if (get_residuals) {
      num_dual_residual_error = 0;
      max_dual_residual_error = 0;
      num_relative_dual_residual_error = 0;
      max_relative_dual_residual_error = 0;
    }
  }
  // Possibly compute Ax and A^Ty (to form A^Ty-c) as residual check
  // for solution.row_value and -solution.col_dual
  std::vector<double> primal_activity;
  std::vector<double> dual_activity;
  if (get_residuals)
    lp.a_matrix_.productQuad(primal_activity, solution.col_value);
  if (get_residuals && have_dual_solution)
    lp.a_matrix_.productTransposeQuad(dual_activity, solution.row_dual);

  double max_col_primal_infeasibility = 0;
  double max_col_dual_infeasibility = 0;
  double max_relative_col_primal_infeasibility = 0;
  double max_relative_col_dual_infeasibility = 0;

  double primal_infeasibility;
  double relative_primal_infeasibility;
  double dual_infeasibility;
  double semi_infeasibility;
  double effective_cost = 0.0;
  double lower;
  double upper;
  double value;
  double dual = 0;
  uint8_t at_status;
  uint8_t mid_status;
  HighsVarType integrality = HighsVarType::kContinuous;
  HighsBasisStatus status;
  // Compute the infinity norm of all near-active column and row
  // bounds, since they contribute to the magnitude of the row values,
  // and dividing their residual error by the norm gives a relative
  // residual error: don't consider large inactive bounds, since they
  // don't affect the model
  //
  // In IPM without crossover, the columns and rows with values close
  // to their bounds are marginal in driving the algorithm so, by
  // computing the norm as we do, we capture the active bounds of all
  // these variables.
  //
  // In PDLP, only the constraint bounds contribute to the norm, but
  // do the variable bounds not (also) drive the algorithm
  //
  // In simplex the values of the nonbasic variables would be used,
  // since they determine the RHS of the system solved for the values
  // of the basic variables values. That said, by computing the norm
  // as we do, we capture the active bounds of all the nonbasic variables
  active_bound_norm = 0.0;
  // Compute the infinity norm of all near-active column duals, since
  // they contribute to the magnitude of the row values, and dividing
  // their residual error by the norm gives a relative residual error:
  // don't consider large inactive bounds, since they don't affect the
  // model
  active_cost_norm = 0.0;

  // Pass twice through this loop, once to determine the bound and
  // cost norms, and once to use them to assess relative
  // infeasibilities and residual errors
  for (HighsInt pass = 0; pass < 2; pass++) {
    for (HighsInt iVar = 0; iVar < lp.num_col_ + lp.num_row_; iVar++) {
      const bool is_col = iVar < lp.num_col_;
      if (is_col) {
        HighsInt iCol = iVar;
        effective_cost = effective_costs[iCol];
        if (hessian_gradient) effective_cost += double(hessian_gradient[iCol]);
        lower = lp.col_lower_[iCol];
        upper = lp.col_upper_[iCol];
        value = solution.col_value[iCol];
        if (have_dual_solution) dual = solution.col_dual[iCol];
        if (have_integrality) integrality = lp.integrality_[iCol];
        if (pass == 0) {
          if (dual * dual < dual_feasibility_tolerance) {
            // Dual close to zero
            active_cost_norm =
                std::max(std::fabs(effective_cost), active_cost_norm);
          }
          if (get_residuals && have_dual_solution) {
            // Subtract off the LP cost and any Hessian gradient value
            HighsCDouble q_dual_activity = HighsCDouble(dual_activity[iCol]) -
                                           HighsCDouble(lp.col_cost_[iCol]);
            if (hessian_gradient) q_dual_activity -= hessian_gradient[iCol];
            dual_activity[iCol] = double(q_dual_activity);
          }
        }
        //
      } else {
        HighsInt iRow = iVar - lp.num_col_;
        lower = lp.row_lower_[iRow];
        upper = lp.row_upper_[iRow];
        value = solution.row_value[iRow];
        if (have_dual_solution) dual = solution.row_dual[iRow];
        integrality = HighsVarType::kContinuous;
      }
      // Flip dual according to lp.sense_
      dual *= (HighsInt)lp.sense_;
      // Get the primal and dual infeasibility for this variable, and
      //
      // at_status: Indicates whether the variable is close to its
      // lower bound, upper bound or not at all. Use this as a proxy
      // for being non-basic, so the active bound contributes to
      // active_bound_norm for calculating relative primal measures.
      //
      // mid_status: Indicates whether a variable with meaningful
      // bound interval length is below the midpoint of its bound
      // interval, or above the midpoint. The midpoint is infinite for
      // one-sided variables. For free variables, fixed variables, or
      // variables with small positive bound interval lengths,
      // mid_status is returned as kHighsSolutionNo.
      getVariableKktFailures(
          primal_feasibility_tolerance, dual_feasibility_tolerance,
          mip_feasibility_tolerance, lower, upper, value, dual, integrality,
          primal_infeasibility, dual_infeasibility, semi_infeasibility,
          at_status, mid_status);
      if (pass == 0) {
        // If the primal value is close to a bound then include the bound
        // in the active bound norm
        if (at_status == kHighsSolutionLo) {
          active_bound_norm = std::max(std::fabs(lower), active_bound_norm);
        } else if (at_status == kHighsSolutionUp) {
          active_bound_norm = std::max(std::fabs(upper), active_bound_norm);
        }
      } else {
        if (primal_infeasibility > 0) {
          // Accumulate primal infeasibilities
          if (primal_infeasibility > primal_feasibility_tolerance)
            num_primal_infeasibility++;
          if (max_primal_infeasibility < primal_infeasibility)
            max_primal_infeasibility = primal_infeasibility;
          sum_primal_infeasibility += primal_infeasibility;
          // Determine the denominator for the relative primal
          // infeasibility
          double relative_bound_measure = active_bound_norm;
          if (at_status == kHighsSolutionNo) {
            // Primal value is infeasible, but not close to a bound:
            // unusual, but possible if absolute primal infeasibilities
            // are not small. Bound has not been included in
            // active_bound_norm, but should be used for local
            // relative infeasibility
            if (mid_status == kHighsSolutionNo ||
                mid_status == kHighsSolutionLo) {
              // Bound interval is short, or variable is below the
              // midpoint (which is only possible if lower is finite)
              relative_bound_measure =
                  std::max(std::fabs(lower), relative_bound_measure);
            } else {
              assert(mid_status == kHighsSolutionUp);
              // Variable is above the midpoint of the bound interval
              // (which is only possible if upper is finite)
              relative_bound_measure =
                  std::max(std::fabs(upper), relative_bound_measure);
            }
          }
          double relative_primal_infeasibility =
              primal_infeasibility / (1.0 + relative_bound_measure);

          if (relative_primal_infeasibility > primal_feasibility_tolerance)
            num_relative_primal_infeasibility++;
          if (max_relative_primal_infeasibility < relative_primal_infeasibility)
            max_relative_primal_infeasibility = relative_primal_infeasibility;
        }
        if (semi_infeasibility > 0) {
          // Accumulate semi infeasibilities
          num_semi_infeasibility++;
          if (max_semi_infeasibility < semi_infeasibility)
            max_semi_infeasibility = semi_infeasibility;
          sum_semi_infeasibility += semi_infeasibility;
        }
        if (have_dual_solution) {
          if (dual_infeasibility > 0) {
            // Accumulate dual infeasibilities
            if (dual_infeasibility > dual_feasibility_tolerance)
              num_dual_infeasibility++;
            if (max_dual_infeasibility < dual_infeasibility)
              max_dual_infeasibility = dual_infeasibility;
            sum_dual_infeasibility += dual_infeasibility;

            // Determine the denominator for the relative dual
            // infeasibility
            double relative_cost_measure = active_cost_norm;
            if (is_col && effective_cost &&
                dual * dual >= dual_feasibility_tolerance) {
              // Dual value is infeasible, but not close to zero:
              // unusual, but possible if absolute dual infeasibilities
              // are not small. Hence the cost has not been included in
              // active_cost_norm, but should be used for local relative
              // infeasibility.
              //
              // updateRelativeMeasure(cost, relative_cost_measure);
              relative_cost_measure =
                  std::max(std::fabs(effective_cost), relative_cost_measure);
            }
            double relative_dual_infeasibility =
                dual_infeasibility / (1.0 + relative_cost_measure);

            if (relative_dual_infeasibility > dual_feasibility_tolerance)
              num_relative_dual_infeasibility++;
            if (max_relative_dual_infeasibility < relative_dual_infeasibility)
              max_relative_dual_infeasibility = relative_dual_infeasibility;
          }
        }
        if (!is_col && get_residuals) {
          HighsInt iRow = iVar - lp.num_col_;
          assert(iRow >= 0);
          double primal_residual_error =
              std::fabs(primal_activity[iRow] - solution.row_value[iRow]);
          double relative_primal_residual_error =
              primal_residual_error / (1.0 + active_bound_norm);

          if (primal_residual_error > primal_residual_tolerance)
            num_primal_residual_error++;
          if (max_primal_residual_error < primal_residual_error)
            max_primal_residual_error = primal_residual_error;

          if (relative_primal_residual_error > primal_residual_tolerance)
            num_relative_primal_residual_error++;
          if (max_relative_primal_residual_error <
              relative_primal_residual_error)
            max_relative_primal_residual_error = relative_primal_residual_error;
        }
        if (is_col && get_residuals && have_dual_solution) {
          HighsInt iCol = iVar;
          assert(iCol < lp.num_col_);
          double dual_residual_error =
              std::fabs(dual_activity[iCol] + solution.col_dual[iCol]);
          double relative_dual_residual_error =
              dual_residual_error / (1.0 + active_cost_norm);

          if (dual_residual_error > dual_residual_tolerance) {
            num_dual_residual_error++;
          }
          if (max_dual_residual_error < dual_residual_error)
            max_dual_residual_error = dual_residual_error;

          if (relative_dual_residual_error > dual_residual_tolerance)
            num_relative_dual_residual_error++;
          if (max_relative_dual_residual_error < relative_dual_residual_error)
            max_relative_dual_residual_error = relative_dual_residual_error;
        }
      }
      if (pass == 1 && iVar == lp.num_col_ - 1) {
        max_col_primal_infeasibility = max_primal_infeasibility;
        max_col_dual_infeasibility = max_dual_infeasibility;

        max_relative_col_primal_infeasibility =
            max_relative_primal_infeasibility;
        max_relative_col_dual_infeasibility = max_relative_dual_infeasibility;

        max_primal_infeasibility = 0;
        max_dual_infeasibility = 0;

        max_relative_primal_infeasibility = 0;
        max_relative_dual_infeasibility = 0;
      }
    }
  }

  double max_row_primal_infeasibility = max_primal_infeasibility;
  double max_row_dual_infeasibility = max_dual_infeasibility;

  double max_relative_row_primal_infeasibility =
      max_relative_primal_infeasibility;
  double max_relative_row_dual_infeasibility = max_relative_dual_infeasibility;

  max_primal_infeasibility =
      std::max(max_col_primal_infeasibility, max_row_primal_infeasibility);
  max_dual_infeasibility =
      std::max(max_col_dual_infeasibility, max_row_dual_infeasibility);

  max_relative_primal_infeasibility =
      std::max(max_relative_col_primal_infeasibility,
               max_relative_row_primal_infeasibility);
  max_relative_dual_infeasibility = std::max(
      max_relative_col_dual_infeasibility, max_relative_row_dual_infeasibility);

  if (have_dual_solution) {
    // Determine the sum of complementarity violations
    const bool have_values = getComplementarityViolations(
        lp, solution, optimality_tolerance, num_complementarity_violation,
        max_complementarity_violation);
    assert(have_values);
  }

  // Compute the primal objective value in quad precision, at least
  // for the info record
  HighsCDouble primal_objective_value_quad =
      computeObjectiveValueQuad(lp, hessian_gradient, solution.col_value);
  info.objective_function_value = double(primal_objective_value_quad);
  if (have_dual_solution) {
    // Determine the primal-dual objective error
    //
    // IPX computes pdgap = (pobj-dobj) / (1.0 +
    // 0.5*std::fabs(pobj+dobj-2*offset));
    //
    // PDLP computes dRelObjGap = fabs(dPrimalObj - dDualObj) / (1.0 +
    // fabs(dPrimalObj) + fabs(dDualObj));
    //
    // Use the PDLP relative primal-dual objective error
    //
    // The dual objective for a QP has a -(1/2)x^TQx term, so pass a
    // pointer to the hessian_gradient data if this is necessary
    HighsCDouble dual_objective_value_quad;
    bool dual_objective_status = computeDualObjectiveValueQuad(
        hessian_gradient, lp, solution, dual_objective_value_quad);
    assert(dual_objective_status);
    const double abs_objective_difference = std::fabs(
        double(primal_objective_value_quad - dual_objective_value_quad));
    primal_dual_objective_error = abs_objective_difference;
    const double primal_objective_value_less_offset =
        double(primal_objective_value_quad - HighsCDouble(lp.offset_));
    const double dual_objective_value_less_offset =
        double(dual_objective_value_quad - HighsCDouble(lp.offset_));
    double denominator = 1.0 + std::fabs(primal_objective_value_less_offset) +
                         std::fabs(dual_objective_value_less_offset);
    primal_dual_objective_error = primal_dual_objective_error / denominator;
  }

  // Relative infeasibilities and residual errors should be smaller
  // than absolute infeasibilities and residual errors, and so should
  // the counts
  assert(max_primal_infeasibility >= max_relative_primal_infeasibility);
  assert(max_dual_infeasibility >= max_relative_dual_infeasibility);
  assert(max_primal_residual_error >= max_relative_primal_residual_error);
  assert(max_dual_residual_error >= max_relative_dual_residual_error);
  assert(num_primal_infeasibility >= num_relative_primal_infeasibility);
  assert(num_dual_infeasibility >= num_relative_dual_infeasibility);
  assert(num_primal_residual_error >= num_relative_primal_residual_error);
  assert(num_dual_residual_error >= num_relative_dual_residual_error);
  if (kKktPrintf || options.log_dev_level > 0) {
    highsLogDev(options.log_options, HighsLogType::kInfo,
                "getKktFailures:: cost norm = %8.3g; bound norm = %8.3g\n",
                active_cost_norm, active_bound_norm);
    highsLogDev(options.log_options, HighsLogType::kInfo,
                "getKktFailures:                      LP  (abs / rel)    "
                "     Col (abs / rel)         Row (abs / rel)\n");

    highsLogDev(
        options.log_options, HighsLogType::kInfo,
        "getKktFailures: primal infeasibility %8.3g / %8.3g     %8.3g / "
        "%8.3g     %8.3g / %8.3g\n",
        info.max_primal_infeasibility, info.max_relative_primal_infeasibility,
        max_col_primal_infeasibility, max_relative_col_primal_infeasibility,
        max_row_primal_infeasibility, max_relative_row_primal_infeasibility);
    if (have_dual_solution)
      highsLogDev(
          options.log_options, HighsLogType::kInfo,
          "getKktFailures:   dual infeasibility %8.3g / %8.3g     %8.3g / "
          "%8.3g     %8.3g / %8.3g\n",
          info.max_dual_infeasibility, info.max_relative_dual_infeasibility,
          max_col_dual_infeasibility, max_relative_col_dual_infeasibility,
          max_row_dual_infeasibility, max_relative_row_dual_infeasibility);
    if (get_residuals) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "getKktFailures: primal residual      %8.3g / %8.3g\n",
                  info.max_primal_residual_error,
                  info.max_relative_primal_residual_error);
      if (have_dual_solution)
        highsLogDev(options.log_options, HighsLogType::kInfo,
                    "getKktFailures:   dual residual      %8.3g / %8.3g\n",
                    info.max_dual_residual_error,
                    info.max_relative_dual_residual_error);
    }
    if (have_dual_solution)
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "getKktFailures: objective gap        %8.3g\n",
                  info.primal_dual_objective_error);
  }
  // Assign primal (and possibly dual) solution status according to
  // existence of primal and dual feasibilities
  //
  // For LP this may mean that primal/dual feasibility of the solution
  // is claimed when there are residual errors, or denied when PDLP or
  // IPX without crossover are used, since they are deemed feasible
  // according to relative tolerances. This will be cleaned up in
  // HighsKktCheck::status, when the existence of a basis determines
  // whether absolute or relative measures are used.

  if (num_primal_infeasibility + num_semi_infeasibility) {
    info.primal_solution_status = kSolutionStatusInfeasible;
  } else {
    info.primal_solution_status = kSolutionStatusFeasible;
  }
  if (have_dual_solution) {
    if (num_dual_infeasibility) {
      info.dual_solution_status = kSolutionStatusInfeasible;
    } else {
      info.dual_solution_status = kSolutionStatusFeasible;
    }
  }
}

// Gets the KKT failures for a variable.
//
// Value and dual are used compute the primal and dual infeasibility
// It's up to the calling method to ignore these if the value or dual
// are not valid.
void getVariableKktFailures(const double primal_feasibility_tolerance,
                            const double dual_feasibility_tolerance,
                            const double mip_feasibility_tolerance,
                            const double lower, const double upper,
                            const double value, const double dual,
                            const HighsVarType integrality,
                            double& primal_infeasibility,
                            double& dual_infeasibility,
                            double& semi_infeasibility, uint8_t& at_status,
                            uint8_t& mid_status, const HighsInt index) {
  // Return the primal residual (ie infeasibility with zero tolerance)
  // as the primal infeasibility, ensuring (cf #2653) that it doesn't
  // exceed the primal feasibility tolerance if the standard primal
  // infeasibility (ie infeasibility exceeding the tolerance) is zero
  auto infeasibility_residual =
      infeasibility(lower, value, upper, primal_feasibility_tolerance);
  primal_infeasibility = infeasibility_residual.second;
  semi_infeasibility = 0;
  // Determine whether this value is close to a bound
  at_status = kHighsSolutionNo;
  double bound_residual = std::fabs(lower - value);
  if (bound_residual * bound_residual <= primal_feasibility_tolerance) {
    // Close to lower bound
    at_status = kHighsSolutionLo;
  } else {
    // Not close to lower bound: maybe close to upper bound
    bound_residual = std::fabs(value - upper);
    if (bound_residual * bound_residual <= primal_feasibility_tolerance)
      at_status = kHighsSolutionUp;
  }
  // Look for dual sign errors that exceed the tolerance. For boxed
  // variables the test is discontinuous at the midpoint, but any
  // meaningful dual value on a meaningful interval will show up as a
  // large complementarity error
  mid_status = kHighsSolutionNo;
  if (lower < upper) {
    double length = upper - lower;
    // Non-fixed variable
    if (lower <= -kHighsInf && upper >= kHighsInf) {
      // Free variable
      dual_infeasibility = fabs(dual);
    } else if (length * length > primal_feasibility_tolerance) {
      // Interval length is meaningful
      //
      // Compute the mid-point of the bound interval. This will be
      // +infinity for LB variables; -infinity for UB variables;
      // finite for boxed and fixed variables
      const double middle = (lower + upper) * 0.5;
      if (value < middle) {
        // Below the mid-point, so use lower bound optimality condition:
        // feasibility is dual >= -tolerance
        mid_status = kHighsSolutionLo;
        dual_infeasibility = std::max(-dual, 0.);
      } else {
        // Below the mid-point, so use upper bound optimality condition:
        // feasibility is dual <= tolerance
        mid_status = kHighsSolutionUp;
        dual_infeasibility = std::max(dual, 0.);
      }
    } else {
      // Interval length is less than
      // sqrt(primal_feasibility_tolerance) so dual infeasibility is
      // hard to define
      dual_infeasibility = 0;
    }
  } else {
    // Fixed variable
    dual_infeasibility = 0;
  }
  // Account for semi-variables
  const bool semi_variable = integrality == HighsVarType::kSemiContinuous ||
                             integrality == HighsVarType::kSemiInteger;
  double mid = std::max(primal_feasibility_tolerance, lower * 0.5);

  if (semi_variable) {
    primal_infeasibility = 0;
    semi_infeasibility = 0;
    if (value < mid) {
      // Value is less than half way between 0 and lower, so treat its
      // feasibility relative to 0
      semi_infeasibility = std::fabs(value);
      if (semi_infeasibility < mip_feasibility_tolerance)
        semi_infeasibility = 0;
    } else {
      if (value < lower) {
        semi_infeasibility = lower - value;
      } else if (value > upper) {
        semi_infeasibility = value - upper;
      }
      assert(semi_infeasibility >= 0);
      if (semi_infeasibility < primal_feasibility_tolerance)
        semi_infeasibility = 0;
    }
  }
}

std::vector<double> getEffectiveCosts(const HighsLp& lp,
                                      const HighsOptions& options) {
  // Look for free column singletons that allow equations to be added
  // into the objective and, hence, compute the effective costs of an
  // LP: handles the case where the objective is min z, with a
  // constraint z - c^Tx so the "true" costs are c.
  //
  // Constants to distinguish row status: kFree (row may contain a
  // free column singleton); >0 (position in "ID" vectors to indicate
  // that its singleton column is to be added into costs); kUsed (row
  // contains a free column singleton already added into costs);
  const HighsInt kUsed = -2;
  const HighsInt kFree = -1;
  std::vector<double> effective_costs = lp.col_cost_;
  std::vector<HighsInt> col_count;
  std::vector<HighsInt> row_id(lp.num_row_, kFree);
  std::vector<HighsInt> row_of_id;
  std::vector<HighsInt> col_of_id;
  std::vector<double> row_mu_of_id;

  assert(lp.a_matrix_.isColwise());
  col_count.reserve(lp.num_col_);
  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++)
    col_count.push_back(lp.a_matrix_.start_[iCol + 1] -
                        lp.a_matrix_.start_[iCol]);
  for (HighsInt pass_n = 0;; pass_n++) {
    col_of_id.clear();
    row_of_id.clear();
    row_mu_of_id.clear();
    HighsInt num_id = 0;
    for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
      bool free_column_singleton =
          col_count[iCol] == 1 && lp.col_lower_[iCol] == -kHighsInf &&
          lp.col_upper_[iCol] == kHighsInf && effective_costs[iCol];
      if (!free_column_singleton) continue;
      // Potential free column singleton - so long as the row is an
      // equation and has not already been selected for substitution
      // into the objective
      //
      // Find the row in the column (which may originally have had
      // more than one entry)
      HighsInt iEl = -1;
      HighsInt iRow = -1;
      for (iEl = lp.a_matrix_.start_[iCol]; iEl < lp.a_matrix_.start_[iCol + 1];
           iEl++) {
        HighsInt this_row = lp.a_matrix_.index_[iEl];
        if (row_id[this_row] == kFree) {
          iRow = this_row;
          break;
        }
      }
      if (iRow < 0) continue;
      assert(iRow == lp.a_matrix_.index_[iEl]);
      // Row must be an equation
      if (lp.row_lower_[iRow] != lp.row_upper_[iRow]) continue;
      // Found a free column singleton, so can zero its column cost,
      // as its effective cost is zero after substitution, so the
      // elimination need not be done
      col_count[iCol] = 0;
      // Retain the index of the free column singleton, its
      // corresponding row, the multiplier for the elimination, and
      // row_id[iRow]: this is both a marker to indicate that the row
      // cannot be chosen for a subsequent free column singleton, and
      // the position in col_of_id/row_of_id/row_mu_of_id so that
      // these values can be extracted when passing through the matrix
      col_of_id.push_back(iCol);
      row_of_id.push_back(iRow);
      row_mu_of_id.push_back(effective_costs[iCol] / lp.a_matrix_.value_[iEl]);
      row_id[iRow] = num_id;
      num_id++;
    }
    if (num_id == 0) break;
    // Now pass through the matrix, adding multiples of selected rows
    // into the objective
    for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
      if (col_count[iCol] == 0) continue;
      for (HighsInt iEl = lp.a_matrix_.start_[iCol];
           iEl < lp.a_matrix_.start_[iCol + 1]; iEl++) {
        HighsInt id = row_id[lp.a_matrix_.index_[iEl]];
        if (id < 0) continue;
        // Entry in a row to be added into effective_costs: get the
        // multiplier, reduce the column's count and update its
        // effective cost
        double row_mu = row_mu_of_id[id];
        col_count[iCol]--;
        effective_costs[iCol] -= row_mu * lp.a_matrix_.value_[iEl];
      }
    }
    // Update row_id so that these rows cannot be chosen again, and
    // zero the effective cost for the free column singletons
    for (HighsInt id = 0; id < num_id; id++) {
      HighsInt iCol = col_of_id[id];
      HighsInt iRow = row_of_id[id];
      row_id[iRow] = kUsed;
      effective_costs[iCol] = 0;
    }
  }
  return effective_costs;
}

void getPrimalDualGlpsolErrors(const HighsOptions& options, const HighsLp& lp,
                               const HighsCDouble* hessian_gradient,
                               const HighsSolution& solution,
                               HighsPrimalDualErrors& primal_dual_errors) {
  double primal_feasibility_tolerance = options.primal_feasibility_tolerance;
  double dual_feasibility_tolerance = options.dual_feasibility_tolerance;
  double mip_feasibility_tolerance = options.mip_feasibility_tolerance;
  double primal_residual_tolerance = options.primal_residual_tolerance;
  double dual_residual_tolerance = options.dual_residual_tolerance;
  double optimality_tolerance = options.optimality_tolerance;

  // clang-format off
  HighsInt& num_primal_residual_error = primal_dual_errors.glpsol_num_primal_residual_errors;
  
  HighsInt& num_dual_residual_error = primal_dual_errors.glpsol_num_dual_residual_errors;
  
  double&   max_primal_residual_error = primal_dual_errors.glpsol_max_primal_residual.absolute_value;
  HighsInt& max_primal_residual_index = primal_dual_errors.glpsol_max_primal_residual.absolute_index;

  double&   max_relative_primal_residual_error = primal_dual_errors.glpsol_max_primal_residual.relative_value;
  HighsInt& max_relative_primal_residual_index = primal_dual_errors.glpsol_max_primal_residual.relative_index;

  double&   max_primal_infeasibility =       primal_dual_errors.glpsol_max_primal_infeasibility.absolute_value;
  HighsInt& max_primal_infeasibility_index = primal_dual_errors.glpsol_max_primal_infeasibility.absolute_index;

  double&   max_relative_primal_infeasibility =       primal_dual_errors.glpsol_max_primal_infeasibility.relative_value;
  HighsInt& max_relative_primal_infeasibility_index = primal_dual_errors.glpsol_max_primal_infeasibility.relative_index;

  double&   max_dual_residual_error = primal_dual_errors.glpsol_max_dual_residual.absolute_value;
  HighsInt& max_dual_residual_index = primal_dual_errors.glpsol_max_dual_residual.absolute_index;

  double&   max_relative_dual_residual_error = primal_dual_errors.glpsol_max_dual_residual.relative_value;
  HighsInt& max_relative_dual_residual_index = primal_dual_errors.glpsol_max_dual_residual.relative_index;

  double&   max_dual_infeasibility =       primal_dual_errors.glpsol_max_dual_infeasibility.absolute_value;
  HighsInt& max_dual_infeasibility_index = primal_dual_errors.glpsol_max_dual_infeasibility.absolute_index;
  // clang-format on

  // Relative dual infeasibilities are same as absolute

  primal_dual_errors.glpsol_max_primal_infeasibility.invalidate();
  primal_dual_errors.glpsol_max_dual_infeasibility.invalidate();

  const bool have_primal_solution = solution.value_valid;
  const bool have_dual_solution = solution.dual_valid;
  const bool have_integrality = lp.integrality_.size() != 0;

  // Check that there is no dual solution if there's no primal solution
  assert(have_primal_solution || !have_dual_solution);

  if (have_primal_solution) {
    // There's a primal solution, so check its size and initialise the
    // infeasibility counts
    assert((int)solution.col_value.size() >= lp.num_col_);
    assert((int)solution.row_value.size() >= lp.num_row_);
    max_primal_infeasibility = 0;
    primal_dual_errors.glpsol_max_primal_infeasibility.reset();
    if (have_dual_solution) {
      // There's a dual solution, so check its size and initialise the
      // infeasibility counts
      assert((int)solution.col_dual.size() >= lp.num_col_);
      assert((int)solution.row_dual.size() >= lp.num_row_);
      max_dual_infeasibility = 0;
      primal_dual_errors.glpsol_max_dual_infeasibility.reset();
    }
  }

  if (have_primal_solution) {
    num_primal_residual_error = 0;
    max_primal_residual_error = 0;
    max_relative_primal_residual_error = 0;
    primal_dual_errors.glpsol_max_primal_residual.reset();

  } else {
    num_primal_residual_error = kHighsIllegalResidualCount;
    max_primal_residual_error = kHighsIllegalResidualMeasure;
    max_relative_primal_residual_error = kHighsIllegalResidualMeasure;
    primal_dual_errors.glpsol_max_primal_residual.invalidate();
  }
  if (have_dual_solution) {
    num_dual_residual_error = 0;
    max_dual_residual_error = 0;
    max_relative_dual_residual_error = 0;
    primal_dual_errors.glpsol_max_dual_residual.reset();
  } else {
    num_dual_residual_error = kHighsIllegalResidualCount;
    max_dual_residual_error = kHighsIllegalResidualMeasure;
    max_relative_dual_residual_error = kHighsIllegalResidualMeasure;
    primal_dual_errors.glpsol_max_dual_residual.invalidate();
  }
  // Without a primal solution, nothing can be done!
  if (!have_primal_solution) return;

  // Residuals are formed for Glpsol via their positive and negative
  // terms so that meaningful relative values can be computed
  std::vector<double> primal_positive_sum;
  std::vector<double> primal_negative_sum;
  std::vector<double> dual_positive_sum;
  std::vector<double> dual_negative_sum;
  primal_positive_sum.assign(lp.num_row_, 0);
  primal_negative_sum.assign(lp.num_row_, 0);
  if (have_dual_solution) {
    dual_positive_sum.resize(lp.num_col_);
    dual_negative_sum.resize(lp.num_col_);
  }

  double primal_infeasibility;
  double relative_primal_infeasibility;
  double dual_infeasibility;
  double semi_infeasibility;
  double lower;
  double upper;
  double value;
  double dual = 0;
  uint8_t at_status;
  uint8_t mid_status;
  HighsVarType integrality = HighsVarType::kContinuous;
  for (HighsInt iVar = 0; iVar < lp.num_col_ + lp.num_row_; iVar++) {
    if (iVar < lp.num_col_) {
      HighsInt iCol = iVar;
      lower = lp.col_lower_[iCol];
      upper = lp.col_upper_[iCol];
      value = solution.col_value[iCol];
      if (have_dual_solution) dual = solution.col_dual[iCol];
      if (have_integrality) integrality = lp.integrality_[iCol];
    } else {
      HighsInt iRow = iVar - lp.num_col_;
      lower = lp.row_lower_[iRow];
      upper = lp.row_upper_[iRow];
      value = solution.row_value[iRow];
      if (have_dual_solution) dual = solution.row_dual[iRow];
      integrality = HighsVarType::kContinuous;
    }
    // Flip dual according to lp.sense_
    dual *= (HighsInt)lp.sense_;

    getVariableKktFailures(
        primal_feasibility_tolerance, dual_feasibility_tolerance,
        mip_feasibility_tolerance, lower, upper, value, dual, integrality,
        primal_infeasibility, dual_infeasibility, semi_infeasibility, at_status,
        mid_status);
    primal_infeasibility = std::max(primal_infeasibility, semi_infeasibility);
    relative_primal_infeasibility = 0;
    if (mid_status == kHighsSolutionLo) {
      relative_primal_infeasibility =
          primal_infeasibility / (1 + std::fabs(lower));
    } else if (mid_status == kHighsSolutionUp) {
      relative_primal_infeasibility =
          primal_infeasibility / (1 + std::fabs(upper));
    } else if (lower > -kHighsInf) {
      // Variable has small bound length
      relative_primal_infeasibility =
          primal_infeasibility / (1 + std::fabs(lower));
    }

    if (max_primal_infeasibility < primal_infeasibility) {
      max_primal_infeasibility = primal_infeasibility;
      max_primal_infeasibility_index = iVar;
    }
    if (max_relative_primal_infeasibility < relative_primal_infeasibility) {
      max_relative_primal_infeasibility = relative_primal_infeasibility;
      max_relative_primal_infeasibility_index = iVar;
    }

    if (have_dual_solution) {
      // Accumulate dual infeasibilities
      if (max_dual_infeasibility < dual_infeasibility) {
        max_dual_infeasibility = dual_infeasibility;
        max_dual_infeasibility_index = iVar;
      }
    }
    if (iVar < lp.num_col_) {
      HighsInt iCol = iVar;
      if (have_dual_solution) {
        double cost = lp.col_cost_[iCol];
        if (hessian_gradient) cost += double(hessian_gradient[iCol]);
        if (cost > 0) {
          dual_positive_sum[iCol] = cost;
        } else {
          dual_negative_sum[iCol] = -cost;
        }
      }
      for (HighsInt el = lp.a_matrix_.start_[iCol];
           el < lp.a_matrix_.start_[iCol + 1]; el++) {
        HighsInt iRow = lp.a_matrix_.index_[el];
        double Avalue = lp.a_matrix_.value_[el];
        double term = value * Avalue;
        if (term > 0) {
          primal_positive_sum[iRow] += term;
        } else {
          primal_negative_sum[iRow] -= term;
        }
        // @FlipRowDual += became -=
        if (have_dual_solution) {
          double term = -solution.row_dual[iRow] * Avalue;
          if (term > 0) {
            dual_positive_sum[iCol] += term;
          } else {
            dual_negative_sum[iCol] -= term;
          }
        }
      }
    }
  }

  // Relative dual infeasibilities are same as absolute
  primal_dual_errors.glpsol_max_dual_infeasibility.relative_value =
      primal_dual_errors.glpsol_max_dual_infeasibility.absolute_value;

  primal_dual_errors.glpsol_max_dual_infeasibility.relative_index =
      primal_dual_errors.glpsol_max_dual_infeasibility.absolute_index;
}

void getPrimalDualBasisErrors(const HighsOptions& options, const HighsLp& lp,
                              const HighsSolution& solution,
                              const HighsBasis& basis,
                              HighsPrimalDualErrors& primal_dual_errors) {
  double primal_feasibility_tolerance = options.primal_feasibility_tolerance;
  double dual_feasibility_tolerance = options.dual_feasibility_tolerance;
  const bool& have_primal_solution = solution.value_valid;
  const bool& have_dual_solution = solution.dual_valid;
  const bool& have_basis = basis.valid;

  // Check that there is no dual solution if there's no primal solution
  assert(have_primal_solution || !have_dual_solution);

  // Check that there is no basis if there's no dual solution
  assert(have_dual_solution || !have_basis);

  HighsInt& num_nonzero_basic_dual = primal_dual_errors.num_nonzero_basic_duals;
  double& max_nonzero_basic_dual = primal_dual_errors.max_nonzero_basic_dual;
  double& sum_nonzero_basic_dual = primal_dual_errors.sum_nonzero_basic_duals;

  HighsInt& num_off_bound_nonbasic = primal_dual_errors.num_off_bound_nonbasic;
  double& max_off_bound_nonbasic = primal_dual_errors.max_off_bound_nonbasic;
  double& sum_off_bound_nonbasic = primal_dual_errors.sum_off_bound_nonbasic;

  if (have_basis) {
    num_nonzero_basic_dual = 0;
    max_nonzero_basic_dual = 0;
    sum_nonzero_basic_dual = 0;

    num_off_bound_nonbasic = 0;
    max_off_bound_nonbasic = 0;
    sum_off_bound_nonbasic = 0;
  } else {
    num_nonzero_basic_dual = kHighsIllegalInfeasibilityCount;
    max_nonzero_basic_dual = kHighsIllegalInfeasibilityMeasure;
    sum_nonzero_basic_dual = kHighsIllegalInfeasibilityMeasure;

    num_off_bound_nonbasic = kHighsIllegalInfeasibilityCount;
    max_off_bound_nonbasic = kHighsIllegalInfeasibilityMeasure;
    sum_off_bound_nonbasic = kHighsIllegalInfeasibilityMeasure;
  }
  // Without a primal solution or a basis, nothing can be done!
  if (!have_primal_solution || !have_basis) return;
  // Makes no sense to get primal dual basis failures without a primal
  // solution, dual solution and basis
  assert(have_primal_solution && have_dual_solution && have_basis);
  double primal_infeasibility;
  double relative_primal_infeasibility;
  double dual_infeasibility;
  double value_residual;
  double lower;
  double upper;
  double value;
  double dual = 0;
  HighsBasisStatus status;
  bool status_value_ok;
  for (HighsInt iVar = 0; iVar < lp.num_col_ + lp.num_row_; iVar++) {
    if (iVar < lp.num_col_) {
      HighsInt iCol = iVar;
      lower = lp.col_lower_[iCol];
      upper = lp.col_upper_[iCol];
      value = solution.col_value[iCol];
      dual = solution.col_dual[iCol];
      status = basis.col_status[iCol];
    } else {
      HighsInt iRow = iVar - lp.num_col_;
      lower = lp.row_lower_[iRow];
      upper = lp.row_upper_[iRow];
      value = solution.row_value[iRow];
      dual = solution.row_dual[iRow];
      status = basis.row_status[iRow];
    }
    value_residual =
        std::min(std::fabs(lower - value), std::fabs(value - upper));
    // Flip dual according to lp.sense_
    dual *= (HighsInt)lp.sense_;
    status_value_ok = true;
    // Check that kLower and kUpper are consistent with value and
    // bounds - for debugging QP basis errors
    //
    // With very large values, accuracy is lost in adding/subtracting
    // the feasibility tolerance from the bounds, so skip if this may
    // occur
    if (status == HighsBasisStatus::kLower) {
      if (std::fabs(lower) / primal_feasibility_tolerance < 1e-16)
        status_value_ok = value >= lower - primal_feasibility_tolerance &&
                          value <= lower + primal_feasibility_tolerance;
    } else if (status == HighsBasisStatus::kUpper) {
      if (std::fabs(upper) / primal_feasibility_tolerance < 1e-16)
        status_value_ok = value >= upper - primal_feasibility_tolerance &&
                          value <= upper + primal_feasibility_tolerance;
    }

    if (!status_value_ok)
      highsLogUser(
          options.log_options, HighsLogType::kError,
          "getPrimalDualBasisErrors: %s %d status-value error: [%23.18g; "
          "%23.18g; %23.18g] has "
          "residual %g\n",
          iVar < lp.num_col_ ? "Column" : "Row   ",
          iVar < lp.num_col_ ? int(iVar) : int(iVar - lp.num_col_), lower,
          value, upper, value_residual);
    assert(status_value_ok);

    if (status == HighsBasisStatus::kBasic) {
      double abs_basic_dual = std::fabs(dual);
      if (abs_basic_dual > 0) {
        num_nonzero_basic_dual++;
        max_nonzero_basic_dual =
            std::max(abs_basic_dual, max_nonzero_basic_dual);
        sum_nonzero_basic_dual += abs_basic_dual;
      }
    } else {
      double off_bound_nonbasic = value_residual;
      if (off_bound_nonbasic > 0) num_off_bound_nonbasic++;
      max_off_bound_nonbasic =
          std::max(off_bound_nonbasic, max_off_bound_nonbasic);
      sum_off_bound_nonbasic += off_bound_nonbasic;
    }
  }
}

bool getComplementarityViolations(const HighsLp& lp,
                                  const HighsSolution& solution,
                                  const double optimality_tolerance,
                                  HighsInt& num_complementarity_violation,
                                  double& max_complementarity_violation) {
  num_complementarity_violation = kHighsIllegalComplementarityCount;
  max_complementarity_violation = kHighsIllegalComplementarityViolation;
  if (!solution.dual_valid) return false;

  num_complementarity_violation = 0;
  max_complementarity_violation = 0;
  double primal_residual = 0;
  for (HighsInt iVar = 0; iVar < lp.num_col_ + lp.num_row_; iVar++) {
    const bool is_col = iVar < lp.num_col_;
    const HighsInt iRow = iVar - lp.num_col_;
    const double primal =
        is_col ? solution.col_value[iVar] : solution.row_value[iRow];
    const double dual =
        is_col ? solution.col_dual[iVar] : solution.row_dual[iRow];
    const double lower = is_col ? lp.col_lower_[iVar] : lp.row_lower_[iRow];
    const double upper = is_col ? lp.col_upper_[iVar] : lp.row_upper_[iRow];
    if (lower <= -kHighsInf && upper >= kHighsInf) {
      // Free
      primal_residual = 1;
    } else {
      const double mid = (lower + upper) * 0.5;
      primal_residual =
          primal < mid ? std::fabs(lower - primal) : std::fabs(upper - primal);
    }
    const double dual_residual = std::fabs(dual);
    const double complementarity_violation = primal_residual * dual_residual;
    if (complementarity_violation > optimality_tolerance)
      num_complementarity_violation++;
    max_complementarity_violation =
        std::max(complementarity_violation, max_complementarity_violation);
  }
  return true;
}

bool computeDualObjectiveValueQuad(const HighsModel& model,
                                   const HighsSolution& solution,
                                   HighsCDouble& dual_objective_value) {
  const HighsLp& lp = model.lp_;
  assert(solution.col_value.size() == static_cast<size_t>(lp.num_col_));
  std::vector<HighsCDouble> hessian_gradient;
  HighsCDouble* hessian_gradient_p = nullptr;
  if (model.isQp()) {
    // Model is QP, so compute hessian_gradient Qx so generic
    // computeDualObjectiveValueQuad can be used
    model.hessianProductQuad(solution.col_value, hessian_gradient);
    hessian_gradient_p = hessian_gradient.data();
  }
  return computeDualObjectiveValueQuad(hessian_gradient_p, lp, solution,
                                       dual_objective_value);
}

bool computeDualObjectiveValueQuad(const HighsCDouble* hessian_gradient,
                                   const HighsLp& lp,
                                   const HighsSolution& solution,
                                   HighsCDouble& dual_objective_value) {
  dual_objective_value = HighsCDouble(0);
  if (!solution.value_valid) return false;
  if (!solution.dual_valid) return false;
  // #2184 Make sure that the solution corresponds to this LP
  assert(solution.col_value.size() == static_cast<size_t>(lp.num_col_));
  assert(solution.col_dual.size() == static_cast<size_t>(lp.num_col_));
  assert(solution.row_value.size() == static_cast<size_t>(lp.num_row_));
  assert(solution.row_dual.size() == static_cast<size_t>(lp.num_row_));

  dual_objective_value = HighsCDouble(lp.offset_);
  if (hessian_gradient) {
    // The dual objective for a QP has a -(1/2)x^TQx term, so a
    // pointer to the hessian_gradient data is passed if this is
    // necessary
    HighsCDouble quad_value = 0;
    for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++)
      quad_value += hessian_gradient[iCol] * solution.col_value[iCol];
    dual_objective_value -= 0.5 * quad_value;
  }
  double bound = 0;
  for (HighsInt iVar = 0; iVar < lp.num_col_ + lp.num_row_; iVar++) {
    const bool is_col = iVar < lp.num_col_;
    const HighsInt iRow = iVar - lp.num_col_;
    const double primal =
        is_col ? solution.col_value[iVar] : solution.row_value[iRow];
    const double dual =
        is_col ? solution.col_dual[iVar] : solution.row_dual[iRow];
    const double lower = is_col ? lp.col_lower_[iVar] : lp.row_lower_[iRow];
    const double upper = is_col ? lp.col_upper_[iVar] : lp.row_upper_[iRow];
    if (lower <= -kHighsInf && upper >= kHighsInf) {
      // Free
      bound = 1;
    } else {
      const double mid = (lower + upper) * 0.5;
      bound = primal < mid ? lower : upper;
    }
    dual_objective_value += HighsCDouble(bound) * HighsCDouble(dual);
  }
  return true;
}

bool reportKktFailures(const HighsLp& lp, const HighsOptions& options,
                       const HighsInfo& info, const std::string& message) {
  const HighsLogOptions& log_options = options.log_options;

  // Set the solver-dependent tolerances
  const bool solved_as_mip = lp.isMip() && !options.solve_relaxation;
  HighsKktTolerances tolerances = options.getKktTolerances(solved_as_mip);
  const double mip_feasibility_tolerance = tolerances.mip_feasibility;
  const double primal_feasibility_tolerance = tolerances.primal_feasibility;
  const double dual_feasibility_tolerance = tolerances.dual_feasibility;
  const double primal_residual_tolerance = tolerances.primal_residual;
  const double dual_residual_tolerance = tolerances.dual_residual;
  const double optimality_tolerance = tolerances.optimality;

  const bool force_report = options.log_dev_level >= kHighsLogDevLevelInfo;
  const bool complementarity_error =
      !solved_as_mip && info.primal_dual_objective_error > optimality_tolerance;
  const bool integrality_error =
      solved_as_mip &&
      info.max_integrality_violation >= mip_feasibility_tolerance;
  const bool has_kkt_failures =
      integrality_error || info.num_primal_infeasibilities > 0 ||
      info.num_dual_infeasibilities > 0 ||
      info.num_primal_residual_errors > 0 ||
      info.num_dual_residual_errors > 0 || complementarity_error;
  if (!has_kkt_failures && !force_report) return has_kkt_failures;

  HighsLogType log_type =
      has_kkt_failures ? HighsLogType::kWarning : HighsLogType::kInfo;

  highsLogUser(log_options, log_type, "Solution optimality conditions%s%s\n",
               message == "" ? "" : ": ", message == "" ? "" : message.c_str());
  highsLogUser(log_options, HighsLogType::kInfo,
               "Using active cost norm = %8.3g; active bound norm = %8.3g\n",
               info.active_cost_norm, info.active_bound_norm);
  if (solved_as_mip && info.max_integrality_violation >= 0)
    highsLogUser(log_options, HighsLogType::kInfo,
                 "    max      %8.3g                                  "
                 "integrality violations"
                 "     (tolerance = %4.0e)\n",
                 info.max_integrality_violation, mip_feasibility_tolerance);
  if (info.num_primal_infeasibilities >= 0)
    highsLogUser(
        log_options, HighsLogType::kInfo,
        "num/max %6d / %8.3g (relative %6d / %8.3g) primal "
        "infeasibilities     (tolerance = %4.0e)\n",
        int(info.num_primal_infeasibilities), info.max_primal_infeasibility,
        int(info.num_relative_primal_infeasibilities),
        info.max_relative_primal_infeasibility, primal_feasibility_tolerance);
  if (info.num_dual_infeasibilities >= 0)
    highsLogUser(
        log_options, HighsLogType::kInfo,
        "num/max %6d / %8.3g (relative %6d / %8.3g)   dual "
        "infeasibilities     (tolerance = %4.0e)\n",
        int(info.num_dual_infeasibilities), info.max_dual_infeasibility,
        int(info.num_relative_dual_infeasibilities),
        info.max_relative_dual_infeasibility, dual_feasibility_tolerance);
  if (info.num_primal_residual_errors >= 0)
    highsLogUser(
        log_options, HighsLogType::kInfo,
        "num/max %6d / %8.3g (relative %6d / %8.3g) primal residual "
        "errors     (tolerance = %4.0e)\n",
        int(info.num_primal_residual_errors), info.max_primal_residual_error,
        int(info.num_relative_primal_residual_errors),
        info.max_relative_primal_residual_error, primal_residual_tolerance);
  if (info.num_dual_residual_errors >= 0)
    highsLogUser(
        log_options, HighsLogType::kInfo,
        "num/max %6d / %8.3g (relative %6d / %8.3g)   dual residual "
        "errors     (tolerance = %4.0e)\n",
        int(info.num_dual_residual_errors), info.max_dual_residual_error,
        int(info.num_relative_dual_residual_errors),
        info.max_relative_dual_residual_error, dual_residual_tolerance);
  if (info.primal_dual_objective_error !=
      kHighsIllegalComplementarityViolation) {
    highsLogUser(
        log_options, HighsLogType::kInfo,
        "                          "
        "               %1d / %8.3g  P-D objective error        "
        "(tolerance = %4.0e)\n",
        info.primal_dual_objective_error > optimality_tolerance ? 1 : 0,
        info.primal_dual_objective_error, optimality_tolerance);
  }
  if (kKktPrintf) {
    printf("grepKktFailures,%s,%s,%s,%g,%d,%d,%d,%d,%d,%d,%d,%d,%g\n",
           options.solver.c_str(), lp.model_name_.c_str(),
           lp.origin_name_.c_str(), info.max_integrality_violation,
           int(info.num_primal_infeasibilities),
           int(info.num_dual_infeasibilities),
           int(info.num_primal_residual_errors),
           int(info.num_dual_residual_errors),
           int(info.num_relative_primal_infeasibilities),
           int(info.num_relative_dual_infeasibilities),
           int(info.num_relative_primal_residual_errors),
           int(info.num_relative_dual_residual_errors),
           info.primal_dual_objective_error);
  }
  return has_kkt_failures;
}
