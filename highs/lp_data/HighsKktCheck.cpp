/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HighsKkt.cpp
 * @brief
 */
#include "lp_data/HighsKktCheck.h"

#include "lp_data/HighsSolution.h"
#include "lp_data/HighsSolve.h"

// Public methods

// KKT check for LP primal-dual solution (where the dual solution may
// be invalid)
bool HighsKktCheck::ok(HighsModelStatus& model_status, const HighsLp& lp,
                       const HighsSolution& solution,
                       const std::string& message,
                       const double max_allowed_tolerance_relative_violation,
                       const bool allow_logging) {
  HighsBasis basis;
  return this->ok(model_status, lp, solution, basis, message,
                  max_allowed_tolerance_relative_violation, allow_logging);
}

// KKT check for QP primal-dual solution (where the dual solution may
// be invalid)
bool HighsKktCheck::ok(HighsModelStatus& model_status, const HighsLp& lp,
                       const HighsHessian& hessian,
                       const HighsSolution& solution,
                       const std::string& message,
                       const double max_allowed_tolerance_relative_violation,
                       const bool allow_logging) {
  assert(hessian.dim());
  std::vector<HighsCDouble> hessian_gradient;
  hessian.productQuad(solution.col_value, hessian_gradient);
  HighsBasis basis;
  return this->ok(model_status, lp, hessian_gradient.data(), solution, basis,
                  message, max_allowed_tolerance_relative_violation,
                  allow_logging);
}
// KKT check with LP primal-dual-basic solution (where the dual
// solution and basis may be invalid)
bool HighsKktCheck::ok(HighsModelStatus& model_status, const HighsLp& lp,
                       const HighsSolution& solution, const HighsBasis& basis,
                       const std::string& message,
                       const double max_allowed_tolerance_relative_violation,
                       const bool allow_logging) {
  return this->ok(model_status, lp, nullptr, solution, basis, message,
                  max_allowed_tolerance_relative_violation, allow_logging);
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
bool HighsKktCheck::ok(HighsModelStatus& model_status, const HighsLp& lp,
                       const HighsCDouble* hessian_gradient,
                       const HighsSolution& solution, const HighsBasis& basis,
                       const std::string& message,
                       const double max_allowed_tolerance_relative_violation,
                       const bool allow_logging) {
  assert(max_allowed_tolerance_relative_violation > 0);
  const HighsOptions& options = this->options_;
  const bool ok = this->kktCheck(
      model_status, this->info_, lp, hessian_gradient, solution, basis, options,
      message, max_allowed_tolerance_relative_violation, allow_logging);

  if (!ok || !this->original_lp_) return ok;

  // KKT check passes for the presolved problem, so see whether it
  // passes for the original problem

  // Perform primal-dual-basis postsolve
  this->presolve_->data_.recovered_solution_ = solution;
  this->presolve_->data_.recovered_basis_ = basis;

  HighsPostsolveStatus postsolve_status =
      runPostsolve(*presolve_, *original_lp_, options);

  if (postsolve_status != HighsPostsolveStatus::kSolutionRecovered) {
    // Postsolve can only fail if there is no primal solution, or if
    // there is an error in forming the basis
    assert(!solution.value_valid || basis.valid);
    highsLogUser(options.log_options, HighsLogType::kError,
                 "HighsKktCheck::ok Postsolve return status: %s\n",
                 utilPostsolveStatusToString(postsolve_status).c_str());
    assert(111 == 456);
    return ok;
  }
  HighsModelStatus original_model_status = model_status;
  const HighsSolution& original_solution =
      this->presolve_->data_.recovered_solution_;
  std::vector<HighsCDouble> original_hessian_gradient;
  HighsCDouble* original_hessian_gradient_p = nullptr;
  // No postsolve for QPs yet!
  assert(!this->original_hessian_);
  if (this->original_hessian_) {
    this->original_hessian_->productQuad(original_solution.col_value,
                                         original_hessian_gradient);
    original_hessian_gradient_p = original_hessian_gradient.data();
  }
  this->original_model_info_ = this->info_;
  const bool original_ok = this->kktCheck(
      original_model_status, this->original_model_info_, *original_lp_,
      original_hessian_gradient_p, original_solution, basis, options, message,
      max_allowed_tolerance_relative_violation, allow_logging);
  if (!original_ok  //&& allow_logging // Ultimately make this silencable
  ) {
    std::string message;
    if (this->primalDualPostsolveWarning(message))
      highsLogUser(this->options_.log_options, HighsLogType::kWarning, "%s\n",
                   message.c_str());
  }
  return original_ok;
}

bool HighsKktCheck::kktCheck(
    HighsModelStatus& model_status, HighsInfo& info, const HighsLp& lp,
    const HighsCDouble* hessian_gradient, const HighsSolution& solution,
    const HighsBasis& basis, const HighsOptions& options,
    const std::string& message,
    const double max_allowed_tolerance_relative_violation,
    const bool allow_logging) {
  if (!solution.value_valid) return false;
  const bool has_dual_values = solution.dual_valid;
  const HighsLogOptions& log_options = options.log_options;
  double primal_feasibility_tolerance = options.primal_feasibility_tolerance;
  double dual_feasibility_tolerance = options.dual_feasibility_tolerance;
  double primal_residual_tolerance = options.primal_residual_tolerance;
  double dual_residual_tolerance = options.dual_residual_tolerance;
  double optimality_tolerance = options.optimality_tolerance;
  if (options.kkt_tolerance != kDefaultKktTolerance) {
    primal_feasibility_tolerance = options.kkt_tolerance;
    dual_feasibility_tolerance = options.kkt_tolerance;
    primal_residual_tolerance = options.kkt_tolerance;
    dual_residual_tolerance = options.kkt_tolerance;
    optimality_tolerance = options.kkt_tolerance;
  }
  const bool get_residuals = !basis.valid;
  if (hessian_gradient) {
    HighsCDouble hessian_objective = 0;
    for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++)
      hessian_objective += HighsCDouble(hessian_gradient[iCol]) *
                           HighsCDouble(solution.col_value[iCol]);
    hessian_objective *= 0.5;
    info.objective_function_value =
        double(hessian_objective + lp.objectiveValueQuad(solution.col_value));
    getKktFailures(options, lp, hessian_gradient, solution, info,
                   get_residuals);
  } else {
    info.objective_function_value =
        double(lp.objectiveValueQuad(solution.col_value));
    getLpKktFailures(options, lp, solution, basis, info, nullptr,
                     get_residuals);
  }
  if (model_status == HighsModelStatus::kOptimal && allow_logging)
    reportKktFailures(lp, options, info, message);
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
    double local_dual_objective = 0;
    if (info.primal_dual_objective_error > optimality_tolerance) {
      // Ignore primal-dual objective errors if both objectives are small
      const bool ok_dual_objective = computeDualObjectiveValueQuad(
          nullptr, lp, solution, local_dual_objective);
      assert(ok_dual_objective);
      if (info.objective_function_value * info.objective_function_value >
              optimality_tolerance &&
          local_dual_objective * local_dual_objective > optimality_tolerance)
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
          local_dual_objective);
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
    if (info.num_primal_infeasibilities > 0) {
      double tolerance_relative_violation =
          info.max_primal_infeasibility / primal_feasibility_tolerance;
      assert(tolerance_relative_violation >= 1);
      max_primal_tolerance_relative_violation =
          std::max(tolerance_relative_violation,
                   max_primal_tolerance_relative_violation);
      if (info.num_relative_primal_infeasibilities > 0) {
        foundOptimalityError();
        if (was_optimal && allow_logging)
          highsLogUser(log_options, HighsLogType::kWarning,
                       "   num/max %6d / %8.3g relative primal infeasibilities "
                       "(tolerance = %4.0e)\n",
                       int(info.num_relative_primal_infeasibilities),
                       info.max_relative_primal_infeasibility,
                       primal_feasibility_tolerance);
      }
    }
    if (info.num_dual_infeasibilities > 0) {
      double tolerance_relative_violation =
          info.max_dual_infeasibility / dual_feasibility_tolerance;
      assert(tolerance_relative_violation >= 1);
      max_dual_tolerance_relative_violation = std::max(
          tolerance_relative_violation, max_dual_tolerance_relative_violation);
      if (info.num_relative_dual_infeasibilities > 0) {
        foundOptimalityError();
        if (was_optimal && allow_logging)
          highsLogUser(log_options, HighsLogType::kWarning,
                       "   num/max %6d / %8.3g relative   dual infeasibilities "
                       "(tolerance = %4.0e)\n",
                       int(info.num_relative_dual_infeasibilities),
                       info.max_relative_dual_infeasibility,
                       dual_feasibility_tolerance);
      }
    }
    if (info.num_relative_primal_residual_errors > 0) {
      double tolerance_relative_violation =
          info.max_relative_primal_residual_error / primal_residual_tolerance;
      assert(tolerance_relative_violation >= 1);
      max_primal_tolerance_relative_violation =
          std::max(tolerance_relative_violation,
                   max_primal_tolerance_relative_violation);
      if (info.num_relative_primal_residual_errors > 0) {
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
    if (info.num_relative_dual_residual_errors > 0) {
      double tolerance_relative_violation =
          info.max_relative_dual_residual_error / dual_residual_tolerance;
      assert(tolerance_relative_violation >= 1);
      max_dual_tolerance_relative_violation = std::max(
          tolerance_relative_violation, max_dual_tolerance_relative_violation);
      if (info.num_relative_dual_residual_errors > 0) {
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
    if (info.primal_dual_objective_error > optimality_tolerance) {
      primal_dual_objective_tolerance_relative_violation =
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
    if (num_residual_errors == 0) assert(max_tolerance_relative_violation == 0);
  }
  // Any values contributing to max_tolerance_relative_violation
  // should only have been computed with violations exceeding the
  // tolerance, so a nonzero value of max_tolerance_relative_violation
  // should be at least 1 (strictly greater than 1 with exact
  // arithmetic, but let's not try too hard...)
  assert(max_tolerance_relative_violation == 0 ||
         max_tolerance_relative_violation >= 1);
  // Now see whether optimality is compromised or permitted given the tolerance
  // failures
  if (model_status == HighsModelStatus::kOptimal) {
    if (max_tolerance_relative_violation >
        max_allowed_tolerance_relative_violation) {
      model_status = HighsModelStatus::kUnknown;
      if (allow_logging) {
        highsLogUser(
            log_options, HighsLogType::kWarning,
            "Model status changed from \"Optimal\" to \"Unknown\""
            " since relative violation of absolute tolerances is %8.3g\n",
            max_tolerance_relative_violation);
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
        if (allow_logging)
          highsLogUser(
              log_options, HighsLogType::kInfo,
              "Model status is \"Optimal\" since relative violation of "
              "absolute tolerances is no more than %8.3g\n",
              max_tolerance_relative_violation);
      }
    }
  } else if (model_status == HighsModelStatus::kUnknown &&
             max_tolerance_relative_violation <=
                 max_allowed_tolerance_relative_violation) {
    model_status = HighsModelStatus::kOptimal;
    if (allow_logging)
      highsLogUser(log_options, HighsLogType::kWarning,
                   "Model status changed from \"Unknown\" to \"Optimal\"\n");
  }
  info.valid = true;
  return model_status == HighsModelStatus::kOptimal;
}

bool HighsKktCheck::primalDualPostsolveWarning(std::string& message,
                                               double threshold) const {
  // Without valid info for the original model, no warning can be
  // assessed
  if (!this->original_model_info_.valid) {
    message =
        "No valid info for the original model, so any primal-dual postsolve "
        "error cannot be assessed";
    return false;
  }
  // Valid info for the reduced model must be valid for it to be
  // sensible to call this method
  assert(this->info_.valid);
  // Cannot expect KKT errors to be less for the original model than
  // the presolved model
  assert(threshold >= 1.0);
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
        threshold * reduced_model_max_tolerance_relative_violation;
  } else {
    // No primal/dual infeasibilities or residual errors in the reduced model
    issue_postsolve_warning =
        original_model_max_tolerance_relative_violation > threshold;
  }
  if (issue_postsolve_warning) {
    message = highsFormatToString(
        "Relative violation of primal-dual tolerances in the original model "
        "(%8.3g) exceeds that for the presolved model (%8.3g) by a factor of "
        "%8.3g, suggesting error in postsolve\n",
        original_model_max_tolerance_relative_violation,
        reduced_model_max_tolerance_relative_violation,
        original_model_max_tolerance_relative_violation /
            reduced_model_max_tolerance_relative_violation);
    return true;
  }
  message = "No primal-dual postsolve error suspected";
  return false;
}
