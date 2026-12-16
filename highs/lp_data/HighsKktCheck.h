/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HighsKktCheck.h
 * @brief
 */
#ifndef LP_DATA_HIGHS_KKT_H_
#define LP_DATA_HIGHS_KKT_H_

// #include "lp_data/HighsStruct.h"
#include "lp_data/HighsInfo.h"
#include "model/HighsHessian.h"
#include "presolve/PresolveComponent.h"

// Default value of largest relative violation of the absolute
// tolerances for which a solution is still considered optimal by
// HighsKktCheck::status
const double kKktDefaultMaxAllowedRelativeViolation = 1e2;

// Default threshold for issuing a primal-dual postsolve warning
const double kKktDefaultPostsolveWarningThreshold = 1e1;

struct HighsKktCheckControl {
  bool allow_logging = true;
  double max_violation = kKktDefaultMaxAllowedRelativeViolation;
  double postsolve_warning_threshold = kKktDefaultPostsolveWarningThreshold;
  double cost_norm = -1;
  double bound_norm = -1;
  //  void clear();
};

enum class HighsKktCheckStatus {
  // Valid returns from HighsKktCheck::status
  kSatisfied,
  kNotSatisfied,
  kError,
  kPostsolveFailure, // Only if postsolve is performed
  // Invalid returns from HighsKktCheck::status - only used internally
  kNotSet,
  kPostsolveOk,
  kPostsolveWarning
};

const uint8_t kHighsSolutionLo = -1;
const uint8_t kHighsSolutionNo = 0;
const uint8_t kHighsSolutionUp = 1;

const bool kKktPrintf = false;  // true;  //

class HighsKktCheck {
 public:
  HighsKktCheck(HighsInfo& info, const HighsOptions& options,
                const HighsHessian* original_hessian = nullptr,
                const HighsLp* original_lp = nullptr,
                PresolveComponent* presolve = nullptr)
      : info_(info),
        options_(options),
        original_hessian_(original_hessian),
        original_lp_(original_lp),
        presolve_(presolve) {
    original_model_info_.invalidate();
  }

 private:
  HighsInfo& info_;
  const HighsOptions& options_;
  const HighsHessian* original_hessian_;
  const HighsLp* original_lp_;
  PresolveComponent* presolve_;
  HighsInfo original_model_info_;
  std::string optimality_statement_ = "";
  std::string postsolve_statement_ = "";
  std::string cost_bound_norm_statement_ = "";
  bool postsolve_warning_ = false;

  //  void clear();

  HighsKktCheckStatus status(HighsModelStatus& model_status, const HighsLp& lp,
                             const HighsCDouble* hessian_gradient,
                             const HighsSolution& solution,
                             const HighsBasis& basis,
                             const std::string& message,
                             HighsKktCheckControl* control);
  HighsKktCheckStatus kktCheck(
      HighsModelStatus& model_status, HighsInfo& info, const HighsLp& lp,
      const HighsCDouble* hessian_gradient, const HighsSolution& solution,
      const HighsBasis& basis, const HighsOptions& options,
      const std::string& message, HighsKktCheckControl* control);
  HighsKktCheckStatus setPrimalDualPostsolveWarning(const HighsKktCheckControl* control);
  bool performPostsolve() const;

 public:
  const HighsInfo& getInfo() const { return info_; }
  const HighsInfo& getOriginalModelInfo() const { return original_model_info_; }
  std::string getOptimalityStatement() const { return optimality_statement_; }
  std::string getPostsolveStatement() const { return postsolve_statement_; }
  std::string getCostBoundNormStatement() const {
    return cost_bound_norm_statement_;
  }
  bool postsolveWarning() const { return postsolve_warning_; }
  HighsKktCheckStatus status(HighsModelStatus& model_status, const HighsLp& lp,
                             const HighsSolution& solution,
                             const std::string& message,
                             HighsKktCheckControl* control = nullptr);
  HighsKktCheckStatus status(HighsModelStatus& model_status, const HighsLp& lp,
                             const HighsHessian& hessian,
                             const HighsSolution& solution,
                             const std::string& message,
                             HighsKktCheckControl* control = nullptr);
  HighsKktCheckStatus status(HighsModelStatus& model_status, const HighsLp& lp,
                             const HighsSolution& solution,
                             const HighsBasis& basis,
                             const std::string& message,
                             HighsKktCheckControl* control = nullptr);
  std::string checkStatusToString(const HighsKktCheckStatus check_status) const;
  bool kktCheckStatusIsValid(const HighsKktCheckStatus kkt_check_status) const;
  bool kktCheckStatusIsError(const HighsKktCheckStatus kkt_check_status) const;
};

bool postsolveKktCheckStatusIsValid(const HighsKktCheckStatus kkt_check_status);
bool postsolveKktCheckStatusIsError(const HighsKktCheckStatus kkt_check_status);
bool noPostsolveKktCheckStatusIsValid(const HighsKktCheckStatus kkt_check_status);
bool noPostsolveKktCheckStatusIsError(const HighsKktCheckStatus kkt_check_status);

// Collecting absolute and relative errors, and the corresponding
// indices is required for Glpsol output
struct HighsError {
  double absolute_value;
  HighsInt absolute_index;
  double relative_value;
  HighsInt relative_index;
  void print(const std::string& message);
  void reset();
  void invalidate();
};

// These are values used for HighsSolutionDebug, or for Glpsol output,
// so not worthy of being in HighsInfo
struct HighsPrimalDualErrors {
  HighsInt num_nonzero_basic_duals;
  double max_nonzero_basic_dual;
  double sum_nonzero_basic_duals;
  HighsInt num_off_bound_nonbasic;
  double max_off_bound_nonbasic;
  double sum_off_bound_nonbasic;
  HighsInt glpsol_num_primal_residual_errors;
  HighsInt glpsol_num_dual_residual_errors;
  HighsError glpsol_max_primal_residual;
  HighsError glpsol_max_primal_infeasibility;
  HighsError glpsol_max_dual_residual;
  HighsError glpsol_max_dual_infeasibility;
};

void getKktFailures(const HighsOptions& options, const HighsModel& model,
                    const HighsSolution& solution, const HighsBasis& basis,
                    HighsInfo& info,
                    HighsPrimalDualErrors* primal_dual_errors = nullptr,
                    const bool get_residuals = false);

void getQpKktFailures(const HighsOptions& options, const HighsModel& model,
                      const HighsSolution& solution, HighsInfo& info);

void getLpKktFailures(const HighsOptions& options, const HighsLp& lp,
                      const HighsSolution& solution, const HighsBasis& basis,
                      HighsInfo& info,
                      HighsPrimalDualErrors* primal_dual_errors = nullptr,
                      const bool get_residuals = false);

// Inner getKktFailures
void getKktFailures(const HighsOptions& options, const HighsLp& lp,
                    const HighsCDouble* hessian_gradient,
                    const HighsSolution& solution, HighsInfo& info,
                    const bool get_residuals = false);

void getVariableKktFailures(const double primal_feasibility_tolerance,
                            const double dual_feasibility_tolerance,
                            const double mip_feasibility_tolerance,
                            const double lower, const double upper,
                            const double value, const double dual,
                            const HighsVarType integrality,
                            double& primal_infeasibility,
                            double& dual_infeasibility,
                            double& semi_infeasibility, uint8_t& at_status,
                            uint8_t& mid_status, const HighsInt index = 0);

std::vector<double> getEffectiveCosts(const HighsLp& lp,
                                      const HighsOptions& options);

void getPrimalDualGlpsolErrors(const HighsOptions& options, const HighsLp& lp,
                               const HighsCDouble* hessian_gradient,
                               const HighsSolution& solution,
                               HighsPrimalDualErrors& primal_dual_errors);

void getPrimalDualBasisErrors(const HighsOptions& options, const HighsLp& lp,
                              const HighsSolution& solution,
                              const HighsBasis& basis,
                              HighsPrimalDualErrors& primal_dual_errors);

bool getComplementarityViolations(const HighsLp& lp,
                                  const HighsSolution& solution,
                                  const double optimality_tolerance,
                                  HighsInt& num_complementarity_violations,
                                  double& max_complementarity_violation);

bool reportKktFailures(const HighsLp& lp, const HighsOptions& options,
                       const HighsInfo& info, const std::string& message = "");

bool computeDualObjectiveValueQuad(const HighsModel& model,
                                   const HighsSolution& solution,
                                   HighsCDouble& dual_objective_value);

bool computeDualObjectiveValueQuad(const HighsCDouble* hessian_gradient,
                                   const HighsLp& lp,
                                   const HighsSolution& solution,
                                   HighsCDouble& dual_objective_value);

#endif
