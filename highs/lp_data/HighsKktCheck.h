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

#include "lp_data/HighsInfo.h"
#include "model/HighsHessian.h"
#include "presolve/PresolveComponent.h"

struct HighsKktCheckControl {
  double max_violation = kKktMaxAllowedRelativeViolation;
  bool allow_logging = true;
  double cost_norm = -1;
  double bound_norm = -1;
  bool postsolve_warning = false;
  std::string postsolve_message = "";
  //  void clear();
};

enum class HighsKktCheckStatus {
  kNotSet,
  kSatisfied,
  kNotSatisfied,
  kError,
  kPostsolveOk,
  kPostsolveWarning,
  kPostsolveFailure
};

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

  //  void clear();
  
  HighsKktCheckStatus status(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsCDouble* hessian_gradient, const HighsSolution& solution,
          const HighsBasis& basis, const std::string& message,
	  HighsKktCheckControl* control);
  HighsKktCheckStatus kktCheck(HighsModelStatus& model_status, HighsInfo& info,
                const HighsLp& lp, const HighsCDouble* hessian_gradient,
                const HighsSolution& solution, const HighsBasis& basis,
                const HighsOptions& options, const std::string& message,
		HighsKktCheckControl* control);

 public:
  const HighsInfo& getInfo() const { return info_; }
  const HighsInfo& getOriginalModelInfo() const { return original_model_info_; }
  HighsKktCheckStatus status(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsSolution& solution, const std::string& message,
	  HighsKktCheckControl* control = nullptr);
  HighsKktCheckStatus status(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsHessian& hessian, const HighsSolution& solution,
          const std::string& message,
	  HighsKktCheckControl* control = nullptr);
  HighsKktCheckStatus status(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsSolution& solution, const HighsBasis& basis,
          const std::string& message,
	  HighsKktCheckControl* control = nullptr);
  HighsKktCheckStatus primalDualPostsolveWarning(HighsKktCheckControl* control,
                                  double threshold = 10.0) const;
  std::string checkStatusToString(const HighsKktCheckStatus check_status) const;
};

#endif
