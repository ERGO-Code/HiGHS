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
#include "lp_data/HighsLp.h"
#include "presolve/PresolveComponent.h"

class HighsKktCheck {
 public:
  HighsKktCheck(const HighsOptions& options, const HighsLp* original_lp,
                const PresolveComponent* presolve)
      : options_(options), original_lp_(original_lp), presolve_(presolve) {
    clear();
  }
  const HighsOptions& options_;
  const HighsLp* original_lp_;
  const PresolveComponent* presolve_;
  HighsInfo info_;

  void clear() { info_.invalidate(); }
  const HighsInfo& getInfo() const { return info_; }
  bool ok(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsSolution& solution, const std::string& message,
          const double max_allowed_tolerance_relative_violation =
              kKktMaxAllowedRelativeViolation,
          const bool silent = false);
  bool ok(HighsModelStatus& model_status, const HighsModel& model,
          const HighsSolution& solution, const std::string& message,
          const double max_allowed_tolerance_relative_violation =
              kKktMaxAllowedRelativeViolation,
          const bool silent = false);
  bool ok(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsSolution& solution, const HighsBasis& basis,
          const std::string& message,
          const double max_allowed_tolerance_relative_violation =
              kKktMaxAllowedRelativeViolation,
          const bool silent = false);
  bool ok(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsCDouble* hessian_gradient, const HighsSolution& solution,
          const HighsBasis& basis, const std::string& message,
          const double max_allowed_tolerance_relative_violation,
          const bool silent);
  bool kktCheck(HighsModelStatus& model_status, HighsInfo& info,
                const HighsLp& lp, const HighsCDouble* hessian_gradient,
                const HighsSolution& solution, const HighsBasis& basis,
                const HighsOptions& options, const std::string& message,
                const double max_allowed_tolerance_relative_violation,
                const bool silent);
  bool infoOk(const HighsInfo& info) const;
};

#endif
