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
#include "model/HighsModel.h"
#include "presolve/PresolveComponent.h"

class HighsKktCheck {
 public:
  HighsKktCheck(HighsInfo& info, const HighsOptions& options,
                const HighsModel* original_model = nullptr,
                const HighsLp* original_lp = nullptr,
                PresolveComponent* presolve = nullptr)
      : info_(info),
        options_(options),
        original_model_(original_model),
        original_lp_(original_lp),
        presolve_(presolve) {}

 private:
  HighsInfo& info_;
  const HighsOptions& options_;
  const HighsModel* original_model_;
  const HighsLp* original_lp_;
  PresolveComponent* presolve_;

  //  void clear();
  bool ok(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsCDouble* hessian_gradient, const HighsSolution& solution,
          const HighsBasis& basis, const std::string& message,
          const double max_allowed_tolerance_relative_violation,
          const bool allow_logging);
  bool kktCheck(HighsModelStatus& model_status, HighsInfo& info,
                const HighsLp& lp, const HighsCDouble* hessian_gradient,
                const HighsSolution& solution, const HighsBasis& basis,
                const HighsOptions& options, const std::string& message,
                const double max_allowed_tolerance_relative_violation,
                const bool allow_logging);

 public:
  //  const HighsInfo& getInfo() const { return info_; }
  bool ok(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsSolution& solution, const std::string& message,
          const double max_allowed_tolerance_relative_violation =
              kKktMaxAllowedRelativeViolation,
          const bool allow_logging = true);
  bool ok(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsHessian& hessian, const HighsSolution& solution,
          const std::string& message,
          const double max_allowed_tolerance_relative_violation =
              kKktMaxAllowedRelativeViolation,
          const bool allow_logging = true);
  bool ok(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsSolution& solution, const HighsBasis& basis,
          const std::string& message,
          const double max_allowed_tolerance_relative_violation =
              kKktMaxAllowedRelativeViolation,
          const bool allow_logging = true);
};

#endif
