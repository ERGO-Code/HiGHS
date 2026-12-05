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
  HighsKktCheck(const HighsOptions& options) : options_(options) { clear(); }
  const HighsOptions& options_;
  HighsInfo info_;
  const PresolveComponent* presolve_;
  const HighsLp* original_lp_;

  void clear();
  const HighsInfo& getInfo() const { return info_; }
  bool ok(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsSolution& solution, const std::string& message,
          const bool silent = false);
  bool ok(HighsModelStatus& model_status, const HighsModel& model,
          const HighsSolution& solution, const std::string& message,
          const bool silent = false);
  bool ok(HighsModelStatus& model_status, const HighsLp& lp,
          const HighsSolution& solution, const HighsBasis& basis,
          const std::string& message, const bool silent = false);
  bool ok(HighsModelStatus& model_status, const HighsLp& lp,
          const std::vector<HighsCDouble>& gradient, const HighsSolution& solution,
          const HighsBasis& basis, const std::string& message,
          const bool silent);
  bool kktCheck(HighsModelStatus& model_status, HighsInfo& info,
		const HighsLp& lp, const std::vector<HighsCDouble>& gradient, const HighsSolution& solution,
		const HighsBasis& basis, const HighsOptions& options, const std::string& message,
		const bool silent);
};

#endif
