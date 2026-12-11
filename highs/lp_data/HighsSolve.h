/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HighsSolve.h
 * @brief Class-independent utilities for HiGHS
 */
#ifndef LP_DATA_HIGHSSOLVE_H_
#define LP_DATA_HIGHSSOLVE_H_

#include "lp_data/HighsMipSolverObject.h"
#include "lp_data/HighsModelUtils.h"
#include "lp_data/HighsQpSolverObject.h"

HighsStatus solveLp(HighsLpSolverObject& solver_object);
HighsStatus solveMip(HighsMipSolverObject& solver_object);
HighsStatus solveQp(HighsQpSolverObject& solver_object);

HighsStatus solveUnconstrainedLp(HighsLpSolverObject& solver_object);
HighsStatus solveUnconstrainedMip(HighsMipSolverObject& solver_object);
HighsStatus solveUnconstrainedHighsLp(const HighsOptions& options,
                                      const HighsLp& lp,
                                      HighsModelStatus& model_status,
                                      HighsInfo& info, HighsSolution& solution,
                                      HighsBasis& basis, HighsTimer& timer);
void assessExcessiveObjectiveBoundScaling(const HighsOptions& options,
                                          const HighsModel& model,
                                          HighsUserScaleData& user_scale_data);
bool useHipo(const HighsOptions& options,
             const std::string& specific_solver_option, const HighsLp& lp,
             const bool logging = false);

HighsStatus checkOptimality(const std::string& solver_type,
                            const HighsOptions& options_,
                            const HighsInfo& info_,
                            HighsModelStatus& model_status_);

HighsPostsolveStatus solve_runPostsolve(PresolveComponent& presolve,
                                  const HighsLp& lp,
                                  const HighsOptions& options);
#endif  // LP_DATA_HIGHSSOLVE_H_
