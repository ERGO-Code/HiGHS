/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef MIP_HIGHSODDHOLESEPARATOR_H_
#define MIP_HIGHSODDHOLESEPARATOR_H_

#include "mip/HighsSeparator.h"

class HighsOddHoleSeparator : public HighsSeparator {
 public:
  explicit HighsOddHoleSeparator(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, "Separation: Odd hole and antihole") {}

  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;
};

#endif
