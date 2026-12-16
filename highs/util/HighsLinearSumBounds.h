/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/HighsLinearSumBounds.h
 * @brief Data structure to compute and update bounds on a linear sum of
 * variables with finite or infinite bounds
 */

#ifndef HIGHS_LINEAR_SUM_BOUNDS_H_
#define HIGHS_LINEAR_SUM_BOUNDS_H_

#include <cassert>
#include <cmath>
#include <vector>

#include "lp_data/HConst.h"
#include "util/HighsCDouble.h"

class HighsLinearSumBounds {
  std::vector<HighsCDouble> sumLowerOrig;
  std::vector<HighsCDouble> sumUpperOrig;
  std::vector<HighsInt> numInfSumLowerOrig;
  std::vector<HighsInt> numInfSumUpperOrig;
  std::vector<HighsCDouble> sumLower;
  std::vector<HighsCDouble> sumUpper;
  std::vector<HighsInt> numInfSumLower;
  std::vector<HighsInt> numInfSumUpper;
  const double* varLower;
  const double* varUpper;
  const double* implVarLower;
  const double* implVarUpper;
  const HighsInt* implVarLowerSource;
  const HighsInt* implVarUpperSource;

 public:
  void setNumSums(HighsInt numSums) {
    numInfSumLower.resize(numSums);
    numInfSumUpper.resize(numSums);
    sumLower.resize(numSums);
    sumUpper.resize(numSums);
    numInfSumLowerOrig.resize(numSums);
    numInfSumUpperOrig.resize(numSums);
    sumLowerOrig.resize(numSums);
    sumUpperOrig.resize(numSums);
  }

  void setBoundArrays(const double* varLower, const double* varUpper,
                      const double* implVarLower, const double* implVarUpper,
                      const HighsInt* implVarLowerSource,
                      const HighsInt* implVarUpperSource) {
    this->varLower = varLower;
    this->varUpper = varUpper;
    this->implVarLower = implVarLower;
    this->implVarUpper = implVarUpper;
    this->implVarLowerSource = implVarLowerSource;
    this->implVarUpperSource = implVarUpperSource;
  }

  // scales a row or column of the matrix, which occurs in two objects: here as
  // the sum with the given index, and in varSums as a variable of the sums of
  // its nonzeros. e.g. row i is sum i of the implied row bounds (its activity)
  // and a variable of the implied dual row bounds of each column in row i (the
  // dual constraints). getVector returns its current coefficients, and scaling
  // scales its bounds and coefficients. if the scaling factor is a power of
  // two, the scaled values are exact, and it suffices to scale the sum.
  // otherwise, the scaled values are rounded, so the terms are removed before
  // the scaling and added again with the scaled values afterwards
  template <typename GetVector, typename Scaling>
  void scale(HighsInt sum, double scalingFactor, HighsLinearSumBounds& varSums,
             GetVector&& getVector, Scaling&& scaling) {
    // in presolve, one has a sum per row and the other one per column, so
    // mixing them up is detected unless the matrix is square
    assert(&varSums != this);
    assert(sum < static_cast<HighsInt>(sumLower.size()));

    if (isScalingExact(scalingFactor)) {
      // the scaled values are exact, so the scaled sum is the sum of the scaled
      // terms, and the terms in varSums do not change. so it suffices to scale
      // the sum
      scaling();
      multiplySum(sum, scalingFactor);
    } else {
      // the scaled values are rounded, i.e. they differ from the exact products
      // of the values and the scaling factor. scaling the sum would therefore
      // make it inconsistent with the scaled values, and removing a term later
      // would leave a remainder. so the terms are removed before the scaling
      // and added again with the scaled values afterwards
      for (const auto& nonzero : getVector()) {
        assert(nonzero.index() <
               static_cast<HighsInt>(varSums.sumLower.size()));
        varSums.remove(nonzero.index(), sum, nonzero.value());
      }
      scaling();
      clearSum(sum);
      for (const auto& nonzero : getVector()) {
        add(sum, nonzero.index(), nonzero.value());
        varSums.add(nonzero.index(), sum, nonzero.value());
      }
    }
  }

  void add(HighsInt sum, HighsInt var, double coefficient);

  void remove(HighsInt sum, HighsInt var, double coefficient);

  void updatedVarUpper(HighsInt sum, HighsInt var, double coefficient,
                       double oldVarUpper);

  void updatedVarLower(HighsInt sum, HighsInt var, double coefficient,
                       double oldVarLower);

  void updatedImplVarUpper(HighsInt sum, HighsInt var, double coefficient,
                           double oldImplVarUpper,
                           HighsInt oldImplVarUpperSource);

  void updatedImplVarLower(HighsInt sum, HighsInt var, double coefficient,
                           double oldImplVarLower,
                           HighsInt oldImplVarLowerSource);

  double getResidualSumLower(HighsInt sum, HighsInt var, double coefficient,
                             HighsInt boundVar = -1,
                             double boundVarCoefficient = -kHighsInf,
                             double boundVarValue = -kHighsInf) const;

  double getResidualSumUpper(HighsInt sum, HighsInt var, double coefficient,
                             HighsInt boundVar = -1,
                             double boundVarCoefficient = -kHighsInf,
                             double boundVarValue = -kHighsInf) const;

  double getResidualSumLowerOrig(HighsInt sum, HighsInt var, double coefficient,
                                 HighsInt boundVar = -1,
                                 double boundVarCoefficient = -kHighsInf,
                                 double boundVarValue = -kHighsInf) const;

  double getResidualSumUpperOrig(HighsInt sum, HighsInt var, double coefficient,
                                 HighsInt boundVar = -1,
                                 double boundVarCoefficient = -kHighsInf,
                                 double boundVarValue = -kHighsInf) const;

  template <typename T = double>
  double getSumLowerOrig(HighsInt sum, T offset = T()) const {
    return numInfSumLowerOrig[sum] == 0
               ? static_cast<double>(sumLowerOrig[sum] +
                                     static_cast<HighsCDouble>(offset))
               : -kHighsInf;
  }

  template <typename T = double>
  double getSumUpperOrig(HighsInt sum, T offset = T()) const {
    return numInfSumUpperOrig[sum] == 0
               ? static_cast<double>(sumUpperOrig[sum] +
                                     static_cast<HighsCDouble>(offset))
               : kHighsInf;
  }

  template <typename T = double>
  double getSumLower(HighsInt sum, T offset = T()) const {
    return numInfSumLower[sum] == 0
               ? static_cast<double>(sumLower[sum] +
                                     static_cast<HighsCDouble>(offset))
               : -kHighsInf;
  }

  template <typename T = double>
  double getSumUpper(HighsInt sum, T offset = T()) const {
    return numInfSumUpper[sum] == 0
               ? static_cast<double>(sumUpper[sum] +
                                     static_cast<HighsCDouble>(offset))
               : kHighsInf;
  }

  HighsInt getNumInfSumLower(HighsInt sum) const { return numInfSumLower[sum]; }

  HighsInt getNumInfSumUpper(HighsInt sum) const { return numInfSumUpper[sum]; }

  HighsInt getNumInfSumLowerOrig(HighsInt sum) const {
    return numInfSumLowerOrig[sum];
  }

  HighsInt getNumInfSumUpperOrig(HighsInt sum) const {
    return numInfSumUpperOrig[sum];
  }

  void shrink(const std::vector<HighsInt>& newIndices, HighsInt newSize);

  double getImplVarUpper(HighsInt sum, HighsInt var) const;

  double getImplVarLower(HighsInt sum, HighsInt var) const;

  bool implBndsValidAfterCoefChange(HighsInt sum, HighsInt var, double oldCoef,
                                    double newCoef);

 private:
  // returns whether scaling by the scaling factor is exact, i.e. whether it is
  // a power of two. then the scaled values are exact, and the scaled sum is the
  // sum of the scaled terms
  static bool isScalingExact(double scalingFactor) {
    int exponent;
    return std::frexp(std::abs(scalingFactor), &exponent) == 0.5;
  }

  void multiplySum(HighsInt sum, double scalingFactor) {
    sumLowerOrig[sum] *= scalingFactor;
    sumUpperOrig[sum] *= scalingFactor;
    sumLower[sum] *= scalingFactor;
    sumUpper[sum] *= scalingFactor;

    if (scalingFactor < 0) {
      std::swap(sumLower[sum], sumUpper[sum]);
      std::swap(sumLowerOrig[sum], sumUpperOrig[sum]);
      std::swap(numInfSumLower[sum], numInfSumUpper[sum]);
      std::swap(numInfSumLowerOrig[sum], numInfSumUpperOrig[sum]);
    }
  }

  void clearSum(HighsInt sum) {
    sumLowerOrig[sum] = 0.0;
    sumUpperOrig[sum] = 0.0;
    numInfSumLowerOrig[sum] = 0;
    numInfSumUpperOrig[sum] = 0;
    sumLower[sum] = 0.0;
    sumUpper[sum] = 0.0;
    numInfSumLower[sum] = 0;
    numInfSumUpper[sum] = 0;
  }

  double getImplVarUpper(HighsInt sum, double myVarUpper, double myImplVarUpper,
                         HighsInt myImplVarUpperSource) const;

  double getImplVarLower(HighsInt sum, double myVarLower, double myImplVarLower,
                         HighsInt myImplVarLowerSource) const;

  void update(HighsInt& numInf, HighsCDouble& activity, HighsInt direction,
              double bound, double coefficient) const;

  void update(HighsInt& numInfs, HighsCDouble& activity, double oldBound,
              double newBound, double coefficient) const;

  void residual(HighsInt& numInfs, HighsCDouble& activity, double oldVarBound,
                double coefficient, HighsInt boundVar = -1,
                double boundVarCoefficient = kHighsInf,
                double oldBoundVarBound = kHighsInf,
                double newBoundVarBound = kHighsInf) const;

  void handleVarUpper(HighsInt sum, double coefficient, double myVarUpper,
                      HighsInt direction);

  void handleVarLower(HighsInt sum, double coefficient, double myVarLower,
                      HighsInt direction);

  void handleImplVarUpper(HighsInt sum, double coefficient,
                          double myImplVarUpper, HighsInt direction);

  void handleImplVarLower(HighsInt sum, double coefficient,
                          double myImplVarLower, HighsInt direction);

  void updatedImplVarUpper(HighsInt sum, HighsInt var, double coefficient,
                           double oldVarUpper, double oldImplVarUpper,
                           HighsInt oldImplVarUpperSource);

  void updatedImplVarLower(HighsInt sum, HighsInt var, double coefficient,
                           double oldVarLower, double oldImplVarLower,
                           HighsInt oldImplVarLowerSource);
};

#endif
