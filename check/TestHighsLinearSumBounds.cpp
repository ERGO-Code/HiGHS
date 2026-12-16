#include <cmath>
#include <utility>
#include <vector>

#include "HCheckConfig.h"
#include "catch.hpp"
#include "util/HighsLinearSumBounds.h"

namespace {

// a nonzero of a row or column, as provided by the getters of presolve
struct Nonzero {
  HighsInt index_;
  double value_;
  HighsInt index() const { return index_; }
  double value() const { return value_; }
};

// HighsLinearSumBounds does not store the bounds of the variables, only
// pointers to the arrays of bounds, implied bounds and their sources, which are
// owned by presolve. this struct owns these arrays for the tests; it must
// outlive the sums, and its arrays must not be resized after setBoundArrays.
// bounds are changed in place, as in presolve. by default, the implied bounds
// are infinite and have no source
struct VarBounds {
  std::vector<double> lower;
  std::vector<double> upper;
  std::vector<double> implLower;
  std::vector<double> implUpper;
  std::vector<HighsInt> lowerSource;
  std::vector<HighsInt> upperSource;

  VarBounds(std::vector<double> lower, std::vector<double> upper)
      : lower(lower),
        upper(upper),
        implLower(lower.size(), -kHighsInf),
        implUpper(upper.size(), kHighsInf),
        lowerSource(lower.size(), -1),
        upperSource(upper.size(), -1) {}

  void setBoundArrays(HighsLinearSumBounds& sums) const {
    sums.setBoundArrays(lower.data(), upper.data(), implLower.data(),
                        implUpper.data(), lowerSource.data(),
                        upperSource.data());
  }
};

// checks the four sums of the given sum; the expected values are exact
void requireSums(const HighsLinearSumBounds& sums, HighsInt sum,
                 double lowerOrig, double upperOrig, double lower,
                 double upper) {
  REQUIRE(sums.getSumLowerOrig(sum) == lowerOrig);
  REQUIRE(sums.getSumUpperOrig(sum) == upperOrig);
  REQUIRE(sums.getSumLower(sum) == lower);
  REQUIRE(sums.getSumUpper(sum) == upper);
}

// checks that the sum is empty, i.e. zero without infinite contributions. the
// tolerance only allows for the rounding of the accumulation (about 1e-23);
// a sum that is inconsistent with the stored terms is off by about 1e-6
void requireEmptySum(const HighsLinearSumBounds& sums, HighsInt sum) {
  const double tolerance = 1e-12;
  REQUIRE(sums.getNumInfSumLowerOrig(sum) == 0);
  REQUIRE(sums.getNumInfSumUpperOrig(sum) == 0);
  REQUIRE(sums.getNumInfSumLower(sum) == 0);
  REQUIRE(sums.getNumInfSumUpper(sum) == 0);
  REQUIRE(std::abs(sums.getSumLowerOrig(sum)) <= tolerance);
  REQUIRE(std::abs(sums.getSumUpperOrig(sum)) <= tolerance);
  REQUIRE(std::abs(sums.getSumLower(sum)) <= tolerance);
  REQUIRE(std::abs(sums.getSumUpper(sum)) <= tolerance);
}

// scales a row (or column) x with two nonzeros, which is sum 0 of sums and
// variable 0 of varSums, the sums of the two columns (or rows) of x. sum 0 of
// varSums also contains a variable y, which is not scaled. the numbers are
// those of issue #3866: scaling 35.8125 by 64/3 rounds to 764, and the large
// bounds turn the rounding into a leftover of about 3e-6. after removing the
// stored terms of x, only the term of y must be left
void scaleAndCheck(double scalingFactor) {
  std::vector<Nonzero> nonzeros = {{0, 35.8125}, {1, -2.4375}};
  const double yCoefficient = 0.75;

  // bounds of the two variables of sum 0 of sums (one infinite)
  VarBounds varBounds({-67109692.0, 6.0}, {0.0, kHighsInf});

  // bounds of x (one infinite, with finite implied bounds: the lower one is
  // derived from sum 1 and the upper one from sum 0 of varSums) and y
  VarBounds xyBounds({-67109692.0, -3.0}, {kHighsInf, 7.0});
  xyBounds.implLower[0] = -1000.0;
  xyBounds.lowerSource[0] = 1;
  xyBounds.implUpper[0] = 5.0;
  xyBounds.upperSource[0] = 0;

  HighsLinearSumBounds sums;
  sums.setNumSums(1);
  varBounds.setBoundArrays(sums);

  HighsLinearSumBounds varSums;
  varSums.setNumSums(2);
  xyBounds.setBoundArrays(varSums);

  for (const Nonzero& nonzero : nonzeros) {
    sums.add(0, nonzero.index(), nonzero.value());
    varSums.add(nonzero.index(), 0, nonzero.value());
  }
  varSums.add(0, 1, yCoefficient);

  // the getter returns a copy, so the scaled coefficients have to be obtained
  // by calling it again after the scaling. the bounds of x are scaled as in
  // presolve, swapping bounds and sources for a negative scaling factor
  sums.scale(
      0, scalingFactor, varSums, [&]() { return nonzeros; },
      [&]() {
        for (Nonzero& nonzero : nonzeros) nonzero.value_ *= scalingFactor;
        xyBounds.lower[0] /= scalingFactor;
        xyBounds.upper[0] /= scalingFactor;
        xyBounds.implLower[0] /= scalingFactor;
        xyBounds.implUpper[0] /= scalingFactor;
        if (scalingFactor < 0) {
          std::swap(xyBounds.lower[0], xyBounds.upper[0]);
          std::swap(xyBounds.implLower[0], xyBounds.implUpper[0]);
          std::swap(xyBounds.lowerSource[0], xyBounds.upperSource[0]);
        }
      });

  for (const Nonzero& nonzero : nonzeros) {
    sums.remove(0, nonzero.index(), nonzero.value());
    varSums.remove(nonzero.index(), 0, nonzero.value());
  }
  requireEmptySum(sums, 0);
  requireEmptySum(varSums, 1);

  // the term of y is unchanged
  requireSums(varSums, 0, -2.25, 5.25, -2.25, 5.25);
  varSums.remove(0, 1, yCoefficient);
  requireEmptySum(varSums, 0);
}

}  // namespace

TEST_CASE("HighsLinearSumBounds-add-remove", "[util]") {
  // sum 0 is 2 x0 - 0.5 x1 with x0 in [1, 2] and x1 in [-4, 8]; a negative
  // coefficient takes the upper bound for the lower sum and vice versa
  VarBounds bounds({1.0, -4.0}, {2.0, 8.0});
  HighsLinearSumBounds sums;
  sums.setNumSums(1);
  bounds.setBoundArrays(sums);
  requireEmptySum(sums, 0);

  sums.add(0, 0, 2.0);
  sums.add(0, 1, -0.5);
  requireSums(sums, 0, -2.0, 6.0, -2.0, 6.0);

  sums.remove(0, 0, 2.0);
  requireSums(sums, 0, -4.0, 2.0, -4.0, 2.0);

  sums.remove(0, 1, -0.5);
  requireEmptySum(sums, 0);
}

TEST_CASE("HighsLinearSumBounds-exact", "[util]") {
  // 1e16 + 1 - 1e16 is 0 in double precision, since 1 is below the precision
  // of 1e16. the sums are accumulated in HighsCDouble and are exact
  VarBounds bounds({1e16, 1.0, -1e16}, {1e16, 1.0, -1e16});
  HighsLinearSumBounds sums;
  sums.setNumSums(1);
  bounds.setBoundArrays(sums);

  for (HighsInt var = 0; var != 3; ++var) sums.add(0, var, 1.0);
  requireSums(sums, 0, 1.0, 1.0, 1.0, 1.0);

  // removing the term of 1 leaves exactly 0
  sums.remove(0, 1, 1.0);
  requireSums(sums, 0, 0.0, 0.0, 0.0, 0.0);
}

TEST_CASE("HighsLinearSumBounds-infinite-bounds", "[util]") {
  // sum 0 is x0 - 2 x1 with x0 in [0, inf] and x1 in [-inf, 3]. infinite
  // bounds are counted instead of summed, and a sum with infinite
  // contributions is infinite
  VarBounds bounds({0.0, -kHighsInf}, {kHighsInf, 3.0});
  HighsLinearSumBounds sums;
  sums.setNumSums(1);
  bounds.setBoundArrays(sums);
  sums.add(0, 0, 1.0);
  sums.add(0, 1, -2.0);

  REQUIRE(sums.getNumInfSumLowerOrig(0) == 0);
  REQUIRE(sums.getNumInfSumUpperOrig(0) == 2);
  requireSums(sums, 0, -6.0, kHighsInf, -6.0, kHighsInf);

  // the residual without x0 is still infinite because of x1
  REQUIRE(sums.getResidualSumUpperOrig(0, 0, 1.0) == kHighsInf);

  // tightening the upper bound of x0 to 4 leaves one infinite contribution
  bounds.upper[0] = 4.0;
  sums.updatedVarUpper(0, 0, 1.0, kHighsInf);
  REQUIRE(sums.getNumInfSumUpperOrig(0) == 1);
  REQUIRE(sums.getSumUpperOrig(0) == kHighsInf);

  // tightening the lower bound of x1 to -1 makes the sum finite
  bounds.lower[1] = -1.0;
  sums.updatedVarLower(0, 1, -2.0, -kHighsInf);
  REQUIRE(sums.getNumInfSumUpperOrig(0) == 0);
  requireSums(sums, 0, -6.0, 6.0, -6.0, 6.0);
  REQUIRE(sums.getResidualSumUpperOrig(0, 1, -2.0) == 4.0);
  REQUIRE(sums.getResidualSumLowerOrig(0, 1, -2.0) == 0.0);

  // relaxing the upper bound of x0 to inf again; the residual without x0,
  // the only infinite contribution, is finite
  bounds.upper[0] = kHighsInf;
  sums.updatedVarUpper(0, 0, 1.0, 4.0);
  REQUIRE(sums.getNumInfSumUpperOrig(0) == 1);
  REQUIRE(sums.getSumUpperOrig(0) == kHighsInf);
  REQUIRE(sums.getResidualSumUpperOrig(0, 0, 1.0) == 2.0);
  REQUIRE(sums.getResidualSumUpper(0, 0, 1.0) == 2.0);

  sums.remove(0, 0, 1.0);
  sums.remove(0, 1, -2.0);
  requireEmptySum(sums, 0);
}

TEST_CASE("HighsLinearSumBounds-implied-bounds", "[util]") {
  // sums 0 and 1 are both x0 with x0 in [0, 8]; the implied upper bound 2 of
  // x0 is derived from sum 0, so only sum 1 uses it. the original sums never
  // use implied bounds
  VarBounds bounds({0.0}, {8.0});
  bounds.implUpper[0] = 2.0;
  bounds.upperSource[0] = 0;
  HighsLinearSumBounds sums;
  sums.setNumSums(2);
  bounds.setBoundArrays(sums);
  sums.add(0, 0, 1.0);
  sums.add(1, 0, 1.0);
  requireSums(sums, 0, 0.0, 8.0, 0.0, 8.0);
  requireSums(sums, 1, 0.0, 8.0, 0.0, 2.0);
  REQUIRE(sums.getResidualSumUpper(1, 0, 1.0) == 0.0);

  // the implied upper bound changes to 4, derived from sum 1
  bounds.implUpper[0] = 4.0;
  bounds.upperSource[0] = 1;
  for (HighsInt sum = 0; sum != 2; ++sum)
    sums.updatedImplVarUpper(sum, 0, 1.0, 2.0, 0);
  requireSums(sums, 0, 0.0, 8.0, 0.0, 4.0);
  requireSums(sums, 1, 0.0, 8.0, 0.0, 8.0);

  sums.remove(0, 0, 1.0);
  sums.remove(1, 0, 1.0);
  requireEmptySum(sums, 0);
  requireEmptySum(sums, 1);
}

TEST_CASE("HighsLinearSumBounds-implied-bounds-infinite", "[util]") {
  // sum 0 is -x0 with x0 in [0, inf] and the implied upper bound 3, which
  // makes the lower sum finite, but not the original one
  VarBounds bounds({0.0}, {kHighsInf});
  bounds.implUpper[0] = 3.0;
  HighsLinearSumBounds sums;
  sums.setNumSums(1);
  bounds.setBoundArrays(sums);
  sums.add(0, 0, -1.0);
  REQUIRE(sums.getNumInfSumLowerOrig(0) == 1);
  REQUIRE(sums.getNumInfSumLower(0) == 0);
  requireSums(sums, 0, -kHighsInf, 0.0, -3.0, 0.0);

  sums.remove(0, 0, -1.0);
  requireEmptySum(sums, 0);
}

TEST_CASE("HighsLinearSumBounds-scale-rounded", "[util]") {
  // scaling factors that are not powers of two round the scaled terms
  scaleAndCheck(64.0 / 3.0);
  scaleAndCheck(-64.0 / 3.0);
}

TEST_CASE("HighsLinearSumBounds-scale-exact", "[util]") {
  // scaling factors that are powers of two are exact
  scaleAndCheck(4.0);
  scaleAndCheck(-0.5);
}
