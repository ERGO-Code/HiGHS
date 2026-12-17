/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "mip/HighsTransformedLp.h"

#include "mip/HighsMipSolverData.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"

HighsTransformedLp::HighsTransformedLp(const HighsLpRelaxation& lprelaxation,
                                       HighsImplications& implications,
                                       const HighsDomain& globaldom)
    : lprelaxation(lprelaxation), globaldom_(globaldom) {
  assert(lprelaxation.scaledOptimal(lprelaxation.getStatus()));
  const HighsMipSolver& mipsolver = implications.mipsolver;
  const HighsSolution& lpSolution = lprelaxation.getLpSolver().getSolution();

  HighsInt numTransformedCol = lprelaxation.numCols() + lprelaxation.numRows();

  colInfo.resize(numTransformedCol);
  boundTypes.resize(numTransformedCol);
  vectorsum.setDimension(numTransformedCol);

  for (HighsInt col : mipsolver.mipdata_->continuous_cols) {
    ColInfo& info = colInfo[col];
    if (!mipsolver.mipdata_->parallelLockActive())
      mipsolver.mipdata_->implications.cleanupVarbounds(col);

    if (globaldom_.infeasible()) return;

    if (globaldom_.isFixed(col)) continue;

    double bestub = globaldom_.col_upper_[col];
    info.simpleUbDist = bestub - lpSolution.col_value[col];
    if (info.simpleUbDist <= mipsolver.mipdata_->feastol)
      info.simpleUbDist = 0.0;
    info.vub = implications.getBestVub(col, lpSolution, bestub, globaldom_);

    double bestlb = globaldom_.col_lower_[col];
    info.simpleLbDist = lpSolution.col_value[col] - bestlb;
    if (info.simpleLbDist <= mipsolver.mipdata_->feastol)
      info.simpleLbDist = 0.0;
    info.vlb = implications.getBestVlb(col, lpSolution, bestlb, globaldom_);

    info.lbDist = lpSolution.col_value[col] - bestlb;
    if (info.lbDist <= mipsolver.mipdata_->feastol) info.lbDist = 0.0;
    info.ubDist = bestub - lpSolution.col_value[col];
    if (info.ubDist <= mipsolver.mipdata_->feastol) info.ubDist = 0.0;
  }

  for (HighsInt col : mipsolver.mipdata_->integral_cols) {
    ColInfo& info = colInfo[col];
    if (!mipsolver.mipdata_->parallelLockActive())
      mipsolver.mipdata_->implications.cleanupVarbounds(col);

    if (globaldom_.infeasible()) return;

    // read the bounds after cleaning up the variable bounds, since the
    // clean-up may tighten them
    double bestub = globaldom_.col_upper_[col];
    double bestlb = globaldom_.col_lower_[col];
    info.simpleUbDist = bestub - lpSolution.col_value[col];
    if (info.simpleUbDist <= mipsolver.mipdata_->feastol)
      info.simpleUbDist = 0.0;

    info.simpleLbDist = lpSolution.col_value[col] - bestlb;
    if (info.simpleLbDist <= mipsolver.mipdata_->feastol)
      info.simpleLbDist = 0.0;
    double simpleBndDist = std::min(info.simpleLbDist, info.simpleUbDist);
    if (simpleBndDist > 0 &&
        std::fabs(HighsIntegers::nearestInteger(lpSolution.col_value[col]) -
                  lpSolution.col_value[col]) < mipsolver.mipdata_->feastol) {
      info.vub = mipsolver.mipdata_->implications.getBestVub(
          col, lpSolution, bestub, globaldom_);
      info.vlb = mipsolver.mipdata_->implications.getBestVlb(
          col, lpSolution, bestlb, globaldom_);

      info.lbDist = lpSolution.col_value[col] - bestlb;
      if (info.lbDist <= mipsolver.mipdata_->feastol) info.lbDist = 0.0;
      info.ubDist = bestub - lpSolution.col_value[col];
      if (info.ubDist <= mipsolver.mipdata_->feastol) info.ubDist = 0.0;
      if (info.boundDist() > simpleBndDist + mipsolver.mipdata_->feastol) {
        info.lbDist = info.simpleLbDist;
        info.ubDist = info.simpleUbDist;
        info.vub.col = -1;
        info.vlb.col = -1;
      }
    } else {
      info.lbDist = info.simpleLbDist;
      info.ubDist = info.simpleUbDist;
    }
  }

  // setup information of slackVariables
  HighsInt numLpRow = lprelaxation.numRows();
  HighsInt indexOffset = mipsolver.numCol();
  for (HighsInt row = 0; row != numLpRow; ++row) {
    HighsInt slackIndex = indexOffset + row;
    ColInfo& info = colInfo[slackIndex];
    double bestub = lprelaxation.slackUpper(row, globaldom_);
    double bestlb = lprelaxation.slackLower(row, globaldom_);

    if (bestlb == bestub) continue;

    info.lbDist = lpSolution.row_value[row] - bestlb;
    if (info.lbDist <= mipsolver.mipdata_->feastol) info.lbDist = 0.0;
    info.simpleLbDist = info.lbDist;

    info.ubDist = bestub - lpSolution.row_value[row];
    if (info.ubDist <= mipsolver.mipdata_->feastol) info.ubDist = 0.0;
    info.simpleUbDist = info.ubDist;
  }
}

bool HighsTransformedLp::transform(const std::vector<HighsInt>& inds,
                                   const std::vector<double>& vals,
                                   HighsCDouble rhs,
                                   TransformedRow& transformedRow,
                                   bool& integersPositive, bool preferVbds,
                                   bool enforceSameBds) {
  // vector sum should be empty
  assert(vectorsum.getNonzeros().empty());

  const HighsMipSolver& mip = lprelaxation.getMipSolver();
  const HighsInt slackOffset = lprelaxation.numCols();

  // the entries of the row that are kept are copied into the transformed row
  std::vector<TransformedVar>& vars = transformedRow.vars;
  vars.clear();
  vars.reserve(inds.size());
  HighsCDouble tmpRhs = rhs;

  auto getLb = [&](HighsInt col) {
    return (col < slackOffset
                ? globaldom_.col_lower_[col]
                : lprelaxation.slackLower(col - slackOffset, globaldom_));
  };

  auto getUb = [&](HighsInt col) {
    return (col < slackOffset
                ? globaldom_.col_upper_[col]
                : lprelaxation.slackUpper(col - slackOffset, globaldom_));
  };

  for (HighsInt i = 0; i < static_cast<HighsInt>(inds.size()); i++) {
    HighsInt col = inds[i];
    double val = vals[i];
    ColInfo& info = colInfo[col];

    double lb = getLb(col);
    double ub = getUb(col);

    if (ub - lb < mip.options_mip_->small_matrix_value) {
      tmpRhs -= static_cast<HighsCDouble>(std::min(lb, ub)) * val;
      continue;
    }

    if (lb == -kHighsInf && ub == kHighsInf) {
      vectorsum.clear();
      return false;
    }

    // the code below uses the difference between the column upper and lower
    // bounds as the upper bound for the slack from the variable upper bound
    // constraint (var.upper = ub - lb) and thus assumes that the variable upper
    // bound constraints are tight. this assumption may not be satisfied when
    // new bound changes were derived during cut generation and, therefore, we
    // tighten the best variable upper bound.
    if (info.vub.col != -1 &&
        info.vub.bound.maxValue() > ub + mip.mipdata_->feastol) {
      bool redundant = false;
      bool infeasible = false;
      mip.mipdata_->implications.cleanupVub(col, info.vub.col, info.vub.bound,
                                            ub, redundant, infeasible, false);
      if (redundant) {
        info.vub.col = -1;
        info.ubDist = info.simpleUbDist;
      }
    }

    // the code below uses the difference between the column upper and lower
    // bounds as the upper bound for the slack from the variable lower bound
    // constraint (var.upper = ub - lb) and thus assumes that the variable lower
    // bound constraints are tight. this assumption may not be satisfied when
    // new bound changes were derived during cut generation and, therefore, we
    // tighten the best variable lower bound.
    if (info.vlb.col != -1 &&
        info.vlb.bound.minValue() < lb - mip.mipdata_->feastol) {
      bool redundant = false;
      bool infeasible = false;
      mip.mipdata_->implications.cleanupVlb(col, info.vlb.col, info.vlb.bound,
                                            lb, redundant, infeasible, false);
      if (redundant) {
        info.vlb.col = -1;
        info.lbDist = info.simpleLbDist;
      }
    }

    // store the old bound type so that we can restore it if the continuous
    // column is relaxed out anyways. This allows to correctly transform and
    // then untransform multiple base rows which is useful to compute cuts based
    // on several transformed base rows. It could otherwise lead to bugs if a
    // column is first transformed with a simple bound and not relaxed but for
    // another base row is transformed and relaxed with a variable bound. Should
    // the non-relaxed column now be untransformed we would wrongly use the
    // variable bound even though this is not the correct way to untransform the
    // column.
    BoundType oldBoundType = boundTypes[col];

    if (enforceSameBds && oldBoundType != BoundType::kUnused) {
      // Don't allow different bound types to be used in stacked
      // transformations unless they're going to be relaxed out
      // This ensures that a single call to untransform remains valid
      if (lprelaxation.isColIntegral(col) &&
          (ub - lb <= 1.5 || info.boundDist() != 0.0 ||
           info.simpleLbDist == 0 || info.simpleUbDist == 0)) {
        vars.emplace_back(col, val);
        continue;
      }
      if (oldBoundType == BoundType::kSimpleLb ||
          oldBoundType == BoundType::kSimpleUb) {
        if (info.lbDist < info.ubDist && val > 0) {
          boundTypes[col] = BoundType::kSimpleLb;
        } else if (info.ubDist < info.lbDist && val < 0) {
          boundTypes[col] = BoundType::kSimpleUb;
        }
      }
    } else if (lprelaxation.isColIntegral(col)) {
      if (ub - lb <= 1.5 || info.boundDist() != 0.0 || info.simpleLbDist == 0 ||
          info.simpleUbDist == 0) {
        // since we skip the handling of variable bound constraints for all
        // binary and some general-integer variables here, the bound type used
        // should be a simple lower or upper bound
        if (info.simpleLbDist < info.simpleUbDist - mip.mipdata_->feastol) {
          boundTypes[col] = BoundType::kSimpleLb;
        } else if (info.simpleUbDist <
                   info.simpleLbDist - mip.mipdata_->feastol) {
          boundTypes[col] = BoundType::kSimpleUb;
        } else if (val > 0) {
          boundTypes[col] = BoundType::kSimpleLb;
        } else {
          boundTypes[col] = BoundType::kSimpleUb;
        }
        vars.emplace_back(col, val);
        continue;
      }
      if (info.vlb.col == -1 ||
          info.ubDist < info.lbDist - mip.mipdata_->feastol) {
        assert(info.vub.col != -1);
        boundTypes[col] = BoundType::kVariableUb;
      } else if (info.vub.col == -1 ||
                 info.lbDist < info.ubDist - mip.mipdata_->feastol) {
        assert(info.vlb.col != -1);
        boundTypes[col] = BoundType::kVariableLb;
      } else if (val > 0) {
        assert(info.vub.col != -1);
        boundTypes[col] = BoundType::kVariableUb;
      } else {
        assert(info.vlb.col != -1);
        boundTypes[col] = BoundType::kVariableLb;
      }
    } else {
      if (info.lbDist < info.ubDist - mip.mipdata_->feastol) {
        if (info.vlb.col == -1)
          boundTypes[col] = BoundType::kSimpleLb;
        else if (preferVbds || val > 0 ||
                 info.simpleLbDist > info.lbDist + mip.mipdata_->feastol)
          boundTypes[col] = BoundType::kVariableLb;
        else
          boundTypes[col] = BoundType::kSimpleLb;
      } else if (info.ubDist < info.lbDist - mip.mipdata_->feastol) {
        if (info.vub.col == -1)
          boundTypes[col] = BoundType::kSimpleUb;
        else if (preferVbds || val < 0 ||
                 info.simpleUbDist > info.ubDist + mip.mipdata_->feastol)
          boundTypes[col] = BoundType::kVariableUb;
        else
          boundTypes[col] = BoundType::kSimpleUb;
      } else if (val > 0) {
        if (info.vlb.col != -1)
          boundTypes[col] = BoundType::kVariableLb;
        else if (preferVbds && info.vub.col != -1)
          boundTypes[col] = BoundType::kVariableUb;
        else
          boundTypes[col] = BoundType::kSimpleLb;
      } else {
        if (info.vub.col != -1)
          boundTypes[col] = BoundType::kVariableUb;
        else if (preferVbds && info.vlb.col != -1)
          boundTypes[col] = BoundType::kVariableLb;
        else
          boundTypes[col] = BoundType::kSimpleUb;
      }
    }

    switch (boundTypes[col]) {
      case BoundType::kSimpleLb:
        if (val > 0) {
          // relax away using lower bound
          tmpRhs -= static_cast<HighsCDouble>(lb) * val;
          boundTypes[col] = oldBoundType;
          continue;
        }
        break;
      case BoundType::kSimpleUb:
        if (val < 0) {
          // relax away using upper bound
          tmpRhs -= static_cast<HighsCDouble>(ub) * val;
          boundTypes[col] = oldBoundType;
          continue;
        }
        break;
      case BoundType::kVariableLb:
        tmpRhs -= static_cast<HighsCDouble>(info.vlb.bound.constant) * val;
        vectorsum.add(info.vlb.col,
                      static_cast<HighsCDouble>(val) * info.vlb.bound.coef);
        if (val > 0) {
          boundTypes[col] = oldBoundType;
          continue;
        }
        break;
      case BoundType::kVariableUb:
        tmpRhs -= static_cast<HighsCDouble>(info.vub.bound.constant) * val;
        vectorsum.add(info.vub.col,
                      static_cast<HighsCDouble>(val) * info.vub.bound.coef);
        val = -val;
        if (val > 0) {
          boundTypes[col] = oldBoundType;
          continue;
        }
        break;
      case BoundType::kUnused:
        assert(false);
        vectorsum.clear();
        return false;
    }
    // keep the entry
    vars.emplace_back(col, val);
  }
  HighsInt numNz = static_cast<HighsInt>(vars.size());

  if (!vectorsum.getNonzeros().empty()) {
    for (HighsInt i = 0; i != numNz; ++i) {
      if (vars[i].val != 0.0) vectorsum.add(vars[i].col, vars[i].val);
    }

    double maxError = 0.0;
    auto IsZero = [&](HighsInt col, double val) {
      if (termIsZero(val, getLb(col), getUb(col), mip.mipdata_->epsilon))
        return true;
      return false;
    };

    vectorsum.cleanup(IsZero);
    if (maxError > mip.mipdata_->feastol) {
      vectorsum.clear();
      return false;
    }

    const std::vector<HighsInt>& nonzeros = vectorsum.getNonzeros();
    numNz = static_cast<HighsInt>(nonzeros.size());

    vars.resize(numNz);
    for (HighsInt j = 0; j != numNz; ++j) {
      vars[j].col = nonzeros[j];
      vars[j].val = vectorsum.getValue(nonzeros[j]);
    }

    vectorsum.clear();
  } else {
    vars.resize(numNz);
  }

  for (TransformedVar& var : vars) {
    HighsInt col = var.col;
    ColInfo& info = colInfo[col];

    if (enforceSameBds && boundTypes[col] != BoundType::kUnused) continue;

    // get bounds
    double lb = getLb(col);
    double ub = getUb(col);

    // variable should not be free
    assert(lb != -kHighsInf || ub != kHighsInf);

    // set bound type for previously unprocessed integer-constrained variables
    if (!lprelaxation.isColIntegral(col) &&
        boundTypes[col] != BoundType::kUnused)
      continue;

    // do not overwrite bound type for integral slacks from vlb / vub
    // constraints
    if (boundTypes[col] == BoundType::kVariableLb ||
        boundTypes[col] == BoundType::kVariableUb)
      continue;

    // complement integers to make coefficients positive if both bounds are
    // finite; otherwise, complement integers with closest bound.
    // take into account 'integersPositive' provided by caller.
    if (integersPositive) {
      if ((lb != -kHighsInf && var.val > 0) || ub == kHighsInf)
        boundTypes[col] = BoundType::kSimpleLb;
      else
        boundTypes[col] = BoundType::kSimpleUb;
    } else {
      if (info.lbDist < info.ubDist)
        boundTypes[col] = BoundType::kSimpleLb;
      else
        boundTypes[col] = BoundType::kSimpleUb;
    }
  }

  for (TransformedVar& var : vars) {
    HighsInt col = var.col;
    ColInfo& info = colInfo[col];

    double lb = getLb(col);
    double ub = getUb(col);

    var.upper = ub - lb;

    switch (boundTypes[col]) {
      case BoundType::kSimpleLb: {
        // shift (lower bound)
        assert(lb != -kHighsInf);
        tmpRhs -= static_cast<HighsCDouble>(lb) * var.val;
        var.solval = info.lbDist;
        break;
      }
      case BoundType::kSimpleUb: {
        // complement (upper bound)
        assert(ub != kHighsInf);
        tmpRhs -= static_cast<HighsCDouble>(ub) * var.val;
        var.val = -var.val;
        var.solval = info.ubDist;
        break;
      }
      case BoundType::kVariableLb: {
        var.solval = info.lbDist;
        break;
      }
      case BoundType::kVariableUb: {
        var.solval = info.ubDist;
        break;
      }
      case BoundType::kUnused: {
        assert(false);
        return false;
      }
    }

    var.flippedSolval = var.upper - var.solval;
    var.complemented = false;
    var.integral = lprelaxation.isColIntegral(col);

    // check if all integer-constrained variables have positive coefficients
    if (var.integral) integersPositive = integersPositive && var.val > 0;
  }

  transformedRow.rhs = tmpRhs;

  if (numNz == 0 && transformedRow.rhs >= -mip.mipdata_->feastol) return false;

  return true;
}

bool HighsTransformedLp::untransform(Row& row, bool integral) {
  std::vector<double>& vals = row.vals;
  std::vector<HighsInt>& inds = row.inds;
  HighsCDouble tmpRhs = row.rhs;
  const HighsMipSolver& mip = lprelaxation.getMipSolver();
  const HighsInt slackOffset = mip.numCol();

  HighsInt numNz = inds.size();

  for (HighsInt i = 0; i != numNz; ++i) {
    if (vals[i] == 0.0) continue;
    HighsInt col = inds[i];
    ColInfo& info = colInfo[col];

    switch (boundTypes[col]) {
      case BoundType::kVariableLb: {
        tmpRhs += static_cast<HighsCDouble>(info.vlb.bound.constant) * vals[i];
        vectorsum.add(info.vlb.col, static_cast<HighsCDouble>(-vals[i]) *
                                        info.vlb.bound.coef);
        vectorsum.add(col, vals[i]);
        break;
      }
      case BoundType::kVariableUb: {
        tmpRhs -= static_cast<HighsCDouble>(info.vub.bound.constant) * vals[i];
        vectorsum.add(info.vub.col,
                      static_cast<HighsCDouble>(vals[i]) * info.vub.bound.coef);
        vectorsum.add(col, -vals[i]);
        break;
      }
      case BoundType::kSimpleLb: {
        if (col < slackOffset) {
          tmpRhs +=
              static_cast<HighsCDouble>(vals[i]) * globaldom_.col_lower_[col];
          vectorsum.add(col, vals[i]);
        } else {
          HighsInt slackRow = col - slackOffset;
          tmpRhs += static_cast<HighsCDouble>(vals[i]) *
                    lprelaxation.slackLower(slackRow, globaldom_);

          HighsInt rowlen;
          const HighsInt* rowinds;
          const double* rowvals;
          lprelaxation.getRow(slackRow, rowlen, rowinds, rowvals);

          for (HighsInt j = 0; j != rowlen; ++j)
            vectorsum.add(rowinds[j],
                          static_cast<HighsCDouble>(vals[i]) * rowvals[j]);
        }
        break;
      }
      case BoundType::kSimpleUb: {
        if (col < slackOffset) {
          tmpRhs -=
              static_cast<HighsCDouble>(vals[i]) * globaldom_.col_upper_[col];
          vectorsum.add(col, -vals[i]);
        } else {
          HighsInt slackRow = col - slackOffset;
          tmpRhs -= static_cast<HighsCDouble>(vals[i]) *
                    lprelaxation.slackUpper(slackRow, globaldom_);
          vals[i] = -vals[i];

          HighsInt rowlen;
          const HighsInt* rowinds;
          const double* rowvals;
          lprelaxation.getRow(slackRow, rowlen, rowinds, rowvals);

          for (HighsInt j = 0; j != rowlen; ++j)
            vectorsum.add(rowinds[j],
                          static_cast<HighsCDouble>(vals[i]) * rowvals[j]);
        }
        break;
      }
      case BoundType::kUnused: {
        assert(false);
        vectorsum.clear();
        return false;
      }
    }
  }

  if (integral) {
    // if the cut is integral, we just round all coefficient values and the
    // right hand side to the nearest integral value, as small deviation
    // only come from numerical errors during resubstitution of slack variables

    auto IsZero = [&](HighsInt col, double val) {
      assert(col < mip.numCol());
      return fabs(val) < 0.5;
    };

    vectorsum.cleanup(IsZero);
    row.rhs = std::round(static_cast<double>(tmpRhs));
  } else {
    bool abort = false;
    auto IsZero = [&](HighsInt col, double val) {
      assert(col < mip.numCol());
      if (termIsZero(val, globaldom_.col_lower_[col],
                     globaldom_.col_upper_[col], mip.mipdata_->epsilon))
        return true;
      double absval = std::abs(val);

      if (absval <= mip.mipdata_->feastol) {
        if (val > 0) {
          if (globaldom_.col_lower_[col] == -kHighsInf)
            abort = true;
          else
            tmpRhs -=
                static_cast<HighsCDouble>(val) * globaldom_.col_lower_[col];
        } else {
          if (globaldom_.col_upper_[col] == kHighsInf)
            abort = true;
          else
            tmpRhs -=
                static_cast<HighsCDouble>(val) * globaldom_.col_upper_[col];
        }
        return true;
      }
      return false;
    };

    vectorsum.cleanup(IsZero);
    if (abort) {
      vectorsum.clear();
      return false;
    }
    row.rhs = tmpRhs;
  }

  inds = vectorsum.getNonzeros();
  numNz = inds.size();
  vals.resize(numNz);

  if (integral)
    for (HighsInt i = 0; i != numNz; ++i)
      vals[i] = std::round(vectorsum.getValue(inds[i]));
  else
    for (HighsInt i = 0; i != numNz; ++i) vals[i] = vectorsum.getValue(inds[i]);
  vectorsum.clear();

  return true;
}
