#include "Iterate.h"

#include <cmath>

#include "Parameters.h"
#include "ipm/IpxWrapper.h"
#include "ipm/hipo/auxiliary/Auxiliary.h"
#include "ipm/hipo/factorhighs/FactorHighsSettings.h"
#include "model/HighsHessianUtils.h"

namespace hipo {

static Int64 residualsBytes(const Residuals& r) {
  return vectorBytes(r.r1) + vectorBytes(r.r2) + vectorBytes(r.r3) +
         vectorBytes(r.r4) + vectorBytes(r.r5) + vectorBytes(r.r6);
}

Int64 Iterate::heldBytes() const {
  return vectorBytes(x) + vectorBytes(xl) + vectorBytes(xu) + vectorBytes(y) +
         vectorBytes(zl) + vectorBytes(zu) + residualsBytes(res) +
         residualsBytes(ires) + residualsBytes(iabs) + vectorBytes(delta.x) +
         vectorBytes(delta.y) + vectorBytes(delta.xl) + vectorBytes(delta.xu) +
         vectorBytes(delta.zl) + vectorBytes(delta.zu) + vectorBytes(scaling) +
         vectorBytes(Rp) + vectorBytes(Rd) + vectorBytes(best_x) +
         vectorBytes(best_xl) + vectorBytes(best_xu) + vectorBytes(best_y) +
         vectorBytes(best_zl) + vectorBytes(best_zu) +
         vectorBytes(history.records);
}

NewtonDir::NewtonDir(Int m, Int n)
    : x(n, 0.0), y(m, 0.0), xl(n, 0.0), xu(n, 0.0), zl(n, 0.0), zu(n, 0.0) {}

void NewtonDir::clear() {
  std::fill(x.begin(), x.end(), 0.0);
  std::fill(y.begin(), y.end(), 0.0);
  std::fill(xl.begin(), xl.end(), 0.0);
  std::fill(xu.begin(), xu.end(), 0.0);
  std::fill(zl.begin(), zl.end(), 0.0);
  std::fill(zu.begin(), zu.end(), 0.0);
}

void NewtonDir::add(const NewtonDir& d) {
  vectorAdd(x, 1.0, d.x, 1.0);
  vectorAdd(y, 1.0, d.y, 1.0);
  vectorAdd(xl, 1.0, d.xl, 1.0);
  vectorAdd(xu, 1.0, d.xu, 1.0);
  vectorAdd(zl, 1.0, d.zl, 1.0);
  vectorAdd(zu, 1.0, d.zu, 1.0);
}

Iterate::Iterate(Model& model_input, Info& info_input, const SolverControls& c)
    : model{model_input},
      info{info_input},
      delta(model.m(), model.n()),
      controls{c},
      diagnostics(model) {
  clearIter();
  clearRes();
  clearIres();
  min_mu = 0;
}

bool Iterate::isNan() const {
  return (isNanVector(x) || isNanVector(xl) || isNanVector(xu) ||
          isNanVector(y) || isNanVector(zl) || isNanVector(zu));
}
bool Iterate::isInf() const {
  return (isInfVector(x) || isInfVector(xl) || isInfVector(xu) ||
          isInfVector(y) || isInfVector(zl) || isInfVector(zu));
}
bool Iterate::isResNan() const {
  return (isNanVector(res.r1) || isNanVector(res.r2) || isNanVector(res.r3) ||
          isNanVector(res.r4) || isNanVector(res.r5) || isNanVector(res.r6));
}
bool Iterate::isResInf() const {
  return (isInfVector(res.r1) || isInfVector(res.r2) || isInfVector(res.r3) ||
          isInfVector(res.r4) || isInfVector(res.r5) || isInfVector(res.r6));
}
bool Iterate::isDirNan(const NewtonDir& d) const {
  return (isNanVector(d.x) || isNanVector(d.xl) || isNanVector(d.xu) ||
          isNanVector(d.y) || isNanVector(d.zl) || isNanVector(d.zu));
}
bool Iterate::isDirInf(const NewtonDir& d) const {
  return (isInfVector(d.x) || isInfVector(d.xl) || isInfVector(d.xu) ||
          isInfVector(d.y) || isInfVector(d.zl) || isInfVector(d.zu));
}

void Iterate::computeMu() {
  compl_sum = 0.0;
  Int number_finite_bounds{};
  for (Int i = 0; i < model.n(); ++i) {
    if (model.hasLb(i)) {
      compl_sum += xl[i] * zl[i];
      ++number_finite_bounds;
    }
    if (model.hasUb(i)) {
      compl_sum += xu[i] * zu[i];
      ++number_finite_bounds;
    }
  }
  mu = compl_sum / number_finite_bounds;

  if (min_mu > 0.0)
    min_mu = std::min(min_mu, mu);
  else
    min_mu = mu;
}
void Iterate::computeScaling() {
  scaling.assign(model.n(), 0.0);

  for (Int i = 0; i < model.n(); ++i) {
    if (model.hasLb(i)) scaling[i] += zl[i] / xl[i];
    if (model.hasUb(i)) scaling[i] += zu[i] / xu[i];

    // slow down the growth of theta
    if (scaling[i] < 1e-12) scaling[i] = sqrt(1e-12 * scaling[i]);
  }

  // compute extremes of theta
  history.back().min_theta = kHighsInf;
  history.back().max_theta = 0.0;
  for (double d : scaling) {
    if (d != 0.0) {
      history.back().min_theta = std::min(history.back().min_theta, 1.0 / d);
      history.back().max_theta = std::max(history.back().max_theta, 1.0 / d);
    }
  }
}
void Iterate::products() {
  double& min_prod = history.back().min_prod;
  double& max_prod = history.back().max_prod;
  Int& num_small = history.back().num_small_prod;
  Int& num_large = history.back().num_large_prod;

  min_prod = kHighsInf;
  max_prod = 0.0;
  num_small = 0;
  num_large = 0;

  for (Int i = 0; i < model.n(); ++i) {
    if (model.hasLb(i)) {
      double prod = xl[i] * zl[i] / mu;
      min_prod = std::min(min_prod, prod);
      max_prod = std::max(max_prod, prod);
      if (prod < kSmallProduct) ++num_small;
      if (prod > kLargeProduct) ++num_large;
    }
    if (model.hasUb(i)) {
      double prod = xu[i] * zu[i] / mu;
      min_prod = std::min(min_prod, prod);
      max_prod = std::max(max_prod, prod);
      if (prod < kSmallProduct) ++num_small;
      if (prod > kLargeProduct) ++num_large;
    }
  }
}

void Iterate::indicators() {
  primalObj();
  dualObj();
  primalInfeasUnscaled();
  dualInfeasUnscaled();
  pdGap();
  products();
}

void Iterate::primalObj() {
  pobj = model.offset() + dotProd(x, model.c());
  if (model.qp()) pobj += model.Q().objectiveValue(x);
}
void Iterate::dualObj() {
  dobj = model.offset() + dotProd(y, model.b());
  for (Int i = 0; i < model.n(); ++i) {
    if (model.hasLb(i)) dobj += model.lb(i) * zl[i];
    if (model.hasUb(i)) dobj -= model.ub(i) * zu[i];
  }
  if (model.qp()) dobj -= model.Q().objectiveValue(x);
}
void Iterate::pdGap() {
  // relative primal-dual gap
  // Uses the offset-free objectives.
  // Assume pobj = offset + p, dobj = offset + d.
  // If |offset| >> |p|,|d| then |pobj+dobj| ~ 2*offset and the gap gets small
  // much earlier than it should.
  // If offset ~ -p, -d, then |pobj+dobj| ~ 0, so the gap gets small much later
  // than it should.
  const double denom = 1.0 + 0.5 * std::abs(pobj + dobj - 2 * model.offset());
  pdgap = std::abs(pobj - dobj) / denom;

  compl_gap = compl_sum / denom;
}

void Iterate::primalInfeas() {
  // relative infinity norm of scaled primal residuals
  pinf = infNorm(res.r1);
  pinf = std::max(pinf, infNorm(res.r2));
  pinf = std::max(pinf, infNorm(res.r3));
  pinf /= (1.0 + model.normScaledRhs());
}
void Iterate::dualInfeas() {
  // relative infinity norm of scaled dual residual
  dinf = infNorm(res.r4) / (1.0 + model.normScaledObj());
}
void Iterate::primalInfeasUnscaled() {
  // relative infinity norm of unscaled primal residuals
  pinf = 0.0;
  for (Int i = 0; i < model.m(); ++i) {
    double val = std::abs(res.r1[i]);
    if (model.scaled()) val /= model.rowScale(i);
    pinf = std::max(pinf, val);
  }
  for (Int i = 0; i < model.n(); ++i) {
    double val = std::abs(res.r2[i]);
    if (model.scaled()) val *= model.colScale(i);
    pinf = std::max(pinf, val);

    val = std::abs(res.r3[i]);
    if (model.scaled()) val *= model.colScale(i);
    pinf = std::max(pinf, val);
  }
  pinf /= (1.0 + model.normUnscaledRhs());
}
void Iterate::dualInfeasUnscaled() {
  // relative infinity norm of unscaled dual residual
  dinf = 0.0;
  for (Int i = 0; i < model.n(); ++i) {
    double val = std::abs(res.r4[i]);
    if (model.scaled()) val /= model.colScale(i);
    dinf = std::max(dinf, val);
  }
  dinf /= (1.0 + model.normUnscaledObj());
}
void Iterate::regInfeas() {
  // same measures as primalInfeasUnscaled and dualInfeasUnscaled
  pinf_reg = 0.0;
  dinf_reg = 0.0;
  if (Rd.size() == static_cast<size_t>(model.m())) {
    for (Int i = 0; i < model.m(); ++i) {
      double val = std::abs(Rd[i] * delta.y[i]);
      if (model.scaled()) val /= model.rowScale(i);
      pinf_reg = std::max(pinf_reg, val);
    }
  }
  if (Rp.size() == static_cast<size_t>(model.n())) {
    for (Int i = 0; i < model.n(); ++i) {
      double val = std::abs(Rp[i] * delta.x[i]);
      if (model.scaled()) val /= model.colScale(i);
      dinf_reg = std::max(dinf_reg, val);
    }
  }
  pinf_reg /= (1.0 + model.normUnscaledRhs());
  dinf_reg /= (1.0 + model.normUnscaledObj());
}

void Iterate::residual1234() {
  Clock clock;

  // res1
  res.r1 = model.b();
  model.A().alphaProductPlusY(-1.0, x, res.r1);

  // res2
  for (Int i = 0; i < model.n(); ++i) {
    if (model.hasLb(i))
      res.r2[i] = model.lb(i) - x[i] + xl[i];
    else
      res.r2[i] = 0.0;
  }

  // res3
  for (Int i = 0; i < model.n(); ++i) {
    if (model.hasUb(i))
      res.r3[i] = model.ub(i) - x[i] - xu[i];
    else
      res.r3[i] = 0.0;
  }

  // res4
  res.r4 = model.c();
  model.A().alphaProductPlusY(-1.0, y, res.r4, true);
  for (Int i = 0; i < model.n(); ++i) {
    if (model.hasLb(i)) res.r4[i] -= zl[i];
    if (model.hasUb(i)) res.r4[i] += zu[i];
  }
  if (model.qp()) model.Q().alphaProductPlusY(1.0, x, res.r4);

  info.times[kResidualsTime] += clock.stop();
}
void Iterate::residual56(double sigma) {
  Clock clock;

  for (Int i = 0; i < model.n(); ++i) {
    // res5
    if (model.hasLb(i))
      res.r5[i] = sigma * mu - xl[i] * zl[i];
    else
      res.r5[i] = 0.0;

    // res6
    if (model.hasUb(i))
      res.r6[i] = sigma * mu - xu[i] * zu[i];
    else
      res.r6[i] = 0.0;
  }

  info.times[kResidualsTime] += clock.stop();
}

std::vector<double> Iterate::residual7(const Residuals& r) const {
  std::vector<double> res7(r.r4);
  for (Int i = 0; i < model.n(); ++i) {
    if (model.hasLb(i)) res7[i] -= ((r.r5[i] + zl[i] * r.r2[i]) / xl[i]);
    if (model.hasUb(i)) res7[i] += ((r.r6[i] - zu[i] * r.r3[i]) / xu[i]);
  }
  return res7;
}
std::vector<double> Iterate::residual8(const Residuals& r,
                                       const std::vector<double>& res7) const {
  std::vector<double> res8(r.r1);
  std::vector<double> temp(res7);

  // temp = (Theta^-1+Rp+Q)^-1 * res7
  for (Int i = 0; i < model.n(); ++i) {
    double denom = scaling[i] + controls.regP(i);
    if (model.qp()) denom += model.Q().diag(i);
    temp[i] /= denom;
  }

  // res8 += A * temp
  model.A().alphaProductPlusY(1.0, temp, res8);

  return res8;
}

void Iterate::clearIter() {
  x.assign(model.n(), 0.0);
  xl.assign(model.n(), 0.0);
  xu.assign(model.n(), 0.0);
  y.assign(model.m(), 0.0);
  zl.assign(model.n(), 0.0);
  zu.assign(model.n(), 0.0);
}
void Iterate::clearRes() {
  res.r1.assign(model.m(), 0.0);
  res.r2.assign(model.n(), 0.0);
  res.r3.assign(model.n(), 0.0);
  res.r4.assign(model.n(), 0.0);
  res.r5.assign(model.n(), 0.0);
  res.r6.assign(model.n(), 0.0);
}
void Iterate::clearDir() { delta.clear(); }
void Iterate::clearIres() {
  ires.r1.assign(model.m(), 0.0);
  ires.r2.assign(model.n(), 0.0);
  ires.r3.assign(model.n(), 0.0);
  ires.r4.assign(model.n(), 0.0);
  ires.r5.assign(model.n(), 0.0);
  ires.r6.assign(model.n(), 0.0);
  iabs.r1.assign(model.m(), 0.0);
  iabs.r2.assign(model.n(), 0.0);
  iabs.r3.assign(model.n(), 0.0);
  iabs.r4.assign(model.n(), 0.0);
  iabs.r5.assign(model.n(), 0.0);
  iabs.r6.assign(model.n(), 0.0);
}

void Iterate::dropToComplementarity(std::vector<double>& x_cmp,
                                    std::vector<double>& y_cmp,
                                    std::vector<double>& z_cmp) const {
  x_cmp.assign(model.n(), 0.0);
  z_cmp.assign(model.n(), 0.0);
  y_cmp = y;

  for (Int j = 0; j < model.n(); ++j) {
    // value of x_[j] within bounds
    double xj = std::max(x[j], model.lb(j));
    xj = std::min(xj, model.ub(j));

    // FIXED VARIABLE
    if (model.lb(j) == model.ub(j)) {
      x_cmp[j] = model.lb(j);
      z_cmp[j] = zl[j] - zu[j];
    }

    // BOTH BOUNDS FINITE
    else if (model.hasLb(j) && model.hasUb(j)) {
      if (zl[j] * xu[j] >= zu[j] * xl[j]) {
        // xlj/zlj <= xuj/zuj
        // Primal lower is smaller than primal upper, wrt respective duals
        if (zl[j] >= xl[j]) {
          // drop x to lower bound, set z positive
          x_cmp[j] = model.lb(j);
          z_cmp[j] = std::max(0.0, zl[j] - zu[j]);
        } else {
          // drop z to zero, set x within bounds
          x_cmp[j] = xj;
          z_cmp[j] = 0.0;
        }
      } else {
        // xuj/zuj < xlj/zlj
        // Primal upper is smaller than primal lower, wrt respective duals
        if (zu[j] >= xu[j]) {
          // drop x to upper bound, set z negative
          x_cmp[j] = model.ub(j);
          z_cmp[j] = std::min(0.0, zl[j] - zu[j]);
        } else {
          // drop z to zero, set x within bounds
          x_cmp[j] = xj;
          z_cmp[j] = 0.0;
        }
      }
    }

    // LOWER BOUND FINITE
    else if (model.hasLb(j)) {
      if (zl[j] >= xl[j]) {
        // drop x to lower bound, set z positive
        x_cmp[j] = model.lb(j);
        z_cmp[j] = std::max(0.0, zl[j] - zu[j]);
      } else {
        // drop z to zero, set x within bounds
        x_cmp[j] = xj;
        z_cmp[j] = 0.0;
      }
    }

    // UPPER BOUND FINITE
    else if (model.hasUb(j)) {
      if (zu[j] >= xu[j]) {
        // drop x to upper bound, set z negative
        x_cmp[j] = model.ub(j);
        z_cmp[j] = std::min(0.0, zl[j] - zu[j]);
      } else {
        // drop z to zero, set x within bounds
        x_cmp[j] = xj;
        z_cmp[j] = 0.0;
      }
    }

    // NO BOUNDS
    else {
      x_cmp[j] = xj;
      z_cmp[j] = 0.0;
    }
  }
}

double Iterate::infeasAfterDropping() const {
  // Compute estimate of residuals after dropping to complementarity (taken from
  // ipx).

  double pinf_max = 0.0;
  double dinf_max = 0.0;

  for (Int j = 0; j < model.n(); ++j) {
    double xdrop = 0.0;
    double zdrop = 0.0;

    if (model.hasLb(j) && model.hasUb(j)) {
      // BOTH BOUNDS FINITE
      if (zl[j] * xu[j] >= zu[j] * xl[j]) {
        if (zl[j] >= xl[j])
          xdrop = x[j] - model.lb(j);
        else
          zdrop = zl[j] - zu[j];
      } else {
        if (zu[j] >= xu[j])
          xdrop = x[j] - model.ub(j);
        else
          zdrop = zl[j] - zu[j];
      }
    }

    // LOWER BOUND FINITE
    else if (model.hasLb(j)) {
      if (zl[j] >= xl[j])
        xdrop = x[j] - model.lb(j);
      else {
        // zu[j] is zero
        zdrop = zl[j];
      }
    }

    // UPPER BOUND FINITE
    else if (model.hasUb(j)) {
      if (zu[j] >= xu[j])
        xdrop = x[j] - model.ub(j);
      else {
        // zl[j] is zero
        zdrop = -zu[j];
      }
    }

    // largest entry in column j of A
    double Amax = 0.0;
    for (Int el = model.A().start_[j]; el < model.A().start_[j + 1]; ++el)
      Amax = std::max(Amax, std::abs(model.A().value_[el]));

    pinf_max = std::max(pinf_max, std::abs(xdrop) * Amax);
    dinf_max = std::max(dinf_max, std::abs(zdrop));
  }

  pinf_max /= (1.0 + model.normScaledRhs());
  dinf_max /= (1.0 + model.normScaledObj());

  return std::max(pinf_max, dinf_max);
}

void Iterate::finalResiduals() const {
  // If ipx has been used, the information is already available, otherwise,
  // compute it.

  if (!info.ipx_used) {
    info.p_obj = pobj;
    info.d_obj = dobj;
    info.pd_gap = pdgap;

    double& pinf = info.p_res_abs;
    for (Int i = 0; i < model.m(); ++i) {
      double val = std::abs(res.r1[i]);
      if (model.scaled()) val /= model.rowScale(i);
      pinf = std::max(pinf, val);
    }
    for (Int i = 0; i < model.n(); ++i) {
      double val = std::abs(res.r2[i]);
      if (model.scaled()) val *= model.colScale(i);
      pinf = std::max(pinf, val);

      val = std::abs(res.r3[i]);
      if (model.scaled()) val *= model.colScale(i);
      pinf = std::max(pinf, val);
    }
    info.p_res_rel = pinf / (1.0 + model.normUnscaledRhs());

    double& dinf = info.d_res_abs;
    for (Int i = 0; i < model.n(); ++i) {
      double val = std::abs(res.r4[i]);
      if (model.scaled()) val /= model.colScale(i);
      dinf = std::max(dinf, val);
    }
    info.d_res_rel = dinf / (1.0 + model.normUnscaledObj());

  } else {
    info.p_res_abs = info.ipx_info.abs_presidual;
    info.p_res_rel = info.ipx_info.rel_presidual;
    info.d_res_abs = info.ipx_info.abs_dresidual;
    info.d_res_rel = info.ipx_info.rel_dresidual;
    info.p_obj = info.ipx_info.pobjval;
    info.d_obj = info.ipx_info.dobjval;
    info.pd_gap = std::abs(info.ipx_info.rel_objgap);
  }
}

void Iterate::residuals6x6(const NewtonDir& d, bool compute_abs) {
  const std::vector<double>& dx = d.x;
  const std::vector<double>& dy = d.y;
  const std::vector<double>& dxl = d.xl;
  const std::vector<double>& dxu = d.xu;
  const std::vector<double>& dzl = d.zl;
  const std::vector<double>& dzu = d.zu;
  const Int m = model.m();
  const Int n = model.n();
  assert((Int)Rp.size() == n && (Int)Rd.size() == m);

  // res1,2,3,4,5,6 contain the rhs of the linear system

  // ires1 = res1 - A * dx - Rd * dy
  // iabs1 = |A| * |dx| + |Rd| * |dy|
  // ires4 = res4 - A^T * dy - dzl + dzu + Q * dx + Rp * dx
  // iabs4 = |A^T| * |dy| + |dzl| + |dzu| + |Q| * |dx| + |Rp| * |dx|
  // A is accessed column-wise, so that A * dx and A^T * dy are computed with
  // a single pass over A. The loops over A and Q are duplicated, to avoid
  // checking compute_abs in the inner loops.

  const HighsSparseMatrix& A = model.A();
  assert(A.isColwise());

  for (Int i = 0; i < m; ++i) ires.r1[i] = res.r1[i] - Rd[i] * dy[i];

  if (compute_abs) {
    for (Int i = 0; i < m; ++i) iabs.r1[i] = std::abs(Rd[i]) * std::abs(dy[i]);

    for (Int col = 0; col < n; ++col) {
      const double dx_col = dx[col];
      const double abs_dx_col = std::abs(dx_col);
      double prod = 0.0;
      double abs_prod = 0.0;
      for (Int el = A.start_[col]; el < A.start_[col + 1]; ++el) {
        const Int row = A.index_[el];
        const double val = A.value_[el];
        const double abs_val = std::abs(val);
        ires.r1[row] -= val * dx_col;
        iabs.r1[row] += abs_val * abs_dx_col;
        prod += val * dy[row];
        abs_prod += abs_val * std::abs(dy[row]);
      }
      ires.r4[col] = res.r4[col] - prod;
      iabs.r4[col] = abs_prod;
    }
  } else {
    for (Int col = 0; col < n; ++col) {
      const double dx_col = dx[col];
      double prod = 0.0;
      for (Int el = A.start_[col]; el < A.start_[col + 1]; ++el) {
        const Int row = A.index_[el];
        const double val = A.value_[el];
        ires.r1[row] -= val * dx_col;
        prod += val * dy[row];
      }
      ires.r4[col] = res.r4[col] - prod;
    }
  }

  for (Int i = 0; i < n; ++i) {
    if (model.hasLb(i)) ires.r4[i] -= dzl[i];
    if (model.hasUb(i)) ires.r4[i] += dzu[i];
    ires.r4[i] += Rp[i] * dx[i];

    if (compute_abs) {
      if (model.hasLb(i)) iabs.r4[i] += std::abs(dzl[i]);
      if (model.hasUb(i)) iabs.r4[i] += std::abs(dzu[i]);
      iabs.r4[i] += std::abs(Rp[i]) * std::abs(dx[i]);
    }
  }

  if (model.qp()) {
    // Q is stored as lower triangle
    const HighsHessian& Q = model.Q();
    assert(Q.format_ == HessianFormat::kTriangular);
    if (compute_abs) {
      for (Int col = 0; col < n; ++col) {
        for (Int el = Q.start_[col]; el < Q.start_[col + 1]; ++el) {
          const Int row = Q.index_[el];
          const double val = Q.value_[el];
          const double abs_val = std::abs(val);
          ires.r4[row] += val * dx[col];
          iabs.r4[row] += abs_val * std::abs(dx[col]);
          if (row != col) {
            ires.r4[col] += val * dx[row];
            iabs.r4[col] += abs_val * std::abs(dx[row]);
          }
        }
      }
    } else {
      for (Int col = 0; col < n; ++col) {
        for (Int el = Q.start_[col]; el < Q.start_[col + 1]; ++el) {
          const Int row = Q.index_[el];
          const double val = Q.value_[el];
          ires.r4[row] += val * dx[col];
          if (row != col) ires.r4[col] += val * dx[row];
        }
      }
    }
  }

  // ires2 = res2 - dx + dxl
  // iabs2 = |dx| + |dxl|
  for (Int i = 0; i < n; ++i) {
    if (model.hasLb(i)) {
      ires.r2[i] = res.r2[i] - dx[i] + dxl[i];
      if (compute_abs) iabs.r2[i] = std::abs(dx[i]) + std::abs(dxl[i]);
    } else {
      ires.r2[i] = 0.0;
      if (compute_abs) iabs.r2[i] = 0.0;
    }
  }

  // ires3 = res3 - dx - dxu
  // iabs3 = |dx| + |dxu|
  for (Int i = 0; i < n; ++i) {
    if (model.hasUb(i)) {
      ires.r3[i] = res.r3[i] - dx[i] - dxu[i];
      if (compute_abs) iabs.r3[i] = std::abs(dx[i]) + std::abs(dxu[i]);
    } else {
      ires.r3[i] = 0.0;
      if (compute_abs) iabs.r3[i] = 0.0;
    }
  }

  // ires5 = res5 - zl * dxl - xl * dzl
  // iabs5 = |zl| * |dxl| + |xl| * |dzl|
  for (Int i = 0; i < n; ++i) {
    if (model.hasLb(i)) {
      ires.r5[i] = res.r5[i] - zl[i] * dxl[i] - xl[i] * dzl[i];
      if (compute_abs)
        iabs.r5[i] = std::abs(zl[i]) * std::abs(dxl[i]) +
                     std::abs(xl[i]) * std::abs(dzl[i]);
    } else {
      ires.r5[i] = 0.0;
      if (compute_abs) iabs.r5[i] = 0.0;
    }
  }

  // ires6 = res6 - zu * dxu - xu * dzu
  // iabs6 = |zu| * |dxu| + |xu| * |dzu|
  for (Int i = 0; i < n; ++i) {
    if (model.hasUb(i)) {
      ires.r6[i] = res.r6[i] - zu[i] * dxu[i] - xu[i] * dzu[i];
      if (compute_abs)
        iabs.r6[i] = std::abs(zu[i]) * std::abs(dxu[i]) +
                     std::abs(xu[i]) * std::abs(dzu[i]);
    } else {
      ires.r6[i] = 0.0;
      if (compute_abs) iabs.r6[i] = 0.0;
    }
  }
}

void Iterate::assertConsistency(Int n, Int m) const {
  assert(static_cast<Int>(x.size()) == n);
  assert(static_cast<Int>(xl.size()) == n);
  assert(static_cast<Int>(xu.size()) == n);
  assert(static_cast<Int>(y.size()) == m);
  assert(static_cast<Int>(zl.size()) == n);
  assert(static_cast<Int>(zu.size()) == n);
}

void Iterate::makeStep(double alpha_primal, double alpha_dual) {
  vectorAdd(x, 1.0, delta.x, alpha_primal);
  vectorAdd(xl, 1.0, delta.xl, alpha_primal);
  vectorAdd(xu, 1.0, delta.xu, alpha_primal);
  vectorAdd(y, 1.0, delta.y, alpha_dual);
  vectorAdd(zl, 1.0, delta.zl, alpha_dual);
  vectorAdd(zu, 1.0, delta.zu, alpha_dual);
}

void Iterate::saveBest(double feas_tol, double opt_tol, Int iter) {
  const double primal_violation = pinf / feas_tol;
  const double dual_violation = dinf / feas_tol;
  // pdgap alone is not reliable: at an infeasible point, pobj - dobj can
  // change sign and pass close to zero while the point is far from optimal.
  // Such a point would be saved as best, even if later iterates are much
  // better. compl_gap is used as well, because it cannot have false minima.
  const double gap_violation = std::max(pdgap, compl_gap) / opt_tol;

  double violation = std::max(primal_violation, dual_violation);
  violation = std::max(violation, gap_violation);

  // Rank by the orders of magnitude of violation. Ties are broken by the
  // largest violation.
  const double violation_magnitude =
      std::log10(std::max(primal_violation, 1.0)) +
      std::log10(std::max(dual_violation, 1.0)) +
      std::log10(std::max(gap_violation, 1.0));

  if (violation_magnitude < best_violation_magnitude ||
      (violation_magnitude == best_violation_magnitude &&
       violation < best_violation)) {
    best_x = x;
    best_xl = xl;
    best_xu = xu;
    best_y = y;
    best_zl = zl;
    best_zu = zu;
    best_violation = violation;
    best_violation_magnitude = violation_magnitude;
    best_iter = iter;
    best_mu = min_mu;
    model.saveBounds();
  }
}

bool Iterate::resetBest(Int iter) {
  // Nothing to reset to if no best iterate has been saved
  if (best_iter < 0 || iter == best_iter) return false;

  x = best_x;
  xl = best_xl;
  xu = best_xu;
  y = best_y;
  zl = best_zl;
  zu = best_zu;
  min_mu = best_mu;
  model.resetBounds();

  computeMu();
  residual1234();
  indicators();

  return true;
}

bool Iterate::swapBest() {
  if (best_iter < 0) return false;

  x.swap(best_x);
  xl.swap(best_xl);
  xu.swap(best_xu);
  y.swap(best_y);
  zl.swap(best_zl);
  zu.swap(best_zu);
  model.swapBounds();

  computeMu();
  residual1234();
  indicators();

  return true;
}

void Iterate::computeInfeasDrop(bool crossover_on, double feas_tol,
                                double opt_tol) {
  const bool feasible_optimal =
      pinf < feas_tol && dinf < feas_tol && pdgap < opt_tol;
  infeas_drop = crossover_on && feasible_optimal ? infeasAfterDropping() : 0.0;
}

}  // namespace hipo