/* HIGHERS_EXPERIMENTAL_SOS_ORDER_BRANCHING for HiGHeRS — see
 * mip/HighsSOSOrderBranching.h for sources and steps.
 *
 * Contributed to the HiGHS project by Roberto Avanzi <roberto.avanzi@gmail.com>
 */
#include "mip/HighsSOSOrderBranching.h"

#include <cmath>

namespace {
// |x_member| divided by the member's upper bound, so scores live on the same
// scale as fractionality; an infinite (or non-positive) bound leaves the raw
// magnitude (shortcut: unbounded SOS members are rare, they only over-weight
// their set, never break correctness).
double normValue(const HighsLp& lp, HighsInt set, HighsInt member,
                 const std::vector<double>& x) {
  const HighsLp::HighsSOSMember& mem = lp.sos_[set].members[member];
  const double ub = lp.col_upper_[mem.col];
  const double v = std::fabs(x[mem.col]);
  if (!std::isfinite(ub) || ub <= 0.0) return v;
  return v / ub;
}
}  // namespace

bool SOSFeasible(const HighsLp& lp, const std::vector<double>& x, double tol) {
  for (const HighsLp::HighsSOS& set : lp.sos_) {
    const HighsInt n = static_cast<HighsInt>(set.members.size());
    HighsInt first = -1;
    HighsInt last = -1;
    HighsInt cnt = 0;
    for (HighsInt k = 0; k < n; ++k) {
      if (std::fabs(x[set.members[k].col]) > tol) {
        if (first < 0) first = k;
        last = k;
        ++cnt;
      }
    }
    if (set.type == 1) {
      if (cnt > 1) return false;
    } else {
      // SOS2: at most two nonzero members, and they must be adjacent
      if (cnt > 2 || (cnt == 2 && last - first > 1)) return false;
    }
  }
  return true;
}

bool selectSOSBranch(const HighsLp& lp, const std::vector<double>& x,
                     double tol, HighsSOSBranch& branch) {
  bool found = false;
  for (HighsInt s = 0; s < static_cast<HighsInt>(lp.sos_.size()); ++s) {
    const HighsLp::HighsSOS& set = lp.sos_[s];
    const HighsInt n = static_cast<HighsInt>(set.members.size());
    HighsInt m = -1;          // argmax |x|, ties: first in weight order
    double best = 0.0;
    double second = 0.0;      // second-largest |x|
    HighsInt secondpos = -1;
    HighsInt first = -1;      // first/last support member
    HighsInt last = -1;
    HighsInt cnt = 0;
    for (HighsInt k = 0; k < n; ++k) {
      const double v = std::fabs(x[set.members[k].col]);
      if (v > best) {
        second = best;
        secondpos = m;
        best = v;
        m = k;
      } else if (v > second) {
        second = v;
        secondpos = k;
      }
      if (v > tol) {
        if (first < 0) first = k;
        last = k;
        ++cnt;
      }
    }
    const bool sos1 = set.type == 1;
    bool violated;
    HighsInt p;
    HighsInt q;
    if (sos1) {
      violated = cnt >= 2;
      p = m;
      q = secondpos;
    } else {
      violated = cnt > 2 || (cnt == 2 && last - first > 1);
      p = first;
      q = last;
    }
    if (!violated) continue;
    // Score: the magnitude that must be removed, normalized by the member's
    // upper bound so it is comparable with an integer candidate's
    // fractionality min(f, 1-f) (shortcut: a degradation-weighted product
    // score as in Beale–Forrest (1976) §3 needs SOS pseudocosts; upgrade
    // then)
    double score;
    if (sos1) {
      score = std::min(normValue(lp, s, p, x), normValue(lp, s, q, x));
    } else {
      double raw = 0.0;
      HighsInt rawpos = -1;
      for (HighsInt k = 0; k < n; ++k) {
        if (k < m - 1 || k > m + 1) {
          const double v = std::fabs(x[set.members[k].col]);
          if (v > raw) {
            raw = v;
            rawpos = k;
          }
        }
      }
      score = rawpos >= 0 ? normValue(lp, s, rawpos, x) : 0.0;
    }
    if (!found || score > branch.score) {
      branch.set = s;
      branch.p = p;
      branch.q = q;
      branch.score = score;
      found = true;
    }
  }
  return found;
}
