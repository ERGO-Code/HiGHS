// Compile-time switch for the experimental SOS order-only branching: build
// with -DHIGHERS_EXPERIMENTAL_SOS_ORDER_BRANCHING=0 to compile the feature
// out (the runtime option mip_experimental_sos_order_branching then defaults
// to false).
#ifndef HIGHERS_EXPERIMENTAL_SOS_ORDER_BRANCHING
#define HIGHERS_EXPERIMENTAL_SOS_ORDER_BRANCHING 1
#endif

/* HIGHERS_EXPERIMENTAL_SOS_ORDER_BRANCHING — SOS feasibility and order-only
 * branching for HiGHeRS.
 *
 * Contributed to the HiGHS project by Roberto Avanzi <roberto.avanzi@gmail.com>
 *
 * Sources:
 *   - E. M. L. Beale and J. A. Tomlin, "Special facilities in a general
 *     mathematical programming system for non-convex problems using ordered
 *     sets of variables", 1969 — SOS1/SOS2 semantics and branching on
 *     ordered sets.
 *   - E. M. L. Beale and J. J. H. Forrest, "Global optimization using
 *     special ordered sets", Mathematical Programming 10 (1976) 52–69, §3 —
 *     ranking branching candidates by the degradation their repair causes.
 *   - SCIP 11.0.0 (Apache-2.0), src/scip/cons_sos2.c — the nonzero-support
 *     feasibility test (one member, or two adjacent members); read only, no
 *     code taken.
 *
 * The selection rule is inferred from that literature: a violated set's
 * score is the magnitude that must be removed from the LP point to make
 * the set feasible — the simplest degradation measure, before per-member
 * pseudocosts exist (Beale–Forrest's pseudo shadow prices anticipate those;
 * a degradation-weighted product score needs them and is left for later).
 * The SOS score competes with the integer candidates' fractionality
 * min(f, 1-f), and the larger infeasibility branches first.
 *
 * Steps:
 *   1. SOSFeasible: one pass per set (members are sorted by weight at read
 *      time); a member counts as nonzero above the tolerance; SOS1 is
 *      feasible iff at most one member is nonzero, SOS2 iff the nonzero
 *      support is empty, one member, or two adjacent members.
 *   2. selectSOSBranch: one pass per set finds the argmax member m (ties:
 *      first in weight order), the first/last support positions and the
 *      second-largest value; a second pass computes the score, the largest
 *      |x| outside m and its immediate weight neighbours — the part of the
 *      support no single adjacency window can explain. SOS1 branches on
 *      the two largest |x| members; SOS2 on the first and last support
 *      member (violated iff they are not adjacent). The best set by score
 *      wins.
 *   3. The branch is the pairwise zero-fixing x_p = 0 v x_q = 0: every
 *      SOS1-feasible point has at most one nonzero member and every
 *      SOS2-feasible point at most two adjacent ones, so no feasible point
 *      has both p and q nonzero as chosen. Both children are single
 *      upper-bound changes (members are validated to have non-negative
 *      lower bounds at read time).
 */
#ifndef HIGHS_SOS_ORDER_BRANCHING_H_
#define HIGHS_SOS_ORDER_BRANCHING_H_

#include "lp_data/HighsLp.h"

// A chosen SOS branch: fix x_p = 0 in one child, x_q = 0 in the other.
struct HighsSOSBranch {
  HighsInt set = -1;  // index into lp.sos_
  HighsInt p = -1;    // member index (not column) in the sorted set
  HighsInt q = -1;
  double score = 0.0;  // magnitude that must be removed (comparable across sets)
};

// Feasibility of x w.r.t. every SOS set (unscaled values).
bool SOSFeasible(const HighsLp& lp, const std::vector<double>& x, double tol);

// Best violated set for branching; false when every set is satisfied.
bool selectSOSBranch(const HighsLp& lp, const std::vector<double>& x,
                      double tol, HighsSOSBranch& branch);

#endif /* HIGHS_SOS_ORDER_BRANCHING_H_ */
