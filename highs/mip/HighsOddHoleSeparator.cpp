/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "mip/HighsOddHoleSeparator.h"

#include <functional>
#include <vector>

#include "mip/HighsMipSolverData.h"
#include "mip/HighsTransformedLp.h"

void HighsOddHoleSeparator::separateLpSolution(HighsLpRelaxation& lpRelaxation,
                                               HighsLpAggregator&,
                                               HighsTransformedLp& transLp,
                                               HighsCutPool& cutpool) {
  const HighsMipSolver& mipsolver = lpRelaxation.getMipSolver();
  HighsMipSolverData& data = *mipsolver.mipdata_;
  // Bound the extra work to the first two separation rounds at the main root.
  if (mipsolver.submip || data.num_nodes != 0 || getNumCalls() > 2) return;

  const HighsDomain& globaldom = transLp.getGlobaldom();
  const double feastol = data.feastol;

  // Restrict the search to fractional binaries to bound the size of
  // the conflict matrix and its complement.
  constexpr HighsInt maxVertices = 256;
  std::vector<HighsInt> cols;
  for (const auto& entry : lpRelaxation.getFractionalIntegers()) {
    if (!globaldom.isBinary(entry.first)) continue;
    cols.push_back(entry.first);
    if (cols.size() == maxVertices) break;
  }
  const HighsInt n = static_cast<HighsInt>(cols.size());
  if (n < 5) return;
  const auto& sol = lpRelaxation.getSolution().col_value;
  const auto& table = data.cliquetable;
  std::vector<std::vector<HighsBool>> conflict(n, std::vector<HighsBool>(n));
  int64_t queries = 0;
  for (HighsInt i = 0; i < n; ++i) {
    for (HighsInt j = 0; j < i; ++j) {
      conflict[i][j] = conflict[j][i] =
          table.haveCommonClique(queries, {cols[i], 1}, {cols[j], 1});
      if (queries > 100000) return;
    }
  }

  // Search induced paths in both graphs. A hole of length 2k+1 has
  // stability number k. Its complement has stability number two.
  for (bool complement : {false, true}) {
    auto adjacent = [&](HighsInt i, HighsInt j) {
      return (conflict[i][j] != 0) != complement;
    };
    HighsInt remaining = 100000;
    HighsInt added = 0;
    std::vector<HighsInt> path;
    std::function<void()> extend = [&]() {
      const HighsInt start = path.front();
      for (HighsInt v = start + 1; v < n; ++v) {
        if (remaining == 0 || added == 20) return;
        --remaining;
        if (v == path.back() || !adjacent(path.back(), v)) continue;
        // Reject repeated vertices and chords to internal path vertices.
        bool chord = false;
        for (size_t i = 1; i + 1 < path.size(); ++i) {
          if (path[i] == v || adjacent(path[i], v)) {
            chord = true;
            break;
          }
        }
        if (chord) continue;
        const HighsInt len = static_cast<HighsInt>(path.size()) + 1;
        if (len > 2 && adjacent(start, v)) {
          // The start is the smallest vertex. Keep one orientation.
          if (len < 5 || len % 2 == 0 || path[1] > v) continue;
          const double rhs = complement ? 2 : len / 2;
          double activity = sol[cols[v]];
          for (HighsInt u : path) activity += sol[cols[u]];
          if (activity <= rhs + feastol) continue;
          std::vector<HighsInt> indices{cols[v]};
          for (HighsInt u : path) indices.push_back(cols[u]);
          std::vector<double> values(len, 1.0);
          if (cutpool.addCut(mipsolver, indices.data(), values.data(), len, rhs,
                             true) >= 0)
            ++added;
        } else if (len < 11) {
          path.push_back(v);
          extend();
          path.pop_back();
        }
      }
    };
    for (HighsInt start = 0; start + 4 < n && remaining > 0; ++start) {
      path.assign(1, start);
      extend();
    }
  }
}
