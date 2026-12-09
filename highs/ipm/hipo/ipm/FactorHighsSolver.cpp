#include "FactorHighsSolver.h"

#include <limits>
#include <new>

#include "HighsExternalApi.h"
#include "Status.h"
#include "ipm/hipo/auxiliary/Auxiliary.h"
#include "ipm/hipo/auxiliary/Logger.h"
#include "ipm/hipo/factorhighs/ReturnValues.h"
#include "parallel/HighsParallel.h"
#include "util/HighsAvailableMemory.h"
#include "util/stringutil.h"

namespace hipo {

FactorHighsSolver::FactorHighsSolver(KktMatrix& kkt, Options& options,
                                     const Model& model,
                                     const SolverControls& controls, Info& info,
                                     Iterate& it, const Logger& logger,
                                     const Control& control)
    : FH_{},
      FH_analyse_NE_{},
      kkt_{kkt},
      controls_{controls},
      info_{info},
      history_{it.history},
      it_{it},
      logger_{logger},
      model_{model},
      options_{options},
      control_{control} {
  FH_.setBlockSize(options.block_size);
  FH_.setLogger(&logger);
  // Stop the ordering and factorisation if the time limit is reached. Only the
  // time limit is checked, since the callback may run on a worker thread and
  // must not throw.
  FH_.setStopCallback(
      [](void* data) -> int {
        return static_cast<FactorHighsSolver*>(data)
            ->control_.timeLimitReached();
      },
      this);

  // This is used only to analyse NE, because it needs a different callback to
  // stop the orderings
  FH_analyse_NE_.setBlockSize(options.block_size);
  FH_analyse_NE_.setLogger(&logger);
  FH_analyse_NE_.setStopCallback(
      [](void* data) -> int {
        return static_cast<FactorHighsSolver*>(data)->orderingStopped(true);
      },
      this);
}

void FactorHighsSolver::printAnalyseFailure(const char* message) const {
  if (control_.timeLimitReached())
    logger_.printw("%s", message);
  else
    logger_.printe("%s", message);
}

bool FactorHighsSolver::NEoverLimit() const {
  // NE cannot be chosen if its matrix has at least as many nonzeros as the
  // limit set by AS. Only the analyse of NE calls this, after the NE structure
  // is built.
  return kkt_.NE_ready &&
         kkt_.ptrNE.back() >= kkt_.NE_nz_limit.load(std::memory_order_relaxed);
}

bool FactorHighsSolver::orderingStopped(bool NE) const {
  return control_.timeLimitReached() || (NE && NEoverLimit());
}

void FactorHighsSolver::clear() { valid_ = false; }

// =========================================================================
// Analyse phase
// =========================================================================

Int FactorHighsSolver::analyseAS(Symbolic& S) {
  // Perform analyse phase of augmented system and return symbolic factorisation
  // in object S and the status.

  if (!kkt_.AS_ready) return kErrorAnalyse;

  const Int m = model_.A().num_row_;
  const Int n = model_.A().num_col_;

  std::vector<Int> pivot_signs(n + m, -1);
  for (Int i = 0; i < m; ++i) pivot_signs[n + i] = 1;

  logger_.printInfo("Performing AS analyse phase\n");

  Clock clock;
  Int status = chooseOrdering(kkt_.rowsAS, kkt_.ptrAS, pivot_signs, S,
                              ordering_AS_, "AS");
  info_.times[kAnalyseTime_AS] += clock.stop();

  return status;
}

Int FactorHighsSolver::analyseNE(Symbolic& S) {
  // Perform analyse phase of normal equations and return symbolic factorisation
  // in object S and the status. Structure of the matrix must be already
  // computed.

  if (!kkt_.NE_ready) return kErrorAnalyse;

  std::vector<Int> pivot_signs(model_.A().num_row_, 1);

  logger_.printInfo("Performing NE analyse phase\n");

  Clock clock;
  Int status = chooseOrdering(kkt_.rowsNE, kkt_.ptrNE, pivot_signs, S,
                              ordering_NE_, "NE");
  info_.times[kAnalyseTime_NE] += clock.stop();

  return status;
}

// =========================================================================
// Factorise phase
// =========================================================================

Int FactorHighsSolver::factorise(const Int* rows, const Int* ptr,
                                 const double* vals) {
  // the factorisation may use what the rest of HiPO leaves of the limit
  FH_.setMemoryLimit(options_.memory_limit - baseBytes());

  Int status = FH_.factorise(kkt_.S, kkt_.n(), kkt_.nz(), rows, ptr, vals);

  // If the factorisation ran out of memory with parallel tree, retry with
  // serial tree, for the rest of the solve. Release all memory that is kept
  // only to be reused, to lower the peak. With serial tree, there is nothing
  // to retry.
  if (status == kRetOutOfMemory &&
      options_.getParallel(ParallelTechnique::kTree)) {
    logger_.printw(
        "HiPO memory limit reached: switching to memory-saving "
        "factorisation\n");
    options_.setParallel(ParallelTechnique::kTree, ParallelType::kOff);
    FH_.setParallel(false, options_.getParallel(ParallelTechnique::kNode));
    FH_.releaseReusableMemory();

    status = FH_.factorise(kkt_.S, kkt_.n(), kkt_.nz(), rows, ptr, vals);
  }

  if (status == kRetOutOfMemory) {
    // Stop as when the memory is predicted not to fit before factorising, so
    // that the caller handles both in the same way
    logger_.printw("HiPO serial factorisation exceeds the memory limit\n");
    throw HighsMemoryLimitReached();
  }

  return status;
}

Int FactorHighsSolver::factorAS(const std::vector<double>& scaling) {
  assert(!this->valid_);
  if (!kkt_.isAS()) return kErrorFactorise;

  kkt_.buildASvalues(scaling);

  // set static regularisation, since it may have changed
  std::vector<double> static_reg;
  kkt_.staticReg(static_reg);
  FH_.setRegularisationEntries(static_reg.data(),
                               static_cast<Int>(static_reg.size()));

  Clock clock;
  if (factorise(kkt_.rowsAS.data(), kkt_.ptrAS.data(), kkt_.valAS.data()))
    return kErrorFactorise;
  info_.times[kFactoriseTime] += clock.stop();
  info_.factor_number++;

  this->valid_ = true;
  return kOk;
}

Int FactorHighsSolver::factorNE(const std::vector<double>& scaling) {
  assert(!this->valid_);
  if (!kkt_.isNE()) return kErrorFactorise;

  kkt_.buildNEvalues(scaling);

  // set static regularisation, since it may have changed
  std::vector<double> static_reg;
  kkt_.staticReg(static_reg);
  FH_.setRegularisationEntries(static_reg.data(),
                               static_cast<Int>(static_reg.size()));

  Clock clock;
  if (factorise(kkt_.rowsNE.data(), kkt_.ptrNE.data(), kkt_.valNE.data()))
    return kErrorFactorise;
  info_.times[kFactoriseTime] += clock.stop();
  info_.factor_number++;

  this->valid_ = true;
  return kOk;
}

// =========================================================================
// Solve phase
// =========================================================================

Int FactorHighsSolver::solveAS(const std::vector<double>& rhs_x,
                               const std::vector<double>& rhs_y,
                               std::vector<double>& lhs_x,
                               std::vector<double>& lhs_y) {
  assert(this->valid_);
  assert(kkt_.isAS());

  Int n = rhs_x.size();

  Clock clock;
  as_buffer_.resize(rhs_x.size() + rhs_y.size());
  std::copy(rhs_x.begin(), rhs_x.end(), as_buffer_.begin());
  std::copy(rhs_y.begin(), rhs_y.end(), as_buffer_.begin() + n);
  info_.times[kInsertSplitTime] += clock.stop();

  clock.start();
  if (FH_.solve(as_buffer_.data())) return kErrorSolve;
  info_.times[kSolveTime] += clock.stop();
  info_.solve_number++;

  history_.back().num_solves++;

  clock.start();
  lhs_x.assign(as_buffer_.begin(), as_buffer_.begin() + n);
  lhs_y.assign(as_buffer_.begin() + n, as_buffer_.end());
  info_.times[kInsertSplitTime] += clock.stop();

  return kOk;
}

Int FactorHighsSolver::solveNE(const std::vector<double>& rhs,
                               std::vector<double>& lhs) {
  assert(this->valid_);
  assert(kkt_.isNE());

  lhs = rhs;

  Clock clock;
  if (FH_.solve(lhs.data())) return kErrorSolve;
  info_.times[kSolveTime] += clock.stop();
  info_.solve_number++;

  history_.back().num_solves++;

  return kOk;
}

// =========================================================================
// Automatic selections
// =========================================================================

Int FactorHighsSolver::setup() {
  if (kkt_.S.empty()) {
    Clock clock;
    setParallelBeforeSymbolic();
    if (Int status = setNla()) return status;
    setParallelAfterSymbolic();
    printParallel();
    info_.times[kAnalyseTime] += clock.stop();

    if (!options_.timeless_log) {
      std::stringstream log_stream;
      log_stream << textline("Analyse time:")
                 << fix(info_.times[kAnalyseTime], 0, 2) << '\n';
      logger_.print(log_stream.str().c_str());
    }

    kkt_.S.print(logger_, logger_.debug(1));

    logger_.print("\n");
  }

  return kOk;
}

void FactorHighsSolver::checkMemory() {
  const double bytes_per_GB = 1024.0 * 1024.0 * 1024.0;

  // The serial factorisation is the least memory that the factorisation can
  // use, so stop now if even that, with the rest of the memory of HiPO, is
  // above the limit set by the user
  const double estimate = kkt_.S.memoryEstimate();
  const double base = baseBytes();
  if (base + estimate > options_.memory_limit) {
    logger_.printw(
        "HiPO requires an estimated %.1f GB, above the memory limit of %.1f "
        "GB\n",
        (base + estimate) / bytes_per_GB, options_.memory_limit / bytes_per_GB);
    throw HighsPredictedOutOfMemory();
  }

  // The rest applies only if HiPO is limited to the available memory
  if (!options_.limit_to_available_memory) return;

  // The serial factorisation must also fit in the available memory
  if (estimate < kMemoryCheckMinBytes && !availableMemoryBytesSetForTesting())
    return;
  const double available = availableMemoryBytes();
  if (available < 0) return;
  if (estimate > available) {
    logger_.printw(
        "HiPO requires an estimated %.1f GB but %.1f GB is "
        "available\n",
        estimate / bytes_per_GB, available / bytes_per_GB);
    // Allocation can succeed and the process still be killed when the memory
    // is used, so stop now. The caller handles this like any failed allocation
    throw HighsPredictedOutOfMemory();
  }

  // A parallel tree may need more memory than the estimate, which can only be
  // measured during the factorisation, so the available memory also limits
  // the factorisation, which then switches to serial tree or stops if needed.
  // The memory already held by HiPO is not available any more, so it is added
  // to make the limit cover all of HiPO, as the one set by the user. It is
  // stored in the options, so that a later multifrontal solver uses it too.
  options_.memory_limit = std::min(options_.memory_limit, base + available);
}

Int FactorHighsSolver::chooseNla() {
  Symbolic symb_NE{};
  Symbolic symb_AS{};
  bool failure_NE = false;
  bool failure_AS = false;
  bool overflow_NE = false;
  bool overflow_AS = false;
  bool interrupted_NE = false;
  bool skipped_NE = false;
  bool skipped_AS = false;

  const bool AS_possible = true;
  const bool NE_possible = !model_.nonSeparableQp();

  const bool expect_AS_much_cheaper =
      model_.nzNElb() > model_.nzAS() * kSkipSystemNzBoundsRatio;
  const bool expect_NE_much_cheaper =
      model_.nzAS() > model_.nzNEub() * kSkipSystemNzBoundsRatio;

  // NE is cheap whatever its sparsity, while AS orderings may be slow
  const double m = model_.m();
  const bool expect_NE_cheap =
      m * m * m / 3 <= kSkipASDenseNEFlops && model_.nzAS() >= kSkipASMinNzAS;

  const bool skip_AS =
      NE_possible && (expect_NE_much_cheaper || expect_NE_cheap);
  const bool skip_NE = AS_possible && expect_AS_much_cheaper;

  bool allow_skip_AS = true;
  bool allow_skip_NE = true;

  auto run_analyse_NE = [&]() {
    if (!NE_possible || (skip_NE && allow_skip_NE)) {
      failure_NE = true;
      skipped_NE = true;
      logger_.printInfo("NE skipped\n");
      return;
    }

    Int status = kkt_.buildNEstructure();
    if (status) {
      failure_NE = true;
      // The build also stops when the nonzeros reach the limit set by AS,
      // with the same status as an overflow
      const bool limit_set =
          kkt_.NE_nz_limit.load(std::memory_order_relaxed) < kHighsIInf;
      if (status == kErrorOverflow && limit_set) {
        interrupted_NE = true;
      } else if (status == kErrorOverflow) {
        logger_.printInfo("Integer overflow forming NE matrix\n");
        overflow_NE = true;
      }
      return;
    }

    status = analyseNE(symb_NE);
    if (status) {
      failure_NE = true;
      if (NEoverLimit())
        interrupted_NE = true;
      else if (status == kErrorOverflow)
        overflow_NE = true;
    }
  };

  auto run_analyse_AS = [&]() {
    if (!AS_possible || (skip_AS && allow_skip_AS)) {
      failure_AS = true;
      skipped_AS = true;
      logger_.printInfo("AS skipped\n");
    } else {
      Int AS_status = kkt_.buildASstructure();
      if (!AS_status) AS_status = analyseAS(symb_AS);
      if (AS_status) failure_AS = true;
      if (AS_status == kErrorOverflow) {
        logger_.printInfo("Integer overflow forming AS matrix\n");
        overflow_AS = true;
      }

      // If NE has more nonzeros than the factor of AS, then it's likely that AS
      // will be preferred, so NE is stopped and not used.
      Int64 NE_nz_limit = symb_AS.nz() * kSystemSymbNzMult;
      if (failure_AS || NE_nz_limit > kHighsIInf) NE_nz_limit = kHighsIInf;
      kkt_.NE_nz_limit.store(NE_nz_limit, std::memory_order_relaxed);
    }
  };

  // In parallel, run the analyse of AS and of NE. When AS finishes, it sets a
  // limit on the nonzeros of the NE matrix, which stops the NE structure and
  // orderings if NE is above it.
  if (options_.getParallel(ParallelTechnique::kAnalyse)) {
    highs::parallel::TaskGroup tg;
    tg.spawn([&]() { run_analyse_AS(); });
    tg.spawn([&]() { run_analyse_NE(); });
    tg.taskWait();
  } else {
    run_analyse_AS();
    run_analyse_NE();
  }

  // if NE was skipped but AS failed, use NE
  if (skip_NE && failure_AS) {
    allow_skip_NE = false;
    failure_NE = false;
    skipped_NE = false;
    run_analyse_NE();
  }

  // if AS was skipped but NE failed, use AS
  if (skip_AS && failure_NE) {
    allow_skip_AS = false;
    failure_AS = false;
    skipped_AS = false;
    run_analyse_AS();
  }

  // NE may finish before AS sets the limit; it is not used if it is above the
  // limit anyway, so that the choice does not depend on timing
  if (!failure_NE && NEoverLimit()) {
    failure_NE = true;
    interrupted_NE = true;
  }
  if (interrupted_NE) logger_.printInfo("NE interrupted\n");

  Int status = kOk;

  std::stringstream log_stream;

  if (failure_NE && !failure_AS) {
    options_.nla = kHipoAugmentedString;
    log_stream << textline("Newton system:") << "AS preferred (NE "
               << (skipped_NE ? "skipped" : "failed") << ")\n";
  } else if (failure_AS && !failure_NE) {
    options_.nla = kHipoNormalEqString;
    log_stream << textline("Newton system:") << "NE preferred (AS "
               << (skipped_AS ? "skipped" : "failed") << ")\n";
  } else if (failure_AS && failure_NE) {
    if (overflow_AS && overflow_NE)
      status = kErrorOverflow;
    else
      status = kErrorAnalyse;

    printAnalyseFailure("Both NE and AS failed analyse phase\n");
  } else {
    // Total number of operations, given by dense flops and sparse indexing
    // operations, weighted with an empirical factor
    double ops_NE = symb_NE.flops() + symb_NE.spops() * kSystemSpopsWeight;
    double ops_AS = symb_AS.flops() + symb_AS.spops() * kSystemSpopsWeight;

    double sn_size_NE = (double)symb_NE.size() / symb_NE.sn();
    double sn_size_AS = (double)symb_AS.size() / symb_AS.sn();

    double ratio_ops = ops_NE / ops_AS;
    double ratio_sn = sn_size_AS / sn_size_NE;

    bool NE_much_more_expensive = ratio_ops > kSystemRatioOpsThresh;
    bool AS_not_too_expensive = ratio_ops > 1.0 / kSystemRatioOpsThresh;
    bool sn_AS_larger_than_NE = ratio_sn > kSystemRatioSnThresh;

    bool choose_AS = NE_much_more_expensive ||
                     (sn_AS_larger_than_NE && AS_not_too_expensive);

    // Use the other system if only that one fits in the memory limit
    const double base = baseBytes();
    const bool NE_fits = base - kkt_.ASbytes() + symb_NE.heldBytes() +
                             symb_NE.memoryEstimate() <=
                         options_.memory_limit;
    const bool AS_fits = base - kkt_.NEbytes() + symb_AS.heldBytes() +
                             symb_AS.memoryEstimate() <=
                         options_.memory_limit;
    const bool memory_switch =
        choose_AS ? (!AS_fits && NE_fits) : (!NE_fits && AS_fits);
    if (memory_switch) choose_AS = !choose_AS;

    options_.nla = choose_AS ? kHipoAugmentedString : kHipoNormalEqString;
    log_stream << textline("Newton system:")
               << (choose_AS ? "AS preferred" : "NE preferred")
               << (memory_switch ? " (memory)" : "") << '\n';
  }

  logger_.print(log_stream.str().c_str());

  if (status == kOk) {
    if (options_.nla == kHipoAugmentedString) {
      kkt_.S = std::move(symb_AS);
      kkt_.freeNEmemory();
    } else {
      kkt_.S = std::move(symb_NE);
      kkt_.freeASmemory();
    }
  }

  return status;
}

Int FactorHighsSolver::chooseOrdering(const std::vector<Int>& rows,
                                      const std::vector<Int>& ptr,
                                      const std::vector<Int>& signs,
                                      Symbolic& S, std::string& ordering,
                                      const std::string& nla) {
  // Run analyse phase.
  // - If ordering is "amd", "metis", "rcm" run only the ordering requested.
  // - If ordering is "choose", run "amd", "metis", and choose the best.

  std::vector<std::string> orderings_to_try;
  if (options_.ordering != kHighsChooseString)
    orderings_to_try.push_back(options_.ordering);
  else {
    orderings_to_try.push_back(kHipoAmdString);
    orderings_to_try.push_back(kHipoMetisString);

    // rcm is much worse in general, so no point in trying for now
  }

  const Int k = orderings_to_try.size();

  std::vector<HighsBool> failure(k, false);

  // NE is analysed by its own solver, with its own stop callback
  const bool NE = nla == "NE";
  FHsolver& FH = NE ? FH_analyse_NE_ : FH_;

  // already above the limit set by AS
  if (NE && NEoverLimit()) return kErrorAnalyse;

  // compute full-format matrix without diagonal entries
  std::vector<Int> full_ptr, full_rows;
  if (fullFromLower(ptr.size() - 1, rows.size(), ptr.data(), rows.data(),
                    full_ptr, full_rows)) {
    logger_.printInfo("Integer overflow forming full %s matrix\n", nla.c_str());
    return kErrorOverflow;
  }
  Int n = full_ptr.size() - 1;
  std::vector<Int> perm(n), iperm(n);

  std::vector<std::vector<Int>> permutations(k, std::vector<Int>(n));

  std::vector<Symbolic> symbolics(k, S);

  auto run_ordering_and_analyse = [&](Int i) {
    logger_.printInfo("Running %s for %s\n", orderings_to_try[i].c_str(),
                      nla.c_str());

    if (n > 0) {
      if (orderings_to_try[i] == kHipoMetisString) {
        Int status =
            FH.reorderMetis(n, rows.size(), full_rows.data(), full_ptr.data(),
                            permutations[i].data(), true, options_.random_seed);
        if (status) failure[i] = true;

      } else if (orderings_to_try[i] == kHipoAmdString) {
        Int status =
            FH.reorderAmd(n, rows.size(), full_rows.data(), full_ptr.data(),
                          permutations[i].data(), true);
        if (status) failure[i] = true;

      } else if (orderings_to_try[i] == kHipoRcmString) {
        Int status =
            FH.reorderRcm(n, rows.size(), full_rows.data(), full_ptr.data(),
                          permutations[i].data(), true);
        if (status) failure[i] = true;

      } else {
        assert(1 == 0);
      }
    }

    // NE may have gone over the limit set by AS while the ordering ran
    if (NE && NEoverLimit()) failure[i] = true;

    if (failure[i]) {
      // stopped by the time limit or, for NE, by the limit set by AS
      logger_.printInfo("%s %s for %s\n",
                        orderingStopped(NE) ? "Stopped" : "Error with",
                        orderings_to_try[i].c_str(), nla.c_str());
      return;
    }

    logger_.printInfo("Finished %s for %s\n", orderings_to_try[i].c_str(),
                      nla.c_str());

    failure[i] =
        FH.analyse(symbolics[i], ptr.size() - 1, rows.size(), rows.data(),
                   ptr.data(), signs.data(), permutations[i].data());

    if (failure[i] && logger_.debug(2)) {
      logger_.print("Failed symbolic:");
      symbolics[i].print(logger_, true);
    }
  };

  const bool parallel_ordering =
      nla == "NE" ? options_.getParallel(ParallelTechnique::kOrderNE)
                  : options_.getParallel(ParallelTechnique::kOrderAS);

  if (parallel_ordering) {
    highs::parallel::for_each(
        0, k, [&](Int start, Int end) { run_ordering_and_analyse(start); }, 1);
  } else {
    for (Int i = 0; i < k; ++i) run_ordering_and_analyse(i);
  }

  Int num_success = 0;
  for (bool b : failure) {
    if (!b) ++num_success;
  }

  if (num_success > 0) {
    for (Int i = 0; i < k; ++i) {
      if (!failure[i])
        logger_.printInfo(
            "%20s for %s: %.2e %.2f\n", orderings_to_try[i].c_str(),
            nla.c_str(), symbolics[i].flops(),
            static_cast<double>(symbolics[i].size()) / symbolics[i].sn());
    }

    // Discard the orderings whose memory estimate is above the memory limit
    auto fits = [&](Int i) {
      return symbolics[i].memoryEstimate() <= options_.memory_limit;
    };
    bool any_fits = false;
    for (Int i = 0; i < k; ++i) {
      if (failure[i]) continue;
      if (fits(i))
        any_fits = true;
      else
        logger_.printInfo("%20s for %s: above memory limit\n",
                          orderings_to_try[i].c_str(), nla.c_str());
    }
    auto usable = [&](Int i) { return !failure[i] && (!any_fits || fits(i)); };

    // find the ordering with best flops
    double best_flops = kHighsInf;
    for (Int i = 0; i < k; ++i) {
      if (usable(i) && symbolics[i].flops() < best_flops) {
        best_flops = symbolics[i].flops();
      }
    }

    // find orderings with flops within kOrderingFlopsThresh of the best
    std::vector<Int> consider;
    for (Int i = 0; i < k; ++i) {
      if (usable(i) &&
          symbolics[i].flops() <= kOrderingFlopsThresh * best_flops) {
        consider.push_back(i);
      }
    }

    // among them, find the one with largest supernodes
    double best_sn_size = 0.0;
    Int chosen = -1;
    for (Int i : consider) {
      double sn_avg_size =
          static_cast<double>(symbolics[i].size()) / symbolics[i].sn();
      if (sn_avg_size > best_sn_size) {
        best_sn_size = sn_avg_size;
        chosen = i;
      }
    }

    if (n == 0) chosen = 0;

    assert(chosen >= 0 && chosen < k);

    S = std::move(symbolics[chosen]);
    ordering = orderings_to_try[chosen];
  }

  return num_success > 0 ? kOk : kErrorAnalyse;
}

Int FactorHighsSolver::setNla() {
  std::stringstream log_stream;

  if (options_.nla == kHipoNormalEqString && model_.nonSeparableQp()) {
    logger_.printw("Normal equations not available for non-separable QP\n");
    options_.nla = kHighsChooseString;
  }

  if (options_.nla == kHipoAugmentedString) {
    Int status = kkt_.buildASstructure();
    if (!status) status = analyseAS(kkt_.S);
    if (status == kErrorOverflow) {
      logger_.printe("AS requested, integer overflow\n");
      return kErrorOverflow;
    } else if (status) {
      printAnalyseFailure("AS requested, failed analyse phase\n");
      return kErrorAnalyse;
    }
    log_stream << textline("Newton system:") << "AS requested\n";

  } else if (options_.nla == kHipoNormalEqString) {
    Int status = kkt_.buildNEstructure();
    if (!status) status = analyseNE(kkt_.S);
    if (status == kErrorOverflow) {
      logger_.printe("NE requested, integer overflow\n");
      return kErrorOverflow;
    } else if (status) {
      printAnalyseFailure("NE requested, failed analyse phase\n");
      return kErrorAnalyse;
    }
    log_stream << textline("Newton system:") << "NE requested\n";

  } else if (options_.nla == kHighsChooseString) {
    if (Int status = chooseNla()) return status;

  } else
    assert(1 == 0);

  if (logger_.debug(1))
    log_stream << textline("Ordering:")
               << (options_.nla == kHipoAugmentedString ? ordering_AS_
                                                        : ordering_NE_)
               << '\n';
  logger_.print(log_stream.str().c_str());

  return kOk;
}

void FactorHighsSolver::setParallelBeforeSymbolic() {
  const bool parallel_analyse_default = true;
  options_.chooseParallel(ParallelTechnique::kAnalyse,
                          parallel_analyse_default);

  const bool parallel_order_NE_default = true;
  options_.chooseParallel(ParallelTechnique::kOrderNE,
                          parallel_order_NE_default);

  const bool parallel_order_AS_default = true;
  options_.chooseParallel(ParallelTechnique::kOrderAS,
                          parallel_order_AS_default);

  const bool parallel_metis_default = true;
  options_.chooseParallel(ParallelTechnique::kMetis, parallel_metis_default);
  FH_.setParallelMetis(options_.getParallel(ParallelTechnique::kMetis));
  FH_analyse_NE_.setParallelMetis(
      options_.getParallel(ParallelTechnique::kMetis));

  const double A_nz_per_col = (double)model_.A().numNz() / model_.A().num_col_;
  const double A_nz_per_row = (double)model_.A().numNz() / model_.A().num_row_;
  const bool A_is_dense = A_nz_per_col > kParallelNEnzPerColThresh ||
                          A_nz_per_row > kParallelNEnzPerRowThresh;
  const bool A_is_large = model_.A().num_row_ > kParallelNEsizeThresh ||
                          model_.A().num_col_ > kParallelNEsizeThresh;

  const bool parallel_NE_struct_default = A_is_dense && A_is_large;
  options_.chooseParallel(ParallelTechnique::kNEStruct,
                          parallel_NE_struct_default);

  const bool parallel_NE_values_default = A_is_large;
  options_.chooseParallel(ParallelTechnique::kNEValues,
                          parallel_NE_values_default);
}

void FactorHighsSolver::setParallelAfterSymbolic() {
  // Blas on Apple do not work well with parallel_node. Otherwise, it is
  // active, because it is triggered only if the frontal matrix is large enough
  // anyway.
  const bool parallel_node =
      !is_substring_case(HighsExtras::blas::getInfo()->provider, "apple");

  // parallel_tree is active unless the factorisation is small
  const bool enough_sn = kkt_.S.sn() > kParallelMinNumberSn;
  const bool enough_flops = kkt_.S.flops() > kParallelLargeFlopsThresh;
  const bool parallel_tree = enough_sn && enough_flops;

  options_.chooseParallel(ParallelTechnique::kTree, parallel_tree);
  options_.chooseParallel(ParallelTechnique::kNode, parallel_node);

  // choose parallelism for solve phase
  bool parallel_forward = false;
  bool parallel_backward = false;
  bool parallel_diag = false;
  if (kkt_.S.size() > kParallelSolveMinSize) {
    parallel_diag = true;

    if (kkt_.S.solveTreeSpeedup() > kParallelForwardMinSpeedup)
      parallel_forward = true;

    if (kkt_.S.solveTreeSpeedup() > kParallelBackwardMinSpeedup)
      parallel_backward = true;
  }

  options_.chooseParallel(ParallelTechnique::kForwardSolve, parallel_forward);
  options_.chooseParallel(ParallelTechnique::kBackwardSolve, parallel_backward);
  options_.chooseParallel(ParallelTechnique::kDiagonalSolve, parallel_diag);

  for (Int i = 0; i < static_cast<Int>(ParallelTechnique::kCount); ++i)
    assert(options_.parallel[i] == ParallelType::kOn ||
           options_.parallel[i] == ParallelType::kOff);

  FH_.setParallel(options_.getParallel(ParallelTechnique::kTree),
                  options_.getParallel(ParallelTechnique::kNode));

  FH_.setParallelSolve(options_.getParallel(ParallelTechnique::kForwardSolve),
                       options_.getParallel(ParallelTechnique::kBackwardSolve),
                       options_.getParallel(ParallelTechnique::kDiagonalSolve));
}

void FactorHighsSolver::printParallel() const {
  std::stringstream log_stream;
  log_stream
      << textline("Parallelism:")
      << (options_.getParallel(ParallelTechnique::kAnalyse) ? "A" : "_")
      << (options_.getParallel(ParallelTechnique::kOrderNE) ? "O" : "_")
      << (options_.getParallel(ParallelTechnique::kOrderAS) ? "O" : "_")
      << (options_.getParallel(ParallelTechnique::kMetis) ? "M" : "_") << "|"
      << (options_.getParallel(ParallelTechnique::kNEStruct) ? "S" : "_")
      << (options_.getParallel(ParallelTechnique::kNEValues) ? "V" : "_") << "|"
      << (options_.getParallel(ParallelTechnique::kTree) ? "T" : "_")
      << (options_.getParallel(ParallelTechnique::kNode) ? "N" : "_") << "|"
      << (options_.getParallel(ParallelTechnique::kForwardSolve) ? "F" : "_")
      << (options_.getParallel(ParallelTechnique::kDiagonalSolve) ? "D" : "_")
      << (options_.getParallel(ParallelTechnique::kBackwardSolve) ? "B" : "_")
      << '\n';
  logger_.printInfo(log_stream.str().c_str());
}

// =========================================================================
// Other stuff
// =========================================================================

double FactorHighsSolver::flops() const { return kkt_.S.flops(); }
double FactorHighsSolver::spops() const { return kkt_.S.spops(); }
double FactorHighsSolver::nz() const { return (double)kkt_.S.nz(); }
void FactorHighsSolver::getReg(std::vector<double>& Rp,
                               std::vector<double>& Rd) {
  const Int n = model_.n();
  const Int m = model_.m();

  if (kkt_.isAS()) {
    // FH returns the perturbation added to the diagonal of the augmented
    // system. In the (1,1) block, -(Theta^-1+Q+Rp), this is -Rp.
    std::vector<double> reg(n + m);
    FH_.getRegularisation(reg.data());
    Rp.resize(n);
    Rd.resize(m);
    for (Int i = 0; i < n; ++i) Rp[i] = -reg[i];
    for (Int i = 0; i < m; ++i) Rd[i] = reg[n + i];
  } else {
    assert(kkt_.isNE());
    // Primal regularisation is added to Theta^-1 when forming the normal
    // equations.
    Rp.resize(n);
    for (Int j = 0; j < n; ++j) Rp[j] = controls_.regP(j);
    Rd.resize(m);
    FH_.getRegularisation(Rd.data());
  }
}

Int64 FactorHighsSolver::baseBytes() const {
  return baseMemoryBytes(model_, &it_, &kkt_) + vectorBytes(as_buffer_);
}

Int64 FactorHighsSolver::heldBytes() const {
  return FH_.heldBytes() + vectorBytes(as_buffer_);
}

void FactorHighsSolver::getFactorInfo(FactorInfo& info) {
  const Int n = model_.n();
  const Int m = model_.m();

  FHinfo fh_info;
  FH_.getInfo(fh_info);

  if (kkt_.isAS()) {
    // pivots of the (1,1) block are expected to be negative
    info.Px.resize(n);
    info.Py.resize(m);
    for (Int i = 0; i < n; ++i) info.Px[i] = -fh_info.unreg_pivots[i];
    for (Int i = 0; i < m; ++i) info.Py[i] = fh_info.unreg_pivots[n + i];
  } else {
    assert(kkt_.isNE());
    info.Px.clear();
    info.Py = std::move(fh_info.unreg_pivots);
  }

  info.num_2x2 = fh_info.num_2x2;
  info.num_pos = fh_info.num_pos;
  info.num_neg = fh_info.num_neg;
  info.num_zero = fh_info.num_zero;
}

}  // namespace hipo
