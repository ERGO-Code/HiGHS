#include "DataCollector.h"

#include <cassert>
#include <chrono>
#include <string>

#include "FactorHighsSettings.h"
#include "ipm/hipo/auxiliary/Logger.h"
#include "parallel/HighsParallel.h"

namespace hipo {

void DataCollector::init() {
#if HIPO_TIMING_LEVEL >= 1
  // Without a task executor, everything runs on the calling thread.
  HighsSplitDeque* deque = HighsTaskExecutor::getThisWorkerDeque();
  const Int threads = deque ? deque->getNumWorkers() : 1;
  if ((Int)slots_.size() < threads) slots_.resize(threads);
#endif
}

DataCollector::Slot& DataCollector::thisSlot() {
  HighsSplitDeque* deque = HighsTaskExecutor::getThisWorkerDeque();
  const Int thread = deque ? deque->getOwnerId() : 0;
  assert(thread < (Int)slots_.size());
  return slots_[thread];
}

void DataCollector::sumTime(TimeItems i, double t) {
#if HIPO_TIMING_LEVEL >= 1
  Slot& slot = thisSlot();
  slot.times[i] += t;
#if HIPO_TIMING_LEVEL >= 2
  if (i >= kTimeBlasStart && i <= kTimeBlasEnd)
    ++slot.blas_calls[i - kTimeBlasStart];
#endif
#endif
}

#if HIPO_TIMING_LEVEL >= 1
static double secondsNow() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}
#endif

void DataCollector::beginScope(TimeItems i) {
#if HIPO_TIMING_LEVEL >= 1
  Slot& slot = thisSlot();
  const double t = secondsNow();
  if (slot.depth > 0 && slot.depth <= kMaxScopes)
    slot.times[slot.scopes[slot.depth - 1]] += t - slot.last;
  slot.last = t;
  assert(slot.depth < kMaxScopes);
  if (slot.depth < kMaxScopes) slot.scopes[slot.depth] = i;
  ++slot.depth;
#else
  (void)i;
#endif
}

void DataCollector::endScope() {
#if HIPO_TIMING_LEVEL >= 1
  Slot& slot = thisSlot();
  const double t = secondsNow();
  assert(slot.depth > 0);
  if (slot.depth <= kMaxScopes)
    slot.times[slot.scopes[slot.depth - 1]] += t - slot.last;
  slot.last = t;
  --slot.depth;
#endif
}

void DataCollector::printTimes(const Logger& logger) const {
#if HIPO_TIMING_LEVEL >= 1

  std::vector<double> times(kTimeSize, 0.0);
  std::vector<Int> blas_calls(kBlasItems, 0);
  for (const Slot& slot : slots_) {
    for (Int i = 0; i < kTimeSize; ++i) times[i] += slot.times[i];
    for (Int i = 0; i < kBlasItems; ++i) blas_calls[i] += slot.blas_calls[i];
  }

  std::stringstream log_stream;

  // a phase: its total, then its lines with their share of the total, with
  // all the times in one column
  struct Line {
    TimeItems item;
    const char* name;
  };
  auto print_total = [&](const char* name, double total,
                         const std::string& note = "") {
    log_stream << "----------------------------------------------------\n";
    log_stream << textline(name) << "    " << fix(total, 8, 4) << note << '\n';
  };
  auto print_line = [&](const char* name, double time, double total,
                        const std::string& note = "") {
    log_stream << "    " << textline(name) << fix(time, 8, 4) << " ("
               << fix(time / total * 100, 4, 1) << "%)" << note << '\n';
  };

  {
    // thread time of the orderings and of the symbolic analyses, which may run
    // concurrently
    const Line lines[] = {
        {kTimeAnalyseAmd, "Ordering AMD"},
        {kTimeAnalyseMetis, "Ordering METIS"},
        {kTimeAnalyseRcm, "Ordering RCM"},
        {kTimeAnalyseSetup, "Setup"},
        {kTimeAnalyseTree, "Tree"},
        {kTimeAnalyseCount, "Counts"},
        {kTimeAnalyseSn, "Supernodes"},
        {kTimeAnalyseReorder, "Reorder"},
        {kTimeAnalysePattern, "Sn sparsity pattern"},
        {kTimeAnalyseRelInd, "Relative indices"},
        {kTimeAnalyseOther, "Other"},
    };
    double total = 0.0;
    for (const Line& line : lines) total += times[line.item];
    print_total("Analyse thread time", total);
    for (const Line& line : lines)
      print_line(line.name, times[line.item], total);
  }

  {
    // thread time by category, as a share of threads x wall time; the time of
    // the threads in no category is idle
    const Line lines[] = {
        {kTimeFactorisePrepare, "Prepare"},
        {kTimeFactoriseAssembleOriginal, "Assemble original"},
        {kTimeFactoriseAssembleChildrenFrontal, "Assemble children in F"},
        {kTimeFactoriseAssembleChildrenClique, "Assemble children in C"},
        {kTimeFactoriseDiagonal, "Diagonal blocks"},
        {kTimeFactoriseRowSolve, "Solve rows"},
        {kTimeFactoriseUpdateFrontal, "Update frontal"},
        {kTimeFactoriseUpdateSchur, "Update Schur"},
        {kTimeFactoriseOther, "Other work"},
        {kTimeFactoriseWaitTree, "Wait for tree tasks"},
        {kTimeFactoriseWaitNode, "Wait for front tasks"},
    };
    const double total = slots_.size() * times[kTimeFactoriseWall];
    print_total("Factorise thread time", total,
                " (" + std::to_string(slots_.size()) + " threads)");
    double counted = 0.0;
    for (const Line& line : lines) {
      counted += times[line.item];
      print_line(line.name, times[line.item], total);
    }
    print_line("Idle", total - counted, total);
  }

  {
    // as for the factorisation
    const Line lines[] = {
        {kTimeSolvePermute, "Permute"},
        {kTimeSolveDense, "Dense"},
        {kTimeSolveSparse, "Sparse"},
        {kTimeSolveSwap, "Swaps"},
        {kTimeSolveOther, "Other work"},
        {kTimeSolveWaitTree, "Wait for tree tasks"},
    };
    const double total = slots_.size() * times[kTimeSolveWall];
    print_total("Solve thread time", total,
                " (" + std::to_string(slots_.size()) + " threads)");
    double counted = 0.0;
    for (const Line& line : lines) {
      counted += times[line.item];
      print_line(line.name, times[line.item], total);
    }
    print_line("Idle", total - counted, total);
  }

#if HIPO_TIMING_LEVEL >= 2
  {
    const Line lines[] = {
        {kTimeBlas_gemv, "gemv"},
        {kTimeBlas_trsv, "trsv"},
        {kTimeBlas_trsm, "trsm"},
        {kTimeBlas_gemm, "gemm"},
    };
    double total = 0.0;
    for (const Line& line : lines) total += times[line.item];
    print_total("BLAS thread time", total);
    for (const Line& line : lines) {
      const Int calls = blas_calls[line.item - kTimeBlasStart];
      print_line(line.name, times[line.item], total,
                 " in " + integer(calls, 10) + " calls");
    }
  }
#endif
  log_stream << "----------------------------------------------------\n";

  logger.print("%s", log_stream.str().c_str());
#endif
}

}  // namespace hipo