#include "DataCollector.h"

#include <cassert>
#include <chrono>
#include <string>
#include <vector>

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

#if HIPO_TIMING_LEVEL >= 1

struct Line {
  TimeItems item;
  const char* name;
};

// thread time of the orderings and of the symbolic analyses, which may run
// concurrently
const std::vector<Line> kAnalyseLines = {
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

const std::vector<Line> kFactoriseLines = {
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

const std::vector<Line> kSolveLines = {
    {kTimeSolvePermute, "Permute"},
    {kTimeSolveDense, "Dense"},
    {kTimeSolveSparse, "Sparse"},
    {kTimeSolveSwap, "Swaps"},
    {kTimeSolveOther, "Other work"},
    {kTimeSolveWaitTree, "Wait for tree tasks"},
};

#if HIPO_TIMING_LEVEL >= 2
const std::vector<Line> kBlasLines = {
    {kTimeBlas_gemv, "gemv"},
    {kTimeBlas_trsv, "trsv"},
    {kTimeBlas_trsm, "trsm"},
    {kTimeBlas_gemm, "gemm"},
};
#endif

void printPhase(std::stringstream& log_stream, const char* name,
                const std::vector<Line>& lines,
                const std::vector<double>& times, Int threads,
                Int wall_item = -1, const std::vector<Int>* calls = nullptr) {
  double counted = 0.0;
  for (const Line& line : lines) counted += times[line.item];
  const bool wall = wall_item >= 0;
  const double total = wall ? threads * times[wall_item] : counted;

  log_stream << "----------------------------------------------------\n";
  log_stream << textline(name) << "    " << fix(total, 8, 4);
  if (wall) log_stream << " (" << threads << " threads)";
  log_stream << '\n';

  auto print_line = [&](const char* line_name, double time) {
    log_stream << "    " << textline(line_name) << fix(time, 8, 4) << " ("
               << fix(total > 0 ? time / total * 100 : 0.0, 4, 1) << "%)";
  };
  for (const Line& line : lines) {
    print_line(line.name, times[line.item]);
    if (calls)
      log_stream << " in " << integer((*calls)[line.item - kTimeBlasStart], 10)
                 << " calls";
    log_stream << '\n';
  }
  if (wall) {
    print_line("Idle", total - counted);
    log_stream << '\n';
  }
}

#endif

void DataCollector::printTimes(const Logger& logger) const {
#if HIPO_TIMING_LEVEL >= 1
  std::vector<double> times(kTimeSize, 0.0);
  std::vector<Int> blas_calls(kBlasItems, 0);
  for (const Slot& slot : slots_) {
    for (Int i = 0; i < kTimeSize; ++i) times[i] += slot.times[i];
    for (Int i = 0; i < kBlasItems; ++i) blas_calls[i] += slot.blas_calls[i];
  }
  const Int threads = slots_.size();

  std::stringstream log_stream;
  printPhase(log_stream, "Analyse thread time", kAnalyseLines, times, threads);
  printPhase(log_stream, "Factorise thread time", kFactoriseLines, times,
             threads, kTimeFactoriseWall);
  printPhase(log_stream, "Solve thread time", kSolveLines, times, threads,
             kTimeSolveWall);
#if HIPO_TIMING_LEVEL >= 2
  printPhase(log_stream, "BLAS thread time", kBlasLines, times, threads, -1,
             &blas_calls);
#endif
  log_stream << "----------------------------------------------------\n";

  logger.print("%s", log_stream.str().c_str());
#endif
}

}  // namespace hipo