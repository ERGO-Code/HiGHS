#include "DataCollector.h"

#include <cassert>
#include <chrono>

#include "FactorHighsSettings.h"
#include "ipm/hipo/auxiliary/Logger.h"
#include "parallel/HighsParallel.h"

namespace hipo {

void DataCollector::init() {
#if HIPO_TIMING_LEVEL > 0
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
#if HIPO_TIMING_LEVEL > 0
  Slot& slot = thisSlot();
  slot.times[i] += t;
#if HIPO_TIMING_LEVEL >= 3
  if (i >= kTimeBlasStart && i <= kTimeBlasEnd)
    ++slot.blas_calls[i - kTimeBlasStart];
#endif
#endif
}

#if HIPO_TIMING_LEVEL >= 2
static double secondsNow() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}
#endif

void DataCollector::beginScope(TimeItems i) {
#if HIPO_TIMING_LEVEL >= 2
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
#if HIPO_TIMING_LEVEL >= 2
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

  log_stream << "----------------------------------------------------\n";
  log_stream << "Analyse time            \t" << fix(times[kTimeAnalyse], 8, 4)
             << '\n';

#if HIPO_TIMING_LEVEL >= 2

  log_stream << "\tTree:                   "
             << fix(times[kTimeAnalyseTree], 8, 4) << " ("
             << fix(times[kTimeAnalyseTree] / times[kTimeAnalyse] * 100, 4, 1)
             << "%)\n";
  log_stream << "\tCounts:                 "
             << fix(times[kTimeAnalyseCount], 8, 4) << " ("
             << fix(times[kTimeAnalyseCount] / times[kTimeAnalyse] * 100, 4, 1)
             << "%)\n";
  log_stream << "\tSupernodes:             " << fix(times[kTimeAnalyseSn], 8, 4)
             << " ("
             << fix(times[kTimeAnalyseSn] / times[kTimeAnalyse] * 100, 4, 1)
             << "%)\n";
  log_stream << "\tReorder:                "
             << fix(times[kTimeAnalyseReorder], 8, 4) << " ("
             << fix(times[kTimeAnalyseReorder] / times[kTimeAnalyse] * 100, 4,
                    1)
             << "%)\n";
  log_stream << "\tSn sparsity pattern:    "
             << fix(times[kTimeAnalysePattern], 8, 4) << " ("
             << fix(times[kTimeAnalysePattern] / times[kTimeAnalyse] * 100, 4,
                    1)
             << "%)\n";
  log_stream << "\tRelative indices:       "
             << fix(times[kTimeAnalyseRelInd], 8, 4) << " ("
             << fix(times[kTimeAnalyseRelInd] / times[kTimeAnalyse] * 100, 4, 1)
             << "%)\n";
#endif

  log_stream << "----------------------------------------------------\n";
  log_stream << "Factorise time          \t" << fix(times[kTimeFactorise], 8, 4)
             << "\n";

#if HIPO_TIMING_LEVEL >= 2
  {
    // thread time by category, as a share of threads x wall time; the time of
    // the threads in no category is idle
    struct Line {
      TimeItems item;
      const char* name;
    };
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
    const double threads = slots_.size();
    const double total = threads * times[kTimeFactorise];
    log_stream << "\tThreads " << integer(slots_.size(), 0) << ", thread time "
               << fix(total, 0, 4) << '\n';
    double counted = 0.0;
    for (const Line& line : lines) {
      counted += times[line.item];
      log_stream << "\t" << textline(line.name) << fix(times[line.item], 8, 4)
                 << " (" << fix(times[line.item] / total * 100, 4, 1) << "%)\n";
    }
    log_stream << "\t" << textline("Idle") << fix(total - counted, 8, 4) << " ("
               << fix((total - counted) / total * 100, 4, 1) << "%)\n";
  }
#endif

  log_stream << "----------------------------------------------------\n";
  log_stream << "Solve time              \t" << fix(times[kTimeSolve], 8, 4)
             << "\n";

#if HIPO_TIMING_LEVEL >= 2
  log_stream << "\tPrepare solve:          "
             << fix(times[kTimeSolvePrepare], 8, 4) << " ("
             << fix(times[kTimeSolvePrepare] / times[kTimeSolve] * 100, 4, 1)
             << "%)\n";
  log_stream << "\tSolve:                  "
             << fix(times[kTimeSolveSolve], 8, 4) << " ("
             << fix(times[kTimeSolveSolve] / times[kTimeSolve] * 100, 4, 1)
             << "%)\n";
  log_stream << "\t\tdense:          "
             << fix(times[kTimeSolveSolve_dense], 8, 4) << "\n";
  log_stream << "\t\tsparse:         "
             << fix(times[kTimeSolveSolve_sparse], 8, 4) << "\n";
  log_stream << "\t\tswap:           " << fix(times[kTimeSolveSolve_swap], 8, 4)
             << "\n";
#endif
  log_stream << "----------------------------------------------------\n";

#if HIPO_TIMING_LEVEL >= 3

  double total_blas_time = times[kTimeBlas_gemv] + times[kTimeBlas_trsv] +
                           times[kTimeBlas_trsm] + times[kTimeBlas_gemm];

  log_stream << "BLAS time               \t" << fix(total_blas_time, 8, 4)
             << '\n';
  log_stream << "\tgemv:           \t" << fix(times[kTimeBlas_gemv], 8, 4)
             << " (" << fix(times[kTimeBlas_gemv] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_gemv - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\ttrsv:           \t" << fix(times[kTimeBlas_trsv], 8, 4)
             << " (" << fix(times[kTimeBlas_trsv] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_trsv - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\ttrsm:           \t" << fix(times[kTimeBlas_trsm], 8, 4)
             << " (" << fix(times[kTimeBlas_trsm] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_trsm - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\tgemm:           \t" << fix(times[kTimeBlas_gemm], 8, 4)
             << " (" << fix(times[kTimeBlas_gemm] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_gemm - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "----------------------------------------------------\n";
#endif

  logger.print("%s", log_stream.str().c_str());
#endif
}

}  // namespace hipo