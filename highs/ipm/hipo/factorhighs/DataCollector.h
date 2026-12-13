#ifndef FACTORHIGHS_DATA_COLLECTOR_H
#define FACTORHIGHS_DATA_COLLECTOR_H

#include <vector>

#include "Timing.h"
#include "ipm/hipo/auxiliary/AlignedMemory.h"
#include "ipm/hipo/auxiliary/IntConfig.h"
#include "ipm/hipo/auxiliary/Logger.h"
#include "parallel/HighsParallel.h"

namespace hipo {

// DataCollector collects times and numbers of BLAS calls during analyse,
// factorise and solve, for debugging. They are collected only if
// HIPO_TIMING_LEVEL >= 1 at compile time; otherwise the functions are empty and
// there is no performance hit. Each thread sums into its own slot, without
// locks; the slots are added up when printing.

class DataCollector {
  static const Int kBlasItems = kTimeBlasEnd - kTimeBlasStart + 1;

  // most nested time scopes of a thread that are tracked
  static const Int kMaxScopes = 1024;

  // Times and BLAS calls of one thread, and its open time scopes, innermost
  // last, with the time of the last scope event. The padding keeps the slots
  // of different threads on different cache lines.
  struct Slot {
    double times[kTimeSize]{};
    Int blas_calls[kBlasItems]{};
#if HIPO_TIMING_LEVEL >= 1
    TimeItems scopes[kMaxScopes];
    Int depth = 0;
    double last = 0.0;
#endif
    char padding[kCacheAlignBytes];
  };

  // one slot per thread of the task executor
  std::vector<Slot> slots_{};

  Slot& thisSlot();

 public:
  DataCollector() { init(); }

  // Make a slot for each thread; call when no thread is collecting. Analyses
  // may run concurrently, so only factorise calls it.
  void init();

  void sumTime(TimeItems i, double t);

  // Open and close a time scope of category i on the calling thread: the time
  // until the next scope event goes to the innermost open scope. Use
  // HIPO_TIME_SCOPE, or HIPO_TIME_BEGIN and HIPO_TIME_END.
  void beginScope(TimeItems i);
  void endScope();

  void printTimes(const Logger& logger) const;
};

#if HIPO_TIMING_LEVEL >= 1
class TimeScope {
  DataCollector& data_;

 public:
  TimeScope(DataCollector& data, TimeItems i) : data_{data} {
    data_.beginScope(i);
  }
  ~TimeScope() { data_.endScope(); }
  TimeScope(const TimeScope&) = delete;
  TimeScope& operator=(const TimeScope&) = delete;
};
#endif

// Time scopes, for the thread time of the factorisation by category. Below
// TIMING_LEVEL 1 they expand to nothing.
// - HIPO_TIME_SCOPE(data, item) opens a scope until the end of the block.
// - HIPO_TIME_BEGIN(data, item) and HIPO_TIME_END(data) open and close one,
//   where a block does not fit; every path must close it.
#define HIPO_TIME_CONCAT_(a, b) a##b
#define HIPO_TIME_CONCAT(a, b) HIPO_TIME_CONCAT_(a, b)
#if HIPO_TIMING_LEVEL >= 1
#define HIPO_TIME_SCOPE(data, item) \
  hipo::TimeScope HIPO_TIME_CONCAT(hipo_time_scope_, __LINE__)((data), (item))
#define HIPO_TIME_BEGIN(data, item) (data).beginScope(item)
#define HIPO_TIME_END(data) (data).endScope()
#else
// reference data, so that a member used only for timing is not unused
#define HIPO_TIME_SCOPE(data, item) (void)(data)
#define HIPO_TIME_BEGIN(data, item) (void)(data)
#define HIPO_TIME_END(data) (void)(data)
#endif

// Parallel loop calling f(list[i]), split as in highs::parallel::for_each, so
// that ~log(list.size()) tasks are pending. The final wait of the calling
// thread is timed as wait_item.
template <typename F>
void timedForEach(const std::vector<Int>& list, DataCollector& data,
                  TimeItems wait_item, F&& f) {
  auto body = [&](HighsInt start, HighsInt end) {
    for (HighsInt i = start; i < end; ++i) f(list[i]);
  };
  HighsInt start = 0;
  HighsInt end = (HighsInt)list.size();
  highs::parallel::TaskGroup tg;
  while (end - start > 1) {
    const HighsInt split = (start + end) >> 1;
    tg.spawn(
        [split, end, &body]() { highs::parallel::for_each(split, end, body); });
    end = split;
  }
  body(start, end);
  (void)wait_item;
  HIPO_TIME_SCOPE(data, wait_item);
  tg.taskWait();
}

}  // namespace hipo

#endif