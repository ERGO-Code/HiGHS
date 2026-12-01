#ifndef FACTORHIGHS_DATA_COLLECTOR_H
#define FACTORHIGHS_DATA_COLLECTOR_H

#include <vector>

#include "Timing.h"
#include "ipm/hipo/auxiliary/AlignedMemory.h"
#include "ipm/hipo/auxiliary/IntConfig.h"
#include "ipm/hipo/auxiliary/Logger.h"

namespace hipo {

// DataCollector collects times and numbers of BLAS calls during analyse,
// factorise and solve, for debugging. They are collected only if
// HIPO_TIMING_LEVEL > 0 at compile time; otherwise the functions are empty and
// there is no performance hit. Each thread sums into its own slot, without
// locks; the slots are added up when printing.

class DataCollector {
  static const Int kBlasItems = kTimeBlasEnd - kTimeBlasStart + 1;

  // Times and BLAS calls of one thread. The padding keeps the slots of
  // different threads on different cache lines.
  struct Slot {
    double times[kTimeSize]{};
    Int blas_calls[kBlasItems]{};
    char padding[kCacheAlignBytes];
  };

  // one slot per thread of the task executor
  std::vector<Slot> slots_{};

 public:
  DataCollector() { init(); }

  // Make a slot for each thread; call when no thread is collecting. Analyses
  // may run concurrently, so only factorise calls it.
  void init();

  void sumTime(TimeItems i, double t);
  void printTimes(const Logger& logger) const;
};

}  // namespace hipo

#endif