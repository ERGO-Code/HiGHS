#ifndef FACTORHIGHS_CLIQUE_POOL_H
#define FACTORHIGHS_CLIQUE_POOL_H

#include <atomic>
#include <memory>
#include <mutex>
#include <vector>

#include "ipm/hipo/auxiliary/AlignedMemory.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

// Memory for the large cliques of the parallel tree. Freed blocks are kept and
// reused by later cliques of the same or a slightly smaller size class, also in
// later factorisations, instead of being returned to the system. The memory
// held is kept within a multiple of the most memory in use, in the last
// factorisation or now. Blocks start on a kCacheAlignBytes boundary. Any thread
// can take and give back blocks.
class CliquePool {
 public:
  struct Handle {
    Int id = -1;
    double* data = nullptr;
    Int64 bytes = 0;
  };

  Handle take(Int64 size);
  void give(Int id);

  void releaseFree();

  Int64 liveBytes() const;
  Int64 peakBytes() const;
  Int64 heldBytes() const;
  void resetPeak();

 private:
  struct Block {
    std::unique_ptr<double[]> alloc;
    double* data = nullptr;
    Int64 bytes = 0;
    Int size_class = -1;
    bool in_use = false;
  };

  // Size classes, in entries: class c = 4 * k + m, with 0 <= m < 4, holds
  // (4 + m) * 2^k entries, i.e. 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, ...
  // Each doubling is split into 4 equal steps, so a block is at most 1.25 times
  // the size asked for, and at most 20% of it is unused.
  static Int64 sizeOfClass(Int c) {
    const Int k = c / 4;
    const Int m = c % 4;
    return (Int64)(4 + m) << k;
  }

  // smallest class that holds size entries
  static Int classOfSize(Int64 size);

  // release free blocks, largest first, until they hold at most keep_bytes;
  // mutex_ must be locked
  void releaseFreeAbove(Int64 keep_bytes);

  // All blocks, indexed by id; the ids of the free blocks of each class; the
  // ids whose block was released by releaseFree, to be used again. They are
  // only accessed under mutex_.
  std::vector<Block> blocks_{};
  std::vector<std::vector<Int>> free_{};
  std::vector<Int> released_{};

  Int64 live_bytes_ = 0;
  Int64 peak_bytes_ = 0;
  // most memory in use in the last factorisation, i.e. up to resetPeak
  Int64 last_peak_bytes_ = 0;
  std::atomic<Int64> held_bytes_{0};

  mutable std::mutex mutex_;
};

}  // namespace hipo

#endif
