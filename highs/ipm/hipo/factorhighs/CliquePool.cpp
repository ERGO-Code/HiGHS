#include "CliquePool.h"

#include <algorithm>
#include <cassert>

#include "FactorHighsSettings.h"

namespace hipo {

Int CliquePool::classOfSize(Int64 size) {
  if (size <= 4) return 0;

  // k such that size / 2^k is in [4, 8)
  Int k = 0;
  while ((size >> k) >= 8) ++k;

  // The classes of doubling k are the multiples of step = 2^k from 4 * step to
  // 7 * step. size is in [4 * step, 8 * step), so the smallest class that holds
  // it is ceil(size / step) * step = (4 + m) * step, with 0 <= m <= 4; m = 4 is
  // 8 * step, the first class of the next doubling, and 4 * k + m is its class
  // number too.
  const Int64 step = (Int64)1 << k;
  const Int m = (Int)((size + step - 1) / step) - 4;
  return 4 * k + m;
}

CliquePool::Handle CliquePool::take(Int64 size) {
  assert(size > 0);
  const Int c = classOfSize(size);

  std::lock_guard<std::mutex> lock(mutex_);
  if ((Int)free_.size() <= c) free_.resize(c + 1);

  // a free block of class c or, failing that, of a class up to
  // kCliquePoolMaxClassesUp larger
  Int id = -1;
  const Int last_class_to_try =
      std::min(c + kCliquePoolMaxClassesUp, (Int)free_.size() - 1);
  for (Int class_to_try = c; class_to_try <= last_class_to_try && id < 0;
       ++class_to_try) {
    if (!free_[class_to_try].empty()) {
      id = free_[class_to_try].back();
      free_[class_to_try].pop_back();
    }
  }

  if (id < 0) {
    // A new block is needed. Keep the memory held, with the new block, within
    // kCliquePoolMaxHeldRatio times the most memory in use, in the last
    // factorisation or now, by releasing free blocks of other classes. The
    // memory in use changes little between factorisations, so the free blocks
    // that will be needed again are kept, and the others do not pile up.
    const Int64 new_bytes =
        allocateAlignedSize<double>(sizeOfClass(c), kCacheAlignBytes) *
        sizeof(double);
    const Int64 in_use = live_bytes_ + new_bytes;
    const Int64 max_held =
        (Int64)(kCliquePoolMaxHeldRatio * std::max(last_peak_bytes_, in_use));
    releaseFreeAbove(std::max(max_held - in_use, (Int64)0));

    // allocate before taking a slot, so that the pool stays consistent if the
    // allocation fails
    std::unique_ptr<double[]> alloc;
    double* data = allocateAligned(alloc, sizeOfClass(c), kCacheAlignBytes);

    if (!released_.empty()) {
      id = released_.back();
      released_.pop_back();
    } else {
      blocks_.emplace_back();
      id = blocks_.size() - 1;
    }
    Block& block = blocks_[id];
    block.alloc = std::move(alloc);
    block.data = data;
    block.bytes = new_bytes;
    block.size_class = c;
    held_bytes_ += block.bytes;
  }

  Block& block = blocks_[id];
  assert(!block.in_use);
  block.in_use = true;
  live_bytes_ += block.bytes;
  peak_bytes_ = std::max(peak_bytes_, live_bytes_);

  Handle handle;
  handle.id = id;
  handle.data = block.data;
  handle.bytes = block.bytes;
  return handle;
}

void CliquePool::give(Int id) {
  std::lock_guard<std::mutex> lock(mutex_);
  Block& block = blocks_[id];
  assert(block.in_use);
  block.in_use = false;
  live_bytes_ -= block.bytes;
  free_[block.size_class].push_back(id);
}

void CliquePool::releaseFreeAbove(Int64 keep_bytes) {
  // largest classes first, so that few blocks are released
  for (Int c = (Int)free_.size() - 1; c >= 0; --c) {
    std::vector<Int>& ids = free_[c];
    while (!ids.empty() && held_bytes_ - live_bytes_ > keep_bytes) {
      Block& block = blocks_[ids.back()];
      held_bytes_ -= block.bytes;
      block.alloc.reset();
      block.data = nullptr;
      block.bytes = 0;
      block.size_class = -1;
      released_.push_back(ids.back());
      ids.pop_back();
    }
  }
}

void CliquePool::releaseFree() {
  std::lock_guard<std::mutex> lock(mutex_);
  releaseFreeAbove(0);
}

Int64 CliquePool::liveBytes() const {
  std::lock_guard<std::mutex> lock(mutex_);
  return live_bytes_;
}

Int64 CliquePool::peakBytes() const {
  std::lock_guard<std::mutex> lock(mutex_);
  return peak_bytes_;
}

Int64 CliquePool::heldBytes() const { return held_bytes_.load(); }

void CliquePool::resetPeak() {
  std::lock_guard<std::mutex> lock(mutex_);
  last_peak_bytes_ = peak_bytes_;
  peak_bytes_ = live_bytes_;
}

}  // namespace hipo
