#include "CliquePool.h"

#include <algorithm>
#include <cassert>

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

  Int id;
  if (!free_[c].empty()) {
    id = free_[c].back();
    free_[c].pop_back();
  } else {
    // allocate first, so that the pool is unchanged if the allocation fails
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
    block.bytes =
        allocateAlignedSize<double>(sizeOfClass(c), kCacheAlignBytes) *
        sizeof(double);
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

void CliquePool::releaseFree() {
  std::lock_guard<std::mutex> lock(mutex_);
  for (std::vector<Int>& ids : free_) {
    for (Int id : ids) {
      Block& block = blocks_[id];
      held_bytes_ -= block.bytes;
      block.alloc.reset();
      block.data = nullptr;
      block.bytes = 0;
      block.size_class = -1;
      released_.push_back(id);
    }
    ids.clear();
  }
}

Int64 CliquePool::liveBytes() const {
  std::lock_guard<std::mutex> lock(mutex_);
  return live_bytes_;
}

Int64 CliquePool::peakBytes() const {
  std::lock_guard<std::mutex> lock(mutex_);
  return peak_bytes_;
}

Int64 CliquePool::heldBytes() const {
  std::lock_guard<std::mutex> lock(mutex_);
  return held_bytes_;
}

void CliquePool::resetPeak() {
  std::lock_guard<std::mutex> lock(mutex_);
  peak_bytes_ = live_bytes_;
}

}  // namespace hipo
