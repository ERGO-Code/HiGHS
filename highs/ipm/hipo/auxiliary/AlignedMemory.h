#ifndef HIPO_ALIGNED_MEMORY_H
#define HIPO_ALIGNED_MEMORY_H

#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <new>
#include <utility>

#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

// Cache-line alignment of the memory of the operands of BLAS kernels. BLAS
// kernels may round differently depending on the alignment of their operands,
// so a fixed alignment keeps the results independent of where the memory is.
// The alignment also affects the speed of BLAS: 128 bytes is the largest cache
// line of common machines, and a smaller alignment made the dense kernels
// measurably slower.
const std::size_t kCacheAlignBytes = 128;

// Uninitialised memory for capacity entries of T, starting on a
// kCacheAlignBytes boundary. new T[] is aligned at least to a T, so it
// allocates kCacheAlignBytes / sizeof(T) - 1 extra entries, and the first
// boundary is among them. Moving the buffer keeps the address of the entries.
template <typename T>
class AlignedBuffer {
  static_assert(kCacheAlignBytes % sizeof(T) == 0,
                "AlignedBuffer type must divide the alignment");
  static const Int64 kExtraEntries = kCacheAlignBytes / sizeof(T) - 1;

  std::unique_ptr<T[]> alloc_{};
  T* data_ = nullptr;
  Int64 capacity_ = 0;

 public:
  AlignedBuffer() = default;
  AlignedBuffer(AlignedBuffer&& other) noexcept { *this = std::move(other); }
  AlignedBuffer& operator=(AlignedBuffer&& other) noexcept {
    if (this == &other) return *this;
    alloc_ = std::move(other.alloc_);
    data_ = other.data_;
    capacity_ = other.capacity_;
    other.data_ = nullptr;
    other.capacity_ = 0;
    return *this;
  }

  // memory held by a buffer of capacity entries, in bytes
  static Int64 bytesFor(Int64 capacity) {
    return capacity > 0 ? (capacity + kExtraEntries) * (Int64)sizeof(T) : 0;
  }

  // Replace the memory with room for capacity entries. The old memory is freed
  // first, so that the buffer is empty if the allocation throws.
  void reset(Int64 capacity) {
    release();
    if (capacity <= 0) return;
    const Int64 alloc_size = capacity + kExtraEntries;
    // with a 32-bit size_t, a larger size would be truncated by new
    if (static_cast<std::uint64_t>(alloc_size) >
        std::numeric_limits<std::size_t>::max() / sizeof(T))
      throw std::bad_alloc();
    alloc_.reset(new T[alloc_size]);

    // std::align moves ptr to the first boundary with room for capacity
    // entries after it
    void* ptr = alloc_.get();
    std::size_t space = alloc_size * sizeof(T);
    std::align(kCacheAlignBytes, capacity * sizeof(T), ptr, space);
    data_ = static_cast<T*>(ptr);
    capacity_ = capacity;
  }

  void release() {
    alloc_.reset();
    data_ = nullptr;
    capacity_ = 0;
  }

  T* data() { return data_; }
  const T* data() const { return data_; }
  Int64 capacity() const { return capacity_; }
  Int64 heldBytes() const { return bytesFor(capacity_); }
};

}  // namespace hipo

#endif
