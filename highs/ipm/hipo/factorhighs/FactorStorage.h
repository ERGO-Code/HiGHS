#ifndef FACTORHIGHS_FACTOR_STORAGE_H
#define FACTORHIGHS_FACTOR_STORAGE_H

#include <memory>
#include <vector>

#include "ipm/hipo/auxiliary/AlignedMemory.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

// Columns of the factorisation, stored by supernode in a single buffer:
// supernode sn occupies size(sn) entries from start_[sn]. The buffer is reused
// by later factorisations and grows only when a layout needs more space.
//
// Every supernode starts on a kCacheAlignBytes boundary (see AlignedMemory.h),
// so that the results do not depend on where a supernode lies in the buffer.
class FactorStorage {
  // alignment of each supernode, in entries
  static constexpr Int64 kAlignEntries = kCacheAlignBytes / sizeof(double);

  // smallest multiple of kAlignEntries that is at least n
  static Int64 roundUpToAlignment(Int64 n) {
    return (n + kAlignEntries - 1) / kAlignEntries * kAlignEntries;
  }

  // memory as allocated, and data_, its first kCacheAlignBytes boundary
  std::unique_ptr<double[]> alloc_{};
  double* data_ = nullptr;
  Int64 capacity_ = 0;
  std::vector<Int64> start_{};
  std::vector<Int64> size_{};

 public:
  // Set the layout of n_sn supernodes, where supernode sn has size(sn) entries.
  // The entries are left uninitialised.
  template <typename F>
  void setLayout(Int n_sn, F size) {
    // each supernode starts where the previous one ends, rounded up to the
    // next kCacheAlignBytes boundary
    start_.resize(n_sn + 1);
    size_.resize(n_sn);
    start_[0] = 0;
    for (Int sn = 0; sn < n_sn; ++sn) {
      size_[sn] = size(sn);
      start_[sn + 1] = start_[sn] + roundUpToAlignment(size_[sn]);
    }

    const Int64 total = start_[n_sn];
    if (total > capacity_) {
      // the old buffer is freed first, and capacity is reset so that it is
      // correct if new throws
      alloc_.reset();
      data_ = nullptr;
      capacity_ = 0;

      data_ = allocateAligned(alloc_, total, kCacheAlignBytes);
      capacity_ = total;
    }
  }

  double* operator[](Int sn) { return data_ + start_[sn]; }
  const double* operator[](Int sn) const { return data_ + start_[sn]; }

  // number of entries of supernode sn
  Int64 size(Int sn) const { return size_[sn]; }

  // memory held, in bytes
  Int64 heldBytes() const {
    const Int64 data = capacity_ > 0 ? allocateAlignedSize<double>(
                                           capacity_, kCacheAlignBytes) *
                                           sizeof(double)
                                     : 0;
    return data + (start_.capacity() + size_.capacity()) * sizeof(Int64);
  }
};

}  // namespace hipo

#endif
