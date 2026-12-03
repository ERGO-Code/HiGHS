#include "ParallelCliques.h"

#include <cassert>
#include <cstring>

#include "FactorHighsSettings.h"
#include "ipm/hipo/auxiliary/AlignedMemory.h"

namespace hipo {

void ParallelCliques::resize(Int n_sn) {
  assert(liveBytes() == 0);
  cliques_.resize(n_sn);
}

double* ParallelCliques::take(Int sn, Int64 size) {
  Clique& clique = cliques_[sn];
  assert(!clique.data);
  if (size <= 0) return nullptr;

  if (size * (Int64)sizeof(double) >= kCliquePoolMinBytes) {
    const CliquePool::Handle handle = pool_.take(size);
    clique.data = handle.data;
    clique.pool_id = handle.id;
    clique.bytes = handle.bytes;
  } else {
    clique.data = allocateAligned(clique.alloc, size, kCacheAlignBytes);
    clique.pool_id = -1;
    clique.bytes =
        allocateAlignedSize<double>(size, kCacheAlignBytes) * sizeof(double);
    small_bytes_ += clique.bytes;
  }

  live_bytes_ += clique.bytes;

  std::memset(clique.data, 0, size * sizeof(double));
  return clique.data;
}

void ParallelCliques::give(Int sn) {
  Clique& clique = cliques_[sn];
  if (!clique.data) return;

  if (clique.pool_id >= 0) {
    pool_.give(clique.pool_id);
  } else {
    clique.alloc.reset();
    small_bytes_ -= clique.bytes;
  }
  live_bytes_ -= clique.bytes;
  clique.data = nullptr;
  clique.pool_id = -1;
  clique.bytes = 0;
}

void ParallelCliques::giveAll() {
  for (Int sn = 0; sn < (Int)cliques_.size(); ++sn) give(sn);
}

Int64 ParallelCliques::heldBytes() const {
  return pool_.heldBytes() + small_bytes_.load();
}

}  // namespace hipo
