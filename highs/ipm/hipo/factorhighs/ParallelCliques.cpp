#include "ParallelCliques.h"

#include <cassert>
#include <cstring>

namespace hipo {

void ParallelCliques::resize(Int n_sn, Int n_groups) {
  assert(liveBytes() == 0);
  cliques_.resize(n_sn);
  groups_.resize(n_groups);
}

double* ParallelCliques::takeSingle(Int sn, Int64 size) {
  Clique& clique = cliques_[sn];
  assert(!clique.data);
  if (size <= 0) return nullptr;

  const CliquePool::Handle handle = pool_.take(size);
  clique.data = handle.data;
  clique.pool_id = handle.id;
  clique.bytes = handle.bytes;
  live_bytes_ += clique.bytes;

  std::memset(clique.data, 0, size * sizeof(double));
  return clique.data;
}

void ParallelCliques::takeGroup(Int g, const Int* heads, const Int64* start,
                                Int count) {
  GroupBuffer& buffer = groups_[g];
  assert(buffer.head_count == 0);
  const Int64 size = start[count] - start[0];
  if (size <= 0) return;

  const CliquePool::Handle handle = pool_.take(size);
  buffer.pool_id = handle.id;
  buffer.head_count = count;
  buffer.bytes = handle.bytes;
  live_bytes_ += buffer.bytes;

  std::memset(handle.data, 0, size * sizeof(double));

  for (Int k = 0; k < count; ++k) {
    Clique& clique = cliques_[heads[k]];
    assert(!clique.data);
    clique.data = handle.data + (start[k] - start[0]);
    clique.group = g;
  }
}

void ParallelCliques::give(Int sn) {
  Clique& clique = cliques_[sn];
  if (!clique.data) return;

  if (clique.group >= 0) {
    // the heads of a group have the same parent, so they are given back by the
    // same task
    GroupBuffer& buffer = groups_[clique.group];
    if (--buffer.head_count == 0) {
      pool_.give(buffer.pool_id);
      live_bytes_ -= buffer.bytes;
      buffer = GroupBuffer();
    }
  } else {
    pool_.give(clique.pool_id);
    live_bytes_ -= clique.bytes;
  }
  clique = Clique();
}

void ParallelCliques::giveAll() {
  for (Int sn = 0; sn < (Int)cliques_.size(); ++sn) give(sn);
}

}  // namespace hipo
