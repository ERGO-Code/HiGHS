#ifndef FACTORHIGHS_PARALLEL_CLIQUES_H
#define FACTORHIGHS_PARALLEL_CLIQUES_H

#include <atomic>
#include <vector>

#include "CliquePool.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

// Cliques of the parallel tree that are read by another task: those of the
// single nodes, and those of the heads of the groups. The clique of a supernode
// is written by its task and read and freed by the task of its parent. The
// cliques of the heads of a group share one buffer, since they have the same
// parent, which frees it after the last of them. All the memory comes from a
// CliquePool, so that it is reused by later factorisations.
class ParallelCliques {
  struct Clique {
    double* data = nullptr;
    Int pool_id = -1;
    Int group = -1;
    Int64 bytes = 0;
  };
  struct GroupBuffer {
    Int pool_id = -1;
    Int head_count = 0;
    Int64 bytes = 0;
  };
  std::vector<Clique> cliques_{};
  std::vector<GroupBuffer> groups_{};
  CliquePool pool_;

  // memory of the cliques in use, in bytes
  std::atomic<Int64> live_bytes_{0};

 public:
  void resize(Int n_sn, Int n_groups);

  // clique of the single node sn, of size entries, uninitialised
  double* takeSingle(Int sn, Int64 size);

  // buffer of group g, with the cliques of its count heads, zeroed; the clique
  // of heads[k] starts at start[k] - start[0], and the buffer has size
  // start[count] - start[0]
  void takeGroup(Int g, const Int* heads, const Int64* start, Int count);

  double* data(Int sn) const { return cliques_[sn].data; }
  const void* syncAddress(Int sn) const { return &cliques_[sn]; }
  void give(Int sn);
  void giveAll();

  Int64 liveBytes() const { return live_bytes_.load(); }

  // memory held by the pool, in bytes
  Int64 heldBytes() const { return pool_.heldBytes(); }

  // release the memory of the pool that is not in use
  void releaseFree() { pool_.releaseFree(); }

  // the pool of the cliques, to read and reset its peak
  CliquePool& pool() { return pool_; }
  const CliquePool& pool() const { return pool_; }
};

}  // namespace hipo

#endif
