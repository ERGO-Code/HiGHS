#ifndef FACTORHIGHS_PARALLEL_CLIQUES_H
#define FACTORHIGHS_PARALLEL_CLIQUES_H

#include <atomic>
#include <memory>
#include <vector>

#include "CliquePool.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

// Cliques of the supernodes when the tree is processed in parallel. The clique
// of a supernode is written by its task and read and freed by the task of its
// parent. Large cliques come from a CliquePool, so that their memory is reused
// by later factorisations; small ones are allocated individually. All cliques
// start on a kCacheAlignBytes boundary.
class ParallelCliques {
  struct Clique {
    double* data = nullptr;
    Int pool_id = -1;
    std::unique_ptr<double[]> alloc{};
    Int64 bytes = 0;
  };
  std::vector<Clique> cliques_{};
  CliquePool pool_;

  // memory of the small cliques, and of all the cliques, in use, in bytes
  std::atomic<Int64> small_bytes_{0};
  std::atomic<Int64> live_bytes_{0};

 public:
  void resize(Int n_sn);
  double* take(Int sn, Int64 size);
  const double* data(Int sn) const { return cliques_[sn].data; }
  const void* syncAddress(Int sn) const { return &cliques_[sn]; }
  void give(Int sn);
  void giveAll();

  Int64 liveBytes() const { return live_bytes_.load(); }

  // memory held by the pool and by the small cliques, in bytes
  Int64 heldBytes() const;

  // release the memory of the pool that is not in use
  void releaseFree() { pool_.releaseFree(); }

  // the pool of the large cliques, to read and reset its peak
  CliquePool& pool() { return pool_; }
  const CliquePool& pool() const { return pool_; }
};

}  // namespace hipo

#endif
