#ifndef FACTORHIGHS_FACTORISE_MEMORY_H
#define FACTORHIGHS_FACTORISE_MEMORY_H

#include <atomic>
#include <vector>

#include "CliqueStack.h"
#include "FactorStorage.h"
#include "ParallelCliques.h"
#include "PermutedMatrix.h"
#include "ScratchArena.h"

namespace hipo {

// Memory used by every factorisation, kept by FHsolver between calls, so that
// it is allocated only when more space is needed.
struct FactoriseMemory {
  // pattern of the matrix to factorise, permuted; rebuilt only when the
  // Symbolic changes
  PermutedMatrix matrix;

  // Static regularisation of each pivot, in two orders: static_reg in the
  // original order, as given by setRegularisationEntries (empty if not used);
  // static_reg_permuted in the order of the factorisation, which depends on the
  // symbolic factorisation, so each factorisation writes it again.
  std::vector<double> static_reg;
  std::vector<double> static_reg_permuted;

  // columns of the factorisation, stored by supernode
  FactorStorage factor;

  // stacks of cliques: stack 0 when the tree is processed in serial, one per
  // thread for the groups of small subtrees when it is processed in parallel
  std::vector<CliqueStack> stacks;

  // memory held by the stacks, in bytes; the stacks of the groups grow during
  // the factorisation, so this total is kept apart and read instead of them
  std::atomic<Int64> stacks_bytes{0};

  // generated elements when the tree is processed in parallel
  ParallelCliques parallel_cliques;

  // scratch memory of the dense kernels and solves
  ScratchArena scratch;

  // memory held, in bytes; it can be read during a factorisation
  Int64 heldBytes() const {
    return matrix.heldBytes() +
           (static_reg.capacity() + static_reg_permuted.capacity()) *
               sizeof(double) +
           factor.heldBytes() + stacks_bytes.load() +
           parallel_cliques.heldBytes() + scratch.heldBytes();
  }
};

}  // namespace hipo

#endif
