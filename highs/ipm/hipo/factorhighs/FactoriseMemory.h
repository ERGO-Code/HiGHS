#ifndef FACTORHIGHS_FACTORISE_MEMORY_H
#define FACTORHIGHS_FACTORISE_MEMORY_H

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

  // stack of cliques when the tree is processed in serial
  CliqueStack serial_stack;

  // generated elements when the tree is processed in parallel
  ParallelCliques parallel_cliques;

  // scratch memory of the dense kernels and solves
  ScratchArena scratch;

  // memory held, in bytes; call it only while no factorisation or solve runs
  Int64 heldBytes() const {
    return matrix.heldBytes() +
           (static_reg.capacity() + static_reg_permuted.capacity()) *
               sizeof(double) +
           factor.heldBytes() + serial_stack.heldBytes() +
           parallel_cliques.heldBytes() + scratch.heldBytes();
  }
};

}  // namespace hipo

#endif
