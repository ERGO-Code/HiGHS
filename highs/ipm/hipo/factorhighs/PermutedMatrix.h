#ifndef FACTORHIGHS_PERMUTED_MATRIX_H
#define FACTORHIGHS_PERMUTED_MATRIX_H

#include <vector>

#include "Symbolic.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

class ScratchArena;

// Pattern of the matrix to factorise, permuted as in the symbolic
// factorisation, lower triangular, with the rows of each column sorted. The
// pattern is fixed by the symbolic factorisation, so it is built once for each
// Symbolic. The values are not copied: each factorisation reads them from the
// input, through src.
class PermutedMatrix {
  const Symbolic* symbolic_ = nullptr;
  Int64 symbolic_id_ = 0;
  Int nz_input_ = 0;
  bool one_indexing_ = false;

  // column pointers of the permuted matrix
  std::vector<Int> ptr_{};

  // src_[p] is the entry of the input in position p of the permuted matrix
  std::vector<Int> src_{};

 public:
  bool matches(const Symbolic& S, Int nz, bool one_indexing) const;

  // build the pattern of the input matrix rows, ptr, with nz entries
  void build(const Symbolic& S, Int nz, const Int* rows, const Int* ptr,
             bool one_indexing);

  // 1-norm of the (symmetric) input matrix, which must have the pattern given
  // to build
  double oneNorm(const Int* rows, const Int* ptr, const double* vals,
                 ScratchArena& scratch) const;

  Int nz() const { return src_.size(); }
  const std::vector<Int>& ptr() const { return ptr_; }
  const std::vector<Int>& src() const { return src_; }

  // memory held, in bytes
  Int64 heldBytes() const {
    return (ptr_.capacity() + src_.capacity()) * sizeof(Int);
  }
};

}  // namespace hipo

#endif
