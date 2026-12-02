#include "Swaps.h"

#include <utility>

namespace hipo {

void permuteWithSwaps(double* x, const Int* swaps, Int n, bool reverse) {
  // Apply swaps to vector x of length n

  if (!reverse) {
    // apply the swaps in forward order
    for (Int i = 0; i < n; ++i) {
      if (swaps[i] != i) std::swap(x[i], x[swaps[i]]);
    }
  } else {
    // apply the swaps in backward order
    for (Int i = n - 1; i >= 0; --i) {
      if (swaps[i] != i) std::swap(x[i], x[swaps[i]]);
    }
  }
}

void swapCols(char uplo, Int n, double* A, Int lda, Int i, Int j, Int* swaps,
              Int* sign) {
  // Exchange rows/cols i and j of symmetric matrix A

  // make sure that i < j
  if (i == j) return;
  if (i > j) std::swap(i, j);

  // swap diagonal elements
  std::swap(A[i + i * lda], A[j + j * lda]);

  // swap rest of rows/cols
  if (uplo == 'L') {
    for (Int k = 0; k < i; ++k) std::swap(A[i + k * lda], A[j + k * lda]);
    for (Int k = j + 1; k < n; ++k) std::swap(A[k + i * lda], A[k + j * lda]);
    for (Int k = i + 1; k < j; ++k) std::swap(A[k + i * lda], A[j + k * lda]);
  } else {
    for (Int k = 0; k < i; ++k) std::swap(A[k + i * lda], A[k + j * lda]);
    for (Int k = j + 1; k < n; ++k) std::swap(A[i + k * lda], A[j + k * lda]);
    for (Int k = i + 1; k < j; ++k) std::swap(A[i + k * lda], A[k + j * lda]);
  }

  // swap pivot sign
  std::swap(sign[i], sign[j]);

  // keep track of order of swaps
  swaps[i] = j;
}

void applySwaps(const Int* swaps, Int nrow, Int ncol, double* R) {
  // apply the column swaps to block R, stored by rows, one row at a time
  Int first = 0;
  while (first < ncol && swaps[first] == first) ++first;
  if (first == ncol) return;

  for (Int row = 0; row < nrow; ++row) {
    double* R_row = &R[(Int64)ncol * row];
    for (Int i = first; i < ncol; ++i)
      if (swaps[i] != i) std::swap(R_row[i], R_row[swaps[i]]);
  }
}

}  // namespace hipo