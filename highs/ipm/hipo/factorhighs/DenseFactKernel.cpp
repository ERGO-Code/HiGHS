#include <limits>

#include "DataCollector.h"
#include "DenseFact.h"
#include "FactorHighsOptions.h"
#include "FactorHighsSettings.h"
#include "ReturnValues.h"
#include "ScratchArena.h"
#include "Swaps.h"
#include "ipm/hipo/auxiliary/Auxiliary.h"
#include "util/HighsRandom.h"

namespace hipo {

// Dense Factorisation kernel

static std::pair<Int, double> maxInCol(Int j, Int n, Int m, double* A,
                                       Int lda) {
  // Given the symemtric matrix A, of size nxn, accessed with leading dimension
  // lda, in upper triangular format, ignoring rows 0:j-1, find the maximum in
  // row/col m.

  double maxval = -1.0;
  Int r = -1;
  // scan column m, rows j:m-1
  for (Int row = j; row < m; ++row) {
    double val = std::abs(A[row + lda * m]);
    if (val > maxval) {
      maxval = val;
      r = row;
    }
  }
  // scan row m, columns m+1:n
  for (Int col = m + 1; col < n; ++col) {
    double val = std::abs(A[m + lda * col]);
    if (val > maxval) {
      maxval = val;
      r = col;
    }
  }
  return {r, maxval};
}

static void staticReg(double& pivot, Int sign, double reg, double& totalreg,
                      double& unreg_pivot) {
  // apply static regularisation reg with nonzero sign, and save the pivot
  // before it

  double old_pivot = pivot;
  unreg_pivot = old_pivot;
  if (sign > 0)
    pivot += reg;
  else
    pivot -= reg;
  totalreg = pivot - old_pivot;
}

// swap columns i and j, together with their static regularisation
static void swapPivots(Int n, double* A, Int lda, Int i, Int j, Int* swaps,
                       Int* sign, double* static_reg) {
  swapCols('U', n, A, lda, i, j, swaps, sign);
  if (i != j) std::swap(static_reg[i], static_reg[j]);
}

static bool blockBunchKaufman(const Int j, Int n, double* A, Int lda,
                              Int* swaps, Int* sign, double* static_reg,
                              double thresh, const FHoptions& options,
                              double* totalreg, double* unreg_pivots) {
  // Perform Bunch-Kaufman pivoting within a block of the supernode (see Schenk,
  // Gartner, ETNA 2006).
  // It works only for upper triangular A.
  // Return true if 2x2 pivot should be used, false otherwise.
  // Swap of columns may be performed.
  // Regularisation of pivot may be performed.

  bool flag_2x2 = false;

  // Find largest diagonal entry in the residual part of the block
  Int ind_max_diag = -1;
  double max_diag = -1.0;
  for (Int i = j; i < n; ++i) {
    double val = std::abs(A[i + lda * i]);
    if (val > max_diag) {
      max_diag = val;
      ind_max_diag = i;
    }
  }
  assert(ind_max_diag >= j);

  // Column c, with the largest diagonal entry, is the candidate pivot. It is
  // not moved into position j yet: each position can record only one swap, so
  // the columns are swapped once the pivot has been chosen.
  const Int c = ind_max_diag;

  // Max in column c of diagonal block
  auto res = maxInCol(j, n, c, A, lda);
  double gamma_c = res.second;
  const Int r = res.first;
  const Int sign_c = sign[c] != 0 ? sign[c] : (A[c + lda * c] > 0 ? 1 : -1);
  const double reg_c = static_reg[c];
  double Acc = sign_c > 0 ? A[c + lda * c] + reg_c : A[c + lda * c] - reg_c;

  // capped by the static regularisation, so that a large norm of the matrix
  // does not perturb pivots with the correct sign
  const double thresh_c = reg_c > 0 ? std::min(thresh, reg_c) : thresh;

  if (std::max(std::abs(Acc), gamma_c) <= thresh_c || sign_c * Acc < 0 ||
      j == n - 1) {
    // Must accept current pivot
    swapPivots(n, A, lda, j, c, swaps, sign, static_reg);

    double old_pivot = A[j + lda * j];
    staticReg(A[j + lda * j], sign_c, reg_c, totalreg[j], unreg_pivots[j]);

    if (std::max(std::abs(Acc), gamma_c) < thresh_c) {
      // perturbe pivot, or drop it
      A[j + lda * j] =
          sign_c * (options.drop_bad_pivots ? kDroppedPivot : thresh_c);
    }
    totalreg[j] = A[j + lda * j] - old_pivot;

  } else {
    // Max in column r of diagonal block
    assert(r >= j && r != c);
    res = maxInCol(j, n, r, A, lda);
    double gamma_r = res.second;
    const Int sign_r = sign[r] != 0 ? sign[r] : (A[r + lda * r] > 0 ? 1 : -1);
    const double reg_r = static_reg[r];
    double Arr = sign_r > 0 ? A[r + lda * r] + reg_r : A[r + lda * r] - reg_r;

    if ((std::abs(Acc) >= kAlphaBK * gamma_c ||
         std::abs(Acc) * gamma_r >= kAlphaBK * gamma_c * gamma_c)) {
      // Accept current pivot
      swapPivots(n, A, lda, j, c, swaps, sign, static_reg);
      staticReg(A[j + lda * j], sign_c, reg_c, totalreg[j], unreg_pivots[j]);
    } else if (std::abs(Arr) >= kAlphaBK * gamma_r) {
      // Use pivot r
      swapPivots(n, A, lda, j, r, swaps, sign, static_reg);
      staticReg(A[j + lda * j], sign_r, reg_r, totalreg[j], unreg_pivots[j]);
    } else {
      // Use 2x2 pivot (c,r)

      // Move column c into position j. If r was in position j, it is now in
      // position c.
      swapPivots(n, A, lda, j, c, swaps, sign, static_reg);
      const Int r_pos = r == j ? c : r;

      // Move column r into position j+1
      swapPivots(n, A, lda, j + 1, r_pos, swaps, sign, static_reg);
      flag_2x2 = true;
      staticReg(A[j + lda * j], sign_c, reg_c, totalreg[j], unreg_pivots[j]);
      staticReg(A[j + 1 + lda * (j + 1)], sign_r, reg_r, totalreg[j + 1],
                unreg_pivots[j + 1]);

      // a 2x2 pivot has no single unregularised pivot
      unreg_pivots[j] = std::numeric_limits<double>::infinity();
      unreg_pivots[j + 1] = std::numeric_limits<double>::infinity();
    }
  }

  return flag_2x2;
}

Int denseFactK(char uplo, Int n, double* A, Int lda, Int* pivot_sign,
               double* static_reg, double thresh, double* totalreg,
               double* unreg_pivots, Int* swaps, double* pivot_2x2,
               ScratchArena& scratch, DataCollector& data,
               const FHoptions& options) {
  // ===========================================================================
  // Factorisation kernel
  // Matrix A is in format F
  // No BLAS calls
  // ===========================================================================

  // check input
  if (n < 0 || !A || lda < n) return kRetInvalidInput;

  // quick return
  if (n == 0) return kRetOk;

  HIPO_TIME_SCOPE(data, kTimeFactoriseDiagonal);

  if (uplo == 'L') {
    assert(1 == 0);
  } else {
    if (!swaps || !pivot_2x2) return kRetInvalidInput;

    // initialise order of pivots
    for (Int i = 0; i < n; ++i) swaps[i] = i;

    // Copies of row(s), fully written before being read. The second
    // one is used only by 2x2 pivots, which need pivoting.
    ScratchBuffer<double> temp(scratch, n - 1);
    ScratchBuffer<double> temp2(scratch, options.pivoting ? n - 1 : 0);

    Int step = 1;

    for (Int j = 0; j < n; j += step) {
      bool flag_2x2 = false;

      if (options.pivoting) {
        flag_2x2 =
            blockBunchKaufman(j, n, A, lda, swaps, pivot_sign, static_reg,
                              thresh, options, totalreg, unreg_pivots);
      }

      // cannot do 2x2 pivoting on last column
      assert(j < n - 1 || flag_2x2 == false);

      if (!flag_2x2) {
        // 1x1 pivots
        step = 1;

        // diagonal element
        double Ajj = A[j + lda * j];

        if (std::isnan(Ajj)) return kRetInvalidPivot;

        // With pivoting, regularisation was already applied to A by
        // blockBunchKaufman.
        if (!options.pivoting) {
          // add static regularisation
          const Int sign_j =
              pivot_sign[j] != 0 ? pivot_sign[j] : (Ajj > 0 ? 1 : -1);
          staticReg(Ajj, sign_j, static_reg[j], totalreg[j], unreg_pivots[j]);
        }

        // save reciprocal of pivot
        A[j + lda * j] = 1.0 / Ajj;

        const Int M = n - j - 1;
        if (M > 0) {
          // make copy of row
          for (Int i = 0; i < M; ++i) temp[i] = A[j + (j + 1 + i) * lda];

          // scale row j
          const double inv_Ajj = 1.0 / Ajj;
          for (Int i = 0; i < M; ++i) A[j + (j + 1 + i) * lda] *= inv_Ajj;

          // update the upper triangle of the rest of the matrix
          for (Int q = 0; q < M; ++q) {
            const double y = A[j + (j + 1 + q) * lda];
            double* col = &A[j + 1 + (j + 1 + q) * lda];
            for (Int p = 0; p <= q; ++p) col[p] -= temp[p] * y;
          }
        }
      } else {
        // 2x2 pivots
        step = 2;

        // diagonal pivot elements
        const double d1 = A[j + lda * j];
        const double d2 = A[j + 1 + lda * (j + 1)];

        if (std::isnan(d1) || std::isnan(d2)) return kRetInvalidPivot;

        // off-diagonal pivot element
        const double offd = A[j + lda * (j + 1)];
        A[j + lda * (j + 1)] = 0.0;

        // compute coefficients of 2x2 inverse
        const double denom = d1 * d2 - offd * offd;
        const double i_d1 = d2 / denom;
        const double i_d2 = d1 / denom;
        const double i_off = -offd / denom;

        // save them in place of pivots
        A[j + lda * j] = i_d1;
        A[j + 1 + lda * (j + 1)] = i_d2;
        pivot_2x2[j] = i_off;

        const Int M = n - j - 2;
        if (M > 0) {
          double* r1 = &A[j + (j + 2) * lda];
          double* r2 = &A[j + 1 + (j + 2) * lda];

          // make a copy of first row
          for (Int i = 0; i < M; ++i) temp[i] = r1[i * lda];

          // make a copy of second row
          for (Int i = 0; i < M; ++i) temp2[i] = r2[i * lda];

          // solve rows j,j+1
          for (Int i = 0; i < M; ++i) {
            r1[i * lda] = temp[i] * i_d1 + i_off * temp2[i];
            r2[i * lda] = temp2[i] * i_d2 + i_off * temp[i];
          }

          // update the upper triangle of the rest of the matrix
          for (Int q = 0; q < M; ++q) {
            const double y1 = r1[q * lda];
            const double y2 = r2[q * lda];
            double* col = &A[j + 2 + (j + 2 + q) * lda];
            for (Int p = 0; p <= q; ++p) {
              col[p] -= temp[p] * y1;
              col[p] -= temp2[p] * y2;
            }
          }
        }
      }
    }
  }

  return kRetOk;
}

}  // namespace hipo
