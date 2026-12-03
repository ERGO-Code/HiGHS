#ifndef FACTORHIGHS_DGEMM_PARALLEL_H
#define FACTORHIGHS_DGEMM_PARALLEL_H

#include "DataCollector.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

namespace hipo {

// parallelise dgemm for use within factorisation
// Performs Q <- beta * Q - R P^T in hybrid format, with beta 0 or 1.
// Parallelised over the rows of R and Q.
class dgemmParalleliser {
  const double* P_;
  const double* R_;
  double* Q_;
  const Int col_;
  const Int jb_;
  const double beta_;
  DataCollector& data_;

 public:
  dgemmParalleliser(const double* P, const double* R, double* Q, Int col,
                    Int jb, double beta, DataCollector& data);

  void run(Int start, Int end) const;
};

void dgemmParallel(const double* P, const double* R, double* Q, Int col, Int jb,
                   Int row, Int nb, double beta, DataCollector& data);

}  // namespace hipo

#endif