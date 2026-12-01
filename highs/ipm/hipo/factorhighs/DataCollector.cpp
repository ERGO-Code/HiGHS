#include "DataCollector.h"

#include <cassert>

#include "FactorHighsSettings.h"
#include "ipm/hipo/auxiliary/Logger.h"
#include "parallel/HighsParallel.h"

namespace hipo {

void DataCollector::init() {
#if HIPO_TIMING_LEVEL > 0
  // Without a task executor, everything runs on the calling thread.
  HighsSplitDeque* deque = HighsTaskExecutor::getThisWorkerDeque();
  const Int threads = deque ? deque->getNumWorkers() : 1;
  if ((Int)slots_.size() < threads) slots_.resize(threads);
#endif
}

void DataCollector::sumTime(TimeItems i, double t) {
#if HIPO_TIMING_LEVEL > 0
  HighsSplitDeque* deque = HighsTaskExecutor::getThisWorkerDeque();
  const Int thread = deque ? deque->getOwnerId() : 0;
  assert(thread < (Int)slots_.size());
  Slot& slot = slots_[thread];
  slot.times[i] += t;
#if HIPO_TIMING_LEVEL >= 3
  if (i >= kTimeBlasStart && i <= kTimeBlasEnd)
    ++slot.blas_calls[i - kTimeBlasStart];
#endif
#endif
}

void DataCollector::printTimes(const Logger& logger) const {
#if HIPO_TIMING_LEVEL >= 1

  std::vector<double> times(kTimeSize, 0.0);
  std::vector<Int> blas_calls(kBlasItems, 0);
  for (const Slot& slot : slots_) {
    for (Int i = 0; i < kTimeSize; ++i) times[i] += slot.times[i];
    for (Int i = 0; i < kBlasItems; ++i) blas_calls[i] += slot.blas_calls[i];
  }

  std::stringstream log_stream;

  log_stream << "----------------------------------------------------\n";
  log_stream << "Analyse time            \t" << fix(times[kTimeAnalyse], 8, 4)
             << '\n';

#if HIPO_TIMING_LEVEL >= 2

  log_stream << "\tTree:                   "
             << fix(times[kTimeAnalyseTree], 8, 4) << " ("
             << fix(times[kTimeAnalyseTree] / times[kTimeAnalyse] * 100, 4, 1)
             << "%)\n";
  log_stream << "\tCounts:                 "
             << fix(times[kTimeAnalyseCount], 8, 4) << " ("
             << fix(times[kTimeAnalyseCount] / times[kTimeAnalyse] * 100, 4, 1)
             << "%)\n";
  log_stream << "\tSupernodes:             " << fix(times[kTimeAnalyseSn], 8, 4)
             << " ("
             << fix(times[kTimeAnalyseSn] / times[kTimeAnalyse] * 100, 4, 1)
             << "%)\n";
  log_stream << "\tReorder:                "
             << fix(times[kTimeAnalyseReorder], 8, 4) << " ("
             << fix(times[kTimeAnalyseReorder] / times[kTimeAnalyse] * 100, 4,
                    1)
             << "%)\n";
  log_stream << "\tSn sparsity pattern:    "
             << fix(times[kTimeAnalysePattern], 8, 4) << " ("
             << fix(times[kTimeAnalysePattern] / times[kTimeAnalyse] * 100, 4,
                    1)
             << "%)\n";
  log_stream << "\tRelative indices:       "
             << fix(times[kTimeAnalyseRelInd], 8, 4) << " ("
             << fix(times[kTimeAnalyseRelInd] / times[kTimeAnalyse] * 100, 4, 1)
             << "%)\n";
#endif

  log_stream << "----------------------------------------------------\n";
  log_stream << "Factorise time          \t" << fix(times[kTimeFactorise], 8, 4)
             << "\n";

#if HIPO_TIMING_LEVEL >= 2
  log_stream << "\tPrepare fact:           "
             << fix(times[kTimeFactorisePrepare], 8, 4) << " ("
             << fix(times[kTimeFactorisePrepare] / times[kTimeFactorise] * 100,
                    4, 1)
             << "%)\n";
  log_stream << "\tAssemble original:      "
             << fix(times[kTimeFactoriseAssembleOriginal], 8, 4) << " ("
             << fix(times[kTimeFactoriseAssembleOriginal] /
                        times[kTimeFactorise] * 100,
                    4, 1)
             << "%)\n";
  log_stream << "\tAssemble children in F: "
             << fix(times[kTimeFactoriseAssembleChildrenFrontal], 8, 4) << " ("
             << fix(times[kTimeFactoriseAssembleChildrenFrontal] /
                        times[kTimeFactorise] * 100,
                    4, 1)
             << "%)\n";
  log_stream << "\tAssemble children in C: "
             << fix(times[kTimeFactoriseAssembleChildrenClique], 8, 4) << " ("
             << fix(times[kTimeFactoriseAssembleChildrenClique] /
                        times[kTimeFactorise] * 100,
                    4, 1)
             << "%)\n";
  log_stream << "\tDense factorisation:    "
             << fix(times[kTimeFactoriseDenseFact], 8, 4) << " ("
             << fix(times[kTimeFactoriseDenseFact] / times[kTimeFactorise] *
                        100,
                    4, 1)
             << "%)\n";

  log_stream << "\tTerminate:              "
             << fix(times[kTimeFactoriseTerminate], 8, 4) << " ("
             << fix(times[kTimeFactoriseTerminate] / times[kTimeFactorise] *
                        100,
                    4, 1)
             << "%)\n";

  log_stream << "\t\tmain:           " << fix(times[kTimeDenseFact_main], 8, 4)
             << "\n";
  log_stream << "\t\tSchur:          " << fix(times[kTimeDenseFact_schur], 8, 4)
             << "\n";
  log_stream << "\t\tkernel:         "
             << fix(times[kTimeDenseFact_kernel], 8, 4) << "\n";
  log_stream << "\t\tconvert:        "
             << fix(times[kTimeDenseFact_convert], 8, 4) << "\n";
  log_stream << "\t\tpivoting:       "
             << fix(times[kTimeDenseFact_pivoting], 8, 4) << "\n";
#endif

  log_stream << "----------------------------------------------------\n";
  log_stream << "Solve time              \t" << fix(times[kTimeSolve], 8, 4)
             << "\n";

#if HIPO_TIMING_LEVEL >= 2
  log_stream << "\tPrepare solve:          "
             << fix(times[kTimeSolvePrepare], 8, 4) << " ("
             << fix(times[kTimeSolvePrepare] / times[kTimeSolve] * 100, 4, 1)
             << "%)\n";
  log_stream << "\tSolve:                  "
             << fix(times[kTimeSolveSolve], 8, 4) << " ("
             << fix(times[kTimeSolveSolve] / times[kTimeSolve] * 100, 4, 1)
             << "%)\n";
  log_stream << "\t\tdense:          "
             << fix(times[kTimeSolveSolve_dense], 8, 4) << "\n";
  log_stream << "\t\tsparse:         "
             << fix(times[kTimeSolveSolve_sparse], 8, 4) << "\n";
  log_stream << "\t\tswap:           " << fix(times[kTimeSolveSolve_swap], 8, 4)
             << "\n";
#endif
  log_stream << "----------------------------------------------------\n";

#if HIPO_TIMING_LEVEL >= 3

  double total_blas_time =
      times[kTimeBlas_copy] + times[kTimeBlas_axpy] + times[kTimeBlas_scal] +
      times[kTimeBlas_swap] + times[kTimeBlas_gemv] + times[kTimeBlas_trsv] +
      times[kTimeBlas_tpsv] + times[kTimeBlas_ger] + times[kTimeBlas_trsm] +
      times[kTimeBlas_syrk] + times[kTimeBlas_gemm];

  log_stream << "BLAS time               \t" << fix(total_blas_time, 8, 4)
             << '\n';
  log_stream << "\tcopy:           \t" << fix(times[kTimeBlas_copy], 8, 4)
             << " (" << fix(times[kTimeBlas_copy] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_copy - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\taxpy:           \t" << fix(times[kTimeBlas_axpy], 8, 4)
             << " (" << fix(times[kTimeBlas_axpy] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_axpy - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\tscal:           \t" << fix(times[kTimeBlas_scal], 8, 4)
             << " (" << fix(times[kTimeBlas_scal] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_scal - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\tswap:           \t" << fix(times[kTimeBlas_swap], 8, 4)
             << " (" << fix(times[kTimeBlas_swap] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_swap - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\tgemv:           \t" << fix(times[kTimeBlas_gemv], 8, 4)
             << " (" << fix(times[kTimeBlas_gemv] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_gemv - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\ttrsv:           \t" << fix(times[kTimeBlas_trsv], 8, 4)
             << " (" << fix(times[kTimeBlas_trsv] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_trsv - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\ttpsv:           \t" << fix(times[kTimeBlas_tpsv], 8, 4)
             << " (" << fix(times[kTimeBlas_tpsv] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_tpsv - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\tger:            \t" << fix(times[kTimeBlas_ger], 8, 4)
             << " (" << fix(times[kTimeBlas_ger] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_ger - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\ttrsm:           \t" << fix(times[kTimeBlas_trsm], 8, 4)
             << " (" << fix(times[kTimeBlas_trsm] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_trsm - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\tsyrk:           \t" << fix(times[kTimeBlas_syrk], 8, 4)
             << " (" << fix(times[kTimeBlas_syrk] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_syrk - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "\tgemm:           \t" << fix(times[kTimeBlas_gemm], 8, 4)
             << " (" << fix(times[kTimeBlas_gemm] / total_blas_time * 100, 4, 1)
             << "%) in "
             << integer(blas_calls[kTimeBlas_gemm - kTimeBlasStart], 10)
             << " calls\n";
  log_stream << "----------------------------------------------------\n";
#endif

  logger.print(log_stream.str().c_str());
#endif
}

}  // namespace hipo