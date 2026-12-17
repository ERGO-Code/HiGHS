#ifndef FACTORHIGHS_TIMING_H
#define FACTORHIGHS_TIMING_H

#include "FactorHighsSettings.h"

namespace hipo {

enum TimeItems {
  kTimeAnalyseAmd,                        // TIMING_LEVEL 1
  kTimeAnalyseMetis,                      // TIMING_LEVEL 1
  kTimeAnalyseRcm,                        // TIMING_LEVEL 1
  kTimeAnalyseSetup,                      // TIMING_LEVEL 1
  kTimeAnalyseTree,                       // TIMING_LEVEL 1
  kTimeAnalyseCount,                      // TIMING_LEVEL 1
  kTimeAnalysePattern,                    // TIMING_LEVEL 1
  kTimeAnalyseSn,                         // TIMING_LEVEL 1
  kTimeAnalyseReorder,                    // TIMING_LEVEL 1
  kTimeAnalyseRelInd,                     // TIMING_LEVEL 1
  kTimeAnalyseOther,                      // TIMING_LEVEL 1
  kTimeFactoriseWall,                     // TIMING_LEVEL 1
  kTimeFactorisePrepare,                  // TIMING_LEVEL 1
  kTimeFactoriseAssembleOriginal,         // TIMING_LEVEL 1
  kTimeFactoriseAssembleChildrenFrontal,  // TIMING_LEVEL 1
  kTimeFactoriseAssembleChildrenClique,   // TIMING_LEVEL 1
  kTimeFactoriseDiagonal,                 // TIMING_LEVEL 1
  kTimeFactoriseRowSolve,                 // TIMING_LEVEL 1
  kTimeFactoriseUpdateFrontal,            // TIMING_LEVEL 1
  kTimeFactoriseUpdateSchur,              // TIMING_LEVEL 1
  kTimeFactoriseOther,                    // TIMING_LEVEL 1
  kTimeFactoriseWaitTree,                 // TIMING_LEVEL 1
  kTimeFactoriseWaitNode,                 // TIMING_LEVEL 1
  kTimeSolveWall,                         // TIMING_LEVEL 1
  kTimeSolvePermute,                      // TIMING_LEVEL 1
  kTimeSolveDense,                        // TIMING_LEVEL 1
  kTimeSolveSparse,                       // TIMING_LEVEL 1
  kTimeSolveSwap,                         // TIMING_LEVEL 1
  kTimeSolveOther,                        // TIMING_LEVEL 1
  kTimeSolveWaitTree,                     // TIMING_LEVEL 1
  kTimeBlasStart,                         //
  kTimeBlas_gemv = kTimeBlasStart,        // TIMING_LEVEL 2
  kTimeBlas_trsv,                         // TIMING_LEVEL 2
  kTimeBlas_trsm,                         // TIMING_LEVEL 2
  kTimeBlas_gemm,                         // TIMING_LEVEL 2
  kTimeBlasEnd = kTimeBlas_gemm,          //
  kTimeSize                               //
};

// Macros for timing.
// - Use HIPO_CLOCK_CREATE_<id> to create the Clock object, which starts when
//   created.
// - Use HIPO_CLOCK_STOP(id, data, item) to read the corresponding clock and
//   save the time in the corresponding time item of the data collector.
// If HIPO_TIMING_LEVEL is not >= id (at compile time), then nothing happens.
//
#define HIPO_CLOCK_STOP(id, data, item) HIPO_CLOCK_STOP_##id(data, item)

#if HIPO_TIMING_LEVEL >= 1
#define HIPO_CLOCK_CREATE_1 Clock clock_1
#define HIPO_CLOCK_STOP_1(data, item) (data).sumTime(item, clock_1.stop())
#else
#define HIPO_CLOCK_CREATE_1
#define HIPO_CLOCK_STOP_1(data, item) (void)(data)
#endif

#if HIPO_TIMING_LEVEL >= 2
#define HIPO_CLOCK_CREATE_2 Clock clock_2
#define HIPO_CLOCK_STOP_2(data, item) (data).sumTime(item, clock_2.stop())
#else
#define HIPO_CLOCK_CREATE_2
#define HIPO_CLOCK_STOP_2(data, item) (void)(data)
#endif

}  // namespace hipo

#endif