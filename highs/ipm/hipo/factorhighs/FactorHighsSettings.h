#ifndef FACTOR_HIGHS_SETTINGS_H
#define FACTOR_HIGHS_SETTINGS_H

#include <cmath>

#include "ipm/hipo/auxiliary/IntConfig.h"

// ===========================================================================
// SWITCHES
// ===========================================================================

// Choose level of timing:
// - 0: no timing
// - 1: basic timing
// - 2: advanced timing
// - 3: extreme timing (timing of each BLAS call, considerably slower)
#define HIPO_TIMING_LEVEL 0

// ===========================================================================
// PARAMETERS
// ===========================================================================

namespace hipo {

const Int kBlockSize = 128;

// a clique may use a free block of the pool up to this many size classes
// larger, i.e. up to twice its size
const Int kCliquePoolMaxClassesUp = 4;
// the pool holds at most this many times the most memory in use, in the last
// factorisation or now; free blocks are released to stay within it
const double kCliquePoolMaxHeldRatio = 1.25;

// supernode amalgamation
const Int kStartThreshRelax = 256;
const double kUpperRatioRelax = 0.02;
const double kLowerRatioRelax = 0.01;
const Int kMaxIterRelax = 20;
const Int kSnSizeRelax = 16;
const double kSpopsWeightSn = 50.0;

// dense factorisation
const double kAlphaBK = 0.01;  //(sqrt(17.0) + 1.0) / 8.0;
const Int kBlockGrainSize = 1;
const Int kBlockParallelThreshold = 5;
const Int kBlockMaxPendingTasks = 1024;
// with node parallelism, zeroing a frontal matrix or clique, and assembling a
// child clique, are split among tasks from this many entries; zeroing in
// chunks of this many entries
const Int64 kParallelSetupMinSize = 1 << 20;
const Int64 kParallelZeroChunk = 1 << 16;

// Sizes below which denseFactFH uses loops instead of BLAS, for OpenBLAS and
// for Apple Accelerate
const Int64 kSmallSchurWork = 512;
const Int kSmallTrsmCols = 8;
const Int64 kSmallTrsmWork = 4096;
const Int64 kSmallSchurWorkApple = 64;
const Int kSmallTrsmColsApple = 0;
const Int64 kSmallTrsmWorkApple = 64;

// regularisation
const double kDynamicDiagCoeff = 1e-24;
const double kDroppedPivot = 1e128;

// tree splitting: subtrees with at most this fraction of the total work are
// processed in serial; the assembly work is weighted relative to flops
const double kSplittingSmallThresh = 0.001;
const double kSpopsWeightSplitting = 30.0;

// parallel solve
const double kLargeTaskRelativeThresh = 0.01;
const double kLargeTaskAbsoluteThres = 1e3;
const double kParallelDiagTargetNumTasks = 32;

struct Regul {
  double primal{};
  double dual{};
};

}  // namespace hipo

#endif