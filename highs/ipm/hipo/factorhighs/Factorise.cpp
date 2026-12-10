#include "Factorise.h"

#include <algorithm>
#include <fstream>
#include <new>

#include "DataCollector.h"
#include "FactorHighsSettings.h"
#include "FormatHandler.h"
#include "HybridHybridFormatHandler.h"
#include "ReturnValues.h"
#include "ipm/hipo/auxiliary/Auxiliary.h"
#include "ipm/hipo/auxiliary/Logger.h"
#include "parallel/HighsParallel.h"

namespace hipo {

Factorise::Factorise(const Symbolic& S, Numeric& num, Int n, Int nz,
                     const Int* rows, const Int* ptr, const double* val,
                     FactoriseMemory& memory, const FHoptions& FH_opt,
                     const Logger& logger, DataCollector& data)
    : matrix_{memory.matrix},
      val_input_{val},
      S_{S},
      num_{num},
      cliques_{memory.parallel_cliques},
      factor_{memory.factor},
      swaps_{num.swaps_},
      pivot_2x2_{num.pivot_2x2_},
      total_reg_{num.total_reg_},
      unreg_pivots_{num.unreg_pivots_},
      static_reg_{memory.static_reg_permuted},
      logger_{logger},
      data_{data},
      FH_opt_{FH_opt},
      stack_{memory.serial_stack},
      scratch_{memory.scratch},
      memory_{memory} {
  // Input the symmetric matrix to be factorised in CSC format and the symbolic
  // factorisation coming from Analyse.
  // Only the lower triangular part of the matrix is used.
  // Diagonal entries must be stored for each column, even if zero.

  n_ = n;

  if (n_ != S_.size()) {
    logger_.printInfo(
        "Matrix provided to Factorise has size incompatible with symbolic "
        "object.\n");
    invalid_input_ = true;
    return;
  }

  const Int offset = FH_opt_.one_indexing ? 1 : 0;
  if (ptr[n_] - offset > nz) {
    logger_.printInfo("Matrix provided to Factorise has inconsistent nz.\n");
    invalid_input_ = true;
    return;
  }

  if (!matrix_.matches(S_, nz, FH_opt_.one_indexing))
    matrix_.build(S_, nz, rows, ptr, FH_opt_.one_indexing);

  // the pattern must be the one given to analyse for S_
  if (matrix_.nz() != S_.matrixNz()) {
    logger_.printInfo(
        "Matrix provided to Factorise has pattern incompatible with symbolic "
        "object.\n");
    // drop the pattern, so that the next call builds it again
    matrix_ = PermutedMatrix();
    invalid_input_ = true;
    return;
  }

  M_norm1_ = matrix_.oneNorm(rows, ptr, val, scratch_);

  // static regularisation in the same order as the permuted matrix: the given
  // values, or reg_p for negative pivots and reg_d for the others
  static_reg_.resize(n_);
  const std::vector<double>& static_reg = memory.static_reg;
  if (!static_reg.empty()) {
    const std::vector<Int>& iperm = S_.iperm();
    for (Int i = 0; i < n_; ++i) static_reg_[iperm[i]] = static_reg[i];
  } else {
    const std::vector<Int>& sign = S_.pivotSign();
    for (Int i = 0; i < n_; ++i)
      static_reg_[i] = sign[i] < 0 ? FH_opt_.reg_p : FH_opt_.reg_d;
  }
}

void Factorise::processSupernode(Int sn) {
  // A failed allocation must not leave a task: the task scheduler handles only
  // its own interrupt, and a std::bad_alloc thrown in a parallel tree leaves
  // the solve waiting forever in ~TaskGroup. It is reported as running out of
  // memory instead, which the caller handles as a reached memory limit:
  // retry with a serial tree, then stop with HighsMemoryLimitReached.
  try {
    processSupernodeTask(sn);
  } catch (const std::bad_alloc&) {
    out_of_memory_.store(true, std::memory_order_relaxed);
    flag_stop_.store(true, std::memory_order_relaxed);
  }
}

void Factorise::processSupernodeTask(Int sn) {
  // Assemble frontal matrix for supernode sn, perform partial factorisation and
  // store the result.

  highs::parallel::TaskGroup tg;
  HIPO_CLOCK_CREATE;

  const bool parallel = FH_opt_.parallel_tree;
  const bool serial = !parallel;

  if (flag_stop_.load(std::memory_order_relaxed)) return;
  // Called from parallel tasks, so the stop callback must be thread safe
  if (FH_opt_.stopRequested()) {
    flag_stop_.store(true, std::memory_order_relaxed);
    return;
  }

  if (parallel) {
    // spawn children of this supernode in forward order
    Int child_to_spawn = S_.firstChild(sn);
    while (child_to_spawn != -1) {
      tg.spawn([=]() { processSupernode(child_to_spawn); });
      child_to_spawn = S_.nextChild(child_to_spawn);
    }

    // wait for first child to finish, before starting the parent (if there is a
    // first child)
    if (S_.firstChild(sn) != -1) tg.sync();
  }

  // ===================================================
  // Supernode information
  // ===================================================
  HIPO_CLOCK_START(2);
  // first and last+1 column of the supernodes
  const Int sn_begin = S_.snStart(sn);
  const Int sn_end = S_.snStart(sn + 1);
  const Int sn_size = sn_end - sn_begin;

  // Stop if the memory held, with the new clique of this sn when the tree is
  // processed in parallel, would exceed the memory limit. In serial, the clique
  // goes in the stack, which is already allocated.
  const Int64 clique_bytes =
      parallel ? S_.cliqueSize(sn) * (Int64)sizeof(double) : 0;
  if (exceedsMemoryLimit(clique_bytes)) {
    out_of_memory_.store(true, std::memory_order_relaxed);
    flag_stop_.store(true, std::memory_order_relaxed);
    return;
  }

  // The clique is stored in CliqueStack when the tree is processed in serial,
  // in ParallelCliques otherwise.
  double* clique_ptr = nullptr;
  if (serial) {
    bool reallocation = false;
    clique_ptr =
        stack_.setup(S_.cliqueSize(sn), S_.depthParity(sn), reallocation);
    if (reallocation) logger_.printInfo("Reallocation of CliqueStack\n");
  } else {
    clique_ptr = cliques_.take(sn, S_.cliqueSize(sn));
  }

  // initialise the format handler
  // this also initialises the frontal matrix
  const FactoriseOutputs outputs{total_reg_.data(), unreg_pivots_.data(),
                                 swaps_.data(), pivot_2x2_.data()};
  HybridHybridFormatHandler FH(S_, sn, data_, factor_[sn], clique_ptr, FH_opt_,
                               outputs);

  HIPO_CLOCK_STOP(2, data_, kTimeFactorisePrepare);

  // ===================================================
  // Assemble original matrix M into frontal
  // ===================================================
  HIPO_CLOCK_START(2);
  // position of each entry in the input values
  const Int* src = matrix_.src().data();
  // j is relative column index in the frontal matrix
  for (Int j = 0; j < sn_size; ++j) {
    // column index in the original matrix
    const Int col = sn_begin + j;

    // go through the column
    for (Int el = matrix_.ptr()[col]; el < matrix_.ptr()[col + 1]; ++el) {
      // relative row index in the frontal matrix
      const Int i = S_.relindCols(el);

      FH.assembleFrontal(i, j, val_input_[src[el]]);
    }
  }
  HIPO_CLOCK_STOP(2, data_, kTimeFactoriseAssembleOriginal);

  // ===================================================
  // Assemble frontal matrices of children
  // ===================================================
  Int child_sn = S_.firstChildReverse(sn);
  while (child_sn != -1) {
    // Child contribution is found:
    // - in cliquestack, if we are processing the tree in serial.
    // - in cliques_ if we are processing the tree in parallel.
    // Children are always summed from last to first.

    const double* child_clique;

    if (parallel) {
      // sync with spawned child, apart from the first one
      if (child_sn != S_.firstChildReverse(sn)) tg.sync();

      if (flag_stop_.load(std::memory_order_relaxed)) return;

      TSAN_ANNOTATE_HAPPENS_AFTER(cliques_.syncAddress(child_sn));

      child_clique = cliques_.data(child_sn);

      if (!child_clique) {
        logger_.printInfo("Missing child supernode contribution\n");
        flag_stop_.store(true, std::memory_order_relaxed);
        return;
      }
    } else {
      Int child;
      child_clique = stack_.getChild(child);
      assert(child == child_sn);
    }

    FH.assembleChild(child_sn, child_clique);

    // Schur contribution of the child is no longer needed
    if (parallel) {
      cliques_.give(child_sn);
    } else {
      stack_.popChild();
    }

    // move on to the next child
    child_sn = S_.nextChildReverse(child_sn);
  }

  if (flag_stop_.load(std::memory_order_relaxed)) return;

  // ===================================================
  // Partial factorisation
  // ===================================================
  HIPO_CLOCK_START(2);
  // threshold for regularisation
  const double reg_thresh = M_norm1_ * kDynamicDiagCoeff;

  if (Int flag = FH.denseFactorise(reg_thresh, &static_reg_[S_.snStart(sn)],
                                   scratch_)) {
    flag_stop_.store(true, std::memory_order_relaxed);

    if (flag == kRetInvalidInput)
      logger_.printInfo("DenseFact: invalid input\n");
    else if (flag == kRetInvalidPivot)
      logger_.printInfo("DenseFact: invalid pivot\n");

    return;
  }
  HIPO_CLOCK_STOP(2, data_, kTimeFactoriseDenseFact);

  HIPO_CLOCK_START(2);
  if (serial) stack_.pushWork(sn);

  TSAN_ANNOTATE_HAPPENS_BEFORE(cliques_.syncAddress(sn));

  HIPO_CLOCK_STOP(2, data_, kTimeFactoriseTerminate);
}

bool Factorise::exceedsMemoryLimit(Int64 extra_bytes) const {
  if (FH_opt_.memory_limit >= kHighsInf) return false;
  return FH_opt_.base_memory + num_.heldBytes() + memory_.heldBytes() +
             extra_bytes >
         FH_opt_.memory_limit;
}

void Factorise::processTreeSerial() {
  stack_.init(S_.maxStackSize());
  for (Int sn = 0; sn < S_.sn(); ++sn) {
    processSupernode(sn);
  }
}

void Factorise::processTreeParallel() {
  highs::parallel::TaskGroup tg;
  // spawn roots
  for (Int sn = 0; sn < S_.sn(); ++sn) {
    if (S_.snParent(sn) == -1) {
      tg.spawn([=]() { processSupernode(sn); });
    }
  }
  tg.taskWait();
}

Int Factorise::run() {
  if (invalid_input_) return kRetInvalidInput;

  HIPO_CLOCK_CREATE;

  // The outputs reuse the memory of the previous factorisation. The values are
  // reset here, as with fresh vectors.
  total_reg_.assign(n_, 0.0);
  unreg_pivots_.assign(n_, 0.0);
  swaps_.assign(n_, 0);
  pivot_2x2_.assign(n_, 0.0);

  // one (empty) contribution per supernode; allocated only if there are more
  // supernodes than before
  cliques_.resize(S_.sn());

  // Layout of the factor: the frontal matrix of each supernode, one after the
  // other. factor_ reuses the memory of previous factorisations, and allocates
  // only if the layout needs more space.
  factor_.setLayout(S_.sn(), [&](Int sn) {
    const Int sn_size = S_.snStart(sn + 1) - S_.snStart(sn);
    const Int ldf = (Int)(S_.ptr(sn + 1) - S_.ptr(sn));
    return HybridHybridFormatHandler::frontalSize(ldf, sn_size, FH_opt_.nb);
  });

  if (FH_opt_.parallel_tree) {
    processTreeParallel();
  } else {
    processTreeSerial();
  }

  if (flag_stop_.load(std::memory_order_relaxed)) {
    // give back the cliques that were not assembled
    cliques_.giveAll();
    return out_of_memory_.load() ? kRetOutOfMemory : kRetGeneric;
  }

  permuteVector(total_reg_, S_.iperm());
  permuteVector(unreg_pivots_, S_.iperm());

  // complete the numerical object; the outputs are already in it
  num_.S_ = &S_;
  num_.factor_ = &factor_;
  num_.data_ = &data_;
  num_.options_ = &FH_opt_;
  num_.scratch_ = &scratch_;

  if (Int status = num_.prepare()) return status;

  HIPO_CLOCK_STOP(1, data_, kTimeFactorise);

  return kRetOk;
}

}  // namespace hipo
