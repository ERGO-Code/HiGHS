#include "Factorise.h"

#include <algorithm>
#include <fstream>
#include <new>

#include "DataCollector.h"
#include "DenseKernels.h"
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
      stacks_{memory.stacks},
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

double* Factorise::getClique(Int sn, CliqueStack* stack, bool head_of_subtree,
                             Int group, bool parallel) {
  // Memory for the Schur complement comes from:
  // - CliqueStack, if the tree is serial, or within a subtree, apart from its
  //   head.
  // - CliquePool, for each head of a subtree in a group. The first head of the
  //   group reserves spaces for the cliques of every head in the group.
  // - CliquePool, for a single node.
  // The clique is zeroed, split among tasks if parallel; the buffer of a group
  // is zeroed when taken.
  HIPO_TIME_SCOPE(data_, kTimeFactorisePrepare);

  const bool clique_on_stack = stack && !head_of_subtree;
  const FactoriseSchedule& schedule = S_.factoriseSchedule();

  double* clique_ptr = nullptr;
  if (clique_on_stack) {
    bool reallocation = false;
    clique_ptr =
        stack->setup(S_.cliqueEntries(sn), S_.depthParity(sn), reallocation);
    if (reallocation) logger_.printInfo("Reallocation of CliqueStack\n");
    zeroFill(clique_ptr, S_.cliqueEntries(sn), parallel, data_);
  } else if (head_of_subtree) {
    assert(group >= 0);
    // first head of the group allocates buffer for the cliques of the whole
    // group
    const Int begin = schedule.group_ptr[group];
    const Int first_head = schedule.group_heads[begin];
    if (first_head == sn) {
      const Int end = schedule.group_ptr[group + 1];
      const Int count = end - begin;
      const Int64* start = &schedule.group_clique_start[begin];
      const Int64 bytes = (start[count] - start[0]) * (Int64)sizeof(double);
      if (exceedsMemoryLimit(bytes)) {
        out_of_memory_.store(true, std::memory_order_relaxed);
        flag_stop_.store(true, std::memory_order_relaxed);
        return nullptr;
      }
      cliques_.takeGroup(group, &schedule.group_heads[begin], start, count);
    }
    clique_ptr = cliques_.data(sn);
  } else {
    clique_ptr = cliques_.takeSingle(sn, S_.cliqueEntries(sn));
    zeroFill(clique_ptr, S_.cliqueEntries(sn), parallel, data_);
  }

  return clique_ptr;
}

const double* Factorise::getChildClique(Int child_sn, CliqueStack* stack) {
  // Child contribution is found in cliques_ for a single node, in the stack
  // otherwise.

  const bool single_node = !stack;
  const double* child_clique;

  if (single_node) {
    child_clique = cliques_.data(child_sn);
    if (!child_clique) {
      logger_.printInfo("Missing child supernode contribution\n");
      flag_stop_.store(true, std::memory_order_relaxed);
      return nullptr;
    }
  } else {
    Int child;
    child_clique = stack->getChild(child);
    assert(child == child_sn);
  }

  return child_clique;
}

void Factorise::freeChildClique(Int child_sn, CliqueStack* stack) {
  if (stack)
    stack->popChild();
  else
    cliques_.give(child_sn);
}

void Factorise::processSupernode(Int sn, CliqueStack* stack,
                                 bool head_of_subtree, Int group,
                                 highs::parallel::TaskGroup* children_tg) {
  // A failed allocation must not leave a task
  try {
    processSupernodeTask(sn, stack, head_of_subtree, group, children_tg);
  } catch (const std::bad_alloc&) {
    out_of_memory_.store(true, std::memory_order_relaxed);
    flag_stop_.store(true, std::memory_order_relaxed);
  }
}

void Factorise::processSupernodeTask(Int sn, CliqueStack* stack,
                                     bool head_of_subtree, Int group,
                                     highs::parallel::TaskGroup* children_tg) {
  // Assemble frontal matrix for supernode sn, perform partial factorisation and
  // store the result.
  // A single node of the parallel tree has no stack: the tasks of its children
  // were spawned in children_tg, apart from its chain child, which is already
  // done, and they leave their cliques in cliques_. Otherwise, sn is processed
  // in serial with stack, which holds the cliques of its children. Its clique
  // goes on the stack too, unless sn is the head of a subtree of a group, whose
  // clique goes in cliques_ for the parent.

  HIPO_TIME_SCOPE(data_, kTimeFactoriseOther);

  const bool single_node = !stack;
  const bool clique_on_stack = stack && !head_of_subtree;
  const FactoriseSchedule& schedule = S_.factoriseSchedule();

  // a single node has no stack, but has a TaskGroup; a head has a stack
  assert(stack ||
         (children_tg && schedule.task[sn] == FactoriseSchedule::kSingleTask));
  assert(!head_of_subtree || stack);

  if (flag_stop_.load(std::memory_order_relaxed)) return;
  // Called from parallel tasks, so the stop callback must be thread safe. In a
  // group, it is checked once per group, by processGroup.
  if (group == -1 && FH_opt_.stopRequested()) {
    flag_stop_.store(true, std::memory_order_relaxed);
    return;
  }

  // true if child has a task in children_tg, to sync before assembling it
  const Int chain_child = single_node ? schedule.chain_child[sn] : -1;
  auto has_task = [&](Int child) {
    return single_node && child != chain_child &&
           schedule.task[child] != FactoriseSchedule::kNoTask;
  };

  // wait for the task of the last child, before starting the parent
  const Int last_child = S_.firstChildReverse(sn);
  if (last_child != -1 && has_task(last_child)) {
    HIPO_TIME_SCOPE(data_, kTimeFactoriseWaitTree);
    children_tg->sync();
  }

  // ===================================================
  // Prepare frontal matrix and clique
  // ===================================================
  // Stop if the memory held, with the new clique of a single node, would
  // exceed the memory limit. Not checked in a group, whose stack and buffer
  // are already allocated.
  const Int64 clique_bytes =
      single_node ? S_.cliqueEntries(sn) * (Int64)sizeof(double) : 0;
  if (group == -1 && exceedsMemoryLimit(clique_bytes)) {
    out_of_memory_.store(true, std::memory_order_relaxed);
    flag_stop_.store(true, std::memory_order_relaxed);
    return;
  }

  // no node parallelism in the groups of the parallel tree
  const bool parallel_node =
      FH_opt_.parallel_node && (single_node || !FH_opt_.parallel_tree);

  double* clique_ptr =
      getClique(sn, stack, head_of_subtree, group, parallel_node);
  if (flag_stop_.load(std::memory_order_relaxed)) return;

  // Initialise the frontal matrix
  const FactoriseOutputs outputs{total_reg_.data(), unreg_pivots_.data(),
                                 swaps_.data(), pivot_2x2_.data()};
  HybridHybridFormatHandler FH(S_, sn, data_, factor_[sn], clique_ptr, FH_opt_,
                               outputs, parallel_node);

  // ===================================================
  // Assemble original matrix M into frontal
  // ===================================================
  {
    HIPO_TIME_SCOPE(data_, kTimeFactoriseAssembleOriginal);
    FH.assembleOriginal(matrix_.ptr().data(), matrix_.src().data(), val_input_);
  }

  // ===================================================
  // Sync and assemble children
  // ===================================================
  for (Int child_sn = S_.firstChildReverse(sn); child_sn != -1;
       child_sn = S_.nextChildReverse(child_sn)) {
    // Children are always summed from last to first.

    if (single_node) {
      // sync with the task of the child, apart from the last child, which
      // was synced already
      if (child_sn != last_child && has_task(child_sn)) {
        HIPO_TIME_SCOPE(data_, kTimeFactoriseWaitTree);
        children_tg->sync();
      }
      if (flag_stop_.load(std::memory_order_relaxed)) return;
      TSAN_ANNOTATE_HAPPENS_AFTER(cliques_.syncAddress(child_sn));
    }

    const double* child_clique = getChildClique(child_sn, stack);
    if (flag_stop_.load(std::memory_order_relaxed)) return;

    FH.assembleChild(child_sn, child_clique, scratch_);

    freeChildClique(child_sn, stack);
  }

  if (flag_stop_.load(std::memory_order_relaxed)) return;

  // ===================================================
  // Partial factorisation
  // ===================================================
  // threshold for regularisation
  const double reg_thresh = M_norm1_ * kDynamicDiagCoeff;

  if (Int flag = FH.denseFactorise(reg_thresh, &static_reg_[S_.snStart(sn)],
                                   scratch_, parallel_node)) {
    flag_stop_.store(true, std::memory_order_relaxed);

    if (flag == kRetInvalidInput)
      logger_.printInfo("DenseFact: invalid input\n");
    else if (flag == kRetInvalidPivot)
      logger_.printInfo("DenseFact: invalid pivot\n");

    return;
  }

  if (clique_on_stack) stack->pushWork(sn);
  TSAN_ANNOTATE_HAPPENS_BEFORE(cliques_.syncAddress(sn));
}

void Factorise::processTask(Int sn) {
  // Run the task of sn, which is the top of a chain of single nodes or the
  // first head of a group
  const Int task = S_.factoriseSchedule().task[sn];
  assert(task != FactoriseSchedule::kNoTask);
  if (task == FactoriseSchedule::kSingleTask)
    processSingleChain(sn);
  else
    processGroup(task);
}

void Factorise::processSingleChain(Int top) {
  // Process the chain of single nodes that starts at top: each node has one
  // single child, its chain child, apart from the bottom (a chain of one node
  // is a single node on its own). The tasks of the children of the chain,
  // apart from the chain children, are spawned first, from the top down. Then
  // the nodes are processed from the bottom up, each syncing the tasks of its
  // own children, which are the last ones spawned. So the recursion does not
  // grow along the chain.
  HIPO_TIME_SCOPE(data_, kTimeFactoriseOther);
  const FactoriseSchedule& schedule = S_.factoriseSchedule();
  highs::parallel::TaskGroup tg;

  Int sn = top;
  while (true) {
    const Int chain_child = schedule.chain_child[sn];
    for (Int child = S_.firstChild(sn); child != -1;
         child = S_.nextChild(child)) {
      if (child != chain_child &&
          schedule.task[child] != FactoriseSchedule::kNoTask)
        tg.spawn([=]() { processTask(child); });
    }
    if (chain_child == -1) break;
    sn = chain_child;
  }

  // sn is the bottom of the chain
  while (true) {
    processSupernode(sn, nullptr, false, -1, &tg);
    if (sn == top || flag_stop_.load(std::memory_order_relaxed)) break;
    sn = S_.snParent(sn);
  }
}

void Factorise::processGroup(Int group) {
  // Process the subtrees of the group in serial, on the stack of this thread.
  // Nothing here waits, so no other task runs on this thread meanwhile, and the
  // stack is empty at the start of each subtree.
  if (flag_stop_.load(std::memory_order_relaxed)) return;
  HIPO_TIME_SCOPE(data_, kTimeFactoriseOther);
  if (FH_opt_.stopRequested()) {
    flag_stop_.store(true, std::memory_order_relaxed);
    return;
  }

  const FactoriseSchedule& schedule = S_.factoriseSchedule();
  CliqueStack& stack = stacks_[scratch_.thread()];
  assert(stack.empty());

  const Int begin = schedule.group_ptr[group];
  const Int end = schedule.group_ptr[group + 1];
  for (Int k = begin; k < end; ++k) {
    const Int head = schedule.group_heads[k];
    const Int first = schedule.group_first[k];
    for (Int sn = first; sn <= head; ++sn) {
      processSupernode(sn, &stack, sn == head, group, nullptr);
      if (flag_stop_.load(std::memory_order_relaxed)) return;
    }
  }
}

bool Factorise::exceedsMemoryLimit(Int64 extra_bytes) const {
  if (FH_opt_.memory_limit >= kHighsInf) return false;
  return num_.heldBytes() + memory_.heldBytes() + extra_bytes >
         FH_opt_.memory_limit;
}

void Factorise::processTreeSerial() {
  if (stacks_.empty()) stacks_.resize(1);
  CliqueStack& stack = stacks_[0];
  stack.init(S_.maxStackSize());
  for (Int sn = 0; sn < S_.sn(); ++sn) {
    processSupernode(sn, &stack, false, -1, nullptr);
  }
}

bool Factorise::initGroupStacks() {
  // One stack per thread for the groups, allocated before any task starts.
  // Return false if they would exceed the memory limit.
  const Int64 size = S_.factoriseSchedule().max_group_stack;
  const Int threads = highs::parallel::num_threads();
  if ((Int)stacks_.size() < threads) stacks_.resize(threads);

  Int64 extra_bytes = 0;
  for (Int t = 0; t < threads; ++t) {
    extra_bytes += std::max((Int64)0, size - stacks_[t].capacity()) *
                   (Int64)sizeof(double);
  }
  if (exceedsMemoryLimit(extra_bytes)) return false;

  for (Int t = 0; t < threads; ++t) stacks_[t].init(size);
  return true;
}

void Factorise::processTreeParallel() {
  if (!initGroupStacks()) {
    out_of_memory_.store(true, std::memory_order_relaxed);
    flag_stop_.store(true, std::memory_order_relaxed);
    return;
  }

  // The roots are single nodes or small roots, each with its own task. The
  // other roots are spawned, and the first one runs on this thread, which
  // otherwise would only wait.
  highs::parallel::TaskGroup tg;
  Int first_root = -1;
  for (Int sn = 0; sn < S_.sn(); ++sn) {
    if (S_.snParent(sn) != -1) continue;
    if (first_root == -1)
      first_root = sn;
    else
      tg.spawn([=]() { processTask(sn); });
  }
  if (first_root != -1) processTask(first_root);
  HIPO_TIME_SCOPE(data_, kTimeFactoriseWaitTree);
  tg.taskWait();
}

Int Factorise::run() {
  if (invalid_input_) return kRetInvalidInput;

  HIPO_CLOCK_CREATE;
  HIPO_TIME_SCOPE(data_, kTimeFactoriseOther);

  // The outputs reuse the memory of the previous factorisation. The values are
  // reset here, as with fresh vectors.
  total_reg_.assign(n_, 0.0);
  unreg_pivots_.assign(n_, 0.0);
  swaps_.assign(n_, 0);
  pivot_2x2_.assign(n_, 0.0);

  // one (empty) contribution per supernode and group; allocated only if there
  // are more than before
  cliques_.resize(S_.sn(), S_.factoriseSchedule().groups());

  // Layout of the factor: the frontal matrix of each supernode, one after the
  // other. factor_ reuses the memory of previous factorisations, and allocates
  // only if the layout needs more space.
  factor_.setLayout(S_.sn(), [&](Int sn) {
    const Int sn_size = S_.snStart(sn + 1) - S_.snStart(sn);
    const Int ldf = (Int)(S_.ptr(sn + 1) - S_.ptr(sn));
    return HybridHybridFormatHandler::frontalEntries(ldf, sn_size, FH_opt_.nb);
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
