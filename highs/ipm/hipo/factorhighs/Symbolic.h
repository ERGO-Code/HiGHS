#ifndef FACTORHIGHS_SYMBOLIC_H
#define FACTORHIGHS_SYMBOLIC_H

#include <vector>

#include "ipm/hipo/auxiliary/Auxiliary.h"
#include "ipm/hipo/auxiliary/IntConfig.h"
#include "ipm/hipo/auxiliary/Logger.h"

namespace hipo {

// Tasks of the parallel triangular solves: each task processes a set of
// supernodes, and the tasks form a tree of dependencies.
struct SolveSchedule {
  bool valid = false;

  // Roots of the tree to spawn
  std::vector<Int> roots;

  // sn_per_task[i] contains the supernodes to process as part of task i. They
  // are numbered in increasing order and must be processed in the given order,
  // to guarantee that dependencies are satisfied.
  std::vector<std::vector<Int>> sn_per_task;

  // task elimination tree, giving the tree of dependencies among tasks
  std::vector<Int> task_parent;

  // linked lists of children in the task tree: first and next child of a task,
  // -1 if none
  std::vector<Int> first_child;
  std::vector<Int> next_child;

  void clear();
  Int count() const { return task_parent.size(); }
};

// Tasks of the factorisation with tree parallelism: a task for each single node
// (large subtree), and a task for each group of small subtrees, processed in
// serial.
struct FactoriseSchedule {
  enum { kNoTask = -1, kSingleTask = -2 };

  // Roots of the tree to spawn
  std::vector<Int> roots;

  // kSingleTask, g if sn is the first head of group g (the highest index), or
  // kNoTask
  std::vector<Int> task;

  // Group g has the subtrees with heads group_heads[k], for k from
  // group_ptr[g] to group_ptr[g + 1] - 1. The subtree with head group_heads[k]
  // is made of the supernodes from group_first[k] to group_heads[k].
  std::vector<Int> group_ptr;
  std::vector<Int> group_heads;
  std::vector<Int> group_first;

  // The cliques of the heads of a group share one buffer, since they have the
  // same parent. The clique of group_heads[k] starts at group_clique_start[k],
  // aligned, and the buffer of group g holds group_clique_start[group_ptr[g]]
  // to group_clique_start[group_ptr[g + 1]].
  std::vector<Int64> group_clique_start;

  // largest stack of a subtree of a group, without the clique of its head
  Int64 max_group_stack{};

  // A chain is a maximal sequence of single nodes, each with exactly one
  // single child, apart from the bottom.
  // chain_child[sn] is the single child of sn in the same chain, -1 if sn is
  // the bottom of its chain (or not a single node). A chain starts at every
  // single node that is not the chain_child of its parent.
  std::vector<Int> chain_child;

  Int single_tasks{};
  Int chains{};
  Int recursion_depth{};

  bool hasTask(Int sn) const { return task[sn] != kNoTask; }
  bool isSingle(Int sn) const { return task[sn] == kSingleTask; }
  Int groups() const { return group_ptr.empty() ? 0 : group_ptr.size() - 1; }
  Int subtrees() const { return group_heads.size(); }
};

// Symbolic factorisation object
class Symbolic {
  // Statistics about symbolic factorisation
  Int n_{};
  Int64 nz_{};
  Int sn_{};
  double fillin_{};
  double flops_{};
  double spops_{};
  double critops_{};
  Int64 artificial_nz_{};
  double artificial_ops_{};
  double memory_estimate_{};
  Int largest_front_{};
  Int largest_sn_{};
  Int sn_size_1_{};
  Int sn_size_10_{};
  Int sn_size_100_{};

  double ops_solve_{};
  double critops_solve_{};

  // Inverse permutation
  std::vector<Int> iperm_{};

  // Sparsity pattern of each supernode of L
  std::vector<Int> rows_{};
  std::vector<Int64> ptr_{};
  // NB: difference (ptr_[sn+1] - ptr_[sn]) fits into Int

  // Supernodal elimination tree:
  // - sn_parent_[i] gives the parent of supernode i in the supernodal
  //   elimination tree
  std::vector<Int> sn_parent_{};

  // Supernode initial node:
  // - sn_start_[i] gives the first node in supernode i.
  //   Supernode i is made of nodes from sn_start_[i] to sn_start_[i+1]-1
  std::vector<Int> sn_start_{};

  // Relative indices of original columns wrt columns of L.
  // - relind_cols_[i] contains the relative indices of entry i, with respect to
  //   the numbering of the frontal matrix of the corresponding supernode.
  // - Given the row indices of the original matrix, rowsM:
  //   relind_cols_[i] = k implies that the i-th entry of the original matrix
  //   (which has original row index given by rowsM[i]) corresponds to the row
  //   in position k in the frontal matrix of the supernode corresponding to the
  //   column to which the i-th entry belongs.
  //   This is useful when assemblying the entries of the original matrix into
  //   the frontal matrix.
  std::vector<Int> relind_cols_{};

  // Relative indices of clique wrt parent supernode.
  // - relind_clique_[i] contains the local indices of the nonzero rows of the
  //   clique of the current supernode with respect to the numbering of the
  //   parent supernode.
  // - relind_clique_[i][j] = k implies that the row in position j in the clique
  //   of supernode i corresponds to the row in position k in the frontal matrix
  //   of supernode sn_parent_[i].
  //   This is useful when summing the generated elements from supernode i into
  //   supernode sn_parent_[i].
  std::vector<std::vector<Int>> relind_clique_{};

  // Number of consecutive sums that can be done in one contiguous loop.
  // - consecutive_sums_[i] contains information about the assembly of supernode
  //   i into the frontal matrix of its parent.
  // - consecutive_sums_[i][j] = k implies that, starting from index j of the
  //   clique of supernode i, k consecutive indices are found in the parent.
  //   The assembly uses it to split the columns of the clique into segments,
  //   each summed with one loop over contiguous entries.
  std::vector<std::vector<Int>> consecutive_sums_{};

  // Sign of each pivot (for indefinite factorisation)
  // - pivot_sign_[i] = 1  if pivot i is supposed to be positive.
  // - pivot_sign_[i] = -1 is pivot i is supposed to be negative.
  // This is used when regularising the pivots, to know the sign that the pivot
  // should have.
  std::vector<Int> pivot_sign_{};

  // Number of columns of the blocks of the frontal matrices and cliques
  Int block_size_{};

  Int64 max_stack_size_{};
  Int tree_depth_{};

  SolveSchedule solve_schedule_;
  FactoriseSchedule factorise_schedule_;

  // Parity of the depth of each supernode in the elimination tree
  // depth_parity_[sn] = 1 means that the depth is odd
  // depth_parity_[sn] = 0 means that the depth is even
  std::vector<HighsBool> depth_parity_{};

  // Linked lists of children in the supernodal elimination tree, in forward and
  // reverse order, used by every factorisation.
  std::vector<Int> first_child_{};
  std::vector<Int> next_child_{};
  std::vector<Int> first_child_reverse_{};
  std::vector<Int> next_child_reverse_{};

  // Identifies the analyse that filled this object: distinct for every analyse
  // in the process, 0 if there was none (the object is empty). Objects built
  // from the symbolic factorisation can be reused while it does not change.
  Int64 id_{};

  friend class Analyse;

 public:
  // provide const access to symbolic factorisation
  bool empty() const { return id_ == 0; }
  Int64 id() const { return id_; }
  Int64 nz() const { return nz_; }
  Int matrixNz() const { return relind_cols_.size(); }
  double flops() const { return flops_; }
  double spops() const { return spops_; }
  double critops() const { return critops_; }
  Int size() const { return n_; }
  Int blockSize() const { return block_size_; }
  Int sn() const { return sn_; }
  double fillin() const { return fillin_; }
  Int rows(Int64 i) const { return rows_[i]; }
  Int64 ptr(Int i) const { return ptr_[i]; }
  Int snStart(Int i) const { return sn_start_[i]; }
  Int snParent(Int i) const { return sn_parent_[i]; }
  Int relindCols(Int i) const { return relind_cols_[i]; }
  Int relindClique(Int i, Int j) const { return relind_clique_[i][j]; }
  Int consecutiveSums(Int i, Int j) const { return consecutive_sums_[i][j]; }
  Int cliqueSize(Int sn) const {
    return (Int)(ptr_[sn + 1] - ptr_[sn]) - (sn_start_[sn + 1] - sn_start_[sn]);
  }
  Int64 cliqueBlockStart(Int sn, Int bl) const {
    return diagStart(cliqueSize(sn), block_size_, bl);
  }
  Int64 cliqueEntries(Int sn) const {
    return blockedEntries(cliqueSize(sn), cliqueSize(sn), block_size_);
  }
  Int64 maxStackSize() const { return max_stack_size_; }
  Int largestFront() const { return largest_front_; }
  double solveTreeSpeedup() const { return ops_solve_ / critops_solve_; }
  double memoryEstimate() const { return memory_estimate_; }
  const std::vector<Int64>& ptr() const { return ptr_; }
  const std::vector<Int>& iperm() const { return iperm_; }
  const std::vector<Int>& snParent() const { return sn_parent_; }
  const std::vector<Int>& snStart() const { return sn_start_; }
  Int firstChild(Int sn) const { return first_child_[sn]; }
  Int nextChild(Int sn) const { return next_child_[sn]; }
  Int firstChildReverse(Int sn) const { return first_child_reverse_[sn]; }
  Int nextChildReverse(Int sn) const { return next_child_reverse_[sn]; }
  const std::vector<Int>& pivotSign() const { return pivot_sign_; }
  const SolveSchedule& solveSchedule() const { return solve_schedule_; }
  const FactoriseSchedule& factoriseSchedule() const {
    return factorise_schedule_;
  }
  HighsBool depthParity(Int sn) const { return depth_parity_[sn]; }

  void print(const Logger& logger, bool verbose = false) const;

  // memory held, in bytes
  Int64 heldBytes() const;
};

// Explanation of relative indices:
// Each supernode i corresponds to a frontal matrix Fi.
// The indices of the rows of Fi are called Ri.
// Ri contains the indices of the supernode
//  {sn_start_[i],...,sn_start_[i+1]-1}
// and then the indices of the clique, or generated element
// (i.e., the entries of the Schur complement that are modified).
//
// E.g., supernode i has the following structure:
//
//        2 3 4
//
//  2     x
//  3     x x
//  4     x x x
// ...
//  7     x x x
// ...
// 15     x x x
//
// The supernode is made of nodes {2,3,4}.
// The clique is made of indices {7,15}.
// The frontal matrix Fi has 5 rows which correspond to the rows of L given by
//  the indices Ri = {2,3,4,7,15}.
//
// The original matrix has the following structure instead
//
//        2 3 4
//
//  2     x
//  3     x x
//  4     x 0 x
// ...
//  7     x 0 0
// ...
// 15     x x 0
//
// The parent of supernode i is snParent[i] = p.
// Supernode p has the following structure:
//
//        7 8 9
//
// 7      x
// 8      x x
// 9      x x x
// ...
// 14     x x x
// 15     x x x
// 16
// 17     x x x
// 18
// 19     x x x
//
// The supernode is made of nodes {7,8,9}.
// The clique is made of indices {14,15,17,19}.
// The frontal matrix Fp has 7 rows which correspond to the rows of L given by
//  the indices Rp = {7,8,9,14,15,17,19}.
//
// The original matrix, for columns 2,3,4, has indices
//  {2,3,4,7,15,3,15,4}.
// relind_cols_, for entries corresponding to columns 2,3,4, has the relative
// position of these indices wrt the indices in Ri {2,3,4,7,15}, i.e.,
// {0,1,2,3,4,1,4,2}.
//
// relind_clique_[i] contains the relative position of the indices of the clique
// of supernode i {7,15} with respect to Rp {7,8,9,14,15,17,19}, i.e.,
// relind_clique_[i] = {0,4}.

// Explanation of consecutive sums:
// if relind_clique_[i] = {2,5,8,9,10,11,12,14}, there are (up to) 8 entries
// that need to be summed for each row of the clique. However, 5 of these
// indices are consecutive {8,9,10,11,12}. These consecutive entries can be
// summed with one loop over contiguous memory, which is more efficient than
// summing them one by one with indirect indexing. consecutive_sums_[i] would
// contain {1,1,5,4,3,2,1,1}, which means that, starting from a given index, we
// can find out how many consecutive entries follow. E.g., starting from index
// 4, consecutive_sums_[i][4] = 3, so the next 3 entries are summed in one go.

}  // namespace hipo

#endif