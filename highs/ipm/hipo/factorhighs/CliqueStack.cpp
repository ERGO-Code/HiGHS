#include "CliqueStack.h"

#include <cassert>
#include <cstring>

namespace hipo {

void CliqueStack::reserve(Int64 size) {
  // the old stack is kept until its content is copied
  std::unique_ptr<double[]> alloc;
  double* stack = allocateAligned(alloc, size, kCacheAlignBytes);

  // the bottom part stays at the start, the top part moves to the new end
  const Int64 top_size = capacity_ - top_end_;
  const Int64 shift = size - capacity_;
  if (bottom_end_ > 0) std::memcpy(stack, stack_, bottom_end_ * sizeof(double));
  if (top_size > 0)
    std::memcpy(stack + top_end_ + shift, stack_ + top_end_,
                top_size * sizeof(double));
  for (SnPushed& s : pushed_)
    if (s.on_top) s.offset += shift;

  alloc_ = std::move(alloc);
  stack_ = stack;
  capacity_ = size;
  top_end_ += shift;
}

void CliqueStack::init(Int64 stack_size) {
  bottom_end_ = 0;
  top_end_ = capacity_;
  workspace_ = nullptr;
  worksize_ = 0;
  pushed_.clear();

  if (capacity_ < stack_size) reserve(stack_size);
}

double* CliqueStack::setup(Int64 clique_size, bool on_top, bool& reallocation) {
  // Clear workspace

  assert(!workspace_ && !worksize_);
  reallocation = false;
  work_on_top_ = on_top;

  if (clique_size > 0) {
    // This should not trigger reallocation, because init reserves the maximum
    // possible size of the stack.
    const Int64 free_space = top_end_ - bottom_end_;
    if (clique_size > free_space) {
      reallocation = true;
      reserve(capacity_ + clique_size - free_space);
    }

    // the workspace is at the free end of its part
    workspace_ =
        on_top ? stack_ + top_end_ - clique_size : stack_ + bottom_end_;
    worksize_ = clique_size;

    // initialize workspace to zero
    std::memset(workspace_, 0, worksize_ * sizeof(double));
  }

  return workspace_;
}

const double* CliqueStack::getChild(Int& child_sn) const {
  // Get the clique pushed last, in terms of supernode ID of the child and
  // pointer to its data.

  const SnPushed& child = pushed_.back();
  assert(child.on_top != work_on_top_ || !worksize_);
  child_sn = child.sn;
  return stack_ + child.offset;
}

const double* CliqueStack::peekChild(Int k, Int& child_sn) const {
  // Get the clique pushed k-th from the last (k = 0 is the last)

  assert(k >= 0 && k < (Int)pushed_.size());
  const SnPushed& child = pushed_[pushed_.size() - 1 - k];
  assert(child.on_top != work_on_top_ || !worksize_);
  child_sn = child.sn;
  return stack_ + child.offset;
}

void CliqueStack::popChild() {
  // Remove the clique pushed last, which is at the free end of its part

  const SnPushed& child = pushed_.back();
  if (child.on_top) {
    assert(child.offset == top_end_);
    top_end_ += child.size;
  } else {
    assert(child.offset + child.size == bottom_end_);
    bottom_end_ -= child.size;
  }
  pushed_.pop_back();
}

void CliqueStack::pushWork(Int sn) {
  // The workspace is already at the free end of its part: record it

  if (worksize_ > 0) {
    Int64 offset;
    if (work_on_top_) {
      top_end_ -= worksize_;
      offset = top_end_;
    } else {
      offset = bottom_end_;
      bottom_end_ += worksize_;
    }
    assert(stack_ + offset == workspace_);

    // keep track of supernodes pushed
    pushed_.push_back({sn, worksize_, offset, work_on_top_});
  }

  worksize_ = 0;
  workspace_ = nullptr;
}

}  // namespace hipo