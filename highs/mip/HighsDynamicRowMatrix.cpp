/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsDynamicRowMatrix.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <numeric>

HighsDynamicRowMatrix::HighsDynamicRowMatrix(HighsInt ncols) {
  AheadPos_.resize(ncols, -1);
  AheadNeg_.resize(ncols, -1);
}
/// adds a row to the matrix with the given values and returns its index
HighsInt HighsDynamicRowMatrix::addRow(HighsInt* Rindex, double* Rvalue,
                                       HighsInt Rlen, bool linkCols) {
  HighsInt rowindex;
  HighsInt start;
  HighsInt end;

  // insert the row in an existing empty space or append the values to the end
  // if no space that is large enough exists
  std::set<std::pair<HighsInt, HighsInt>>::iterator it;
  if (freespaces_.empty() || (it = freespaces_.lower_bound(std::make_pair(
                                  Rlen, HighsInt{-1}))) == freespaces_.end()) {
    start = ARindex_.size();
    end = start + Rlen;

    ARindex_.resize(end);
    ARvalue_.resize(end);
  } else {
    std::pair<HighsInt, HighsInt> freeslot = *it;
    freespaces_.erase(it);

    start = freeslot.second;
    end = start + Rlen;
    // if the space was not completely occupied, we register the remainder of
    // it again in the priority queue
    if (freeslot.first > Rlen) {
      freespaces_.emplace(freeslot.first - Rlen, end);
    }
  }

  // register the range of values for this row with a reused or a new index
  if (deletedrows_.empty()) {
    rowindex = ARrange_.size();
    ARrange_.emplace_back(start, end);
    firstRowLink_.emplace_back();
  } else {
    rowindex = deletedrows_.back();
    deletedrows_.pop_back();
    ARrange_[rowindex].first = start;
    ARrange_[rowindex].second = end;
  }
  firstRowLink_[rowindex] = linkCols ? -1 : kUnlinked;

  // now add the nonzeros in the order sorted by the index value
  for (HighsInt i = start; i != end; ++i) {
    ARindex_[i] = Rindex[i - start];
    ARvalue_[i] = Rvalue[i - start];
  }

  // link the row values to the columns
  if (!linkCols) return rowindex;

  for (HighsInt i = start; i != end; ++i) {
    const HighsInt col = ARindex_[i];
    HighsInt& head = ARvalue_[i] > 0 ? AheadPos_[col] : AheadNeg_[col];
    ColumnLink link{rowindex, i, -1, head, firstRowLink_[rowindex]};
    HighsInt slot;
    if (firstFreeLink_ == -1) {
      slot = static_cast<HighsInt>(links_.size());
      links_.push_back(link);
    } else {
      slot = firstFreeLink_;
      firstFreeLink_ =  links_[slot].nextInRow;
      links_[slot] = link;
    }
    if (head != -1) links_[head].prev = slot;
    head = slot;
    firstRowLink_[rowindex] = head;
  }

  return rowindex;
}

void HighsDynamicRowMatrix::unlinkColumns(HighsInt rowindex) {
  HighsInt slot = firstRowLink_[rowindex];
  if (slot == kUnlinked) return;
  while (slot != -1) {
    ColumnLink& link = links_[slot];
    if (link.next != -1) links_[link.next].prev = link.prev;
    if (link.prev != -1) {
      links_[link.prev].next = link.next;
    } else {
      HighsInt col = ARindex_[link.pos];
      HighsInt& head = ARvalue_[link.pos] > 0 ? AheadPos_[col] : AheadNeg_[col];
      assert(head == slot);
      head = link.next;
    }
    HighsInt nextInRow = link.nextInRow;
    link.nextInRow = firstFreeLink_;
    firstFreeLink_ = slot;
    slot = nextInRow;
  }
  firstRowLink_[rowindex] = kUnlinked;
}

/// removes the row with the given index from the matrix, afterwards the index
/// can be reused for new rows
void HighsDynamicRowMatrix::removeRow(HighsInt rowindex) {
  HighsInt start = ARrange_[rowindex].first;
  HighsInt end = ARrange_[rowindex].second;

  unlinkColumns(rowindex);

  // register the space of the deleted row and the index so that it can be
  // reused
  deletedrows_.push_back(rowindex);
  freespaces_.emplace(end - start, start);

  // set the range to -1,-1 to indicate a deleted row
  ARrange_[rowindex].first = -1;
  ARrange_[rowindex].second = -1;
}
