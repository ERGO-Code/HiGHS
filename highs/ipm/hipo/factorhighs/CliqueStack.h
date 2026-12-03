#ifndef FACTORHIGHS_CLIQUE_STACK_H
#define FACTORHIGHS_CLIQUE_STACK_H

#include <memory>
#include <vector>

#include "ipm/hipo/auxiliary/AlignedMemory.h"
#include "ipm/hipo/auxiliary/IntConfig.h"

// Class to manage the stack of cliques when processing the elimination tree in
// serial.
//
// The stack has two parts: the bottom part grows from the start of the memory
// upwards, the top part from the end downwards, and the free space is in
// between. The clique of a supernode goes on the part given by the parity of
// its depth in the tree, so that its children are always on the other part.
// The clique is then built directly in its final position, and pushing it
// needs no copy.
//
// The stack is used as follows:
// - use init before each factorisation to empty the stack, providing the max
//   stack size. The memory is kept between factorisations and grows only if
//   needed. If the parameter is correct, there will be no reallocation of stack
//   during its operation.
// - use setup, with the size of the clique that is being computed and its part
//   of the stack, to reserve enough elements in the workspace, which are not
//   initialised. This also returns a pointer to write the new clique. The
//   workspace is the space at the free end of its part, where the clique is
//   computed and then stays.
// - use getChild to obtain information about the child clique that was pushed
//   last. This also returns a pointer to read the data of the child clique.
//   peekChild does the same for the k-th child clique from the last, without
//   removing any.
// - use popChild when the last child clique is no longer needed, to move on to
//   the next one.
// - use pushWork, with the ID of supernode that is being processed, when all
//   children clique have been assembled, the dense factorization is completed,
//   and the clique in the workspace is ready to be pushed onto the stack.

namespace hipo {

class CliqueStack {
  // memory as allocated, and stack_, its first kCacheAlignBytes boundary (see
  // AlignedMemory.h), with room for capacity_ entries
  std::unique_ptr<double[]> alloc_{};
  double* stack_ = nullptr;
  Int64 capacity_ = 0;

  // the bottom part is [0, bottom_end_), the top part is [top_end_, capacity_)
  Int64 bottom_end_ = 0;
  Int64 top_end_ = 0;

  double* workspace_ = nullptr;
  Int64 worksize_ = 0;
  bool work_on_top_ = false;

  struct SnPushed {
    Int sn;
    Int64 size;
    Int64 offset;
    bool on_top;
  };
  std::vector<SnPushed> pushed_{};

  // allocate room for size entries, keeping the content of both parts
  void reserve(Int64 size);

 public:
  void init(Int64 size);
  double* setup(Int64 clique_size, bool on_top, bool& reallocation);
  const double* getChild(Int& child_sn) const;
  const double* peekChild(Int k, Int& child_sn) const;
  void popChild();
  void pushWork(Int sn);

  // memory held, in bytes
  Int64 heldBytes() const {
    return capacity_ > 0
               ? allocateAlignedSize<double>(capacity_, kCacheAlignBytes) *
                     sizeof(double)
               : 0;
  }
};

}  // namespace hipo

// Example: sn 7, at even depth, has children 5,6, at odd depth. sn 4 is a
// sibling of 7, already processed. The stack looks like this:
//
// | - - - | - - - - - - - - - - - - - - | - | - - - - - - - |
// |   4   | b          free           t | 6 |       5       |
// | - - - | - - - - - - - - - - - - - - | - | - - - - - - - |
//
// where b and t are the free ends of the bottom and top parts.
// The information about the cliques pushed (in pushed_) is:
// (sn 4, bottom), (sn 5, top), (sn 6, top)
//
// sn 7 goes on the bottom part: its workspace starts at b. After a child
// clique is assembled, it is popped from the top part, by moving t up. After
// all children are assembled and the dense factorization is done, the stack
// looks like this:
//
// | - - - | - - - - - - - - - - - | - - - - - - - - - - - - - |
// |   4   |           7           | b         free          t |
// | - - - | - - - - - - - - - - - | - - - - - - - - - - - - - |
//
// The clique 7 is already in place: pushWork only records it, and the
// information in pushed_ is:
// (sn 4, bottom), (sn 7, bottom)

#endif
