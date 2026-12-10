#include "ScratchArena.h"

#include <cassert>

#include "parallel/HighsParallel.h"

namespace hipo {

void ScratchArena::init() {
  // Without a task executor, everything runs on the calling thread.
  HighsSplitDeque* deque = HighsTaskExecutor::getThisWorkerDeque();
  const Int threads = deque ? deque->getNumWorkers() : 1;
  if ((Int)stacks_.size() < threads) stacks_.resize(threads);
}

bool ScratchArena::matchesThreads() const {
  HighsSplitDeque* deque = HighsTaskExecutor::getThisWorkerDeque();
  const Int threads = deque ? deque->getNumWorkers() : 1;
  return threads <= (Int)stacks_.size();
}

Int ScratchArena::thread() const {
  HighsSplitDeque* deque = HighsTaskExecutor::getThisWorkerDeque();
  const Int thread = deque ? deque->getOwnerId() : 0;
  assert(thread < (Int)stacks_.size());
  return thread;
}

void* ScratchArena::push(Int thread, Int64 bytes) {
  assert(bytes >= 0 && bytes % kAlignment == 0);
  if (bytes == 0) return nullptr;

  Stack& stack = stacks_[thread];
  if (stack.chunks.empty()) stack.chunks.resize(1);

  // Chunks below top are in use, chunks above top are empty.
  Chunk* chunk = &stack.chunks[stack.top];
  if (chunk->buffer.capacity() - chunk->used < bytes) {
    // No room: move up if this chunk is in use, then grow the (empty) chunk.
    // top moves only once the chunk is ready, so the stack stays consistent if
    // the allocation throws.
    Int next = stack.top;
    if (chunk->used > 0) {
      ++next;
      if ((Int)stack.chunks.size() == next) stack.chunks.resize(next + 1);
    }
    chunk = &stack.chunks[next];
    if (chunk->buffer.capacity() < bytes) {
      // the old memory is freed first, so it is not counted if new throws
      held_bytes_ -= chunk->buffer.heldBytes();
      chunk->buffer.reset(bytes);
      held_bytes_ += chunk->buffer.heldBytes();
    }
    stack.top = next;
  }

  // Offsets from the start of the chunk are multiples of kAlignment, so every
  // buffer is aligned.
  void* ptr = chunk->buffer.data() + chunk->used;
  chunk->used += bytes;
  return ptr;
}

void ScratchArena::pop(Int thread, const void* ptr, Int64 bytes) {
  if (bytes == 0) return;

  Stack& stack = stacks_[thread];
  Chunk& chunk = stack.chunks[stack.top];
  // ptr must be the last buffer pushed (LIFO order)
  assert(chunk.used >= bytes);
  assert(ptr == chunk.buffer.data() + chunk.used - bytes);
  (void)ptr;
  chunk.used -= bytes;
  if (chunk.used == 0 && stack.top > 0) --stack.top;
}

void ScratchArena::releaseAll() {
  for (Stack& stack : stacks_) {
    for (const Chunk& chunk : stack.chunks) {
      assert(chunk.used == 0);
      (void)chunk;
    }
    stack.chunks.clear();
    stack.top = 0;
  }
  held_bytes_ = 0;
}

}  // namespace hipo
