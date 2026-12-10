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

  // Chunks below top are in use, chunks above top are empty. The new top is
  // stored only once the memory is there: if resize or new throws, the stack
  // is left as it was, and the buffers already pushed pop from their chunk.
  Int top = stack.top;
  Chunk* chunk = &stack.chunks[top];
  if (chunk->capacity - chunk->used < bytes) {
    // No room: move up if this chunk is in use, then grow the (empty) chunk.
    if (chunk->used > 0) {
      ++top;
      if ((Int)stack.chunks.size() == top) stack.chunks.resize(top + 1);
      chunk = &stack.chunks[top];
    }
    if (chunk->capacity < bytes) {
      // the old chunk is freed first, and capacity is reset so that it is
      // correct if new throws
      if (chunk->capacity > 0)
        held_bytes_ -=
            allocateAlignedSize<unsigned char>(chunk->capacity, kAlignment);
      chunk->data.reset();
      chunk->base = nullptr;
      chunk->capacity = 0;

      // Offsets from base are multiples of kAlignment, so every buffer is
      // aligned.
      chunk->base = allocateAligned(chunk->data, bytes, kAlignment);
      chunk->capacity = bytes;
      held_bytes_ += allocateAlignedSize<unsigned char>(bytes, kAlignment);
    }
  }
  stack.top = top;

  void* ptr = chunk->base + chunk->used;
  chunk->used += bytes;
  return ptr;
}

void ScratchArena::pop(Int thread, const void* ptr, Int64 bytes) {
  if (bytes == 0) return;

  Stack& stack = stacks_[thread];
  Chunk& chunk = stack.chunks[stack.top];
  // ptr must be the last buffer pushed (LIFO order)
  assert(chunk.used >= bytes);
  assert(ptr == chunk.base + chunk.used - bytes);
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
