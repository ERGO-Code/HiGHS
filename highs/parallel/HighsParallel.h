/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef HIGHS_PARALLEL_H_
#define HIGHS_PARALLEL_H_

#include <exception>

#include "parallel/HighsMutex.h"
#include "parallel/HighsTaskExecutor.h"

namespace highs {

namespace parallel {

using mutex = HighsMutex;

// Returns the number of physical cores available to this process,
// respecting the OS affinity mask. Slow on Linux (opens two sysfs files
// per CPU), so do not call it per solve.
unsigned int available_core_count();

inline void initialize_scheduler(int numThreads = 0) {
  // A running scheduler ignores numThreads, so skip the slow core count
  if (numThreads == 0 && !HighsTaskExecutor::isRunning()) {
#ifdef HIGHS_NO_DEFAULT_THREADS
    numThreads = 1;
#else
    numThreads = available_core_count();
#endif
  }
  HighsTaskExecutor::initialize(numThreads);
}

inline int num_threads() {
  return HighsTaskExecutor::getThisWorkerDeque()->getNumWorkers();
}

inline int thread_num() {
  return HighsTaskExecutor::getThisWorkerDeque()->getOwnerId();
}

// Prefer TaskGroup: a bare spawn/sync pair is not drained if an exception
// passes between them
template <typename F>
void spawn(HighsSplitDeque* localDeque, F&& f) {
  localDeque->push(std::forward<F>(f));
}

template <typename F>
void spawn(F&& f) {
  spawn(HighsTaskExecutor::getThisWorkerDeque(), std::forward<F>(f));
}

inline void sync(HighsSplitDeque* localDeque) {
  std::pair<HighsSplitDeque::Status, HighsTask*> popResult = localDeque->pop();
  switch (popResult.first) {
    case HighsSplitDeque::Status::kEmpty:
      assert(false);
      // fall through
    case HighsSplitDeque::Status::kOverflown:
      // when the local deque is overflown the task has been executed during
      // spawn already
      break;
    case HighsSplitDeque::Status::kStolen:
      HighsTaskExecutor::sync_stolen_task(localDeque, popResult.second);
      break;
    case HighsSplitDeque::Status::kWork:
      popResult.second->run();
  }
}

inline void sync() { sync(HighsTaskExecutor::getThisWorkerDeque()); }

// Every exit from the scope of a TaskGroup, other than by an exception, must
// sync all its tasks, with sync() or taskWait(). To drop the remaining tasks,
// call cancel() and then taskWait().
class TaskGroup {
  HighsSplitDeque* workerDeque;
  int dequeHead;

#ifndef NDEBUG
  // True if an exception is currently propagating
  static bool exceptionUnwinding() {
#if __cplusplus >= 201703L || (defined(_MSVC_LANG) && _MSVC_LANG >= 201703L)
    return std::uncaught_exceptions() > 0;
#else
    return std::uncaught_exception();
#endif
  }
#endif

 public:
  TaskGroup() {
    workerDeque = HighsTaskExecutor::getThisWorkerDeque();
    dequeHead = workerDeque->getCurrentHead();
  }

  TaskGroup(const TaskGroup&) = delete;
  TaskGroup& operator=(const TaskGroup&) = delete;

  template <typename F>
  void spawn(F&& f) const {
    highs::parallel::spawn(workerDeque, std::forward<F>(f));
  }

  // syncs the task spawned last; if it throws, the remaining tasks are left to
  // the destructor, which drops their exceptions, bad_alloc included
  void sync() const {
    assert(workerDeque->getCurrentHead() > dequeHead);
    highs::parallel::sync(workerDeque);
  }

  // syncs all tasks of the group; if one throws, the remaining ones are
  // cancelled and waited for before the exception propagates, and a bad_alloc
  // among them takes precedence
  void taskWait() const {
    try {
      while (workerDeque->getCurrentHead() > dequeHead)
        highs::parallel::sync(workerDeque);
      workerDeque->checkInterrupt();
    } catch (const HighsTask::Interrupt&) {
      workerDeque->cancelAndDrain(dequeHead, nullptr);
      throw;
    } catch (...) {
      std::exception_ptr exception = std::current_exception();
      workerDeque->cancelAndDrain(dequeHead, &exception);
      std::rethrow_exception(exception);
    }
  }

  void cancel() { workerDeque->cancelFrom(dequeHead); }

  // tasks left here are cancelled and waited for, and their exceptions are
  // dropped: the destructor never throws
  ~TaskGroup() {
    if (workerDeque->getCurrentHead() > dequeHead) {
      workerDeque->cancelAndDrain(dequeHead, nullptr);

      assert(exceptionUnwinding() &&
             "TaskGroup left with unsynced tasks: call taskWait or sync "
             "before leaving its scope");
    }
  }
};

template <typename F>
void for_each(HighsInt start, HighsInt end, F&& f, HighsInt grainSize = 1) {
  if (end - start <= grainSize) {
    f(start, end);
  } else {
    TaskGroup tg;

    do {
      HighsInt split = (start + end) >> 1;
      tg.spawn([split, end, grainSize, &f]() {
        for_each(split, end, f, grainSize);
      });
      end = split;
    } while (end - start > grainSize);

    f(start, end);
    tg.taskWait();
  }
}

}  // namespace parallel

}  // namespace highs

#endif
