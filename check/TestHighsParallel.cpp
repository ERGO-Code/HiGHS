#include "HCheckConfig.h"

#if 0
#include <omp.h>
#endif

#if defined(_WIN32) || defined(_WIN64)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

#include <atomic>
#include <chrono>
#include <iostream>
#include <new>
#include <stdexcept>
#include <thread>

#ifdef __linux__
#include <dirent.h>
#endif

#include "Highs.h"
#include "catch.hpp"
#include "interfaces/highs_c_api.h"
#include "matrix_multiplication.hpp"
#include "parallel/HighsParallel.h"

using namespace highs;

const int numThreads = highs::parallel::available_core_count();
const bool dev_run = false;

int64_t fib_sequential(const int64_t n) {
  if (n <= 1) return 1;
  return fib_sequential(n - 1) + fib_sequential(n - 2);
}

int64_t fib(const int64_t n) {
  if (n <= 20) return fib_sequential(n);

  int64_t n1;
  parallel::spawn([&]() {
    n1 = fib(n - 1);
    TSAN_ANNOTATE_HAPPENS_BEFORE(&n1);
  });

  int64_t n2 = fib(n - 2);
  TSAN_ANNOTATE_HAPPENS_BEFORE(&n2);

  parallel::sync();

  TSAN_ANNOTATE_HAPPENS_AFTER(&n1);
  TSAN_ANNOTATE_HAPPENS_AFTER(&n2);
  // printf("fib(%ld) = %ld + %ld = %ld\n", n, n1, n2, n1 + n2);
  return n1 + n2;
}
#if 0
int64_t fib_omp(const int64_t n) {
  if (n <= 20) return fib_sequential(n);

  int64_t n1;
#pragma omp task shared(n1)
  n1 = fib_omp(n - 1);

  int64_t n2 = fib_omp(n - 2);

#pragma omp taskwait

  // printf("fib(%ld) = %ld + %ld = %ld\n", n, n1, n2, n1 + n2);
  return n1 + n2;
}

// matrix_multiplication_omp
// reference: https://computing.llnl.gov/tutorials/openMP/samples/C/omp_mm.c
void matrix_multiplication_omp(unsigned nthreads) {
  omp_set_num_threads(nthreads);

  int i, j, k;

#pragma omp parallel for private(i, j)
  for (i = 0; i < N; ++i) {
    for (j = 0; j < N; j++) {
      a[i][j] = i + j;
    }
  }

#pragma omp parallel for private(i, j)
  for (i = 0; i < N; ++i) {
    for (j = 0; j < N; j++) {
      b[i][j] = i * j;
    }
  }

#pragma omp parallel for private(i, j)
  for (i = 0; i < N; ++i) {
    for (j = 0; j < N; j++) {
      c[i][j] = 0;
    }
  }

#pragma omp parallel for private(i, j, k)
  for (i = 0; i < N; ++i) {
    for (j = 0; j < N; j++) {
      for (k = 0; k < N; k++) {
        c[i][j] += a[i][k] * b[k][j];
      }
    }
  }

  // int edge;

  //#pragma omp parallel shared(a, b, c, nthreads) private(i, j, k)
  //{
  //  #pragma omp single private(i, j)
  //  for(i = 0; i<N; i++) {
  //    #pragma omp task private(j) firstprivate(i) depend(out: edge)
  //    for (j=0; j<N; j++)
  //      a[i][j]= i+j;
  //  }

  //  #pragma omp single private(i, j)
  //  for(i = 0; i<N; i++) {
  //    #pragma omp task private(j) firstprivate(i) depend(out: edge)
  //    for (j=0; j<N; j++)
  //      b[i][j]= i*j;
  //  }

  //  #pragma omp single private(i, j)
  //  for(i = 0; i<N; i++) {
  //    #pragma omp task private(j) firstprivate(i) depend(out: edge)
  //    for (j=0; j<N; j++)
  //      c[i][j]= 0;
  //  }

  //  #pragma omp single private(i, j)
  //  for(i = 0; i<N; i++) {
  //    #pragma omp task private(j, k) firstprivate(i) depend(in: edge)
  //    for(j=0; j<N; j++) {
  //      for (k=0; k<N; k++) {
  //        c[i][j] += a[i][k] * b[k][j];
  //      }
  //    }
  //  }
  //}

  // std::cout << reduce_sum() << std::endl;
}
#endif
void matrix_multiplication_highs(unsigned nthreads) {
  // #pragma omp parallel for private(i, j)
  parallel::for_each(0, N, [&](HighsInt start, HighsInt end) {
    for (int i = start; i < end; ++i) {
      for (int j = 0; j < N; j++) {
        a[i][j] = i + j;
      }
    }
  });

  parallel::for_each(0, N, [&](HighsInt start, HighsInt end) {
    for (int i = start; i < end; ++i) {
      for (int j = 0; j < N; j++) {
        b[i][j] = i * j;
      }
    }
  });

  parallel::for_each(0, N, [&](HighsInt start, HighsInt end) {
    for (int i = start; i < end; ++i) {
      for (int j = 0; j < N; j++) {
        c[i][j] = 0;
      }
    }
  });

  parallel::for_each(0, N, [&](HighsInt start, HighsInt end) {
    for (int i = start; i < end; ++i) {
      for (int j = 0; j < N; j++) {
        for (int k = 0; k < N; k++) {
          c[i][j] += a[i][k] * b[k][j];
        }
      }
    }
  });
}
#if 0
std::chrono::microseconds measure_time_omp(unsigned num_threads) {
  auto beg = std::chrono::high_resolution_clock::now();
  matrix_multiplication_omp(num_threads);
  auto end = std::chrono::high_resolution_clock::now();
  return std::chrono::duration_cast<std::chrono::microseconds>(end - beg);
}
#endif
std::chrono::microseconds measure_time_highs(unsigned num_threads) {
  auto beg = std::chrono::high_resolution_clock::now();
  matrix_multiplication_highs(num_threads);
  auto end = std::chrono::high_resolution_clock::now();
  return std::chrono::duration_cast<std::chrono::microseconds>(end - beg);
}

int N = 0;
double **a = nullptr, **b = nullptr, **c = nullptr;

void matrix_multiplication(const std::string& model, const unsigned num_threads,
                           const unsigned num_rounds) {
  if (dev_run)
    std::cout << std::setw(12) << "size" << std::setw(12) << "runtime"
              << std::endl;

  for (int i = 128; i <= 512; i += 128) {
    N = i;

    allocate_matrix();

    double runtime{0.0};

    for (unsigned j = 0; j < num_rounds; ++j) {
#if 0
      if (model == "highs") {
        runtime += measure_time_highs(num_threads).count();
      } else if (model == "omp") {
        runtime += measure_time_omp(num_threads).count();
      } else
        assert(false);
#else
      runtime += measure_time_highs(num_threads).count();
#endif
    }

    if (dev_run)
      std::cout << std::setw(12) << N << std::setw(12)
                << runtime / num_rounds / 1e3 << std::endl;

    deallocate_matrix();
  }
}

TEST_CASE("MatrixMultHighs", "[parallel]") {
  HighsTaskExecutor::shutdown();
  parallel::initialize_scheduler(numThreads);
  if (dev_run) std::cout << "\nhighs workstealing for loop:" << std::endl;
  matrix_multiplication("highs", parallel::num_threads(), 1);
  HighsTaskExecutor::shutdown();
}

TEST_CASE("FibonacciTasksHighs", "[parallel]") {
  HighsTaskExecutor::shutdown();
  auto beg = std::chrono::high_resolution_clock::now();
  parallel::initialize_scheduler(numThreads);
  int64_t result = fib(41);
  auto end = std::chrono::high_resolution_clock::now();

  if (dev_run)
    std::cout << "time elapsed for fib(41) with HiGHS work stealing: "
              << (std::chrono::duration_cast<std::chrono::microseconds>(end -
                                                                        beg)
                      .count() /
                  1e3)
              << "ms" << std::endl;

  // REQUIRE(result == 4807526976);
  // REQUIRE(result == 20365011074);
  // fib 41
  REQUIRE(result == 267914296);
  HighsTaskExecutor::shutdown();
}

#if 0
TEST_CASE("MatrixMultOmp", "[parallel]") {
  if (dev_run)
    std::cout << "\nomp for loop:" << std::endl;
  matrix_multiplication("omp", numThreads, 1);
}
TEST_CASE("FibonacciTasksOmp", "[parallel]") {
  int64_t result;
  auto beg = std::chrono::high_resolution_clock::now();
#pragma omp parallel num_threads(numThreads)
  {
#pragma omp single
    { result = fib_omp(41); }
  }
  auto end = std::chrono::high_resolution_clock::now();

  if (dev_run)
    std::cout << "time elapsed for fib(41) with omp tasks: "
	      << (std::chrono::duration_cast<std::chrono::microseconds>(end - beg)
		  .count() / 1e3)
	      << "ms" << std::endl;

  // fib 41
  REQUIRE(result == 267914296);
}
#endif

// Test that consistently failed with
// > terminating due to uncaught exception of type HighsTask::Interrupt
// when compiled in debug.
// The outer group cancels its tasks; a cancelled task that is running throws
// HighsTask::Interrupt from taskWait, which ends it.

static void loseTime() {
  // volatile, so that the loop is not optimised away
  volatile long long total = 0;
  for (int i = 0; i < 1000; ++i) {
    total = total + i * i * i;
  }
}

static void nestedTask() {
  highs::parallel::TaskGroup tg;
  tg.spawn([]() { loseTime(); });
  tg.spawn([]() { loseTime(); });
  tg.taskWait();
}

TEST_CASE("CancelNestedTasks", "[parallel]") {
  highs::parallel::initialize_scheduler();

  for (int i = 0; i < 1000; ++i) {
    highs::parallel::TaskGroup tg;
    tg.spawn([]() { nestedTask(); });
    tg.spawn([]() { nestedTask(); });
    loseTime();
    tg.cancel();
    tg.taskWait();
  }

  HighsTaskExecutor::shutdown();
}

// Reproducer of issue 3946: an exception in a stolen task terminated the
// process instead of reaching the thread that syncs the task
TEST_CASE("ExceptionInStolenTask", "[parallel]") {
  HighsTaskExecutor::shutdown(true);
  highs::parallel::initialize_scheduler(2);
  const int mainId = HighsTaskExecutor::getThisWorkerDeque()->getOwnerId();

  std::atomic<bool> stolen{false};
  bool caught = false;
  try {
    highs::parallel::TaskGroup tg;
    // the oldest task is the one the other worker steals
    tg.spawn([&]() {
      if (HighsTaskExecutor::getThisWorkerDeque()->getOwnerId() == mainId)
        return;
      stolen = true;
      throw std::bad_alloc();
    });
    // Keep pushing tasks to give the other worker opportunities to wake
    // and steal the oldest task. Stop waiting after 10 s.
    tg.spawn([&]() {
      const auto start = std::chrono::steady_clock::now();
      while (!stolen && std::chrono::steady_clock::now() - start <
                            std::chrono::seconds(10)) {
        highs::parallel::TaskGroup inner;
        inner.spawn([]() {});
        inner.taskWait();
        std::this_thread::yield();
      }
    });
    tg.taskWait();
  } catch (const std::bad_alloc&) {
    caught = true;
  }
  REQUIRE(stolen);
  REQUIRE(caught);

  // the scheduler still runs tasks
  std::atomic<int> numRun{0};
  {
    highs::parallel::TaskGroup tg;
    for (int i = 0; i < 64; ++i) tg.spawn([&numRun]() { ++numRun; });
    tg.taskWait();
  }
  REQUIRE(numRun == 64);

  HighsTaskExecutor::shutdown(true);
}

// Spawns and syncs empty tasks until count reaches target, for at most 10 s,
// so that idle workers wake up and steal the older tasks of this thread
static bool pushUntil(const std::atomic<int>& count, int target) {
  const auto start = std::chrono::steady_clock::now();
  while (count < target) {
    if (std::chrono::steady_clock::now() - start > std::chrono::seconds(10))
      return false;
    highs::parallel::TaskGroup inner;
    inner.spawn([]() {});
    inner.taskWait();
    std::this_thread::yield();
  }
  return true;
}

// Two stolen tasks throw: taskWait throws the std::bad_alloc, whether it syncs
// that task first or finds it while draining the group
TEST_CASE("TaskWaitPrefersBadAlloc", "[parallel]") {
  HighsTaskExecutor::shutdown(true);
  highs::parallel::initialize_scheduler(3);

  for (int badAllocOnTop = 0; badAllocOnTop < 2; ++badAllocOnTop) {
    std::atomic<int> numThrown{0};
    bool caughtBadAlloc = false;
    highs::parallel::TaskGroup tg;
    // taskWait syncs the task spawned last first
    for (int i = 0; i < 2; ++i) {
      const bool onTop = i == 1;
      const bool badAlloc = badAllocOnTop ? onTop : !onTop;
      tg.spawn([&numThrown, badAlloc]() {
        ++numThrown;
        if (badAlloc) throw std::bad_alloc();
        throw std::runtime_error("not a memory error");
      });
    }
    REQUIRE(pushUntil(numThrown, 2));
    try {
      tg.taskWait();
    } catch (const std::bad_alloc&) {
      caughtBadAlloc = true;
    } catch (...) {
    }
    REQUIRE(caughtBadAlloc);
  }

  HighsTaskExecutor::shutdown(true);
}

// After a task throws, taskWait cancels the tasks of the group that have not
// started and waits for the running ones, leaving the deque as it found it
TEST_CASE("TaskWaitDrainsGroupAfterException", "[parallel]") {
  for (int numThreads = 1; numThreads <= 2; ++numThreads) {
    HighsTaskExecutor::shutdown(true);
    highs::parallel::initialize_scheduler(numThreads);
    HighsSplitDeque* deque = HighsTaskExecutor::getThisWorkerDeque();
    const int headBefore = deque->getCurrentHead();

    const int numTasks = 100;
    std::atomic<int> numRun{0};
    bool caught = false;
    {
      highs::parallel::TaskGroup tg;
      for (int i = 0; i < numTasks; ++i) tg.spawn([&numRun]() { ++numRun; });
      // spawned last, so synced first
      tg.spawn([]() { throw std::runtime_error("task exception"); });
      try {
        tg.taskWait();
      } catch (const std::runtime_error&) {
        caught = true;
      }
      REQUIRE(deque->getCurrentHead() == headBefore);
    }
    REQUIRE(caught);
    // with one thread no task is stolen, so the others are all cancelled
    if (numThreads == 1) REQUIRE(numRun == 0);

    // the scheduler still runs all tasks of a new group
    numRun = 0;
    {
      highs::parallel::TaskGroup tg;
      for (int i = 0; i < numTasks; ++i) tg.spawn([&numRun]() { ++numRun; });
      tg.taskWait();
    }
    REQUIRE(numRun == numTasks);
  }

  HighsTaskExecutor::shutdown(true);
}

TEST_CASE("AvailableCoreCount", "[parallel]") {
  unsigned int cores = highs::parallel::available_core_count();
  REQUIRE(cores > 0);
}

#if defined(_WIN32) || defined(_WIN64)
TEST_CASE("AffinityReducedCoreCount", "[parallel]") {
  // Initialize scheduler with full core count
  highs::parallel::initialize_scheduler();
  int initial_threads = highs::parallel::num_threads();

  // Restrict affinity to a single core
  DWORD_PTR original_mask, system_mask;
  GetProcessAffinityMask(GetCurrentProcess(), &original_mask, &system_mask);
  SetProcessAffinityMask(GetCurrentProcess(), 1);

  // available_core_count should now report 1
  unsigned int cores = highs::parallel::available_core_count();
  REQUIRE(cores == 1);
  REQUIRE(initial_threads >= static_cast<int>(cores));

  // Restore original affinity
  SetProcessAffinityMask(GetCurrentProcess(), original_mask);
  HighsTaskExecutor::shutdown();
}
#elif defined(__linux__)
TEST_CASE("AffinityReducedCoreCount", "[parallel]") {
  // Initialize scheduler with full core count
  highs::parallel::initialize_scheduler();
  int initial_threads = highs::parallel::num_threads();

  // Restrict affinity to a single core
  cpu_set_t original_set, restricted_set;
  sched_getaffinity(0, sizeof(original_set), &original_set);
  CPU_ZERO(&restricted_set);
  CPU_SET(0, &restricted_set);
  sched_setaffinity(0, sizeof(restricted_set), &restricted_set);

  // available_core_count should now report 1
  unsigned int cores = highs::parallel::available_core_count();
  REQUIRE(cores == 1);
  REQUIRE(initial_threads >= static_cast<int>(cores));

  // Restore original affinity
  sched_setaffinity(0, sizeof(original_set), &original_set);
  HighsTaskExecutor::shutdown();
}
#endif

// Spin until flag >= value. Returns false on timeout so a bug can't hang CI.
bool waitFor(const std::atomic<int>& flag, int value) {
  const auto start = std::chrono::steady_clock::now();
  while (flag.load() < value) {
    if (std::chrono::steady_clock::now() - start > std::chrono::seconds(30))
      return false;
    std::this_thread::yield();
  }
  return true;
}

long long parallelSum(HighsInt n) {
  std::atomic<long long> sum{0};
  highs::parallel::for_each(
      0, n,
      [&](HighsInt start, HighsInt end) {
        long long local = 0;
        for (HighsInt i = start; i < end; ++i) local += i;
        sum += local;
      },
      16);
  return sum.load();
}

struct ThreadResult {
  int threads_after_init = -1;
  long long sum_after_init = -1;
  int threads_after_reset = -1;
  long long sum_after_reset = -1;
  bool synced = true;
};

TEST_CASE("ParallelSchedulerIsPerThread", "[parallel]") {
  const int num_threads_A_first = 2;
  const int num_threads_A_second = 4;

  const int num_threads_B = 3;
  const HighsInt n = 1000;
  const long long expected_sum = (long long)n * (n - 1) / 2;

  std::atomic<int> init_done{0};
  std::atomic<int> reset_done{0};
  ThreadResult a, b;

  std::thread threadA([&]() {
    highs::parallel::initialize_scheduler(num_threads_A_first);
    a.threads_after_init = highs::parallel::num_threads();
    a.sum_after_init = parallelSum(n);
    init_done++;
    a.synced = waitFor(init_done, 2);

    HighsTaskExecutor::shutdown(true);
    reset_done++;

    highs::parallel::initialize_scheduler(num_threads_A_second);
    a.threads_after_reset = highs::parallel::num_threads();
    a.sum_after_reset = parallelSum(n);

    HighsTaskExecutor::shutdown(true);
  });

  std::thread threadB([&]() {
    highs::parallel::initialize_scheduler(num_threads_B);
    b.threads_after_init = highs::parallel::num_threads();
    b.sum_after_init = parallelSum(n);
    init_done++;

    b.synced = waitFor(reset_done, 1);
    b.threads_after_reset = highs::parallel::num_threads();
    b.sum_after_reset = parallelSum(n);

    HighsTaskExecutor::shutdown(true);
  });

  threadA.join();
  threadB.join();

  REQUIRE(a.synced);
  REQUIRE(b.synced);

  // Both threads got their own scheduler, with the correct sizes
  REQUIRE(a.threads_after_init == num_threads_A_first);
  REQUIRE(b.threads_after_init == num_threads_B);
  REQUIRE(a.sum_after_init == expected_sum);
  REQUIRE(b.sum_after_init == expected_sum);

  // A's reset did not affect B
  REQUIRE(b.threads_after_reset == num_threads_B);
  REQUIRE(b.sum_after_reset == expected_sum);

  HighsTaskExecutor::shutdown(true);

  // A really was reset
  REQUIRE(a.threads_after_reset == num_threads_A_second);
  REQUIRE(a.sum_after_reset == expected_sum);
}

#ifdef __linux__
static int numProcessThreads() {
  int n = 0;
  DIR* dir = opendir("/proc/self/task");
  if (!dir) return -1;  // no /proc: every count is -1, so the check passes
  while (readdir(dir)) n++;
  closedir(dir);
  return n - 2;  // "." and ".."
}

TEST_CASE("SchedulerDisposedAtThreadExit", "[parallel]") {
  // The thread ends without a reset, so only the dispose at thread exit stops
  // its scheduler's workers (#3904)
  const int baseline = numProcessThreads();
  const HighsInt n = 1000;
  long long sum = -1;
  std::thread thread([&]() {
    highs::parallel::initialize_scheduler(4);
    sum = parallelSum(n);
  });
  thread.join();
  REQUIRE(sum == (long long)n * (n - 1) / 2);

  // The workers are detached, so give them time to end
  auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
  while (numProcessThreads() > baseline &&
         std::chrono::steady_clock::now() < deadline)
    std::this_thread::sleep_for(std::chrono::milliseconds(10));
  REQUIRE(numProcessThreads() <= baseline);
}
#endif

TEST_CASE("issue-3637", "[parallel]") {
  const std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/flugpl.mps";
  Highs::resetThreadScheduler(true);
  REQUIRE(Highs::getThreadSchedulerNumThreads() == 0);
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  h.setOptionValue("threads", 2);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(Highs::getThreadSchedulerNumThreads() == 2);
  h.setOptionValue("threads", 1);
  REQUIRE(h.run() == HighsStatus::kError);
  Highs::resetThreadScheduler(true);
  REQUIRE(Highs::getThreadSchedulerNumThreads() == 0);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(Highs::getThreadSchedulerNumThreads() == 1);
  Highs::resetThreadScheduler(true);
}
