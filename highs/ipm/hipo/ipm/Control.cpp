#include "Control.h"

#include <cassert>

#include "Status.h"
#include "parallel/HighsParallel.h"

namespace hipo {

void Control::setCallback(HighsCallback& callback) { callback_ = &callback; }
void Control::setTimer(const HighsTimer& timer) { timer_ = &timer; }
void Control::setOptions(const Options& options) { options_ = &options; }
void Control::setKktCheck(HighsKktCheck* kkt_check) {
  // kkt_check is a nullptr in HighsLpSolverObject instances where no
  // KKT check is required, but shouldn't be a nullptr in HiPO
  assert(kkt_check);
  kkt_check_ = kkt_check;
}

HighsCallback* Control::callback() const { return callback_; }
HighsKktCheck* Control::kktCheck() { return kkt_check_; }

double Control::elapsed() const { return timer_ ? timer_->read() : -1.0; }

bool Control::timeLimitReached() const {
  return options_ && options_->time_limit >= 0 &&
         elapsed() > options_->time_limit;
}

Int Control::interruptCheck(const Int ipm_iteration_count) const {
  HighsTaskExecutor::getThisWorkerDeque()->checkInterrupt();

  if (timeLimitReached()) return kStatusTimeLimit;

  if (callback_) {
    if (callback_->user_callback && callback_->active[kCallbackIpmInterrupt]) {
      callback_->clearHighsCallbackOutput();
      callback_->data_out.ipm_iteration_count = ipm_iteration_count;
      if (callback_->callbackAction(kCallbackIpmInterrupt, "IPM interrupt"))
        return kStatusUserInterrupt;
    }
  }

  return 0;
}

}  // namespace hipo
