#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

#include "HCheckConfig.h"
#include "Highs.h"
#include "HighsExternalApi.h"
#include "catch.hpp"
#include "lp_data/HConst.h"
#include "lp_data/HighsCallback.h"

const bool dev_run = false;  // true;//

const double egout_optimal_objective = 568.1007;
const double egout_objective_target = 610;
const HighsInt adlittle_ipm_iteration_limit = 5;
const HighsInt adlittle_simplex_iteration_limit = 30;
const HighsInt adlittle_pdlp_iteration_limit = 1;
const HighsInt simplex_callback_frequency = 5;
const HighsInt primal1_qp_iteration_limit = 5;

const HighsInt kLogBufferSize = kIoBufferSize;
const HighsInt kUserCallbackNoData = -1;
const HighsInt kUserCallbackData = 99;

char printed_log[kLogBufferSize];

using std::memset;
using std::strcmp;
using std::strcpy;
using std::strlen;
using std::strncmp;
using std::strstr;

struct MipData {
  HighsInt num_col;
  HighsVarType* integrality;
};

struct UserMipSolution {
  double optimal_objective_value;
  std::vector<double> optimal_solution;
  HighsInt require_external_solution_query_origin;
};

// Callback that saves message for comparison
HighsCallbackFunctionType myLogCallback =
    [](int callback_type, const std::string& message,
       const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
       void* user_callback_data) { strcpy(printed_log, message.c_str()); };

HighsCallbackFunctionType userMipSolutionCallback =
    [](int callback_type, const std::string& message,
       const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
       void* user_callback_data) {
      if (dev_run) {
        printf(
            "MipSolutionCallback with objective = %15.8g and bounds [%15.8g, "
            "%15.8g]",
            data_out->objective_function_value, data_out->mip_dual_bound,
            data_out->mip_primal_bound);
        MipData callback_data = *(static_cast<MipData*>(user_callback_data));
        HighsInt num_col = callback_data.num_col;
        HighsVarType* integrality = callback_data.integrality;
        HighsInt num_integer = 0;
        for (HighsInt iCol = 0; iCol < num_col; iCol++)
          if (integrality[iCol] == HighsVarType::kInteger) num_integer++;
        if (num_integer < 50) {
          printf(" and solution [");
          for (HighsInt iCol = 0; iCol < num_col; iCol++) {
            if (integrality[iCol] != HighsVarType::kInteger) continue;
            double value = data_out->mip_solution[iCol];
            if (std::abs(value) < 1e-5) {
              printf("0");
            } else if (std::abs(value - 1) < 1e-5) {
              printf("1");
            } else {
              bool printed = false;
              for (HighsInt k = 2; k < 10; k++) {
                if (std::abs(value - k) < 1e-5) {
                  printf("%1d", int(k));
                  printed = true;
                }
              }
              if (printed) continue;
              for (HighsInt k = 10; k < 999; k++) {
                if (std::abs(value - k) < 1e-5) {
                  printf(" %d ", int(k));
                  printed = true;
                }
              }
              if (printed) continue;
              printf("*");
            }
          }
          printf("]\n");
        } else {
          printf("\n");
        }
        fflush(stdout);
      }
    };

HighsCallbackFunctionType userInterruptCallback =
    [](int callback_type, const std::string& message,
       const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
       void* user_callback_data) {
      // Extract local_callback_data from user_callback_data unless it
      // is nullptr
      if (callback_type == kCallbackMipImprovingSolution) {
        // Use local_callback_data to maintain the objective value from
        // the previous callback
        assert(user_callback_data);
        // Extract the double value pointed to from void* user_callback_data
        const double local_callback_data = *(double*)user_callback_data;
        if (dev_run)
          printf(
              "userCallback(type %2d; data %11.4g): %s with objective %g and "
              "solution[0] = %g\n",
              callback_type, local_callback_data, message.c_str(),
              data_out->objective_function_value, data_out->mip_solution[0]);
        REQUIRE(local_callback_data >= data_out->objective_function_value);
        // Update the double value pointed to from void* user_callback_data
        *(double*)user_callback_data = data_out->objective_function_value;
      } else if (callback_type == kCallbackSimplexInterrupt) {
        int first_iteration_count = *(static_cast<int*>(user_callback_data));
        int iteration_count_difference =
            data_out->simplex_iteration_count - first_iteration_count;
        REQUIRE(iteration_count_difference % simplex_callback_frequency == 0);
        if (dev_run)
          printf(
              "userInterruptCallback(type %2d; data %2d): %s with iteration "
              "count = "
              "%d\n",
              callback_type, first_iteration_count, message.c_str(),
              int(data_out->simplex_iteration_count));
        data_in->user_interrupt = data_out->simplex_iteration_count >
                                  adlittle_simplex_iteration_limit;
      } else {
        const int local_callback_data =
            user_callback_data ? static_cast<int>(reinterpret_cast<intptr_t>(
                                     user_callback_data))
                               : kUserCallbackNoData;
        if (user_callback_data) {
          REQUIRE(local_callback_data == kUserCallbackData);
        } else {
          REQUIRE(local_callback_data == kUserCallbackNoData);
        }
        if (callback_type == kCallbackLogging) {
          if (dev_run) printf("Callback: %s", message.c_str());
          //            printf("userInterruptCallback(type %2d; data %2d): %s",
          //                   callback_type, local_callback_data,
          //                   message.c_str());
        } else if (callback_type == kCallbackIpmInterrupt) {
          if (dev_run)
            printf(
                "userInterruptCallback(type %2d; data %2d): %s with iteration "
                "count = "
                "%d\n",
                callback_type, local_callback_data, message.c_str(),
                int(data_out->ipm_iteration_count));
          data_in->user_interrupt =
              data_out->ipm_iteration_count > adlittle_ipm_iteration_limit;
        } else if (callback_type == kCallbackPdlpInterrupt) {
          if (dev_run)
            printf(
                "userInterruptCallback(type %2d; data %2d): %s with iteration "
                "count = "
                "%d\n",
                callback_type, local_callback_data, message.c_str(),
                int(data_out->pdlp_iteration_count));
          data_in->user_interrupt =
              data_out->pdlp_iteration_count > adlittle_pdlp_iteration_limit;
        } else if (callback_type == kCallbackMipInterrupt) {
          if (dev_run)
            printf(
                "userInterruptCallback(type %2d; data %2d): %s with Bounds "
                "(%11.4g, %11.4g); Gap = %11.4g; Objective = "
                "%g\n",
                callback_type, local_callback_data, message.c_str(),
                data_out->mip_dual_bound, data_out->mip_primal_bound,
                data_out->mip_gap, data_out->objective_function_value);
          data_in->user_interrupt =
              data_out->objective_function_value < egout_objective_target;
        }
      }
    };

HighsCallbackFunctionType userMipCutPoolCallback =
    [](int callback_type, const std::string& message,
       const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
       void* user_callback_data) {
      if (dev_run) {
        printf("userMipCutPoolCallback: dim(%2d, %2d, %2d)\n",
               int(data_out->cutpool_num_col), int(data_out->cutpool_num_cut),
               int(data_out->cutpool_value.size()));
        for (HighsInt iCut = 0; iCut < data_out->cutpool_num_cut; iCut++) {
          printf("Cut %d\n", int(iCut));
          for (HighsInt iEl = data_out->cutpool_start[iCut];
               iEl < data_out->cutpool_start[iCut + 1]; iEl++) {
            printf("   %2d %11.5g\n", int(data_out->cutpool_index[iEl]),
                   data_out->cutpool_value[iEl]);
          }
        }
      }
    };

HighsCallbackFunctionType userkMipUserSolution =
    [](int callback_type, const std::string& message,
       const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
       void* user_callback_data) {
      UserMipSolution callback_data =
          *(static_cast<UserMipSolution*>(user_callback_data));
      if (data_out->external_solution_query_origin ==
          callback_data.require_external_solution_query_origin) {
        if (data_out->mip_primal_bound >
            callback_data.optimal_objective_value) {
          // If current objective value is not optimal, pass the
          // optimal solution as a user solution
          if (dev_run)
            printf(
                "userkMipUserSolution: origin = %d; %g = mip_primal_bound > "
                "optimal_objective_value = %g\n",
                int(data_out->external_solution_query_origin),
                data_out->mip_primal_bound,
                callback_data.optimal_objective_value);
          data_in->user_has_solution = true;
          data_in->user_solution = callback_data.optimal_solution;
        }
      }
    };

HighsCallbackFunctionType userkMipUserSetSolution =
    [](int callback_type, const std::string& message,
       const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
       void* user_callback_data) {
      const auto& callback_data =
          *(static_cast<UserMipSolution*>(user_callback_data));
      if (data_out->external_solution_query_origin ==
          callback_data.require_external_solution_query_origin) {
        if (dev_run)
          printf(
              "userkMipUserSetSolution: origin = %d; %g = mip_primal_bound > "
              "optimal_objective_value = %g\n",
              int(data_out->external_solution_query_origin),
              data_out->mip_primal_bound,
              callback_data.optimal_objective_value);

        data_in->setSolution(callback_data.optimal_solution.size(),
                             callback_data.optimal_solution.data());
      }
    };

HighsCallbackFunctionType userkMipUserSetPartialSolution =
    [](int callback_type, const std::string& message,
       const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
       void* user_callback_data) {
      const auto& callback_data =
          *(static_cast<UserMipSolution*>(user_callback_data));
      if (data_out->external_solution_query_origin ==
          callback_data.require_external_solution_query_origin) {
        if (dev_run)
          printf(
              "userkMipUserSetPartialSolution: origin = %d; %g = "
              "mip_primal_bound > "
              "optimal_objective_value = %g\n",
              int(data_out->external_solution_query_origin),
              data_out->mip_primal_bound,
              callback_data.optimal_objective_value);

        // get every other index
        std::vector<HighsInt> index;
        std::vector<double> value;

        for (HighsInt i = 0;
             i < static_cast<HighsInt>(callback_data.optimal_solution.size());
             i++) {
          if (i % 2 == 0) {
            index.push_back(i);
            value.push_back(callback_data.optimal_solution[i]);
          }
        }

        data_in->setSolution(index.size(), index.data(), value.data());
        data_in->repairSolution();
      }
    };

HighsCallbackFunctionType userQpCallback =
    [](int callback_type, const std::string& message,
       const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
       void* user_callback_data) {
      // Extract local_callback_data from user_callback_data unless it
      // is nullptr
      if (callback_type == kCallbackQpFirstFeasiblePoint) {
        if (dev_run) {
          HighsInt num_solution_nz = 0;
          for (HighsInt iCol = 0;
               iCol < static_cast<HighsInt>(data_out->qp_solution.size());
               iCol++)
            if (data_out->qp_solution[iCol]) num_solution_nz++;
          printf("userQpCallback(type %2d): %s with %d nonzero values\n",
                 callback_type, message.c_str(), int(num_solution_nz));
        }
      } else if (callback_type == kCallbackQpInterrupt) {
        if (dev_run)
          printf(
              "userQpCallback(type %2d): %s with iteration "
              "count = %d and objective_value = %g\n",
              callback_type, message.c_str(),
              int(data_out->qpasm_iteration_count),
              data_out->objective_function_value);
        data_in->user_interrupt =
            data_out->qpasm_iteration_count > primal1_qp_iteration_limit;
      }
    };

std::function<void(int, const std::string&, const HighsCallbackOutput*,
                   HighsCallbackInput*, void*)>
    userDataCallback = [](int callback_type, const std::string& message,
                          const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in,
                          void* user_callback_data) {
      assert(callback_type == kCallbackMipInterrupt ||
             callback_type == kCallbackMipLogging ||
             callback_type == kCallbackMipImprovingSolution);
      if (dev_run)
        printf(
            "userDataCallback: Node count = %" PRId64
            "; LP total iterations = %" PRId64
            "; Time = %6.2f; "
            "Bounds (%11.4g, %11.4g); Gap = %11.4g; Objective = %11.4g: %s\n",
            data_out->mip_node_count, data_out->mip_total_lp_iterations,
            data_out->running_time, data_out->mip_dual_bound,
            data_out->mip_primal_bound, data_out->mip_gap,
            data_out->objective_function_value, message.c_str());
    };

TEST_CASE("my-callback-logging", "[highs_callback]") {
  bool output_flag = true;  // Still runs quietly
  bool log_to_console = false;
  HighsInt log_dev_level = kHighsLogDevLevelInfo;
  HighsLogOptions log_options;
  log_options.clear();
  log_options.log_stream = stdout;
  log_options.output_flag = &output_flag;
  log_options.log_to_console = &log_to_console;
  log_options.log_dev_level = &log_dev_level;
  log_options.user_callback = myLogCallback;
  log_options.user_callback_active = true;

  highsLogDev(log_options, HighsLogType::kInfo, "Hi %s!", "HiGHS");
  if (dev_run) printf("Log callback yields \"%s\"\n", printed_log);
  REQUIRE(strcmp(printed_log, "Hi HiGHS!") == 0);

  // Check that nothing is printed if the type is VERBOSE when
  // log_dev_level is kHighsLogDevLevelInfo;
  *printed_log = '\0';
  highsLogDev(log_options, HighsLogType::kVerbose, "Hi %s!", "HiGHS");
  REQUIRE(*printed_log == '\0');

  {
    char long_message[sizeof(printed_log)];
    memset(long_message, 'H', sizeof(long_message));
    long_message[sizeof(long_message) - 2] = '\0';
    long_message[sizeof(long_message) - 1] = '\n';
    highsLogDev(log_options, HighsLogType::kInfo, long_message);
    if (dev_run) printf("Log callback yields \"%s\"\n", printed_log);
    REQUIRE(strncmp(printed_log, "HHHH", 4) == 0);
    REQUIRE(strlen(printed_log) <= sizeof(printed_log));
  }

  highsLogUser(log_options, HighsLogType::kInfo, "Hello %s!\n", "HiGHS");
  REQUIRE(strlen(printed_log) > 9);
  REQUIRE(strcmp(printed_log, "Hello HiGHS!\n") == 0);

  {
    char long_message[sizeof(printed_log)];
    memset(long_message, 'H', sizeof(long_message));
    long_message[sizeof(long_message) - 2] = '\0';
    long_message[sizeof(long_message) - 1] = '\n';
    highsLogUser(log_options, HighsLogType::kWarning, long_message);
    if (dev_run) printf("Log callback yields \"%s\"\n", printed_log);
    REQUIRE(strstr(printed_log, "HHHH") != nullptr);
    REQUIRE(strlen(printed_log) <= sizeof(printed_log));
  }
}

TEST_CASE("highs-callback-logging", "[highs_callback]") {
  // Uses userInterruptCallback to start logging lines with
  // "userInterruptCallback(kUserCallbackData): " since
  // Highs::setCallback has second argument p_user_callback_data
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/avgas.mps";
  int user_callback_data = kUserCallbackData;
  void* p_user_callback_data =
      reinterpret_cast<void*>(static_cast<intptr_t>(user_callback_data));
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setCallback(userInterruptCallback, p_user_callback_data);
  highs.startCallback(kCallbackLogging);
  highs.readModel(filename);
  highs.run();

  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-solution-basis-logging", "[highs_callback]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/avgas.mps";
  int user_callback_data = kUserCallbackData;
  void* p_user_callback_data =
      reinterpret_cast<void*>(static_cast<intptr_t>(user_callback_data));
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(filename);
  highs.run();
  highs.setCallback(userInterruptCallback, p_user_callback_data);
  highs.startCallback(kCallbackLogging);
  if (dev_run) highs.writeSolution("", kSolutionStylePretty);
  if (dev_run) highs.writeBasis("");

  highs.resetThreadScheduler(true);
}

// An exception that reaches Highs::optimizeModelTryCatch must not stop
// later solves of the same Highs instance, or leave the options changed.
// Presolve and the solvers catch their own exceptions, so throw from a log
// line between them, which solver selection (strategy 5) has passed
TEST_CASE("highs-exception-then-solve-again", "[highs_callback]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/adlittle.mps";
  HighsCallbackFunctionType throwingLogCallback =
      [](int callback_type, const std::string& message,
         const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
         void* user_callback_data) {
        if (*static_cast<bool*>(user_callback_data) &&
            message.find("Solving the presolved LP") != std::string::npos)
          throw std::runtime_error("test exception");
      };
  for (const HighsInt strategy : {0, 5}) {
    INFO("solver_select_strategy " << strategy);
    bool throw_exception = true;
    Highs highs;
    // The logging callback is only called when output_flag is true
    highs.setOptionValue("log_to_console", dev_run);
    highs.setOptionValue("solver_select_strategy", strategy);
    highs.setCallback(throwingLogCallback, &throw_exception);
    highs.startCallback(kCallbackLogging);
    highs.readModel(filename);
    // run() fixes a column with infinite cost, and must undo this
    highs.changeColCost(0, kHighsInf);
    REQUIRE(highs.run() == HighsStatus::kError);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kSolveError);
    REQUIRE(highs.getOptions().solver == kHighsChooseString);
    REQUIRE(highs.getLp().col_cost_[0] == kHighsInf);
    throw_exception = false;
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    const bool ipm_ran = highs.getInfo().ipm_iteration_count > 0;
    REQUIRE(ipm_ran == (strategy == 5));

    highs.resetThreadScheduler(true);
  }
  // An LP copied from a model solved by an outer run(), as in the MIP
  // solver, carries its changes in mods_, which mustn't be undone here
  bool throw_exception = true;
  Highs highs;
  highs.setOptionValue("log_to_console", dev_run);
  highs.setCallback(throwingLogCallback, &throw_exception);
  highs.startCallback(kCallbackLogging);
  highs.readModel(filename);
  HighsLp lp = highs.getLp();
  lp.mods_.save_inf_cost_variable_index = {0};
  lp.mods_.save_inf_cost_variable_cost = {kHighsInf};
  lp.mods_.save_inf_cost_variable_lower = {-5};
  lp.mods_.save_inf_cost_variable_upper = {kHighsInf};
  highs.passModel(lp);
  REQUIRE(highs.run() == HighsStatus::kError);
  REQUIRE(highs.getLp().col_cost_[0] == lp.col_cost_[0]);
  REQUIRE(highs.getLp().col_lower_[0] == lp.col_lower_[0]);
  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-simplex-interrupt", "[highs_callback]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/adlittle.mps";
  int first_iteration_count = 0;
  void* p_user_callback_data = (void*)(&first_iteration_count);
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("simplex_callback_frequency",
                       simplex_callback_frequency);
  highs.setCallback(userInterruptCallback, p_user_callback_data);
  highs.startCallback(kCallbackSimplexInterrupt);
  highs.readModel(filename);
  HighsStatus status = highs.run();
  REQUIRE(status == HighsStatus::kWarning);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kInterrupt);
  REQUIRE(highs.getInfo().simplex_iteration_count >
          adlittle_simplex_iteration_limit);
  REQUIRE(highs.getInfo().simplex_iteration_count %
              simplex_callback_frequency ==
          0);

  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-ipm-interrupt", "[highs_callback]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/adlittle.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setCallback(userInterruptCallback);
  highs.startCallback(kCallbackIpmInterrupt);
  highs.readModel(filename);
  highs.setOptionValue("solver", kIpxString);
  REQUIRE(highs.run() == HighsStatus::kWarning);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kInterrupt);
  REQUIRE(highs.getInfo().ipm_iteration_count ==
          adlittle_ipm_iteration_limit + 1);

  highs.readModel(filename);

  if (HighsExternalApi::isAvailable<HighsExtras::hipo>()) {
    REQUIRE(highs.setOptionValue("solver", kHipoString) == HighsStatus::kOk);
    ;
    REQUIRE(highs.run() == HighsStatus::kWarning);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kInterrupt);
    REQUIRE(highs.getInfo().ipm_iteration_count ==
            adlittle_ipm_iteration_limit + 1);
  }
  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-pdlp-interrupt", "[highs_callback]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/adlittle.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  // Don't presolve, so that PDLP solves the original LP
  highs.setOptionValue("presolve", kHighsOffString);
  highs.setOptionValue("solver", kHiPdlpString);
  highs.setCallback(userInterruptCallback);
  highs.startCallback(kCallbackPdlpInterrupt);
  highs.readModel(filename);
  REQUIRE(highs.run() == HighsStatus::kWarning);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kInterrupt);
  REQUIRE(highs.getInfo().pdlp_iteration_count > adlittle_pdlp_iteration_limit);
  // The solution returned is the latest iterate, rather than the
  // initial point
  const HighsSolution& solution = highs.getSolution();
  REQUIRE(solution.value_valid);
  double max_abs_value = 0;
  for (double value : solution.col_value)
    max_abs_value = std::max(max_abs_value, std::fabs(value));
  REQUIRE(max_abs_value > 0);

  // No interrupt when the callback is stopped
  highs.stopCallback(kCallbackPdlpInterrupt);
  highs.clearSolver();
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);

  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-mip-interrupt", "[highs_callback]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/egout.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("presolve", kHighsOffString);
  highs.setCallback(userInterruptCallback);
  highs.startCallback(kCallbackMipInterrupt);
  highs.readModel(filename);
  HighsStatus status = highs.run();
  REQUIRE(status == HighsStatus::kWarning);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kInterrupt);
  REQUIRE(highs.getInfo().objective_function_value > egout_optimal_objective);

  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-mip-improving", "[highs_callback]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/egout.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("presolve", kHighsOffString);
  double user_callback_data = kHighsInf;
  void* p_user_callback_data = (void*)(&user_callback_data);
  highs.setCallback(userInterruptCallback, p_user_callback_data);
  highs.startCallback(kCallbackMipImprovingSolution);
  highs.readModel(filename);
  highs.run();

  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-mip-data", "[highs_callback]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/egout.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("presolve", kHighsOffString);
  highs.setCallback(userDataCallback);
  highs.startCallback(kCallbackMipImprovingSolution);
  highs.startCallback(kCallbackMipLogging);
  highs.readModel(filename);
  highs.run();

  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-mip-solution", "[highs_callback]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/egout.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("presolve", kHighsOffString);
  highs.readModel(filename);
  // To print the values of the integer variables in the callback,
  // need the number of columns and the integrality. Set this up in a
  // struct to be passed via user_callback_data
  HighsLp lp = highs.getLp();
  MipData user_callback_data;
  user_callback_data.num_col = int(lp.num_col_);
  user_callback_data.integrality = lp.integrality_.data();
  void* p_user_callback_data = &user_callback_data;

  highs.setCallback(userMipSolutionCallback, p_user_callback_data);
  highs.startCallback(kCallbackMipSolution);
  highs.run();

  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-mip-cut-pool", "[highs_callback]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/flugpl.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(filename);
  highs.setCallback(userMipCutPoolCallback);
  highs.startCallback(kCallbackMipGetCutPool);
  highs.run();

  highs.resetThreadScheduler(true);
}

static void runMipUserSolutionTest(
    HighsCallbackFunctionType callback_function) {
  const std::vector<std::string> model = {"p0548", "flugpl", "gt2", "egout",
                                          "sp150x300d"};
  const std::vector<HighsInt> require_origin = {0, 1, 2, 3, 4};  //, 4, 5, 6};
  assert(model.size() == require_origin.size());
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  HighsInt from_model = 0;
  HighsInt to_model = HighsInt(model.size());
  for (HighsInt iModel = from_model; iModel < to_model; iModel++) {
    const std::string filename =
        std::string(HIGHS_DIR) + "/check/instances/" + model[iModel] + ".mps";
    highs.readModel(filename);
    highs.run();
    std::vector<double> optimal_solution = highs.getSolution().col_value;
    double objective_function_value0 = highs.getInfo().objective_function_value;
    highs.clearSolver();

    UserMipSolution user_callback_data;
    user_callback_data.optimal_objective_value = objective_function_value0;
    user_callback_data.optimal_solution = optimal_solution;
    user_callback_data.require_external_solution_query_origin =
        require_origin[iModel];
    void* p_user_callback_data = (void*)(&user_callback_data);

    highs.setCallback(callback_function, p_user_callback_data);
    highs.startCallback(kCallbackMipUserSolution);
    highs.run();
    highs.stopCallback(kCallbackMipUserSolution);
    double objective_function_value1 = highs.getInfo().objective_function_value;
    double objective_diff =
        std::fabs(objective_function_value1 - objective_function_value0) /
        std::max(1.0, std::fabs(objective_function_value0));
    REQUIRE(objective_diff < 1e-12);
  }
  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-mip-user-solution", "[highs-callback]") {
  runMipUserSolutionTest(userkMipUserSolution);
}

TEST_CASE("highs-callback-mip-user-set-solution", "[highs-callback]") {
  runMipUserSolutionTest(userkMipUserSetSolution);
}

TEST_CASE("highs-callback-mip-user-set-partial-solution", "[highs-callback]") {
  runMipUserSolutionTest(userkMipUserSetPartialSolution);
}

// HighsCCallbackType
static void cstyle_userCallback(const int callback_type, const char* message,
                                const HighsCallbackDataOut* data_out,
                                HighsCallbackDataIn* data_in,
                                void* user_callback_data) {
  HighsCallbackType cbType = static_cast<HighsCallbackType>(callback_type);
  HighsCallbackOutput* cbOut =
      static_cast<HighsCallbackOutput*>(data_out->cbdata);

  assert(user_callback_data != nullptr);
  double local_callback_data = *static_cast<double*>(user_callback_data);

  if (dev_run) {
    switch (cbType) {
      case HighsCallbackType::kCallbackLogging:
        printf("userCallback(%11.4g): %s\n", local_callback_data, message);
        break;

      case HighsCallbackType::kCallbackMipImprovingSolution:
        printf("userCallback(%11.4g): improving solution with objective = %g\n",
               local_callback_data, cbOut->objective_function_value);
        printf("userCallback(%11.4g): improving solution with value[0] = %g\n",
               local_callback_data, cbOut->mip_solution[0]);
        break;

      case HighsCallbackType::kCallbackMipLogging:
        printf("userCallback(%11.4g): MIP logging\n", local_callback_data);
        break;

      case HighsCallbackType::kCallbackMipInterrupt:
        printf("userCallback(%11.4g): MIP interrupt\n", local_callback_data);
        break;
      default:
        break;
    }
  }

  if (cbType == HighsCallbackType::kCallbackMipLogging ||
      cbType == HighsCallbackType::kCallbackMipInterrupt) {
    data_in->user_interrupt = true;
  }
}

// test that the c callback also works in c++
TEST_CASE("highs-callback-mip-user-solution-c", "[highs-callback]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/egout.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("presolve", kHighsOffString);
  highs.readModel(filename);

  double my_callback_data = 5.5;
  highs.setCallback(cstyle_userCallback, static_cast<void*>(&my_callback_data));
  highs.startCallback(kCallbackMipSolution);

  highs.run();
  highs.resetThreadScheduler(true);
}

TEST_CASE("highs-callback-qpasm", "[highs_callback]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/primal1.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(filename);
  void* p_user_callback_data = nullptr;

  highs.setCallback(userQpCallback, p_user_callback_data);
  highs.startCallback(kCallbackQpFirstFeasiblePoint);
  highs.startCallback(kCallbackQpInterrupt);
  highs.run();
  REQUIRE(highs.getInfo().qp_iteration_count == 6);
  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3340", "[highs_callback]") {
  struct Offer {
    std::vector<double> solution;
    std::vector<double> primal_bound_at_query;
  };

  const HighsInt n = 40;
  std::vector<double> cost(n + 1), lower(n + 1, 0), upper(n + 1, 1);
  std::vector<HighsInt> index(n);
  std::vector<double> weight(n);
  for (int i = 0; i < n; i++) {
    cost[i] = -(10 + (i * 37) % 23);
    index[i] = i;
    weight[i] = 5 + (i * 53) % 19;
  }
  // column n is fixed at 1: presolve moves its cost into the offset
  cost[n] = 1e6;
  lower[n] = 1;
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_heuristic_effort", 0.0);
  highs.setOptionValue("mip_heuristic_run_feasibility_jump", false);
  highs.addCols(n + 1, cost.data(), lower.data(), upper.data(), 0, nullptr,
                nullptr, nullptr);
  std::vector<HighsVarType> integrality(n, HighsVarType::kInteger);
  highs.changeColsIntegrality(0, n - 1, integrality.data());
  highs.addRow(-kHighsInf, 97, n, index.data(), weight.data());

  highs.run();
  Offer offer;
  offer.solution = highs.getSolution().col_value;
  const double optimum = highs.getInfo().objective_function_value;
  highs.clearSolver();

  // Start from a poor solution: item 0 only.
  HighsSolution start;
  start.col_value.assign(n + 1, 0);
  start.col_value[0] = 1;
  start.col_value[n] = 1;
  highs.setSolution(start);

  // Offer the optimum at the first user-solution query; record the primal
  // bound at each query.
  highs.setCallback(
      [](int, const std::string&, const HighsCallbackOutput* data_out,
         HighsCallbackInput* data_in, void* user_data) {
        auto& offer = *static_cast<Offer*>(user_data);
        if (offer.primal_bound_at_query.empty()) {
          data_in->user_has_solution = true;
          data_in->user_solution = offer.solution;
        }
        offer.primal_bound_at_query.push_back(data_out->mip_primal_bound);
      },
      &offer);
  highs.startCallback(kCallbackMipUserSolution);
  highs.run();

  if (dev_run) printf("optimum                      %.1f\n", optimum);
  for (size_t q = 0; q < offer.primal_bound_at_query.size(); q++) {
    if (dev_run)
      printf("primal bound at query %zu      %.1f\n", q,
             offer.primal_bound_at_query[q]);
    if (q > 0) REQUIRE(offer.primal_bound_at_query[q] == optimum);
  }

  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3821", "[highs_callback]") {
  // min x0 + x1 s.t. x0 + x1 >= 3, x0, x1 integer in [0, 10]
  struct Result {
    HighsInt mode;
    HighsInt num_call = 0;
    bool done = false;
    HighsStatus status = HighsStatus::kOk;
    bool user_has_solution = false;
    std::vector<double> user_solution;
  };
  const double inf = kHighsInf;
  for (HighsInt mode = 0; mode < 5; mode++) {
    INFO("mode " << mode);
    Highs highs;
    highs.setOptionValue("output_flag", dev_run);
    highs.setOptionValue("presolve", kHighsOffString);
    HighsLp lp;
    lp.num_col_ = 2;
    lp.num_row_ = 1;
    lp.col_cost_ = {1, 1};
    lp.col_lower_ = {0, 0};
    lp.col_upper_ = {10, 10};
    lp.row_lower_ = {3};
    lp.row_upper_ = {inf};
    lp.a_matrix_.start_ = {0, 1, 2};
    lp.a_matrix_.index_ = {0, 0};
    lp.a_matrix_.value_ = {1, 1};
    lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
    REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
    Result result;
    result.mode = mode;
    highs.setCallback(
        [](int, const std::string&, const HighsCallbackOutput*,
           HighsCallbackInput* data_in, void* user_data) {
          auto& result = *static_cast<Result*>(user_data);
          if (result.done) return;
          if (result.mode == 4 && result.num_call++ == 0) {
            // Values set, then withdrawn, in one callback mustn't
            // leak into the next callback
            std::vector<HighsInt> index = {0};
            std::vector<double> value = {1};
            data_in->setSolution(1, index.data(), value.data());
            data_in->user_has_solution = false;
            return;
          }
          result.done = true;
          if (result.mode == 0) {
            // Dense call with num_entries < num_col: error, nothing set
            std::vector<double> value = {1};
            result.status = data_in->setSolution(1, value.data());
          } else if (result.mode == 1) {
            // Two partial sparse calls are combined
            std::vector<HighsInt> index0 = {0}, index1 = {1};
            std::vector<double> value0 = {1}, value1 = {2};
            data_in->setSolution(1, index0.data(), value0.data());
            result.status =
                data_in->setSolution(1, index1.data(), value1.data());
          } else if (result.mode == 2) {
            // Duplicate index: warning, last value used
            std::vector<HighsInt> index = {0, 0, 1};
            std::vector<double> value = {0, 1, 2};
            result.status = data_in->setSolution(3, index.data(), value.data());
          } else if (result.mode == 3) {
            // Value infeasible for bounds: warning, value still used
            std::vector<HighsInt> index = {0, 1};
            std::vector<double> value = {11, 2};
            result.status = data_in->setSolution(2, index.data(), value.data());
          } else {
            std::vector<HighsInt> index = {1};
            std::vector<double> value = {2};
            result.status = data_in->setSolution(1, index.data(), value.data());
          }
          result.user_has_solution = data_in->user_has_solution;
          result.user_solution = data_in->user_solution;
        },
        &result);
    highs.startCallback(kCallbackMipUserSolution);
    highs.run();
    REQUIRE(result.done);
    const std::vector<std::vector<double>> expected = {
        {kHighsUndefined, kHighsUndefined},
        {1, 2},
        {1, 2},
        {11, 2},
        {kHighsUndefined, 2}};
    const std::vector<HighsStatus> expected_status = {
        HighsStatus::kError, HighsStatus::kOk, HighsStatus::kWarning,
        HighsStatus::kWarning, HighsStatus::kOk};
    REQUIRE(result.status == expected_status[mode]);
    REQUIRE(result.user_has_solution == (mode != 0));
    REQUIRE(result.user_solution == expected[mode]);
    highs.resetThreadScheduler(true);
  }
}

TEST_CASE("issue-3964", "[highs_callback]") {
  // setSolution called in the MIP improving solution callback, where
  // user_solution is not sized for the model, must return an error
  // rather than write out of range. Either the callback is set before
  // the model is passed (user_solution empty) or a column is added
  // after the callback is set (user_solution too short)
  struct Offer {
    std::vector<double> value;
    bool sparse = false;
    HighsInt num_call = 0;
    HighsStatus status = HighsStatus::kOk;
  };
  HighsCallbackFunctionType callback =
      [](int, const std::string&, const HighsCallbackOutput*,
         HighsCallbackInput* data_in, void* user_data) {
        auto& offer = *static_cast<Offer*>(user_data);
        if (offer.num_call++ > 0) return;
        const HighsInt num_value = HighsInt(offer.value.size());
        if (offer.sparse) {
          // Set the last column, which is outside user_solution
          HighsInt index = num_value - 1;
          offer.status = data_in->setSolution(1, &index, &offer.value[index]);
        } else {
          offer.status = data_in->setSolution(num_value, offer.value.data());
        }
      };
  // min x0 + x1 s.t. x0 + x1 >= 3, x0, x1 integer in [0, 10]
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {10, 10};
  lp.row_lower_ = {3};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  for (const bool callback_before_model : {true, false}) {
    for (const bool sparse : {false, true}) {
      Highs highs;
      highs.setOptionValue("output_flag", dev_run);
      Offer offer;
      offer.sparse = sparse;
      if (callback_before_model) {
        offer.value = {1, 2};
        REQUIRE(highs.setCallback(callback, &offer) == HighsStatus::kOk);
        REQUIRE(highs.startCallback(kCallbackMipImprovingSolution) ==
                HighsStatus::kOk);
        REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
      } else {
        offer.value = {1, 2, 0};
        REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
        REQUIRE(highs.setCallback(callback, &offer) == HighsStatus::kOk);
        REQUIRE(highs.startCallback(kCallbackMipImprovingSolution) ==
                HighsStatus::kOk);
        REQUIRE(highs.addCol(1, 0, 10, 0, nullptr, nullptr) ==
                HighsStatus::kOk);
      }
      REQUIRE(highs.run() == HighsStatus::kOk);
      REQUIRE(offer.num_call > 0);
      REQUIRE(offer.status == HighsStatus::kError);
      REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
      REQUIRE(highs.getInfo().objective_function_value == 3);
      highs.resetThreadScheduler(true);
    }
  }
}
