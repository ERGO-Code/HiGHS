#include "HCheckConfig.h"
#include "Highs.h"
#include "SpecialLps.h"
#include "catch.hpp"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsConflictPool.h"
#include "mip/HighsImplications.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsTransformedLp.h"

const bool dev_run = false;
const double double_equal_tolerance = 1e-5;

bool objectiveOk(const double optimal_objective,
                 const double require_optimal_objective,
                 const bool dev_run = false);

bool solutionOk(const std::vector<double> optimal_solution,
                const std::vector<double> require_optimal_solution,
                const double feasibility_tolerance);

void solve(Highs& highs, const HighsModelStatus require_model_status,
           std::string presolve);
void solve(Highs& highs, std::string presolve,
           const HighsModelStatus require_model_status,
           const double require_optimal_objective = 0,
           const double require_iteration_count = -1);
void solve(Highs& highs, std::string presolve,
           const HighsModelStatus require_model_status,
           const std::vector<double> optimal_solution);
void distillationMIP(Highs& highs);
void rowlessMIP(Highs& highs);
void rowlessMIP1(Highs& highs);
void rowlessMIP2(Highs& highs);

TEST_CASE("MIP-distillation", "[highs_test_mip_solver]") {
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  distillationMIP(highs);

  highs.resetThreadScheduler(true);
}

// Fails but the cases work separately in
// MIP-rowless-1 and
// MIP-rowless-2 below
// TEST_CASE("MIP-rowless", "[highs_test_mip_solver]") {
//   Highs highs;
//   if (!dev_run) highs.setOptionValue("output_flag", false);
//   rowlessMIP(highs);
// }

TEST_CASE("MIP-rowless-1", "[highs_test_mip_solver]") {
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  rowlessMIP1(highs);

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-rowless-2", "[highs_test_mip_solver]") {
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  rowlessMIP2(highs);

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-solution-limit", "[highs_test_mip_solver]") {
  std::string filename;
  filename = std::string(HIGHS_DIR) + "/check/instances/rgn.mps";

  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  highs.readModel(filename);

  highs.setOptionValue("presolve", kHighsOffString);
  if (dev_run) highs.setOptionValue("log_dev_level", 1);

  // Test for kSolutionLimit with mip_max_nodes
  highs.setOptionValue("mip_max_nodes", 0);
  highs.run();
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kSolutionLimit);
  highs.setOptionValue("mip_max_nodes", kHighsIInf);
  highs.clearSolver();

  // Test for kSolutionLimit with mip_max_leaves
  highs.setOptionValue("mip_max_leaves", 0);
  highs.run();
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kSolutionLimit);
  highs.setOptionValue("mip_max_leaves", kHighsIInf);
  highs.clearSolver();

  // Test for kSolutionLimit with mip_max_improving_sols
  highs.setOptionValue("mip_max_improving_sols", 1);
  highs.run();
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kSolutionLimit);
  highs.setOptionValue("mip_max_improving_sols", kHighsIInf);
  highs.clearSolver();

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-integrality", "[highs_test_mip_solver]") {
  std::string filename;
  filename = std::string(HIGHS_DIR) + "/check/instances/avgas.mps";

  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  highs.readModel(filename);
  highs.run();
  highs.readModel(filename);
  const HighsLp& lp = highs.getLp();
  const HighsInfo& info = highs.getInfo();
  vector<HighsVarType> integrality;
  integrality.resize(lp.num_col_);
  HighsInt from_col0 = 0;
  HighsInt to_col0 = 2;
  HighsInt from_col1 = 5;
  HighsInt to_col1 = 7;
  HighsInt num_set_entries = 6;
  vector<HighsInt> set;
  set.push_back(0);
  set.push_back(7);
  set.push_back(1);
  set.push_back(5);
  set.push_back(2);
  set.push_back(6);
  vector<HighsInt> mask;
  mask.assign(lp.num_col_, 0);
  for (HighsInt ix = 0; ix < num_set_entries; ix++) {
    HighsInt iCol = set[ix];
    mask[iCol] = 1;
    integrality[ix] = HighsVarType::kInteger;
  }
  REQUIRE(highs.changeColsIntegrality(from_col0, to_col0, integrality.data()) ==
          HighsStatus::kOk);
  REQUIRE(highs.changeColsIntegrality(from_col1, to_col1, integrality.data()) ==
          HighsStatus::kOk);
  if (dev_run) {
    highs.setOptionValue("log_dev_level", 3);
  } else {
    highs.setOptionValue("output_flag", false);
  }
  if (dev_run) highs.writeModel("");
  highs.run();
  if (dev_run) highs.writeSolution("", kSolutionStylePretty);
  double optimal_objective = info.objective_function_value;
  if (dev_run) printf("Objective = %g\n", optimal_objective);

  // mip_node_count is always int64_t, so the following should be an
  // error depending on whether HIGHSINT64 is set
  HighsInt mip_node_count_int;
  HighsStatus required_return_status = HighsStatus::kError;
#ifdef HIGHSINT64
  required_return_status = HighsStatus::kOk;
#endif
  REQUIRE(highs.getInfoValue("mip_node_count", mip_node_count_int) ==
          required_return_status);
  int64_t mip_node_count;
  REQUIRE(highs.getInfoValue("mip_gap", mip_node_count) == HighsStatus::kError);
  REQUIRE(highs.getInfoValue("mip_node_count", mip_node_count) ==
          HighsStatus::kOk);
  REQUIRE(mip_node_count == 1);

  highs.clearModel();
  if (!dev_run) highs.setOptionValue("output_flag", false);
  highs.readModel(filename);
  REQUIRE(highs.changeColsIntegrality(num_set_entries, set.data(),
                                      integrality.data()) == HighsStatus::kOk);
  if (dev_run) highs.writeModel("");
  highs.run();
  if (dev_run) highs.writeSolution("", kSolutionStylePretty);
  REQUIRE(info.objective_function_value == optimal_objective);

  integrality.assign(lp.num_col_, HighsVarType::kContinuous);
  for (HighsInt ix = 0; ix < num_set_entries; ix++) {
    HighsInt iCol = set[ix];
    integrality[iCol] = HighsVarType::kInteger;
  }

  highs.clearModel();
  if (!dev_run) highs.setOptionValue("output_flag", false);
  highs.readModel(filename);
  REQUIRE(highs.changeColsIntegrality(mask.data(), integrality.data()) ==
          HighsStatus::kOk);
  if (dev_run) highs.writeModel("");
  highs.run();
  if (dev_run) highs.writeSolution("", kSolutionStylePretty);
  if (dev_run) highs.writeSolution("", kSolutionStyleRaw);
  REQUIRE(info.objective_function_value == optimal_objective);

  REQUIRE(info.mip_node_count == 1);
  REQUIRE(fabs(info.mip_dual_bound + 6) < double_equal_tolerance);
  REQUIRE(std::fabs(info.mip_gap) < 1e-12);

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-clear-integrality", "[highs_test_mip_solver]") {
  SpecialLps special_lps;
  HighsLp lp;
  HighsModelStatus require_model_status;
  double optimal_objective;
  special_lps.distillationMip(lp, require_model_status, optimal_objective);
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);
  REQUIRE(highs.getLp().integrality_.size() > 0);
  highs.clearIntegrality();
  REQUIRE(highs.getLp().integrality_.size() == 0);
}

TEST_CASE("MIP-nmck", "[highs_test_mip_solver]") {
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {-3, -2, -1};
  lp.col_lower_ = {0, 0, 0};
  lp.col_upper_ = {inf, inf, 1};
  lp.row_lower_ = {-inf, 12};
  lp.row_upper_ = {7, 12};
  lp.a_matrix_.start_ = {0, 2, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 4, 1, 2, 1, 1};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kContinuous,
                     HighsVarType::kInteger};
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  highs.setOptionValue("highs_debug_level", kHighsDebugLevelCheap);
  if (dev_run) highs.setOptionValue("log_dev_level", 2);
  HighsStatus return_status = highs.run();
  REQUIRE(return_status == HighsStatus::kOk);
  if (dev_run) highs.writeInfo("");
  const HighsInfo& info = highs.getInfo();
  REQUIRE(info.num_primal_infeasibilities == 0);
  REQUIRE(info.max_primal_infeasibility == 0);
  REQUIRE(info.sum_primal_infeasibilities == 0);

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-maximize", "[highs_test_mip_solver]") {
  SpecialLps special_lps;
  HighsLp lp;
  HighsModelStatus require_model_status;
  double optimal_objective;
  special_lps.distillationMip(lp, require_model_status, optimal_objective);
  // Add an offset to make sure this is handled correctly
  double offset = -20;
  lp.offset_ = offset;
  optimal_objective += offset;
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  const HighsInfo& info = highs.getInfo();
  const HighsOptions& options = highs.getOptions();
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(std::abs(info.objective_function_value - optimal_objective) <
          double_equal_tolerance);
  REQUIRE(std::abs(info.objective_function_value - info.mip_dual_bound) <=
          options.mip_abs_gap);
  REQUIRE(std::abs(info.mip_gap) <= options.mip_rel_gap);

  // Turn the problem into a maximization
  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) lp.col_cost_[iCol] *= -1;
  lp.offset_ *= -1;
  optimal_objective *= -1;
  lp.sense_ = ObjSense::kMaximize;
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(std::abs(info.objective_function_value - optimal_objective) <
          double_equal_tolerance);
  REQUIRE(std::abs(info.objective_function_value - info.mip_dual_bound) <=
          options.mip_abs_gap);
  REQUIRE(std::abs(info.mip_gap) <= options.mip_rel_gap);

  highs.setOptionValue("solve_relaxation", true);
  optimal_objective = -11.2;
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(std::abs(info.objective_function_value - optimal_objective) <
          double_equal_tolerance);
  highs.setOptionValue("solve_relaxation", false);

  // Now test with a larger problem
  const bool use_avgas = true;
  const std::string model = use_avgas ? "avgas" : "dcmulti";
  const std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  highs.readModel(filename);
  optimal_objective = use_avgas ? -6.0 : 188182;
  offset = 0;  // 5;
  optimal_objective += offset;
  lp = highs.getLp();
  lp.offset_ = offset;
  // Turn the model into a maximization MIP
  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
    lp.col_cost_[iCol] *= -1;
    if (use_avgas) lp.integrality_.push_back(HighsVarType::kInteger);
  }
  lp.offset_ *= -1;
  optimal_objective *= -1;
  lp.sense_ = ObjSense::kMaximize;
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  highs.setOptionValue("presolve", kHighsOffString);
  highs.setOptionValue("mip_rel_gap", 0.0);

  REQUIRE(highs.run() == HighsStatus::kOk);
  if (dev_run) {
    printf("optimal_objective =             %11.4g\n", optimal_objective);
    printf("info.objective_function_value = %11.4g\n",
           info.objective_function_value);
    printf("info.mip_dual_bound =           %11.4g\n", info.mip_dual_bound);
    printf("info.mip_gap =                  %11.4g\n", info.mip_gap);
  }
  REQUIRE(std::abs(info.objective_function_value - optimal_objective) <
          double_equal_tolerance);
  REQUIRE(std::abs(info.objective_function_value - info.mip_dual_bound) <=
          options.mip_abs_gap);
  REQUIRE(std::abs(info.mip_gap) <= options.mip_rel_gap);

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-unbounded", "[highs_test_mip_solver]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsLp lp;
  HighsStatus return_status;
  HighsModelStatus model_status;
  // One-variable unbounded MIP from SciPy HiGHS MIP wrapper #28
  lp.num_col_ = 1;
  lp.num_row_ = 0;
  lp.col_cost_ = {-1};
  lp.col_lower_ = {0};
  lp.col_upper_ = {inf};
  lp.integrality_ = {HighsVarType::kInteger};
  // Add trivially feasible a row so that MIP is not solved as
  // unconstrained, hence the presolve on/off difference is exposed
  lp.num_row_ = 1;
  lp.row_lower_ = {-1};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};

  bool use_presolve = false;
  HighsModelStatus require_model_status;
  for (HighsInt k = 0; k < 2; k++) {
    if (use_presolve) {
      // With use_presolve = true, MIP solver returns
      // HighsModelStatus::kUnboundedOrInfeasible from presolve
      highs.setOptionValue("presolve", kHighsOnString);
      require_model_status = HighsModelStatus::kUnboundedOrInfeasible;
    } else {
      // With use_presolve = false, MIP solver returns
      // HighsModelStatus::kUnbounded, because the all-zeros trivial
      // heuristic finds a feasible point
      //
      // Feasibility jump appears to find one before the all-zeros
      // trivial heuristic
      highs.setOptionValue("presolve", kHighsOffString);
      require_model_status = HighsModelStatus::kUnbounded;
    }
    return_status = highs.passModel(lp);
    REQUIRE(return_status == HighsStatus::kOk);

    return_status = highs.run();
    REQUIRE(return_status == HighsStatus::kOk);

    model_status = highs.getModelStatus();
    REQUIRE(model_status == require_model_status);

    // Second time through loop is with presolve
    use_presolve = true;
  }
  // Two-variable problem that is also primal unbounded as an LP, but
  // primal infeasible as a MIP.
  //
  // min -x subject to x+2y>=1, x>=0; 1/4 <= y <= 3/4; y\in{0,1}
  //
  // First the LP - unbounded
  lp.clear();
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {-1, 0};
  lp.col_lower_ = {0, 0.25};
  lp.col_upper_ = {inf, 0.75};
  lp.row_lower_ = {1};
  lp.row_upper_ = {inf};
  lp.a_matrix_.start_ = {0, 2};
  lp.a_matrix_.index_ = {0, 1};
  lp.a_matrix_.value_ = {1, 2};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;

  use_presolve = false;
  for (HighsInt k = 0; k < 2; k++) {
    if (use_presolve) {
      // With use_presolve = true, LP solver returns
      // HighsModelStatus::kUnbounded because it solves the LP after
      // presolve has returned
      highs.setOptionValue("presolve", kHighsOnString);
      require_model_status = HighsModelStatus::kUnbounded;
    } else {
      // With use_presolve = false, LP solver returns
      // HighsModelStatus::kUnbounded
      highs.setOptionValue("presolve", kHighsOffString);
      require_model_status = HighsModelStatus::kUnbounded;
    }

    return_status = highs.passModel(lp);
    REQUIRE(return_status == HighsStatus::kOk);

    return_status = highs.run();
    REQUIRE(return_status == HighsStatus::kOk);

    model_status = highs.getModelStatus();
    REQUIRE(model_status == require_model_status);

    // Second time through loop is with presolve
    use_presolve = true;
  }

  // Now as a MIP - infeasible
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kInteger};
  // With(out) presolve, Highs::processedBoundsFindsInfeasibility()
  // performs inward integer rounding of [0.25, 0.75] to [1, 0] so
  // identifes infeasiblility. Hence MIP solver returns
  // HighsModelStatus::kInfeasible

  return_status = highs.passModel(lp);
  REQUIRE(return_status == HighsStatus::kOk);

  return_status = highs.run();
  REQUIRE(return_status == HighsStatus::kOk);

  model_status = highs.getModelStatus();
  REQUIRE(model_status == HighsModelStatus::kInfeasible);

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-unconstrained-log", "[highs_test_mip_solver]") {
  // Downstream log parsers (e.g. OR-Tools) expect the unconstrained MIP
  // solving report to end like the MIP solver's
  const std::string report_end =
      "  Max sub-MIP depth 0\n"
      "  Nodes             0\n"
      "  Repair LPs        0\n"
      "  LP iterations     0\n";
  Highs highs;
  // Not output_flag: that would also silence the logging callback
  if (!dev_run) highs.setOptionValue("log_to_console", false);
  std::string log;
  highs.setCallback([&log](int, const std::string& message,
                           const HighsCallbackOutput*, HighsCallbackInput*,
                           void*) { log += message; });
  highs.startCallback(kCallbackLogging);
  HighsLp lp;
  lp.num_col_ = 1;
  lp.col_cost_ = {1};
  lp.col_lower_ = {42};
  lp.col_upper_ = {inf};
  lp.integrality_ = {HighsVarType::kInteger};
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(log.find("Solving an unconstrained MIP") != std::string::npos);
  REQUIRE(log.find(report_end) != std::string::npos);

  // Same model with the bound as a row goes through the MIP solver,
  // whose report must end the same way
  lp.col_lower_ = {-inf};
  lp.num_row_ = 1;
  lp.row_lower_ = {42};
  lp.row_upper_ = {inf};
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  log.clear();
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(log.find("Solving an unconstrained MIP") == std::string::npos);
  REQUIRE(log.find(report_end) != std::string::npos);
}

TEST_CASE("MIP-od", "[highs_test_mip_solver]") {
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  HighsLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 0;
  lp.col_cost_ = {-2};
  lp.col_lower_ = {-inf};
  lp.col_upper_ = {1.5};
  lp.integrality_ = {HighsVarType::kInteger};
  double required_objective_value = -2;
  double required_x0_value = 1;

  const HighsInfo& info = highs.getInfo();
  const HighsSolution& solution = highs.getSolution();

  HighsStatus return_status = highs.passModel(lp);
  REQUIRE(return_status == HighsStatus::kOk);

  if (dev_run) {
    printf("One variable unconstrained MIP: model\n");
    highs.writeModel("");
  }

  return_status = highs.run();
  REQUIRE(return_status == HighsStatus::kOk);

  const HighsInt style = kSolutionStylePretty;
  if (dev_run) {
    printf("One variable unconstrained MIP: solution\n");
    highs.writeSolution("", style);
  }

  HighsModelStatus model_status = highs.getModelStatus();

  REQUIRE(model_status == HighsModelStatus::kOptimal);
  REQUIRE(fabs(info.objective_function_value - required_objective_value) <
          double_equal_tolerance);
  REQUIRE(fabs(solution.col_value[0] - required_x0_value) <
          double_equal_tolerance);

  highs.changeColBounds(0, -2, 2);

  if (dev_run) {
    printf("After changing bounds: model\n");
    highs.writeModel("");
  }

  return_status = highs.run();
  REQUIRE(return_status == HighsStatus::kOk);

  model_status = highs.getModelStatus();

  if (dev_run) {
    printf("After changing bounds: solution\n");
    highs.writeSolution("", style);
  }

  required_objective_value = -4;
  required_x0_value = 2;
  REQUIRE(model_status == HighsModelStatus::kOptimal);
  REQUIRE(fabs(info.objective_function_value - required_objective_value) <
          double_equal_tolerance);
  REQUIRE(fabs(solution.col_value[0] - required_x0_value) <
          double_equal_tolerance);

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-infeasible-start", "[highs_test_mip_solver]") {
  HighsSolution sol;
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  const HighsModelStatus& model_status = highs.getModelStatus();
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, 0};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1.5, 1.5};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  const double rhs = 4.0;
  const double delta = 0.99;
  lp.row_lower_ = {rhs - delta, rhs + delta};
  lp.row_upper_ = {rhs - delta, rhs + delta};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 2, 2, 1};

  highs.passModel(lp);

  sol.col_value = {1, 1};
  highs.setSolution(sol);
  //  REQUIRE(highs.setOptionValue("presolve", kHighsOffString) ==
  //  HighsStatus::kOk);
  highs.run();
  REQUIRE(model_status == HighsModelStatus::kInfeasible);

  // Stefan's example
  std::string filename;
  filename = std::string(HIGHS_DIR) + "/check/instances/infeasible-mip1.mps";

  highs.readModel(filename);
  sol.col_value = {75, 0, 275, 300, 300, 0, 0, 0, 50, 0, 0,
                   1,  0, 1,   1,   1,   0, 0, 0, 1,  0, 0};
  highs.setSolution(sol);
  REQUIRE(highs.setOptionValue("presolve", kHighsOffString) ==
          HighsStatus::kOk);
  highs.run();
  REQUIRE(model_status == HighsModelStatus::kInfeasible);

  highs.resetThreadScheduler(true);
}

TEST_CASE("get-integrality", "[highs_test_mip_solver]") {}

TEST_CASE("MIP-bounds", "[highs_test_mip_solver]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string test_mps = test_name + ".mps";
  // Introduced due to #1325 observing that LI and UI are needed
  HighsLp lp;
  lp.num_col_ = 6;
  lp.num_row_ = 3;
  lp.col_cost_ = {1, 1, 1, 2, 2, 2};
  lp.col_lower_ = {0, 0, 0, 0, 0, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf, kHighsInf,
                   kHighsInf, kHighsInf, kHighsInf};
  lp.integrality_ = {HighsVarType::kInteger,    HighsVarType::kInteger,
                     HighsVarType::kInteger,    HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kContinuous};
  const double rhs = 10.99;
  lp.row_lower_ = {rhs, rhs, rhs};
  lp.row_upper_ = {kHighsInf, kHighsInf, kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 1, 2, 3, 4, 5, 6};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1};
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);
  highs.run();
  const double obj0 = highs.getObjectiveValue();
  if (dev_run) printf("Optimum at first run: %g\n", obj0);
  // now write out to MPS and load again
  highs.writeModel(test_mps);
  highs.readModel(test_mps);
  highs.run();
  const double obj1 = highs.getObjectiveValue();
  if (dev_run)
    printf("Optimum at second run (after writing and loading again): %g\n",
           obj1);
  REQUIRE(obj0 == obj1);
  std::remove(test_mps.c_str());

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-get-saved-solutions", "[highs_test_mip_solver]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string solution_file = test_name + ".sol";
  const std::string model = "flugpl";
  const std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("presolve", kHighsOffString);
  highs.setOptionValue("mip_improving_solution_save", true);
  highs.setOptionValue("mip_improving_solution_report_sparse", true);
  highs.setOptionValue("mip_improving_solution_file", solution_file);
  highs.readModel(model_file);
  highs.run();
  const std::vector<HighsObjectiveSolution> saved_objective_and_solution =
      highs.getSavedMipSolutions();
  const HighsInt num_saved_solution = saved_objective_and_solution.size();
  REQUIRE(num_saved_solution > 0);
  const HighsInt last_saved_solution = num_saved_solution - 1;
  REQUIRE(saved_objective_and_solution[last_saved_solution].objective ==
          highs.getInfo().objective_function_value);
  for (HighsInt iCol = 0; iCol < highs.getLp().num_col_; iCol++)
    REQUIRE(saved_objective_and_solution[last_saved_solution].col_value[iCol] ==
            highs.getSolution().col_value[iCol]);
  std::remove(solution_file.c_str());

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-objective-target", "[highs_test_mip_solver]") {
  const double egout_optimal_objective = 568.1007;
  const double egout_objective_target = 610;
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/egout.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("presolve", kHighsOffString);
  highs.setOptionValue("objective_target", egout_objective_target);
  highs.readModel(filename);
  highs.run();
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kObjectiveTarget);
  REQUIRE(highs.getInfo().objective_function_value > egout_optimal_objective);

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-max-offset-test", "[highs_test_mip_solver]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/egout.mps";
  const double offset = 100;
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(filename);
  highs.run();
  const double og_optimal_objective = highs.getInfo().objective_function_value;
  HighsLp lp = highs.getLp();
  lp.offset_ = offset;
  highs.passModel(lp);
  highs.run();
  const double offset_optimal_objective =
      highs.getInfo().objective_function_value;
  REQUIRE(objectiveOk(offset + og_optimal_objective, offset_optimal_objective,
                      dev_run));

  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) lp.col_cost_[iCol] *= -1;
  lp.offset_ *= -1;
  lp.sense_ = ObjSense::kMaximize;
  highs.passModel(lp);
  highs.run();
  const double max_offset_optimal_objective =
      highs.getInfo().objective_function_value;
  REQUIRE(objectiveOk(max_offset_optimal_objective, -offset_optimal_objective,
                      dev_run));

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-get-saved-solutions-presolve", "[highs_test_mip_solver]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string solution_file = test_name + ".sol";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_improving_solution_save", true);
  highs.setOptionValue("mip_improving_solution_report_sparse", true);
  highs.setOptionValue("mip_improving_solution_file", solution_file);
  // #1724: Add row to the example so that solution is non-zero
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1, 1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  lp.row_lower_ = {1};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.num_col_ = 2;
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_ = {0, 1, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  highs.passModel(lp);
  highs.run();
  const std::vector<HighsObjectiveSolution> saved_objective_and_solution =
      highs.getSavedMipSolutions();
  const HighsInt num_saved_solution = saved_objective_and_solution.size();
  REQUIRE(num_saved_solution == 1);
  const HighsInt last_saved_solution = num_saved_solution - 1;
  REQUIRE(saved_objective_and_solution[last_saved_solution].objective ==
          highs.getInfo().objective_function_value);
  for (HighsInt iCol = 0; iCol < highs.getLp().num_col_; iCol++)
    REQUIRE(saved_objective_and_solution[last_saved_solution].col_value[iCol] ==
            highs.getSolution().col_value[iCol]);
  std::remove(solution_file.c_str());

  highs.resetThreadScheduler(true);
}

TEST_CASE("IP-infeasible-unbounded", "[highs_test_mip_solver]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  double delta = 0.2;
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 0;
  lp.col_cost_ = {-1, 0};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  // Add a trivially feasible row so that MIP is not solved as
  // unconstrained, hence the
  // presolve on/off difference is exposed
  lp.num_row_ = 1;
  lp.row_lower_ = {0};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};

  highs.setOptionValue("presolve", kHighsOffString);
  for (HighsInt k = 0; k < 2; k++) {
    for (HighsInt l = 0; l < 2; l++) {
      if (l == 0) {
        // Infeasible
        lp.col_lower_ = {0, delta};
        lp.col_upper_ = {kHighsInf, 1 - delta};
      } else {
        // Unbounded
        lp.col_lower_ = {0, -delta};
        lp.col_upper_ = {kHighsInf, 1 + delta};
      }
      // Solve
      highs.passModel(lp);
      highs.run();
      HighsModelStatus required_model_status;
      if (k == 0) {
        // Presolve off
        if (l == 0) {
          // MIP solver proves infeasiblilty
          required_model_status = HighsModelStatus::kInfeasible;
        } else {
          // Relaxation is unbounded, but origin is feasible
          required_model_status = HighsModelStatus::kUnbounded;
        }
      } else {
        // Presolve on
        if (l == 0) {
          // Inward integer rounding proves infeasiblilty
          required_model_status = HighsModelStatus::kInfeasible;
        } else {
          // Presolve identifies primal infeasible or unbounded
          required_model_status = HighsModelStatus::kUnboundedOrInfeasible;
        }
      }
      if (dev_run)
        printf(
            "For k = %d and l = %d, original bounds on col 1 are [%g, %g]: "
            "model status is \"%s\" and required status is \"%s\"\n",
            int(k), int(l), lp.col_lower_[1], lp.col_upper_[1],
            highs.modelStatusToString(highs.getModelStatus()).c_str(),
            highs.modelStatusToString(required_model_status).c_str());
      REQUIRE(highs.getModelStatus() == required_model_status);
    }
    highs.setOptionValue("presolve", kHighsOnString);
  }

  highs.resetThreadScheduler(true);
}

TEST_CASE("IP-with-fract-bounds-no-presolve", "[highs_test_mip_solver]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  // No presolve
  highs.setOptionValue("presolve", kHighsOffString);

  // IP without constraints and fractional bounds on variables
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 0;
  lp.col_cost_ = {1, -2, 3};
  lp.col_lower_ = {2.5, 2.5, 2.5};
  lp.col_upper_ = {6.5, 5.5, 7.5};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kInteger};

  // Solve
  highs.passModel(lp);
  highs.run();

  // Check status and optimal objective value
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(objectiveOk(highs.getInfo().objective_function_value, 2.0, dev_run));

  // Fix an integer variable to a fractional value
  lp.col_upper_[0] = 2.5;

  // Solve again
  highs.passModel(lp);
  highs.run();

  // Infeasible
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kInfeasible);

  highs.resetThreadScheduler(true);
}

/*
TEST_CASE("MIP-2084", "[highs_test_mip_solver]") {
// To be used to debug #2084
  Highs h;
  // No presolve
  h.setOptionValue("output_flag", dev_run);

  // Minimize
  //   3x + y
  // Subject to
  //   47x + 19y = 10000000002226
  //   23x + 57y = 10000000013254
  // General
  //   x y
  // End

  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {3, 1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  lp.row_lower_ = {10000000002226, 10000000013254};
  lp.row_upper_ = {10000000002226, 10000000013254};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {47, 23, 19, 57};

  // Solve
  h.passModel(lp);
  h.setOptionValue("presolve", kHighsOffString);
  h.run();
  HighsModelStatus require_model_status = h.getModelStatus();
  if (dev_run)
    printf("Solution is [%24.18g, %24.18g] with status %s\n",
           h.getSolution().col_value[0], h.getSolution().col_value[1],
           h.modelStatusToString(require_model_status).c_str());

  h.clearSolver();

  h.setOptionValue("presolve", "on");
  h.run();
  HighsModelStatus model_status = h.getModelStatus();
  if (dev_run)
    printf("Solution is [%24.18g, %24.18g] with status %s\n",
           h.getSolution().col_value[0], h.getSolution().col_value[1],
           h.modelStatusToString(model_status).c_str());
  REQUIRE(model_status == require_model_status);
}
*/

bool objectiveOk(const double optimal_objective,
                 const double require_optimal_objective, const bool dev_run) {
  double error = std::fabs(optimal_objective - require_optimal_objective) /
                 std::max(1.0, std::fabs(require_optimal_objective));
  bool error_ok = error < 1e-10;
  if (!error_ok && dev_run)
    printf("Objective is %g but require %g (error %g)\n", optimal_objective,
           require_optimal_objective, error);
  return error_ok;
}

bool solutionOk(const std::vector<double> optimal_solution,
                const std::vector<double> require_optimal_solution,
                const double feasibility_tolerance) {
  if (optimal_solution.size() != require_optimal_solution.size()) return false;
  HighsInt num_col = optimal_solution.size();
  for (HighsInt iCol = 0; iCol < num_col; iCol++)
    if (std::fabs(require_optimal_solution[iCol] - optimal_solution[iCol]) >
        feasibility_tolerance)
      return false;
  return true;
}

void solve(Highs& highs, const HighsModelStatus require_model_status,
           std::string presolve) {
  REQUIRE(highs.setOptionValue(kPresolveString, presolve) == HighsStatus::kOk);

  // start from scratch, so that a solution of a previous solve isn't used as a
  // start solution, and the solver data remain available after the solve
  REQUIRE(highs.clearSolver() == HighsStatus::kOk);

  REQUIRE(highs.run() == (require_model_status == HighsModelStatus::kSolveError
                              ? HighsStatus::kError
                              : HighsStatus::kOk));

  REQUIRE(highs.getModelStatus() == require_model_status);

  REQUIRE(highs.resetOptions() == HighsStatus::kOk);

  highs.resetThreadScheduler(true);
}

void solve(Highs& highs, std::string presolve,
           const HighsModelStatus require_model_status,
           const double require_optimal_objective,
           const double require_iteration_count) {
  solve(highs, require_model_status, presolve);
  if (require_model_status == HighsModelStatus::kOptimal)
    REQUIRE(objectiveOk(highs.getInfo().objective_function_value,
                        require_optimal_objective, dev_run));
}

void solve(Highs& highs, std::string presolve,
           const HighsModelStatus require_model_status,
           const std::vector<double> require_optimal_solution) {
  // get the tolerance before solve() resets the options
  const double mip_feasibility_tolerance =
      highs.getOptions().mip_feasibility_tolerance;
  solve(highs, require_model_status, presolve);
  if (require_model_status == HighsModelStatus::kOptimal)
    REQUIRE(solutionOk(highs.getSolution().col_value, require_optimal_solution,
                       mip_feasibility_tolerance));
}

void distillationMIP(Highs& highs) {
  SpecialLps special_lps;
  HighsLp lp;
  HighsModelStatus require_model_status;
  double optimal_objective;
  special_lps.distillationMip(lp, require_model_status, optimal_objective);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  // Presolve doesn't reduce the LP
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

void rowlessMIP(Highs& highs) {
  HighsLp lp;
  HighsModelStatus require_model_status;
  double optimal_objective;
  lp.num_col_ = 2;
  lp.num_row_ = 0;
  lp.col_cost_ = {1, -1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1, 1};
  lp.a_matrix_.start_ = {0, 0, 0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.sense_ = ObjSense::kMinimize;
  lp.offset_ = 0;
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  require_model_status = HighsModelStatus::kOptimal;
  optimal_objective = -1.0;
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  // Presolve reduces the LP to empty
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
  solve(highs, kHighsOffString, require_model_status, optimal_objective);
}

void rowlessMIP1(Highs& highs) {
  HighsLp lp;
  HighsModelStatus require_model_status;
  double optimal_objective;
  lp.num_col_ = 2;
  lp.num_row_ = 0;
  lp.col_cost_ = {1, -1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1, 1};
  lp.a_matrix_.start_ = {0, 0, 0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.sense_ = ObjSense::kMinimize;
  lp.offset_ = 0;
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  require_model_status = HighsModelStatus::kOptimal;
  optimal_objective = -1.0;
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  // Presolve reduces the LP to empty
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
  // solve(highs, kHighsOffString, require_model_status, optimal_objective);
}

void rowlessMIP2(Highs& highs) {
  HighsLp lp;
  HighsModelStatus require_model_status;
  double optimal_objective;
  lp.num_col_ = 2;
  lp.num_row_ = 0;
  lp.col_cost_ = {1, -1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1, 1};
  lp.a_matrix_.start_ = {0, 0, 0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.sense_ = ObjSense::kMinimize;
  lp.offset_ = 0;
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  require_model_status = HighsModelStatus::kOptimal;
  optimal_objective = -1.0;
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  // Presolve reduces the LP to empty
  // solve(highs, kHighsOnString, require_model_status, optimal_objective);
  solve(highs, kHighsOffString, require_model_status, optimal_objective);
}

TEST_CASE("issue-2122", "[highs_test_mip_solver]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/2122.lp";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.setOptionValue("mip_abs_gap", 0);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = -187612.944194;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("issue-2171", "[highs_test_mip_solver]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/2171.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.setOptionValue("mip_abs_gap", 0);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = -22375.7585461;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("issue-2204", "[highs_test_mip_solver]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-2204.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.setOptionValue("mip_abs_gap", 0);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 6.0;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("zi-round-and-shifting-heuristics", "[highs_test_mip_solver]") {
  std::string model_file = std::string(HIGHS_DIR) + "/check/instances/rgn.mps";

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  // Enable both heuristics
  highs.setOptionValue("mip_heuristic_run_zi_round", true);
  highs.setOptionValue("mip_heuristic_run_shifting", true);
  highs.readModel(model_file);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 82.19999924;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("no-analytic-centre", "[highs_test_mip_solver]") {
  // Issue #3761: switching off mip_find_analytic_centre means the analytic
  // centre is not computed
  std::string model_file = std::string(HIGHS_DIR) + "/check/instances/rgn.mps";

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_find_analytic_centre", false);
  highs.readModel(model_file);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 82.19999924;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("issue-2290", "[highs_test_mip_solver]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-2290.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.setOptionValue("mip_abs_gap", 0);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = -1.6666666666;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("issue-2409", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {-1, 1};
  lp.col_lower_ = {-kHighsInf, -kHighsInf};
  lp.col_upper_ = {kHighsInf, kHighsInf};
  lp.row_lower_ = {0.1, 0.1};
  lp.row_upper_ = {kHighsInf, kHighsInf};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {-1, 1, 1, 1};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kInteger};
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 0.1;
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  if (dev_run) printf("Testing that presolve reduces the problem to empty\n");
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() ==
          HighsPresolveStatus::kReducedToEmpty);

  if (dev_run)
    printf(
        "\nTesting that with presolve the correct optimal objective is "
        "found\n");
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
  highs.clearSolver();
  highs.setOptionValue("output_flag", dev_run);
  if (dev_run)
    printf(
        "\nTesting that without presolve the correct optimal objective is "
        "found\n");
  solve(highs, kHighsOffString, require_model_status, optimal_objective);
}

TEST_CASE("issue-2432", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 3;
  lp.col_cost_ = {-93, 25, 17};
  lp.col_lower_ = {-100, -100, -100};
  lp.col_upper_ = {120, 10, 0};
  lp.row_lower_ = {3994.5, -4878.3, -4930};
  lp.row_upper_ = {kHighsInf, kHighsInf, kHighsInf};
  lp.a_matrix_.start_ = {0, 3, 6, 9};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {-89, -0.1, -8.6, -40.7, 77.2, -6.5, -12, -23.7, 72.78};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous,
                     HighsVarType::kInteger};
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = -3777.57124352;
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  if (dev_run) printf("Testing that presolve reduces the problem\n");
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kReduced);

  if (dev_run)
    printf(
        "\nTesting that with presolve the correct optimal objective is "
        "found\n");
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
  highs.clearSolver();
  highs.setOptionValue("output_flag", dev_run);
  if (dev_run)
    printf(
        "\nTesting that without presolve the correct optimal objective is "
        "found\n");
  solve(highs, kHighsOffString, require_model_status, optimal_objective);
}

TEST_CASE("mip-lp-solver-string", "[highs_test_mip_solver]") {
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.setOptionValue(kMipLpSolverString, "fred") == HighsStatus::kError);
  REQUIRE(h.setOptionValue(kMipLpSolverString, kHighsChooseString) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kMipLpSolverString, kSimplexString) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kMipLpSolverString, kIpmString) == HighsStatus::kOk);

#ifdef HIPO
  REQUIRE(h.setOptionValue(kMipLpSolverString, kHipoString) ==
          HighsStatus::kOk);
#else
  REQUIRE(h.setOptionValue(kMipLpSolverString, kHipoString) ==
          HighsStatus::kError);
#endif

  REQUIRE(h.setOptionValue(kMipLpSolverString, kIpxString) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kMipLpSolverString, kPdlpString) ==
          HighsStatus::kError);

  REQUIRE(h.setOptionValue(kMipIpmSolverString, "fred") == HighsStatus::kError);
  REQUIRE(h.setOptionValue(kMipIpmSolverString, kHighsChooseString) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kMipIpmSolverString, kSimplexString) ==
          HighsStatus::kError);
  REQUIRE(h.setOptionValue(kMipIpmSolverString, kIpmString) ==
          HighsStatus::kOk);

#ifdef HIPO
  REQUIRE(h.setOptionValue(kMipIpmSolverString, kHipoString) ==
          HighsStatus::kOk);
#else
  REQUIRE(h.setOptionValue(kMipIpmSolverString, kHipoString) ==
          HighsStatus::kError);
#endif

  REQUIRE(h.setOptionValue(kMipIpmSolverString, kIpxString) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kMipIpmSolverString, kPdlpString) ==
          HighsStatus::kError);
}

TEST_CASE("mip-lp-solver", "[highs_test_mip_solver]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/flugpl.mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  const bool just_hipo_test = false;
  if (!just_hipo_test) {
    REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

    REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
    REQUIRE(h.setOptionValue(kMipLpSolverString, kIpxString) ==
            HighsStatus::kOk);
    REQUIRE(h.setOptionValue(kMipIpmSolverString, kIpxString) ==
            HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  }
#ifdef HIPO
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kMipLpSolverString, kHipoString) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kMipIpmSolverString, kHipoString) ==
          HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
#endif
}

/*
TEST_CASE("mip-sub-solver-time", "[highs_test_mip_solver]") {
  const std::string model = "flugpl";  //"rgn"; //
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("highs_analysis_level", kHighsAnalysisLevelMipTime);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
}
*/

TEST_CASE("get-fixed-lp", "[highs_test_mip_solver]") {
  std::string model = "avgas";
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  HighsLp fixed_lp;
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(h.getFixedLp(fixed_lp) == HighsStatus::kError);

  model = "flugpl";
  model_file = std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(h.getFixedLp(fixed_lp) == HighsStatus::kError);

  REQUIRE(h.run() == HighsStatus::kOk);
  double mip_optimal_objective = h.getInfo().objective_function_value;
  HighsSolution solution = h.getSolution();

  // Transform the incumbent MIP into the fixed LP
  HighsLp mip = h.getLp();
  std::vector<HighsInt> col_set;
  std::vector<double> fixed_value;
  for (HighsInt iCol = 0; iCol < mip.num_col_; iCol++) {
    if (mip.integrality_[iCol] == HighsVarType::kInteger) {
      col_set.push_back(iCol);
      fixed_value.push_back(solution.col_value[iCol]);
    }
  }
  h.clearIntegrality();
  HighsInt num_set_entries = col_set.size();
  h.changeColsBounds(num_set_entries, col_set.data(), fixed_value.data(),
                     fixed_value.data());
  h.setOptionValue(kPresolveString, kHighsOffString);
  REQUIRE(h.run() == HighsStatus::kOk);

  REQUIRE(std::abs(h.getInfo().objective_function_value -
                   mip_optimal_objective) < double_equal_tolerance);
  // In calling changeColsBounds, the incumbent solution was always
  // cleared, so there was no information from which to construct an
  // advanced basis. Hence simplex starts from a logical basis and
  // requires a positive number of iterations (#2556)
  //
  // Before code to retain solution if changing the bounds and
  // solution remains feasible
  //
  //  REQUIRE(h.getInfo().simplex_iteration_count > 0);
  REQUIRE(h.getInfo().simplex_iteration_count == 0);

  // Now, passing the MIP solution, there is information from which to
  // construct an advanced basis. In the case of flugpl, this is
  // optimal, so no simplex iterations are required
  h.clearSolver();
  h.setSolution(solution);
  REQUIRE(h.run() == HighsStatus::kOk);

  REQUIRE(std::abs(h.getInfo().objective_function_value -
                   mip_optimal_objective) < double_equal_tolerance);
  REQUIRE(h.getInfo().simplex_iteration_count == 0);

  // Now re-load the MIP, re-solve, and get the fixed LP
  REQUIRE(h.passModel(mip) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);

  // REQUIRE(h.getInfo().objective_function_value == mip_optimal_objective);
  REQUIRE(objectiveOk(mip_optimal_objective,
                      h.getInfo().objective_function_value, dev_run));

  REQUIRE(h.getFixedLp(fixed_lp) == HighsStatus::kOk);

  REQUIRE(h.passModel(fixed_lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);

  REQUIRE(std::abs(h.getInfo().objective_function_value -
                   mip_optimal_objective) < double_equal_tolerance);

  // Now run from saved solution (without presolve)
  h.clearSolver();
  h.setSolution(solution);
  REQUIRE(h.run() == HighsStatus::kOk);

  REQUIRE(std::abs(h.getInfo().objective_function_value -
                   mip_optimal_objective) < double_equal_tolerance);
  REQUIRE(h.getInfo().simplex_iteration_count == 0);

  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  // Perturb one of the integer variables for code coverage of
  // warning: makes fixed LP of flugpl infeasible
  std::vector<HighsVarType> integrality = h.getLp().integrality_;
  for (HighsInt iCol = 0; iCol < fixed_lp.num_col_; iCol++) {
    if (integrality[iCol] != HighsVarType::kContinuous) {
      solution.col_value[iCol] -= 0.01;
      break;
    }
  }

  REQUIRE(h.run() == HighsStatus::kOk);
  h.setSolution(solution);

  REQUIRE(h.getFixedLp(fixed_lp) == HighsStatus::kWarning);

  REQUIRE(h.passModel(fixed_lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);

  REQUIRE(h.getModelStatus() == HighsModelStatus::kInfeasible);

  h.resetThreadScheduler(true);
}

TEST_CASE("get-presolved-mip", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 3;
  lp.col_cost_ = {1, 1, 1};
  lp.col_lower_ = {0, -kHighsInf, -kHighsInf};
  lp.col_upper_ = {kHighsInf, kHighsInf, kHighsInf};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kInteger,
                     HighsVarType::kInteger};
  lp.row_lower_ = {2, 6, 8};
  lp.row_upper_ = {2, kHighsInf, kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 3, 6, 9};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {1, 1, 1, 1, -1, 2, 1, 3, -1};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  // Code coverage of highsVarTypeToString for all cases
  HighsLogOptions log_options = h.getOptions().log_options;
  for (HighsInt iVarType = -1;
       iVarType < HighsInt(HighsVarType::kImplicitInteger) + 2; iVarType++)
    highsLogUser(log_options, HighsLogType::kInfo, "Variable type %2d is %s\n",
                 int(iVarType), highsVarTypeToString(iVarType).c_str());
  h.passModel(lp);
  h.presolve();
  // Presolved MIP has an implied integer, so this tests passing such
  HighsLp presolved_lp = h.getPresolvedModel().lp_;
  h.run();
  const double lp_objective_value = h.getObjectiveValue();
  h.passModel(presolved_lp);
  h.run();
  const double presolved_lp_objective_value = h.getObjectiveValue();
  REQUIRE(presolved_lp_objective_value == lp_objective_value);
  h.resetThreadScheduler(true);
}

TEST_CASE("get-fixed-lp-semi", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 2;
  lp.col_cost_ = {1, 3, 1, 2};
  lp.col_lower_ = {0, 0, 1, 1};
  lp.col_upper_ = {1, 1, 3, 5};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kInteger,
                     HighsVarType::kSemiContinuous, HighsVarType::kSemiInteger};
  lp.row_lower_ = {4, 10};
  lp.row_upper_ = {kHighsInf, kHighsInf};
  lp.a_matrix_.start_ = {0, 2, 4, 6, 8};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1, 0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 1, 2, 1, 3, 1, 4, 5, 1};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue(kPresolveString, kHighsOffString);
  // Code coverage of highsVarTypeToString for four main types
  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++)
    highsLogUser(h.getOptions().log_options, HighsLogType::kInfo,
                 "Column %d is of type %s\n", int(iCol),
                 highsVarTypeToString(lp.integrality_[iCol]).c_str());
  h.passModel(lp);
  h.run();
  double mip_optimal_objective = h.getInfo().objective_function_value;
  HighsSolution solution = h.getSolution();
  HighsLp fixed_lp;
  REQUIRE(h.getFixedLp(fixed_lp) == HighsStatus::kOk);

  REQUIRE(h.passModel(fixed_lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);

  REQUIRE(h.getInfo().objective_function_value == mip_optimal_objective);
  h.resetThreadScheduler(true);
}

TEST_CASE("row-fixed-lp", "[highs_test_mip_solver]") {
  std::string model = "flugpl";
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  double mip_optimal_objective = h.getInfo().objective_function_value;
  HighsSolution solution = h.getSolution();

  HighsLp lp = h.getLp();
  h.clearIntegrality();
  h.changeRowsBounds(0, lp.num_row_ - 1, solution.row_value.data(),
                     solution.row_value.data());
  h.setOptionValue(kPresolveString, kHighsOffString);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getInfo().objective_function_value <=
          mip_optimal_objective + double_equal_tolerance);

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-2585", "[highs_test_mip_solver]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-2585.lp";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.setOptionValue("mip_abs_gap", 0);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = -175.91;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("issue-2173", "[highs_test_mip_solver]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-2173.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.setOptionValue("mip_abs_gap", 0);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = -26770.8075489;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("parallel-mip-determinism", "[highs_test_mip_solver]") {
  std::string filename = std::string(HIGHS_DIR) + "/check/instances/bell5.mps";
  HighsInt num_runs = 6;
  std::vector<HighsInt> lp_iters(num_runs);
  for (HighsInt i = 0; i < num_runs; i++) {
    Highs highs;
    highs.setOptionValue("output_flag", dev_run);
    highs.setOptionValue("mip_rel_gap", 0);
    highs.setOptionValue("threads", 2);
    highs.setOptionValue("parallel", kHighsOnString);
    if (i % 2 == 0) highs.setOptionValue("mip_search_simulate_concurrency", 1);
    highs.readModel(filename);
    const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
    const double optimal_objective = 8966406.491519;
    solve(highs, kHighsOffString, require_model_status, optimal_objective);
    lp_iters[i] = highs.getInfo().simplex_iteration_count;
    if (i > 0) {
      REQUIRE(lp_iters[i] == lp_iters[0]);
    }
  }
}

TEST_CASE("issue-2957", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 2};
  lp.col_lower_ = {0, 8};
  lp.col_upper_ = {20, 20};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous};
  lp.row_lower_ = {20.1};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.setOptionValue("mip_abs_gap", 0);
  highs.passModel(lp);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 28.2;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("issue-2975", "[highs_test_mip_solver]") {
  //   min  2*b + 99999*y
  //   s.t. a + b = 10
  //        a - 100*y <= 0
  //        a, b >= 0;  y binary
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsInt a = 0;
  HighsInt b = 1;
  HighsInt y = 2;
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_lower_ = {0, 0, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf, 1};
  lp.col_cost_ = {0, 2, 99999};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kContinuous,
                     HighsVarType::kInteger};
  lp.row_lower_ = {10, -kHighsInf};
  lp.row_upper_ = {10, 0};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {a, b, a, y};
  lp.a_matrix_.value_ = {1, 1, 1, -100};
  highs.passModel(lp);
  highs.run();
  REQUIRE(highs.getInfo().objective_function_value == 20);
  REQUIRE(highs.getSolution().col_value[y] == 0.0);

  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3118", "[highs_test_mip_solver]") {
  const double M = 1e10;
  //   min    x +   y
  //   s.t.   x + M*y = 1
  //        M*x +   y = 1
  //          x, y binary
  //   Initial "solution" x = y = 1/M
  //
  // This problem is found infeasible in presolve, but the point x = y
  // = 1/M is integer feasible to within the tolerances, so is
  // acccepted as an optimal solution to the problem
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);

  HighsInt x = 0;
  HighsInt y = 1;
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_lower_ = {0., 0.};
  lp.col_upper_ = {1., 1.};
  lp.col_cost_ = {1., 1.};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  lp.row_lower_ = {1., 1.};
  lp.row_upper_ = {1., 1.};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {x, y, x, y};
  lp.a_matrix_.value_ = {1., M, M, 1};
  highs.passModel(lp);

  std::vector<double> solution_values(lp.num_col_, 1 / M);
  highs.setSolution(2, nullptr, solution_values.data());

  // The reduced MIP has bounds [1, 0] on column 1, so the start
  // solution is trivially infeasible in the presolved space
  highs.run();
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(std::abs(2 / M - highs.getInfo().objective_function_value) < 1e-9);
  if (dev_run) highs.writeSolution("", 1);

  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3118a", "[highs_test_mip_solver]") {
  const double M = 1e10;
  //   max f = x
  //   s.t.    x - M*y  = -1
  //           x       <=  b
  //           x, y integer in [0, 2]x[0, 1]
  //
  // The MIP is not feasible over the integers for any b
  //
  // With initial "solution" x = 0; y = 1/M
  //
  // For b = 0: (0, 1/M) with f = 0 is the only feasible solution of
  // the relaxation, and it's also feasible for the MIP, so claiming
  // it is optimal when presolve identifies infeasibility is clearly
  // justified
  //
  // For b = 1: (1, 2/M) with f = 1 is the optimal solution of the
  // relaxation, and it's also feasible for the MIP. However, claiming
  // that the initial "solution" (0, 1/M) with f = 0 is optimal when
  // presolve identifies infeasibility is still justified, because
  // it's a point that is feasible for a MIP that is deemed infeasible
  // by presolve
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);

  HighsInt x = 0;
  HighsInt y = 1;
  HighsLp lp;
  lp.sense_ = ObjSense::kMaximize;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {2, 1};
  lp.col_cost_ = {1, 0};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  lp.row_lower_ = {-1, -kHighsInf};
  lp.row_upper_ = {-1, 0};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 3};
  lp.a_matrix_.index_ = {x, y, x};
  lp.a_matrix_.value_ = {1., -M, 1};

  for (HighsInt k = 0; k < 2; k++) {
    HighsInt b = k == 0 ? 0 : 1;
    lp.row_upper_[1] = b;

    highs.passModel(lp);

    // Solve as MIP
    if (dev_run)
      printf("================\nCase b = %d (MIP)\n================\n", int(b));
    highs.setOptionValue("solve_relaxation", false);
    std::vector<double> solution_values = {0, 1 / M};
    highs.setSolution(2, nullptr, solution_values.data());

    // The reduced MIP has bounds [1, 0] on column 1, so the start
    // solution is trivially infeasible in the presolved space
    highs.run();
    if (dev_run) highs.writeSolution("", 1);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);

    // Solve as LP
    if (dev_run)
      printf("===============\nCase b = %d (LP)\n===============\n", int(b));
    highs.setOptionValue("solve_relaxation", true);
    highs.clearSolver();
    highs.run();
    highs.writeSolution("", 1);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    double lp_objective_value = highs.getInfo().objective_function_value;

    solution_values = highs.getSolution().col_value;
    highs.setSolution(2, nullptr, solution_values.data());

    bool valid, integral, feasible;
    REQUIRE(highs.assessPrimalSolution(valid, integral, feasible) ==
            HighsStatus::kOk);
  }

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-equality-clique-fixing", "[highs_test_mip_solver]") {
  // Regression test: when an equality clique has all but one variable fixed,
  // the last active variable must be fixed before the clique is removed.
  const HighsInt ncols = 5;
  HighsLp lp;
  lp.num_col_ = ncols;
  lp.num_row_ = 0;
  lp.col_cost_.assign(ncols, 0.0);
  lp.col_lower_.assign(ncols, 0.0);
  lp.col_upper_.assign(ncols, 1.0);
  lp.integrality_.assign(ncols, HighsVarType::kInteger);
  lp.a_matrix_.start_.assign(ncols + 1, 0);

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);

  HighsCallback callback(&highs);
  const HighsOptions& options = highs.getOptions();
  HighsSolution solution;
  HighsMipSolver mipsolver(callback, options, lp, solution);
  mipsolver.mipdata_ =
      std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
  mipsolver.mipdata_->feastol = 1e-6;
  mipsolver.mipdata_->setupDomainPropagation();

  HighsCliqueTable& cliquetable = mipsolver.mipdata_->cliquetable;
  HighsDomain& domain = mipsolver.mipdata_->getDomain();

  // Add equality clique: x0 + x1 + x2 + x3 + x4 = 1
  HighsCliqueTable::CliqueVar clique[] = {
      {0, 1}, {1, 1}, {2, 1}, {3, 1}, {4, 1}};
  cliquetable.doAddClique(clique, 5, true);

  // Fix x0..x3 = 0 via vertexInfeasible (simulates what cleanupFixed does)
  for (HighsInt i = 0; i < 4; i++) {
    domain.fixCol(i, 0.0);
    cliquetable.vertexInfeasible(domain, i, 1);
  }

  // The last variable x4 must now be fixed to 1
  REQUIRE(domain.isFixed(4));
  REQUIRE(domain.col_lower_[4] == 1.0);

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-equality-clique-fixing-to-zero", "[highs_test_mip_solver]") {
  // Same as above but with val=0 clique entries: the active value is 0.
  // Fixing all but one variable to 1 (inactive) should fix the last to 0.
  const HighsInt ncols = 5;
  HighsLp lp;
  lp.num_col_ = ncols;
  lp.num_row_ = 0;
  lp.col_cost_.assign(ncols, 0.0);
  lp.col_lower_.assign(ncols, 0.0);
  lp.col_upper_.assign(ncols, 1.0);
  lp.integrality_.assign(ncols, HighsVarType::kInteger);
  lp.a_matrix_.start_.assign(ncols + 1, 0);

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);

  HighsCallback callback(&highs);
  const HighsOptions& options = highs.getOptions();
  HighsSolution solution;
  HighsMipSolver mipsolver(callback, options, lp, solution);
  mipsolver.mipdata_ =
      std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
  mipsolver.mipdata_->feastol = 1e-6;
  mipsolver.mipdata_->setupDomainPropagation();

  HighsCliqueTable& cliquetable = mipsolver.mipdata_->cliquetable;
  HighsDomain& domain = mipsolver.mipdata_->getDomain();

  // Add equality clique with val=0: (1-x0) + (1-x1) + ... + (1-x4) = 1
  HighsCliqueTable::CliqueVar clique[] = {
      {0, 0}, {1, 0}, {2, 0}, {3, 0}, {4, 0}};
  cliquetable.doAddClique(clique, 5, true);

  // Fix x0..x3 = 1 via vertexInfeasible (makes their val=0 entry infeasible)
  for (HighsInt i = 0; i < 4; i++) {
    domain.fixCol(i, 1.0);
    cliquetable.vertexInfeasible(domain, i, 0);
  }

  // The last variable x4 must now be fixed to 0
  REQUIRE(domain.isFixed(4));
  REQUIRE(domain.col_upper_[4] == 0.0);

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-clique-table-duplicate-size-two-cliques",
          "[highs_test_mip_solver]") {
  // the clique table may contain several size-two cliques on the same edge;
  // removing one of them must not hide the edge of the others
  HighsCliqueTable::CliqueVar edge[] = {{0, 1}, {1, 1}};
  HighsCliqueTable::CliqueVar otherEdge[] = {{0, 1}, {2, 1}};

  // remove the clique added last
  {
    HighsCliqueTable cliquetable(3);
    cliquetable.doAddClique(edge, 2);
    cliquetable.doAddClique(edge, 2);
    REQUIRE(cliquetable.numCliques() == 2);
    cliquetable.removeClique(1);
    REQUIRE(cliquetable.haveCommonClique(edge[0], edge[1]));
    cliquetable.removeClique(0);
    REQUIRE(!cliquetable.haveCommonClique(edge[0], edge[1]));
  }

  // remove the clique added first
  {
    HighsCliqueTable cliquetable(3);
    cliquetable.doAddClique(edge, 2);
    cliquetable.doAddClique(otherEdge, 2);
    cliquetable.doAddClique(edge, 2);
    cliquetable.removeClique(0);
    REQUIRE(cliquetable.haveCommonClique(edge[0], edge[1]));
    REQUIRE(cliquetable.haveCommonClique(otherEdge[0], otherEdge[1]));
    cliquetable.removeClique(2);
    REQUIRE(!cliquetable.haveCommonClique(edge[0], edge[1]));
    REQUIRE(cliquetable.haveCommonClique(otherEdge[0], otherEdge[1]));
  }
}

TEST_CASE("MIP-clique-table-identical-row-clique", "[highs_test_mip_solver]") {
  // a row clique that is identical to an existing clique is not added again;
  // the existing clique takes over the row origin unless it stems from another
  // row, and an equation makes it an equality clique
  const HighsInt ncols = 3;
  HighsLp lp;
  lp.num_col_ = ncols;
  lp.num_row_ = 0;
  lp.col_cost_.assign(ncols, 0.0);
  lp.col_lower_.assign(ncols, 0.0);
  lp.col_upper_.assign(ncols, 1.0);
  lp.integrality_.assign(ncols, HighsVarType::kInteger);
  lp.a_matrix_.start_.assign(ncols + 1, 0);

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);

  HighsCallback callback(&highs);
  const HighsOptions& options = highs.getOptions();
  HighsSolution solution;

  // x0 + x1 + x2 <= 1
  const HighsCliqueTable::CliqueVar clique[] = {{0, 1}, {1, 1}, {2, 1}};
  const HighsInt row = 0;

  // creates a mip solver whose clique table contains the clique with the given
  // origin, then adds the row clique (equation or inequality) of the given row
  auto addRowCliqueToTable = [&](HighsMipSolver& mipsolver,
                                 HighsInt existingOrigin, bool equality) {
    mipsolver.mipdata_ =
        std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
    mipsolver.mipdata_->feastol = 1e-6;
    mipsolver.mipdata_->setupDomainPropagation();
    HighsCliqueTable& cliquetable = mipsolver.mipdata_->cliquetable;
    cliquetable.doAddClique(clique, ncols, false, existingOrigin);
    // addClique may change the literals, so pass a copy
    HighsCliqueTable::CliqueVar rowClique[] = {clique[0], clique[1], clique[2]};
    cliquetable.addClique(mipsolver, rowClique, ncols, equality, row);
    return cliquetable.numCliques();
  };

  // the existing clique does not stem from a row: it takes over the origin,
  // which is recorded as a deleted row when the clique is removed
  {
    HighsMipSolver mipsolver(callback, options, lp, solution);
    REQUIRE(addRowCliqueToTable(mipsolver, kHighsIInf, false) == 1);
    HighsCliqueTable& cliquetable = mipsolver.mipdata_->cliquetable;
    cliquetable.removeClique(0);
    REQUIRE(cliquetable.getDeletedRows().size() == 1);
    REQUIRE(cliquetable.getDeletedRows()[0] == row);
  }

  // the existing clique stems from a model row whose index is unknown, or from
  // the same row: the clique is not added again
  for (const HighsInt existingOrigin : {HighsInt{-1}, row}) {
    HighsMipSolver mipsolver(callback, options, lp, solution);
    REQUIRE(addRowCliqueToTable(mipsolver, existingOrigin, false) == 1);
  }

  // the existing clique stems from another row: both cliques are kept
  {
    HighsMipSolver mipsolver(callback, options, lp, solution);
    REQUIRE(addRowCliqueToTable(mipsolver, row + 1, false) == 2);
  }

  // an equation makes the existing clique an equality clique: fixing all but
  // one variable to zero fixes the last one to one
  {
    HighsMipSolver mipsolver(callback, options, lp, solution);
    REQUIRE(addRowCliqueToTable(mipsolver, kHighsIInf, true) == 1);
    HighsCliqueTable& cliquetable = mipsolver.mipdata_->cliquetable;
    HighsDomain& domain = mipsolver.mipdata_->getDomain();
    for (HighsInt i = 0; i < ncols - 1; i++) {
      domain.fixCol(i, 0.0);
      cliquetable.vertexInfeasible(domain, i, 1);
    }
    REQUIRE(domain.isFixed(ncols - 1));
    REQUIRE(domain.col_lower_[ncols - 1] == 1.0);
  }

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-clique-merging-equation-neighbours", "[highs_test_mip_solver]") {
  // clique merging fixes all common neighbours of an equation to zero, even if
  // they are not adjacent to each other, and it ignores members that are
  // fixed to zero
  const HighsInt ncols = 5;
  HighsLp lp;
  lp.num_col_ = ncols;
  lp.num_row_ = 0;
  lp.col_cost_.assign(ncols, 0.0);
  lp.col_lower_.assign(ncols, 0.0);
  lp.col_upper_.assign(ncols, 1.0);
  lp.integrality_.assign(ncols, HighsVarType::kInteger);
  lp.a_matrix_.start_.assign(ncols + 1, 0);

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);

  HighsCallback callback(&highs);
  const HighsOptions& options = highs.getOptions();
  HighsSolution solution;

  // x3 and x4 are adjacent to x0 and x1, but not to each other
  const HighsCliqueTable::CliqueVar edges[][2] = {
      {{3, 1}, {0, 1}}, {{3, 1}, {1, 1}}, {{4, 1}, {0, 1}}, {{4, 1}, {1, 1}}};

  // creates a mip solver whose clique table contains the edges and the
  // equation over the first numEquationVars columns, then runs clique merging
  // after fixing the given columns to zero
  auto runMerging = [&](HighsMipSolver& mipsolver, HighsInt numEquationVars,
                        const std::vector<HighsInt>& zeroCols) {
    mipsolver.mipdata_ =
        std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
    mipsolver.mipdata_->feastol = 1e-6;
    mipsolver.mipdata_->setupDomainPropagation();
    HighsCliqueTable& cliquetable = mipsolver.mipdata_->cliquetable;
    HighsDomain& domain = mipsolver.mipdata_->getDomain();
    for (const auto& edge : edges) cliquetable.doAddClique(edge, 2);
    const HighsCliqueTable::CliqueVar equation[] = {{0, 1}, {1, 1}, {2, 1}};
    cliquetable.doAddClique(equation, numEquationVars, true, 0);
    for (HighsInt col : zeroCols) {
      domain.fixCol(col, 0.0);
      cliquetable.vertexInfeasible(domain, col, 1);
    }
    cliquetable.runCliqueMerging(domain);
    return std::make_pair(domain.isFixedToVal(3, 0), domain.isFixedToVal(4, 0));
  };

  // x0 + x1 = 1: both common neighbours are fixed to zero
  {
    HighsMipSolver mipsolver(callback, options, lp, solution);
    const auto fixed = runMerging(mipsolver, 2, {});
    REQUIRE(fixed.first);
    REQUIRE(fixed.second);
  }

  // x0 + x1 + x2 = 1 with x2 fixed to zero: x2 is ignored, so both common
  // neighbours of x0 and x1 are fixed to zero
  {
    HighsMipSolver mipsolver(callback, options, lp, solution);
    const auto fixed = runMerging(mipsolver, 3, {2});
    REQUIRE(fixed.first);
    REQUIRE(fixed.second);
  }

  highs.resetThreadScheduler(true);
}

TEST_CASE("MIP-clique-merging-skipped-clique-subsumption",
          "[highs_test_mip_solver]") {
  // clique merging skips the extension of a clique that cannot be extended,
  // but it still removes the cliques that the clique contains; such cliques
  // can arise without new edges, e.g. by fixings
  const HighsInt ncols = 4;
  HighsLp lp;
  lp.num_col_ = ncols;
  lp.col_cost_.assign(ncols, 0.0);
  lp.col_lower_.assign(ncols, 0.0);
  lp.col_upper_.assign(ncols, 1.0);
  lp.integrality_.assign(ncols, HighsVarType::kInteger);
  // a redundant row x0 + x1 + x2 + x3 <= 4, since clique merging stops once
  // the number of clique entries grew by the number of model nonzeros (it
  // would stop after the first clique without model nonzeros)
  lp.num_row_ = 1;
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {4.0};
  lp.a_matrix_.num_col_ = ncols;
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_ = {0, 1, 2, 3, 4};
  lp.a_matrix_.index_ = {0, 0, 0, 0};
  lp.a_matrix_.value_ = {1.0, 1.0, 1.0, 1.0};

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);

  HighsCallback callback(&highs);
  const HighsOptions& options = highs.getOptions();
  HighsSolution solution;

  auto setupMipSolver = [&](HighsMipSolver& mipsolver) {
    mipsolver.mipdata_ =
        std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
    mipsolver.mipdata_->feastol = 1e-6;
    mipsolver.mipdata_->setupDomainPropagation();
  };

  // checks that the clique table consists of the clique x0 + x1 + x2 <= 1
  // only, and that no row was deleted
  auto checkOnlyClique012 = [&](HighsCliqueTable& cliquetable) {
    REQUIRE(cliquetable.numCliques() == 1);
    for (HighsInt col = 0; col < 3; col++)
      REQUIRE(cliquetable.numCliques(col, 1) == 1);
    REQUIRE(cliquetable.numCliques(3, 1) == 0);
    // the only clique contains x0, x1 and x2, and nothing else
    REQUIRE(cliquetable.findCommonClique({0, 1}, {1, 1}).second == 3);
    REQUIRE(cliquetable.getDeletedRows().empty());
  };

  // the row clique x0 + x1 + x2 <= 1 cannot be extended by x3, which is only
  // adjacent to x0 and x1; fixing x3 to zero makes the clique {x0, x1, x3} a
  // subset of the row clique, which is removed by the next merging
  {
    HighsMipSolver mipsolver(callback, options, lp, solution);
    setupMipSolver(mipsolver);
    HighsCliqueTable& cliquetable = mipsolver.mipdata_->cliquetable;
    HighsDomain& domain = mipsolver.mipdata_->getDomain();
    const HighsCliqueTable::CliqueVar rowClique[] = {{0, 1}, {1, 1}, {2, 1}};
    const HighsCliqueTable::CliqueVar otherClique[] = {{0, 1}, {1, 1}, {3, 1}};
    cliquetable.doAddClique(rowClique, 3, false, 0);
    cliquetable.doAddClique(otherClique, 3);
    cliquetable.runCliqueMerging(domain);
    REQUIRE(cliquetable.numCliques() == 2);
    domain.fixCol(3, 0.0);
    cliquetable.vertexInfeasible(domain, 3, 1);
    REQUIRE(cliquetable.numCliques() == 2);
    cliquetable.runCliqueMerging(domain);
    checkOnlyClique012(cliquetable);
  }

  // the equation x0 + x1 + x2 = 1 is merged without checking for subsumption,
  // so the clique {x0, x1} is kept; after a rebuild, the equation does not
  // stem from a known row anymore and is merged as a table clique, which
  // removes the clique {x0, x1}
  {
    HighsMipSolver mipsolver(callback, options, lp, solution);
    setupMipSolver(mipsolver);
    HighsCliqueTable& cliquetable = mipsolver.mipdata_->cliquetable;
    HighsDomain& domain = mipsolver.mipdata_->getDomain();
    const HighsCliqueTable::CliqueVar equation[] = {{0, 1}, {1, 1}, {2, 1}};
    const HighsCliqueTable::CliqueVar subset[] = {{0, 1}, {1, 1}};
    cliquetable.doAddClique(equation, 3, true, 0);
    cliquetable.doAddClique(subset, 2);
    cliquetable.runCliqueMerging(domain);
    REQUIRE(cliquetable.numCliques() == 2);
    presolve::HighsPostsolveStack postsolveStack;
    postsolveStack.initializeIndexMaps(1, ncols);
    const std::vector<HighsInt> colIndex = {0, 1, 2, 3};
    const std::vector<HighsInt> rowIndex = {0};
    cliquetable.rebuild(ncols, postsolveStack, domain, colIndex, rowIndex);
    REQUIRE(cliquetable.numCliques() == 2);
    cliquetable.runCliqueMerging(domain);
    checkOnlyClique012(cliquetable);
  }

  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3170", "[highs_test_mip_solver]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-3170.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.setOptionValue("mip_abs_gap", 0);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = -21446579.3647;
  solve(highs, kHighsOffString, require_model_status, optimal_objective);
  highs.setOptionValue("output_flag", dev_run);
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("issue-3171", "[highs_test_mip_solver]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-3171.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 42215.5250005;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("issue-3262", "[highs_test_mip_solver]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);

  HighsLp lp;
  lp.sense_ = ObjSense::kMinimize;
  lp.num_col_ = 2;
  lp.num_row_ = 3;
  lp.col_lower_ = {-kHighsInf, -kHighsInf};
  lp.col_upper_ = {kHighsInf, kHighsInf};
  lp.col_cost_ = {0., 0.};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous};
  lp.row_lower_ = {1., -kHighsInf, 1.};
  lp.row_upper_ = {kHighsInf, 307., kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 5};
  lp.a_matrix_.index_ = {1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {-100., 1., -1., 1., -1.};

  highs.passModel(lp);
  highs.setOptionValue(kPresolveString, kHighsOffString);

  REQUIRE_NOTHROW(highs.run());

  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-2900", "[highs_test_mip_solver]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-2900.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 294856559.369;
  solve(highs, kHighsOffString, require_model_status, optimal_objective);
  highs.setOptionValue("output_flag", dev_run);
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("redcost-fixing-large-bounds", "[highs_test_mip_solver]") {
  // Regression: addRootRedcost must not stall when an integer variable
  // has a finite bound exceeding kHighsIInf (e.g. 1e19 > 9.2e18), and must
  // not cast bounds outside the range of HighsInt (undefined behaviour)
  auto getLurkingBounds = [&](double lower, double upper, double redcost) {
    HighsLp lp;
    lp.num_col_ = 1;
    lp.num_row_ = 0;
    lp.sense_ = ObjSense::kMinimize;
    lp.offset_ = 0;
    lp.col_cost_ = {redcost};
    lp.col_lower_ = {lower};
    lp.col_upper_ = {upper};
    lp.integrality_ = {HighsVarType::kInteger};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_ = {0, 0};

    Highs highs;
    highs.setOptionValue("output_flag", false);
    highs.passModel(lp);

    HighsCallback callback(&highs);
    const HighsOptions& options = highs.getOptions();
    HighsSolution solution;
    HighsMipSolver mipsolver(callback, options, lp, solution);
    mipsolver.mipdata_ =
        std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
    mipsolver.mipdata_->feastol = 1e-6;
    mipsolver.mipdata_->lower_bound = 0.0;
    mipsolver.mipdata_->setupDomainPropagation();
    mipsolver.mipdata_->integral_cols.push_back(0);

    std::vector<double> lpredcost = {redcost};
    double lpobjective = 0.0;

    mipsolver.mipdata_->redcostfixing.addRootRedcost(mipsolver, lpredcost,
                                                     lpobjective);

    return mipsolver.mipdata_->redcostfixing.getLurkingBounds(
        mipsolver, mipsolver.mipdata_->getDomain());
  };

  // 1. finite bounds: lurking bounds lie between the bounds
  auto lurkingBounds = getLurkingBounds(0.0, 10.0, 1.0);
  REQUIRE(!lurkingBounds.empty());
  for (const auto& lurkingBound : lurkingBounds) {
    REQUIRE(lurkingBound.second.boundtype == HighsBoundType::kUpper);
    REQUIRE(lurkingBound.second.boundval >= 0.0);
    REQUIRE(lurkingBound.second.boundval <= 9.0);
  }
  lurkingBounds = getLurkingBounds(-10.0, 0.0, -1.0);
  REQUIRE(!lurkingBounds.empty());
  for (const auto& lurkingBound : lurkingBounds) {
    REQUIRE(lurkingBound.second.boundtype == HighsBoundType::kLower);
    REQUIRE(lurkingBound.second.boundval >= -9.0);
    REQUIRE(lurkingBound.second.boundval <= 0.0);
  }

  // 2. other bound exceeding kHighsIInf: treated as infinite
  REQUIRE(!getLurkingBounds(0.0, 1e19, 1.0).empty());
  REQUIRE(!getLurkingBounds(-1e19, 0.0, -1.0).empty());

  // 3. bound that cannot be handled (too large for HighsInt or for the
  // integer arithmetic, or infinite): no lurking bounds
  REQUIRE(getLurkingBounds(1e16, 1e19, 1.0).empty());
  REQUIRE(getLurkingBounds(-1e19, -1e16, -1.0).empty());
  REQUIRE(getLurkingBounds(-kHighsInf, 0.0, 1.0).empty());
  REQUIRE(getLurkingBounds(0.0, kHighsInf, -1.0).empty());

  // 4. bound close to kHighsIInf and other bound treated as infinite:
  // lurking bounds stay in the range of HighsInt (none for 64-bit HighsInt,
  // since the bound is too large)
  for (const auto& lurkingBound :
       getLurkingBounds(static_cast<double>(kHighsIInf - 10), 1e19, 1.0))
    REQUIRE(lurkingBound.second.boundval <= static_cast<double>(kHighsIInf));
  for (const auto& lurkingBound :
       getLurkingBounds(-1e19, -static_cast<double>(kHighsIInf - 10), -1.0))
    REQUIRE(lurkingBound.second.boundval >= -static_cast<double>(kHighsIInf));
}

TEST_CASE("pr-3261", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_ = {2, 2};
  lp.col_lower_ = {0, 2};
  lp.col_upper_ = {1, 3};
  lp.row_lower_ = {0};
  lp.row_upper_ = {7};
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {2, 2};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kSemiContinuous};
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 7.0;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("pr-3260", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, 0, 0};
  lp.col_lower_ = {0, 0, -3};
  lp.col_upper_ = {0, 1, 0};
  lp.row_lower_ = {-1, -1};
  lp.row_upper_ = {-1, -1};
  lp.a_matrix_.start_ = {0, 2, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kContinuous};
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 0.0;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("dual-fix-probing-nonzero-cost", "[highs_test_mip_solver]") {
  // Probing x=1 makes rows 0,1 redundant, removing all lower locks on y.
  // Since y has positive cost, dual fix probing fixes y=0 during x=1 probe.
  // Probing x=0 propagates y=2 from rows 0,1,2.  Merging gives y=2-2x
  // substitution, incrementing numReductions.
  //
  // Rows:  x + y >= 1    (lower lock on y)
  //       2x + y >= 2    (lower lock on y)
  //      -2x + y <= 2    (upper lock on y)
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 3;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_cost_ = {0.0, 1.0};
  lp.col_lower_ = {0.0, 0.0};
  lp.col_upper_ = {1.0, 10.0};
  lp.row_lower_ = {1.0, 2.0, -kHighsInf};
  lp.row_upper_ = {kHighsInf, kHighsInf, 2.0};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 2;
  lp.a_matrix_.num_row_ = 3;
  lp.a_matrix_.start_ = {0, 3, 6};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {1.0, 2.0, -2.0, 1.0, 1.0, 1.0};

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);

  HighsCallback callback(&highs);
  const HighsOptions& options = highs.getOptions();
  HighsSolution solution;
  HighsMipSolver mipsolver(callback, options, lp, solution);
  mipsolver.mipdata_ =
      std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
  mipsolver.mipdata_->feastol = 1e-6;
  mipsolver.mipdata_->setupDomainPropagation();

  HighsDomain& domain = mipsolver.mipdata_->getDomain();
  HighsImplications& implications = mipsolver.mipdata_->implications;

  domain.getDualFixProbingPropagation().recomputeLocks();
  domain.setDualFixProbingActive(true);

  HighsInt numBoundChgs = 0;
  implications.runProbing(0, numBoundChgs);

  domain.setDualFixProbingActive(false);
  domain.propagate();

  REQUIRE(!domain.infeasible());
  // Merging up/down implications yields substitution y = 2 - 2x
  REQUIRE(numBoundChgs > 0);
  REQUIRE(implications.substitutions.size() == 1);
  REQUIRE(implications.substitutions[0].substcol == 1);
  REQUIRE(implications.substitutions[0].staycol == 0);
  REQUIRE(implications.substitutions[0].offset == 2.0);
  REQUIRE(implications.substitutions[0].scale == -2.0);

  highs.resetThreadScheduler(true);
}

TEST_CASE("dual-fix-probing-tentative-global-fix", "[highs_test_mip_solver]") {
  // Probing x in either direction forces k=0 via propagation.
  // The tentative clique mechanism should detect this and globally fix k=0.
  //
  // Rows:  x + k + z <= 1   (x=1 forces k+z <= 0 => k=0)
  //       -x + k + z <= 0   (x=0 forces k+z <= 0 => k=0)
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_cost_ = {0.0, 0.0, 0.0};
  lp.col_lower_ = {0.0, 0.0, 0.0};
  lp.col_upper_ = {1.0, 1.0, 1.0};
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {1.0, 0.0};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kContinuous};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 3;
  lp.a_matrix_.num_row_ = 2;
  // col 0 (x): row 0 coeff 1, row 1 coeff -1
  // col 1 (k): row 0 coeff 1, row 1 coeff 1
  // col 2 (z): row 0 coeff 1, row 1 coeff 1
  lp.a_matrix_.start_ = {0, 2, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
  lp.a_matrix_.value_ = {1.0, -1.0, 1.0, 1.0, 1.0, 1.0};

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);

  HighsCallback callback(&highs);
  const HighsOptions& options = highs.getOptions();
  HighsSolution solution;
  HighsMipSolver mipsolver(callback, options, lp, solution);
  mipsolver.mipdata_ =
      std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
  mipsolver.mipdata_->feastol = 1e-6;
  mipsolver.mipdata_->setupDomainPropagation();

  HighsDomain& domain = mipsolver.mipdata_->getDomain();
  HighsImplications& implications = mipsolver.mipdata_->implications;

  domain.getDualFixProbingPropagation().recomputeLocks();
  domain.setDualFixProbingActive(true);

  HighsInt numBoundChgs = 0;
  implications.runProbing(0, numBoundChgs);

  domain.setDualFixProbingActive(false);
  domain.propagate();

  REQUIRE(!domain.infeasible());
  // k (col 1) globally fixed to 0 by tentative clique mechanism
  REQUIRE(domain.isFixed(1));
  REQUIRE(domain.col_lower_[1] == 0.0);
  REQUIRE(domain.col_upper_[1] == 0.0);

  highs.resetThreadScheduler(true);
}

TEST_CASE("dual-fix-probing-tentative-clique-complement",
          "[highs_test_mip_solver]") {
  // Complement case: x=1 fixes k=0 via propagation (safe implication),
  // x=0 fixes k=1 via zero-cost lock removal (unsafe, only tentative).
  // The tentative clique mechanism discovers x + k = 1.
  //
  // Cols: x binary (0), k binary (1, cost 0), y continuous [0,10] (2)
  // Rows: x + k <= 1        (upper lock on k; propagation: x=1 => k=0)
  //       k + y >= 0.5      (lower lock on k; not redundant before zero-cost
  //       fix)
  //
  // x=1: propagation from R0 fixes k=0 (safe).
  // x=0: R0 max activity = 0+1 = 1 <= 1 => RHS redundant, upper lock removed.
  //      All upper locks gone, cost=0 => zero-cost fix k=1 (unsafe).
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_cost_ = {0.0, 0.0, 0.0};
  lp.col_lower_ = {0.0, 0.0, 0.0};
  lp.col_upper_ = {1.0, 1.0, 10.0};
  lp.row_lower_ = {-kHighsInf, 0.5};
  lp.row_upper_ = {1.0, kHighsInf};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kContinuous};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 3;
  lp.a_matrix_.num_row_ = 2;
  // col 0 (x): row 0 coeff 1
  // col 1 (k): row 0 coeff 1, row 1 coeff 1
  // col 2 (y): row 1 coeff 1
  lp.a_matrix_.start_ = {0, 1, 3, 4};
  lp.a_matrix_.index_ = {0, 0, 1, 1};
  lp.a_matrix_.value_ = {1.0, 1.0, 1.0, 1.0};

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);

  HighsCallback callback(&highs);
  const HighsOptions& options = highs.getOptions();
  HighsSolution solution;
  HighsMipSolver mipsolver(callback, options, lp, solution);
  mipsolver.mipdata_ =
      std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
  mipsolver.mipdata_->feastol = 1e-6;
  mipsolver.mipdata_->setupDomainPropagation();

  HighsDomain& domain = mipsolver.mipdata_->getDomain();
  HighsImplications& implications = mipsolver.mipdata_->implications;
  HighsCliqueTable& cliquetable = mipsolver.mipdata_->cliquetable;

  domain.getDualFixProbingPropagation().recomputeLocks();
  domain.setDualFixProbingActive(true);

  HighsInt numBoundChgs = 0;
  implications.runProbing(0, numBoundChgs);

  domain.setDualFixProbingActive(false);
  domain.propagate();

  REQUIRE(!domain.infeasible());
  // k (col 1) substituted by complement of x: k = 1 - x
  const auto* subst = cliquetable.getSubstitution(1);
  REQUIRE(subst != nullptr);
  REQUIRE(subst->substcol == 1);
  REQUIRE(subst->replace.col == 0);
  REQUIRE(subst->replace.val == 0);

  highs.resetThreadScheduler(true);
}

TEST_CASE("dual-fix-probing-tentative-clique-equivalence",
          "[highs_test_mip_solver]") {
  // Equivalence case: x=1 fixes k=1 via propagation (safe implication),
  // x=0 fixes k=0 via zero-cost lock removal (unsafe, only tentative).
  // The tentative clique mechanism discovers x = k.
  //
  // Cols: x binary (0), k binary (1, cost 0), y continuous [0,10] (2)
  // Rows: -x + k >= 0       (lower lock on k; propagation: x=1 => k>=1 => k=1)
  //        k + y <= 10.5    (upper lock on k; not redundant before zero-cost
  //        fix)
  //
  // x=1: propagation from R0 fixes k=1 (safe).
  // x=0: R0 min activity = 0+0 = 0 >= 0 => LHS redundant, lower lock removed.
  //      All lower locks gone, cost=0 => zero-cost fix k=0 (unsafe).
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_cost_ = {0.0, 0.0, 0.0};
  lp.col_lower_ = {0.0, 0.0, 0.0};
  lp.col_upper_ = {1.0, 1.0, 10.0};
  lp.row_lower_ = {0.0, -kHighsInf};
  lp.row_upper_ = {kHighsInf, 10.5};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kContinuous};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 3;
  lp.a_matrix_.num_row_ = 2;
  // col 0 (x): row 0 coeff -1
  // col 1 (k): row 0 coeff 1, row 1 coeff 1
  // col 2 (y): row 1 coeff 1
  lp.a_matrix_.start_ = {0, 1, 3, 4};
  lp.a_matrix_.index_ = {0, 0, 1, 1};
  lp.a_matrix_.value_ = {-1.0, 1.0, 1.0, 1.0};

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);

  HighsCallback callback(&highs);
  const HighsOptions& options = highs.getOptions();
  HighsSolution solution;
  HighsMipSolver mipsolver(callback, options, lp, solution);
  mipsolver.mipdata_ =
      std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
  mipsolver.mipdata_->feastol = 1e-6;
  mipsolver.mipdata_->setupDomainPropagation();

  HighsDomain& domain = mipsolver.mipdata_->getDomain();
  HighsImplications& implications = mipsolver.mipdata_->implications;
  HighsCliqueTable& cliquetable = mipsolver.mipdata_->cliquetable;

  domain.getDualFixProbingPropagation().recomputeLocks();
  domain.setDualFixProbingActive(true);

  HighsInt numBoundChgs = 0;
  implications.runProbing(0, numBoundChgs);

  domain.setDualFixProbingActive(false);
  domain.propagate();

  REQUIRE(!domain.infeasible());
  // k (col 1) substituted by x: k = x
  const auto* subst = cliquetable.getSubstitution(1);
  REQUIRE(subst != nullptr);
  REQUIRE(subst->substcol == 1);
  REQUIRE(subst->replace.col == 0);
  REQUIRE(subst->replace.val == 1);

  highs.resetThreadScheduler(true);
}

TEST_CASE("presolve-free-integer-column", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 6;
  lp.num_row_ = 2;
  lp.col_cost_ = {-50, 0, 0, -3, 5, 0};
  lp.col_lower_ = {-kHighsInf, -kHighsInf, -kHighsInf, 0, 0, -3};
  lp.col_upper_ = {9, kHighsInf, kHighsInf, 6, 1, 6};
  lp.row_lower_ = {-kHighsInf, -2};
  lp.row_upper_ = {-6, -2};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 3, 4, 5, 6, 7};
  lp.a_matrix_.index_ = {1, 0, 1, 1, 1, 1, 0};
  lp.a_matrix_.value_ = {-1, -1, -1, -3, 1, 4, -1};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kContinuous,
                     HighsVarType::kInteger,    HighsVarType::kInteger,
                     HighsVarType::kInteger,    HighsVarType::kInteger};
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = -468;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
}

TEST_CASE("issue-3274-1", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 3;
  lp.col_cost_ = {0, 1, 0, 0};
  lp.col_lower_ = {-kHighsInf, -kHighsInf, 0, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf, kHighsInf, kHighsInf};
  lp.row_lower_ = {0, 0, -12};
  lp.row_upper_ = {kHighsInf, 0, kHighsInf};
  lp.a_matrix_.start_ = {0, 1, 2, 5, 7};
  lp.a_matrix_.index_ = {1, 0, 0, 1, 2, 1, 2};
  lp.a_matrix_.value_ = {1, 1, -1, 1, -68, -1, -1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kContinuous, HighsVarType::kInteger};

  for (const std::string& presolve : {kHighsOnString, kHighsOffString}) {
    Highs highs;
    highs.setOptionValue("output_flag", dev_run);
    REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
    solve(highs, presolve, HighsModelStatus::kOptimal, 0.0);
  }
}

TEST_CASE("issue-3274-2", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {1, 0, 0};
  lp.col_lower_ = {1, -kHighsInf, -kHighsInf};
  lp.col_upper_ = {3, 1, kHighsInf};
  lp.row_lower_ = {13, 0};
  lp.row_upper_ = {kHighsInf, 0};
  lp.a_matrix_.start_ = {0, 2, 4, 5};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 1};
  lp.a_matrix_.value_ = {9, 1, 7, -1, -1};
  lp.integrality_ = {HighsVarType::kSemiContinuous, HighsVarType::kInteger,
                     HighsVarType::kInteger};

  for (const std::string& presolve : {kHighsOnString, kHighsOffString}) {
    Highs highs;
    highs.setOptionValue("output_flag", dev_run);
    REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
    solve(highs, presolve, HighsModelStatus::kOptimal, 1.0);
  }
}

TEST_CASE("pr-3268", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 5;
  lp.num_row_ = 3;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_ = {0, 0, 0, 0, 0};
  lp.col_lower_ = {-1, -1, -2, 0, 1};
  lp.col_upper_ = {kHighsInf, 0, 0, 1, 2};
  lp.row_lower_ = {-kHighsInf, -4, 2};
  lp.row_upper_ = {-5, -4, 2};
  lp.a_matrix_.start_ = {0, 2, 4, 6, 8, 10};
  lp.a_matrix_.index_ = {1, 2, 0, 1, 0, 1, 0, 2, 1, 2};
  lp.a_matrix_.value_ = {2, -2, 1, -6, 3, 2, -1, 1, -2, 1};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kInteger,
                     HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kSemiInteger};
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  solve(highs, kHighsOnString, HighsModelStatus::kInfeasible);
}

TEST_CASE("issue-3271", "[highs_test_mip_solver]") {
  // LP is
  //
  // min 3z subject to -15.5 <= x; x <= 4.5, y free z = 0; x, y, z all integer
  //
  // During row pass of HPresolve::initialRowAndColPresolve, singleton
  // row -15.5 <= x is removed, giving x \in [-15.5, 4.5] and, since
  // the colunn is empty, x is fixed to 4.5 - unless bound on x is
  // rounded to 4 first.
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 1;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_cost_ = {0, 0, 3};
  lp.col_lower_ = {-kHighsInf, -kHighsInf, 0};
  lp.col_upper_ = {4.5, kHighsInf, 0};
  lp.row_lower_ = {-15.5};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kInteger};
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  solve(highs, kHighsOnString, HighsModelStatus::kOptimal);
}

TEST_CASE("issue-3273", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 3;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_ = {1, 1, 0, 0};
  lp.col_lower_ = {0, 0, -kHighsInf, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf, 1, 1};
  lp.row_lower_ = {0, 0, -kHighsInf};
  lp.row_upper_ = {kHighsInf, kHighsInf, 12};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 3, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {-1, -1, 1, 1, 1000, 1};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kInteger};
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  std::vector<double> optimal_solution = {1, 11, 1, 1};
  solve(highs, kHighsOffString, require_model_status, optimal_solution);
  highs.setOptionValue("output_flag", dev_run);
  solve(highs, kHighsOnString, require_model_status, optimal_solution);
  highs.setOptionValue("output_flag", dev_run);

  // "Ultimate" optimal solution is
  //
  // (1+2*epsilon, 11+epsilon, 1+epsilon, 1)
  //
  // which has objective 12 + 3*epsilon
  //
  // Have to use epsilon = mip_feasibility_tolerance/2 due to rounding
  // in computing 1 + 2 * epsilon
  double epsilon = 0.5 * highs.getOptions().mip_feasibility_tolerance;
  HighsSolution solution;
  solution.col_value = {1 + 2 * epsilon, 11 + epsilon, 1 + epsilon, 1};
  highs.setSolution(solution);
  highs.setOptionValue(kPresolveString, kHighsOffString);
  REQUIRE(highs.run() == HighsStatus::kOk);

  REQUIRE(highs.getModelStatus() == require_model_status);

  highs.resetThreadScheduler(true);
}

TEST_CASE("dominated-column-double-fixing", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 12;
  lp.num_row_ = 10;
  lp.col_names_ = {"c0", "c1", "c3",  "c4",  "c5", "c6",
                   "c7", "c8", "c10", "c11", "c9", "c2"};
  lp.col_cost_ = {-6, -4, 4, 8, 1, 5, -3, -3, -10, 4, 0, 0};
  lp.col_lower_.assign(lp.num_col_, 0);
  lp.col_upper_.assign(lp.num_col_, 1);
  lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
  lp.row_lower_ = {-kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf,
                   -2,         -kHighsInf, -kHighsInf, -1,         -kHighsInf};
  lp.row_upper_ = {3, -2, 3, 1, 4, -2, -1, 4, -1, 1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 8, 11, 13, 14, 17, 20, 23, 27, 30, 33, 38};
  lp.a_matrix_.index_ = {5, 9, 1, 3, 4, 5, 6, 8, 1, 4, 5, 5, 8,
                         2, 1, 6, 7, 2, 7, 8, 1, 4, 8, 1, 3, 4,
                         9, 4, 5, 6, 1, 8, 9, 4, 6, 7, 8, 9};
  lp.a_matrix_.value_ = {-4, 1,  -1, -4, -3, 1,  -1, 3,  4,  1,  -4, -1, 1,
                         -1, -2, 1,  -1, -2, -1, -4, -1, -4, -2, -3, 1,  -1,
                         -1, 4,  4,  -1, 1,  4,  -1, -2, -1, 1,  3,  1};

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  solve(highs, kHighsOffString, HighsModelStatus::kInfeasible);
  highs.setOptionValue("output_flag", dev_run);
  solve(highs, kHighsOnString, HighsModelStatus::kInfeasible);
}

TEST_CASE("implied-integer-bound-rounding", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 6;
  lp.num_row_ = 6;
  lp.sense_ = ObjSense::kMinimize;
  lp.offset_ = -4;
  lp.col_cost_ = {5, 0, 0, 0, 0, -2.5};
  lp.col_lower_ = {-kHighsInf, -kHighsInf, 0, -kHighsInf, -kHighsInf, -10};
  lp.col_upper_ = {6, 4.5, 1, 6.25, 10, kHighsInf};
  lp.row_lower_ = {-kHighsInf, -kHighsInf, 40, -30, -kHighsInf, -28.5};
  lp.row_upper_ = {kHighsInf, 2, 40, -30, 0.5, kHighsInf};
  lp.integrality_ = {HighsVarType::kInteger,    HighsVarType::kContinuous,
                     HighsVarType::kInteger,    HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kContinuous};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 3, 7, 10, 13, 15, 19};
  lp.a_matrix_.index_ = {0, 2, 3, 1, 2, 3, 5, 1, 2, 3,
                         2, 3, 5, 1, 3, 1, 2, 3, 5};
  lp.a_matrix_.value_ = {1.5, 7,  1, -1, -1.0 / 3, 2, 0.5, -1.0 / 3, 1,  -5,
                         -1,  -9, 3, 1,  1,        1, -1,  -1,       -20};

  const double optimal_objective = -48401.0 / 1614.0;
  for (const std::string& presolve : {kHighsOnString, kHighsOffString}) {
    Highs highs;
    highs.setOptionValue("output_flag", dev_run);
    REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
    solve(highs, presolve, HighsModelStatus::kOptimal, optimal_objective);
  }
}

TEST_CASE("implied-row-dual-bound-invalidation", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 6;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, 0, 0, 0, 4, -2};
  lp.col_lower_ = {-kHighsInf, -5, 0, -5, 0, 0};
  lp.col_upper_ = {-10, kHighsInf, kHighsInf, 5, 7, 2};
  lp.row_lower_ = {-13, 11};
  lp.row_upper_ = {kHighsInf, 11};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kInteger, HighsVarType::kContinuous,
                     HighsVarType::kInteger, HighsVarType::kInteger};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 4, 5, 6, 8, 10};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 1, 1, 0, 1, 0, 1};
  lp.a_matrix_.value_ = {-3, 1, -1, -1, -2, -1, -8, 1, -1, 10};

  for (const std::string& presolve : {kHighsOnString, kHighsOffString}) {
    Highs highs;
    highs.setOptionValue("output_flag", dev_run);
    REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
    solve(highs, presolve, HighsModelStatus::kOptimal, -4.0);
  }
}

/*
TEST_CASE("unresolved-infeasible-or-unbounded", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_.assign(lp.num_col_, 0);
  lp.col_lower_.assign(lp.num_col_, -kHighsInf);
  lp.col_upper_.assign(lp.num_col_, kHighsInf);
  lp.row_lower_ = {0, -19};
  lp.row_upper_ = lp.row_lower_;
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kInteger};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {1, 2, 0, 2};
  lp.a_matrix_.value_ = {4, -1, 8, 1};

  for (const std::string& presolve : {kHighsOnString, kHighsOffString}) {
    Highs highs;
    //    highs.setOptionValue("output_flag", dev_run);
    REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
    solve(highs, presolve, HighsModelStatus::kInfeasible);
  }
}
*/

TEST_CASE("implied-equation-unbounded", "[highs_test_mip_solver]") {
  // the MIP is unbounded, since x2 can be decreased and x1 increased without
  // bound. with MIP presolve off, the root LP relaxation is still presolved,
  // and the implied bounds on the row duals then point towards infinite row
  // bounds. such rows must not be identified as implied equations
  HighsLp lp;
  lp.num_col_ = 8;
  lp.num_row_ = 2;
  lp.col_cost_ = {-4, -1, 0, 0, 0, 0, -3, -4};
  lp.col_lower_ = {-kHighsInf, 0, -kHighsInf, 0, 4, 0, 0, -10};
  lp.col_upper_ = {5, kHighsInf, 3, 1, 9, 4, 1, 10};
  lp.row_lower_ = {-19, -1};
  lp.row_upper_ = {kHighsInf, kHighsInf};
  lp.integrality_ = {HighsVarType::kInteger,        HighsVarType::kInteger,
                     HighsVarType::kInteger,        HighsVarType::kInteger,
                     HighsVarType::kSemiContinuous, HighsVarType::kInteger,
                     HighsVarType::kInteger,        HighsVarType::kContinuous};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2, 3, 4, 6, 8, 9, 11};
  lp.a_matrix_.index_ = {0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1};
  lp.a_matrix_.value_ = {7, -9, -1, -3, -1, -3, -3, 1, 1, 2, -8};

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  for (const std::string& presolve : {kHighsOffString, kHighsOnString}) {
    highs.clearSolver();
    REQUIRE(highs.setOptionValue(kPresolveString, presolve) ==
            HighsStatus::kOk);
    REQUIRE(highs.run() == HighsStatus::kOk);
    const HighsModelStatus model_status = highs.getModelStatus();
    REQUIRE((model_status == HighsModelStatus::kUnbounded ||
             model_status == HighsModelStatus::kUnboundedOrInfeasible));
  }
  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3389", "[highs_test_mip_solver]") {
  // tol and coeff are powers of 2, so all data below is exact. with y = 1, the
  // rows give 1 <= x <= 2 - 1 / coeff = 2 - tol / 2, and x = 2 - tol / 2 is
  // integral within the MIP feasibility tolerance
  const double tol = 1.0 / (1 << 20);
  const double coeff = 2 / tol;
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 4;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_ = {1, 0};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {3, 3};
  lp.row_lower_ = {-0.5 * coeff, -kHighsInf, 1, -kHighsInf};
  lp.row_upper_ = {kHighsInf, 0.5 * coeff - 1, kHighsInf, 1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 2, 3};
  lp.a_matrix_.value_ = {-coeff,          -coeff, 1.5 * coeff - 1,
                         1.5 * coeff - 1, 1,      1};
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.setOptionValue("mip_feasibility_tolerance", tol) ==
          HighsStatus::kOk);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  for (const std::string& presolve : {kHighsOffString, kHighsOnString}) {
    highs.clearSolver();
    REQUIRE(highs.setOptionValue(kPresolveString, presolve) ==
            HighsStatus::kOk);
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    const double objective = highs.getInfo().objective_function_value;
    REQUIRE((std::fabs(objective - 1) < 1e-8 ||
             std::fabs(objective - (2 - 0.5 * tol)) < 1e-8));
  }
  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3389-binding-row", "[highs_test_mip_solver]") {
  // tol and coeff are powers of 2, so all data below is exact. with y = 1,
  // row 0 gives x <= 2 - tol / 2 and row 1 gives x <= 2 - tol / 8. the
  // smallest worst-case bound on x comes from row 0 (coefficient 1), but row 1
  // (coefficient coeff) is the binding row: each row's bound has to be rounded
  // with its own tolerance. x = 2 - tol / 2 is integral within the MIP
  // feasibility tolerance
  const double tol = 1.0 / (1 << 20);
  const double coeff = 2 / tol;
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 4;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_ = {1, 0};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {3, 3};
  lp.row_lower_ = {-(1 - 0.5 * tol), -coeff * (1 - 0.125 * tol), 1, -kHighsInf};
  lp.row_upper_ = {kHighsInf, kHighsInf, kHighsInf, 1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 2, 3};
  lp.a_matrix_.value_ = {-1, -coeff, 1, coeff, 1, 1};
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.setOptionValue("mip_feasibility_tolerance", tol) ==
          HighsStatus::kOk);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  for (const std::string& presolve : {kHighsOffString, kHighsOnString}) {
    highs.clearSolver();
    REQUIRE(highs.setOptionValue(kPresolveString, presolve) ==
            HighsStatus::kOk);
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    const double objective = highs.getInfo().objective_function_value;
    REQUIRE((std::fabs(objective - 1) < 1e-8 ||
             std::fabs(objective - (2 - 0.5 * tol)) < 1e-8));
  }
  highs.resetThreadScheduler(true);
}

TEST_CASE("large-int-bounds", "[highs_test_mip_solver]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/large-int-bounds.lp";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.setOptionValue("mip_abs_gap", 0);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 9;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3433", "[highs_test_mip_solver]") {
  // conflict analysis used to keep the weaker of two relaxed bounds for the
  // same domain change, which led to a wrong optimal objective for some seeds
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-3433.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 19;
  for (HighsInt seed : {11, 15, 124, 127, 267}) {
    // solve resets the options
    highs.setOptionValue("output_flag", dev_run);
    highs.setOptionValue("random_seed", seed);
    highs.setOptionValue("parallel", kHighsOffString);
    highs.setOptionValue("mip_rel_gap", 0);
    // the mip solver would otherwise start from the previous solution
    highs.clearSolver();
    solve(highs, kHighsOnString, require_model_status, optimal_objective);
  }
  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3451", "[highs_test_mip_solver]") {
  // reduced version of the model in issue 3451. IPX stops with "no progress"
  // before centring when computing the analytic centre, but the KKT check
  // reports the solution as optimal. Fixing columns at bounds of this
  // uncentred point used to make the feasible model infeasible. The same
  // cause led to a wrong optimal objective in issue 3452
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-3451.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = -135.865250363;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3461", "[highs_test_mip_solver]") {
  // model in issue 3461. A row has a coefficient 1.0000010735453797 among
  // coefficients 1. strengthenInequalities removed residual terms with small
  // reduced cost from the cover search without accounting for their maximum
  // contribution, and derived an invalid coefficient, giving the wrong optimal
  // objective 23138
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-3461.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  highs.setOptionValue("mip_abs_gap", 0);
  highs.readModel(filename);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = 21166;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-3478", "[highs_test_mip_solver]") {
  // model tolls.lp in issue 3478. HighsLpAggregator dropped coefficients with
  // |val| <= small_matrix_value without accounting for their contribution
  // |val| * bound to the aggregated row, which led to invalid cuts and the
  // wrong optimal objective -6016.354106
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/issue-3478.lp";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("mip_rel_gap", 0);
  REQUIRE(highs.readModel(filename) == HighsStatus::kOk);
  const HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
  const double optimal_objective = -6254.734457;
  solve(highs, kHighsOnString, require_model_status, optimal_objective);
  highs.resetThreadScheduler(true);
}

TEST_CASE("conflict-pool-sync-empty-conflict", "[highs_test_mip_solver]") {
  // an empty conflict, which can be derived when a proof is violated by the
  // global bounds alone, is stored at the end of the conflict entries and
  // used to be accessed out of range when synchronising the conflict pools of
  // the parallel mip solver
  HighsConflictPool workerPool(10, 100);
  HighsConflictPool globalPool(10, 100);
  HighsDomainChange domchg{1.0, 0, HighsBoundType::kLower};
  workerPool.addConflictFromOtherPool(&domchg, 1);
  workerPool.addConflictFromOtherPool(nullptr, 0);
  REQUIRE(workerPool.getNumConflicts() == 2);

  workerPool.syncConflictPool(globalPool);
  REQUIRE(workerPool.getNumConflicts() == 0);
  REQUIRE(globalPool.getNumConflicts() == 2);

  const auto& ranges = globalPool.getConflictRanges();
  REQUIRE(ranges[0].second - ranges[0].first == 1);
  REQUIRE(ranges[1].second - ranges[1].first == 0);
}

TEST_CASE("issue-3510", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 6;
  lp.num_row_ = 5;
  lp.col_cost_ = {0, 0, 0, 0, 0, 1e6};
  lp.col_lower_ = {0, 0, 0, -0.003, -0.003, 0};
  lp.col_upper_ = {1, 1, 1, 0, 0, inf};
  lp.integrality_ = {HighsVarType::kInteger,    HighsVarType::kInteger,
                     HighsVarType::kInteger,    HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kContinuous};
  lp.row_lower_ = {0, -inf, -inf, 0, 0.04};
  lp.row_upper_ = {inf, 0.003, 0.0003, inf, inf};
  lp.a_matrix_.start_ = {0, 4, 8, 9, 11, 15, 16};
  lp.a_matrix_.index_ = {0, 1, 2, 4, 1, 2, 3, 4, 4, 1, 4, 0, 2, 3, 4, 4};
  lp.a_matrix_.value_ = {0.000303,
                         0.00265844244777602,
                         0.0003,
                         0.035,
                         0.00265844244777602,
                         0.0003,
                         0.0003,
                         0.007,
                         0.08,
                         1.0,
                         2.0,
                         1.0,
                         1.0,
                         1.0,
                         -0.04,
                         1.0};
  lp.col_names_ = {"c0", "c1", "c2", "c3", "c4", "c5"};
  lp.row_names_ = {"r0", "r1", "r2", "r3", "r4"};
  std::vector<HighsInt> start_index = {0, 1, 2};
  std::vector<double> start_value = {1, 1, 0};

  Highs h;
  h.setOptionValue("output_flag", dev_run);
  // Fourier-Motzkin off was necessaary to expose the bug
  REQUIRE(
      h.setOptionValue("presolve_rule_off", 1 << kPresolveRuleFourierMotzkin) ==
      HighsStatus::kOk);
  // First pass uses large coefficient for c5, yielding a large
  // objective in the original space, thus stressing its irrelevance
  // to the reduced problem
  for (HighsInt k = 0; k < 2; k++) {
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    REQUIRE(h.setSolution(3, start_index.data(), start_value.data()) ==
            HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(h.getObjectiveValue() == 0);
    lp.col_cost_[5] = 1.0;
  }

  h.resetGlobalScheduler(true);
}

TEST_CASE("issue-3573", "[highs_test_mip_solver]") {
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue(kPresolveString, kHighsOffString);
  double epsilon = 0.5 * h.getOptions().mip_feasibility_tolerance;
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 1};
  lp.col_lower_ = {2 + epsilon, 0};
  lp.col_upper_ = {3, 3};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  lp.row_lower_ = {3};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};

  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  lp.col_lower_[0] = {2};
  lp.col_upper_[0] = {3 - epsilon};
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  lp.col_lower_[0] = {2 + 3 * epsilon};
  lp.col_upper_[0] = {3 - 3 * epsilon};
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kInfeasible);

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3618", "[highs_test_mip_solver]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string model_file = test_name + ".lp";
  FILE* file = fopen(model_file.c_str(), "w");
  fprintf(file, "%s",
          "Minimize\n obj: x0 + x1\nSubject To\n c1: x0 + x1 >= "
          "2.00000011\nBounds\n 1 <= x0 <= 1.00000007\n 1 <= x1 <= "
          "1.00000005\nEnd\n");
  fclose(file);
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  std::remove(model_file.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3726-mip", "[highs_test_mip_solver]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string model_file = test_name + ".lp";
  FILE* file = fopen(model_file.c_str(), "w");
  fprintf(file, "%s",
          "Maximize\nobj: 5 x + 4 y + 3 z\nSubject To\nc1: 2 x + 3 y + z <= "
          "5\nc2: 4 x + y + 2 z <= 11\nc3: 3 x + 4 y + 2 z <= 8\nBounds\nx <= "
          "2\ny <= 2\nz <= 2\n"
          "General\nx y z\nEnd\n");
  fclose(file);

  Highs h;
  std::string text;
  const bool logging = dev_run;
  auto testObjectiveBound = [&](const double objective_bound,
                                const HighsModelStatus require_model_status) {
    h.clearSolver();
    std::string line =
        highsFormatToString("%s %11.4g", text.c_str(), objective_bound);
    if (logging) highsPrintStringAsHeading(line);
    h.setOptionValue("objective_bound", objective_bound);
    REQUIRE(h.run() == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == require_model_status);
  };

  h.setOptionValue("output_flag", logging);
  const double default_objective_bound = h.getOptions().objective_bound;
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  // objective_bound is designed for LPs, but (see #3726) solving a
  // MIP with optimal objective 13 when objective_bound = -20 results
  // in it being declared infeasible immediately since
  // HighsMipSolver.cpp:206 mipdata_->getDomain().infeasible() is
  // true!
  //
  // Current fix (in #3787) is just to reset objective_bound to
  // kHighsInf if it's been changed when solving a MIP
  //
  // MIP as a minimization has objective f = -5 x - 4 y - 3 z
  //
  // Its optimal objective value is -13
  //
  // However, when objective_bound = -20, solving the MIP (either
  // minimizing f or maximizing -f) results in it being declared
  // infeasible immediately since HighsMipSolver.cpp:206
  // mipdata_->getDomain().infeasible() is true!
  //
  // This is presumably because
  // mipsolver.options_mip_->objective_bound is being used to set
  // upper_limit and optimality_limit (in HighsMipSolverData::init())
  // - hence it's being interpreted in the context of _primal_ bounds!
  //
  // The following code studies the problem as a minimization of f -
  // because it's easier to think about! - and then the original
  // mazimization of -f (see #3726)
  //
  // Note: objective_bound is designed for LPs where, in the dual
  // simplex solver, it's used to terminate if the dual objective
  // satisfies the bound [When the LP is a minimization, dual simplex
  // maximizes the dual objective, so termination occurs when this
  // exceeds the value of objective_bound - which is why the default
  // value of objective_bound is kHighsInf.] The MIP solver uses this
  // to avoid solving LPs to optimality if they won't yield a better
  // primal solution than the incumbent.
  for (HighsInt k = 0; k < 2; k++) {
    h.clearSolver();
    text = k == 0 ? "Solving min MIP with default objective bound of "
                  : "Solving max MIP with default objective bound of ";
    testObjectiveBound(default_objective_bound, HighsModelStatus::kOptimal);
    const double optimal_objective_value = h.getObjectiveValue();
    const double objective_bound = -20;
    HighsModelStatus require_model_status = HighsModelStatus::kOptimal;
    text = k == 0 ? "Solving min MIP with objective bound of "
                  : "Solving max MIP with objective bound of ";
    testObjectiveBound(objective_bound, require_model_status);

    if (k == 1) break;

    // Now negate the objecive and change the sense to maximization
    const HighsLp& lp = h.getLp();
    std::vector<double> cost = lp.col_cost_;
    for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) cost[iCol] *= -1;
    REQUIRE(h.changeColsCost(0, lp.num_col_ - 1, cost.data()) ==
            HighsStatus::kOk);
    REQUIRE(h.changeObjectiveSense(ObjSense::kMaximize) == HighsStatus::kOk);
  }

  std::remove(model_file.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3742", "[highs_test_mip_solver]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string model_file = test_name + ".lp";
  FILE* file = fopen(model_file.c_str(), "w");
  fprintf(file, "%s",
          "Maximize\n obj: + 77 x1 + 59 x2 + 49 x3 + 30 x4 + 39 x5 + 76 x6 + "
          "24 x7\nSubject To\n c1: + 76 x1 + 72 x2 + 22 x3 + 29 x4 + 23 x5 + "
          "75 x6 + 18 x7 <= 157\n c2: + 67 x1 + 27 x2 + 87 x3 + 42 x4 + 86 x5 "
          "+ 39 x6 + 21 x7 <= 184\nBinary\n x1 x2 x3 x4 x5 x6 x7\nEnd\n");

  fclose(file);
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue(kPresolveString, kHighsOffString);
  h.setOptionValue("mip_max_nodes", 1);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kWarning);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kSolutionLimit);
  // Code coverate for writing objective bound and MIP rel gap
  // whenever a primal solution is available
  h.writeSolution("");
  h.writeSolution("", 1);

  std::remove(model_file.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3768", "[highs_test_mip_solver]") {
  const std::string model = "3768";
  const std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  h.resetThreadScheduler(true);
}

TEST_CASE("presolve-scaled-row-activity", "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 6;
  lp.num_row_ = 3;
  lp.col_cost_ = {-256, 0, 35.84375, 0.390625, 2.75, 3.71875};
  lp.col_lower_ = {-8192, -kHighsInf, -kHighsInf, 6, -kHighsInf, 3};
  lp.col_upper_ = {kHighsInf, kHighsInf, 5, 12, -1, 4};
  lp.row_lower_ = {-95, -23.125, 148.40625};
  lp.row_upper_ = {-94.9375, -23.109375, 148.40625};
  lp.a_matrix_.start_ = {0, 1, 3, 5, 6, 7, 8};
  lp.a_matrix_.index_ = {0, 0, 1, 1, 2, 1, 2, 2};
  lp.a_matrix_.value_ = {-1024, -0.5, 0.5, 0.125, 35.8125, -2.4375, 3, 2.71875};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kInteger,
                     HighsVarType::kInteger,    HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kInteger};

  for (const std::string& presolve : {kHighsOnString, kHighsOffString}) {
    Highs highs;
    highs.setOptionValue("output_flag", dev_run);
    REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
    solve(highs, presolve, HighsModelStatus::kOptimal, 128.125);
  }
}

TEST_CASE("presolve-scaled-row-activity-infeasible",
          "[highs_test_mip_solver]") {
  HighsLp lp;
  lp.num_col_ = 9;
  lp.num_row_ = 5;
  lp.offset_ = 18;
  lp.col_cost_ = {8.46875, 0.59765625, -0.75, -1.25390625, -224,
                  0.03125, 0.03125,    0.125, 0.44140625};
  lp.col_lower_ = {-kHighsInf, -7.015625,  -kHighsInf, 2, -16384,
                   -kHighsInf, -kHighsInf, -kHighsInf, 4};
  lp.col_upper_ = {4,  -6.984375, -1,        2, kHighsInf,
                   13, kHighsInf, kHighsInf, 10};
  lp.row_lower_ = {-47.03125, 55.171875, -39.55859375, -kHighsInf, 13.875};
  lp.row_upper_ = {-46.96875, 55.171875, -39.54296875, -27, 13.875};
  lp.a_matrix_.start_ = {0, 2, 3, 4, 5, 6, 7, 9, 10, 11};
  lp.a_matrix_.index_ = {2, 4, 1, 4, 4, 0, 1, 0, 2, 3, 2};
  lp.a_matrix_.value_ = {0.125, 4.96875, -6.875, 3,  0.984375, -512,
                         1,     -0.5,    0.5,    -1, -7.0625};
  lp.integrality_ = {HighsVarType::kInteger,    HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kInteger,
                     HighsVarType::kContinuous, HighsVarType::kContinuous,
                     HighsVarType::kInteger,    HighsVarType::kContinuous,
                     HighsVarType::kContinuous};

  for (const std::string& presolve : {kHighsOnString, kHighsOffString}) {
    Highs highs;
    highs.setOptionValue("output_flag", dev_run);
    REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
    solve(highs, presolve, HighsModelStatus::kOptimal, 67573.0 / 4096.0);
  }
}

TEST_CASE("issue-3980", "[highs_test_mip_solver]") {
  // the transformed lp computes the distances of the lp solution to the
  // column bounds after the clean-up of the variable bounds, which may tighten
  // the column bounds. here, the clean-up turns the infinite lower bound of a
  // free integer column into a finite one.
  // objective: min x
  // columns: x (free integer), y (binary)
  // row: x >= -5
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 0};
  lp.col_lower_ = {-kHighsInf, 0};
  lp.col_upper_ = {kHighsInf, 1};
  lp.row_lower_ = {-5};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.start_ = {0, 1, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.passModel(lp);

  HighsCallback callback(&highs);
  const HighsOptions& options = highs.getOptions();
  HighsSolution solution;
  HighsMipSolver mipsolver(callback, options, lp, solution);
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mipsolver.timer_, true);
  mipsolver.setProfiling(&profiling);
  mipsolver.mipdata_ =
      std::unique_ptr<HighsMipSolverData>(new HighsMipSolverData(mipsolver));
  mipsolver.mipdata_->feastol = 1e-6;
  mipsolver.mipdata_->epsilon = 1e-9;
  mipsolver.mipdata_->setupDomainPropagation();
  mipsolver.mipdata_->integral_cols = {0, 1};

  // solve the lp relaxation: x = -5
  HighsLpRelaxation lprelaxation(mipsolver);
  lprelaxation.setProfiling(&profiling);
  lprelaxation.loadModel();
  REQUIRE(lprelaxation.resolveLp() == HighsLpRelaxation::Status::kOptimal);
  REQUIRE(lprelaxation.getSolution().col_value[0] == -5.0);

  // variable lower bound x >= 100 y - 150 that implies x >= -150
  HighsDomain& domain = mipsolver.mipdata_->getDomain();
  HighsImplications& implications = mipsolver.mipdata_->implications;
  implications.addVLB(0, 1, 100.0, -150.0);
  REQUIRE(domain.col_lower_[0] == -kHighsInf);

  HighsTransformedLp transLp(lprelaxation, implications, domain);
  REQUIRE(domain.col_lower_[0] == -150.0);

  // transform -x <= 5: x is shifted by its lower bound, i.e. x = x' - 150 with
  // x' >= 0, which gives -x' <= -145 with x' = 145 in the lp solution. with
  // integersPositive = false, the integer column is complemented with its
  // closest bound, which picks the infinite upper bound if the distances are
  // stale.
  HighsTransformedLp::TransformedRow transformedRow;
  bool integersPositive = false;
  REQUIRE(
      transLp.transform({0}, {-1.0}, 5.0, transformedRow, integersPositive));
  REQUIRE(transformedRow.vars.size() == 1);
  REQUIRE(static_cast<double>(transformedRow.rhs) == -145.0);
  REQUIRE(transformedRow.vars[0].val == -1.0);
  REQUIRE(transformedRow.vars[0].solval == 145.0);

  highs.resetThreadScheduler(true);
}
