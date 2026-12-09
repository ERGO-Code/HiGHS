#include "HCheckConfig.h"
#include "Highs.h"
#include "SpecialLps.h"
#include "catch.hpp"
#include "presolve/HPresolve.h"

const bool dev_run = false;

const std::vector<std::string> solvers{kHighsChooseString, kPdlpString,
                                       kHiPdlpString, kIpxString
#ifdef HIPO
                                       ,
                                       kHipoString
#endif
};

void testAllLpSolversCrossoverOption(
    Highs& highs, const HighsModelStatus require_model_status,
    const std::string& run_crossover, const bool write_solution = false) {
  for (auto& solver : solvers) {
    if (dev_run) {
      std::string text = "Running with solver = \"" + solver +
                         "\" and run_crossover = \"" + run_crossover + "\"";
      highsPrintStringAsHeading(text);
    }
    highs.clearSolver();
    highs.setOptionValue(kSolverString, solver);
    highs.setOptionValue("run_crossover", run_crossover);
    HighsStatus status = highs.run();
    REQUIRE(status == HighsStatus::kOk);
    REQUIRE(highs.getModelStatus() == require_model_status);
    if (dev_run && write_solution) highs.writeSolution("", 1);
  }
}

void testAllLpSolversCrossoverOn(Highs& highs,
                                 const HighsModelStatus require_model_status,
                                 const bool write_solution = false) {
  testAllLpSolversCrossoverOption(highs, require_model_status, kHighsOnString);
}

void testAllLpSolversCrossoverChoose(
    Highs& highs, const HighsModelStatus require_model_status,
    const bool write_solution = false) {
  testAllLpSolversCrossoverOption(highs, require_model_status,
                                  kHighsChooseString);
}

bool hasBasisPostsolve(const std::string& solver) {
  if (solver == kPdlpString || solver == kHiPdlpString) return false;
  return true;
}

bool doubleEqual(const double v0, const double v1) {
  return std::fabs(v0 - v1) < 1e-8;
}

void presolveSolvePostsolve(const std::string& model_file,
                            const bool solve_relaxation = false);

void debugPrimalDualPresolve(const HighsLp& lp, const bool reduces_to_empty,
                             HighsOptions& options);

TEST_CASE("presolve-solve-postsolve-lp", "[highs_test_presolve]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/25fv47.mps";
  presolveSolvePostsolve(model_file);
}

TEST_CASE("postsolve-no-basis", "[highs_test_presolve]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/afiro.mps";
  highs.readModel(model_file);
  highs.run();
  const double objective_function_value =
      highs.getInfo().objective_function_value;
  highs.clearSolver();
  highs.presolve();
  HighsLp presolved_lp = highs.getPresolvedLp();
  Highs highs1;
  highs1.setOptionValue("output_flag", dev_run);
  if (dev_run)
    printf("presolved_lp.integrality_.size() = %d\n",
           int(presolved_lp.integrality_.size()));
  presolved_lp.integrality_.clear();
  highs1.setOptionValue("presolve", kHighsOffString);
  highs1.passModel(presolved_lp);
  highs1.run();
  HighsSolution solution = highs1.getSolution();
  HighsStatus status;
  for (HighsInt k = 0; k < 2; k++) {
    if (dev_run)
      printf(
          "Calling highs.postsolve(solution) with solution.col_value.size() = "
          "%d solution.col_dual.size() = %d\n",
          int(solution.col_value.size()), int(solution.col_dual.size()));
    status = highs.postsolve(solution);
    if (k == 0) {
      // With dual values, optimality can be identified
      REQUIRE(status == HighsStatus::kOk);
      REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    } else {
      // Without dual values, optimality can't be identified
      REQUIRE(status == HighsStatus::kWarning);
      REQUIRE(highs.getModelStatus() == HighsModelStatus::kUnknown);
    }
    REQUIRE(std::fabs(highs.getInfo().objective_function_value -
                      objective_function_value) <=
            1e-8 * std::max(1.0, std::fabs(objective_function_value)));
    // Compare the primal solution for the reduced and original problem
    HighsSolution postsolve_solution = highs.getSolution();
    const HighsInt* original_col_indices = highs.getPresolveOrigColsIndex();
    //    const HighsInt* original_row_indices =
    //    highs.getPresolveOrigRowsIndex();
    if (dev_run)
      printf(
          "Presolved model   Original model\n"
          "Col      Primal  Col      Primal\n");
    for (HighsInt iCol = 0; iCol < presolved_lp.num_col_; iCol++) {
      HighsInt original_iCol = original_col_indices[iCol];
      // Skip columns added by presolve (e.g. FME objective reformulation)
      if (original_iCol >= highs.getNumCol()) continue;
      if (dev_run)
        printf("%3d %11.5g  %3d %11.5g\n", int(iCol), solution.col_value[iCol],
               int(original_iCol), postsolve_solution.col_value[original_iCol]);
      REQUIRE(doubleEqual(solution.col_value[iCol],
                          postsolve_solution.col_value[original_iCol]));
    }
    solution.dual_valid = false;
    solution.col_dual.clear();
    solution.row_dual.clear();
  }

  highs.resetThreadScheduler(true);
}

TEST_CASE("presolve-solve-postsolve-mip", "[highs_test_presolve]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/egout.mps";
  presolveSolvePostsolve(model_file);
}

TEST_CASE("presolve-gcd-column-order", "[highs_test_presolve]") {
  // r0: 3x + 2y - 4z = -3, r1: 3x + 2y - z = -4, so r0 - r1 gives -3z = 1 and
  // there is no integer point. with x first, presolve must still find the
  // substitution x = 2w + 1 in r0 (issue #3713)
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, 0, 0};
  lp.col_lower_ = {-kHighsInf, 5, -kHighsInf};
  lp.col_upper_ = {2, kHighsInf, kHighsInf};
  lp.row_lower_ = {-3, -4};
  lp.row_upper_ = {-3, -4};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 3, 6};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {3, 2, -4, 3, 2, -1};
  lp.integrality_.assign(3, HighsVarType::kInteger);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kInfeasible);
}

TEST_CASE("presolve-gcd-doubleton", "[highs_test_presolve]") {
  // r0: 2x + 3y = 8 cannot be substituted directly, since neither coefficient
  // divides the other one. the gcd substitution y = 2w gives x + 3w = 4,
  // which can be substituted, so presolve removes the row
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {10, 10};
  lp.row_lower_ = {8};
  lp.row_upper_ = {8};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2};
  lp.a_matrix_.index_ = {0, 1};
  lp.a_matrix_.value_ = {2, 3};
  lp.integrality_.assign(2, HighsVarType::kInteger);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() ==
          HighsPresolveStatus::kReducedToEmpty);

  // the optimal solution x = 1, y = 2 is recovered by postsolve
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(highs.getInfo().objective_function_value == 3);
  const std::vector<double>& colValue = highs.getSolution().col_value;
  REQUIRE(colValue[0] == 1);
  REQUIRE(colValue[1] == 2);
}

TEST_CASE("presolve-solve-postsolve-relaxation", "[highs_test_presolve]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/flugpl.mps";
  presolveSolvePostsolve(model_file, true);
}

TEST_CASE("presolve", "[highs_test_presolve]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);

  // Make sure that an empty LP returns kNotReduced
  const HighsModel& presolved_model = highs.getPresolvedModel();
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kNotReduced);

  std::string model_file;
  model_file = std::string(HIGHS_DIR) + "/check/instances/adlittle.mps";
  highs.readModel(model_file);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kReduced);
  REQUIRE(!presolved_model.isEmpty());

  model_file = std::string(HIGHS_DIR) + "/check/instances/gas11.mps";
  highs.readModel(model_file);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() ==
          HighsPresolveStatus::kUnboundedOrInfeasible);
  REQUIRE(presolved_model.isEmpty());

  HighsLp lp;
  HighsModelStatus require_model_status;
  double optimal_objective;
  SpecialLps special_lps;

  special_lps.scipLpi3Lp(lp, require_model_status);
  highs.passModel(lp);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kInfeasible);
  REQUIRE(highs.getModelStatus() == require_model_status);
  REQUIRE(presolved_model.isEmpty());

  special_lps.distillationLp(lp, require_model_status, optimal_objective);
  // Have to set matrix dimensions to match presolved_model.lp_
  lp.setMatrixDimensions();
  highs.passModel(lp);
  // Disable Fourier-Motzkin so this LP is not reduced
  highs.setOptionValue("presolve_rule_off", 1 << kPresolveRuleFourierMotzkin);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(lp.equalButForNames(presolved_model.lp_));
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kNotReduced);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kNotset);
  REQUIRE(!presolved_model.isEmpty());
  highs.setOptionValue("presolve_rule_off", 0);

  special_lps.primalDualInfeasible1Lp(lp, require_model_status);
  highs.passModel(lp);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kInfeasible);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kInfeasible);
  REQUIRE(presolved_model.isEmpty());
}

TEST_CASE("empty-row", "[highs_test_presolve]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 1;
  lp.col_cost_ = {-7.0, -6.0, -5.0};
  lp.col_lower_ = {-73.0, -83.0, -94.0};
  lp.col_upper_ = {62.0, 96.0, 62.0};
  lp.row_lower_ = {-19.0};
  lp.row_upper_ = {11.0};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 0};
  // LP has empty constraint matrix so doesn't need to be presolved,
  // and shouldn't be since this would cause vacuous null pointer
  // operation in util/HighsMatrixSlice.h (see #1531)
  highs.passModel(lp);
  highs.run();
  const HighsSolution& solution = highs.getSolution();
  const HighsBasis& basis = highs.getBasis();
  REQUIRE(HighsInt(solution.row_value.size()) == lp.num_row_);
  REQUIRE(HighsInt(basis.row_status.size()) == lp.num_row_);

  highs.resetThreadScheduler(true);
}

void presolveSolvePostsolve(const std::string& model_file,
                            const bool solve_relaxation) {
  Highs highs0;
  Highs highs1;
  highs0.setOptionValue("output_flag", dev_run);
  highs1.setOptionValue("output_flag", dev_run);
  HighsStatus return_status;
  highs0.readModel(model_file);
  highs0.setOptionValue("solve_relaxation", solve_relaxation);
  return_status = highs0.presolve();
  REQUIRE(return_status == HighsStatus::kOk);
  HighsPresolveStatus model_presolve_status = highs0.getModelPresolveStatus();
  if (model_presolve_status == HighsPresolveStatus::kTimeout) {
    if (dev_run)
      printf("Presolve timeout: return status = %d\n", (int)return_status);
  }
  REQUIRE(model_presolve_status != HighsPresolveStatus::kUnboundedOrInfeasible);
  HighsLp lp = highs0.getPresolvedLp();
  const bool use_mip_solver = lp.isMip() && !solve_relaxation;
  for (auto& solver : solvers) {
    // This tests basis postsolve, so ensure that we skip solvers that
    // don't have crossover
    if (!hasBasisPostsolve(solver)) continue;
    highs1.passModel(lp);
    highs1.setOptionValue("solve_relaxation", solve_relaxation);
    highs1.setOptionValue("presolve", kHighsOffString);
    if (!use_mip_solver) highs1.setOptionValue(kSolverString, solver);
    highs1.run();
    REQUIRE(highs1.getModelStatus() == HighsModelStatus::kOptimal);
    HighsSolution solution = highs1.getSolution();
    const double objective_value = highs1.getInfo().objective_function_value;
    if (use_mip_solver) {
      return_status = highs0.postsolve(solution);
      REQUIRE(return_status == HighsStatus::kWarning);
      HighsModelStatus model_status = highs0.getModelStatus();
      REQUIRE(model_status == HighsModelStatus::kUnknown);
      const double dl_objective_value = std::fabs(
          highs0.getInfo().objective_function_value - objective_value);
      REQUIRE(dl_objective_value < 1e-9);
      REQUIRE(highs0.getInfo().primal_solution_status ==
              kSolutionStatusFeasible);
      double mip_feasibility_tolerance;
      highs0.getOptionValue("mip_feasibility_tolerance",
                            mip_feasibility_tolerance);
      REQUIRE(highs0.getInfo().max_integrality_violation <=
              mip_feasibility_tolerance);
      break;
    } else {
      HighsBasis basis = highs1.getBasis();
      REQUIRE(basis.valid);
      return_status = highs0.postsolve(solution, basis);
      REQUIRE(return_status == HighsStatus::kOk);
      HighsModelStatus model_status = highs0.getModelStatus();
      REQUIRE(model_status == HighsModelStatus::kOptimal);
      REQUIRE(highs0.getInfo().simplex_iteration_count <= 0);
    }
  }

  highs1.resetThreadScheduler(true);
}

HighsStatus zeroCostColSing() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;

  //  lp.a_matrix_.start_.push_back(0); // NB Initial HighsLp::a_matrix has
  //  start_[0]=0;
  lp.a_matrix_.start_.push_back(1);
  lp.a_matrix_.start_.push_back(2);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.value_.push_back(0.5);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.value_.push_back(0.5);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.row_lower_.push_back(0.1);
  lp.row_upper_.push_back(0.9);

  lp.col_cost_.push_back(0);
  lp.col_cost_.push_back(1);

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsStatus status = highs.passModel(lp);
  assert(status == HighsStatus::kOk);

  status = highs.run();

  highs.resetThreadScheduler(true);

  return status;
}

// handled by doubleton equality
HighsStatus colSingDoubletonEquality() {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 2;

  //  lp.a_matrix_.start_.push_back(0); // NB Initial HighsLp::a_matrix has
  //  start_[0]=0;
  lp.a_matrix_.start_.push_back(2);
  lp.a_matrix_.start_.push_back(3);
  lp.a_matrix_.start_.push_back(4);
  lp.a_matrix_.start_.push_back(5);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(1);
  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(1);
  lp.a_matrix_.index_.push_back(1);

  lp.a_matrix_.value_.push_back(0.5);
  lp.a_matrix_.value_.push_back(0.5);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);
  lp.col_upper_.push_back(1);

  lp.row_lower_.push_back(1);
  lp.row_upper_.push_back(1);

  lp.row_lower_.push_back(0);
  lp.row_upper_.push_back(1);

  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(2);
  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(1);

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsStatus status = highs.passModel(lp);
  assert(status == HighsStatus::kOk);

  status = highs.run();

  highs.resetThreadScheduler(true);

  return status;
}

HighsStatus colSingDoubletonInequality() {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 2;

  //  lp.a_matrix_.start_.push_back(0); // NB Initial HighsLp::a_matrix has
  //  start_[0]=0;
  lp.a_matrix_.start_.push_back(2);
  lp.a_matrix_.start_.push_back(3);
  lp.a_matrix_.start_.push_back(4);
  lp.a_matrix_.start_.push_back(5);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(1);
  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(1);
  lp.a_matrix_.index_.push_back(1);

  lp.a_matrix_.value_.push_back(0.5);
  lp.a_matrix_.value_.push_back(0.5);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);
  lp.col_upper_.push_back(1);

  lp.row_lower_.push_back(0);
  lp.row_upper_.push_back(1);

  lp.row_lower_.push_back(0);
  lp.row_upper_.push_back(1);

  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(2);
  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(1);

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsStatus status = highs.passModel(lp);
  assert(status == HighsStatus::kOk);

  status = highs.run();

  highs.resetThreadScheduler(true);

  return status;
}

// handled by doubleton equality
HighsStatus twoColSingDoubletonEquality() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;

  //  lp.a_matrix_.start_.push_back(0); // NB Initial HighsLp::a_matrix has
  //  start_[0]=0;
  lp.a_matrix_.start_.push_back(1);
  lp.a_matrix_.start_.push_back(2);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(0);

  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.row_lower_.push_back(1);
  lp.row_upper_.push_back(1);

  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(2);

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsStatus status = highs.passModel(lp);
  assert(status == HighsStatus::kOk);

  status = highs.run();

  highs.resetThreadScheduler(true);

  return status;
}

// handled by special case.
HighsStatus twoColSingDoubletonInequality() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;

  //  lp.a_matrix_.start_.push_back(0); // NB Initial HighsLp::a_matrix has
  //  start_[0]=0;
  lp.a_matrix_.start_.push_back(1);
  lp.a_matrix_.start_.push_back(2);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(0);

  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.row_lower_.push_back(0);
  lp.row_upper_.push_back(1);

  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(2);

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsStatus status = highs.passModel(lp);
  assert(status == HighsStatus::kOk);

  highs.run();
  status = highs.run();

  highs.resetThreadScheduler(true);

  return status;
}

// No commas in test case name.
TEST_CASE("zero-cost", "[highs_test_presolve]") {
  if (dev_run) std::cout << "Presolve 1." << std::endl;
  HighsStatus status = zeroCostColSing();
  std::string str = highsStatusToString(status);
  CHECK(str == "OK");
}

TEST_CASE("col-sing-doubleton-eq", "[highs_test_presolve]") {
  if (dev_run) std::cout << "Presolve 2." << std::endl;
  HighsStatus status = colSingDoubletonEquality();
  std::string str = highsStatusToString(status);
  CHECK(str == "OK");
}

TEST_CASE("col-sing-doubleton-ineq", "[highs_test_presolve]") {
  if (dev_run) std::cout << "Presolve 3." << std::endl;
  HighsStatus status = colSingDoubletonInequality();
  std::string str = highsStatusToString(status);
  CHECK(str == "OK");
}

TEST_CASE("two-col-sing-doubleton-eq", "[highs_test_presolve]") {
  if (dev_run) std::cout << "Presolve 4." << std::endl;
  HighsStatus status = twoColSingDoubletonEquality();
  std::string str = highsStatusToString(status);
  CHECK(str == "OK");
}

TEST_CASE("two-col-sing-doubleton-ineq", "[highs_test_presolve]") {
  if (dev_run) std::cout << "Presolve 5." << std::endl;
  HighsStatus status = twoColSingDoubletonInequality();
  std::string str = highsStatusToString(status);
  REQUIRE(str == "OK");
}

TEST_CASE("presolve-issue-425", "[highs_test_presolve]") {
  if (dev_run) {
    std::cout << std::endl;
    std::cout << "Presolve issue 425." << std::endl;
  }
  // Infeasible LP
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 4;

  //  lp.a_matrix_.start_.push_back(0);  // NB Initial HighsLp::a_matrix has
  //  start_[0]=0;
  lp.a_matrix_.start_.push_back(3);
  lp.a_matrix_.start_.push_back(5);
  lp.a_matrix_.start_.push_back(6);
  lp.a_matrix_.start_.push_back(7);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.index_.push_back(2);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.index_.push_back(3);
  lp.a_matrix_.value_.push_back(1);

  lp.a_matrix_.index_.push_back(1);
  lp.a_matrix_.value_.push_back(2);
  lp.a_matrix_.index_.push_back(3);
  lp.a_matrix_.value_.push_back(1);

  lp.a_matrix_.index_.push_back(3);
  lp.a_matrix_.value_.push_back(1);

  lp.a_matrix_.index_.push_back(3);
  lp.a_matrix_.value_.push_back(1);

  lp.col_lower_.assign(lp.num_col_, 0);
  lp.col_upper_.assign(lp.num_col_, kHighsInf);

  std::vector<double> b{1, 2, 2, 4};
  lp.row_lower_ = b;
  lp.row_upper_ = b;

  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(2);

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsStatus status = highs.passModel(lp);
  REQUIRE(status == HighsStatus::kOk);

  status = highs.run();
  REQUIRE(status == HighsStatus::kOk);

  highs.resetThreadScheduler(true);
}

TEST_CASE("postsolve-reduced-to-empty", "[highs_test_presolve]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  // Read MIP model "egout"
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/egout.mps";
  highs.readModel(model_file);

  // Turn into LP
  std::vector<HighsInt> vars(highs.getNumCol(), 1);
  std::vector<HighsVarType> integral(highs.getNumCol(),
                                     HighsVarType::kContinuous);
  highs.changeColsIntegrality(vars.data(), integral.data());

  // Presolve
  HighsStatus presolveStatus = highs.presolve();
  REQUIRE(presolveStatus == HighsStatus::kOk);

  // Presolve reduced the problem to empty
  REQUIRE(highs.getModelPresolveStatus() ==
          HighsPresolveStatus::kReducedToEmpty);

  // Set up empty solution
  HighsSolution hsol = HighsSolution();
  hsol.value_valid = true;
  hsol.dual_valid = true;

  // Postsolve solution
  HighsStatus postsolveStatus = highs.postsolve(hsol);
  REQUIRE(postsolveStatus == HighsStatus::kOk);

  // Postsolved solution should be feasible / optimal
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(highs.getInfo().num_primal_infeasibilities == 0);
  REQUIRE(highs.getInfo().num_dual_infeasibilities == 0);
}

TEST_CASE("write-presolved-model", "[highs_test_presolve]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string presolved_model_file = test_name + ".mps";
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/afiro.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.readModel(model_file) == HighsStatus::kOk);
  highs.presolve();
  highs.writePresolvedModel(presolved_model_file);
  // Read and solve the presolved model using a new Highs instance
  Highs highs1;
  highs1.setOptionValue("output_flag", dev_run);
  highs1.readModel(presolved_model_file);
  highs1.run();
  // Extract the optimal solution and basis
  HighsSolution solution = highs1.getSolution();
  HighsBasis basis = highs1.getBasis();
  // Perform postsolve using the optimal solution and basis for the
  // presolved model
  highs.postsolve(solution, basis);
  // The solution should be optimal, so no solver is run, and
  // simplex_iteration_count is -1
  REQUIRE(highs.getInfo().simplex_iteration_count == -1);
  std::remove(presolved_model_file.c_str());

  highs1.resetThreadScheduler(true);
}

TEST_CASE("presolve-issue-2095", "[highs_test_presolve]") {
  // Exposed a segfault in presolve
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/issue-2095.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(model_file);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kReduced);

  highs.resetThreadScheduler(true);
}

TEST_CASE("presolve-only-at-root", "[highs_test_presolve]") {
  std::string model_file = std::string(HIGHS_DIR) + "/check/instances/rgn.mps";

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  // Allow only presolve at root node
  highs.setOptionValue("mip_root_presolve_only", true);
  highs.readModel(model_file);
  REQUIRE(highs.run() == HighsStatus::kOk);

  highs.resetThreadScheduler(true);
}

TEST_CASE("lifting-for-probing", "[highs_test_presolve]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/gesa2.mps";

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  // Enable lifting for probing
  highs.setOptionValue("mip_lifting_for_probing", 1);
  highs.readModel(model_file);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
}

TEST_CASE("presolve-issue-2388", "[highs_test_presolve]") {
  // Exposed incorrectly declaring infeasibility in MIP presolve
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/issue-2388.lp";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(model_file);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() ==
          HighsPresolveStatus::kReducedToEmpty);
}

TEST_CASE("presolve-issue-2402", "[highs_test_presolve]") {
  // Exposed incorrectly declaring optimal when infeasible due to bug
  // in MIP presolve
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/issue-2402.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(model_file);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kInfeasible);
}

TEST_CASE("presolve-issue-2446", "[highs_test_presolve]") {
  // Exposed incorrectly declaring infeasibility in MIP presolve
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/issue-2446.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(model_file);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kReduced);
}

TEST_CASE("presolve-solve-postsolve-no-col-dual", "[highs_test_presolve]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/afiro.mps";
  highs.readModel(model_file);
  highs.presolve();
  HighsLp presolved_lp = highs.getPresolvedLp();
  Highs highs1;
  highs1.setOptionValue("output_flag", dev_run);
  highs1.setOptionValue("presolve", kHighsOffString);
  highs1.passModel(presolved_lp);
  highs1.run();
  HighsSolution solution = highs1.getSolution();

  // Perform postsolve using the optimal solution and basis for the
  // presolved model
  REQUIRE(highs.postsolve(solution) == HighsStatus::kOk);

  // If row duals are supplied, then column duals must also be suppplied
  solution.col_dual.clear();
  REQUIRE(highs.postsolve(solution) == HighsStatus::kError);

  highs.resetThreadScheduler(true);
}

TEST_CASE("presolve-egout-ac", "[highs_test_presolve]") {
  // Tests the case where, for this model when run_crossover is off,
  // sparsify is used to reduce the LP to empty. However, when
  // starting from an empty LP, basis postsolve is always used
  //
  // Since no longer reducing egout-ac.mps to empty, this test is of
  // no value
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/egout-ac.mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.setOptionValue("presolve_rule_logging", true) == HighsStatus::kOk);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  // Firstly check that pure presolve reduces the LP to empty
  REQUIRE(h.presolve() == HighsStatus::kOk);
  // Ensure that sparsify isn't called
  REQUIRE(h.getPresolveLog().rule[kPresolveRuleSparsify].call == 0);

  const HighsLp& presolved_lp = h.getPresolvedLp();
  REQUIRE(presolved_lp.num_col_ == 0);
  REQUIRE(presolved_lp.num_row_ == 0);

  HighsSolution solution;
  HighsBasis basis;
  basis.useful = true;
  solution.value_valid = true;
  solution.dual_valid = true;
  // Check that postsolve with the empty solution and basis runs OK -
  // ie doesn't trigger assert due to sparsify having been used
  REQUIRE(h.postsolve(solution, basis) == HighsStatus::kOk);

  // Check that when using IPM with crossover presolve reduces the LP
  // to empty without using sparsify (since basis postsolve may have
  // been required) and postsolve is OK
  REQUIRE(h.setOptionValue("solver", kIpmString) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getPresolveLog().rule[kPresolveRuleSparsify].call == 0);
  REQUIRE(h.getRunData().presolved_model_num_col == 0);
  REQUIRE(h.getRunData().presolved_model_num_row == 0);
  REQUIRE(h.getRunData().presolved_model_num_nz == 0);

  // Check that pure presolve reduces the LP to empty without using
  // sparsify (since options settings are for IPM with crossover) and
  // basis postsolve may have been required
  REQUIRE(h.presolve() == HighsStatus::kOk);
  REQUIRE(h.getPresolveLog().rule[kPresolveRuleSparsify].call == 0);
  REQUIRE(h.getRunData().presolved_model_num_col == 0);
  REQUIRE(h.getRunData().presolved_model_num_row == 0);
  REQUIRE(h.getRunData().presolved_model_num_nz == 0);

  REQUIRE(h.postsolve(solution, basis) == HighsStatus::kOk);
  REQUIRE(h.clearSolver() == HighsStatus::kOk);

  // Now, with crossover off, check that presolve uses sparsify and
  // postsolve is correct
  REQUIRE(h.setOptionValue("run_crossover", kHighsOffString) ==
          HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getPresolveLog().rule[kPresolveRuleSparsify].call > 0);

  h.resetThreadScheduler(true);
}

TEST_CASE("dual-bound-tightening", "[highs_test_presolve]") {
  // MIP
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/gesa2.mps";

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(model_file);

  // complement variables to get code coverage
  HighsLp lp = highs.getLp();
  std::transform(lp.a_matrix_.value_.begin(), lp.a_matrix_.value_.end(),
                 lp.a_matrix_.value_.begin(), [](double v) { return -v; });
  std::transform(lp.col_cost_.begin(), lp.col_cost_.end(), lp.col_cost_.begin(),
                 [](double v) { return -v; });
  std::transform(lp.col_upper_.begin(), lp.col_upper_.end(),
                 lp.col_upper_.begin(), [](double v) { return -v; });
  std::transform(lp.col_lower_.begin(), lp.col_lower_.end(),
                 lp.col_lower_.begin(), [](double v) { return -v; });
  std::swap(lp.col_lower_, lp.col_upper_);

  highs.passModel(lp);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
}

TEST_CASE("presolve-rule-off", "[highs_test_presolve]") {
  std::string model = "afiro";
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.readModel(model_file);
  h.setOptionValue("log_dev_level", 1);
  h.setOptionValue("presolve_rule_logging", true);
  HighsInt full_presolve_num_col, full_presolve_num_row;
  // Run presolve with and without aggregator
  for (HighsInt k = 0; k < 2; k++) {
    h.presolve();
    if (k == 0) {
      full_presolve_num_col = h.getPresolvedLp().num_col_;
      full_presolve_num_row = h.getPresolvedLp().num_row_;
      if (dev_run)
        printf("Presolved %s has num_col = %d; num_row = %d\n", model.c_str(),
               int(full_presolve_num_col), int(full_presolve_num_row));
      HighsPresolveLog presolve_log = h.getPresolveLog();
      REQUIRE(presolve_log.rule[kPresolveRuleAggregator].col_removed > 0);
      HighsInt presolve_rule_off = 1 << kPresolveRuleAggregator;
      h.setOptionValue("presolve_rule_off", presolve_rule_off);
    } else if (k > 0) {
      HighsInt presolve_num_col = h.getPresolvedLp().num_col_;
      HighsInt presolve_num_row = h.getPresolvedLp().num_row_;
      REQUIRE(presolve_num_col > full_presolve_num_col);
      REQUIRE(presolve_num_row > full_presolve_num_row);
      if (dev_run)
        printf("Presolved %s has num_col = %d; num_row = %d\n", model.c_str(),
               int(presolve_num_col), int(presolve_num_row));
    }
  }
  h.resetThreadScheduler(true);
}

TEST_CASE("presolve-issue-2874", "[highs_test_presolve]") {
  // MIP triggered a crash
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/issue-2874-3.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(model_file);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kInfeasible);

  highs.resetThreadScheduler(true);
}

TEST_CASE("presolve-light", "[highs_test_presolve]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/afiro.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(model_file);
  HighsInt presolved_num_col;
  HighsInt presolved_num_row;
  HighsInt presolved_num_nz;
  for (HighsInt k = 0; k < 2; k++) {
    REQUIRE(highs.presolve() == HighsStatus::kOk);
    REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kReduced);
    const HighsLp& presolved_lp = highs.getPresolvedLp();
    if (k == 1) {
      REQUIRE(presolved_lp.num_col_ > presolved_num_col);
      REQUIRE(presolved_lp.num_row_ > presolved_num_row);
      REQUIRE(presolved_lp.numNz() > presolved_num_nz);
    }
    presolved_num_col = presolved_lp.num_col_;
    presolved_num_row = presolved_lp.num_row_;
    presolved_num_nz = presolved_lp.numNz();

    if (dev_run)
      printf("%s presolved LP has %d columns; %d rows and %d nonzeros\n",
             k == 0 ? "Fully" : "Lightly", int(presolved_num_col),
             int(presolved_num_row), int(presolved_num_nz));
    highs.setOptionValue("presolve_mode", kPresolveModeLight);
  }

  highs.resetThreadScheduler(true);
}

TEST_CASE("presolve-initial-sweep-postsolve", "[highs_test_presolve]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  if (dev_run) {
    highs.setOptionValue("log_dev_level", 1);
    highs.setOptionValue("presolve_rule_logging", true);
  }
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 1;
  lp.col_cost_ = {0, 1, 2};
  lp.col_lower_ = {1, 2, 0};
  lp.col_upper_ = {1, kHighsInf, kHighsInf};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {5};
  lp.a_matrix_.start_ = {0, 1, 2, 3};
  lp.a_matrix_.index_ = {0, 0, 0};
  lp.a_matrix_.value_ = {3, 2, -1};
  highs.passModel(lp);
  // Presolved to empty, so no simplex iterations if postsolve is correct
  highs.run();
  REQUIRE(highs.getRunData().presolved_model_num_col == 0);
  REQUIRE(highs.getRunData().presolved_model_num_row == 0);
  REQUIRE(highs.getInfo().simplex_iteration_count == 0);
  if (dev_run) highs.writeSolution("", 1);

  highs.resetThreadScheduler(true);
}

TEST_CASE("presolve-initial-sweep", "[highs_test_presolve]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  if (dev_run) {
    highs.setOptionValue("log_dev_level", 1);
    highs.setOptionValue("presolve_rule_logging", true);
  }
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {-1, 1};
  lp.col_lower_ = {1, 0};
  lp.col_upper_ = {1, kHighsInf};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {5};
  lp.a_matrix_.start_ = {0, 1, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {3};
  HighsStatus pass_model_status = HighsStatus::kOk;
  for (HighsInt k = 0; k < 2; k++) {
    if (dev_run) printf("\nPass k = %d\n==========\n", int(k));
    REQUIRE(highs.passModel(lp) == pass_model_status);
    highs.run();
    REQUIRE(highs.getRunData().presolved_model_num_col == 0);
    REQUIRE(highs.getRunData().presolved_model_num_row == 0);
    if (k == 0) {
      // Remove the empty column
      lp.num_col_ = 1;
      lp.col_cost_ = {-1};
      lp.col_lower_ = {1};
      lp.col_upper_ = {1};
      lp.a_matrix_.start_ = {0, 1};
    } else if (k == 1) {
      REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    }
    if (dev_run) highs.writeSolution("", 1);
  }
  highs.resetThreadScheduler(true);
}

TEST_CASE("presolve-initial-sweep-all", "[highs_test_presolve]") {
  // Tests all cases in initial sweep
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("presolve_mode", kPresolveModeLight);
  if (dev_run) highs.setOptionValue("presolve_rule_logging", true);
  HighsLp lp;
  lp.num_col_ = 7;
  lp.num_row_ = 4;
  lp.col_cost_ = {1, 1, 1, 1, 1, 1, 1};
  lp.col_lower_ = {0, 1, 0, 1, 1, -kHighsInf, 0};
  lp.col_upper_ = {1, 1, kHighsInf, 3, 1, 1, 1};
  lp.row_lower_ = {2, 8, 10, 13};
  lp.row_upper_ = {4, 9, 16, 26};
  lp.a_matrix_.start_ = {0, 1, 5, 6, 6, 10, 12, 13};
  lp.a_matrix_.index_ = {2, 0, 1, 2, 3, 0, 0, 1, 2, 3, 2, 3, 2};
  lp.a_matrix_.value_ = {6, 1, 4, 7, 11, 2, 3, 5, 8, 12, 9, 13, 10};
  // Cols 1 and 4 fixed at 1; col 3 empty (fixed at LB = 1) then
  //
  // Rows 0 and 3 singletons; row 1 empty
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);

  testAllLpSolversCrossoverChoose(highs, HighsModelStatus::kOptimal);
  if (dev_run) highs.writeSolution("", 1);

  // Add a redundant row
  std::vector<HighsInt> index = {0, 5, 6};
  std::vector<double> value = {1, 1, 1};
  highs.addRow(-kHighsInf, 4, 3, index.data(), value.data());

  testAllLpSolversCrossoverChoose(highs, HighsModelStatus::kOptimal);
  if (dev_run) highs.writeSolution("", 1);

  highs.resetThreadScheduler(true);
}

TEST_CASE("bound_implied", "[highs_test_presolve]") {
  // MIP
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/bound_implied.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(model_file);
  highs.run();
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);

  highs.resetThreadScheduler(true);
}

TEST_CASE("issue-2962", "[highs_test_presolve]") {
  // Model that exposes the case where zeroCostSingleton in postsolve
  // requires the column to inherit the basic status of the row
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/p0548.mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("solve_relaxation", true);
  h.setOptionValue("presolve_rule_logging", true);

  h.readModel(model_file);
  testAllLpSolversCrossoverChoose(h, HighsModelStatus::kOptimal);

  h.resetThreadScheduler(true);
}

TEST_CASE("add-to-matrix", "[highs_test_presolve]") {
  // Build a simple LP: min x0 + x1 s.t. x0 + x1 >= 2, 0 <= x0,x1 <= 3
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {3, 3};
  lp.row_lower_ = {2};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};

  HighsOptions options;
  options.output_flag = dev_run;
  presolve::HighsPostsolveStack postsolve_stack;
  postsolve_stack.initializeIndexMaps(lp.num_row_, lp.num_col_);

  presolve::HPresolve hpresolve;
  hpresolve.setInput(lp, options, 0);
  REQUIRE(hpresolve.okSetupPresolveDataStructures());

  // Add a single redundant row: x0 + x1 <= 10
  std::vector<HighsInt> indices = {0, 1};
  std::vector<double> values = {1.0, 1.0};
  REQUIRE(hpresolve.addToMatrix(postsolve_stack, -kHighsInf, 10.0, indices,
                                values));
  REQUIRE(lp.num_row_ == 2);

  // Add multiple redundant rows: x0 <= 5, x1 <= 5
  std::vector<std::vector<HighsInt>> multi_indices = {{0}, {1}};
  std::vector<std::vector<double>> multi_values = {{1.0}, {1.0}};
  std::vector<double> lower = {-kHighsInf, -kHighsInf};
  std::vector<double> upper = {5, 5};
  REQUIRE(hpresolve.addToMatrix(postsolve_stack, lower, upper, multi_indices,
                                multi_values));
  REQUIRE(lp.num_row_ == 4);

  // Rebuild a_matrix_ from internal triplet structure
  hpresolve.shrinkProblem(postsolve_stack);

  // Solve the augmented LP with presolve on and off to verify correctness
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("presolve", "off");
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(h.getInfo().objective_function_value == 2.0);

  h.setOptionValue("presolve", "on");
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(h.getInfo().objective_function_value == 2.0);

  h.resetThreadScheduler(true);
}

TEST_CASE("max-lp-dual-postsolve", "[highs_test_presolve]") {
  Highs h;
  h.setOptionValue("output_flag", dev_run);

  // Start with blending problem
  HighsLp lp;
  lp.model_name_ = "blending";
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {8, 10};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {inf, inf};
  lp.row_lower_ = {-inf, -inf};
  lp.row_upper_ = {120, 210};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {0.3, 0.7, 0.5, 0.5};
  lp.sense_ = ObjSense::kMaximize;
  lp.offset_ = 0;
  h.passModel(lp);

  REQUIRE(h.setOptionValue("solver", kIpxString) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("run_crossover", kHighsOffString) ==
          HighsStatus::kOk);

  h.run();
  if (dev_run) h.writeSolution("", kSolutionStylePretty);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  double optimal_objective = h.getObjectiveValue();
  HighsSolution solution = h.getSolution();

  // Add a redundant constraint that's removed in presolve so that
  // postsolve must be performed
  std::vector<HighsInt> index = {0, 1};
  std::vector<double> value = {1, 1};
  REQUIRE(h.addRow(-inf, 1000, 2, index.data(), value.data()) ==
          HighsStatus::kOk);
  h.clearSolver();

  h.run();
  if (dev_run) h.writeSolution("", kSolutionStylePretty);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  REQUIRE(doubleEqual(optimal_objective, h.getObjectiveValue()));
  // Check that the dual values are unchanged for the original problem
  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++)
    REQUIRE(
        doubleEqual(solution.col_dual[iCol], h.getSolution().col_dual[iCol]));
  for (HighsInt iRow = 0; iRow < lp.num_row_; iRow++)
    REQUIRE(
        doubleEqual(solution.row_dual[iRow], h.getSolution().row_dual[iRow]));

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3140", "[highs_test_presolve]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  if (dev_run) {
    highs.setOptionValue("log_dev_level", 1);
    highs.setOptionValue("presolve_rule_logging", true);
  }
  HighsLp lp;
  lp.num_col_ = 9;
  lp.num_row_ = 5;
  lp.col_cost_ = {4, 0, 0, -3, -1, 4, -4, 1, -4};
  lp.col_lower_ = {0, 1, 0, 0, 0, 0, 0, 0, 0};
  lp.col_upper_ = {10, 9, 0, 8, 9, 6, 5, 7, 7};
  lp.row_lower_ = {8, -kHighsInf, -1, 1, -kHighsInf};
  lp.row_upper_ = {8, -3, -1, kHighsInf, 3};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 3, 3, 5, 7, 9, 11, 13, 15};
  lp.a_matrix_.index_ = {1, 2, 0, 0, 3, 3, 4, 0, 3, 2, 3, 2, 4, 0, 1};
  lp.a_matrix_.value_ = {-3, -2, 1, 2, 1, -3, 2, 1, -3, -1, 1, 1, 3, -3, -2};

  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  REQUIRE(highs.presolve() == HighsStatus::kOk);
  REQUIRE(highs.getModelPresolveStatus() == HighsPresolveStatus::kReduced);
  // No longer reduced to empty with dominated column rule off (#3342)
  //
  // HighsPresolveStatus::kReducedToEmpty);

  highs.resetThreadScheduler(true);
}

TEST_CASE("dual-bound-relaxation-unbounded", "[highs_test_presolve]") {
  // LP: Primal infeasible or unbounded in presolve leads to solving
  // the original LP with primal simplex to determine infeasible or
  // unbounded
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, -5, 0};
  lp.col_lower_ = {0, 0, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf, 1};
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {0, 1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, -1, -1, 1, -1, 1};

  // The feasible ray x0 = x1 = t, x2 = 0 has objective -5*t.
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kUnbounded);

  highs.resetThreadScheduler(true);
}

TEST_CASE("presolve-light-no-crossover", "[highs_test_presolve]") {
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  std::string source = "instances";  //"miplib2017";
  std::string model = "adlittle";    //"germanrr";  //"neos-2746589-doon";//
  std::string type = "mps";
  std::string filename =
      (source == "instances" ? std::string(HIGHS_DIR) + "/check/instances/"
                             : "/srv/" + source) +
      "/" + model + "." + type + (source == "instances" ? "" : ".gz");

  REQUIRE(h.readModel(filename) == HighsStatus::kOk);

  REQUIRE(h.setOptionValue("presolve_mode", kPresolveModeLight) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue("solve_relaxation", true) == HighsStatus::kOk);
  testAllLpSolversCrossoverChoose(h, HighsModelStatus::kOptimal);

  h.resetThreadScheduler(true);
}

TEST_CASE("test-non-stop-initial-sweep", "[highs_test_presolve]") {
  // Exposed error if initial sweep is interrupted
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 1;
  lp.col_cost_ = {0, 0, 0};
  lp.col_lower_ = {-kHighsInf, -1, -kHighsInf};
  lp.col_upper_ = {kHighsInf, -1, kHighsInf};
  lp.row_lower_ = {0};
  lp.row_upper_ = {0};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2};
  lp.a_matrix_.index_ = {0, 1};
  lp.a_matrix_.value_ = {1, 1};

  Highs h;
  h.setOptionValue("output_flag", dev_run);

  REQUIRE(h.passModel(lp) == HighsStatus::kOk);

  h.setOptionValue("presolve_reduction_limit", 0);
  h.setOptionValue(kSolverString, kIpxString);
  h.setOptionValue("run_crossover", kHighsOffString);

  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  h.resetThreadScheduler(true);
}

TEST_CASE("test-sparsify-primal-dual-postsolve", "[highs_test_presolve]") {
  // LP has an empty first row so, after its removal, the original
  // index of the other two rows is one less than their index in the
  // presolved problem when sparsify takes place. Before #3324, the
  // row indices used in equalityRowAdditions were in the presolved
  // space, rather than the original space, leading to an error in
  // dual postsolve because multiples of the wrong dual were added to
  // the dual of the equation used to sparsify
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 3;
  lp.col_cost_ = {0, 0, 1};
  lp.col_lower_ = {-kHighsInf, -kHighsInf, -kHighsInf};
  lp.col_upper_ = {1, 1, 1};
  lp.a_matrix_.start_ = {0, 2, 4, 6};
  lp.a_matrix_.index_ = {1, 2, 1, 2, 1, 2};
  lp.a_matrix_.value_ = {8, -1, 1, -1, 1, -1};
  lp.row_lower_ = {0, -kHighsInf, 0};
  lp.row_upper_ = {0, 0, 0};
  Highs h;
  h.setOptionValue("output_flag", dev_run);

  REQUIRE(h.passModel(lp) == HighsStatus::kOk);

  if (dev_run) {
    h.setOptionValue("log_dev_level", 1);
    h.setOptionValue("presolve_rule_logging", true);
  }
  testAllLpSolversCrossoverChoose(h, HighsModelStatus::kOptimal);

  h.setOptionValue(kSolverString, kIpxString);
  h.setOptionValue("run_crossover", kHighsOffString);

  HighsStatus status = h.run();
  if (dev_run) h.writeSolution("", 1);
  REQUIRE(status == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  h.resetThreadScheduler(true);
}

TEST_CASE("test-duplicate-row-postsolve", "[highs_test_presolve]") {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {2, -1, 1};
  lp.col_lower_ = {0, 0, 0};
  lp.col_upper_ = {kHighsInf, 2, kHighsInf};
  lp.a_matrix_.start_ = {0, 2, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("presolve_rule_logging", true);
  h.setOptionValue(kSolverString, kIpxString);

  lp.row_lower_ = {-kHighsInf, -4};
  lp.row_upper_ = {0, 0};
  for (HighsInt bound_flip = 0; bound_flip < 2; bound_flip++) {
    lp.a_matrix_.value_ = {1, -4, -1, 4, 3, -12};
    for (HighsInt lhs_flip = 0; lhs_flip < 2; lhs_flip++) {
      // Base model has parallel rows
      //
      // r0:         x -  y +  3z <= 0
      // r1: -4 <= -4x + 4y - 12z <= 0
      //
      // After x is fixed at 0 (dominated column) these parallel rows
      // are deduced to be the doubleton equation
      //
      // -y + 3z = 0
      //
      // with r1 being removed - presumably because the elimination
      // multiplier (-0.25) is then less than 1 in magnitude.
      //
      // This allows z to be substituted and y is then fixed at 2,
      // reducing the problem to empty
      //
      // In substitution, the row dual for the equation is 1/3
      //
      // * r0 is made basic because its lower bound was tightened, and
      // the sign of the dual means that it can't be nonbasic so it
      // can't be nonbasic
      //
      // * r1 is made nonbasic and the dual is now correctly scaled by
      // _multiplying_ by (-0.25) - since the row values are larger,
      // the dual must be reduced in magnitude - and should be viewed
      // as being at its upper bound
      //
      // However, in DuplicateRow::undo, computeRowDualAndStatus was
      // previously only passed "tightened", and no indication of
      // whether that was at its lower or upper bound. Hence it made
      // r1 nonbasic at its lower bound when it tightens the lower
      // bound of r0, due to the negative sign of the scale factor.
      //
      // However, it's the upper bound on r1 that tightens the lower
      // bound on r0. By passing the direction sign -1 (+1) if r0 is
      // tightened at its lower (upper) bound, r1 is now set to be
      // nonbasic at the correct bound.
      //
      // The spurious lower bound on r1 is necessary to expose the
      // consequences of the error since the simplex solver only needs
      // the basic/nonbasic status to set values of variables to
      // bound, unless they are ranged, in which case the
      // HighsBasisStatus being lower or upper is used.
      //
      // The multiple passes ensure code coverage in
      // DuplicateRow::undo - all four cases are passed to
      // computeRowDualAndStatus - and test the correctness of both
      // primal-dual and basis postsolve.
      //
      REQUIRE(h.passModel(lp) == HighsStatus::kOk);
      testAllLpSolversCrossoverOn(h, HighsModelStatus::kOptimal);
      testAllLpSolversCrossoverChoose(h, HighsModelStatus::kOptimal);
      lp.a_matrix_.value_ = {-1, 4, 1, -4, -3, 12};
    }
    lp.row_lower_ = {0, 0};
    lp.row_upper_ = {kHighsInf, 4};
  }

  h.resetThreadScheduler(true);
}

TEST_CASE("test-weakly-dominated-column-primal-dual-postsolve",
          "[highs_test_presolve]") {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, -1, 1};
  lp.col_lower_ = {0, 0, 0};
  lp.col_upper_ = {1, kHighsInf, 6};
  lp.a_matrix_.start_ = {0, 1, 2, 3};
  lp.a_matrix_.index_ = {0, 0, 0};
  lp.a_matrix_.value_ = lp.col_cost_;
  lp.row_lower_ = {6};
  lp.row_upper_ = {kHighsInf};
  // LP is
  //
  // min x-y-z; 6 <= x-y+z; x\in [0, 1]; y >=0; z\in [0, 6]
  //
  // Solution var(pr; du) without presolve is
  //
  // x(1; 0), y(0; 0), z(5; 0), r0(6; 1)
  //
  // With presolve
  //
  // 0. kPresolveRuleWeaklyDominatedCol fixes y at 0
  //
  // 1. kPresolveRuleWeaklyDominatedCol fixes z at 6
  //
  // 2. Problem is min x ; 0 <= x; x \in [0, 1]. When considering
  // singleton row, col bounds not tightened, so row removed as
  // redundant
  //
  // 3. Problem is min x ; x \in [0, 1] so fix x at 0 => EMPTY
  //
  // After undoing 3, solution is x(0; 1)
  //
  // After undoing 2, solution is x(0; 1); r0(0; 0) because undoing
  // redundant row just sets dual to 0
  //
  // Undoing 1, gives z at 6 with uniquely-defined dual of 1 - which
  // is infeasible. Only recovery is a dual step by changing row dual
  // from 0 to 1, so dual of x is 1->0; and z has dual -1 - which is
  // feasible. However, row is not known for this step.
  //
  // With presolve and no weakly dominated column rule
  //
  // 0. ImpliedEquation x-y+z = 6, leads to x = 6 + y - z having
  // implied lower bound of 0, so col_lower[0] is set to -inf
  //
  // 1. y is duplicate of x, so fix y to 0
  //
  // 2. z is duplicate of x, so fix z to 6
  //
  // 3. Problem is min x ; x = 0; x \in (-inf,1]. When considering
  // singleton row, col bounds tightened, so row removed as singleton
  //
  // 4. Problem is min x ; x \in [0, 1] so fix x at 0
  //
  // After undoing 4, solution is x(0; 1)
  //
  // After undoing 3, solution is x(0; 0); r0(0; 1) because undoing
  // singleton row considers tightening and sets dual to 1
  //
  // Undoing 2 gives z at 6 with uniquely-defined dual of 0, and
  // undoing 1 gives y at y with uniquely-defined dual of 0
  //
  // Hence difference without weakly dominated column rule is just
  // that the problem after removing y and z is different, so the
  // constraint is removed as a singleton row, rather than a redundant
  // row. Hence, the row dual is set to 1, rather than 0 in
  // postsolve. This suggests that kPresolveRuleWeaklyDominatedCol may
  // be OK, and that using redundant row rather than singleton row is
  // the issue, as the latter links the row to a column

  Highs h;
  h.setOptionValue("output_flag", dev_run);

  REQUIRE(h.passModel(lp) == HighsStatus::kOk);

  h.setOptionValue("presolve_rule_logging", true);
  testAllLpSolversCrossoverChoose(h, HighsModelStatus::kOptimal);

  h.resetThreadScheduler(true);
}

TEST_CASE("test-dual-fixing-primal-dual-postsolve", "[highs_test_presolve]") {
  HighsLp lp;
  lp.num_col_ = 5;
  lp.num_row_ = 3;
  lp.col_cost_ = {0, -8, 0, 0, 1};
  lp.col_lower_ = {-kHighsInf, -kHighsInf, 0, -kHighsInf, 0};
  lp.col_upper_ = {kHighsInf, 7, 9, 3, 1};
  lp.a_matrix_.start_ = {0, 2, 4, 5, 7, 8};
  lp.a_matrix_.index_ = {0, 2, 1, 2, 1, 0, 1, 1};
  lp.a_matrix_.value_ = {1, 1, 1, -1, -1, -2, -1, -1};
  lp.row_lower_ = {-kHighsInf, -5, 0};
  lp.row_upper_ = {8, -5, kHighsInf};
  // LP is
  //
  // min -8w +z;
  //
  // v-2z <=8; w-x-y-z = -5; 0 <= v-w;
  //
  // v free, w <= 7, x \in [0, 9], y <= 3, z \in [0, 1]
  //
  // Solution var(pr; du) without presolve is
  //
  // Cols: v(7; 0), w(7; -8), x(9; 0), y(3; 0), z(0; 1)
  //
  // Rows: r0(1; 0), r1(-5; 0), r2(0; 0)
  //
  // With presolve
  //
  // 0. Dual fixing gives z = 0
  //
  // 1. Zero objective singleton continuous column removes x and gives
  //
  // min -8w; v-2y<=8 -5 <= w-y <= 4; 0 <= v-w
  //
  // v free, w <= 7, y <= 3
  //
  // 2. Free column substitution v = 8 + 2y gives
  //
  // min -8w; -5 <= w-y <= 4; 0 <= v-w; w <= 7, y <= 3
  //
  // With crossover, solution is
  //
  // w(7; -8; UB), y(3; 0; UB), r0(4; 0; BS), r1(-1; 0; BS)
  //
  // Without crossover, solution is
  //
  // w(7; -4.8), y(3; -3.2), r0(4; -3.2), r1(-1; 0)
  //
  // After undoing 2, solution is
  //
  // v(14; 0), w(7; -4.8), y(3; -3.2)
  //
  // r0(8; 0), r1(4; -3.2), r2(7; 0)
  //
  // After undoing 1, solution is
  //
  // v(14; 0), w(7; -4.8), x(9; -3.2), y(3; -3.2)
  //
  // r0(8; 0), r1(-5; -3.2), r2(7; 0)
  //
  // After undoing 0, solution is
  //
  // v(14; 0), w(7; -4.8), x(9; -3.2), y(3; -3.2), z(0; -2.2)
  //
  // r0(8; 0), r1(-5; -3.2), r2(7; 0)
  //
  // Hence z is at LB with dual of -2.2, so not feasible
  //
  // Getting a dual feasible solution would require the dual of r1 to
  // be increased to at least -1, giving solution
  //
  // v(14; 0), w(7; -7), x(9; -1), y(3; -1), z(0; 0)
  //
  // r0(8; 0), r1(-5; 0), r2(7; -1)

  Highs h;
  h.setOptionValue("output_flag", dev_run);

  REQUIRE(h.passModel(lp) == HighsStatus::kOk);

  h.setOptionValue("presolve_rule_logging", true);
  testAllLpSolversCrossoverChoose(h, HighsModelStatus::kOptimal);

  h.resetThreadScheduler(true);
}
/*
  TEST_CASE("test-fuzzing", "[highs_test_presolve]") {
  Highs h;
  //  h.setOptionValue("output_flag", dev_run);
  //  if (dev_run) {
  printf("\n====================\nWithout presolve\n====================\n");

  const std::string model = "issue-007";
  const bool reduces_to_empty = true;
  std::string model_file = std::string(HIGHS_DIR) + "/build/OscarFuzzing/" +
                           model + "/" + model + ".mps";

  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  h.setOptionValue(kPresolveString, kHighsOffString);

  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  h.writeModel("");
  h.writeSolution("", 1);
  //  }
  h.clearSolver();

  h.setOptionValue(kPresolveString, kHighsOnString);

  std::string options_file =
      std::string(HIGHS_DIR) + "/build/OscarFuzzing/" + model + "/options.txt";
  REQUIRE(h.readOptions(options_file) == HighsStatus::kOk);
  HighsInt presolve_rule_off = 0;
  //presolve_rule_off += (1 << kPresolveRuleZeroCostSingleton);
  //  presolve_rule_off += (1 << kPresolveRuleAggregator);
  // presolve_rule_off += (1 << kPresolveRuleDualFixing);
  REQUIRE(h.setOptionValue("presolve_rule_off", presolve_rule_off) ==
HighsStatus::kOk);

  HighsOptions options = h.getOptions();

  if (!reduces_to_empty) {
    printf("\n====================\nPresolved LP\n====================\n");

    h.presolve();

    HighsLp lp = h.getPresolvedLp();

    h.clear();
    h.passModel(lp);
    h.writeModel("");

    h.setOptionValue(kPresolveString, kHighsOffString);

    h.run();
    h.writeSolution("", 1);
    h.clear();
  }

  printf(
      "\n====================\nPresolve no crossover\n====================\n");
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  h.passOptions(options);

  h.writeOptions("", true);

  h.run();
  h.writeSolution("", 1);

  printf(
      "\n====================\nPresolve with
crossover\n====================\n"); REQUIRE(h.readModel(model_file) ==
HighsStatus::kOk); options.run_crossover = kHighsOnString;
  h.passOptions(options);

  h.writeOptions("", true);

  h.run();
  h.writeSolution("", 1);

  h.resetThreadScheduler(true);
}
*/

TEST_CASE("presolve-rules-off", "[highs_test_presolve]") {
  HighsLp lp;
  lp.num_col_ = 7;
  lp.num_row_ = 5;
  lp.col_cost_ = {1, 1, 1, 1, 1, 1, 1};
  lp.col_lower_ = {0, 1, 0, 1, 1, -kHighsInf, 0};
  lp.col_upper_ = {1, 1, kHighsInf, 3, 1, 1, 1};
  lp.row_lower_ = {2, 8, 10, 13, -kHighsInf};
  lp.row_upper_ = {4, 9, 16, 26, 4};
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 2, 6, 7, 7, 11, 14, 16};
  lp.a_matrix_.index_ = {2, 4, 0, 1, 2, 3, 0, 0, 1, 2, 3, 2, 3, 4, 2, 4};
  lp.a_matrix_.value_ = {6, 1, 1, 4, 7, 11, 2, 3, 5, 8, 12, 9, 13, 1, 10, 1};
  // Cols 1 and 4 fixed at 1; col 3 empty (fixed at LB = 1) then
  //
  // Rows 0 and 3 singletons; row 1 empty, row 4 redundant
  //
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  if (dev_run) {
    REQUIRE(h.setOptionValue("log_dev_level", 1) == HighsStatus::kOk);
    REQUIRE(h.setOptionValue("presolve_rule_logging", true) ==
            HighsStatus::kOk);
  }
  // Only allow initial sweep
  REQUIRE(h.setOptionValue("presolve_reduction_limit", 0) == HighsStatus::kOk);

  HighsInt presolve_rule_off = 0;
  const HighsRunData& run_data = h.getRunData();
  // Loop six times, with all five reductions allowed, reducing to 0
  for (HighsInt k = 0; k < 6; k++) {
    REQUIRE(h.setOptionValue("presolve_rule_off", presolve_rule_off) ==
            HighsStatus::kOk);

    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    testAllLpSolversCrossoverChoose(h, HighsModelStatus::kOptimal);

    if (k == 0) {
      REQUIRE(run_data.presolved_model_num_row == 1);
      REQUIRE(run_data.presolved_model_num_col == 4);
      REQUIRE(run_data.presolved_model_num_nz == 3);
      presolve_rule_off += (1 << kPresolveRuleRedundantRow);
    } else if (k == 1) {
      REQUIRE(run_data.presolved_model_num_row == 2);
      REQUIRE(run_data.presolved_model_num_col == 4);
      REQUIRE(run_data.presolved_model_num_nz == 6);
      presolve_rule_off += (1 << kPresolveRuleSingletonRow);
    } else if (k == 2) {
      REQUIRE(run_data.presolved_model_num_row == 4);
      REQUIRE(run_data.presolved_model_num_col == 4);
      REQUIRE(run_data.presolved_model_num_nz == 8);
      presolve_rule_off += (1 << kPresolveRuleEmptyRow);
    } else if (k == 3) {
      REQUIRE(run_data.presolved_model_num_row == 5);
      REQUIRE(run_data.presolved_model_num_col == 4);
      REQUIRE(run_data.presolved_model_num_nz == 8);
      presolve_rule_off += (1 << kPresolveRuleFixedCol);
    } else if (k == 4) {
      REQUIRE(run_data.presolved_model_num_row == 5);
      REQUIRE(run_data.presolved_model_num_col == 6);
      REQUIRE(run_data.presolved_model_num_nz == 16);
      presolve_rule_off += (1 << kPresolveRuleEmptyCol);
    } else {
      REQUIRE(run_data.presolved_model_num_row == lp.num_row_);
      REQUIRE(run_data.presolved_model_num_col == lp.num_col_);
      REQUIRE(run_data.presolved_model_num_nz == lp.a_matrix_.numNz());
    }
  }

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3342", "[highs_test_presolve]") {
  HighsLp lp;
  lp.model_name_ = "issue-3342";
  lp.num_col_ = 4;
  lp.num_row_ = 2;
  lp.col_cost_ = {-6, 2, -1, 2};
  lp.col_lower_ = {-6, -4, -kHighsInf, -kHighsInf};
  lp.col_upper_ = {2, kHighsInf, 2, 1};
  lp.row_lower_ = {3, -4};
  lp.row_upper_ = {kHighsInf, 0};
  lp.a_matrix_.start_ = {0, 1, 2, 3, 5};
  lp.a_matrix_.index_ = {1, 0, 0, 0, 1};
  lp.a_matrix_.value_ = {1, 2, 2, -2, -2};
  //
  // LP is
  //
  // min -6w + 2x - y + 2z;
  //
  // 3 <= 2x + 2y - 2z;
  //
  // -4 <= w - 2z <= 0
  //
  // w \in [-6, 2]; -4 <= x; y <= 2; z <= 1
  //
  // Solution vr(Pr; Du; St) without presolve or after 1 simplex
  // iteration after basis postsolve
  //
  // Cols: w(2; -4; UB), x(1/2; 0; BS), y(2; -3; UB), z(1; 0; BS)
  //
  // Rows: r0(3; 1; LB), r1(0; -2; UB)
  //
  // With presolve and dominated column rule allowed
  //
  // 0. Dominated column fixes y at UB
  //
  // 1. Dominated column fixes z at UB
  //
  // 2. Singleton row -2 <= w <= 2 tightens bounds on w to [-2, 2]
  //
  // 3. Empty column fixes w at UB
  //
  // 4. Singleton row 1 <= 2x tightens bounds on x to [1/2, inf)
  //
  // 5. Empty column fixes x at LB: EMPTY
  //
  // Basis and primal-dual postsolve give
  //
  // After undoing 5, solution is
  //
  // x(1/2; 2; LB)
  //
  // After undoing 4, solution is
  //
  // x(1/2; 0; BS), r0(1; 1; LB)
  //
  // After undoing 3, solution is
  //
  // w(2; -6; UB), x(1/2; 0; BS), r0(1; 1; LB)
  //
  // After undoing 2, solution is
  //
  // w(2; -6; UB), x(1/2; 0; BS), r0(1; 1; LB), r1(2; 0; BS)
  //
  // After undoing 1, solution is
  //
  // Cols: w(2; -6; UB), x(1/2; 0; BS), z(1; 4; UB)
  //
  // Rows: r0(-1; 1; LB), r1(0; 0; BS)
  //
  // Hence dual for z is infeasible!
  //
  // Correction is to change dual on r1 to -2, making it UB. This
  // gives zero dual for z, so it can be BS in solution
  //
  // Cols: w(2; -4; UB), x(1/2; 0; BS), z(1; 0; BS)
  //
  // Rows: r0(-1; 1; LB), r1(0; -2; UB)
  //
  // Then, after undoing 1, solution is (as above)
  //
  // Cols: w(2; -4; UB), x(1/2; 0; BS), y(2; -3; UB), z(1; 0; BS)
  //
  // Rows: r0(-1; 1; LB), r1(0; -2; UB)
  //
  const bool reduces_to_empty = true;

  HighsOptions options;
  options.solver = kIpmString;
  options.threads = 1;

  debugPrimalDualPresolve(lp, reduces_to_empty, options);
}

TEST_CASE("issue-3359", "[highs_test_presolve]") {
  const std::string model = "3359";
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3391", "[highs_test_presolve]") {
  HighsLp lp;
  lp.model_name_ = "issue-3391";
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, 1, 0};
  lp.col_lower_.assign(lp.num_col_, -kHighsInf);
  lp.col_upper_.assign(lp.num_col_, kHighsInf);
  lp.row_lower_.assign(lp.num_row_, -kHighsInf);
  lp.row_upper_.assign(lp.num_row_, 0);
  lp.a_matrix_.start_ = {0, 2, 3, 5};
  lp.a_matrix_.index_ = {0, 1, 1, 0, 1};
  lp.a_matrix_.value_ = {-1, -1, 1, -1, -2};
  // Second variable is free column singleton with cost 1 in the first
  // row, so dual for the column must be 1-mu = 0, where mu is the
  // dual for the first row. Hence mu = 1. However, the first row has
  // no lower bound, so cannot have a positive dual. Hence the problem
  // is dual infeasible. It is trivially unbounded since the second
  // variable can be arbitrarily negative
  //
  // IPM without crossover is used, since this switches off dual
  // fixing, which may well lead to correct presolve

  Highs h;
  h.setOptionValue("output_flag", dev_run);

  h.setOptionValue(kSolverString, kIpmString);
  h.setOptionValue("run_crossover", kHighsOffString);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kUnbounded);

  h.resetThreadScheduler(true);
}

void debugPrimalDualPresolve(const HighsLp& lp, const bool reduces_to_empty,
                             HighsOptions& options) {
  const bool debugging = dev_run;  // true;  //
  const bool strict_test = true;
  Highs h;
  options.output_flag = debugging || dev_run;

  options.run_crossover = kHighsOffString;
  options.presolve = kHighsOnString;
  options.presolve_rule_logging = true;
  REQUIRE(h.passOptions(options) == HighsStatus::kOk);

  if (debugging) highsPrintStringAsHeading("Without presolve");

  REQUIRE(h.passModel(lp) == HighsStatus::kOk);

  REQUIRE(h.setOptionValue(kSolverString, kSimplexString) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kPresolveString, kHighsOffString) ==
          HighsStatus::kOk);

  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  if (debugging) {
    h.writeModel("");
    h.writeSolution("", 1);
  }

  if (!reduces_to_empty) {
    if (debugging) highsPrintStringAsHeading("Presolved LP");

    REQUIRE(h.passOptions(options) == HighsStatus::kOk);
    REQUIRE(h.setOptionValue(kSolverString, kIpxString) == HighsStatus::kOk);

    h.presolve();

    HighsLp presolved_lp = h.getPresolvedLp();

    h.passModel(presolved_lp);
    if (debugging) h.writeModel("");

    REQUIRE(h.setOptionValue(kPresolveString, kHighsOffString) ==
            HighsStatus::kOk);

    h.run();
    if (debugging) h.writeSolution("", 1);
  }

  if (debugging) highsPrintStringAsHeading("Presolve no crossover");

  h.passModel(lp);
  REQUIRE(h.passOptions(options) == HighsStatus::kOk);

  if (debugging) h.writeOptions("", true);

  HighsStatus status = h.run();
  HighsModelStatus model_status = h.getModelStatus();

  if (debugging) h.writeSolution("", 1);

  if (strict_test) {
    REQUIRE(model_status == HighsModelStatus::kOptimal);
    REQUIRE(status == HighsStatus::kOk);
  }

  if (debugging) highsPrintStringAsHeading("Presolve with crossover");

  h.passModel(lp);
  REQUIRE(h.passOptions(options) == HighsStatus::kOk);

  h.setOptionValue("run_crossover", kHighsOnString);

  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  if (debugging) h.writeSolution("", 1);

  if (strict_test) {
    REQUIRE(h.getRunData().num_simplex_iterations_after_postsolve == 0);
  }

  h.resetThreadScheduler(true);
}

TEST_CASE("initial-sweep-empty-fixed-col", "[highs_test_presolve]") {
  // with the empty column rule switched off, the fixed column rule removes
  // the last column, which is fixed and empty, so that its matrix entries
  // start at the end of the matrix, which used to be accessed out of range
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 3};
  lp.col_lower_ = {0, 2};
  lp.col_upper_ = {10, 2};
  lp.row_lower_ = {1};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.setOptionValue("presolve_rule_off", 1 << kPresolveRuleEmptyCol) ==
          HighsStatus::kOk);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(h.getInfo().objective_function_value == 7);
  REQUIRE(h.getSolution().col_value[1] == 2);

  h.resetThreadScheduler(true);
}

TEST_CASE("dominated-cols-container-overflow", "[highs_test_presolve]") {
  // fixing a column while checking a row for dominated columns led to
  // storeRow being called on a modified row, shrinking the stored row
  // positions that were still being iterated over
  const std::string model = "dominated-cols-container-overflow";
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(h.getInfo().objective_function_value == 2);

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3753", "[highs_test_presolve]") {
  // x5 covers a subset of the rows of x1 at the same cost, so x1 dominates
  // x5, which only the pass over column pairs in dominatedColumns detects
  //
  // min 3 x1 + 2 x2 + 2 x3 + 2 x4 + 3 x5
  // s.t. x1 + x2 + x5 >= 1, x1 + x3 + x5 >= 1, x2 + x4 >= 1, x3 + x4 >= 1,
  //      x1 + x2 + x3 >= 1, x binary
  HighsLp lp;
  lp.num_col_ = 5;
  lp.num_row_ = 5;
  lp.col_cost_ = {3, 2, 2, 2, 3};
  lp.col_lower_ = {0, 0, 0, 0, 0};
  lp.col_upper_ = {1, 1, 1, 1, 1};
  lp.row_lower_ = {1, 1, 1, 1, 1};
  lp.row_upper_ = {kHighsInf, kHighsInf, kHighsInf, kHighsInf, kHighsInf};
  lp.a_matrix_.start_ = {0, 3, 6, 9, 11, 13};
  lp.a_matrix_.index_ = {0, 1, 4, 0, 2, 4, 1, 3, 4, 2, 3, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
  lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);

  REQUIRE(h.presolve() == HighsStatus::kOk);
  REQUIRE(h.getModelPresolveStatus() == HighsPresolveStatus::kReducedToEmpty);

  // with the dominated column rule off, no other rule reduces the model
  REQUIRE(h.setOptionValue("presolve_rule_off",
                           1 << kPresolveRuleDominatedCol) == HighsStatus::kOk);
  REQUIRE(h.presolve() == HighsStatus::kOk);
  REQUIRE(h.getModelPresolveStatus() == HighsPresolveStatus::kNotReduced);

  // the rules for presolve light also exclude dominated columns
  REQUIRE(h.setOptionValue("presolve_rule_off", 0) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("presolve_mode", kPresolveModeLight) ==
          HighsStatus::kOk);
  REQUIRE(h.presolve() == HighsStatus::kOk);
  REQUIRE(h.getModelPresolveStatus() == HighsPresolveStatus::kNotReduced);

  h.resetThreadScheduler(true);
}

TEST_CASE("doubleton-equations-reinserted-row", "[highs_test_presolve]") {
  // model in issue 3557. with the rules for forcing rows and doubleton
  // equations switched off, removeDoubletonEquations calls rowPresolve on the
  // equation, which fixes a column and re-keys the equation in the set of
  // equations, so the iterator was incremented after its entry was erased
  //
  // min -8 x1 + 10 x2
  // s.t. 2 x0 - 5 x1 + 5 x2 = -16
  //      -1 <= x0 <= 2, 0 <= x1 <= 3, -1 <= x2 <= 0, x0, x1, x2 integer
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 1;
  lp.col_cost_ = {0, -8, 10};
  lp.col_lower_ = {-1, 0, -1};
  lp.col_upper_ = {2, 3, 0};
  lp.row_lower_ = {-16};
  lp.row_upper_ = {-16};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2, 3};
  lp.a_matrix_.index_ = {0, 0, 0};
  lp.a_matrix_.value_ = {2, -5, 5};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                     HighsVarType::kInteger};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue(
      "presolve_rule_off",
      (1 << kPresolveRuleForcingRow) | (1 << kPresolveRuleDoubletonEquation));
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);

  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(h.getInfo().objective_function_value == -34);

  h.resetThreadScheduler(true);
}

#ifdef HIPO
TEST_CASE("hipo-ipx-pdlp-no-crossover", "[highs_test_presolve]") {
  auto setPresolveRuleOff = [&]() {
    // Allows more than one presolve rule to be switched off easily
    HighsInt presolve_rule_off = 0;
    //    presolve_rule_off += 1 << kPresolveRuleFreeColSubstitution;
    //    presolve_rule_off += 1 << kPresolveRuleAggregator;
    return presolve_rule_off;
  };
  const std::string model = "bandm";  //"avgas";//
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs h;
  const bool logging = false;  // true;  //
  if (!logging) h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.setOptionValue("log_dev_level", 1) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("presolve_rule_logging", true) == HighsStatus::kOk);
  // Solver must be specified before calling pure presolve so that
  // rules are switched off appropriately
  REQUIRE(h.setOptionValue(kSolverString, kIpmString) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("run_crossover", kHighsChooseString) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue("presolve_rule_off", setPresolveRuleOff()) ==
          HighsStatus::kOk);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  h.presolve();
  const HighsLp& lp = h.getLp();
  const HighsLp& presolved_lp = h.getPresolvedLp();

  std::string use_pdlp = kPdlpString;
  const bool compare_pdlp = false;

  Highs h1;
  if (!logging) h1.setOptionValue("output_flag", dev_run);
  h1.passModel(presolved_lp);
  REQUIRE(h1.setOptionValue(kPresolveString, kHighsOffString) ==
          HighsStatus::kOk);
  REQUIRE(h1.setOptionValue("run_crossover", kHighsChooseString) ==
          HighsStatus::kOk);

  REQUIRE(h1.setOptionValue(kSolverString, kIpxString) == HighsStatus::kOk);
  REQUIRE(h1.run() == HighsStatus::kOk);
  HighsModelStatus ipx_model_status = h1.getModelStatus();
  HighsInfo ipx_info = h1.getInfo();
  HighsSolution ipx_solution = h1.getSolution();

  h1.clearSolver();
  REQUIRE(h1.setOptionValue(kSolverString, kHipoString) == HighsStatus::kOk);
  REQUIRE(h1.run() == HighsStatus::kOk);
  HighsModelStatus hipo_model_status = h1.getModelStatus();
  HighsInfo hipo_info = h1.getInfo();
  HighsSolution hipo_solution = h1.getSolution();

  HighsModelStatus pdlp_model_status;
  HighsInfo pdlp_info;
  HighsSolution pdlp_solution;
  if (compare_pdlp) {
    h1.clearSolver();
    REQUIRE(h1.setOptionValue(kSolverString, use_pdlp) == HighsStatus::kOk);
    REQUIRE(h1.run() == HighsStatus::kOk);
    pdlp_model_status = h1.getModelStatus();
    pdlp_info = h1.getInfo();
    pdlp_solution = h1.getSolution();
  }

  auto logIntegerInfo = [&](const std::string& name, const HighsInt ipx,
                            const HighsInt hipo) {
    if (!logging) return;
    if ((ipx == 0 && hipo == 0) || ipx == hipo) return;
    printf("%-35s   %9d   %9d   %9d\n", name.c_str(), int(ipx), int(hipo),
           int(ipx - hipo));
  };

  auto logDoubleInfo = [&](const std::string& name, const double ipx,
                           const double hipo) {
    if (!logging) return;
    if ((ipx == 0 && hipo == 0) || ipx == hipo) return;
    printf("%-35s %11.4g %11.4g %11.2f\n", name.c_str(), ipx, hipo, hipo / ipx);
  };

  auto compareSolverInfo = [&](const std::string& solver0,
                               const std::string& solver1,
                               const HighsModelStatus& model_status0,
                               const HighsModelStatus& model_status1,
                               const HighsInfo& info0, const HighsInfo& info1) {
    if (!logging) return;
    printf("\n%-35s   %9s   %9s\n", "Model status",
           h.modelStatusToString(model_status0).c_str(),
           h.modelStatusToString(model_status1).c_str());
    printf(
        "Measure                                  %6s      %6s     Compare\n",
        solver0.c_str(), solver1.c_str());
    logIntegerInfo("simplex_iteration_count", info0.simplex_iteration_count,
                   info1.simplex_iteration_count);
    logIntegerInfo("ipm_iteration_count", info0.ipm_iteration_count,
                   info1.ipm_iteration_count);
    logIntegerInfo("pdlp_iteration_count", info0.pdlp_iteration_count,
                   info1.pdlp_iteration_count);
    logIntegerInfo("crossover_iteration_count", info0.crossover_iteration_count,
                   info1.crossover_iteration_count);
    logIntegerInfo("primal_solution_status", info0.primal_solution_status,
                   info1.primal_solution_status);
    logIntegerInfo("dual_solution_status", info0.dual_solution_status,
                   info1.dual_solution_status);
    logIntegerInfo("centring_status", info0.centring_status,
                   info1.centring_status);
    logDoubleInfo("objective_function_value", info0.objective_function_value,
                  info1.objective_function_value);
    logIntegerInfo("num_primal_infeasibilities",
                   info0.num_primal_infeasibilities,
                   info1.num_primal_infeasibilities);
    logDoubleInfo("max_primal_infeasibility", info0.max_primal_infeasibility,
                  info1.max_primal_infeasibility);
    logDoubleInfo("sum_primal_infeasibilities",
                  info0.sum_primal_infeasibilities,
                  info1.sum_primal_infeasibilities);
    logIntegerInfo("num_dual_infeasibilities", info0.num_dual_infeasibilities,
                   info1.num_dual_infeasibilities);
    logDoubleInfo("max_dual_infeasibility", info0.max_dual_infeasibility,
                  info1.max_dual_infeasibility);
    logDoubleInfo("sum_dual_infeasibilities", info0.sum_dual_infeasibilities,
                  info1.sum_dual_infeasibilities);
    logIntegerInfo("num_relative_primal_infeasibilities",
                   info0.num_relative_primal_infeasibilities,
                   info1.num_relative_primal_infeasibilities);
    logDoubleInfo("max_relative_primal_infeasibility",
                  info0.max_relative_primal_infeasibility,
                  info1.max_relative_primal_infeasibility);
    logIntegerInfo("num_relative_dual_infeasibilities",
                   info0.num_relative_dual_infeasibilities,
                   info1.num_relative_dual_infeasibilities);
    logDoubleInfo("max_relative_dual_infeasibility",
                  info0.max_relative_dual_infeasibility,
                  info1.max_relative_dual_infeasibility);
    logIntegerInfo("num_primal_residual_errors",
                   info0.num_primal_residual_errors,
                   info1.num_primal_residual_errors);
    logDoubleInfo("max_primal_residual_error", info0.max_primal_residual_error,
                  info1.max_primal_residual_error);
    logIntegerInfo("num_dual_residual_errors", info0.num_dual_residual_errors,
                   info1.num_dual_residual_errors);
    logDoubleInfo("max_dual_residual_error", info0.max_dual_residual_error,
                  info1.max_dual_residual_error);
    logIntegerInfo("num_relative_primal_residual_errors",
                   info0.num_relative_primal_residual_errors,
                   info1.num_relative_primal_residual_errors);
    logDoubleInfo("max_relative_primal_residual_error",
                  info0.max_relative_primal_residual_error,
                  info1.max_relative_primal_residual_error);
    logIntegerInfo("num_relative_dual_residual_errors",
                   info0.num_relative_dual_residual_errors,
                   info1.num_relative_dual_residual_errors);
    logDoubleInfo("max_relative_dual_residual_error",
                  info0.max_relative_dual_residual_error,
                  info1.max_relative_dual_residual_error);
    logIntegerInfo("num_complementarity_violations",
                   info0.num_complementarity_violations,
                   info1.num_complementarity_violations);
    logDoubleInfo("max_complementarity_violation",
                  info0.max_complementarity_violation,
                  info1.max_complementarity_violation);
    logDoubleInfo("primal_dual_objective_error",
                  info0.primal_dual_objective_error,
                  info1.primal_dual_objective_error);
    REQUIRE(info0.active_cost_norm == info1.active_cost_norm);
    REQUIRE(info0.active_bound_norm == info1.active_bound_norm);
    printf("\nUsing active_cost_norm = %11.4g and active_bound_norm = %11.4g\n",
           info0.active_cost_norm, info0.active_bound_norm);
  };

  auto compareSolverSolution =
      [&](const HighsLp& lp, const std::string& solver0,
          const std::string& solver1, const HighsSolution& solution0,
          const HighsSolution& solution1) {
        if (!logging) return;
        double col_value_dl = 0;
        double col_dual_dl = 0;
        double row_value_dl = 0;
        double row_dual_dl = 0;
        for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
          col_value_dl +=
              std::fabs(solution0.col_value[iCol] - solution1.col_value[iCol]);
          col_dual_dl +=
              std::fabs(solution0.col_dual[iCol] - solution1.col_dual[iCol]);
        }
        for (HighsInt iRow = 0; iRow < lp.num_row_; iRow++) {
          row_value_dl +=
              std::fabs(solution0.row_value[iRow] - solution1.row_value[iRow]);
          row_dual_dl +=
              std::fabs(solution0.row_dual[iRow] - solution1.row_dual[iRow]);
        }
        printf("\ncol_value ||%s-%s|| = %11.4g\n", solver0.c_str(),
               solver1.c_str(), col_value_dl);
        printf("col_dual  ||%s-%s|| = %11.4g\n", solver0.c_str(),
               solver1.c_str(), col_dual_dl);
        printf("row_value ||%s-%s|| = %11.4g\n", solver0.c_str(),
               solver1.c_str(), row_value_dl);
        printf("row_dual  ||%s-%s|| = %11.4g\n", solver0.c_str(),
               solver1.c_str(), row_dual_dl);
      };

  compareSolverInfo(kIpxString, kHipoString, ipx_model_status,
                    hipo_model_status, ipx_info, hipo_info);
  compareSolverSolution(presolved_lp, kIpxString, kHipoString, ipx_solution,
                        hipo_solution);

  if (compare_pdlp) {
    compareSolverInfo(kIpxString, use_pdlp, ipx_model_status, pdlp_model_status,
                      ipx_info, pdlp_info);
    compareSolverSolution(presolved_lp, kIpxString, use_pdlp, ipx_solution,
                          pdlp_solution);
  }

  if (logging) highsPrintStringAsHeading("After postsolve");

  //  h.clearSolver();
  h.postsolve(ipx_solution);
  ipx_model_status = h.getModelStatus();
  ipx_info = h.getInfo();
  ipx_solution = h.getSolution();
  //  h.writeSolution("", 1);

  //  h.clearSolver();
  h.postsolve(hipo_solution);
  hipo_model_status = h.getModelStatus();
  hipo_info = h.getInfo();
  hipo_solution = h.getSolution();

  if (compare_pdlp) {
    //    h.clearSolver();
    h.postsolve(pdlp_solution);
    pdlp_model_status = h.getModelStatus();
    pdlp_info = h.getInfo();
    pdlp_solution = h.getSolution();
  }

  compareSolverInfo(kIpxString, kHipoString, ipx_model_status,
                    hipo_model_status, ipx_info, hipo_info);

  if (compare_pdlp)
    compareSolverInfo(kIpxString, use_pdlp, ipx_model_status, pdlp_model_status,
                      ipx_info, pdlp_info);

  if (logging)
    printf(
        "\nPresolve reductions: rows %d(%d); columns %d(%d); nonzeros %d(%d)\n",
        int(presolved_lp.num_row_), int(presolved_lp.num_row_ - lp.num_row_),
        int(presolved_lp.num_col_), int(presolved_lp.num_col_ - lp.num_col_),
        int(presolved_lp.numNz()), int(presolved_lp.numNz() - lp.numNz()));

  h.resetThreadScheduler(true);
}

#endif

TEST_CASE("presolve-mode", "[highs_test_presolve]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/egout-ac.mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.setOptionValue("presolve_rule_logging", true) == HighsStatus::kOk);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  std::vector<std::string> presolve_modes = {"default", "initial sweep",
                                             "light", "full"};
  h.setOptionValue("", dev_run);

  HighsInt initial_sweep_num_row = 0;
  HighsInt initial_sweep_num_col = 0;
  HighsInt initial_sweep_num_nz = 0;
  const HighsLp& presolved_lp = h.getPresolvedLp();
  for (HighsInt iMode = kPresolveModeMin; iMode <= kPresolveModeMax; iMode++) {
    if (dev_run) {
      std::string text = "Testing presolve mode " + std::to_string(iMode) +
                         " (" + presolve_modes[iMode] + ")";
      highsPrintStringAsHeading(text);
    }
    REQUIRE(h.setOptionValue("presolve_mode", iMode) == HighsStatus::kOk);
    REQUIRE(h.presolve() == HighsStatus::kOk);
    if (dev_run)
      printf("Presolved LP has %d rows, %d columns and %d nonzeros\n",
             int(presolved_lp.num_row_), int(presolved_lp.num_col_),
             int(presolved_lp.numNz()));
    if (iMode == kPresolveModeDefault || iMode == kPresolveModeFull) {
      REQUIRE(presolved_lp.num_row_ == 0);
      REQUIRE(presolved_lp.num_col_ == 0);
      REQUIRE(presolved_lp.numNz() == 0);
    } else if (iMode == kPresolveModeInitialSweep) {
      initial_sweep_num_row = presolved_lp.num_row_;
      initial_sweep_num_col = presolved_lp.num_col_;
      initial_sweep_num_nz = presolved_lp.numNz();
    } else {
      REQUIRE(initial_sweep_num_row > presolved_lp.num_row_);
      REQUIRE(initial_sweep_num_col > presolved_lp.num_col_);
      REQUIRE(initial_sweep_num_nz > presolved_lp.numNz());
    }
  }
  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3545", "[highs_test_presolve]") {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {1, 1, 3};
  lp.col_lower_ = {0, 0, 2};
  lp.col_upper_ = {kHighsInf, kHighsInf, 5};
  lp.row_lower_ = {1, -kHighsInf};
  lp.row_upper_ = {kHighsInf, 0.5};
  lp.a_matrix_.start_ = {0, 2, 4, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 1, -1};
  HighsInt z = 2;
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);

  // Get the optimal objective value
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  double optimal_objective_value = h.getObjectiveValue();
  REQUIRE(h.clearSolver() == HighsStatus::kOk);

  REQUIRE(h.setOptionValue("presolve_mode", kPresolveModeInitialSweep) ==
          HighsStatus::kOk);

  REQUIRE(h.presolve() == HighsStatus::kOk);
  // Presolve with just initial sweep fixes the empty column (z) at
  // its lower bound, so the presolved LP should have an offset of 6 =
  // cost(z)*lower(z)
  HighsLp presolved_lp = h.getPresolvedLp();
  REQUIRE(presolved_lp.offset_ == lp.col_cost_[z] * lp.col_lower_[z]);
  REQUIRE(h.passModel(presolved_lp) == HighsStatus::kOk);
  // The absence of the offset leads to an incorrect optimal objective
  // if the presolved LP is solved
  REQUIRE(h.setOptionValue(kPresolveString, kHighsOffString) ==
          HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(h.getObjectiveValue() == optimal_objective_value);

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3565", "[highs_test_presolve]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string model_file = test_name + ".lp";
  FILE* file = fopen(model_file.c_str(), "w");
  fprintf(file, "%s",
          "min\n obj: -28 x - y - 2.8 z \nst\n r0: x + y + 0.1 z = "
          "1\nbounds\n -inf <= x <= 1\n -1 <= y\n 1 <= z\nend\n");
  fclose(file);
  // Problem is
  //
  // min -28x - y + 2.8 z; x + y + 0.1 z = 1; x <= 1, y >= -1, z >= 1
  //
  // Presolve reductions
  //
  // 0. x and z are parallel columns: z is deleted and x becomes free
  //
  // min -28x - y; x + y = 1; x <= 1, y >= -1
  //
  // 1. x + y = 1 is a doubleton equation. Substitute y = 1 - x
  //
  // min -27 x; x <= 2
  //
  // 2. Fix x at upper bound of 2
  //
  // LP is reduced to empty
  //
  // Postsolve
  //
  // 2. Restore x = 2 @UB with dual -27
  //
  // 1. Fix y = -1 @LB with dual 27 => x = 2 @BS; row = 1 @NB with dual -28
  //
  // 0. Restore z = 20 @BS => x = 0 @ZE with dual 0 (still y = -1 @LB
  // with dual 27 ; row = 1 @NB with dual -28)
  //
  // Hence x = 0 @ZE with upper bound of 1
  //
  // Why not the following?
  //
  // 0. Restore z = 10 @BS => x = 1 @ZE with dual 0
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  std::remove(model_file.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("stale-implied-col-bounds-after-relaxation",
          "[highs_test_presolve]") {
  // model from the discussion of #3618 in #3772, together with its variants
  // with the column s, the column x and the row r negated in all
  // combinations. presolve relaxes the bound of the column singleton s (lower
  // or upper bound, positive or negative coefficient), which makes the
  // implied lower or upper bound of x derived from r invalid
  //
  // min 2 s - x + 0.5 y + 0.1 w
  // r: 5 <= s + x + w <= 5 + 5e-8
  // q: x - y <= 1
  // 1 <= s <= 10, x <= 3, y >= 0, 1 <= w <= 1 + 5e-8
  const double range = 5e-8;
  for (HighsInt signS : {1, -1}) {
    for (HighsInt signX : {1, -1}) {
      for (HighsInt signR : {1, -1}) {
        HighsLp lp;
        lp.num_col_ = 4;
        lp.num_row_ = 2;
        lp.col_cost_ = {2.0 * signS, -1.0 * signX, 0.5, 0.1};
        lp.col_lower_ = {signS == 1 ? 1.0 : -10.0,
                         signX == 1 ? -kHighsInf : -3.0, 0.0, 1.0};
        lp.col_upper_ = {signS == 1 ? 10.0 : -1.0, signX == 1 ? 3.0 : kHighsInf,
                         kHighsInf, 1 + range};
        lp.row_lower_ = {signR == 1 ? 5.0 : -5.0 - range, -kHighsInf};
        lp.row_upper_ = {signR == 1 ? 5.0 + range : -5.0, 1.0};
        lp.a_matrix_.format_ = MatrixFormat::kColwise;
        lp.a_matrix_.start_ = {0, 1, 3, 4, 5};
        lp.a_matrix_.index_ = {0, 0, 1, 1, 0};
        lp.a_matrix_.value_ = {static_cast<double>(signS * signR),
                               static_cast<double>(signX * signR),
                               static_cast<double>(signX), -1.0,
                               static_cast<double>(signR)};

        // reference objective without presolve
        Highs h;
        h.setOptionValue("output_flag", dev_run);
        REQUIRE(h.passModel(lp) == HighsStatus::kOk);
        h.setOptionValue("presolve", kHighsOffString);
        REQUIRE(h.run() == HighsStatus::kOk);
        REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
        const double objective = h.getInfo().objective_function_value;

        h.clearSolver();
        h.setOptionValue("presolve", kHighsOnString);
        REQUIRE(h.run() == HighsStatus::kOk);
        REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
        REQUIRE(std::abs(h.getInfo().objective_function_value - objective) <=
                1e-6);

        h.resetThreadScheduler(true);
      }
    }
  }
}

TEST_CASE("fix-presolve-sense", "[highs_test_presolve]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string model_file = test_name + ".lp";
  FILE* file = fopen(model_file.c_str(), "w");
  fprintf(file, "%s",
          "max\n 10 table + 25 chairs\nst\n assembly: table + 2 chairs <= 80\n "
          "finishing: table + 4 chairs <= 120\nend\n");
  fclose(file);
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  REQUIRE(h.presolve() == HighsStatus::kOk);
  REQUIRE(h.getModelPresolveStatus() == HighsPresolveStatus::kNotReduced);
  REQUIRE(h.getPresolvedLp().sense_ == h.getLp().sense_);

  std::remove(model_file.c_str());

  h.resetThreadScheduler(true);
}
