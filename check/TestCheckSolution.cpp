// #include <cstdio>
#include <iostream>

#include "HCheckConfig.h"
#include "Highs.h"
#include "SpecialLps.h"
#include "catch.hpp"

const bool dev_run = false;

void runWriteReadCheckSolution(Highs& highs, const std::string& test_name,
                               const std::string& model,
                               const HighsModelStatus require_model_status,
                               const HighsInt write_solution_style);

void runSetLpSolution(const std::string model);

TEST_CASE("check-solution", "[highs_check_solution]") {
  std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string model = "";
  std::string model_file;
  HighsStatus read_status;
  HighsStatus require_read_status;
  HighsModelStatus require_model_status;
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  //  const HighsInfo& info = highs.getInfo();

  HighsInt write_solution_style = kSolutionStyleRaw;
  for (HighsInt pass = 0; pass < 2; pass++) {
    const bool test_st_test23 = false;
    if (test_st_test23) {
      model = "st-test23";
      model_file = "st-test23.lp";
      require_read_status = HighsStatus::kWarning;
    } else {
      model = "avgas";  // 25fv47";
      model_file =
          std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
      require_read_status = HighsStatus::kOk;
    }

    read_status = highs.readModel(model_file);
    REQUIRE(read_status == require_read_status);

    require_model_status = HighsModelStatus::kOptimal;
    test_name += "-";
    runWriteReadCheckSolution(highs, test_name, model, require_model_status,
                              write_solution_style);
    SpecialLps special_lps;
    HighsLp lp;
    double optimal_objective;

    model = "distillation";
    special_lps.distillationMip(lp, require_model_status, optimal_objective);
    highs.passModel(lp);
    test_name += "-";
    runWriteReadCheckSolution(highs, test_name, model, require_model_status,
                              write_solution_style);

    lp.clear();
    model = "primalDualInfeasible1Lp";
    special_lps.primalDualInfeasible1Lp(lp, require_model_status);
    highs.passModel(lp);
    test_name += "-";
    runWriteReadCheckSolution(highs, test_name, model, require_model_status,
                              write_solution_style);
    // Second pass uses sparse format
    write_solution_style = kSolutionStyleSparse;
  }
}

TEST_CASE("check-set-mip-solution", "[highs_check_solution]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string model = "flugpl";  //"small_mip";//
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs highs;
  const HighsInfo& info = highs.getInfo();
  if (dev_run) highsPrintStringAsHeading("Solving from scratch");
  highs.setOptionValue("output_flag", dev_run);
  // presolve solves flugpl completely, leaving no search for a start solution
  // to change (test 3 below uses the column names of flugpl)
  highs.setOptionValue("presolve", kHighsOffString);
  highs.readModel(model_file);
  HighsLp lp = highs.getLp();

  highs.run();
  HighsSolution optimal_solution = highs.getSolution();

  HighsInt scratch_num_nodes = info.mip_node_count;
  HighsInt scratch_num_simplex = info.simplex_iteration_count;
  if (dev_run) printf("Num nodes = %d\n", int(scratch_num_nodes));

  std::string sol_file = test_name + model + ".sol";
  if (dev_run) REQUIRE(highs.writeSolution("") == HighsStatus::kOk);

  REQUIRE(highs.writeSolution(sol_file) == HighsStatus::kOk);

  highs.clear();
  highs.setOptionValue("output_flag", dev_run);
  highs.setOptionValue("presolve", kHighsOffString);

  auto headerAndPassModel = [&](const std::string& title) {
    if (dev_run) highsPrintStringAsHeading(title);
    highs.passModel(lp);
  };

  auto runTestSearchAndClear = [&]() {
    highs.run();
    const bool different_search =
        info.mip_node_count != scratch_num_nodes ||
        info.simplex_iteration_count != scratch_num_simplex;
    REQUIRE(different_search);
    highs.clearSolver();
  };

  const bool other_tests = true;
  const bool test0 = other_tests;
  bool valid, integral, feasible;
  if (test0) {
    headerAndPassModel("Solving from saved solution");
    REQUIRE(highs.setSolution(optimal_solution) == HighsStatus::kOk);
    REQUIRE(highs.assessPrimalSolution(valid, integral, feasible) ==
            HighsStatus::kOk);
    runTestSearchAndClear();
  }

  const bool test1 = other_tests;
  if (test1) {
    headerAndPassModel("Solving from solution file");
    REQUIRE(highs.readSolution(sol_file) == HighsStatus::kOk);
    REQUIRE(highs.assessPrimalSolution(valid, integral, feasible) ==
            HighsStatus::kOk);
    runTestSearchAndClear();
  }

  const bool test2 = other_tests;
  if (test2) {
    headerAndPassModel("Solving from saved integer solution");
    HighsSolution solution = optimal_solution;
    double solution_dl = 0;
    for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
      if (lp.integrality_[iCol] == HighsVarType::kInteger) continue;
      solution_dl += std::fabs(solution.col_value[iCol]);
      solution.col_value[iCol] = 0;
    }
    REQUIRE(solution_dl);
    REQUIRE(highs.setSolution(solution) == HighsStatus::kOk);
    REQUIRE(highs.assessPrimalSolution(valid, integral, feasible) ==
            HighsStatus::kWarning);
    runTestSearchAndClear();
  }

  const bool test3 = other_tests;
  if (test3) {
    headerAndPassModel("Solving from column solution file");
    std::string sol_file0 = test_name + ".sol";
    FILE* file = fopen(sol_file0.c_str(), "w");
    // No entry for UE6
    fprintf(
        file, "%s",
        "Model status\nOptimal\n\n# Primal solution "
        "values\nFeasible\nObjective 1201500\n# Columns 18\n"
        "STM1 0\nANM1 6\nUE1 0\nSTM2 60\n\nANM2 6\nUE2 0\nSTM3 60\nANM3 16\n"
        "UE3 0\nSTM4 70\nANM4 7\nUE4 0\nSTM5 70\nANM5 12\nUE5 0\nSTM6 75\nANM6 "
        "0\nUE6 0\n");
    fclose(file);
    REQUIRE(highs.readSolution(sol_file0) == HighsStatus::kOk);
    REQUIRE(highs.assessPrimalSolution(valid, integral, feasible) ==
            HighsStatus::kWarning);
    runTestSearchAndClear();
    std::remove(sol_file0.c_str());
  }

  const bool test4 = other_tests;
  if (test4) {
    headerAndPassModel("Solving from partial solution");
    HighsSolution starting_solution = optimal_solution;
    HighsInt k = 0;
    // Sets 2/3 of the integer variables to kHighsUndefined values
    const HighsInt max_k = 2;
    // Set a proportion of the integer variables to a fractional value
    for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
      if (lp.integrality_[iCol] != HighsVarType::kInteger) continue;
      if (k < max_k) {
        starting_solution.col_value[iCol] = kHighsUndefined;
        k++;
      } else {
        k = 0;
      }
    }
    // Partial start solutions can also be (were originally) flagged
    // by setting values for integer variables to fractional
    // values. However, this was a bad idea and, until now, a value
    // that was integer feasible but bound infeasible led to the
    // integer variable being fixed to that value when solving for the
    // unspecified integer variables.
    //
    // Check that this bug has been fixed, and that a an integer
    // infeasible but bound feasible value is handled correctly, by
    // modifying a couple of the variables whose values are currently
    // kHighsUndefined
    //
    // Set column 3 to an integer feasible but bound infeasible value
    HighsInt iCol = 3;
    REQUIRE(lp.integrality_[iCol] == HighsVarType::kInteger);
    REQUIRE(lp.col_lower_[iCol] == 57);
    REQUIRE(lp.col_upper_[iCol] == 75);
    REQUIRE(starting_solution.col_value[iCol] == kHighsUndefined);
    starting_solution.col_value[iCol] = 50;

    // Set column 6 to an integer infeasible but bound feasible value
    iCol = 6;
    REQUIRE(lp.integrality_[iCol] == HighsVarType::kInteger);
    REQUIRE(lp.col_lower_[iCol] == 57);
    REQUIRE(lp.col_upper_[iCol] == 75);
    REQUIRE(starting_solution.col_value[iCol] == kHighsUndefined);
    starting_solution.col_value[iCol] = 65.5;

    REQUIRE(highs.setSolution(starting_solution) == HighsStatus::kWarning);
    runTestSearchAndClear();
  }

  const bool test5 = other_tests;
  if (test5) {
    headerAndPassModel("Solving from sparse solution");
    HighsInt num_integer_variable = 0;
    for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++)
      if (lp.integrality_[iCol] == HighsVarType::kInteger)
        num_integer_variable++;
    std::vector<HighsInt> index;
    std::vector<double> value;
    std::vector<HighsBool> is_set;
    is_set.assign(lp.num_col_, false);
    HighsInt num_to_set = 2;
    assert(num_to_set > 0);
    HighsRandom random;
    for (HighsInt iSet = 0; iSet < num_to_set;) {
      HighsInt iCol = random.integer(lp.num_col_);
      if (lp.integrality_[iCol] != HighsVarType::kInteger) continue;
      if (is_set[iCol]) continue;
      is_set[iCol] = true;
      index.push_back(iCol);
      value.push_back(optimal_solution.col_value[iCol]);
      iSet++;
    }
    HighsInt num_entries = index.size();
    assert(num_entries == num_to_set);
    REQUIRE(highs.setSolution(num_entries, index.data(), value.data()) ==
            HighsStatus::kOk);
    runTestSearchAndClear();
  }

  const bool test6 = other_tests;
  if (test6) {
    headerAndPassModel("Solving from illegal column solution file");
    std::string sol_file1 = test_name + ".sol";
    FILE* file = fopen(sol_file1.c_str(), "w");
    // No entry for UE6
    fprintf(
        file, "%s",
        "Model status\nOptimal\n\n# Primal solution "
        "values\nFeasible\nObjective 1201500\n# Columns 18\n"
        "STM1 0\nANM1 6\nUE1 0\nSTM2 60\n\nANM2 6\nUE2 0\nSTM3 60\nANM3 16\n"
        "UE3 0\nSTM4 70\nANM4 7\nUE4 0\nSTM5 70\nANM5 12\nUE5 0\nSTM6 75\nANM6 "
        "0\n");
    fclose(file);
    REQUIRE(highs.readSolution(sol_file1) == HighsStatus::kError);
    std::remove(sol_file1.c_str());
  }

  const bool test7 = true;  // other_tests;
  if (test7) {
    headerAndPassModel(
        "Solving from illegal/empty solution, or with duplicates");
    // index.data() is a null pointer, so num_entries = 0 is an error
    REQUIRE(highs.setSolution(0, nullptr, nullptr) == HighsStatus::kError);
    std::vector<HighsInt> index = {lp.num_col_};
    REQUIRE(highs.setSolution(-1, index.data(), nullptr) ==
            HighsStatus::kError);
    // num_entries = 0 is now just a warning
    REQUIRE(highs.setSolution(0, index.data(), nullptr) ==
            HighsStatus::kWarning);
    // index out of range
    REQUIRE(highs.setSolution(1, index.data(), nullptr) == HighsStatus::kError);
    // index out of range
    index = {-1};
    REQUIRE(highs.setSolution(1, index.data(), nullptr) == HighsStatus::kError);
    // Check that duplicate values are spotted
    index = {0, 1, 0};
    std::vector<double> value = {0, 1, 2};
    HighsInt num_entries = index.size();
    REQUIRE(highs.setSolution(num_entries, index.data(), value.data()) ==
            HighsStatus::kWarning);
  }

  assert(other_tests);
  std::remove(sol_file.c_str());

  highs.resetThreadScheduler(true);
}

TEST_CASE("set-pathological-solution", "[highs_check_solution]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsSolution solution;

  solution.clear();
  highs.clearSolver();
  highs.addCol(1.0, 0, 1, 0, nullptr, nullptr);
  HighsInt index = 0;
  double value = 1.0;
  highs.addRow(0, 1, 1, &index, &value);
  solution.col_value.push_back(0);
  solution.row_value.push_back(0);
  highs.setSolution(solution);
  highs.run();
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);

  solution.clear();
  highs.clearModel();
  highs.addCol(1.0, -kHighsInf, kHighsInf, 0, nullptr, nullptr);
  solution.col_value.push_back(0);
  highs.setSolution(solution);
  highs.run();
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kUnbounded);

  highs.resetThreadScheduler(true);
}

TEST_CASE("check-set-lp-solution", "[highs_check_solution]") {
  //  runSetLpSolution("avgas");
  runSetLpSolution("adlittle");
  runSetLpSolution("shell");
  runSetLpSolution("stair");
}

TEST_CASE("check-set-rowwise-lp-solution", "[highs_check_solution]") {
  const HighsInt num_col = 100;
  std::vector<HighsInt> indices;
  std::vector<double> values;
  indices.resize(num_col);
  values.resize(num_col);
  for (HighsInt i = 0; i < num_col; i++) {
    indices[i] = i;
    values[i] = sin((double)i + 1.0);
  }
  // Round 1
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  for (HighsInt i = 0; i < num_col; i++) {
    highs.addCol(-1.0, 0.0, 1.0, 0, nullptr, nullptr);
    highs.changeColIntegrality(i, HighsVarType::kInteger);
  }
  highs.addRow(0.0, 1.0, num_col, indices.data(), values.data());
  highs.run();
  double objective1 = highs.getInfo().objective_function_value;
  HighsSolution solution = highs.getSolution();
  solution.row_value.clear();
  highs.clear();
  // Round 2
  highs.setOptionValue("output_flag", dev_run);
  for (HighsInt i = 0; i < num_col; i++) {
    highs.addCol(-1.0, 0.0, 1.0, 0, nullptr, nullptr);
    highs.changeColIntegrality(i, HighsVarType::kInteger);
  }
  highs.addRow(0.0, 1.0, num_col, indices.data(), values.data());
  highs.setSolution(solution);
  highs.run();
  double objective2 = highs.getInfo().objective_function_value;
  REQUIRE(fabs(objective1 - objective2) / max(1.0, objective1) < 1e-5);

  highs.resetThreadScheduler(true);
}

TEST_CASE("check-set-mip-solution-extra-row", "[highs_check_solution]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string solution_file_name = test_name + ".sol";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.addVar(0, 2);
  highs.addVar(0, 2);
  highs.changeColCost(0, 1);
  highs.changeColCost(1, 10);
  highs.changeColIntegrality(0, HighsVarType::kInteger);
  std::vector<HighsInt> index = {0, 1};
  std::vector<double> value = {1, 1};
  highs.addRow(1, kHighsInf, 2, index.data(), value.data());
  highs.run();
  highs.writeSolution(solution_file_name);
  if (dev_run) highs.writeSolution("", 1);
  highs.clearSolver();
  // Add a constraint that cuts off the optimal solution, but leaves
  // the integer assignment feasible
  value[0] = 1;
  value[1] = 4;
  highs.addRow(4, kHighsInf, 2, index.data(), value.data());
  // Read the original solution - testing that the row section is not
  // used
  REQUIRE(highs.readSolution(solution_file_name) == HighsStatus::kOk);
  highs.run();
  if (dev_run) highs.writeSolution("", 1);
  std::remove(solution_file_name.c_str());

  highs.resetThreadScheduler(true);
}

TEST_CASE("check-set-illegal-solution", "[highs_check_solution]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/avgas.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(model_file);
  const HighsLp& lp = highs.getLp();
  HighsSolution solution;
  REQUIRE(highs.setSolution(solution) == HighsStatus::kError);
  solution.col_value.assign(lp.num_col_, 0);
  REQUIRE(highs.setSolution(solution) == HighsStatus::kOk);
}

TEST_CASE("read-miplib-solution", "[highs_check_solution]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  HighsLp lp;
  lp.num_col_ = 5;
  lp.num_row_ = 1;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_ = {8, 5, 3, 11, 7};
  lp.col_lower_.assign(lp.num_col_, 0);
  lp.col_upper_.assign(lp.num_col_, 1);
  lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {11};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 5};
  lp.a_matrix_.index_ = {0, 1, 2, 3, 4};
  lp.a_matrix_.value_ = {4, 3, 1, 5, 4};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("presolve", kHighsOffString);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  //  REQUIRE(h.writeSolution("", kSolutionStylePretty) == HighsStatus::kOk);
  const std::vector<double>& col_value = h.getSolution().col_value;
  std::string miplib_sol_file = test_name + ".sol";
  FILE* file = fopen(miplib_sol_file.c_str(), "w");
  REQUIRE(file != 0);
  fprintf(file, "=obj= 22\n");
  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
    std::string col_name = "c" + std::to_string(int(iCol));
    lp.col_names_.push_back(col_name);
    if (std::fabs(col_value[iCol]) < 1e-2) continue;
    std::string line = col_name + " 1\n";
    fprintf(file, "%s", line.c_str());
  }
  fclose(file);
  // Can't read file yet, as model has no column names
  REQUIRE(h.readSolution(miplib_sol_file) == HighsStatus::kError);

  // Pass model again now that column names have been defined

  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  //  REQUIRE(h.writeModel("miplib.mps") == HighsStatus::kOk);
  REQUIRE(h.readSolution(miplib_sol_file) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  std::remove(miplib_sol_file.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("read-lp-file-solution", "[highs_check_solution]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string model_file_name = test_name + ".lp";
  const std::string solution_file_name = test_name + ".sol";
  const bool with_names = false;
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, 1, 1};
  lp.col_lower_ = {0, 10, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf, kHighsInf};
  if (with_names) lp.col_names_ = {"x", "y", "z"};
  lp.row_lower_ = {1, -kHighsInf};
  lp.row_upper_ = {kHighsInf, 2};
  if (with_names) lp.row_names_ = {"r-lo", "r-up"};
  lp.a_matrix_.start_ = {0, 2, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 1, 1};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kContinuous,
                     HighsVarType::kInteger};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  h.run();
  h.writeModel(model_file_name);
  h.writeSolution(solution_file_name);

  h.readModel(model_file_name);
  h.writeModel("");
  h.readSolution(solution_file_name);
  h.run();

  std::remove(model_file_name.c_str());
  std::remove(solution_file_name.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("read-lp-file-basis", "[highs_check_solution]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string model_file_name = test_name + ".lp";
  const std::string basis_file_name = test_name + ".bas";
  const bool with_names = false;
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, 1, 1};
  lp.col_lower_ = {0, 10, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf, kHighsInf};
  if (with_names) lp.col_names_ = {"x", "y", "z"};
  lp.row_lower_ = {1, -kHighsInf};
  lp.row_upper_ = {kHighsInf, 2};
  if (with_names) lp.row_names_ = {"r-lo", "r-up"};
  lp.a_matrix_.start_ = {0, 2, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 1, 1};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  h.run();
  // Optimally x - basic; y - lower; z - lower
  h.writeModel(model_file_name);
  h.writeSolution("", 1);
  h.writeBasis("");
  h.writeBasis(basis_file_name);

  h.readModel(model_file_name);
  // Variables now ordered y; z; x
  h.writeModel("");
  h.readBasis(basis_file_name);
  // Old read basis yields initial basis: y - basic; z - lower; x -
  // lower, using basis for original ordering with new ordering. Not
  // optimal - in fact basis matrix B = [0] is singular!
  h.run();
  REQUIRE(h.getInfo().simplex_iteration_count == 0);

  std::remove(model_file_name.c_str());
  std::remove(basis_file_name.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("read-lp-file-rgn", "[highs_check_solution]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/rgn.mps";
  const std::string model_file_name = test_name + ".lp";
  const std::string solution_file_name = test_name + ".sol";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.writeSolution(solution_file_name) == HighsStatus::kOk);
  REQUIRE(h.writeModel(model_file_name) == HighsStatus::kOk);

  REQUIRE(h.readModel(model_file_name) == HighsStatus::kOk);
  REQUIRE(h.readSolution(solution_file_name) == HighsStatus::kOk);
  bool valid;
  bool integral;
  bool feasible;
  REQUIRE(h.assessPrimalSolution(valid, integral, feasible) ==
          HighsStatus::kOk);
  REQUIRE(valid);
  REQUIRE(integral);
  REQUIRE(feasible);

  std::remove(model_file_name.c_str());
  std::remove(solution_file_name.c_str());

  h.resetThreadScheduler(true);
}

void runWriteReadCheckSolution(Highs& highs, const std::string& test_name,
                               const std::string& model,
                               const HighsModelStatus require_model_status,
                               const HighsInt write_solution_style) {
  HighsStatus run_status;
  HighsStatus return_status;
  std::string solution_file;
  HighsModelStatus status = HighsModelStatus::kNotset;
  if (dev_run) printf("\nSolving model %s from scratch\n", model.c_str());
  run_status = highs.run();
  REQUIRE(run_status == HighsStatus::kOk);

  status = highs.getModelStatus();
  REQUIRE(status == require_model_status);

  solution_file = test_name + model + ".sol";
  if (dev_run)
    printf("Writing solution in style %d to %s\n", int(write_solution_style),
           solution_file.c_str());
  // For models without names, Highs::writeSolution will return
  // HighsStatus::kWarning
  HighsStatus require_status = highs.getLp().col_names_.size()
                                   ? HighsStatus::kOk
                                   : HighsStatus::kWarning;
  REQUIRE(highs.writeSolution(solution_file, write_solution_style) ==
          require_status);
  if (dev_run)
    REQUIRE(highs.writeSolution("", write_solution_style) == HighsStatus::kOk);

  const bool& value_valid = highs.getSolution().value_valid;
  bool valid, integral, feasible;

  // primalDualInfeasible1Lp has no values in the solution file so,
  // after it's read, HiGHS::solution.value_valid is false
  if (dev_run) printf("Reading solution from %s\n", solution_file.c_str());
  return_status = highs.readSolution(solution_file);
  if (value_valid) {
    REQUIRE(return_status == HighsStatus::kOk);
  } else {
    REQUIRE(return_status == HighsStatus::kWarning);
  }

  return_status = highs.assessPrimalSolution(valid, integral, feasible);
  if (value_valid) {
    REQUIRE(return_status == HighsStatus::kOk);
  } else {
    REQUIRE(return_status == HighsStatus::kError);
  }
  if (dev_run) printf("Solving model from solution read from file\n");
  run_status = highs.run();
  REQUIRE(run_status == HighsStatus::kOk);

  status = highs.getModelStatus();
  REQUIRE(status == require_model_status);

  std::remove(solution_file.c_str());

  highs.resetThreadScheduler(true);
}

void runSetLpSolution(const std::string model) {
  HighsStatus return_status;
  Highs highs;
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  const HighsInfo& info = highs.getInfo();
  if (dev_run) printf("\nSolving %s from scratch\n", model.c_str());
  highs.setOptionValue("output_flag", dev_run);
  if (dev_run) highs.setOptionValue("log_dev_level", 1);

  highs.readModel(model_file);
  highs.run();
  HighsInt simplex_iteration_count0 = info.simplex_iteration_count;
  HighsSolution solution = highs.getSolution();
  highs.clear();
  if (dev_run) printf("\nSolving from saved solution\n");
  highs.setOptionValue("output_flag", dev_run);
  if (dev_run) highs.setOptionValue("log_dev_level", 1);
  highs.readModel(model_file);

  // solution.col_value.assign(highs.getNumCol(), 0);

  return_status = highs.setSolution(solution);
  REQUIRE(return_status == HighsStatus::kOk);

  highs.run();
  // Use a reduction in iteration count as a sanity check that
  // starting from the optimal solution has worked
  HighsInt simplex_iteration_count1 = info.simplex_iteration_count;
  if (dev_run)
    printf(
        "For model %s: iteration counts are %d from logical basis and %d from "
        "optimal solution\n",
        model.c_str(), (int)simplex_iteration_count0,
        (int)simplex_iteration_count1);
  REQUIRE(simplex_iteration_count1 < simplex_iteration_count0);

  // Now write a sparse solution, and read it in to hot start
  HighsInt write_solution_style = kSolutionStyleSparse;
  std::string solution_file = model + ".sol";
  if (dev_run) printf("Writing sparse solution to %s\n", solution_file.c_str());
  if (dev_run) return_status = highs.writeSolution("");
  return_status = highs.writeSolution(solution_file, write_solution_style);
  REQUIRE(return_status == HighsStatus::kOk);

  highs.clear();
  highs.setOptionValue("output_flag", dev_run);
  if (dev_run) highs.setOptionValue("log_dev_level", 1);

  highs.readModel(model_file);
  if (dev_run)
    printf("Reading sparse solution from %s\n", solution_file.c_str());
  return_status = highs.readSolution(solution_file);
  REQUIRE(return_status == HighsStatus::kOk);

  if (dev_run) printf("Solving model from sparse solution read from file\n");
  HighsStatus run_status = highs.run();
  REQUIRE(run_status == HighsStatus::kOk);

  HighsModelStatus status = highs.getModelStatus();
  REQUIRE(status == HighsModelStatus::kOptimal);

  highs.clear();

  std::remove(solution_file.c_str());

  highs.resetThreadScheduler(true);
}

TEST_CASE("miplib-sol-file", "[highs_check_solution]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string sol_file = test_name + ".sol";
  std::string lp_file = test_name + ".lp";
  FILE* file = fopen(lp_file.c_str(), "w");
  std::string file_content =
      "Minimize\n obj: 2 sel_2 + sel_3\nSubject To\nr0: sel_0 - sel_1 + sel_4 "
      ">= "
      "2\nEnd\n";
  if (dev_run) printf("Using .lp file\n%s", file_content.c_str());
  fprintf(file, "%s", file_content.c_str());
  fclose(file);
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(lp_file) == HighsStatus::kOk);

  file = fopen(sol_file.c_str(), "w");
  file_content =
      "=obj= 203672547.1\nsel_0 1\nsel_1 0\nsel_2 0\nsel_3 0\nsel_4 1\n";
  if (dev_run) printf("Using .sol file\n%s", file_content.c_str());
  fprintf(file, "%s", file_content.c_str());
  fclose(file);
  REQUIRE(h.readSolution(sol_file) == HighsStatus::kOk);

  std::vector<double> solution = h.getSolution().col_value;
  REQUIRE(solution[0] == 0);
  REQUIRE(solution[1] == 0);
  REQUIRE(solution[2] == 1);
  REQUIRE(solution[3] == 0);
  REQUIRE(solution[4] == 1);

  REQUIRE(h.run() == HighsStatus::kOk);

  std::remove(lp_file.c_str());
  std::remove(sol_file.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3317", "[highs_check_solution]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string sol_file = test_name + ".sol";
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {1, 1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf};
  lp.row_lower_ = {4, 4};
  lp.row_upper_ = {kHighsInf, kHighsInf};
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 1};
  lp.a_matrix_.value_ = {1, 1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  FILE* file = fopen(sol_file.c_str(), "w");
  REQUIRE(file != nullptr);
  std::string file_content =
      "Model status\nFeasible\n\n# Primal solution values\nFeasible\nObjective "
      "0\n# Columns -1 partial\nx 4\n";
  fprintf(file, "%s", file_content.c_str());
  fclose(file);
  // Without column names, the solution file cannot be read
  REQUIRE(h.readSolution(sol_file) == HighsStatus::kError);

  REQUIRE(h.passColName(0, "x") == HighsStatus::kOk);
  REQUIRE(h.passColName(1, "y") == HighsStatus::kOk);

  REQUIRE(h.readSolution(sol_file) == HighsStatus::kOk);

  h.setOptionValue(kPresolveString, kHighsOffString);
  REQUIRE(h.run() == HighsStatus::kOk);

  std::remove(sol_file.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3499", "[highs_check_solution]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string sol_file = test_name + ".sol";

  FILE* file = fopen(sol_file.c_str(), "w");
  REQUIRE(file != nullptr);
  std::string file_content =
      "Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective "
      "2\n";
  fprintf(file, "%s", file_content.c_str());
  fclose(file);
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readSolution(sol_file) == HighsStatus::kError);

  std::remove(sol_file.c_str());
}

TEST_CASE("lp-set-solution", "[highs_check_solution]") {
  std::string model = "shell";  //"adlittle";//
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("log_dev_level", 1);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  const HighsInfo& info = h.getInfo();
  if (dev_run) highsPrintStringAsHeading("No initial solution");

  REQUIRE(h.run() == HighsStatus::kOk);

  const HighsLp& lp = h.getLp();

  HighsSolution solution;
  std::vector<double>& col_value = solution.col_value;
  std::vector<HighsInt> col_index;

  col_value.assign(lp.num_col_, 0);
  REQUIRE(h.setSolution(solution) != HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Zero initial solution");
  REQUIRE(h.run() == HighsStatus::kOk);

  col_value.assign(lp.num_col_, 1);
  REQUIRE(h.setSolution(solution) != HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Unit initial solution");
  REQUIRE(h.run() == HighsStatus::kOk);

  HighsRandom random;

  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++)
    col_value[iCol] = random.fraction();
  REQUIRE(h.setSolution(solution) != HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Random initial solution");
  REQUIRE(h.run() == HighsStatus::kOk);

  col_index.clear();
  col_value.clear();
  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
    if (random.fraction() < 0.5) continue;
    col_index.push_back(iCol);
    col_value.push_back(1);
  }
  HighsInt num_entries = col_value.size();
  REQUIRE(h.setSolution(num_entries, col_index.data(), col_value.data()) !=
          HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Partial initial solution");
  REQUIRE(h.run() == HighsStatus::kOk);

  h.resetThreadScheduler(true);
}

// Solve the model with the start solution, presolve on, and check
// that the solver reaches the optimal objective value, and that this
// is the objective value of the solution returned
static void testStartSolution(Highs& h, const double required_objective) {
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  const double optimal_objective = h.getObjectiveValue();
  REQUIRE(std::fabs(optimal_objective - required_objective) <=
          1e-6 * (1 + std::fabs(required_objective)));
  const std::vector<double> col_value = h.getSolution().col_value;
  const double computed_objective = h.getLp().objectiveValue(col_value);
  if (dev_run)
    printf(
        "testStartSolution: computed_objective = %g; optimal_objective = %g\n",
        computed_objective, optimal_objective);
  REQUIRE(std::fabs(computed_objective - optimal_objective) <=
          1e-6 * (1 + std::fabs(optimal_objective)));
}

static void printSolutionAndObjective(const std::string& message,
                                      const std::vector<double>& solution,
                                      const double objective) {
  if (!dev_run) return;
  HighsInt num_col = solution.size();
  printf("%s is\n   ", message.c_str());
  for (HighsInt iCol = 0; iCol < num_col; iCol++)
    printf("%2g%s", solution[iCol], iCol < num_col - 1 ? " " : "\n");
  printf("   with objective value %g\n", objective);
}

TEST_CASE("issue-3634", "[highs_test_mip_solver]") {
  // The image of the start solution in the reduced space is feasible,
  // and better than the start solution. The solution returned must
  // be the postsolved image, not the start solution
  const std::string model =
      std::string(HIGHS_DIR) + "/check/instances/issue-3634.mps";
  std::vector<double> start(96, 0);
  for (HighsInt iCol : {0, 1, 3, 4, 6, 7, 8, 9, 11, 12, 13, 14, 18, 63, 93})
    start[iCol] = 1;
  start[16] = 19;
  start[17] = 23;
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("mip_rel_gap", 0);
  REQUIRE(h.readModel(model) == HighsStatus::kOk);
  h.run();
  const std::vector<double> optimal_col_value = h.getSolution().col_value;
  const double optimal_objective = h.getLp().objectiveValue(optimal_col_value);
  printSolutionAndObjective("Optimal solution", optimal_col_value,
                            optimal_objective);

  HighsSolution solution;
  solution.col_value = start;
  solution.value_valid = true;

  REQUIRE(h.setSolution(solution) == HighsStatus::kOk);

  const double start_objective = h.getLp().objectiveValue(start);
  printSolutionAndObjective("Start solution", start, start_objective);

  // Sanity check that the start objective exceeds the required
  // objective
  REQUIRE(optimal_objective < start_objective);

  // Start solution is not optimal, but when the objecctive value of
  // its presolved image is evaluated, it yields the optimal
  // objective. Presumably this is becaues the start solution has
  // components whose values are inconsistent with presolve
  // reductions, and these are "corrected" when presolve is applied to
  // the start solution. Further evidence of this comes when the
  // postsolve is applied to the presolved image, as the resulting
  // solution (back in the original space) differs from the original
  // start solution.
  testStartSolution(h, optimal_objective);

  h.resetGlobalScheduler(true);
}

TEST_CASE("issue-3642", "[highs_test_mip_solver]") {
  // MIP has c = (3, 1, 0, -5, 4, 2) and offset of 100 (for testing
  // the correct application of offsets).
  //
  // Hence the optimal solution x = (0, 1, 1, 1, 0, 0) has objective
  // value of 96
  //
  // Key to the issue is r0
  //
  // -x1 + x2 + x3 - x5 <= 1
  //
  // Column x5 is parallel to x1 with a higher cost, so presolve
  // removes it as the only reduction, leaving r0 as
  //
  // -x1 + x2 + x3 <= 1
  //
  // The start has x = (0, 0, 1, 1, 0, 1) satisfying r0, with
  // objective value 97
  //
  // However, in the reduced space, the start is x = (0, 0, 1, 1, 0)
  // violating r0, but its objective value 95 is below the optimal
  // objective value of 96
  //
  HighsLp lp;
  lp.offset_ = 100;
  lp.num_col_ = 6;
  lp.num_row_ = 3;
  lp.col_cost_ = {3, 1, 0, -5, 4, 2};
  lp.col_lower_.assign(lp.num_col_, 0);
  lp.col_upper_.assign(lp.num_col_, 1);
  lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
  lp.row_lower_ = {-inf, 1, -inf};
  lp.row_upper_ = {1, 1, 1};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 4, 7, 9};
  lp.a_matrix_.index_ = {1, 2, 3, 5, 0, 2, 4, 0, 3};
  lp.a_matrix_.value_ = {-1, 1, 1, -1, 1, 1, 1, 1, 1};

  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  //  h.writeModel("");

  h.run();
  const std::vector<double> optimal_col_value = h.getSolution().col_value;
  const double optimal_objective = h.getLp().objectiveValue(optimal_col_value);
  printSolutionAndObjective("Optimal solution", optimal_col_value,
                            optimal_objective);

  HighsSolution start;
  start.col_value = {0, 0, 1, 1, 0, 1};
  start.value_valid = true;
  const double start_objective = h.getLp().objectiveValue(start.col_value);

  printSolutionAndObjective("Start solution", start.col_value, start_objective);

  REQUIRE(h.setSolution(start) == HighsStatus::kOk);

  // Prior to #3751, it was assumed that if the start solution was
  // feasible in the original space, its presolved image would be
  // feasible in the reduced space, but this instance demonstrates
  // that this is not the case
  //
  // If the start solution is accepted as an integer feasible
  // solution, with its objective given by its value for the reduced
  // objective evaluated at its presolved image (95), then the true
  // optimal solution of the problem is not found, since its objective
  // is 96
  //
  // The correct fix is that the start solution can be accepted as an
  // integer feasible solution, but if its objective in the reduced
  // space is better, then it can only be accepted if the presolved
  // image of start solution is feasible
  testStartSolution(h, optimal_objective);

  h.resetGlobalScheduler(true);
}
