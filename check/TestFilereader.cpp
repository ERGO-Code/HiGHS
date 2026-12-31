#include <cstdio>

#include "HCheckConfig.h"
#include "Highs.h"
#include "catch.hpp"
#include "io/HMPSIO.h"
#include "io/HMpsFF.h"
#include "io/HighsIO.h"
#include "lp_data/HighsLp.h"
#include "lp_data/HighsLpUtils.h"

const bool dev_run = false;
const double inf = kHighsInf;

TEST_CASE("filereader-edge-cases", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string model = "";
  std::string model_file;
  HighsStatus run_status;
  HighsStatus return_status;
  HighsStatus read_status;

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  const HighsInfo& info = highs.getInfo();

  // Try to run HiGHS with default options. No model loaded so OK
  run_status = highs.run();
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kModelEmpty);
  REQUIRE(run_status == HighsStatus::kOk);

  // Load a non-existent MPS file and try to run HiGHS
  model = "";
  model_file = std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  return_status = highs.readModel(model_file);
  REQUIRE(return_status == HighsStatus::kError);
  run_status = highs.run();
  REQUIRE(run_status == HighsStatus::kOk);

  // Load a non-existent LP file and try to run HiGHS
  model = "";
  model_file = std::string(HIGHS_DIR) + "/check/instances/" + model + ".lp";
  return_status = highs.readModel(model_file);
  REQUIRE(return_status == HighsStatus::kError);
  run_status = highs.run();
  REQUIRE(run_status == HighsStatus::kOk);

  // Load a non-supported file type and try to run HiGHS
  model = "model";
  model_file = std::string(HIGHS_DIR) + "/check/instances/" + model + ".xyz";
  return_status = highs.readModel(model_file);
  REQUIRE(return_status == HighsStatus::kError);
  run_status = highs.run();
  REQUIRE(run_status == HighsStatus::kOk);

  // Load an LP file that does not end with a newline
  model = "no-newline-eof";
  model_file = std::string(HIGHS_DIR) + "/check/instances/" + model + ".lp";
  return_status = highs.readModel(model_file);
  REQUIRE(return_status == HighsStatus::kOk);

  run_status = highs.run();
  REQUIRE(run_status == HighsStatus::kOk);

  // Load an existing MPS file and run HiGHS
  model = "adlittle";
  model_file = std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  return_status = highs.readModel(model_file);
  REQUIRE(return_status == HighsStatus::kOk);

  run_status = highs.run();
  REQUIRE(run_status == HighsStatus::kOk);
  REQUIRE(info.simplex_iteration_count == 87);

  std::string garbage =
      "*^%(^%(T&*)(lkszdvhfalkmnthry6v54y76m87yq,x,dvhfalkmnthry6v54y76m87yq,x,"
      "^%(^%(T&*)(lksz(T&*)(lkszdvhfalkmnthry6v54y76m87yq,x,^%(^%\n";

  std::string mps_file = test_name + ".mps";
  FILE* file = fopen(mps_file.c_str(), "w");
  fprintf(file, "%s", garbage.c_str());
  fclose(file);
  read_status = highs.readModel(mps_file);
  REQUIRE(read_status == HighsStatus::kError);

  std::string lp_file = test_name + ".lp";
  file = fopen(lp_file.c_str(), "w");
  fprintf(file, "%s", garbage.c_str());
  fclose(file);
  // The absence of an objective is not an error (#2316), but the
  // LP file reader fails due to the requirement that a LP format
  // file must begin with a keyword.
  read_status = highs.readModel(lp_file);
  REQUIRE(read_status == HighsStatus::kError);

  lp_file = test_name + ".lp";
  file = fopen(lp_file.c_str(), "w");
  fprintf(file, "blah blah not a good file\n");
  fclose(file);
  read_status = highs.readModel(lp_file);
  REQUIRE(read_status == HighsStatus::kError);

  // Gurobi cannot read
  //
  // Minimize a subject to a >= 1 bounds a <= 0
  file = fopen(lp_file.c_str(), "w");
  fprintf(file, "Minimize a subject to a >= 1 bounds a <= 0\n");
  fclose(file);
  read_status = highs.readModel(lp_file);
  REQUIRE(read_status == HighsStatus::kError);

  // Gurobi can read
  //
  // Minimize a subject to a >= 1
  //
  // However, requiring "end" checks for file corruption
  file = fopen(lp_file.c_str(), "w");
  fprintf(file, "Minimize a subject to a >= 1\n");
  fclose(file);

  read_status = highs.readModel(lp_file);
  REQUIRE(read_status == HighsStatus::kError);

  // Vanilla .lp file, but for a constraint named "end" which tests
  // code to permit keywords as constraint names, and 10 (other)
  // constraints with constant in LHS that is viewed as a numeric
  // variable name and ignored as illegal. The 11 instances

  file = fopen(lp_file.c_str(), "w");
  fprintf(file,
          "Minimize\n  x\nSubject to\n\\ Name this constraint end to test for "
          "keywords as constraint names\n end: x - 1 >= -1\n cs0: x - 1 >= 0\n "
          "cs9: x - 1 >= 9\nInteger\n  x\nEnd\n");
  fclose(file);

  read_status = highs.readModel(lp_file);
  REQUIRE(read_status == HighsStatus::kWarning);
  run_status = highs.run();
  REQUIRE(run_status == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(highs.getInfo().objective_function_value == 9);

  std::remove(mps_file.c_str());
  std::remove(lp_file.c_str());

  highs.resetThreadScheduler(true);
}

void freeFixedModelTest(const std::string model_name) {
  std::string filename;
  filename = std::string(HIGHS_DIR) + "/check/instances/" + model_name + ".mps";

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.readModel(filename) == HighsStatus::kOk);

  HighsModel model_free = highs.getModel();

  REQUIRE(highs.setOptionValue("mps_parser_type_free", false) ==
          HighsStatus::kOk);

  REQUIRE(highs.readModel(filename) == HighsStatus::kWarning);

  HighsModel model_fixed = highs.getModel();

  bool are_the_same = model_free == model_fixed;
  REQUIRE(are_the_same);
}

TEST_CASE("filereader-free-format-parser-qp", "[highs_filereader]") {
  freeFixedModelTest("qjh");
  freeFixedModelTest("qjh_quadobj");
  // This test can't be used since fixed format reader can't handle
  // QMATRIX section
  //
  //  freeFixedModelTest("qjh_qmatrix");
}

TEST_CASE("filereader-free-format-parser-lp", "[highs_filereader]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/adlittle.mps";
  HighsStatus status;

  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  status = highs.readModel(filename);
  REQUIRE(status == HighsStatus::kOk);

  HighsLp lp_free = highs.getLp();

  status = highs.setOptionValue("mps_parser_type_free", false);
  REQUIRE(status == HighsStatus::kOk);

  status = highs.readModel(filename);
  REQUIRE(status == HighsStatus::kOk);

  HighsLp lp_fixed = highs.getLp();

  bool are_the_same = lp_free == lp_fixed;
  REQUIRE(are_the_same);
}

// No commas in test case name.
TEST_CASE("filereader-read-mps-lp", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/adlittle.mps";

  HighsStatus status;

  // Read mps
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  status = highs.readModel(filename);
  REQUIRE(status == HighsStatus::kOk);
  HighsLp lp_mps = highs.getLp();

  // Write lp
  std::string filename_lp = test_name + ".lp";
  status = highs.writeModel(filename_lp);
  REQUIRE(status == HighsStatus::kOk);

  status = highs.run();
  REQUIRE(status == HighsStatus::kOk);

  const HighsInfo& info = highs.getInfo();
  double mps_objective_function_value = info.objective_function_value;

  // Read lp and compare objective with mps
  if (dev_run) std::cout << "Reading " << filename_lp << std::endl;
  status = highs.readModel(filename_lp);
  REQUIRE(status == HighsStatus::kOk);

  status = highs.run();
  REQUIRE(status == HighsStatus::kOk);

  double delta =
      std::fabs(mps_objective_function_value - info.objective_function_value);
  if (dev_run && delta)
    printf("TestFilereader: LP-MPS |objective difference| of %g\n", delta);
  REQUIRE(delta < 1e-8);

  std::remove(filename_lp.c_str());

  highs.resetThreadScheduler(true);
}

TEST_CASE("filereader-integrality-constraints", "[highs_filereader]") {
  std::string filename;
  filename = std::string(HIGHS_DIR) + "/check/instances/small_mip.mps";

  // integer variables are COL03,COL04 so x[2], x[3].
  const std::vector<HighsVarType> kIntegers{
      HighsVarType::kContinuous, HighsVarType::kContinuous,
      HighsVarType::kInteger,    HighsVarType::kInteger,
      HighsVarType::kContinuous, HighsVarType::kContinuous,
      HighsVarType::kContinuous, HighsVarType::kContinuous};

  HighsStatus status;

  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  status = highs.readModel(filename);
  REQUIRE(status == HighsStatus::kOk);

  HighsLp lp_free = highs.getLp();

  REQUIRE((int)lp_free.integrality_.size() == lp_free.num_col_);
  REQUIRE(lp_free.integrality_ == kIntegers);

  // Read mps with fixed format parser.
  status = highs.setOptionValue("mps_parser_type_free", false);
  REQUIRE(status == HighsStatus::kOk);

  status = highs.readModel(filename);
  REQUIRE(status == HighsStatus::kOk);

  HighsLp lp_fixed = highs.getLp();

  REQUIRE((int)lp_fixed.integrality_.size() == lp_fixed.num_col_);
  REQUIRE(lp_fixed.integrality_ == kIntegers);

  bool are_the_same = lp_free == lp_fixed;
  REQUIRE(are_the_same);
}

TEST_CASE("filereader-nan", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename = test_name + ".mps";

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);

  FILE* file;
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1\n C1 R1 1\nRHS\n RHS1 "
          "R1 1\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kOk);

  // Testing nan cost
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ nan\n C1 R1 1\nRHS\n "
          "RHS1 R1 1\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  // Testing nan and inf matrix coeff in first field
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1\n C1 R1 nan\nRHS\n "
          "RHS1 R1 1\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1\n C1 R1 inf\nRHS\n "
          "RHS1 R1 1\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  // Testing nan and inf matrix coeff in second field
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1 R1 nan\nRHS\n RHS1 R1 "
          "1\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1 R1 inf\nRHS\n RHS1 R1 "
          "1\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  // Testing inf RHS (OK) and nan RHS in first field
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\n L R2\nCOLUMNS\n C1 OBJ 1 R1 1\n C1 R2 "
          "1\nRHS\n RHS1 R1 -inf R2 2\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kOk);

  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\n L R2\nCOLUMNS\n C1 OBJ 1 R1 1\n C1 R2 "
          "1\nRHS\n RHS1 R1 nan R2 2\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  // Testing inf RHS (OK) and nan RHS in second field
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\n L R2\nCOLUMNS\n C1 OBJ 1 R1 1\n C1 R2 "
          "1\nRHS\n RHS1 R1 1 R2 inf\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kOk);

  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\n L R2\nCOLUMNS\n C1 OBJ 1 R1 1\n C1 R2 "
          "1\nRHS\n RHS1 R1 1 R2 nan\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  // Testing inf bounds (OK) and nan bounds
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1\n C1 R1 1\nBOUNDS\n "
          "UP BOUND1 C1 inf\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kOk);

  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1\n C1 R1 1\nBOUNDS\n "
          "LO BOUND1 C1 -inf\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kOk);

  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1\n C1 R1 1\nBOUNDS\n "
          "UP BOUND1 C1 nan\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1\n C1 R1 1\nBOUNDS\n "
          "LO BOUND1 C1 -nan\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  // Testing inf RANGE (OK) and nan RANGE in first field
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\n L R2\n\nCOLUMNS\n C1 OBJ 1\n C1 R1 "
          "1\nRANGES\n RANGE1 R1 inf R2 2\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kOk);

  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\n L R2\n\nCOLUMNS\n C1 OBJ 1\n C1 R1 "
          "1\nRANGES\n RANGE1 R1 nan R2 2\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  // Testing inf RANGE (OK) and nan RANGE in second field
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\n L R2\n\nCOLUMNS\n C1 OBJ 1\n C1 R1 "
          "1\nRANGES\n RANGE1 R1 1 R2 inf\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kOk);

  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\n L R2\n\nCOLUMNS\n C1 OBJ 1\n C1 R1 "
          "1\nRANGES\n RANGE1 R1 1 R2 nan\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  // Testing inf and nan Hessian value
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1\n C1 R1 1\nQSECTION "
          "OBJ\n C1 C1 inf\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 OBJ 1\n C1 R1 1\nQSECTION "
          "OBJ\n C1 C1 nan\nENDATA\n");
  fclose(file);
  REQUIRE(highs.readModel(filename) == HighsStatus::kError);

  std::remove(filename.c_str());
}

TEST_CASE("filereader-fixed-integer", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  double objective_value;
  const double optimal_objective_value = 0;
  std::string model_file = test_name + ".lp";
  FILE* file = fopen(model_file.c_str(), "w");
  fprintf(file, "%s",
          "min\n obj: -1 x1 \nst\nbounds\n x1 = 0\nbin\n x1\ngen\nsemi\nend\n");
  fclose(file);
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);

  REQUIRE(highs.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  objective_value = highs.getInfo().objective_function_value;
  REQUIRE(objective_value == optimal_objective_value);

  std::remove(model_file.c_str());

  highs.resetThreadScheduler(true);
}

TEST_CASE("filereader-dD2e", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string model_file = test_name + ".mps";
  FILE* file = fopen(model_file.c_str(), "w");
  fprintf(
      file, "%s",
      "NAME          D-Scientific\nROWS\n N  COST\nCOLUMNS\n    C1        COST "
      "        -1.0\n    C2        COST         -2.0\nBOUNDS\n UP BOUNDS    C1 "
      "         1.0D3\n UP BOUNDS    C2          1.0d3\nENDATA\n");
  fclose(file);
  // dD2e.mps is min -x1 - 2x2 with upper bounds 1.0D3 and 1.0d3
  //
  // If read correctly, the optimal objective value is -3000
  double objective_value;
  const double optimal_objective_value = -3000;
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);

  REQUIRE(highs.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  objective_value = highs.getInfo().objective_function_value;
  REQUIRE(objective_value == optimal_objective_value);

  std::remove(model_file.c_str());

  highs.resetThreadScheduler(true);
}

// TEST_CASE("filereader-comment", "[highs_filereader]") {
//   // Check that comments - either whole line with * in first column,
//   // or rest of line following */$ are handled correctly
//   const double optimal_objective_value = -4;
//   std::string model_file =
//       std::string(HIGHS_DIR) + "/check/instances/comment.mps";
//   Highs highs;
//   highs.setOptionValue("output_flag", dev_run);
//   REQUIRE(highs.readModel(model_file) == HighsStatus::kOk);
//   REQUIRE(highs.run() == HighsStatus::kOk);
//   double objective_value = highs.getInfo().objective_function_value;
//   REQUIRE(objective_value == optimal_objective_value);
// }

TEST_CASE("writeLocalModel", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string write_model_file = test_name + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  HighsModel model;
  HighsLp& lp = model.lp_;

  lp.num_col_ = 2;
  lp.num_row_ = 3;
  lp.col_cost_ = {8, 10};
  lp.row_lower_ = {7, 12, 6};
  lp.row_upper_ = {inf, inf, inf};
  lp.a_matrix_.start_ = {0, 3, 6};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {2, 3, 2, 2, 4, 1};

  if (dev_run) printf("\nModel with no column lower or upper bounds\n");
  REQUIRE(h.writeLocalModel(model, write_model_file) == HighsStatus::kError);
  lp.col_lower_ = {0, 0};

  if (dev_run) printf("\nModel with no column upper bounds\n");
  REQUIRE(h.writeLocalModel(model, write_model_file) == HighsStatus::kError);
  lp.col_upper_ = {inf, inf};

  // Model has no dimensions for a_matrix_, but these are set in
  // writeLocalModel.
  if (dev_run) printf("\nModel with no column or row names\n");
  REQUIRE(h.writeLocalModel(model, write_model_file) == HighsStatus::kOk);
  lp.col_names_ = {"C0", "C1"};
  lp.row_names_ = {"R0", "R1", "R2"};

  if (dev_run) printf("\nModel with column and row names\n");
  REQUIRE(h.writeLocalModel(model, write_model_file) == HighsStatus::kOk);

  // Introduce illegal start
  if (dev_run) printf("\nModel with start entry > num_nz\n");
  lp.a_matrix_.start_ = {0, 7, 6};
  REQUIRE(h.writeLocalModel(model, write_model_file) == HighsStatus::kError);

  // Introduce illegal start
  if (dev_run) printf("\nModel with start entry -1\n");
  lp.a_matrix_.start_ = {0, -1, 6};
  REQUIRE(h.writeLocalModel(model, write_model_file) == HighsStatus::kError);
  lp.a_matrix_.start_ = {0, 3, 6};

  // Introduce illegal index
  if (dev_run) printf("\nModel with index entry -1\n");
  lp.a_matrix_.index_ = {0, -1, 2, 0, 1, 2};
  REQUIRE(h.writeLocalModel(model, write_model_file) == HighsStatus::kError);

  // Introduce illegal index
  if (dev_run) printf("\nModel with index entry 3 >= num_row\n");
  lp.a_matrix_.index_ = {0, 1, 3, 0, 1, 2};
  REQUIRE(h.writeLocalModel(model, write_model_file) == HighsStatus::kError);

  std::remove(write_model_file.c_str());
}

TEST_CASE("write-MI-bound-model", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string write_model_file = test_name + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.addCol(1, -kHighsInf, 1, 0, nullptr, nullptr);
  h.changeColIntegrality(0, HighsVarType::kInteger);
  h.passColName(0, "x");
  std::vector<HighsInt> index = {0};
  std::vector<double> value = {1};
  h.addRow(-10, kHighsInf, 1, index.data(), value.data());
  h.passRowName(0, "r");
  h.run();
  double required_objective_value = h.getInfo().objective_function_value;
  // writeModel must ensure that there is a line
  //
  // MI BOUND x
  h.writeModel(write_model_file);
  h.readModel(write_model_file);
  h.run();
  REQUIRE(required_objective_value == h.getInfo().objective_function_value);
  std::remove(write_model_file.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("mps-warnings", "[highs_filereader]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/warnings.mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  HighsStatus return_status = h.readModel(model_file);
  REQUIRE(return_status == HighsStatus::kWarning);
}

TEST_CASE("mps-silly-names", "[highs_filereader]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/silly-names.mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  HighsStatus return_status = h.readModel(model_file);
  REQUIRE(return_status == HighsStatus::kOk);
}

TEST_CASE("handle-blank-space-names", "[highs_filereader]") {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {8, 10};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {inf, inf};
  lp.row_lower_ = {7, 12};
  lp.row_upper_ = {inf, inf};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 2, 2, 4};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  h.run();
  // Names will be created when writing the solution
  REQUIRE(h.writeSolution("", 1) == HighsStatus::kWarning);
  REQUIRE(h.writeModel("") == HighsStatus::kOk);

  lp.col_names_ = {"Column", "Column"};
  lp.row_names_ = {"Row0", "Row1"};
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  REQUIRE(h.writeModel("") == HighsStatus::kWarning);

  lp.col_names_ = {"Column0", ""};
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  h.run();
  REQUIRE(h.writeSolution("", kSolutionStyleOldRaw) == HighsStatus::kWarning);
  REQUIRE(h.writeModel("") == HighsStatus::kOk);

  std::vector<HighsInt> index = {0, 1};
  std::vector<double> value = {2, 3};
  REQUIRE(h.addRow(5, inf, 2, index.data(), value.data()) == HighsStatus::kOk);
  h.run();
  REQUIRE(h.writeBasis("") == HighsStatus::kWarning);
  REQUIRE(h.writeSolution("", kSolutionStylePretty) == HighsStatus::kOk);
  REQUIRE(h.writeModel("") == HighsStatus::kOk);

  lp.row_names_[1] = "Row 1";
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  h.run();
  REQUIRE(h.writeSolution("", 1) == HighsStatus::kWarning);
  REQUIRE(h.writeModel("") == HighsStatus::kOk);

  h.resetThreadScheduler(true);
}

TEST_CASE("read-highs-lp-file0", "[highs_filereader]") {
  // Identified when fixing #2463 that LP file reader cannot handle
  // case where row names are numeric constants
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string model_file_name0 = test_name + "-0.lp";
  const std::string model_file_name1 = test_name + "-1.lp";
  HighsLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 3;
  lp.col_cost_ = {8};
  lp.col_lower_ = {0};
  lp.col_upper_ = {inf};
  lp.row_lower_ = {-21, 31, 43};
  lp.row_upper_ = {inf, inf, inf};
  lp.a_matrix_.start_ = {0, 3};
  lp.a_matrix_.index_ = {0, 1, 2};
  lp.a_matrix_.value_ = {2, -3, 7};
  lp.col_names_ = {"col"};
  lp.row_names_ = {"row", "55", "9.9"};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  // Create a .lp file for this model - that has numeric constants as
  // row names
  REQUIRE(h.writeModel(model_file_name0) == HighsStatus::kOk);
  // Make sure that the .lp file for this model can be read OK
  REQUIRE(h.readModel(model_file_name0) == HighsStatus::kOk);
  REQUIRE(h.writeModel(model_file_name1) == HighsStatus::kOk);

  std::remove(model_file_name0.c_str());
  std::remove(model_file_name1.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("read-highs-lp-file1", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename;
  filename = std::string(HIGHS_DIR) + "/check/instances/rgn.mps";
  std::string model_file_name = test_name + ".lp";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);
  REQUIRE(h.writeModel(model_file_name) == HighsStatus::kOk);
  REQUIRE(h.readModel(model_file_name) == HighsStatus::kOk);

  std::remove(model_file_name.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("lp-duplicate-variable", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string lp_file = test_name + ".lp";
  FILE* file = fopen(lp_file.c_str(), "w");
  std::string file_content =
      "Minimize\n obj: 2 x + y + z\nSubject To\nr0: 2 x + y - x + 0 z >= "
      "2\nr1: y + x - y >= 1\nEnd\n";
  if (dev_run) printf("Using .lp file\n%s", file_content.c_str());
  fprintf(file, "%s", file_content.c_str());
  fclose(file);
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(lp_file) == HighsStatus::kWarning);

  std::remove(lp_file.c_str());
}

inline double getWallTime() {
  using namespace std::chrono;
  return duration_cast<duration<double> >(
             std::chrono::high_resolution_clock::now().time_since_epoch())
      .count();
}

TEST_CASE("efficient-add-row", "[highs_filereader]") {
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/adlittle.mps";
  //    "/srv/mps_da/neos.mps.gz";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);
  HighsLp lp = h.getLp();
  h.passModel(lp.num_col_, 0, 0, 0, 0, 0, 0, 0.0, lp.col_cost_.data(),
              lp.col_lower_.data(), lp.col_upper_.data(), nullptr, nullptr,
              nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
  lp.a_matrix_.ensureRowwise();
  double tt = 0;
  if (dev_run) tt = -getWallTime();
  for (HighsInt iRow = 0; iRow < lp.num_row_; iRow++) {
    HighsInt iEl = lp.a_matrix_.start_[iRow];
    h.addRow(lp.row_lower_[iRow], lp.row_upper_[iRow],
             lp.a_matrix_.start_[iRow + 1] - iEl, &lp.a_matrix_.index_[iEl],
             &lp.a_matrix_.value_[iEl]);
  }
  if (dev_run) {
    tt += getWallTime();
    printf("Added %d rows individually in %.2gs\n", int(lp.num_row_), tt);
  }

  REQUIRE(h.deleteRows(0, lp.num_row_ - 1) == HighsStatus::kOk);
  REQUIRE(h.getLp().num_row_ == 0);

  if (dev_run) tt = -getWallTime();
  h.addRows(lp.num_row_, lp.row_lower_.data(), lp.row_upper_.data(),
            lp.a_matrix_.start_[lp.num_row_], lp.a_matrix_.start_.data(),
            lp.a_matrix_.index_.data(), lp.a_matrix_.value_.data());
  if (dev_run) {
    tt += getWallTime();
    printf("Added %d rows together     in %.2gs\n", int(lp.num_row_), tt);
  }
}

TEST_CASE("matrix-hessian-image", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename;
  filename = std::string(HIGHS_DIR) + "/check/instances/primal1.mps";

  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("write_matrix_image", true);
  h.setOptionValue("write_hessian_image", true);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);

  std::string matrix_image_filename = test_name + "_matrix";
  std::string hessian_image_filename = test_name + "_hessian";

  REQUIRE(h.matrixImage(matrix_image_filename, hessian_image_filename) ==
          HighsStatus::kOk);

  std::string matrix_image_filename_and_extension =
      matrix_image_filename + ".pbm";
  std::string hessian_image_filename_and_extension =
      hessian_image_filename + ".pbm";
  std::remove(matrix_image_filename_and_extension.c_str());
  std::remove(hessian_image_filename_and_extension.c_str());
  std::remove("LpMatrix.pbm");
  std::remove("Hessian.pbm");
}

TEST_CASE("lp-file-format-corrupt-files", "[highs_filereader]") {
  const std::string filename = "lp-file-format-corrupt-files.lp";
  const std::vector<std::string> bad_models = {
      // Terms after the first in an expression must be separated by a sign
      "min\n obj: x y\nst\n c: x + y >= 1\nend\n",
      "min\n obj: x + y\nst\n c: x + y >= 1 + 1\nend\n",
      "min\n obj: x + y\nst\n c: x y >= 1\nend\n",
      "min\n obj: 2 3 x\nst\n c: x >= 1\nend\n",
      "min\n obj: x 3\nst\n c: x >= 1\nend\n",
      "min\n obj: x [ x^2 ] / 2\nst\n c: x >= 1\nend\n",
      "min\n obj: x + [ x^2 y^2 ] / 2\nst\n c: x + y >= 1\nend\n",
      "min\n obj: x + [ x^2 2 x * y ] / 2\nst\n c: x + y >= 1\nend\n",
      // Tokens before the first section keyword
      "x + y\nmin\n obj: x + y\nst\n c: x + y >= 1\nend\n",
      "comment\nmin\nend",
  };
  for (const std::string& model : bad_models) {
    FILE* file = fopen(filename.c_str(), "w");
    fprintf(file, "%s", model.c_str());
    fclose(file);
    Highs highs;
    highs.setOptionValue("output_flag", dev_run);
    REQUIRE(highs.readModel(filename) == HighsStatus::kError);
  }
  const std::vector<std::string> good_models = {
      "min\n obj: x + y\nst\n c: x + y >= 1\nend\n",
      "min\n obj: - x - 2 y + 3\nst\n c: x\n + y >= 1\nend\n",
      "min\n obj: 2 + 3 x\nst\n c: x >= 1\nend\n",
      "min\n obj: x + [ x^2 + 2 x * y + y^2 ] / 2\nst\n c: x + y >= 1\nend\n",
      "min\n obj: [ x^2 ] / 2 + x\nst\n c: x >= 1\n x + y >= 2\nend\n",
      "\\ comment\nmin\n obj: x + y\nst\n c: x + y >= 1\nend\n",
      "\\ comment",
  };
  for (const std::string& model : good_models) {
    FILE* file = fopen(filename.c_str(), "w");
    fprintf(file, "%s", model.c_str());
    fclose(file);
    Highs highs;
    highs.setOptionValue("output_flag", dev_run);
    REQUIRE(highs.readModel(filename) == HighsStatus::kOk);
  }
  std::remove(filename.c_str());
}

TEST_CASE("filereader-lp-cannot-open-file", "[highs_filereader]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  std::string filename;
  filename = std::string(HIGHS_DIR) + "/NONEXISTENT/FILEPATH/model.lp";
  HighsStatus status = highs.writeModel(filename);
  REQUIRE(status == HighsStatus::kError);
}

TEST_CASE("filereader-mps-cannot-open-file", "[highs_filereader]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  std::string filename;
  filename = std::string(HIGHS_DIR) + "/NONEXISTENT/FILEPATH/model.mps";
  HighsStatus status = highs.writeModel(filename);
  REQUIRE(status == HighsStatus::kError);
}

TEST_CASE("write-semicontinuous-variable", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename = test_name + ".lp";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsModel model;
  HighsLp& lp = model.lp_;
  lp.num_col_ = 1;
  lp.num_row_ = 0;
  lp.col_cost_ = {1};
  lp.col_lower_ = {3};
  lp.col_upper_ = {5};
  lp.integrality_ = {HighsVarType::kSemiContinuous};
  lp.col_names_ = {"x"};
  highs.passModel(model);
  highs.writeModel(filename);
  Highs highs2;
  highs2.setOptionValue("output_flag", dev_run);
  REQUIRE(highs2.readModel(filename) == HighsStatus::kOk);
  HighsModel model2 = highs2.getModel();
  REQUIRE(model2.lp_.col_lower_[0] == 3);
  REQUIRE(model2.lp_.col_upper_[0] == 5);
  REQUIRE(model2.lp_.integrality_[0] == HighsVarType::kSemiContinuous);
  std::remove(filename.c_str());
}

TEST_CASE("write-semiinteger-variable", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename = test_name + ".lp";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsModel model;
  HighsLp& lp = model.lp_;
  lp.num_col_ = 1;
  lp.num_row_ = 0;
  lp.col_cost_ = {1};
  lp.col_lower_ = {3};
  lp.col_upper_ = {5};
  lp.integrality_ = {HighsVarType::kSemiInteger};
  lp.col_names_ = {"x"};
  highs.passModel(model);
  highs.writeModel(filename);
  Highs highs2;
  highs2.setOptionValue("output_flag", dev_run);
  REQUIRE(highs2.readModel(filename) == HighsStatus::kOk);
  HighsModel model2 = highs2.getModel();
  REQUIRE(model2.lp_.col_lower_[0] == 3);
  REQUIRE(model2.lp_.col_upper_[0] == 5);
  REQUIRE(model2.lp_.integrality_[0] == HighsVarType::kSemiInteger);
  std::remove(filename.c_str());
}

TEST_CASE("issue-3457", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename = test_name + ".lp";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 0;
  lp.col_cost_ = {1};
  lp.col_lower_ = {2};
  lp.col_upper_ = {2};
  lp.col_names_ = {"x"};
  lp.integrality_ = {HighsVarType::kInteger};
  highs.passModel(lp);
  // Row names are trivially absent, but not needed, so make sure that
  // an unnecessary warning isn't issued
  REQUIRE(highs.writeModel(filename) == HighsStatus::kOk);
  std::remove(filename.c_str());
}

TEST_CASE("issue-3649", "[highs_filereader]") {
#include "io/Filereader.h"
  // Ensures that extractModelName doesn't throw an exception (#3649)
  REQUIRE(extractModelName("gz") == "gz");
  REQUIRE(extractModelName(".gz") == "");
  REQUIRE(extractModelName("..gz") == "");
  REQUIRE(extractModelName("mps.gz") == "mps");
  REQUIRE(extractModelName("a.mps.gz") == "a");
  REQUIRE(extractModelName("a.mps") == "a");
}

TEST_CASE("issue-3650", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename = test_name + ".mps";

  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("log_dev_level", 1);
  FILE* file;

  if (dev_run) highsPrintStringAsHeading("Empty file");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("No keyword after NAME");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run)
    highsPrintStringAsHeading("No NAME then illegal one-line OBJSENSE");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "OBJSENSE MX\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Illegal one-line OBJSENSE");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nOBJSENSE MX\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Unfinished OBJSENSE");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nOBJSENSE\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("No keyword after OBJSENSE");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nOBJSENSE\n  MAX\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("No keyword after ROWS");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n N  COST\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("No keyword after COLUMNS");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n N  COST\nCOLUMNS\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("No keyword after RHS");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n N  COST\nCOLUMNS\nRHS\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("No keyword after BOUNDS");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n N  COST\nCOLUMNS\nBOUNDS\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("No keyword after RANGES");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n N  COST\nCOLUMNS\nRANGES\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("No keyword after QUADOBJ");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n N  COST\nCOLUMNS\nQUADOBJ\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("No keyword after CSECTION");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N  COST\nCOLUMNS\nCSECTION CONE 1.0 QUAD\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("No keyword after SOS");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n N  COST\nCOLUMNS\nSOS\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Free format file has no objective");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n G  R1\nCOLUMNS\n C1 R1 -1.0\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);

  h.setOptionValue("mps_parser_type_free", false);

  if (dev_run)
    highsPrintStringAsHeading("Fixed format file has no objective or ENDATA");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n G  R1\nCOLUMNS\n    C1        R1           -1.0\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Fixed format file has no objective");
  file = fopen(filename.c_str(), "w");
  fprintf(
      file, "%s",
      "NAME\nROWS\n G  R1\nCOLUMNS\n    C1        R1           -1.0\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);

  if (dev_run) highsPrintStringAsHeading("Fixed format file ends in ROWS");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Fixed format file ends in COLUMNS");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\nCOLUMNS\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Blank line in fixed format file");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n \n\n G  R1\nCOLUMNS\n\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  std::remove(filename.c_str());
}

TEST_CASE("word-is-finite-double", "[highs_filereader]") {
  auto testWord = [&](std::string word, HighsInt require_status) {
    double value;
    HighsInt status = wordIsFiniteDouble(word, value);
    if (dev_run)
      printf("Word %-12s maps to %11.4g with status %d\n", word.c_str(), value,
             int(status));
    REQUIRE(status == require_status);
  };
  testWord("3.142", 0);
  testWord("3.142e2", 0);
  testWord("3.142E2", 0);
  testWord(" 3.142E2", 0);
  testWord("3.142E2 ", 0);
  testWord("-3.142E-2", 0);
  testWord("-3.142E-02", 0);
  testWord("-3.142E+02", 0);
  testWord("3.142E2_1", kDoubleStatusIllegal);
  testWord("3.142d2", kDoubleStatusFinite);
  testWord(" 3.142d2", kDoubleStatusFinite);
  testWord("3.142d2 ", kDoubleStatusFinite);
  testWord("3.142d2_1", kDoubleStatusIllegal);
  testWord("3.142d2_a", kDoubleStatusIllegal);
  testWord("3.142D2", kDoubleStatusFinite);
  testWord("Inf", kDoubleStatusInfinite);
  testWord("Infinity", kDoubleStatusInfinite);
  testWord("infty", kDoubleStatusIllegal);
  testWord("nan", kDoubleStatusNan);
  testWord("NaN", kDoubleStatusNan);
  testWord("NaNaN", kDoubleStatusIllegal);
  testWord("abc", kDoubleStatusIllegal);
}

TEST_CASE("issue-3657", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename = test_name + ".mps";

  FILE* file;
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n C1 R1 abc\nRHS\nENDATA\n");
  fclose(file);

  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  std::remove(filename.c_str());
}

TEST_CASE("issue-3658", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename = test_name + ".mps";

  FILE* file;
  Highs h;
  h.setOptionValue("output_flag", dev_run);

  if (dev_run)
    highsPrintStringAsHeading(
        "Extra data in ROWS line: interpreted as name with spaces, but file is "
        "free format so fixed format reader fails: error");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ L R0\n G R1\n G R2\nCOLUMNS\n C1 R1 1 R2 "
          "2\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run)
    highsPrintStringAsHeading(
        "Extra data in ROWS line: interpreted as name \"OBJECTIVE_ROW L R0\" "
        "with spaces of length greater than 8: error");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJECTIVE_ROW L R0\n G R1\n G R2\nCOLUMNS\n C1 R1 1 "
          "R2 2\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Extra data in COLUMNS line: error");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\n G R2\nCOLUMNS\n C1 R1 1 R2 2 R1 "
          "3\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Short names in COLUMNS line: OK");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R\n G S\nCOLUMNS\n C R 1 S 2\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);

  if (dev_run) highsPrintStringAsHeading("No objective name: OK");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s", "NAME\nROWS\n G R\n G S\nCOLUMNS\n C R 1 S 2\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);

  if (dev_run) highsPrintStringAsHeading("Extra data in RHS line: error");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R\n G S\nCOLUMNS\n C R 1 S 2\n D R 2 S "
          "1\nRHS\n RHS1 OBJ 1 R 1 S 1\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Extra data in RANGES line: error");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R\n G S\nCOLUMNS\n C R 1 S 2\n D R 2 S "
          "1\nRANGES\n RANGES1 R 1 S 1 R 2\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Extra data in BOUNDS line: error");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R\n G S\nCOLUMNS\n C R 1 S 2\n D R 2 S "
          "1\nBOUNDS\n UP C 1 D 1\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Extra data in Hessian line: error");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R\n G S\nCOLUMNS\n C R 1 S 2\n D R 2 S "
          "1\nQSECTION "
          "OBJ\n C C 1 D 1 D 2\nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kError);

  if (dev_run) highsPrintStringAsHeading("Extra space in Hessian line: OK");
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R\n G S\nCOLUMNS\n C R 1 S 2\n D R 2 S "
          "1\nQSECTION "
          "OBJ\n C C 1 D 1 \nENDATA\n");
  fclose(file);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);

  std::remove(filename.c_str());
}

TEST_CASE("issue-3659", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename = test_name + ".mps";

  FILE* file;
  file = fopen(filename.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n N FREE1\n G R1\nCOLUMNS\n C1 R1 1\nRHS\n RHS1 "
          "FREE1 5\nENDATA\n");
  fclose(file);

  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);

  REQUIRE(h.getLp().offset_ == 0);
  std::remove(filename.c_str());
}

TEST_CASE("issue-3627", "[highs_filereader]") {
  // An empty column with zero cost must be written inside/outside the
  // MPS integer markers according to its own type
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename = test_name + ".mps";
  const double inf = kHighsInf;
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 0, 1, 0};
  lp.col_lower_ = {0, 0.25, 0, -inf};
  lp.col_upper_ = {10, 0.75, 10, inf};
  lp.row_lower_ = {1};
  lp.row_upper_ = {inf};
  lp.a_matrix_.start_ = {0, 1, 1, 2, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  lp.col_names_ = {"x", "y", "w", "z"};
  lp.row_names_ = {"r0"};
  // Empty zero-cost columns: y continuous after integer x, and z free
  // integer after continuous w. The fractional bounds on y make the
  // model infeasible if y is misread as integer
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kInteger};
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  REQUIRE(h.writeModel(filename) == HighsStatus::kOk);
  REQUIRE(h.readModel(filename) == HighsStatus::kOk);
  REQUIRE(h.getLp().integrality_ == lp.integrality_);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(h.getInfo().objective_function_value == 1);
  std::remove(filename.c_str());
}

TEST_CASE("issue-3878", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string mps_file = test_name + ".mps";
  FILE* file = fopen(mps_file.c_str(), "w");
  fprintf(file, "%s",
          "NAME\nROWS\n N OBJ\n G R1\nCOLUMNS\n x OBJ 1\n x R1 1\n y R1 "
          "1\nRHS\n RHS R1 3000000001\nBOUNDS\n LI BND x 3000000000\n UI BND x "
          "3000000001\n UI BND y 1e30\nENDATA\n");
  fclose(file);
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  if (dev_run) highsPrintStringAsHeading("Read original MPS");
  REQUIRE(h.readModel(mps_file) == HighsStatus::kOk);
  if (dev_run) highsPrintStringAsHeading("Write MPS");
  REQUIRE(h.writeModel(mps_file) == HighsStatus::kOk);
  if (dev_run) highsPrintStringAsHeading("Read written MPS");
  REQUIRE(h.readModel(mps_file) == HighsStatus::kOk);

  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(h.getInfo().objective_function_value == 3000000000);
  std::remove(mps_file.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-3922", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string mps_file = test_name + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);

  h.addVar(0, kHighsInf);
  h.addVar(0, kHighsInf);
  h.passColName(0, "x");
  h.passColName(1, "y");
  h.changeColCost(1, 1.0);

  HighsHessian hessian;
  hessian.dim_ = 2;
  hessian.start_ = {0, 1, 1};
  hessian.index_ = {0};
  hessian.value_ = {2};

  h.passHessian(hessian);
  h.writeModel(mps_file);
  REQUIRE(h.readModel(mps_file) == HighsStatus::kOk);

  std::remove(mps_file.c_str());

  h.resetThreadScheduler(true);
}

TEST_CASE("issue-4059", "[highs_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string mps_file = test_name + ".mps";
  FILE* file = fopen(mps_file.c_str(), "w");
  fprintf(file, "%s",
          "NAME cleared-names\nROWS\n N obj\n G demand\nCOLUMNS\n C1 obj 1 "
          "demand 1\n C2 obj 1 demand 1\n C1 obj 1 demand 1\nRHS\n RHS demand "
          "1\nBOUNDS\n LO BND C2 5\n UP BND C2 3\nENDATA\n");
  fclose(file);
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(mps_file) == HighsStatus::kWarning);

  std::remove(mps_file.c_str());
}
