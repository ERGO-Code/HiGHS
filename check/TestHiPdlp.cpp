#include <chrono>
#include <cmath>

#include "HCheckConfig.h"
#include "HConfig.h"
#include "Highs.h"
#include "SpecialLps.h"
#include "catch.hpp"

#ifdef CUPDLP_GPU
#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <cusparse.h>
#endif

#ifdef HIPDLP_METAL
#include <limits>
#include <thread>
#include <vector>

#include "pdlp/hipdlp/metal/metal_runtime.h"
#endif

const bool dev_run = false;
const double kkt_tolerance = 1e-4;

TEST_CASE("hi-pdlp", "[hipdlp]") {
  std::string model = "afiro";
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) != HighsStatus::kError);
  h.setOptionValue("solver", kHiPdlpString);
  h.setOptionValue("kkt_tolerance", kkt_tolerance);
  HighsStatus run_status = h.run();
  REQUIRE(run_status == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);

  const bool cupdlp_test = true;
  if (cupdlp_test) {
    h.clearSolver();
    h.setOptionValue("solver", kPdlpString);
    run_status = h.run();
    REQUIRE(run_status == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  }
  h.resetThreadScheduler(true);
}

TEST_CASE("hi-pdlp-feasibility-tolerances", "[hipdlp]") {
  // With a loose objective gap tolerance, tightening the primal and
  // dual feasibility tolerances must make PDLP iterate for longer: they
  // are used in its termination test, as well as in HiGHS's KKT check
  std::string model = "afiro";
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  const double loose_tolerance = 1e-2;
  const double tight_tolerance = 1e-6;
  for (const std::string& solver : {kHiPdlpString, kPdlpString}) {
    HighsInt iteration_count[2];
    for (HighsInt k = 0; k < 2; k++) {
      const double feasibility_tolerance =
          k == 0 ? loose_tolerance : tight_tolerance;
      Highs h;
      h.setOptionValue("output_flag", dev_run);
      REQUIRE(h.readModel(model_file) != HighsStatus::kError);
      h.setOptionValue("solver", solver);
      h.setOptionValue("presolve", kHighsOffString);
      REQUIRE(h.setOptionValue("optimality_tolerance", loose_tolerance) ==
              HighsStatus::kOk);
      h.setOptionValue("primal_feasibility_tolerance", feasibility_tolerance);
      h.setOptionValue("dual_feasibility_tolerance", feasibility_tolerance);
      h.setOptionValue("primal_residual_tolerance", loose_tolerance);
      h.setOptionValue("dual_residual_tolerance", loose_tolerance);
      h.setOptionValue("optimality_tolerance", loose_tolerance);
      REQUIRE(h.run() != HighsStatus::kError);
      iteration_count[k] = h.getInfo().pdlp_iteration_count;
      if (dev_run)
        printf("%s: feasibility tolerance %g needs %d iterations\n",
               solver.c_str(), feasibility_tolerance, int(iteration_count[k]));
      h.resetThreadScheduler(true);
    }
    REQUIRE(iteration_count[1] > iteration_count[0]);
  }
}

TEST_CASE("hi-pdlp-highs-kkt-check", "[hipdlp]") {
  std::string model = "afiro";
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  const double optimality_tolerance = 1e-10;
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("presolve", kHighsOffString);
  REQUIRE(h.readModel(model_file) != HighsStatus::kError);
  h.setOptionValue("solver", kHiPdlpString);
  h.setOptionValue("optimality_tolerance", optimality_tolerance);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  // HiGHS accepts a relative violation of the tolerance of up to 100
  const double max_allowed_relative_violation = 1e2;
  REQUIRE(h.getInfo().primal_dual_objective_error <=
          max_allowed_relative_violation * optimality_tolerance);
  h.resetThreadScheduler(true);
}

TEST_CASE("hi-pdlp-maximize", "[hipdlp]") {
  const std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/3459.mps";

  // Reference: minimize with simplex
  Highs ref;
  ref.setOptionValue("output_flag", dev_run);
  REQUIRE(ref.readModel(model_file) != HighsStatus::kError);
  ref.setOptionValue("solver", kSimplexString);
  ref.setOptionValue("presolve", kHighsOffString);
  REQUIRE(ref.run() == HighsStatus::kOk);
  const double min_objective = ref.getInfo().objective_function_value;

  // Negate all costs and maximize: the optimal objective is -min_objective
  HighsLp lp = ref.getLp();
  for (double& cost : lp.col_cost_) cost = -cost;
  lp.sense_ = ObjSense::kMaximize;

  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  h.setOptionValue("solver", kHiPdlpString);
  h.setOptionValue("presolve", kHighsOffString);
  h.setOptionValue("kkt_tolerance", kkt_tolerance);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(std::fabs(h.getInfo().objective_function_value + min_objective) <
          1e-3 * (1.0 + std::fabs(min_objective)));

  // The objective offset must also be reported on the original (maximize)
  // scale
  const double offset = 5.0;
  lp.offset_ = offset;
  h.clearSolver();
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(std::fabs(h.getInfo().objective_function_value -
                    (-min_objective + offset)) <
          1e-3 * (1.0 + std::fabs(min_objective)));

  h.resetThreadScheduler(true);
}

TEST_CASE("hi-pdlp-free-rows", "[hipdlp]") {
  // min x0 + 2 x1 + 3 x2
  // row 0:  x0 + x1       >= 1
  // row 1:  free (x0 - x2)
  // row 2:  x1 + x2       >= 2
  // row 3:  x0 + x1 + x2  =  4
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 4;
  lp.col_cost_ = {1.0, 2.0, 3.0};
  lp.col_lower_ = {0.0, 0.0, 0.0};
  lp.col_upper_ = {kHighsInf, kHighsInf, kHighsInf};
  lp.row_lower_ = {1.0, -kHighsInf, 2.0, 4.0};
  lp.row_upper_ = {kHighsInf, kHighsInf, kHighsInf, 4.0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 3, 6, 9};
  lp.a_matrix_.index_ = {0, 1, 3, 0, 2, 3, 1, 2, 3};
  lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1, -1, 1, 1};

  for (const ObjSense sense : {ObjSense::kMinimize, ObjSense::kMaximize}) {
    lp.sense_ = sense;

    Highs ref;
    ref.setOptionValue("output_flag", dev_run);
    REQUIRE(ref.passModel(lp) == HighsStatus::kOk);
    ref.setOptionValue("solver", kSimplexString);
    ref.setOptionValue("presolve", kHighsOffString);
    REQUIRE(ref.run() == HighsStatus::kOk);
    const double ref_objective = ref.getInfo().objective_function_value;

    Highs h;
    h.setOptionValue("output_flag", dev_run);
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    h.setOptionValue("solver", kHiPdlpString);
    h.setOptionValue("presolve", kHighsOffString);
    h.setOptionValue("kkt_tolerance", kkt_tolerance);
    REQUIRE(h.run() == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(std::fabs(h.getInfo().objective_function_value - ref_objective) <
            1e-3 * (1.0 + std::fabs(ref_objective)));

    const HighsSolution& solution = h.getSolution();
    REQUIRE(solution.row_dual.size() == 4);
    REQUIRE(solution.row_value.size() == 4);
    REQUIRE(solution.row_dual[1] == 0.0);  // free row
    h.resetThreadScheduler(true);
  }
}

TEST_CASE("hi-pdlp-all-free-rows", "[hipdlp]") {
  // min x0 + 2 x1
  // 0 <= x0 <= 3, 1 <= x1 <= 2
  // two free rows, so there are no constraints left after they are removed:
  // the optimum is x = (0, 1), objective 2
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {1.0, 2.0};
  lp.col_lower_ = {0.0, 1.0};
  lp.col_upper_ = {3.0, 2.0};
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {kHighsInf, kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1.0, 1.0, 1.0, -1.0};

  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  h.setOptionValue("solver", kHiPdlpString);
  h.setOptionValue("presolve", kHighsOffString);
  h.setOptionValue("kkt_tolerance", kkt_tolerance);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(std::fabs(h.getInfo().objective_function_value - 2.0) < 1e-3);

  const HighsSolution& solution = h.getSolution();
  REQUIRE(solution.row_dual.size() == 2);
  REQUIRE(solution.row_dual[0] == 0.0);
  REQUIRE(solution.row_dual[1] == 0.0);

  h.resetThreadScheduler(true);
}

#ifdef HIPDLP_METAL
// Whether the Metal backend has a GPU to run on: the Metal tests are skipped
// on a machine without one, such as a virtual machine
static bool metalDeviceAvailable() {
  int n_devices = 0;
  return metalGetDeviceCount(&n_devices) == metalSuccess && n_devices > 0;
}

// Checks y = A * v on the GPU against the product in double, for A in CSR
static void checkMetalSpmv(const HighsInt num_row, const HighsInt num_col,
                           const std::vector<HighsInt>& start,
                           const std::vector<HighsInt>& index,
                           const std::vector<double>& value,
                           const std::vector<double>& v) {
  const HighsInt num_nz = static_cast<HighsInt>(value.size());
  HighsInt* d_start = nullptr;
  HighsInt* d_index = nullptr;
  double* d_value = nullptr;
  double* d_v = nullptr;
  double* d_av = nullptr;
  REQUIRE(metalMalloc(&d_start, start.size() * sizeof(HighsInt)) ==
          metalSuccess);
  REQUIRE(metalMalloc(&d_index, index.size() * sizeof(HighsInt)) ==
          metalSuccess);
  REQUIRE(metalMalloc(&d_value, num_nz * sizeof(double)) == metalSuccess);
  REQUIRE(metalMalloc(&d_v, num_col * sizeof(double)) == metalSuccess);
  REQUIRE(metalMalloc(&d_av, num_row * sizeof(double)) == metalSuccess);
  metalMemcpy(d_start, start.data(), start.size() * sizeof(HighsInt),
              metalMemcpyHostToDevice);
  metalMemcpy(d_index, index.data(), index.size() * sizeof(HighsInt),
              metalMemcpyHostToDevice);
  metalMemcpyDf(d_value, value.data(), num_nz * sizeof(double),
                metalMemcpyHostToDevice, true);
  metalMemcpyDf(d_v, v.data(), num_col * sizeof(double),
                metalMemcpyHostToDevice, true);

  const metalIndexType_t index_type =
      sizeof(HighsInt) == 8 ? METAL_INDEX_64I : METAL_INDEX_32I;
  metalSparseHandle_t sparse = nullptr;
  metalSpMatDescr_t matrix = nullptr;
  metalDnVecDescr_t v_descr = nullptr;
  metalDnVecDescr_t av_descr = nullptr;
  REQUIRE(metalSparseCreate(&sparse) == METAL_STATUS_SUCCESS);
  REQUIRE(metalSparseCreateCsr(&matrix, num_row, num_col, num_nz, d_start,
                               d_index, d_value, index_type, index_type,
                               METAL_INDEX_BASE_ZERO,
                               METAL_R_64F) == METAL_STATUS_SUCCESS);
  REQUIRE(metalSparseCreateDnVec(&v_descr, num_col, d_v, METAL_R_64F) ==
          METAL_STATUS_SUCCESS);
  REQUIRE(metalSparseCreateDnVec(&av_descr, num_row, d_av, METAL_R_64F) ==
          METAL_STATUS_SUCCESS);
  const double one = 1.0;
  const double zero = 0.0;
  REQUIRE(metalSparseSpMV(sparse, METAL_OPERATION_NON_TRANSPOSE, &one, matrix,
                          v_descr, &zero, av_descr, METAL_R_64F,
                          METAL_SPMV_ALG_DEFAULT,
                          nullptr) == METAL_STATUS_SUCCESS);
  std::vector<double> av(num_row);
  REQUIRE(metalMemcpyDf(av.data(), d_av, num_row * sizeof(double),
                        metalMemcpyDeviceToHost, true) == metalSuccess);
  for (HighsInt i = 0; i < num_row; i++) {
    double reference = 0.0;
    for (HighsInt k = start[i]; k < start[i + 1]; k++)
      reference += value[k] * v[index[k]];
    REQUIRE(std::fabs(av[i] - reference) <= 1e-14 * std::fabs(reference));
  }

  metalSparseDestroyDnVec(v_descr);
  metalSparseDestroyDnVec(av_descr);
  metalSparseDestroySpMat(matrix);
  metalSparseDestroy(sparse);
  for (void* p : {(void*)d_start, (void*)d_index, (void*)d_value, (void*)d_v,
                  (void*)d_av})
    REQUIRE(metalFree(p) == metalSuccess);
}

// The Metal kernels compute with float-float numbers (about 48 bits) on
// IEEE doubles: check the conversions in both directions, including the
// special values, and the BLAS and SpMV operations, against double results
// Device vectors hold float-floats, so double copies convert (metalMemcpyDf
// with df64 = true), as gpuMemcpy does
TEST_CASE("hi-pdlp-metal-arithmetic", "[hipdlp]") {
  if (!metalDeviceAvailable()) return;
  const double inf = std::numeric_limits<double>::infinity();
  const std::vector<double> x = {0.0,   -0.0,  1.0 / 3.0, -2.5e-7, 3.0e15,
                                 1e-20, -7.25, inf,       -inf,    1234.5};
  const int n = static_cast<int>(x.size());
  const size_t bytes = n * sizeof(double);
  double* d_x = nullptr;
  double* d_y = nullptr;
  REQUIRE(metalMalloc(&d_x, bytes) == metalSuccess);
  REQUIRE(metalMalloc(&d_y, bytes) == metalSuccess);
  REQUIRE(metalMemcpyDf(d_x, x.data(), bytes, metalMemcpyHostToDevice, true) ==
          metalSuccess);
  metalBlasHandle_t blas = nullptr;
  REQUIRE(metalBlasCreate(&blas) == METAL_STATUS_SUCCESS);

  // Round trip: scaling by one only converts to float-float and back
  const double one = 1.0;
  REQUIRE(metalBlasDscal(blas, n, &one, d_x, 1) == METAL_STATUS_SUCCESS);
  std::vector<double> result(n);
  REQUIRE(metalMemcpyDf(result.data(), d_x, bytes, metalMemcpyDeviceToHost,
                        true) == metalSuccess);
  for (int i = 0; i < n; i++) {
    if (std::isinf(x[i])) {
      REQUIRE(result[i] == x[i]);
    } else {
      REQUIRE(std::fabs(result[i] - x[i]) <= 1e-14 * std::fabs(x[i]));
    }
  }

  // axpy and dot on the finite values
  const int n_finite = 7;
  const double alpha = 0.3;
  REQUIRE(metalMemcpyDf(d_y, x.data(), bytes, metalMemcpyHostToDevice, true) ==
          metalSuccess);
  REQUIRE(metalBlasDaxpy(blas, n_finite, &alpha, d_x, 1, d_y, 1) ==
          METAL_STATUS_SUCCESS);
  REQUIRE(metalMemcpyDf(result.data(), d_y, bytes, metalMemcpyDeviceToHost,
                        true) == metalSuccess);
  double dot_reference = 0.0;
  for (int i = 0; i < n_finite; i++) {
    const double y = alpha * x[i] + x[i];
    REQUIRE(std::fabs(result[i] - y) <= 1e-13 * std::fabs(y));
    dot_reference += x[i] * y;
  }
  double dot = 0.0;
  REQUIRE(metalBlasDdot(blas, n_finite, d_x, 1, d_y, 1, &dot) ==
          METAL_STATUS_SUCCESS);
  REQUIRE(std::fabs(dot - dot_reference) <= 1e-13 * std::fabs(dot_reference));

  // SpMV: rows of up to 32 nonzeros are multiplied by one thread each, longer
  // rows by a SIMD-group each. The second matrix mixes the two kinds.
  checkMetalSpmv(2, 3, {0, 2, 5}, {0, 2, 0, 1, 2},
                 {1.0 / 3.0, 2.0, -1.0, 4.0, 0.1}, {3.0, -0.5, 1.0 / 7.0});
  const HighsInt num_dense = 40;
  std::vector<HighsInt> mixed_index;
  std::vector<double> mixed_value;
  std::vector<double> mixed_v;
  for (HighsInt j = 0; j < num_dense; j++) {
    mixed_index.push_back(j);
    mixed_value.push_back(1.0 / (j + 3.0));
    mixed_v.push_back(j % 2 == 0 ? 1.0 / 7.0 : -2.5);
  }
  mixed_index.insert(mixed_index.end(), {1, 7});
  mixed_value.insert(mixed_value.end(), {-0.75, 1.0 / 9.0});
  checkMetalSpmv(2, num_dense, {0, num_dense, num_dense + 2}, mixed_index,
                 mixed_value, mixed_v);

  metalBlasDestroy(blas);
  REQUIRE(metalFree(d_x) == metalSuccess);
  REQUIRE(metalFree(d_y) == metalSuccess);
}

// The Metal backend has one context per process: HiPDLP solves in parallel
// threads take turns on it, and must each get their own result
TEST_CASE("hi-pdlp-metal-concurrent-solves", "[hipdlp]") {
  if (!metalDeviceAvailable()) return;
  // Models whose solves take long enough to overlap
  const std::vector<std::string> models = {"25fv47", "stair", "25fv47",
                                           "stair"};
  const size_t num_solve = models.size();
  std::vector<HighsStatus> run_status(num_solve);
  std::vector<HighsModelStatus> model_status(num_solve);
  std::vector<double> objective(num_solve);
  std::vector<std::thread> threads;
  for (size_t k = 0; k < num_solve; k++)
    threads.emplace_back([&, k] {
      Highs h;
      h.setOptionValue("output_flag", dev_run);
      h.readModel(std::string(HIGHS_DIR) + "/check/instances/" + models[k] +
                  ".mps");
      h.setOptionValue("solver", kHiPdlpString);
      h.setOptionValue("kkt_tolerance", kkt_tolerance);
      run_status[k] = h.run();
      model_status[k] = h.getModelStatus();
      objective[k] = h.getInfo().objective_function_value;
    });
  for (std::thread& thread : threads) thread.join();
  for (size_t k = 0; k < num_solve; k++) {
    REQUIRE(run_status[k] == HighsStatus::kOk);
    REQUIRE(model_status[k] == HighsModelStatus::kOptimal);
    // The solves of the same model are identical
    if (k >= 2) REQUIRE(objective[k] == objective[k - 2]);
  }
  Highs::resetThreadScheduler(true);
}
#endif
