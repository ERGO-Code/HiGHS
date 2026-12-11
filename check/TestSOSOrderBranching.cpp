// Introductory test for the experimental SOS1/SOS2 order-only branching
// (HIGHERS_EXPERIMENTAL_SOS_ORDER_BRANCHING). SOS sections in LP files are
// rejected as stock unless mip_experimental_sos_order_branching is on (the
// backdoor used here); with the option on, a model whose LP relaxation
// violates the set is solved to the SOS-constrained optimum.
#include <cstdio>
#include <fstream>
#include <string>

#include "catch.hpp"
#include "Highs.h"

namespace {
const char* kSos1Lp =
    "Maximize\n obj: x + y\nSubject To\n c1: x + y <= 1.5\nBounds\n x <= 1\n"
    " y <= 1\nSOS\n s1: S1 :: x : 1 y : 2\nEnd\n";
const char* kSos2Lp =
    "Maximize\n obj: x + z\nSubject To\n c1: x + y + z = 1\nBounds\n x <= 0.6\n"
    " y <= 0.6\n z <= 0.6\nSOS\n s2: S2 :: x : 1 y : 2 z : 3\nEnd\n";

HighsModelStatus solveLpText(const std::string& lp_text, const char* tmp_file,
                              Highs& highs, double& obj) {
  std::ofstream out(tmp_file);
  out << lp_text;
  out.close();
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("mip_experimental_sos_order_branching", true);
  HighsStatus status = highs.readModel(tmp_file);
  REQUIRE(status == HighsStatus::kOk);
  status = highs.run();
  REQUIRE(status == HighsStatus::kOk);
  obj = highs.getObjectiveValue();
  HighsModelStatus model_status = highs.getModelStatus();
  std::remove(tmp_file);
  return model_status;
}
}  // namespace

TEST_CASE("sos-order-branching", "[highs_sos]") {
  double obj = 0.0;
  {
    Highs highs;
    // SOS1 {x, y}: the LP optimum x = y = 0.75 is infeasible; the
    // SOS-constrained optimum is 1.
    REQUIRE(solveLpText(kSos1Lp, "sos1_test.lp", highs, obj) ==
            HighsModelStatus::kOptimal);
    REQUIRE(obj == Approx(1.0));
  }
  {
    Highs highs;
    // SOS2 {x, y, z}: only two adjacent members may be nonzero, so the
    // optimum is 0.6 (x = 0.6, y = 0.4, z = 0), not the LP value 1.2.
    REQUIRE(solveLpText(kSos2Lp, "sos2_test.lp", highs, obj) ==
            HighsModelStatus::kOptimal);
    REQUIRE(obj == Approx(0.6));
  }
  {
    Highs highs;
    // With the option off (the default) the reader rejects the SOS section,
    // exactly as stock.
    highs.setOptionValue("output_flag", false);
    std::ofstream out("sos1_test.lp");
    out << kSos1Lp;
    out.close();
    REQUIRE(highs.readModel("sos1_test.lp") == HighsStatus::kError);
    std::remove("sos1_test.lp");
  }
}
