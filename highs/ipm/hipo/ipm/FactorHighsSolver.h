#ifndef HIPO_FACTORHIGHS_SOLVER_H
#define HIPO_FACTORHIGHS_SOLVER_H

#include <algorithm>
#include <atomic>

#include "Control.h"
#include "Info.h"
#include "Iterate.h"
#include "IterationHistory.h"
#include "KktMatrix.h"
#include "LinearSolver.h"
#include "Model.h"
#include "ipm/hipo/auxiliary/IntConfig.h"
#include "ipm/hipo/factorhighs/FactorHighs.h"

namespace hipo {

class FactorHighsSolver : public LinearSolver {
  FHsolver FH_;
  FHsolver FH_analyse_NE_;

  KktMatrix& kkt_;
  const SolverControls& controls_;
  Info& info_;
  IterationHistory& history_;
  const Iterate& it_;
  const Logger& logger_;
  const Model& model_;
  Options& options_;
  const Control& control_;

  std::vector<double> as_buffer_;

  std::string ordering_AS_ = "none";
  std::string ordering_NE_ = "none";

  Int chooseNla();
  Int setNla();
  void setParallelBeforeSymbolic();
  void setParallelAfterSymbolic();
  void printParallel() const;
  void configureAnalyse(FHsolver& FH, FHsolver::StopCallback should_stop);
  Int chooseOrdering(const std::vector<Int>& rows, const std::vector<Int>& ptr,
                     const std::vector<Int>& signs, Symbolic& S,
                     std::string& ordering, const std::string& nla);
  Int analyseAS(Symbolic& S);
  Int analyseNE(Symbolic& S);
  void printAnalyseFailure(const char* message) const;
  bool NEoverLimit() const;
  bool orderingStopped(bool NE) const;
  Int factorise(const Int* rows, const Int* ptr, const double* vals);
  Int64 baseBytes() const;

 public:
  FactorHighsSolver(KktMatrix& kkt, Options& options, const Model& model,
                    const SolverControls& controls, Info& info, Iterate& it,
                    const Logger& logger, const Control& control);

  Int factorAS(const std::vector<double>& scaling) override;
  Int factorNE(const std::vector<double>& scaling) override;
  Int solveNE(const std::vector<double>& rhs,
              std::vector<double>& lhs) override;
  Int solveAS(const std::vector<double>& rhs_x,
              const std::vector<double>& rhs_y, std::vector<double>& lhs_x,
              std::vector<double>& lhs_y) override;
  Int setup() override;
  void checkMemory() override;
  void clear() override;
  double flops() const override;
  double spops() const override;
  double nz() const override;
  Int64 heldBytes() const override;
  void getReg(std::vector<double>& Rp, std::vector<double>& Rd) override;
  void getFactorInfo(FactorInfo& info) override;
  LinearSolverType type() const override { return kFactorHighsType; }
  bool canDropPivots() const override { return true; }
  void dropBadPivots() override { FH_.setDropBadPivots(true); }
};

}  // namespace hipo

#endif
