using System;
using System.Threading;

using Highs;

class TestCSharpCancellation
{
    static void Main()
    {
        interruptWithIncumbent();
        interruptWithoutIncumbent();
        interruptPdlp();
        interruptCuPDLPC();
    }

    static void interruptCuPDLPC()
    {
        using (var solver = new HighsLpSolver())
        using (var cancellation = new CancellationTokenSource())
        {
            passKnapsack(solver);
            require(solver.setBoolOptionValue("solve_relaxation", 1) == HighsStatus.kOk,
                "Could not set solve_relaxation.");
            require(solver.setStringOptionValue("solver", "pdlp") == HighsStatus.kOk,
                "Could not select cuPDLP-C.");
            cancellation.Cancel();
            require(solver.run(cancellation.Token) == HighsStatus.kOk, "Expected a finished solve.");
            require(solver.GetModelStatus() == HighsModelStatus.kOptimal, "Expected an optimal LP relaxation.");
            SolutionInfo info = solver.getInfo();
            require(info.PrimalSolutionStatus == HighsSolutionStatus.kFeasible, "Expected a feasible primal solution.");
            require(info.PdlpIterationCount > 0, "Expected cuPDLP-C to perform iterations.");
        }
    }

    static void interruptPdlp()
    {
        using (var solver = new HighsLpSolver())
        using (var cancellation = new CancellationTokenSource())
        {
            passKnapsack(solver);
            require(solver.setBoolOptionValue("solve_relaxation", 1) == HighsStatus.kOk,
                "Could not set solve_relaxation.");
            require(solver.setStringOptionValue("solver", "hipdlp") == HighsStatus.kOk,
                "Could not select HiPDLP.");
            cancellation.Cancel();
            require(solver.run(cancellation.Token) == HighsStatus.kWarning, "Expected a solve warning.");
            require(solver.GetModelStatus() == HighsModelStatus.kInterrupt, "Expected a user interrupt.");
        }
    }

    static void passKnapsack(HighsLpSolver solver)
    {
        // Maximize 2x + y subject to 2x + 2y <= 3, with x and y binary.
        HighsModel model = new HighsModel(
            new double[] { 2, 1 }, new double[] { 0, 0 }, new double[] { 1, 1 },
            new double[] { -solver.getInfinity() }, new double[] { 3 },
            new int[] { 0, 2 }, new int[] { 0, 1 }, new double[] { 2, 2 },
            new int[] { (int)HighsIntegrality.kInteger, (int)HighsIntegrality.kInteger },
            a_format: HighsMatrixFormat.kRowwise, sense: HighsObjectiveSense.kMaximize);

        require(solver.setBoolOptionValue("output_flag", 0) == HighsStatus.kOk,
            "Could not disable solver output.");
        require(solver.setStringOptionValue("presolve", "off") == HighsStatus.kOk,
            "Could not disable presolve.");
        require(solver.passMip(model) == HighsStatus.kOk, "Could not pass the MIP.");
    }

    static void interruptWithIncumbent()
    {
        using (var solver = new HighsLpSolver())
        using (var cancellation = new CancellationTokenSource())
        {
            passKnapsack(solver);
            HighsSolution start = new HighsSolution(new double[] { 0, 1 }, null, null, null);
            require(solver.setSolution(start) == HighsStatus.kOk, "Could not set the MIP start.");

            // Request interruption at the first native check, with the MIP start available.
            cancellation.Cancel();
            require(solver.run(cancellation.Token) == HighsStatus.kWarning, "Expected a solve warning.");
            require(solver.GetModelStatus() == HighsModelStatus.kInterrupt, "Expected a user interrupt.");
            require(solver.getInfo().PrimalSolutionStatus == HighsSolutionStatus.kFeasible,
                "Expected a feasible incumbent.");
            HighsSolution incumbent = solver.getSolution();
            require(incumbent.colvalue[0] == 0 && incumbent.colvalue[1] == 1,
                "Expected the MIP start as the incumbent.");
            require(solver.getObjectiveValue() == 1, "Expected the incumbent objective.");

            require(solver.run() == HighsStatus.kOk, "Could not solve again after interruption.");
            require(solver.GetModelStatus() == HighsModelStatus.kOptimal && solver.getObjectiveValue() == 2,
                "Expected the optimal solution on the next run.");
        }
    }

    static void interruptWithoutIncumbent()
    {
        using (var solver = new HighsLpSolver())
        using (var cancellation = new CancellationTokenSource())
        {
            passKnapsack(solver);
            cancellation.Cancel();
            require(solver.run(cancellation.Token) == HighsStatus.kWarning, "Expected a solve warning.");
            require(solver.GetModelStatus() == HighsModelStatus.kInterrupt, "Expected a user interrupt.");
            require(solver.getInfo().PrimalSolutionStatus == HighsSolutionStatus.kNone,
                "Expected no incumbent.");
        }
    }

    static void require(bool condition, string message)
    {
        if (!condition)
        {
            throw new InvalidOperationException(message);
        }
    }
}
