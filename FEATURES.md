Patch release v1.16.1 fixes:

## Code changes

- MIP presolve and solver bugs that could give a wrong "infeasible" or a suboptimal "optimal" result ([PR #3819](https://github.com/ERGO-Code/HiGHS/pull/3819), [PR #3714](https://github.com/ERGO-Code/HiGHS/pull/3714), [PR #3716](https://github.com/ERGO-Code/HiGHS/pull/3716), [PR #3772](https://github.com/ERGO-Code/HiGHS/pull/3772), [PR #3786](https://github.com/ERGO-Code/HiGHS/pull/3786), [PR #3734](https://github.com/ERGO-Code/HiGHS/pull/3734), [PR #3762](https://github.com/ERGO-Code/HiGHS/pull/3762)).
- `HighsCDouble` precision and platform consistency ([PR #3687](https://github.com/ERGO-Code/HiGHS/pull/3687), [PR #3739](https://github.com/ERGO-Code/HiGHS/pull/3739), [PR #3792](https://github.com/ERGO-Code/HiGHS/pull/3792)).
- Faster dominated columns, clique partitioning and root cut separation ([PR #3706](https://github.com/ERGO-Code/HiGHS/pull/3706), [PR #3640](https://github.com/ERGO-Code/HiGHS/pull/3640), [PR #3812](https://github.com/ERGO-Code/HiGHS/pull/3812)).
- New option `mip_find_analytic_centre` to skip the analytic centre calculation at the root node ([PR #3803](https://github.com/ERGO-Code/HiGHS/pull/3803), [PR #3827](https://github.com/ERGO-Code/HiGHS/pull/3827)) at the cost of not using centre-based variable fixing and the central rounding heuristic.
- The `objective_bound` option is now interpreted correctly for maximization LPs, and not used in the MIP solver ([PR #3733](https://github.com/ERGO-Code/HiGHS/pull/3733), [PR #3787](https://github.com/ERGO-Code/HiGHS/pull/3787)).
- The objective sense of the presolved model obtained using `Highs:presolve()` always has the same sense as the original model. ([PR #3814](https://github.com/ERGO-Code/HiGHS/pull/3814)).
- HiPO solves maximization QPs ([PR #3752](https://github.com/ERGO-Code/HiGHS/pull/3752)). Fixes have been made to its linear solver and the stand-alone C API ([PR #3744](https://github.com/ERGO-Code/HiGHS/pull/3744), [PR #3789](https://github.com/ERGO-Code/HiGHS/pull/3789), [PR #3802](https://github.com/ERGO-Code/HiGHS/pull/3802)).
- HiPDLP uses the primal and dual feasibility tolerances, and can be interrupted with `kCallbackPdlpInterrupt`; cuPDLP-C false infeasibility fixed ([PR #3717](https://github.com/ERGO-Code/HiGHS/pull/3717), [PR #3764](https://github.com/ERGO-Code/HiGHS/pull/3764), [PR #3689](https://github.com/ERGO-Code/HiGHS/pull/3689)).
- MPS reader validation and MPS writer integer sections ([PR #3722](https://github.com/ERGO-Code/HiGHS/pull/3722), [PR #3793](https://github.com/ERGO-Code/HiGHS/pull/3793)).
- v1.16.0 slowdown from reading the CPU topology on every run, crash in `Highs::crossover` before `Highs::run`, and heap corruption when the clock steps backwards ([PR #3743](https://github.com/ERGO-Code/HiGHS/pull/3743), [PR #3731](https://github.com/ERGO-Code/HiGHS/pull/3731), [PR #3806](https://github.com/ERGO-Code/HiGHS/pull/3806)).
- New `Highs::getThreadSchedulerNumThreads()` ([PR #3815](https://github.com/ERGO-Code/HiGHS/pull/3815)).
- Log header no longer written when setting callbacks; invalid API arguments and Hessian oracle fixes ([PR #3697](https://github.com/ERGO-Code/HiGHS/pull/3697), [PR #3727](https://github.com/ERGO-Code/HiGHS/pull/3727), [PR #3790](https://github.com/ERGO-Code/HiGHS/pull/3790)).
- Solutions passed in the MIP user solution callback are no longer lost: solutions set using the C API are now used, values from repeated sparse `setSolution` calls in one callback are combined, and values with duplicate indices or outside the column bounds are kept with a warning. A dense solution must have one value per column ([PR #3842](https://github.com/ERGO-Code/HiGHS/pull/3842), [PR #3855](https://github.com/ERGO-Code/HiGHS/pull/3855)).
- C# `HighsLpSolver.initializeExtras`, and UTF-8 extras paths on Windows ([PR #3799](https://github.com/ERGO-Code/HiGHS/pull/3799)).
- Since HiPO and HiPDLP now check convergence against the generic `optimality_tolerance` option, the special optimality tolerances `ipm_optimality_tolerance` and `pdlp_optimality_tolerance` are no longer used internally, and are marked as redundant in the documentation. However, both are still retained so that external codes using them will still compile. Neither of `ipm_optimality_tolerance` and `pdlp_optimality_tolerance` can be modified, so an error status is returned if this is attempted.  ([PR #3858](https://github.com/ERGO-Code/HiGHS/pull/3858)).

## Build changes

- HiPO NuGet package, and linux-arm in Highs.Native ([PR #3763](https://github.com/ERGO-Code/HiGHS/pull/3763), [PR #3638](https://github.com/ERGO-Code/HiGHS/pull/3638)).
- Crashes of `highspy` beside OR-Tools, and of MSVC builds with an older `msvcp140.dll` ([PR #3800](https://github.com/ERGO-Code/HiGHS/pull/3800), [PR #3813](https://github.com/ERGO-Code/HiGHS/pull/3813)).
- LGPL CSparse-derived code removed, QDLDL kernels moved to `highs_extras`, and license notices improved ([PR #3719](https://github.com/ERGO-Code/HiGHS/pull/3719), [PR #3811](https://github.com/ERGO-Code/HiGHS/pull/3811), [PR #3798](https://github.com/ERGO-Code/HiGHS/pull/3798), [PR #3711](https://github.com/ERGO-Code/HiGHS/pull/3711)).
- `-Wall` fixes in public headers, and git hash for archive builds ([PR #3721](https://github.com/ERGO-Code/HiGHS/pull/3721), [PR #3720](https://github.com/ERGO-Code/HiGHS/pull/3720)).

---

[Release notes for v1.16.0](https://github.com/ERGO-Code/HiGHS/releases/tag/v1.16.0).
