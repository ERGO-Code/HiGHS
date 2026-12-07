## Code changes

- Since HiPO and HiPDLP now check convergence against the generic `optimality_tolerance` option, the special optimality tolerances `ipm_optimality_tolerance` and `pdlp_optimality_tolerance` are no longer used internally, and are marked as redundant in the documentation. However, both are still retained so that external codes using them will still compile. Neither of `ipm_optimality_tolerance` and `pdlp_optimality_tolerance` can be modified, so an error status is returned if this is attempted.  ([PR #3858](https://github.com/ERGO-Code/HiGHS/pull/3858)).

## Build changes

