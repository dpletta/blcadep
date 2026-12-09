# `blcadep` Simulation Validation Suite

Reproducible simulation trial scripts for validating `blcadep`. Always run with single-threaded BLAS on macOS so forked `parallel::mclapply` workers do not oversubscribe CPU threads:

```sh
VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  Rscript --vanilla tools/simulations/run-stage-a-sbc.R

VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  Rscript --vanilla tools/simulations/run-stage-d-external.R

VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  Rscript --vanilla tools/simulations/run-stage-b-recovery.R --mode=pilot

VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  Rscript --vanilla tools/simulations/run-stage-c-sensitivity.R

VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  Rscript --vanilla tools/simulations/run-stage-b-recovery.R --mode=full

Rscript --vanilla tools/simulations/build-report.R
```

## Scripts

- `lib-dgm.R`: Factorial data-generating parameters (`make_dgm_params`) and conditional MAR data simulator (`simulate_blca_data`).
- `lib-metrics.R`: LSAP class-to-truth matching (`match_fit_to_truth`), Adjusted Rand Index (`adj_rand_index`), and fit evaluation (`eval_blca_fit`).
- `run-stage-a-sbc.R`: Prior-only reproduction (`s_r in {0.05, 0.15, 0.25}`) and Simulation-Based Calibration (`M = 256`, `L = 63`) across 4 arms (`K1_full`, `K2_invariant`, `K1_indep`, `K2_indep`), covering both `dep_approx()` and `dep_independence()` and ordinal top-category probabilities.
- `run-stage-d-external.R`: Agreement against `BayesLCA::blca.gibbs()` (binary) and `poLCA::poLCA()` (mixed binary + 3-category ordinal with MAR missingness).
- `run-stage-b-recovery.R`: 24-cell factorial grid (`n in {300, 1000} x K in {2, 3} x p in {8, 12} x {null, focal, block}`) plus 2 MAR sensitivity cells (`0%`, `15%`), comparing `dep_independence()`, `dep_approx(0.05)`, and `dep_approx(0.10)`. Checkpoints per cell to `.rds`.
- `run-stage-c-sensitivity.R`: Prior variance sensitivity (`s_r in {0.02, 0.05, 0.10, 0.20, 0.35}`) across `n in {300, 1000} x p in {8, 16}` under `K = 3` focal dependence. Checkpoints per cell to `.rds`.
- `build-report.R`: Generates `docs/validation-results.md` directly from the saved CSV files.
