# Stage E plan: extended parameter recovery on Great Lakes

Status: draft for review, 2026-12-11. Nothing has been submitted to Great Lakes.

Stage B examined parameter recovery over a 26-cell grid with sample sizes of 300 and
1,000, two or three classes, and 8 or 12 items. The validation plan in the design note
(section 9.3) calls for wider ranges: sample sizes up to about 5,000, up to five classes,
up to 40 items, other numbers and strengths of dependent pairs, other shares of ordinal
items, and other missingness rates. Stage E covers those ranges. The plan follows the
ADEMP structure (aims, data-generating mechanisms, estimands, methods, performance
measures) of Morris, White and Crowther (2019, doi:10.1002/sim.8086).

## 1. Aims

Relative to the Stage B hub cell, the current study examines whether `blca()` with
`dep_independence()`, `dep_approx(0.05)`, and `dep_approx(0.10)` keeps nominal coverage,
low bias, adequate convergence, and a low false positive rate for null residual
correlations when one of the following changes:

1. **Sample size** (n = 2,000 and 5,000): whether RMSE falls and power for active
   correlations rises without loss of coverage or a rise in false positives.
2. **Number of classes** (K = 4 and 5; smallest true shares 0.15 and 0.10): whether
   recovery and convergence hold, and how often a class collapses or labels switch.
3. **Number of items** (p = 16, 24, and 40; up to 780 residual correlations): whether the
   shared correlation matrix, when it is not needed (null cells), leaves the class shares
   and profiles undistorted, and whether the core quantities still converge.
4. **Dependence** (two pairs at r = 0.20 or 0.60; six pairs at r = 0.40): how bias from
   omitting dependence (the `dep_independence()` arm) and power under `dep_approx()`
   change with the strength and number of dependent pairs.
5. **Share of ordinal items** (0%, 50%, and 100% three-category items): recovery and
   convergence of the cutpoints under the collapsed cutpoint sampler.
6. **Missingness** (30% missing at random given item 1).

## 2. Data-generating mechanisms

Every cell changes one factor from the hub cell: n = 1,000, K = 3, p = 12, two focal pairs
(items 1–2 and 3–4) at r = 0.40, every fourth item ordinal (25%), and 5% missingness at
random given item 1. The hub and its null counterpart were run in Stage B with the same
data-generating code, methods, and chain settings, so Stage E does not rerun them. Factors
1 to 3 are run with and without residual dependence (null and focal cells), so that the
`dep_approx()` arms are also examined when they are over-specified.

| Cell | Factor | n | K | p | Residual dependence | Ordinal | Missing | Est. min per replicate | Replicates per task |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| e01, e02 | Sample size | 2,000 | 3 | 12 | null; 2 pairs at 0.40 | 25% | 5% | 7.4 | 10 |
| e03, e04 | Sample size | 5,000 | 3 | 12 | null; 2 pairs at 0.40 | 25% | 5% | 17.6 | 5 |
| e05, e06 | Classes | 1,000 | 4 | 12 | null; 2 pairs at 0.40 | 25% | 5% | 4.5 | 10 |
| e07, e08 | Classes | 1,000 | 5 | 12 | null; 2 pairs at 0.40 | 25% | 5% | 4.9 | 10 |
| e09, e10 | Items | 1,000 | 3 | 16 | null; 2 pairs at 0.40 | 25% | 5% | 5.3 | 10 |
| e11, e12 | Items | 1,000 | 3 | 24 | null; 2 pairs at 0.40 | 25% | 5% | 7.8 | 10 |
| e13, e14 | Items | 1,000 | 3 | 40 | null; 2 pairs at 0.40 | 25% | 5% | 13.9 | 5 |
| e15 | Dependence | 1,000 | 3 | 12 | 2 pairs at 0.20 | 25% | 5% | 4.8 | 10 |
| e16 | Dependence | 1,000 | 3 | 12 | 2 pairs at 0.60 | 25% | 5% | 4.8 | 10 |
| e17 | Dependence | 1,000 | 3 | 12 | 6 pairs at 0.40 | 25% | 5% | 4.8 | 10 |
| e18 | Ordinal share | 1,000 | 3 | 12 | 2 pairs at 0.40 | 0% | 5% | 4.3 | 20 |
| e19 | Ordinal share | 1,000 | 3 | 12 | 2 pairs at 0.40 | 50% | 5% | 4.7 | 10 |
| e20 | Ordinal share | 1,000 | 3 | 12 | 2 pairs at 0.40 | 100% | 5% | 5.9 | 10 |
| e21 | Missingness | 1,000 | 3 | 12 | 2 pairs at 0.40 | 25% | 30% | 4.5 | 20 |

Class means follow fixed patterns on the probit scale (magnitudes 0.85 to 1.15, with
reversed items): all low, first half high, second half high, alternating, and all high,
of which K = 2 uses the first and last and K = 3 adds the first-half pattern, as in Stages
B and C. Class shares are 0.50/0.30/0.20 (K = 3), 0.40/0.25/0.20/0.15 (K = 4), and
0.35/0.25/0.18/0.12/0.10 (K = 5). For every new setting, each pair of classes differs by an
average of at least 0.32 in response probability per item. Ordinal cutpoints are spread
evenly from 0.7 to 1.3.

`make_dgm_params()` in `tools/simulations/lib-dgm.R` gained arguments for these settings;
with its defaults it reproduces the Stage B and C parameters and simulated data exactly,
which `tools/simulations/check-dgm-compat.R` checks against commit `3e83c26` for all 18
Stage B and C settings at three missingness rates. Data seeds are 500,000 + 1,000 × cell +
replicate, disjoint from the Stage B and C seeds.

## 3. Estimands

Class shares; cumulative item response probabilities by class (at or above each
category); the second cutpoints of three-category items; residual correlations, separated
into active pairs (true r > 0) and null pairs; and class memberships.

## 4. Methods

`dep_independence()`, `dep_approx(0.05)`, and `dep_approx(0.10)`, each fitted to every
simulated data set with four chains of 1,000 warmup and 3,000 retained iterations, thinned
by 2, as in Stage B. Stage E adds no new methods, so its results can be read alongside
Stage B.

## 5. Performance measures

The Stage B measures from `eval_blca_fit()` in `tools/simulations/lib-metrics.R`:
convergence (rank-normalized split R-hat <= 1.05 and bulk effective sample size >= 200,
for all quantities and for the core quantities); RMSE and 95% interval coverage for class
shares, profile probabilities, and cutpoints; mean, coverage, and power (lower interval
bound above zero) for active correlations; the false positive rate for null correlations;
classification accuracy and adjusted Rand index; class collapse (smallest estimated share
below 0.05); label switching; and run time. Every summary carries its Monte Carlo
standard error (MCSE), the SD across replicates divided by the square root of the number
of replicates.

With 100 replicates per cell, a measure recorded once per replicate as 0 or 1 (e.g.,
convergence) has an MCSE of 0.022 at a rate of 0.95 and 0.050 at 0.50. Coverage averaged
over several quantities per replicate has a smaller MCSE; in the Stage B per-cell results,
the largest coverage MCSE was 0.033 for class shares and 0.007 for profile probabilities.

## 6. Compute

Estimates come from local timings of 200 sweeps per setting (2026-12-11), scaled to the
16,000 sweeps of one fit (4 chains × 4,000) and multiplied by 3.0 for a Great Lakes core.
That factor reproduced the Stage B hub cell's recorded time per fit (95 s for
`dep_approx()`, 83 s for `dep_independence()`) to within 10%.

| Factor | Cells | Core-hours |
| --- | --- | --- |
| Sample size | 4 | 83.3 |
| Classes | 4 | 31.2 |
| Items | 6 | 89.7 |
| Dependence | 3 | 24.0 |
| Ordinal share | 3 | 24.8 |
| Missingness | 1 | 7.4 |
| **Total** | **21** | **260.4** |

For comparison, the Stage B rerun used 125 core-hours (7,800 fits) and the Stage C rerun
20 core-hours. The full run is 240 one-CPU tasks of about 45 to 90 minutes each
(`--array=1-240%100`, `--time=04:00:00`, `--mem=4G`); with 100 tasks running at once it
should finish in roughly 3 to 4 hours, against about 1.6 hours for Stage B. Great Lakes
bills the account (`sreisner0`) for time used, not time requested. The largest Stage B task
used 434 MB at n = 1,000; memory at n = 5,000 is expected to stay below 2 GB, and the
pilot will measure it.

The pilot runs 2 replicates of every cell (21 tasks, about 5.2 core-hours, longest task
about 35 minutes) with the full chain settings.

## 7. Procedure and checks between the pilot and the full run

1. Sync the repository to `~/blcadep` on Great Lakes (tracked files only, checksum
   comparison) and reinstall the package in the pixi environment.
2. Build the pilot grid and submit the 21-task pilot (`tools/slurm/README.md`, Stage E).
3. Collect the pilot (`STAGE_E_MODE=pilot`) and apply the checks below. The pilot
   results are not reported and are not pooled with the full run.
4. If the checks pass, build the full grid, submit the 240-task array, collect, and add a
   Stage E section, with MCSEs, to `docs/validation-results.md`.

The checks, fixed before the pilot is run:

| Check | Criterion | Action if not met |
| --- | --- | --- |
| Completion | 21 of 21 tasks finish without error. | Fix the cause and resubmit the failed tasks. |
| Run time | Observed time per replicate is at most 1.5 times the estimate in every cell. | Update that cell's estimate in `make-stage-e-grid.R` from the pilot, so that full tasks stay near 90 minutes, before building the full grid. |
| Memory | Largest MaxRSS is at most 3 GB. | Raise `--mem` in `stage-e-array.sbatch`. |
| Gross convergence failure | No pilot fit has a largest R-hat above 1.10 or a smallest bulk ESS below 100. | Review the cell; if needed, lengthen its chains for all three methods and record the change here. |
| Gross recovery failure | No pilot fit collapses a class (smallest estimated share below 0.05; smallest true share is 0.10). | Review the cell's data-generating setting before the full run. |

Two replicates per cell cannot estimate coverage or convergence rates; the pilot checks
look only for failures large enough to change the run itself.

## 8. Not covered by Stage E

- Choosing K by the widely applicable information criterion (WAIC; design note 9.3): WAIC
  is not yet implemented in `blcadep`.
- The `pairs` mode and class-specific correlation matrices: not yet implemented.
- Agreement with Mplus in the approximate mode (design note 9.4): needs an Mplus licence.
- Performance (design note 9.6): a separate, smaller job. The timings here showed that
  `dep_independence()` fits still compute the full n × p product for every item, although
  the precision matrix is the identity, so those fits could be about p times cheaper.
- A corner cell combining n = 5,000, K = 5, and p = 40: about 77 minutes per replicate,
  or 128 core-hours at 100 replicates (64 at 50). Left out of the default grid; it can be
  added as cell e22.

## 9. Decisions for review

1. The 21 cells in section 2: add, remove, or change any.
2. 100 replicates per cell (as in Stage B), or 50 to halve the cost at the price of larger
   MCSEs.
3. Reusing the Stage B hub cells as the reference rather than rerunning them.
4. Whether to add the corner cell (section 8).
5. Running the pilot first, with the checks in section 7.
