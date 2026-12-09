# `blcadep` Formal Verification & Simulation Validation Results

Generated programmatically by `tools/simulations/build-report.R` from saved simulation CSV outputs.

The simulation results in Sections 2 to 5 were produced before `draw_threshold()` replaced the cutpoint draw in `R/sampler.R`, and they have not been rerun. That change applies to 3-category items only, so the `BayesLCA` rows in Section 3, which use binary items, are unaffected. The note in Section 4 describes the change.

## 1. Formal Verification Summary (Lean 4 + Mathlib4)

All core mathematical identities underlying `blcadep` are machine-checked under `formal/` (`leanprover/lean4:v4.36.0` and Mathlib4 `v4.36.0`) with zero `sorry`s and only standard Lean foundational axioms (`propext`, `Classical.choice`, `Quot.sound`):

- **`BlcadepFormal/Thresholds.lean`**: Binary and 3-category interval partitions of $\mathbb{R}$; concrete standard-normal `ProbitCDF` instance; `1 - Phi(c - mu) = Phi(mu - c)`; valid ordinal category probabilities; standard-normal pushforward equivalence with `BayesLCA`'s `Beta(1,1)` prior; exact EM initialization inversion (`q0 - q2 > 0`); scale invariance of truncation constraints; and the support of an ordinal cutpoint given the latent responses, with its non-emptiness.
- **`BlcadepFormal/SliceSampler.lean`**: For a slice that is an interval, coverage of the slice by the stepped-out and shrunk bracket, and uniformity on the slice of the point that the shrinkage loop returns; the log-scale level `log f(x) - Exp(1)`; the slice sampler's transition density, its detailed balance, its normalization, and invariance of the target density; and invariance of a joint density under a blocked update.
- **`BlcadepFormal/CollapsedThreshold.lean`**: Category probabilities of a 3-category item with its latent response integrated out, `Phi((tau - c)/sigma) - Phi(-c/sigma)` and `Phi((c - tau)/sigma)`; the Mills ratio bound `phi(u) + u Phi(u) >= 0`; log-concavity of the collapsed cutpoint density on `(0, Inf)`, so that every slice is an interval; invariance of that density under the slice sampler; the product over participants that gives the item's marginal likelihood, in which bottom and missing responses are free of `tau`; and invariance of the joint density of the cutpoint and the latent responses under the blocked update.
- **`BlcadepFormal/GaussianConditionals.lean`**: Positive precision diagonals; cancellation of `e_j` in single-site latent conditionals and square completion; class log-weight factorization and log-sum-exp shift invariance; positive definiteness of `n_h Q + I` (including `n_h = 0`); posterior mean square completion; and upper-Cholesky solve/covariance identities.
- **`BlcadepFormal/CorrelationPrior.lean`**: Inverse-Wishart propriety (`df = p - 2 + 1/s_r^2 > p - 1`); 2x2 Bartlett inverse correlation formula; and Fundamental Theorem of Calculus proof of marginal density normalization (`1`), zero mean (`0`), and exact variance (`1 / (df - p + 2) = s_r^2`).
- **`BlcadepFormal/ParameterExpansion.lean`**: Positive definiteness, diagonal, `cov2cor`, determinant, and inverse trace of `Sigma = D R D`; Jacobian product `2^p * prod d_j^p`; `Gamma(df/2, 1)` scale transformation; scaled residual invariance; proposal cancellation and exact MH log-ratio; pointwise detailed balance on `{tau_j < threshold_max}`; and stationary derivative at `ratio = 1`.
- **`BlcadepFormal/LabelAlignment.lean`**: LSAP squared Euclidean cost identity and simultaneous relabeling invariance of per-participant parameters and complete-data log-likelihood.

## 2. Stage A: Prior Reproduction & Simulation-Based Calibration

### A1. Prior-Only Sampler Reproduction ($p = 5$, $K = 2$, 4 chains $\times$ 5,000 iter, thin = 2)

| correlation_sd | prior_df | corr_mean | corr_sd | sd_err | corr_ks_p | mu_prob_mean | thresh_mean | mh_accept |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.05 | 403.00 | 0.0001 | 0.0499 | -0.0001 | 0.806 | 0.495 | 4.976 | 0.882 |
| 0.15 | 47.44 | 0.0006 | 0.1497 | -0.0003 | 0.177 | 0.502 | 4.979 | 0.670 |
| 0.25 | 19.00 | -0.0011 | 0.2507 | 0.0007 | 0.156 | 0.496 | 4.966 | 0.514 |

### A2. Simulation-Based Calibration ($M = 256$ prior-predictive datasets, $L = 63$ retained draws)

| arm | n_params | min_chisq_p | min_chisq_fdr_p | max_ecdf_dev | ks_99_crit | mean_mh_accept |
| --- | --- | --- | --- | --- | --- | --- |
| K1_full | 11 | 0.0983 | 0.6385 | 0.0703 | 0.1017 | 0.894 |
| K2_invariant | 17 | 0.0085 | 0.1547 | 0.0742 | 0.1017 | 0.871 |

## 3. Stage D: External Software Agreement (`BayesLCA` & `poLCA`)

| comparator | k | share_mad | share_max_diff | share_sd_max_diff | prob_mad | prob_max_diff | ord_p2_mad | modal_ari |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BayesLCA | 2 | 0.0003 | 0.0003 | 0.0002 | 0.0005 | 0.0014 | — | 0.9978 |
| BayesLCA | 3 | 0.0010 | 0.0015 | 0.0007 | 0.0010 | 0.0032 | — | 0.9938 |
| poLCA | 2 | 0.0005 | 0.0005 | — | 0.0021 | 0.0081 | 0.0040 | 0.9960 |
| poLCA | 3 | 0.0028 | 0.0042 | — | 0.0048 | 0.0224 | 0.0070 | 0.9809 |

## 4. Stage B: Factorial Parameter Recovery ($R_{\text{sim}} = 100$ per cell, 26 cells)

### Method Comparison Across Factorial Cells

| corr_type | method | conv_std | conv_core | share_rmse | share_cov95 | prof_rmse | prof_cov95 | act_r_mean | act_power | null_fpr | class_acc | class_ari |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| block | approx_005 | 0.874 | 0.971 | 0.019 | 0.949 | 0.031 | 0.945 | 0.073 | 0.385 | 0.001 | 0.966 | 0.899 |
| block | approx_010 | 0.938 | 0.968 | 0.019 | 0.950 | 0.030 | 0.949 | 0.170 | 0.566 | 0.008 | 0.967 | 0.902 |
| block | independence | 0.000 | 0.181 | 0.019 | 0.953 | 0.031 | 0.939 | 0.000 | 0.000 | 0.000 | 0.965 | 0.896 |
| focal | approx_005 | 0.879 | 0.990 | 0.019 | 0.940 | 0.032 | 0.934 | 0.076 | 0.385 | 0.000 | 0.961 | 0.885 |
| focal | approx_010 | 0.934 | 0.979 | 0.019 | 0.942 | 0.031 | 0.945 | 0.175 | 0.585 | 0.007 | 0.964 | 0.893 |
| focal | independence | 0.000 | 0.188 | 0.019 | 0.939 | 0.032 | 0.925 | 0.000 | 0.000 | 0.000 | 0.960 | 0.880 |
| null | approx_005 | 0.896 | 0.989 | 0.020 | 0.954 | 0.030 | 0.952 | — | — | 0.000 | 0.966 | 0.899 |
| null | approx_010 | 0.944 | 0.978 | 0.020 | 0.955 | 0.030 | 0.953 | — | — | 0.006 | 0.966 | 0.898 |
| null | independence | 0.000 | 0.177 | 0.020 | 0.955 | 0.030 | 0.951 | — | — | 0.000 | 0.966 | 0.899 |

### Note on Convergence Before the Collapsed Cutpoint Update

The Stage B and Stage C fits in this report were run before `draw_threshold()` was added to `R/sampler.R`. `conv_std` is the share of fits with rank-normalized split R-hat <= 1.05 and bulk ESS >= 200 for every parameter. `conv_core` applies the same rule to class shares, `at_least == 1` profile probabilities, and correlations.

In the Stage B factorial cells, `dep_independence()` has `conv_std = 0.000` and `conv_core = 0.182` (`conv_core` 0.362 at $n = 300$, 0.003 at $n = 1000$). Those fits drew each 3-category cutpoint `tau_j` given the latent responses, where it can move only between the largest middle-category and the smallest top-category response, a gap of order $1/n$. The joint rescaling in `update_correlation()` moved the cutpoint further, but only slightly under a tight correlation prior, and `dep_independence()` (`df = Inf`) skips that step. The cutpoint and the class means of the same item therefore mixed slowly.

`draw_threshold()` now draws each cutpoint with its item's latent responses integrated out, under both `dep_independence()` and `dep_approx()` (`formal/BlcadepFormal/SliceSampler.lean` and `formal/BlcadepFormal/CollapsedThreshold.lean`). The convergence columns in Sections 4 and 5 therefore describe the earlier sampler.

### Per-Cell Results (Factorial + MAR Sensitivity)

| cell | method | conv_std | conv_core | max_rhat | min_ess | share_rmse | share_cov95 | prof_rmse | prof_cov95 | act_r | act_pwr | null_fpr | acc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| c01_n300_k2_p8_null_mar05 | approx_005 | 0.98 | 1.00 | 1.017 | 274 | 0.023 | 0.97 | 0.032 | 0.96 | — | — | 0.000 | 0.988 |
| c01_n300_k2_p8_null_mar05 | approx_010 | 1.00 | 1.00 | 1.011 | 381 | 0.022 | 0.97 | 0.032 | 0.96 | — | — | 0.001 | 0.988 |
| c01_n300_k2_p8_null_mar05 | independence | 0.00 | 0.26 | 1.068 | 65 | 0.022 | 0.97 | 0.032 | 0.96 | — | — | 0.000 | 0.988 |
| c02_n1000_k2_p8_null_mar05 | approx_005 | 1.00 | 1.00 | 1.014 | 323 | 0.011 | 0.98 | 0.018 | 0.95 | — | — | 0.001 | 0.988 |
| c02_n1000_k2_p8_null_mar05 | approx_010 | 1.00 | 1.00 | 1.013 | 369 | 0.011 | 0.98 | 0.018 | 0.95 | — | — | 0.013 | 0.988 |
| c02_n1000_k2_p8_null_mar05 | independence | 0.00 | 0.00 | 1.227 | 17 | 0.011 | 0.98 | 0.018 | 0.94 | — | — | 0.000 | 0.988 |
| c03_n300_k3_p8_null_mar05 | approx_005 | 0.68 | 0.92 | 1.023 | 219 | 0.032 | 0.96 | 0.047 | 0.96 | — | — | 0.000 | 0.914 |
| c03_n300_k3_p8_null_mar05 | approx_010 | 0.80 | 0.88 | 1.020 | 252 | 0.033 | 0.96 | 0.047 | 0.96 | — | — | 0.000 | 0.913 |
| c03_n300_k3_p8_null_mar05 | independence | 0.00 | 0.29 | 1.085 | 52 | 0.032 | 0.96 | 0.047 | 0.96 | — | — | 0.000 | 0.915 |
| c04_n1000_k3_p8_null_mar05 | approx_005 | 0.78 | 1.00 | 1.018 | 238 | 0.017 | 0.95 | 0.026 | 0.95 | — | — | 0.000 | 0.924 |
| c04_n1000_k3_p8_null_mar05 | approx_010 | 0.81 | 0.95 | 1.020 | 242 | 0.017 | 0.96 | 0.026 | 0.96 | — | — | 0.006 | 0.922 |
| c04_n1000_k3_p8_null_mar05 | independence | 0.00 | 0.00 | 1.247 | 16 | 0.017 | 0.95 | 0.026 | 0.95 | — | — | 0.000 | 0.924 |
| c05_n300_k2_p12_null_mar05 | approx_005 | 0.95 | 1.00 | 1.018 | 269 | 0.024 | 0.91 | 0.032 | 0.95 | — | — | 0.000 | 0.997 |
| c05_n300_k2_p12_null_mar05 | approx_010 | 1.00 | 1.00 | 1.014 | 359 | 0.024 | 0.91 | 0.032 | 0.95 | — | — | 0.000 | 0.997 |
| c05_n300_k2_p12_null_mar05 | independence | 0.00 | 0.27 | 1.073 | 62 | 0.024 | 0.92 | 0.032 | 0.95 | — | — | 0.000 | 0.997 |
| c06_n1000_k2_p12_null_mar05 | approx_005 | 0.99 | 1.00 | 1.014 | 327 | 0.013 | 0.95 | 0.017 | 0.95 | — | — | 0.001 | 0.997 |
| c06_n1000_k2_p12_null_mar05 | approx_010 | 1.00 | 1.00 | 1.014 | 377 | 0.013 | 0.95 | 0.018 | 0.95 | — | — | 0.015 | 0.997 |
| c06_n1000_k2_p12_null_mar05 | independence | 0.00 | 0.00 | 1.247 | 15 | 0.013 | 0.95 | 0.017 | 0.95 | — | — | 0.000 | 0.997 |
| c07_n300_k3_p12_null_mar05 | approx_005 | 0.85 | 0.99 | 1.020 | 244 | 0.027 | 0.95 | 0.042 | 0.94 | — | — | 0.000 | 0.960 |
| c07_n300_k3_p12_null_mar05 | approx_010 | 0.95 | 0.99 | 1.017 | 298 | 0.026 | 0.95 | 0.042 | 0.95 | — | — | 0.000 | 0.959 |
| c07_n300_k3_p12_null_mar05 | independence | 0.00 | 0.58 | 1.065 | 68 | 0.027 | 0.95 | 0.042 | 0.94 | — | — | 0.000 | 0.960 |
| c08_n1000_k3_p12_null_mar05 | approx_005 | 0.94 | 1.00 | 1.017 | 263 | 0.013 | 0.96 | 0.023 | 0.95 | — | — | 0.000 | 0.961 |
| c08_n1000_k3_p12_null_mar05 | approx_010 | 0.99 | 1.00 | 1.018 | 293 | 0.013 | 0.96 | 0.023 | 0.95 | — | — | 0.012 | 0.960 |
| c08_n1000_k3_p12_null_mar05 | independence | 0.00 | 0.02 | 1.212 | 18 | 0.013 | 0.96 | 0.023 | 0.95 | — | — | 0.000 | 0.961 |
| c09_n300_k2_p8_focal_mar05 | approx_005 | 0.91 | 1.00 | 1.016 | 275 | 0.020 | 0.96 | 0.033 | 0.95 | 0.051 | 0.01 | 0.000 | 0.989 |
| c09_n300_k2_p8_focal_mar05 | approx_010 | 0.99 | 1.00 | 1.013 | 372 | 0.020 | 0.96 | 0.033 | 0.95 | 0.144 | 0.41 | 0.001 | 0.989 |
| c09_n300_k2_p8_focal_mar05 | independence | 0.00 | 0.22 | 1.070 | 62 | 0.020 | 0.96 | 0.033 | 0.95 | 0.000 | 0.00 | 0.000 | 0.988 |
| c10_n1000_k2_p8_focal_mar05 | approx_005 | 0.99 | 1.00 | 1.015 | 318 | 0.015 | 0.89 | 0.018 | 0.95 | 0.129 | 0.96 | 0.001 | 0.989 |
| c10_n1000_k2_p8_focal_mar05 | approx_010 | 1.00 | 1.00 | 1.013 | 357 | 0.015 | 0.89 | 0.018 | 0.95 | 0.255 | 1.00 | 0.016 | 0.989 |
| c10_n1000_k2_p8_focal_mar05 | independence | 0.00 | 0.01 | 1.219 | 18 | 0.015 | 0.87 | 0.018 | 0.94 | 0.000 | 0.00 | 0.000 | 0.988 |
| c11_n300_k3_p8_focal_mar05 | approx_005 | 0.65 | 0.93 | 1.022 | 216 | 0.030 | 0.95 | 0.053 | 0.92 | 0.016 | 0.00 | 0.000 | 0.896 |
| c11_n300_k3_p8_focal_mar05 | approx_010 | 0.80 | 0.88 | 1.022 | 247 | 0.030 | 0.96 | 0.052 | 0.93 | 0.060 | 0.01 | 0.000 | 0.901 |
| c11_n300_k3_p8_focal_mar05 | independence | 0.00 | 0.43 | 1.070 | 60 | 0.030 | 0.96 | 0.054 | 0.91 | 0.000 | 0.00 | 0.000 | 0.895 |
| c12_n1000_k3_p8_focal_mar05 | approx_005 | 0.80 | 0.99 | 1.018 | 242 | 0.018 | 0.92 | 0.034 | 0.86 | 0.049 | 0.07 | 0.000 | 0.906 |
| c12_n1000_k3_p8_focal_mar05 | approx_010 | 0.79 | 0.96 | 1.020 | 242 | 0.017 | 0.94 | 0.030 | 0.93 | 0.152 | 0.53 | 0.007 | 0.919 |
| c12_n1000_k3_p8_focal_mar05 | independence | 0.00 | 0.00 | 1.218 | 18 | 0.018 | 0.91 | 0.036 | 0.82 | 0.000 | 0.00 | 0.000 | 0.899 |
| c13_n300_k2_p12_focal_mar05 | approx_005 | 0.95 | 1.00 | 1.018 | 274 | 0.019 | 0.96 | 0.032 | 0.95 | 0.058 | 0.09 | 0.000 | 0.996 |
| c13_n300_k2_p12_focal_mar05 | approx_010 | 1.00 | 1.00 | 1.014 | 360 | 0.019 | 0.95 | 0.033 | 0.95 | 0.159 | 0.51 | 0.001 | 0.996 |
| c13_n300_k2_p12_focal_mar05 | independence | 0.00 | 0.19 | 1.076 | 56 | 0.019 | 0.96 | 0.033 | 0.95 | 0.000 | 0.00 | 0.000 | 0.996 |
| c14_n1000_k2_p12_focal_mar05 | approx_005 | 1.00 | 1.00 | 1.016 | 311 | 0.012 | 0.96 | 0.018 | 0.95 | 0.141 | 0.99 | 0.001 | 0.997 |
| c14_n1000_k2_p12_focal_mar05 | approx_010 | 1.00 | 1.00 | 1.014 | 359 | 0.012 | 0.96 | 0.018 | 0.95 | 0.267 | 1.00 | 0.016 | 0.997 |
| c14_n1000_k2_p12_focal_mar05 | independence | 0.00 | 0.00 | 1.230 | 16 | 0.012 | 0.96 | 0.018 | 0.94 | 0.000 | 0.00 | 0.000 | 0.997 |
| c15_n300_k3_p12_focal_mar05 | approx_005 | 0.83 | 1.00 | 1.020 | 243 | 0.025 | 0.96 | 0.043 | 0.95 | 0.042 | 0.00 | 0.000 | 0.958 |
| c15_n300_k3_p12_focal_mar05 | approx_010 | 0.95 | 0.99 | 1.016 | 305 | 0.025 | 0.96 | 0.042 | 0.95 | 0.121 | 0.23 | 0.001 | 0.958 |
| c15_n300_k3_p12_focal_mar05 | independence | 0.00 | 0.65 | 1.069 | 66 | 0.025 | 0.96 | 0.043 | 0.94 | 0.000 | 0.00 | 0.000 | 0.957 |
| c16_n1000_k3_p12_focal_mar05 | approx_005 | 0.90 | 1.00 | 1.019 | 259 | 0.014 | 0.92 | 0.023 | 0.95 | 0.121 | 0.95 | 0.001 | 0.961 |
| c16_n1000_k3_p12_focal_mar05 | approx_010 | 0.94 | 1.00 | 1.018 | 289 | 0.014 | 0.92 | 0.023 | 0.95 | 0.246 | 0.99 | 0.011 | 0.962 |
| c16_n1000_k3_p12_focal_mar05 | independence | 0.00 | 0.00 | 1.209 | 18 | 0.014 | 0.92 | 0.024 | 0.94 | 0.000 | 0.00 | 0.000 | 0.959 |
| c17_n300_k2_p8_block_mar05 | approx_005 | 0.96 | 1.00 | 1.018 | 266 | 0.020 | 0.96 | 0.033 | 0.95 | 0.043 | 0.01 | 0.000 | 0.989 |
| c17_n300_k2_p8_block_mar05 | approx_010 | 1.00 | 1.00 | 1.013 | 374 | 0.020 | 0.97 | 0.033 | 0.95 | 0.130 | 0.24 | 0.000 | 0.990 |
| c17_n300_k2_p8_block_mar05 | independence | 0.00 | 0.25 | 1.073 | 63 | 0.020 | 0.97 | 0.033 | 0.94 | 0.000 | 0.00 | 0.000 | 0.990 |
| c18_n1000_k2_p8_block_mar05 | approx_005 | 0.97 | 1.00 | 1.015 | 326 | 0.013 | 0.92 | 0.018 | 0.95 | 0.118 | 0.95 | 0.000 | 0.989 |
| c18_n1000_k2_p8_block_mar05 | approx_010 | 1.00 | 1.00 | 1.013 | 377 | 0.012 | 0.92 | 0.018 | 0.95 | 0.240 | 1.00 | 0.017 | 0.989 |
| c18_n1000_k2_p8_block_mar05 | independence | 0.00 | 0.00 | 1.226 | 18 | 0.013 | 0.92 | 0.018 | 0.95 | 0.000 | 0.00 | 0.000 | 0.989 |
| c19_n300_k3_p8_block_mar05 | approx_005 | 0.57 | 0.82 | 1.028 | 197 | 0.031 | 0.97 | 0.049 | 0.94 | 0.027 | 0.00 | 0.000 | 0.913 |
| c19_n300_k3_p8_block_mar05 | approx_010 | 0.75 | 0.83 | 1.024 | 233 | 0.031 | 0.96 | 0.049 | 0.95 | 0.086 | 0.02 | 0.000 | 0.914 |
| c19_n300_k3_p8_block_mar05 | independence | 0.00 | 0.25 | 1.083 | 55 | 0.031 | 0.97 | 0.050 | 0.94 | 0.000 | 0.00 | 0.000 | 0.911 |
| c20_n1000_k3_p8_block_mar05 | approx_005 | 0.80 | 0.95 | 1.022 | 231 | 0.017 | 0.93 | 0.030 | 0.91 | 0.077 | 0.27 | 0.007 | 0.920 |
| c20_n1000_k3_p8_block_mar05 | approx_010 | 0.80 | 0.93 | 1.020 | 241 | 0.017 | 0.93 | 0.029 | 0.94 | 0.177 | 0.77 | 0.013 | 0.923 |
| c20_n1000_k3_p8_block_mar05 | independence | 0.00 | 0.00 | 1.262 | 16 | 0.017 | 0.93 | 0.032 | 0.89 | 0.000 | 0.00 | 0.000 | 0.916 |
| c21_n300_k2_p12_block_mar05 | approx_005 | 0.95 | 1.00 | 1.019 | 268 | 0.021 | 0.95 | 0.032 | 0.95 | 0.047 | 0.02 | 0.000 | 0.998 |
| c21_n300_k2_p12_block_mar05 | approx_010 | 0.99 | 1.00 | 1.014 | 357 | 0.021 | 0.95 | 0.032 | 0.95 | 0.139 | 0.37 | 0.001 | 0.998 |
| c21_n300_k2_p12_block_mar05 | independence | 0.00 | 0.31 | 1.075 | 60 | 0.021 | 0.96 | 0.032 | 0.95 | 0.000 | 0.00 | 0.000 | 0.997 |
| c22_n1000_k2_p12_block_mar05 | approx_005 | 1.00 | 1.00 | 1.015 | 315 | 0.011 | 0.98 | 0.018 | 0.95 | 0.125 | 0.97 | 0.001 | 0.997 |
| c22_n1000_k2_p12_block_mar05 | approx_010 | 1.00 | 1.00 | 1.013 | 366 | 0.011 | 0.98 | 0.018 | 0.95 | 0.247 | 1.00 | 0.017 | 0.997 |
| c22_n1000_k2_p12_block_mar05 | independence | 0.00 | 0.00 | 1.229 | 16 | 0.011 | 0.98 | 0.018 | 0.95 | 0.000 | 0.00 | 0.000 | 0.997 |
| c23_n300_k3_p12_block_mar05 | approx_005 | 0.81 | 1.00 | 1.021 | 239 | 0.024 | 0.95 | 0.042 | 0.94 | 0.039 | 0.00 | 0.000 | 0.961 |
| c23_n300_k3_p12_block_mar05 | approx_010 | 0.97 | 0.98 | 1.017 | 297 | 0.024 | 0.96 | 0.042 | 0.95 | 0.116 | 0.15 | 0.001 | 0.961 |
| c23_n300_k3_p12_block_mar05 | independence | 0.00 | 0.64 | 1.062 | 70 | 0.024 | 0.95 | 0.042 | 0.94 | 0.000 | 0.00 | 0.000 | 0.960 |
| c24_n1000_k3_p12_block_mar05 | approx_005 | 0.93 | 1.00 | 1.020 | 265 | 0.015 | 0.94 | 0.023 | 0.95 | 0.109 | 0.86 | 0.001 | 0.963 |
| c24_n1000_k3_p12_block_mar05 | approx_010 | 0.99 | 1.00 | 1.018 | 293 | 0.015 | 0.93 | 0.023 | 0.95 | 0.221 | 0.98 | 0.012 | 0.963 |
| c24_n1000_k3_p12_block_mar05 | independence | 0.00 | 0.00 | 1.209 | 18 | 0.015 | 0.94 | 0.023 | 0.95 | 0.000 | 0.00 | 0.000 | 0.962 |
| c25_n500_k2_p8_focal_mar00 | approx_005 | 0.99 | 1.00 | 1.015 | 304 | 0.018 | 0.94 | 0.025 | 0.95 | 0.086 | 0.49 | 0.000 | 0.991 |
| c25_n500_k2_p8_focal_mar00 | approx_010 | 0.99 | 1.00 | 1.011 | 383 | 0.018 | 0.94 | 0.025 | 0.95 | 0.205 | 0.95 | 0.006 | 0.991 |
| c25_n500_k2_p8_focal_mar00 | independence | 0.00 | 0.01 | 1.123 | 33 | 0.018 | 0.94 | 0.025 | 0.95 | 0.000 | 0.00 | 0.000 | 0.990 |
| c26_n500_k2_p8_focal_mar15 | approx_005 | 0.85 | 0.99 | 1.020 | 241 | 0.016 | 0.97 | 0.028 | 0.95 | 0.063 | 0.17 | 0.000 | 0.982 |
| c26_n500_k2_p8_focal_mar15 | approx_010 | 0.97 | 0.99 | 1.015 | 305 | 0.017 | 0.97 | 0.028 | 0.95 | 0.167 | 0.61 | 0.001 | 0.981 |
| c26_n500_k2_p8_focal_mar15 | independence | 0.00 | 0.06 | 1.101 | 43 | 0.016 | 0.98 | 0.028 | 0.94 | 0.000 | 0.00 | 0.000 | 0.981 |

## 5. Stage C: Prior Sensitivity & Class-Absorption Stress Test ($K = 3$ Focal, $R_{\text{sim}} = 50$)

These fits predate `draw_threshold()`. See the note in Section 4.

| n | p | sr | df | conv_std | collapse | switch_rate | mh_accept | share_rmse | prof_rmse | act_r | act_pwr | null_fpr | class_acc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
|  300 |  8 | 0.02 | 2506.0 | 0.00 | 0.00 | 0.00 | 0.97 | 0.029 | 0.051 | 0.003 | 0.00 | 0.000 | 0.903 |
|  300 |  8 | 0.05 | 406.0 | 0.58 | 0.00 | 0.00 | 0.94 | 0.029 | 0.053 | 0.015 | 0.00 | 0.000 | 0.902 |
|  300 |  8 | 0.10 | 106.0 | 0.76 | 0.00 | 0.00 | 0.93 | 0.031 | 0.049 | 0.060 | 0.00 | 0.000 | 0.907 |
|  300 |  8 | 0.20 | 31.0 | 0.28 | 0.00 | 0.00 | 0.92 | 0.031 | 0.049 | 0.140 | 0.15 | 0.006 | 0.909 |
|  300 |  8 | 0.35 | 14.2 | 0.00 | 0.00 | 0.06 | 0.91 | 0.032 | 0.054 | 0.213 | 0.27 | 0.014 | 0.903 |
|  300 | 16 | 0.02 | 2514.0 | 0.00 | 0.00 | 0.00 | 0.97 | 0.022 | 0.040 | 0.010 | 0.00 | 0.000 | 0.980 |
|  300 | 16 | 0.05 | 414.0 | 0.94 | 0.00 | 0.00 | 0.94 | 0.023 | 0.042 | 0.052 | 0.03 | 0.000 | 0.980 |
|  300 | 16 | 0.10 | 114.0 | 1.00 | 0.00 | 0.00 | 0.92 | 0.021 | 0.041 | 0.153 | 0.50 | 0.001 | 0.979 |
|  300 | 16 | 0.20 | 39.0 | 0.84 | 0.00 | 0.00 | 0.90 | 0.024 | 0.042 | 0.257 | 0.81 | 0.015 | 0.976 |
|  300 | 16 | 0.35 | 22.2 | 0.26 | 0.00 | 0.00 | 0.90 | 0.023 | 0.041 | 0.303 | 0.88 | 0.025 | 0.978 |
| 1000 |  8 | 0.02 | 2506.0 | 0.00 | 0.00 | 0.00 | 0.98 | 0.017 | 0.036 | 0.009 | 0.00 | 0.000 | 0.901 |
| 1000 |  8 | 0.05 | 406.0 | 0.68 | 0.00 | 0.00 | 0.97 | 0.021 | 0.035 | 0.048 | 0.04 | 0.000 | 0.904 |
| 1000 |  8 | 0.10 | 106.0 | 0.74 | 0.00 | 0.00 | 0.97 | 0.018 | 0.032 | 0.153 | 0.53 | 0.008 | 0.917 |
| 1000 |  8 | 0.20 | 31.0 | 0.52 | 0.00 | 0.00 | 0.97 | 0.014 | 0.029 | 0.284 | 0.81 | 0.033 | 0.923 |
| 1000 |  8 | 0.35 | 14.2 | 0.10 | 0.00 | 0.00 | 0.97 | 0.019 | 0.028 | 0.317 | 0.87 | 0.040 | 0.923 |
| 1000 | 16 | 0.02 | 2514.0 | 0.02 | 0.00 | 0.00 | 0.98 | 0.013 | 0.023 | 0.032 | 0.17 | 0.000 | 0.980 |
| 1000 | 16 | 0.05 | 414.0 | 0.96 | 0.00 | 0.00 | 0.97 | 0.013 | 0.023 | 0.135 | 0.99 | 0.001 | 0.981 |
| 1000 | 16 | 0.10 | 114.0 | 0.98 | 0.00 | 0.00 | 0.96 | 0.015 | 0.022 | 0.264 | 1.00 | 0.014 | 0.981 |
| 1000 | 16 | 0.20 | 39.0 | 1.00 | 0.00 | 0.00 | 0.96 | 0.013 | 0.023 | 0.337 | 1.00 | 0.034 | 0.980 |
| 1000 | 16 | 0.35 | 22.2 | 0.94 | 0.00 | 0.00 | 0.96 | 0.013 | 0.023 | 0.354 | 1.00 | 0.046 | 0.980 |

