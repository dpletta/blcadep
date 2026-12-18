# `blcadep` Formal Verification & Simulation Validation Results

Generated programmatically by `tools/simulations/build-report.R` from saved simulation CSV outputs.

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
| 0.05 | 403.00 | -0.0002 | 0.0499 | -0.0001 | 0.246 | 0.498 | 5.000 | 0.883 |
| 0.15 | 47.44 | 0.0001 | 0.1504 | 0.0004 | 0.800 | 0.500 | 5.002 | 0.678 |
| 0.25 | 19.00 | 0.0016 | 0.2521 | 0.0021 | 0.055 | 0.495 | 5.023 | 0.515 |

### A2. Simulation-Based Calibration ($M = 256$ prior-predictive datasets, $L = 63$ retained draws)

| arm | n_params | min_chisq_p | min_chisq_fdr_p | max_ecdf_dev | ks_99_crit | mean_mh_accept |
| --- | --- | --- | --- | --- | --- | --- |
| K1_full | 11 | 0.1290 | 0.7022 | 0.0625 | 0.1017 | 0.894 |
| K2_invariant | 18 | 0.0119 | 0.2504 | 0.0938 | 0.1017 | 0.871 |
| K1_indep |  5 | 0.0006 | 0.0269 | 0.0742 | 0.1017 | — |
| K2_indep |  8 | 0.0983 | 0.7022 | 0.0859 | 0.1017 | — |

## 3. Stage D: External Software Agreement (`BayesLCA` & `poLCA`)

| comparator | k | share_mad | share_max_diff | share_sd_max_diff | prob_mad | prob_max_diff | ord_p2_mad | modal_ari |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BayesLCA | 2 | 0.0003 | 0.0003 | 0.0002 | 0.0005 | 0.0014 | — | 0.9978 |
| BayesLCA | 3 | 0.0010 | 0.0015 | 0.0007 | 0.0010 | 0.0032 | — | 0.9938 |
| poLCA | 2 | 0.0005 | 0.0005 | — | 0.0021 | 0.0082 | 0.0040 | 0.9960 |
| poLCA | 3 | 0.0027 | 0.0040 | — | 0.0047 | 0.0217 | 0.0071 | 0.9809 |

## 4. Stage B: Factorial Parameter Recovery ($R_{\text{sim}} = 100$ per cell, 26 cells)

### Method Comparison Across Factorial Cells

| corr_type | method | conv_std | conv_core | share_rmse | share_cov95 | prof_rmse | prof_cov95 | act_r_mean | act_power | null_fpr | class_acc | class_ari |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| block | approx_005 | 0.998 | 0.998 | 0.019 | 0.949 | 0.031 | 0.944 | 0.073 | 0.385 | 0.001 | 0.966 | 0.899 |
| block | approx_010 | 0.988 | 0.988 | 0.019 | 0.951 | 0.030 | 0.950 | 0.169 | 0.563 | 0.007 | 0.967 | 0.901 |
| block | independence | 0.996 | 0.996 | 0.019 | 0.950 | 0.031 | 0.941 | 0.000 | 0.000 | 0.000 | 0.965 | 0.897 |
| focal | approx_005 | 1.000 | 1.000 | 0.019 | 0.942 | 0.032 | 0.933 | 0.076 | 0.383 | 0.000 | 0.961 | 0.885 |
| focal | approx_010 | 0.990 | 0.990 | 0.019 | 0.941 | 0.031 | 0.945 | 0.176 | 0.582 | 0.006 | 0.964 | 0.892 |
| focal | independence | 0.994 | 0.994 | 0.019 | 0.941 | 0.032 | 0.926 | 0.000 | 0.000 | 0.000 | 0.960 | 0.880 |
| null | approx_005 | 1.000 | 1.000 | 0.020 | 0.953 | 0.030 | 0.952 | — | — | 0.000 | 0.966 | 0.899 |
| null | approx_010 | 0.995 | 0.995 | 0.020 | 0.955 | 0.030 | 0.954 | — | — | 0.006 | 0.966 | 0.898 |
| null | independence | 0.999 | 0.999 | 0.020 | 0.953 | 0.030 | 0.951 | — | — | 0.000 | 0.966 | 0.900 |
| *max MCSE* |  | 0.0039 | 0.0039 | 0.0005 | 0.0072 | 0.0002 | 0.0017 | 0.0011 | 0.0081 | 0.0005 | 0.0004 | 0.0011 |

`conv_std` is the share of fits with rank-normalized split R-hat <= 1.05 and bulk ESS >= 200 across all sampled parameters (including 3-category ordinal cutpoints); `conv_core` applies the same thresholds to class shares, `at_least == 1` profile probabilities, and correlations.

The last row of each Stage B and Stage C table is the largest Monte Carlo standard error (MCSE) in its column, shown to one more decimal place than the estimates. A cell's MCSE is the standard deviation of the metric across the cell's replicates divided by the square root of the number of replicates (Morris, White & Crowther, 2019, doi:10.1002/sim.8086). Each row of the method comparison averages 8 cells with separate data seeds, so its MCSE is the square root of the summed squared cell MCSEs, divided by 8. For a 0/1 measure such as convergence, 100 replicates give an MCSE of 0.022 at a rate of 0.95 and 0.050 at a rate of 0.50.

### Per-Cell Results (Factorial + MAR Sensitivity)

| cell | method | conv_std | conv_core | max_rhat | min_ess | share_rmse | share_cov95 | prof_rmse | prof_cov95 | act_r | act_pwr | null_fpr | acc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| c01_n300_k2_p8_null_mar05 | approx_005 | 1.00 | 1.00 | 1.003 | 1638 | 0.022 | 0.97 | 0.032 | 0.96 | — | — | 0.000 | 0.988 |
| c01_n300_k2_p8_null_mar05 | approx_010 | 1.00 | 1.00 | 1.005 | 1437 | 0.023 | 0.98 | 0.032 | 0.96 | — | — | 0.001 | 0.988 |
| c01_n300_k2_p8_null_mar05 | independence | 1.00 | 1.00 | 1.003 | 1537 | 0.022 | 0.97 | 0.032 | 0.96 | — | — | 0.000 | 0.988 |
| c02_n1000_k2_p8_null_mar05 | approx_005 | 1.00 | 1.00 | 1.004 | 1810 | 0.011 | 0.98 | 0.018 | 0.95 | — | — | 0.000 | 0.988 |
| c02_n1000_k2_p8_null_mar05 | approx_010 | 1.00 | 1.00 | 1.006 | 961 | 0.011 | 0.97 | 0.018 | 0.95 | — | — | 0.013 | 0.988 |
| c02_n1000_k2_p8_null_mar05 | independence | 1.00 | 1.00 | 1.003 | 1716 | 0.011 | 0.98 | 0.018 | 0.95 | — | — | 0.000 | 0.988 |
| c03_n300_k3_p8_null_mar05 | approx_005 | 1.00 | 1.00 | 1.011 | 489 | 0.032 | 0.95 | 0.047 | 0.96 | — | — | 0.000 | 0.915 |
| c03_n300_k3_p8_null_mar05 | approx_010 | 0.96 | 0.96 | 1.014 | 385 | 0.033 | 0.96 | 0.047 | 0.96 | — | — | 0.000 | 0.913 |
| c03_n300_k3_p8_null_mar05 | independence | 0.99 | 0.99 | 1.011 | 485 | 0.032 | 0.96 | 0.047 | 0.96 | — | — | 0.000 | 0.915 |
| c04_n1000_k3_p8_null_mar05 | approx_005 | 1.00 | 1.00 | 1.008 | 717 | 0.016 | 0.95 | 0.026 | 0.95 | — | — | 0.000 | 0.924 |
| c04_n1000_k3_p8_null_mar05 | approx_010 | 1.00 | 1.00 | 1.012 | 499 | 0.017 | 0.96 | 0.026 | 0.96 | — | — | 0.006 | 0.923 |
| c04_n1000_k3_p8_null_mar05 | independence | 1.00 | 1.00 | 1.007 | 776 | 0.017 | 0.95 | 0.026 | 0.95 | — | — | 0.000 | 0.924 |
| c05_n300_k2_p12_null_mar05 | approx_005 | 1.00 | 1.00 | 1.003 | 2004 | 0.024 | 0.91 | 0.032 | 0.95 | — | — | 0.000 | 0.997 |
| c05_n300_k2_p12_null_mar05 | approx_010 | 1.00 | 1.00 | 1.004 | 1682 | 0.024 | 0.91 | 0.032 | 0.95 | — | — | 0.000 | 0.997 |
| c05_n300_k2_p12_null_mar05 | independence | 1.00 | 1.00 | 1.003 | 1808 | 0.024 | 0.91 | 0.032 | 0.95 | — | — | 0.000 | 0.997 |
| c06_n1000_k2_p12_null_mar05 | approx_005 | 1.00 | 1.00 | 1.004 | 2113 | 0.013 | 0.95 | 0.017 | 0.95 | — | — | 0.001 | 0.997 |
| c06_n1000_k2_p12_null_mar05 | approx_010 | 1.00 | 1.00 | 1.007 | 1066 | 0.013 | 0.96 | 0.018 | 0.95 | — | — | 0.015 | 0.997 |
| c06_n1000_k2_p12_null_mar05 | independence | 1.00 | 1.00 | 1.003 | 2058 | 0.013 | 0.95 | 0.017 | 0.95 | — | — | 0.000 | 0.998 |
| c07_n300_k3_p12_null_mar05 | approx_005 | 1.00 | 1.00 | 1.006 | 893 | 0.027 | 0.94 | 0.042 | 0.95 | — | — | 0.000 | 0.959 |
| c07_n300_k3_p12_null_mar05 | approx_010 | 1.00 | 1.00 | 1.009 | 716 | 0.027 | 0.94 | 0.043 | 0.94 | — | — | 0.000 | 0.959 |
| c07_n300_k3_p12_null_mar05 | independence | 1.00 | 1.00 | 1.007 | 894 | 0.027 | 0.94 | 0.042 | 0.94 | — | — | 0.000 | 0.960 |
| c08_n1000_k3_p12_null_mar05 | approx_005 | 1.00 | 1.00 | 1.005 | 1213 | 0.013 | 0.97 | 0.023 | 0.95 | — | — | 0.000 | 0.961 |
| c08_n1000_k3_p12_null_mar05 | approx_010 | 1.00 | 1.00 | 1.009 | 771 | 0.013 | 0.96 | 0.023 | 0.95 | — | — | 0.011 | 0.961 |
| c08_n1000_k3_p12_null_mar05 | independence | 1.00 | 1.00 | 1.005 | 1259 | 0.013 | 0.96 | 0.023 | 0.95 | — | — | 0.000 | 0.961 |
| c09_n300_k2_p8_focal_mar05 | approx_005 | 1.00 | 1.00 | 1.003 | 1596 | 0.020 | 0.96 | 0.033 | 0.95 | 0.051 | 0.01 | 0.000 | 0.989 |
| c09_n300_k2_p8_focal_mar05 | approx_010 | 1.00 | 1.00 | 1.005 | 1386 | 0.020 | 0.95 | 0.033 | 0.95 | 0.144 | 0.41 | 0.001 | 0.989 |
| c09_n300_k2_p8_focal_mar05 | independence | 1.00 | 1.00 | 1.003 | 1529 | 0.020 | 0.97 | 0.033 | 0.95 | 0.000 | 0.00 | 0.000 | 0.988 |
| c10_n1000_k2_p8_focal_mar05 | approx_005 | 1.00 | 1.00 | 1.004 | 1793 | 0.015 | 0.89 | 0.018 | 0.95 | 0.129 | 0.96 | 0.001 | 0.989 |
| c10_n1000_k2_p8_focal_mar05 | approx_010 | 1.00 | 1.00 | 1.008 | 914 | 0.015 | 0.89 | 0.018 | 0.96 | 0.255 | 1.00 | 0.015 | 0.989 |
| c10_n1000_k2_p8_focal_mar05 | independence | 1.00 | 1.00 | 1.003 | 1733 | 0.015 | 0.88 | 0.018 | 0.95 | 0.000 | 0.00 | 0.000 | 0.988 |
| c11_n300_k3_p8_focal_mar05 | approx_005 | 1.00 | 1.00 | 1.012 | 441 | 0.030 | 0.96 | 0.053 | 0.92 | 0.016 | 0.00 | 0.000 | 0.896 |
| c11_n300_k3_p8_focal_mar05 | approx_010 | 0.92 | 0.92 | 1.014 | 370 | 0.031 | 0.96 | 0.052 | 0.93 | 0.060 | 0.01 | 0.000 | 0.901 |
| c11_n300_k3_p8_focal_mar05 | independence | 0.95 | 0.95 | 1.012 | 445 | 0.030 | 0.96 | 0.054 | 0.91 | 0.000 | 0.00 | 0.000 | 0.894 |
| c12_n1000_k3_p8_focal_mar05 | approx_005 | 1.00 | 1.00 | 1.009 | 633 | 0.018 | 0.92 | 0.034 | 0.86 | 0.049 | 0.06 | 0.000 | 0.906 |
| c12_n1000_k3_p8_focal_mar05 | approx_010 | 1.00 | 1.00 | 1.013 | 440 | 0.017 | 0.94 | 0.030 | 0.93 | 0.153 | 0.53 | 0.008 | 0.919 |
| c12_n1000_k3_p8_focal_mar05 | independence | 1.00 | 1.00 | 1.009 | 644 | 0.018 | 0.92 | 0.036 | 0.82 | 0.000 | 0.00 | 0.000 | 0.899 |
| c13_n300_k2_p12_focal_mar05 | approx_005 | 1.00 | 1.00 | 1.003 | 1943 | 0.019 | 0.96 | 0.033 | 0.95 | 0.058 | 0.08 | 0.000 | 0.996 |
| c13_n300_k2_p12_focal_mar05 | approx_010 | 1.00 | 1.00 | 1.005 | 1578 | 0.019 | 0.96 | 0.033 | 0.95 | 0.158 | 0.51 | 0.001 | 0.996 |
| c13_n300_k2_p12_focal_mar05 | independence | 1.00 | 1.00 | 1.003 | 1768 | 0.019 | 0.96 | 0.033 | 0.95 | 0.000 | 0.00 | 0.000 | 0.996 |
| c14_n1000_k2_p12_focal_mar05 | approx_005 | 1.00 | 1.00 | 1.004 | 2116 | 0.012 | 0.96 | 0.018 | 0.95 | 0.141 | 0.99 | 0.001 | 0.997 |
| c14_n1000_k2_p12_focal_mar05 | approx_010 | 1.00 | 1.00 | 1.007 | 1094 | 0.012 | 0.96 | 0.018 | 0.95 | 0.267 | 1.00 | 0.016 | 0.997 |
| c14_n1000_k2_p12_focal_mar05 | independence | 1.00 | 1.00 | 1.003 | 2060 | 0.012 | 0.96 | 0.018 | 0.95 | 0.000 | 0.00 | 0.000 | 0.997 |
| c15_n300_k3_p12_focal_mar05 | approx_005 | 1.00 | 1.00 | 1.006 | 869 | 0.025 | 0.96 | 0.043 | 0.95 | 0.042 | 0.00 | 0.000 | 0.958 |
| c15_n300_k3_p12_focal_mar05 | approx_010 | 1.00 | 1.00 | 1.008 | 718 | 0.025 | 0.96 | 0.042 | 0.95 | 0.121 | 0.20 | 0.001 | 0.958 |
| c15_n300_k3_p12_focal_mar05 | independence | 1.00 | 1.00 | 1.006 | 890 | 0.025 | 0.96 | 0.043 | 0.94 | 0.000 | 0.00 | 0.000 | 0.956 |
| c16_n1000_k3_p12_focal_mar05 | approx_005 | 1.00 | 1.00 | 1.005 | 1181 | 0.014 | 0.92 | 0.023 | 0.95 | 0.121 | 0.95 | 0.000 | 0.961 |
| c16_n1000_k3_p12_focal_mar05 | approx_010 | 1.00 | 1.00 | 1.009 | 732 | 0.014 | 0.91 | 0.023 | 0.95 | 0.246 | 0.99 | 0.010 | 0.962 |
| c16_n1000_k3_p12_focal_mar05 | independence | 1.00 | 1.00 | 1.005 | 1228 | 0.014 | 0.92 | 0.024 | 0.94 | 0.000 | 0.00 | 0.000 | 0.959 |
| c17_n300_k2_p8_block_mar05 | approx_005 | 1.00 | 1.00 | 1.003 | 1700 | 0.020 | 0.96 | 0.033 | 0.94 | 0.043 | 0.01 | 0.000 | 0.989 |
| c17_n300_k2_p8_block_mar05 | approx_010 | 1.00 | 1.00 | 1.005 | 1509 | 0.020 | 0.97 | 0.033 | 0.95 | 0.130 | 0.24 | 0.000 | 0.990 |
| c17_n300_k2_p8_block_mar05 | independence | 1.00 | 1.00 | 1.003 | 1621 | 0.020 | 0.96 | 0.033 | 0.94 | 0.000 | 0.00 | 0.000 | 0.990 |
| c18_n1000_k2_p8_block_mar05 | approx_005 | 1.00 | 1.00 | 1.004 | 1801 | 0.013 | 0.92 | 0.018 | 0.95 | 0.118 | 0.95 | 0.000 | 0.989 |
| c18_n1000_k2_p8_block_mar05 | approx_010 | 1.00 | 1.00 | 1.007 | 906 | 0.012 | 0.92 | 0.018 | 0.95 | 0.240 | 1.00 | 0.016 | 0.989 |
| c18_n1000_k2_p8_block_mar05 | independence | 1.00 | 1.00 | 1.003 | 1770 | 0.013 | 0.92 | 0.018 | 0.95 | 0.000 | 0.00 | 0.000 | 0.989 |
| c19_n300_k3_p8_block_mar05 | approx_005 | 0.98 | 0.98 | 1.011 | 471 | 0.031 | 0.97 | 0.049 | 0.94 | 0.028 | 0.00 | 0.000 | 0.913 |
| c19_n300_k3_p8_block_mar05 | approx_010 | 0.93 | 0.93 | 1.015 | 389 | 0.031 | 0.97 | 0.049 | 0.95 | 0.086 | 0.02 | 0.001 | 0.914 |
| c19_n300_k3_p8_block_mar05 | independence | 0.97 | 0.97 | 1.013 | 469 | 0.031 | 0.97 | 0.050 | 0.94 | 0.000 | 0.00 | 0.000 | 0.912 |
| c20_n1000_k3_p8_block_mar05 | approx_005 | 1.00 | 1.00 | 1.009 | 632 | 0.017 | 0.92 | 0.030 | 0.91 | 0.077 | 0.27 | 0.006 | 0.920 |
| c20_n1000_k3_p8_block_mar05 | approx_010 | 0.97 | 0.97 | 1.013 | 417 | 0.017 | 0.92 | 0.029 | 0.94 | 0.176 | 0.77 | 0.012 | 0.923 |
| c20_n1000_k3_p8_block_mar05 | independence | 1.00 | 1.00 | 1.008 | 689 | 0.017 | 0.93 | 0.032 | 0.90 | 0.000 | 0.00 | 0.000 | 0.917 |
| c21_n300_k2_p12_block_mar05 | approx_005 | 1.00 | 1.00 | 1.003 | 2029 | 0.021 | 0.95 | 0.032 | 0.95 | 0.047 | 0.02 | 0.000 | 0.997 |
| c21_n300_k2_p12_block_mar05 | approx_010 | 1.00 | 1.00 | 1.005 | 1667 | 0.021 | 0.96 | 0.032 | 0.95 | 0.139 | 0.36 | 0.001 | 0.997 |
| c21_n300_k2_p12_block_mar05 | independence | 1.00 | 1.00 | 1.003 | 1884 | 0.021 | 0.96 | 0.032 | 0.95 | 0.000 | 0.00 | 0.000 | 0.997 |
| c22_n1000_k2_p12_block_mar05 | approx_005 | 1.00 | 1.00 | 1.004 | 2139 | 0.011 | 0.98 | 0.018 | 0.95 | 0.125 | 0.98 | 0.000 | 0.998 |
| c22_n1000_k2_p12_block_mar05 | approx_010 | 1.00 | 1.00 | 1.007 | 1061 | 0.011 | 0.98 | 0.018 | 0.95 | 0.247 | 1.00 | 0.016 | 0.997 |
| c22_n1000_k2_p12_block_mar05 | independence | 1.00 | 1.00 | 1.003 | 2066 | 0.011 | 0.98 | 0.018 | 0.95 | 0.000 | 0.00 | 0.000 | 0.998 |
| c23_n300_k3_p12_block_mar05 | approx_005 | 1.00 | 1.00 | 1.006 | 924 | 0.024 | 0.96 | 0.042 | 0.95 | 0.039 | 0.00 | 0.000 | 0.960 |
| c23_n300_k3_p12_block_mar05 | approx_010 | 1.00 | 1.00 | 1.009 | 729 | 0.024 | 0.95 | 0.042 | 0.95 | 0.116 | 0.14 | 0.001 | 0.961 |
| c23_n300_k3_p12_block_mar05 | independence | 1.00 | 1.00 | 1.006 | 931 | 0.024 | 0.95 | 0.042 | 0.94 | 0.000 | 0.00 | 0.000 | 0.960 |
| c24_n1000_k3_p12_block_mar05 | approx_005 | 1.00 | 1.00 | 1.005 | 1197 | 0.015 | 0.94 | 0.023 | 0.95 | 0.108 | 0.85 | 0.001 | 0.963 |
| c24_n1000_k3_p12_block_mar05 | approx_010 | 1.00 | 1.00 | 1.009 | 728 | 0.015 | 0.94 | 0.023 | 0.95 | 0.221 | 0.97 | 0.011 | 0.963 |
| c24_n1000_k3_p12_block_mar05 | independence | 1.00 | 1.00 | 1.005 | 1257 | 0.015 | 0.93 | 0.023 | 0.95 | 0.000 | 0.00 | 0.000 | 0.962 |
| c25_n500_k2_p8_focal_mar00 | approx_005 | 1.00 | 1.00 | 1.003 | 2123 | 0.018 | 0.94 | 0.025 | 0.95 | 0.086 | 0.49 | 0.000 | 0.991 |
| c25_n500_k2_p8_focal_mar00 | approx_010 | 1.00 | 1.00 | 1.005 | 1416 | 0.018 | 0.94 | 0.025 | 0.95 | 0.205 | 0.94 | 0.007 | 0.991 |
| c25_n500_k2_p8_focal_mar00 | independence | 1.00 | 1.00 | 1.003 | 1953 | 0.018 | 0.94 | 0.025 | 0.95 | 0.000 | 0.00 | 0.000 | 0.990 |
| c26_n500_k2_p8_focal_mar15 | approx_005 | 1.00 | 1.00 | 1.005 | 1047 | 0.016 | 0.96 | 0.028 | 0.95 | 0.063 | 0.16 | 0.000 | 0.981 |
| c26_n500_k2_p8_focal_mar15 | approx_010 | 0.99 | 0.99 | 1.008 | 851 | 0.016 | 0.96 | 0.028 | 0.95 | 0.167 | 0.61 | 0.002 | 0.982 |
| c26_n500_k2_p8_focal_mar15 | independence | 1.00 | 1.00 | 1.005 | 1024 | 0.016 | 0.98 | 0.028 | 0.94 | 0.000 | 0.00 | 0.000 | 0.981 |
| *max MCSE* |  | 0.027 | 0.027 | 0.0008 | 38.1 | 0.0019 | 0.033 | 0.0009 | 0.007 | 0.0038 | 0.034 | 0.0028 | 0.0024 |

## 5. Stage C: Prior Sensitivity & Class-Absorption Stress Test ($K = 3$ Focal, $R_{\text{sim}} = 50$)

| n | p | sr | df | conv_std | collapse | switch_rate | mh_accept | share_rmse | prof_rmse | act_r | act_pwr | null_fpr | class_acc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
|  300 |  8 | 0.02 | 2506.0 | 0.98 | 0.00 | 0.00 | 0.97 | 0.029 | 0.051 | 0.003 | 0.00 | 0.000 | 0.903 |
|  300 |  8 | 0.05 | 406.0 | 1.00 | 0.00 | 0.00 | 0.94 | 0.029 | 0.053 | 0.015 | 0.00 | 0.000 | 0.902 |
|  300 |  8 | 0.10 | 106.0 | 0.94 | 0.00 | 0.00 | 0.93 | 0.031 | 0.049 | 0.060 | 0.00 | 0.000 | 0.906 |
|  300 |  8 | 0.20 | 31.0 | 0.56 | 0.00 | 0.00 | 0.92 | 0.031 | 0.049 | 0.141 | 0.12 | 0.005 | 0.909 |
|  300 |  8 | 0.35 | 14.2 | 0.00 | 0.00 | 0.06 | 0.91 | 0.032 | 0.053 | 0.212 | 0.25 | 0.015 | 0.905 |
|  300 | 16 | 0.02 | 2514.0 | 1.00 | 0.00 | 0.00 | 0.97 | 0.022 | 0.040 | 0.010 | 0.00 | 0.000 | 0.979 |
|  300 | 16 | 0.05 | 414.0 | 1.00 | 0.00 | 0.00 | 0.94 | 0.023 | 0.042 | 0.051 | 0.01 | 0.000 | 0.980 |
|  300 | 16 | 0.10 | 114.0 | 1.00 | 0.00 | 0.00 | 0.91 | 0.021 | 0.041 | 0.153 | 0.51 | 0.001 | 0.979 |
|  300 | 16 | 0.20 | 39.0 | 0.74 | 0.00 | 0.00 | 0.90 | 0.024 | 0.042 | 0.257 | 0.83 | 0.015 | 0.976 |
|  300 | 16 | 0.35 | 22.2 | 0.30 | 0.00 | 0.00 | 0.90 | 0.023 | 0.041 | 0.302 | 0.87 | 0.025 | 0.979 |
| 1000 |  8 | 0.02 | 2506.0 | 1.00 | 0.00 | 0.00 | 0.98 | 0.017 | 0.036 | 0.009 | 0.00 | 0.000 | 0.902 |
| 1000 |  8 | 0.05 | 406.0 | 1.00 | 0.00 | 0.00 | 0.97 | 0.021 | 0.035 | 0.048 | 0.04 | 0.000 | 0.903 |
| 1000 |  8 | 0.10 | 106.0 | 1.00 | 0.00 | 0.00 | 0.97 | 0.018 | 0.032 | 0.152 | 0.52 | 0.007 | 0.917 |
| 1000 |  8 | 0.20 | 31.0 | 0.64 | 0.00 | 0.00 | 0.97 | 0.014 | 0.029 | 0.284 | 0.82 | 0.034 | 0.923 |
| 1000 |  8 | 0.35 | 14.2 | 0.16 | 0.00 | 0.00 | 0.97 | 0.018 | 0.028 | 0.317 | 0.85 | 0.041 | 0.922 |
| 1000 | 16 | 0.02 | 2514.0 | 1.00 | 0.00 | 0.00 | 0.98 | 0.013 | 0.023 | 0.032 | 0.14 | 0.000 | 0.980 |
| 1000 | 16 | 0.05 | 414.0 | 1.00 | 0.00 | 0.00 | 0.97 | 0.013 | 0.023 | 0.135 | 0.99 | 0.000 | 0.981 |
| 1000 | 16 | 0.10 | 114.0 | 1.00 | 0.00 | 0.00 | 0.96 | 0.015 | 0.022 | 0.264 | 1.00 | 0.015 | 0.981 |
| 1000 | 16 | 0.20 | 39.0 | 1.00 | 0.00 | 0.00 | 0.96 | 0.013 | 0.023 | 0.338 | 1.00 | 0.036 | 0.980 |
| 1000 | 16 | 0.35 | 22.2 | 0.98 | 0.00 | 0.00 | 0.96 | 0.013 | 0.023 | 0.354 | 1.00 | 0.044 | 0.980 |
| *max MCSE* |  |  |  | 0.071 | 0.000 | 0.034 | 0.002 | 0.0029 | 0.0015 | 0.0144 | 0.049 | 0.0064 | 0.0033 |

The last row is the largest MCSE in each column (50 replicates per cell; see Section 4).

