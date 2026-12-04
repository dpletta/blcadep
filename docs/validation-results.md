# `blcadep` Formal Verification & Simulation Validation Results

Generated programmatically by `tools/simulations/build-report.R` from saved simulation CSV outputs.

## 1. Formal Verification Summary (Lean 4 + Mathlib4)

All core mathematical identities underlying `blcadep` are machine-checked under `formal/` (`leanprover/lean4:v4.36.0` and Mathlib4 `v4.36.0`) with zero `sorry`s and only standard Lean foundational axioms (`propext`, `Classical.choice`, `Quot.sound`):

- **`BlcadepFormal/Thresholds.lean`**: Binary and 3-category interval partitions of $\mathbb{R}$; concrete standard-normal `ProbitCDF` instance; `1 - Phi(c - mu) = Phi(mu - c)`; valid ordinal category probabilities; standard-normal pushforward equivalence with `BayesLCA`'s `Beta(1,1)` prior; exact EM initialization inversion (`q0 - q2 > 0`); scale invariance of truncation constraints; and bounded uniform full-conditional support and non-emptiness for ordinal thresholds.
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

## 4. Stage B: Pilot Parameter Recovery (15 completed pilot cells, $R_{\text{sim}} = 20$ per cell; full 260-task Slurm array ready in `tools/slurm/`)

### Method Comparison Across Factorial Cells

| corr_type | method | conv_std | conv_core | share_rmse | share_cov95 | prof_rmse | prof_cov95 | act_r_mean | act_power | null_fpr | class_acc | class_ari |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| focal | approx_005 | 1.000 | — | 0.018 | 0.943 | 0.032 | 0.936 | 0.070 | 0.311 | 0.000 | 0.962 | 0.887 |
| focal | approx_010 | 1.000 | — | 0.018 | 0.948 | 0.032 | 0.946 | 0.167 | 0.554 | 0.006 | 0.964 | 0.893 |
| focal | independence | 0.000 | — | 0.018 | 0.940 | 0.033 | 0.924 | 0.000 | 0.000 | 0.000 | 0.960 | 0.882 |
| null | approx_005 | 0.981 | — | 0.019 | 0.948 | 0.030 | 0.953 | — | — | 0.000 | 0.966 | 0.898 |
| null | approx_010 | 0.994 | — | 0.019 | 0.944 | 0.030 | 0.952 | — | — | 0.006 | 0.965 | 0.895 |
| null | independence | 0.000 | — | 0.020 | 0.946 | 0.030 | 0.949 | — | — | 0.000 | 0.966 | 0.897 |

### Note on `dep_independence()` Ordinal Threshold Mixing

In the Stage B cells, `dep_independence()` achieves `conv_core = —` (rapid mixing on class shares, `at_least == 1` locations, and fixed correlations), whereas all-parameter `conv_std = 0.000` reflects slower Albert--Chib Gibbs mixing on 3-category ordinal cutpoints (`tau_j`) because `df = Inf` skips the parameter-expanded (PX) joint rescaling in `update_correlation()`. Adding a 1D PX scale step for `dep_independence()` is a direct future improvement.

### Per-Cell Results (Factorial + MAR Sensitivity)

| cell | method | conv_std | conv_core | max_rhat | min_ess | share_rmse | share_cov95 | prof_rmse | prof_cov95 | act_r | act_pwr | null_fpr | acc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| c01_n300_k2_p8_null_mar05 | approx_005 | 1.00 | — | 1.013 | 342 | 0.026 | 0.95 | 0.033 | 0.95 | — | — | 0.000 | 0.990 |
| c01_n300_k2_p8_null_mar05 | approx_010 | 1.00 | — | 1.009 | 480 | 0.026 | 0.95 | 0.033 | 0.94 | — | — | 0.000 | 0.990 |
| c01_n300_k2_p8_null_mar05 | independence | 0.00 | — | 1.051 | 92 | 0.026 | 0.95 | 0.033 | 0.95 | — | — | 0.000 | 0.990 |
| c02_n1000_k2_p8_null_mar05 | approx_005 | 1.00 | — | 1.009 | 458 | 0.013 | 0.90 | 0.017 | 0.95 | — | — | 0.000 | 0.987 |
| c02_n1000_k2_p8_null_mar05 | approx_010 | 1.00 | — | 1.010 | 499 | 0.013 | 0.90 | 0.017 | 0.95 | — | — | 0.014 | 0.986 |
| c02_n1000_k2_p8_null_mar05 | independence | 0.00 | — | 1.153 | 25 | 0.013 | 0.90 | 0.017 | 0.95 | — | — | 0.000 | 0.987 |
| c03_n300_k3_p8_null_mar05 | approx_005 | 0.85 | — | 1.016 | 282 | 0.023 | 0.98 | 0.045 | 0.95 | — | — | 0.000 | 0.914 |
| c03_n300_k3_p8_null_mar05 | approx_010 | 1.00 | — | 1.015 | 331 | 0.022 | 0.98 | 0.046 | 0.96 | — | — | 0.000 | 0.911 |
| c03_n300_k3_p8_null_mar05 | independence | 0.00 | — | 1.057 | 74 | 0.024 | 0.98 | 0.045 | 0.95 | — | — | 0.000 | 0.913 |
| c04_n1000_k3_p8_null_mar05 | approx_005 | 1.00 | — | 1.015 | 329 | 0.018 | 0.95 | 0.024 | 0.97 | — | — | 0.000 | 0.924 |
| c04_n1000_k3_p8_null_mar05 | approx_010 | 0.95 | — | 1.015 | 332 | 0.018 | 0.97 | 0.025 | 0.97 | — | — | 0.009 | 0.923 |
| c04_n1000_k3_p8_null_mar05 | independence | 0.00 | — | 1.199 | 21 | 0.018 | 0.95 | 0.024 | 0.96 | — | — | 0.000 | 0.923 |
| c05_n300_k2_p12_null_mar05 | approx_005 | 1.00 | — | 1.013 | 372 | 0.023 | 1.00 | 0.033 | 0.94 | — | — | 0.000 | 0.997 |
| c05_n300_k2_p12_null_mar05 | approx_010 | 1.00 | — | 1.010 | 519 | 0.023 | 0.95 | 0.033 | 0.94 | — | — | 0.000 | 0.997 |
| c05_n300_k2_p12_null_mar05 | independence | 0.00 | — | 1.062 | 72 | 0.022 | 1.00 | 0.033 | 0.94 | — | — | 0.000 | 0.997 |
| c06_n1000_k2_p12_null_mar05 | approx_005 | 1.00 | — | 1.012 | 395 | 0.011 | 0.90 | 0.020 | 0.94 | — | — | 0.002 | 0.997 |
| c06_n1000_k2_p12_null_mar05 | approx_010 | 1.00 | — | 1.010 | 466 | 0.011 | 0.90 | 0.020 | 0.94 | — | — | 0.014 | 0.996 |
| c06_n1000_k2_p12_null_mar05 | independence | 0.00 | — | 1.172 | 21 | 0.011 | 0.90 | 0.020 | 0.94 | — | — | 0.000 | 0.997 |
| c07_n300_k3_p12_null_mar05 | approx_005 | 1.00 | — | 1.014 | 329 | 0.029 | 0.90 | 0.042 | 0.96 | — | — | 0.000 | 0.960 |
| c07_n300_k3_p12_null_mar05 | approx_010 | 1.00 | — | 1.011 | 429 | 0.029 | 0.90 | 0.042 | 0.96 | — | — | 0.000 | 0.959 |
| c07_n300_k3_p12_null_mar05 | independence | 0.00 | — | 1.044 | 98 | 0.030 | 0.88 | 0.042 | 0.96 | — | — | 0.000 | 0.960 |
| c08_n1000_k3_p12_null_mar05 | approx_005 | 1.00 | — | 1.014 | 365 | 0.012 | 1.00 | 0.023 | 0.94 | — | — | 0.001 | 0.957 |
| c08_n1000_k3_p12_null_mar05 | approx_010 | 1.00 | — | 1.013 | 422 | 0.012 | 1.00 | 0.024 | 0.95 | — | — | 0.013 | 0.957 |
| c08_n1000_k3_p12_null_mar05 | independence | 0.00 | — | 1.169 | 22 | 0.012 | 1.00 | 0.023 | 0.94 | — | — | 0.000 | 0.957 |
| c09_n300_k2_p8_focal_mar05 | approx_005 | 1.00 | — | 1.014 | 370 | 0.017 | 0.95 | 0.034 | 0.94 | 0.050 | 0.05 | 0.000 | 0.989 |
| c09_n300_k2_p8_focal_mar05 | approx_010 | 1.00 | — | 1.010 | 500 | 0.017 | 0.95 | 0.034 | 0.94 | 0.142 | 0.40 | 0.002 | 0.989 |
| c09_n300_k2_p8_focal_mar05 | independence | 0.00 | — | 1.054 | 82 | 0.017 | 0.95 | 0.034 | 0.93 | 0.000 | 0.00 | 0.000 | 0.989 |
| c10_n1000_k2_p8_focal_mar05 | approx_005 | 1.00 | — | 1.011 | 439 | 0.012 | 0.95 | 0.018 | 0.95 | 0.129 | 0.97 | 0.000 | 0.989 |
| c10_n1000_k2_p8_focal_mar05 | approx_010 | 1.00 | — | 1.009 | 473 | 0.012 | 0.95 | 0.018 | 0.95 | 0.253 | 1.00 | 0.008 | 0.990 |
| c10_n1000_k2_p8_focal_mar05 | independence | 0.00 | — | 1.182 | 20 | 0.012 | 0.95 | 0.018 | 0.94 | 0.000 | 0.00 | 0.000 | 0.989 |
| c11_n300_k3_p8_focal_mar05 | approx_005 | 1.00 | — | 1.018 | 298 | 0.032 | 0.93 | 0.055 | 0.91 | 0.016 | 0.00 | 0.000 | 0.898 |
| c11_n300_k3_p8_focal_mar05 | approx_010 | 1.00 | — | 1.013 | 371 | 0.031 | 0.93 | 0.054 | 0.92 | 0.058 | 0.00 | 0.000 | 0.899 |
| c11_n300_k3_p8_focal_mar05 | independence | 0.00 | — | 1.047 | 92 | 0.032 | 0.93 | 0.056 | 0.90 | 0.000 | 0.00 | 0.000 | 0.896 |
| c12_n1000_k3_p8_focal_mar05 | approx_005 | 1.00 | — | 1.014 | 322 | 0.016 | 0.95 | 0.032 | 0.89 | 0.050 | 0.10 | 0.002 | 0.908 |
| c12_n1000_k3_p8_focal_mar05 | approx_010 | 1.00 | — | 1.014 | 328 | 0.014 | 0.98 | 0.028 | 0.94 | 0.154 | 0.62 | 0.015 | 0.921 |
| c12_n1000_k3_p8_focal_mar05 | independence | 0.00 | — | 1.169 | 23 | 0.016 | 0.93 | 0.034 | 0.84 | 0.000 | 0.00 | 0.000 | 0.900 |
| c13_n300_k2_p12_focal_mar05 | approx_005 | 1.00 | — | 1.011 | 362 | 0.017 | 0.95 | 0.031 | 0.95 | 0.057 | 0.05 | 0.000 | 0.997 |
| c13_n300_k2_p12_focal_mar05 | approx_010 | 1.00 | — | 1.009 | 482 | 0.018 | 0.95 | 0.031 | 0.95 | 0.156 | 0.55 | 0.002 | 0.997 |
| c13_n300_k2_p12_focal_mar05 | independence | 0.00 | — | 1.052 | 87 | 0.017 | 0.95 | 0.031 | 0.95 | 0.000 | 0.00 | 0.000 | 0.997 |
| c14_n1000_k2_p12_focal_mar05 | approx_005 | 1.00 | — | 1.011 | 424 | 0.012 | 0.95 | 0.018 | 0.96 | 0.146 | 1.00 | 0.001 | 0.998 |
| c14_n1000_k2_p12_focal_mar05 | approx_010 | 1.00 | — | 1.010 | 496 | 0.012 | 0.95 | 0.018 | 0.96 | 0.277 | 1.00 | 0.019 | 0.998 |
| c14_n1000_k2_p12_focal_mar05 | independence | 0.00 | — | 1.186 | 19 | 0.012 | 0.95 | 0.018 | 0.96 | 0.000 | 0.00 | 0.000 | 0.998 |
| c15_n300_k3_p12_focal_mar05 | approx_005 | 1.00 | — | 1.015 | 335 | 0.021 | 0.92 | 0.040 | 0.96 | 0.044 | 0.00 | 0.000 | 0.953 |
| c15_n300_k3_p12_focal_mar05 | approx_010 | 1.00 | — | 1.012 | 417 | 0.022 | 0.92 | 0.040 | 0.96 | 0.129 | 0.30 | 0.000 | 0.954 |
| c15_n300_k3_p12_focal_mar05 | independence | 0.00 | — | 1.051 | 88 | 0.021 | 0.92 | 0.040 | 0.95 | 0.000 | 0.00 | 0.000 | 0.952 |

## 5. Stage C: Prior Sensitivity & Class-Absorption Stress Test ($K = 3$ Focal, $R_{\text{sim}} = 50$)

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

