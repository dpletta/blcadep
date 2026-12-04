# Formal Mathematical Verification of `blcadep` (Lean 4 + Mathlib4)

This directory contains machine-checked proofs in Lean 4 (`v4.36.0`) and Mathlib4 (`v4.36.0`) establishing the mathematical validity of the model, priors, Gibbs conditionals, parameter-expanded Metropolis–Hastings step, and label-alignment steps implemented in `R/`.

## Verification Command

```sh
cd formal
lake build
lake env lean BlcadepFormal/VerifyAxioms.lean
```

Every theorem uses only Lean's standard foundational axioms (`propext`, `Classical.choice`, `Quot.sound`) with zero `sorry`s and zero custom axioms.

## Theorem-to-Code Mapping

| Lean Module | R Source | Verified Properties |
|---|---|---|
| `BlcadepFormal/Thresholds.lean` | `R/sampler.R` (`item_bounds`, lines 4–13, 48–52, 94–98), `R/initialize.R` (lines 39–43), `R/summary.R` (lines 35–38) | Disjoint binary/3-category partitions of `ℝ`; concrete standard-normal `ProbitCDF` instance; `1 - Φ(c - μ) = Φ(μ - c)`; valid ordinal category probabilities; standard-normal pushforward equivalence with `BayesLCA` `Beta(1,1)` prior; exact EM initialization inversion (`q₀ - q₂ > 0`); positive scale invariance of truncation intervals; exact bounded uniform full-conditional support and non-emptiness for ordinal thresholds. |
| `BlcadepFormal/GaussianConditionals.lean` | `R/sampler.R` (lines 15–27, 82–111) | Positive precision diagonals (`Q_{jj} > 0`); cancellation of the `e_j` term in single-site latent conditionals and completion of the square; class log-weight quadratic factorization and log-sum-exp shift invariance; positive definiteness of `n_h Q + I` (including `n_h = 0`); posterior mean completion of the square; Cholesky factor invertibility and `U⁻¹ (Uᵀ)⁻¹ = U⁻¹ (U⁻¹)ᵀ = A⁻¹`. |
| `BlcadepFormal/CorrelationPrior.lean` | `R/blca.R` (line 54), `R/dependence.R` (lines 7–28) | Inverse-Wishart propriety `df = p - 2 + 1/s_r^2 > p - 1`; 2×2 Bartlett/Cholesky inverse correlation formula; FTC proof of exact marginal correlation density normalization (`1`), zero mean (`0`), and exact variance `1 / (df - p + 2) = s_r^2` for all `s_r ∈ (0, 1)`. |
| `BlcadepFormal/ParameterExpansion.lean` | `R/sampler.R` (`update_correlation`, lines 32–53) | Positive definiteness, diagonal, `cov2cor(Σ) = R`, determinant, and inverse trace of `Σ = D R D`; upper-triangular Jacobian `2^p ∏ d_j^p` and exponent `-(df + 1)`; 1D `Gamma(df/2, 1)` transform for `scale = sqrt(q / (2 γ))`; scaled residual invariance; exact Inverse-Wishart proposal cancellation and MH `log_ratio`; pointwise detailed balance on `{τ_j < threshold_max}`; stationary derivative `K - ∑ μ_{hj}^2` at `ratio = 1`. |
| `BlcadepFormal/LabelAlignment.lean` | `R/align.R` (lines 17–46) | LSAP squared-distance cost identity and non-negativity; simultaneous relabeling `(shares ∘ σ, mu ∘ σ, σ⁻¹ ∘ z)` invariance of per-participant parameters and complete-data log-likelihood. |
