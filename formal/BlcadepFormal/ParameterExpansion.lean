import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Diagonal
import Mathlib.Data.Matrix.Mul
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.Star.Real

/-!
# Parameter-Expanded Data Augmentation (PX-DA) and Metropolis-Hastings Step

This module formalizes `update_correlation()` in `R/sampler.R` (lines 93-134):
* Decomposition `Σ = D * R * D` (`covFromCorr`) and `cov2cor(Σ) = R`.
* Determinant `det Σ = det R * ∏_j d_j^2` and trace `tr(Σ⁻¹) = ∑_j (R⁻¹)_{jj} / d_j^2`.
* Exact Jacobian of `(d, R) ↦ Σ` over upper-triangular entries: `2^p * ∏_j d_j^p`,
  yielding the inverse-Gamma exponent `-(df + 1)` and exact `Gamma(df/2, 1)` transform
  for `scale = sqrt(diag(precision) / (2 * rgamma))` (line 103).
* Invariance of scaled residuals `errors`, cancellation of the Inverse-Wishart proposal
  kernel, exact MH `log_ratio` (lines 118-127), pointwise detailed balance, and the
  stationary derivative at `ratio = 1`.
-/

namespace BlcadepFormal

open Matrix BigOperators

section CovarianceDecomposition

variable {p : ℕ}

/-- `Σ = D * R * D` where `D = diagonal d` and `R` is a correlation matrix. -/
noncomputable def covFromCorr (d : Fin p → ℝ) (R : Matrix (Fin p) (Fin p) ℝ) :
    Matrix (Fin p) (Fin p) ℝ :=
  Matrix.diagonal d * R * Matrix.diagonal d

lemma covFromCorr_apply (d : Fin p → ℝ) (R : Matrix (Fin p) (Fin p) ℝ) (i j : Fin p) :
    covFromCorr d R i j = d i * R i j * d j := by
  simp [covFromCorr, Matrix.mul_apply, Matrix.diagonal_apply]

theorem covFromCorr_posDef {d : Fin p → ℝ} (hd : ∀ j, 0 < d j)
    {R : Matrix (Fin p) (Fin p) ℝ} (hR : R.PosDef) :
    (covFromCorr d R).PosDef := by
  rw [Matrix.posDef_iff_dotProduct_mulVec]
  refine ⟨?_, fun x hx => ?_⟩
  · have hRsym : Rᵀ = R := hR.isHermitian
    change (covFromCorr d R)ᵀ = covFromCorr d R
    unfold covFromCorr
    rw [Matrix.transpose_mul, Matrix.transpose_mul, Matrix.diagonal_transpose, hRsym,
      Matrix.mul_assoc]
  · let y : Fin p → ℝ := fun j => d j * x j
    have hy : y ≠ 0 := by
      intro hy0
      apply hx
      ext j
      have h0 : d j * x j = 0 := congrFun hy0 j
      exact (mul_eq_zero.mp h0).resolve_left (hd j).ne'
    have hquad : star x ⬝ᵥ ((covFromCorr d R) *ᵥ x) = star y ⬝ᵥ (R *ᵥ y) := by
      simp only [star_trivial, dotProduct, mulVec, covFromCorr_apply, y]
      simp only [Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      ring
    rw [hquad]
    exact hR.dotProduct_mulVec_pos hy

theorem covFromCorr_diag (d : Fin p → ℝ) {R : Matrix (Fin p) (Fin p) ℝ}
    (hRdiag : ∀ j, R j j = 1) (j : Fin p) :
    covFromCorr d R j j = d j ^ 2 := by
  rw [covFromCorr_apply, hRdiag j]
  ring

/-- `stats::cov2cor(Σ) = R` (`R/sampler.R` line 129). -/
theorem covFromCorr_cov2cor {d : Fin p → ℝ} (hd : ∀ j, 0 < d j)
    {R : Matrix (Fin p) (Fin p) ℝ} (hRdiag : ∀ j, R j j = 1) (i j : Fin p) :
    covFromCorr d R i j / Real.sqrt (covFromCorr d R i i * covFromCorr d R j j) = R i j := by
  rw [covFromCorr_apply, covFromCorr_diag d hRdiag i, covFromCorr_diag d hRdiag j]
  have hprod : d i ^ 2 * d j ^ 2 = (d i * d j) ^ 2 := by ring
  rw [hprod, Real.sqrt_sq (mul_pos (hd i) (hd j)).le]
  have hdi : d i ≠ 0 := (hd i).ne'
  have hdj : d j ≠ 0 := (hd j).ne'
  field_simp [hdi, hdj]

theorem covFromCorr_det (d : Fin p → ℝ) (R : Matrix (Fin p) (Fin p) ℝ) :
    (covFromCorr d R).det = R.det * ∏ j : Fin p, d j ^ 2 := by
  unfold covFromCorr
  rw [det_mul, det_mul, det_diagonal]
  have hsq : (∏ j : Fin p, d j) * (∏ j : Fin p, d j) = ∏ j : Fin p, d j ^ 2 := by
    rw [← Finset.prod_mul_distrib]
    refine Finset.prod_congr rfl fun j _ => (sq (d j)).symm
  calc
    (∏ i : Fin p, d i) * R.det * (∏ i : Fin p, d i)
        = R.det * ((∏ i : Fin p, d i) * (∏ i : Fin p, d i)) := by ring
    _ = R.det * ∏ j : Fin p, d j ^ 2 := by rw [hsq]

theorem covFromCorr_inv_trace {d : Fin p → ℝ} (_hd : ∀ j, d j ≠ 0)
    {R : Matrix (Fin p) (Fin p) ℝ} (_hR : IsUnit R.det) :
    (covFromCorr d R)⁻¹.trace = ∑ j : Fin p, (R⁻¹) j j / d j ^ 2 := by
  have hring : Ring.inverse d = fun j => (d j)⁻¹ := by
    let u : (Fin p → ℝ)ˣ :=
      ⟨d, fun j => (d j)⁻¹, by ext j; exact mul_inv_cancel₀ (_hd j),
        by ext j; exact inv_mul_cancel₀ (_hd j)⟩
    exact Ring.inverse_unit u
  have hinv : (covFromCorr d R)⁻¹ =
      Matrix.diagonal (fun j => (d j)⁻¹) * R⁻¹ * Matrix.diagonal (fun j => (d j)⁻¹) := by
    unfold covFromCorr
    rw [Matrix.mul_assoc, Matrix.mul_inv_rev, Matrix.mul_inv_rev, inv_diagonal, hring,
      Matrix.mul_assoc]
  rw [hinv, Matrix.trace]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp only [Matrix.diag_apply, Matrix.mul_apply, Matrix.diagonal_apply]
  have hinner : ∀ x : Fin p,
      (∑ x_1 : Fin p, (if j = x_1 then (d j)⁻¹ else 0) * R⁻¹ x_1 x) *
        (if x = j then (d x)⁻¹ else 0) =
      if x = j then (d j)⁻¹ * R⁻¹ j j * (d j)⁻¹ else 0 := by
    intro x
    by_cases hxj : x = j
    · subst hxj
      simp
    · simp [hxj]
  simp_rw [hinner, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  rw [div_eq_mul_inv, sq, _root_.mul_inv_rev]
  ring

end CovarianceDecomposition

section JacobianAndGammaDraw

/-- Strict upper-triangular index pairs `{(j, l) : j < l}`. -/
def strictUpperPairs (p : ℕ) : Finset (Fin p × Fin p) :=
  Finset.univ.filter fun pair => pair.1 < pair.2

/-- Exact Jacobian product over diagonal scales and upper-triangular correlation entries:
`(∏_j 2 d_j) * (∏_{j < l} d_j d_l) = 2^p * ∏_j d_j^p`. -/
theorem drd_jacobian_product {p : ℕ} {d : Fin p → ℝ} (hd : ∀ j, 0 ≤ d j) :
    (∏ j : Fin p, 2 * d j) * (∏ pair ∈ strictUpperPairs p, d pair.1 * d pair.2) =
      (2 : ℝ) ^ p * ∏ j : Fin p, d j ^ p := by
  have h2 : ∏ j : Fin p, 2 * d j = (2 : ℝ) ^ p * ∏ j : Fin p, d j := by
    rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_fin]
  rw [h2, mul_assoc]
  congr 1
  set U := strictUpperPairs p
  set L : Finset (Fin p × Fin p) := Finset.univ.filter fun pair => pair.2 < pair.1
  set O : Finset (Fin p × Fin p) := Finset.univ.filter fun pair => pair.1 ≠ pair.2
  have hdisj_UL : Disjoint U L := by
    rw [Finset.disjoint_left]
    intro x hxU hxL
    simp only [U, strictUpperPairs, L, Finset.mem_filter, Finset.mem_univ, true_and] at hxU hxL
    exact lt_asymm hxU hxL
  have hunion_UL : U ∪ L = O := by
    ext ⟨i, j⟩
    simp only [U, strictUpperPairs, L, O, Finset.mem_union, Finset.mem_filter,
      Finset.mem_univ, true_and]
    exact ne_iff_lt_or_gt.symm
  have hL_prod : ∏ pair ∈ L, d pair.1 * d pair.2 = ∏ pair ∈ U, d pair.1 * d pair.2 := by
    refine Finset.prod_bij (fun pair _ => (pair.2, pair.1)) ?_ ?_ ?_ ?_
    · intro ⟨i, j⟩ hij
      simp only [U, strictUpperPairs, L, Finset.mem_filter, Finset.mem_univ, true_and] at hij ⊢
      exact hij
    · intro ⟨i₁, j₁⟩ _ ⟨i₂, j₂⟩ _ heq
      simp only [Prod.mk.injEq] at heq
      exact Prod.ext heq.2 heq.1
    · intro ⟨i, j⟩ hij
      refine ⟨(j, i), ?_, rfl⟩
      simp only [U, strictUpperPairs, L, Finset.mem_filter, Finset.mem_univ, true_and] at hij ⊢
      exact hij
    · intro ⟨i, j⟩ _
      exact mul_comm _ _
  have hO_sq : ∏ pair ∈ O, d pair.1 * d pair.2 =
      (∏ pair ∈ U, d pair.1 * d pair.2) ^ 2 := by
    rw [← hunion_UL, Finset.prod_union hdisj_UL, hL_prod, sq]
  set D : Finset (Fin p × Fin p) := Finset.univ.filter fun pair => pair.1 = pair.2
  have hdisj_DO : Disjoint D O := by
    rw [Finset.disjoint_left]
    intro x hxD hxO
    simp only [D, O, Finset.mem_filter, Finset.mem_univ, true_and] at hxD hxO
    exact hxO hxD
  have hunion_DO : D ∪ O = Finset.univ := by
    ext ⟨i, j⟩
    simp only [D, O, Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and, iff_true]
    exact eq_or_ne i j
  have hD_prod : ∏ pair ∈ D, d pair.1 * d pair.2 = (∏ j : Fin p, d j) ^ 2 := by
    have hbij : ∏ pair ∈ D, d pair.1 * d pair.2 = ∏ j : Fin p, d j * d j := by
      refine Finset.prod_bij (fun pair _ => pair.1) ?_ ?_ ?_ ?_
      · intro _ _; exact Finset.mem_univ _
      · intro ⟨i₁, j₁⟩ h₁ ⟨i₂, j₂⟩ h₂ heq
        simp only [D, Finset.mem_filter, Finset.mem_univ, true_and] at h₁ h₂
        exact Prod.ext heq (h₁.symm.trans (heq.trans h₂))
      · intro j _
        refine ⟨(j, j), ?_, rfl⟩
        simp [D]
      · intro ⟨i, j⟩ hij
        simp only [D, Finset.mem_filter, Finset.mem_univ, true_and] at hij
        rw [hij]
    rw [hbij, Finset.prod_mul_distrib, sq]
  have hAll : ∏ pair : Fin p × Fin p, d pair.1 * d pair.2 = (∏ j : Fin p, d j ^ p) ^ 2 := by
    rw [Fintype.prod_prod_type]
    have h1 : (∏ i : Fin p, ∏ j : Fin p, d i * d j) =
        (∏ i : Fin p, d i ^ p) * (∏ j : Fin p, d j ^ p) := by
      simp_rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_fin]
      rw [← Finset.prod_pow]
    rw [h1, sq]
  have hsq_eq : ((∏ j : Fin p, d j) * ∏ pair ∈ U, d pair.1 * d pair.2) ^ 2 =
      (∏ j : Fin p, d j ^ p) ^ 2 := by
    calc
      ((∏ j : Fin p, d j) * ∏ pair ∈ U, d pair.1 * d pair.2) ^ 2
          = (∏ j : Fin p, d j) ^ 2 * (∏ pair ∈ U, d pair.1 * d pair.2) ^ 2 := by ring
      _ = (∏ pair ∈ D, d pair.1 * d pair.2) * (∏ pair ∈ O, d pair.1 * d pair.2) := by
            rw [hD_prod, hO_sq]
      _ = ∏ pair ∈ D ∪ O, d pair.1 * d pair.2 := (Finset.prod_union hdisj_DO).symm
      _ = ∏ pair : Fin p × Fin p, d pair.1 * d pair.2 := by rw [hunion_DO]
      _ = (∏ j : Fin p, d j ^ p) ^ 2 := hAll
  have hnonnegL : 0 ≤ (∏ j : Fin p, d j) * ∏ pair ∈ U, d pair.1 * d pair.2 :=
    mul_nonneg (Finset.prod_nonneg fun j _ => hd j)
      (Finset.prod_nonneg fun pair _ => mul_nonneg (hd pair.1) (hd pair.2))
  have hnonnegR : 0 ≤ ∏ j : Fin p, d j ^ p :=
    Finset.prod_nonneg fun j _ => pow_nonneg (hd j) p
  exact (sq_eq_sq₀ hnonnegL hnonnegR).mp hsq_eq

/-- Exact scale exponent from `|Σ|^(-(df + p + 1)/2) * ∏_j d_j^p`:
`-((df + p + 1)/2) * 2 + p = -(df + 1)`. -/
theorem drd_exponent_identity (df : ℝ) (p : ℕ) :
    -((df + (p : ℝ) + 1) / 2) * 2 + (p : ℝ) = -(df + 1) := by
  ring

/-- 1D change of variables for `scale <- sqrt(q / (2 * rgamma(1, shape = df / 2)))`
(`R/sampler.R` line 103): transforming `γ ~ Gamma(df/2, 1)` via `d(γ) = sqrt(q / (2 γ))`
produces the exact conditional density `∝ d^(-(df + 1)) * exp(-q / (2 d^2))`. -/
theorem gamma_scale_jacobian {df q γ : ℝ} (hq : 0 < q) (hγ : 0 < γ) :
    let d : ℝ → ℝ := fun g => Real.sqrt (q / (2 * g))
    HasDerivAt d (-(1 / (2 * γ)) * d γ) γ ∧
    (d γ) ^ (-(df + 1)) * Real.exp (-q / (2 * (d γ) ^ 2)) * ((1 / (2 * γ)) * d γ) =
      (1 / 2 : ℝ) * (q / 2) ^ (-df / 2) * γ ^ (df / 2 - 1) * Real.exp (-γ) := by
  dsimp only
  set d : ℝ → ℝ := fun g => Real.sqrt (q / (2 * g))
  have h2γ : 0 < 2 * γ := by positivity
  have harg : 0 < q / (2 * γ) := div_pos hq h2γ
  have hd_pos : 0 < d γ := Real.sqrt_pos.mpr harg
  have hd_sq : d γ ^ 2 = q / (2 * γ) := Real.sq_sqrt harg.le
  have hinner : HasDerivAt (fun g : ℝ => q / (2 * g)) (-(q / (2 * γ ^ 2))) γ := by
    have hinv : HasDerivAt (fun g : ℝ => g⁻¹) (-(γ ^ 2)⁻¹) γ := hasDerivAt_inv hγ.ne'
    have hmul := hinv.const_mul (q / 2)
    convert hmul using 1
    · ext g; ring
    · field_simp [hγ.ne']
  have hsqrt := hinner.sqrt harg.ne'
  have hderiv : HasDerivAt d (-(1 / (2 * γ)) * d γ) γ := by
    convert hsqrt using 1
    have hdiv : -(q / (2 * γ ^ 2)) / (2 * Real.sqrt (q / (2 * γ))) =
        -(1 / (2 * γ)) * Real.sqrt (q / (2 * γ)) := by
      have hne : Real.sqrt (q / (2 * γ)) ≠ 0 := hd_pos.ne'
      rw [div_eq_iff (mul_ne_zero two_ne_zero hne)]
      calc
        -(q / (2 * γ ^ 2)) = -(1 / (2 * γ)) * (2 * (q / (2 * γ))) := by
          field_simp [hγ.ne']
        _ = -(1 / (2 * γ)) * (2 * (Real.sqrt (q / (2 * γ)) * Real.sqrt (q / (2 * γ)))) := by
          rw [← sq, Real.sq_sqrt harg.le]
        _ = -(1 / (2 * γ)) * Real.sqrt (q / (2 * γ)) * (2 * Real.sqrt (q / (2 * γ))) := by ring
    exact hdiv.symm
  have hexp_eq : -q / (2 * d γ ^ 2) = -γ := by
    rw [hd_sq]
    field_simp [hγ.ne', hq.ne']
  have hrpow_eq : d γ ^ (-(df + 1)) * ((1 / (2 * γ)) * d γ) =
      (1 / 2 : ℝ) * (q / 2) ^ (-df / 2) * γ ^ (df / 2 - 1) := by
    have hcomb : d γ ^ (-(df + 1)) * d γ = d γ ^ (-df) := by
      conv_rhs => rw [show -df = -(df + 1) + 1 by ring]
      rw [Real.rpow_add hd_pos, Real.rpow_one]
    have hsqrt_pow : d γ ^ (-df) = (q / (2 * γ)) ^ (-df / 2) := by
      rw [show d γ = (q / (2 * γ)) ^ (1 / 2 : ℝ) from Real.sqrt_eq_rpow _,
        ← Real.rpow_mul harg.le]
      congr 1
      ring
    have hdiv_pow : (q / (2 * γ)) ^ (-df / 2) = (q / 2) ^ (-df / 2) * γ ^ (df / 2) := by
      have hq2 : 0 ≤ q / 2 := by positivity
      have hγinv : 0 ≤ γ⁻¹ := by positivity
      rw [show q / (2 * γ) = (q / 2) * γ⁻¹ by ring, Real.mul_rpow hq2 hγinv,
        Real.inv_rpow hγ.le, ← Real.rpow_neg hγ.le]
      ring_nf
    have hγpow : γ ^ (df / 2) * γ⁻¹ = γ ^ (df / 2 - 1) := by
      rw [← Real.rpow_neg_one, ← Real.rpow_add hγ]
      ring_nf
    calc
      d γ ^ (-(df + 1)) * ((1 / (2 * γ)) * d γ)
          = (1 / 2 : ℝ) * (d γ ^ (-(df + 1)) * d γ) * γ⁻¹ := by ring
      _ = (1 / 2 : ℝ) * ((q / 2) ^ (-df / 2) * γ ^ (df / 2)) * γ⁻¹ := by
            rw [hcomb, hsqrt_pow, hdiv_pow]
      _ = (1 / 2 : ℝ) * (q / 2) ^ (-df / 2) * (γ ^ (df / 2) * γ⁻¹) := by ring
      _ = (1 / 2 : ℝ) * (q / 2) ^ (-df / 2) * γ ^ (df / 2 - 1) := by rw [hγpow]
  refine ⟨hderiv, ?_⟩
  rw [hexp_eq]
  calc
    d γ ^ (-(df + 1)) * Real.exp (-γ) * (1 / (2 * γ) * d γ)
        = (d γ ^ (-(df + 1)) * (1 / (2 * γ) * d γ)) * Real.exp (-γ) := by ring
    _ = (1 / 2 : ℝ) * (q / 2) ^ (-df / 2) * γ ^ (df / 2 - 1) * Real.exp (-γ) := by
          rw [hrpow_eq]

end JacobianAndGammaDraw

section MetropolisHastings

/-- Scaled residual invariance in `update_correlation()` (`R/sampler.R` lines 104, 113-114, 132):
with `ratio = scale / new_scale`, `new_mu = mu * ratio`, and `new_latent = latent * ratio`,
the scaled residuals `scale * (latent - mu_z)` are identical before and after rescaling. -/
theorem px_scaled_residuals_invariant {d d' lat μ_z : ℝ} (hd' : d' ≠ 0) :
    let ratio := d / d'
    d' * (ratio * lat - ratio * μ_z) = d * (lat - μ_z) := by
  dsimp only
  field_simp [hd']

/-- Exact cancellation of the Inverse-Wishart proposal log-kernel in `update_correlation()`
(`R/sampler.R` lines 118-121), yielding `log_ratio = 0.5 * ∑(mu^2 - new_mu^2) + K * ∑ log(ratio) + ∑_{j∈O} log(ratio_j)`. -/
theorem px_mh_log_ratio_cancel {K p : ℕ}
    (logIW : ℝ) (d d' : Fin p → ℝ) (hd : ∀ j, 0 < d j) (hd' : ∀ j, 0 < d' j)
    (mu : Fin K → Fin p → ℝ) (ordinal : Finset (Fin p)) :
    let ratio : Fin p → ℝ := fun j => d j / d' j
    let new_mu : Fin K → Fin p → ℝ := fun h j => ratio j * mu h j
    let logTarget := fun (sc : Fin p → ℝ) (m : Fin K → Fin p → ℝ) =>
      logIW - (1 / 2 : ℝ) * (∑ h : Fin K, ∑ j : Fin p, m h j ^ 2) -
        (K : ℝ) * (∑ j : Fin p, Real.log (sc j)) - ∑ j ∈ ordinal, Real.log (sc j)
    (logTarget d' new_mu + logIW) - (logTarget d mu + logIW) =
      (1 / 2 : ℝ) * (∑ h : Fin K, ∑ j : Fin p, (mu h j ^ 2 - new_mu h j ^ 2)) +
        (K : ℝ) * (∑ j : Fin p, Real.log (ratio j)) +
        ∑ j ∈ ordinal, Real.log (ratio j) := by
  dsimp only
  have hlog : ∀ j : Fin p, Real.log (d j / d' j) = Real.log (d j) - Real.log (d' j) :=
    fun j => Real.log_div (hd j).ne' (hd' j).ne'
  simp only [hlog, sub_eq_add_neg, Finset.sum_add_distrib, Finset.sum_neg_distrib]
  ring

/-- Pointwise detailed balance for the Metropolis-Hastings acceptance step with upper
threshold support gate (`any(new_threshold >= threshold_max)` in `R/sampler.R` lines 122-125).
The target density `π` vanishes outside `{valid}` (representing the bounded uniform prior
on `(0, threshold_max)`). -/
noncomputable def mhAccept {α : Type*} (π q : α → ℝ) (valid : α → Prop) [DecidablePred valid]
    (x y : α) : ℝ :=
  if valid y then min 1 ((π y * q x) / (π x * q y)) else 0

theorem mh_detailed_balance {α : Type*} (π q : α → ℝ) (valid : α → Prop) [DecidablePred valid]
    (hq : ∀ a, 0 < q a) (hπ_nonneg : ∀ a, 0 ≤ π a) (hπ_supp : ∀ a, ¬ valid a → π a = 0)
    {x y : α} (hvx : valid x) (hπx : 0 < π x) :
    (π x * q y) * mhAccept π q valid x y = (π y * q x) * mhAccept π q valid y x := by
  by_cases hvy : valid y
  · simp only [mhAccept, hvx, hvy, ↓reduceIte]
    have hxy_pos : 0 < π x * q y := mul_pos hπx (hq y)
    rcases eq_or_lt_of_le (hπ_nonneg y) with hπy0 | hπy_pos
    · simp [← hπy0]
    · have hyx_pos : 0 < π y * q x := mul_pos hπy_pos (hq x)
      by_cases hle : π y * q x ≤ π x * q y
      · have h1 : (π y * q x) / (π x * q y) ≤ 1 := (div_le_one hxy_pos).mpr hle
        have h2 : 1 ≤ (π x * q y) / (π y * q x) := (one_le_div hyx_pos).mpr hle
        rw [min_eq_right h1, min_eq_left h2, mul_div_cancel₀ _ hxy_pos.ne', mul_one]
      · push Not at hle
        have h1 : 1 ≤ (π y * q x) / (π x * q y) := (one_le_div hxy_pos).mpr hle.le
        have h2 : (π x * q y) / (π y * q x) ≤ 1 := (div_le_one hyx_pos).mpr hle.le
        rw [min_eq_left h1, min_eq_right h2, mul_one, mul_div_cancel₀ _ hyx_pos.ne']
  · simp only [mhAccept, hvx, hvy, ↓reduceIte, mul_zero, hπ_supp y hvy, zero_mul]

/-- Stationary derivative of the log-MH ratio at `ratio = 1`, showing why the Jacobian
term `K * log r` balances the normal prior term `½ (∑_h μ_{hj}^2)(1 - r^2)`. -/
theorem px_stationary_deriv {K : ℕ} (mu : Fin K → ℝ) :
    HasDerivAt
      (fun r : ℝ => (1 / 2 : ℝ) * (∑ h : Fin K, mu h ^ 2) * (1 - r ^ 2) + (K : ℝ) * Real.log r)
      ((K : ℝ) - ∑ h : Fin K, mu h ^ 2) 1 := by
  have h1 : HasDerivAt (fun r : ℝ => 1 - r ^ 2) (-2 * (1 : ℝ)) 1 := by
    have h := (hasDerivAt_const (1 : ℝ) (1 : ℝ)).sub (hasDerivAt_pow 2 (1 : ℝ))
    convert h using 1
    ring
  have h2 := h1.const_mul ((1 / 2 : ℝ) * ∑ h : Fin K, mu h ^ 2)
  have h3 : HasDerivAt (fun r : ℝ => (K : ℝ) * Real.log r) ((K : ℝ) * (1 : ℝ)⁻¹) 1 :=
    (Real.hasDerivAt_log one_ne_zero).const_mul (K : ℝ)
  convert h2.add h3 using 1
  ring

end MetropolisHastings

end BlcadepFormal
