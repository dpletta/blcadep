import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.Star.Real

/-!
# Gaussian Full Conditionals, Class Weights, and Cholesky Mean Updates

This module formalizes the multivariate normal conditional steps in `R/sampler.R`:
* `sample_classes` softmax shift invariance (lines 74-88).
* Single-site truncated-normal latent conditional mean and variance (lines 182-204).
* Class assignment log-weights `latent %*% precision %*% t(mu) - 0.5 * diag(mu %*% precision %*% t(mu))`
  (lines 205-212).
* Class mean conjugate posterior precision `n_h * Q + I` and upper-Cholesky solves
  `backsolve(U, forwardsolve(t(U), Q %*% total)) + backsolve(U, rnorm(p))` (lines 216-221).
-/

namespace BlcadepFormal

open Matrix BigOperators

section SingleSiteLatent

variable {p : ℕ}

/-- Every diagonal entry of a positive-definite precision matrix `Q` is strictly positive,
so `sd = 1 / sqrt(Q j j)` in `R/sampler.R` line 187 is always well-defined. -/
theorem posDef_diag_pos {Q : Matrix (Fin p) (Fin p) ℝ} (hQ : Q.PosDef) (j : Fin p) :
    0 < Q j j :=
  hQ.diag_pos

/-- Exact algebraic cancellation in `R/sampler.R` line 186:
`mu[z, j] + errors[, j] - drop(errors %*% precision[, j]) / qjj`
equals `μ_{z,j} - (∑_{l ≠ j} e_l Q_{lj}) / Q_{jj}`. -/
theorem sampler_center_cancellation {Q : Matrix (Fin p) (Fin p) ℝ}
    (μ_z e : Fin p → ℝ) (j : Fin p) (hjj : Q j j ≠ 0) :
    μ_z j + e j - (∑ l : Fin p, e l * Q l j) / Q j j =
      μ_z j - (∑ l ∈ Finset.univ.erase j, e l * Q l j) / Q j j := by
  have hsplit : ∑ l : Fin p, e l * Q l j =
      e j * Q j j + ∑ l ∈ Finset.univ.erase j, e l * Q l j := by
    rw [← Finset.add_sum_erase Finset.univ (fun l => e l * Q l j) (Finset.mem_univ j)]
  rw [hsplit]
  field_simp [hjj]
  ring

/-- Completing the square for the joint quadratic form `-½ (y* - μ_z)ᵀ Q (y* - μ_z)`
with respect to coordinate `y*_j`, isolating `-(Q_{jj}/2) (y*_j - center)^2` plus
terms independent of `y*_j`. -/
theorem latent_quadform_complete_square {Q : Matrix (Fin p) (Fin p) ℝ}
    (hQsym : Qᵀ = Q) (j : Fin p) (hjj : Q j j ≠ 0) (yStar μ_z : Fin p → ℝ) :
    let e := yStar - μ_z;
    let e₀ := Function.update e j 0;
    let center := μ_z j - (∑ l ∈ Finset.univ.erase j, e l * Q l j) / Q j j;
    -(1 / 2 : ℝ) * dotProduct e (Q *ᵥ e) =
      -(Q j j / 2) * (yStar j - center) ^ 2 -
        (1 / 2 : ℝ) * dotProduct e₀ (Q *ᵥ e₀) +
        (Q j j / 2) * (center - μ_z j) ^ 2 := by
  dsimp only
  set e := yStar - μ_z
  set e₀ := Function.update e j 0
  set center := μ_z j - (∑ l ∈ Finset.univ.erase j, e l * Q l j) / Q j j
  have he : e = e₀ + fun l => if l = j then e j else 0 := by
    ext l
    by_cases hlj : l = j
    · subst hlj
      simp [e₀]
    · simp [e₀, hlj]
  have hmul_sym : ∀ u v : Fin p → ℝ, dotProduct u (Q *ᵥ v) = dotProduct v (Q *ᵥ u) := by
    intro u v
    calc
      dotProduct u (Q *ᵥ v) = dotProduct (u ᵥ* Q) v := dotProduct_mulVec _ _ _
      _ = dotProduct (Qᵀ *ᵥ u) v := by rw [mulVec_transpose]
      _ = dotProduct (Q *ᵥ u) v := by rw [hQsym]
      _ = dotProduct v (Q *ᵥ u) := dotProduct_comm _ _
  have hquad : dotProduct e (Q *ᵥ e) =
      dotProduct e₀ (Q *ᵥ e₀) +
      2 * e j * (∑ l ∈ Finset.univ.erase j, e l * Q l j) +
      Q j j * (e j) ^ 2 := by
    have h1 : dotProduct e (Q *ᵥ e) =
        dotProduct (e₀ + fun l => if l = j then e j else 0)
          (Q *ᵥ (e₀ + fun l => if l = j then e j else 0)) := by
      rw [← he]
    rw [h1, mulVec_add, dotProduct_add, add_dotProduct, add_dotProduct]
    have hcross : dotProduct (fun l => if l = j then e j else 0) (Q *ᵥ e₀) =
        dotProduct e₀ (Q *ᵥ fun l => if l = j then e j else 0) :=
      hmul_sym _ _
    have hdiag : dotProduct (fun l => if l = j then e j else 0)
        (Q *ᵥ fun l => if l = j then e j else 0) = Q j j * (e j) ^ 2 := by
      simp [dotProduct, mulVec, sq]
      ring
    have hoff : dotProduct e₀ (Q *ᵥ fun l => if l = j then e j else 0) =
        e j * (∑ l ∈ Finset.univ.erase j, e l * Q l j) := by
      simp only [dotProduct, mulVec, mul_ite, mul_zero, Finset.sum_ite_eq', Finset.mem_univ,
        ↓reduceIte]
      rw [← Finset.add_sum_erase Finset.univ _ (Finset.mem_univ j)]
      have hz : e₀ j * (Q j j * e j) = 0 := by simp [e₀]
      rw [hz, zero_add, Finset.mul_sum]
      refine Finset.sum_congr rfl fun l hl => ?_
      have hlj : l ≠ j := (Finset.mem_erase.mp hl).1
      have hQl : Q l j = Q j l := by
        have := congrFun (congrFun hQsym j) l
        simpa [transpose_apply] using this
      simp [e₀, hlj, hQl]
      ring
    rw [hcross, hoff, hdiag]
    ring
  rw [hquad]
  have hej : e j = yStar j - μ_z j := rfl
  have hdiff : yStar j - center = e j + (∑ l ∈ Finset.univ.erase j, e l * Q l j) / Q j j := by
    simp only [center, hej]
    ring
  have hcdiff : center - μ_z j = -((∑ l ∈ Finset.univ.erase j, e l * Q l j) / Q j j) := by
    simp only [center]
    ring
  rw [hdiff, hcdiff]
  field_simp [hjj]
  ring

end SingleSiteLatent

section ClassMembership

variable {p K : ℕ}

/-- Exact algebraic factorization of the class log-posterior weights in `R/sampler.R` lines 205-211:
the quadratic term `-(1/2) y*ᵀ Q y*` does not depend on class `h`. -/
theorem class_log_weights_quadform {Q : Matrix (Fin p) (Fin p) ℝ} (hQsym : Qᵀ = Q)
    (π_h : ℝ) (yStar μ_h : Fin p → ℝ) :
    Real.log π_h - (1 / 2 : ℝ) * dotProduct (yStar - μ_h) (Q *ᵥ (yStar - μ_h)) =
      (Real.log π_h + dotProduct yStar (Q *ᵥ μ_h) - (1 / 2 : ℝ) * dotProduct μ_h (Q *ᵥ μ_h)) -
        (1 / 2 : ℝ) * dotProduct yStar (Q *ᵥ yStar) := by
  have hsym : dotProduct μ_h (Q *ᵥ yStar) = dotProduct yStar (Q *ᵥ μ_h) := by
    calc
      dotProduct μ_h (Q *ᵥ yStar) = dotProduct (μ_h ᵥ* Q) yStar := dotProduct_mulVec _ _ _
      _ = dotProduct (Qᵀ *ᵥ μ_h) yStar := by rw [mulVec_transpose]
      _ = dotProduct (Q *ᵥ μ_h) yStar := by rw [hQsym]
      _ = dotProduct yStar (Q *ᵥ μ_h) := dotProduct_comm _ _
  rw [mulVec_sub, sub_dotProduct, dotProduct_sub, dotProduct_sub, hsym]
  ring

/-- Log-sum-exp shift invariance (`R/sampler.R` line 79): subtracting any constant `shift`
(such as the row-wise maximum) leaves categorical assignment probabilities unchanged. -/
theorem softmax_shift_invariant (w : Fin K → ℝ) (shift : ℝ) (h : Fin K) :
    Real.exp (w h - shift) / (∑ k : Fin K, Real.exp (w k - shift)) =
      Real.exp (w h) / (∑ k : Fin K, Real.exp (w k)) := by
  have hpos : Real.exp (-shift) ≠ 0 := (Real.exp_pos (-shift)).ne'
  have hexp : ∀ k : Fin K, Real.exp (w k - shift) = Real.exp (w k) * Real.exp (-shift) := by
    intro k
    rw [sub_eq_add_neg, Real.exp_add]
  simp_rw [hexp, ← Finset.sum_mul]
  rw [mul_div_mul_right _ _ hpos]

end ClassMembership

section ClassMeanPosterior

variable {p : ℕ}

/-- Posterior precision `A = n_h • Q + I` (`counts[h] * precision + diag(p)` in `R/sampler.R`
line 218) is strictly positive definite for any `0 ≤ c` (including empty classes `c = 0`). -/
theorem class_mean_posterior_posDef [NeZero p] {Q : Matrix (Fin p) (Fin p) ℝ}
    (hQ : Q.PosDef) {c : ℝ} (hc : 0 ≤ c) :
    (c • Q + (1 : Matrix (Fin p) (Fin p) ℝ)).PosDef := by
  have h1 : (1 : Matrix (Fin p) (Fin p) ℝ).PosDef := Matrix.PosDef.one
  rcases eq_or_lt_of_le hc with rfl | hpos
  · simpa using h1
  · exact (hQ.smul hpos).add h1

/-- Summing class-`h` latent normal log-likelihoods over participant subset `S` isolates the
sufficient statistic `total = ∑ i ∈ S, yStar i` (`R/sampler.R` line 217). -/
theorem class_mean_sufficient_stat {ι : Type*} (S : Finset ι)
    (Q : Matrix (Fin p) (Fin p) ℝ) (hQsym : Qᵀ = Q)
    (yStar : ι → Fin p → ℝ) (m : Fin p → ℝ) :
    (∑ i ∈ S, -(1 / 2 : ℝ) * dotProduct (yStar i - m) (Q *ᵥ (yStar i - m))) =
      -(1 / 2 : ℝ) * ((S.card : ℝ) * dotProduct m (Q *ᵥ m) -
        2 * dotProduct (∑ i ∈ S, yStar i) (Q *ᵥ m)) -
      (1 / 2 : ℝ) * ∑ i ∈ S, dotProduct (yStar i) (Q *ᵥ yStar i) := by
  have hsym : ∀ v : Fin p → ℝ, dotProduct m (Q *ᵥ v) = dotProduct v (Q *ᵥ m) := by
    intro v
    calc
      dotProduct m (Q *ᵥ v) = dotProduct (m ᵥ* Q) v := dotProduct_mulVec _ _ _
      _ = dotProduct (Qᵀ *ᵥ m) v := by rw [mulVec_transpose]
      _ = dotProduct (Q *ᵥ m) v := by rw [hQsym]
      _ = dotProduct v (Q *ᵥ m) := dotProduct_comm _ _
  have hterm : ∀ i ∈ S,
      -(1 / 2 : ℝ) * dotProduct (yStar i - m) (Q *ᵥ (yStar i - m)) =
        -(1 / 2 : ℝ) * (dotProduct m (Q *ᵥ m) - 2 * dotProduct (yStar i) (Q *ᵥ m)) -
        (1 / 2 : ℝ) * dotProduct (yStar i) (Q *ᵥ yStar i) := by
    intro i _
    rw [mulVec_sub, sub_dotProduct, dotProduct_sub, dotProduct_sub, hsym (yStar i)]
    ring
  rw [Finset.sum_congr rfl hterm]
  simp only [sub_eq_add_neg, Finset.sum_add_distrib, Finset.sum_neg_distrib, ← Finset.mul_sum,
    Finset.sum_const, nsmul_eq_mul]
  have hdot : ∑ i ∈ S, dotProduct (yStar i) (Q *ᵥ m) =
      dotProduct (∑ i ∈ S, yStar i) (Q *ᵥ m) :=
    (sum_dotProduct S yStar (Q *ᵥ m)).symm
  rw [hdot]

/-- Completing the square for the standard normal prior `-½ mᵀ m` plus the class-`h`
likelihood yields the exact Gaussian posterior `-½ (m - m_hat)ᵀ A (m - m_hat)`
with precision `A = c • Q + I` and mean `m_hat` solving `A *ᵥ m_hat = Q *ᵥ total`. -/
theorem class_mean_posterior_complete_square {Q : Matrix (Fin p) (Fin p) ℝ}
    (hQsym : Qᵀ = Q) (c : ℝ) (total m m_hat : Fin p → ℝ)
    (hsol : (c • Q + (1 : Matrix (Fin p) (Fin p) ℝ)) *ᵥ m_hat = Q *ᵥ total) :
    -(1 / 2 : ℝ) * dotProduct m m -
      (1 / 2 : ℝ) * (c * dotProduct m (Q *ᵥ m) - 2 * dotProduct total (Q *ᵥ m)) =
      -(1 / 2 : ℝ) * dotProduct (m - m_hat) ((c • Q + 1) *ᵥ (m - m_hat)) +
      (1 / 2 : ℝ) * dotProduct m_hat ((c • Q + 1) *ᵥ m_hat) := by
  let A : Matrix (Fin p) (Fin p) ℝ := c • Q + 1
  have hAsym : Aᵀ = A := by
    simp [A, transpose_add, transpose_smul, hQsym]
  have hAm : dotProduct m (A *ᵥ m) = c * dotProduct m (Q *ᵥ m) + dotProduct m m := by
    simp [A, add_mulVec, smul_mulVec, dotProduct_add, dotProduct_smul]
  have hcross1 : dotProduct total (Q *ᵥ m) = dotProduct m (Q *ᵥ total) := by
    calc
      dotProduct total (Q *ᵥ m) = dotProduct (total ᵥ* Q) m := dotProduct_mulVec _ _ _
      _ = dotProduct (Qᵀ *ᵥ total) m := by rw [mulVec_transpose]
      _ = dotProduct (Q *ᵥ total) m := by rw [hQsym]
      _ = dotProduct m (Q *ᵥ total) := dotProduct_comm _ _
  have hcross2 : dotProduct m (A *ᵥ m_hat) = dotProduct m_hat (A *ᵥ m) := by
    calc
      dotProduct m (A *ᵥ m_hat) = dotProduct (m ᵥ* A) m_hat := dotProduct_mulVec _ _ _
      _ = dotProduct (Aᵀ *ᵥ m) m_hat := by rw [mulVec_transpose]
      _ = dotProduct (A *ᵥ m) m_hat := by rw [hAsym]
      _ = dotProduct m_hat (A *ᵥ m) := dotProduct_comm _ _
  have hLHS : -(1 / 2 : ℝ) * dotProduct m m -
      (1 / 2 : ℝ) * (c * dotProduct m (Q *ᵥ m) - 2 * dotProduct total (Q *ᵥ m)) =
      -(1 / 2 : ℝ) * dotProduct m (A *ᵥ m) + dotProduct m (A *ᵥ m_hat) := by
    rw [hsol, ← hcross1, hAm]
    ring
  have hRHS : -(1 / 2 : ℝ) * dotProduct (m - m_hat) (A *ᵥ (m - m_hat)) +
      (1 / 2 : ℝ) * dotProduct m_hat (A *ᵥ m_hat) =
      -(1 / 2 : ℝ) * dotProduct m (A *ᵥ m) + dotProduct m (A *ᵥ m_hat) := by
    rw [mulVec_sub, sub_dotProduct, dotProduct_sub, dotProduct_sub, hcross2]
    ring
  rw [hLHS, hRHS]

/-- Any factor `U` with `Uᵀ * U = A` where `A` is positive definite has invertible determinant
(`IsUnit U.det`). -/
theorem cholesky_factor_isUnit_det {A U : Matrix (Fin p) (Fin p) ℝ}
    (hA : A.PosDef) (hU : Uᵀ * U = A) : IsUnit U.det := by
  have hdetA : A.det ≠ 0 := hA.det_pos.ne'
  have hmul : U.det * U.det ≠ 0 := by
    have h := congrArg Matrix.det hU
    rw [det_mul, det_transpose] at h
    rw [h]
    exact hdetA
  exact isUnit_iff_ne_zero.mpr (left_ne_zero_of_mul hmul)

/-- Correctness of `center <- backsolve(U, forwardsolve(t(U), precision %*% total))`
and `backsolve(U, rnorm(p))` covariance in `R/sampler.R` lines 218-220:
when `Uᵀ * U = A`, both `U⁻¹ * (Uᵀ)⁻¹ = A⁻¹` and `U⁻¹ * (U⁻¹)ᵀ = A⁻¹`. -/
theorem upper_cholesky_solve_inv {A U : Matrix (Fin p) (Fin p) ℝ}
    (hA : A.PosDef) (hU : Uᵀ * U = A) :
    U⁻¹ * (Uᵀ)⁻¹ = A⁻¹ ∧ U⁻¹ * (U⁻¹)ᵀ = A⁻¹ := by
  have hu : IsUnit U.det := cholesky_factor_isUnit_det hA hU
  have hut : IsUnit (Uᵀ).det := by simpa [det_transpose] using hu
  have hinv : U⁻¹ * (Uᵀ)⁻¹ = A⁻¹ := by
    rw [← hU, Matrix.mul_inv_rev]
  have hcov : U⁻¹ * (U⁻¹)ᵀ = A⁻¹ := by
    rw [transpose_nonsing_inv]
    exact hinv
  exact ⟨hinv, hcov⟩

end ClassMeanPosterior

end BlcadepFormal
