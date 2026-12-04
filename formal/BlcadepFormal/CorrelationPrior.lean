import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Integrability.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic.FinCases

/-!
# Inverse-Wishart Correlation Prior and Exact Moments

This module formalizes the prior calibration in `R/blca.R` (line 54) and
`R/dependence.R` (lines 17-28):
* Degrees-of-freedom propriety `df = p - 2 + 1 / correlation_sd^2 > p - 1`.
* Exact 2×2 Bartlett/Cholesky correlation formula `r = -z / sqrt(z^2 + c₂^2) ∈ (-1, 1)`.
* Exact marginal correlation normalization, zero mean, and variance `1 / (df - p + 2) = correlation_sd^2`
  for all `1 < ν₂ = df - p + 2` (equivalently all `0 < correlation_sd < 1`) via the
  Fundamental Theorem of Calculus.
-/

namespace BlcadepFormal

open Matrix MeasureTheory intervalIntegral

section DegreesOfFreedom

/-- For `2 ≤ p` and `0 < s_r < 1`, the degrees of freedom `df = p - 2 + 1 / s_r^2`
satisfies `df > p - 1` (so the Inverse-Wishart prior is proper) and `df - p + 2 = 1 / s_r^2 > 1`. -/
theorem prior_df_propriety (p : ℕ) (hp : 2 ≤ p) {s_r : ℝ} (hs0 : 0 < s_r) (hs1 : s_r < 1) :
    let df := (p : ℝ) - 2 + 1 / s_r ^ 2
    (p : ℝ) - 1 < df ∧ df - (p : ℝ) + 2 = 1 / s_r ^ 2 ∧ 1 < df - (p : ℝ) + 2 := by
  dsimp only
  have hsq_pos : 0 < s_r ^ 2 := sq_pos_of_pos hs0
  have hsq_lt : s_r ^ 2 < 1 := by
    have h := mul_self_lt_mul_self hs0.le hs1
    simpa [sq] using h
  have hinv_gt : 1 < 1 / s_r ^ 2 := (one_lt_div hsq_pos).mpr hsq_lt
  have _ := hp
  refine ⟨by linarith, by ring, ?_⟩
  linarith

end DegreesOfFreedom

section Bartlett2x2

/-- Exact 2×2 Bartlett/Cholesky inverse correlation formula: for `L = !![c₁, 0; z, c₂]`
with `0 < c₁` and `0 < c₂`, `Sig = (L * Lᵀ)⁻¹` has strictly positive diagonal entries,
correlation `Sig 0 1 / sqrt(Sig 0 0 * Sig 1 1) = -z / sqrt(z^2 + c₂^2)`, and `r^2 < 1`. -/
theorem bartlett_2x2_inv_corr {c₁ c₂ z : ℝ} (hc₁ : 0 < c₁) (hc₂ : 0 < c₂) :
    let L : Matrix (Fin 2) (Fin 2) ℝ := !![c₁, 0; z, c₂]
    let W : Matrix (Fin 2) (Fin 2) ℝ := L * Lᵀ
    let detW : ℝ := (c₁ * c₂) ^ 2
    let Sig : Matrix (Fin 2) (Fin 2) ℝ :=
      detW⁻¹ • !![z ^ 2 + c₂ ^ 2, -(c₁ * z); -(c₁ * z), c₁ ^ 2]
    W * Sig = 1 ∧
    0 < Sig 0 0 ∧
    0 < Sig 1 1 ∧
    Sig 0 1 / Real.sqrt (Sig 0 0 * Sig 1 1) = -z / Real.sqrt (z ^ 2 + c₂ ^ 2) ∧
    (-z / Real.sqrt (z ^ 2 + c₂ ^ 2)) ^ 2 < 1 := by
  dsimp only
  set L : Matrix (Fin 2) (Fin 2) ℝ := !![c₁, 0; z, c₂]
  set W : Matrix (Fin 2) (Fin 2) ℝ := L * Lᵀ
  set detW : ℝ := (c₁ * c₂) ^ 2
  set Sig : Matrix (Fin 2) (Fin 2) ℝ :=
    detW⁻¹ • !![z ^ 2 + c₂ ^ 2, -(c₁ * z); -(c₁ * z), c₁ ^ 2]
  have hdet_pos : 0 < detW := by positivity
  have hzc_pos : 0 < z ^ 2 + c₂ ^ 2 := by positivity
  have hW : W = !![c₁ ^ 2, c₁ * z; c₁ * z, z ^ 2 + c₂ ^ 2] := by
    ext i j
    fin_cases i <;> fin_cases j
    · dsimp only [W]; rw [Matrix.mul_apply, Fin.sum_univ_two]; simp [L, Matrix.transpose_apply]; ring
    · dsimp only [W]; rw [Matrix.mul_apply, Fin.sum_univ_two]; simp [L, Matrix.transpose_apply]
    · dsimp only [W]; rw [Matrix.mul_apply, Fin.sum_univ_two]; simp [L, Matrix.transpose_apply]; ring
    · dsimp only [W]; rw [Matrix.mul_apply, Fin.sum_univ_two]; simp [L, Matrix.transpose_apply]; ring
  have hmul : W * Sig = 1 := by
    rw [hW]
    ext i j
    fin_cases i <;> fin_cases j <;>
    · simp [Sig, detW, Matrix.mul_apply, Fin.sum_univ_two]
      field_simp [hc₁.ne', hc₂.ne']
      ring
  have hS00 : 0 < Sig 0 0 := by
    norm_num [Sig]
    positivity
  have hS11 : 0 < Sig 1 1 := by
    norm_num [Sig]
    positivity
  have hcorr : Sig 0 1 / Real.sqrt (Sig 0 0 * Sig 1 1) = -z / Real.sqrt (z ^ 2 + c₂ ^ 2) := by
    have h00 : Sig 0 0 = detW⁻¹ * (z ^ 2 + c₂ ^ 2) := by simp [Sig]
    have h11 : Sig 1 1 = detW⁻¹ * c₁ ^ 2 := by simp [Sig]
    have h01 : Sig 0 1 = -(detW⁻¹ * (c₁ * z)) := by simp [Sig]
    rw [h00, h11, h01]
    have hprod : detW⁻¹ * (z ^ 2 + c₂ ^ 2) * (detW⁻¹ * c₁ ^ 2) =
        (detW⁻¹ * c₁) ^ 2 * (z ^ 2 + c₂ ^ 2) := by ring
    rw [hprod, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by positivity)]
    have hfac : detW⁻¹ * c₁ ≠ 0 := by positivity
    rw [div_eq_div_iff (mul_ne_zero hfac (Real.sqrt_pos.mpr hzc_pos).ne')
      (Real.sqrt_pos.mpr hzc_pos).ne']
    ring
  have hsq_lt : (-z / Real.sqrt (z ^ 2 + c₂ ^ 2)) ^ 2 < 1 := by
    rw [div_pow, neg_sq, Real.sq_sqrt hzc_pos.le, div_lt_one hzc_pos]
    linarith [sq_pos_of_pos hc₂]
  exact ⟨hmul, hS00, hS11, hcorr, hsq_lt⟩

end Bartlett2x2

section MarginalMoments

/-- Unnormalized marginal correlation kernel `k_ν(r) = (1 - r^2)^((ν - 3)/2)` for `ν = ν₂`. -/
noncomputable def corrKernel (ν r : ℝ) : ℝ :=
  (1 - r ^ 2) ^ ((ν - 3) / 2)

/-- Antiderivative `F_ν(r) = r * (1 - r^2)^((ν - 1)/2)` satisfying
`F_ν'(r) = (1 - ν * r^2) * k_ν(r)` on `(-1, 1)`. -/
noncomputable def corrAntideriv (ν r : ℝ) : ℝ :=
  r * (1 - r ^ 2) ^ ((ν - 1) / 2)

lemma corrKernel_eq_factor {ν r : ℝ} (hr : r ∈ Set.Icc (-1 : ℝ) 1) :
    corrKernel ν r = (1 - r) ^ ((ν - 3) / 2) * (1 + r) ^ ((ν - 3) / 2) := by
  unfold corrKernel
  have h1 : 0 ≤ 1 - r := sub_nonneg.mpr hr.2
  have h2 : 0 ≤ 1 + r := by linarith [hr.1]
  have hmul : (1 - r) * (1 + r) = 1 - r ^ 2 := by ring
  rw [← hmul, Real.mul_rpow h1 h2]

lemma corrKernel_even (ν r : ℝ) : corrKernel ν (-r) = corrKernel ν r := by
  simp [corrKernel]

lemma corrKernel_intervalIntegrable {ν : ℝ} (hν : 1 < ν) :
    IntervalIntegrable (corrKernel ν) volume (-1) 1 := by
  have hexp : -1 < (ν - 3) / 2 := by linarith
  have hright : IntervalIntegrable (corrKernel ν) volume 0 1 := by
    have hfactor : IntervalIntegrable
        (fun r : ℝ => (1 - r) ^ ((ν - 3) / 2) * (1 + r) ^ ((ν - 3) / 2)) volume 0 1 := by
      have h1 : IntervalIntegrable (fun r : ℝ => (1 - r) ^ ((ν - 3) / 2)) volume 0 1 := by
        simpa using ((intervalIntegral.intervalIntegrable_rpow' hexp (a := (0 : ℝ)) (b := 1)).comp_sub_left 1).symm
      have h2 : ContinuousOn (fun r : ℝ => (1 + r) ^ ((ν - 3) / 2)) (Set.Icc 0 1) := by
        refine ContinuousOn.rpow_const (by fun_prop) fun r hr => Or.inl ?_
        linarith [hr.1]
      exact h1.mul_continuousOn h2
    refine hfactor.congr_ae ?_
    filter_upwards [ae_restrict_mem measurableSet_uIoc] with r hr
    rw [Set.uIoc_of_le (by norm_num)] at hr
    exact (corrKernel_eq_factor ⟨by linarith [hr.1], hr.2⟩).symm
  have hleft : IntervalIntegrable (corrKernel ν) volume (-1) 0 := by
    have hfactor : IntervalIntegrable
        (fun r : ℝ => (1 + r) ^ ((ν - 3) / 2) * (1 - r) ^ ((ν - 3) / 2)) volume (-1) 0 := by
      have h1 : IntervalIntegrable (fun r : ℝ => (1 + r) ^ ((ν - 3) / 2)) volume (-1) 0 := by
        have hbase : IntervalIntegrable (fun t : ℝ => t ^ ((ν - 3) / 2)) volume ((-1 : ℝ) + 1) (0 + 1) :=
          intervalIntegral.intervalIntegrable_rpow' hexp
        simpa [add_comm] using hbase.comp_add_right 1
      have h2 : ContinuousOn (fun r : ℝ => (1 - r) ^ ((ν - 3) / 2)) (Set.Icc (-1) 0) := by
        refine ContinuousOn.rpow_const (by fun_prop) fun r hr => Or.inl ?_
        linarith [hr.2]
      exact h1.mul_continuousOn h2
    refine hfactor.congr_ae ?_
    filter_upwards [ae_restrict_mem measurableSet_uIoc] with r hr
    rw [Set.uIoc_of_le (by norm_num)] at hr
    rw [corrKernel_eq_factor ⟨hr.1.le, by linarith [hr.2]⟩, mul_comm]
  exact hleft.trans hright

lemma corrAntideriv_hasDerivAt {ν r : ℝ} (hr : r ∈ Set.Ioo (-1 : ℝ) 1) :
    HasDerivAt (corrAntideriv ν) ((1 - ν * r ^ 2) * corrKernel ν r) r := by
  have hpos : 0 < 1 - r ^ 2 := by nlinarith [hr.1, hr.2]
  have hne : 1 - r ^ 2 ≠ 0 := hpos.ne'
  have hbase : HasDerivAt (fun t : ℝ => 1 - t ^ 2) (-2 * r) r := by
    have h := (hasDerivAt_const r (1 : ℝ)).sub (hasDerivAt_pow 2 r)
    convert h using 1
    ring
  have hrpow : HasDerivAt (fun t : ℝ => (1 - t ^ 2) ^ ((ν - 1) / 2))
      ((-2 * r) * ((ν - 1) / 2) * (1 - r ^ 2) ^ ((ν - 1) / 2 - 1)) r :=
    hbase.rpow_const (Or.inl hne)
  have hprod : HasDerivAt (corrAntideriv ν)
      (1 * (1 - r ^ 2) ^ ((ν - 1) / 2) +
        r * ((-2 * r) * ((ν - 1) / 2) * (1 - r ^ 2) ^ ((ν - 1) / 2 - 1))) r :=
    (hasDerivAt_id r).mul hrpow
  have hpow_split : (1 - r ^ 2) ^ ((ν - 1) / 2) =
      (1 - r ^ 2) * (1 - r ^ 2) ^ ((ν - 3) / 2) := by
    have hexp : (ν - 1) / 2 = 1 + (ν - 3) / 2 := by ring
    rw [hexp, Real.rpow_add hpos, Real.rpow_one]
  have hpow_sub : (ν - 1) / 2 - 1 = (ν - 3) / 2 := by ring
  unfold corrKernel
  convert hprod using 1
  rw [hpow_split, hpow_sub]
  ring

lemma corrAntideriv_continuousOn {ν : ℝ} (hν : 1 < ν) :
    ContinuousOn (corrAntideriv ν) (Set.Icc (-1) 1) := by
  unfold corrAntideriv
  have hexp_pos : 0 ≤ (ν - 1) / 2 := by linarith
  refine continuousOn_id.mul ?_
  exact (Continuous.rpow_const (by fun_prop) fun _ => Or.inr hexp_pos).continuousOn

lemma corrKernel_integral_pos {ν : ℝ} (hν : 1 < ν) :
    0 < ∫ r in (-1 : ℝ)..1, corrKernel ν r := by
  have hint := corrKernel_intervalIntegrable hν
  have hsub : 0 < ∫ r in (-1 / 2 : ℝ)..(1 / 2), corrKernel ν r := by
    refine intervalIntegral.integral_pos (by norm_num) ?_ ?_ ⟨0, by norm_num, ?_⟩
    · refine ContinuousOn.rpow_const (by fun_prop) fun r hr => Or.inl ?_
      nlinarith [hr.1, hr.2]
    · intro r hr
      unfold corrKernel
      exact Real.rpow_nonneg (by nlinarith [hr.1, hr.2]) _
    · unfold corrKernel
      norm_num
  have hmono : ∫ r in (-1 / 2 : ℝ)..(1 / 2), corrKernel ν r ≤
      ∫ r in (-1 : ℝ)..1, corrKernel ν r := by
    refine intervalIntegral.integral_mono_interval (by norm_num) (by norm_num) (by norm_num)
      ?_ hint
    filter_upwards [ae_restrict_mem measurableSet_Ioc] with r hr
    unfold corrKernel
    exact Real.rpow_nonneg (by nlinarith [hr.1, hr.2]) _
  exact lt_of_lt_of_le hsub hmono

/-- Fundamental Theorem of Calculus moment identity on `[-1, 1]`:
`∫_{-1}^1 (1 - ν r^2) k_ν(r) dr = 0`, so `∫_{-1}^1 r^2 k_ν(r) dr = (1/ν) ∫_{-1}^1 k_ν(r) dr`. -/
theorem corrKernel_second_moment {ν : ℝ} (hν : 1 < ν) :
    ∫ r in (-1 : ℝ)..1, r ^ 2 * corrKernel ν r =
      (1 / ν) * ∫ r in (-1 : ℝ)..1, corrKernel ν r := by
  have hk : IntervalIntegrable (corrKernel ν) volume (-1) 1 := corrKernel_intervalIntegrable hν
  have hr2k : IntervalIntegrable (fun r : ℝ => r ^ 2 * corrKernel ν r) volume (-1) 1 :=
    hk.continuousOn_mul (by fun_prop)
  have hdiff_int : IntervalIntegrable (fun r : ℝ => (1 - ν * r ^ 2) * corrKernel ν r) volume (-1) 1 := by
    have heq : (fun r : ℝ => (1 - ν * r ^ 2) * corrKernel ν r) =
        (fun r : ℝ => corrKernel ν r - ν * (r ^ 2 * corrKernel ν r)) := by
      ext r; ring
    rw [heq]
    exact hk.sub (hr2k.const_mul ν)
  have hftc : ∫ r in (-1 : ℝ)..1, (1 - ν * r ^ 2) * corrKernel ν r =
      corrAntideriv ν 1 - corrAntideriv ν (-1) :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le (by norm_num)
      (corrAntideriv_continuousOn hν) (fun _ hr => corrAntideriv_hasDerivAt hr) hdiff_int
  have hbd : corrAntideriv ν 1 - corrAntideriv ν (-1) = 0 := by
    have hne : (ν - 1) / 2 ≠ 0 := by linarith
    simp [corrAntideriv, Real.zero_rpow hne]
  have hsplit : ∫ r in (-1 : ℝ)..1, (1 - ν * r ^ 2) * corrKernel ν r =
      (∫ r in (-1 : ℝ)..1, corrKernel ν r) - ν * ∫ r in (-1 : ℝ)..1, r ^ 2 * corrKernel ν r := by
    have heq : (fun r : ℝ => (1 - ν * r ^ 2) * corrKernel ν r) =
        (fun r : ℝ => corrKernel ν r - ν * (r ^ 2 * corrKernel ν r)) := by
      ext r; ring
    rw [heq, intervalIntegral.integral_sub hk (hr2k.const_mul ν),
      intervalIntegral.integral_const_mul]
  have hzero : (∫ r in (-1 : ℝ)..1, corrKernel ν r) -
      ν * ∫ r in (-1 : ℝ)..1, r ^ 2 * corrKernel ν r = 0 := by
    linarith [hftc, hbd, hsplit]
  have hν0 : ν ≠ 0 := by linarith
  field_simp [hν0]
  linarith

/-- Normalized marginal correlation PDF `f_ν(r) = k_ν(r) / Z_ν` on `[-1, 1]`. -/
noncomputable def corrPDF (ν r : ℝ) : ℝ :=
  corrKernel ν r / ∫ t in (-1 : ℝ)..1, corrKernel ν t

/-- Exact normalization, zero mean, and variance `1 / (df - p + 2) = s_r^2` of the
implied marginal correlation prior (`R/blca.R` line 54, `R/dependence.R` lines 7-10). -/
theorem correlation_prior_exact_moments (p : ℕ) (hp : 2 ≤ p) {s_r : ℝ}
    (hs0 : 0 < s_r) (hs1 : s_r < 1) :
    let df := (p : ℝ) - 2 + 1 / s_r ^ 2
    let ν₂ := df - (p : ℝ) + 2
    (∫ r in (-1 : ℝ)..1, corrPDF ν₂ r) = 1 ∧
    (∫ r in (-1 : ℝ)..1, r * corrPDF ν₂ r) = 0 ∧
    (∫ r in (-1 : ℝ)..1, r ^ 2 * corrPDF ν₂ r) = s_r ^ 2 := by
  dsimp only
  set df := (p : ℝ) - 2 + 1 / s_r ^ 2
  set ν₂ := df - (p : ℝ) + 2
  have hprop := prior_df_propriety p hp hs0 hs1
  have hν : 1 < ν₂ := hprop.2.2
  have hν_eq : ν₂ = 1 / s_r ^ 2 := hprop.2.1
  set Z := ∫ t in (-1 : ℝ)..1, corrKernel ν₂ t
  have hZpos : 0 < Z := corrKernel_integral_pos hν
  have hZne : Z ≠ 0 := hZpos.ne'
  have hnorm : (∫ r in (-1 : ℝ)..1, corrPDF ν₂ r) = 1 := by
    simp only [corrPDF, div_eq_mul_inv, intervalIntegral.integral_mul_const]
    exact mul_inv_cancel₀ hZne
  have hmean : (∫ r in (-1 : ℝ)..1, r * corrPDF ν₂ r) = 0 := by
    have heq : (fun r : ℝ => r * corrPDF ν₂ r) =
        (fun r : ℝ => (r * corrKernel ν₂ r) * Z⁻¹) := by
      ext r; simp [corrPDF, div_eq_mul_inv]; ring
    rw [heq, intervalIntegral.integral_mul_const]
    have hodd : ∫ r in (-1 : ℝ)..1, r * corrKernel ν₂ r = 0 := by
      have hneg := intervalIntegral.integral_comp_neg (fun r : ℝ => r * corrKernel ν₂ r)
        (a := (-1 : ℝ)) (b := 1)
      have hneg_simp : ∫ r in (-1 : ℝ)..1, (-r) * corrKernel ν₂ (-r) =
          -∫ r in (-1 : ℝ)..1, r * corrKernel ν₂ r := by
        have hfn : (fun r : ℝ => (-r) * corrKernel ν₂ (-r)) =
            (fun r : ℝ => -(r * corrKernel ν₂ r)) := by
          ext r; rw [corrKernel_even]; ring
        rw [hfn, intervalIntegral.integral_neg]
      have hsym : (∫ r in (-1 : ℝ)..1, (-r) * corrKernel ν₂ (-r)) =
          ∫ r in (-1 : ℝ)..1, r * corrKernel ν₂ r := by
        simpa using hneg
      linarith
    rw [hodd, zero_mul]
  have hvar : (∫ r in (-1 : ℝ)..1, r ^ 2 * corrPDF ν₂ r) = s_r ^ 2 := by
    have heq : (fun r : ℝ => r ^ 2 * corrPDF ν₂ r) =
        (fun r : ℝ => (r ^ 2 * corrKernel ν₂ r) * Z⁻¹) := by
      ext r; simp [corrPDF, div_eq_mul_inv]; ring
    rw [heq, intervalIntegral.integral_mul_const, corrKernel_second_moment hν]
    have h1 : (1 / ν₂) * Z * Z⁻¹ = 1 / ν₂ := by
      rw [mul_assoc, mul_inv_cancel₀ hZne, mul_one]
    rw [h1, hν_eq, one_div_one_div]
  exact ⟨hnorm, hmean, hvar⟩

end MarginalMoments

end BlcadepFormal
