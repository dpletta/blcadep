import BlcadepFormal.Thresholds
import BlcadepFormal.SliceSampler
import Mathlib.Analysis.Convex.Continuous
import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.FinCases

/-!
# Collapsed Ordinal Cutpoint Update

This module formalizes `draw_threshold()` in `R/sampler.R` and its use in `sample_chain()`.
The free cutpoint `τ` of a three-category item and that item's latent responses are updated as
one block: `τ` is drawn with the latent responses integrated out, then the latent responses are
drawn given the new `τ`. The parts of the argument that hold for any density are in
`SliceSampler.lean`.

* Collapsed category probabilities: a latent response that is `N(c, σ²)` given everything else
  falls in the middle category `(0, τ]` with probability `Φ((τ - c)/σ) - Φ(-c/σ)` and in the top
  category `(τ, ∞)` with probability `Φ((c - τ)/σ)`.
* Log-concavity: the collapsed log density of `τ` is concave on `(0, ∞)`, so every slice inside
  the prior support `(0, M)` is an interval.
* Collapsed density: on `(0, M)` the density is measurable and continuous, its slices have
  positive and finite length, and the slice sampler leaves it invariant.
* Latent block: integrating the latent responses of all participants out of their joint law
  gives the collapsed density times a factor that is free of `τ`, and the blocked update leaves
  the joint density of the cutpoint and the latent responses invariant.
-/

namespace BlcadepFormal

open MeasureTheory ProbabilityTheory Filter Topology
open scoped ENNReal

section NormalCalculus

lemma stdNormPDF_eq (x : ℝ) :
    stdNormPDF x = (Real.sqrt (2 * Real.pi))⁻¹ * Real.exp (-(x ^ 2) / 2) := by
  simp [stdNormPDF, gaussianPDFReal]

lemma stdNormPDF_hasDerivAt (x : ℝ) : HasDerivAt stdNormPDF (-x * stdNormPDF x) x := by
  have hinner : HasDerivAt (fun t : ℝ => -(t ^ 2) / 2) (-x) x := by
    have h := ((hasDerivAt_pow 2 x).neg).div_const 2
    convert h using 1
    simp
    ring
  have h := (hinner.exp).const_mul (Real.sqrt (2 * Real.pi))⁻¹
  have hfun : stdNormPDF = fun t => (Real.sqrt (2 * Real.pi))⁻¹ * Real.exp (-(t ^ 2) / 2) :=
    funext stdNormPDF_eq
  rw [hfun]
  convert h using 1
  ring

lemma stdNormPDF_continuous : Continuous stdNormPDF :=
  continuous_iff_continuousAt.mpr fun x => (stdNormPDF_hasDerivAt x).continuousAt

/-- `Φ(b) - Φ(a)` is the standard normal mass between `a` and `b`. -/
theorem stdNormCDF_sub_eq_integral (a b : ℝ) :
    stdNormCDF b - stdNormCDF a = ∫ t in a..b, stdNormPDF t :=
  intervalIntegral.integral_Iic_sub_Iic stdNormPDF_integrable.integrableOn
    stdNormPDF_integrable.integrableOn

lemma stdNormCDF_hasDerivAt (x : ℝ) : HasDerivAt stdNormCDF (stdNormPDF x) x := by
  have h := ((stdNormPDF_continuous.integral_hasStrictDerivAt 0 x).hasDerivAt).const_add
    (stdNormCDF 0)
  have hfun : stdNormCDF = fun u => stdNormCDF 0 + ∫ t in (0 : ℝ)..u, stdNormPDF t := by
    funext u
    linarith [stdNormCDF_sub_eq_integral 0 u]
  rw [hfun]
  exact h

lemma stdNormPDF_tendsto_atTop : Tendsto stdNormPDF atTop (𝓝 0) := by
  have hpow : Tendsto (fun x : ℝ => x ^ 2) atTop atTop := tendsto_pow_atTop two_ne_zero
  have hneg : Tendsto (fun x : ℝ => -(x ^ 2)) atTop atBot := tendsto_neg_atTop_atBot.comp hpow
  have hdiv : Tendsto (fun x : ℝ => -(x ^ 2) / 2) atTop atBot :=
    hneg.atBot_div_const (by norm_num)
  have hexp : Tendsto (fun x : ℝ => Real.exp (-(x ^ 2) / 2)) atTop (𝓝 0) :=
    Real.tendsto_exp_atBot.comp hdiv
  have h := hexp.const_mul (Real.sqrt (2 * Real.pi))⁻¹
  rw [mul_zero] at h
  exact h.congr fun x => (stdNormPDF_eq x).symm

lemma neg_stdNormPDF_hasDerivAt (t : ℝ) :
    HasDerivAt (fun t => -stdNormPDF t) (t * stdNormPDF t) t := by
  have h := (stdNormPDF_hasDerivAt t).neg
  convert h using 1
  ring

lemma neg_stdNormPDF_tendsto_atTop : Tendsto (fun t => -stdNormPDF t) atTop (𝓝 0) := by
  have h := stdNormPDF_tendsto_atTop.neg
  rwa [neg_zero] at h

lemma integrableOn_Ioi_mul_stdNormPDF {x : ℝ} (hx : 0 ≤ x) :
    IntegrableOn (fun t => t * stdNormPDF t) (Set.Ioi x) :=
  integrableOn_Ioi_deriv_of_nonneg' (fun t _ => neg_stdNormPDF_hasDerivAt t)
    (fun t ht => mul_nonneg (hx.trans (le_of_lt ht)) (stdNormPDF_nonneg t))
    neg_stdNormPDF_tendsto_atTop

/-- `∫_x^∞ t φ(t) dt = φ(x)`. -/
lemma integral_Ioi_mul_stdNormPDF {x : ℝ} (hx : 0 ≤ x) :
    ∫ t in Set.Ioi x, t * stdNormPDF t = stdNormPDF x := by
  have h := integral_Ioi_of_hasDerivAt_of_nonneg' (a := x)
    (fun t _ => neg_stdNormPDF_hasDerivAt t)
    (fun t ht => mul_nonneg (hx.trans (le_of_lt ht)) (stdNormPDF_nonneg t))
    neg_stdNormPDF_tendsto_atTop
  simpa using h

/-- Mills ratio bound in the form used below: `φ(u) + u Φ(u) ≥ 0` for every `u`. For `u < 0`
this is `x (1 - Φ(x)) ≤ φ(x)` with `x = -u`. -/
theorem stdNorm_mills_bound (u : ℝ) : 0 ≤ stdNormPDF u + u * stdNormCDF u := by
  rcases le_or_gt 0 u with hu | hu
  · exact add_nonneg (stdNormPDF_nonneg u) (mul_nonneg hu (stdNormCDF_pos u).le)
  · have hx : 0 < -u := by linarith
    have hcdf : stdNormCDF u = ∫ t in Set.Ioi (-u), stdNormPDF t := by
      have h1 := stdNormCDF_symm (-u)
      have h2 := stdNormCDF_add_tail (-u)
      rw [neg_neg] at h1
      linarith
    have hle : -u * ∫ t in Set.Ioi (-u), stdNormPDF t ≤ stdNormPDF (-u) := by
      rw [← integral_Ioi_mul_stdNormPDF hx.le, ← integral_const_mul]
      refine setIntegral_mono_on ?_ (integrableOn_Ioi_mul_stdNormPDF hx.le) measurableSet_Ioi ?_
      · exact (stdNormPDF_integrable.const_mul (-u)).integrableOn
      · intro t ht
        exact mul_le_mul_of_nonneg_right (le_of_lt ht) (stdNormPDF_nonneg t)
    rw [stdNormPDF_even] at hle
    rw [hcdf]
    linarith

/-- For `κ ≥ 0`, `u ↦ log (Φ(u) - κ)` is concave on any open interval where `Φ(u) > κ`. With
`κ = 0` this is log-concavity of `Φ`; with `κ = Φ(a)` it is log-concavity of the normal mass
of `(a, u]` in its upper end point. -/
theorem log_stdNormCDF_sub_concaveOn {κ : ℝ} (hκ : 0 ≤ κ) {D : Set ℝ} (hD : Convex ℝ D)
    (hDo : IsOpen D) (hpos : ∀ u ∈ D, κ < stdNormCDF u) :
    ConcaveOn ℝ D (fun u => Real.log (stdNormCDF u - κ)) := by
  set g : ℝ → ℝ := fun u => stdNormPDF u / (stdNormCDF u - κ) with hg
  have hsub : ∀ u, HasDerivAt (fun u => stdNormCDF u - κ) (stdNormPDF u) u := fun u =>
    (stdNormCDF_hasDerivAt u).sub_const κ
  have hf_deriv : ∀ u ∈ D, HasDerivAt (fun u => Real.log (stdNormCDF u - κ)) (g u) u :=
    fun u hu => (hsub u).log (sub_pos.mpr (hpos u hu)).ne'
  have hg_deriv : ∀ u ∈ D, HasDerivAt g
      ((-u * stdNormPDF u * (stdNormCDF u - κ) - stdNormPDF u * stdNormPDF u) /
        (stdNormCDF u - κ) ^ 2) u :=
    fun u hu => (stdNormPDF_hasDerivAt u).div (hsub u) (sub_pos.mpr (hpos u hu)).ne'
  have hint : interior D = D := hDo.interior_eq
  have hg_anti : AntitoneOn g D := by
    refine antitoneOn_of_deriv_nonpos hD ?_ ?_ ?_
    · exact fun u hu => (hg_deriv u hu).continuousAt.continuousWithinAt
    · rw [hint]
      exact fun u hu => (hg_deriv u hu).differentiableAt.differentiableWithinAt
    · rw [hint]
      intro u hu
      rw [(hg_deriv u hu).deriv]
      have hden : 0 < stdNormCDF u - κ := sub_pos.mpr (hpos u hu)
      have hφ := stdNormPDF_pos u
      have hkey : 0 ≤ u * (stdNormCDF u - κ) + stdNormPDF u := by
        rcases le_or_gt 0 u with h0 | h0
        · exact add_nonneg (mul_nonneg h0 hden.le) hφ.le
        · nlinarith [stdNorm_mills_bound u, mul_nonneg hκ (neg_nonneg.mpr h0.le)]
      apply div_nonpos_of_nonpos_of_nonneg _ (sq_nonneg _)
      nlinarith [mul_nonneg hφ.le hkey]
  refine AntitoneOn.concaveOn_of_deriv hD ?_ ?_ ?_
  · exact fun u hu => (hf_deriv u hu).continuousAt.continuousWithinAt
  · rw [hint]
    exact fun u hu => (hf_deriv u hu).differentiableAt.differentiableWithinAt
  · rw [hint]
    intro a ha b hb hab
    rw [(hf_deriv a ha).deriv, (hf_deriv b hb).deriv]
    exact hg_anti ha hb hab

end NormalCalculus

section CollapsedProbabilities

/-- Probability of the middle category `(0, τ]` for a latent response that is `N(c, σ²)` given
everything else: `pnorm((tau - center) / sd) - pnorm(-center / sd)` in `draw_threshold()`. -/
noncomputable def middleProb (Φ : ℝ → ℝ) (σ c τ : ℝ) : ℝ :=
  Φ ((τ - c) / σ) - Φ (-c / σ)

/-- Probability of the top category `(τ, ∞)`: `pnorm((center - tau) / sd)` in
`draw_threshold()`. -/
noncomputable def topProb (Φ : ℝ → ℝ) (σ c τ : ℝ) : ℝ :=
  Φ ((c - τ) / σ)

/-- With the latent response integrated out the three category probabilities are positive and
sum to one. The bottom one, `Φ(-c/σ)`, does not involve `τ`; `latent_block_mass` uses that to
keep bottom responses out of the cutpoint density. -/
theorem collapsed_category_probs_valid {Φ : ℝ → ℝ} (hΦ : ProbitCDF Φ) {σ : ℝ} (hσ : 0 < σ)
    (c : ℝ) {τ : ℝ} (hτ : 0 < τ) :
    0 < Φ (-c / σ) ∧ 0 < middleProb Φ σ c τ ∧ 0 < topProb Φ σ c τ ∧
      Φ (-c / σ) + middleProb Φ σ c τ + topProb Φ σ c τ = 1 := by
  have hlt : -c / σ < (τ - c) / σ := by
    apply div_lt_div_of_pos_right _ hσ
    linarith
  have hsymm := hΦ.symm ((τ - c) / σ)
  have harg : -((τ - c) / σ) = (c - τ) / σ := by ring
  rw [harg] at hsymm
  refine ⟨(hΦ.mem_Ioo _).1, ?_, (hΦ.mem_Ioo _).1, ?_⟩
  · exact sub_pos.mpr (hΦ.strictMono hlt)
  · unfold middleProb topProb
    linarith

/-- The variance `σ²` of a latent response given everything else, as a nonnegative real. -/
noncomputable def latentVar (σ : ℝ) : NNReal :=
  NNReal.mk (σ ^ 2) (sq_nonneg σ)

/-- Distribution function of `N(c, σ²)` in terms of the standard normal one. -/
lemma gaussianReal_Iic_toReal {σ : ℝ} (hσ : 0 < σ) (c x : ℝ) :
    (gaussianReal c (latentVar σ) (Set.Iic x)).toReal = stdNormCDF ((x - c) / σ) := by
  have hscale : (gaussianReal 0 1).map (σ * ·) = gaussianReal 0 (latentVar σ) := by
    have h := gaussianReal_map_const_mul (μ := 0) (v := 1) σ
    simpa [latentVar] using h
  have hshift : (gaussianReal 0 (latentVar σ)).map (· + c) = gaussianReal c (latentVar σ) := by
    have h := gaussianReal_map_add_const (μ := 0) (v := latentVar σ) c
    simpa using h
  have hpre1 : (fun t : ℝ => t + c) ⁻¹' Set.Iic x = Set.Iic (x - c) := by
    ext t
    simp [le_sub_iff_add_le]
  have hpre2 : (fun t : ℝ => σ * t) ⁻¹' Set.Iic (x - c) = Set.Iic ((x - c) / σ) := by
    ext t
    simp [le_div_iff₀' hσ]
  rw [← hshift, Measure.map_apply (measurable_add_const c) measurableSet_Iic, hpre1, ← hscale,
    Measure.map_apply (measurable_const_mul σ) measurableSet_Iic, hpre2,
    gaussianReal_apply_eq_integral 0 one_ne_zero]
  exact ENNReal.toReal_ofReal (stdNormCDF_pos _).le

/-- Integrating the latent response out of the middle category `(0, τ]` under its conditional
law `N(c, σ²)` gives `middleProb`. -/
theorem gaussian_middle_mass {σ : ℝ} (hσ : 0 < σ) (c : ℝ) {τ : ℝ} (hτ : 0 ≤ τ) :
    (gaussianReal c (latentVar σ) (Set.Ioc 0 τ)).toReal = middleProb stdNormCDF σ c τ := by
  have hdiff : Set.Ioc (0 : ℝ) τ = Set.Iic τ \ Set.Iic 0 := by
    ext t
    simp only [Set.mem_Ioc, Set.mem_sdiff, Set.mem_Iic, not_le]
    tauto
  rw [hdiff, measure_sdiff (Set.Iic_subset_Iic.mpr hτ) measurableSet_Iic.nullMeasurableSet
    (measure_ne_top _ _), ENNReal.toReal_sub_of_le (measure_mono (Set.Iic_subset_Iic.mpr hτ))
    (measure_ne_top _ _), gaussianReal_Iic_toReal hσ, gaussianReal_Iic_toReal hσ]
  unfold middleProb
  rw [zero_sub]

/-- Integrating the latent response out of the top category `(τ, ∞)` gives `topProb`. -/
theorem gaussian_top_mass {σ : ℝ} (hσ : 0 < σ) (c τ : ℝ) :
    (gaussianReal c (latentVar σ) (Set.Ioi τ)).toReal = topProb stdNormCDF σ c τ := by
  have hcompl : Set.Ioi τ = (Set.Iic τ)ᶜ := (Set.compl_Iic).symm
  rw [hcompl, prob_compl_eq_one_sub measurableSet_Iic,
    ENNReal.toReal_sub_of_le prob_le_one ENNReal.one_ne_top, ENNReal.toReal_one,
    gaussianReal_Iic_toReal hσ]
  unfold topProb
  have harg : (c - τ) / σ = -((τ - c) / σ) := by ring
  rw [harg, stdNormCDF_symm]

end CollapsedProbabilities

section LogConcavity

/-- Concavity is preserved by an affine change of variable. -/
lemma concaveOn_comp_affine {f : ℝ → ℝ} {D : Set ℝ} (hf : ConcaveOn ℝ D f) (m b : ℝ) :
    ConcaveOn ℝ {τ | m * τ + b ∈ D} (fun τ => f (m * τ + b)) := by
  have hcomb : ∀ x y s t : ℝ, s + t = 1 →
      m * (s • x + t • y) + b = s • (m * x + b) + t • (m * y + b) := by
    intro x y s t hst
    simp only [smul_eq_mul]
    linear_combination (-b) * hst
  refine ⟨?_, ?_⟩
  · intro x hx y hy s t hs ht hst
    simp only [Set.mem_ofPred_eq] at hx hy ⊢
    rw [hcomb x y s t hst]
    exact hf.1 hx hy hs ht hst
  · intro x hx y hy s t hs ht hst
    simp only [Set.mem_ofPred_eq] at hx hy
    simp only [hcomb x y s t hst]
    exact hf.2 hx hy hs ht hst

lemma concaveOn_finset_sum {ι : Type*} (s : Finset ι) {D : Set ℝ} (hD : Convex ℝ D)
    (f : ι → ℝ → ℝ) (hf : ∀ i ∈ s, ConcaveOn ℝ D (f i)) :
    ConcaveOn ℝ D (fun τ => ∑ i ∈ s, f i τ) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using concaveOn_const (0 : ℝ) hD
  | insert a s ha ih =>
    have h1 := hf a (Finset.mem_insert_self a s)
    have h2 := ih fun i hi => hf i (Finset.mem_insert_of_mem hi)
    have h := h1.add h2
    have hfun : (fun τ => ∑ i ∈ insert a s, f i τ) = f a + fun τ => ∑ i ∈ s, f i τ := by
      funext τ
      simp [Finset.sum_insert ha]
    rw [hfun]
    exact h

/-- The log probability of a middle response is concave in the cutpoint on `(0, ∞)`. -/
theorem log_middleProb_concaveOn {σ : ℝ} (hσ : 0 < σ) (c : ℝ) :
    ConcaveOn ℝ (Set.Ioi 0) (fun τ => Real.log (middleProb stdNormCDF σ c τ)) := by
  have hbase := log_stdNormCDF_sub_concaveOn (κ := stdNormCDF (-c / σ)) (stdNormCDF_pos _).le
    (convex_Ioi (-c / σ)) isOpen_Ioi (fun u hu => stdNormCDF_strictMono hu)
  have h := concaveOn_comp_affine hbase σ⁻¹ (-c / σ)
  have hset : {τ : ℝ | σ⁻¹ * τ + -c / σ ∈ Set.Ioi (-c / σ)} = Set.Ioi 0 := by
    ext τ
    simp only [Set.mem_ofPred_eq, Set.mem_Ioi, lt_add_iff_pos_left]
    exact mul_pos_iff_of_pos_left (inv_pos.mpr hσ)
  have hfun : (fun τ => Real.log (middleProb stdNormCDF σ c τ)) =
      fun τ => Real.log (stdNormCDF (σ⁻¹ * τ + -c / σ) - stdNormCDF (-c / σ)) := by
    funext τ
    unfold middleProb
    congr 3
    ring
  rw [hset] at h
  rw [hfun]
  exact h

/-- The log probability of a top response is concave in the cutpoint. -/
theorem log_topProb_concaveOn {σ : ℝ} (c : ℝ) :
    ConcaveOn ℝ (Set.Ioi 0) (fun τ => Real.log (topProb stdNormCDF σ c τ)) := by
  have hbase := log_stdNormCDF_sub_concaveOn (κ := 0) le_rfl convex_univ isOpen_univ
    (fun u _ => stdNormCDF_pos u)
  have h := concaveOn_comp_affine hbase (-σ⁻¹) (c / σ)
  have hfun : (fun τ => Real.log (topProb stdNormCDF σ c τ)) =
      fun τ => Real.log (stdNormCDF (-σ⁻¹ * τ + c / σ) - 0) := by
    funext τ
    unfold topProb
    rw [sub_zero]
    congr 2
    ring
  rw [hfun]
  exact h.subset (fun τ _ => by simp) (convex_Ioi 0)

/-- Log density of the cutpoint with the item's latent responses integrated out, up to a
constant: `log_density` in `draw_threshold()`. `mid` and `top` index the participants observed
in the middle and top categories and `c i` is the conditional mean of participant `i`. -/
noncomputable def collapsedLogDensity {ι : Type*} (mid top : Finset ι) (σ : ℝ) (c : ι → ℝ)
    (τ : ℝ) : ℝ :=
  ∑ i ∈ mid, Real.log (middleProb stdNormCDF σ (c i) τ) +
    ∑ i ∈ top, Real.log (topProb stdNormCDF σ (c i) τ)

theorem collapsedLogDensity_concaveOn {ι : Type*} (mid top : Finset ι) {σ : ℝ} (hσ : 0 < σ)
    (c : ι → ℝ) : ConcaveOn ℝ (Set.Ioi 0) (collapsedLogDensity mid top σ c) := by
  have h1 := concaveOn_finset_sum mid (convex_Ioi (0 : ℝ))
    (fun i τ => Real.log (middleProb stdNormCDF σ (c i) τ))
    (fun i _ => log_middleProb_concaveOn hσ (c i))
  have h2 := concaveOn_finset_sum top (convex_Ioi (0 : ℝ))
    (fun i τ => Real.log (topProb stdNormCDF σ (c i) τ))
    (fun i _ => log_topProb_concaveOn (c i))
  exact h1.add h2

/-- Slice of the collapsed cutpoint density at log level `y` inside the prior support `(0, M)`. -/
def collapsedSlice {ι : Type*} (mid top : Finset ι) (σ : ℝ) (c : ι → ℝ) (M y : ℝ) : Set ℝ :=
  {τ | τ ∈ Set.Ioo 0 M ∧ y < collapsedLogDensity mid top σ c τ}

/-- Every slice is an interval. -/
theorem collapsedSlice_ordConnected {ι : Type*} (mid top : Finset ι) {σ : ℝ} (hσ : 0 < σ)
    (c : ι → ℝ) (M y : ℝ) : (collapsedSlice mid top σ c M y).OrdConnected := by
  have h1 : Convex ℝ {τ | τ ∈ Set.Ioi (0 : ℝ) ∧ y < collapsedLogDensity mid top σ c τ} :=
    (collapsedLogDensity_concaveOn mid top hσ c).convex_gt y
  have hset : collapsedSlice mid top σ c M y =
      {τ | τ ∈ Set.Ioi (0 : ℝ) ∧ y < collapsedLogDensity mid top σ c τ} ∩ Set.Iio M := by
    ext τ
    simp only [collapsedSlice, Set.mem_ofPred_eq, Set.mem_Ioo, Set.mem_Ioi, Set.mem_inter_iff,
      Set.mem_Iio]
    tauto
  rw [hset]
  exact convex_iff_ordConnected.mp (h1.inter (convex_Iio M))

end LogConcavity

section CollapsedDensity

lemma stdNormCDF_continuous : Continuous stdNormCDF :=
  continuous_iff_continuousAt.mpr fun x => (stdNormCDF_hasDerivAt x).continuousAt

lemma middleProb_pos {σ : ℝ} (hσ : 0 < σ) (c : ℝ) {τ : ℝ} (hτ : 0 < τ) :
    0 < middleProb stdNormCDF σ c τ :=
  (collapsed_category_probs_valid stdNormCDF_is_probitCDF hσ c hτ).2.1

lemma topProb_pos (σ c τ : ℝ) : 0 < topProb stdNormCDF σ c τ :=
  stdNormCDF_pos _

lemma collapsedLogDensity_measurable {ι : Type*} (mid top : Finset ι) (σ : ℝ) (c : ι → ℝ) :
    Measurable (collapsedLogDensity mid top σ c) := by
  have hΦ : Measurable stdNormCDF := stdNormCDF_continuous.measurable
  have hmid : ∀ i ∈ mid, Measurable fun τ => Real.log (middleProb stdNormCDF σ (c i) τ) :=
    fun i _ => Real.measurable_log.comp
      ((hΦ.comp ((measurable_id.sub_const (c i)).div_const σ)).sub_const _)
  have htop : ∀ i ∈ top, Measurable fun τ => Real.log (topProb stdNormCDF σ (c i) τ) :=
    fun i _ => Real.measurable_log.comp
      (hΦ.comp ((measurable_id.const_sub (c i)).div_const σ))
  exact (Finset.measurable_sum mid hmid).add (Finset.measurable_sum top htop)

lemma collapsedLogDensity_continuousOn {ι : Type*} (mid top : Finset ι) {σ : ℝ} (hσ : 0 < σ)
    (c : ι → ℝ) : ContinuousOn (collapsedLogDensity mid top σ c) (Set.Ioi 0) :=
  (collapsedLogDensity_concaveOn mid top hσ c).continuousOn isOpen_Ioi

/-- Unnormalized density of the cutpoint with the item's latent responses integrated out:
`exp (collapsedLogDensity …)` on the prior support `(0, M)` and zero outside it. -/
noncomputable def collapsedDensity {ι : Type*} (mid top : Finset ι) (σ : ℝ) (c : ι → ℝ)
    (M τ : ℝ) : ℝ :=
  if τ ∈ Set.Ioo 0 M then Real.exp (collapsedLogDensity mid top σ c τ) else 0

lemma collapsedDensity_measurable {ι : Type*} (mid top : Finset ι) (σ : ℝ) (c : ι → ℝ)
    (M : ℝ) : Measurable (collapsedDensity mid top σ c M) :=
  Measurable.ite measurableSet_Ioo
    (Real.measurable_exp.comp (collapsedLogDensity_measurable mid top σ c)) measurable_const

/-- The slice of the density at a positive level `y` is the slice of the log density at
`log y`, the set that `draw_threshold()` works with. -/
theorem collapsedDensity_slice_eq {ι : Type*} (mid top : Finset ι) (σ : ℝ) (c : ι → ℝ)
    (M : ℝ) {y : ℝ} (hy : 0 < y) :
    {τ | y < collapsedDensity mid top σ c M τ} = collapsedSlice mid top σ c M (Real.log y) := by
  ext τ
  simp only [collapsedDensity, collapsedSlice, Set.mem_ofPred_eq]
  by_cases hτ : τ ∈ Set.Ioo 0 M
  · simp only [hτ, ite_true, true_and]
    exact (Real.log_lt_iff_lt_exp hy).symm
  · simp only [hτ, ite_false, false_and, iff_false, not_lt]
    exact hy.le

/-- Every slice at a positive level has finite length, because it lies in `(0, M)`. -/
theorem collapsedDensity_sliceLength_ne_top {ι : Type*} (mid top : Finset ι) (σ : ℝ)
    (c : ι → ℝ) (M : ℝ) {y : ℝ} (hy : 0 < y) :
    sliceLength (collapsedDensity mid top σ c M) y ≠ ∞ := by
  unfold sliceLength
  rw [collapsedDensity_slice_eq mid top σ c M hy]
  have hsub : collapsedSlice mid top σ c M (Real.log y) ⊆ Set.Ioo 0 M := fun τ hτ => hτ.1
  refine ne_top_of_le_ne_top ?_ (measure_mono hsub)
  simp [Real.volume_Ioo]

/-- Every slice below the density has positive length, because the density is continuous on
`(0, M)`. -/
theorem collapsedDensity_sliceLength_ne_zero {ι : Type*} (mid top : Finset ι) {σ : ℝ}
    (hσ : 0 < σ) (c : ι → ℝ) (M : ℝ) {τ y : ℝ} (hy : 0 < y)
    (hlt : y < collapsedDensity mid top σ c M τ) :
    sliceLength (collapsedDensity mid top σ c M) y ≠ 0 := by
  unfold sliceLength
  rw [collapsedDensity_slice_eq mid top σ c M hy]
  have hmem : τ ∈ collapsedSlice mid top σ c M (Real.log y) := by
    rw [← collapsedDensity_slice_eq mid top σ c M hy]
    exact hlt
  have hcont : ContinuousOn (collapsedLogDensity mid top σ c) (Set.Ioo 0 M) :=
    (collapsedLogDensity_continuousOn mid top hσ c).mono Set.Ioo_subset_Ioi_self
  have hopen : IsOpen (collapsedSlice mid top σ c M (Real.log y)) := by
    have h := hcont.isOpen_inter_preimage isOpen_Ioo (isOpen_Ioi (a := Real.log y))
    have hset : collapsedSlice mid top σ c M (Real.log y) =
        Set.Ioo 0 M ∩ collapsedLogDensity mid top σ c ⁻¹' Set.Ioi (Real.log y) := by
      ext t
      simp [collapsedSlice]
    rw [hset]
    exact h
  exact (hopen.measure_pos volume ⟨τ, hmem⟩).ne'

/-- **Slice update.** The slice sampler whose target is the collapsed cutpoint density leaves
that density invariant. -/
theorem collapsed_slice_kernel_invariant {ι : Type*} (mid top : Finset ι) {σ : ℝ}
    (hσ : 0 < σ) (c : ι → ℝ) (M τ' : ℝ) :
    ∫⁻ τ, ENNReal.ofReal (collapsedDensity mid top σ c M τ) *
        sliceKernel (collapsedDensity mid top σ c M) τ τ' =
      ENNReal.ofReal (collapsedDensity mid top σ c M τ') :=
  slice_kernel_invariant (collapsedDensity_measurable mid top σ c M)
    (fun _ _ hy hlt => collapsedDensity_sliceLength_ne_zero mid top hσ c M hy hlt)
    (fun _ hy => collapsedDensity_sliceLength_ne_top mid top σ c M hy) τ'

end CollapsedDensity

section LatentBlock

variable {ι : Type*} [Fintype ι]

/-- Latent responses compatible with an observed category of a three-category item whose free
cutpoint is `τ`. `none` is a missing response. -/
def categorySet (y : Option (Fin 3)) (τ : ℝ) : Set ℝ :=
  {s | ObsCompatible y true τ s}

lemma categorySet_none (τ : ℝ) : categorySet none τ = Set.univ := by
  ext s
  simp [categorySet, ObsCompatible]

lemma categorySet_bottom (τ : ℝ) : categorySet (some 0) τ = Set.Iic 0 := by
  ext s
  simp [categorySet, ObsCompatible]

lemma categorySet_middle (τ : ℝ) : categorySet (some 1) τ = Set.Ioc 0 τ := by
  ext s
  simp [categorySet, ObsCompatible]

lemma categorySet_top (τ : ℝ) : categorySet (some 2) τ = Set.Ioi τ := by
  ext s
  simp [categorySet, ObsCompatible]

lemma measurableSet_categorySet (y : Option (Fin 3)) (τ : ℝ) :
    MeasurableSet (categorySet y τ) := by
  rcases y with _ | k
  · rw [categorySet_none]
    exact MeasurableSet.univ
  · fin_cases k
    · show MeasurableSet (categorySet (some 0) τ)
      rw [categorySet_bottom]
      exact measurableSet_Iic
    · show MeasurableSet (categorySet (some 1) τ)
      rw [categorySet_middle]
      exact measurableSet_Ioc
    · show MeasurableSet (categorySet (some 2) τ)
      rw [categorySet_top]
      exact measurableSet_Ioi

/-- Probability of one participant's observed category with the latent response integrated
out. A missing response has probability one. -/
lemma gaussian_category_mass {σ : ℝ} (hσ : 0 < σ) (c : ℝ) {τ : ℝ} (hτ : 0 < τ)
    (y : Option (Fin 3)) :
    (gaussianReal c (latentVar σ) (categorySet y τ)).toReal =
      (if y = some 0 then stdNormCDF (-c / σ) else 1) *
        (if y = some 1 then middleProb stdNormCDF σ c τ else 1) *
          (if y = some 2 then topProb stdNormCDF σ c τ else 1) := by
  rcases y with _ | k
  · simp [categorySet_none]
  · fin_cases k
    · show (gaussianReal c (latentVar σ) (categorySet (some 0) τ)).toReal = _
      rw [categorySet_bottom, gaussianReal_Iic_toReal hσ, zero_sub]
      simp
    · show (gaussianReal c (latentVar σ) (categorySet (some 1) τ)).toReal = _
      rw [categorySet_middle, gaussian_middle_mass hσ c hτ.le]
      simp
    · show (gaussianReal c (latentVar σ) (categorySet (some 2) τ)).toReal = _
      rw [categorySet_top, gaussian_top_mass hσ]
      simp

/-- Participants observed in category `k`. -/
def observedIn (y : ι → Option (Fin 3)) (k : Fin 3) : Finset ι :=
  Finset.univ.filter fun i => y i = some k

/-- Law of the item's latent responses given everything else, before the item's own observed
categories are taken into account: independent `N(c i, σ²)` across participants. -/
noncomputable def latentLaw (σ : ℝ) (c : ι → ℝ) : Measure (ι → ℝ) :=
  Measure.pi fun i => gaussianReal (c i) (latentVar σ)

instance (σ : ℝ) (c : ι → ℝ) : IsProbabilityMeasure (latentLaw σ c) := by
  unfold latentLaw
  infer_instance

/-- Latent responses of all participants that are compatible with their observed categories. -/
def categoryBox (y : ι → Option (Fin 3)) (τ : ℝ) : Set (ι → ℝ) :=
  Set.univ.pi fun i => categorySet (y i) τ

lemma measurableSet_categoryBox (y : ι → Option (Fin 3)) (τ : ℝ) :
    MeasurableSet (categoryBox y τ) :=
  MeasurableSet.univ_pi fun i => measurableSet_categorySet (y i) τ

/-- **Target.** With the item's latent responses integrated out, the probability of the
observed categories is the product over participants of their category probabilities. That
product is `exp (collapsedLogDensity …)` times the bottom-category probabilities, which are
free of `τ`. Missing responses contribute a factor of one. -/
theorem latent_block_mass (y : ι → Option (Fin 3)) {σ : ℝ} (hσ : 0 < σ) (c : ι → ℝ) {τ : ℝ}
    (hτ : 0 < τ) :
    (latentLaw σ c (categoryBox y τ)).toReal =
      (∏ i ∈ observedIn y 0, stdNormCDF (-c i / σ)) *
        Real.exp (collapsedLogDensity (observedIn y 1) (observedIn y 2) σ c τ) := by
  unfold latentLaw categoryBox observedIn collapsedLogDensity
  rw [Measure.pi_pi, ENNReal.toReal_prod]
  simp_rw [gaussian_category_mass hσ _ hτ]
  rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib, Real.exp_add, Real.exp_sum,
    Real.exp_sum, Finset.prod_filter, Finset.prod_filter, Finset.prod_filter, mul_assoc]
  congr 1
  congr 1
  · refine Finset.prod_congr rfl fun i _ => ?_
    split_ifs
    · exact (Real.exp_log (middleProb_pos hσ (c i) hτ)).symm
    · rfl
  · refine Finset.prod_congr rfl fun i _ => ?_
    split_ifs
    · exact (Real.exp_log (topProb_pos σ (c i) τ)).symm
    · rfl

lemma latentLaw_categoryBox_pos (y : ι → Option (Fin 3)) {σ : ℝ} (hσ : 0 < σ) (c : ι → ℝ)
    {τ : ℝ} (hτ : 0 < τ) : 0 < (latentLaw σ c (categoryBox y τ)).toReal := by
  rw [latent_block_mass y hσ c hτ]
  exact mul_pos (Finset.prod_pos fun i _ => stdNormCDF_pos _) (Real.exp_pos _)

/-- Conditional density of the item's latent responses given the cutpoint, relative to
`latentLaw`: the law restricted to the category box and renormalized, which is a product of
truncated normal densities. For a cutpoint outside the prior support the joint density is zero
whatever this value is, and it is set to one. -/
noncomputable def latentDensity (y : ι → Option (Fin 3)) (σ : ℝ) (c : ι → ℝ) (M τ : ℝ)
    (b : ι → ℝ) : ℝ≥0∞ :=
  if τ ∈ Set.Ioo 0 M then
    (categoryBox y τ).indicator (fun _ => (latentLaw σ c (categoryBox y τ))⁻¹) b
  else 1

lemma latentDensity_measurable (y : ι → Option (Fin 3)) (σ : ℝ) (c : ι → ℝ) (M τ : ℝ) :
    Measurable (latentDensity y σ c M τ) := by
  unfold latentDensity
  split_ifs
  · exact measurable_const.indicator (measurableSet_categoryBox y τ)
  · exact measurable_const

lemma latentDensity_ne_top (y : ι → Option (Fin 3)) {σ : ℝ} (hσ : 0 < σ) (c : ι → ℝ)
    (M τ : ℝ) (b : ι → ℝ) : latentDensity y σ c M τ b ≠ ∞ := by
  unfold latentDensity
  split_ifs with hτ
  · have hne : latentLaw σ c (categoryBox y τ) ≠ 0 := fun h => by
      have hpos := latentLaw_categoryBox_pos y hσ c hτ.1
      rw [h] at hpos
      simp at hpos
    by_cases hb : b ∈ categoryBox y τ
    · rw [Set.indicator_of_mem hb]
      exact ENNReal.inv_ne_top.mpr hne
    · rw [Set.indicator_of_notMem hb]
      exact ENNReal.zero_ne_top
  · exact ENNReal.one_ne_top

/-- The conditional density of the latent responses integrates to one for every cutpoint. -/
lemma lintegral_latentDensity (y : ι → Option (Fin 3)) {σ : ℝ} (hσ : 0 < σ) (c : ι → ℝ)
    (M τ : ℝ) : ∫⁻ b, latentDensity y σ c M τ b ∂(latentLaw σ c) = 1 := by
  unfold latentDensity
  split_ifs with hτ
  · have hne : latentLaw σ c (categoryBox y τ) ≠ 0 := fun h => by
      have hpos := latentLaw_categoryBox_pos y hσ c hτ.1
      rw [h] at hpos
      simp at hpos
    rw [lintegral_indicator_const (measurableSet_categoryBox y τ)]
    exact ENNReal.inv_mul_cancel hne (measure_ne_top _ _)
  · simp

/-- Cutpoints in the prior support `(0, M)` paired with latent responses that are compatible
with the observed categories: the support of the joint density of the cutpoint and the item's
latent responses. -/
def jointSupport (y : ι → Option (Fin 3)) (M : ℝ) : Set (ℝ × (ι → ℝ)) :=
  {p | p.1 ∈ Set.Ioo 0 M ∧ p.2 ∈ categoryBox y p.1}

/-- **Joint density.** The product of the collapsed cutpoint density and the conditional
density of the latent responses is, up to the `τ`-free constant from the bottom category, the
indicator that the cutpoint lies in its prior support and every latent response is compatible
with its observed category. Relative to Lebesgue measure times `latentLaw` this is the joint
density of the cutpoint and the item's latent responses given everything else. -/
theorem collapsed_joint_density (y : ι → Option (Fin 3)) {σ : ℝ} (hσ : 0 < σ) (c : ι → ℝ)
    (M τ : ℝ) (b : ι → ℝ) :
    ENNReal.ofReal (collapsedDensity (observedIn y 1) (observedIn y 2) σ c M τ) *
        latentDensity y σ c M τ b =
      (ENNReal.ofReal (∏ i ∈ observedIn y 0, stdNormCDF (-c i / σ)))⁻¹ *
        (jointSupport y M).indicator 1 (τ, b) := by
  unfold collapsedDensity latentDensity
  by_cases hτ : τ ∈ Set.Ioo 0 M
  · simp only [hτ, ite_true]
    by_cases hb : b ∈ categoryBox y τ
    · have hmem : (τ, b) ∈ jointSupport y M := ⟨hτ, hb⟩
      rw [Set.indicator_of_mem hb, Set.indicator_of_mem hmem, Pi.one_apply, mul_one]
      have hC : 0 < ∏ i ∈ observedIn y 0, stdNormCDF (-c i / σ) :=
        Finset.prod_pos fun i _ => stdNormCDF_pos _
      have hE : 0 < Real.exp (collapsedLogDensity (observedIn y 1) (observedIn y 2) σ c τ) :=
        Real.exp_pos _
      have hmass : latentLaw σ c (categoryBox y τ) =
          ENNReal.ofReal (∏ i ∈ observedIn y 0, stdNormCDF (-c i / σ)) *
            ENNReal.ofReal
              (Real.exp (collapsedLogDensity (observedIn y 1) (observedIn y 2) σ c τ)) := by
        rw [← ENNReal.ofReal_mul hC.le, ← latent_block_mass y hσ c hτ.1,
          ENNReal.ofReal_toReal (measure_ne_top _ _)]
      have hC0 : ENNReal.ofReal (∏ i ∈ observedIn y 0, stdNormCDF (-c i / σ)) ≠ 0 := by
        simpa using hC
      have hE0 : ENNReal.ofReal
          (Real.exp (collapsedLogDensity (observedIn y 1) (observedIn y 2) σ c τ)) ≠ 0 := by
        simpa using hE
      rw [hmass, ENNReal.mul_inv (Or.inl hC0) (Or.inl ENNReal.ofReal_ne_top), mul_comm,
        mul_assoc, ENNReal.inv_mul_cancel hE0 ENNReal.ofReal_ne_top, mul_one]
    · have hmem : (τ, b) ∉ jointSupport y M := fun h => hb h.2
      rw [Set.indicator_of_notMem hb, Set.indicator_of_notMem hmem, mul_zero, mul_zero]
  · have hmem : (τ, b) ∉ jointSupport y M := fun h => hτ h.1
    rw [Set.indicator_of_notMem hmem, mul_zero]
    simp [hτ]

/-- **Block.** The update in `sample_chain()` moves the cutpoint with the slice sampler for
its collapsed density and then redraws the item's latent responses from their conditional
density given the new cutpoint. That update leaves invariant the joint density of
`collapsed_joint_density`. -/
theorem collapsed_blocked_update_invariant (y : ι → Option (Fin 3)) {σ : ℝ} (hσ : 0 < σ)
    (c : ι → ℝ) (M τ' : ℝ) (b' : ι → ℝ) :
    ∫⁻ τ, ∫⁻ b,
        (ENNReal.ofReal (collapsedDensity (observedIn y 1) (observedIn y 2) σ c M τ) *
            latentDensity y σ c M τ b) *
          (sliceKernel (collapsedDensity (observedIn y 1) (observedIn y 2) σ c M) τ τ' *
            latentDensity y σ c M τ' b') ∂(latentLaw σ c) =
      ENNReal.ofReal (collapsedDensity (observedIn y 1) (observedIn y 2) σ c M τ') *
        latentDensity y σ c M τ' b' :=
  blocked_update_invariant volume (latentLaw σ c)
    (fun τ => ENNReal.ofReal (collapsedDensity (observedIn y 1) (observedIn y 2) σ c M τ))
    (latentDensity y σ c M)
    (sliceKernel (collapsedDensity (observedIn y 1) (observedIn y 2) σ c M))
    (lintegral_latentDensity y hσ c M) (latentDensity_measurable y σ c M)
    (latentDensity_ne_top y hσ c M)
    (collapsed_slice_kernel_invariant (observedIn y 1) (observedIn y 2) hσ c M) τ' b'

end LatentBlock

end BlcadepFormal
