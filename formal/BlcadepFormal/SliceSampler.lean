import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.MeasureTheory.Measure.Prod
import Mathlib.MeasureTheory.Constructions.BorelSpace.Order
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Probability.ConditionalProbability

/-!
# Slice Sampling and Blocked Updates

This module holds the parts of `draw_threshold()` in `R/sampler.R` that do not depend on the
model: the slice sampler for an unnormalized density on the real line, and the update of a
parameter and a set of latent variables as one block.

* Brackets: when every slice is an interval, the bracket found by stepping out covers the
  slice and shrinkage keeps it covered.
* Shrinkage: the point returned by the shrinkage loop, started from any bracket that covers
  the slice, is uniform on the slice.
* Level: the level drawn on the log scale is the log of a uniform level below the density.
* Kernel: the transition density of the slice sampler is in detailed balance with the
  density, integrates to one, and leaves the density invariant.
* Blocking: moving a parameter with a kernel that leaves its marginal density invariant and
  then redrawing the latent variables from their conditional density leaves the joint
  density invariant.
-/

namespace BlcadepFormal

open MeasureTheory ProbabilityTheory
open scoped ENNReal

section Brackets

/-- A point outside an interval `S` and below a member of `S` is below all of `S`. -/
theorem slice_above_of_notMem {S : Set ℝ} (hS : S.OrdConnected) {x₀ p : ℝ} (hx₀ : x₀ ∈ S)
    (hp : p ∉ S) (hlt : p < x₀) : S ⊆ Set.Ioi p := by
  intro s hs
  by_contra hle
  exact hp (hS.out hs hx₀ ⟨not_lt.mp hle, hlt.le⟩)

/-- A point outside an interval `S` and above a member of `S` is above all of `S`. -/
theorem slice_below_of_notMem {S : Set ℝ} (hS : S.OrdConnected) {x₀ p : ℝ} (hx₀ : x₀ ∈ S)
    (hp : p ∉ S) (hlt : x₀ < p) : S ⊆ Set.Iio p := by
  intro s hs
  by_contra hle
  exact hp (hS.out hx₀ hs ⟨hlt.le, not_lt.mp hle⟩)

/-- Stepping out in `draw_threshold()` moves each end point until it leaves the prior support
`(lo, hi)` or the slice, then clips it to the support. Whatever step sizes were used, the
resulting bracket covers the slice. -/
theorem slice_bracket_covers {S : Set ℝ} (hS : S.OrdConnected) {x₀ L R lo hi : ℝ}
    (hx₀ : x₀ ∈ S) (hsupp : S ⊆ Set.Ioo lo hi) (hL : L < x₀) (hR : x₀ < R)
    (hLstop : L ≤ lo ∨ L ∉ S) (hRstop : hi ≤ R ∨ R ∉ S) :
    S ⊆ Set.Ioo (max L lo) (min R hi) := by
  intro s hs
  have hsup := hsupp hs
  refine ⟨max_lt ?_ hsup.1, lt_min ?_ hsup.2⟩
  · rcases hLstop with h | h
    · exact lt_of_le_of_lt h hsup.1
    · exact slice_above_of_notMem hS hx₀ h hL hs
  · rcases hRstop with h | h
    · exact lt_of_lt_of_le hsup.2 h
    · exact slice_below_of_notMem hS hx₀ h hR hs

/-- Shrinkage in `draw_threshold()` replaces the end point on the proposal's side of the current
value by a rejected proposal. The bracket still covers the slice. -/
theorem slice_bracket_shrink {S : Set ℝ} (hS : S.OrdConnected) {x₀ L R p : ℝ} (hx₀ : x₀ ∈ S)
    (hcover : S ⊆ Set.Ioo L R) (hp : p ∉ S) :
    S ⊆ if p < x₀ then Set.Ioo p R else Set.Ioo L p := by
  intro s hs
  have hsc := hcover hs
  split_ifs with h
  · exact ⟨slice_above_of_notMem hS hx₀ hp h hs, hsc.2⟩
  · have hne : x₀ ≠ p := fun heq => hp (heq ▸ hx₀)
    have hlt : x₀ < p := lt_of_le_of_ne (not_lt.mp h) hne
    exact ⟨hsc.1, slice_below_of_notMem hS hx₀ hp hlt hs⟩

/-- One proposal: a uniform draw on a bracket that covers the slice, kept when it lands in the
slice, is uniform on the slice. Its law does not depend on the bracket. -/
theorem uniform_on_slice_of_bracket {S I : Set ℝ} (hSI : S ⊆ I) (hI : MeasurableSet I) :
    ProbabilityTheory.cond (volume.restrict I) S = ProbabilityTheory.cond volume S := by
  unfold ProbabilityTheory.cond
  rw [Measure.restrict_restrict_of_subset hSI, Measure.restrict_apply' hI,
    Set.inter_eq_left.mpr hSI]

end Brackets

section Shrinkage

/-- Probability that the shrinkage loop of `draw_threshold()` returns a point of `A` within `n`
proposals, started from the bracket `(L, R)`. Each proposal is uniform on the current bracket.
A proposal in the slice `S` is returned. Any other proposal replaces the end point on its side
of the current point `x₀`, and the loop goes on with one proposal fewer. The integral is the
lower Lebesgue integral, so neither this definition nor `shrinkage_law_uniform` needs the law
to be measurable in the bracket. -/
noncomputable def shrinkageLaw (S : Set ℝ) (x₀ : ℝ) (A : Set ℝ) : ℕ → ℝ → ℝ → ℝ≥0∞
  | 0, _, _ => 0
  | n + 1, L, R =>
    (volume (Set.Ioo L R))⁻¹ *
      (volume (A ∩ S ∩ Set.Ioo L R) +
        ∫⁻ p in Set.Ioo L R \ S,
          if p < x₀ then shrinkageLaw S x₀ A n p R else shrinkageLaw S x₀ A n L p)

/-- Density, relative to Lebesgue measure on the slice, of the point that the shrinkage loop
returns within `n` proposals. It depends on the bracket and on `n` but not on the point. -/
noncomputable def shrinkageRate (S : Set ℝ) (x₀ : ℝ) : ℕ → ℝ → ℝ → ℝ≥0∞
  | 0, _, _ => 0
  | n + 1, L, R =>
    (volume (Set.Ioo L R))⁻¹ *
      (1 + ∫⁻ p in Set.Ioo L R \ S,
        if p < x₀ then shrinkageRate S x₀ n p R else shrinkageRate S x₀ n L p)

/-- The shrinkage loop returns a uniform draw from the slice. Started from any bracket that
covers an interval slice `S`, and for any number of proposals, the law of the returned point is
a multiple of Lebesgue measure on `S`. The brackets after the first depend on the rejected
proposals, and the multiple is the same for every set `A`. -/
theorem shrinkage_law_uniform {S : Set ℝ} (hS : S.OrdConnected) {x₀ : ℝ} (hx₀ : x₀ ∈ S)
    (A : Set ℝ) (n : ℕ) :
    ∀ L R : ℝ, S ⊆ Set.Ioo L R →
      shrinkageLaw S x₀ A n L R = shrinkageRate S x₀ n L R * volume (A ∩ S) := by
  induction n with
  | zero =>
    intro L R _
    simp [shrinkageLaw, shrinkageRate]
  | succ n ih =>
    intro L R hcover
    have hfin : volume (A ∩ S) ≠ ∞ := by
      refine ne_top_of_le_ne_top ?_ (measure_mono (Set.inter_subset_right.trans hcover))
      simp [Real.volume_Ioo]
    have hset : A ∩ S ∩ Set.Ioo L R = A ∩ S :=
      Set.inter_eq_left.mpr (Set.inter_subset_right.trans hcover)
    have hint : ∫⁻ p in Set.Ioo L R \ S,
          (if p < x₀ then shrinkageLaw S x₀ A n p R else shrinkageLaw S x₀ A n L p) =
        (∫⁻ p in Set.Ioo L R \ S,
          (if p < x₀ then shrinkageRate S x₀ n p R else shrinkageRate S x₀ n L p)) *
            volume (A ∩ S) := by
      rw [← lintegral_mul_const' _ _ hfin]
      refine setLIntegral_congr_fun (measurableSet_Ioo.diff hS.measurableSet) ?_
      intro p hp
      have hshrink := slice_bracket_shrink hS hx₀ hcover hp.2
      dsimp only
      split_ifs with h
      · exact ih p R (by simpa [h] using hshrink)
      · exact ih L p (by simpa [h] using hshrink)
    simp only [shrinkageLaw, shrinkageRate]
    rw [hset, hint]
    ring

/-- Stepping out followed by shrinkage returns a uniform draw from the slice. The bracket that
stepping out produces is random but always covers the slice (`slice_bracket_covers`), so the
law of the returned point, averaged over that bracket, is still a multiple of Lebesgue measure
on the slice. -/
theorem stepping_out_shrinkage_uniform {Ω : Type*} [MeasurableSpace Ω] (P : Measure Ω)
    {S : Set ℝ} (hS : S.OrdConnected) (hSfin : volume S ≠ ∞) {x₀ : ℝ} (hx₀ : x₀ ∈ S)
    (L R : Ω → ℝ) (hcover : ∀ ω, S ⊆ Set.Ioo (L ω) (R ω)) (A : Set ℝ) (n : ℕ) :
    ∫⁻ ω, shrinkageLaw S x₀ A n (L ω) (R ω) ∂P =
      (∫⁻ ω, shrinkageRate S x₀ n (L ω) (R ω) ∂P) * volume (A ∩ S) := by
  have hfin : volume (A ∩ S) ≠ ∞ :=
    ne_top_of_le_ne_top hSfin (measure_mono Set.inter_subset_right)
  rw [← lintegral_mul_const' _ _ hfin]
  exact lintegral_congr fun ω => shrinkage_law_uniform hS hx₀ A n (L ω) (R ω) (hcover ω)

end Shrinkage

section Level

/-- `draw_threshold()` draws the level on the log scale, as `log_density(threshold) - rexp(1)`.
For `U` uniform on `(0, 1)`, `-log U` is exponential with rate one: `P(-log U > t) = exp (-t)`.
The level therefore has the law of `log (U * f x)`, the log of a uniform draw on `(0, f x)`. -/
theorem neg_log_uniform_tail {t : ℝ} (ht : 0 ≤ t) :
    volume {u : ℝ | u ∈ Set.Ioo 0 1 ∧ t < -Real.log u} = ENNReal.ofReal (Real.exp (-t)) := by
  have hset : {u : ℝ | u ∈ Set.Ioo 0 1 ∧ t < -Real.log u} = Set.Ioo 0 (Real.exp (-t)) := by
    ext u
    simp only [Set.mem_ofPred_eq, Set.mem_Ioo]
    constructor
    · rintro ⟨⟨hu0, _⟩, hlt⟩
      exact ⟨hu0, (Real.log_lt_iff_lt_exp hu0).mp (by linarith)⟩
    · rintro ⟨hu0, hlt⟩
      have hlog : Real.log u < -t := (Real.log_lt_iff_lt_exp hu0).mpr hlt
      have hle : Real.exp (-t) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
      exact ⟨⟨hu0, lt_of_lt_of_le hlt hle⟩, by linarith⟩
  rw [hset, Real.volume_Ioo, sub_zero]

/-- A positive level `y` is below a positive density value exactly when `log y` is below its
log, so the slice of `f` at `y` is the slice of `log f` at `log y` that `draw_threshold()`
works with. -/
theorem slice_log_level {y v : ℝ} (hy : 0 < y) (hv : 0 < v) :
    y < v ↔ Real.log y < Real.log v :=
  (Real.log_lt_log_iff hy hv).symm

end Level

section Kernel

/-- Lebesgue measure of the slice of `f` at level `y`. -/
noncomputable def sliceLength (f : ℝ → ℝ) (y : ℝ) : ℝ≥0∞ :=
  volume {x | y < f x}

/-- Transition density of the slice sampler for an unnormalized density `f`: the level `y` is
uniform on `(0, f x)` and the new point is uniform on the slice `{x' | y < f x'}`, whose
Lebesgue measure is `sliceLength f y`. -/
noncomputable def sliceKernel (f : ℝ → ℝ) (x x' : ℝ) : ℝ≥0∞ :=
  (ENNReal.ofReal (f x))⁻¹ *
    ∫⁻ y in Set.Ioo 0 (f x), if y < f x' then (sliceLength f y)⁻¹ else 0

lemma slice_level_lintegral_symm (g : ℝ → ℝ≥0∞) (a b : ℝ) :
    ∫⁻ y in Set.Ioo 0 a, (if y < b then g y else 0) =
      ∫⁻ y in Set.Ioo 0 b, (if y < a then g y else 0) := by
  have hind : ∀ a b : ℝ, ∫⁻ y in Set.Ioo 0 a, (if y < b then g y else 0) =
      ∫⁻ y in Set.Iio b ∩ Set.Ioo 0 a, g y := by
    intro a b
    have hfun : (fun y => if y < b then g y else 0) = (Set.Iio b).indicator g := by
      funext y
      simp [Set.indicator, Set.mem_Iio]
    rw [hfun, lintegral_indicator measurableSet_Iio, Measure.restrict_restrict measurableSet_Iio]
  rw [hind, hind]
  have hset : Set.Iio b ∩ Set.Ioo 0 a = Set.Iio a ∩ Set.Ioo 0 b := by
    ext y
    simp only [Set.mem_inter_iff, Set.mem_Iio, Set.mem_Ioo]
    tauto
  rw [hset]

/-- Detailed balance of the slice sampler with respect to `f`, at every pair of points. -/
theorem slice_kernel_detailed_balance (f : ℝ → ℝ) (x x' : ℝ) :
    ENNReal.ofReal (f x) * sliceKernel f x x' = ENNReal.ofReal (f x') * sliceKernel f x' x := by
  have key : ∀ a b : ℝ, ENNReal.ofReal (f a) * sliceKernel f a b =
      ∫⁻ y in Set.Ioo 0 (f a), if y < f b then (sliceLength f y)⁻¹ else 0 := by
    intro a b
    unfold sliceKernel
    rcases le_or_gt (f a) 0 with h | h
    · rw [ENNReal.ofReal_of_nonpos h, zero_mul, Set.Ioo_eq_empty (not_lt.mpr h)]
      simp
    · rw [← mul_assoc, ENNReal.mul_inv_cancel (by simpa using h) ENNReal.ofReal_ne_top, one_mul]
  rw [key, key]
  exact slice_level_lintegral_symm _ _ _

lemma sliceLength_measurable (f : ℝ → ℝ) : Measurable (sliceLength f) := by
  have hanti : Antitone (sliceLength f) := fun a b hab =>
    measure_mono fun t (ht : b < f t) => lt_of_le_of_lt hab ht
  exact hanti.measurable

lemma slice_integrand_measurable {f : ℝ → ℝ} (hf : Measurable f) :
    Measurable fun p : ℝ × ℝ => if p.2 < f p.1 then (sliceLength f p.2)⁻¹ else 0 := by
  refine Measurable.ite ?_ ?_ measurable_const
  · exact measurableSet_lt measurable_snd (hf.comp measurable_fst)
  · exact ((sliceLength_measurable f).comp measurable_snd).inv

/-- `sliceKernel` is the density of the two-stage draw it describes. Its integral over a set
`A` is the average, over a level `y` uniform on `(0, f x)`, of the probability that a uniform
draw from the slice at `y` lands in `A`. -/
theorem slice_kernel_apply {f : ℝ → ℝ} (hf : Measurable f) (x : ℝ) (A : Set ℝ) :
    ∫⁻ x' in A, sliceKernel f x x' =
      (ENNReal.ofReal (f x))⁻¹ *
        ∫⁻ y in Set.Ioo 0 (f x), ProbabilityTheory.cond volume {x' | y < f x'} A := by
  have hmeas := slice_integrand_measurable hf
  unfold sliceKernel
  rw [lintegral_const_mul _
    (hmeas.lintegral_prod_right' (ν := volume.restrict (Set.Ioo 0 (f x))))]
  rw [lintegral_lintegral_swap (f := fun (x' : ℝ) (y : ℝ) =>
    if y < f x' then (sliceLength f y)⁻¹ else 0) hmeas.aemeasurable]
  congr 1
  refine lintegral_congr fun y => ?_
  have hS : MeasurableSet {x' | y < f x'} := measurableSet_lt measurable_const hf
  have hfun : (fun x' => if y < f x' then (sliceLength f y)⁻¹ else 0) =
      {x' | y < f x'}.indicator fun _ => (sliceLength f y)⁻¹ := by
    funext x'
    simp [Set.indicator]
  rw [hfun, lintegral_indicator_const hS, Measure.restrict_apply hS,
    ProbabilityTheory.cond_apply hS]
  rfl

/-- The slice sampler's transition density integrates to one from every point where the
density is positive, provided every slice below the density has positive and finite length. -/
theorem slice_kernel_normalized {f : ℝ → ℝ} (hf : Measurable f) {x : ℝ} (hx : 0 < f x)
    (hpos : ∀ y, 0 < y → y < f x → sliceLength f y ≠ 0)
    (hfin : ∀ y, 0 < y → sliceLength f y ≠ ∞) :
    ∫⁻ x', sliceKernel f x x' = 1 := by
  have hmeas := slice_integrand_measurable hf
  have hx0 : ENNReal.ofReal (f x) ≠ 0 := by simpa using hx
  unfold sliceKernel
  rw [lintegral_const_mul' _ _ (ENNReal.inv_ne_top.mpr hx0)]
  rw [lintegral_lintegral_swap (f := fun (x' : ℝ) (y : ℝ) =>
    if y < f x' then (sliceLength f y)⁻¹ else 0) hmeas.aemeasurable]
  have hinner : ∀ y ∈ Set.Ioo 0 (f x),
      ∫⁻ x', (if y < f x' then (sliceLength f y)⁻¹ else 0) = 1 := by
    intro y hy
    have hfun : (fun x' => if y < f x' then (sliceLength f y)⁻¹ else 0) =
        {x' | y < f x'}.indicator fun _ => (sliceLength f y)⁻¹ := by
      funext x'
      simp [Set.indicator]
    rw [hfun, lintegral_indicator_const (measurableSet_lt measurable_const hf)]
    exact ENNReal.inv_mul_cancel (hpos y hy.1 hy.2) (hfin y hy.1)
  rw [setLIntegral_congr_fun measurableSet_Ioo hinner, setLIntegral_one, Real.volume_Ioo,
    sub_zero]
  exact ENNReal.inv_mul_cancel hx0 ENNReal.ofReal_ne_top

variable {α β : Type*} [MeasurableSpace α] [MeasurableSpace β]

/-- A transition density in detailed balance with `π`, and integrating to one from every point
where `π` is positive, leaves `π` invariant. -/
theorem detailed_balance_invariant (μ : Measure α) (π : α → ℝ≥0∞) (K : α → α → ℝ≥0∞)
    (hdb : ∀ a a', π a * K a a' = π a' * K a' a)
    (hK : ∀ a, π a ≠ 0 → ∫⁻ a', K a a' ∂μ = 1) (hπ : ∀ a, π a ≠ ∞) (a' : α) :
    ∫⁻ a, π a * K a a' ∂μ = π a' := by
  simp_rw [hdb _ a']
  rw [lintegral_const_mul' _ _ (hπ a')]
  by_cases h : π a' = 0
  · rw [h, zero_mul]
  · rw [hK a' h, mul_one]

/-- The slice sampler leaves its target density invariant: `∫ f(x) K(x, x') dx = f(x')`. -/
theorem slice_kernel_invariant {f : ℝ → ℝ} (hf : Measurable f)
    (hpos : ∀ x y, 0 < y → y < f x → sliceLength f y ≠ 0)
    (hfin : ∀ y, 0 < y → sliceLength f y ≠ ∞) (x' : ℝ) :
    ∫⁻ x, ENNReal.ofReal (f x) * sliceKernel f x x' = ENNReal.ofReal (f x') :=
  detailed_balance_invariant volume (fun x => ENNReal.ofReal (f x)) (sliceKernel f)
    (slice_kernel_detailed_balance f)
    (fun x hx => slice_kernel_normalized hf (by simpa using hx) (hpos x) hfin)
    (fun _ => ENNReal.ofReal_ne_top) x'

end Kernel

section Blocking

variable {α β : Type*} [MeasurableSpace α] [MeasurableSpace β]

/-- Blocked update of a parameter `a` and latent variables `b` with joint density
`πA a * κ a b`: `a` moves with a transition density `K` that leaves the marginal density `πA`
invariant, then `b` is redrawn from its conditional density `κ a'`. The joint density is
invariant. -/
theorem blocked_update_invariant (μ : Measure α) (ν : Measure β) (πA : α → ℝ≥0∞)
    (κ : α → β → ℝ≥0∞) (K : α → α → ℝ≥0∞) (hκ : ∀ a, ∫⁻ b, κ a b ∂ν = 1)
    (hκm : ∀ a, Measurable (κ a)) (hκfin : ∀ a b, κ a b ≠ ∞)
    (hK : ∀ a', ∫⁻ a, πA a * K a a' ∂μ = πA a') (a' : α) (b' : β) :
    ∫⁻ a, ∫⁻ b, (πA a * κ a b) * (K a a' * κ a' b') ∂ν ∂μ = πA a' * κ a' b' := by
  have hinner : ∀ a, ∫⁻ b, (πA a * κ a b) * (K a a' * κ a' b') ∂ν =
      (πA a * K a a') * κ a' b' := by
    intro a
    have hfun : (fun b => (πA a * κ a b) * (K a a' * κ a' b')) =
        fun b => (πA a * (K a a' * κ a' b')) * κ a b := by
      funext b
      ring
    rw [hfun, lintegral_const_mul _ (hκm a), hκ, mul_one, mul_assoc]
  simp_rw [hinner]
  rw [lintegral_mul_const' _ _ (hκfin a' b'), hK]

end Blocking

end BlcadepFormal
