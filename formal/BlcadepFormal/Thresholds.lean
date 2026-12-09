import Mathlib.Probability.Distributions.Gaussian.Real
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.Topology.Order.IntermediateValue

/-!
# Probit Thresholds, Ordinal Partitions, EM Initialization, and Cutpoint Support

This module formalizes the observation model and threshold mechanics in:
* `R/sampler.R`: `item_bounds` (lines 4-13), rescaling invariance (lines 122-133), and the
  support of an ordinal cutpoint given the latent responses. The sampler does not draw the
  cutpoint from that conditional; `CollapsedThreshold.lean` covers the draw it uses.
* `R/initialize.R`: EM initialization inversion for binary and 3-category ordinal
  items (lines 39-43).
* `R/summary.R`: cumulative response probabilities `pnorm(mu - threshold)` (lines 35-38).
-/

namespace BlcadepFormal

open MeasureTheory ProbabilityTheory

section Partitions

/-- Binary items partition `ℝ` into `(-∞, 0]` (category 0) and `(0, ∞)` (category 1). -/
theorem binary_partition_disjoint :
    Disjoint (Set.Iic (0 : ℝ)) (Set.Ioi (0 : ℝ)) :=
  Set.Iic_disjoint_Ioi le_rfl

theorem binary_partition_univ :
    Set.Iic (0 : ℝ) ∪ Set.Ioi (0 : ℝ) = Set.univ :=
  Set.Iic_union_Ioi

/-- Three-category ordinal items with `0 < τ` partition `ℝ` into
`(-∞, 0]`, `(0, τ]`, and `(τ, ∞)`. -/
theorem ordinal3_partition_disjoint {τ : ℝ} (hτ : 0 < τ) :
    Disjoint (Set.Iic 0) (Set.Ioc 0 τ) ∧
    Disjoint (Set.Iic 0) (Set.Ioi τ) ∧
    Disjoint (Set.Ioc 0 τ) (Set.Ioi τ) := by
  refine ⟨Set.Iic_disjoint_Ioc le_rfl, Set.Iic_disjoint_Ioi hτ.le, Set.Ioc_disjoint_Ioi le_rfl⟩

theorem ordinal3_partition_univ (τ : ℝ) :
    Set.Iic 0 ∪ Set.Ioc 0 τ ∪ Set.Ioi τ = Set.univ := by
  ext x
  simp only [Set.mem_union, Set.mem_Iic, Set.mem_Ioc, Set.mem_Ioi, Set.mem_univ, iff_true]
  by_cases h0 : x ≤ 0
  · exact Or.inl (Or.inl h0)
  · push Not at h0
    by_cases h1 : x ≤ τ
    · exact Or.inl (Or.inr ⟨h0, h1⟩)
    · push Not at h1
      exact Or.inr h1

end Partitions

section ProbitCDF

/-- Abstract interface for a strictly increasing symmetric CDF taking values in `(0, 1)`. -/
structure ProbitCDF (Φ : ℝ → ℝ) : Prop where
  strictMono : StrictMono Φ
  symm : ∀ x : ℝ, Φ (-x) = 1 - Φ x
  mem_Ioo : ∀ x : ℝ, Φ x ∈ Set.Ioo 0 1

/-- Standard normal PDF `φ(x) = gaussianPDFReal 0 1 x`. -/
noncomputable def stdNormPDF (x : ℝ) : ℝ :=
  gaussianPDFReal 0 1 x

lemma stdNormPDF_pos (x : ℝ) : 0 < stdNormPDF x :=
  gaussianPDFReal_pos 0 1 x one_ne_zero

lemma stdNormPDF_nonneg (x : ℝ) : 0 ≤ stdNormPDF x :=
  gaussianPDFReal_nonneg 0 1 x

lemma stdNormPDF_even (x : ℝ) : stdNormPDF (-x) = stdNormPDF x := by
  simp [stdNormPDF, gaussianPDFReal]

lemma stdNormPDF_integrable : Integrable stdNormPDF :=
  integrable_gaussianPDFReal 0 1

lemma stdNormPDF_integral_one : ∫ x, stdNormPDF x = 1 :=
  integral_gaussianPDFReal_eq_one 0 one_ne_zero

/-- Standard normal CDF `Φ(x) = ∫_{-∞}^x φ(t) dt`. -/
noncomputable def stdNormCDF (x : ℝ) : ℝ :=
  ∫ t in Set.Iic x, stdNormPDF t

lemma stdNormCDF_add_tail (x : ℝ) :
    stdNormCDF x + ∫ t in Set.Ioi x, stdNormPDF t = 1 := by
  unfold stdNormCDF
  rw [← setIntegral_union (Set.Iic_disjoint_Ioi le_rfl) measurableSet_Ioi
    stdNormPDF_integrable.integrableOn stdNormPDF_integrable.integrableOn]
  rw [Set.Iic_union_Ioi, setIntegral_univ]
  exact stdNormPDF_integral_one

lemma stdNormCDF_symm (x : ℝ) : stdNormCDF (-x) = 1 - stdNormCDF x := by
  have h1 : stdNormCDF (-x) = ∫ t in Set.Ici x, stdNormPDF t := by
    unfold stdNormCDF
    rw [← integral_indicator measurableSet_Iic, ← integral_indicator measurableSet_Ici]
    rw [← integral_neg_eq_self]
    congr 1
    ext t
    by_cases ht : t ∈ Set.Ici x
    · have ht' : -t ∈ Set.Iic (-x) := by simpa [Set.mem_Iic, Set.mem_Ici] using ht
      simp [ht, ht', stdNormPDF_even]
    · have ht' : -t ∉ Set.Iic (-x) := by simpa [Set.mem_Iic, Set.mem_Ici] using ht
      simp [ht, ht']
  have h2 : ∫ t in Set.Ici x, stdNormPDF t = ∫ t in Set.Ioi x, stdNormPDF t :=
    integral_Ici_eq_integral_Ioi
  rw [h1, h2]
  linarith [stdNormCDF_add_tail x]

lemma stdNormCDF_strictMono : StrictMono stdNormCDF := by
  intro a b hab
  unfold stdNormCDF
  have hsplit : Set.Iic b = Set.Iic a ∪ Set.Ioc a b := (Set.Iic_union_Ioc_eq_Iic hab.le).symm
  rw [hsplit, setIntegral_union (Set.Iic_disjoint_Ioc le_rfl) measurableSet_Ioc
    stdNormPDF_integrable.integrableOn stdNormPDF_integrable.integrableOn]
  have hpos : 0 < ∫ t in Set.Ioc a b, stdNormPDF t := by
    rw [setIntegral_pos_iff_support_of_nonneg_ae
      (ae_of_all _ (fun t => stdNormPDF_nonneg t))
      stdNormPDF_integrable.integrableOn]
    have hsupp : Function.support stdNormPDF = Set.univ := by
      ext t
      simp [Function.mem_support, (stdNormPDF_pos t).ne']
    rw [hsupp, Set.univ_inter, Real.volume_Ioc]
    simpa [sub_pos] using hab
  linarith

lemma stdNormCDF_pos (x : ℝ) : 0 < stdNormCDF x := by
  unfold stdNormCDF
  have hsub : Set.Ioc (x - 1) x ⊆ Set.Iic x := fun t ht => ht.2
  have hle : ∫ t in Set.Ioc (x - 1) x, stdNormPDF t ≤ ∫ t in Set.Iic x, stdNormPDF t :=
    setIntegral_mono_set stdNormPDF_integrable.integrableOn
      (ae_of_all _ stdNormPDF_nonneg) (Filter.Eventually.of_forall hsub)
  have hpos : 0 < ∫ t in Set.Ioc (x - 1) x, stdNormPDF t := by
    rw [setIntegral_pos_iff_support_of_nonneg_ae
      (ae_of_all _ (fun t => stdNormPDF_nonneg t))
      stdNormPDF_integrable.integrableOn]
    have hsupp : Function.support stdNormPDF = Set.univ := by
      ext t
      simp [Function.mem_support, (stdNormPDF_pos t).ne']
    rw [hsupp, Set.univ_inter, Real.volume_Ioc]
    simp
  exact lt_of_lt_of_le hpos hle

lemma stdNormCDF_lt_one (x : ℝ) : stdNormCDF x < 1 := by
  have h := stdNormCDF_pos (-x)
  rw [stdNormCDF_symm] at h
  linarith

/-- Concrete non-vacuous `ProbitCDF` instance using the standard normal distribution. -/
theorem stdNormCDF_is_probitCDF : ProbitCDF stdNormCDF :=
  { strictMono := stdNormCDF_strictMono
    symm := stdNormCDF_symm
    mem_Ioo := fun x => ⟨stdNormCDF_pos x, stdNormCDF_lt_one x⟩ }

/-- `P(Y* > c | Z = h) = 1 - Φ(c - μ) = Φ(μ - c)`, matching `stats::pnorm(mu - threshold)`
in `R/summary.R` (line 37). -/
theorem cumulative_prob_symm {Φ : ℝ → ℝ} (hΦ : ProbitCDF Φ) (μ c : ℝ) :
    1 - Φ (c - μ) = Φ (μ - c) := by
  have h := hΦ.symm (μ - c)
  have hneg : -(μ - c) = c - μ := by ring
  rw [hneg] at h
  linarith

/-- Under `0 < τ`, the 3-category probit probabilities `p₀ = 1 - Φ(μ)`,
`p₁ = Φ(μ) - Φ(μ - τ)`, and `p₂ = Φ(μ - τ)` are strictly positive, sum to `1`,
and satisfy `p₂ < Φ(μ)` (`R/summary.R` and `tests/testthat/test-sampler.R` line 44). -/
theorem ordinal3_probs_valid {Φ : ℝ → ℝ} (hΦ : ProbitCDF Φ) (μ τ : ℝ) (hτ : 0 < τ) :
    0 < 1 - Φ μ ∧
    0 < Φ μ - Φ (μ - τ) ∧
    0 < Φ (μ - τ) ∧
    (1 - Φ μ) + (Φ μ - Φ (μ - τ)) + Φ (μ - τ) = 1 ∧
    Φ (μ - τ) < Φ μ := by
  have hlt : Φ (μ - τ) < Φ μ := hΦ.strictMono (by linarith)
  have hm0 := hΦ.mem_Ioo μ
  have hm1 := hΦ.mem_Ioo (μ - τ)
  refine ⟨by linarith [hm0.2], by linarith, hm1.1, by ring, hlt⟩

/-- Standard normal pushforward equivalence with `BayesLCA`'s `Beta(1, 1)` binary prior:
for `u = Φ(x₀)`, the event `{x : ℝ | Φ x ≤ u}` is `{x | x ≤ x₀}` whose standard normal
measure is `Φ(x₀) = u`. -/
theorem probit_prior_pushforward_eq {Φ : ℝ → ℝ} (hΦ : ProbitCDF Φ) (x₀ : ℝ) :
    {x : ℝ | Φ x ≤ Φ x₀} = Set.Iic x₀ := by
  ext x
  exact hΦ.strictMono.le_iff_le

theorem stdNorm_prior_pushforward_uniform (x₀ : ℝ) :
    ∫ x in {x : ℝ | stdNormCDF x ≤ stdNormCDF x₀}, stdNormPDF x = stdNormCDF x₀ := by
  rw [probit_prior_pushforward_eq stdNormCDF_is_probitCDF x₀]
  rfl

end ProbitCDF

section EMInitialization

/-- Exact inversion of the 3-category EM initialization in `R/initialize.R` (lines 39-42):
given positive category probabilities `p₀ + p₁ + p₂ = 1` and quantiles `Φ(q₀) = 1 - p₀`
(`qnorm(p0, lower.tail = FALSE)`) and `Φ(q₂) = p₂` (`qnorm(p2)`), the threshold gap
`τ = q₀ - q₂` is strictly positive and `(μ = q₀, τ)` exactly recovers `(p₀, p₁, p₂)`. -/
theorem em_init_inversion {Φ : ℝ → ℝ} (hΦ : ProbitCDF Φ)
    {p₀ p₁ p₂ q₀ q₂ : ℝ}
    (hp₁ : 0 < p₁) (hsum : p₀ + p₁ + p₂ = 1)
    (hq₀ : Φ q₀ = 1 - p₀) (hq₂ : Φ q₂ = p₂) :
    0 < q₀ - q₂ ∧
    1 - Φ q₀ = p₀ ∧
    Φ q₀ - Φ (q₀ - (q₀ - q₂)) = p₁ ∧
    Φ (q₀ - (q₀ - q₂)) = p₂ := by
  have hlt_prob : Φ q₂ < Φ q₀ := by linarith
  have hq_lt : q₂ < q₀ := hΦ.strictMono.lt_iff_lt.mp hlt_prob
  have hdiff : q₀ - (q₀ - q₂) = q₂ := by ring
  refine ⟨by linarith, by linarith, ?_, ?_⟩
  · rw [hdiff, hq₀, hq₂]
    linarith
  · rw [hdiff, hq₂]

end EMInitialization

section TruncationAndThresholdConditional

/-- Exact truncation support matching `item_bounds(y, threshold)` in `R/sampler.R` (lines 4-13).
`y = none` represents `NA` (unconstrained). -/
def ObsCompatible (y : Option (Fin 3)) (isOrdinal : Bool) (τ yStar : ℝ) : Prop :=
  match y with
  | none => True
  | some 0 => yStar ≤ 0
  | some 1 => if isOrdinal then 0 < yStar ∧ yStar ≤ τ else 0 < yStar
  | some 2 => τ < yStar

/-- Note: for strict positivity `0 < r`, scaling both `τ` and `y*` by `r` preserves all
binary and ordinal truncation constraints (`R/sampler.R` lines 122-133).
We use `<` on the upper endpoint or `≤` consistently: scaling by `r > 0` preserves
`<` and `≤` identically. -/
theorem obsCompatible_scale_iff (y : Option (Fin 3)) (isOrdinal : Bool)
    {τ yStar r : ℝ} (hr : 0 < r) :
    ObsCompatible y isOrdinal τ yStar ↔ ObsCompatible y isOrdinal (r * τ) (r * yStar) := by
  rcases y with _ | c
  · simp [ObsCompatible]
  · fin_cases c
    · simp only [ObsCompatible]
      constructor <;> intro h
      · exact mul_nonpos_of_nonneg_of_nonpos hr.le h
      · exact nonpos_of_mul_nonpos_right h hr
    · simp only [ObsCompatible]
      cases isOrdinal
      · simp only [Bool.false_eq_true, ↓reduceIte]
        constructor <;> intro h
        · exact mul_pos hr h
        · exact pos_of_mul_pos_right h hr.le
      · simp only [↓reduceIte]
        constructor <;> rintro ⟨h1, h2⟩
        · exact ⟨mul_pos hr h1, mul_le_mul_of_nonneg_left h2 hr.le⟩
        · exact ⟨pos_of_mul_pos_right h1 hr.le, le_of_mul_le_mul_left h2 hr⟩
    · simp only [ObsCompatible]
      constructor <;> intro h
      · exact mul_lt_mul_of_pos_left h hr
      · exact lt_of_mul_lt_mul_left h hr.le

/-- Largest latent response among the middle-category observations, or `0` if there is none:
the lower end of the cutpoint's support given the latent responses. -/
noncomputable def threshLower {ι : Type*} [Fintype ι]
    (y : ι → Option (Fin 3)) (yStar : ι → ℝ) : ℝ :=
  (insert (0 : ℝ) ((Finset.univ.filter (fun i => y i = some 1)).image yStar)).max'
    (Finset.insert_nonempty _ _)

/-- Smallest latent response among the top-category observations, or the prior bound `M` if
there is none: the upper end of the cutpoint's support given the latent responses. -/
noncomputable def threshUpper {ι : Type*} [Fintype ι]
    (y : ι → Option (Fin 3)) (yStar : ι → ℝ) (M : ℝ) : ℝ :=
  (insert M ((Finset.univ.filter (fun i => y i = some 2)).image yStar)).min'
    (Finset.insert_nonempty _ _)

/-- Support of an ordinal cutpoint given the latent responses: for `yStar` consistent with
categories `0` and `1`, `τ ∈ (0, M)` is compatible with all observations iff
`threshLower y yStar ≤ τ ∧ τ < threshUpper y yStar M`. The theorem gives the support. Under
the uniform prior the full conditional of `τ` is uniform on it, and it is the gap between the
largest middle and the smallest top latent response, which narrows as participants are added.
Neither of those two facts is formalized here. `R/sampler.R` does not draw `τ` from this
conditional. `draw_threshold()` integrates the item's latent responses out
(`CollapsedThreshold.lean`), and the latent draw that follows (lines 201-202) puts the pair
back inside this support. -/
theorem ordinal_threshold_full_conditional {ι : Type*} [Fintype ι]
    (y : ι → Option (Fin 3)) (yStar : ι → ℝ) {M τ : ℝ}
    (h0 : ∀ i, y i = some 0 → yStar i ≤ 0)
    (h1 : ∀ i, y i = some 1 → 0 < yStar i)
    (hτ0 : 0 < τ) :
    (τ < M ∧ ∀ i, ObsCompatible (y i) true τ (yStar i)) ↔
    (threshLower y yStar ≤ τ ∧ τ < threshUpper y yStar M) := by
  constructor
  · rintro ⟨hτM, hcomp⟩
    constructor
    · unfold threshLower
      rw [Finset.max'_le_iff]
      intro x hx
      rcases Finset.mem_insert.mp hx with rfl | hx1
      · exact hτ0.le
      · rcases Finset.mem_image.mp hx1 with ⟨i, hi, rfl⟩
        rw [Finset.mem_filter] at hi
        have hc := hcomp i
        rw [hi.2] at hc
        exact hc.2
    · unfold threshUpper
      rw [Finset.lt_min'_iff]
      intro x hx
      rcases Finset.mem_insert.mp hx with rfl | hx2
      · exact hτM
      · rcases Finset.mem_image.mp hx2 with ⟨i, hi, rfl⟩
        rw [Finset.mem_filter] at hi
        have hc := hcomp i
        rw [hi.2] at hc
        exact hc
  · rintro ⟨hlow, hupp⟩
    have hτM : τ < M := lt_of_lt_of_le hupp (Finset.min'_le _ M (Finset.mem_insert_self _ _))
    refine ⟨hτM, fun i => ?_⟩
    rcases hy : y i with _ | c
    · simp [ObsCompatible]
    · fin_cases c
      · exact h0 i hy
      · simp only [ObsCompatible, ↓reduceIte]
        refine ⟨h1 i hy, ?_⟩
        have hmem : yStar i ∈ insert (0 : ℝ) ((Finset.univ.filter (fun j => y j = some 1)).image yStar) :=
          Finset.mem_insert_of_mem (Finset.mem_image.mpr ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ i, hy⟩, rfl⟩)
        exact le_trans (Finset.le_max' _ _ hmem) hlow
      · simp only [ObsCompatible]
        have hmem : yStar i ∈ insert M ((Finset.univ.filter (fun j => y j = some 2)).image yStar) :=
          Finset.mem_insert_of_mem (Finset.mem_image.mpr ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ i, hy⟩, rfl⟩)
        exact lt_of_lt_of_le hupp (Finset.min'_le _ _ hmem)

/-- Any `τ` in the open interval `(threshLower, threshUpper)` automatically satisfies
`0 < τ < M` and all compatibility constraints, and the interval is non-empty whenever a
previous valid `τ_old ∈ (0, M)` exists. -/
theorem ordinal_threshold_open_interval_valid {ι : Type*} [Fintype ι]
    (y : ι → Option (Fin 3)) (yStar : ι → ℝ) {M τ : ℝ}
    (h0 : ∀ i, y i = some 0 → yStar i ≤ 0)
    (h1 : ∀ i, y i = some 1 → 0 < yStar i)
    (hIoo : τ ∈ Set.Ioo (threshLower y yStar) (threshUpper y yStar M)) :
    0 < τ ∧ τ < M ∧ ∀ i, ObsCompatible (y i) true τ (yStar i) := by
  have h0_le : (0 : ℝ) ≤ threshLower y yStar :=
    Finset.le_max' _ 0 (Finset.mem_insert_self _ _)
  have hτ0 : 0 < τ := lt_of_le_of_lt h0_le hIoo.1
  exact ⟨hτ0, (ordinal_threshold_full_conditional y yStar h0 h1 hτ0).mpr ⟨hIoo.1.le, hIoo.2⟩⟩

theorem ordinal_threshold_interval_nonempty {ι : Type*} [Fintype ι]
    (y : ι → Option (Fin 3)) (yStar : ι → ℝ) {M τ_old : ℝ}
    (h0 : ∀ i, y i = some 0 → yStar i ≤ 0)
    (h1 : ∀ i, y i = some 1 → 0 < yStar i)
    (hτ0 : 0 < τ_old) (hτM : τ_old < M)
    (hcomp : ∀ i, ObsCompatible (y i) true τ_old (yStar i)) :
    threshLower y yStar < threshUpper y yStar M := by
  have h := (ordinal_threshold_full_conditional y yStar h0 h1 hτ0).mp ⟨hτM, hcomp⟩
  exact lt_of_le_of_lt h.1 h.2

end TruncationAndThresholdConditional

end BlcadepFormal
