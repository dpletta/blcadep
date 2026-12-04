import Mathlib.Data.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Logic.Equiv.Defs
import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-!
# Hungarian Label Alignment and Relabeling Invariance

This module formalizes the class-alignment calculations in `R/align.R`:
* Cost matrix expansion `outer(rowSums(ref^2), rowSums(prof^2), "+") - 2 * tcrossprod(ref, prof)`
  equals pairwise squared Euclidean distances and is nonnegative (lines 17-19).
* Joint permutation of `shares`, `mu`, and `membership` (`match(z, perm)`) leaves
  per-participant class parameters and the complete-data log-likelihood invariant (lines 33-45).
-/

namespace BlcadepFormal

open BigOperators

/-- `R/align.R` lines 17-19: the matrix expression
`∑_j ref[r,j]^2 + ∑_j prof[c,j]^2 - 2 * ∑_j ref[r,j] * prof[c,j]`
equals the squared Euclidean distance `∑_j (ref[r,j] - prof[c,j])^2` and is `≥ 0`. -/
theorem lsap_cost_sq_dist {p : ℕ} (ref prof : Fin p → ℝ) :
    (∑ j : Fin p, ref j ^ 2) + (∑ j : Fin p, prof j ^ 2) -
        2 * (∑ j : Fin p, ref j * prof j) =
      ∑ j : Fin p, (ref j - prof j) ^ 2 ∧
    0 ≤ (∑ j : Fin p, ref j ^ 2) + (∑ j : Fin p, prof j ^ 2) -
        2 * (∑ j : Fin p, ref j * prof j) := by
  have heq : (∑ j : Fin p, ref j ^ 2) + (∑ j : Fin p, prof j ^ 2) -
      2 * (∑ j : Fin p, ref j * prof j) =
      ∑ j : Fin p, (ref j - prof j) ^ 2 := by
    have hterm : ∀ j : Fin p, (ref j - prof j) ^ 2 =
        ref j ^ 2 + prof j ^ 2 - 2 * (ref j * prof j) := fun j => by ring
    rw [Finset.sum_congr rfl fun j _ => hterm j]
    simp only [sub_eq_add_neg, Finset.sum_add_distrib, Finset.sum_neg_distrib, ← Finset.mul_sum]
  refine ⟨heq, ?_⟩
  rw [heq]
  exact Finset.sum_nonneg fun j _ => sq_nonneg _

/-- `R/align.R` lines 33-45: simultaneously permuting `shares[perm]`, `mu[perm, ]`,
and recoding `membership` via `match(z, perm)` (which computes `σ⁻¹(z)`) preserves every
participant's assigned class share, mean vector, and log-likelihood contribution. -/
theorem relabel_preserves_participant_params {K p : ℕ} (σ : Equiv.Perm (Fin K))
    (shares : Fin K → ℝ) (mu : Fin K → Fin p → ℝ) (z : Fin K) :
    let shares' := fun k => shares (σ k)
    let mu' := fun k => mu (σ k)
    let z' := σ.symm z
    shares' z' = shares z ∧ mu' z' = mu z := by
  dsimp only
  simp [Equiv.apply_symm_apply]

/-- Complete-data log-likelihood summed over any finite set of participants is strictly
invariant under the joint alignment permutation `(shares ∘ σ, mu ∘ σ, σ.symm ∘ z)`. -/
theorem relabel_preserves_loglik {ι : Type*} [Fintype ι] {K p : ℕ}
    (σ : Equiv.Perm (Fin K))
    (shares : Fin K → ℝ) (mu : Fin K → Fin p → ℝ)
    (z : ι → Fin K) (obsLogLik : (Fin p → ℝ) → ι → ℝ) :
    (∑ i : ι, (Real.log (shares (σ (σ.symm (z i)))) + obsLogLik (mu (σ (σ.symm (z i)))) i)) =
      ∑ i : ι, (Real.log (shares (z i)) + obsLogLik (mu (z i)) i) := by
  refine Finset.sum_congr rfl fun i _ => ?_
  simp [Equiv.apply_symm_apply]

end BlcadepFormal
