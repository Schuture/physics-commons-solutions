import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic
open Finset
open scoped BigOperators
namespace Pressure.Paths
noncomputable section
set_option maxHeartbeats 1600000
set_option maxRecDepth 5000
variable {ι G : Type*} [Fintype ι] [AddCommGroup G]

/- The deterministic block bound for all index groupings in (P10). -/
theorem block_hs {α δ K : Type*} [Fintype α] [Fintype δ] [DecidableEq K]
    (l : α → K) (r : δ → K) (A : α → δ → ℂ) (D : ℝ)
    (h0 : ∀ i j, l i ≠ r j → A i j = 0)
    (hs : ∀ k, (∑ i, if l i = k then (∑ j, ‖A i j‖ ^ 2) else 0) ≤ D)
    (x : δ → ℂ) :
    (∑ i, ‖∑ j, A i j * x j‖ ^ 2) ≤ D * ∑ j, ‖x j‖ ^ 2 := by
  let c (i : α) := ∑ j, ‖A i j‖ ^ 2
  have hrow (i : α) : ‖∑ j, A i j * x j‖ ^ 2 ≤
      c i * ∑ j, if l i = r j then ‖x j‖ ^ 2 else 0 := by
    have he : (∑ j, ‖A i j * x j‖) =
        ∑ j, ‖A i j‖ * (if l i = r j then ‖x j‖ else 0) := by
      apply sum_congr rfl
      intro j _
      by_cases h : l i = r j
      · simp [h, norm_mul]
      · simp [h, h0 i j h]
    apply (pow_le_pow_left₀ (norm_nonneg _) (norm_sum_le _ _) 2).trans
    rw [he]
    have hp := Finset.sum_mul_sq_le_sq_mul_sq univ (fun j => ‖A i j‖)
      (fun j => if l i = r j then ‖x j‖ else 0)
    simpa [c, ite_pow] using hp
  apply (sum_le_sum (fun i _ => hrow i)).trans
  simp_rw [Finset.mul_sum]
  rw [sum_comm]
  apply sum_le_sum
  intro j _
  have hh := mul_le_mul_of_nonneg_right (hs (r j)) (sq_nonneg ‖x j‖)
  simpa [c, Finset.sum_mul, mul_ite, ite_mul] using hh

#print axioms Pressure.Paths.block_hs
end
end Pressure.Paths

