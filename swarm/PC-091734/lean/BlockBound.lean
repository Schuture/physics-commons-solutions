import Mathlib

/-!
The finite energy induction for the adjoints in the stopped-tree proof.

A cut has a finite type of histories. Values of x are squared vector norms.
The map π sends terminal histories back to their midpoint ancestor. The
assumptions on a join are the two local operator inequalities and the
per-path left charge bound. Nothing bounds the number of histories.
-/

open Finset

namespace LiveDimension

noncomputable def push {α β : Type} [Fintype β] (π : β → α)
    (x : β → ℝ) (i : α) : ℝ := by
  classical
  exact ∑ j, if π j = i then x j else 0

lemma push_nonneg {α β : Type} [Fintype β] (π : β → α)
    {x : β → ℝ} (hx : ∀ j, 0 ≤ x j) (i : α) : 0 ≤ push π x i := by
  classical
  unfold push
  apply sum_nonneg
  intro j _
  split
  · exact hx j
  · exact le_rfl

lemma pair_push {α β : Type} [Fintype α] [Fintype β] (π : β → α)
    (x : β → ℝ) (w : α → ℝ) :
    (∑ i, w i * push π x i) = ∑ j, w (π j) * x j := by
  classical
  simp only [push, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply sum_congr rfl
  intro j _
  simp [mul_ite]

/-- An inductive certificate of local bounds on a binary interval tree.
    The indices are the ending cut, its accumulated charges, its terminal
    energies and the total sum of squared local adjoint contributions. -/
inductive Estimate :
    (α : Type) → [Fintype α] → (α → ℝ) → (α → ℝ) → ℝ → Prop
  | leaf {α : Type} [Fintype α] (x : α → ℝ) :
      Estimate α (fun _ => 0) x 0
  | join {α β : Type} [Fintype α] [Fintype β]
      (π : β → α) (b c a : α → ℝ) (r x : β → ℝ) (L R z : ℝ)
      (left : Estimate α b a L) (right : Estimate β r x R)
      (hb : ∀ i, 0 ≤ b i) (small : ∀ i, 2 * b i ≤ 1)
      (hc : ∀ i, 0 ≤ c i) (hx : ∀ j, 0 ≤ x j)
      (localGram : ∀ i, a i ≤ (1 + c i) * push π x i)
      (localError : z ≤ ∑ i, c i * push π x i) :
      Estimate β (fun j => b (π j) + c (π j) + r j) x (L + R + z)

theorem suffix {α : Type} [Fintype α] {b x : α → ℝ} {S : ℝ}
    (cert : Estimate α b x S) :
    S ≤ 2 * ∑ i, b i * x i := by
  induction cert with
  | leaf x => simp
  | join π b c a r x L R z _ _ hb small hc hx localGram localError ihL ihR =>
    have point : ∀ i, 2 * (b i * a i) + c i * push π x i ≤
        2 * ((b i + c i) * push π x i) := by
      intro i
      have h1 := mul_le_mul_of_nonneg_left (localGram i) (hb i)
      have h2 := mul_le_mul_of_nonneg_right (small i)
        (mul_nonneg (hc i) (push_nonneg π hx i))
      linarith only [h1,h2]
    have aux := sum_le_sum (s := univ) (fun i _ => point i)
    rw [sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
        pair_push π x (fun i => b i + c i)] at aux
    simp only [add_mul, sum_add_distrib] at aux ⊢
    linarith only [aux,ihL,ihR,localError]

theorem suffix_cap {α : Type} [Fintype α] {b x : α → ℝ} {S κ : ℝ}
    (cert : Estimate α b x S) (hx : ∀ i, 0 ≤ x i) (cap : ∀ i, b i ≤ κ) :
    S ≤ 2 * κ * ∑ i, x i := by
  have h := sum_le_sum (s := univ) (fun i _ =>
    mul_le_mul_of_nonneg_right (cap i) (hx i))
  rw [← Finset.mul_sum] at h
  exact (suffix cert).trans (by rw [mul_assoc]; gcongr)

section Algebra
variable {R : Type} [Ring R]

/-- Local additive approximation identity for composable operators,
    after embedding the spaces of consecutive cuts in a direct sum. -/
lemma local_remainder (uL uR vL vR aL aR : R) :
    vR * vL - (uR * uL + uR * aL + aR * uL) =
    (uR + aR) * (vL - (uL + aL)) + (vR - (uR + aR)) * vL + aR * aL := by
  noncomm_ring

/-- Local identity used in the earlier, two-logarithm proof. -/
lemma old_remainder (uL uR vL vR aL aR : R) :
    vR * vL - uR * uL - (uR * aL + aR * uL) =
    vR * (vL - uL - aL) + (vR - uR - aR) * uL + (vR - uR) * aL := by
  noncomm_ring
end Algebra

end LiveDimension
