import Mathlib.Topology.LocallyConstant.Basic
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Topology.ContinuousOn
import Mathlib.Tactic.Linarith

/-!
A formal check of the change-of-order argument in §5 of NOTES.md.

Use ε = t^M with a common multiple M of the orders. On either side
of a gap, m x is the leading exponent M/d(x). It can only rise nearby.
The coefficient at t^n in the *positive* distance is zero for n < m x.
Only continuity on the stratum of a fixed leading exponent is needed.
-/

open Filter Topology

namespace Contact

variable {Z : Type*} [TopologicalSpace Z]

/-- One side of the gap, with continuity only within each order stratum. -/
structure Side (Z : Type*) [TopologicalSpace Z] where
  m : Z → ℕ
  coeff : ℕ → Z → ℝ
  lower : ∀ x, ∀ᶠ y in 𝓝 x, m x ≤ m y
  absent : ∀ n x, n < m x → coeff n x = 0
  leading : ∀ x, 0 < coeff (m x) x
  on_stratum : ∀ n x, ContinuousWithinAt (coeff n) {y | m y = m x} x

variable (A B : Side Z)

/-- Exactly the part of the constant gap-deficit identity needed for the orders. -/
def FixedSum : Prop := ∀ n, IsLocallyConstant (fun x => A.coeff n x + B.coeff n x)

theorem FixedSum.swap (h : FixedSum A B) : FixedSum B A := by
  intro n
  simpa only [add_comm] using h n

/-- At a power no later than the leading one, the coefficient cannot
jump upwards. The coefficient may a priori jump to zero. -/
theorem upper_coeff (x : Z) (n : ℕ) (hd : n ≤ B.m x) (b : ℝ)
    (hb : B.coeff n x < b) : ∀ᶠ y in 𝓝 x, B.coeff n y < b := by
  have nonneg : 0 ≤ B.coeff n x := by
    rcases hd.eq_or_lt with he | hl
    · rw [he]
      exact (B.leading x).le
    · rw [B.absent n x hl]
  have same : ∀ᶠ y in 𝓝[{y | B.m y = B.m x}] x, B.coeff n y < b :=
    (B.on_stratum n x).eventually (gt_mem_nhds hb)
  filter_upwards [B.lower x, eventually_nhdsWithin_iff.mp same] with y hy hs
  rcases hy.eq_or_lt with he | hl
  · exact hs he.symm
  · rw [B.absent n y (lt_of_le_of_lt hd hl)]
    exact lt_of_le_of_lt nonneg hb

/-- To exclude an increase of m on the first side it suffices to bound the second
side strictly below their sum at the first side's leading exponent. -/
theorem fix_first (h : FixedSum A B) (x : Z)
    (bound : ∀ᶠ y in 𝓝 x,
      B.coeff (A.m x) y < A.coeff (A.m x) x + B.coeff (A.m x) x) :
    ∀ᶠ y in 𝓝 x, A.m y = A.m x := by
  filter_upwards [A.lower x, bound, (h (A.m x)).eventually_eq x] with y hy hb hs
  rcases hy.eq_or_lt with he | hl
  · exact he.symm
  · change A.coeff (A.m x) y + B.coeff (A.m x) y =
      A.coeff (A.m x) x + B.coeff (A.m x) x at hs
    rw [A.absent _ _ hl, zero_add] at hs
    exact (ne_of_lt hb hs).elim

/-- First freeze the side with earlier leading term, then use its continuity
to freeze the remaining side. Ties are allowed. -/
theorem fix_both (h : FixedSum A B) (x : Z) (hd : A.m x ≤ B.m x) :
    (∀ᶠ y in 𝓝 x, A.m y = A.m x) ∧ (∀ᶠ y in 𝓝 x, B.m y = B.m x) := by
  have first := fix_first A B h x (upper_coeff B x (A.m x) hd _
    (lt_add_of_pos_left _ (A.leading x)))
  have c : ContinuousAt (A.coeff (B.m x)) x :=
    (A.on_stratum _ _).continuousAt first
  exact ⟨first, fix_first B A (h.swap A B) x
    (c.eventually (gt_mem_nhds (lt_add_of_pos_left _ (B.leading x))))⟩

/-- The two orders are locally constant even without a uniform
bound on the orders or a differentiable choice of maxima. -/
theorem constantOrders (h : FixedSum A B) :
    IsLocallyConstant A.m ∧ IsLocallyConstant B.m := by
  have local_pair (x : Z) :
      (∀ᶠ y in 𝓝 x, A.m y = A.m x) ∧ (∀ᶠ y in 𝓝 x, B.m y = B.m x) := by
    rcases le_total (A.m x) (B.m x) with le | ge
    · exact fix_both A B h x le
    · exact (fix_both B A (h.swap A B) x ge).symm
  exact ⟨(IsLocallyConstant.iff_eventually_eq _).mpr (fun x => (local_pair x).1),
    (IsLocallyConstant.iff_eventually_eq _).mpr (fun x => (local_pair x).2)⟩

theorem onComponent [PreconnectedSpace Z] (h : FixedSum A B) (x y : Z) :
    A.m x = A.m y ∧ B.m x = B.m y := by
  obtain ⟨a, b⟩ := constantOrders A B h
  exact ⟨a.apply_eq_of_preconnectedSpace x y, b.apply_eq_of_preconnectedSpace x y⟩

#print axioms Contact.onComponent
#check Contact.constantOrders

end Contact
