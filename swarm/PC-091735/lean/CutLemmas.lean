import Mathlib

/-!
Finite parts of the volume law argument. The shifts in a flipped word are
encoded by a function on subsets. No order, commutativity or invertibility
of operators is used by the finite-difference calculation.
-/
namespace SpinCut
open Finset
noncomputable section
section Differences
variable {ι : Type*} [DecidableEq ι]

/-- Mixed difference at the starting endpoint, with fixed shifts. -/
def dif (f : Finset ι → ℝ) (s : Finset ι) : ℝ :=
  ∑ t ∈ s.powerset, (-1 : ℝ) ^ (s.card - t.card) * f t

omit [DecidableEq ι] in
@[simp] theorem dif_empty (f : Finset ι → ℝ) : dif f ∅ = f ∅ := by
  simp [dif]

theorem dif_insert (f : Finset ι → ℝ) (s : Finset ι) (i : ι) (hi : i ∉ s) :
    dif f (insert i s) = dif (fun t => f (insert i t)) s - dif f s := by
  unfold dif
  rw [sum_powerset_insert hi, ← sum_add_distrib, ← sum_sub_distrib]
  refine sum_congr rfl ?_
  intro t ht
  have sub : t ⊆ s := mem_powerset.mp ht
  have hit : i ∉ t := fun h => hi (sub h)
  have le := card_le_card sub
  rw [card_insert_of_notMem hi, card_insert_of_notMem hit,
      show s.card + 1 - t.card = (s.card - t.card) + 1 by omega,
      show s.card + 1 - (t.card + 1) = s.card - t.card by omega, pow_succ]
  ring

/-- Inversion of the mixed differences. -/
theorem sum_dif (s : Finset ι) (f : Finset ι → ℝ) :
    ∑ t ∈ s.powerset, dif f t = f s := by
  induction s using Finset.induction_on generalizing f with
  | empty => simp
  | @insert i s hi ih =>
      rw [sum_powerset_insert hi, ← sum_add_distrib]
      refine Eq.trans ?_ (ih (fun t => f (insert i t)))
      refine sum_congr rfl ?_
      intro t ht
      have hit : i ∉ t := fun h => hi (mem_powerset.mp ht h)
      rw [dif_insert f t i hit]
      ring

theorem sum_dif_nonempty (s : Finset ι) (f : Finset ι → ℝ) :
    ∑ t ∈ s.powerset.erase ∅, dif f t = f s - f ∅ := by
  have h := add_sum_erase s.powerset (dif f) (show ∅ ∈ s.powerset by simp)
  rw [sum_dif, dif_empty] at h
  linarith

/-- Forward and backward differences give exactly the squared phase increment. -/
theorem both_ends (s : Finset ι) (f g : Finset ι → ℝ)
    (start : g ∅ = f s) (finish : g s = f ∅) :
    (f s - f ∅)^2 =
      -(∑ i ∈ s.powerset.erase ∅, ∑ j ∈ s.powerset.erase ∅, dif f i * dif g j) := by
  simp_rw [← mul_sum, ← sum_mul, sum_dif_nonempty, finish, start]
  ring

/-- Correction for the same singleton on both ends. Here i is the
distinguished spin and s consists of the other flipped sites. -/
theorem move_singleton (s : Finset ι) (i : ι) (hi : i ∉ s) (f : Finset ι → ℝ) :
    f s - f (insert i s) = -(∑ t ∈ s.powerset, dif f (insert i t)) := by
  have h := sum_dif (insert i s) f
  rw [sum_powerset_insert hi, sum_dif] at h
  linarith

end Differences

section Localization
variable {R : Type*} [Ring R] {ι : Type*}

/-- The double commutator in an arbitrary associative ring. -/
def dbl (l h : R) : R := l * (l * h - h * l) - (l * h - h * l) * l

theorem dbl_expand (l h : R) :
    dbl l h = l*l*h + h*(l*l) - (l*h*l + l*h*l) := by
  simp only [dbl, sub_mul, mul_sub, mul_assoc]
  abel

/-- Twice the finite localization identity, with no division by two. -/
theorem localization (s : Finset ι) (l : ι → R) (h b : R)
    (partition : ∑ i ∈ s, l i * l i = b) (central : b*h = h*b) :
    (∑ i ∈ s, l i*h*l i) + (∑ i ∈ s, l i*h*l i) =
      b*h + b*h - ∑ i ∈ s, dbl (l i) h := by
  simp_rw [dbl_expand, sum_sub_distrib, sum_add_distrib, ← sum_mul, ← mul_sum,
    partition, central]
  abel
end Localization

section Spectral
variable {ι : Type*} [Fintype ι]

/-- Weighted spectral transfer. q2 is the squared filter function, p the
spectral weights of an input product, y the eigenvalue minus the cutoff,
and low the target spectral band. The last hypothesis is the energy lower
bound for the unnormalized filtered vector. -/
theorem filter_transfer (p y q2 : ι → ℝ) (low : Finset ι)
    (width lift gap : ℝ)
    (hw : 0 ≤ width) (hg : 0 ≤ gap)
    (hp : ∀ i, 0 ≤ p i) (hprob : ∑ i, p i = 1)
    (hq : ∀ i, 0 ≤ q2 i) (hy : ∀ i, y i ≤ width)
    (cap : ∀ i, 0 ≤ y i → q2 i ≤ 1)
    (amp : ∀ i ∈ low, lift ≤ q2 i)
    (energy : gap * (∑ i, q2 i * p i) ≤ ∑ i, (y i * q2 i) * p i) :
    gap * (lift * (∑ i ∈ low, p i)) ≤ width := by
  have hl : lift * (∑ i ∈ low, p i) ≤ ∑ i, q2 i * p i := by
    rw [mul_sum]
    refine le_trans (sum_le_sum (s := low)
      (fun i hi => mul_le_mul_of_nonneg_right (amp i hi) (hp i))) ?_
    exact sum_le_sum_of_subset_of_nonneg (subset_univ low)
      (fun i _ _ => mul_nonneg (hq i) (hp i))
  have hprod (i : ι) : y i * q2 i ≤ width := by
    rcases le_total 0 (y i) with pos | neg
    · exact le_trans (mul_le_of_le_one_right pos (cap i pos)) (hy i)
    · exact le_trans (mul_nonpos_of_nonpos_of_nonneg neg (hq i)) hw
  calc
    _ ≤ gap * (∑ i, q2 i * p i) := mul_le_mul_of_nonneg_left hl hg
    _ ≤ ∑ i, (y i * q2 i) * p i := energy
    _ ≤ ∑ i, width * p i := sum_le_sum
          (fun i _ => mul_le_mul_of_nonneg_right (hprod i) (hp i))
    _ = width := by rw [← mul_sum, hprob, mul_one]

/-- The finite second-moment identity in the centered derivative test.
B and R can be indefinite. Only the indicated covariance is used. -/
theorem gaussian_trace {r s Ω : Type*} [Fintype r] [Fintype s] [Fintype Ω]
    [DecidableEq r] [DecidableEq s]
    (p : Ω → ℝ) (G : Ω → r → s → ℝ) (B : r → r → ℝ) (R : s → s → ℝ)
    (cov : ∀ i k j l, ∑ w, p w * (G w i j * G w k l) =
              (if i = k then (1:ℝ) else 0) * (if j = l then 1 else 0)) :
    (∑ w, p w * (∑ i, ∑ k, ∑ j, ∑ l,
       (G w i j * G w k l) * (B i k * R j l))) =
        (∑ i, B i i) * (∑ j, R j j) := by
  conv_rhs => rw [sum_mul]
  simp_rw [mul_sum]
  rw [sum_comm]
  apply sum_congr rfl
  intro i _
  rw [sum_comm]
  simp_rw [show ∀ k, (∑ w, ∑ j, ∑ l, p w * ((G w i j * G w k l) * (B i k * R j l))) =
      ∑ j, ∑ l, (∑ w, p w * (G w i j * G w k l)) * (B i k * R j l) by
        intro k
        rw [sum_comm]
        apply sum_congr rfl
        intro j _
        rw [sum_comm]
        simp only [sum_mul, mul_assoc]]
  simp_rw [cov]
  simp

end Spectral
end
end SpinCut

#print axioms SpinCut.both_ends
#print axioms SpinCut.move_singleton
#print axioms SpinCut.localization
#print axioms SpinCut.filter_transfer
#print axioms SpinCut.gaussian_trace
