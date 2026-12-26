import Mathlib.Tactic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.Complex.Basic

/- A single rank above all low bands for the high space gives the joint
   contractions in (P13)-(P14), also for the dispersion in W6. -/
open Finset Matrix
open scoped BigOperators Matrix ComplexConjugate
noncomputable section
namespace Pressure.Wick
set_option maxHeartbeats 1600000
set_option maxRecDepth 5000

variable {I Q K : Type*} [Fintype I] [DecidableEq I] [Fintype K]
variable [AddCommGroup Q] [DecidableEq Q]

structure Data (I Q K : Type*) [Fintype K] [AddCommGroup Q] [DecidableEq Q] where
  p : I → Q
  inj : Function.Injective p
  r : I → ℕ
  J : I → ℂ
  w : Q → ℂ
  t : K → Q → ℂ
  cov : ∀ q q', ∑ a, t a q * t a q' = if q = -q' then w q else 0

namespace Data
variable (D : Data I Q K)
def G (i : I) := (D.J i)^2
def q (i j : I) := D.p i - D.p j

def A (f : Q → ℂ) : Matrix I I ℂ := Matrix.of fun i j =>
  Complex.I * D.J i * f (D.q i j) * D.J j
def L (f : Q → ℂ) : Matrix I I ℂ := Matrix.of fun i j =>
  if D.r i < D.r j then D.A f i j else 0
def U (f : Q → ℂ) : Matrix I I ℂ := Matrix.of fun i j =>
  if D.r j < D.r i then D.A f i j else 0

def sigma (i : I) : ℂ :=
  ∑ j, if D.r i < D.r j then D.w (D.q i j) * D.G j else 0

def ct (c : I → ℂ) := Matrix.diagonal fun i => D.G i * c i
def diag (c : I → ℂ) := Matrix.diagonal fun i => D.G i * (c i + D.sigma i)

lemma opposite (i j k : I) : D.q i j = -D.q j k ↔ i = k := by
  unfold q
  rw [neg_sub,sub_left_inj,D.inj.eq_iff]

lemma pair (i j k l : I) :
    ∑ a, D.A (D.t a) i j * D.A (D.t a) k l =
     if D.q i j = D.q l k then
       -D.J i * D.J j * D.J k * D.J l * D.w (D.q i j) else 0 := by
  trans (-D.J i * D.J j * D.J k * D.J l) *
       ∑ a, D.t a (D.q i j) * D.t a (D.q k l)
  · rw [Finset.mul_sum]
    apply sum_congr rfl
    intro a _
    simp only [A,Matrix.of_apply]
    linear_combination
      (D.J i * D.t a (D.q i j) * D.J j * D.J k * D.t a (D.q k l) * D.J l) *
      Complex.I_sq
  · rw [D.cov, show -D.q k l = D.q l k by simp [q]]
    split_ifs <;> simp

lemma local_pair (i j k : I) :
    ∑ a, D.A (D.t a) i j * D.A (D.t a) j k =
     if i = k then -D.G i * (D.w (D.q i j) * D.G j) else 0 := by
  rw [D.pair]
  have he : D.q i j = D.q k j ↔ i=k := by simp [q,D.inj.eq_iff]
  simp only [he]
  split_ifs with h
  · subst k
    unfold G
    ring
  · rfl

/-- The three neighboring contractions agree, including every band in H. -/
theorem adjacent :
    (∑ a, D.L (D.t a) * D.U (D.t a)) = -D.ct D.sigma ∧
    (∑ a, D.L (D.t a) * D.A (D.t a)) = -D.ct D.sigma ∧
    (∑ a, D.A (D.t a) * D.U (D.t a)) = -D.ct D.sigma := by
  refine ⟨?_,?_,?_⟩ <;> ext i k : 1 <;>
    simp only [Matrix.sum_apply,Matrix.mul_apply,ct,Matrix.neg_apply,diagonal_apply] <;>
    rw [sum_comm] <;> by_cases he : i=k
  all_goals
    first
    | subst k
      rw [if_pos rfl,sigma,Finset.mul_sum,← Finset.sum_neg_distrib]
      apply sum_congr rfl
      intro j _
      simp only [L,U,of_apply]
      split_ifs <;> simp [D.local_pair, neg_mul]
    | rw [if_neg he,neg_zero]
      apply sum_eq_zero
      intro j _
      simp only [L,U,of_apply]
      split_ifs <;> simp [D.local_pair,he]


def twice (f : Q → ℂ) :=
  D.L f * D.U f - ∑ a, D.L (D.t a) * D.U (D.t a)

def corner (f : Q → ℂ) :=
  ∑ a, D.L (D.t a) * D.A f * D.U (D.t a)

def thrice (f : Q → ℂ) :=
  D.L f * D.A f * D.U f -
    (∑ a, D.L (D.t a) * D.A (D.t a)) * D.U f -
    D.L f * (∑ a, D.A (D.t a) * D.U (D.t a)) - D.corner f

lemma diag_eq (c : I → ℂ) : D.diag c = D.ct c + D.ct D.sigma := by
  ext i j : 1
  simp only [diag,ct,diagonal_apply,Matrix.add_apply]
  split_ifs <;> ring

theorem reference (f : Q → ℂ) (c : I → ℂ) :
    D.ct c - D.L f * D.U f = D.diag c - D.twice f ∧
    D.L f * D.A f * D.U f - D.L f * D.ct c - D.ct c * D.U f =
      D.thrice f + D.corner f - D.L f * D.diag c - D.diag c * D.U f := by
  obtain ⟨h₀,h₁,h₂⟩ := D.adjacent
  unfold twice thrice
  rw [D.diag_eq,h₀,h₁,h₂]
  constructor <;> noncomm_ring

def common (i j k l : I) :=
    if D.r i < D.r k ∧ D.r j < D.r l ∧ D.q i k = D.q j l
    then D.w (D.q i k) * D.G k * D.G l else 0

lemma corner_piece (f : Q → ℂ) (i j k l : I) :
    ∑ a, D.L (D.t a) i k * D.A f k l * D.U (D.t a) l j =
      -D.A f i j * D.common i j k l := by
  by_cases h : D.r i < D.r k
  · by_cases h' : D.r j < D.r l
    · simp only [L,U,of_apply,if_pos h,if_pos h',common,h,h',true_and]
      have eq : ∀ a, D.A (D.t a) i k * D.A f k l * D.A (D.t a) l j =
          D.A f k l * (D.A (D.t a) i k * D.A (D.t a) l j) := by
        intro a
        ring
      trans D.A f k l * (∑ a, D.A (D.t a) i k * D.A (D.t a) l j)
      · rw [Finset.mul_sum]
        apply sum_congr rfl
        exact fun a _ => eq a
      rw [D.pair]
      split_ifs with hq
      · have hk : D.q k l = D.q i j := by
          unfold q at *
          calc
            D.p k - D.p l = D.p i - D.p j - (D.p i - D.p k) + (D.p j - D.p l) := by abel
            _ = _ := by rw [hq]; abel
        simp only [G,A,of_apply,hk]
        ring
      · ring
    · simp [L,U,h',common]
  · simp [L,U,h,common]

theorem corner_factor (f : Q → ℂ) (i j : I) :
    D.corner f i j = -D.A f i j * (∑ k, ∑ l, D.common i j k l) := by
  simp only [corner,Matrix.sum_apply,Matrix.mul_apply,Finset.sum_mul,Finset.mul_sum]
  rw [sum_comm]
  conv_rhs => rw [sum_comm]
  apply sum_congr rfl
  intro l _
  rw [sum_comm]
  apply sum_congr rfl
  intro k _
  exact D.corner_piece f i j k l



def diagCost (i k : I) : ℝ := ‖D.w (D.q i k)‖ * ‖D.G k‖^2

lemma one_hit (j : I) (v : Q) (C : ℝ) (hc : 0 ≤ C) :
    (∑ k, if v = D.q j k then C else 0) ≤ C := by
  by_cases h : ∃ k, v = D.q j k
  · obtain ⟨l,rfl⟩ := h
    simp [q,D.inj.eq_iff,eq_comm]
  · push Not at h
    simpa [h] using hc

lemma corner_weight (i j k l : I) :
    2 * ‖D.common i j k l‖ ≤
      (if D.q i k = D.q j l then D.diagCost i k else 0) +
      (if D.q j l = D.q i k then D.diagCost j l else 0) := by
  by_cases h : D.r i < D.r k ∧ D.r j < D.r l ∧ D.q i k = D.q j l
  · rw [common,if_pos h,if_pos h.2.2,if_pos h.2.2.symm,diagCost,diagCost,
        h.2.2,norm_mul,norm_mul]
    nlinarith [mul_nonneg (norm_nonneg (D.w (D.q j l))) (sq_nonneg (‖D.G k‖ - ‖D.G l‖))]
  · rw [common,if_neg h,norm_zero,mul_zero]
    unfold diagCost
    split_ifs <;> positivity

theorem corner_bound (i j : I) :
    2 * ‖∑ k, ∑ l, D.common i j k l‖ ≤
      (∑ k, D.diagCost i k) + (∑ l, D.diagCost j l) := by
  calc
    _ ≤ 2 * ∑ k, ∑ l, ‖D.common i j k l‖ := by
      refine mul_le_mul_of_nonneg_left ?_ (by norm_num)
      exact (norm_sum_le _ _).trans (sum_le_sum fun _ _ => norm_sum_le _ _)
    _ ≤ ∑ k, ∑ l, ((if D.q i k = D.q j l then D.diagCost i k else 0) +
         (if D.q j l = D.q i k then D.diagCost j l else 0)) := by
      simp only [Finset.mul_sum]
      exact sum_le_sum fun k _ => sum_le_sum fun l _ => D.corner_weight i j k l
    _ ≤ _ := by
      simp only [sum_add_distrib]
      apply add_le_add
      · apply sum_le_sum
        intro k _
        exact D.one_hit j _ _ (by unfold diagCost; positivity)
      · rw [sum_comm]
        apply sum_le_sum
        intro l _
        exact D.one_hit i _ _ (by unfold diagCost; positivity)

#print axioms Pressure.Wick.Data.adjacent
#print axioms Pressure.Wick.Data.reference
#print axioms Pressure.Wick.Data.corner_factor
#print axioms Pressure.Wick.Data.corner_bound
end Data
end Pressure.Wick
end

