import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-!
Finite size estimates used for the mixed polynomial bounds.

The correction cost uses nested choices of at most k sites with at
most three terms each. The score cost uses all multi-indices through
degree j in m variables. The same binomial argument bounds both.
-/

namespace W2

open Finset

def slots (m k : ℕ) (r : ℝ) :=
  ∑ i ∈ range (k + 1), (m.choose i : ℝ) * r ^ i

theorem weighted_slots (m k : ℕ) (hkm : k ≤ m) (r x : ℝ)
    (hr : 0 ≤ r) (hx : 0 < x) (hx' : x ≤ 1) :
    slots m k r * x ^ k ≤ (r * x + 1) ^ m := by
  rw [slots, Finset.sum_mul, add_pow]
  calc
    _ ≤ ∑ i ∈ range (k + 1), (r * x) ^ i * (1 : ℝ) ^ (m-i) * (m.choose i : ℝ) := by
      refine sum_le_sum ?_
      intro i hi
      have hik : i ≤ k := Nat.le_of_lt_succ (mem_range.mp hi)
      have hxk := pow_le_pow_of_le_one hx.le hx' hik
      rw [one_pow, mul_one, mul_pow]
      calc
        _ ≤ (m.choose i : ℝ) * r ^ i * x ^ i :=
          mul_le_mul_of_nonneg_left hxk (by positivity)
        _ = _ := by ring
    _ ≤ _ := by
      exact sum_le_sum_of_subset_of_nonneg (range_mono (Nat.succ_le_succ hkm))
        (by intros; positivity)

theorem slot_exp_bound (m k : ℕ) (hkm : k ≤ m) (r x : ℝ)
    (hr : 0 ≤ r) (hx : 0 < x) (hx' : x ≤ 1) :
    slots m k r ≤ Real.exp (m * (r * x) - k * Real.log x) := by
  rw [Real.exp_sub, Real.exp_nat_mul, Real.exp_nat_mul, Real.exp_log hx]
  apply (le_div_iff₀ (pow_pos hx k)).2
  apply (weighted_slots m k hkm r x hr hx hx').trans
  exact pow_le_pow_left₀ (by positivity) (Real.add_one_le_exp _) _

theorem corrections (m k : ℕ) (hkm : k ≤ m) (x H K : ℝ)
    (hx : 0 < x) (hx' : x ≤ 1) (hom : m * x ≤ H)
    (hcut : -(k : ℝ) * Real.log x ≤ K * H) :
    slots m k 3 ≤ Real.exp ((K + 3) * H) := by
  apply (slot_exp_bound m k hkm 3 x (by norm_num) hx hx').trans
  rw [Real.exp_le_exp]
  linarith

theorem occupations (m j : ℕ) (hjm : j ≤ m) (x H K : ℝ)
    (hx : 0 < x) (hx' : x ≤ 1) (hom : m * x ≤ H)
    (hcut : -(j : ℝ) * Real.log x ≤ K * H) :
    ((m+j).choose j : ℝ) ≤ Real.exp ((K + 2) * H) := by
  have hj : j ≤ m + j := Nat.le_add_left _ _
  have one : ((m+j).choose j : ℝ) ≤ slots (m+j) j 1 := by
    unfold slots
    have h := Finset.single_le_sum
      (s := range (j+1)) (f := fun i => ((m+j).choose i : ℝ) * (1 : ℝ) ^ i)
      (by intros; positivity) (mem_range.mpr (Nat.lt_succ_self j))
    simpa only [one_pow, mul_one] using h
  apply one.trans
  apply (slot_exp_bound (m+j) j hj 1 x (by norm_num) hx hx').trans
  rw [Real.exp_le_exp, Nat.cast_add, one_mul]
  have hle : (j : ℝ) ≤ m := Nat.cast_le.mpr hjm
  linarith [mul_le_mul_of_nonneg_right hle hx.le]

#print axioms corrections
#print axioms occupations

end W2

