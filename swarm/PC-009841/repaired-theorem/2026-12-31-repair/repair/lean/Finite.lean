import Mathlib

/-! Finite parts of the threshold sampling proof. -/

namespace Threshold
open Finset

/-- Normalizing a fiber costs at most its L1 error. The statement permits
    arbitrary estimates of the total and arbitrary fallback at zero. -/
theorem fiber {ι : Type*} (s : Finset ι) (v w d : ι → ℝ)
    (hd : ∀ i ∈ s, 0 ≤ d i) (hd1 : ∑ i ∈ s, d i = 1)
    (hw : ∀ i ∈ s, w i = (∑ j ∈ s, w j) * d i) :
    ∑ i ∈ s, |v i - (∑ j ∈ s, v j) * d i| ≤ 2 * ∑ i ∈ s, |v i - w i| := by
  let a := ∑ i ∈ s, v i
  let b := ∑ i ∈ s, w i
  have key : |b-a| ≤ ∑ i ∈ s, |v i - w i| := by
    rw [abs_sub_comm, show a - b = ∑ i ∈ s, (v i - w i) by
      rw [sum_sub_distrib]]
    exact abs_sum_le_sum_abs _ _
  calc
    _ ≤ ∑ i ∈ s, (|v i - w i| + |b-a| * d i) := by
      apply sum_le_sum
      intro i hi
      have hi' : w i = b * d i := hw i hi
      have he : v i - a * d i = (v i - w i) + (b-a) * d i := by rw [hi']; ring
      change |v i - a * d i| ≤ _
      rw [he]
      exact (abs_add_le _ _).trans (by rw [abs_mul, abs_of_nonneg (hd i hi)])
    _ = (∑ i ∈ s, |v i - w i|) + |b-a| := by
      rw [sum_add_distrib, ← mul_sum, hd1, mul_one]
    _ ≤ _ := by linarith

def amp (b n : ℝ) := 2 + 2*b*n*(2*n-1)*(1-b*n) - b^3*n^3*(1-n)
def pair (b n : ℝ) := n^2 + 2*n*(1+b)*(1-n)*(1-b*n)^2 + (1-n)^2*(1-b*n)^4

theorem factor (b n : ℝ) : pair b n - 1 = -b*n*(1-n)*amp b n := by
  unfold pair amp
  ring

/-- Upper bound on the reference row in the analytic end of chart one.
    Cross multiplication permits the endpoints. -/
theorem endRow (b n v : ℝ) (hb : 0 ≤ b) (hb' : b ≤ 1/2)
    (hn : 0 ≤ n) (hn' : n ≤ 1) (hv : v = b*(2+b)) :
    pair b n - 1 + 2*b*n*(1-n) - (pair b n-1)^2/2 + (pair b n-1)^3/3
       ≤ -(6/100)*n*(1-n)*(n^2*v^2) := by
  have hn0 : 0 ≤ 1-n := by linarith
  have ht : 0 ≤ b*n := by positivity
  have ht' : b*n ≤ 1/2 := (mul_le_of_le_one_right hb hn').trans hb'
  have hp : 0 ≤ 1-b*n := by linarith
  have hq : 0 ≤ 2-b*n*(1-n) := by nlinarith
  have ha : 2*(1-b*n) ≤ amp b n := by
    have h1 := mul_nonneg (show 0 ≤ 4*b*n^2 by positivity) hp
    have h2 := mul_nonneg (show 0 ≤ b^2*n^2 by positivity) hq
    unfold amp
    linarith only [h1, h2]
  have ha0 : 0 ≤ amp b n := by linarith
  have ha2 : (2*(1-b*n))^2 ≤ (amp b n)^2 := by
    exact pow_le_pow_left₀ (by linarith) ha 2
  have hbr : 2/5 ≤ 2*(1-b*n)*(1-b*(1-n))-b^2*n*(1-n) := by
    have h1 : 0 ≤ b^2*n*(1-n) := by positivity
    linarith only [h1, hb']
  have hub : 2-amp b n-b*n*(1-n)*(amp b n)^2/2 ≤ -(2/5)*b*n^2 := by
    have h1 := mul_le_mul_of_nonneg_left ha2 (show 0 ≤ b*n*(1-n) by positivity)
    have h2 := mul_le_mul_of_nonneg_left hbr (show 0 ≤ b*n^2 by positivity)
    unfold amp at *
    linarith only [h1, h2]
  have h3 := mul_le_mul_of_nonneg_left hub (show 0 ≤ b*n*(1-n) by positivity)
  have h4 : 0 ≤ (b*n*(1-n)*amp b n)^3 := by positivity
  have h5 : 6/100*v^2 ≤ 2/5*b^2 := by
    have hv0 : 0 ≤ v := by rw [hv]; positivity
    have hv' : v ≤ 5/2*b := by nlinarith
    have hh := pow_le_pow_left₀ hv0 hv' 2
    nlinarith
  have h6 := mul_le_mul_of_nonneg_left h5 (show 0 ≤ n^3*(1-n) by positivity)
  rw [factor]
  linarith only [h3, h4, h6]

#print axioms fiber
#print axioms factor
#print axioms endRow
end Threshold
