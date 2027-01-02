/- Elementary finite pieces of the exchange, energy and precision estimates.
   No claims about Hilbert spaces or the full reduction are made in this file. -/
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace Estimates

-- Values of a scalar function on the four corners of the Boolean square.
-- The two cross products at mixed corners enter with minus signs.
theorem fourCorners (f x y z : ℝ) :
    (x-f)*(y-f) - (x-f)*(z-x) - (z-y)*(y-f) + (z-y)*(z-x) =
    (z-x-y+f)^2 := by
  ring

-- The two-coordinate deletion block has a single nonnegative coefficient.
theorem deletionBlock (s u v : ℝ) (hs : 0 < s) (hu : s ≤ 1) :
    (1 / s^2 - 1 / s)*u^2 + 2*((1-s)/s^2)*u*v +
    (1 / s^2 - 1 / s)*v^2 ≥ 0 := by
  have eq : 1 / s^2 - 1 / s = (1 - s) / s^2 := by
    have h : 1 / s = s / s^2 := by
      rw [sq, div_mul_eq_div_div, div_self (ne_of_gt hs)]
    rw [h, sub_div]
  rw [eq]
  have h : 0 ≤ (1-s)/s^2 := div_nonneg (sub_nonneg.mpr hu) (sq_nonneg s)
  calc
    _ = (1-s)/s^2 * (u+v)^2 := by ring
    _ ≥ 0 := mul_nonneg h (sq_nonneg _)

-- Rooted flow energy on one edge. The variables v,w stand for the
-- unnormalized positive amplitudes and a,b are the corresponding ratios.
theorem edgeEnergy (f v w a b : ℝ) (hv : v ≠ 0) (hw : w ≠ 0) :
    f * a^2 + f * b^2 - 2*(f/(v*w))*(v*a)*(w*b) = f*(a-b)^2 := by
  have h : f/(v*w) * (v*w) = f := div_mul_cancel₀ _ (mul_ne_zero hv hw)
  calc
    _ = f*a^2+f*b^2 - 2*(f/(v*w)*(v*w))*a*b := by ring
    _ = _ := by rw [h]; ring

-- Replication exponents in the proof. d counts active volume, s total
-- volume, r hopping, z the cycle weight. All can be taken rational.
theorem precision (β r s d z : ℝ)
    (hβ : 0 < β) (hd : 8 ≤ d)
    (hr : r = max 2 β * (d+16)) (hs : s*β = r)
    (hz : z = r-d-4) :
    d+16 ≤ s ∧ 2*d+32 ≤ r ∧ d+28 ≤ z ∧ 20 ≤ 2*z-r-4 ∧
    s * max (3*β/2) (2*β-1) = 2*r-d-16 ∧
    2*r+6-d = s * max (3*β/2) (2*β-1) + 22 := by
  have hp : 0 ≤ d+16 := by linarith
  have hr' : 2*d+32 ≤ r := by
    nlinarith [mul_le_mul_of_nonneg_right (le_max_left (2:ℝ) β) hp]
  have hs' : d+16 ≤ s := by
    apply le_of_mul_le_mul_right _ hβ
    nlinarith [mul_le_mul_of_nonneg_right (le_max_right (2:ℝ) β) hp]
  have ht : s * max (3*β/2) (2*β-1) = 2*r-d-16 := by
    rcases le_total β 2 with h|h
    · rw [max_eq_left h] at hr
      rw [max_eq_left (by linarith : 2*β-1 ≤ 3*β/2)]
      nlinarith
    · rw [max_eq_right h] at hr
      rw [max_eq_right (by linarith : 3*β/2 ≤ 2*β-1)]
      have h₁ : s = d+16 := by
        apply mul_right_cancel₀ (ne_of_gt hβ)
        linarith
      nlinarith
  exact ⟨hs',hr',by linarith,by linarith,ht,by linarith⟩

#print axioms fourCorners
#print axioms deletionBlock
#print axioms edgeEnergy
#print axioms precision
end Estimates

