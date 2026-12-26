import Mathlib.Analysis.SpecialFunctions.Complex.LogBounds
import Mathlib.Tactic
/- The scalar logarithm bound for (P31). -/
namespace Pressure
noncomputable section
set_option maxHeartbeats 1400000

theorem scalar_cubic (x : ℂ) (hx : ‖x‖ < 1/2) :
    Real.log ‖1+x‖ ≤ x.re - (x^2).re / 2 + ‖x‖^3 := by
  have ht : Complex.logTaylor 3 x = x - x^2 / 2 := by
    norm_num [Complex.logTaylor,Finset.sum_range_succ]
    <;> ring
  have h := (Complex.re_le_norm _).trans
    (Complex.norm_log_sub_logTaylor_le 2 (show ‖x‖ < 1 by linarith))
  change (Complex.log (1+x) - Complex.logTaylor 3 x).re ≤
    ‖x‖^3 * (1 - ‖x‖)⁻¹ / (↑(2 : ℕ) + 1) at h
  rw [ht,Complex.sub_re,Complex.sub_re,Complex.div_ofNat_re,Complex.log_re] at h
  norm_num at h
  have h' : (1 - ‖x‖)⁻¹ ≤ 3 := by
    rw [inv_le_iff_one_le_mul₀ (show 0 < 1 - ‖x‖ by linarith)]
    linarith
  linarith [mul_le_mul_of_nonneg_left h' (show 0 ≤ ‖x‖^3 by positivity)]

theorem scalar_quadratic (x : ℂ) (hx : 1 + x ≠ 0) :
    Real.log ‖1+x‖ ≤ x.re + ‖x‖^2/2 := by
  have h := Real.log_le_sub_one_of_pos (pow_pos (norm_pos_iff.mpr hx) 2)
  rw [Real.log_pow,Complex.sq_norm,Complex.normSq_add,Complex.normSq_one,
    one_mul,Complex.conj_re,← Complex.sq_norm] at h
  norm_num at h
  linarith

theorem scalar_upper (x : ℂ) (hx : 1+x ≠ 0) :
    Real.log ‖1+x‖ ≤ x.re - (x^2).re / 2 + 2 * min 1 ‖x‖ * ‖x‖^2 := by
  by_cases h : ‖x‖ < 1/2
  · rw [min_eq_right (by linarith : ‖x‖ ≤ 1)]
    linarith [scalar_cubic x h, show 0 ≤ ‖x‖^3 by positivity]
  have hm : 1/2 ≤ min 1 ‖x‖ := le_min (by norm_num : (1:ℝ)/2 ≤ 1) (le_of_not_gt h)
  have h2 := Complex.re_le_norm (x^2)
  rw [norm_pow] at h2
  linarith [scalar_quadratic x hx,mul_le_mul_of_nonneg_right hm (sq_nonneg ‖x‖)]

theorem scalar_perturb (x y : ℂ) (hx : 1+x ≠ 0) :
    Real.log ‖1+x‖ ≤ x.re - y.re/2 + 2 * ‖x‖ * ‖y‖ + 3 * ‖x^2-y‖ := by
  have h0 : 0 ≤ min 1 ‖x‖ := le_min zero_le_one (norm_nonneg _)
  have h1 := Complex.re_le_norm (-(x^2-y))
  rw [norm_neg,Complex.neg_re,Complex.sub_re] at h1
  have h2 : ‖x‖^2 ≤ ‖x^2-y‖ + ‖y‖ := by
    rw [← norm_pow]
    exact norm_le_norm_sub_add _ _
  have h3 := mul_le_mul_of_nonneg_left h2 h0
  have h4 := mul_le_mul_of_nonneg_right (min_le_right (1 : ℝ) ‖x‖) (norm_nonneg y)
  have h5 := mul_le_mul_of_nonneg_right (min_le_left (1 : ℝ) ‖x‖) (norm_nonneg (x^2-y))
  linarith [scalar_upper x hx,norm_nonneg (x^2-y)]

end
end Pressure

#print axioms Pressure.scalar_perturb
