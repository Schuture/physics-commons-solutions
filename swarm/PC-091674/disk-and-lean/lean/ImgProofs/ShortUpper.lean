import ImgDefs.Coarse
import ImgProofs.Factorial
import ImgProofs.Binomial
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ τ : ℝ}

theorem step_log (hm : 0 < m) (ht : Tolerance τ) :
    stepH τ m ≤ 1 ∧ log (stepH τ m) = log τ / 2 - log m := by
  have hp : (1:ℝ) ≤ m := by exact_mod_cast hm
  have ⟨hh,hs⟩ := step_range hm ht
  refine ⟨by nlinarith,?_⟩
  have ht' := ht.1
  rw [stepH, log_div (by positivity) (by positivity), log_sqrt ht'.le]

theorem inv_sine_log (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    0 ≤ log ((sin (angle δ τ m))⁻¹) ∧
    log ((sin (angle δ τ m))⁻¹) ≤ logScale m δ + 1 + |log τ| := by
  have hs := angle_sin hm hd ht
  have hδ := hd.1
  have hh := (step_range hm ht).1
  obtain ⟨hh',he⟩ := step_log hm ht
  have hx : 0 < angle δ τ m := mul_pos hh hδ
  have hx' : angle δ τ m ≤ 1 := by unfold angle; nlinarith [hd.2]
  have hx3 : angle δ τ m ^ 3 ≤ angle δ τ m := by
    simpa using pow_le_pow_of_le_one hx.le hx' (by decide : 1 ≤ 3)
  have hl : angle δ τ m / 2 ≤ sin (angle δ τ m) := by
    linarith [sin_ge_sub_cube hx.le]
  have hle := log_le_log (by positivity : 0 < angle δ τ m / 2) hl
  rw [log_div hx.ne' (by norm_num), angle, log_mul hh.ne' hδ.ne', he] at hle
  refine ⟨log_nonneg ((one_le_inv₀ hs).mpr (sin_le_one _)),?_⟩
  rw [log_inv, logScale, log_div (by positivity) hδ.ne', angle]
  linarith [log_two_range.2,neg_le_abs (log τ),abs_nonneg (log τ)]

theorem budget_large (hm : 0 < m) (ht : Tolerance τ) : 1 ≤ budgetB τ m := by
  have hτ := ht.1
  have hp : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hv : 1 ≤ varianceFactor m :=
    one_le_mul_of_one_le_of_one_le
      (one_le_mul_of_one_le_of_one_le
        (one_le_mul_of_one_le_of_one_le (by linarith) hp) (by linarith))
      (one_le_pow₀ (by norm_num))
  rw [budgetB, le_div_iff₀ (by positivity)]
  nlinarith [ht.2]

theorem budget_log (hm : 0 < m) (ht : Tolerance τ) :
    log (budgetB τ m) ≤ 40*m + 2*|log τ| := by
  have hτ := ht.1
  have hp : (1:ℝ) ≤ m := by exact_mod_cast hm
  have h16 := log_le_sub_one_of_pos (by norm_num : (0:ℝ)<16)
  have h15 := log_nonneg (by norm_num : (1:ℝ) ≤ 15)
  unfold budgetB varianceFactor
  rw [log_div (by positivity) (by positivity)]
  repeat rw [log_mul (by positivity) (by positivity)]
  rw [log_pow, log_pow]
  push_cast
  linarith [log_le_sub_one_of_pos (by positivity : (0:ℝ) < m+1),
    log_le_sub_one_of_pos (by positivity : (0:ℝ) < m+2),
    log_le_sub_one_of_pos (by positivity : (0:ℝ) < m),
    mul_le_mul_of_nonneg_left h16 (Nat.cast_nonneg (α := ℝ) m), neg_le_abs (log τ)]

theorem log_ceil {x : ℝ} (hx : 1 ≤ x) :
    log (⌈x⌉₊ : ℝ) ≤ 1 + log x := by
  have hp : 0 < x := by linarith
  have h : (⌈x⌉₊:ℝ) ≤ 2*x := by linarith [Nat.ceil_lt_add_one hp.le]
  apply (log_le_log (hp.trans_le (Nat.le_ceil _)) h).trans
  rw [log_mul (by norm_num) hp.ne']
  linarith [log_two_range.2]

theorem log_q_upper (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    log (qUpper δ τ m) ≤ growth m δ + (50 + 6*|log τ|)*m + logScale m δ := by
  obtain ⟨_,_,_,hk⟩ := half_bounds hm
  have ⟨h,he⟩ := inv_sine_log hm hd ht
  have hs := angle_sin hm hd ht
  have hh := (step_range hm ht).1
  obtain ⟨hh',hw⟩ := step_log hm ht
  have hb := budget_large hm ht
  have hb' : 0 < budgetB τ m := by linarith
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hu := one_le_pow₀ ((one_le_inv₀ hs).mpr (sin_le_one _)) (n := 2*halfUp m)
  unfold qUpper
  apply (log_ceil (one_le_mul_of_one_le_of_one_le ((one_le_div hh).mpr (by linarith)) hu)).trans
  rw [log_mul (by positivity) (by positivity), log_div (by positivity) hh.ne',
    log_mul (by norm_num) hb'.ne', log_pow, hw, growth]
  push_cast
  linarith [budget_log hm ht, log_two_range.2, log_le_sub_one_of_pos (by positivity : (0:ℝ) < m),
    mul_le_mul_of_nonneg_right hk h, mul_le_mul_of_nonneg_left he (by positivity : (0:ℝ) ≤ m+1),
    neg_le_abs (log τ), mul_le_mul_of_nonneg_right hm' (abs_nonneg (log τ)),abs_nonneg (log τ)]

theorem log_d_upper (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    log (dUpper δ τ m) ≤ 2*growth m δ + (50 + 6*|log τ|)*m := by
  have hs := angle_sin hm hd ht
  have hb := budget_large hm ht
  have hb' : 0 < budgetB τ m := by linarith
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hu := one_le_pow₀ ((one_le_inv₀ hs).mpr (sin_le_one _)) (n := 2*m)
  unfold dUpper
  apply (log_ceil (one_le_mul_of_one_le_of_one_le (by linarith) hu)).trans
  rw [log_mul (by positivity) (by positivity), log_mul (by norm_num) hb'.ne', log_pow, growth]
  push_cast
  linarith [budget_log hm ht, log_le_sub_one_of_pos (by norm_num : (0:ℝ)<4),
    mul_le_mul_of_nonneg_left (inv_sine_log hm hd ht).2 (Nat.cast_nonneg (α := ℝ) m),
    mul_le_mul_of_nonneg_right hm' (abs_nonneg (log τ)),abs_nonneg (log τ)]

end Img.Proofs
