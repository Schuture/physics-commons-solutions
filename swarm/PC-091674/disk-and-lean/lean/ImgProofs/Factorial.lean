import ImgDefs.Logs
import ImgProofs.Scales

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ x y : ℝ}

theorem slope_log (hx : 0 < x) (hy : 0 < y) :
    y * (log x - log y) ≤ x-y := by
  have h := mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos hx hy)) hy.le
  rw [log_div hx.ne' hy.ne', mul_sub y _ 1, mul_div_cancel₀ _ hy.ne', mul_one] at h
  exact h

/-- Integral-comparison precision without using Stirling. -/
theorem factorial_log (hm : 0 < m) :
    1 ≤ log (Nat.factorial m) - m*log m + m ∧
    log (Nat.factorial m) - m*log m + m ≤ 1 + log m := by
  induction m, hm using Nat.le_induction with
  | base => norm_num
  | succ n hn ih =>
    have h : (0:ℝ) < n := by positivity
    have h' : (0:ℝ) < n+1 := by positivity
    rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_succ, log_mul h'.ne' (by positivity)]
    exact ⟨by linarith [ih.1, slope_log h' h], by linarith [ih.2, slope_log h h']⟩

theorem log_two_range : 0 ≤ log 2 ∧ log 2 ≤ 1 :=
  ⟨log_nonneg (by norm_num), by linarith [log_le_sub_one_of_pos (by norm_num : (0:ℝ)<2)]⟩

theorem log_mono (hd : Width δ) (hy : 0 < y) (h : y ≤ x) :
    logScale y δ ≤ logScale x δ :=
  log_le_log (div_pos hy hd.1) (div_le_div_of_nonneg_right h hd.1.le)

theorem log_width (hd : Width δ) (hx : 0 < x) : log x ≤ logScale x δ := by
  apply log_le_log hx
  exact le_div_self hx.le hd.1 (by linarith [hd.2])

theorem log_eventually (A : ℝ) :
    ∃ M : ℕ, ∀ m ≥ M, ∀ δ, Width δ → 0 < m ∧ A ≤ logScale m δ := by
  obtain ⟨M,hM⟩ := exists_nat_ge (exp A)
  refine ⟨M,fun m hm δ hd => ?_⟩
  have h := hM.trans (Nat.cast_le.mpr hm)
  have hpos := lt_of_lt_of_le (exp_pos _) h
  exact ⟨by exact_mod_cast hpos, ((le_log_iff_exp_le hpos).mpr h).trans (log_width hd hpos)⟩

theorem leading_step (hd : Width δ) (hy : 0 < y) (h : y ≤ x) :
    (x-y)*(logScale x δ-1) ≤ leading x δ - leading y δ ∧
    leading x δ - leading y δ ≤ (x-y)*(logScale x δ+1) := by
  have hx := hy.trans_le h
  have he : leading x δ - leading y δ =
      (x-y)*(logScale x δ + log 2 - 1) + y*(log x - log y) := by
    unfold leading logScale
    rw [log_div hx.ne' hd.1.ne', log_div hy.ne' hd.1.ne']
    ring
  rw [he]
  have hxy := sub_nonneg.mpr h
  exact ⟨by linarith [mul_nonneg hxy log_two_range.1,
           mul_nonneg hy.le (sub_nonneg.mpr (log_le_log hy h))],
    by linarith [mul_le_mul_of_nonneg_left log_two_range.2 hxy, slope_log hx hy]⟩

theorem log_double (hd : Width δ) (hx : 0 < x) :
    logScale (2*x) δ = log 2 + logScale x δ := by
  rw [logScale, mul_div_assoc, log_mul (by norm_num) (div_pos hx hd.1).ne']
  rfl

theorem half_bounds (hm : 0 < m) :
    (0:ℝ) < halfUp m ∧ (halfUp m:ℝ) ≤ m ∧
    (m:ℝ) ≤ 2*halfUp m ∧ 2*(halfUp m:ℝ) ≤ m+1 := by
  exact_mod_cast (show 0 < halfUp m ∧ halfUp m ≤ m ∧ m ≤ 2*halfUp m ∧
    2*halfUp m ≤ m+1 by unfold halfUp; omega)

theorem log_q_exact (hd : Width δ) (hm : 0 < m) :
    log (qRate δ m) =
      2*(log (Nat.factorial (halfUp m)) - (halfUp m:ℝ)*log (halfUp m) + halfUp m)
        + leading (2*halfUp m) δ := by
  have hδ := hd.1
  have hk := (half_bounds hm).1
  rw [qRate_eq hd, log_pow, log_mul (by positivity) (by positivity),
    log_pow, log_div (by norm_num) hδ.ne', leading, log_double hd hk,
    logScale, log_div hk.ne' hδ.ne', show (4:ℝ) = 2^2 by norm_num, log_pow]
  push_cast
  ring

theorem log_d_exact (hd : Width δ) (hm : 0 < m) {r : ℝ} (hr : 0 < r) :
    log (dRate δ r m) = 2*(log (Nat.factorial m) - m*log m + m) +
      2 * leading m δ - 2 * log r := by
  have hδ := hd.1
  rw [dRate_eq hd, log_mul (by positivity) (by positivity),
    log_div (by norm_num) (by positivity), log_one, log_pow, log_pow,
    log_mul (by positivity) (by positivity), log_pow, log_div (by norm_num) hδ.ne',
    leading, logScale, log_div (by positivity) hδ.ne']
  push_cast
  ring

theorem log_q_rate (hd : Width δ) (hm : 0 < m) (hl : 2 ≤ logScale m δ) :
    |log (qRate δ m) - leading m δ| ≤ 6 * logScale m δ := by
  obtain ⟨hp,hk,hlo,hhi⟩ := half_bounds hm
  have hm' : (0:ℝ) < m := by positivity
  have hlk := (log_le_log hp hk).trans (log_width hd hm')
  have h₀ := log_mono hd hm' hlo
  have h₁ : logScale (2 * halfUp m) δ ≤ logScale m δ + 1 := by
    rw [log_double hd hp]
    linarith [log_mono hd hp hk, log_two_range.2]
  have he := leading_step hd hm' hlo
  have hδ₀ := mul_nonneg (sub_nonneg.mpr hlo)
    (show 0 ≤ logScale (2 * halfUp m) δ - 1 by linarith)
  have hδ₁ := mul_le_mul_of_nonneg_right
    (show 2 * (halfUp m:ℝ) - m ≤ 1 by linarith)
    (show 0 ≤ logScale (2 * halfUp m) δ + 1 by linarith)
  have hf := factorial_log (show 0 < halfUp m by exact_mod_cast hp)
  rw [log_q_exact hd hm, abs_le]
  constructor <;> linarith [he.1,he.2,hf.1,hf.2]

theorem log_radius (hd : Width δ) (hm : 0 < m) {C r : ℝ} (hc : 1 ≤ C)
    (hr : (m:ℝ)/C ≤ r ∧ r ≤ C*m/Real.sqrt δ) :
    0 < r ∧ -log C ≤ log r ∧ log r ≤ log C + logScale m δ := by
  have hm' : (0:ℝ) < m := by positivity
  have hδ := hd.1
  have hC : 0 < C := by linarith
  have hr' := lt_of_lt_of_le (by positivity : 0 < (m:ℝ)/C) hr.1
  have h₁ := log_le_log (by positivity : 0 < (m:ℝ)/C) hr.1
  rw [log_div hm'.ne' hC.ne'] at h₁
  have h₂ := log_le_log hr' hr.2
  rw [log_div (by positivity) (by positivity), log_mul hC.ne' hm'.ne', log_sqrt hδ.le] at h₂
  have h₃ := log_le_log hδ (by linarith [hd.2] : δ ≤ 1)
  rw [log_one] at h₃
  rw [logScale, log_div hm'.ne' hδ.ne']
  exact ⟨hr',by linarith [log_natCast_nonneg m], by linarith⟩

theorem log_d_rate (hd : Width δ) (hm : 0 < m) (hl : 2 ≤ logScale m δ)
    {C r : ℝ} (hc : 1 ≤ C) (hr : (m:ℝ)/C ≤ r ∧ r ≤ C*m/Real.sqrt δ) :
    |log (dRate δ r m) - 2 * leading m δ| ≤ (4+log C) * logScale m δ := by
  obtain ⟨hr',h₁,h₂⟩ := log_radius hd hm hc hr
  have h₃ := mul_le_mul_of_nonneg_right hl (log_nonneg hc)
  have h₄ := log_width hd (by positivity : (0:ℝ)<m)
  obtain ⟨hf,hf'⟩ := factorial_log hm
  rw [log_d_exact hd hm hr', abs_le]
  constructor <;> linarith

end Img.Proofs
