import ImgProofs.ShortUpper
import ImgProofs.ExplicitUpper
import ImgProofs.Coarse

/-! Direct passage from the explicit inequalities to the uniform log limits. -/
noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ τ : ℝ}

theorem log_q_lower (hm : 0 < m) (hd : Width δ) :
    0 < qLower δ m ∧ growth m δ - 2*m ≤ log (qLower δ m) := by
  have hδ := hd.1
  refine ⟨by unfold qLower; positivity,?_⟩
  rw [qLower, log_div (by positivity) (by positivity), log_pow, log_mul (by norm_num) hδ.ne',
    growth, logScale, log_div (by positivity) hδ.ne']
  linarith [(factorial_log hm).1, mul_le_mul_of_nonneg_left log_two_range.2
    (Nat.cast_nonneg (α := ℝ) m)]

theorem log_d_lower (hm : 0 < m) (hd : Width δ) :
    0 < dLower δ m ∧ 2 * growth m δ - 6*m - 2*logScale m δ - |log (25*log 2/576)| ≤
      log (dLower δ m) := by
  have hδ := hd.1
  have hlog : 0 < log 2 := log_pos (by norm_num)
  obtain ⟨hp,hq⟩ := log_q_lower hm hd
  have h₀ : dLower δ m = (25 * log 2 / 576) / (1+(m+1:ℝ)^2/4) * (δ * qLower δ m)^2 := by
    rw [dLower, qLower, Nat.mul_comm 2 m, pow_mul]
    field_simp
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have h₁ : 1 + ((m:ℝ)+1)^2/4 ≤ ((m:ℝ)+1)^2 := by nlinarith
  have h₂ := log_le_log (by positivity) h₁
  rw [log_pow, Nat.cast_ofNat] at h₂
  have h₃ := log_le_sub_one_of_pos (by positivity : (0:ℝ)<m+1)
  have h₄ : -logScale m δ ≤ log δ := by
    rw [logScale, log_div (by positivity) hδ.ne']
    linarith [log_natCast_nonneg m]
  rw [h₀]
  refine ⟨by positivity,?_⟩
  rw [log_mul (by positivity) (by positivity), log_div (x := 25*log 2/576) (by positivity) (by positivity), log_pow,
    Nat.cast_ofNat, log_mul hδ.ne' hp.ne']
  linarith [neg_le_abs (log (25*log 2/576))]

theorem log_const (τ : ℝ) : 50+6*|log τ|+|log (25*log 2/576)| ≤ logConstant τ := by
  unfold logConstant
  linarith [abs_nonneg (log τ)]

theorem explicit_errors {Q D : ℕ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (hq : qLower δ m < Q ∧ Q ≤ qUpper δ τ m)
    (hc : dLower δ m < D ∧ D ≤ dUpper δ τ m) :
    (0 < (Q:ℝ) ∧ |log (Q) - growth m δ| ≤ logConstant τ*(m+logScale m δ)) ∧
    (0 < (D:ℝ) ∧ |log (D) - 2*growth m δ| ≤ logConstant τ*(m+logScale m δ)) := by
  obtain ⟨hlq,huq⟩ := hq
  obtain ⟨hld,hud⟩ := hc
  obtain ⟨hpq,hql⟩ := log_q_lower hm hd
  obtain ⟨hpd,hdl⟩ := log_d_lower hm hd
  have hnq := hpq.trans hlq
  have hnd := hpd.trans hld
  have hqu := (log_le_log hnq (Nat.cast_le.mpr huq)).trans (log_q_upper hm hd ht)
  have hdu := (log_le_log hnd (Nat.cast_le.mpr hud)).trans (log_d_upper hm hd ht)
  have hq := hql.trans (log_le_log hpq hlq.le)
  have hd' := hdl.trans (log_le_log hpd hld.le)
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hL := (log_natCast_nonneg m).trans (log_width hd (by positivity : (0:ℝ) < m))
  have hl₁ := mul_le_mul_of_nonneg_right (log_const τ) (Nat.cast_nonneg (α := ℝ) m)
  have hl₂ := mul_le_mul_of_nonneg_right
    (show 2 ≤ logConstant τ by linarith [log_const τ,abs_nonneg (log τ),abs_nonneg (log (25*log 2/576))]) hL
  have h₁ := mul_le_mul_of_nonneg_left hm' (abs_nonneg (log (25*log 2/576)))
  have h₂ := mul_nonneg (abs_nonneg (log τ)) (Nat.cast_nonneg (α := ℝ) m)
  refine ⟨⟨hnq,abs_le.mpr ?_⟩,⟨hnd,abs_le.mpr ?_⟩⟩ <;>
    constructor <;> linarith [abs_nonneg (log (25*log 2/576))]

theorem finite_log_errors {D : Slit m} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : ExplicitInputs D δ τ) :
    (0 < (nQ D τ:ℝ) ∧ |log (nQ D τ) - growth m δ| ≤ logConstant τ*(m+logScale m δ)) ∧
    (0 < (nD D τ:ℝ) ∧ |log (nD D τ) - 2*growth m δ| ≤ logConstant τ*(m+logScale m δ)) := by
  exact explicit_errors hm hd ht (explicit_counts hm hd ht H).1 (explicit_counts hm hd ht H).2

theorem explicit_log_laws {D : Family} (ht : Tolerance τ) (h : ExplicitHyp D τ) :
    LogLaws D τ := by
  have hK : 1 ≤ logConstant τ := by
    linarith [log_const τ, abs_nonneg (log τ), abs_nonneg (log (25*log 2/576))]
  have hf (m : ℕ) (hm : 1 ≤ m) (δ : ℝ) (hd : Width δ) :=
    finite_log_errors hm hd ht (h m hm δ hd).some
  apply coarse_laws
  · refine ⟨logConstant τ,hK,1,fun m hm δ hd => ?_⟩
    rw [one_mul]
    exact (hf m hm δ hd).1
  · exact ⟨logConstant τ,hK,1,fun m hm δ hd => (hf m hm δ hd).2⟩

end Img.Proofs
