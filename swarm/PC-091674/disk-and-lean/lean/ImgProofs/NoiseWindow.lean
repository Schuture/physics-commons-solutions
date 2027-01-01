import ImgDefs.NoiseLogs
import ImgProofs.SpinLaw
import ImgProofs.StrayLaw
import ImgProofs.OptimalDark

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ η z τ : ℝ} {p : NoiseKind}

theorem detected_program (hm : 0 < m) (h : Operating p δ η z) (ht : Tolerance τ)
    (hb : (10:ℝ)^81/m ≤ τ^2/2) :
    Between (1/10^80) (noisyUpper (10^81) τ) (detected p m δ η z τ) (slitT m δ z ^ 2) := by
  obtain ⟨hd,he,he',hz,hz'⟩ := h
  have hh : (10:ℝ)^80/m ≤ τ^2/2 :=
    (div_le_div_of_nonneg_right (by norm_num) (Nat.cast_nonneg m)).trans hb
  have hu {y : ℝ} (hy : Between (1/10^80) (noisyUpper (10^80) τ) y (slitT m δ z ^ 2)) :
      Between (1/10^80) (noisyUpper (10^81) τ) y (slitT m δ z ^ 2) := by
    refine ⟨hy.1,hy.2.trans (mul_le_mul_of_nonneg_right ?_ (sq_nonneg _))⟩
    exact add_le_add (div_le_div_of_nonneg_right (by norm_num) (sq_nonneg _)) (by norm_num)
  cases p with
  | rotation sure => exact (spin_program sure hm hd ht hz hz' he he' hb).2
  | stray => exact hu (stray_program hm hd ht hz hz' he he' hh).2
  | dark => exact hu (dark_program hm hd ht hz he he' hh).2

theorem excess_pos (m : ℕ) (δ z : ℝ) : 0 < excess m δ z :=
  zero_lt_one.trans_le (le_max_left _ _)

theorem excess_comparison (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) :
    qRate δ m * excess m δ z ≤ (balanceCost*m)^2 * slitT m δ z^2 ∧
    slitT m δ z^2 ≤ 4*balanceCost^2*(qRate δ m * excess m δ z) := by
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have hc := balance_pos
  have ht := slitT_pos hm hd z
  have hr : 0 < qRate δ m := by unfold qRate; positivity
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have h1 : 1/qScale δ m ≤ balanceCost * slitT m δ z := (program_sandwich hm hd z).1
  have h2 : √z/(qScale δ m * scale δ (m/2)) ≤ 56000 * slitT m δ z * m := by
    rw [← div_le_iff₀ (by positivity : (0:ℝ) < m),div_div]
    simpa only [mul_comm (m:ℝ)] using slitT_camera hm hd z
  have hx : (√z/scale δ (m/2))^2 = z/scale δ (m/2)^2 := by rw [div_pow,sq_sqrt hz]
  constructor
  · rw [excess,mul_max_of_nonneg _ _ hr.le,← mul_pow]
    apply max_le
    · rw [mul_one,qRate,← one_pow 2,← div_pow]
      apply pow_le_pow_left₀ (by positivity) (h1.trans ?_)
      exact mul_le_mul_of_nonneg_right (le_mul_of_one_le_right hc.le hm') ht.le
    rw [qRate,← hx,← one_pow 2,← div_pow,← mul_pow]
    apply pow_le_pow_left₀ (by positivity)
    rw [div_mul_div_comm,one_mul]
    exact h2.trans (by unfold balanceCost; linarith only [mul_nonneg ht.le (Nat.cast_nonneg (α:=ℝ) m)])
  have hu : slitT m δ z ≤ balanceCost * balancedScale δ z m := (program_sandwich hm hd z).2
  apply (pow_le_pow_left₀ ht.le hu 2).trans
  rw [mul_pow,balancedScale,div_pow,qRate]
  have ha : (1 + √z / scale δ (m/2))^2 ≤ 4*excess m δ z := by
    have hh : (√z/scale δ (m/2))^2 ≤ excess m δ z := hx.trans_le (le_max_right _ _)
    have hg : 1 ≤ excess m δ z := le_max_left _ _
    linarith only [hh,hg,sq_nonneg (1-√z/scale δ (m/2))]
  exact (mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right ha (sq_nonneg _))
    (sq_nonneg _)).trans_eq (by ring)

theorem noise_window (hm : 0 < m) (h : Operating p δ η z) (ht : Tolerance τ)
    (hb : (10:ℝ)^81/m ≤ τ^2/2) :
    Between (1/(10^120 * (m:ℝ)^2)) (4*10^40*noisyUpper (10^81) τ)
      (detected p m δ η z τ) (qRate δ m * excess m δ z) := by
  obtain ⟨hl,hu⟩ := detected_program hm h ht hb
  obtain ⟨ha,hc⟩ := excess_comparison hm h.1 h.2.2.2.1
  constructor
  · apply le_trans _ hl
    refine (mul_le_mul_of_nonneg_left ha (by positivity : (0:ℝ) ≤ 1/(10^120*(m:ℝ)^2))).trans_eq ?_
    unfold balanceCost
    field_simp
  have hh : 0 < noisyUpper (10^81) τ := by have := ht.1; unfold noisyUpper; positivity
  exact hu.trans ((mul_le_mul_of_nonneg_left hc hh.le).trans_eq (by unfold balanceCost; ring))

end Img.Proofs
