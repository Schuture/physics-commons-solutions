import ImgProofs.NoiseWindow

noncomputable section
namespace Img.Proofs
variable {p : NoiseKind} {m : ℕ} {δ η z τ D : ℝ}

theorem noise_small (hm : 0 < m) (h : Operating p δ η z) (ht : Tolerance τ)
    (hb : (10:ℝ)^81/m ≤ τ^2/2) (hD : 1 ≤ D) (hz : z ≤ D * scale δ (m/2)^2) :
    Between (1/10^120) (4*10^40*noisyUpper (10^81) τ * D)
      (detected p m δ η z τ) (qRate δ m) := by
  have hq := q_pos h.1 m
  have hr : 0 < qRate δ m := by unfold qRate; positivity
  have hl := (program_sandwich hm h.1 z).1
  have hlow : qRate δ m ≤ (10:ℝ)^40 * slitT m δ z^2 := by
    have ha := pow_le_pow_left₀ (by positivity) hl 2
    rw [div_pow,one_pow,mul_pow] at ha
    rw [show balanceCost^2 = (10:ℝ)^40 by norm_num [balanceCost]] at ha
    exact ha
  have hh := (detected_program hm h ht hb).1
  have he : excess m δ z ≤ D := max_le hD
    ((div_le_iff₀ (sq_pos_of_pos (scale_pos h.1.1 _))).mpr hz)
  constructor
  · exact le_trans ((mul_le_mul_of_nonneg_left hlow
      (by norm_num : (0:ℝ) ≤ 1/10^120)).trans_eq (by rw [← mul_assoc]; norm_num)) hh
  apply (noise_window hm h ht hb).2.trans
  have hu : 0 ≤ 4*10^40*noisyUpper (10^81) τ := by unfold noisyUpper; positivity
  exact (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left he hr.le) hu).trans_eq (by ring)

end Img.Proofs
