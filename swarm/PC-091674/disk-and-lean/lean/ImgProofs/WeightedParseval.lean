import ImgProofs.FoldOverlap

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {δ : ℝ} {p : ℝ → ℝ} {d : ℝ → ℂ}

theorem weighted_parseval (hd : Width δ) (hc : Continuous p) (hi : Integrable p)
    (hw : Integrable (fun x => noiseWeight δ x * p x^2)) (S : Slopes p d) :
    wEnergy δ p = ((1-fringe δ)*baseEnergy d + fringe δ*foldEnergy d) /
      (4*π*δ*√(1+δ^2)) := by
  have hz (n : ℕ) (hn : 2 ≤ n) : harmonicCost p n = 0 := by
    have h := harmonic_overlap hd hc hi hw S n
    rw [freq_far S (by exact_mod_cast hn : (2:ℝ) ≤ n),Complex.zero_re] at h
    exact (mul_eq_zero.mp h).resolve_left (by positivity)
  have h0 := harmonic_overlap hd hc hi hw S 0
  rw [Nat.cast_zero,freq_zero S] at h0
  have h1 := harmonic_overlap hd hc hi hw S 1
  rw [Nat.cast_one] at h1
  have hp := hd.1
  rw [eq_div_iff (by positivity)]
  linear_combination 4*π*fringe_identity hd hw hz + h0 + 2*fringe δ*h1 + fringe δ*freq_one S

theorem weighted_compare (hd : Width δ) (hc : Continuous p) (hi : Integrable p)
    (hw : Integrable (fun x => noiseWeight δ x * p x^2)) (S : Slopes p d) :
    baseEnergy d + 1/δ*foldEnergy d ≤ 64*wEnergy δ p ∧
    wEnergy δ p ≤ 64*(baseEnergy d + 1/δ*foldEnergy d) := by
  have hp := hd.1
  have ha : 0 ≤ baseEnergy d :=
    intervalIntegral.integral_nonneg (by norm_num) (fun _ _ => sq_nonneg _)
  have hb : 0 ≤ foldEnergy d :=
    intervalIntegral.integral_nonneg (by norm_num) (fun _ _ => sq_nonneg _)
  have ht : 1 ≤ √(1+δ^2) := one_le_sqrt.mpr (by nlinarith)
  have ht' : √(1+δ^2) ≤ 2 := sqrt_le_iff.mpr ⟨by norm_num,by nlinarith [hd.2]⟩
  have hp' := pi_le_four
  have hlo : 1 ≤ 4*π*√(1+δ^2) := by nlinarith [two_le_pi]
  have hhi : 4*π*√(1+δ^2) ≤ 32 := by nlinarith [pi_pos]
  obtain ⟨hr,hr',hs,hs'⟩ := fringe_bounds hd
  have he : (4*π*√(1+δ^2))*wEnergy δ p = ((1-fringe δ)/δ)*baseEnergy d +
      fringe δ*(1/δ*foldEnergy d) := by
    rw [weighted_parseval hd hc hi hw S]
    field_simp
  have hl : 1 ≤ (1-fringe δ)/δ := (one_le_div hp).mpr hs
  have hu : (1-fringe δ)/δ ≤ 2 := (div_le_iff₀ hp).mpr hs'
  have hf : 0 ≤ 1/δ * foldEnergy d := by positivity
  have hn := wEnergy_nn δ p
  constructor
  · linarith only [he,mul_le_mul_of_nonneg_right hhi hn,
      mul_le_mul_of_nonneg_right hl ha,mul_le_mul_of_nonneg_right hr hf,ha]
  · linarith only [he,mul_le_mul_of_nonneg_right hlo hn,
      mul_le_mul_of_nonneg_right hu ha,mul_le_mul_of_nonneg_right hr'.le hf,ha,hf]

end Img.Proofs
