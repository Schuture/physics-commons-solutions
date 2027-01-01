import ImgProofs.NoiseWindow
import ImgProofs.LogLaws

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ η z τ : ℝ} {p : NoiseKind}

theorem noise_precision (ht : Tolerance τ) :
    ∃ K : ℝ, 1 ≤ K ∧ ∃ M : ℕ, ∀ m ≥ M, ∀ p δ η z, Operating p δ η z →
      0 < detected p m δ η z τ ∧
      |log (detected p m δ η z τ) - log (excess m δ z) - leading m δ| ≤ K * logScale m δ := by
  obtain ⟨N,hN⟩ := bias_cutoff (10^81) ht.1
  obtain ⟨J,hJ⟩ := log_eventually 2
  let c := (10:ℝ)^120
  let C := 4*10^40*noisyUpper (10^81) τ
  have hc : 1 ≤ c := by norm_num [c]
  have hc' : 0 < c := zero_lt_one.trans_le hc
  have hC : 0 < C := by have := ht.1; unfold C noisyUpper; positivity
  refine ⟨8+log c+|log C|,by linarith [log_nonneg hc,abs_nonneg (log C)],max N J,?_⟩
  intro m hm p δ η z h
  have hd := h.1
  obtain ⟨hp,hb⟩ := hN m (by omega)
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hp
  have hl := (hJ m (by omega) δ hd).2
  have hq := q_pos hd m
  have hr : 0 < qRate δ m := by unfold qRate; positivity
  have he := excess_pos m δ z
  obtain ⟨hx,ha⟩ := log_between (by positivity : 0 < 1/(c*(m:ℝ)^2)) hC (mul_pos hr he)
    (noise_window hp h ht hb)
  rw [one_div,log_inv,abs_neg,abs_of_nonneg (log_nonneg (one_le_mul_of_one_le_of_one_le hc
    (one_le_pow₀ hm'))),log_mul hc'.ne' (by positivity),log_pow (m:ℝ),
    log_mul hr.ne' he.ne'] at ha
  push_cast at ha
  have hf := log_q_rate hd hp hl
  have h1 := log_width hd (by positivity : (0:ℝ) < m)
  have h2 := mul_le_mul_of_nonneg_left (show 1 ≤ logScale m δ by linarith)
    (add_nonneg (log_nonneg hc) (abs_nonneg (log C)))
  rw [abs_le] at ha hf
  exact ⟨hx,abs_le.mpr (by constructor <;> linarith only [ha,hf,h1,h2])⟩

theorem floor_precision : PreciseLog (fun m δ => 1 / scale δ (m/2)^2) 1 := by
  obtain ⟨J,hJ⟩ := log_eventually 2
  refine ⟨8,by norm_num,J+2,?_⟩
  intro m hm δ hd
  let t := 2*(m/2)
  have ht : 0 < t := by unfold t; omega
  have ht' : J ≤ t := by unfold t; omega
  have ht1 : (t:ℝ) ≤ m := Nat.cast_le.mpr (by unfold t; omega)
  have ht2 : (m:ℝ) ≤ t+1 := by exact_mod_cast (show m ≤ t+1 by unfold t; omega)
  have ht3 : (0:ℝ) < t := by positivity
  have hl := (hJ t ht' δ hd).2
  have hm' := log_mono hd ht3 ht1
  have he : 1 / scale δ (m/2)^2 = qRate δ t := by
    rw [qRate,qScale,show halfUp t = m/2 by unfold t halfUp; omega]
  have hb := log_q_rate hd ht hl
  have hf := leading_step hd ht3 ht1
  have hc := mul_le_mul_of_nonneg_right (show (m:ℝ)-t ≤ 1 by linarith)
    (show 0 ≤ logScale m δ + 1 by linarith)
  have hu := mul_nonneg (sub_nonneg.mpr ht1) (show 0 ≤ logScale m δ - 1 by linarith)
  have hx := scale_pos hd.1 (m/2)
  refine ⟨by positivity,?_⟩
  dsimp only
  rw [he,one_mul,abs_le]
  rw [abs_le] at hb
  constructor <;> linarith only [hb,hl,hm',hc,hu,hf]

end Img.Proofs
