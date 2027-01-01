import ImgProofs.Program
import ImgProofs.Quantum

noncomputable section
namespace Img.Proofs
variable {P : Program} {Θ Λ : Type} {m n : ℕ} {δ C τ T z η : ℝ}
  {β : Θ → Vec m} {M : Λ → Model Θ}

theorem known_necessary (H : KnownInputs β M C T η) (hC : 1 ≤ C) (he : 0 < η)
    (ht : Tolerance τ) (hT : 0 < T) (h : robust β M τ n) :
    noisyLower C * T^2 ≤ η*n := by
  obtain ⟨E,he',hv,f,hf⟩ := h H.worstLaw
  have hl := (distinguish (target_separated ht H.gap) hv hf).trans_le (H.distance n E he' hv)
  exact (le_div_iff₀ (by positivity : 0 < T^2)).mp (root_test hC (by positivity) hl).le

theorem known_upper (H : KnownInputs β M C T η) (hm : 0 < m) (he : 0 < η)
    (hb : C/m ≤ τ^2/2) (hn : 0 < n) (hl : 8*C^2 * T^2 ≤ τ^2*(η*n)) :
    robust β M τ n := by
  intro l
  let A := H.bank l
  have ha := alloc_law hm A.pw A.pd
  have hv := mix_valid A.valid ha
  apply sufficient hv (H.access l) (allocated A.w A.offset (allocation A.w A.d) A.Y)
    (B := C/m) (V := 4/η * (C*T)^2) _ _ hn
  · rw [div_mul_eq_mul_div, div_le_iff₀ he]
    nlinarith only [hl, mul_le_mul_of_nonneg_right hb
      (mul_nonneg he.le (Nat.cast_nonneg (α := ℝ) n))]
  · intro a
    have hm' := funext (allocated_mean A.valid ha (alloc_pos hm A.pw A.pd) a A.w A.offset A.Y)
    rw [hm']
    exact A.bias a
  · intro a
    apply (allocated_variance hm A.pw A.pd A.valid a A.offset A.Y (H.moment l a)).trans
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (alloc_den_pos hm A.pw A.pd).le A.cost 2)
      (by positivity)

theorem known_noise (H : KnownInputs β M C (optimum P z) η) (h : ProgramBounds P m δ z C)
    (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (ht : Tolerance τ)
    (hC : 1 ≤ C) (he : 0 < η) (he' : η ≤ 1) (hb : C/m ≤ τ^2/2) :
    robust β M τ (knownCount β M τ) ∧ NoisyLaw (knownCount β M τ) P m δ z η C τ := by
  have hc : 0 < C := by linarith
  have hp := (program_bounds h hd hc).1
  have hT : 0 < optimum P z := pos_of_mul_pos_right (by linarith : 0 < C*optimum P z) hc.le
  exact noisy_counts _ h hm hd hz ht hC he he' (fun _ => known_necessary H hC he ht hT)
    (fun _ => known_upper H hm he hb)

end Img.Proofs
