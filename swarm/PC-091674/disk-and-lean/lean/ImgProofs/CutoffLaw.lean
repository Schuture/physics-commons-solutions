import ImgProofs.ProgramSandwich

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z η τ : ℝ}

theorem cutoff_program (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (hl : z ≤ scale δ (m/2)^2) :
    Between (1/(2*balanceCost)) (2*balanceCost) (optimum (slitProgram m δ) z)
      (programScale δ z m) ∧
    Between (1/(2*balanceCost^2)) (4*balanceCost^2) (optimum (slitProgram m δ) z^2)
      (noiseRate δ z m) := by
  obtain ⟨ha,hb,hc,he⟩ := cutoff_scale hd hm hz hl
  obtain ⟨hf,hg⟩ := program_sandwich hm hd z
  have hq := q_pos hd m
  have hp := balance_pos
  have hi := hg.trans (mul_le_mul_of_nonneg_left (small_balance hd hl) hp.le)
  have hu : 0 < optimum (slitProgram m δ) z :=
    pos_of_mul_pos_right (lt_of_lt_of_le (by positivity) hf) hp.le
  have hl' : qRate δ m ≤ (balanceCost * optimum (slitProgram m δ) z)^2 := by
    simpa only [div_pow,one_pow,qRate] using pow_le_pow_left₀ (by positivity) hf 2
  rw [mul_pow] at hl'
  refine ⟨⟨?_,?_⟩,?_,?_⟩
  · rw [div_mul_eq_mul_div,div_le_iff₀ (by positivity)]
    rw [show 2/qScale δ m = 2*(1/qScale δ m) by ring] at he
    linarith
  · rw [show 2/qScale δ m = 2*(1/qScale δ m) by ring] at hi
    linarith only [hi,mul_le_mul_of_nonneg_left hc hp.le]
  · rw [div_mul_eq_mul_div,div_le_iff₀ (by positivity)]
    linarith only [hb,hl']
  · apply (pow_le_pow_left₀ hu.le hi 2).trans
    rw [show (balanceCost * (2/qScale δ m))^2 = 4*balanceCost^2*qRate δ m by unfold qRate; ring]
    exact mul_le_mul_of_nonneg_left ha (by positivity)

theorem dark_cutoff (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (hz : 0 ≤ z) (hl : z ≤ scale δ (m/2)^2)
    (he : 0 < η) (he' : η ≤ 1) (hb : balanceCost/m ≤ τ^2/2) :
    NoisyLaw (protocolCount m δ η z τ) (slitProgram m δ) m δ z η (10^50) τ := by
  obtain ⟨h1,h2⟩ := dark_small hm hd ht hz hl he he' hb
  obtain ⟨⟨hp,hq⟩,⟨hs,hu⟩⟩ := cutoff_program hm hd hz hl
  obtain ⟨hr,hv,hp',_⟩ := cutoff_scale hd hm hz hl
  have hn : 0 ≤ noiseRate δ z m := le_trans (by unfold qRate; positivity) hr
  have ht' := ht.1
  have hh : 0 ≤ programScale δ z m := le_trans (one_div_nonneg.mpr (q_pos hd m).le) hp'
  have hlo : 1/(8*purCost 64)*noiseRate δ z m ≤ η*protocolCount m δ η z τ := by
    exact le_trans (mul_le_mul_of_nonneg_left hv
      (by unfold purCost; positivity : 0 ≤ 1/(8*purCost 64))) (le_trans (le_of_eq (by ring)) h1)
  have hhi := h2.trans (mul_le_mul_of_nonneg_left hr
    (by unfold noisyUpper; positivity : 0 ≤ 4*noisyUpper balanceCost τ))
  have hbig : 4*noisyUpper balanceCost τ ≤ noisyUpper (10^50) τ * (1/(2*balanceCost^2)) := by
    unfold noisyUpper balanceCost
    field_simp
    nlinarith [sq_nonneg τ]
  refine ⟨⟨?_,?_⟩,⟨?_,?_⟩,?_,?_⟩
  · apply (mul_le_mul_of_nonneg_left hu (by unfold noisyLower; positivity :
      (0:ℝ) ≤ noisyLower (10^50))).trans
    rw [← mul_assoc]
    exact le_trans (mul_le_mul_of_nonneg_right (by norm_num [balanceCost,noisyLower,purCost]) hn) hlo
  · apply hhi.trans
    apply le_trans _ (mul_le_mul_of_nonneg_left hs (by unfold noisyUpper; positivity))
    rw [← mul_assoc]
    exact mul_le_mul_of_nonneg_right hbig hn
  · exact le_trans (mul_le_mul_of_nonneg_right (by norm_num [balanceCost]) hh) hp
  · exact hq.trans (mul_le_mul_of_nonneg_right (by norm_num [balanceCost]) hh)
  · exact le_trans (mul_le_mul_of_nonneg_right (by norm_num [noisyLower,purCost]) hn) hlo
  · apply hhi.trans
    apply mul_le_mul_of_nonneg_right _ hn
    exact hbig.trans (mul_le_mul_of_nonneg_left (by norm_num [balanceCost])
      (by unfold noisyUpper; positivity))

end Img.Proofs
