import ImgProofs.OptimalDark

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ τ z η C : ℝ}

theorem dark_law (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^80/m ≤ τ^2/2)
    (hc : 10^80 ≤ C) (B : BandDesign m δ z C) :
    NoisyLaw (protocolCount m δ η z τ) (slitProgram m δ) m δ z η C τ := by
  have hC : 0 < C := by linarith
  have hh : shotConstant ≤ C := shot_comparison.trans (by unfold balanceCost; linarith)
  have h := slit_bounds hm hd hh B
  have ha := (program_bounds h hd hC).2
  have hr := program_rate h hd hC hm hz
  obtain ⟨_,hl,hu⟩ := dark_program hm hd ht hz he he' hb
  let T := optimum (slitProgram m δ) z
  let y := η * protocolCount m δ η z τ
  have h1 : noisyLower C * T^2 ≤ y := by
    apply le_trans _ hl
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
    apply one_div_le_one_div_of_le (by positivity)
    nlinarith only [hc,pow_le_pow_left₀ (by norm_num) hc 2]
  have h2 : y ≤ noisyUpper C τ*T^2 := by
    apply hu.trans
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
    have hh' := pow_le_pow_left₀ (by norm_num) hc 2
    exact add_le_add (div_le_div_of_nonneg_right
      (mul_le_mul_of_nonneg_left hh' (by norm_num)) (sq_nonneg _)) hh'
  refine ⟨⟨h1,h2⟩,ha,?_,?_⟩
  · apply le_trans _ h1
    exact le_trans (le_of_eq (by ring : _ =
      noisyLower C * (1/(16*C^2)*noiseRate δ z m)))
      (mul_le_mul_of_nonneg_left hr.1 (by unfold noisyLower; positivity))
  exact h2.trans ((mul_le_mul_of_nonneg_left hr.2
    (by unfold noisyUpper; positivity : 0 ≤ noisyUpper C τ)).trans_eq (by ring))

end Img.Proofs
