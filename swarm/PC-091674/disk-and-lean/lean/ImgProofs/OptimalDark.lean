import ImgProofs.DarkScale
import ImgProofs.DarkScore
import ImgProofs.OptimalBank
import ImgProofs.CutoffLaw

noncomputable section
namespace Img.Proofs
open Real
variable {m n : ℕ} {δ z η τ : ℝ} {a b : Source} {D : DualContrast m δ z}

theorem detector_distance (hm : 0 < m) (hd : Width δ) (hz : 0 < z) (hz' : z ≤ 1)
    (P : DetectorPair D a b) : SingleDark δ z (10^43 / slitT m δ z^2) a b := by
  intro F H
  obtain ⟨g,V,hg,hv,hδ,hv',hv2,hvg⟩ := dark_score (single_valid H a) (single_valid H b) hz
  obtain ⟨B,hB,hF⟩ := H
  obtain ⟨K,hK,h1,h2,h3⟩ := score_compression hB g (6*m) hz hv hvg
  have ht := slitT_pos hm hd z
  obtain ⟨he,he'⟩ := loss_price hm hd hz'
  apply hδ.trans
  rw [le_div_iff₀ (by positivity)]
  apply dark_numeric ht he he' (R:=modeRead K δ D.h)
  · have ha := score_fidelity hd hB g hg K h2 a
    have hb := score_fidelity hd hB g hg K h2 b
    rw [fieldScore_mean hB g a (hF a)] at ha
    rw [fieldScore_mean hB g b (hF b)] at hb
    linarith only [(abs_le.mp ha).2,(abs_le.mp hb).1,hv',P.contrast K]
  have hp := compressed_power hd P hB g hg K h3
  rw [fieldScore_mean hB _ a (hF a)] at hp
  have h4 := mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (show 0 ≤ opNorm (parityPart m K) from norm_nonneg _) (part_op K m) 2) hz.le
  have hh : (slitT m δ z * modeRead (parityPart m K) δ D.h)^2 ≤ _ :=
    D.domination _ (part_symmetric hK _) (part_parity _ _)
  rw [part_contrast hd] at hh
  linarith only [hh,hp,h4,h1,hv2]

theorem detector_unit_range (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 < z) (hz' : z ≤ 1) :
    ∃ a b : Source, (7/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b) ∧
      ∀ F : Experiment Source, BornSingle δ F →
        darkDistance (F.p a) (F.p b) z ≤ 10^43 / optimum (slitProgram m δ) z^2 := by
  obtain ⟨D,a,b,P⟩ := detector_pair hm hd hz
  have hp : 0 < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  exact ⟨a,b,P.gap,detector_distance hp hd hz hz' P⟩

theorem detector_converse (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 < z) :
    ∃ a b : Source, (7/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b) ∧
      ∀ F : Experiment Source, BornSingle δ F →
        darkDistance (F.p a) (F.p b) z ≤ 10^44 / optimum (slitProgram m δ) z^2 := by
  have hp : 0 < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  have ht := slitT_pos hp hd z
  rcases le_total z 1 with h|h
  · obtain ⟨a,b,hg,hF⟩ := detector_unit_range hm hd hz h
    exact ⟨a,b,hg,fun F H => (hF F H).trans
      (div_le_div_of_nonneg_right (by norm_num) (sq_nonneg _))⟩
  obtain ⟨a,b,hg,hF⟩ := detector_unit_range hm hd zero_lt_one le_rfl
  refine ⟨a,b,hg,fun F H => ?_⟩
  have h1 := slitT_pos hp hd 1
  have he := scale_dark_distance (single_valid H a) (single_valid H b) h
  have hb := (le_div_iff₀ (sq_pos_of_pos h1)).mp (hF F H)
  rw [le_div_iff₀ (sq_pos_of_pos ht)]
  apply (mul_le_mul_of_nonneg_left (scale_program hp hd h)
    (show 0 ≤ darkDistance (F.p a) (F.p b) z from Finset.sum_nonneg (fun _ _ => sq_nonneg _))).trans
  linarith only [mul_le_mul_of_nonneg_right he (sq_nonneg (slitT m δ 1)),hb]

theorem optimal_dark_lower (hm : (10:ℝ)^33 ≤ m) (hd : Width δ)
    (ht : Tolerance τ) (hz : 0 ≤ z)
    (h : countSuccess (slitBeta m) (protocolModel δ η z) τ n) :
    1/10^80 * optimum (slitProgram m δ) z ^ 2 ≤ η*n := by
  have hp : 0 < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  have ht' := slitT_pos hp hd z
  rcases hz.eq_or_lt with he|he
  · subst z
    have hl := protocol_floor hp hd ht le_rfl h
    have hu := ((cutoff_program hp hd le_rfl (sq_nonneg _)).2.2)
    rw [noiseRate,penalty,zero_div,add_zero,mul_one] at hu
    apply le_trans _ hl.le
    apply (mul_le_mul_of_nonneg_left hu (by norm_num : (0:ℝ) ≤ 1/10^80)).trans
    rw [← mul_assoc]
    exact mul_le_mul_of_nonneg_right (by norm_num [purCost,balanceCost]) (by unfold qRate; positivity)
  obtain ⟨a,b,hg,hF⟩ := detector_converse hm hd he
  have hs : SingleDark δ z (10^44 / slitT m δ z^2) a b := hF
  have hl := schedule_necessary_dist he.le (by positivity) hs
    (lt_of_le_of_lt (by nlinarith : 8*τ^2 ≤ 16*τ^2) (target_separated ht hg)) h
  rw [div_mul_eq_mul_div,lt_div_iff₀ (by positivity)] at hl
  change _ * slitT m δ z ^ 2 ≤ _
  linarith only [hl,sq_nonneg (slitT m δ z)]

theorem dark_program (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^80/m ≤ τ^2/2) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ (protocolCount m δ η z τ) ∧
    Between (1/10^80) (noisyUpper (10^80) τ) (η*protocolCount m δ η z τ)
      (optimum (slitProgram m δ) z ^ 2) := by
  obtain ⟨hs,hu⟩ := optimal_dark_upper hm hd ht hz he he' hb
  have hτ := pow_le_pow_left₀ ht.1.le ht.2 2
  have hh : (10:ℝ)^33 ≤ m := by
    rw [div_le_iff₀ (by positivity)] at hb
    linarith only [hb,mul_le_mul_of_nonneg_right hτ (Nat.cast_nonneg (α:=ℝ) m)]
  exact ⟨hs,optimal_dark_lower hh hd ht hz hs,hu⟩

end Img.Proofs
