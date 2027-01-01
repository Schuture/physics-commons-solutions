import ImgProofs.BandLimit

noncomputable section
namespace Img.Proofs
open Real MeasureTheory Filter
open scoped Topology ComplexConjugate
variable {δ l r : ℝ} {p : ℝ → ℝ} {x : ℕ → ℝ}

theorem read_square (w : ℂ) :
    readBand w ^ 2 + readBand (-conj w) ^ 2 = 2 * ‖w‖^2 := by
  simp only [Complex.sq_norm,Complex.normSq_apply,readBand,sub_apply,
    Complex.reCLM_apply,Complex.imCLM_apply,Complex.neg_re,Complex.neg_im,
    Complex.conj_re,Complex.conj_im]
  ring

theorem integral_read {d : ℝ → ℂ}
    (hi : IntervalIntegrable (fun z => readBand (d z)^2) volume l r)
    (hs : ∀ z, d (l+r-z) = -conj (d z)) :
    (∫ z in l..r, readBand (d z)^2) = ∫ z in l..r, ‖d z‖^2 := by
  let f := fun z => readBand (d z)^2
  have h₁ : IntervalIntegrable (fun z => f (l+r-z)) volume l r := by
    simpa only [add_sub_cancel_right,add_sub_cancel_left] using (hi.comp_sub_left (l+r)).symm
  have h₂ : (∫ z in l..r, f (l+r-z)) = ∫ z in l..r, f z := by
    rw [intervalIntegral.integral_comp_sub_left,add_sub_cancel_right,add_sub_cancel_left]
  have he : (∫ z in l..r, 2 * ‖d z‖^2) = (∫ z in l..r, f z) + ∫ z in l..r, f (l+r-z) := by
    rw [← intervalIntegral.integral_add hi h₁]
    apply intervalIntegral.integral_congr
    intro z _
    simp only [f,hs,read_square]
  rw [h₂,intervalIntegral.integral_const_mul] at he
  unfold f at he
  linarith

theorem gram_energy (S : BandSignal δ p x) :
    Tendsto (fun n => quad (aGram n δ) (truncBand x n)) atTop
      (𝓝 (baseEnergy (chosenD p) + 1/δ*foldEnergy (chosenD p))) := by
  have hl := half_series S patch_l (fun z hz => ⟨hz.2.ne,abs_lt.mpr ⟨hz.1,by linarith [hz.2]⟩⟩)
  have hr := half_series S patch_r (fun z hz => ⟨hz.1.ne',abs_lt.mpr ⟨by linarith [hz.1],hz.2⟩⟩)
  obtain ⟨i₁,h₁⟩ := series_energy hl (half_cont _) (by norm_num)
  obtain ⟨i₂,h₂⟩ := series_energy hr (half_cont _) (by norm_num)
  obtain ⟨i₃,h₃⟩ := series_energy (fold_series hl hr) fold_cont (by norm_num)
  have hd := integral_read (i₁.trans i₂) (fun z => by simpa using chosen_reflect S z)
  have hf := integral_read i₃ (fun z => by
    rw [zero_add,show 1-z= -(z-1) by ring,show -(z-1)-1= -z by ring,
      chosen_reflect S,chosen_reflect S,map_add]
    abel)
  have ht := (h₁.add h₂).add (h₃.const_mul (1/δ))
  rw [intervalIntegral.integral_add_adjacent_intervals i₁ i₂,hd,hf] at ht
  simp_rw [band_quad]
  exact ht

theorem pass_norm (hd : Width δ) (S : BandSignal δ p x) : passNorm δ p x := by
  exact ⟨_,gram_energy S,weighted_compare hd S.reg.cont S.reg.int (wEnergy_int hd S.reg)
    (band_slopes S)⟩

theorem passband_bounds (hd : Width δ) : PassbandBounds δ := by
  exact ⟨fun _ v => pass_norm hd (column_band hd v),fun _ a v => pass_norm hd (rest_band hd a v)⟩

end Img.Proofs
