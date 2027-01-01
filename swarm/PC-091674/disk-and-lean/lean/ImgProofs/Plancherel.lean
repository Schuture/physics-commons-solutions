import ImgProofs.Triangle

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped FourierTransform InnerProductSpace

theorem parseval_integral {f : ℝ → ℂ} (hf : Continuous f) (hi : Integrable f)
    (ht : Integrable (𝓕 f)) :
    (∫ x, ‖f x‖^2) = ∫ x, ‖𝓕 f x‖^2 := by
  have he : (∫ ξ, ⟪𝓕 f ξ,𝓕 f ξ⟫_ℂ) = ∫ x, ⟪f x,𝓕⁻ (𝓕 f) x⟫_ℂ := by
    simpa only [flip_innerₗ] using! VectorFourier.integral_sesq_fourierIntegral_eq_neg_flip (innerSL ℂ)
      (L := innerₗ ℝ) continuous_fourierChar continuous_inner hi ht
  rw [hf.fourierInv_fourier_eq hi ht] at he
  simp only [inner_self_eq_norm_sq_to_K] at he
  apply Complex.ofReal_injective
  rw [← integral_complex_ofReal,← integral_complex_ofReal]
  simpa only [Complex.ofReal_pow] using! he.symm

end Img.Proofs
