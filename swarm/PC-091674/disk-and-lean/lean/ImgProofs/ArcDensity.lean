import ImgDefs.Joint
import ImgDefs.Weighted
import Mathlib.MeasureTheory.Function.JacobianOneDim
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

/-! The hard pairs are densities even with respect to the uniform reference. -/
noncomputable section
namespace Img.Proofs
open MeasureTheory Real Set

theorem cosine_meas : Measurable cosinePoint :=
  (continuous_cos.subtype_mk _).measurable

theorem cosine_ac :
    (volume.restrict (Ioc (0:ℝ) π)).map cosinePoint ≪ uniformSlit := by
  apply Measure.AbsolutelyContinuous.mk
  intro s hs h
  have hm : Measurable clipPoint := continuous_projIcc.measurable
  rw [uniformSlit,Measure.map_apply hm hs,Measure.smul_apply,smul_eq_mul,
    mul_eq_zero,or_iff_right (by simp),Measure.restrict_apply' measurableSet_Ioc] at h
  rw [Measure.map_apply cosine_meas hs,← Measure.restrict_congr_set Ioo_ae_eq_Ioc,
    Measure.restrict_apply' measurableSet_Ioo]
  let t := (cosinePoint ⁻¹' s) ∩ Ioo (0:ℝ) π
  have ht : MeasurableSet t := (cosine_meas hs).inter measurableSet_Ioo
  have hf : AntitoneOn cos t := strictAntiOn_cos.antitoneOn.mono
    (fun _ hz => Ioo_subset_Icc_self hz.2)
  have hz : volume (cos '' t) = 0 := by
    refine measure_mono_null ?_ h
    rintro _ ⟨x,hx,rfl⟩
    have h₁ : cos π < cos x := cos_lt_cos_of_nonneg_of_le_pi hx.2.1.le le_rfl hx.2.2
    rw [cos_pi] at h₁
    refine ⟨?_,h₁,cos_le_one x⟩
    rw [mem_preimage,clipPoint,projIcc_of_mem _ ⟨h₁.le,cos_le_one x⟩]
    exact hx.1
  have hi := lintegral_deriv_eq_volume_image_of_antitoneOn ht
    (fun x _ => (hasDerivAt_cos x).hasDerivWithinAt) hf
  simp only [hz,neg_neg] at hi
  have he := (lintegral_eq_zero_iff (by fun_prop : Measurable fun x => ENNReal.ofReal (sin x))).mp hi
  have he' : ∀ᵐ x ∂volume, x ∉ t := by
    filter_upwards [(ae_restrict_iff' ht).mp he] with x hx hx'
    exact (ENNReal.ofReal_pos.mpr (sin_pos_of_mem_Ioo hx'.2)).ne' (hx hx')
  simpa [ae_iff] using he'

theorem arc_measure_ac (m : ℕ) (b : Bool) : arcMeasure m b ≪ uniformSlit := by
  exact ((withDensity_absolutelyContinuous _ _).map cosine_meas).trans cosine_ac

theorem arcsine_ac : arcsine ≪ uniformSlit := by
  exact (Measure.smul_absolutelyContinuous.map cosine_meas).trans cosine_ac

theorem tilted_ac (h : ℝ → ℝ) (b : Bool) : tiltedArc h b ≪ uniformSlit := by
  exact (withDensity_absolutelyContinuous _ _).trans arcsine_ac

end Img.Proofs
