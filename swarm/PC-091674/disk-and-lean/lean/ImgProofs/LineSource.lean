import ImgDefs.Line
import ImgProofs.Intensity
import ImgProofs.ExplicitLower
import ImgProofs.Objects
import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m : ℕ} {δ τ : ℝ}

theorem arc_integral (m : ℕ) (b : Bool) {f : ℝ → ℝ} (hf : Continuous f) :
    (∫ u, f u.val ∂arcMeasure m b) = arc m b f := by
  have he : Continuous cosinePoint := continuous_cos.subtype_mk _
  have hm := (tilt_cont m b).measurable.ennreal_ofReal
  rw [arcMeasure, integral_map (f:=fun u : Point => f u.val) he.aemeasurable
    (hf.comp continuous_subtype_val).aestronglyMeasurable,
    integral_withDensity_eq_integral_toReal_smul hm (ae_of_all _ fun _ => ENNReal.ofReal_lt_top),
    arc, intervalIntegral.integral_of_le pi_pos.le]
  simp only [ENNReal.toReal_ofReal (tilt_pos _ _ _).le, smul_eq_mul,cosinePoint]

theorem arc_prob (hm : 0 < m) (b : Bool) : IsProbabilityMeasure (arcMeasure m b) := by
  rw [isProbabilityMeasure_iff, ← ENNReal.toReal_eq_one_iff]
  have h := arc_integral m b (f:=fun _ => 1) continuous_const
  simpa [arc, tilt_mass hm, integral_const,Measure.real] using h

theorem hard_sources (hm : 0 < m) :
    ∃ a : Bool → Source, (∀ b, (a b).val = arcMeasure m b) ∧
    (∀ δ b, lineImage δ (a b) = slitImage m b δ) ∧
    ∃ j : Fin m, j.val + 1 = m ∧
      slitBeta m (a true) j - slitBeta m (a false) j = sep m := by
  let a : Bool → Source := fun b => ⟨arcMeasure m b,arc_prob hm b⟩
  let j : Fin m := ⟨m-1,by omega⟩
  have hj : j.val+1 = m := by unfold j; simp; omega
  refine ⟨a,fun _ => rfl,fun δ b => funext fun x => arc_integral m b (psf_cont δ x),
    j,hj,?_⟩
  have hc : Continuous (legCoord m) := continuous_const.mul (leg_cont m)
  unfold slitBeta
  rw [hj]
  change (∫ u, legCoord m u.val ∂arcMeasure m true) -
    (∫ u, legCoord m u.val ∂arcMeasure m false) = _
  rw [arc_integral m true hc, arc_integral m false hc, arc_separation]

theorem line_density (H : LineTransfer δ) (a : Source) : IsPDF (lineImage δ a) := by
  have := allObjects.prob a
  have he : (∫ x, lineImage δ a x) = 1 := by
    simpa [expectation,phaseWave,Mixtures.integral] using H a 0 (by norm_num) 1
  refine ⟨fun x => integral_nonneg (fun u => div_nonneg (sq_nonneg _) pi_pos.le),?_,he⟩
  by_contra hn
  rw [integral_undef hn] at he
  norm_num at he

end Img.Proofs
