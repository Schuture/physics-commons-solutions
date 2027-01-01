import ImgProofs.LegendreOrtho
import ImgProofs.PhysicalReceiver
import ImgProofs.Labels

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {m n : ℕ} {δ τ : ℝ}

/-- Pass from the absolutely continuous subclass to all slit sources. -/
theorem source_from_density (d : Density uniformSlit) :
    ∃ a : Source, ∀ f : ℝ → ℝ,
      allObjects.integral a f = ∫ u, d.f u * f u.val ∂uniformSlit := by
  let μ := uniformSlit.withDensity (fun u => ENNReal.ofReal (d.f u))
  have h (f : Point → ℝ) : (∫ u, f u ∂μ) = ∫ u, d.f u * f u ∂uniformSlit := by
    rw [integral_withDensity_eq_integral_toReal_smul₀ d.integrable.aemeasurable.ennreal_ofReal
      (ae_of_all _ fun _ => ENNReal.ofReal_lt_top)]
    simp only [ENNReal.toReal_ofReal (d.nonneg _),smul_eq_mul]
  have hp : IsProbabilityMeasure μ := by
    rw [isProbabilityMeasure_iff,← ENNReal.toReal_eq_one_iff]
    simpa [integral_const,Measure.real,d.mass] using h (fun _ => 1)
  exact ⟨⟨μ,hp⟩,fun _ => h _⟩

theorem slit_labels {E : Experiment Source} (H : BornSingle δ E) (h : Fintype.card E.X ≤ m)
    (n : ℕ) (est : (Fin n → E.X) → Vec m) :
    1 ≤ worst (slitBeta m) (repeatExp E n) est := by
  have := slit_probability
  obtain ⟨B,hB,he⟩ := H
  let L : Labels Point E.X :=
    { p := fun y u => B y (plane δ u.val) (plane δ u.val)
      meas := fun y => ((effect_continuous hB y).comp
        ((plane_continuous δ).comp continuous_subtype_val)).measurable
      valid := fun u => ⟨fun _ => hB.pos _ _, (hB.total _).trans (plane_energy _ _)⟩ }
  apply (minimum_labels L (slitFrame m) h n est).trans
  refine iSup_le fun d => ?_
  obtain ⟨a,ha⟩ := source_from_density d
  have hm : slitBeta m a = (slitFrame m).target d := by
    funext i
    exact ha _
  have hp : E.p a = (L.channel uniformSlit).p d := by
    funext y
    rw [he,ha]
  apply le_trans _ (le_iSup (fun u => ENNReal.ofReal (risk (tensor (E.p u) n) est
    (slitBeta m u))) a)
  rw [hm,hp]
  exact le_rfl

theorem slit_lower_labels {E : Experiment Source} (H : BornSingle δ E) (ht : Tolerance τ)
    (hs : succeeds (slitBeta m) (repeated E) τ n) : m+1 ≤ Fintype.card E.X := by
  by_contra! he
  obtain ⟨F,hf,_,g,hg⟩ := hs
  have eq : F = repeatExp E n := hf
  subst F
  have hh := (slit_labels H (show Fintype.card E.X ≤ m by omega) n g).trans hg
  have h1 : 1 ≤ τ^2 := by
    simpa only [ENNReal.toReal_one,ENNReal.toReal_ofReal (sq_nonneg _)] using (ENNReal.toReal_mono ENNReal.ofReal_ne_top hh)
  linarith [pow_le_pow_left₀ ht.1.le ht.2 2]

end Img.Proofs
