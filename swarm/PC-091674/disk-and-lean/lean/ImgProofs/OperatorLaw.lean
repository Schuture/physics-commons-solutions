import ImgDefs.Readout
import ImgProofs.L2Counts

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {X : Type} [MeasurableSpace X] {n m : ℕ} {δ : ℝ}

theorem outcome_cont (R : OperatorMeasurement n X) (δ : ℝ) {s : Set X} (hs : MeasurableSet s) :
    Continuous (fun u => (R.weight (pupilVector (tensorPlane δ u))).real s) := by
  obtain ⟨L,_,he⟩ := R.operator s hs
  have := copies_probability n slit_probability
  simp only [he,embed_eq]
  exact (opWeight_cont L).comp
    ((ContinuousMap.toLp 2 (copies uniformSlit n) ℂ (E:=ℂ)).continuous.comp (tensorPlane_continuous δ n))

theorem outcome_meas (R : OperatorMeasurement n X) (δ : ℝ) :
    Measurable (fun u => R.weight (pupilVector (tensorPlane δ u))) := by
  apply Measure.measurable_of_measurable_coe
  intro s hs
  have hm := (outcome_cont R δ hs).measurable.ennreal_ofReal
  have hi (x) : R.weight x s ≠ ⊤ := by have := R.finite x; exact measure_ne_top _ _
  simpa only [Measure.real,ENNReal.ofReal_toReal (hi _)] using! hm

theorem observation_event (R : OperatorMeasurement n X) (δ : ℝ) (a : Source)
    {s : Set X} (hs : MeasurableSet s) :
    (observation R δ a).real s =
      ∫ u, (R.weight (pupilVector (tensorPlane δ u))).real s ∂copies a.val n := by
  rw [observation,Measure.real,Measure.bind_apply hs (outcome_meas R δ).aemeasurable,
    integral_eq_lintegral_of_nonneg_ae (ae_of_all _ fun _ => measureReal_nonneg)
      (outcome_cont R δ hs).aestronglyMeasurable]
  have hi (x) : R.weight x s ≠ ⊤ := by have := R.finite x; exact measure_ne_top _ _
  simp only [Measure.real,ENNReal.ofReal_toReal (hi _)]

theorem observation_prob (R : OperatorMeasurement n X) (δ : ℝ) (a : Source) :
    IsProbabilityMeasure (observation R δ a) := by
  have := copies_probability n a.property
  rw [isProbabilityMeasure_iff,← ENNReal.toReal_eq_one_iff]
  change (observation R δ a).real Set.univ = 1
  rw [observation_event R δ a MeasurableSet.univ]
  simp only [R.total,embed_eq,embed_norm,tensor_mass,integral_const,probReal_univ,one_smul]

theorem measure_estimate (R : OperatorMeasurement n X) (δ : ℝ) {g : X → Vec m} (hg : Measurable g) :
    ∃ D : HilbertEstimate m n δ, ∀ a, D.law a = (observation R δ a).map g := by
  refine ⟨⟨fun v => (R.weight v).map g,fun v => ?_,fun v => ?_,?_,
    fun a => (observation R δ a).map g,fun a =>
      (Measure.isProbabilityMeasure_map_iff hg.aemeasurable).mpr (observation_prob R δ a),?_⟩,fun _ => rfl⟩
  · have := R.finite v
    infer_instance
  · rw [Measure.real,Measure.map_apply hg MeasurableSet.univ,Set.preimage_univ]
    exact R.total v
  · intro s hs
    obtain ⟨L,hL,he⟩ := R.operator _ (hg hs)
    refine ⟨L,hL,fun x => ?_⟩
    rw [Measure.real,Measure.map_apply hg hs]
    exact he x
  intro a s hs
  simp only [Measure.real,Measure.map_apply hg hs]
  exact observation_event _ _ _ (hg hs)

theorem read_estimate (D : HilbertEstimate m n δ) :
    ∃ R : OperatorMeasurement n (Vec m), ∀ a, observation R δ a = D.law a := by
  let R : OperatorMeasurement n (Vec m) := ⟨D.weight,D.finite,D.total,D.operator⟩
  refine ⟨R,fun a => ?_⟩
  have := D.prob a
  have := observation_prob R δ a
  ext s hs
  have he : (observation R δ a).real s = (D.law a).real s :=
    (observation_event _ _ _ hs).trans (D.born a s hs).symm
  simpa only [Measure.real,ENNReal.ofReal_toReal (measure_ne_top _ _)] using
    congrArg ENNReal.ofReal he

end Img.Proofs
