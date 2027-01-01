import ImgProofs.L2Events

noncomputable section
namespace Img.Proofs
open MeasureTheory Set
open scoped InnerProductSpace Function
variable {m n : ℕ} {δ : ℝ}

theorem extend_weight {L : Set (Vec m) → PupilOp n} (hl : ∀ s, ‖L s‖ ≤ 2)
    (E : JointEstimate m n δ)
    (he : ∀ s, MeasurableSet s → ∀ v, opWeight (L s) (pupilEmbedding n v) = (E.effect v).real s)
    (x : PupilSpace n) :
    ∃ μ : Measure (Vec m), IsFiniteMeasure μ ∧
      ∀ s, MeasurableSet s → μ.real s = opWeight (L s) x := by
  have hp (s) (hs : MeasurableSet s) : 0 ≤ opWeight (L s) x := by
    refine (pupil_dense n).induction_on x (isClosed_le continuous_const (opWeight_cont _)) ?_
    intro v
    rw [he s hs]
    exact measureReal_nonneg
  let q (s : Set (Vec m)) (_ : MeasurableSet s) := ENNReal.ofReal (opWeight (L s) x)
  have h0 : q ∅ MeasurableSet.empty = 0 := by
    have hz : opWeight (L ∅) x = 0 := by
      refine (pupil_dense n).induction_on x (isClosed_eq (opWeight_cont _) continuous_const) ?_
      intro v
      rw [he _ MeasurableSet.empty,measureReal_empty]
    simp [q,hz]
  have hu ⦃s : ℕ → Set (Vec m)⦄ (hs : ∀ i, MeasurableSet (s i)) (hd : Pairwise (Disjoint on s)) :
      q (⋃ i, s i) (MeasurableSet.iUnion hs) = ∑' i, q (s i) (hs i) := by
    have h := sum_events hl E he hs hd x
    unfold q
    rw [← ENNReal.ofReal_tsum_of_nonneg (fun i => hp _ (hs i)) h.summable,h.tsum_eq]
  refine ⟨Measure.ofMeasurable q h0 hu,⟨?_⟩,fun s hs => ?_⟩
  · rw [Measure.ofMeasurable_apply _ MeasurableSet.univ]
    exact ENNReal.ofReal_lt_top
  rw [Measure.real,Measure.ofMeasurable_apply _ hs]
  exact ENNReal.toReal_ofReal (hp s hs)

theorem extend_joint (E : JointEstimate m n δ) :
    ∃ D : HilbertEstimate m n δ, D.law = E.law ∧
      ∀ v, D.weight (pupilVector v) = E.effect v := by
  obtain ⟨L,hl,hL⟩ := event_operators E
  have he := fun s hs => (hL s hs).2
  choose μ hm hv using extend_weight hl E he
  have hμ (v : Beam (ArrayPoint n)) : μ (pupilVector v) = E.effect v := by
    have := E.finite v
    ext s hs
    have ht := (hv (pupilEmbedding n v) s hs).trans (he s hs v)
    rw [embed_eq]
    have := hm (pupilEmbedding n v)
    simpa only [Measure.real,ENNReal.ofReal_toReal (measure_ne_top _ _)] using
      congrArg ENNReal.ofReal ht
  refine ⟨⟨μ,hm,fun x => ?_,fun s hs => ⟨_,(hL s hs).1,fun x => hv x s hs⟩,
    E.law,E.prob,fun a s hs => ?_⟩,rfl,hμ⟩
  · rw [hv _ _ MeasurableSet.univ]
    refine (pupil_dense n).induction_on x (isClosed_eq (opWeight_cont _) (by fun_prop)) ?_
    intro v
    rw [he _ MeasurableSet.univ,total_event]
  simp only [hμ]
  exact E.born a s hs

end Img.Proofs
