import ImgProofs.OperatorLabels

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped Classical InnerProductSpace
variable {m n : ℕ} {δ τ : ℝ} {Y X : Type} [Fintype Y] [MeasurableSpace X]

theorem operator_finite {B : Effects (ArrayPoint n) Y} (h : POVM (copies uniformSlit n) B)
    (g : Y → X) : ∃ R : OperatorMeasurement n X, ∀ v s, MeasurableSet s →
      (R.weight (pupilVector v)).real s = ∑ y, B y v v * (if g y ∈ s then 1 else 0) := by
  choose L hl _ he using extend_effect h
  have hp (x : PupilSpace n) (y) : 0 ≤ opWeight (L y) x := by
    refine (pupil_dense n).induction_on x (isClosed_le continuous_const (opWeight_cont _)) ?_
    intro v
    rw [opWeight,he]
    exact h.pos _ _
  have hu (x : PupilSpace n) : ∑ y, opWeight (L y) x = ‖x‖^2 := by
    refine (pupil_dense n).induction_on x (isClosed_eq (continuous_finsetSum _
      fun y _ => opWeight_cont _) (by fun_prop)) ?_
    intro v
    simp only [opWeight,he,h.total,embed_norm]
  let μ (x : PupilSpace n) := ∑ y, ENNReal.ofReal (opWeight (L y) x) • Measure.dirac (g y)
  have hi (x : PupilSpace n) (y) : IsFiniteMeasure
      (ENNReal.ofReal (opWeight (L y) x) • Measure.dirac (g y)) :=
    Measure.smul_finite _ ENNReal.ofReal_ne_top
  have hm (x : PupilSpace n) {s : Set X} (hs : MeasurableSet s) :
      (μ x).real s = ∑ y, opWeight (L y) x * (if g y ∈ s then 1 else 0) := by
    unfold μ
    rw [Measure.real,Measure.finsetSum_apply,ENNReal.toReal_sum (fun y _ => measure_ne_top _ _)]
    refine Finset.sum_congr rfl fun y _ => ?_
    rw [Measure.smul_apply,smul_eq_mul,ENNReal.toReal_mul,ENNReal.toReal_ofReal (hp x y),
      Measure.dirac_apply' _ hs]
    by_cases ht : g y ∈ s <;> simp [ht]
  refine ⟨⟨μ,fun x => by unfold μ; infer_instance,fun x => ?_,fun s hs => ?_⟩,fun v s hs => ?_⟩
  · simp only [hm x MeasurableSet.univ,Set.mem_univ,ite_true,mul_one,hu]
  · let S := Finset.univ.filter fun y => g y ∈ s
    refine ⟨∑ y ∈ S, L y,?_,fun x => ?_⟩
    · intro x w
      change ⟪(∑ y ∈ S, L y) x,w⟫_ℂ = ⟪x,(∑ y ∈ S, L y) w⟫_ℂ
      simp only [sum_apply,sum_inner,inner_sum]
      exact Finset.sum_congr rfl fun y _ => hl y _ _
    rw [hm x hs]
    simp only [sum_apply,sum_inner,Complex.re_sum]
    simp only [S,Finset.sum_filter,
      mul_ite,mul_zero,mul_one,opWeight]
  change (μ (pupilVector v)).real s = _
  simp only [embed_eq,hm _ hs,opWeight,he]

theorem operator_single {F : Experiment Source} [MeasurableSpace F.X] [MeasurableSingletonClass F.X]
    (hd : Width δ) (h : BornSingle δ F) :
    ∃ R : OperatorMeasurement 1 F.X, ∀ a y, (observation R δ a).real {y} = F.p a y := by
  obtain ⟨B,hB,he⟩ := joint_repeat hd h 1
  change Effects (ArrayPoint 1) (Fin 1 → F.X) at B
  obtain ⟨R,hR⟩ := operator_finite hB (fun x : Fin 1 → F.X => x 0)
  refine ⟨R,fun a y => ?_⟩
  have ht (v) : (R.weight (pupilVector v)).real {y} = B (fun _ => y) v v := by
    rw [hR _ _ (measurableSet_singleton y)]
    erw [sum_cons (X:=F.X) 0]
    simp only [Fin.cons_zero,Set.mem_singleton_iff,Fintype.sum_unique,mul_ite,mul_one,mul_zero,
      Finset.sum_ite_eq',Finset.mem_univ,ite_true]
    rw [show Fin.cons (α:=fun _ : Fin 1 => F.X) y default = fun _ => y from
      funext fun i => by rw [show i = 0 by omega,Fin.cons_zero]]
  rw [observation_event _ _ _ (measurableSet_singleton y)]
  simp only [ht]
  apply (he a (fun _ => y)).symm.trans
  change (∏ _ : Fin 1, F.p a y) = F.p a y
  simp

end Img.Proofs
