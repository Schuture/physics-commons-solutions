import ImgProofs.L2Effect

noncomputable section
namespace Img.Proofs
open MeasureTheory Set Filter
open scoped InnerProductSpace Function
variable {m n : ℕ} {δ : ℝ}

def opWeight (L : PupilOp n) (x : PupilSpace n) := (⟪L x,x⟫_ℂ).re

theorem opWeight_cont (L : PupilOp n) : Continuous (opWeight L) :=
  Complex.continuous_re.comp (L.continuous.inner (𝕜:=ℂ) continuous_id')

theorem opWeight_sub {L : PupilOp n} (h : ‖L‖ ≤ 2) (x y : PupilSpace n) :
    |opWeight L x - opWeight L y| ≤ 2*(‖x‖+‖y‖)*‖x-y‖ := by
  have ha (a b) : |(⟪L a,b⟫_ℂ).re| ≤ 2 * ‖a‖ * ‖b‖ :=
    (Complex.abs_re_le_norm _).trans ((norm_inner_le_norm (L a) b).trans
      (mul_le_mul_of_nonneg_right ((L.le_opNorm a).trans
        (mul_le_mul_of_nonneg_right h (norm_nonneg _))) (norm_nonneg _)))
  have he : opWeight L x - opWeight L y =
      (⟪L (x-y),x⟫_ℂ).re + (⟪L y,x-y⟫_ℂ).re := by
    simp only [opWeight,map_sub,inner_sub_left,inner_sub_right,Complex.sub_re]
    ring
  rw [he]
  exact (abs_add_le _ _).trans ((add_le_add (ha _ _) (ha _ _)).trans_eq (by ring))

theorem approx_events (L : Set (Vec m) → PupilOp n) (hl : ∀ s, ‖L s‖ ≤ 2)
    (x : PupilSpace n) {ε : ℝ} (he : 0 < ε) :
    ∃ v, ∀ s, |opWeight (L s) x - opWeight (L s) (pupilEmbedding n v)| < ε := by
  have hp : 0 < 2*(2*‖x‖+1) := by positivity
  obtain ⟨v,hv⟩ := (pupil_dense n).exists_dist_lt x (show 0 < min 1 (ε/(2*(2*‖x‖+1))) by positivity)
  rw [dist_eq_norm,lt_min_iff,lt_div_iff₀ hp] at hv
  have hb := norm_sub_norm_le (pupilEmbedding n v) x
  rw [norm_sub_rev] at hb
  refine ⟨v,fun s => (opWeight_sub (hl s) x _).trans_lt ?_⟩
  rw [mul_comm]
  exact (mul_le_mul_of_nonneg_left (by linarith only [hb,hv.1] : 2*(‖x‖+‖pupilEmbedding n v‖) ≤
    2*(2*‖x‖+1)) (norm_nonneg _)).trans_lt hv.2

theorem event_operators (E : JointEstimate m n δ) :
    ∃ L : Set (Vec m) → PupilOp n, (∀ s, ‖L s‖ ≤ 2) ∧
      ∀ s, MeasurableSet s → (L s).toLinearMap.IsSymmetric ∧
        ∀ v, opWeight (L s) (pupilEmbedding n v) = (E.effect v).real s := by
  classical
  have hh (s : Set (Vec m)) :
      ∃ A : PupilOp n, ‖A‖ ≤ 2 ∧ (MeasurableSet s → A.toLinearMap.IsSymmetric ∧
        ∀ v, opWeight A (pupilEmbedding n v) = (E.effect v).real s) := by
    by_cases hs : MeasurableSet s
    · obtain ⟨B,hB,hv⟩ := E.binary s hs
      obtain ⟨A,ha,hb,hc⟩ := extend_effect hB true
      exact ⟨A,hb,fun _ => ⟨ha,fun v => (hc v v).trans (hv v).1.symm⟩⟩
    exact ⟨0,by simp,fun h => (hs h).elim⟩
  choose L hL hv using hh
  exact ⟨L,hL,hv⟩

theorem total_event (E : JointEstimate m n δ) (v : Beam (ArrayPoint n)) :
    (E.effect v).real univ = ‖pupilEmbedding n v‖^2 := by
  obtain ⟨B,hB,hv⟩ := E.binary univ MeasurableSet.univ
  have h := hB.total v
  rw [Fintype.sum_bool,← (hv v).1,← (hv v).2,compl_univ,measureReal_empty,add_zero] at h
  exact h.trans (embed_norm v).symm

theorem sum_events {L : Set (Vec m) → PupilOp n} (hl : ∀ s, ‖L s‖ ≤ 2)
    (E : JointEstimate m n δ)
    (he : ∀ s, MeasurableSet s → ∀ v, opWeight (L s) (pupilEmbedding n v) = (E.effect v).real s)
    {s : ℕ → Set (Vec m)} (hm : ∀ i, MeasurableSet (s i))
    (hd : Pairwise (Disjoint on s)) (x : PupilSpace n) :
    HasSum (fun i => opWeight (L (s i)) x) (opWeight (L (⋃ i, s i)) x) := by
  have hf (t : Finset ℕ) (x : PupilSpace n) :
      ∑ i ∈ t, opWeight (L (s i)) x = opWeight (L (⋃ i ∈ t, s i)) x := by
    refine (pupil_dense n).induction_on x ?_ fun v => ?_
    · exact isClosed_eq (continuous_finsetSum _ (fun i _ => opWeight_cont _)) (opWeight_cont _)
    have := E.finite v
    simp only [fun i => he _ (hm i) v,he _ (t.measurableSet_biUnion fun i _ => hm i) v]
    exact (measureReal_biUnion_finset (fun _ _ _ _ hh => hd hh) (fun i _ => hm i)).symm
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨v,hv⟩ := approx_events L hl x (show 0 < ε/3 by positivity)
  have := E.finite v
  have ht : HasSum (fun i => opWeight (L (s i)) (pupilEmbedding n v))
      (opWeight (L (⋃ i, s i)) (pupilEmbedding n v)) := by
    simp only [fun i => he _ (hm i) v,he _ (MeasurableSet.iUnion hm) v,Measure.real,
      measure_iUnion hd hm,ENNReal.tsum_toReal_eq (fun i => measure_ne_top _ _)]
    exact ENNReal.hasSum_toReal (by rw [← measure_iUnion hd hm]; exact measure_ne_top _ _)
  filter_upwards [Metric.tendsto_nhds.mp ht (ε/3) (by positivity)] with t h
  rw [Real.dist_eq,hf] at h ⊢
  rw [abs_lt] at h
  have hu := abs_lt.mp (hv (⋃ i ∈ t, s i))
  have hz := abs_lt.mp (hv (⋃ i, s i))
  exact abs_lt.mpr (by constructor <;> linarith only [h,hu,hz])

end Img.Proofs
