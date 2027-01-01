import ImgDefs.FullModel
import ImgProofs.JointLower

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {m n : ℕ} {δ τ : ℝ} {A : Set Source}

def eventExp (E : JointEstimate m n δ) (s : Set (Vec m)) : Experiment Source :=
  ⟨Bool,fun a b => if b then (E.law a).real s else (E.law a).real sᶜ⟩

theorem event_joint (E : JointEstimate m n δ) (s : Set (Vec m)) (hs : MeasurableSet s) :
    BornJoint δ n (eventExp E s) := by
  obtain ⟨B,hB,h⟩ := E.binary s hs
  refine ⟨B,hB,fun a b => ?_⟩
  change Bool at b
  cases b
  · change (E.law a).real sᶜ = _
    rw [E.born a _ hs.compl]
    exact integral_congr_ae (ae_of_all _ fun _ => (h _).2)
  · change (E.law a).real s = _
    rw [E.born a _ hs]
    exact integral_congr_ae (ae_of_all _ fun _ => (h _).1)

theorem error_cost {μ : Measure (Vec m)} [IsFiniteMeasure μ] {s : Set (Vec m)}
    (hs : MeasurableSet s) {a : Vec m} {c : ℝ}
    (hi : Integrable (fun z => sqDist z a) μ) (h : ∀ z ∈ s, c ≤ sqDist z a) :
    μ.real s * c ≤ ∫ z, sqDist z a ∂μ := by
  have hh : Integrable (s.indicator fun _ => c) μ := (integrable_const _).indicator hs
  rw [← smul_eq_mul,← setIntegral_const,← integral_indicator hs]
  refine integral_mono hh hi (fun z => ?_)
  by_cases hz : z ∈ s
  · rw [Set.indicator_of_mem hz]
    exact h z hz
  rw [Set.indicator_of_notMem hz]
  exact sqDist_nn _ _

theorem event_tv (E : JointEstimate m n δ) {a b : Source}
    (ha : Integrable (fun z => sqDist z (slitBeta m a)) (E.law a) ∧ fullRisk E a ≤ τ^2)
    (hb : Integrable (fun z => sqDist z (slitBeta m b)) (E.law b) ∧ fullRisk E b ≤ τ^2)
    (hg : 16*τ^2 < sqDist (slitBeta m a) (slitBeta m b)) :
    ∃ F ∈ slitJoint δ n, 1/2 < tv (F.p a) (F.p b) := by
  let u := slitBeta m a
  let v := slitBeta m b
  let s := {z | sqDist z u ≤ sqDist z v}
  have h (w : Vec m) : Continuous (fun z => sqDist z w) := by unfold sqDist; fun_prop
  have hs : MeasurableSet s := measurableSet_le (h u).measurable (h v).measurable
  have := E.prob a
  have := E.prob b
  have hua : (E.law a).real sᶜ * (sqDist u v/4) ≤ τ^2 := by
    apply le_trans _ ha.2
    apply error_cost hs.compl ha.1
    intro z hz
    change ¬sqDist z u ≤ sqDist z v at hz
    change _ ≤ sqDist z u
    linarith [midpoint u v z]
  have hvb : (E.law b).real s * (sqDist u v/4) ≤ τ^2 := by
    apply le_trans _ hb.2
    apply error_cost hs hb.1
    intro z hz
    change sqDist z u ≤ sqDist z v at hz
    change _ ≤ sqDist z v
    linarith [midpoint u v z]
  have he := event_joint E _ hs
  refine ⟨eventExp E s,Or.inl he,?_⟩
  have ht : (E.law a).real sᶜ + (E.law b).real s < 1/2 := by
    change 16*τ^2 < sqDist u v at hg
    apply lt_of_mul_lt_mul_right _ (by linarith [sq_nonneg τ] : 0 ≤ sqDist u v/4)
    rw [add_mul]
    linarith
  have hb' {p q : Bool → ℝ} (hp : IsLaw p) (hq : IsLaw q) (hl : p false + q true < 1/2) :
      1/2 < tv p q := by
    have ha' := hp.mass
    have hb' := hq.mass
    simp only [tv,Fintype.sum_bool] at ha' hb' ⊢
    linarith [le_abs_self (p true-q true), neg_le_abs (p false-q false)]
  exact hb' (joint_valid he a) (joint_valid he b) ht

theorem full_test (hs : fullSuccess A m δ τ n) {a b : Source} (ha : a ∈ A) (hb : b ∈ A)
    (hg : 16*τ^2 < sqDist (slitBeta m a) (slitBeta m b)) :
    ∃ F ∈ slitJoint δ n, 1/2 < tv (F.p a) (F.p b) := by
  rcases hs with ⟨E,hE⟩ | ⟨F,hF,hv,g,hg'⟩
  · exact event_tv E (hE _ ha) (hE _ hb) hg
  refine ⟨F,hF,?_⟩
  by_contra! h
  linarith [(testing (hv a) (hv b) g (slitBeta m a) (slitBeta m b) h).trans
    (max_le (hg' _ ha) (hg' _ hb))]

theorem full_of_finite (A : Set Source) (hs : succeeds (slitBeta m) (slitJoint δ) τ n) :
    fullSuccess A m δ τ n := by
  obtain ⟨F,hF,hv,g,hg⟩ := hs
  exact Or.inr ⟨F,hF,hv,g,fun a _ => (worst_le (sq_nonneg τ)).mp hg a⟩

end Img.Proofs
