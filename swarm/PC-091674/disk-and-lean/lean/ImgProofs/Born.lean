import ImgProofs.Plane
import ImgProofs.LineSource
import ImgProofs.Testing

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {T Y : Type} [TopologicalSpace T] [CompactSpace T] [MeasurableSpace T]
  [BorelSpace T] [T2Space T] [Fintype Y] {ν μ : Measure T} [IsProbabilityMeasure ν]
  [IsProbabilityMeasure μ] {B : Effects T Y} {ψ : T → Beam T}

theorem response_int (H : POVM ν B) (hψ : Continuous ψ) (y : Y) :
    Integrable (fun u => B y (ψ u) (ψ u)) μ :=
  integrableOn_univ.mp (((effect_continuous H y).comp hψ).continuousOn.integrableOn_compact
    isCompact_univ)

theorem response_law (H : POVM ν B) (hψ : Continuous ψ) (hunit : ∀ u t, ‖ψ u t‖ = 1) :
    IsLaw (fun y => ∫ u, B y (ψ u) (ψ u) ∂μ) := by
  refine ⟨fun y => integral_nonneg (fun u => H.pos _ _),?_⟩
  rw [← integral_finsetSum Finset.univ (f:=fun y u => B y (ψ u) (ψ u))
    (fun y _ => response_int H hψ y)]
  simp [H.total,hunit]

theorem response_ev (H : POVM ν B) (hψ : Continuous ψ) (g : Y → ℝ)
    (A : Beam T →L[ℝ] Beam T →L[ℝ] ℝ) (ha : ∀ v w, A v w = ∑ y, B y v w * g y) :
    ev (fun y => ∫ u, B y (ψ u) (ψ u) ∂μ) g =
      ∫ u, A (ψ u) (ψ u) ∂μ := by
  simp only [ha,ev]
  rw [integral_finsetSum Finset.univ (f:=fun y u => B y (ψ u) (ψ u)*g y)
    (fun y _ => (response_int H hψ y).mul_const _)]
  simp only [integral_mul_const]

omit [BorelSpace T] [CompactSpace T] [IsProbabilityMeasure μ] [IsProbabilityMeasure ν] in
theorem sign_test (p q : Y → ℝ) :
    ∃ g : Y → ℝ, (∀ y, |g y| ≤ 1) ∧ 2 * tv p q = ev p g - ev q g := by
  refine ⟨fun y => if p y ≤ q y then -1 else 1,by intro y; dsimp only; split <;> norm_num,?_⟩
  rw [tv,mul_div_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0),ev,ev,← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun y _ => ?_
  split
  · next h => rw [abs_of_nonpos (sub_nonpos.mpr h)]; ring
  · next h => rw [abs_of_nonneg (sub_nonneg.mpr (le_of_not_ge h))]; ring

variable {m n : ℕ} {δ : ℝ} {E : Experiment Source}

theorem single_valid (H : BornSingle δ E) : E.Valid := by
  obtain ⟨B,hB,he⟩ := H
  have := slit_probability
  intro a
  have := a.property
  rw [funext (he a)]
  exact response_law (μ:=a.val) hB
    (ψ:=fun u => plane δ u.val) ((plane_continuous δ).comp continuous_subtype_val)
    (by intro u t; exact Complex.norm_exp_ofReal_mul_I _)

theorem joint_valid (H : BornJoint δ n E) : E.Valid := by
  obtain ⟨B,hB,he⟩ := H
  have := copies_probability n slit_probability
  intro a
  have := copies_probability n a.property
  rw [funext (he a)]
  exact response_law hB (tensorPlane_continuous δ n) (by
    intro u t
    simp only [tensorPlane,ContinuousMap.coe_mk,norm_prod,phaseWave,Complex.norm_exp_ofReal_mul_I,Finset.prod_const_one])

theorem single_tv (hm : 0 < m) (hd : 0 < δ) (H : BornSingle δ E)
    {a : Bool → Source} (ha : ∀ b, (a b).val = arcMeasure m b) :
    2 * tv (E.p (a true)) (E.p (a false)) ≤ taylorE δ m := by
  obtain ⟨B,hB,he⟩ := H
  have := slit_probability
  obtain ⟨g,hg,hg'⟩ := sign_test (E.p (a true)) (E.p (a false))
  obtain ⟨A,hA,hA'⟩ := signed_effect hB g hg
  have h (b : Bool) : ev (E.p (a b)) g =
      arc m b (fun u => A (plane δ u) (plane δ u)) := by
    have := (a b).property
    rw [funext (he _)]
    refine (response_ev (μ:=(a b).val) hB (ψ:=fun u => plane δ u.val)
      ((plane_continuous δ).comp continuous_subtype_val) g A hA).trans ?_
    rw [ha]
    have hc := plane_continuous δ
    exact arc_integral m b (f:=fun u => A (plane δ u) (plane δ u)) (by fun_prop)
  rw [hg',h,h]
  exact (le_abs_self _).trans (plane_contrast hm hd A hA')

end Img.Proofs
