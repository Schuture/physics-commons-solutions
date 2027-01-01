import ImgProofs.ProjectionPrice
import Mathlib.Analysis.RCLike.Extend
import Mathlib.Analysis.InnerProductSpace.Dual

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped InnerProductSpace ComplexConjugate
variable {k : ℕ} {Y : Type} [Fintype Y] {B : Effects Point Y}

theorem hermitian_form (f : ModeSpace k → ModeSpace k → ℝ)
    (ha : ∀ x y z, f x (y+z) = f x y + f x z)
    (hc : ∀ x (c : ℝ) y, f x (c • y) = c*f x y)
    (hs : ∀ x y, f x y = f y x) (hi : ∀ x, f (Complex.I • x) (Complex.I • x) = f x x) :
    ∃ K : ModeOp k, K.IsSymmetric ∧ ∀ x y, (⟪K x,y⟫_ℂ).re = f x y := by
  let F (x) : Module.Dual ℝ (ModeSpace k) := ⟨⟨f x,ha x⟩,hc x⟩
  let G (x) : Module.Dual ℂ (ModeSpace k) := (F x).extendRCLike
  let L (x) := (InnerProductSpace.toDual ℂ (ModeSpace k)).symm (G x).toContinuousLinearMap
  have he (x y) : ⟪L x,y⟫_ℂ = (f x y:ℂ) - Complex.I * (f x (Complex.I • y):ℂ) := by
    unfold L
    rw [InnerProductSpace.toDual_symm_apply]
    rfl
  have hh (x y) : f (Complex.I • x) (Complex.I • y) = f x y := by
    have h := hi (x+y)
    have hb (u v w) : f (u+v) w = f u w + f v w := by rw [hs,ha,hs w u,hs w v]
    simp only [smul_add,ha,hb,hi] at h
    linarith only [h,hs (Complex.I • x) (Complex.I • y),hs x y]
  have hd (x y) : f (Complex.I • x) y = -f x (Complex.I • y) := by
    have h := hh x (Complex.I • y)
    rw [smul_smul,Complex.I_mul_I,neg_one_smul,show -y = (-1:ℝ) • y by simp,hc] at h
    linarith
  have hl (x y) : ⟪L x,y⟫_ℂ = ⟪x,L y⟫_ℂ := by
    rw [← inner_conj_symm x (L y),he,he,hs y x,hs y (Complex.I • x),hd]
    simp only [map_sub,map_neg,map_mul,Complex.conj_ofReal,Complex.conj_I,Complex.ofReal_neg]
    ring
  let K : ModeOp k :=
    { toFun := L
      map_add' := fun x y => ext_inner_right ℂ (fun v => by
        rw [hl,inner_add_left,inner_add_left,hl,hl])
      map_smul' := fun c x => ext_inner_right ℂ (fun v => by
        rw [hl,inner_smul_left,inner_smul_left,hl,RingHom.id_apply]) }
  refine ⟨K,hl,fun x y => ?_⟩
  change (⟪L x,y⟫_ℂ).re = _
  rw [he]
  simp

theorem synth_smul (x : ModeSpace k) (c : ℝ) : legSynth (c • x) = c • legSynth x := by
  exact map_smul ((synthMap k).restrictScalars ℝ) _ _

theorem score_hermitian (H : POVM uniformSlit B) (g : Y → ℝ) (k : ℕ) :
    ∃ K : ModeOp k, K.IsSymmetric ∧
      ∀ x y, (⟪K x,y⟫_ℂ).re = ∑ i, B i (legSynth x) (legSynth y) * g i := by
  apply hermitian_form
  · intro x y w
    have he : legSynth (y+w) = legSynth y + legSynth w := map_add (synthMap k) _ _
    rw [he,← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [H.symm,H.add,H.symm _ (legSynth y),H.symm _ (legSynth w),add_mul]
  · intro x c y
    rw [synth_smul,Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [H.symm,H.scale,H.symm,mul_assoc]
  · exact fun x y => Finset.sum_congr rfl fun i _ => by rw [H.symm]
  intro x
  have he : legSynth (Complex.I • x) = Complex.I • legSynth x := map_smul (synthMap k) _ _
  simp only [he,H.phase]

end Img.Proofs
