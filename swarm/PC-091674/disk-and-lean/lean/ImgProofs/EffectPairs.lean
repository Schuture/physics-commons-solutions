import ImgDefs.BeamFamily
import ImgProofs.Effects

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace
variable {T Y I J : Type} [TopologicalSpace T] [CompactSpace T] [MeasurableSpace T]
  [Fintype Y] [Fintype I] [Fintype J] {ν : Measure T} {B : Effects T Y}

omit [CompactSpace T] in
theorem effect_pair_bound (H : POVM ν B) (y : Y) (v w : Beam T) :
    |B y v w| ≤ √(B y v v) * √(B y w w) := by
  apply le_of_sq_le_sq _ (by positivity)
  rw [sq_abs,mul_pow,sq_sqrt (H.pos _ _),sq_sqrt (H.pos _ _)]
  have h (a : ℝ) : 0 ≤ B y w w + 2*a*B y v w + a^2 * B y v v := by
    have hh := H.pos y (w+a • v)
    rw [H.add,H.scale,H.symm y w,H.symm y v,H.add,H.add,H.scale,H.scale,H.symm y w v] at hh
    linarith
  rcases (H.pos y v).eq_or_lt with hv|hv
  · rw [← hv,zero_mul]
    by_cases he : B y v w = 0
    · simp [he]
    have hh := h (-(B y w w+1)/(2*B y v w))
    rw [← hv,mul_zero,add_zero,show 2 * (-(B y w w+1)/(2*B y v w)) * B y v w =
      -(B y w w+1) by field_simp] at hh
    linarith
  have hh := h (-(B y v w)/B y v v)
  field_simp at hh
  linarith

omit [CompactSpace T] in
theorem effect_sum_bound (H : POVM ν B) (y : Y) (v w : J → Beam T) :
    |∑ j, B y (v j) (w j)| ≤ √(∑ j, B y (v j) (v j)) * √(∑ j, B y (w j) (w j)) := by
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply (Finset.sum_le_sum fun j _ => effect_pair_bound H y (v j) (w j)).trans
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow,sq_sqrt (Finset.sum_nonneg fun _ _ => H.pos _ _),
    sq_sqrt (Finset.sum_nonneg fun _ _ => H.pos _ _)]
  simpa only [sq_sqrt (H.pos _ _)] using Finset.sum_mul_sq_le_sq_mul_sq Finset.univ
    (fun j => √(B y (v j) (v j))) (fun j => √(B y (w j) (w j)))

omit [CompactSpace T] in
theorem effect_combine (H : POVM ν B) (y : Y) (F : I → Beam T) (a : I → ℝ) (v : Beam T) :
    B y (fieldCombination F a) v = ∑ i, a i * B y (F i) v := by
  have he : B y 0 v = 0 := by have h := H.add y 0 0 v; rw [zero_add] at h; linarith
  unfold fieldCombination
  classical
  induction (Finset.univ : Finset I) using Finset.induction_on with
  | empty => simp [he]
  | insert i s hi ih => rw [Finset.sum_insert hi,Finset.sum_insert hi,H.add,H.scale,ih]

omit [CompactSpace T] in
theorem effect_expand (H : POVM ν B) (y : Y) (F : I → Beam T) (a c : I → ℝ) :
    B y (fieldCombination F a) (fieldCombination F c) =
      ∑ i, ∑ j, a i * c j * B y (F i) (F j) := by
  rw [effect_combine H]
  apply Finset.sum_congr rfl
  intro i _
  rw [H.symm,effect_combine H,Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  rw [H.symm y (F j),mul_assoc]

variable [BorelSpace T] [T2Space T] [IsProbabilityMeasure ν]

theorem effect_inner (H : POVM ν B) (v w : Beam T) :
    ∑ y, B y v w = RCLike.re (∫ t, ⟪v t,w t⟫_ℂ ∂ν) := by
  have hi (f : Beam T) : Integrable (fun t => ‖f t‖^2) ν :=
    integrableOn_univ.mp ((f.continuous.norm.pow 2).continuousOn.integrableOn_compact isCompact_univ)
  have hj : Integrable (fun t => ⟪v t,w t⟫_ℂ) ν :=
    integrableOn_univ.mp ((v.continuous.inner (𝕜:=ℂ) w.continuous).continuousOn.integrableOn_compact
      isCompact_univ)
  have he (y : Y) : B y (v+w) (v+w) = B y v v + 2*B y v w + B y w w := by
    rw [H.add,H.symm y v,H.symm y w,H.add,H.add,H.symm y w v]
    ring
  have h := H.total (v+w)
  simp only [he,Finset.sum_add_distrib,← Finset.mul_sum,H.total,ContinuousMap.add_apply,
    norm_add_sq (𝕜:=ℂ)] at h
  rw [integral_add (show Integrable (fun t => ‖v t‖^2 + 2*RCLike.re ⟪v t,w t⟫_ℂ) ν from (hi v).add (hj.re.const_mul 2)) (hi w),
    integral_add (hi v) (hj.re.const_mul 2),integral_const_mul,integral_re hj] at h
  linarith

theorem effect_frame [DecidableEq I] (H : POVM ν B) (F : I → Beam T) (hf : orthoFields ν F)
    (a c : I → ℝ) :
    ∑ y, B y (fieldCombination F a) (fieldCombination F c) = ∑ i, a i*c i := by
  simp only [effect_expand H]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum,effect_inner H,hf i,apply_ite RCLike.re]
  simp

end Img.Proofs
