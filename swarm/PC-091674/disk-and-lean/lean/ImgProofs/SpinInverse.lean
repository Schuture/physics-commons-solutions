import ImgProofs.SpinMode

noncomputable section
namespace Img.Proofs
open Real
open scoped InnerProductSpace
variable {k : ℕ} {I : Type} [Fintype I] {w : I → ℝ} {U : I → Spin k} {z : ℝ}

def spinAverage (w : I → ℝ) (U : I → Spin k) : ModeOp k →ₗ[ℝ] ModeOp k where
  toFun K := ∑ i, w i • turn (U i) K
  map_add' K L := by
    have h (A : Spin k) : turn A (K+L) = turn A K + turn A L := by
      ext x : 1
      change A.U.symm (_+_) = _
      rw [map_add]; rfl
    simp only [h,smul_add,Finset.sum_add_distrib]
  map_smul' r K := by
    have h (A : Spin k) : turn A (r • K) = r • turn A K := by
      ext x : 1
      exact map_smul (A.U.symm.toLinearEquiv.toLinearMap.restrictScalars ℝ) _ _
    simp only [h,RingHom.id_apply,Finset.smul_sum,smul_comm r]

theorem spin_eval (w : I → ℝ) (U : I → Spin k) (K : ModeOp k) (x : ModeSpace k) :
    spinAverage w U K x = ∑ i, w i • turn (U i) K x := by
  simp only [spinAverage,LinearMap.coe_mk,AddHom.coe_mk,LinearMap.sum_apply,LinearMap.smul_apply]

theorem spin_drift (A : Spin k) (x : ModeSpace k) : ‖A.U x-x‖ ≤ spinSize A * ‖x‖ := by
  have h := operator_action (A.U.toLinearEquiv.toLinearMap - LinearMap.id) x
  rw [LinearMap.sub_apply,LinearMap.id_apply] at h
  exact h

theorem turn_drift (A : Spin k) (K : ModeOp k) (x : ModeSpace k) :
    ‖turn A K x - K x‖ ≤ spinSize A * (2*opNorm K*‖x‖) := by
  have h1 : A.U (turn A K x) = K (A.U x) := A.U.apply_symm_apply _
  have ha : 0 ≤ spinSize A := norm_nonneg _
  have hk : 0 ≤ opNorm K := norm_nonneg _
  rw [← A.U.norm_map (turn A K x - K x),map_sub,h1]
  apply (norm_sub_le_norm_sub_add_norm_sub _ (K x) _).trans
  rw [← map_sub,norm_sub_rev (K x) (A.U (K x))]
  apply (add_le_add (operator_action _ _) (spin_drift _ _)).trans
  exact (add_le_add (mul_le_mul_of_nonneg_left (spin_drift _ _) hk)
    (mul_le_mul_of_nonneg_left (operator_action _ _) ha)).trans_eq (by ring)

theorem spin_error (hw : IsLaw w) (hu : ev w (fun i => spinSize (U i)^2) ≤ z) (K : ModeOp k)
    (x : ModeSpace k) : ‖spinAverage w U K x - K x‖ ≤ 2*√z*opNorm K*‖x‖ := by
  have h : ev w (fun i => spinSize (U i)) ≤ √z :=
    le_sqrt_of_sq_le ((mean_square hw _).trans hu)
  have hk : 0 ≤ opNorm K := norm_nonneg _
  rw [spin_eval,show (∑ i, w i • turn (U i) K x) - K x =
    ∑ i, w i • (turn (U i) K x - K x) by
      simp only [smul_sub,Finset.sum_sub_distrib,← Finset.sum_smul,hw.mass,one_smul]]
  apply (norm_sum_le _ _).trans
  apply le_trans (b:=∑ i, w i * (spinSize (U i)*(2*opNorm K*‖x‖)))
  · refine Finset.sum_le_sum fun i _ => ?_
    rw [norm_smul,Real.norm_eq_abs,abs_of_nonneg (hw.nonneg _)]
    exact mul_le_mul_of_nonneg_left (turn_drift _ _ _) (hw.nonneg _)
  simp only [← mul_assoc,← Finset.sum_mul]
  unfold ev at h
  linarith only [mul_le_mul_of_nonneg_right h (mul_nonneg hk (norm_nonneg x))]

def hermSpace (k : ℕ) : Submodule ℝ (ModeOp k) where
  carrier := {K | K.IsSymmetric}
  zero_mem' := fun _ _ => by simp
  add_mem' := fun {x y} hx hy => LinearMap.IsSymmetric.add hx hy
  smul_mem' := by
    intro r K h x y
    simp only [LinearMap.smul_apply,← Complex.coe_smul,inner_smul_left,inner_smul_right,
      Complex.conj_ofReal,h x y]

theorem avg_symm (w : I → ℝ) (U : I → Spin k) {K : ModeOp k} (h : K.IsSymmetric) :
    (spinAverage w U K).IsSymmetric := by
  change (∑ i, w i • turn (U i) K) ∈ hermSpace k
  exact Submodule.sum_mem _ fun i _ => Submodule.smul_mem _ _ (turn_symm _ h)

theorem spin_norm (hw : IsLaw w) (hu : ev w (fun i => spinSize (U i)^2) ≤ z)
    (hz : z ≤ 1/64) (K : ModeOp k) :
    opNorm K ≤ 2*opNorm (spinAverage w U K) := by
  let L := spinAverage w U K
  have hl : 0 ≤ opNorm L := norm_nonneg _
  have hk : 0 ≤ opNorm K := norm_nonneg _
  have hs : √z ≤ 1/8 := sqrt_le_iff.mpr ⟨by norm_num,by linarith⟩
  have hh : opNorm K ≤ opNorm L + 2*√z*opNorm K := by
    apply ContinuousLinearMap.opNorm_le_bound _ (by positivity)
    intro x
    change ‖K x‖ ≤ _
    rw [add_mul]
    apply (norm_le_norm_add_norm_sub (L x) (K x)).trans

    exact add_le_add (operator_action _ _) (spin_error hw hu _ _)
  change _ ≤ 2*opNorm L
  linarith only [hh,hk,mul_le_mul_of_nonneg_right hs hk]

theorem spin_inverse (hw : IsLaw w) (hu : ev w (fun i => spinSize (U i)^2) ≤ z)
    (hz : z ≤ 1/64) {K : ModeOp k} (h : K.IsSymmetric) :
    ∃ L : ModeOp k, L.IsSymmetric ∧ spinAverage w U L = K ∧ opNorm L ≤ 2*opNorm K := by
  let F := (spinAverage w U).restrict
    (show ∀ K ∈ hermSpace k, spinAverage w U K ∈ hermSpace k from fun _ => avg_symm w U)
  have hi : Function.Injective F := by
    apply (injective_iff_map_eq_zero _).mpr
    intro x hx
    have he : spinAverage w U x.val = 0 := congrArg Subtype.val hx
    have hb := spin_norm hw hu hz x.val
    rw [he,show opNorm (0 : ModeOp k) = 0 by simp [opNorm],mul_zero] at hb
    exact Subtype.ext (Classical.byContradiction fun hn => (op_positive hn).not_ge hb)
  obtain ⟨l,hl⟩ := LinearMap.surjective_of_injective hi ⟨K,h⟩
  have hh : spinAverage w U l.val = K := congrArg Subtype.val hl
  exact ⟨_,l.property,hh,hh ▸ spin_norm hw hu hz l.val⟩

end Img.Proofs
