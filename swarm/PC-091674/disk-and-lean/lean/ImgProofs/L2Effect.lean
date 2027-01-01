import ImgProofs.L2Pupil

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped InnerProductSpace ComplexConjugate
variable {n : ℕ} {Y : Type} [Fintype Y] {B : Effects (ArrayPoint n) Y}

theorem extend_first (h : POVM (copies uniformSlit n) B) (y : Y) (v : Beam (ArrayPoint n)) :
    ∃ w : PupilSpace n, ‖w‖ ≤ 2 * ‖pupilEmbedding n v‖ ∧ ∀ u,
      ⟪w,pupilEmbedding n u⟫_ℂ = (B y v u:ℂ) - Complex.I * (B y v (Complex.I • u):ℂ) := by
  let f : Module.Dual ℝ (Beam (ArrayPoint n)) :=
    ⟨⟨B y v,fun a b => by rw [h.symm,h.add,h.symm y a,h.symm y b]⟩,fun c u => by
      change B y v (c • u) = c * B y v u
      rw [h.symm,h.scale,h.symm]⟩
  let g : Module.Dual ℂ (Beam (ArrayPoint n)) := f.extendRCLike
  have hb (u) : ‖g u‖ ≤ 2 * ‖pupilEmbedding n v‖ * ‖pupilEmbedding n u‖ := by
    change ‖(B y v u:ℂ) - Complex.I * (B y v (Complex.I • u):ℂ)‖ ≤ _
    apply (norm_sub_le _ _).trans
    rw [norm_mul,Complex.norm_I,one_mul,Complex.norm_real,Complex.norm_real,Real.norm_eq_abs,Real.norm_eq_abs]
    have ht := embed_bound h y v (Complex.I • u)
    rw [map_smul,norm_smul,Complex.norm_I,one_mul] at ht
    linarith only [ht,embed_bound h y v u]
  let L := g.extendOfNorm (pupilEmbedding n)
  refine ⟨(InnerProductSpace.toDual ℂ (PupilSpace n)).symm L,?_,fun u => ?_⟩
  · rw [LinearIsometryEquiv.norm_map]
    exact LinearMap.opNorm_extendOfNorm_le (pupil_dense _) (by positivity) hb
  rw [InnerProductSpace.toDual_symm_apply]
  exact LinearMap.extendOfNorm_eq (pupil_dense _) ⟨_,hb⟩ u

theorem phase_pair (h : POVM (copies uniformSlit n) B) (y : Y) (v w : Beam (ArrayPoint n)) :
    B y (Complex.I • v) w = - B y v (Complex.I • w) := by
  have hh (v w) : B y (Complex.I • v) (Complex.I • w) = B y v w := by
    have he := h.phase y (v+w)
    have ha (x z) : B y (x+z) (x+z) = B y x x + 2*B y x z + B y z z := by
      rw [h.add,h.symm y x,h.symm y z,h.add,h.add,h.symm y z x]
      ring
    rw [smul_add Complex.I v w,ha,ha v w,h.phase,h.phase] at he
    linarith
  have he := hh v (Complex.I • w)
  rw [smul_smul Complex.I Complex.I w,Complex.I_mul_I,
    show (-1:ℂ) • w = (-1:ℝ) • w by rw [← Complex.coe_smul (-1) w,Complex.ofReal_neg,Complex.ofReal_one],
    h.symm,h.scale,h.symm] at he
  linarith

theorem extend_effect (h : POVM (copies uniformSlit n) B) (y : Y) :
    ∃ L : PupilOp n, L.toLinearMap.IsSymmetric ∧ ‖L‖ ≤ 2 ∧
      ∀ v w, (⟪L (pupilEmbedding n v),pupilEmbedding n w⟫_ℂ).re = B y v w := by
  choose F hb he using extend_first h y
  have hs (v w) : ⟪F v,pupilEmbedding n w⟫_ℂ = ⟪pupilEmbedding n v,F w⟫_ℂ := by
    rw [← inner_conj_symm (pupilEmbedding n v) (F w),he,he,h.symm y w v,
      h.symm y w (Complex.I • v),phase_pair h]
    simp only [map_sub,map_neg,map_mul,Complex.conj_ofReal,Complex.conj_I,Complex.ofReal_neg]
    ring
  let T : Beam (ArrayPoint n) →ₗ[ℂ] PupilSpace n :=
    { toFun := F
      map_add' := fun v w => embed_ext fun u => by
        rw [hs,map_add,inner_add_left,inner_add_left,hs,hs]
      map_smul' := fun c v => embed_ext fun u => by
        rw [hs,map_smul,inner_smul_left,inner_smul_left,hs,RingHom.id_apply] }
  let L := T.extendOfNorm (pupilEmbedding n)
  have hl (v) : L (pupilEmbedding n v) = F v :=
    LinearMap.extendOfNorm_eq (f:=T) (pupil_dense _) ⟨2,hb⟩ v
  refine ⟨L,?_,LinearMap.opNorm_extendOfNorm_le (f:=T) (pupil_dense _) (by norm_num) hb,fun v w => ?_⟩
  · intro x z
    change ⟪L x,z⟫_ℂ = ⟪x,L z⟫_ℂ
    refine (pupil_dense n).induction_on₂ ?_ ?_ x z
    · exact isClosed_eq (by fun_prop) (by fun_prop)
    intro v w
    rw [hl,hl,hs]
  rw [hl,he]
  simp

end Img.Proofs
