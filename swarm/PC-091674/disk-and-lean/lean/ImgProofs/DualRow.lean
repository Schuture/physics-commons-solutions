import ImgProofs.RealGram

noncomputable section
namespace Img.Proofs
open Matrix InnerProductSpace
open scoped InnerProductSpace
variable {k : ℕ} {δ : ℝ}

structure DualRow (δ : ℝ) (j : Fin (k+1)) where
  v : Vec (k+1)
  z : Vec (k+1)
  ell : ℝ
  pos : 0 < ell
  rotation : ell • rotatedBasis k δ j = complexify k v
  span_eq : v = pupilB (k+1) δ *ᵥ z
  supported : ∀ i > j, z i = 0
  parity : onlyParity v j
  columns : ∀ l ≤ j, (v ᵥ* pupilB (k+1) δ) l = if j=l then (chebΛ j)⁻¹ else 0

theorem gs_diag (δ : ℝ) (j : Fin (k+1)) :
    ⟪GS k δ j,slitColumn k δ j⟫_ℂ = (↑‖GS k δ j‖:ℂ)^2 := by
  unfold GS
  rw [gramSchmidt_def'' ℂ (slitColumn k δ) j,inner_add_right,inner_sum,
    inner_self_eq_norm_sq_to_K]
  rw [Finset.sum_eq_zero,add_zero]
  · rfl
  intro i hi
  rw [inner_smul_right,gramSchmidt_orthogonal ℂ (slitColumn k δ) (Finset.mem_Iio.mp hi).ne',
    mul_zero]

theorem dual_exists (hd : Width δ) (j : Fin (k+1)) : Nonempty (DualRow δ j) := by
  obtain ⟨z,hz,hs,hp,he⟩ := gs_real hd j
  let B := pupilB (k+1) δ
  let g := GS k δ j
  have hg : g = complexify k (B *ᵥ z) := he
  have hn : g ≠ 0 := by
    intro h
    have hw : B *ᵥ z = 0 := complexify_injective _ (by rw [← hg,h,map_zero])
    have hz' := pupil_injective hd (k+1) (show B *ᵥ z = B *ᵥ 0 by rw [hw,mulVec_zero])
    simp [hz'] at hz
  have hq := norm_pos_iff.mpr hn
  have hl := zero_lt_one.trans_le (chebΛ_bounds j).1
  let a := (chebΛ j)⁻¹ / ‖g‖^2
  let ell := (chebΛ j)⁻¹ / ‖g‖
  let v := a • (B *ᵥ z)
  have ha : 0 < a := by unfold a; positivity
  have hv : complexify k v = a • g := by unfold v; rw [map_smul,← hg]
  refine ⟨⟨v,a • z,ell,by unfold ell; positivity,?_,?_,?_,?_,?_⟩⟩
  · have hn' : gramSchmidtNormed ℂ (slitColumn k δ) j ≠ 0 :=
      smul_ne_zero (inv_ne_zero (Complex.ofReal_ne_zero.mpr hq.ne')) hn
    rw [rotatedBasis,gramSchmidtOrthonormalBasis_apply _ hn',hv]
    change ell • ((↑‖g‖:ℂ)⁻¹ • g) = _
    rw [← Complex.ofReal_inv,Complex.coe_smul,smul_smul]
    congr 1
    unfold ell a
    field_simp
  · rw [mulVec_smul]
  · intro i hi
    simp [hs i hi]
  · intro i hi
    have h := hp.mul (pupil_parity hd (k+1)) i hi
    simp [v,B,h]
  intro l hl'
  have he' : (↑((v ᵥ* B) l):ℂ) = ↑a * ⟪g,slitColumn k δ l⟫_ℂ := by
    rw [← column_inner hd,hv,← Complex.coe_smul,inner_smul_left,Complex.conj_ofReal]
  apply Complex.ofReal_injective
  rw [he']
  rcases hl'.eq_or_lt with rfl|h
  · unfold g; rw [ite_eq_left rfl,gs_diag]
    change (↑a:ℂ) * (↑‖g‖:ℂ)^2 = _
    rw [← Complex.ofReal_pow,← Complex.ofReal_mul,show a * ‖g‖^2 = (chebΛ l)⁻¹ from div_mul_cancel₀ _ (by positivity)]
  · unfold g GS; rw [ite_eq_right h.ne',gramSchmidt_inv_triangular ℂ (slitColumn k δ) h,mul_zero,
      Complex.ofReal_zero]

theorem DualRow.norm_eq {j : Fin (k+1)} (D : DualRow δ j) : D.ell = len D.v := by
  have h := congrArg norm D.rotation
  rw [norm_smul,(rotatedBasis k δ).orthonormal.1 j,mul_one,Real.norm_eq_abs,abs_of_pos D.pos] at h
  rw [h,len,← complexify_sq,Real.sqrt_sq (norm_nonneg _)]

end Img.Proofs
