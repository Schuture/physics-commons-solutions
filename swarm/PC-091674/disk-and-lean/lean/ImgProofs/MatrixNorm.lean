import ImgDefs.Factor
import ImgProofs.Vector

noncomputable section
namespace Img.Proofs
open Matrix
variable {m : ℕ} {C : ℝ} {X Y : Mat m}

theorem len_dot (v : Vec m) : v ⬝ᵥ v = lenSq v := by simp [dotProduct,lenSq,sq]

theorem form_root (X : Mat m) (v : Vec m) : formVal (X*Xᵀ) v = lenSq (v ᵥ* X) := by
  rw [formVal,← mulVec_mulVec,dotProduct_mulVec,mulVec_transpose,len_dot]

theorem row_transpose (h : sqOpBound X C) : sqOpBound Xᵀ C := by
  intro v
  rw [vecMul_transpose]
  let w := X *ᵥ v
  have he : dot (w ᵥ* X) v = lenSq w := by
    change w ᵥ* X ⬝ᵥ v = _
    rw [← dotProduct_mulVec]
    exact len_dot w
  have hp := (dot_sq (w ᵥ* X) v).trans (mul_le_mul_of_nonneg_right (h w) (lenSq_nn v))
  rw [he] at hp
  change lenSq w ≤ _
  by_cases hw : 0 < lenSq w
  · exact le_of_mul_le_mul_right (by linarith only [hp]) hw
  have hv := h v
  linarith [lenSq_nn (v ᵥ* X)]

theorem row_inverse (hX : IsUnit X.det) (h : sqOpFloor X C) : sqOpBound X⁻¹ C := by
  intro v
  simpa only [vecMul_vecMul,nonsing_inv_mul X hX,vecMul_one] using h (v ᵥ* X⁻¹)

theorem row_slice (h : sqOpBound X C) (i : Fin m) : lenSq (X i) ≤ C := by
  have hv := h (Pi.single i 1)
  have he : lenSq (Pi.single i 1) = 1 := by simp [lenSq,Pi.single_apply]
  rw [single_vecMul,he,one_smul,mul_one] at hv
  exact hv

theorem hs_trans (X : Mat m) : hsSq Xᵀ = hsSq X := by
  simp only [hsSq,lenSq,transpose_apply]
  rw [Finset.sum_comm]

theorem hs_right (X : Mat m) (h : sqOpBound Y C) : hsSq (X*Y) ≤ C*hsSq X := by
  rw [hsSq,hsSq,Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => h (X i)

theorem hs_left (h : sqOpBound X C) (Y : Mat m) : hsSq (X*Y) ≤ C*hsSq Y := by
  rw [← hs_trans,transpose_mul,← hs_trans Y]
  exact hs_right _ (row_transpose h)

theorem lower_unit (h : PositiveLower X) : IsUnit X.det :=
  isUnit_iff_ne_zero.mpr (h.triangle.det_ne_zero_iff.mpr fun i => (h.positive i).ne')

theorem lower_mul_diag (hx : X.IsLowerTriangular) (hy : Y.IsLowerTriangular) (i : Fin m) :
    (X*Y) i i = X i i * Y i i := by
  rw [Matrix.mul_apply,Finset.sum_eq_single i]
  · intro j _ hj
    rcases lt_or_gt_of_ne hj with h|h
    · rw [hy (i:=j) (j:=i) h,mul_zero]
    · rw [hx (i:=i) (j:=j) h,zero_mul]
  · simp

theorem lower_inv (hx : PositiveLower X) : PositiveLower X⁻¹ := by
  let _ := invertibleOfIsUnitDet X (lower_unit hx)
  have h : X⁻¹.IsLowerTriangular := blockTriangular_inv_of_blockTriangular hx.triangle
  refine ⟨h,fun i => ?_⟩
  apply pos_of_mul_pos_right _ (hx.positive i).le
  rw [← lower_mul_diag hx.triangle h,mul_nonsing_inv X (lower_unit hx),one_apply_eq]
  exact zero_lt_one

theorem lower_product (hx : PositiveLower X) (hy : PositiveLower Y) : PositiveLower (X*Y) := by
  refine ⟨hx.triangle.mul hy.triangle,fun i => ?_⟩
  rw [lower_mul_diag hx.triangle hy.triangle]
  exact mul_pos (hx.positive i) (hy.positive i)

end Img.Proofs
