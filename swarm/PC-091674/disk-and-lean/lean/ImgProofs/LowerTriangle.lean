import ImgProofs.MatrixNorm

noncomputable section
namespace Img.Proofs
open Matrix
variable {m : ℕ} {C : ℝ} {X Y : Mat m}

theorem positive_ratio {x y : ℝ} (hx : 0 < x) (h : x*y=1) : (x-1)^2 ≤ (x-y)^2 := by
  rcases le_total x 1 with he|he
  · have hy : 1 ≤ y := le_of_mul_le_mul_left (by rw [h,mul_one]; exact he) hx
    nlinarith
  · have hy : y ≤ 1 := le_of_mul_le_mul_left (by rw [h,mul_one]; exact he) hx
    nlinarith

theorem hs_triangular (hx : PositiveLower X) (hy : PositiveLower Y) (he : X*Y = 1) :
    hsSq (X-1) ≤ hsSq (X-Yᵀ) := by
  apply Finset.sum_le_sum
  intro i _
  apply Finset.sum_le_sum
  intro j _
  simp only [Matrix.sub_apply,transpose_apply]
  rcases lt_trichotomy i j with h|rfl|h
  · rw [hx.triangle (i:=i) (j:=j) h,Matrix.one_apply_ne h.ne,sub_self,zero_pow (by decide)]
    exact sq_nonneg _
  · rw [one_apply_eq]
    apply positive_ratio (hx.positive i)
    rw [← lower_mul_diag hx.triangle hy.triangle,he,one_apply_eq]
  · rw [hy.triangle (i:=j) (j:=i) h,one_apply_ne h.ne']

theorem triangular_change (hx : PositiveLower X) (hy : PositiveLower Y) :
    X⁻¹ * (Y*Yᵀ - X*Xᵀ) * Y⁻¹ᵀ = X⁻¹ * Y - (Y⁻¹ * X)ᵀ := by
  rw [Matrix.mul_sub,Matrix.sub_mul,mul_assoc (X⁻¹) (Y*Yᵀ),mul_assoc Y,← transpose_mul,
    nonsing_inv_mul Y (lower_unit hy),transpose_one,mul_one,← mul_assoc X⁻¹ X,
    nonsing_inv_mul X (lower_unit hx),one_mul,transpose_mul]

theorem root_bound (hX : conditioned (X*Xᵀ) C) : sqOpBound X C := by
  intro v
  rw [← form_root]
  exact (hX v).2

theorem root_floor (hX : conditioned (X*Xᵀ) C) : sqOpFloor X C := by
  intro v
  rw [← form_root]
  exact (hX v).1

theorem cholesky_lipschitz (hc : 0 ≤ C) (hx : PositiveLower X) (hy : PositiveLower Y)
    (hX : conditioned (X*Xᵀ) C) (hY : conditioned (Y*Yᵀ) C) :
    hsSq (Y-X) ≤ C^3 * hsSq (Y*Yᵀ - X*Xᵀ) := by
  have he : (X⁻¹ * Y)*(Y⁻¹ * X) = 1 := by
    rw [mul_assoc,← mul_assoc Y,mul_nonsing_inv Y (lower_unit hy),one_mul,
      nonsing_inv_mul X (lower_unit hx)]
  have hi := hs_triangular (lower_product (lower_inv hx) hy)
    (lower_product (lower_inv hy) hx) he
  have hd : Y-X = X*(X⁻¹*Y-1) := by
    rw [Matrix.mul_sub,← mul_assoc,mul_nonsing_inv X (lower_unit hx),one_mul,mul_one]
  rw [hd]
  apply (hs_left (root_bound hX) _).trans
  rw [pow_succ, mul_comm (C^2), mul_assoc]
  apply mul_le_mul_of_nonneg_left _ hc
  apply hi.trans
  rw [← triangular_change hx hy]
  apply (hs_right _ (row_transpose (row_inverse (lower_unit hy) (root_floor hY)))).trans
  rw [sq,mul_assoc]
  exact mul_le_mul_of_nonneg_left (hs_left (row_inverse (lower_unit hx) (root_floor hX)) _) hc

end Img.Proofs
