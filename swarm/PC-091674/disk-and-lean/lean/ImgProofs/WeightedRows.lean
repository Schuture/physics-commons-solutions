import ImgProofs.TiltCondition
import ImgProofs.Compression

noncomputable section
namespace Img.Proofs
open Matrix Real
variable {n m : ℕ} {δ C : ℝ} {U X Y : Mat n}

def rowConstant (C : ℝ) := (2*C)^3 * (42336*C^2)^2 + 8*C

theorem row_early (hd : Width δ) (hc : 0 ≤ C) (hu : FastUpper δ C U)
    (hx : PositiveLower X) (hy : PositiveLower Y)
    (hX : conditioned (X*Xᵀ) (2*C)) (hY : conditioned (Y*Yᵀ) (2*C))
    (hf : Y*Yᵀ-X*Xᵀ = U*contrastH n m*Uᵀ) (i : Fin n) (hi : i.val < halfUp m) :
    scale δ i ^ 2 * lenSq ((Y-X) i) ≤ rowConstant C * qScale δ m^2 *
      (((halfUp m-i.val:ℕ):ℝ)+1) * (1/4:ℝ)^(halfUp m-i.val) := by
  have h := cholesky_row (by positivity) hx hy hX hY i
  rw [hf] at h
  have he := compress_hs hd hc hu (contrast_support n m) hi i.isLt
  have hp := scale_pos hd.1 i
  apply (mul_le_mul_of_nonneg_left
    (h.trans (mul_le_mul_of_nonneg_left he (by positivity))) (sq_nonneg _)).trans
  unfold compressScale
  rw [mul_pow (_ * _ * _),mul_pow (_ * _),mul_pow (_ / _),sq_sqrt (by positivity),div_pow,
    ← pow_mul,mul_comm (halfUp m - i.val),pow_mul,show ((1/2:ℝ)^2)=1/4 by norm_num]
  apply le_trans (b:=(2*C)^3 * (42336*C^2)^2 * qScale δ m^2 *
      (((halfUp m-i.val:ℕ):ℝ)+1) * (1/4:ℝ)^(halfUp m-i.val))
  · apply le_of_eq
    field_simp
  unfold rowConstant
  gcongr
  linarith

theorem row_late (hc : 0 ≤ C) (hX : conditioned (X*Xᵀ) (2*C))
    (hY : conditioned (Y*Yᵀ) (2*C)) (i : Fin n) : lenSq ((Y-X) i) ≤ rowConstant C := by
  have he : lenSq ((Y-X) i) ≤ 2*(lenSq (Y i) + lenSq (X i)) := by
    simp only [lenSq,← Finset.sum_add_distrib,Finset.mul_sum,Matrix.sub_apply]
    exact Finset.sum_le_sum fun j _ => by nlinarith [sq_nonneg (Y i j + X i j)]
  unfold rowConstant
  linarith only [he,row_slice (root_bound hX) i,row_slice (root_bound hY) i,
    show 0 ≤ (2*C)^3 * (42336*C^2)^2 by positivity]

theorem geometric_small (d : ℕ) : ((d:ℝ)+1)*(1/4:ℝ)^d ≤ (1/2:ℝ)^d := by
  have hp : (d:ℝ)+1 ≤ 2^d :=
    by exact_mod_cast (show d+1 ≤ 2^d from Nat.lt_two_pow_self)
  apply (mul_le_mul_of_nonneg_right hp (by positivity : 0 ≤ (1/4:ℝ)^d)).trans
  rw [← mul_pow,show (2:ℝ)*(1/4)=1/2 by norm_num]

theorem row_sum_bound (f : Fin n → ℝ) (hc : 0 ≤ C) (hn : m ≤ n)
    (hl : ∀ i : Fin n, i.val < m → f i ≤ C * (1/2:ℝ)^(m-i.val))
    (hr : ∀ i : Fin n, m ≤ i.val → f i ≤ C * (1/2:ℝ)^(i.val-m)) :
    ∑ i, f i ≤ 4*C := by
  let g := fun i => if h : i < n then f ⟨i,h⟩ else 0
  have he : ∑ i, f i = ∑ i ∈ Finset.range n, g i := by
    rw [← Fin.sum_univ_eq_sum_range]
    apply Finset.sum_congr rfl
    intro i _
    simp [g,i.isLt]
  rw [he,← Finset.sum_range_add_sum_Ico _ hn]
  have h₁ : ∑ i ∈ Finset.range m, g i ≤ C*2 := by
    rw [← Fin.sum_univ_eq_sum_range]
    apply le_trans _ (mul_le_mul_of_nonneg_left (geom_sum_half m) hc)
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    have hh := i.isLt.trans_le hn
    rw [show g i = f ⟨i,hh⟩ from dite_eq_left hh]
    apply (hl _ i.isLt).trans
    exact mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one (by norm_num) (by norm_num)
      (by simp only [gap,degree]; omega)) hc
  have h₂ : ∑ i ∈ Finset.Ico m n, g i ≤ C*2 := by
    have hu := (hasSum_geometric_of_lt_one (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num))
    have hv : ∑ i ∈ Finset.range (n-m), (1/2:ℝ)^i ≤ 2 := by
      apply le_trans (hu.summable.sum_le_tsum (Finset.range (n-m)) (fun _ _ => by positivity))
      rw [hu.tsum_eq]
      norm_num
    rw [Finset.sum_Ico_eq_sum_range]
    apply le_trans _ (mul_le_mul_of_nonneg_left hv hc)
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i hi
    have h := Finset.mem_range.mp hi
    have hh : m+i < n := by omega
    simpa [g,hh] using hr ⟨m+i,hh⟩ (by simp)
  linarith only [h₁,h₂]

theorem weighted_rows (hd : Width δ) (hc : 0 ≤ C) (hu : FastUpper δ C U)
    (hx : PositiveLower X) (hy : PositiveLower Y)
    (hX : conditioned (X*Xᵀ) (2*C)) (hY : conditioned (Y*Yᵀ) (2*C))
    (hf : Y*Yᵀ-X*Xᵀ = U*contrastH n m*Uᵀ) (hn : halfUp m ≤ n) :
    (∑ i : Fin n, scale δ i ^ 2 * lenSq ((Y-X) i)) ≤ 4*(rowConstant C*qScale δ m ^ 2) := by
  have hp : 0 ≤ rowConstant C := by unfold rowConstant; positivity
  apply row_sum_bound _ (by positivity) hn
  · intro i hi
    apply (row_early hd hc hu hx hy hX hY hf i hi).trans
    rw [mul_assoc (rowConstant _ * _)]
    exact mul_le_mul_of_nonneg_left (geometric_small _) (by positivity)
  · intro i hi
    apply (mul_le_mul_of_nonneg_left (row_late hc hX hY i) (sq_nonneg _)).trans
    have hs := scale_geom hd.1 (R:=1/2) (by linarith [hd.2]) hi
    have he := pow_le_pow_left₀ (scale_pos hd.1 _).le hs 2
    rw [mul_pow] at he
    have hl := pow_le_of_le_one (pow_nonneg (by norm_num : (0:ℝ) ≤ 1/2) (i.val-halfUp m))
      (pow_le_one₀ (by norm_num) (by norm_num)) (by decide : 2 ≠ 0)
    apply (mul_le_mul_of_nonneg_right (he.trans
      (mul_le_mul_of_nonneg_left hl (sq_nonneg _))) hp).trans_eq
    unfold qScale
    ring

end Img.Proofs
