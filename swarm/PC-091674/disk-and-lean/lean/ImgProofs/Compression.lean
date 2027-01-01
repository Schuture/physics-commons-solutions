import ImgProofs.CompressTerm
import ImgProofs.Leading

noncomputable section
namespace Img.Proofs
open Real Matrix
variable {n m h : ℕ} {δ C : ℝ} {U H : Mat n}

theorem compress_entry (hd : Width δ) (hc : 0 ≤ C) (hu : FastUpper δ C U) (he : supportH m H)
    (hh : h < halfUp m) (i j : Fin n) (hi : i.val ≤ h) (hj : j.val ≤ h) :
    |(U * H * Uᵀ) i j| ≤ 2646*C^2*compressScale m h δ*(1/2:ℝ)^(halfUp m-h) *
      ((7/10:ℝ)^(h-i.val)*(7/10:ℝ)^(h-j.val)) := by
  let B := 6*C^2*compressScale m h δ*(1/2:ℝ)^(halfUp m-h) *
      ((7/10:ℝ)^(h-i.val)*(7/10:ℝ)^(h-j.val))
  have hp := positive_compress hd m h
  have hb : 0 ≤ B := by unfold B; positivity
  simp only [Matrix.mul_apply,transpose_apply,Finset.sum_mul]
  calc
    _ ≤ ∑ b : Fin n, ∑ a : Fin n, B * upperWeight i a * upperWeight j b := by
      apply (Finset.abs_sum_le_sum_abs _ _).trans
      refine Finset.sum_le_sum fun b _ => (Finset.abs_sum_le_sum_abs _ _).trans ?_
      exact Finset.sum_le_sum fun a _ => comp_term hd hc hu he hh i j a b hi hj
    _ ≤ B*21*21 := by
      simp only [← Finset.sum_mul,← Finset.mul_sum]
      apply mul_le_mul _ (upper_sum _ _) (Finset.sum_nonneg fun _ _ => upper_nn _ _)
        (by positivity)
      exact mul_le_mul_of_nonneg_left (upper_sum _ _) hb
    _ = _ := by unfold B; ring

theorem hs_l1 (X : Mat n) : hsSq X ≤ (∑ i, ∑ j, |X i j|)^2 := by
  apply le_trans _ (sum_sq_le_l1_sq _ (fun i => ∑ j, |X i j|)
    (fun _ => Finset.sum_nonneg fun _ _ => abs_nonneg _))
  exact Finset.sum_le_sum fun i _ => sum_sq_abs _ (X i)

/-- (S:Fh), squared, on every finite leading section. -/
theorem compress_hs (hd : Width δ) (hc : 0 ≤ C) (hu : FastUpper δ C U) (he : supportH m H)
    (hh : h < halfUp m) (hn : h < n) :
    hsSq (firstBlock (h+1) hn (U * H * Uᵀ)) ≤
      (42336*C^2*compressScale m h δ*(1/2:ℝ)^(halfUp m-h))^2 := by
  apply (hs_l1 _).trans
  apply pow_le_pow_left₀ (Finset.sum_nonneg fun _ _ =>
    Finset.sum_nonneg fun _ _ => abs_nonneg _)
  let B := 2646*C^2*compressScale m h δ*(1/2:ℝ)^(halfUp m-h)
  have hp := positive_compress hd m h
  have hb : 0 ≤ B := by unfold B; positivity
  calc
    _ ≤ ∑ i : Fin (h+1), ∑ j : Fin (h+1), B*((7/10:ℝ)^(h-i.val)*(7/10:ℝ)^(h-j.val)) := by
      refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => ?_
      exact compress_entry hd hc hu he hh (Fin.castLE hn i) (Fin.castLE hn j)
        (Nat.le_of_lt_succ i.isLt) (Nat.le_of_lt_succ j.isLt)
    _ ≤ B*(4*4) := by
      simp only [← Finset.mul_sum,← Finset.sum_mul]
      apply mul_le_mul_of_nonneg_left _ hb
      exact mul_le_mul (down_sum h) (down_sum h)
        (Finset.sum_nonneg fun _ _ => by positivity) (by norm_num)
    _ = _ := by unfold B; ring

end Img.Proofs
