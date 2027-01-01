import ImgDefs.PupilPair
import ImgProofs.WeightedRows

noncomputable section
namespace Img.Proofs
open Matrix Real
variable {n m : ℕ} {δ C : ℝ}

theorem pur_cost_pos (hc : 0 < C) : 0 < purCost C := by unfold purCost; positivity

def purifiedBlock (P : PupilLU n δ C) (R : Mat n) :=
  P.L * diagonal (fun i : Fin n => scale δ i * P.ω i) * R

theorem block_gram (P : PupilLU n δ C) (R : Mat n) {s : Bool}
    (hr : R*Rᵀ = P.U*tiltGram n m s*P.Uᵀ) :
    purifiedBlock P R * (purifiedBlock P R)ᵀ = pupilState n m δ s := by
  unfold purifiedBlock pupilState
  rw [P.factor,transpose_mul,mul_assoc,← mul_assoc R,hr]
  simp only [transpose_mul,mul_assoc]

theorem block_distance (P : PupilLU n δ C) (hd : Width δ) (hc : 0 ≤ C)
    (hn : halfUp m ≤ n) {X Y : Mat n} (hx : PositiveLower X) (hy : PositiveLower Y)
    (hX : conditioned (X*Xᵀ) (2*C)) (hY : conditioned (Y*Yᵀ) (2*C))
    (hf : Y*Yᵀ-X*Xᵀ = P.U*contrastH n m*P.Uᵀ) :
    hsSq (purifiedBlock P Y - purifiedBlock P X) ≤ purCost C * qScale δ m ^ 2 := by
  rw [purifiedBlock,purifiedBlock,← Matrix.mul_sub,mul_assoc]
  apply (hs_left P.left _).trans
  let W := Y-X
  have he (i : Fin n) :
      lenSq ((diagonal (fun j : Fin n => scale δ j * P.ω j) * W) i) ≤
        C * (scale δ i ^ 2 * lenSq (W i)) := by
    simp only [lenSq,Matrix.diagonal_mul,mul_pow,← Finset.mul_sum]
    rw [mul_comm (scale δ i ^2),mul_assoc]
    exact mul_le_mul_of_nonneg_right (P.pivots i)
      (mul_nonneg (sq_nonneg _) (lenSq_nn _))
  have hu := Finset.sum_le_sum (s:=Finset.univ) (fun i _ => he i)
  rw [← Finset.mul_sum] at hu
  apply (mul_le_mul_of_nonneg_left hu hc).trans
  apply (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left
    (weighted_rows hd hc P.decay hx hy hX hY hf hn) hc) hc).trans_eq
  unfold purCost rowConstant
  ring

theorem finite_purification (P : PupilLU n δ C) (hm : 0 < m) (hd : Width δ)
    (hc : 0 < C) (hn : halfUp m ≤ n) :
    Nonempty (PupilPair n m δ (purCost C * qScale δ m ^ 2)) := by
  choose R h hR hcond using fun s => tilt_root hm hc P.right P.floor s
  refine ⟨⟨fun s => purifiedBlock P (R s),fun s => block_gram P _ (hR s),
    block_distance P hd hc.le hn (h false) (h true) (hcond false) (hcond true) ?_⟩⟩
  rw [hR,hR,← Matrix.sub_mul,← Matrix.mul_sub,contrast_matrix]

theorem pair_polar (X Y : Mat n) :
    hsSq (X-Y) = hsSq X + hsSq Y - 2*matPair X Y := by
  simp only [hsSq,lenSq,matPair,Matrix.sub_apply,Finset.mul_sum,← Finset.sum_add_distrib,
    ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  ring

end Img.Proofs
