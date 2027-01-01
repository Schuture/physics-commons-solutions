import ImgProofs.LowerTriangle
import ImgProofs.Cholesky

noncomputable section
namespace Img.Proofs
open Matrix
variable {m n : ℕ} {C : ℝ} {X Y : Mat m}

theorem first_zero (hn : n ≤ m) (hx : PositiveLower X) (i : Fin n)
    (j : Fin m) (hj : j ∉ Set.range (Fin.castLE hn)) : X (Fin.castLE hn i) j = 0 := by
  have h : n ≤ j.val := le_of_not_gt fun h => hj ⟨⟨j,h⟩,rfl⟩
  exact hx.triangle (i:=Fin.castLE hn i) (j:=j) (show i.val < j.val from lt_of_lt_of_le i.isLt h)

theorem first_root (hn : n ≤ m) (hx : PositiveLower X) :
    PositiveLower (firstBlock n hn X) ∧
    firstBlock n hn X * (firstBlock n hn X)ᵀ = firstBlock n hn (X*Xᵀ) := by
  refine ⟨⟨fun i j h => hx.triangle (i:=Fin.castLE hn i) (j:=Fin.castLE hn j) h,
    fun i => hx.positive _⟩,?_⟩
  ext i j
  simp only [firstBlock,Matrix.mul_apply,submatrix_apply,transpose_apply]
  exact Fintype.sum_of_injective _ (Fin.castLE_injective hn) _ _
    (fun k hk => by rw [first_zero hn hx i k hk,zero_mul]) (fun _ => rfl)

theorem first_condition (hn : n ≤ m) (hx : conditioned X C) :
    conditioned (firstBlock n hn X) C := by
  intro v
  let w : Vec m := fun i => if h : i.val < n then v ⟨i,h⟩ else 0
  have hw (i : Fin n) : w (Fin.castLE hn i) = v i := dite_eq_left i.isLt
  have hz (i : Fin m) (hi : i ∉ Set.range (Fin.castLE hn)) : w i = 0 :=
    dite_eq_right fun h => hi ⟨⟨i,h⟩,rfl⟩
  have he : lenSq v = lenSq w := Fintype.sum_of_injective _ (Fin.castLE_injective hn) _ _
    (fun i hi => by simp [hz i hi]) (fun i => by rw [hw])
  have hf : formVal (firstBlock n hn X) v = formVal X w := by
    simp only [formVal,Matrix.mulVec,dotProduct,firstBlock,submatrix_apply]
    refine Fintype.sum_of_injective _ (Fin.castLE_injective hn) _ _
      (fun i hi => by simp [hz i hi]) (fun i => ?_)
    rw [hw]
    congr 1
    exact Fintype.sum_of_injective _ (Fin.castLE_injective hn) _ _
      (fun j hj => by simp [hz j hj]) (fun j => by rw [hw])
  rw [he,hf]
  exact hx w

theorem cholesky_row (hc : 0 ≤ C) (hx : PositiveLower X) (hy : PositiveLower Y)
    (hX : conditioned (X*Xᵀ) C) (hY : conditioned (Y*Yᵀ) C) (i : Fin m) :
    lenSq ((Y-X) i) ≤ C^3 * hsSq (firstBlock (i.val+1) i.isLt (Y*Yᵀ-X*Xᵀ)) := by
  let n := i.val+1
  let j : Fin n := ⟨i,lt_add_one _⟩
  obtain ⟨ha,hea⟩ := first_root (n:=n) i.isLt hx
  obtain ⟨hb,heb⟩ := first_root (n:=n) i.isLt hy
  have h := cholesky_lipschitz hc ha hb (by rw [hea]; exact first_condition _ hX)
    (by rw [heb]; exact first_condition _ hY)
  rw [hea,heb] at h
  refine le_trans ?_ h
  apply le_trans _ (Finset.single_le_sum (f:=fun j =>
    lenSq ((firstBlock n i.isLt Y-firstBlock n i.isLt X) j)) (fun _ _ => lenSq_nn _)
    (Finset.mem_univ j))
  apply le_of_eq
  symm
  apply Fintype.sum_of_injective _ (Fin.castLE_injective (show n ≤ m from i.isLt))
  · intro k hk
    have h₁ : X i k=0 := first_zero _ hx j k hk
    have h₂ : Y i k=0 := first_zero _ hy j k hk
    simp [h₁,h₂]
  · intro k
    rfl

end Img.Proofs
