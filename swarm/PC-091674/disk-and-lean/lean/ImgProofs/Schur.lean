import ImgProofs.SectionInverse

noncomputable section
namespace Img.Proofs
open Matrix Real
variable {m : ℕ} {A : Mat m} {C ρ t : ℝ}

theorem schur_sq (hc : 0 ≤ C) (h : rowBound A C) (g : rowBound Aᵀ C) :
    sqOpBound A (C^2) := by
  intro v
  have he (j : Fin m) : (v ᵥ* A) j ^ 2 ≤ C * ∑ i, v i ^ 2 * |A i j| := by
    let x := fun i => |v i| * √|A i j|
    let y := fun i => √|A i j|
    have hb : |(v ᵥ* A) j| ≤ dot x y := by
      refine (Finset.abs_sum_le_sum_abs (fun i => v i * A i j) Finset.univ).trans ?_
      exact Finset.sum_le_sum fun i _ => by
        simp only [x,y,mul_assoc,← sq,sq_sqrt (abs_nonneg _),abs_mul,le_refl]
    have hy : lenSq y ≤ C := by simpa [lenSq,y,sq_sqrt (abs_nonneg _)] using
      (show ∑ i, √|A i j| ^ 2 ≤ C by simpa [sq_sqrt (abs_nonneg _)] using g j)
    have hx : lenSq x = ∑ i, v i ^ 2 * |A i j| := by
      simp [lenSq,x,mul_pow,sq_abs,sq_sqrt (abs_nonneg _)]
    rw [← hx,mul_comm,← sq_abs]
    exact (pow_le_pow_left₀ (abs_nonneg _) hb 2).trans
      ((dot_sq x y).trans (mul_le_mul_of_nonneg_left hy (lenSq_nn x)))
  apply (Finset.sum_le_sum (s:=Finset.univ) fun j _ => he j).trans
  rw [← Finset.mul_sum,Finset.sum_comm,sq,mul_assoc]
  apply mul_le_mul_of_nonneg_left _ hc
  rw [lenSq,Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => by
    rw [← Finset.mul_sum,mul_comm C]
    exact mul_le_mul_of_nonneg_left (h i) (sq_nonneg _)

theorem rows_geo (hp : 0 ≤ C) (ht : 0 ≤ t) (hu : t < 1) (l : ℕ)
    (h : ∀ i j : Fin m, A i j ≠ 0 → l ≤ i.val-j.val+(j.val-i.val) ∧
      |A i j| ≤ C*t^(i.val-j.val+(j.val-i.val))) :
    rowBound A (2*(C*t^l/(1-t))) := by
  intro i
  let f (j : Fin m) := |A i j|
  let g (j : Fin m) := i.val-j.val+(j.val-i.val)-l
  have H (s : Finset (Fin m)) (hs : ∀ x ∈ s, ∀ y ∈ s, (i ≤ x ↔ i ≤ y)) :
      ∑ j ∈ s, f j ≤ C*t^l/(1-t) := by
    apply geo_sum _ _ g (by positivity) ht hu
    · intro x _ hx
      obtain ⟨hd,hx'⟩ := h _ _ (abs_ne_zero.mp hx)
      rw [mul_assoc,← pow_add,Nat.add_sub_of_le hd]
      exact hx'
    · intro x hxs hx y hys hy he
      have ha := (h i x (abs_ne_zero.mp hx)).1
      have hb := (h i y (abs_ne_zero.mp hy)).1
      have hc := hs x hxs y hys
      unfold g at he
      omega
  rw [two_mul,← Finset.sum_filter_add_sum_filter_not Finset.univ (fun j => i ≤ j)]
  exact add_le_add (H _ (fun _ hx _ hy => iff_of_true
    (Finset.mem_filter.mp hx).2 (Finset.mem_filter.mp hy).2))
    (H _ (fun _ hx _ hy => iff_of_false
      (Finset.mem_filter.mp hx).2 (Finset.mem_filter.mp hy).2))

theorem schur_geo (hp : 0 ≤ C) (ht : 0 ≤ t) (hu : t < 1) (l : ℕ)
    (h : ∀ i j : Fin m, A i j ≠ 0 → l ≤ i.val-j.val+(j.val-i.val) ∧
      |A i j| ≤ C*t^(i.val-j.val+(j.val-i.val))) (hb : 2*(C*t^l/(1-t)) ≤ ρ) :
    sqOpBound A (ρ^2) := by
  have h' := rows_geo (A:=Aᵀ) hp ht hu l (by
    intro i j hij
    rw [transpose_apply,Nat.add_comm]
    exact h j i hij)
  have h'' := rows_geo hp ht hu l h
  have ht' := sub_pos.mpr hu
  have hρ : 0 ≤ ρ := le_trans (by positivity) hb
  exact schur_sq hρ (fun i => (h'' i).trans hb) (fun i => (h' i).trans hb)

theorem schur_close (h : sqOpBound (A-1) ((1/2)^2)) :
    sqOpBound A 4 ∧ sqOpFloor A 4 := by
  have he (v : Vec m) : lenSq (v ᵥ* A) ≤ 2*(lenSq v + lenSq (v ᵥ* (A-1))) ∧
      lenSq v ≤ 2*(lenSq (v ᵥ* A) + lenSq (v ᵥ* (A-1))) := by
    simp only [vecMul_sub,vecMul_one,lenSq,Pi.sub_apply,← Finset.sum_add_distrib,Finset.mul_sum]
    constructor <;> apply Finset.sum_le_sum <;> intro i _
    · nlinarith [sq_nonneg (2*v i-(v ᵥ* A) i)]
    · nlinarith [sq_nonneg (2*(v ᵥ* A) i-v i)]
  exact ⟨fun v => by linarith [(he v).1,h v,lenSq_nn v],fun v => by linarith [(he v).2,h v]⟩

end Img.Proofs
