import ImgDefs.Inverse
import ImgProofs.Vector

/-! A finite maximum-coordinate proof of the inverse row bound.
No spectral condition and no assumption that the inverse exists. -/
noncomputable section
namespace Img.Proofs
variable {m : ℕ} {ρ : ℝ} {G A : Square m}

theorem abs_dot_row (r x : Vec m) {B : ℝ} (hx : ∀ i, |x i| ≤ B) :
    |dot r x| ≤ (∑ j, |r j|) * B := by
  rw [dot, Finset.sum_mul]
  exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => by
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (hx i) (abs_nonneg _))

theorem act_sub (G : Square m) (x y : Vec m) :
    act G (x-y) = act G x - act G y := by
  funext i
  simp [act, dot, mul_sub, Finset.sum_sub_distrib]

theorem near_lower (h : nearId G ρ) (hρ : ρ < 1) (x : Vec m) {B : ℝ}
    (hb : ∀ i, |act G x i| ≤ B) (i : Fin m) : |x i| ≤ B/(1-ρ) := by
  obtain ⟨s,_,hs⟩ := Finset.exists_max_image Finset.univ (fun j => |x j|)
    ⟨i, Finset.mem_univ _⟩
  have hxs (j : Fin m) : |x j| ≤ |x s| := hs j (Finset.mem_univ _)
  have he : dot (fun j => G s j - (if s=j then 1 else 0)) x = act G x s - x s := by
    simp [act, dot, sub_mul, ite_mul, Finset.sum_sub_distrib]
  have hd := (abs_dot_row (fun j => G s j - (if s=j then 1 else 0)) x hxs).trans
    (mul_le_mul_of_nonneg_right (h s) (abs_nonneg _))
  rw [he, abs_sub_comm] at hd
  have ht := abs_sub_le (x s) (act G x s) 0
  rw [sub_zero, sub_zero] at ht
  exact (hxs i).trans ((le_div_iff₀ (by linarith)).mpr (by linarith [hb s]))

theorem near_injective (h : nearId G ρ) (hρ : ρ < 1) : Function.Injective (act G) := by
  intro x y he
  have hz : ∀ i, |act G (x-y) i| ≤ 0 := by simp [act_sub, he]
  apply sub_eq_zero.mp
  funext i
  have hu := near_lower h hρ (x-y) hz i
  simpa using hu

theorem inverse_exists (h : nearId G ρ) (hρ : ρ < 1) : ∃ A, inversePair G A := by
  let T : Vec m →ₗ[ℝ] Vec m :=
    { toFun := act G
      map_add' := by intros; ext; simp [act, dot, mul_add, Finset.sum_add_distrib]
      map_smul' := by intros; ext; simp [act, dot, Finset.mul_sum, mul_left_comm] }
  have hsur : Function.Surjective (act G) :=
    LinearMap.surjective_of_injective (f := T) (near_injective h hρ)
  let e (j i : Fin m) : ℝ := if i=j then 1 else 0
  choose col hcol using fun j => hsur (e j)
  let B : Square m := fun i j => col j i
  have hr (x : Vec m) : act G (act B x) = x := by
    funext i
    calc
      _ = ∑ j, act G (col j) i * x j := by
        simp only [act, dot, B, Finset.mul_sum, Finset.sum_mul, mul_assoc]
        rw [Finset.sum_comm]
      _ = x i := by simp [hcol, e, ite_mul]
  exact ⟨B, fun x => near_injective h hρ (hr (act G x)), hr⟩

theorem inverse_rows (h : nearId G ρ) (hρ : ρ < 1) (ha : inversePair G A) :
    rowBound A (1/(1-ρ)) := by
  intro i
  let x (j : Fin m) : ℝ := if 0 ≤ A i j then 1 else -1
  have h₁ (j : Fin m) : |act G (act A x) j| ≤ 1 := by
    rw [ha.2]
    unfold x
    split <;> norm_num
  have h₂ : act A x i = ∑ j, |A i j| := by
    unfold act dot x
    refine Finset.sum_congr rfl fun j _ => ?_
    split
    · rename_i hj; rw [abs_of_nonneg hj, mul_one]
    · rename_i hj; rw [abs_of_neg (lt_of_not_ge hj), mul_neg_one]
  exact h₂.ge.trans ((le_abs_self _).trans (near_lower h hρ _ h₁ i))

theorem inverse_parity (hg : IsParity G) (ha : inversePair G A) : IsParity A := by
  intro i j hij
  let x (r : Fin m) : ℝ := if r=j then 1 else 0
  let y (r : Fin m) : ℝ := if r.val%2 = j.val%2 then act A x r else 0
  have he : act G y = x := by
    funext s
    by_cases h : s.val%2 = j.val%2
    · have hh : act G y s = act G (act A x) s := by
        change (∑ k, G s k * y k) = ∑ k, G s k * act A x k
        refine Finset.sum_congr rfl fun k _ => ?_
        by_cases hk : k.val%2 = j.val%2
        · simp [y, hk]
        · rw [hg s k (fun heq => hk (heq.symm.trans h)), zero_mul, zero_mul]
      rw [hh, ha.2]
    · have hs : s ≠ j := fun eq => h (by rw [eq])
      rw [show x s = 0 by simp [x, hs]]
      change (∑ k, G s k * y k) = 0
      refine Finset.sum_eq_zero fun k _ => ?_
      by_cases hk : k.val%2 = j.val%2
      · rw [hg s k (fun heq => h (heq.trans hk)), zero_mul]
      · simp [y, hk]
  have hcol : act A x = y := by rw [← ha.1 y, he]
  have h0 := congrFun hcol i
  simpa [y, hij, act, dot, x, mul_ite] using h0

theorem stable_inverse (h : ∀ i, ∑ j, |G i j - (if i=j then 1 else 0)| < 71/100) :
    ∃ A, inversePair G A ∧ rowBound A (1/(1-71/100)) := by
  have hnear : nearId G (71/100) := fun i => (h i).le
  obtain ⟨A,ha⟩ := inverse_exists hnear (by norm_num)
  exact ⟨A,ha,inverse_rows hnear (by norm_num) ha⟩

end Img.Proofs
