import ImgDefs.Sharp
import ImgProofs.Moments

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {X J : Type}

theorem lenSq_nn (x : Vec m) : 0 ≤ lenSq x :=
  Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem len_nn (x : Vec m) : 0 ≤ len x := Real.sqrt_nonneg _

theorem len_sq (x : Vec m) : len x ^ 2 = lenSq x := Real.sq_sqrt (lenSq_nn x)

theorem len_le_abs (x : Vec m) : len x ≤ ∑ j, |x j| :=
  Real.sqrt_le_iff.mpr ⟨Finset.sum_nonneg (fun _ _ => abs_nonneg _), sum_sq_abs _ x⟩

theorem dot_sq (v x : Vec m) : dot v x ^ 2 ≤ lenSq v * lenSq x :=
  Finset.sum_mul_sq_le_sq_mul_sq _ v x

theorem abs_dot (v x : Vec m) : |dot v x| ≤ len v * len x :=
  le_of_sq_le_sq (by rw [sq_abs, mul_pow, len_sq, len_sq]; exact dot_sq _ _)
    (mul_nonneg (len_nn v) (len_nn x))

theorem len_linear [Fintype J] (w : J → Vec m) (a : J → ℝ) :
    len (fun j => ∑ i, w i j * a i) ≤ ∑ i, len (w i) * |a i| := by
  let v : Vec m := fun j => ∑ i, w i j * a i
  change len v ≤ _
  rcases (len_nn v).eq_or_lt with hv|hv
  · rw [← hv]
    exact Finset.sum_nonneg fun i _ => mul_nonneg (len_nn _) (abs_nonneg _)
  apply le_of_mul_le_mul_right _ hv
  calc
    _ = ∑ i, dot (w i) v * a i := by
      rw [← sq, len_sq]
      change (∑ j, v j ^ 2) = _
      simp_rw [sq]
      conv_lhs =>
        arg 2
        ext j
        lhs
        unfold v
      simp only [dot, Finset.sum_mul]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => mul_right_comm _ _ _
    _ ≤ _ := by
      rw [Finset.sum_mul]
      refine Finset.sum_le_sum fun i _ => (le_abs_self _).trans ?_
      rw [abs_mul, mul_right_comm (len _)]
      exact mul_le_mul_of_nonneg_right (abs_dot _ _) (abs_nonneg _)

theorem lenSq_add_le (x y : Vec m) :
    lenSq (fun j => x j + y j) ≤ 2 * (lenSq x + lenSq y) := by
  rw [lenSq, lenSq, lenSq, ← Finset.sum_add_distrib, Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => by nlinarith [sq_nonneg (x i - y i)]

theorem matrix_sq (R : Square m) (x : Vec m) :
    lenSq (fun j => dot (R j) x) ≤ (∑ j, lenSq (R j)) * lenSq x := by
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum fun _ _ => dot_sq _ _

theorem risk_len [Fintype X] (p : X → ℝ) (f : X → Vec m) (b : Vec m) :
    risk p f b = ev p (fun x => lenSq (fun j => f x j - b j)) := rfl

theorem linear_mean [Fintype X] {p : X → ℝ} (hp : IsLaw p) (Z : X → Vec m) (R : Square m)
    (b : Vec m) (j : Fin m) :
    mean p (linearReadout Z R b) j = b j + dot (R j) (mean p Z) := by
  simp only [mean, linearReadout, ev_add, ev_const hp, dot, ev_sum, ev_mul]

theorem linear_var [Fintype X] {p : X → ℝ} (hp : IsLaw p) (Z : X → Vec m) (R : Square m)
    (b : Vec m) {C : ℝ} (hZ : ∀ v, ev p (fun x => dot v (Z x) ^ 2) ≤ C * lenSq v) :
    variance p (linearReadout Z R b) ≤ C * ∑ i, lenSq (R i) := by
  rw [Finset.mul_sum]
  refine var_le_coords hp _ b _ fun j => ?_
  simpa only [linearReadout, add_sub_cancel_left] using hZ (R j)

end Img.Proofs
