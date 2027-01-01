import ImgDefs.Detector
import ImgProofs.Basic

noncomputable section
namespace Img.Proofs

theorem sqrt_lipschitz_sq {u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) :
    (Real.sqrt u - Real.sqrt v)^2 ≤ |u-v| := by
  have h1 := Real.sq_sqrt hu
  have h2 := Real.sq_sqrt hv
  rcases le_total u v with h|h
  · rw [abs_of_nonpos (sub_nonpos.mpr h)]
    nlinarith [mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt h) (Real.sqrt_nonneg u)]
  · rw [abs_of_nonneg (sub_nonneg.mpr h)]
    nlinarith [mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt h) (Real.sqrt_nonneg v)]

theorem sqrt_residual {u v a b : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (he : u-v = a+b)
    (hz : v = 0 → a = 0) :
    (Real.sqrt u - Real.sqrt v)^2 ≤ 4*a^2/v + 2*|b| := by
  rcases eq_or_lt_of_le hv with h|h
  · rw [hz h.symm, zero_add] at he
    have hl := sqrt_lipschitz_sq hu hv
    rw [he] at hl
    rw [← h] at hl ⊢
    rw [div_zero]
    linarith [abs_nonneg b]
  by_cases hh : |u-v| ≤ 2*|a|
  · apply le_add_of_le_of_nonneg _ (by positivity)
    rw [le_div_iff₀ h]
    have ht : v ≤ (Real.sqrt u + Real.sqrt v)^2 := by
      nlinarith [Real.sq_sqrt hv, mul_nonneg (Real.sqrt_nonneg u) (Real.sqrt_nonneg v),
        sq_nonneg (Real.sqrt u)]
    apply (mul_le_mul_of_nonneg_left ht (sq_nonneg _)).trans
    rw [← mul_pow, show (Real.sqrt u - Real.sqrt v) * (Real.sqrt u + Real.sqrt v) = (Real.sqrt u)^2 - (Real.sqrt v)^2 by ring, Real.sq_sqrt hu, Real.sq_sqrt hv]
    have := pow_le_pow_left₀ (abs_nonneg _) hh 2
    rw [sq_abs, mul_pow, sq_abs] at this
    linarith
  · have hl := sqrt_lipschitz_sq hu hv
    have hb := abs_add_le a b
    rw [he] at hl hh
    linarith [show 0 ≤ 4*a^2/v by positivity]

theorem two_terms {a b r s : ℝ} (hr : 0 ≤ r) (hs : 0 ≤ s)
    (ha : r = 0 → a = 0) (hb : s = 0 → b = 0) :
    4 * (a+b)^2 / (r+s) ≤ 8 * (a^2/r + b^2/s) := by
  have h₁ : a^2 / (r+s) ≤ a^2/r := by
    rcases eq_or_lt_of_le hr with h|h
    · simp [ha h.symm]
    exact div_le_div_of_nonneg_left (sq_nonneg _) h (le_add_of_nonneg_right hs)
  have h₂ : b^2 / (r+s) ≤ b^2/s := by
    rcases eq_or_lt_of_le hs with h|h
    · simp [hb h.symm]
    exact div_le_div_of_nonneg_left (sq_nonneg _) h (le_add_of_nonneg_left hr)
  have h := div_le_div_of_nonneg_right (show 4*(a+b)^2 ≤ 8*(a^2+b^2) by
    nlinarith [sq_nonneg (a-b)]) (add_nonneg hr hs)
  rw [mul_div_assoc, mul_div_assoc, add_div] at h
  rw [mul_div_assoc]
  linarith

theorem dark_bound {X : Type} [Fintype X] {p q a b e : X → ℝ} {z A B E : ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (hz : 0 ≤ z)
    (he : ∀ x, p x - q x = a x + b x + e x)
    (hac : ∀ x, q x = 0 → a x = 0)
    (ha : ∑ x, a x ^ 2 / q x ≤ A)
    (hb : (∑ x, |b x|)^2 ≤ z*B)
    (hr : ∑ x, |e x| ≤ E) (hB : 0 ≤ B) :
    darkDistance p q z ≤ 8*(A+B) + 2*E := by
  have hbs : ∑ x, b x^2 ≤ z * B := by
    simpa only [sq_abs] using
      (Finset.sum_sq_le_sq_sum_of_nonneg (fun x _ => abs_nonneg (b x))).trans hb
  have h0 (x) (h : z = 0) : b x = 0 := by
    have hx : b x ^ 2 ≤ z*B := (Finset.single_le_sum (f := fun y => b y^2)
      (fun y _ => sq_nonneg _) (Finset.mem_univ x)).trans hbs
    rw [h] at hx
    nlinarith
  have hb' : ∑ x, b x^2/z ≤ B := by
    rcases eq_or_lt_of_le hz with h|h
    · simpa [← h] using hB
    simp only [div_eq_mul_inv, ← Finset.sum_mul]
    rw [← div_eq_mul_inv]
    exact (div_le_iff₀ h).mpr (by rw [mul_comm]; exact hbs)
  have hf (x : X) : (Real.sqrt (p x + z) - Real.sqrt (q x + z))^2 ≤
      8*(a x ^ 2/q x + b x ^ 2/z) + 2*|e x| := by
    have hzero (h : q x + z = 0) : a x + b x = 0 := by
      rw [hac x (by linarith [hq.nonneg x]), h0 x (by linarith [hq.nonneg x]),add_zero]
    exact (sqrt_residual (add_nonneg (hp.nonneg x) hz) (add_nonneg (hq.nonneg x) hz)
      (by linarith [he x] : p x + z - (q x + z) = (a x + b x) + e x) hzero).trans
        (add_le_add_left (two_terms (hq.nonneg x) hz (hac x) (h0 x)) _)
  unfold darkDistance
  apply (Finset.sum_le_sum (s := Finset.univ) (fun x _ => hf x)).trans
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum]
  linarith

end Img.Proofs
