import ImgDefs.Explicit

noncomputable section
namespace Img.Proofs
open Complex (I)
variable {a m r : ℕ} {q h δ τ : ℝ}

theorem phase_split (hr : r ≤ a) (t : ℝ) :
    phase a r t =
      Complex.exp (-(t:ℂ)*I) ^ r * Complex.exp ((t:ℂ)*I) ^ (a-r) := by
  rw [phase, ← Complex.exp_nat_mul, ← Complex.exp_nat_mul, ← Complex.exp_add]
  congr 1
  unfold freq
  push_cast [Nat.cast_sub hr]
  ring

/-- Complex binomial expansion (S:binom). -/
theorem binomial (q u : ℝ) (a : ℕ) :
    (↑(warp q u) : ℂ)^a =
      ∑ r ∈ Finset.range (a+1), coeff q a r * phase a r (q*u) := by
  let t : ℂ := ↑(q*u)
  have hs : (↑(warp q u) : ℂ) = (-I / (2 * ↑(Real.sin q))) *
      (-Complex.exp (-t*I) + Complex.exp (t*I)) := by
    rw [warp, Complex.ofReal_div, Complex.ofReal_sin, Complex.sin]
    change (Complex.exp (-t*I) - Complex.exp (t*I)) * I / 2 / ↑(Real.sin q) = _
    ring
  rw [hs, mul_pow, add_pow, Finset.mul_sum]
  refine Finset.sum_congr rfl fun r hr => ?_
  rw [coeff, phase_split (Nat.le_of_lt_succ (Finset.mem_range.mp hr)), neg_eq_neg_one_mul
    (Complex.exp (-t*I)), mul_pow]
  dsimp [t]
  ring

theorem norm_coeff (hs : 0 < Real.sin q) (a r : ℕ) :
    ‖coeff q a r‖ = (2 * Real.sin q)⁻¹ ^ a * Nat.choose a r := by
  simp [coeff, -Complex.ofReal_sin, norm_pow, abs_of_pos hs, one_div]

theorem binomial_norm (hs : 0 < Real.sin q) (a : ℕ) :
    ∑ r ∈ Finset.range (a+1), ‖coeff q a r‖ = (Real.sin q)⁻¹ ^ a := by
  simp only [norm_coeff hs, ← Finset.mul_sum, ← Nat.cast_sum, Nat.sum_range_choose]
  push_cast
  rw [← mul_pow, mul_inv_rev, mul_assoc, inv_mul_cancel₀ (by norm_num : (2:ℝ) ≠ 0), mul_one]

theorem step_range (hm : 0 < m) (ht : Tolerance τ) :
    0 < stepH τ m ∧ m * stepH τ m ≤ 1/3 := by
  have ht' := ht.1
  have hm' : (0:ℝ) < m := by positivity
  rw [stepH, mul_div_cancel₀ _ hm'.ne']
  exact ⟨by positivity, Real.sqrt_le_iff.mpr ⟨by norm_num, by linarith [ht.2]⟩⟩

theorem angle_sin (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    0 < Real.sin (angle δ τ m) := by
  have ⟨hh,hr⟩ := step_range hm ht
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hd' := hd.1
  have hh' : stepH τ m ≤ 1/3 := by nlinarith
  unfold angle
  apply Real.sin_pos_of_pos_of_lt_pi (by positivity)
  nlinarith [hd.2, Real.two_le_pi]

theorem denominator (hh : 0 < h) (hmh : m*h ≤ 1/3) (ha : a ≤ m) (hr : r ≤ a) :
    1/2 ≤ transfer h a r := by
  have har : (r:ℝ) ≤ a := by exact_mod_cast hr
  have ham : (a:ℝ) ≤ m := by exact_mod_cast ha
  have hfreq : |freq a r| ≤ m := abs_le.mpr (by unfold freq; constructor <;> linarith)
  unfold transfer
  linarith [mul_le_mul_of_nonneg_right hfreq hh.le]

theorem cam_bound (hs : 0 < Real.sin q) (hh : 0 < h) (hmh : m*h ≤ 1/3)
    (ha : a ≤ m) (x : ℝ) :
    |camValue h q a x| ≤ 2 * (Real.sin q)⁻¹ ^ m := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  calc
    _ ≤ ∑ r ∈ Finset.range (a+1), 2 * ‖coeff q a r‖ := by
      refine Finset.sum_le_sum fun r hr => ?_
      have hb := denominator hh hmh ha (Nat.le_of_lt_succ (Finset.mem_range.mp hr))
      have hi : 0 < transfer h a r := by linarith
      rw [abs_div, abs_of_pos hi, div_le_iff₀ hi]
      apply (Complex.abs_re_le_norm _).trans
      rw [norm_mul, phase, Complex.norm_exp_ofReal_mul_I, mul_one]
      nlinarith [norm_nonneg (coeff q a r)]
    _ = 2 * (Real.sin q)⁻¹ ^ a := by rw [← Finset.mul_sum, binomial_norm hs]
    _ ≤ _ := by
      have hi : 1 ≤ (Real.sin q)⁻¹ := (one_le_inv₀ hs).mpr (Real.sin_le_one _)
      exact mul_le_mul_of_nonneg_left (pow_le_pow_right₀ hi ha) (by norm_num)

end Img.Proofs
