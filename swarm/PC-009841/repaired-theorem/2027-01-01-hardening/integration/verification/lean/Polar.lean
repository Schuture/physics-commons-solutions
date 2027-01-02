import Mathlib.Analysis.Complex.Norm
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-!
The finite polar estimate used for D1 in the W2 proof. The analytic
inputs about the empirical spin weights are separate hypotheses of D1.
We prove the fourth-order remainder in the normalized off-diagonal
product. No Taylor remainder for a complex polar decomposition is assumed.
-/

namespace W2

open scoped ComplexConjugate

def transverse (a d : ℝ) (b f : ℂ) : ℂ := a * f + b * d

def offProduct (c s : ℝ) (f h : ℂ) : ℂ :=
  ((c : ℂ) * f + s * h) * (-(c : ℂ) * (conj f) + s * (conj h))

theorem transverse_sq (a d : ℝ) (b f : ℂ) :
    ‖transverse a d b f‖ ^ 2 + ‖(conj b) * f - a * (d : ℂ)‖ ^ 2 =
    (a ^ 2 + ‖b‖ ^ 2) * (‖f‖ ^ 2 + d ^ 2) := by
  simp only [transverse, Complex.sq_norm, Complex.normSq_apply, Complex.mul_re,
    Complex.mul_im, Complex.conj_re, Complex.conj_im, Complex.add_re, Complex.add_im,
    Complex.sub_re, Complex.sub_im, Complex.ofReal_re, Complex.ofReal_im]
  ring

theorem transverse_le (a d : ℝ) (b f : ℂ)
    (hb : a ^ 2 + ‖b‖ ^ 2 = 1) (hf : ‖f‖ ^ 2 + d ^ 2 = 1) :
    ‖transverse a d b f‖ ≤ 1 := by
  have eq := transverse_sq a d b f
  rw [hb, hf, one_mul] at eq
  apply le_of_sq_le_sq _ zero_le_one
  nlinarith [sq_nonneg ((‖conj b * f - a * (d : ℂ)‖ : ℝ))]

theorem exact_real (c s : ℝ) (f h : ℂ) :
    (offProduct c s f h).re = -c ^ 2 * ‖f‖ ^ 2 + s ^ 2 * ‖h‖ ^ 2 := by
  simp only [offProduct, Complex.mul_re, Complex.mul_im, Complex.conj_re,
    Complex.conj_im, Complex.add_re, Complex.add_im, Complex.neg_re,
    Complex.neg_im, Complex.ofReal_re, Complex.ofReal_im, Complex.sq_norm,
    Complex.normSq_apply]
  ring

theorem abs_product (c s : ℝ) (f h : ℂ)
    (hc : 0 ≤ c) (hc' : c ≤ 2) (hs : 0 ≤ s) (hh : ‖h‖ ≤ 1) :
    ‖offProduct c s f h‖ ≤ (2 * ‖f‖ + s) ^ 2 := by
  have first : c * ‖f‖ + s * ‖h‖ ≤ 2 * ‖f‖ + s := by
    linarith [mul_le_mul_of_nonneg_right hc' (norm_nonneg f),
      mul_le_mul_of_nonneg_left hh hs]
  have lp : ‖(c : ℂ) * f + s * h‖ ≤ 2 * ‖f‖ + s := by
    apply (norm_add_le _ _).trans
    simpa only [Complex.norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hc,
      abs_of_nonneg hs] using first
  have rp : ‖-(c : ℂ) * conj f + s * conj h‖ ≤ 2 * ‖f‖ + s := by
    apply (norm_add_le _ _).trans
    simpa only [Complex.norm_mul, norm_neg, Complex.norm_conj, Complex.norm_real,
      Real.norm_eq_abs, abs_of_nonneg hc, abs_of_nonneg hs] using first
  rw [offProduct, Complex.norm_mul, sq]
  exact mul_le_mul lp rp (norm_nonneg _) (by positivity)

theorem normalized_real (q : ℂ) (hq : ‖q‖ ≤ 1/2) :
    (q / (1 + q)).re ≤ q.re + 2 * ‖q‖ ^ 2 := by
  have hd : (1 : ℝ) / 2 ≤ ‖1 + q‖ := by
    have t := norm_sub_norm_le (1 : ℂ) (-q)
    rw [norm_neg, sub_neg_eq_add] at t
    have hone : ‖(1 : ℂ)‖ = 1 := by simpa using (Complex.norm_real 1)
    rw [hone] at t
    linarith
  have hd' : 0 < ‖1 + q‖ := by linarith
  have hn : (1 + q) ≠ 0 := norm_pos_iff.mp hd'
  have diff : q / (1 + q) - q = -q^2 / (1 + q) := by
    field_simp
    ring
  have bound : ‖q / (1 + q) - q‖ ≤ 2 * ‖q‖ ^ 2 := by
    rw [diff, Complex.norm_div, norm_neg, Complex.norm_pow, div_le_iff₀ hd']
    linarith [mul_le_mul_of_nonneg_left hd (sq_nonneg ‖q‖)]
  have t := (Complex.re_le_norm _).trans bound
  rw [Complex.sub_re] at t
  linarith

/-- In the paper c = cosh(σ/2), s = sinh(σ/2), d = √(1 - ω²),
    ‖f‖ = ω and v = q/(1+q). The error in the real part is quartic. -/
theorem polar_fourth_order (c s a d : ℝ) (b f : ℂ)
    (hc : 1 ≤ c) (hc' : c ≤ 2) (hs : 0 ≤ s)
    (hb : a ^ 2 + ‖b‖ ^ 2 = 1) (hf : ‖f‖ ^ 2 + d ^ 2 = 1)
    (small : 2 * ‖f‖ + s ≤ 1/2) :
    let q := offProduct c s f (transverse a d b f)
    (q / (1 + q)).re ≤ s ^ 2 - ‖f‖ ^ 2 + 2 * (2 * ‖f‖ + s) ^ 4 := by
  let h := transverse a d b f
  let q := offProduct c s f h
  have hh := transverse_le a d b f hb hf
  have hn : ‖q‖ ≤ (2 * ‖f‖ + s) ^ 2 :=
    abs_product c s f h (by linarith) hc' hs hh
  have hq : ‖q‖ ≤ 1/2 := by
    apply hn.trans
    have l := pow_le_pow_left₀ (by positivity) small 2
    linarith
  have r : q.re ≤ s^2 - ‖f‖^2 := by
    rw [show q = offProduct c s f h by rfl, exact_real]
    have h2 : ‖h‖ ^ 2 ≤ 1 ^ 2 := pow_le_pow_left₀ (norm_nonneg _) hh 2
    have c2 : (1 : ℝ) ^ 2 ≤ c ^ 2 := pow_le_pow_left₀ zero_le_one hc 2
    linarith [mul_le_mul_of_nonneg_right c2 (sq_nonneg ‖f‖),
      mul_le_mul_of_nonneg_left h2 (sq_nonneg s)]
  have p : ‖q‖ ^ 2 ≤ (2 * ‖f‖ + s) ^ 4 := by
    convert pow_le_pow_left₀ (norm_nonneg _) hn 2 using 1
    ring
  change (q / (1 + q)).re ≤ _
  linarith [normalized_real q hq]

#print axioms polar_fourth_order

end W2

