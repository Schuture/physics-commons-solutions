import Mathlib.RingTheory.RootsOfUnity.Complex
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic
open Finset
open scoped BigOperators
namespace Pressure.Time
noncomputable section
set_option maxHeartbeats 1600000
set_option maxRecDepth 5000
variable {n : ℕ} [NeZero n]

/- Exact finite-step frequency identities for (T3) and (T4). -/
def root (n : ℕ) := Complex.exp (2 * Real.pi * Complex.I / n)
def offset (n : ℕ) := Complex.exp (Real.pi * Complex.I / n)
def rot (k : Fin n) : ℂ := root n ^ k.val
def freq (j : Fin n) : ℂ := offset n * rot j

lemma primitive : IsPrimitiveRoot (root n) n :=
  Complex.isPrimitiveRoot_exp n (NeZero.ne n)

lemma norm_rot (k : Fin n) : ‖rot k‖ = 1 := by
  have ha : ‖root n‖ = 1 := by
    rw [root, show (2 * ↑Real.pi * Complex.I / (n : ℂ)) =
        ↑(2 * Real.pi / n : ℝ) * Complex.I by push_cast; ring]
    exact Complex.norm_exp_ofReal_mul_I _
  rw [rot, norm_pow, ha, one_pow]

lemma norm_freq (j : Fin n) : ‖freq j‖ = 1 := by
  have ha : ‖offset n‖ = 1 := by
    rw [offset, show (↑Real.pi * Complex.I / (n : ℂ)) =
        ↑(Real.pi / n : ℝ) * Complex.I by push_cast; ring]
    exact Complex.norm_exp_ofReal_mul_I _
  rw [freq, norm_mul, norm_rot, ha, mul_one]

lemma rot_add (j k : Fin n) : rot (j+k) = rot j * rot k := by
  rw [rot, Fin.val_add, ← pow_eq_pow_mod _ primitive.pow_eq_one, pow_add]
  rfl

lemma freq_add (j k : Fin n) : freq (j+k) = freq j * rot k := by
  rw [freq, rot_add, ← mul_assoc, freq]

lemma freq_pow (j : Fin n) : freq j ^ n = -1 := by
  have hn : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne n)
  rw [freq, mul_pow, rot, ← pow_mul, pow_mul', primitive.pow_eq_one, one_pow, mul_one,
    offset, ← Complex.exp_nat_mul, mul_div_cancel₀ _ hn, Complex.exp_pi_mul_I]

lemma sum_pow_zero (m : ℕ) (h : ¬ n ∣ m) :
    (∑ j : Fin n, freq j ^ m) = 0 := by
  have ht : root n ^ m ≠ 1 := mt (primitive.dvd_of_pow_eq_one m) h
  calc
    _ = offset n ^ m * ∑ i ∈ range n, (root n ^ m) ^ i := by
      rw [sum_range, Finset.mul_sum]
      apply sum_congr rfl
      intro j _
      rw [freq, mul_pow, rot, ← pow_mul, pow_mul']
    _ = 0 := by
      rw [geom_sum_eq ht, ← pow_mul, pow_mul', primitive.pow_eq_one, one_pow]
      simp

def prop (Δ a : ℂ) (j : Fin n) : ℂ := Δ / (freq j - a)
def occ (n : ℕ) (a : ℂ) : ℂ := a^n / (1 + a^n)
lemma admissible {a : ℝ} (ha : 0 ≤ a) : 1 + (a : ℂ)^n ≠ 0 := by
  exact_mod_cast (show 1 + a^n ≠ 0 by positivity)

lemma pole_ne {a : ℂ} (ha : 1 + a^n ≠ 0) (j : Fin n) : freq j - a ≠ 0 := by
  intro hz
  apply ha
  rw [← sub_eq_zero.mp hz, freq_pow, add_neg_cancel]

theorem finite_prop {a : ℂ} (ha : 1 + a^n ≠ 0) (Δ : ℂ) (j : Fin n) :
    prop Δ a j = -Δ / (1 + a^n) *
      ∑ i : Fin n, freq j ^ i.val * a ^ (n-1-i.val) := by
  have h := geom_sum₂_mul (freq j) a n
  rw [sum_range, freq_pow] at h
  rw [prop, div_eq_iff (pole_ne ha j), mul_assoc, h]
  field_simp
  ring

theorem prop_sum {a : ℂ} (ha : 1 + a^n ≠ 0) (Δ : ℂ) :
    (∑ j : Fin n, prop Δ a j) = -(n * Δ) * a^(n-1) / (1+a^n) := by
  simp_rw [finite_prop ha Δ]
  rw [← Finset.mul_sum, sum_comm, sum_eq_single (0 : Fin n)]
  · simp
    ring
  · intro i _ hi
    have hd : ¬n ∣ i.val := by
      intro h
      exact i.isLt.not_ge (Nat.le_of_dvd (Nat.pos_of_ne_zero (fun h =>
        hi (Fin.ext (by rw [Fin.val_zero]; exact h)))) h)
    rw [← Finset.sum_mul, sum_pow_zero _ hd, zero_mul]
  · simp



lemma prop_sum_occ {a : ℂ} (ha : 1 + a^n ≠ 0) (ha' : a ≠ 0) (Δ : ℂ) :
    (∑ j : Fin n, prop Δ a j) = -(n * Δ) * (occ n a / a) := by
  rw [prop_sum ha, occ, show a ^ n / (1+a^n) / a = a^(n-1) / (1+a^n) by
    have he : a^(n-1) * a = a ^ n := by
      rw [← pow_succ, Nat.sub_add_cancel (NeZero.pos n)]
    field_simp
    simpa [mul_comm] using he.symm]
  ring

theorem time_average {a Δ : ℂ} (ha : 1 + a^n ≠ 0) (ha' : a ≠ 0)
    (hΔ : Δ ≠ 0) : (∑ j : Fin n, prop Δ a j) / (n * Δ) = -occ n a / a := by
  have hn : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne n)
  rw [prop_sum_occ ha ha']
  field_simp

lemma product_sub {a b : ℂ} (ha : 1 + a^n ≠ 0) (hb : 1 + b^n ≠ 0)
    (Δ : ℂ) (j k : Fin n) :
    (rot k * a - b) * (prop Δ a j * prop Δ b (j+k)) =
    Δ * (prop Δ a j - rot k * prop Δ b (j+k)) := by
  have hb0 := pole_ne hb (j+k)
  rw [freq_add] at hb0
  have ha0 := pole_ne ha j
  rw [prop, prop, freq_add]
  field_simp [hb0, ha0]
  linear_combination Δ^2 * (mul_inv_cancel₀ hb0)

theorem bubble {a b Δ : ℂ} (ha : 1 + a^n ≠ 0) (hb : 1 + b^n ≠ 0)
    (ha' : a ≠ 0) (hb' : b ≠ 0) (hΔ : Δ ≠ 0) (k : Fin n) (hk : rot k * a - b ≠ 0) :
    (∑ j : Fin n, prop Δ a j * prop Δ b (j+k)) / (n * Δ) =
    -(occ n a - occ n b) / (a * ((rot k * a - b) / Δ)) + Δ * occ n b / (a * b) := by
  have hn : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne n)
  have hshift : (∑ j, prop Δ b (j+k)) = ∑ j : Fin n, prop Δ b j :=
    Equiv.sum_comp (Equiv.addRight k) (prop Δ b)
  have hf := sum_congr (s₁ := univ) rfl (fun j _ => product_sub ha hb Δ j k)
  rw [← Finset.mul_sum, ← Finset.mul_sum, sum_sub_distrib,
    ← Finset.mul_sum, hshift, prop_sum_occ ha ha', prop_sum_occ hb hb'] at hf
  rw [← mul_div_cancel_left₀ (∑ j : Fin n, prop Δ a j * prop Δ b (j+k)) hk, hf]
  field_simp [hk, ha', hb']
  linear_combination occ n b * (mul_inv_cancel₀ hk)

theorem double_average {a b Δ : ℂ} (ha : 1 + a^n ≠ 0) (hb : 1 + b^n ≠ 0)
    (ha' : a ≠ 0) (hb' : b ≠ 0) (hΔ : Δ ≠ 0) :
    (∑ k : Fin n, ∑ j : Fin n, prop Δ a j * prop Δ b (j+k)) / (n * Δ)^2 =
    occ n a * occ n b / (a * b) := by
  have hn : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne n)
  have hshift (j : Fin n) : (∑ k, prop Δ b (j+k)) = ∑ k : Fin n, prop Δ b k :=
    Equiv.sum_comp (Equiv.addLeft j) (prop Δ b)
  rw [sum_comm]
  simp_rw [← Finset.mul_sum, hshift]
  rw [← Finset.sum_mul, prop_sum_occ ha ha', prop_sum_occ hb hb']
  field_simp


lemma occ_deriv {a : ℂ} (ha : 1 + a^n ≠ 0) (ha' : a ≠ 0) :
    HasDerivAt (occ n) (n * occ n a * (1 - occ n a) / a) a := by
  have hh := hasDerivAt_pow n a
  have h := hh.fun_div (hh.const_add 1) ha
  convert h using 1 <;> try rfl
  rw [occ, pow_sub₀ _ ha' (show 1 ≤ n from NeZero.pos n), pow_one]
  field_simp [ha]

theorem bubble_static {a Δ : ℂ} (ha : 1 + a^n ≠ 0) (ha' : a ≠ 0) (hΔ : Δ ≠ 0) :
    (∑ j : Fin n, prop Δ a j ^ 2) / (n * Δ) =
    Δ * (occ n a - n * occ n a * (1 - occ n a)) / a^2 := by
  have hn : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne n)
  have hder (j : Fin n) (_ : j ∈ univ) : HasDerivAt
      (fun x => Δ * prop Δ x j) (prop Δ a j ^ 2) a := by
    have h := ((hasDerivAt_const a Δ).fun_div
      ((hasDerivAt_id' a).const_sub (freq j)) (pole_ne ha j)).const_mul Δ
    convert h using 1 <;> try rfl
    rw [prop, div_pow]
    ring
  have hL := HasDerivAt.fun_sum hder
  have hR := (((occ_deriv ha ha').fun_div (hasDerivAt_id' a) ha').const_mul
    (-(n * Δ))).const_mul Δ
  have hE : (fun x => ∑ j : Fin n, Δ * prop Δ x j) =ᶠ[nhds a]
      (fun x => Δ * (-(n * Δ) * (occ n x / x))) := by
    have h1 : ContinuousAt (fun x : ℂ => 1+x^n) a := by fun_prop
    filter_upwards [h1.eventually_ne ha, continuousAt_id.eventually_ne ha'] with x hx hx'
    rw [← Finset.mul_sum, prop_sum_occ hx hx']
  rw [hL.unique (hR.congr_of_eventuallyEq hE)]
  field_simp
  ring

#print axioms Pressure.Time.time_average
#print axioms Pressure.Time.bubble
#print axioms Pressure.Time.double_average
#print axioms Pressure.Time.bubble_static
end
end Pressure.Time

