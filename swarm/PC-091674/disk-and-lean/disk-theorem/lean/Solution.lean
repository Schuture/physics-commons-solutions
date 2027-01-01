import Mathlib

/-! Two finite inequalities used in the circular-pupil photon problem. -/

namespace DiskPhoton

open Finset

/-- Condition estimate for a pair of overlapping frequencies after choosing
opposite signs and conjugating the second equation. -/
theorem overlap_stable (m M a b c d : ℝ)
    (hm : 0 ≤ m) (ha : m ≤ a) (hd : m ≤ d) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (ha' : a ≤ M) (hb' : b ≤ M) (hc' : c ≤ M) (hd' : d ≤ M)
    (x y : ℂ) :
    m ^ 2 * (‖x‖ + ‖y‖) ≤ 2 * M *
    (‖(a : ℂ) * x + (b : ℂ) * y‖ + ‖(d : ℂ) * y - (c : ℂ) * x‖) := by
  let u := (a : ℂ) * x + (b : ℂ) * y
  let v := (d : ℂ) * y - (c : ℂ) * x
  let D := a*d + b*c
  have hD : m^2 ≤ D := by
    have h := mul_le_mul ha hd hm (hm.trans ha)
    unfold D
    nlinarith [mul_nonneg hb hc]
  have hD0 : 0 ≤ D := le_trans (sq_nonneg _) hD
  have ix : (D : ℂ) * x = (d : ℂ)*u - (b : ℂ)*v := by
    dsimp [D,u,v]
    push_cast
    ring
  have iy : (D : ℂ) * y = (c : ℂ)*u + (a : ℂ)*v := by
    dsimp [D,u,v]
    push_cast
    ring
  have hx := norm_sub_le ((d : ℂ)*u) ((b : ℂ)*v)
  have hy := norm_add_le ((c : ℂ)*u) ((a : ℂ)*v)
  rw [← ix, norm_mul, norm_mul, norm_mul] at hx
  rw [← iy, norm_mul, norm_mul, norm_mul] at hy
  simp only [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hD0,
    abs_of_nonneg (hm.trans hd), abs_of_nonneg (hm.trans ha),
    abs_of_nonneg hb, abs_of_nonneg hc] at hx hy
  change m^2 * (‖x‖ + ‖y‖) ≤ 2 * M * (‖u‖ + ‖v‖)
  refine (mul_le_mul_of_nonneg_right hD (by positivity : 0 ≤ ‖x‖ + ‖y‖)).trans ?_
  nlinarith [mul_le_mul_of_nonneg_right hd' (norm_nonneg u),
    mul_le_mul_of_nonneg_right hc' (norm_nonneg u),
    mul_le_mul_of_nonneg_right hb' (norm_nonneg v),
    mul_le_mul_of_nonneg_right ha' (norm_nonneg v)]

variable {Y V I : Type*} [Fintype Y] [Fintype V] [Fintype I]

def risk (p x : Y → ℝ) (b : ℝ) := ∑ y, p y * (x y - b)^2

/-- Two antipodal targets. The L1 constraint is TV at most one half. -/
theorem pair_risk (p q x : Y → ℝ) (b : ℝ)
    (hp : ∀ y, 0 ≤ p y) (hq : ∀ y, 0 ≤ q y)
    (hp1 : ∑ y, p y = 1) (hq1 : ∑ y, q y = 1)
    (htv : ∑ y, |p y - q y| ≤ 1) :
    b^2 ≤ risk p x b + risk q x (-b) := by
  have hm : 1 ≤ ∑ y, 2 * min (p y) (q y) := by
    have h : (∑ y, p y) + (∑ y, q y) - (∑ y, |p y - q y|) =
        ∑ y, 2 * min (p y) (q y) := by
      rw [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl
      intro y _
      rcases le_total (p y) (q y) with h | h
      · rw [min_eq_left h, abs_of_nonpos (sub_nonpos.mpr h)]
        ring
      · rw [min_eq_right h, abs_of_nonneg (sub_nonneg.mpr h)]
        ring
    linarith
  unfold risk
  rw [← Finset.sum_add_distrib]
  calc
    b^2 ≤ (∑ y, 2 * min (p y) (q y)) * b^2 := by
      simpa using mul_le_mul_of_nonneg_right hm (sq_nonneg b)
    _ ≤ _ := by
      rw [Finset.sum_mul]
      apply Finset.sum_le_sum
      intro y _
      have h0 := le_min (hp y) (hq y)
      nlinarith [mul_le_mul_of_nonneg_right (min_le_left (p y) (q y))
          (sq_nonneg (x y - b)),
        mul_le_mul_of_nonneg_right (min_le_right (p y) (q y))
          (sq_nonneg (x y - -b)), mul_nonneg h0 (sq_nonneg (x y))]

/-- Simultaneous target coordinates. Each coordinate has a permutation
of the hypotheses reversing its sign at TV at most one half. The
risk sum is unnormalized over hypotheses; the bound holds for any
finite-outcome experiment, including a joint quantum measurement. -/
theorem packet_risk (p : V → Y → ℝ) (x : I → Y → ℝ) (b : I → V → ℝ)
    (flip : I → Equiv.Perm V) (a : ℝ)
    (hp : ∀ v y, 0 ≤ p v y) (hp1 : ∀ v, ∑ y, p v y = 1)
    (hb : ∀ i v, (b i v)^2 = a^2)
    (hs : ∀ i v, b i (flip i v) = -b i v)
    (htv : ∀ i v, ∑ y, |p v y - p (flip i v) y| ≤ 1) :
    (Fintype.card V : ℝ) * Fintype.card I * a^2 ≤
      2 * ∑ v, ∑ i, risk (p v) (x i) (b i v) := by
  have per (i : I) : (Fintype.card V : ℝ) * a^2 ≤
      2 * ∑ v, risk (p v) (x i) (b i v) := by
    let f (v : V) := risk (p v) (x i) (b i v)
    have h (v : V) : a^2 ≤ f v + f (flip i v) := by
      dsimp [f]
      rw [hs, ← hb i v]
      exact pair_risk _ _ _ _ (hp v) (hp _) (hp1 v) (hp1 _) (htv i v)
    have hsum := Finset.sum_le_sum (s := Finset.univ) fun v _ => h v
    rw [Finset.sum_add_distrib, Equiv.sum_comp (flip i) f, ← two_mul] at hsum
    simpa only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] using hsum
  have hall := Finset.sum_le_sum (s := Finset.univ) fun i _ => per i
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, ← Finset.mul_sum,
    Finset.sum_comm] at hall
  linarith

end DiskPhoton

#print axioms DiskPhoton.overlap_stable
#print axioms DiskPhoton.packet_risk

