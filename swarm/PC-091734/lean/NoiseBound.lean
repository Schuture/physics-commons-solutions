import Mathlib

/-!
Finite algebra of the backwards resolvent and the extra scalar potential
in the noise converse. This file has no quantum dynamics axioms.
-/
open Finset

namespace NoiseBound

section Algebra

variable {R : Type} [Ring R]

/-- Applying a derivation to the inverse, given the Leibniz rule and
    the derivative of the denominator. -/
lemma derivative_inverse (L : R → R) (mul : ∀ x y, L (x*y) = L x * y + x * L y)
    (one : L 1 = 0) (A U V : R) (huv : U*V = 1) (hvu : V*U = 1)
    (hU : L U = -L A) : L V = V * L A * V := by
  have eq := congrArg L huv
  rw [one, mul, hU] at eq
  have h := congrArg (fun x => V*x) eq
  rw [mul_add, ← mul_assoc V U, hvu, one_mul, mul_zero, ← mul_assoc, mul_neg,
      neg_mul, neg_add_eq_zero] at h
  exact h.symm

/-- The second derivative produces two copies of the quadratic term.
    U and V are the denominator and the resolvent. -/
lemma twice_inverse (L : R → R) (mul : ∀ x y, L (x*y) = L x * y + x * L y)
    (A U V : R) (huv : U*V = 1)
    (dh : L V = V * L A * V) :
    L (L V) = V * L (L A) * V + 2 * (L V * U * L V) := by
  rw [dh, mul, mul, dh]
  have eq : V * L A * V * U * (V * L A * V) = V * L A * V * L A * V := by
    simp only [mul_assoc, ← mul_assoc U V, huv, one_mul]
  rw [eq]
  noncomm_ring

end Algebra

/-- The scalar convexity identity at a measurement. -/
lemma scalar_gap (z w : ℝ) :
    (w + w^2) - (z + z^2) = (1+2*z)*(w-z) + (w-z)^2 := by ring

/-- Summation by parts for the quantum score at two adjacent times. -/
lemma summation_step (z w a b : ℝ) :
    (1+2*z)*(b-a) = (1+2*w)*b - (1+2*z)*a - 2*(w-z)*b := by ring

/-- A centered innovation can be charged to the change of the conditional value. -/
lemma centered {ι : Type} [Fintype ι] (p score w : ι → ℝ) (z : ℝ)
    (zero : ∑ i, p i * score i = 0) :
    ∑ i, p i * score i * w i = ∑ i, p i * score i * (w i - z) := by
  simp only [mul_sub, sum_sub_distrib, ← Finset.sum_mul, zero, zero_mul, sub_zero]

/-- Endpoint separation for the additional scalar potential in Appendix F. -/
lemma endpoint (x y : ℝ) (hx : 3/7 ≤ x) (hy : y ≤ 7/18) :
    1/40 ≤ (x+x^2) - (3/2)*y := by
  nlinarith [mul_self_nonneg (x-3/7)]

/-- One explicit absorption of all the products in the final cut bound.
    Inputs a,b,c are the square roots of the integrated costs, and
    m is a rescaled square root of the bandwidth. -/
lemma absorb (m a b c d h : ℝ)
    (cost : m^2 + a^2 + b^2 ≤ m*c + 2*b*c + b*d + a*c + h) :
    m^2 ≤ 12*c^2 + 2*d^2 + 2*h := by
  nlinarith only [cost, sq_nonneg (m-c), sq_nonneg (b-2*c),
    sq_nonneg (b-d), sq_nonneg (a-c), sq_nonneg a, sq_nonneg c, sq_nonneg d]

end NoiseBound
