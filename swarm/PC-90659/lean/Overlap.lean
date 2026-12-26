import Mathlib.LinearAlgebra.Matrix.Charpoly.Coeff
import Mathlib.Tactic
open Matrix Polynomial
open scoped Matrix

/- Low coefficients of a normalized Slater overlap, from
   det(1+tB) det(1-tB) = det(1-t²B²). No spectral hypotheses. -/
namespace Trial
noncomputable section
set_option maxHeartbeats 1800000
set_option maxRecDepth 5000
variable {R n : Type*} [CommRing R] [DecidableEq n] [Fintype n]

def overlap (d : ℕ) (B : Matrix n n R) : R[X] :=
  det (1 + (X : R[X]) • B.map C) ^ d

lemma comp_overlap (d : ℕ) (B : Matrix n n R) (p : R[X]) :
    (overlap d B).comp p = det (1 + p • B.map C) ^ d := by
  change compRingHom p (det _ ^ d) = _
  rw [map_pow, RingHom.map_det, RingHom.mapMatrix_apply]
  congr 2
  apply Matrix.ext
  intro i j
  change (((1 : Matrix n n R[X]) + (X : R[X]) • B.map C) i j).comp p = _
  simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, Matrix.map_apply,
    add_comp, mul_comp, X_comp, C_comp, Matrix.one_apply]
  split <;> simp

@[simp] theorem overlap_zero (d : ℕ) (B : Matrix n n R) :
    (overlap d B).coeff 0 = 1 := by
  have h := comp_overlap d B 0
  rw [comp_zero, zero_smul, add_zero, det_one, one_pow] at h
  rw [coeff_zero_eq_eval_zero, ← C_inj]
  rwa [map_one]

lemma one_mul_coeff (p q : R[X]) : (p*q).coeff 1 =
    p.coeff 0 * q.coeff 1 + p.coeff 1 * q.coeff 0 := by
  rw [coeff_mul, Finset.Nat.sum_antidiagonal_succ]
  simp

lemma two_mul_coeff (p q : R[X]) : (p*q).coeff 2 =
    p.coeff 0 * q.coeff 2 + p.coeff 1 * q.coeff 1 + p.coeff 2 * q.coeff 0 := by
  rw [coeff_mul, Finset.Nat.sum_antidiagonal_succ, Finset.Nat.sum_antidiagonal_succ]
  simp [add_assoc]

theorem overlap_one (d : ℕ) (B : Matrix n n R) :
    (overlap d B).coeff 1 = d * trace B := by
  induction d with
  | zero => simp [overlap, coeff_one]
  | succ d ih =>
    have h : overlap (d+1) B = overlap d B * overlap 1 B := by
      simp [overlap, pow_succ]
    rw [h, one_mul_coeff, overlap_zero, overlap_zero, ih]
    simp only [overlap, pow_one, coeff_det_one_add_X_smul_one, Nat.cast_succ]
    ring

lemma reflect_coeff (p : R[X]) (j : ℕ) :
    (p.comp (-X)).coeff j = (-1)^j * p.coeff j := by
  induction p using Polynomial.induction_on' with
  | add p q hp hq => rw [add_comp, coeff_add, coeff_add, hp, hq, mul_add]
  | monomial k a =>
    rw [← C_mul_X_pow_eq_monomial, mul_comp, C_comp, pow_comp, X_comp, neg_pow,
      ← mul_assoc, ← map_one C, ← map_neg, ← map_pow, ← map_mul, coeff_C_mul_X_pow, coeff_C_mul_X_pow]
    split
    · subst k; ring
    · simp

lemma square_coeff (p : R[X]) :
    (p.comp (X^2)).coeff 2 = p.coeff 1 := by
  induction p using Polynomial.induction_on' with
  | add p q hp hq => rw [add_comp, coeff_add, coeff_add, hp, hq]
  | monomial k a =>
    rw [← C_mul_X_pow_eq_monomial, mul_comp, C_comp, pow_comp, X_comp,
      ← pow_mul, coeff_C_mul_X_pow, coeff_C_mul_X_pow]
    split_ifs <;> first | rfl | omega

lemma reflect_product (d : ℕ) (B : Matrix n n R) :
    overlap d B * (overlap d B).comp (-X) =
    (overlap d (-(B*B))).comp (X^2) := by
  rw [comp_overlap, comp_overlap, overlap, ← mul_pow, ← Matrix.det_mul]
  have h : (-(B*B)).map (C : R →+* R[X]) = -(B.map C * B.map C) := by
    rw [← RingHom.mapMatrix_apply, map_neg, map_mul, RingHom.mapMatrix_apply]
  rw [h, neg_smul, ← sub_eq_add_neg, add_mul, one_mul, mul_sub, mul_one,
    smul_mul_assoc, mul_smul_comm, smul_smul, pow_two, smul_neg]
  congr 2
  abel

/-- Twice the quadratic coefficient counts ordered pairs of distinct particles. -/
theorem overlap_two (d : ℕ) (B : Matrix n n R) :
    2 * (overlap d B).coeff 2 = (d * trace B)^2 - d * trace (B*B) := by
  have h := congrArg (fun p : R[X] => p.coeff 2) (reflect_product d B)
  simp only [two_mul_coeff, reflect_coeff, square_coeff, overlap_one,
    overlap_zero, trace_neg] at h
  linear_combination h

#print axioms Trial.overlap_two
end
end Trial

