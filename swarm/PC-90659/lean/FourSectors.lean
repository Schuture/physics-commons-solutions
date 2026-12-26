import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic
open Finset
open scoped ComplexConjugate
/- The four occupation sectors in (U40), in particular the sign of the
   two crossed terms and the summation of both diagonal pieces. -/
namespace Trial
noncomputable section
set_option maxHeartbeats 2200000
set_option maxRecDepth 5000
variable {ι : Type*} [Fintype ι]

def bfreq (D w : ℝ) (s : Bool) : ℂ :=
  (Complex.I * (w:ℂ) - if s then (D:ℂ) else -(D:ℂ))⁻¹

def signedFour (x y w u v : ℝ) : ℝ :=
  ∑ s : Bool, ∑ t : Bool,
    (if s=t then u else -v) * ((bfreq x w s - bfreq y w t)^2).re

def diagKernel (x w : ℝ) := (x*x-w*w)/((x*x+w*w)*(x*x+w*w))
def sameKernel (x y w : ℝ) := (x*y-w*w)/((x*x+w*w)*(y*y+w*w))
def crossKernel (x y w : ℝ) := (x*y+w*w)/((x*x+w*w)*(y*y+w*w))

lemma bfreq_re (D w : ℝ) (s : Bool) :
    (bfreq D w s).re = (if s then -D else D)/(D*D+w*w) := by
  cases s <;> simp [bfreq, Complex.inv_re, Complex.normSq_apply, pow_two]
  <;> ring

lemma bfreq_im (D w : ℝ) (s : Bool) :
    (bfreq D w s).im = -w/(D*D+w*w) := by
  cases s <;> simp [bfreq, Complex.inv_im, Complex.normSq_apply, pow_two]
  <;> ring

lemma signed_four (x y w u v : ℝ) :
    signedFour x y w u v =
      2*(u-v)*(diagKernel x w + diagKernel y w)
      -4*u*sameKernel x y w - 4*v*crossKernel x y w := by
  simp only [signedFour, Fintype.sum_bool, Bool.true_eq_false, Bool.false_eq_true,
    if_true, if_false, pow_two, Complex.mul_re, Complex.sub_re, Complex.sub_im,
    bfreq_re, bfreq_im, diagKernel, sameKernel, crossKernel, div_eq_mul_inv, mul_inv]
  ring

/-- V times (U40). S is the same-direction potential, C the opposite-direction
    potential. The row sum of S-C is the Fock increment. -/
def signedBubble (D : ι → ℝ) (S C : ι → ι → ℝ) (w : ℝ) :=
  ∑ i, ∑ j, signedFour (D i) (D j) w (S i j) (C i j)

theorem signed_reduction (D : ι → ℝ) (S C : ι → ι → ℝ)
    (hS : ∀ i j, S i j=S j i) (hC : ∀ i j, C i j=C j i) (w : ℝ) :
    signedBubble D S C w / 4 =
      (∑ i, (∑ j, (S i j-C i j))*diagKernel (D i) w) -
      (∑ i, ∑ j, S i j*sameKernel (D i) (D j) w) -
      (∑ i, ∑ j, C i j*crossKernel (D i) (D j) w) := by
  have h : (∑ i, ∑ j, (S i j-C i j)*diagKernel (D j) w) =
      (∑ i, ∑ j, (S i j-C i j)*diagKernel (D i) w) := by
    rw [sum_comm]
    exact sum_congr rfl fun j _ => sum_congr rfl fun i _ => by rw [hS i j, hC i j]
  have he (i j : ι) : signedFour (D i) (D j) w (S i j) (C i j)/4 =
      ((S i j-C i j)*diagKernel (D i) w)/2 +
      ((S i j-C i j)*diagKernel (D j) w)/2 -
      S i j*sameKernel (D i) (D j) w - C i j*crossKernel (D i) (D j) w := by
    rw [signed_four]
    ring
  unfold signedBubble
  simp only [Finset.sum_mul]
  simp only [Finset.sum_div, he, Finset.sum_add_distrib, Finset.sum_sub_distrib]
  simp only [← Finset.sum_div, h, Finset.sum_mul]
  ring

#print axioms Trial.signed_reduction
end
end Trial

