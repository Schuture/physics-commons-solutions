import Mathlib

/-!
The static detuning-frame operator in the s, A, B, t basis.  The vectors
for the two spectral identities have real coordinates.  The code uses
v = Ω d₀ so that the equations do not involve a square root or division by Ω.
-/

open Finset

namespace PairedLevels

@[ext] structure Coordinates (ι : Type) where
  s : ℝ
  a : ι → ℝ
  b : ι → ℝ
  t : ι → ℝ

variable {ι : Type} [Fintype ι]

noncomputable def chain (c g : ℝ) (δ : ι → ℝ) (x : Coordinates ι) :
    Coordinates ι where
  s := ∑ i, c * x.a i
  a := fun i => c * x.s + δ i * x.b i
  b := fun i => δ i * x.a i + g * x.t i
  t := fun i => g * x.b i

noncomputable def reciprocal (g : ℝ) (δ : ι → ℝ) (i : ι) : ℝ :=
  1 / (g^2 + (δ i)^2)

noncomputable def adjusted (c g : ℝ) (δ : ι → ℝ) : Coordinates ι :=
  ⟨1, 0, fun i => -c * δ i * reciprocal g δ i, 0⟩

noncomputable def target (c g : ℝ) (δ : ι → ℝ) : Coordinates ι :=
  ⟨0, fun i => c * g^2 * reciprocal g δ i, 0,
    fun i => -c * g * δ i * reciprocal g δ i⟩

noncomputable def rateSq (c g : ℝ) (δ : ι → ℝ) : ℝ :=
  c^2 * ∑ i, g^2 * reciprocal g δ i

theorem adjusted_eq (c g : ℝ) (δ : ι → ℝ) (hg : 0 < g) :
    chain c g δ (adjusted c g δ) = target c g δ := by
  ext i <;> simp [chain, adjusted, target, reciprocal]
  · have hn : 0 < g^2 + δ i ^ 2 := by positivity
    field_simp
    ring
  · ring

theorem target_eq (c g : ℝ) (δ : ι → ℝ) :
    chain c g δ (target c g δ) = ⟨rateSq c g δ, 0, 0, 0⟩ := by
  ext i <;> simp [chain, target, rateSq, Finset.mul_sum]
  · apply sum_congr rfl
    intro j _
    ring
  · ring

theorem target_norm (c g : ℝ) (δ : ι → ℝ) (hg : 0 < g) :
    (∑ i, ((target c g δ).a i ^ 2 + (target c g δ).t i ^ 2)) =
       rateSq c g δ := by
  unfold rateSq
  rw [Finset.mul_sum]
  refine sum_congr rfl ?_
  intro i _
  have hn : 0 < g^2 + δ i ^ 2 := by positivity
  simp only [target, reciprocal]
  field_simp

theorem correction_norm (c g : ℝ) (δ : ι → ℝ) (hg : 0 < g) :
    (∑ i, (adjusted c g δ).b i ^ 2) ≤ Fintype.card ι * (c/g)^2 := by
  have hterm (i : ι) : (adjusted c g δ).b i ^ 2 ≤ (c/g)^2 := by
    have hn : 0 < g^2 + δ i ^ 2 := by positivity
    simp only [adjusted, reciprocal]
    field_simp
    nlinarith [sq_nonneg (c*g^2), sq_nonneg (c*δ i^2), sq_nonneg (c*g*δ i)]
  exact (sum_le_sum (s := univ) (fun i _ => hterm i)).trans (by simp)

theorem near_bin (c g : ℝ) (δ : ι → ℝ) (hg : 0 < g)
    (j : ι) (hj : (δ j)^2 ≤ g^2) :
    c^2 / 2 ≤ rateSq c g δ := by
  have hh : 1/2 ≤ g^2 * reciprocal g δ j := by
    unfold reciprocal
    have hn : 0 < g^2 + δ j ^ 2 := by positivity
    field_simp
    linarith
  have hnon (i : ι) (_ : i ∈ univ) : 0 ≤ g^2 * reciprocal g δ i := by
    unfold reciprocal
    positivity
  have main := hh.trans (single_le_sum hnon (mem_univ j))
  unfold rateSq
  convert mul_le_mul_of_nonneg_left main (sq_nonneg c) using 1
  ring

end PairedLevels
