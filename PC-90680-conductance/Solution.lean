import UCF
import Mathlib

section ModCore

/-! Core definitions shared by all modules. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF

namespace Wire

/-- The group of the flux form. -/
def PseudoUnitary {N : ℕ} (M : TransferMatrix N) : Prop := Mᴴ * fluxForm N * M = fluxForm N

/-- The Lie algebra of the flux form. -/
def Conserving {N : ℕ} (X : TransferMatrix N) : Prop := Xᴴ * fluxForm N + fluxForm N * X = 0

/-- The swap of the two halves of the channel space. -/
def swapM (N : ℕ) : TransferMatrix N := fromBlocks 0 1 1 0

/-- The odd self-adjoint contraction that encodes the reflection matrix:
`Q = (H - 1) (H + 1)⁻¹` with `H = M Mᴴ`. -/
noncomputable def Qm {N : ℕ} (M : TransferMatrix N) : TransferMatrix N :=
  1 - (2 : ℂ) • (1 + M * Mᴴ)⁻¹

/-- First order variation of `Q` along the flow `M ↦ exp (τ X) M`. -/
noncomputable def Vf {N : ℕ} (Q X : TransferMatrix N) : TransferMatrix N :=
  (1 / 2 : ℂ) • ((1 - Q) * X * (1 + Q) + (1 + Q) * Xᴴ * (1 - Q))

/-- Second order coefficient of `Q` along the flow `M ↦ exp (τ X) M`
(coefficient of `τ ^ 2`, i.e. half of the second derivative). -/
noncomputable def V2f {N : ℕ} (Q X : TransferMatrix N) : TransferMatrix N :=
  (1 / 4 : ℂ) • ((1 - Q) * X * Vf Q X - Vf Q X * X * (1 + Q)
    + Vf Q X * Xᴴ * (1 - Q) - (1 + Q) * Xᴴ * Vf Q X)

section
open scoped Matrix.Norms.L2Operator

/-- Admissible states: self-adjoint odd contractions. -/
structure AdmQ {N : ℕ} (Q : TransferMatrix N) : Prop where
  herm : Qᴴ = Q
  norm_le : ‖Q‖ ≤ 1
  odd : fluxForm N * Q * fluxForm N = -Q

/-- `F τ = F0 + τ F1 + τ² F2 + O(τ³)` on `[0,1]`, all with one constant `K ≥ 1`. -/
structure Jet {A : Type*} [NormedRing A] [NormedAlgebra ℝ A]
    (F : ℝ → A) (F0 F1 F2 : A) (K : ℝ) : Prop where
  one_le : 1 ≤ K
  h0 : ‖F0‖ ≤ K
  h1 : ‖F1‖ ≤ K
  h2 : ‖F2‖ ≤ K
  rem : ∀ τ ∈ Set.Icc (0 : ℝ) 1, ‖F τ - F0 - τ • F1 - τ ^ 2 • F2‖ ≤ K * τ ^ 3

end

/-- Sign `ε = ±1` of a channel. -/
def eps {N : ℕ} : Chan N → ℝ := Sum.elim (fun _ => 1) (fun _ => -1)

/-- Extension of channel weights to both halves. -/
def ww {N : ℕ} (w : Fin N → ℝ) : Chan N → ℝ := Sum.elim w w

/-- `N` times the covariance `E[X i j * X p q]` of the slab generator. The parameter `r` is one
for the orthogonal strip (time reversal) and zero for the unitary strip. -/
def covF {N : ℕ} (r : ℝ) (w : Fin N → ℝ) (i j p q : Chan N) : ℝ :=
  (if i = q ∧ j = p ∧ i ≠ j then -(eps i * eps j * ww w i * ww w j) else 0)
    - (if i = j ∧ p = q then eps i * eps p * ww w i * ww w p else 0)
    + r * (if p = i.swap ∧ q = j.swap ∧ i ≠ j ∧ j ≠ i.swap then ww w i * ww w j else 0)

/-- What we use about a slab generator with `N` channels, channel weights `w` (inverse speeds) and
time reversal parameter `r`. -/
structure Gen (N : ℕ) (r : ℝ) (w : Fin N → ℝ) (X : Noise N → TransferMatrix N) : Prop where
  lin : ∃ L : Noise N →ₗ[ℝ] TransferMatrix N, ∀ ξ, X ξ = L ξ
  cons : ∀ ξ, Conserving (X ξ)
  cov : ∀ i j p q : Chan N,
    ∑ k : NoiseIndex N, X (Pi.single k 1) i j * X (Pi.single k 1) p q
      = ((covF r w i j p q / N : ℝ) : ℂ)
  flip : ∃ σ : Noise N → Noise N, MeasurePreserving σ (noiseLaw N) (noiseLaw N) ∧
    ∀ ξ, X (σ ξ) = fluxForm N * X ξ * fluxForm N
  tr : r ≠ 0 → ∀ ξ, swapM N * X ξ * swapM N = (X ξ).map star
  r01 : r = 0 ∨ r = 1

/-- The weight (inverse speed) of a channel at transverse phase `θ`. -/
noncomputable def wt (E h₁ h₂ θ : ℝ) : ℝ := 1 / √(speedSq E h₁ h₂ θ)

/-- Expectation of `f` over a wire of `j` slabs of strength `τ`. -/
noncomputable def Ev {N : ℕ} (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ)
    (f : TransferMatrix N → ℝ) : ℝ :=
  ∫ ω, f (wire X τ j ω) ∂(Measure.pi fun _ : Fin j => noiseLaw N)

end Wire

end ModCore

section ModCov

/-! Contraction formulas: from the entrywise covariance to bilinear trace forms. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

/-- Unit noise vector. -/
noncomputable def ek (k : NoiseIndex N) : Noise N := Pi.single k 1

/-- `W ⊕ W` as a decoration. -/
noncomputable def dW (w : Fin N → ℝ) : Chan N → ℂ := fun i => (ww w i : ℂ)

/-- `Σ (W ⊕ W)` as a decoration. -/
noncomputable def dS (w : Fin N → ℝ) : Chan N → ℂ := fun i => (eps i * ww w i : ℝ)

/-- `∑ₖ Tr (Xₖ A Xₖ B)`. -/
noncomputable def BB (X : Noise N → TransferMatrix N) (A B : TransferMatrix N) : ℂ :=
  ∑ k, trace (X (ek k) * A * X (ek k) * B)

/-- `∑ₖ Tr (Xₖ A) Tr (Xₖ B)`. -/
noncomputable def DD (X : Noise N → TransferMatrix N) (A B : TransferMatrix N) : ℂ :=
  ∑ k, trace (X (ek k) * A) * trace (X (ek k) * B)

/-- Correction to the leading form of `BB` (times `N`). -/
noncomputable def EB (r : ℝ) (w : Fin N → ℝ) (A B : TransferMatrix N) : ℂ :=
  -trace (diagonal (dS w) * A * diagonal (dS w) * B) + ∑ i, (ww w i : ℂ) ^ 2 * A i i * B i i
    + r * (∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i.swap * B j.swap i
      - ∑ i, (ww w i : ℂ) ^ 2 * A i i.swap * B i.swap i
      - ∑ i, (ww w i : ℂ) ^ 2 * A i.swap i.swap * B i i)

theorem eps_swap (i : Chan N) : eps i.swap = -eps i := by
  rcases i with i | i <;> simp [eps]

theorem ww_swap (w : Fin N → ℝ) (i : Chan N) : ww w i.swap = ww w i := by
  rcases i with i | i <;> simp [ww]

theorem eps_sq (i : Chan N) : eps i * eps i = 1 := by
  rcases i with i | i <;> simp [eps]

theorem swap_ne (i : Chan N) : i.swap ≠ i := by
  rcases i with i | i <;> simp

theorem trace_XAXB (X A B : TransferMatrix N) :
    trace (X * A * X * B) = ∑ i, ∑ j, ∑ p, ∑ q, X i j * X p q * (A j p * B q i) := by
  simp only [trace, diag_apply, mul_apply, Finset.sum_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  calc _ = ∑ q, ∑ j, ∑ p, X i j * A j p * X p q * B q i :=
        Finset.sum_congr rfl fun q _ => Finset.sum_comm
    _ = ∑ j, ∑ q, ∑ p, X i j * A j p * X p q * B q i := Finset.sum_comm
    _ = ∑ j, ∑ p, ∑ q, X i j * A j p * X p q * B q i :=
        Finset.sum_congr rfl fun j _ => Finset.sum_comm
    _ = _ := by
        refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun p _ =>
          Finset.sum_congr rfl fun q _ => by ring

theorem trace_XA_XB (X A B : TransferMatrix N) :
    trace (X * A) * trace (X * B) = ∑ i, ∑ j, ∑ p, ∑ q, X i j * X p q * (A j i * B q p) := by
  rw [mul_comm]
  simp only [trace, diag_apply, mul_apply, Finset.sum_mul, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ =>
    Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => by ring

/-- Contraction of the covariance with an arbitrary four-index array. -/
theorem cov_contract (r : ℝ) (w : Fin N → ℝ) (Φ : Chan N → Chan N → Chan N → Chan N → ℂ) :
    ∑ i, ∑ j, ∑ p, ∑ q, ((covF r w i j p q : ℝ) : ℂ) * Φ i j p q
      = -(∑ i, ∑ j, ((eps i * eps j * ww w i * ww w j : ℝ) : ℂ) * Φ i j j i)
        + ∑ i, ((ww w i : ℝ) : ℂ) ^ 2 * Φ i i i i
        - ∑ i, ∑ p, ((eps i * eps p * ww w i * ww w p : ℝ) : ℂ) * Φ i i p p
        + r * (∑ i, ∑ j, ((ww w i * ww w j : ℝ) : ℂ) * Φ i j i.swap j.swap
          - ∑ i, ((ww w i : ℝ) : ℂ) ^ 2 * Φ i i i.swap i.swap
          - ∑ i, ((ww w i : ℝ) : ℂ) ^ 2 * Φ i i.swap i.swap i) := by
  have h1 : ∑ i, ∑ j, ∑ p, ∑ q, (((if i = q ∧ j = p ∧ i ≠ j then
      -(eps i * eps j * ww w i * ww w j) else 0 : ℝ)) : ℂ) * Φ i j p q
      = -(∑ i, ∑ j, ((eps i * eps j * ww w i * ww w j : ℝ) : ℂ) * Φ i j j i)
        + ∑ i, ((ww w i : ℝ) : ℂ) ^ 2 * Φ i i i i := by
    rw [← Finset.sum_neg_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    have : ∀ j, ∑ p, ∑ q, (((if i = q ∧ j = p ∧ i ≠ j then
        -(eps i * eps j * ww w i * ww w j) else 0 : ℝ)) : ℂ) * Φ i j p q
        = -(((eps i * eps j * ww w i * ww w j : ℝ) : ℂ) * Φ i j j i)
          + if i = j then ((ww w i : ℝ) : ℂ) ^ 2 * Φ i i i i else 0 := by
      intro j
      rw [Finset.sum_eq_single j, Finset.sum_eq_single i]
      · by_cases hij : i = j
        · subst hij
          simp only [ne_eq, not_true_eq_false, and_false, ite_false, Complex.ofReal_zero, zero_mul,
            ite_true]
          have : eps i * eps i * ww w i * ww w i = ww w i ^ 2 := by rw [eps_sq]; ring
          rw [this]; push_cast; ring
        · simp [hij]
      · intro q _ hq; simp [Ne.symm hq]
      · simp
      · intro p _ hp; simp [Ne.symm hp]
      · simp
    simp only [this, Finset.sum_add_distrib, Finset.sum_neg_distrib, Finset.sum_ite_eq,
      Finset.mem_univ, ite_true]
  have h2 : ∑ i, ∑ j, ∑ p, ∑ q, (((if i = j ∧ p = q then
      eps i * eps p * ww w i * ww w p else 0 : ℝ)) : ℂ) * Φ i j p q
      = ∑ i, ∑ p, ((eps i * eps p * ww w i * ww w p : ℝ) : ℂ) * Φ i i p p := by
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_eq_single i]
    · refine Finset.sum_congr rfl fun p _ => ?_
      rw [Finset.sum_eq_single p]
      · simp
      · intro q _ hq; simp [Ne.symm hq]
      · simp
    · intro j _ hj; simp [Ne.symm hj]
    · simp
  have h3 : ∑ i, ∑ j, ∑ p, ∑ q, (((if p = i.swap ∧ q = j.swap ∧ i ≠ j ∧ j ≠ i.swap then
      ww w i * ww w j else 0 : ℝ)) : ℂ) * Φ i j p q
      = ∑ i, ∑ j, ((ww w i * ww w j : ℝ) : ℂ) * Φ i j i.swap j.swap
          - ∑ i, ((ww w i : ℝ) : ℂ) ^ 2 * Φ i i i.swap i.swap
          - ∑ i, ((ww w i : ℝ) : ℂ) ^ 2 * Φ i i.swap i.swap i := by
    rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    have : ∀ j, ∑ p, ∑ q, (((if p = i.swap ∧ q = j.swap ∧ i ≠ j ∧ j ≠ i.swap then
        ww w i * ww w j else 0 : ℝ)) : ℂ) * Φ i j p q
        = ((ww w i * ww w j : ℝ) : ℂ) * Φ i j i.swap j.swap
          - (if i = j then ((ww w i : ℝ) : ℂ) ^ 2 * Φ i i i.swap i.swap else 0)
          - (if i.swap = j then ((ww w i : ℝ) : ℂ) ^ 2 * Φ i i.swap i.swap i else 0) := by
      intro j
      rw [Finset.sum_eq_single i.swap, Finset.sum_eq_single j.swap]
      · by_cases hij : i = j
        · subst hij
          simp only [ne_eq, not_true_eq_false, false_and, and_false, ite_false, Complex.ofReal_zero,
            zero_mul, ite_true, swap_ne, sub_zero]
          push_cast; ring
        · by_cases hij' : i.swap = j
          · subst hij'
            simp only [ne_eq, not_true_eq_false, and_false, ite_false, Complex.ofReal_zero, zero_mul,
              ite_true, hij, sub_zero, Sum.swap_swap, ww_swap]
            push_cast; ring
          · simp [hij, hij', Ne.symm hij']
      · intro q _ hq; simp [hq]
      · simp
      · intro p _ hp; simp [hp]
      · simp
    simp only [this, Finset.sum_sub_distrib, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  have h4 : ∀ i j p q, ((covF r w i j p q : ℝ) : ℂ) * Φ i j p q
      = (((if i = q ∧ j = p ∧ i ≠ j then
      -(eps i * eps j * ww w i * ww w j) else 0 : ℝ)) : ℂ) * Φ i j p q
       - (((if i = j ∧ p = q then
      eps i * eps p * ww w i * ww w p else 0 : ℝ)) : ℂ) * Φ i j p q
       + r * ((((if p = i.swap ∧ q = j.swap ∧ i ≠ j ∧ j ≠ i.swap then
      ww w i * ww w j else 0 : ℝ)) : ℂ) * Φ i j p q) := by
    intro i j p q
    unfold covF
    push_cast; ring
  simp only [h4, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  rw [h1, h2, h3]

theorem trace_diag_mul (d : Chan N → ℂ) (A : TransferMatrix N) :
    trace (diagonal d * A) = ∑ i, d i * A i i := by
  simp [trace, diagonal_mul]

theorem trace_diag_mul_diag_mul (d e : Chan N → ℂ) (A B : TransferMatrix N) :
    trace (diagonal d * A * diagonal e * B) = ∑ i, ∑ j, d i * A i j * e j * B j i := by
  simp only [trace, diag_apply, mul_apply (M := diagonal d * A * diagonal e), mul_diagonal,
    diagonal_mul]

theorem BB_eq {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X)
    (A B : TransferMatrix N) :
    BB X A B = (1 / N : ℂ) * (-(trace (diagonal (dS w) * A) * trace (diagonal (dS w) * B))
      + EB r w A B) := by
  have e1 : BB X A B = (1 / N : ℂ) * ∑ i, ∑ j, ∑ p, ∑ q,
      ((covF r w i j p q : ℝ) : ℂ) * (A j p * B q i) := by
    unfold BB
    simp only [trace_XAXB]
    rw [Finset.sum_comm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_comm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Finset.sum_comm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [Finset.sum_comm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun q _ => ?_
    rw [← Finset.sum_mul]
    have := h.cov i j p q
    simp only [ek]
    rw [this]; push_cast; ring
  rw [e1, cov_contract r w fun i j p q => A j p * B q i]
  congr 1
  rw [EB, trace_diag_mul, trace_diag_mul, trace_diag_mul_diag_mul]
  have a1 : ∑ i, ∑ j, ((eps i * eps j * ww w i * ww w j : ℝ) : ℂ) * (A j j * B i i)
      = (∑ i, dS w i * A i i) * ∑ i, dS w i * B i i := by
    rw [Finset.sum_comm, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    simp only [dS]; push_cast; ring
  have a2 : ∑ i, ∑ p, ((eps i * eps p * ww w i * ww w p : ℝ) : ℂ) * (A i p * B p i)
      = ∑ i, ∑ j, dS w i * A i j * dS w j * B j i := by
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    simp only [dS]; push_cast; ring
  have a3 : ∑ i, ∑ j, ((ww w i * ww w j : ℝ) : ℂ) * (A j i.swap * B j.swap i)
      = ∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i.swap * B j.swap i := by
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    push_cast; ring
  rw [a1, a2, a3]
  simp only [← mul_assoc]
  ring

/-- Correction-free form of `DD` (times `N`), with all terms. -/
noncomputable def ED (r : ℝ) (w : Fin N → ℝ) (A B : TransferMatrix N) : ℂ :=
  ∑ i, (ww w i : ℂ) ^ 2 * A i i * B i i
    - trace (diagonal (dS w) * A) * trace (diagonal (dS w) * B)
    + r * (∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i * B j.swap i.swap
      - ∑ i, (ww w i : ℂ) ^ 2 * A i i * B i.swap i.swap
      - ∑ i, (ww w i : ℂ) ^ 2 * A i.swap i * B i i.swap)

theorem DD_eq {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X)
    (A B : TransferMatrix N) :
    DD X A B = (1 / N : ℂ) * (-(trace (diagonal (dS w) * A * diagonal (dS w) * B))
      + ED r w A B) := by
  have e1 : DD X A B = (1 / N : ℂ) * ∑ i, ∑ j, ∑ p, ∑ q,
      ((covF r w i j p q : ℝ) : ℂ) * (A j i * B q p) := by
    unfold DD
    simp only [trace_XA_XB]
    rw [Finset.sum_comm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_comm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Finset.sum_comm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [Finset.sum_comm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun q _ => ?_
    rw [← Finset.sum_mul]
    have := h.cov i j p q
    simp only [ek]
    rw [this]; push_cast; ring
  rw [e1, cov_contract r w fun i j p q => A j i * B q p]
  congr 1
  rw [ED, trace_diag_mul, trace_diag_mul, trace_diag_mul_diag_mul]
  have a1 : ∑ i, ∑ p, ((eps i * eps p * ww w i * ww w p : ℝ) : ℂ) * (A i i * B p p)
      = (∑ i, dS w i * A i i) * ∑ i, dS w i * B i i := by
    rw [Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    simp only [dS]; push_cast; ring
  have a2 : ∑ i, ∑ j, ((eps i * eps j * ww w i * ww w j : ℝ) : ℂ) * (A j i * B i j)
      = ∑ i, ∑ j, dS w i * A i j * dS w j * B j i := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    simp only [dS]; push_cast; ring
  have a3 : ∑ i, ∑ j, ((ww w i * ww w j : ℝ) : ℂ) * (A j i * B j.swap i.swap)
      = ∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i * B j.swap i.swap := by
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    push_cast; ring
  rw [a1, a2, a3]
  simp only [← mul_assoc]
  ring

end Wire

end ModCov

section ModCovBound

/-! Norm bounds for the correction terms. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

theorem norm_entry_le {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]
    (A : Matrix m n ℂ) (i : m) (j : n) : ‖A i j‖ ≤ ‖A‖ := by
  have h := Matrix.l2_opNorm_mulVec A (EuclideanSpace.single j (1 : ℂ))
  have h2 : ‖(EuclideanSpace.single j (1 : ℂ))‖ = 1 := by simp
  rw [h2, mul_one] at h
  refine le_trans ?_ h
  have h3 := EuclideanSpace.norm_eq (WithLp.toLp 2 (A.mulVec (EuclideanSpace.single j (1 : ℂ))))
  have h4 : (A.mulVec (EuclideanSpace.single j (1 : ℂ))) i = A i j := by
    simp [mulVec, dotProduct]
  have h5 := PiLp.norm_apply_le (WithLp.toLp 2 (A.mulVec (EuclideanSpace.single j (1 : ℂ)))) i
  simpa [h4] using h5

theorem norm_trace_le (A : TransferMatrix N) : ‖trace A‖ ≤ 2 * N * ‖A‖ := by
  calc ‖trace A‖ ≤ ∑ i, ‖A i i‖ := norm_sum_le _ _
    _ ≤ ∑ _i : Chan N, ‖A‖ := Finset.sum_le_sum fun i _ => norm_entry_le A i i
    _ = 2 * N * ‖A‖ := by
        rw [Finset.sum_const, Finset.card_univ, Fintype.card_sum, Fintype.card_fin, nsmul_eq_mul]
        push_cast; ring

theorem frob_le (A : TransferMatrix N) : ∑ i, ∑ j, ‖A i j‖ ^ 2 ≤ 2 * N * ‖A‖ ^ 2 := by
  have h : ((∑ i, ∑ j, ‖A i j‖ ^ 2 : ℝ) : ℂ) = trace (A * Aᴴ) := by
    simp only [trace, diag_apply, mul_apply, conjTranspose_apply]
    push_cast
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq]; push_cast; rfl
  have h0 : 0 ≤ ∑ i, ∑ j, ‖A i j‖ ^ 2 := by positivity
  have h1 : ‖((∑ i, ∑ j, ‖A i j‖ ^ 2 : ℝ) : ℂ)‖ ≤ 2 * N * ‖A * Aᴴ‖ := by
    rw [h]; exact norm_trace_le _
  rw [Complex.norm_real, Real.norm_of_nonneg h0] at h1
  refine h1.trans ?_
  have h2 : ‖A * Aᴴ‖ ≤ ‖A‖ ^ 2 := by
    refine (norm_mul_le _ _).trans ?_
    rw [Matrix.l2_opNorm_conjTranspose]; exact (sq _).symm.le
  gcongr

/-- Cauchy-Schwarz for a pairing of entries through two bijections of the index pairs. -/
theorem sum_pair_le (A B : TransferMatrix N) (e : Chan N × Chan N ≃ Chan N × Chan N)
    (f : Chan N × Chan N ≃ Chan N × Chan N) :
    ∑ x : Chan N × Chan N, ‖A (e x).1 (e x).2‖ * ‖B (f x).1 (f x).2‖ ≤ 2 * N * ‖A‖ * ‖B‖ := by
  have hA : ∑ x : Chan N × Chan N, ‖A (e x).1 (e x).2‖ ^ 2 ≤ 2 * N * ‖A‖ ^ 2 := by
    rw [Equiv.sum_comp e (fun y => ‖A y.1 y.2‖ ^ 2), Fintype.sum_prod_type]; exact frob_le A
  have hB : ∑ x : Chan N × Chan N, ‖B (f x).1 (f x).2‖ ^ 2 ≤ 2 * N * ‖B‖ ^ 2 := by
    rw [Equiv.sum_comp f (fun y => ‖B y.1 y.2‖ ^ 2), Fintype.sum_prod_type]; exact frob_le B
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ
    (fun x : Chan N × Chan N => ‖A (e x).1 (e x).2‖) (fun x => ‖B (f x).1 (f x).2‖)
  refine abs_le_of_sq_le_sq' (b := 2 * N * ‖A‖ * ‖B‖) ?_ (by positivity) |>.2
  calc _ ≤ _ := hcs
    _ ≤ (2 * N * ‖A‖ ^ 2) * (2 * N * ‖B‖ ^ 2) := by gcongr
    _ = _ := by ring

theorem dS_norm_le {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) : ‖dS w‖ ≤ 1 := by
  rw [pi_norm_le_iff_of_nonneg zero_le_one]
  rintro (i | i) <;> simp [dS, eps, ww, abs_of_nonneg (h0 i), h1 i]

theorem dW_norm_le {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) : ‖dW w‖ ≤ 1 := by
  rw [pi_norm_le_iff_of_nonneg zero_le_one]
  rintro (i | i) <;> simp [dW, ww, abs_of_nonneg (h0 i), h1 i]

theorem ww_nonneg {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i) (i : Chan N) : 0 ≤ ww w i := by
  rcases i with i | i <;> simp [ww, h0 i]

theorem ww_le {w : Fin N → ℝ} (h1 : ∀ i, w i ≤ 1) (i : Chan N) : ww w i ≤ 1 := by
  rcases i with i | i <;> simp [ww, h1 i]

theorem diag_sum_le {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    (A B : TransferMatrix N) (e f : Chan N → Chan N × Chan N) :
    ‖∑ i, (ww w i : ℂ) ^ 2 * A (e i).1 (e i).2 * B (f i).1 (f i).2‖ ≤ 2 * N * ‖A‖ * ‖B‖ := by
  calc _ ≤ ∑ i, ‖(ww w i : ℂ) ^ 2 * A (e i).1 (e i).2 * B (f i).1 (f i).2‖ := norm_sum_le _ _
    _ ≤ ∑ _i : Chan N, ‖A‖ * ‖B‖ := by
        refine Finset.sum_le_sum fun i _ => ?_
        rw [norm_mul, norm_mul, norm_pow, Complex.norm_real, Real.norm_of_nonneg (ww_nonneg h0 i)]
        have a := norm_entry_le A (e i).1 (e i).2
        have b := norm_entry_le B (f i).1 (f i).2
        have c : ww w i ^ 2 ≤ 1 := pow_le_one₀ (ww_nonneg h0 i) (ww_le h1 i)
        calc _ ≤ 1 * ‖A‖ * ‖B‖ := by gcongr
          _ = _ := by ring
    _ = _ := by simp; ring

theorem norm_diag_mul_le {d : Chan N → ℂ} (hd : ‖d‖ ≤ 1) (A : TransferMatrix N) :
    ‖diagonal d * A‖ ≤ ‖A‖ := by
  refine (norm_mul_le _ _).trans ?_
  rw [Matrix.l2_opNorm_diagonal]
  exact mul_le_of_le_one_left (norm_nonneg _) hd

theorem trace_SASB_le {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    (A B : TransferMatrix N) :
    ‖trace (diagonal (dS w) * A * diagonal (dS w) * B)‖ ≤ 2 * N * ‖A‖ * ‖B‖ := by
  have hS := dS_norm_le h0 h1
  calc _ ≤ 2 * N * ‖diagonal (dS w) * A * diagonal (dS w) * B‖ := norm_trace_le _
    _ ≤ 2 * N * (‖A‖ * ‖B‖) := by
        rw [Matrix.mul_assoc]
        gcongr
        exact (norm_mul_le _ _).trans
          (mul_le_mul (norm_diag_mul_le hS A) (norm_diag_mul_le hS B) (norm_nonneg _)
            (norm_nonneg _))
    _ = _ := by ring

theorem EB_norm_le {r : ℝ} (hr : r = 0 ∨ r = 1) {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) (A B : TransferMatrix N) : ‖EB r w A B‖ ≤ 10 * N * ‖A‖ * ‖B‖ := by
  have t1 := trace_SASB_le h0 h1 A B
  have t2 := diag_sum_le h0 h1 A B (fun i => (i, i)) (fun i => (i, i))
  have t3 := diag_sum_le h0 h1 A B (fun i => (i, i.swap)) (fun i => (i.swap, i))
  have t4 := diag_sum_le h0 h1 A B (fun i => (i.swap, i.swap)) (fun i => (i, i))
  have t5 : ‖∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i.swap * B j.swap i‖ ≤ 2 * N * ‖A‖ * ‖B‖ := by
    refine le_trans ?_ (sum_pair_le A B
      ((Equiv.prodComm _ _).trans (Equiv.prodCongr (Equiv.refl _) (Equiv.sumComm _ _)))
      ((Equiv.prodComm _ _).trans (Equiv.prodCongr (Equiv.sumComm _ _) (Equiv.refl _))))
    rw [Fintype.sum_prod_type]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => (norm_sum_le _ _).trans
      (Finset.sum_le_sum fun j _ => ?_))
    simp only [Equiv.trans_apply, Equiv.prodComm_apply, Prod.swap_prod_mk, Equiv.prodCongr_apply,
      Prod.map_apply, Equiv.refl_apply, Equiv.sumComm_apply]
    rw [norm_mul, norm_mul, norm_mul, Complex.norm_real, Complex.norm_real,
      Real.norm_of_nonneg (ww_nonneg h0 i), Real.norm_of_nonneg (ww_nonneg h0 j)]
    have a := ww_le h1 i
    have b := ww_le h1 j
    have a' := ww_nonneg h0 i
    have b' := ww_nonneg h0 j
    calc _ ≤ 1 * 1 * ‖A j i.swap‖ * ‖B j.swap i‖ := by gcongr
      _ = _ := by ring
  simp only at t2 t3 t4
  have hr' : ‖(r : ℂ)‖ ≤ 1 := by rcases hr with h | h <;> simp [h]
  unfold EB
  refine (norm_add_le _ _).trans ?_
  have s1 := norm_add_le (-trace (diagonal (dS w) * A * diagonal (dS w) * B))
    (∑ i, (ww w i : ℂ) ^ 2 * A i i * B i i)
  rw [norm_neg] at s1
  have s2 := norm_sub_le (∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i.swap * B j.swap i
      - ∑ i, (ww w i : ℂ) ^ 2 * A i i.swap * B i.swap i)
      (∑ i, (ww w i : ℂ) ^ 2 * A i.swap i.swap * B i i)
  have s3 := norm_sub_le (∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i.swap * B j.swap i)
      (∑ i, (ww w i : ℂ) ^ 2 * A i i.swap * B i.swap i)
  have s4 : ‖(r : ℂ) * (∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i.swap * B j.swap i
      - ∑ i, (ww w i : ℂ) ^ 2 * A i i.swap * B i.swap i
      - ∑ i, (ww w i : ℂ) ^ 2 * A i.swap i.swap * B i i)‖ ≤ 6 * N * ‖A‖ * ‖B‖ := by
    rw [norm_mul]
    calc _ ≤ 1 * _ := mul_le_mul_of_nonneg_right hr' (norm_nonneg _)
      _ ≤ _ := by linarith
  linarith

theorem ED_norm_le {r : ℝ} (hr : r = 0 ∨ r = 1) {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) (A B : TransferMatrix N) :
    ‖ED r w A B‖ ≤ 8 * N * ‖A‖ * ‖B‖
      + ‖trace (diagonal (dS w) * A)‖ * ‖trace (diagonal (dS w) * B)‖ := by
  have t2 := diag_sum_le h0 h1 A B (fun i => (i, i)) (fun i => (i, i))
  have t3 := diag_sum_le h0 h1 A B (fun i => (i, i)) (fun i => (i.swap, i.swap))
  have t4 := diag_sum_le h0 h1 A B (fun i => (i.swap, i)) (fun i => (i, i.swap))
  have t5 : ‖∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i * B j.swap i.swap‖ ≤ 2 * N * ‖A‖ * ‖B‖ := by
    refine le_trans ?_ (sum_pair_le A B (Equiv.prodComm _ _)
      ((Equiv.prodComm _ _).trans (Equiv.prodCongr (Equiv.sumComm _ _) (Equiv.sumComm _ _))))
    rw [Fintype.sum_prod_type]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => (norm_sum_le _ _).trans
      (Finset.sum_le_sum fun j _ => ?_))
    simp only [Equiv.trans_apply, Equiv.prodComm_apply, Prod.swap_prod_mk, Equiv.prodCongr_apply,
      Prod.map_apply, Equiv.sumComm_apply]
    rw [norm_mul, norm_mul, norm_mul, Complex.norm_real, Complex.norm_real,
      Real.norm_of_nonneg (ww_nonneg h0 i), Real.norm_of_nonneg (ww_nonneg h0 j)]
    have a := ww_le h1 i
    have b := ww_le h1 j
    have a' := ww_nonneg h0 i
    have b' := ww_nonneg h0 j
    calc _ ≤ 1 * 1 * ‖A j i‖ * ‖B j.swap i.swap‖ := by gcongr
      _ = _ := by ring
  simp only at t2 t3 t4
  have hr' : ‖(r : ℂ)‖ ≤ 1 := by rcases hr with h | h <;> simp [h]
  unfold ED
  refine (norm_add_le _ _).trans ?_
  have s1 := norm_sub_le (∑ i, (ww w i : ℂ) ^ 2 * A i i * B i i)
    (trace (diagonal (dS w) * A) * trace (diagonal (dS w) * B))
  rw [norm_mul (trace _)] at s1
  have s2 := norm_sub_le (∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i * B j.swap i.swap
      - ∑ i, (ww w i : ℂ) ^ 2 * A i i * B i.swap i.swap)
      (∑ i, (ww w i : ℂ) ^ 2 * A i.swap i * B i i.swap)
  have s3 := norm_sub_le (∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i * B j.swap i.swap)
      (∑ i, (ww w i : ℂ) ^ 2 * A i i * B i.swap i.swap)
  have s4 : ‖(r : ℂ) * (∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i * B j.swap i.swap
      - ∑ i, (ww w i : ℂ) ^ 2 * A i i * B i.swap i.swap
      - ∑ i, (ww w i : ℂ) ^ 2 * A i.swap i * B i i.swap)‖ ≤ 6 * N * ‖A‖ * ‖B‖ := by
    rw [norm_mul]
    calc _ ≤ 1 * _ := mul_le_mul_of_nonneg_right hr' (norm_nonneg _)
      _ ≤ _ := by linarith
  linarith

end Wire

end ModCovBound

section ModWords

/-! Words in the letter `Q` with commuting decorations, and their first and second variations. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

/-- Sum over the positions of the letter `none` in a word: `l = a ++ none :: b ↦ f a b`. -/
def splitQ {α β : Type*} [AddCommMonoid β] (f : List (Option α) → List (Option α) → β) :
    List (Option α) → β
  | [] => 0
  | none :: l => f [] l + splitQ (fun a b => f (none :: a) b) l
  | some d :: l => splitQ (fun a b => f (some d :: a) b) l

/-- Number of letters `Q`. -/
def cnt {α : Type*} : List (Option α) → ℕ
  | [] => 0
  | none :: l => cnt l + 1
  | some _ :: l => cnt l

@[simp] theorem cnt_nil {α : Type*} : cnt ([] : List (Option α)) = 0 := rfl
@[simp] theorem cnt_none {α : Type*} (l : List (Option α)) : cnt (none :: l) = cnt l + 1 := rfl
@[simp] theorem cnt_some {α : Type*} (d : α) (l : List (Option α)) : cnt (some d :: l) = cnt l :=
  rfl
@[simp] theorem cnt_append {α : Type*} (l l' : List (Option α)) :
    cnt (l ++ l') = cnt l + cnt l' := by
  induction l with
  | nil => simp
  | cons a l ih => cases a <;> simp [ih]; ring

theorem map_splitQ {α β γ : Type*} [AddCommMonoid β] [AddCommMonoid γ] (φ : β →+ γ)
    (f : List (Option α) → List (Option α) → β) (l : List (Option α)) :
    φ (splitQ f l) = splitQ (fun a b => φ (f a b)) l := by
  induction l generalizing f with
  | nil => simp [splitQ]
  | cons a l ih => cases a <;> simp [splitQ, ih]

theorem splitQ_add {α β : Type*} [AddCommMonoid β]
    (f g : List (Option α) → List (Option α) → β) (l : List (Option α)) :
    splitQ (fun a b => f a b + g a b) l = splitQ f l + splitQ g l := by
  induction l generalizing f g with
  | nil => simp [splitQ]
  | cons a l ih =>
      cases a
      · simp only [splitQ, ih]; exact add_add_add_comm _ _ _ _
      · simp [splitQ, ih]

/-- Congruence for `splitQ`: only genuine splittings matter. -/
theorem splitQ_congr {α β : Type*} [AddCommMonoid β]
    {f g : List (Option α) → List (Option α) → β} {l : List (Option α)}
    (h : ∀ a b, l = a ++ none :: b → f a b = g a b) : splitQ f l = splitQ g l := by
  induction l generalizing f g with
  | nil => simp [splitQ]
  | cons a l ih =>
      cases a with
      | none =>
          simp only [splitQ]
          rw [h [] l rfl]
          congr 1
          exact ih fun a b hab => h (none :: a) b (by rw [hab]; rfl)
      | some d =>
          simp only [splitQ]
          exact ih fun a b hab => h (some d :: a) b (by rw [hab]; rfl)

/-- Bound for `splitQ`. -/
theorem norm_splitQ_le {α β : Type*} [SeminormedAddCommGroup β]
    {f : List (Option α) → List (Option α) → β} {l : List (Option α)} {C : ℝ}
    (h : ∀ a b, l = a ++ none :: b → ‖f a b‖ ≤ C) : ‖splitQ f l‖ ≤ cnt l * C := by
  induction l generalizing f with
  | nil => simp [splitQ]
  | cons a l ih =>
      cases a with
      | none =>
          simp only [splitQ, cnt_none]
          refine (norm_add_le _ _).trans ?_
          have h1 := h [] l rfl
          have h2 := ih (f := fun a b => f (none :: a) b)
            fun a b hab => h (none :: a) b (by rw [hab]; rfl)
          push_cast
          linarith
      | some d =>
          simp only [splitQ, cnt_some]
          exact ih fun a b hab => h (some d :: a) b (by rw [hab]; rfl)

theorem splitQ_sum {α β ι : Type*} [AddCommMonoid β] (s : Finset ι)
    (f : ι → List (Option α) → List (Option α) → β) (l : List (Option α)) :
    ∑ k ∈ s, splitQ (f k) l = splitQ (fun a b => ∑ k ∈ s, f k a b) l := by
  induction l generalizing f with
  | nil => simp [splitQ]
  | cons a l ih => cases a <;> simp [splitQ, ih, Finset.sum_add_distrib]

variable {N : ℕ}

/-- Value of a letter. -/
def ltr (Q : TransferMatrix N) : Option (Chan N → ℂ) → TransferMatrix N
  | none => Q
  | some d => diagonal d

/-- Value of a word. -/
def Wd (Q : TransferMatrix N) (l : List (Option (Chan N → ℂ))) : TransferMatrix N :=
  (l.map (ltr Q)).prod

@[simp] theorem Wd_nil (Q : TransferMatrix N) : Wd Q [] = 1 := rfl
@[simp] theorem Wd_none (Q : TransferMatrix N) (l) : Wd Q (none :: l) = Q * Wd Q l := by
  simp [Wd, ltr]
@[simp] theorem Wd_some (Q : TransferMatrix N) (d) (l) :
    Wd Q (some d :: l) = diagonal d * Wd Q l := by simp [Wd, ltr]
@[simp] theorem Wd_append (Q : TransferMatrix N) (l l') : Wd Q (l ++ l') = Wd Q l * Wd Q l' := by
  simp [Wd]

/-- First variation of a word. -/
def Wd1 (Q V : TransferMatrix N) : List (Option (Chan N → ℂ)) → TransferMatrix N
  | [] => 0
  | none :: l => V * Wd Q l + Q * Wd1 Q V l
  | some d :: l => diagonal d * Wd1 Q V l

/-- Second variation of a word (coefficient of `τ²`). -/
def Wd2 (Q V V2 : TransferMatrix N) : List (Option (Chan N → ℂ)) → TransferMatrix N
  | [] => 0
  | none :: l => V2 * Wd Q l + V * Wd1 Q V l + Q * Wd2 Q V V2 l
  | some d :: l => diagonal d * Wd2 Q V V2 l

theorem mul_splitQ (A : TransferMatrix N) (f : List (Option (Chan N → ℂ)) →
    List (Option (Chan N → ℂ)) → TransferMatrix N) (l) :
    A * splitQ f l = splitQ (fun a b => A * f a b) l :=
  map_splitQ (AddMonoidHom.mulLeft A) f l

theorem Wd1_eq (Q V : TransferMatrix N) (l) :
    Wd1 Q V l = splitQ (fun a b => Wd Q a * V * Wd Q b) l := by
  induction l with
  | nil => rfl
  | cons a l ih =>
      cases a with
      | none => simp only [Wd1, splitQ, ih, mul_splitQ, Wd_nil, Wd_none, Matrix.one_mul,
          Matrix.mul_assoc]
      | some d => simp only [Wd1, splitQ, ih, mul_splitQ, Wd_some, Matrix.mul_assoc]

theorem Wd2_eq (Q V V2 : TransferMatrix N) (l) :
    Wd2 Q V V2 l = splitQ (fun a b => Wd Q a * V2 * Wd Q b) l
      + splitQ (fun a b => splitQ (fun a' b' => Wd Q a * V * Wd Q a' * V * Wd Q b') b) l := by
  induction l with
  | nil => simp [Wd2, splitQ]
  | cons a l ih =>
      cases a with
      | none =>
          simp only [Wd2, splitQ, ih, Wd1_eq, mul_splitQ, Matrix.mul_add, Wd_nil, Wd_none,
            Matrix.one_mul, Matrix.mul_assoc]
          abel
      | some d => simp only [Wd2, splitQ, ih, mul_splitQ, Matrix.mul_add, Wd_some, Matrix.mul_assoc]

/-- A word is normalised when all its decorations have norm at most one. -/
def Nz (l : List (Option (Chan N → ℂ))) : Prop := ∀ d, some d ∈ l → ‖d‖ ≤ 1

theorem Nz.append {l l' : List (Option (Chan N → ℂ))} (h : Nz l) (h' : Nz l') : Nz (l ++ l') := by
  intro d hd
  rcases List.mem_append.mp hd with hd | hd
  exacts [h d hd, h' d hd]

theorem Nz.left {l l' : List (Option (Chan N → ℂ))} (h : Nz (l ++ l')) : Nz l :=
  fun d hd => h d (List.mem_append_left _ hd)

theorem Nz.right {l l' : List (Option (Chan N → ℂ))} (h : Nz (l ++ l')) : Nz l' :=
  fun d hd => h d (List.mem_append_right _ hd)

theorem Nz.cons_some {d : Chan N → ℂ} {l} (hd : ‖d‖ ≤ 1) (h : Nz l) : Nz (some d :: l) := by
  intro e he
  rcases List.mem_cons.mp he with he | he
  · cases he; exact hd
  · exact h e he

theorem Nz.cons_none {l : List (Option (Chan N → ℂ))} (h : Nz l) : Nz (none :: l) := by
  intro e he
  rcases List.mem_cons.mp he with he | he
  · cases he
  · exact h e he

theorem Nz.tail {a} {l : List (Option (Chan N → ℂ))} (h : Nz (a :: l)) : Nz l :=
  fun d hd => h d (List.mem_cons_of_mem _ hd)

theorem Nz.nil : Nz ([] : List (Option (Chan N → ℂ))) := fun d hd => by simp at hd

theorem norm_Wd_le {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) {l} (hl : Nz l) : ‖Wd Q l‖ ≤ 1 := by
  induction l with
  | nil =>
      rw [Wd_nil, ← Matrix.diagonal_one, Matrix.l2_opNorm_diagonal]
      exact (pi_norm_le_iff_of_nonneg zero_le_one).mpr fun i => by simp
  | cons a l ih =>
      cases a with
      | none =>
          rw [Wd_none]
          exact (norm_mul_le _ _).trans (mul_le_one₀ hQ (norm_nonneg _) (ih hl.tail))
      | some d =>
          rw [Wd_some]
          refine (norm_mul_le _ _).trans (mul_le_one₀ ?_ (norm_nonneg _) (ih hl.tail))
          rw [Matrix.l2_opNorm_diagonal]; exact hl d (by simp)

end Wire

end ModWords

section ModContract

/-! Contractions of the flow variations `Vf`, `V2f` against the slab covariance. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

theorem flux_sq (N : ℕ) : fluxForm N * fluxForm N = 1 := by simp [fluxForm, fromBlocks_multiply]

theorem flux_mul_flux_mul (A : TransferMatrix N) : fluxForm N * (fluxForm N * A) = A := by
  rw [← Matrix.mul_assoc, flux_sq, Matrix.one_mul]

theorem flux_eq_diag (N : ℕ) : fluxForm N = diagonal (fun i => ((eps i : ℝ) : ℂ)) := by
  unfold fluxForm
  ext i j
  rcases i with i | i <;> rcases j with j | j <;>
    simp [fromBlocks, diagonal_apply, eps, Matrix.one_apply, Sum.inl.injEq, Sum.inr.injEq]
  split_ifs <;> simp

theorem conserving_star {X : TransferMatrix N} (h : Conserving X) :
    Xᴴ = -(fluxForm N * X * fluxForm N) := by
  unfold Conserving at h
  have h1 : Xᴴ * fluxForm N = -(fluxForm N * X) := eq_neg_of_add_eq_zero_left h
  calc Xᴴ = Xᴴ * fluxForm N * fluxForm N := by rw [Matrix.mul_assoc, flux_sq, Matrix.mul_one]
    _ = _ := by rw [h1]; simp

theorem AdmQ.flux_comm {Q : TransferMatrix N} (h : AdmQ Q) :
    fluxForm N * Q = -(Q * fluxForm N) := by
  calc fluxForm N * Q = fluxForm N * Q * fluxForm N * fluxForm N := by
        rw [Matrix.mul_assoc, flux_sq, Matrix.mul_one]
    _ = _ := by rw [h.odd]; simp

theorem AdmQ.flux_one_sub {Q : TransferMatrix N} (h : AdmQ Q) :
    fluxForm N * (1 - Q) = (1 + Q) * fluxForm N := by
  rw [Matrix.mul_sub, h.flux_comm, Matrix.add_mul]; simp

theorem AdmQ.flux_one_add {Q : TransferMatrix N} (h : AdmQ Q) :
    fluxForm N * (1 + Q) = (1 - Q) * fluxForm N := by
  rw [Matrix.mul_add, h.flux_comm, Matrix.sub_mul]; simp [sub_eq_add_neg]

theorem Vf_eq {Q X : TransferMatrix N} (hX : Conserving X) :
    Vf Q X = (1 / 2 : ℂ) • ((1 - Q) * X * (1 + Q)
      - (1 + Q) * (fluxForm N * X * fluxForm N) * (1 - Q)) := by
  unfold Vf
  rw [conserving_star hX]
  simp [sub_eq_add_neg]

/-- cyclic shift -/
theorem trace_cyc (A B : TransferMatrix N) : trace (A * B) = trace (B * A) := trace_mul_comm A B

theorem pair_expand {Q X : TransferMatrix N} (hX : Conserving X) (Y Z : TransferMatrix N) :
    trace (Vf Q X * Y * Vf Q X * Z) = (1 / 4 : ℂ) * (
      trace (X * ((1 + Q) * Y * (1 - Q)) * X * ((1 + Q) * Z * (1 - Q)))
      - trace (X * ((1 + Q) * Y * (1 + Q) * fluxForm N) * X
          * (fluxForm N * (1 - Q) * Z * (1 - Q)))
      - trace (X * (fluxForm N * (1 - Q) * Y * (1 - Q)) * X
          * ((1 + Q) * Z * (1 + Q) * fluxForm N))
      + trace (X * (fluxForm N * (1 - Q) * Y * (1 + Q) * fluxForm N) * X
          * (fluxForm N * (1 - Q) * Z * (1 + Q) * fluxForm N))) := by
  rw [Vf_eq hX]
  set P := 1 - Q
  set P' := 1 + Q
  set S := fluxForm N
  have c1 : trace (P * X * P' * Y * (P * X * P') * Z)
      = trace (X * (P' * Y * P) * X * (P' * Z * P)) := by
    rw [show P * X * P' * Y * (P * X * P') * Z = P * (X * P' * Y * P * X * P' * Z) by
      simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  have c2 : trace (P * X * P' * Y * (P' * (S * X * S) * P) * Z)
      = trace (X * (P' * Y * P' * S) * X * (S * P * Z * P)) := by
    rw [show P * X * P' * Y * (P' * (S * X * S) * P) * Z
      = P * (X * P' * Y * P' * S * X * S * P * Z) by simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  have c3 : trace (P' * (S * X * S) * P * Y * (P * X * P') * Z)
      = trace (X * (S * P * Y * P) * X * (P' * Z * P' * S)) := by
    rw [show P' * (S * X * S) * P * Y * (P * X * P') * Z
      = (P' * S) * (X * S * P * Y * P * X * P' * Z) by simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  have c4 : trace (P' * (S * X * S) * P * Y * (P' * (S * X * S) * P) * Z)
      = trace (X * (S * P * Y * P' * S) * X * (S * P * Z * P' * S)) := by
    rw [show P' * (S * X * S) * P * Y * (P' * (S * X * S) * P) * Z
      = (P' * S) * (X * S * P * Y * P' * S * X * S * P * Z) by simp only [Matrix.mul_assoc],
      trace_cyc]
    simp only [Matrix.mul_assoc]
  rw [← c1, ← c2, ← c3, ← c4]
  simp only [Matrix.smul_mul, Matrix.mul_smul, trace_smul, smul_eq_mul, Matrix.sub_mul,
    Matrix.mul_sub, trace_sub]
  ring

theorem single_expand {Q X : TransferMatrix N} (hQ : AdmQ Q) (hX : Conserving X)
    (Z : TransferMatrix N) :
    trace (V2f Q X * Z) = (1 / 8 : ℂ) * (
      trace (X * (1 - Q) * X * ((1 + Q) * Z * (1 - Q)))
      - trace (X * (1 + Q) * X * ((1 + Q) * Z * (1 - Q)))
      - 2 * trace (X * ((1 + Q) * fluxForm N) * X * (fluxForm N * (1 - Q) * Z * (1 - Q)))
      + 2 * trace (X * (fluxForm N * (1 - Q)) * X * ((1 + Q) * Z * (1 + Q) * fluxForm N))
      + trace (X * (1 + Q) * X * (fluxForm N * (1 - Q) * Z * (1 + Q) * fluxForm N))
      - trace (X * (1 - Q) * X * (fluxForm N * (1 - Q) * Z * (1 + Q) * fluxForm N))) := by
  unfold V2f
  rw [conserving_star hX, Vf_eq hX]
  have hP : fluxForm N * (1 - Q) = (1 + Q) * fluxForm N := hQ.flux_one_sub
  have hP' : fluxForm N * (1 + Q) = (1 - Q) * fluxForm N := hQ.flux_one_add
  set P := 1 - Q
  set P' := 1 + Q
  set S := fluxForm N
  have hS : S * S = 1 := flux_sq N
  have hSPS : S * P * S = P' := by rw [hP, Matrix.mul_assoc, hS, Matrix.mul_one]
  have hSPS' : S * P' * S = P := by rw [hP', Matrix.mul_assoc, hS, Matrix.mul_one]
  -- P X V
  have c1 : trace (P * X * (P * X * P') * Z) = trace (X * P * X * (P' * Z * P)) := by
    rw [show P * X * (P * X * P') * Z = P * (X * P * X * P' * Z) by
      simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  have c2 : trace (P * X * (P' * (S * X * S) * P) * Z)
      = trace (X * (P' * S) * X * (S * P * Z * P)) := by
    rw [show P * X * (P' * (S * X * S) * P) * Z = P * (X * P' * S * X * S * P * Z) by
      simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  -- V X P'
  have c3 : trace (P * X * P' * X * P' * Z) = trace (X * P' * X * (P' * Z * P)) := by
    rw [show P * X * P' * X * P' * Z = P * (X * P' * X * P' * Z) by
      simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  have c4 : trace (P' * (S * X * S) * P * X * P' * Z)
      = trace (X * (S * P) * X * (P' * Z * P' * S)) := by
    rw [show P' * (S * X * S) * P * X * P' * Z = (P' * S) * (X * S * P * X * P' * Z) by
      simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  -- V (S X S) P
  have c5 : trace (P * X * P' * (S * X * S) * P * Z)
      = trace (X * (P' * S) * X * (S * P * Z * P)) := by
    rw [show P * X * P' * (S * X * S) * P * Z = P * (X * P' * S * X * S * P * Z) by
      simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  have c6 : trace (P' * (S * X * S) * P * (S * X * S) * P * Z)
      = trace (X * P' * X * (S * P * Z * P' * S)) := by
    rw [show P' * (S * X * S) * P * (S * X * S) * P * Z
      = (P' * S) * (X * (S * P * S) * X * S * P * Z) by
      simp only [Matrix.mul_assoc], trace_cyc, hSPS]
    simp only [Matrix.mul_assoc]
  -- P' (S X S) V
  have c7 : trace (P' * (S * X * S) * (P * X * P') * Z)
      = trace (X * (S * P) * X * (P' * Z * P' * S)) := by
    rw [show P' * (S * X * S) * (P * X * P') * Z = (P' * S) * (X * S * P * X * P' * Z) by
      simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  have c8 : trace (P' * (S * X * S) * (P' * (S * X * S) * P) * Z)
      = trace (X * P * X * (S * P * Z * P' * S)) := by
    rw [show P' * (S * X * S) * (P' * (S * X * S) * P) * Z
      = (P' * S) * (X * (S * P' * S) * X * S * P * Z) by
      simp only [Matrix.mul_assoc], trace_cyc, hSPS']
    simp only [Matrix.mul_assoc]
  have e : (1 / 4 : ℂ) • (P * X * ((1 / 2 : ℂ) • (P * X * P' - P' * (S * X * S) * P))
      - (1 / 2 : ℂ) • (P * X * P' - P' * (S * X * S) * P) * X * P'
      + (1 / 2 : ℂ) • (P * X * P' - P' * (S * X * S) * P) * -(S * X * S) * P
      - P' * -(S * X * S) * ((1 / 2 : ℂ) • (P * X * P' - P' * (S * X * S) * P))) * Z
      = (1 / 8 : ℂ) • (P * X * (P * X * P') * Z - P * X * (P' * (S * X * S) * P) * Z
        - P * X * P' * X * P' * Z + P' * (S * X * S) * P * X * P' * Z
        - P * X * P' * (S * X * S) * P * Z + P' * (S * X * S) * P * (S * X * S) * P * Z
        + P' * (S * X * S) * (P * X * P') * Z - P' * (S * X * S) * (P' * (S * X * S) * P) * Z) := by
    simp only [Matrix.smul_mul, Matrix.mul_smul, Matrix.sub_mul, Matrix.mul_sub, Matrix.add_mul,
      Matrix.neg_mul, Matrix.mul_neg, smul_sub, smul_add, smul_smul, smul_neg]
    norm_num
    abel
  rw [e]
  simp only [trace_smul, trace_sub, trace_add, smul_eq_mul, c1, c2, c3, c4, c5, c6, c7, c8]
  ring

theorem first_expand {Q X : TransferMatrix N} (hX : Conserving X) (A : TransferMatrix N) :
    trace (Vf Q X * A) = trace (X * ((1 / 2 : ℂ) • ((1 + Q) * A * (1 - Q)
      - fluxForm N * (1 - Q) * A * (1 + Q) * fluxForm N))) := by
  rw [Vf_eq hX]
  set P := 1 - Q
  set P' := 1 + Q
  set S := fluxForm N
  have c1 : trace (P * X * P' * A) = trace (X * (P' * A * P)) := by
    rw [show P * X * P' * A = P * (X * P' * A) by simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  have c2 : trace (P' * (S * X * S) * P * A) = trace (X * (S * P * A * P' * S)) := by
    rw [show P' * (S * X * S) * P * A = (P' * S) * (X * S * P * A) by
      simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  simp only [Matrix.smul_mul, Matrix.mul_smul, trace_smul, smul_eq_mul, Matrix.sub_mul,
    Matrix.mul_sub, trace_sub, c1, c2]

end Wire

end ModContract

section ModContractSum

/-! Sums over the noise directions of the contractions: leading terms and explicit errors. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

/-- Mean weight. -/
noncomputable def wbar (w : Fin N → ℝ) : ℝ := (1 / N : ℝ) * ∑ i, w i

theorem flux_mul_dS (w : Fin N → ℝ) : fluxForm N * diagonal (dS w) = diagonal (dW w) := by
  rw [flux_eq_diag, diagonal_mul_diagonal]
  congr 1; funext i
  simp only [dS, dW]
  rw [← Complex.ofReal_mul]; congr 1
  rw [← mul_assoc, eps_sq, one_mul]

theorem dS_mul_flux (w : Fin N → ℝ) : diagonal (dS w) * fluxForm N = diagonal (dW w) := by
  rw [← flux_mul_dS, flux_eq_diag, diagonal_mul_diagonal, diagonal_mul_diagonal]
  congr 1; funext i; ring

theorem flux_dS_flux (w : Fin N → ℝ) :
    fluxForm N * diagonal (dS w) * fluxForm N = diagonal (dS w) := by
  rw [flux_mul_dS, ← flux_mul_dS, flux_eq_diag, diagonal_mul_diagonal, diagonal_mul_diagonal]
  congr 1; funext i
  have : ((eps i : ℝ) : ℂ) * ((eps i : ℝ) : ℂ) = 1 := by
    rw [← Complex.ofReal_mul, eps_sq]; simp
  linear_combination (dS w i) * this

theorem trace_dS (w : Fin N → ℝ) : trace (diagonal (dS w)) = 0 := by
  rw [trace_diagonal, Fintype.sum_sum_type]
  simp [dS, eps, ww]

theorem trace_dW (w : Fin N → ℝ) (hN : N ≠ 0) : trace (diagonal (dW w)) = 2 * N * (wbar w : ℂ) := by
  rw [trace_diagonal, Fintype.sum_sum_type]
  have : (N : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hN
  simp only [dW, ww, wbar, Sum.elim_inl, Sum.elim_inr]
  push_cast
  field_simp
  ring

theorem flux_diag_flux (d : Chan N → ℂ) :
    fluxForm N * diagonal d * fluxForm N = diagonal d := by
  rw [flux_eq_diag, diagonal_mul_diagonal, diagonal_mul_diagonal]
  congr 1; funext i
  have : ((eps i : ℝ) : ℂ) * ((eps i : ℝ) : ℂ) = 1 := by
    rw [← Complex.ofReal_mul, eps_sq]; simp
  linear_combination (d i) * this

/-- The trace of an odd matrix against a diagonal one vanishes. -/
theorem AdmQ.trace_diag_mul {Q : TransferMatrix N} (h : AdmQ Q) (d : Chan N → ℂ) :
    trace (diagonal d * Q) = 0 := by
  have h1 : trace (diagonal d * (fluxForm N * Q * fluxForm N)) = trace (diagonal d * Q) := by
    rw [show diagonal d * (fluxForm N * Q * fluxForm N)
      = (diagonal d * fluxForm N * Q) * fluxForm N by simp only [Matrix.mul_assoc], trace_cyc,
      show fluxForm N * (diagonal d * fluxForm N * Q) = (fluxForm N * diagonal d * fluxForm N) * Q by
        simp only [Matrix.mul_assoc], flux_diag_flux]
  rw [h.odd, Matrix.mul_neg, trace_neg] at h1
  exact self_eq_neg.mp h1.symm

/-- Leading part of the pair contraction. -/
noncomputable def pairL (w : Fin N → ℝ) (Q Y Z : TransferMatrix N) : ℂ :=
  trace ((1 - Q) * diagonal (dS w) * (1 + Q) * Y) * trace ((1 - Q) * diagonal (dS w) * (1 + Q) * Z)
  - trace ((1 + Q) * diagonal (dW w) * (1 + Q) * Y) * trace ((1 - Q) * diagonal (dW w) * (1 - Q) * Z)
  - trace ((1 - Q) * diagonal (dW w) * (1 - Q) * Y) * trace ((1 + Q) * diagonal (dW w) * (1 + Q) * Z)
  + trace ((1 + Q) * diagonal (dS w) * (1 - Q) * Y) * trace ((1 + Q) * diagonal (dS w) * (1 - Q) * Z)

/-- Error part of the pair contraction. -/
noncomputable def pairE (r : ℝ) (w : Fin N → ℝ) (Q Y Z : TransferMatrix N) : ℂ :=
  EB r w ((1 + Q) * Y * (1 - Q)) ((1 + Q) * Z * (1 - Q))
  - EB r w ((1 + Q) * Y * (1 + Q) * fluxForm N) (fluxForm N * (1 - Q) * Z * (1 - Q))
  - EB r w (fluxForm N * (1 - Q) * Y * (1 - Q)) ((1 + Q) * Z * (1 + Q) * fluxForm N)
  + EB r w (fluxForm N * (1 - Q) * Y * (1 + Q) * fluxForm N)
      (fluxForm N * (1 - Q) * Z * (1 + Q) * fluxForm N)

theorem tr_a (w : Fin N → ℝ) (Q Y : TransferMatrix N) :
    trace (diagonal (dS w) * ((1 + Q) * Y * (1 - Q)))
      = trace ((1 - Q) * diagonal (dS w) * (1 + Q) * Y) := by
  rw [show diagonal (dS w) * ((1 + Q) * Y * (1 - Q)) = (diagonal (dS w) * (1 + Q) * Y) * (1 - Q) by
    simp only [Matrix.mul_assoc], trace_cyc]
  simp only [Matrix.mul_assoc]

theorem tr_b (w : Fin N → ℝ) (Q Y : TransferMatrix N) :
    trace (diagonal (dS w) * ((1 + Q) * Y * (1 + Q) * fluxForm N))
      = trace ((1 + Q) * diagonal (dW w) * (1 + Q) * Y) := by
  rw [show diagonal (dS w) * ((1 + Q) * Y * (1 + Q) * fluxForm N)
    = (diagonal (dS w) * (1 + Q) * Y) * ((1 + Q) * fluxForm N) by
    simp only [Matrix.mul_assoc], trace_cyc, ← flux_mul_dS]
  simp only [Matrix.mul_assoc]

theorem tr_c (w : Fin N → ℝ) (Q Y : TransferMatrix N) :
    trace (diagonal (dS w) * (fluxForm N * (1 - Q) * Y * (1 - Q)))
      = trace ((1 - Q) * diagonal (dW w) * (1 - Q) * Y) := by
  rw [show diagonal (dS w) * (fluxForm N * (1 - Q) * Y * (1 - Q))
    = ((diagonal (dS w) * fluxForm N) * (1 - Q) * Y) * (1 - Q) by
    simp only [Matrix.mul_assoc], trace_cyc, dS_mul_flux]
  simp only [Matrix.mul_assoc]

theorem tr_d (w : Fin N → ℝ) (Q Y : TransferMatrix N) :
    trace (diagonal (dS w) * (fluxForm N * (1 - Q) * Y * (1 + Q) * fluxForm N))
      = trace ((1 + Q) * diagonal (dS w) * (1 - Q) * Y) := by
  rw [show diagonal (dS w) * (fluxForm N * (1 - Q) * Y * (1 + Q) * fluxForm N)
    = (diagonal (dS w) * fluxForm N * (1 - Q) * Y) * ((1 + Q) * fluxForm N) by
    simp only [Matrix.mul_assoc], trace_cyc,
    show (1 + Q) * fluxForm N * (diagonal (dS w) * fluxForm N * (1 - Q) * Y)
      = (1 + Q) * (fluxForm N * diagonal (dS w) * fluxForm N) * (1 - Q) * Y by
    simp only [Matrix.mul_assoc], flux_dS_flux]

theorem pair_sum {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X)
    (Q Y Z : TransferMatrix N) :
    ∑ k, trace (Vf Q (X (ek k)) * Y * Vf Q (X (ek k)) * Z)
      = (1 / (4 * N) : ℂ) * (-(pairL w Q Y Z) + pairE r w Q Y Z) := by
  simp only [fun k => pair_expand (h.cons (ek k)) (Q := Q) Y Z]
  rw [← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_sub_distrib]
  change (1 / 4 : ℂ) * (BB X _ _ - BB X _ _ - BB X _ _ + BB X _ _) = _
  rw [BB_eq h, BB_eq h, BB_eq h, BB_eq h, tr_a, tr_a, tr_b, tr_c, tr_c, tr_b, tr_d, tr_d]
  unfold pairL pairE
  have : (1 / (4 * N) : ℂ) = (1 / 4) * (1 / N) := by rw [one_div_mul_one_div]
  rw [this]
  ring

/-- Error part of the single contraction. -/
noncomputable def singleE (r : ℝ) (w : Fin N → ℝ) (Q Z : TransferMatrix N) : ℂ :=
  EB r w (1 - Q) ((1 + Q) * Z * (1 - Q))
  - EB r w (1 + Q) ((1 + Q) * Z * (1 - Q))
  - 2 * EB r w ((1 + Q) * fluxForm N) (fluxForm N * (1 - Q) * Z * (1 - Q))
  + 2 * EB r w (fluxForm N * (1 - Q)) ((1 + Q) * Z * (1 + Q) * fluxForm N)
  + EB r w (1 + Q) (fluxForm N * (1 - Q) * Z * (1 + Q) * fluxForm N)
  - EB r w (1 - Q) (fluxForm N * (1 - Q) * Z * (1 + Q) * fluxForm N)

theorem single_sum {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X)
    (hN : N ≠ 0) {Q : TransferMatrix N} (hQ : AdmQ Q) (Z : TransferMatrix N) :
    ∑ k, trace (V2f Q (X (ek k)) * Z)
      = -(wbar w : ℂ) * trace ((Q * diagonal (dW w) + diagonal (dW w) * Q) * Z)
        + (1 / (8 * N) : ℂ) * singleE r w Q Z := by
  simp only [fun k => single_expand hQ (h.cons (ek k)) Z]
  rw [← Finset.mul_sum, Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_add_distrib,
    Finset.sum_sub_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
  change (1 / 8 : ℂ) * (BB X _ _ - BB X _ _ - 2 * BB X _ _ + 2 * BB X _ _ + BB X _ _ - BB X _ _) = _
  have t1 : trace (diagonal (dS w) * (1 - Q)) = 0 := by
    rw [Matrix.mul_sub, trace_sub, hQ.trace_diag_mul, Matrix.mul_one, trace_dS, sub_zero]
  have t2 : trace (diagonal (dS w) * (1 + Q)) = 0 := by
    rw [Matrix.mul_add, trace_add, hQ.trace_diag_mul, Matrix.mul_one, trace_dS, add_zero]
  have t3 : trace (diagonal (dS w) * ((1 + Q) * fluxForm N)) = 2 * N * (wbar w : ℂ) := by
    rw [← Matrix.mul_assoc, trace_cyc, ← Matrix.mul_assoc, flux_mul_dS, Matrix.mul_add, trace_add,
      hQ.trace_diag_mul, Matrix.mul_one, trace_dW w hN, add_zero]
  have t4 : trace (diagonal (dS w) * (fluxForm N * (1 - Q))) = 2 * N * (wbar w : ℂ) := by
    rw [← Matrix.mul_assoc, dS_mul_flux, Matrix.mul_sub, trace_sub,
      hQ.trace_diag_mul, Matrix.mul_one, trace_dW w hN, sub_zero]
  rw [BB_eq h, BB_eq h, BB_eq h, BB_eq h, BB_eq h, BB_eq h, t1, t2, t3, t4, tr_c, tr_b]
  have hN' : (N : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hN
  have e1 : (Q * diagonal (dW w) + diagonal (dW w) * Q) * Z
      = -((1 / 2 : ℂ) • ((1 - Q) * diagonal (dW w) * (1 - Q) * Z
        - (1 + Q) * diagonal (dW w) * (1 + Q) * Z)) := by
    have : (1 - Q) * diagonal (dW w) * (1 - Q) * Z - (1 + Q) * diagonal (dW w) * (1 + Q) * Z
        = (-2 : ℂ) • ((Q * diagonal (dW w) + diagonal (dW w) * Q) * Z) := by
      rw [show (-2 : ℂ) = -1 + -1 by norm_num, add_smul, neg_one_smul]
      noncomm_ring
    rw [this, smul_smul]; norm_num
  rw [e1, trace_neg, trace_smul, trace_sub, smul_eq_mul]
  unfold singleE
  field_simp
  ring

/-- Gradient transported to the noise. -/
noncomputable def Gd (Q A : TransferMatrix N) : TransferMatrix N :=
  (1 / 2 : ℂ) • ((1 + Q) * A * (1 - Q) - fluxForm N * (1 - Q) * A * (1 + Q) * fluxForm N)

theorem gamma_sum {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X)
    (Q A B : TransferMatrix N) :
    ∑ k, trace (Vf Q (X (ek k)) * A) * trace (Vf Q (X (ek k)) * B)
      = (1 / N : ℂ) * (-(trace (diagonal (dS w) * Gd Q A * diagonal (dS w) * Gd Q B))
      + ED r w (Gd Q A) (Gd Q B)) := by
  simp only [fun k A => first_expand (h.cons (ek k)) (Q := Q) A]
  change DD X (Gd Q A) (Gd Q B) = _
  exact DD_eq h _ _

theorem trace_dS_Gd (w : Fin N → ℝ) (Q A : TransferMatrix N) :
    trace (diagonal (dS w) * Gd Q A)
      = trace ((diagonal (dS w) * Q - Q * diagonal (dS w)) * A) := by
  unfold Gd
  rw [Matrix.mul_smul, trace_smul, Matrix.mul_sub, trace_sub, tr_a, tr_d, ← trace_sub, smul_eq_mul]
  have : (1 - Q) * diagonal (dS w) * (1 + Q) * A - (1 + Q) * diagonal (dS w) * (1 - Q) * A
      = (2 : ℂ) • ((diagonal (dS w) * Q - Q * diagonal (dS w)) * A) := by
    rw [two_smul]; noncomm_ring
  rw [this, trace_smul, smul_eq_mul]; ring

end Wire

end ModContractSum

section ModGener

/-! The generator on traces of words: leading quadratic form plus a bounded error. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

section formal
variable {α : Type*}

/-- `φ` of `(1 + e₁ Q) d (1 + e₂ Q) y`. -/
def Om (φ : List (Option α) → ℂ) (e₁ e₂ : ℂ) (d : α) (y : List (Option α)) : ℂ :=
  φ (some d :: y) + e₂ * φ (some d :: none :: y) + e₁ * φ (none :: some d :: y)
    + e₁ * e₂ * φ (none :: some d :: none :: y)

/-- Pair part of the generator. -/
def pairG (φ : List (Option α) → ℂ) (dS dW : α) (y z : List (Option α)) : ℂ :=
  Om φ (-1) 1 dS y * Om φ (-1) 1 dS z - Om φ 1 1 dW y * Om φ (-1) (-1) dW z
    - Om φ (-1) (-1) dW y * Om φ 1 1 dW z + Om φ 1 (-1) dS y * Om φ 1 (-1) dS z

/-- Single part of the generator. -/
def singG (φ : List (Option α) → ℂ) (dW : α) (y : List (Option α)) : ℂ :=
  φ (none :: some dW :: y) + φ (some dW :: none :: y)

/-- The limiting (quadratic) generator on word functionals. -/
noncomputable def GG (wb : ℂ) (dS dW : α) (φ : List (Option α) → ℂ) (l : List (Option α)) : ℂ :=
  -wb * splitQ (fun a b => singG φ dW (b ++ a)) l
    - (1 / 4) * splitQ (fun a b => splitQ (fun a' b' => pairG φ dS dW a' (b' ++ a)) b) l

end formal

variable {N : ℕ}

/-- Trace of a word. -/
noncomputable def tw (Q : TransferMatrix N) (l : List (Option (Chan N → ℂ))) : ℂ := trace (Wd Q l)

/-- Normalised trace of a word. -/
noncomputable def ntw (Q : TransferMatrix N) (l : List (Option (Chan N → ℂ))) : ℂ := tw Q l / N

theorem trace_Om (Q : TransferMatrix N) (e₁ e₂ : ℂ) (d : Chan N → ℂ) (y) :
    trace ((1 + e₁ • Q) * diagonal d * (1 + e₂ • Q) * Wd Q y) = Om (tw Q) e₁ e₂ d y := by
  unfold Om tw
  simp only [Wd_some, Wd_none, Matrix.add_mul, Matrix.mul_add, Matrix.one_mul, Matrix.mul_one,
    trace_add, Matrix.smul_mul, Matrix.mul_smul, trace_smul, smul_eq_mul, Matrix.mul_assoc]
  ring

theorem Om_ntw (Q : TransferMatrix N) (e₁ e₂ : ℂ) (d : Chan N → ℂ) (y) :
    Om (ntw Q) e₁ e₂ d y = Om (tw Q) e₁ e₂ d y / N := by
  unfold Om ntw; ring

theorem pairL_words (w : Fin N → ℝ) (Q : TransferMatrix N) (y z) :
    pairL w Q (Wd Q y) (Wd Q z) = pairG (tw Q) (dS w) (dW w) y z := by
  have h1 : (1 : TransferMatrix N) - Q = 1 + (-1 : ℂ) • Q := by
    rw [neg_one_smul, sub_eq_add_neg]
  have h2 : (1 : TransferMatrix N) + Q = 1 + (1 : ℂ) • Q := by rw [one_smul]
  unfold pairL pairG
  rw [h1, h2]
  simp only [trace_Om]

theorem pairG_ntw (w : Fin N → ℝ) (Q : TransferMatrix N) (y z) :
    pairG (ntw Q) (dS w) (dW w) y z = pairG (tw Q) (dS w) (dW w) y z / N ^ 2 := by
  unfold pairG
  simp only [Om_ntw]
  ring

/-- Generator on the trace of a word: sum over the noise directions of the second variation. -/
noncomputable def LW (X : Noise N → TransferMatrix N) (Q : TransferMatrix N)
    (l : List (Option (Chan N → ℂ))) : ℂ :=
  ∑ k, trace (Wd2 Q (Vf Q (X (ek k))) (V2f Q (X (ek k))) l)

/-- Error term of the generator on words. -/
noncomputable def errW (r : ℝ) (w : Fin N → ℝ) (Q : TransferMatrix N)
    (l : List (Option (Chan N → ℂ))) : ℂ :=
  splitQ (fun a b => (1 / (8 * N) : ℂ) * singleE r w Q (Wd Q (b ++ a))) l
    + splitQ (fun a b => splitQ (fun a' b' =>
        (1 / (4 * N) : ℂ) * pairE r w Q (Wd Q a') (Wd Q (b' ++ a))) b) l

theorem LW_eq {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X)
    (hN : N ≠ 0) {Q : TransferMatrix N} (hQ : AdmQ Q) (l) :
    LW X Q l = N * GG (wbar w) (dS w) (dW w) (ntw Q) l + errW r w Q l := by
  have hN' : (N : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hN
  unfold LW
  have e1 : ∀ k, trace (Wd2 Q (Vf Q (X (ek k))) (V2f Q (X (ek k))) l)
      = splitQ (fun a b => trace (V2f Q (X (ek k)) * Wd Q (b ++ a))) l
        + splitQ (fun a b => splitQ (fun a' b' =>
          trace (Vf Q (X (ek k)) * Wd Q a' * Vf Q (X (ek k)) * Wd Q (b' ++ a))) b) l := by
    intro k
    rw [Wd2_eq, trace_add]
    have t : ∀ (f : List (Option (Chan N → ℂ)) → List (Option (Chan N → ℂ)) → TransferMatrix N) l,
        trace (splitQ f l) = splitQ (fun a b => trace (f a b)) l :=
      fun f l => map_splitQ (traceAddMonoidHom (Chan N) ℂ) f l
    rw [t, t]
    congr 1
    · refine splitQ_congr fun a b _ => ?_
      rw [Matrix.mul_assoc, trace_cyc, Wd_append]; simp only [Matrix.mul_assoc]
    · refine splitQ_congr fun a b _ => ?_
      rw [t]
      refine splitQ_congr fun a' b' _ => ?_
      rw [show Wd Q a * Vf Q (X (ek k)) * Wd Q a' * Vf Q (X (ek k)) * Wd Q b'
        = Wd Q a * (Vf Q (X (ek k)) * Wd Q a' * Vf Q (X (ek k)) * Wd Q b') by
        simp only [Matrix.mul_assoc], trace_cyc, Wd_append]
      simp only [Matrix.mul_assoc]
  simp only [e1]
  rw [Finset.sum_add_distrib, splitQ_sum, splitQ_sum]
  have s1 : splitQ (fun a b => ∑ k, trace (V2f Q (X (ek k)) * Wd Q (b ++ a))) l
      = splitQ (fun a b => -(wbar w : ℂ) * trace ((Q * diagonal (dW w) + diagonal (dW w) * Q)
          * Wd Q (b ++ a)) + (1 / (8 * N) : ℂ) * singleE r w Q (Wd Q (b ++ a))) l :=
    splitQ_congr fun a b _ => single_sum h hN hQ _
  have s2 : splitQ (fun a b => ∑ k, splitQ (fun a' b' =>
        trace (Vf Q (X (ek k)) * Wd Q a' * Vf Q (X (ek k)) * Wd Q (b' ++ a))) b) l
      = splitQ (fun a b => splitQ (fun a' b' => (1 / (4 * N) : ℂ) *
          (-(pairG (tw Q) (dS w) (dW w) a' (b' ++ a))
            + pairE r w Q (Wd Q a') (Wd Q (b' ++ a)))) b) l :=
    splitQ_congr fun a b _ => by
      rw [splitQ_sum]
      exact splitQ_congr fun a' b' _ => by rw [pair_sum h, pairL_words]
  have m1 : ∀ (c : ℂ) (f : List (Option (Chan N → ℂ)) → List (Option (Chan N → ℂ)) → ℂ) l,
      c * splitQ f l = splitQ (fun a b => c * f a b) l :=
    fun c f l => map_splitQ (AddMonoidHom.mulLeft c) f l
  have t1 : splitQ (fun a b => -(wbar w : ℂ) * trace ((Q * diagonal (dW w) + diagonal (dW w) * Q)
          * Wd Q (b ++ a)) + (1 / (8 * N) : ℂ) * singleE r w Q (Wd Q (b ++ a))) l
      = (N * -(wbar w : ℂ)) * splitQ (fun a b => singG (ntw Q) (dW w) (b ++ a)) l
        + splitQ (fun a b => (1 / (8 * N) : ℂ) * singleE r w Q (Wd Q (b ++ a))) l := by
    rw [splitQ_add, m1]
    congr 1
    refine splitQ_congr fun a b _ => ?_
    unfold singG ntw tw
    simp only [Wd_none, Wd_some, Matrix.add_mul, trace_add, Matrix.mul_assoc]
    field_simp
  have t2 : splitQ (fun a b => splitQ (fun a' b' => (1 / (4 * N) : ℂ) *
          (-(pairG (tw Q) (dS w) (dW w) a' (b' ++ a))
            + pairE r w Q (Wd Q a') (Wd Q (b' ++ a)))) b) l
      = (N * -(1 / 4)) * splitQ (fun a b => splitQ (fun a' b' =>
          pairG (ntw Q) (dS w) (dW w) a' (b' ++ a)) b) l
        + splitQ (fun a b => splitQ (fun a' b' =>
          (1 / (4 * N) : ℂ) * pairE r w Q (Wd Q a') (Wd Q (b' ++ a))) b) l := by
    rw [m1, ← splitQ_add]
    refine splitQ_congr fun a b _ => ?_
    rw [m1, ← splitQ_add]
    refine splitQ_congr fun a' b' _ => ?_
    rw [pairG_ntw]
    field_simp
  rw [s1, s2, t1, t2]
  unfold GG errW
  ring

end Wire

end ModGener

section ModGenerBound

/-! Uniform bounds for the generator on words. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

theorem norm_one_le : ‖(1 : TransferMatrix N)‖ ≤ 1 := by
  rw [← Matrix.diagonal_one, Matrix.l2_opNorm_diagonal]
  exact (pi_norm_le_iff_of_nonneg zero_le_one).mpr fun i => by simp

theorem norm_flux_le : ‖fluxForm N‖ ≤ 1 := by
  rw [flux_eq_diag, Matrix.l2_opNorm_diagonal]
  refine (pi_norm_le_iff_of_nonneg zero_le_one).mpr fun i => ?_
  rcases i with i | i <;> simp [eps]

theorem AdmQ.norm_sub {Q : TransferMatrix N} (h : AdmQ Q) : ‖1 - Q‖ ≤ 2 :=
  (norm_sub_le _ _).trans (by linarith [h.norm_le, norm_one_le (N := N)])

theorem AdmQ.norm_add {Q : TransferMatrix N} (h : AdmQ Q) : ‖1 + Q‖ ≤ 2 :=
  (norm_add_le _ _).trans (by linarith [h.norm_le, norm_one_le (N := N)])

theorem mul_bd {A B : TransferMatrix N} {a b : ℝ} (hA : ‖A‖ ≤ a) (hB : ‖B‖ ≤ b) :
    ‖A * B‖ ≤ a * b :=
  (norm_mul_le _ _).trans (mul_le_mul hA hB (norm_nonneg _) ((norm_nonneg _).trans hA))

theorem EB_bd {r : ℝ} (hr : r = 0 ∨ r = 1) {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {A B : TransferMatrix N} {a b : ℝ} (hA : ‖A‖ ≤ a) (hB : ‖B‖ ≤ b) :
    ‖EB r w A B‖ ≤ 10 * N * (a * b) := by
  refine (EB_norm_le hr h0 h1 A B).trans ?_
  have := mul_le_mul hA hB (norm_nonneg _) ((norm_nonneg _).trans hA)
  have hN : (0 : ℝ) ≤ 10 * N := by positivity
  nlinarith

theorem pairE_norm_le {r : ℝ} (hr : r = 0 ∨ r = 1) {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {Q Y Z : TransferMatrix N} (hQ : AdmQ Q) (hY : ‖Y‖ ≤ 1) (hZ : ‖Z‖ ≤ 1) :
    ‖pairE r w Q Y Z‖ ≤ 640 * N := by
  have p := hQ.norm_sub
  have p' := hQ.norm_add
  have f := norm_flux_le (N := N)
  have a1 := EB_bd hr h0 h1 (mul_bd (mul_bd p' hY) p) (mul_bd (mul_bd p' hZ) p)
  have a2 := EB_bd hr h0 h1 (mul_bd (mul_bd (mul_bd p' hY) p') f)
    (mul_bd (mul_bd (mul_bd f p) hZ) p)
  have a3 := EB_bd hr h0 h1 (mul_bd (mul_bd (mul_bd f p) hY) p)
    (mul_bd (mul_bd (mul_bd p' hZ) p') f)
  have a4 := EB_bd hr h0 h1 (mul_bd (mul_bd (mul_bd (mul_bd f p) hY) p') f)
    (mul_bd (mul_bd (mul_bd (mul_bd f p) hZ) p') f)
  unfold pairE
  refine (norm_add_le _ _).trans ?_
  have b1 := norm_sub_le (EB r w ((1 + Q) * Y * (1 - Q)) ((1 + Q) * Z * (1 - Q))
    - EB r w ((1 + Q) * Y * (1 + Q) * fluxForm N) (fluxForm N * (1 - Q) * Z * (1 - Q)))
    (EB r w (fluxForm N * (1 - Q) * Y * (1 - Q)) ((1 + Q) * Z * (1 + Q) * fluxForm N))
  have b2 := norm_sub_le (EB r w ((1 + Q) * Y * (1 - Q)) ((1 + Q) * Z * (1 - Q)))
    (EB r w ((1 + Q) * Y * (1 + Q) * fluxForm N) (fluxForm N * (1 - Q) * Z * (1 - Q)))
  linarith

theorem singleE_norm_le {r : ℝ} (hr : r = 0 ∨ r = 1) {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {Q Z : TransferMatrix N} (hQ : AdmQ Q) (hZ : ‖Z‖ ≤ 1) :
    ‖singleE r w Q Z‖ ≤ 640 * N := by
  have p := hQ.norm_sub
  have p' := hQ.norm_add
  have f := norm_flux_le (N := N)
  have a1 := EB_bd hr h0 h1 p (mul_bd (mul_bd p' hZ) p)
  have a2 := EB_bd hr h0 h1 p' (mul_bd (mul_bd p' hZ) p)
  have a3 := EB_bd hr h0 h1 (mul_bd p' f) (mul_bd (mul_bd (mul_bd f p) hZ) p)
  have a4 := EB_bd hr h0 h1 (mul_bd f p) (mul_bd (mul_bd (mul_bd p' hZ) p') f)
  have a5 := EB_bd hr h0 h1 p' (mul_bd (mul_bd (mul_bd (mul_bd f p) hZ) p') f)
  have a6 := EB_bd hr h0 h1 p (mul_bd (mul_bd (mul_bd (mul_bd f p) hZ) p') f)
  unfold singleE
  set e1 := EB r w (1 - Q) ((1 + Q) * Z * (1 - Q))
  set e2 := EB r w (1 + Q) ((1 + Q) * Z * (1 - Q))
  set e3 := EB r w ((1 + Q) * fluxForm N) (fluxForm N * (1 - Q) * Z * (1 - Q))
  set e4 := EB r w (fluxForm N * (1 - Q)) ((1 + Q) * Z * (1 + Q) * fluxForm N)
  set e5 := EB r w (1 + Q) (fluxForm N * (1 - Q) * Z * (1 + Q) * fluxForm N)
  set e6 := EB r w (1 - Q) (fluxForm N * (1 - Q) * Z * (1 + Q) * fluxForm N)
  have t2 : ‖(2 : ℂ)‖ = 2 := by simp
  have b1 := norm_sub_le (e1 - e2 - 2 * e3 + 2 * e4 + e5) e6
  have b2 := norm_add_le (e1 - e2 - 2 * e3 + 2 * e4) e5
  have b3 := norm_add_le (e1 - e2 - 2 * e3) (2 * e4)
  have b4 := norm_sub_le (e1 - e2) (2 * e3)
  have b5 := norm_sub_le e1 e2
  rw [norm_mul, t2] at b3 b4
  linarith

theorem errW_norm_le {r : ℝ} (hr : r = 0 ∨ r = 1) {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) (hN : N ≠ 0) {Q : TransferMatrix N} (hQ : AdmQ Q)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    ‖errW r w Q l‖ ≤ 80 * cnt l + 160 * (cnt l) ^ 2 := by
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  unfold errW
  refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
  · refine (norm_splitQ_le (C := 80) fun a b hab => ?_).trans (by linarith)
    rw [hab] at hl
    have hZ := norm_Wd_le hQ.norm_le (hl.right.tail.append hl.left)
    rw [norm_mul]
    have := singleE_norm_le hr h0 h1 hQ hZ
    have e : ‖(1 / (8 * N) : ℂ)‖ = 1 / (8 * N) := by simp
    rw [e, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
    linarith
  · refine (norm_splitQ_le (C := cnt l * 160) fun a b hab => ?_).trans (by nlinarith)
    have hc : cnt b ≤ cnt l := by rw [hab]; simp; omega
    rw [hab] at hl
    have hb := hl.right.tail
    refine (norm_splitQ_le (C := 160) fun a' b' hab' => ?_).trans ?_
    · rw [hab'] at hb
      have hY := norm_Wd_le hQ.norm_le hb.left
      have hZ := norm_Wd_le hQ.norm_le (hb.right.tail.append hl.left)
      rw [norm_mul]
      have := pairE_norm_le hr h0 h1 hQ hY hZ
      have e : ‖(1 / (4 * N) : ℂ)‖ = 1 / (4 * N) := by simp
      rw [e, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
      linarith
    · have : (cnt b : ℝ) ≤ cnt l := by exact_mod_cast hc
      nlinarith

/-- Gradient of the trace of a word. -/
noncomputable def Gr (Q : TransferMatrix N) (l : List (Option (Chan N → ℂ))) : TransferMatrix N :=
  splitQ (fun a b => Wd Q (b ++ a)) l

theorem trace_Wd1 (Q V : TransferMatrix N) (l) : trace (Wd1 Q V l) = trace (V * Gr Q l) := by
  have t : ∀ (f : List (Option (Chan N → ℂ)) → List (Option (Chan N → ℂ)) → TransferMatrix N) l,
      trace (splitQ f l) = splitQ (fun a b => trace (f a b)) l :=
    fun f l => map_splitQ (traceAddMonoidHom (Chan N) ℂ) f l
  rw [Wd1_eq, Gr, mul_splitQ, t, t]
  refine splitQ_congr fun a b _ => ?_
  rw [Matrix.mul_assoc, trace_cyc, Wd_append]; simp only [Matrix.mul_assoc]

theorem Gr_norm_le {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) {l : List (Option (Chan N → ℂ))}
    (hl : Nz l) : ‖Gr Q l‖ ≤ cnt l := by
  refine (norm_splitQ_le (C := 1) fun a b hab => ?_).trans (by simp)
  rw [hab] at hl
  exact norm_Wd_le hQ (hl.right.tail.append hl.left)

/-- Diagonal rotations act on words as derivations, so their trace vanishes. -/
theorem Wd1_comm (Q : TransferMatrix N) (s : Chan N → ℂ) (l) :
    Wd1 Q (diagonal s * Q - Q * diagonal s) l = diagonal s * Wd Q l - Wd Q l * diagonal s := by
  induction l with
  | nil => simp [Wd1]
  | cons a l ih =>
      cases a with
      | none => simp only [Wd1, ih, Wd_none]; noncomm_ring
      | some d =>
          simp only [Wd1, ih, Wd_some, Matrix.mul_sub, ← Matrix.mul_assoc, diagonal_mul_diagonal]
          simp only [mul_comm]

theorem trace_comm_Gr (Q : TransferMatrix N) (s : Chan N → ℂ) (l) :
    trace ((diagonal s * Q - Q * diagonal s) * Gr Q l) = 0 := by
  rw [← trace_Wd1, Wd1_comm, trace_sub, trace_cyc, sub_self]

theorem Gd_norm_le {Q : TransferMatrix N} (hQ : AdmQ Q) {A : TransferMatrix N} {a : ℝ}
    (hA : ‖A‖ ≤ a) : ‖Gd Q A‖ ≤ 4 * a := by
  have p := hQ.norm_sub
  have p' := hQ.norm_add
  have f := norm_flux_le (N := N)
  unfold Gd
  rw [norm_smul]
  have a1 := mul_bd (mul_bd p' hA) p
  have a2 := mul_bd (mul_bd (mul_bd (mul_bd f p) hA) p') f
  have a3 := norm_sub_le ((1 + Q) * A * (1 - Q)) (fluxForm N * (1 - Q) * A * (1 + Q) * fluxForm N)
  have e : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
  rw [e]; linarith

theorem Vf_herm {Q : TransferMatrix N} (hQ : Qᴴ = Q) (X : TransferMatrix N) :
    (Vf Q X)ᴴ = Vf Q X := by
  unfold Vf
  simp only [conjTranspose_smul, conjTranspose_add, conjTranspose_mul, conjTranspose_sub,
    conjTranspose_one, hQ, conjTranspose_conjTranspose]
  rw [add_comm]
  simp [Matrix.mul_assoc]

theorem gamma_bound {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X)
    (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) (hN : N ≠ 0) {Q : TransferMatrix N} (hQ : AdmQ Q)
    {A B : TransferMatrix N} {a b : ℝ} (hA : ‖A‖ ≤ a) (hB : ‖B‖ ≤ b)
    (hS : trace ((diagonal (dS w) * Q - Q * diagonal (dS w)) * A) = 0) :
    ‖∑ k, trace (Vf Q (X (ek k)) * A) * trace (Vf Q (X (ek k)) * B)‖ ≤ 160 * a * b := by
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  rw [gamma_sum h, norm_mul]
  have gA := Gd_norm_le hQ hA
  have gB := Gd_norm_le hQ hB
  have s1 := trace_SASB_le h0 h1 (Gd Q A) (Gd Q B)
  have s2 := ED_norm_le h.r01 h0 h1 (Gd Q A) (Gd Q B)
  rw [trace_dS_Gd w Q A, hS, norm_zero, zero_mul, add_zero] at s2
  have s3 := norm_add_le (-trace (diagonal (dS w) * Gd Q A * diagonal (dS w) * Gd Q B))
    (ED r w (Gd Q A) (Gd Q B))
  rw [norm_neg] at s3
  have s4 : ‖Gd Q A‖ * ‖Gd Q B‖ ≤ (4 * a) * (4 * b) :=
    mul_le_mul gA gB (norm_nonneg _) ((norm_nonneg _).trans gA)
  have e : ‖(1 / N : ℂ)‖ = 1 / N := by simp
  rw [e, one_div, inv_mul_le_iff₀ hN']
  nlinarith

/-- Bound for the sum of squares of the first variation of a real part of a trace of a word. -/
theorem gamma_re_bound {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X)
    (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) (hN : N ≠ 0) {Q : TransferMatrix N} (hQ : AdmQ Q)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    ∑ k, (trace (Wd1 Q (Vf Q (X (ek k))) l)).re ^ 2 ≤ 160 * (cnt l : ℝ) ^ 2 := by
  have hG := Gr_norm_le hQ.norm_le hl
  have hG' : ‖(Gr Q l)ᴴ‖ ≤ cnt l := by rwa [Matrix.l2_opNorm_conjTranspose]
  have key := gamma_bound h h0 h1 hN hQ hG hG' (trace_comm_Gr Q (dS w) l)
  have e : ∑ k, trace (Vf Q (X (ek k)) * Gr Q l) * trace (Vf Q (X (ek k)) * (Gr Q l)ᴴ)
      = ((∑ k, ‖trace (Vf Q (X (ek k)) * Gr Q l)‖ ^ 2 : ℝ) : ℂ) := by
    push_cast
    refine Finset.sum_congr rfl fun k _ => ?_
    have : trace (Vf Q (X (ek k)) * (Gr Q l)ᴴ) = star (trace (Vf Q (X (ek k)) * Gr Q l)) := by
      rw [← trace_conjTranspose, conjTranspose_mul, Vf_herm hQ.herm, trace_cyc]
    rw [this, Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq]; push_cast; rfl
  rw [e, Complex.norm_real, Real.norm_of_nonneg (by positivity)] at key
  calc _ ≤ ∑ k, ‖trace (Vf Q (X (ek k)) * Gr Q l)‖ ^ 2 := by
        refine Finset.sum_le_sum fun k _ => ?_
        rw [trace_Wd1, ← sq_abs]
        exact pow_le_pow_left₀ (abs_nonneg _) (Complex.abs_re_le_norm _) 2
    _ ≤ _ := key
    _ = _ := by ring

end Wire

end ModGenerBound

section ModTDefs

/-! Functionals built from words that involve `T = 1 - Q²`. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF

namespace Wire

section formal
variable {α : Type*}

/-- `φ (d T)`. -/
def fT1 (φ : List (Option α) → ℂ) (d : α) : ℂ := φ [some d] - φ [some d, none, none]

/-- `φ (d T e T)`. -/
def fT2 (φ : List (Option α) → ℂ) (d e : α) : ℂ :=
  φ [some d, some e] - φ [some d, none, none, some e] - φ [some d, some e, none, none]
    + φ [some d, none, none, some e, none, none]

/-- `φ (d T³)`. -/
def fT3 (φ : List (Option α) → ℂ) (d : α) : ℂ :=
  φ [some d] - 3 * φ [some d, none, none] + 3 * φ [some d, none, none, none, none]
    - φ [some d, none, none, none, none, none, none]

/-- `φ (a Q b Q)`. -/
def fR (φ : List (Option α) → ℂ) (a b : α) : ℂ := φ [some a, none, some b, none]

/-- `φ (d Q w Q e T)`. -/
def fU1 (φ : List (Option α) → ℂ) (d w e : α) : ℂ :=
  φ [some d, none, some w, none, some e] - φ [some d, none, some w, none, some e, none, none]

/-- `φ (d T e Q w Q)`. -/
def fU2 (φ : List (Option α) → ℂ) (d e w : α) : ℂ :=
  φ [some d, some e, none, some w, none] - φ [some d, none, none, some e, none, some w, none]

/-- `φ (a Q T b T Q)`. -/
def fq (φ : List (Option α) → ℂ) (a b : α) : ℂ :=
  φ [some a, none, some b, none] - φ [some a, none, none, none, some b, none]
    - φ [some a, none, some b, none, none, none]
    + φ [some a, none, none, none, some b, none, none, none]

/-- `φ (a Q T T Q)`. -/
def fA (φ : List (Option α) → ℂ) (a : α) : ℂ :=
  φ [some a, none, none] - 2 * φ [some a, none, none, none, none]
    + φ [some a, none, none, none, none, none, none]

end formal

variable {N : ℕ}

/-- Decoration that acts on the right-moving half only. -/
def up (d : Fin N → ℝ) : Chan N → ℂ := Sum.elim (fun i => (d i : ℂ)) (fun _ => 0)

/-- Decoration that acts on the left-moving half only. -/
def dn (d : Fin N → ℝ) : Chan N → ℂ := Sum.elim (fun _ => 0) (fun i => (d i : ℂ))

end Wire

end ModTDefs

section ModTGen

/-! Exact word identities for the generator: values of `GG` (with `φ = ntw Q`, `Q` odd) on the words
that make up `fR`, `fT1`, `fT2`, `fT3`. The main results are `gg_R`, `gg_T1`, `gg_T2`, `gg_T2_one`
and `gg_T3`; all helpers carry the prefix `tg`.

Method. An odd `Q` has the form `[[0, B], [C, 0]]`, so a word with one-sided decorations is a
product of `N × N` matrices: `tgPP`, `tgPM`, `tgMP`, `tgMM` are the four blocks of a word and `tgT`
is the normalised trace on one half. `tg_singG` and `tg_pairG` rewrite the generator in terms of
these blocks. Every trace that occurs then contains the weight `w` exactly once; rotating `w` to the
front and moving a trailing decoration next to it is a normal form for these cyclic words, and
`ring` closes the goals.

Only the oddness of `Q` is used (neither self-adjointness nor the norm bound), and `N = 0` is
allowed. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF

namespace Wire

variable {N : ℕ}

/-- `κ(e) = ⟨w e⟩ + ⟨w R e R*⟩`. -/
def kapF (φ : List (Option (Chan N → ℂ)) → ℂ) (w e : Fin N → ℝ) : ℂ :=
  φ [some (up (w * e))] + fR φ (dn w) (up e)

/-! ### One half of the channel space -/

/-- Normalised trace on one half. -/
noncomputable def tgT (M : Matrix (Fin N) (Fin N) ℂ) : ℂ := trace M / N

/-- A decoration as a diagonal matrix on one half. -/
def tgD (d : Fin N → ℝ) : Matrix (Fin N) (Fin N) ℂ := diagonal fun i => (d i : ℂ)

theorem tgT_zero : tgT (0 : Matrix (Fin N) (Fin N) ℂ) = 0 := by simp [tgT]

theorem tgT_neg (M : Matrix (Fin N) (Fin N) ℂ) : tgT (-M) = -tgT M := by
  unfold tgT; rw [trace_neg, neg_div]

theorem tgT_comm (A B : Matrix (Fin N) (Fin N) ℂ) : tgT (A * B) = tgT (B * A) := by
  unfold tgT; rw [trace_mul_comm]

theorem tgD_mul (a b : Fin N → ℝ) : tgD (a * b) = tgD a * tgD b := by
  unfold tgD
  rw [diagonal_mul_diagonal]
  congr 1; funext i; simp

theorem tgD_one : tgD (1 : Fin N → ℝ) = 1 := by simp [tgD]

theorem tgD_comm (a b : Fin N → ℝ) : tgD a * tgD b = tgD b * tgD a := by
  rw [← tgD_mul, mul_comm, tgD_mul]

theorem tgD_comm' (a b : Fin N → ℝ) (X : Matrix (Fin N) (Fin N) ℂ) :
    tgD a * (tgD b * X) = tgD b * (tgD a * X) := by
  rw [← Matrix.mul_assoc, tgD_comm, Matrix.mul_assoc]

theorem tgT_wbar (w : Fin N → ℝ) : (wbar w : ℂ) = tgT (tgD w) := by
  unfold wbar tgT tgD
  rw [trace_diagonal]
  push_cast
  ring

/-! ### Normal form of cyclic words -/

/-- Rotation of the first letter to the end. As a rewrite rule it is used for all letters except the
weight, so that it stops as soon as the weight comes first. -/
theorem tg_rot (X A Y : Matrix (Fin N) (Fin N) ℂ) : tgT (X * (A * Y)) = tgT (A * (Y * X)) := by
  rw [tgT_comm, Matrix.mul_assoc]

/-- A decoration at the end of a cyclic word joins the weight at its beginning. -/
theorem tg_end (w d : Fin N → ℝ) (X : Matrix (Fin N) (Fin N) ℂ) :
    tgT (tgD w * (X * tgD d)) = tgT (tgD w * (tgD d * X)) := by
  rw [← Matrix.mul_assoc, tgT_comm, ← Matrix.mul_assoc, tgD_comm, Matrix.mul_assoc]

theorem tg_end2 (w d : Fin N → ℝ) (X₁ X₂ : Matrix (Fin N) (Fin N) ℂ) :
    tgT (tgD w * (X₁ * (X₂ * tgD d))) = tgT (tgD w * (tgD d * (X₁ * X₂))) := by
  rw [← tg_end]; simp only [Matrix.mul_assoc]

theorem tg_end3 (w d : Fin N → ℝ) (X₁ X₂ X₃ : Matrix (Fin N) (Fin N) ℂ) :
    tgT (tgD w * (X₁ * (X₂ * (X₃ * tgD d)))) = tgT (tgD w * (tgD d * (X₁ * (X₂ * X₃)))) := by
  rw [← tg_end]; simp only [Matrix.mul_assoc]

theorem tg_end5 (w d : Fin N → ℝ) (X₁ X₂ X₃ X₄ X₅ : Matrix (Fin N) (Fin N) ℂ) :
    tgT (tgD w * (X₁ * (X₂ * (X₃ * (X₄ * (X₅ * tgD d))))))
      = tgT (tgD w * (tgD d * (X₁ * (X₂ * (X₃ * (X₄ * X₅)))))) := by
  rw [← tg_end]; simp only [Matrix.mul_assoc]

/-! ### Blocks of letters and words -/

/-- An odd matrix is block off-diagonal. -/
theorem tg_blocks {Q : TransferMatrix N} (h : fluxForm N * Q * fluxForm N = -Q) :
    ∃ B C : Matrix (Fin N) (Fin N) ℂ, Q = fromBlocks 0 B C 0 := by
  refine ⟨Q.toBlocks₁₂, Q.toBlocks₂₁, ?_⟩
  have e : Q = fromBlocks Q.toBlocks₁₁ Q.toBlocks₁₂ Q.toBlocks₂₁ Q.toBlocks₂₂ :=
    (fromBlocks_toBlocks Q).symm
  rw [e] at h
  simp only [fluxForm, fromBlocks_multiply, fromBlocks_neg, Matrix.one_mul, Matrix.mul_one,
    Matrix.zero_mul, Matrix.mul_zero, add_zero, zero_add, Matrix.neg_mul, Matrix.mul_neg,
    neg_neg, fromBlocks_inj] at h
  have z : ∀ A : Matrix (Fin N) (Fin N) ℂ, A = -A → A = 0 := fun A hA => by
    ext i j
    exact self_eq_neg.mp (congrFun (congrFun hA i) j)
  rw [z _ h.1, z _ h.2.2.2] at e
  exact e

theorem tg_up (d : Fin N → ℝ) :
    (diagonal (up d) : TransferMatrix N) = fromBlocks (tgD d) 0 0 0 := by
  unfold up tgD
  rw [← fromBlocks_diagonal]
  simp

theorem tg_dn (d : Fin N → ℝ) :
    (diagonal (dn d) : TransferMatrix N) = fromBlocks 0 0 0 (tgD d) := by
  unfold dn tgD
  rw [← fromBlocks_diagonal]
  simp

theorem tg_dW (w : Fin N → ℝ) :
    (diagonal (dW w) : TransferMatrix N) = fromBlocks (tgD w) 0 0 (tgD w) := by
  unfold tgD
  rw [fromBlocks_diagonal]
  congr 1; funext i
  rcases i with i | i <;> simp [dW, ww]

theorem tg_dS (w : Fin N → ℝ) :
    (diagonal (dS w) : TransferMatrix N) = fromBlocks (tgD w) 0 0 (-tgD w) := by
  unfold tgD
  rw [diagonal_neg, fromBlocks_diagonal]
  congr 1; funext i
  rcases i with i | i <;> simp [dS, ww, eps]

section blocks
variable (B C : Matrix (Fin N) (Fin N) ℂ)

/-- Upper left block of a word. -/
def tgPP (l : List (Option (Chan N → ℂ))) : Matrix (Fin N) (Fin N) ℂ :=
  (Wd (fromBlocks 0 B C 0) l).toBlocks₁₁

/-- Upper right block of a word. -/
def tgPM (l : List (Option (Chan N → ℂ))) : Matrix (Fin N) (Fin N) ℂ :=
  (Wd (fromBlocks 0 B C 0) l).toBlocks₁₂

/-- Lower left block of a word. -/
def tgMP (l : List (Option (Chan N → ℂ))) : Matrix (Fin N) (Fin N) ℂ :=
  (Wd (fromBlocks 0 B C 0) l).toBlocks₂₁

/-- Lower right block of a word. -/
def tgMM (l : List (Option (Chan N → ℂ))) : Matrix (Fin N) (Fin N) ℂ :=
  (Wd (fromBlocks 0 B C 0) l).toBlocks₂₂

theorem tg_Wd (l) : Wd (fromBlocks 0 B C 0) l
    = fromBlocks (tgPP B C l) (tgPM B C l) (tgMP B C l) (tgMM B C l) :=
  (fromBlocks_toBlocks _).symm

theorem tg_nil : tgPP B C [] = 1 ∧ tgPM B C [] = 0 ∧ tgMP B C [] = 0 ∧ tgMM B C [] = 1 := by
  have h := tg_Wd B C []
  rw [Wd_nil, ← fromBlocks_one, fromBlocks_inj] at h
  exact ⟨h.1.symm, h.2.1.symm, h.2.2.1.symm, h.2.2.2.symm⟩

theorem tg_none (l) : tgPP B C (none :: l) = B * tgMP B C l ∧ tgPM B C (none :: l) = B * tgMM B C l
    ∧ tgMP B C (none :: l) = C * tgPP B C l ∧ tgMM B C (none :: l) = C * tgPM B C l := by
  have h := tg_Wd B C (none :: l)
  rw [Wd_none, tg_Wd B C l, fromBlocks_multiply, fromBlocks_inj] at h
  simp only [Matrix.zero_mul, zero_add, add_zero] at h
  exact ⟨h.1.symm, h.2.1.symm, h.2.2.1.symm, h.2.2.2.symm⟩

theorem tg_some_up (d : Fin N → ℝ) (l) : tgPP B C (some (up d) :: l) = tgD d * tgPP B C l
    ∧ tgPM B C (some (up d) :: l) = tgD d * tgPM B C l
    ∧ tgMP B C (some (up d) :: l) = 0 ∧ tgMM B C (some (up d) :: l) = 0 := by
  have h := tg_Wd B C (some (up d) :: l)
  rw [Wd_some, tg_Wd B C l, tg_up, fromBlocks_multiply, fromBlocks_inj] at h
  simp only [Matrix.zero_mul, add_zero] at h
  exact ⟨h.1.symm, h.2.1.symm, h.2.2.1.symm, h.2.2.2.symm⟩

theorem tg_some_dn (d : Fin N → ℝ) (l) : tgPP B C (some (dn d) :: l) = 0
    ∧ tgPM B C (some (dn d) :: l) = 0
    ∧ tgMP B C (some (dn d) :: l) = tgD d * tgMP B C l
    ∧ tgMM B C (some (dn d) :: l) = tgD d * tgMM B C l := by
  have h := tg_Wd B C (some (dn d) :: l)
  rw [Wd_some, tg_Wd B C l, tg_dn, fromBlocks_multiply, fromBlocks_inj] at h
  simp only [Matrix.zero_mul, zero_add, add_zero] at h
  exact ⟨h.1.symm, h.2.1.symm, h.2.2.1.symm, h.2.2.2.symm⟩

theorem tg_some_dW (w : Fin N → ℝ) (l) : tgPP B C (some (dW w) :: l) = tgD w * tgPP B C l
    ∧ tgPM B C (some (dW w) :: l) = tgD w * tgPM B C l
    ∧ tgMP B C (some (dW w) :: l) = tgD w * tgMP B C l
    ∧ tgMM B C (some (dW w) :: l) = tgD w * tgMM B C l := by
  have h := tg_Wd B C (some (dW w) :: l)
  rw [Wd_some, tg_Wd B C l, tg_dW, fromBlocks_multiply, fromBlocks_inj] at h
  simp only [Matrix.zero_mul, zero_add, add_zero] at h
  exact ⟨h.1.symm, h.2.1.symm, h.2.2.1.symm, h.2.2.2.symm⟩

theorem tg_some_dS (w : Fin N → ℝ) (l) : tgPP B C (some (dS w) :: l) = tgD w * tgPP B C l
    ∧ tgPM B C (some (dS w) :: l) = tgD w * tgPM B C l
    ∧ tgMP B C (some (dS w) :: l) = -(tgD w * tgMP B C l)
    ∧ tgMM B C (some (dS w) :: l) = -(tgD w * tgMM B C l) := by
  have h := tg_Wd B C (some (dS w) :: l)
  rw [Wd_some, tg_Wd B C l, tg_dS, fromBlocks_multiply, fromBlocks_inj] at h
  simp only [Matrix.zero_mul, zero_add, add_zero, Matrix.neg_mul] at h
  exact ⟨h.1.symm, h.2.1.symm, h.2.2.1.symm, h.2.2.2.symm⟩

theorem tg_ntw (l) : ntw (fromBlocks 0 B C 0) l = tgT (tgPP B C l) + tgT (tgMM B C l) := by
  have t : ∀ X Y Z T : Matrix (Fin N) (Fin N) ℂ,
      trace (fromBlocks X Y Z T) = trace X + trace T := fun X Y Z T => by
    simp [trace, Fintype.sum_sum_type]
  unfold ntw tw tgT
  rw [tg_Wd, t, add_div]

/-! ### The generator through blocks -/

variable (w : Fin N → ℝ)

/-- Even words, upper side: `φ (w⁺ y) + φ (Q w⁻ Q y)` for `X` the upper left block of `y`. -/
noncomputable def tgFP (X : Matrix (Fin N) (Fin N) ℂ) : ℂ :=
  tgT (tgD w * X) + tgT (tgD w * (C * (X * B)))

/-- Even words, lower side: `φ (w⁻ y) + φ (Q w⁺ Q y)` for `X` the lower right block of `y`. -/
noncomputable def tgFM (X : Matrix (Fin N) (Fin N) ℂ) : ℂ :=
  tgT (tgD w * X) + tgT (tgD w * (B * (X * C)))

/-- Odd words: `φ (w⁺ Q y) + φ (Q w⁻ y)` for `X` the lower left block of `y`. -/
noncomputable def tgGP (X : Matrix (Fin N) (Fin N) ℂ) : ℂ :=
  tgT (tgD w * (B * X)) + tgT (tgD w * (X * B))

/-- Odd words: `φ (w⁻ Q y) + φ (Q w⁺ y)` for `X` the upper right block of `y`. -/
noncomputable def tgGM (X : Matrix (Fin N) (Fin N) ℂ) : ℂ :=
  tgT (tgD w * (C * X)) + tgT (tgD w * (X * C))

theorem tgFP_zero : tgFP B C w 0 = 0 := by simp [tgFP, tgT_zero]
theorem tgFM_zero : tgFM B C w 0 = 0 := by simp [tgFM, tgT_zero]
theorem tgGP_zero : tgGP B w 0 = 0 := by simp [tgGP, tgT_zero]
theorem tgGM_zero : tgGM C w 0 = 0 := by simp [tgGM, tgT_zero]

/-- The single part of the generator through blocks. -/
theorem tg_singG (y) : singG (ntw (fromBlocks 0 B C 0)) (dW w) y
    = tgGP B w (tgMP B C y) + tgGM C w (tgPM B C y) := by
  unfold singG tgGP tgGM
  simp only [tg_ntw, tg_none, tg_some_dW]
  rw [tg_rot B, tg_rot C]
  ring

theorem tg_Om_dW (e₁ e₂ : ℂ) (y) : Om (ntw (fromBlocks 0 B C 0)) e₁ e₂ (dW w) y
    = (tgT (tgD w * tgPP B C y) + tgT (tgD w * tgMM B C y)
        + e₁ * e₂ * (tgT (tgD w * (C * (tgPP B C y * B))) + tgT (tgD w * (B * (tgMM B C y * C)))))
      + (e₂ * (tgT (tgD w * (B * tgMP B C y)) + tgT (tgD w * (C * tgPM B C y)))
        + e₁ * (tgT (tgD w * (tgMP B C y * B)) + tgT (tgD w * (tgPM B C y * C)))) := by
  unfold Om
  simp only [tg_ntw, tg_none, tg_some_dW]
  simp only [tg_rot B, tg_rot C, Matrix.mul_assoc]
  ring

theorem tg_Om_dS (e₁ e₂ : ℂ) (y) : Om (ntw (fromBlocks 0 B C 0)) e₁ e₂ (dS w) y
    = (tgT (tgD w * tgPP B C y) - tgT (tgD w * tgMM B C y)
        + e₁ * e₂ * (-tgT (tgD w * (C * (tgPP B C y * B))) + tgT (tgD w * (B * (tgMM B C y * C)))))
      + (e₂ * (tgT (tgD w * (B * tgMP B C y)) - tgT (tgD w * (C * tgPM B C y)))
        + e₁ * (-tgT (tgD w * (tgMP B C y * B)) + tgT (tgD w * (tgPM B C y * C)))) := by
  unfold Om
  simp only [tg_ntw, tg_none, tg_some_dS, Matrix.mul_neg, tgT_neg]
  simp only [tg_rot B, tg_rot C, Matrix.mul_assoc]
  ring

/-- The pair part of the generator through blocks. For a one-sided word at most one of the four
blocks of `y` and one of the four blocks of `z` is non-zero. -/
theorem tg_pairG (y z) : pairG (ntw (fromBlocks 0 B C 0)) (dS w) (dW w) y z
    = -4 * (tgFP B C w (tgPP B C y) * tgFM B C w (tgMM B C z)
        + tgFM B C w (tgMM B C y) * tgFP B C w (tgPP B C z))
      + 4 * (tgGP B w (tgMP B C y) * tgGP B w (tgMP B C z)
        + tgGM C w (tgPM B C y) * tgGM C w (tgPM B C z)) := by
  unfold pairG tgFP tgFM tgGP tgGM
  simp only [tg_Om_dW, tg_Om_dS]
  ring

end blocks

/-! ### The identities

In each proof the first `simp only` evaluates `GG` on the given words, the second one unfolds both
sides to traces `tgT` of products of `N × N` matrices, the third one brings these to normal form. -/

variable {Q : TransferMatrix N}

/-- The generator on `φ (a⁻ Q b⁺ Q)`, for every value of the parameter `wb`. -/
theorem gg_R (hQ : AdmQ Q) (wb : ℂ) (w a b : Fin N → ℝ) :
    GG wb (dS w) (dW w) (ntw Q) [some (dn a), none, some (up b), none]
      = (ntw Q [some (up (w * a))] + fR (ntw Q) (dn a) (up w))
          * (ntw Q [some (up (w * b))] + fR (ntw Q) (dn w) (up b))
        - 2 * wb * fR (ntw Q) (dn (w * a)) (up b) - 2 * wb * fR (ntw Q) (dn a) (up (w * b)) := by
  obtain ⟨B, C, rfl⟩ := tg_blocks hQ.odd
  simp only [GG, splitQ, List.nil_append, List.cons_append, tg_singG, tg_pairG, tg_none,
    tg_some_up, tg_some_dn, tg_nil, Matrix.mul_one, tgFP_zero, tgFM_zero, tgGP_zero, tgGM_zero,
    mul_zero, add_zero, zero_add]
  simp only [tgFP, tgFM, tgGP, tgGM, fR, tg_ntw, tg_none, tg_some_up, tg_some_dn, tg_nil,
    Matrix.mul_one, tgT_zero, add_zero, zero_add, tgD_mul, Matrix.mul_assoc]
  simp only [tg_rot C, tg_rot (tgD a), tg_end3, Matrix.mul_assoc]
  ring

/-- The generator on `φ (d⁺ T)`. -/
theorem gg_T1 (hQ : AdmQ Q) (w d : Fin N → ℝ) :
    fT1 (GG (wbar w) (dS w) (dW w) (ntw Q)) (up d)
      = fT1 (ntw Q) (up w) * kapF (ntw Q) w d
        - 2 * (wbar w : ℂ) * fT1 (ntw Q) (up (w * d)) := by
  obtain ⟨B, C, rfl⟩ := tg_blocks hQ.odd
  simp only [fT1, GG, splitQ, List.nil_append, List.cons_append, tg_singG, tg_pairG, tg_none,
    tg_some_up, tg_nil, Matrix.mul_one, tgFM_zero, tgGP_zero, tgGM_zero, mul_zero, add_zero,
    zero_add]
  simp only [tgFP, tgFM, tgGP, tgGM, kapF, fR, tg_ntw, tg_none, tg_some_up, tg_some_dn, tg_nil,
    Matrix.mul_one, Matrix.one_mul, tgT_zero, add_zero, zero_add, tgD_mul, Matrix.mul_assoc,
    tgT_wbar]
  simp only [tg_end2]
  ring

/-- The generator on `φ (d⁺ T e⁺ T)`. -/
theorem gg_T2 (hQ : AdmQ Q) (w d e : Fin N → ℝ) :
    fT2 (GG (wbar w) (dS w) (dW w) (ntw Q)) (up d) (up e)
      = (kapF (ntw Q) w e * fT2 (ntw Q) (up d) (up w)
          - 2 * (wbar w : ℂ) * fT2 (ntw Q) (up d) (up (w * e)))
        + (kapF (ntw Q) w d * fT2 (ntw Q) (up w) (up e)
          - 2 * (wbar w : ℂ) * fT2 (ntw Q) (up (w * d)) (up e))
        - 2 * fT1 (ntw Q) (up (d * w)) * fT1 (ntw Q) (up (w * e))
        + fT1 (ntw Q) (up w) * (2 * fT1 (ntw Q) (up (w * d * e))
          + fU1 (ntw Q) (up d) (dn w) (up e) + fU2 (ntw Q) (up d) (up e) (dn w)) := by
  obtain ⟨B, C, rfl⟩ := tg_blocks hQ.odd
  simp only [fT2, GG, splitQ, List.nil_append, List.cons_append, tg_singG, tg_pairG, tg_none,
    tg_some_up, tg_nil, Matrix.mul_one, tgFP_zero, tgFM_zero, tgGP_zero, tgGM_zero, mul_zero,
    add_zero, zero_add]
  simp only [tgFP, tgFM, tgGP, tgGM, kapF, fR, fT1, fU1, fU2, tg_ntw, tg_none, tg_some_up,
    tg_some_dn, tg_nil, Matrix.mul_one, Matrix.one_mul, tgT_zero, add_zero, zero_add, tgD_mul,
    Matrix.mul_assoc, tgT_wbar]
  simp only [tg_rot B, tg_rot C, tg_rot (tgD d), tg_rot (tgD e), tg_end2, tg_end3, tg_end5,
    tgD_comm e d, tgD_comm d w, tgD_comm' e d, Matrix.mul_assoc]
  ring

/-- The generator on `φ (1⁺ T²)`. -/
theorem gg_T2_one (hQ : AdmQ Q) (w : Fin N → ℝ) :
    fT2 (GG (wbar w) (dS w) (dW w) (ntw Q)) (up 1) (up 1)
      = 2 * fT1 (ntw Q) (up w) * fT1 (ntw Q) (dn w)
        - 2 * fT1 (ntw Q) (dn w) * fT2 (ntw Q) (up w) (up 1)
        - 2 * fT1 (ntw Q) (up w) * fT2 (ntw Q) (dn w) (dn 1) := by
  obtain ⟨B, C, rfl⟩ := tg_blocks hQ.odd
  simp only [fT2, GG, splitQ, List.nil_append, List.cons_append, tg_singG, tg_pairG, tg_none,
    tg_some_up, tg_nil, tgD_one, Matrix.one_mul, Matrix.mul_one, tgFP_zero, tgFM_zero, tgGP_zero,
    tgGM_zero, mul_zero, add_zero, zero_add]
  simp only [tgFP, tgFM, tgGP, tgGM, fT1, tg_ntw, tg_none, tg_some_up, tg_some_dn, tg_nil, tgD_one,
    Matrix.mul_one, Matrix.one_mul, tgT_zero, add_zero, zero_add, Matrix.mul_assoc, tgT_wbar]
  ring

/-- The generator on `φ (1⁺ T³)`. -/
theorem gg_T3 (hQ : AdmQ Q) (w : Fin N → ℝ) :
    fT3 (GG (wbar w) (dS w) (dW w) (ntw Q)) (up 1)
      = 3 * (fT1 (ntw Q) (up w) * fT2 (ntw Q) (dn w) (dn 1)
        - fT1 (ntw Q) (up w) * fT3 (ntw Q) (dn w)
        - fT3 (ntw Q) (up w) * fT1 (ntw Q) (dn w)
        + fT1 (ntw Q) (dn w) * fT2 (ntw Q) (up w) (up 1)
        - fT2 (ntw Q) (dn w) (dn 1) * fT2 (ntw Q) (up w) (up 1)) := by
  obtain ⟨B, C, rfl⟩ := tg_blocks hQ.odd
  simp only [fT3, GG, splitQ, List.nil_append, List.cons_append, tg_singG, tg_pairG, tg_none,
    tg_some_up, tg_nil, tgD_one, Matrix.one_mul, Matrix.mul_one, tgFP_zero, tgFM_zero, tgGP_zero,
    tgGM_zero, mul_zero, add_zero, zero_add]
  simp only [tgFP, tgFM, tgGP, tgGM, fT1, fT2, tg_ntw, tg_none, tg_some_up, tg_some_dn, tg_nil,
    tgD_one, Matrix.mul_one, Matrix.one_mul, tgT_zero, add_zero, zero_add, Matrix.mul_assoc,
    tgT_wbar]
  ring

end Wire

end ModTGen

section ModStateFacts

/-! Inequalities and identities for the word functionals of one state `Q`.

Throughout `φ = ntw Q` is the normalised trace of words and `T = 1 - Q²`. The labels `S0`, ..., `S8`
are those of the plan:
* `S0`: algebra of words, reality, symmetries;
* `S1` - `S5`, `S7`, `S8`: positivity, Cauchy-Schwarz and size;
* `S6`: Cauchy-Schwarz and identities for the functionals with inner letters `Q T .. T Q`. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator ComplexOrder

namespace Wire

/-! ### Traces of positive matrices -/

section psd
open scoped MatrixOrder
variable {n : Type*} [Fintype n] [DecidableEq n]

/-- The real part of the trace of a product of two positive matrices is nonnegative. -/
theorem sf_trace_mul_nonneg {A B : Matrix n n ℂ} (hA : A.PosSemidef) (hB : B.PosSemidef) :
    0 ≤ (trace (A * B)).re := by
  obtain ⟨C, hC⟩ := CStarAlgebra.nonneg_iff_eq_star_mul_self.mp hA.nonneg
  have hC' : A = Cᴴ * C := hC
  have : trace (A * B) = trace (C * B * Cᴴ) := by
    rw [hC', Matrix.mul_assoc, trace_mul_comm]
  rw [this]
  exact (Complex.le_def.mp (hB.mul_mul_conjTranspose_same C).trace_nonneg).1

/-- `1 - Aᴴ A` is positive for a contraction `A`. -/
theorem sf_one_sub_psd {A : Matrix n n ℂ} (hA : ‖A‖ ≤ 1) : (1 - Aᴴ * A).PosSemidef := by
  have h1 : (0 : Matrix n n ℂ) ≤ Aᴴ * A := (posSemidef_conjTranspose_mul_self A).nonneg
  have h2 : ‖Aᴴ * A‖ ≤ 1 := by
    rw [Matrix.l2_opNorm_conjTranspose_mul_self]
    nlinarith [norm_nonneg A]
  exact (CStarAlgebra.norm_le_one_iff_of_nonneg _ h1).mp h2

/-- The form `(A, B) ↦ Tr (Aᴴ T B T)` is positive. -/
theorem sf_form_nonneg {T : Matrix n n ℂ} (hT : T.PosSemidef) (A : Matrix n n ℂ) :
    0 ≤ (trace (Aᴴ * T * A * T)).re :=
  sf_trace_mul_nonneg (hT.conjTranspose_mul_mul_same A) hT

omit [DecidableEq n] in
/-- The real part of the form `(A, B) ↦ Tr (Aᴴ T B T)` is symmetric. -/
theorem sf_form_symm {T : Matrix n n ℂ} (hT : T.PosSemidef) (A B : Matrix n n ℂ) :
    (trace (Bᴴ * T * A * T)).re = (trace (Aᴴ * T * B * T)).re := by
  have hT' : Tᴴ = T := hT.isHermitian
  have h : trace (Bᴴ * T * A * T) = star (trace (Aᴴ * T * B * T)) := by
    rw [← trace_conjTranspose]
    simp only [conjTranspose_mul, conjTranspose_conjTranspose, hT']
    rw [show T * (Bᴴ * (T * A)) = T * (Bᴴ * T * A) by simp only [Matrix.mul_assoc],
      trace_mul_comm]
  rw [h, Complex.star_def, Complex.conj_re]

/-- Cauchy-Schwarz for the positive form `(A, B) ↦ Tr (Aᴴ T B T)`. -/
theorem sf_form_cs {T : Matrix n n ℂ} (hT : T.PosSemidef) (A B : Matrix n n ℂ) :
    (trace (Aᴴ * T * B * T)).re ^ 2
      ≤ (trace (Aᴴ * T * A * T)).re * (trace (Bᴴ * T * B * T)).re := by
  have key : ∀ t : ℝ, 0 ≤ (trace (Bᴴ * T * B * T)).re * (t * t)
      + (2 * (trace (Aᴴ * T * B * T)).re) * t + (trace (Aᴴ * T * A * T)).re := by
    intro t
    have h := sf_form_nonneg hT (A + (t : ℂ) • B)
    have e : trace ((A + (t : ℂ) • B)ᴴ * T * (A + (t : ℂ) • B) * T)
        = trace (Aᴴ * T * A * T) + t * trace (Aᴴ * T * B * T) + t * trace (Bᴴ * T * A * T)
          + (t * t) * trace (Bᴴ * T * B * T) := by
      simp only [conjTranspose_add, conjTranspose_smul, Matrix.add_mul, Matrix.mul_add,
        Matrix.smul_mul, Matrix.mul_smul, trace_add, trace_smul, smul_eq_mul, Complex.star_def,
        Complex.conj_ofReal]
      ring
    rw [e] at h
    have hs := sf_form_symm hT A B
    simp only [← Complex.ofReal_mul, Complex.add_re, Complex.re_ofReal_mul] at h
    rw [hs] at h
    linarith
  have hd := discrim_le_zero key
  unfold discrim at hd
  linarith

/-- Monotonicity of the form in the positive weight: `Tr (V P V P) ≤ Tr (V T V T)` for
`0 ≤ P ≤ T` and `V` self-adjoint. -/
theorem sf_form_mono {P T V : Matrix n n ℂ} (hP : P.PosSemidef) (hPT : (T - P).PosSemidef)
    (hT : T.PosSemidef) (hV : Vᴴ = V) :
    (trace (V * P * V * P)).re ≤ (trace (V * T * V * T)).re := by
  have h1 := sf_trace_mul_nonneg (hPT.conjTranspose_mul_mul_same V) hT
  have h2 := sf_trace_mul_nonneg (hP.conjTranspose_mul_mul_same V) hPT
  rw [hV] at h1 h2
  have e : trace (V * T * V * T) = trace (V * P * V * P) + trace (V * (T - P) * V * T)
      + trace (V * P * V * (T - P)) := by
    rw [← trace_add, ← trace_add]
    congr 1
    noncomm_ring
  rw [e, Complex.add_re, Complex.add_re]
  linarith

/-- `|Tr (A T)| ≤ Tr T` for a contraction `A` and a positive matrix `T`. -/
theorem sf_norm_trace_mul_le {A T : Matrix n n ℂ} (hA : ‖A‖ ≤ 1) (hT : T.PosSemidef) :
    ‖trace (A * T)‖ ≤ (trace T).re := by
  have hT' : Tᴴ = T := hT.isHermitian
  set z := trace (A * T) with hz
  have h0 : 0 ≤ (trace T).re := (Complex.le_def.mp hT.trace_nonneg).1
  rcases eq_or_ne z 0 with h | h
  · rw [h, norm_zero]; exact h0
  have hn : (‖z‖ : ℂ) ≠ 0 := by exact_mod_cast (norm_ne_zero_iff.mpr h)
  -- `u` is the phase of `z`
  set u : ℂ := z / ‖z‖ with hu
  have huu : star u * u = 1 := by
    rw [hu, Complex.star_def, Complex.conj_mul']
    simp [h]
  have huz : star u * z = ‖z‖ := by
    rw [hu, star_div₀, Complex.star_def, Complex.conj_ofReal, div_mul_eq_mul_div, Complex.conj_mul']
    field_simp
  have hzu : u * star z = ‖z‖ := by
    have := congrArg star huz
    rw [star_mul', star_star] at this
    rw [this]; simp
  have hs : trace (Aᴴ * T) = star z := by
    rw [hz, ← trace_conjTranspose, conjTranspose_mul, hT', trace_mul_comm]
  have p1 := sf_trace_mul_nonneg (sf_one_sub_psd hA) hT
  have p2 := sf_trace_mul_nonneg (posSemidef_conjTranspose_mul_self (A - u • 1)) hT
  have e : trace ((A - u • 1)ᴴ * (A - u • 1) * T)
      = trace (Aᴴ * A * T) - 2 * (‖z‖ : ℂ) + trace T := by
    have : (A - u • (1 : Matrix n n ℂ))ᴴ * (A - u • 1) * T
        = Aᴴ * A * T - star u • (A * T) - u • (Aᴴ * T) + (star u * u) • T := by
      simp only [conjTranspose_sub, conjTranspose_smul, conjTranspose_one, Matrix.sub_mul,
        Matrix.mul_sub, Matrix.smul_mul, Matrix.mul_smul, Matrix.one_mul, Matrix.mul_one,
        smul_sub, smul_smul]
      rw [mul_comm u (star u)]
      abel
    rw [this, huu, one_smul, trace_add, trace_sub, trace_sub, trace_smul, trace_smul, hs,
      smul_eq_mul, smul_eq_mul, ← hz, huz, hzu]
    ring
  rw [e] at p2
  rw [Matrix.sub_mul, Matrix.one_mul, trace_sub] at p1
  simp only [Complex.add_re, Complex.sub_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
    Complex.re_ofNat, Complex.im_ofNat] at p1 p2
  linarith

end psd

variable {N : ℕ}

/-! ### S0: algebra of words -/

/-- Cyclicity. -/
theorem ntw_rotate (Q : TransferMatrix N) (a b : List (Option (Chan N → ℂ))) :
    ntw Q (a ++ b) = ntw Q (b ++ a) := by
  unfold ntw tw
  rw [Wd_append, Wd_append, trace_mul_comm]

/-- Two adjacent decorations multiply. -/
theorem ntw_merge (Q : TransferMatrix N) (a b : List (Option (Chan N → ℂ))) (d e : Chan N → ℂ) :
    ntw Q (a ++ some d :: some e :: b) = ntw Q (a ++ some (d * e) :: b) := by
  unfold ntw tw
  simp only [Wd_append, Wd_some]
  rw [← Matrix.mul_assoc (diagonal d), diagonal_mul_diagonal]
  rfl

/-- The trivial decoration can be dropped. -/
theorem ntw_one (Q : TransferMatrix N) (a b : List (Option (Chan N → ℂ))) :
    ntw Q (a ++ some 1 :: b) = ntw Q (a ++ b) := by
  unfold ntw tw
  simp only [Wd_append, Wd_some]
  rw [show diagonal (1 : Chan N → ℂ) = 1 from diagonal_one, Matrix.one_mul]

theorem ntw_add (Q : TransferMatrix N) (a b : List (Option (Chan N → ℂ))) (d e : Chan N → ℂ) :
    ntw Q (a ++ some (d + e) :: b) = ntw Q (a ++ some d :: b) + ntw Q (a ++ some e :: b) := by
  unfold ntw tw
  simp only [Wd_append, Wd_some]
  rw [show diagonal (d + e) = diagonal d + diagonal e from (diagonal_add d e).symm,
    Matrix.add_mul, Matrix.mul_add, trace_add, add_div]

theorem ntw_smul (Q : TransferMatrix N) (a b : List (Option (Chan N → ℂ))) (c : ℂ)
    (d : Chan N → ℂ) :
    ntw Q (a ++ some (c • d) :: b) = c * ntw Q (a ++ some d :: b) := by
  unfold ntw tw
  simp only [Wd_append, Wd_some]
  rw [diagonal_smul, Matrix.smul_mul, Matrix.mul_smul, trace_smul, smul_eq_mul, mul_div_assoc]

theorem sf_Wd_star {Q : TransferMatrix N} (hQ : Qᴴ = Q) (l : List (Option (Chan N → ℂ))) :
    (Wd Q l)ᴴ = Wd Q ((l.map (Option.map star)).reverse) := by
  induction l with
  | nil => simp
  | cons a l ih =>
      cases a with
      | none => simp [ih, hQ]
      | some d => simp [ih, diagonal_conjTranspose]

/-- Complex conjugation reverses the word. -/
theorem ntw_star {Q : TransferMatrix N} (hQ : Qᴴ = Q) (l : List (Option (Chan N → ℂ))) :
    star (ntw Q l) = ntw Q ((l.map (Option.map star)).reverse) := by
  unfold ntw tw
  rw [← sf_Wd_star hQ, trace_conjTranspose]
  simp

theorem sf_flux_Wd_flux {Q : TransferMatrix N} (hQ : AdmQ Q) (l : List (Option (Chan N → ℂ))) :
    fluxForm N * Wd Q l * fluxForm N = (-1 : ℂ) ^ cnt l • Wd Q l := by
  induction l with
  | nil => simp [flux_sq]
  | cons a l ih =>
      cases a with
      | none =>
          rw [Wd_none, cnt_none, show fluxForm N * (Q * Wd Q l) * fluxForm N
            = (fluxForm N * Q * fluxForm N) * (fluxForm N * Wd Q l * fluxForm N) by
              simp only [Matrix.mul_assoc, flux_mul_flux_mul], hQ.odd, ih, pow_succ]
          simp
      | some d =>
          rw [Wd_some, cnt_some, show fluxForm N * (diagonal d * Wd Q l) * fluxForm N
            = (fluxForm N * diagonal d * fluxForm N) * (fluxForm N * Wd Q l * fluxForm N) by
              simp only [Matrix.mul_assoc, flux_mul_flux_mul], flux_diag_flux, ih, Matrix.mul_smul]

/-- Words with an odd number of letters `Q` have trace zero. -/
theorem ntw_odd {Q : TransferMatrix N} (hQ : AdmQ Q) {l : List (Option (Chan N → ℂ))}
    (hl : cnt l % 2 = 1) : ntw Q l = 0 := by
  have h1 : trace (fluxForm N * Wd Q l * fluxForm N) = trace (Wd Q l) := by
    rw [trace_mul_comm, flux_mul_flux_mul]
  rw [sf_flux_Wd_flux hQ, (Nat.odd_iff.mpr hl).neg_one_pow, neg_one_smul, trace_neg] at h1
  unfold ntw tw
  rw [self_eq_neg.mp h1.symm, zero_div]

/-- Words without letter `Q`. -/
theorem ntw_len0 (Q : TransferMatrix N) (d : Chan N → ℂ) :
    ntw Q [some d] = (1 / N : ℂ) * ∑ i, d i := by
  unfold ntw tw
  simp only [Wd_some, Wd_nil, Matrix.mul_one, trace_diagonal]
  ring

/-- The empty word. -/
theorem ntw_nil (hN : N ≠ 0) (Q : TransferMatrix N) :
    ntw Q ([] : List (Option (Chan N → ℂ))) = 2 := by
  have hN' : (N : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hN
  unfold ntw tw
  rw [Wd_nil, trace_one, Fintype.card_sum, Fintype.card_fin]
  push_cast
  field_simp
  norm_num

theorem ntw_norm_le {Q : TransferMatrix N} (hQ : AdmQ Q) {l : List (Option (Chan N → ℂ))}
    (hl : Nz l) : ‖ntw Q l‖ ≤ 2 := by
  unfold ntw tw
  rw [norm_div, Complex.norm_natCast]
  have h1 := norm_trace_le (Wd Q l)
  have h2 := norm_Wd_le hQ.norm_le hl
  refine div_le_of_le_mul₀ (Nat.cast_nonneg _) zero_le_two (h1.trans ?_)
  nlinarith [Nat.cast_nonneg (α := ℝ) N]

/-! ### The two halves -/

theorem sf_up_add (d e : Fin N → ℝ) : up (d + e) = up d + up e := by
  funext i; rcases i with i | i <;> simp [up]

theorem sf_dn_add (d e : Fin N → ℝ) : dn (d + e) = dn d + dn e := by
  funext i; rcases i with i | i <;> simp [dn]

theorem sf_up_smul (c : ℝ) (d : Fin N → ℝ) : up (c • d) = (c : ℂ) • up d := by
  funext i; rcases i with i | i <;> simp [up]

theorem sf_dn_smul (c : ℝ) (d : Fin N → ℝ) : dn (c • d) = (c : ℂ) • dn d := by
  funext i; rcases i with i | i <;> simp [dn]

theorem sf_up_mul (d e : Fin N → ℝ) : up (d * e) = up d * up e := by
  funext i; rcases i with i | i <;> simp [up]

theorem sf_dn_mul (d e : Fin N → ℝ) : dn (d * e) = dn d * dn e := by
  funext i; rcases i with i | i <;> simp [dn]

theorem sf_up_mul_dn (d e : Fin N → ℝ) : up d * dn e = 0 := by
  funext i; rcases i with i | i <;> simp [up, dn]

theorem sf_dn_mul_up (d e : Fin N → ℝ) : dn d * up e = 0 := by
  funext i; rcases i with i | i <;> simp [up, dn]

theorem sf_up_one_add_dn_one : up (1 : Fin N → ℝ) + dn 1 = 1 := by
  funext i; rcases i with i | i <;> simp [up, dn]

theorem sf_star_up (d : Fin N → ℝ) : star (up d) = up d := by
  funext i; rcases i with i | i <;> simp [up]

theorem sf_star_dn (d : Fin N → ℝ) : star (dn d) = dn d := by
  funext i; rcases i with i | i <;> simp [dn]

theorem sf_diag_mul (d e : Chan N → ℂ) : diagonal d * diagonal e = diagonal (d * e) :=
  diagonal_mul_diagonal d e

theorem sf_up_herm (d : Fin N → ℝ) : (diagonal (up d))ᴴ = diagonal (up d) := by
  rw [diagonal_conjTranspose, sf_star_up]

theorem sf_dn_herm (d : Fin N → ℝ) : (diagonal (dn d))ᴴ = diagonal (dn d) := by
  rw [diagonal_conjTranspose, sf_star_dn]

theorem sf_up_mul_one (d : Fin N → ℝ) :
    diagonal (up d) * diagonal (up 1) = diagonal (up d) := by
  rw [sf_diag_mul, ← sf_up_mul, mul_one]

theorem sf_dn_mul_one (d : Fin N → ℝ) :
    diagonal (dn d) * diagonal (dn 1) = diagonal (dn d) := by
  rw [sf_diag_mul, ← sf_dn_mul, mul_one]

theorem sf_one_split : (1 : TransferMatrix N) = diagonal (up 1) + diagonal (dn 1) := by
  rw [diagonal_add, ← diagonal_one]
  exact congrArg diagonal sf_up_one_add_dn_one.symm

theorem sf_flux_split : fluxForm N = diagonal (up 1) - diagonal (dn 1) := by
  rw [flux_eq_diag, diagonal_sub]
  congr 1
  funext i; rcases i with i | i <;> simp [up, dn, eps]

/-- `Q` exchanges the two halves. -/
theorem sf_up_Q {Q : TransferMatrix N} (hQ : AdmQ Q) :
    diagonal (up 1) * Q = Q * diagonal (dn 1) := by
  have h1 := hQ.flux_comm
  have h2 : (diagonal (up 1) + diagonal (dn 1)) * Q = Q * (diagonal (up 1) + diagonal (dn 1)) := by
    rw [← sf_one_split, Matrix.one_mul, Matrix.mul_one]
  rw [sf_flux_split] at h1
  have h3 : (2 : ℂ) • (diagonal (up 1) * Q) = (2 : ℂ) • (Q * diagonal (dn 1)) := by
    calc (2 : ℂ) • (diagonal (up 1) * Q)
        = (diagonal (up 1) - diagonal (dn 1)) * Q + (diagonal (up 1) + diagonal (dn 1)) * Q := by
          rw [two_smul]; noncomm_ring
      _ = -(Q * (diagonal (up 1) - diagonal (dn 1)))
          + Q * (diagonal (up 1) + diagonal (dn 1)) := by rw [h1, h2]
      _ = (2 : ℂ) • (Q * diagonal (dn 1)) := by rw [two_smul]; noncomm_ring
  exact smul_right_injective _ (two_ne_zero' ℂ) h3

theorem sf_dn_Q {Q : TransferMatrix N} (hQ : AdmQ Q) :
    diagonal (dn 1) * Q = Q * diagonal (up 1) := by
  have h2 : (diagonal (up 1) + diagonal (dn 1)) * Q = Q * (diagonal (up 1) + diagonal (dn 1)) := by
    rw [← sf_one_split, Matrix.one_mul, Matrix.mul_one]
  rw [Matrix.add_mul, Matrix.mul_add, sf_up_Q hQ, add_comm] at h2
  exact add_right_cancel h2

theorem sf_up_Q_up {Q : TransferMatrix N} (hQ : AdmQ Q) (d e : Fin N → ℝ) :
    diagonal (up d) * Q * diagonal (up e) = 0 := by
  rw [← sf_up_mul_one d, Matrix.mul_assoc (diagonal (up d)), sf_up_Q hQ, ← Matrix.mul_assoc,
    Matrix.mul_assoc _ (diagonal (dn 1)), sf_diag_mul, sf_dn_mul_up]
  simp

theorem sf_dn_Q_dn {Q : TransferMatrix N} (hQ : AdmQ Q) (d e : Fin N → ℝ) :
    diagonal (dn d) * Q * diagonal (dn e) = 0 := by
  rw [← sf_dn_mul_one d, Matrix.mul_assoc (diagonal (dn d)), sf_dn_Q hQ, ← Matrix.mul_assoc,
    Matrix.mul_assoc _ (diagonal (up 1)), sf_diag_mul, sf_up_mul_dn]
  simp

/-- The side alternates between consecutive letters `Q`. -/
theorem ntw_up_Q_up {Q : TransferMatrix N} (hQ : AdmQ Q) (a b : List (Option (Chan N → ℂ)))
    (d e : Fin N → ℝ) : ntw Q (a ++ some (up d) :: none :: some (up e) :: b) = 0 := by
  unfold ntw tw
  simp only [Wd_append, Wd_some, Wd_none]
  rw [show diagonal (up d) * (Q * (diagonal (up e) * Wd Q b))
    = diagonal (up d) * Q * diagonal (up e) * Wd Q b by simp only [Matrix.mul_assoc],
    sf_up_Q_up hQ]
  simp

/-- The side alternates between consecutive letters `Q`. -/
theorem ntw_dn_Q_dn {Q : TransferMatrix N} (hQ : AdmQ Q) (a b : List (Option (Chan N → ℂ)))
    (d e : Fin N → ℝ) : ntw Q (a ++ some (dn d) :: none :: some (dn e) :: b) = 0 := by
  unfold ntw tw
  simp only [Wd_append, Wd_some, Wd_none]
  rw [show diagonal (dn d) * (Q * (diagonal (dn e) * Wd Q b))
    = diagonal (dn d) * Q * diagonal (dn e) * Wd Q b by simp only [Matrix.mul_assoc],
    sf_dn_Q_dn hQ]
  simp

/-- Adjacent decorations on different sides annihilate each other. -/
theorem ntw_up_dn (Q : TransferMatrix N) (a b : List (Option (Chan N → ℂ))) (d e : Fin N → ℝ) :
    ntw Q (a ++ some (up d) :: some (dn e) :: b) = 0 := by
  unfold ntw tw
  simp only [Wd_append, Wd_some]
  rw [← Matrix.mul_assoc (diagonal (up d)), sf_diag_mul, sf_up_mul_dn]
  simp

/-- Adjacent decorations on different sides annihilate each other. -/
theorem ntw_dn_up (Q : TransferMatrix N) (a b : List (Option (Chan N → ℂ))) (d e : Fin N → ℝ) :
    ntw Q (a ++ some (dn d) :: some (up e) :: b) = 0 := by
  unfold ntw tw
  simp only [Wd_append, Wd_some]
  rw [← Matrix.mul_assoc (diagonal (dn d)), sf_diag_mul, sf_dn_mul_up]
  simp

/-! ### The matrix `T = 1 - Q²` -/

/-- `T = 1 - Q²`. -/
def sfT (Q : TransferMatrix N) : TransferMatrix N := 1 - Q * Q

theorem sfT_psd {Q : TransferMatrix N} (hQ : AdmQ Q) : (sfT Q).PosSemidef := by
  have h := sf_one_sub_psd hQ.norm_le
  rwa [hQ.herm] at h

theorem sfT_herm {Q : TransferMatrix N} (hQ : AdmQ Q) : (sfT Q)ᴴ = sfT Q :=
  (sfT_psd hQ).isHermitian

theorem sfT_comm (Q : TransferMatrix N) : sfT Q * Q = Q * sfT Q := by
  unfold sfT; noncomm_ring

/-- Data of one half: an orthogonal projection that commutes with `T`. -/
structure SfSide (Q P : TransferMatrix N) : Prop where
  herm : Pᴴ = P
  idem : P * P = P
  comm : sfT Q * P = P * sfT Q

theorem sf_side_up {Q : TransferMatrix N} (hQ : AdmQ Q) : SfSide Q (diagonal (up 1)) where
  herm := sf_up_herm 1
  idem := sf_up_mul_one 1
  comm := by
    unfold sfT
    rw [Matrix.sub_mul, Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one, Matrix.mul_assoc,
      ← sf_dn_Q hQ, ← Matrix.mul_assoc, ← sf_up_Q hQ, Matrix.mul_assoc]

theorem sf_side_dn {Q : TransferMatrix N} (hQ : AdmQ Q) : SfSide Q (diagonal (dn 1)) where
  herm := sf_dn_herm 1
  idem := sf_dn_mul_one 1
  comm := by
    unfold sfT
    rw [Matrix.sub_mul, Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one, Matrix.mul_assoc,
      ← sf_up_Q hQ, ← Matrix.mul_assoc, ← sf_dn_Q hQ, Matrix.mul_assoc]

theorem SfSide.psd {Q P : TransferMatrix N} (h : SfSide Q P) : P.PosSemidef := by
  have := posSemidef_conjTranspose_mul_self P
  rwa [h.herm, h.idem] at this

theorem sf_QTQ_psd {Q : TransferMatrix N} (hQ : AdmQ Q) : (Q * sfT Q * Q).PosSemidef := by
  have := (sfT_psd hQ).conjTranspose_mul_mul_same Q
  rwa [hQ.herm] at this

theorem sf_TQQT_psd {Q : TransferMatrix N} (hQ : AdmQ Q) :
    (sfT Q * Q * Q * sfT Q).PosSemidef := by
  have := posSemidef_conjTranspose_mul_self (Q * sfT Q)
  rwa [conjTranspose_mul, hQ.herm, sfT_herm hQ, ← Matrix.mul_assoc] at this

theorem sf_TQTQT_psd {Q : TransferMatrix N} (hQ : AdmQ Q) :
    (sfT Q * Q * sfT Q * (Q * sfT Q)).PosSemidef := by
  have := (sfT_psd hQ).conjTranspose_mul_mul_same (Q * sfT Q)
  rwa [conjTranspose_mul, hQ.herm, sfT_herm hQ] at this

theorem sf_TTT_psd {Q : TransferMatrix N} (hQ : AdmQ Q) :
    (sfT Q * sfT Q * sfT Q).PosSemidef := by
  have := (sfT_psd hQ).conjTranspose_mul_mul_same (sfT Q)
  rwa [sfT_herm hQ] at this

/-- `T³ ≤ T`. -/
theorem sf_T_sub_T3_psd {Q : TransferMatrix N} (hQ : AdmQ Q) :
    (sfT Q - sfT Q * sfT Q * sfT Q).PosSemidef := by
  have := (sf_QTQ_psd hQ).add (sf_TQQT_psd hQ)
  convert this using 1
  unfold sfT; noncomm_ring

/-- `T⁴ ≤ T`. -/
theorem sf_T_sub_T4_psd {Q : TransferMatrix N} (hQ : AdmQ Q) :
    (sfT Q - sfT Q * sfT Q * sfT Q * sfT Q).PosSemidef := by
  have := ((sf_QTQ_psd hQ).add (sf_TQQT_psd hQ)).add (sf_TQTQT_psd hQ)
  convert this using 1
  unfold sfT; noncomm_ring

/-- `Q² T Q² T ≤ T`. -/
theorem sf_T_sub_QQTQQT_psd {Q : TransferMatrix N} (hQ : AdmQ Q) :
    (sfT Q - Q * Q * sfT Q * Q * Q * sfT Q).PosSemidef := by
  have := ((sf_QTQ_psd hQ).add (sf_TTT_psd hQ)).add (sf_TQTQT_psd hQ)
  convert this using 1
  unfold sfT; noncomm_ring

/-- `Q T Q ≤ T`. -/
theorem sf_T_sub_QTQ_psd {Q : TransferMatrix N} (hQ : AdmQ Q) :
    (sfT Q - Q * sfT Q * Q).PosSemidef := by
  have := posSemidef_conjTranspose_mul_self (sfT Q)
  rw [sfT_herm hQ] at this
  convert this using 1
  unfold sfT; noncomm_ring

/-! ### Trace inequalities on one half -/

/-- `0 ≤ Tr (D T) ≤ Tr D` for positive `D`. -/
theorem sf_tr_DT {Q D : TransferMatrix N} (hQ : AdmQ Q) (hD : D.PosSemidef) :
    0 ≤ (trace (D * sfT Q)).re ∧ (trace (D * sfT Q)).re ≤ (trace D).re := by
  refine ⟨sf_trace_mul_nonneg hD (sfT_psd hQ), ?_⟩
  have h := sf_trace_mul_nonneg hD (posSemidef_conjTranspose_mul_self Q)
  rw [hQ.herm] at h
  unfold sfT
  rw [Matrix.mul_sub, trace_sub, Matrix.mul_one, Complex.sub_re]
  linarith

/-- `0 ≤ Tr (P T³) ≤ Tr (P T)`. -/
theorem sf_tr_T3 {Q P : TransferMatrix N} (hQ : AdmQ Q) (hP : SfSide Q P) :
    0 ≤ (trace (P * (sfT Q * sfT Q * sfT Q))).re ∧
      (trace (P * (sfT Q * sfT Q * sfT Q))).re ≤ (trace (P * sfT Q)).re := by
  refine ⟨sf_trace_mul_nonneg hP.psd (sf_TTT_psd hQ), ?_⟩
  have h := sf_trace_mul_nonneg hP.psd (sf_T_sub_T3_psd hQ)
  rw [Matrix.mul_sub, trace_sub, Complex.sub_re] at h
  linarith

theorem sf_VTVT_nonneg {Q V : TransferMatrix N} (hQ : AdmQ Q) (hV : Vᴴ = V) :
    0 ≤ (trace (V * (sfT Q * V * sfT Q))).re := by
  have h := sf_form_nonneg (sfT_psd hQ) V
  rw [hV] at h
  simpa only [Matrix.mul_assoc] using h

/-- Cauchy-Schwarz for `Tr (V T³)`. -/
theorem sf_cs_T3 {Q P V : TransferMatrix N} (hQ : AdmQ Q) (hP : SfSide Q P) (hV : Vᴴ = V)
    (hVP : V * P = V) :
    (trace (V * (sfT Q * sfT Q * sfT Q))).re ^ 2
      ≤ (trace (V * (sfT Q * V * sfT Q))).re * (trace (P * sfT Q)).re := by
  have h := sf_form_cs (sfT_psd hQ) V (P * sfT Q)
  have hTP' : ∀ X, sfT Q * (P * X) = P * (sfT Q * X) := fun X => by
    rw [← Matrix.mul_assoc, hP.comm, Matrix.mul_assoc]
  have hPP' : ∀ X, P * (P * X) = P * X := fun X => by rw [← Matrix.mul_assoc, hP.idem]
  have hVP' : ∀ X, V * (P * X) = V * X := fun X => by rw [← Matrix.mul_assoc, hVP]
  have e1 : Vᴴ * sfT Q * (P * sfT Q) * sfT Q = V * (sfT Q * sfT Q * sfT Q) := by
    rw [hV]; simp only [Matrix.mul_assoc, hTP', hVP']
  have e2 : (P * sfT Q)ᴴ * sfT Q * (P * sfT Q) * sfT Q
      = P * (sfT Q * sfT Q * sfT Q * sfT Q) := by
    rw [conjTranspose_mul, sfT_herm hQ, hP.herm]
    simp only [Matrix.mul_assoc, hTP', hPP']
  have e3 : Vᴴ * sfT Q * V * sfT Q = V * (sfT Q * V * sfT Q) := by
    rw [hV]; simp only [Matrix.mul_assoc]
  rw [e1, e2, e3] at h
  have h4 := sf_trace_mul_nonneg hP.psd (sf_T_sub_T4_psd hQ)
  rw [Matrix.mul_sub, trace_sub, Complex.sub_re] at h4
  exact h.trans (mul_le_mul_of_nonneg_left (by linarith) (sf_VTVT_nonneg hQ hV))

/-- Cauchy-Schwarz for `Tr (V T Q² T)`. -/
theorem sf_cs_TQQT {Q P V : TransferMatrix N} (hQ : AdmQ Q) (hP : SfSide Q P) (hV : Vᴴ = V)
    (hVP : V * P = V) :
    (trace (V * (sfT Q * Q * Q * sfT Q))).re ^ 2
      ≤ (trace (V * (sfT Q * V * sfT Q))).re * (trace (P * sfT Q)).re := by
  have h := sf_form_cs (sfT_psd hQ) V (P * (Q * Q))
  have hTP' : ∀ X, sfT Q * (P * X) = P * (sfT Q * X) := fun X => by
    rw [← Matrix.mul_assoc, hP.comm, Matrix.mul_assoc]
  have hPP' : ∀ X, P * (P * X) = P * X := fun X => by rw [← Matrix.mul_assoc, hP.idem]
  have hVP' : ∀ X, V * (P * X) = V * X := fun X => by rw [← Matrix.mul_assoc, hVP]
  have hQQ : Q * Q = 1 - sfT Q := by unfold sfT; simp
  have hQP : Q * Q * P = P * (Q * Q) := by
    rw [hQQ, Matrix.sub_mul, Matrix.mul_sub, hP.comm]; simp
  have e1 : Vᴴ * sfT Q * (P * (Q * Q)) * sfT Q = V * (sfT Q * Q * Q * sfT Q) := by
    rw [hV]; simp only [Matrix.mul_assoc, hTP', hVP']
  have e2 : (P * (Q * Q))ᴴ * sfT Q * (P * (Q * Q)) * sfT Q
      = P * (Q * Q * sfT Q * Q * Q * sfT Q) := by
    rw [conjTranspose_mul, conjTranspose_mul, hQ.herm, hP.herm, hQP]
    simp only [Matrix.mul_assoc, hTP']
    rw [show Q * (Q * (P * (sfT Q * (Q * (Q * sfT Q)))))
      = (Q * Q * P) * (sfT Q * (Q * (Q * sfT Q))) by simp only [Matrix.mul_assoc], hQP]
    simp only [Matrix.mul_assoc, hPP']
  have e3 : Vᴴ * sfT Q * V * sfT Q = V * (sfT Q * V * sfT Q) := by
    rw [hV]; simp only [Matrix.mul_assoc]
  rw [e1, e2, e3] at h
  have h4 := sf_trace_mul_nonneg hP.psd (sf_T_sub_QQTQQT_psd hQ)
  rw [Matrix.mul_sub, trace_sub, Complex.sub_re] at h4
  exact h.trans (mul_le_mul_of_nonneg_left (by linarith) (sf_VTVT_nonneg hQ hV))

/-- Cauchy-Schwarz for `Tr (V Q T W T Q)`. -/
theorem sf_cs_QTWTQ {Q V W : TransferMatrix N} (hQ : AdmQ Q) (hV : Vᴴ = V) (hW : Wᴴ = W) :
    (trace (V * (Q * sfT Q * W * sfT Q * Q))).re ^ 2
      ≤ (trace (V * (sfT Q * V * sfT Q))).re * (trace (W * (sfT Q * W * sfT Q))).re := by
  have h := sf_form_cs (sfT_psd hQ) V (Q * W * Q)
  have hc := sfT_comm Q
  have hc' : ∀ X, sfT Q * (Q * X) = Q * (sfT Q * X) := fun X => by
    rw [← Matrix.mul_assoc, hc, Matrix.mul_assoc]
  have e1 : Vᴴ * sfT Q * (Q * W * Q) * sfT Q = V * (Q * sfT Q * W * sfT Q * Q) := by
    rw [hV]; simp only [Matrix.mul_assoc, hc', hc]
  have e2 : trace ((Q * W * Q)ᴴ * sfT Q * (Q * W * Q) * sfT Q)
      = trace (W * (Q * sfT Q * Q) * W * (Q * sfT Q * Q)) := by
    rw [conjTranspose_mul, conjTranspose_mul, hQ.herm, hW,
      show Q * (W * Q) * sfT Q * (Q * W * Q) * sfT Q
        = Q * (W * Q * sfT Q * Q * W * Q * sfT Q) by simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  have e3 : Vᴴ * sfT Q * V * sfT Q = V * (sfT Q * V * sfT Q) := by
    rw [hV]; simp only [Matrix.mul_assoc]
  rw [e1, e2, e3] at h
  have h4 := sf_form_mono (sf_QTQ_psd hQ) (sf_T_sub_QTQ_psd hQ) (sfT_psd hQ) hW
  refine h.trans (mul_le_mul_of_nonneg_left (h4.trans (le_of_eq ?_)) (sf_VTVT_nonneg hQ hV))
  simp only [Matrix.mul_assoc]

/-- `Tr (D T D T) ≤ a² Tr (P T)` when `D² ≤ a² P`. -/
theorem sf_DTDT_le {Q P D : TransferMatrix N} (hQ : AdmQ Q) (hD : Dᴴ = D) {a : ℝ}
    (hDP : (((a ^ 2 : ℝ) : ℂ) • P - D * D).PosSemidef) :
    (trace (D * (sfT Q * D * sfT Q))).re ≤ a ^ 2 * (trace (P * sfT Q)).re := by
  have h1 := sf_trace_mul_nonneg hDP (sfT_psd hQ)
  have h2 := sf_trace_mul_nonneg (posSemidef_conjTranspose_mul_self (Q * D)) (sfT_psd hQ)
  rw [conjTranspose_mul, hQ.herm, hD] at h2
  have e : trace (((a ^ 2 : ℝ) : ℂ) • P * sfT Q)
      = trace (D * (sfT Q * D * sfT Q)) + trace ((((a ^ 2 : ℝ) : ℂ) • P - D * D) * sfT Q)
        + trace (D * Q * (Q * D) * sfT Q) := by
    rw [← trace_add, ← trace_add]
    congr 1
    have : D * (sfT Q * D * sfT Q) = D * D * sfT Q - D * Q * (Q * D) * sfT Q := by
      rw [← Matrix.sub_mul]
      rw [show D * (sfT Q * D * sfT Q) = (D * sfT Q * D) * sfT Q by simp only [Matrix.mul_assoc]]
      congr 1
      unfold sfT; noncomm_ring
    rw [this, Matrix.sub_mul]
    abel
  rw [Matrix.smul_mul, trace_smul, smul_eq_mul] at e
  have e' := congrArg Complex.re e
  rw [Complex.re_ofReal_mul, Complex.add_re, Complex.add_re] at e'
  linarith

/-- `|Tr (D T E T)| ≤ a b Tr (P T)` when `D² ≤ a² P` and `E² ≤ b² P`. -/
theorem sf_DTET_le {Q P D E : TransferMatrix N} (hQ : AdmQ Q) (hP : SfSide Q P) (hD : Dᴴ = D)
    (hE : Eᴴ = E) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hDP : (((a ^ 2 : ℝ) : ℂ) • P - D * D).PosSemidef)
    (hEP : (((b ^ 2 : ℝ) : ℂ) • P - E * E).PosSemidef) :
    |(trace (D * (sfT Q * E * sfT Q))).re| ≤ a * b * (trace (P * sfT Q)).re := by
  have h := sf_form_cs (sfT_psd hQ) D E
  have e3 : ∀ {X : TransferMatrix N} (Y : TransferMatrix N), Xᴴ = X →
      Xᴴ * sfT Q * Y * sfT Q = X * (sfT Q * Y * sfT Q) := fun Y hX => by
    rw [hX]; simp only [Matrix.mul_assoc]
  rw [e3 _ hD, e3 _ hD, e3 _ hE] at h
  have h1 := sf_DTDT_le hQ hD hDP
  have h2 := sf_DTDT_le hQ hE hEP
  have h0 : 0 ≤ (trace (P * sfT Q)).re := sf_trace_mul_nonneg hP.psd (sfT_psd hQ)
  refine abs_le_of_sq_le_sq ?_ (by positivity)
  calc _ ≤ _ := h
    _ ≤ (a ^ 2 * (trace (P * sfT Q)).re) * (b ^ 2 * (trace (P * sfT Q)).re) :=
        mul_le_mul h1 h2 (sf_VTVT_nonneg hQ hE) (by positivity)
    _ = _ := by ring

/-! ### Functionals as traces -/

theorem sf_fT1 (Q : TransferMatrix N) (d : Chan N → ℂ) :
    fT1 (ntw Q) d = trace (diagonal d * sfT Q) / N := by
  unfold fT1 ntw tw sfT
  simp only [Wd_some, Wd_none, Wd_nil, Matrix.mul_one, Matrix.mul_sub, trace_sub]
  ring

theorem sf_fT2 (Q : TransferMatrix N) (d e : Chan N → ℂ) :
    fT2 (ntw Q) d e = trace (diagonal d * (sfT Q * diagonal e * sfT Q)) / N := by
  unfold fT2 ntw tw sfT
  simp only [Wd_some, Wd_none, Wd_nil, Matrix.mul_one, Matrix.one_mul, Matrix.mul_sub,
    Matrix.sub_mul, trace_sub, Matrix.mul_assoc]
  ring

theorem sf_fT3 (Q : TransferMatrix N) (d : Chan N → ℂ) :
    fT3 (ntw Q) d = trace (diagonal d * (sfT Q * sfT Q * sfT Q)) / N := by
  unfold fT3 ntw tw sfT
  simp only [Wd_some, Wd_none, Wd_nil, Matrix.mul_one, Matrix.one_mul, Matrix.mul_sub,
    Matrix.sub_mul, trace_sub, Matrix.mul_assoc]
  ring

theorem sf_fR (Q : TransferMatrix N) (a b : Chan N → ℂ) :
    fR (ntw Q) a b = trace (diagonal a * (Q * diagonal b * Q)) / N := by
  unfold fR ntw tw
  simp only [Wd_some, Wd_none, Wd_nil, Matrix.mul_one, Matrix.mul_assoc]

theorem sf_fq (Q : TransferMatrix N) (a b : Chan N → ℂ) :
    fq (ntw Q) a b = trace (diagonal a * (Q * sfT Q * diagonal b * sfT Q * Q)) / N := by
  unfold fq ntw tw sfT
  simp only [Wd_some, Wd_none, Wd_nil, Matrix.mul_one, Matrix.mul_sub, Matrix.sub_mul, trace_sub,
    Matrix.mul_assoc]
  ring

theorem sf_fA (Q : TransferMatrix N) (a : Chan N → ℂ) :
    fA (ntw Q) a = trace (diagonal a * (sfT Q * Q * Q * sfT Q)) / N := by
  unfold fA ntw tw sfT
  simp only [Wd_some, Wd_none, Wd_nil, Matrix.mul_one, Matrix.one_mul, Matrix.mul_sub,
    Matrix.sub_mul, trace_sub, Matrix.mul_assoc]
  ring

theorem sf_len0 (Q : TransferMatrix N) (d : Chan N → ℂ) :
    ntw Q [some d] = trace (diagonal d) / N := by
  unfold ntw tw
  simp only [Wd_some, Wd_nil, Matrix.mul_one]

/-! ### S0': reality -/

theorem sf_im_trace {D X : TransferMatrix N} (hD : Dᴴ = D) (hX : Xᴴ = X) :
    (trace (D * X) / N).im = 0 := by
  have h : star (trace (D * X)) = trace (D * X) := by
    rw [← trace_conjTranspose, conjTranspose_mul, hD, hX, trace_mul_comm]
  rw [Complex.div_natCast_im, Complex.conj_eq_iff_im.mp h, zero_div]

theorem sf_TXT_herm {Q X : TransferMatrix N} (hQ : AdmQ Q) (hX : Xᴴ = X) :
    (sfT Q * X * sfT Q)ᴴ = sfT Q * X * sfT Q := by
  rw [conjTranspose_mul, conjTranspose_mul, hX, sfT_herm hQ, Matrix.mul_assoc]

theorem sf_QXQ_herm {Q X : TransferMatrix N} (hQ : AdmQ Q) (hX : Xᴴ = X) :
    (Q * X * Q)ᴴ = Q * X * Q := by
  rw [conjTranspose_mul, conjTranspose_mul, hX, hQ.herm, Matrix.mul_assoc]

theorem S0_im_fT1_up {Q : TransferMatrix N} (hQ : AdmQ Q) (d : Fin N → ℝ) :
    (fT1 (ntw Q) (up d)).im = 0 := by
  rw [sf_fT1]; exact sf_im_trace (sf_up_herm d) (sfT_herm hQ)

theorem S0_im_fT1_dn {Q : TransferMatrix N} (hQ : AdmQ Q) (d : Fin N → ℝ) :
    (fT1 (ntw Q) (dn d)).im = 0 := by
  rw [sf_fT1]; exact sf_im_trace (sf_dn_herm d) (sfT_herm hQ)

theorem S0_im_fT2_up {Q : TransferMatrix N} (hQ : AdmQ Q) (d e : Fin N → ℝ) :
    (fT2 (ntw Q) (up d) (up e)).im = 0 := by
  rw [sf_fT2]; exact sf_im_trace (sf_up_herm d) (sf_TXT_herm hQ (sf_up_herm e))

theorem S0_im_fT2_dn {Q : TransferMatrix N} (hQ : AdmQ Q) (d e : Fin N → ℝ) :
    (fT2 (ntw Q) (dn d) (dn e)).im = 0 := by
  rw [sf_fT2]; exact sf_im_trace (sf_dn_herm d) (sf_TXT_herm hQ (sf_dn_herm e))

theorem S0_im_fT3_up {Q : TransferMatrix N} (hQ : AdmQ Q) (d : Fin N → ℝ) :
    (fT3 (ntw Q) (up d)).im = 0 := by
  rw [sf_fT3]; exact sf_im_trace (sf_up_herm d) (sf_TXT_herm hQ (sfT_herm hQ))

theorem S0_im_fT3_dn {Q : TransferMatrix N} (hQ : AdmQ Q) (d : Fin N → ℝ) :
    (fT3 (ntw Q) (dn d)).im = 0 := by
  rw [sf_fT3]; exact sf_im_trace (sf_dn_herm d) (sf_TXT_herm hQ (sfT_herm hQ))

theorem S0_im_fR {Q : TransferMatrix N} (hQ : AdmQ Q) (d e : Fin N → ℝ) :
    (fR (ntw Q) (dn d) (up e)).im = 0 := by
  rw [sf_fR]; exact sf_im_trace (sf_dn_herm d) (sf_QXQ_herm hQ (sf_up_herm e))

theorem S0_im_fq {Q : TransferMatrix N} (hQ : AdmQ Q) (d e : Fin N → ℝ) :
    (fq (ntw Q) (dn d) (up e)).im = 0 := by
  rw [sf_fq, show Q * sfT Q * diagonal (up e) * sfT Q * Q
    = Q * (sfT Q * diagonal (up e) * sfT Q) * Q by simp only [Matrix.mul_assoc]]
  exact sf_im_trace (sf_dn_herm d) (sf_QXQ_herm hQ (sf_TXT_herm hQ (sf_up_herm e)))

theorem S0_im_fA {Q : TransferMatrix N} (hQ : AdmQ Q) (d : Fin N → ℝ) :
    (fA (ntw Q) (dn d)).im = 0 := by
  rw [sf_fA]
  exact sf_im_trace (sf_dn_herm d) (sf_TQQT_psd hQ).isHermitian

/-- One-sided words without letter `Q` are means. -/
theorem S8_up_wbar (Q : TransferMatrix N) (d : Fin N → ℝ) :
    ntw Q [some (up d)] = (wbar d : ℂ) := by
  rw [ntw_len0, Fintype.sum_sum_type]
  simp [up, wbar]

/-- One-sided words without letter `Q` are means. -/
theorem S8_dn_wbar (Q : TransferMatrix N) (d : Fin N → ℝ) :
    ntw Q [some (dn d)] = (wbar d : ℂ) := by
  rw [ntw_len0, Fintype.sum_sum_type]
  simp [dn, wbar]

theorem S0_im_ntw_up (Q : TransferMatrix N) (d : Fin N → ℝ) : (ntw Q [some (up d)]).im = 0 := by
  rw [S8_up_wbar, Complex.ofReal_im]

theorem S0_im_ntw_dn (Q : TransferMatrix N) (d : Fin N → ℝ) : (ntw Q [some (dn d)]).im = 0 := by
  rw [S8_dn_wbar, Complex.ofReal_im]

/-! ### S0'': symmetries -/

theorem S0_fT2_symm (Q : TransferMatrix N) (d e : Chan N → ℂ) :
    fT2 (ntw Q) d e = fT2 (ntw Q) e d := by
  rw [sf_fT2, sf_fT2]
  refine congrArg (· / (N : ℂ)) ?_
  rw [show diagonal d * (sfT Q * diagonal e * sfT Q)
    = (diagonal d * sfT Q) * (diagonal e * sfT Q) by simp only [Matrix.mul_assoc], trace_mul_comm]
  simp only [Matrix.mul_assoc]

theorem sf_trace_up_dn {Q : TransferMatrix N} (hQ : AdmQ Q) :
    trace (diagonal (up 1) * sfT Q) = trace (diagonal (dn 1) * sfT Q) := by
  have h1 : trace (diagonal (up (1 : Fin N → ℝ))) = trace (diagonal (dn (1 : Fin N → ℝ))) := by
    rw [trace_diagonal, trace_diagonal, Fintype.sum_sum_type, Fintype.sum_sum_type]
    simp [up, dn]
  have h2 : trace (diagonal (up 1) * (Q * Q)) = trace (diagonal (dn 1) * (Q * Q)) := by
    rw [← Matrix.mul_assoc, sf_up_Q hQ, ← Matrix.mul_assoc,
      trace_mul_comm (diagonal (dn 1) * Q) Q, Matrix.mul_assoc]
  unfold sfT
  rw [Matrix.mul_sub, Matrix.mul_sub, trace_sub, trace_sub, Matrix.mul_one, Matrix.mul_one, h1, h2]

/-- `Tr T` is the same on the two halves. -/
theorem S0_fT1_up_one {Q : TransferMatrix N} (hQ : AdmQ Q) :
    fT1 (ntw Q) (up 1) = fT1 (ntw Q) (dn 1) := by
  rw [sf_fT1, sf_fT1, sf_trace_up_dn hQ]

/-! ### Auxiliary facts on normalisation and on diagonal matrices -/

theorem sf_re_div (z : ℂ) : (z / N).re = z.re / N := Complex.div_natCast_re z N

theorem sf_div_le {x y : ℝ} (h : x ≤ y) : x / N ≤ y / N :=
  div_le_div_of_nonneg_right h (Nat.cast_nonneg N)

theorem sf_div_nonneg {x : ℝ} (h : 0 ≤ x) : 0 ≤ x / N := div_nonneg h (Nat.cast_nonneg N)

theorem sf_div_sq_le {x y z : ℝ} (h : x ^ 2 ≤ y * z) : (x / N) ^ 2 ≤ y / N * (z / N) := by
  rw [div_pow, div_mul_div_comm, ← sq]
  exact div_le_div_of_nonneg_right h (by positivity)

theorem sf_up_psd {d : Fin N → ℝ} (hd : ∀ i, 0 ≤ d i) : (diagonal (up d)).PosSemidef := by
  refine PosSemidef.diagonal fun i => ?_
  rcases i with i | i <;> simp [up, hd]

theorem sf_dn_psd {d : Fin N → ℝ} (hd : ∀ i, 0 ≤ d i) : (diagonal (dn d)).PosSemidef := by
  refine PosSemidef.diagonal fun i => ?_
  rcases i with i | i <;> simp [dn, hd]

theorem sf_one_sub_dn_psd {w : Fin N → ℝ} (hw : ∀ i, w i ≤ 1) :
    (1 - diagonal (dn w)).PosSemidef := by
  rw [← diagonal_one, diagonal_sub]
  refine PosSemidef.diagonal fun i => ?_
  rcases i with i | i
  · simp [dn]
  · have h : (0 : ℝ) ≤ 1 - w i := by linarith [hw i]
    simpa [dn] using (Complex.zero_le_real.mpr h)

theorem sf_sq_sub_nonneg {x a : ℝ} (h : |x| ≤ a) : 0 ≤ a ^ 2 - x * x := by
  have := sq_le_sq' (abs_le.mp h).1 (abs_le.mp h).2
  nlinarith

theorem sf_up_sq_psd {d : Fin N → ℝ} {a : ℝ} (hd : ∀ i, |d i| ≤ a) :
    (((a ^ 2 : ℝ) : ℂ) • diagonal (up 1) - diagonal (up d) * diagonal (up d)).PosSemidef := by
  rw [sf_diag_mul, ← diagonal_smul, diagonal_sub]
  refine PosSemidef.diagonal fun i => ?_
  rcases i with i | i
  · simpa [up] using (Complex.zero_le_real.mpr (sf_sq_sub_nonneg (hd i)))
  · simp [up]

theorem sf_dn_sq_psd {d : Fin N → ℝ} {a : ℝ} (hd : ∀ i, |d i| ≤ a) :
    (((a ^ 2 : ℝ) : ℂ) • diagonal (dn 1) - diagonal (dn d) * diagonal (dn d)).PosSemidef := by
  rw [sf_diag_mul, ← diagonal_smul, diagonal_sub]
  refine PosSemidef.diagonal fun i => ?_
  rcases i with i | i
  · simp [dn]
  · simpa [dn] using (Complex.zero_le_real.mpr (sf_sq_sub_nonneg (hd i)))

/-! ### S1: `0 ≤ φ (d T) ≤ φ d` -/

theorem S1_fT1_up {Q : TransferMatrix N} (hQ : AdmQ Q) {d : Fin N → ℝ} (hd : ∀ i, 0 ≤ d i) :
    0 ≤ (fT1 (ntw Q) (up d)).re ∧ (fT1 (ntw Q) (up d)).re ≤ (ntw Q [some (up d)]).re := by
  rw [sf_fT1, sf_len0, sf_re_div, sf_re_div]
  have h := sf_tr_DT hQ (sf_up_psd hd)
  exact ⟨sf_div_nonneg h.1, sf_div_le h.2⟩

theorem S1_fT1_dn {Q : TransferMatrix N} (hQ : AdmQ Q) {d : Fin N → ℝ} (hd : ∀ i, 0 ≤ d i) :
    0 ≤ (fT1 (ntw Q) (dn d)).re ∧ (fT1 (ntw Q) (dn d)).re ≤ (ntw Q [some (dn d)]).re := by
  rw [sf_fT1, sf_len0, sf_re_div, sf_re_div]
  have h := sf_tr_DT hQ (sf_dn_psd hd)
  exact ⟨sf_div_nonneg h.1, sf_div_le h.2⟩

/-! ### S2: `0 ≤ φ (w Q d Q) ≤ φ d` for `0 ≤ w ≤ 1` -/

theorem S2_fR {Q : TransferMatrix N} (hQ : AdmQ Q) {d w : Fin N → ℝ} (hd : ∀ i, 0 ≤ d i)
    (hw : ∀ i, 0 ≤ w i ∧ w i ≤ 1) :
    0 ≤ (fR (ntw Q) (dn w) (up d)).re ∧
      (fR (ntw Q) (dn w) (up d)).re ≤ (ntw Q [some (up d)]).re := by
  rw [sf_fR, sf_len0, sf_re_div, sf_re_div]
  have hD := sf_up_psd hd
  have hQDQ : (Q * diagonal (up d) * Q).PosSemidef := by
    have := hD.conjTranspose_mul_mul_same Q
    rwa [hQ.herm] at this
  refine ⟨sf_div_nonneg (sf_trace_mul_nonneg (sf_dn_psd fun i => (hw i).1) hQDQ), sf_div_le ?_⟩
  have h1 := sf_trace_mul_nonneg (sf_one_sub_dn_psd fun i => (hw i).2) hQDQ
  have h2 := (sf_tr_DT hQ hD).1
  rw [Matrix.sub_mul, trace_sub, Complex.sub_re, Matrix.one_mul, trace_mul_comm] at h1
  unfold sfT at h2
  rw [Matrix.mul_sub, trace_sub, Complex.sub_re, Matrix.mul_one] at h2
  have e : trace (Q * (Q * diagonal (up d))) = trace (diagonal (up d) * (Q * Q)) := by
    rw [← Matrix.mul_assoc, trace_mul_comm]
  rw [e] at h1
  linarith

/-! ### S3: `|φ (d T e T)| ≤ a b φ (T)` -/

theorem S3_fT2_up {Q : TransferMatrix N} (hQ : AdmQ Q) {d e : Fin N → ℝ} {a b : ℝ}
    (hd : ∀ i, |d i| ≤ a) (he : ∀ i, |e i| ≤ b) :
    |(fT2 (ntw Q) (up d) (up e)).re| ≤ a * b * (fT1 (ntw Q) (up 1)).re := by
  rw [sf_fT2, sf_fT1, sf_re_div, sf_re_div]
  rcases Nat.eq_zero_or_pos N with hN | hN
  · subst hN; simp
  · have ha : 0 ≤ a := (abs_nonneg _).trans (hd ⟨0, hN⟩)
    have hb : 0 ≤ b := (abs_nonneg _).trans (he ⟨0, hN⟩)
    rw [abs_div, Nat.abs_cast, ← mul_div_assoc]
    exact sf_div_le (sf_DTET_le hQ (sf_side_up hQ) (sf_up_herm d) (sf_up_herm e) ha hb
      (sf_up_sq_psd hd) (sf_up_sq_psd he))

theorem S3_fT2_dn {Q : TransferMatrix N} (hQ : AdmQ Q) {d e : Fin N → ℝ} {a b : ℝ}
    (hd : ∀ i, |d i| ≤ a) (he : ∀ i, |e i| ≤ b) :
    |(fT2 (ntw Q) (dn d) (dn e)).re| ≤ a * b * (fT1 (ntw Q) (dn 1)).re := by
  rw [sf_fT2, sf_fT1, sf_re_div, sf_re_div]
  rcases Nat.eq_zero_or_pos N with hN | hN
  · subst hN; simp
  · have ha : 0 ≤ a := (abs_nonneg _).trans (hd ⟨0, hN⟩)
    have hb : 0 ≤ b := (abs_nonneg _).trans (he ⟨0, hN⟩)
    rw [abs_div, Nat.abs_cast, ← mul_div_assoc]
    exact sf_div_le (sf_DTET_le hQ (sf_side_dn hQ) (sf_dn_herm d) (sf_dn_herm e) ha hb
      (sf_dn_sq_psd hd) (sf_dn_sq_psd he))

/-! ### S4: `0 ≤ φ (T³) ≤ φ (T)` -/

theorem S4_fT1_up_one_nonneg {Q : TransferMatrix N} (hQ : AdmQ Q) :
    0 ≤ (fT1 (ntw Q) (up 1)).re :=
  (S1_fT1_up hQ fun _ => zero_le_one).1

theorem S4_fT1_dn_one_nonneg {Q : TransferMatrix N} (hQ : AdmQ Q) :
    0 ≤ (fT1 (ntw Q) (dn 1)).re :=
  (S1_fT1_dn hQ fun _ => zero_le_one).1

theorem S4_fT3_up_one_nonneg {Q : TransferMatrix N} (hQ : AdmQ Q) :
    0 ≤ (fT3 (ntw Q) (up 1)).re := by
  rw [sf_fT3, sf_re_div]
  exact sf_div_nonneg (sf_tr_T3 hQ (sf_side_up hQ)).1

theorem S4_fT3_dn_one_nonneg {Q : TransferMatrix N} (hQ : AdmQ Q) :
    0 ≤ (fT3 (ntw Q) (dn 1)).re := by
  rw [sf_fT3, sf_re_div]
  exact sf_div_nonneg (sf_tr_T3 hQ (sf_side_dn hQ)).1

theorem S4_fT3_up_one {Q : TransferMatrix N} (hQ : AdmQ Q) :
    |(fT3 (ntw Q) (up 1)).re| ≤ (fT1 (ntw Q) (up 1)).re := by
  rw [abs_of_nonneg (S4_fT3_up_one_nonneg hQ), sf_fT3, sf_fT1, sf_re_div, sf_re_div]
  exact sf_div_le (sf_tr_T3 hQ (sf_side_up hQ)).2

theorem S4_fT3_dn_one {Q : TransferMatrix N} (hQ : AdmQ Q) :
    |(fT3 (ntw Q) (dn 1)).re| ≤ (fT1 (ntw Q) (dn 1)).re := by
  rw [abs_of_nonneg (S4_fT3_dn_one_nonneg hQ), sf_fT3, sf_fT1, sf_re_div, sf_re_div]
  exact sf_div_le (sf_tr_T3 hQ (sf_side_dn hQ)).2

/-! ### S5: `φ (v T³)² ≤ φ (v T v T) φ (T)` -/

theorem S5_fT3_up {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    (fT3 (ntw Q) (up v)).re ^ 2
      ≤ (fT2 (ntw Q) (up v) (up v)).re * (fT1 (ntw Q) (up 1)).re := by
  rw [sf_fT3, sf_fT2, sf_fT1, sf_re_div, sf_re_div, sf_re_div]
  exact sf_div_sq_le (sf_cs_T3 hQ (sf_side_up hQ) (sf_up_herm v) (sf_up_mul_one v))

theorem S5_fT3_dn {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    (fT3 (ntw Q) (dn v)).re ^ 2
      ≤ (fT2 (ntw Q) (dn v) (dn v)).re * (fT1 (ntw Q) (dn 1)).re := by
  rw [sf_fT3, sf_fT2, sf_fT1, sf_re_div, sf_re_div, sf_re_div]
  exact sf_div_sq_le (sf_cs_T3 hQ (sf_side_dn hQ) (sf_dn_herm v) (sf_dn_mul_one v))

theorem S5_fT2_up_nonneg {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    0 ≤ (fT2 (ntw Q) (up v) (up v)).re := by
  rw [sf_fT2, sf_re_div]
  exact sf_div_nonneg (sf_VTVT_nonneg hQ (sf_up_herm v))

theorem S5_fT2_dn_nonneg {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    0 ≤ (fT2 (ntw Q) (dn v) (dn v)).re := by
  rw [sf_fT2, sf_re_div]
  exact sf_div_nonneg (sf_VTVT_nonneg hQ (sf_dn_herm v))

/-! ### S6: functionals with inner letters `Q T .. T Q` -/

/-- `φ (v⁻ Q T T Q)² ≤ φ (v⁻ T v⁻ T) φ (T)`. -/
theorem S6a {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    (fA (ntw Q) (dn v)).re ^ 2
      ≤ (fT2 (ntw Q) (dn v) (dn v)).re * (fT1 (ntw Q) (dn 1)).re := by
  rw [sf_fA, sf_fT2, sf_fT1, sf_re_div, sf_re_div, sf_re_div]
  exact sf_div_sq_le (sf_cs_TQQT hQ (sf_side_dn hQ) (sf_dn_herm v) (sf_dn_mul_one v))

/-- `φ (v⁺ Q T T Q)² ≤ φ (v⁺ T v⁺ T) φ (T)`. -/
theorem S6a_up {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    (fA (ntw Q) (up v)).re ^ 2
      ≤ (fT2 (ntw Q) (up v) (up v)).re * (fT1 (ntw Q) (up 1)).re := by
  rw [sf_fA, sf_fT2, sf_fT1, sf_re_div, sf_re_div, sf_re_div]
  exact sf_div_sq_le (sf_cs_TQQT hQ (sf_side_up hQ) (sf_up_herm v) (sf_up_mul_one v))

/-- `φ (v⁺ T Q² T) = φ (v⁺ T 1⁺ T) - φ (v⁺ T³)`. -/
theorem S6_fA_up {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    fA (ntw Q) (up v) = fT2 (ntw Q) (up v) (up 1) - fT3 (ntw Q) (up v) := by
  rw [sf_fA, sf_fT2, sf_fT3, ← sub_div, ← trace_sub, ← Matrix.mul_sub]
  refine congrArg (fun A => trace A / (N : ℂ)) ?_
  rw [(sf_side_up hQ).comm, Matrix.mul_assoc (diagonal (up 1)), Matrix.mul_sub,
    ← Matrix.mul_assoc (diagonal (up v)) (diagonal (up 1)), sf_up_mul_one, ← Matrix.mul_sub]
  congr 1
  unfold sfT; noncomm_ring

/-- `φ (v⁻ T Q² T) = φ (v⁻ T 1⁻ T) - φ (v⁻ T³)`. -/
theorem S6_fA_dn {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    fA (ntw Q) (dn v) = fT2 (ntw Q) (dn v) (dn 1) - fT3 (ntw Q) (dn v) := by
  rw [sf_fA, sf_fT2, sf_fT3, ← sub_div, ← trace_sub, ← Matrix.mul_sub]
  refine congrArg (fun A => trace A / (N : ℂ)) ?_
  rw [(sf_side_dn hQ).comm, Matrix.mul_assoc (diagonal (dn 1)), Matrix.mul_sub,
    ← Matrix.mul_assoc (diagonal (dn v)) (diagonal (dn 1)), sf_dn_mul_one, ← Matrix.mul_sub]
  congr 1
  unfold sfT; noncomm_ring

theorem sf_QT_up_one {Q : TransferMatrix N} (hQ : AdmQ Q) :
    Q * sfT Q * diagonal (up 1) = diagonal (dn 1) * (Q * sfT Q) := by
  rw [Matrix.mul_assoc, (sf_side_up hQ).comm, ← Matrix.mul_assoc, ← sf_dn_Q hQ, Matrix.mul_assoc]

theorem sf_dn_QT_up {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    diagonal (dn 1) * (Q * sfT Q * diagonal (up v)) = Q * sfT Q * diagonal (up v) := by
  rw [← Matrix.mul_assoc, ← sf_QT_up_one hQ, Matrix.mul_assoc, sf_diag_mul, ← sf_up_mul, one_mul]

/-- `φ (1⁻ Q T v⁺ T Q) = φ (v⁺ T Q² T)`. -/
theorem S6_fq_dn_one {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    fq (ntw Q) (dn 1) (up v) = fA (ntw Q) (up v) := by
  rw [sf_fq, sf_fA]
  refine congrArg (· / (N : ℂ)) ?_
  calc trace (diagonal (dn 1) * (Q * sfT Q * diagonal (up v) * sfT Q * Q))
      = trace (diagonal (dn 1) * (Q * sfT Q * diagonal (up v)) * (sfT Q * Q)) := by
        simp only [Matrix.mul_assoc]
    _ = trace ((Q * sfT Q) * (diagonal (up v) * (sfT Q * Q))) := by
        rw [sf_dn_QT_up hQ, Matrix.mul_assoc]
    _ = trace (diagonal (up v) * (sfT Q * Q * Q * sfT Q)) := by
        rw [trace_mul_comm]; simp only [Matrix.mul_assoc]

/-- `φ (1⁻ Q T v⁺ T Q) = φ (v⁺ T 1⁺ T) - φ (v⁺ T³)`. -/
theorem S6b_eq {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    fq (ntw Q) (dn 1) (up v) = fT2 (ntw Q) (up v) (up 1) - fT3 (ntw Q) (up v) := by
  rw [S6_fq_dn_one hQ, S6_fA_up hQ]

theorem S6b {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    (fT2 (ntw Q) (up v) (up 1) - fT3 (ntw Q) (up v)).re ^ 2
      ≤ (fT2 (ntw Q) (up v) (up v)).re * (fT1 (ntw Q) (up 1)).re := by
  rw [← S6_fA_up hQ]
  exact S6a_up hQ v

theorem S6b_fq {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    (fq (ntw Q) (dn 1) (up v)).re ^ 2
      ≤ (fT2 (ntw Q) (up v) (up v)).re * (fT1 (ntw Q) (up 1)).re := by
  rw [S6b_eq hQ]
  exact S6b hQ v

/-- `φ (v⁻ Q T u⁺ T Q)² ≤ φ (v⁻ T v⁻ T) φ (u⁺ T u⁺ T)`. -/
theorem S6c_gen {Q : TransferMatrix N} (hQ : AdmQ Q) (v u : Fin N → ℝ) :
    (fq (ntw Q) (dn v) (up u)).re ^ 2
      ≤ (fT2 (ntw Q) (dn v) (dn v)).re * (fT2 (ntw Q) (up u) (up u)).re := by
  rw [sf_fq, sf_fT2, sf_fT2, sf_re_div, sf_re_div, sf_re_div]
  exact sf_div_sq_le (sf_cs_QTWTQ hQ (sf_dn_herm v) (sf_up_herm u))

theorem S6c {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    (fq (ntw Q) (dn v) (up v)).re ^ 2
      ≤ (fT2 (ntw Q) (dn v) (dn v)).re * (fT2 (ntw Q) (up v) (up v)).re :=
  S6c_gen hQ v v

theorem S6d_one {Q : TransferMatrix N} (hQ : AdmQ Q) :
    fq (ntw Q) (dn 1) (up 1) = fT2 (ntw Q) (up 1) (up 1) - fT3 (ntw Q) (up 1) :=
  S6b_eq hQ 1

/-- `φ (v⁻ Q T 1⁺ T Q) = φ (v⁻ Q T T Q)`. -/
theorem S6d_fA {Q : TransferMatrix N} (hQ : AdmQ Q) (v : Fin N → ℝ) :
    fq (ntw Q) (dn v) (up 1) = fA (ntw Q) (dn v) := by
  rw [sf_fq, sf_fA]
  refine congrArg (fun A => trace A / (N : ℂ)) ?_
  calc diagonal (dn v) * (Q * sfT Q * diagonal (up 1) * sfT Q * Q)
      = diagonal (dn v) * diagonal (dn 1) * (Q * sfT Q * (sfT Q * Q)) := by
        rw [sf_QT_up_one hQ]; simp only [Matrix.mul_assoc]
    _ = diagonal (dn v) * (sfT Q * Q * (Q * sfT Q)) := by rw [sf_dn_mul_one, sfT_comm Q]
    _ = _ := by simp only [Matrix.mul_assoc]

/-- Expansion of `φ (a⁻ Q T a⁺ T Q)` around constants. -/
theorem S6d_bilin (Q : TransferMatrix N) (c : ℝ) (v : Fin N → ℝ) :
    fq (ntw Q) (dn (c • 1 + v)) (up (c • 1 + v))
      = (c : ℂ) ^ 2 * fq (ntw Q) (dn 1) (up 1) + c * fq (ntw Q) (dn v) (up 1)
        + c * fq (ntw Q) (dn 1) (up v) + fq (ntw Q) (dn v) (up v) := by
  simp only [sf_fq]
  have h1 : diagonal (dn (c • 1 + v)) = (c : ℂ) • diagonal (dn 1) + diagonal (dn v) := by
    rw [sf_dn_add, sf_dn_smul, ← diagonal_smul, diagonal_add]; rfl
  have h2 : diagonal (up (c • 1 + v)) = (c : ℂ) • diagonal (up 1) + diagonal (up v) := by
    rw [sf_up_add, sf_up_smul, ← diagonal_smul, diagonal_add]; rfl
  rw [h1, h2]
  simp only [Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul, Matrix.mul_smul, trace_add,
    trace_smul, smul_eq_mul]
  ring

/-! ### S7: two more letters `Q` cost at most `2 φ (T)` -/

theorem S7 {Q : TransferMatrix N} (hQ : AdmQ Q) {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    ‖ntw Q l - ntw Q (l ++ [none, none])‖ ≤ 2 * (fT1 (ntw Q) (up 1)).re := by
  have e : ntw Q l - ntw Q (l ++ [none, none]) = trace (Wd Q l * sfT Q) / N := by
    unfold ntw tw sfT
    simp only [Wd_append, Wd_none, Wd_nil, Matrix.mul_one, Matrix.mul_sub, trace_sub]
    ring
  have h1 := sf_norm_trace_mul_le (norm_Wd_le hQ.norm_le hl) (sfT_psd hQ)
  have h2 : trace (sfT Q) = 2 * trace (diagonal (up 1) * sfT Q) := by
    calc trace (sfT Q) = trace ((diagonal (up 1) + diagonal (dn 1)) * sfT Q) := by
          rw [← sf_one_split, Matrix.one_mul]
      _ = _ := by rw [Matrix.add_mul, trace_add, ← sf_trace_up_dn hQ]; ring
  have h3 : (trace (sfT Q)).re = 2 * (trace (diagonal (up 1) * sfT Q)).re := by
    rw [h2, Complex.mul_re]; simp
  rw [e, norm_div, Complex.norm_natCast, sf_fT1, sf_re_div, ← mul_div_assoc, ← h3]
  exact sf_div_le h1

/-! ### S8: words without letter `Q` -/

theorem sf_wbar_abs_le (hN : N ≠ 0) {d : Fin N → ℝ} {a : ℝ} (hd : ∀ i, |d i| ≤ a) :
    |wbar d| ≤ a := by
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  have h : |∑ i, d i| ≤ N * a := by
    calc _ ≤ ∑ i, |d i| := Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ _i : Fin N, a := Finset.sum_le_sum fun i _ => hd i
      _ = _ := by simp
  unfold wbar
  rw [abs_mul, abs_of_nonneg (by positivity : (0 : ℝ) ≤ 1 / N), one_div, inv_mul_le_iff₀ hN']
  exact h

theorem S8_up (hN : N ≠ 0) (Q : TransferMatrix N) {d : Fin N → ℝ} {a : ℝ}
    (hd : ∀ i, |d i| ≤ a) : |(ntw Q [some (up d)]).re| ≤ a := by
  rw [S8_up_wbar, Complex.ofReal_re]; exact sf_wbar_abs_le hN hd

theorem S8_dn (hN : N ≠ 0) (Q : TransferMatrix N) {d : Fin N → ℝ} {a : ℝ}
    (hd : ∀ i, |d i| ≤ a) : |(ntw Q [some (dn d)]).re| ≤ a := by
  rw [S8_dn_wbar, Complex.ofReal_re]; exact sf_wbar_abs_le hN hd

theorem S8_norm_up (hN : N ≠ 0) (Q : TransferMatrix N) {d : Fin N → ℝ} {a : ℝ}
    (hd : ∀ i, |d i| ≤ a) : ‖ntw Q [some (up d)]‖ ≤ a := by
  rw [S8_up_wbar, Complex.norm_real]; exact sf_wbar_abs_le hN hd

theorem S8_norm_dn (hN : N ≠ 0) (Q : TransferMatrix N) {d : Fin N → ℝ} {a : ℝ}
    (hd : ∀ i, |d i| ≤ a) : ‖ntw Q [some (dn d)]‖ ≤ a := by
  rw [S8_dn_wbar, Complex.norm_real]; exact sf_wbar_abs_le hN hd

theorem sf_wbar_one (hN : N ≠ 0) : wbar (1 : Fin N → ℝ) = 1 := by
  have hN' : (N : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hN
  simp [wbar, hN']

theorem S8_up_one (hN : N ≠ 0) (Q : TransferMatrix N) : (ntw Q [some (up 1)]).re = 1 := by
  rw [S8_up_wbar, Complex.ofReal_re, sf_wbar_one hN]

theorem S8_dn_one (hN : N ≠ 0) (Q : TransferMatrix N) : (ntw Q [some (dn 1)]).re = 1 := by
  rw [S8_dn_wbar, Complex.ofReal_re, sf_wbar_one hN]

end Wire

end ModStateFacts

section ModLimDefs

/-! Limit objects: words decorated by continuous functions, and the functionals built from them. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set

namespace Wire

section formal
variable {α β γ : Type*}

/-- Change of alphabet. -/
def mapW (f : α → β) (l : List (Option α)) : List (Option β) := l.map (Option.map f)

@[simp] theorem mapW_nil (f : α → β) : mapW f [] = [] := rfl
@[simp] theorem mapW_none (f : α → β) (l) : mapW f (none :: l) = none :: mapW f l := rfl
@[simp] theorem mapW_some (f : α → β) (d l) : mapW f (some d :: l) = some (f d) :: mapW f l := rfl
@[simp] theorem mapW_append (f : α → β) (l l') : mapW f (l ++ l') = mapW f l ++ mapW f l' := by
  simp [mapW]

@[simp] theorem cnt_mapW (f : α → β) (l) : cnt (mapW f l) = cnt l := by
  induction l with
  | nil => rfl
  | cons a l ih => cases a <;> simp [ih]

theorem splitQ_mapW [AddCommMonoid γ] (f : α → β) (F : List (Option β) → List (Option β) → γ) (l) :
    splitQ F (mapW f l) = splitQ (fun a b => F (mapW f a) (mapW f b)) l := by
  induction l generalizing F with
  | nil => rfl
  | cons a l ih => cases a <;> simp [splitQ, ih]

theorem GG_mapW (f : α → β) (wb : ℂ) (dS dW : α) (φ : List (Option β) → ℂ) (l) :
    GG wb (f dS) (f dW) φ (mapW f l) = GG wb dS dW (fun l => φ (mapW f l)) l := by
  unfold GG
  simp only [splitQ_mapW]
  congr 1
  all_goals
    congr 1
  all_goals
    simp [singG, pairG, Om]

/-- Insertion of `1 + e Q`. -/
def pm (e : ℂ) (f : List (Option α) → ℂ) : ℂ := f [] + e * f [none]

/-- `φ (d (1+Q) k (1-Q) d (1+Q) k' (1-Q))`. -/
def quadF (φ : List (Option α) → ℂ) (d : α) (k k' : List (Option α)) : ℂ :=
  pm 1 fun x₁ => pm (-1) fun x₂ => pm 1 fun x₃ => pm (-1) fun x₄ =>
    φ (some d :: (x₁ ++ (k ++ (x₂ ++ (some d :: (x₃ ++ (k' ++ x₄)))))))

/-- `-φ (S L S L')` with `L = (1+Q)(b Q a + a Q b)(1-Q)` and `L' = (1+Q)(b' Q a' + a' Q b')(1-Q)`. -/
def gam0 (φ : List (Option α) → ℂ) (dS a b a' b' : α) : ℂ :=
  -(quadF φ dS [some b, none, some a] [some b', none, some a']
    + quadF φ dS [some b, none, some a] [some a', none, some b']
    + quadF φ dS [some a, none, some b] [some b', none, some a']
    + quadF φ dS [some a, none, some b] [some a', none, some b'])

end formal

/-- The two letter word of `Tr (a R b R*)`. -/
def lR {N : ℕ} (a b : Fin N → ℝ) : List (Option (Chan N → ℂ)) :=
  [some (dn a), none, some (up b), none]

/-- Leading part of the carré du champ of `Tr (a R b R*)` and `Tr (a' R b' R*)`. -/
noncomputable def gamN {N : ℕ} (r : ℝ) (w : Fin N → ℝ) (Q : TransferMatrix N)
    (a b a' b' : Fin N → ℝ) : ℂ :=
  gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b')
    + r * gam0 (ntw Q) (dS w) (dn a) (up b) (dn b') (up a')

section limit
variable {K : Type*} [TopologicalSpace K]

/-- Decorations of limit words: real continuous functions on two copies of the parameter space. -/
abbrev Deco (K : Type*) [TopologicalSpace K] := C(K ⊕ K, ℝ)

/-- Decoration on the right-moving half. -/
def upC (d : C(K, ℝ)) : Deco K :=
  ⟨Sum.elim d (fun _ => 0), continuous_sumElim.mpr ⟨d.continuous, continuous_const⟩⟩

/-- Decoration on the left-moving half. -/
def dnC (d : C(K, ℝ)) : Deco K :=
  ⟨Sum.elim (fun _ => 0) d, continuous_sumElim.mpr ⟨continuous_const, d.continuous⟩⟩

/-- Exchange of the two halves. -/
def swC (d : Deco K) : Deco K := d.comp ⟨Sum.swap, continuous_sum_swap⟩

/-- Sampling of a decoration at `N` points. -/
def smp {N : ℕ} (p : Fin N → K) (d : Deco K) : Chan N → ℂ := fun c => (d (Sum.map p p c) : ℂ)

@[simp] theorem smp_upC {N : ℕ} (p : Fin N → K) (d : C(K, ℝ)) :
    smp p (upC d) = up (fun i => d (p i)) := by
  funext c; rcases c with c | c <;> simp [smp, upC, up]

@[simp] theorem smp_dnC {N : ℕ} (p : Fin N → K) (d : C(K, ℝ)) :
    smp p (dnC d) = dn (fun i => d (p i)) := by
  funext c; rcases c with c | c <;> simp [smp, dnC, dn]

@[simp] theorem swC_upC (d : C(K, ℝ)) : swC (upC d) = dnC d := by
  ext c; rcases c with c | c <;> rfl

@[simp] theorem swC_dnC (d : C(K, ℝ)) : swC (dnC d) = upC d := by
  ext c; rcases c with c | c <;> rfl

/-- `Σ W` as a limit decoration. -/
def dSC (w : C(K, ℝ)) : Deco K := upC w - dnC w

/-- `W ⊕ W` as a limit decoration. -/
def dWC (w : C(K, ℝ)) : Deco K := upC w + dnC w

theorem smp_dSC {N : ℕ} (p : Fin N → K) (w : C(K, ℝ)) : smp p (dSC w) = dS (fun i => w (p i)) := by
  funext c; rcases c with c | c <;> simp [smp, dSC, upC, dnC, dS, eps, ww]

theorem smp_dWC {N : ℕ} (p : Fin N → K) (w : C(K, ℝ)) : smp p (dWC w) = dW (fun i => w (p i)) := by
  funext c; rcases c with c | c <;> simp [smp, dWC, upC, dnC, dW, ww]

/-- The word functionals `l ↦ (1/N) Tr l(Q)` of all admissible states, with sampled decorations. -/
def StateSet (K : Type*) [TopologicalSpace K] : Set (List (Option (Deco K)) → ℂ) :=
  {f | ∃ (N : ℕ) (p : Fin N → K) (Q : TransferMatrix N), N ≠ 0 ∧ AdmQ Q ∧
    f = fun l => ntw Q (mapW (smp p) l)}

/-- A mean value on continuous functions. -/
structure Mean (av : C(K, ℝ) → ℝ) : Prop where
  add : ∀ d e, av (d + e) = av d + av e
  smul : ∀ (c : ℝ) d, av (c • d) = c * av d
  one : av 1 = 1
  nonneg : ∀ d, 0 ≤ d → 0 ≤ av d

/-- What the law of large numbers provides: the limiting word functionals. -/
structure LimState (w : C(K, ℝ)) (av : C(K, ℝ) → ℝ) (s : ℝ)
    (φ : ℝ → List (Option (Deco K)) → ℂ) : Prop where
  mem : ∀ t ∈ Icc 0 s, φ t ∈ closure (StateSet K)
  ode : ∀ l, ∀ t ∈ Icc 0 s, HasDerivWithinAt (fun r => φ r l)
    (GG (av w) (dSC w) (dWC w) (φ t) l) (Icc 0 s) t
  len0 : ∀ t ∈ Icc 0 s, ∀ d : C(K, ℝ), φ t [some (upC d)] = av d
  zero : ∀ l, cnt l ≠ 0 → φ 0 l = 0
  swap : ∀ t ∈ Icc 0 s, ∀ l, φ t (mapW swC l) = φ t l

/-- `φ_t (d T)`. -/
def lL (φ : ℝ → List (Option (Deco K)) → ℂ) (t : ℝ) (d : C(K, ℝ)) : ℝ := (fT1 (φ t) (upC d)).re

/-- `⟨w d⟩ + φ_t (w R d R*)`. -/
def kapL (w : C(K, ℝ)) (av : C(K, ℝ) → ℝ) (φ : ℝ → List (Option (Deco K)) → ℂ) (t : ℝ)
    (d : C(K, ℝ)) : ℝ := av (w * d) + (fR (φ t) (dnC w) (upC d)).re

/-- `φ_t (d T e T)`. -/
def ThL (φ : ℝ → List (Option (Deco K)) → ℂ) (t : ℝ) (d e : C(K, ℝ)) : ℝ :=
  (fT2 (φ t) (upC d) (upC e)).re

/-- `φ_t (T³)`. -/
def y3L (φ : ℝ → List (Option (Deco K)) → ℂ) (t : ℝ) : ℝ := (fT3 (φ t) (upC 1)).re

/-- `φ_t (w T³)`. -/
def x3L (w : C(K, ℝ)) (φ : ℝ → List (Option (Deco K)) → ℂ) (t : ℝ) : ℝ := (fT3 (φ t) (upC w)).re

/-- `φ_t (w R T w T R*)`. -/
def qL (w : C(K, ℝ)) (φ : ℝ → List (Option (Deco K)) → ℂ) (t : ℝ) : ℝ :=
  (fq (φ t) (dnC w) (upC w)).re

/-- Limiting carré du champ. -/
def gamL (r : ℝ) (w : C(K, ℝ)) (φ : ℝ → List (Option (Deco K)) → ℂ) (t : ℝ) (a b a' b' : C(K, ℝ)) :
    ℝ :=
  (gam0 (φ t) (dSC w) (dnC a) (upC b) (dnC a') (upC b')
    + r * gam0 (φ t) (dSC w) (dnC a) (upC b) (dnC b') (upC a')).re

end limit

end Wire

end ModLimDefs

section ModUltraLim

/-!
# Limits of discrete evolutions along an ultrafilter

Pure analysis. `U` is an ultrafilter on an index type `ι`, `m : ι → ℕ` the number of time steps,
`s > 0` the length of the time interval, and the step is `s / m p`. A sequence is a map
`a : ι → ℕ → ℂ`; only the values `a p j` with `j ≤ m p` matter.

* `Bdd`, `Nice`, `Close`, `Der`: bounded sequences, bounded and Lipschitz sequences, uniformly
  close sequences, discrete derivatives; with their closure properties.
* `Lm U m s a t`: the limit of `a p ⌊t * m p / s⌋₊` along `U`, for `t ∈ [0, s]`.
* `hasDerivWithinAt_Lm`: if `b` is the discrete derivative of `a`, then `Lm b` is the derivative
  of `Lm a`.
* `family_gronwall`: uniqueness for families of linear differential inequalities;
  `two_stage_gronwall`: a discrete inequality.
* `iter_lim_of_ultrafilter`: iterated limits from limits along ultrafilters.
-/

namespace UL

open Filter Topology Set

section seq

variable {ι : Type*}

/-- Bounded, and Lipschitz in discrete time, eventually along `U`. The step is `s / m p`. -/
def Nice (U : Ultrafilter ι) (m : ι → ℕ) (s : ℝ) (a : ι → ℕ → ℂ) : Prop :=
  ∃ C : ℝ, ∀ᶠ p in (U : Filter ι), (∀ j ≤ m p, ‖a p j‖ ≤ C) ∧
    ∀ j < m p, ‖a p (j + 1) - a p j‖ ≤ C * (s / m p)

/-- Limit at time `t`. -/
noncomputable def Lm (U : Ultrafilter ι) (m : ι → ℕ) (s : ℝ) (a : ι → ℕ → ℂ) (t : ℝ) : ℂ :=
  limUnder (U : Filter ι) (fun p => a p ⌊t * m p / s⌋₊)

/-- `b` is the discrete derivative of `a` up to a uniformly small error. -/
def Der (U : Ultrafilter ι) (m : ι → ℕ) (s : ℝ) (a b : ι → ℕ → ℂ) : Prop :=
  ∀ ε : ℝ, ε > 0 → ∀ᶠ p in (U : Filter ι), ∀ j < m p,
    ‖a p (j + 1) - a p j - ((s / m p : ℝ) : ℂ) * b p j‖ ≤ ε * (s / m p)

/-- Uniformly close sequences. -/
def Close (U : Ultrafilter ι) (m : ι → ℕ) (a b : ι → ℕ → ℂ) : Prop :=
  ∀ ε : ℝ, ε > 0 → ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, ‖a p j - b p j‖ ≤ ε

/-- Uniformly bounded, eventually along `U`. -/
def Bdd (U : Ultrafilter ι) (m : ι → ℕ) (a : ι → ℕ → ℂ) : Prop :=
  ∃ C : ℝ, ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, ‖a p j‖ ≤ C

variable {U : Ultrafilter ι} {m : ι → ℕ} {s : ℝ} {a a' b b' c : ι → ℕ → ℂ}

theorem step_nonneg (hs : 0 < s) (p : ι) : 0 ≤ s / m p := div_nonneg hs.le (Nat.cast_nonneg _)

theorem tendsto_step (s : ℝ) (hm : Tendsto m (U : Filter ι) atTop) :
    Tendsto (fun p => s / (m p : ℝ)) (U : Filter ι) (𝓝 0) :=
  (tendsto_const_div_atTop_nhds_zero_nat s).comp hm

/-! ### Bounded sequences -/

theorem Bdd.exists_nonneg (ha : Bdd U m a) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, ‖a p j‖ ≤ C := by
  obtain ⟨C, hC⟩ := ha
  obtain ⟨p, hp⟩ := hC.exists
  exact ⟨C, (norm_nonneg _).trans (hp 0 (Nat.zero_le _)), hC⟩

theorem Bdd.of_forall {C : ℝ} (h : ∀ p j, ‖a p j‖ ≤ C) : Bdd U m a :=
  ⟨C, Eventually.of_forall fun p j _ => h p j⟩

theorem Bdd.lt (ha : Bdd U m a) :
    ∃ C : ℝ, ∀ᶠ p in (U : Filter ι), ∀ j < m p, ‖a p j‖ ≤ C := by
  obtain ⟨C, hC⟩ := ha
  exact ⟨C, hC.mono fun p hp j hj => hp j hj.le⟩

theorem Bdd.of_index {x : ι → ℂ} (hx : ∃ C : ℝ, ∀ᶠ p in (U : Filter ι), ‖x p‖ ≤ C) :
    Bdd U m (fun p _ => x p) := by
  obtain ⟨C, hC⟩ := hx
  exact ⟨C, hC.mono fun p hp _ _ => hp⟩

theorem Bdd.const (x : ℂ) : Bdd U m (fun _ _ => x) :=
  Bdd.of_index ⟨‖x‖, Eventually.of_forall fun _ => le_rfl⟩

theorem Bdd.add (ha : Bdd U m a) (hb : Bdd U m b) : Bdd U m (fun p j => a p j + b p j) := by
  obtain ⟨A, hA⟩ := ha
  obtain ⟨B, hB⟩ := hb
  refine ⟨A + B, ?_⟩
  filter_upwards [hA, hB] with p h1 h2 j hj
  exact (norm_add_le _ _).trans (add_le_add (h1 j hj) (h2 j hj))

theorem Bdd.neg (ha : Bdd U m a) : Bdd U m (fun p j => -a p j) := by
  obtain ⟨A, hA⟩ := ha
  refine ⟨A, hA.mono fun p h1 j hj => ?_⟩
  rw [norm_neg]; exact h1 j hj

theorem Bdd.sub (ha : Bdd U m a) (hb : Bdd U m b) : Bdd U m (fun p j => a p j - b p j) := by
  simpa only [sub_eq_add_neg] using ha.add hb.neg

theorem Bdd.mul (ha : Bdd U m a) (hb : Bdd U m b) : Bdd U m (fun p j => a p j * b p j) := by
  obtain ⟨A, hA0, hA⟩ := ha.exists_nonneg
  obtain ⟨B, hB⟩ := hb
  refine ⟨A * B, ?_⟩
  filter_upwards [hA, hB] with p h1 h2 j hj
  rw [norm_mul]
  exact mul_le_mul (h1 j hj) (h2 j hj) (norm_nonneg _) hA0

theorem Bdd.const_mul (x : ℂ) (ha : Bdd U m a) : Bdd U m (fun p j => x * a p j) :=
  (Bdd.const x).mul ha

theorem Bdd.star (ha : Bdd U m a) : Bdd U m (fun p j => star (a p j)) := by
  obtain ⟨A, hA⟩ := ha
  refine ⟨A, hA.mono fun p h1 j hj => ?_⟩
  rw [norm_star]; exact h1 j hj

theorem Bdd.sum {κ : Type*} (S : Finset κ) {f : κ → ι → ℕ → ℂ} (h : ∀ k ∈ S, Bdd U m (f k)) :
    Bdd U m (fun p j => ∑ k ∈ S, f k p j) := by
  classical
  induction S using Finset.induction_on with
  | empty => simpa using Bdd.const (U := U) (m := m) 0
  | insert k S hk ih =>
    simp only [Finset.sum_insert hk]
    exact (h k (Finset.mem_insert_self _ _)).add
      (ih fun l hl => h l (Finset.mem_insert_of_mem hl))

/-! ### Uniformly close sequences -/

theorem Close.of_bound {e : ι → ℝ} (he : Tendsto e (U : Filter ι) (𝓝 0))
    (h : ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, ‖a p j - b p j‖ ≤ e p) : Close U m a b := by
  intro ε hε
  filter_upwards [h, he.eventually_le_const hε] with p h1 h2 j hj
  exact (h1 j hj).trans h2

theorem Close.of_tendsto {x : ι → ℂ} {y : ℂ} (hx : Tendsto x (U : Filter ι) (𝓝 y)) :
    Close U m (fun p _ => x p) (fun _ _ => y) :=
  Close.of_bound (e := fun p => ‖x p - y‖) (tendsto_iff_norm_sub_tendsto_zero.mp hx)
    (Eventually.of_forall fun _ _ _ => le_rfl)

theorem Close.of_eventually_eq
    (h : ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, a p j = b p j) : Close U m a b := by
  intro ε hε
  filter_upwards [h] with p h1 j hj
  rw [h1 j hj, sub_self, norm_zero]; exact hε.le

theorem Close.refl (a : ι → ℕ → ℂ) : Close U m a a :=
  Close.of_eventually_eq (Eventually.of_forall fun _ _ _ => rfl)

theorem Close.symm (h : Close U m a b) : Close U m b a := by
  intro ε hε
  filter_upwards [h ε hε] with p h1 j hj
  rw [norm_sub_rev]; exact h1 j hj

theorem Close.trans (h : Close U m a b) (h' : Close U m b c) : Close U m a c := by
  intro ε hε
  filter_upwards [h (ε / 2) (half_pos hε), h' (ε / 2) (half_pos hε)] with p h1 h2 j hj
  calc ‖a p j - c p j‖ = ‖(a p j - b p j) + (b p j - c p j)‖ := by congr 1; ring
    _ ≤ ε / 2 + ε / 2 := (norm_add_le _ _).trans (add_le_add (h1 j hj) (h2 j hj))
    _ = ε := by ring

theorem Close.add (h : Close U m a a') (h' : Close U m b b') :
    Close U m (fun p j => a p j + b p j) (fun p j => a' p j + b' p j) := by
  intro ε hε
  filter_upwards [h (ε / 2) (half_pos hε), h' (ε / 2) (half_pos hε)] with p h1 h2 j hj
  calc ‖a p j + b p j - (a' p j + b' p j)‖ = ‖(a p j - a' p j) + (b p j - b' p j)‖ := by
        congr 1; ring
    _ ≤ ε / 2 + ε / 2 := (norm_add_le _ _).trans (add_le_add (h1 j hj) (h2 j hj))
    _ = ε := by ring

theorem Close.neg (h : Close U m a b) : Close U m (fun p j => -a p j) (fun p j => -b p j) := by
  intro ε hε
  filter_upwards [h ε hε] with p h1 j hj
  rw [show -a p j - -b p j = -(a p j - b p j) by ring, norm_neg]; exact h1 j hj

theorem Close.sub (h : Close U m a a') (h' : Close U m b b') :
    Close U m (fun p j => a p j - b p j) (fun p j => a' p j - b' p j) := by
  simpa only [sub_eq_add_neg] using h.add h'.neg

/-- Products of close sequences are close, if one factor on each side is bounded. -/
theorem Close.mul (h : Close U m a a') (h' : Close U m b b') (hb : Bdd U m b)
    (ha' : Bdd U m a') :
    Close U m (fun p j => a p j * b p j) (fun p j => a' p j * b' p j) := by
  obtain ⟨B, hB0, hB⟩ := hb.exists_nonneg
  obtain ⟨A, hA0, hA⟩ := ha'.exists_nonneg
  intro ε hε
  have hK : 0 < A + B + 1 := by positivity
  have hδ : 0 < ε / (A + B + 1) := div_pos hε hK
  filter_upwards [h _ hδ, h' _ hδ, hA, hB] with p h1 h2 h3 h4 j hj
  calc ‖a p j * b p j - a' p j * b' p j‖
      = ‖(a p j - a' p j) * b p j + a' p j * (b p j - b' p j)‖ := by congr 1; ring
    _ ≤ ‖a p j - a' p j‖ * ‖b p j‖ + ‖a' p j‖ * ‖b p j - b' p j‖ := by
        refine (norm_add_le _ _).trans ?_
        rw [norm_mul, norm_mul]
    _ ≤ ε / (A + B + 1) * B + A * (ε / (A + B + 1)) :=
        add_le_add (mul_le_mul (h1 j hj) (h4 j hj) (norm_nonneg _) hδ.le)
          (mul_le_mul (h3 j hj) (h2 j hj) (norm_nonneg _) hA0)
    _ = ε / (A + B + 1) * (A + B) := by ring
    _ ≤ ε / (A + B + 1) * (A + B + 1) := mul_le_mul_of_nonneg_left (by linarith) hδ.le
    _ = ε := by field_simp

theorem Close.const_mul (x : ℂ) (h : Close U m a b) :
    Close U m (fun p j => x * a p j) (fun p j => x * b p j) := by
  intro ε hε
  have hK : 0 < ‖x‖ + 1 := by positivity
  filter_upwards [h _ (div_pos hε hK)] with p h1 j hj
  calc ‖x * a p j - x * b p j‖ = ‖x‖ * ‖a p j - b p j‖ := by rw [← mul_sub, norm_mul]
    _ ≤ (‖x‖ + 1) * (ε / (‖x‖ + 1)) :=
        mul_le_mul (by linarith) (h1 j hj) (norm_nonneg _) hK.le
    _ = ε := by field_simp

theorem Close.star (h : Close U m a b) :
    Close U m (fun p j => star (a p j)) (fun p j => star (b p j)) := by
  intro ε hε
  filter_upwards [h ε hε] with p h1 j hj
  rw [← star_sub, norm_star]; exact h1 j hj

theorem Close.sum {κ : Type*} (S : Finset κ) {f g : κ → ι → ℕ → ℂ}
    (h : ∀ k ∈ S, Close U m (f k) (g k)) :
    Close U m (fun p j => ∑ k ∈ S, f k p j) (fun p j => ∑ k ∈ S, g k p j) := by
  classical
  induction S using Finset.induction_on with
  | empty => simpa using Close.refl (U := U) (m := m) (fun _ _ => 0)
  | insert k S hk ih =>
    simp only [Finset.sum_insert hk]
    exact (h k (Finset.mem_insert_self _ _)).add
      (ih fun l hl => h l (Finset.mem_insert_of_mem hl))

/-- A sequence close to a bounded one is bounded. -/
theorem Bdd.of_close (hb : Bdd U m b) (h : Close U m a b) : Bdd U m a := by
  obtain ⟨B, hB⟩ := hb
  refine ⟨1 + B, ?_⟩
  filter_upwards [hB, h 1 one_pos] with p h1 h2 j hj
  calc ‖a p j‖ = ‖(a p j - b p j) + b p j‖ := by congr 1; ring
    _ ≤ 1 + B := (norm_add_le _ _).trans (add_le_add (h2 j hj) (h1 j hj))

/-! ### Nice sequences -/

theorem Nice.bdd (ha : Nice U m s a) : Bdd U m a := by
  obtain ⟨C, hC⟩ := ha
  exact ⟨C, hC.mono fun p hp => hp.1⟩

theorem Nice.exists_nonneg (ha : Nice U m s a) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ᶠ p in (U : Filter ι), (∀ j ≤ m p, ‖a p j‖ ≤ C) ∧
      ∀ j < m p, ‖a p (j + 1) - a p j‖ ≤ C * (s / m p) := by
  obtain ⟨C, hC⟩ := ha
  obtain ⟨p, hp⟩ := hC.exists
  exact ⟨C, (norm_nonneg _).trans (hp.1 0 (Nat.zero_le _)), hC⟩

/-- A bounded sequence with Lipschitz increments is nice (separate constants). -/
theorem Nice.of_bdd_lip (hs : 0 < s) (ha : Bdd U m a)
    (h : ∃ C : ℝ, ∀ᶠ p in (U : Filter ι), ∀ j < m p, ‖a p (j + 1) - a p j‖ ≤ C * (s / m p)) :
    Nice U m s a := by
  obtain ⟨A, hA⟩ := ha
  obtain ⟨C, hC⟩ := h
  refine ⟨max A C, ?_⟩
  filter_upwards [hA, hC] with p h1 h2
  exact ⟨fun j hj => (h1 j hj).trans (le_max_left _ _), fun j hj => (h2 j hj).trans
    (mul_le_mul_of_nonneg_right (le_max_right _ _) (step_nonneg hs p))⟩

/-- Sequences that do not depend on time. -/
theorem Nice.of_index (hs : 0 < s) {x : ι → ℂ}
    (hx : ∃ C : ℝ, ∀ᶠ p in (U : Filter ι), ‖x p‖ ≤ C) : Nice U m s (fun p _ => x p) := by
  refine Nice.of_bdd_lip hs (Bdd.of_index hx) ⟨0, Eventually.of_forall fun p j _ => ?_⟩
  simp

theorem Nice.const (hs : 0 < s) (x : ℂ) : Nice U m s (fun _ _ => x) :=
  Nice.of_index hs ⟨‖x‖, Eventually.of_forall fun _ => le_rfl⟩

theorem Nice.add (ha : Nice U m s a) (hb : Nice U m s b) :
    Nice U m s (fun p j => a p j + b p j) := by
  obtain ⟨A, hA⟩ := ha
  obtain ⟨B, hB⟩ := hb
  refine ⟨A + B, ?_⟩
  filter_upwards [hA, hB] with p h1 h2
  refine ⟨fun j hj => (norm_add_le _ _).trans (add_le_add (h1.1 j hj) (h2.1 j hj)),
    fun j hj => ?_⟩
  calc ‖a p (j + 1) + b p (j + 1) - (a p j + b p j)‖
      = ‖(a p (j + 1) - a p j) + (b p (j + 1) - b p j)‖ := by congr 1; ring
    _ ≤ A * (s / m p) + B * (s / m p) :=
        (norm_add_le _ _).trans (add_le_add (h1.2 j hj) (h2.2 j hj))
    _ = (A + B) * (s / m p) := by ring

theorem Nice.neg (ha : Nice U m s a) : Nice U m s (fun p j => -a p j) := by
  obtain ⟨A, hA⟩ := ha
  refine ⟨A, ?_⟩
  filter_upwards [hA] with p h1
  refine ⟨fun j hj => ?_, fun j hj => ?_⟩
  · rw [norm_neg]; exact h1.1 j hj
  · rw [show -a p (j + 1) - -a p j = -(a p (j + 1) - a p j) by ring, norm_neg]
    exact h1.2 j hj

theorem Nice.sub (ha : Nice U m s a) (hb : Nice U m s b) :
    Nice U m s (fun p j => a p j - b p j) := by
  simpa only [sub_eq_add_neg] using ha.add hb.neg

theorem Nice.mul (ha : Nice U m s a) (hb : Nice U m s b) :
    Nice U m s (fun p j => a p j * b p j) := by
  obtain ⟨A, hA0, hA⟩ := ha.exists_nonneg
  obtain ⟨B, hB0, hB⟩ := hb.exists_nonneg
  have hAB : 0 ≤ A * B := mul_nonneg hA0 hB0
  refine ⟨2 * (A * B), ?_⟩
  filter_upwards [hA, hB] with p h1 h2
  refine ⟨fun j hj => ?_, fun j hj => ?_⟩
  · rw [norm_mul]
    exact (mul_le_mul (h1.1 j hj) (h2.1 j hj) (norm_nonneg _) hA0).trans (by linarith)
  · calc ‖a p (j + 1) * b p (j + 1) - a p j * b p j‖
        = ‖a p (j + 1) * (b p (j + 1) - b p j) + (a p (j + 1) - a p j) * b p j‖ := by
          congr 1; ring
      _ ≤ ‖a p (j + 1)‖ * ‖b p (j + 1) - b p j‖ + ‖a p (j + 1) - a p j‖ * ‖b p j‖ := by
          refine (norm_add_le _ _).trans ?_
          rw [norm_mul, norm_mul]
      _ ≤ A * (B * (s / m p)) + A * (s / m p) * B :=
          add_le_add (mul_le_mul (h1.1 _ hj) (h2.2 j hj) (norm_nonneg _) hA0)
            (mul_le_mul (h1.2 j hj) (h2.1 j hj.le) (norm_nonneg _)
              ((norm_nonneg _).trans (h1.2 j hj)))
      _ = 2 * (A * B) * (s / m p) := by ring

theorem Nice.const_mul (x : ℂ) (ha : Nice U m s a) : Nice U m s (fun p j => x * a p j) := by
  obtain ⟨A, hA⟩ := ha
  refine ⟨‖x‖ * A, ?_⟩
  filter_upwards [hA] with p h1
  refine ⟨fun j hj => ?_, fun j hj => ?_⟩
  · rw [norm_mul]; exact mul_le_mul_of_nonneg_left (h1.1 j hj) (norm_nonneg _)
  · rw [← mul_sub, norm_mul, mul_assoc]
    exact mul_le_mul_of_nonneg_left (h1.2 j hj) (norm_nonneg _)

theorem Nice.star (ha : Nice U m s a) : Nice U m s (fun p j => star (a p j)) := by
  obtain ⟨A, hA⟩ := ha
  refine ⟨A, ?_⟩
  filter_upwards [hA] with p h1
  refine ⟨fun j hj => ?_, fun j hj => ?_⟩
  · rw [norm_star]; exact h1.1 j hj
  · rw [← star_sub, norm_star]; exact h1.2 j hj

theorem Nice.sum (hs : 0 < s) {κ : Type*} (S : Finset κ) {f : κ → ι → ℕ → ℂ}
    (h : ∀ k ∈ S, Nice U m s (f k)) : Nice U m s (fun p j => ∑ k ∈ S, f k p j) := by
  classical
  induction S using Finset.induction_on with
  | empty => simpa using Nice.const (U := U) (m := m) hs 0
  | insert k S hk ih =>
    simp only [Finset.sum_insert hk]
    exact (h k (Finset.mem_insert_self _ _)).add
      (ih fun l hl => h l (Finset.mem_insert_of_mem hl))

/-- A bounded sequence with a bounded discrete derivative is nice. -/
theorem Nice.of_der (hs : 0 < s) (ha : Bdd U m a)
    (hb : ∃ C : ℝ, ∀ᶠ p in (U : Filter ι), ∀ j < m p, ‖b p j‖ ≤ C) (h : Der U m s a b) :
    Nice U m s a := by
  obtain ⟨B, hB⟩ := hb
  refine Nice.of_bdd_lip hs ha ⟨1 + B, ?_⟩
  filter_upwards [hB, h 1 one_pos] with p h1 h2 j hj
  have hh : 0 ≤ s / m p := step_nonneg hs p
  calc ‖a p (j + 1) - a p j‖
      = ‖(a p (j + 1) - a p j - ((s / m p : ℝ) : ℂ) * b p j) + ((s / m p : ℝ) : ℂ) * b p j‖ := by
        congr 1; ring
    _ ≤ 1 * (s / m p) + (s / m p) * B := by
        refine (norm_add_le _ _).trans (add_le_add (h2 j hj) ?_)
        rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg hh]
        exact mul_le_mul_of_nonneg_left (h1 j hj) hh
    _ = (1 + B) * (s / m p) := by ring

theorem Nice.of_der' (hs : 0 < s) (ha : Bdd U m a) (hb : Bdd U m b) (h : Der U m s a b) :
    Nice U m s a :=
  Nice.of_der hs ha hb.lt h

/-! ### Discrete derivatives -/

theorem Der.of_bound (hs : 0 < s) {e : ι → ℝ} (he : Tendsto e (U : Filter ι) (𝓝 0))
    (h : ∀ᶠ p in (U : Filter ι), ∀ j < m p,
      ‖a p (j + 1) - a p j - ((s / m p : ℝ) : ℂ) * b p j‖ ≤ e p * (s / m p)) :
    Der U m s a b := by
  intro ε hε
  filter_upwards [h, he.eventually_le_const hε] with p h1 h2 j hj
  exact (h1 j hj).trans (mul_le_mul_of_nonneg_right h2 (step_nonneg hs p))

/-- Sequences that do not depend on time have derivative zero. -/
theorem Der.of_index (hs : 0 < s) (x : ι → ℂ) : Der U m s (fun p _ => x p) (fun _ _ => 0) := by
  intro ε hε
  refine Eventually.of_forall fun p j _ => ?_
  rw [mul_zero, sub_self, sub_zero, norm_zero]
  exact mul_nonneg hε.le (step_nonneg hs p)

theorem Der.const (hs : 0 < s) (x : ℂ) : Der U m s (fun _ _ => x) (fun _ _ => 0) :=
  Der.of_index hs fun _ => x

theorem Der.add (ha : Der U m s a a') (hb : Der U m s b b') :
    Der U m s (fun p j => a p j + b p j) (fun p j => a' p j + b' p j) := by
  intro ε hε
  filter_upwards [ha (ε / 2) (half_pos hε), hb (ε / 2) (half_pos hε)] with p h1 h2 j hj
  calc ‖a p (j + 1) + b p (j + 1) - (a p j + b p j)
        - ((s / m p : ℝ) : ℂ) * (a' p j + b' p j)‖
      = ‖(a p (j + 1) - a p j - ((s / m p : ℝ) : ℂ) * a' p j)
          + (b p (j + 1) - b p j - ((s / m p : ℝ) : ℂ) * b' p j)‖ := by congr 1; ring
    _ ≤ ε / 2 * (s / m p) + ε / 2 * (s / m p) :=
        (norm_add_le _ _).trans (add_le_add (h1 j hj) (h2 j hj))
    _ = ε * (s / m p) := by ring

theorem Der.neg (ha : Der U m s a a') : Der U m s (fun p j => -a p j) (fun p j => -a' p j) := by
  intro ε hε
  filter_upwards [ha ε hε] with p h1 j hj
  rw [show -a p (j + 1) - -a p j - ((s / m p : ℝ) : ℂ) * -a' p j
    = -(a p (j + 1) - a p j - ((s / m p : ℝ) : ℂ) * a' p j) by ring, norm_neg]
  exact h1 j hj

theorem Der.sub (ha : Der U m s a a') (hb : Der U m s b b') :
    Der U m s (fun p j => a p j - b p j) (fun p j => a' p j - b' p j) := by
  simpa only [sub_eq_add_neg] using ha.add hb.neg

theorem Der.const_mul (x : ℂ) (ha : Der U m s a a') :
    Der U m s (fun p j => x * a p j) (fun p j => x * a' p j) := by
  intro ε hε
  have hK : 0 < ‖x‖ + 1 := by positivity
  filter_upwards [ha _ (div_pos hε hK)] with p h1 j hj
  calc ‖x * a p (j + 1) - x * a p j - ((s / m p : ℝ) : ℂ) * (x * a' p j)‖
      = ‖x‖ * ‖a p (j + 1) - a p j - ((s / m p : ℝ) : ℂ) * a' p j‖ := by
        rw [← norm_mul]; congr 1; ring
    _ ≤ (‖x‖ + 1) * (ε / (‖x‖ + 1) * (s / m p)) :=
        mul_le_mul (by linarith) (h1 j hj) (norm_nonneg _) hK.le
    _ = ε * (s / m p) := by field_simp

theorem Der.star (ha : Der U m s a a') :
    Der U m s (fun p j => star (a p j)) (fun p j => star (a' p j)) := by
  intro ε hε
  filter_upwards [ha ε hε] with p h1 j hj
  have e : Star.star (a p (j + 1)) - Star.star (a p j) - ((s / m p : ℝ) : ℂ) * Star.star (a' p j)
      = Star.star (a p (j + 1) - a p j - ((s / m p : ℝ) : ℂ) * a' p j) := by
    simp only [star_sub, star_mul', Complex.star_def, Complex.conj_ofReal]
  rw [e, norm_star]; exact h1 j hj

theorem Der.sum (hs : 0 < s) {κ : Type*} (S : Finset κ) {f g : κ → ι → ℕ → ℂ}
    (h : ∀ k ∈ S, Der U m s (f k) (g k)) :
    Der U m s (fun p j => ∑ k ∈ S, f k p j) (fun p j => ∑ k ∈ S, g k p j) := by
  classical
  induction S using Finset.induction_on with
  | empty => simpa using Der.const (U := U) (m := m) hs 0
  | insert k S hk ih =>
    simp only [Finset.sum_insert hk]
    exact (h k (Finset.mem_insert_self _ _)).add
      (ih fun l hl => h l (Finset.mem_insert_of_mem hl))

/-- The derivative may be replaced by a uniformly close sequence. -/
theorem Der.congr_close (hs : 0 < s) (h : Der U m s a b) (hb : Close U m b b') :
    Der U m s a b' := by
  intro ε hε
  filter_upwards [h (ε / 2) (half_pos hε), hb (ε / 2) (half_pos hε)] with p h1 h2 j hj
  have hh : 0 ≤ s / m p := step_nonneg hs p
  calc ‖a p (j + 1) - a p j - ((s / m p : ℝ) : ℂ) * b' p j‖
      = ‖(a p (j + 1) - a p j - ((s / m p : ℝ) : ℂ) * b p j)
          + ((s / m p : ℝ) : ℂ) * (b p j - b' p j)‖ := by congr 1; ring
    _ ≤ ε / 2 * (s / m p) + (s / m p) * (ε / 2) := by
        refine (norm_add_le _ _).trans (add_le_add (h1 j hj) ?_)
        rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg hh]
        exact mul_le_mul_of_nonneg_left (h2 j hj.le) hh
    _ = ε * (s / m p) := by ring

/-- Algebra behind the product rule. -/
private theorem mul_step {x x₁ x' y y₁ y' : ℂ} {h δ K : ℝ} (hh : 0 ≤ h) (hK : 0 ≤ K)
    (h1 : ‖x₁ - x - (h : ℂ) * x'‖ ≤ δ * h) (h2 : ‖y₁ - y - (h : ℂ) * y'‖ ≤ δ * h)
    (hx : ‖x‖ ≤ K) (hy₁ : ‖y₁‖ ≤ K) (hx' : ‖x'‖ ≤ K) (hy' : ‖y'‖ ≤ K) :
    ‖x₁ * y₁ - x * y - (h : ℂ) * (x' * y + x * y')‖ ≤ (2 * K * δ + K * (δ + K) * h) * h := by
  have hn : ‖(h : ℂ)‖ = h := by rw [Complex.norm_real, Real.norm_of_nonneg hh]
  have h3 : ‖y₁ - y‖ ≤ δ * h + h * K := by
    calc ‖y₁ - y‖ = ‖(y₁ - y - (h : ℂ) * y') + (h : ℂ) * y'‖ := by congr 1; ring
      _ ≤ δ * h + h * K := by
        refine (norm_add_le _ _).trans (add_le_add h2 ?_)
        rw [norm_mul, hn]; exact mul_le_mul_of_nonneg_left hy' hh
  calc ‖x₁ * y₁ - x * y - (h : ℂ) * (x' * y + x * y')‖
      = ‖(x₁ - x - (h : ℂ) * x') * y₁ + (h : ℂ) * x' * (y₁ - y)
          + x * (y₁ - y - (h : ℂ) * y')‖ := by congr 1; ring
    _ ≤ ‖x₁ - x - (h : ℂ) * x'‖ * ‖y₁‖ + h * ‖x'‖ * ‖y₁ - y‖
          + ‖x‖ * ‖y₁ - y - (h : ℂ) * y'‖ := by
        refine (norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans ?_) ?_)
        · rw [norm_mul, norm_mul, norm_mul, hn]
        · rw [norm_mul]
    _ ≤ δ * h * K + h * K * (δ * h + h * K) + K * (δ * h) := by
        refine add_le_add (add_le_add ?_ ?_) ?_
        · exact mul_le_mul h1 hy₁ (norm_nonneg _) ((norm_nonneg _).trans h1)
        · exact mul_le_mul (mul_le_mul_of_nonneg_left hx' hh) h3 (norm_nonneg _)
            (mul_nonneg hh hK)
        · exact mul_le_mul hx h2 (norm_nonneg _) hK
    _ = (2 * K * δ + K * (δ + K) * h) * h := by ring

/-- Product rule for discrete derivatives. -/
theorem Der.mul (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop)
    (ha : Bdd U m a) (hb : Bdd U m b) (ha' : Bdd U m a') (hb' : Bdd U m b')
    (h : Der U m s a a') (h' : Der U m s b b') :
    Der U m s (fun p j => a p j * b p j) (fun p j => a' p j * b p j + a p j * b' p j) := by
  obtain ⟨A, hA0, hA⟩ := ha.exists_nonneg
  obtain ⟨B, hB0, hB⟩ := hb.exists_nonneg
  obtain ⟨A', hA'0, hA'⟩ := ha'.exists_nonneg
  obtain ⟨B', hB'0, hB'⟩ := hb'.exists_nonneg
  intro ε hε
  obtain ⟨K, hK⟩ : ∃ K, K = A + B + A' + B' + 1 := ⟨_, rfl⟩
  have hK0 : 0 < K := by rw [hK]; positivity
  have hδ : 0 < ε / (4 * K) := by positivity
  have hη : 0 < ε / (2 * (K * (ε / (4 * K) + K))) := by positivity
  filter_upwards [hA, hB, hA', hB', h _ hδ, h' _ hδ, (tendsto_step s hm).eventually_le_const hη]
    with p h1 h2 h3 h4 h5 h6 h7 j hj
  have hh : 0 ≤ s / m p := step_nonneg hs p
  refine (mul_step hh hK0.le (h5 j hj) (h6 j hj) ((h1 j hj.le).trans (by rw [hK]; linarith))
    ((h2 _ hj).trans (by rw [hK]; linarith)) ((h3 j hj.le).trans (by rw [hK]; linarith))
    ((h4 j hj.le).trans (by rw [hK]; linarith))).trans ?_
  refine mul_le_mul_of_nonneg_right ?_ hh
  have hP : 0 < K * (ε / (4 * K) + K) := by positivity
  calc 2 * K * (ε / (4 * K)) + K * (ε / (4 * K) + K) * (s / m p)
      ≤ 2 * K * (ε / (4 * K))
        + K * (ε / (4 * K) + K) * (ε / (2 * (K * (ε / (4 * K) + K)))) :=
        add_le_add le_rfl (mul_le_mul_of_nonneg_left h7 hP.le)
    _ = ε / 2 + ε / 2 := by
        congr 1
        · field_simp; ring
        · generalize K * (ε / (4 * K) + K) = P at hP ⊢
          field_simp
    _ = ε := by ring

/-! ### The discrete time index of a continuous time -/

theorem idx_le (hs : 0 < s) {t : ℝ} (ht : t ≤ s) (p : ι) : ⌊t * m p / s⌋₊ ≤ m p := by
  refine Nat.floor_le_of_le ?_
  rw [div_le_iff₀ hs, mul_comm]
  exact mul_le_mul_of_nonneg_left ht (Nat.cast_nonneg _)

theorem idx_mono (hs : 0 < s) {t t' : ℝ} (h : t ≤ t') (p : ι) :
    ⌊t * m p / s⌋₊ ≤ ⌊t' * m p / s⌋₊ :=
  Nat.floor_mono (div_le_div_of_nonneg_right
    (mul_le_mul_of_nonneg_right h (Nat.cast_nonneg _)) hs.le)

theorem idx_end (hs : 0 < s) (p : ι) : ⌊s * m p / s⌋₊ = m p := by
  rw [mul_div_cancel_left₀ _ hs.ne', Nat.floor_natCast]

/-- The rescaled index converges to the time. -/
theorem tendsto_idx (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop) {t : ℝ} (ht : 0 ≤ t) :
    Tendsto (fun p => (⌊t * m p / s⌋₊ : ℝ) * (s / m p)) (U : Filter ι) (𝓝 t) := by
  have h1 : Tendsto (fun x : ℝ => (⌊t / s * x⌋₊ : ℝ) / x) atTop (𝓝 (t / s)) :=
    tendsto_nat_floor_mul_div_atTop (div_nonneg ht hs.le)
  have h2 := ((h1.comp tendsto_natCast_atTop_atTop).comp hm).mul_const s
  rw [div_mul_cancel₀ _ hs.ne'] at h2
  refine h2.congr fun p => ?_
  simp only [Function.comp]
  rw [show t / s * (m p : ℝ) = t * m p / s by ring]
  ring

/-! ### Limits along the ultrafilter -/

theorem Lm_eq_of_tendsto {t : ℝ} {x : ℂ}
    (h : Tendsto (fun p => a p ⌊t * m p / s⌋₊) (U : Filter ι) (𝓝 x)) : Lm U m s a t = x :=
  h.limUnder_eq

/-- Bounded sequences converge along the ultrafilter at every time in `[0, s]`. -/
theorem Bdd.tendsto_Lm (ha : Bdd U m a) (hs : 0 < s) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Tendsto (fun p => a p ⌊t * m p / s⌋₊) (U : Filter ι) (𝓝 (Lm U m s a t)) := by
  obtain ⟨C, hC⟩ := ha
  have h1 : (↑(U.map fun p => a p ⌊t * m p / s⌋₊) : Filter ℂ) ≤
      𝓟 (Metric.closedBall (0 : ℂ) C) := by
    rw [le_principal_iff, Ultrafilter.mem_coe, Ultrafilter.mem_map]
    filter_upwards [hC] with p hp
    simpa using hp _ (idx_le hs ht.2 p)
  obtain ⟨x, -, hx⟩ := (isCompact_closedBall (0 : ℂ) C).ultrafilter_le_nhds _ h1
  exact tendsto_nhds_limUnder ⟨x, hx⟩

theorem Nice.tendsto_Lm (ha : Nice U m s a) (hs : 0 < s) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Tendsto (fun p => a p ⌊t * m p / s⌋₊) (U : Filter ι) (𝓝 (Lm U m s a t)) :=
  ha.bdd.tendsto_Lm hs ht

theorem Lm_index (x : ι → ℂ) (t : ℝ) :
    Lm U m s (fun p _ => x p) t = limUnder (U : Filter ι) x := rfl

theorem Lm_index_of_tendsto {x : ι → ℂ} {y : ℂ} (hx : Tendsto x (U : Filter ι) (𝓝 y)) (t : ℝ) :
    Lm U m s (fun p _ => x p) t = y :=
  hx.limUnder_eq

theorem Lm_const (x : ℂ) (t : ℝ) : Lm U m s (fun _ _ => x) t = x :=
  Lm_index_of_tendsto tendsto_const_nhds t

theorem Lm_add (hs : 0 < s) (ha : Bdd U m a) (hb : Bdd U m b) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Lm U m s (fun p j => a p j + b p j) t = Lm U m s a t + Lm U m s b t :=
  Lm_eq_of_tendsto ((ha.tendsto_Lm hs ht).add (hb.tendsto_Lm hs ht))

theorem Lm_sub (hs : 0 < s) (ha : Bdd U m a) (hb : Bdd U m b) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Lm U m s (fun p j => a p j - b p j) t = Lm U m s a t - Lm U m s b t :=
  Lm_eq_of_tendsto ((ha.tendsto_Lm hs ht).sub (hb.tendsto_Lm hs ht))

theorem Lm_neg (hs : 0 < s) (ha : Bdd U m a) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Lm U m s (fun p j => -a p j) t = -Lm U m s a t :=
  Lm_eq_of_tendsto (ha.tendsto_Lm hs ht).neg

theorem Lm_mul (hs : 0 < s) (ha : Bdd U m a) (hb : Bdd U m b) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Lm U m s (fun p j => a p j * b p j) t = Lm U m s a t * Lm U m s b t :=
  Lm_eq_of_tendsto ((ha.tendsto_Lm hs ht).mul (hb.tendsto_Lm hs ht))

theorem Lm_const_mul (hs : 0 < s) (x : ℂ) (ha : Bdd U m a) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Lm U m s (fun p j => x * a p j) t = x * Lm U m s a t :=
  Lm_eq_of_tendsto ((ha.tendsto_Lm hs ht).const_mul x)

theorem Lm_star (hs : 0 < s) (ha : Bdd U m a) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Lm U m s (fun p j => star (a p j)) t = star (Lm U m s a t) :=
  Lm_eq_of_tendsto (ha.tendsto_Lm hs ht).star

theorem Lm_sum (hs : 0 < s) {κ : Type*} (S : Finset κ) {f : κ → ι → ℕ → ℂ}
    (h : ∀ k ∈ S, Bdd U m (f k)) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Lm U m s (fun p j => ∑ k ∈ S, f k p j) t = ∑ k ∈ S, Lm U m s (f k) t :=
  Lm_eq_of_tendsto (tendsto_finsetSum S fun k hk => (h k hk).tendsto_Lm hs ht)

/-- Joint convergence of a family of bounded sequences (product topology). -/
theorem tendsto_Lm_pi (hs : 0 < s) {κ : Type*} {f : κ → ι → ℕ → ℂ} (h : ∀ k, Bdd U m (f k))
    {t : ℝ} (ht : t ∈ Icc 0 s) :
    Tendsto (fun p k => f k p ⌊t * m p / s⌋₊) (U : Filter ι) (𝓝 fun k => Lm U m s (f k) t) :=
  tendsto_pi_nhds.mpr fun k => (h k).tendsto_Lm hs ht

/-- `Lm` commutes with continuous functions of a family of sequences. -/
theorem Lm_comp (hs : 0 < s) {κ : Type*} {f : κ → ι → ℕ → ℂ} (h : ∀ k, Bdd U m (f k))
    {F : (κ → ℂ) → ℂ} (hF : Continuous F) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Lm U m s (fun p j => F fun k => f k p j) t = F fun k => Lm U m s (f k) t :=
  Lm_eq_of_tendsto ((hF.tendsto _).comp (tendsto_Lm_pi hs h ht))

/-! ### Closed relations pass to the limit

The relations are assumed up to every `ε > 0`; `approx_of_tendsto` and `approx_of_le` produce this
form from an error that tends to zero, and from an exact relation. -/

theorem approx_of_tendsto {F G : ι → ℕ → ℝ} {e : ι → ℝ} (he : Tendsto e (U : Filter ι) (𝓝 0))
    (h : ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, F p j ≤ G p j + e p) :
    ∀ ε : ℝ, ε > 0 → ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, F p j ≤ G p j + ε := by
  intro ε hε
  filter_upwards [h, he.eventually_le_const hε] with p h1 h2 j hj
  exact (h1 j hj).trans (add_le_add le_rfl h2)

theorem approx_of_le {F G : ι → ℕ → ℝ}
    (h : ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, F p j ≤ G p j) :
    ∀ ε : ℝ, ε > 0 → ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, F p j ≤ G p j + ε :=
  approx_of_tendsto tendsto_const_nhds (by simpa using h)

theorem norm_Lm_le (hs : 0 < s) {C : ℝ}
    (h : ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, ‖a p j‖ ≤ C) {t : ℝ} (ht : t ∈ Icc 0 s) :
    ‖Lm U m s a t‖ ≤ C := by
  have h1 : Bdd U m a := ⟨C, h⟩
  exact le_of_tendsto (h1.tendsto_Lm hs ht).norm (h.mono fun p hp => hp _ (idx_le hs ht.2 p))

/-- Norm bound from an approximate bound. -/
theorem norm_Lm_le_of_approx (hs : 0 < s) {C : ℝ}
    (h : ∀ ε : ℝ, ε > 0 → ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, ‖a p j‖ ≤ C + ε)
    {t : ℝ} (ht : t ∈ Icc 0 s) : ‖Lm U m s a t‖ ≤ C :=
  le_of_forall_pos_le_add fun ε hε => norm_Lm_le hs (h ε hε) ht

/-- Uniformly close sequences have the same limits (no boundedness needed). -/
theorem Lm_congr_close (hs : 0 < s) (h : Close U m a b) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Lm U m s a t = Lm U m s b t := by
  have h1 : Tendsto (fun p => dist (a p ⌊t * m p / s⌋₊) (b p ⌊t * m p / s⌋₊))
      (U : Filter ι) (𝓝 0) := by
    rw [Metric.tendsto_nhds]
    intro ε hε
    filter_upwards [h (ε / 2) (half_pos hε)] with p hp
    rw [Real.dist_0_eq_abs, abs_of_nonneg dist_nonneg, dist_eq_norm]
    exact (hp _ (idx_le hs ht.2 p)).trans_lt (half_lt_self hε)
  have h2 : ∀ x : ℂ, Tendsto (fun p => a p ⌊t * m p / s⌋₊) (U : Filter ι) (𝓝 x) ↔
      Tendsto (fun p => b p ⌊t * m p / s⌋₊) (U : Filter ι) (𝓝 x) :=
    fun x => tendsto_iff_of_dist h1
  by_cases hb : ∃ x, Tendsto (fun p => b p ⌊t * m p / s⌋₊) (U : Filter ι) (𝓝 x)
  · obtain ⟨x, hx⟩ := hb
    rw [Lm_eq_of_tendsto hx, Lm_eq_of_tendsto ((h2 x).mpr hx)]
  · have ha : ¬ ∃ x, Tendsto (fun p => a p ⌊t * m p / s⌋₊) (U : Filter ι) (𝓝 x) :=
      fun ⟨x, hx⟩ => hb ⟨x, (h2 x).mp hx⟩
    unfold Lm
    rw [limUnder_of_not_tendsto ha, limUnder_of_not_tendsto hb]

/-- Closed sets. -/
theorem Lm_mem_of_isClosed (hs : 0 < s) (ha : Bdd U m a) {S : Set ℂ} (hS : IsClosed S)
    (h : ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, a p j ∈ S) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Lm U m s a t ∈ S :=
  hS.mem_of_tendsto (ha.tendsto_Lm hs ht) (h.mono fun p hp => hp _ (idx_le hs ht.2 p))

/-- Approximate inequalities between continuous functions of a family of sequences pass to the
limit. -/
theorem Lm_rel_le (hs : 0 < s) {κ : Type*} {f : κ → ι → ℕ → ℂ} (h : ∀ k, Bdd U m (f k))
    {F G : (κ → ℂ) → ℝ} (hF : Continuous F) (hG : Continuous G)
    (hFG : ∀ ε : ℝ, ε > 0 → ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p,
      F (fun k => f k p j) ≤ G (fun k => f k p j) + ε) {t : ℝ} (ht : t ∈ Icc 0 s) :
    F (fun k => Lm U m s (f k) t) ≤ G (fun k => Lm U m s (f k) t) := by
  refine le_of_forall_pos_le_add fun ε hε => ?_
  have h1 := tendsto_Lm_pi hs h ht
  exact le_of_tendsto_of_tendsto ((hF.tendsto _).comp h1)
    (((hG.tendsto _).comp h1).add_const ε)
    ((hFG ε hε).mono fun p hp => hp _ (idx_le hs ht.2 p))

/-- Approximate equalities between continuous functions of a family of sequences pass to the
limit. -/
theorem Lm_rel_eq (hs : 0 < s) {κ : Type*} {f : κ → ι → ℕ → ℂ} (h : ∀ k, Bdd U m (f k))
    {F G : (κ → ℂ) → ℂ} (hF : Continuous F) (hG : Continuous G)
    (hFG : Close U m (fun p j => F fun k => f k p j) (fun p j => G fun k => f k p j))
    {t : ℝ} (ht : t ∈ Icc 0 s) :
    F (fun k => Lm U m s (f k) t) = G (fun k => Lm U m s (f k) t) := by
  rw [← Lm_comp hs h hF ht, ← Lm_comp hs h hG ht]
  exact Lm_congr_close hs hFG ht

/-- Approximate inequalities between real parts. -/
theorem Lm_re_le_re (hs : 0 < s) (ha : Bdd U m a) (hb : Bdd U m b)
    (h : ∀ ε : ℝ, ε > 0 → ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, (a p j).re ≤ (b p j).re + ε)
    {t : ℝ} (ht : t ∈ Icc 0 s) : (Lm U m s a t).re ≤ (Lm U m s b t).re := by
  refine le_of_forall_pos_le_add fun ε hε => ?_
  exact le_of_tendsto_of_tendsto
    ((Complex.continuous_re.tendsto _).comp (ha.tendsto_Lm hs ht))
    (((Complex.continuous_re.tendsto _).comp (hb.tendsto_Lm hs ht)).add_const ε)
    ((h ε hε).mono fun p hp => hp _ (idx_le hs ht.2 p))

/-- Approximate lower bound on the real part. -/
theorem le_Lm_re (hs : 0 < s) (ha : Bdd U m a) {C : ℝ}
    (h : ∀ ε : ℝ, ε > 0 → ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, C ≤ (a p j).re + ε)
    {t : ℝ} (ht : t ∈ Icc 0 s) : C ≤ (Lm U m s a t).re := by
  have h1 := Lm_re_le_re hs (Bdd.const (C : ℂ)) ha (by simpa using h) ht
  rwa [Lm_const, Complex.ofReal_re] at h1

/-- Approximate upper bound on the real part. -/
theorem Lm_re_le (hs : 0 < s) (ha : Bdd U m a) {C : ℝ}
    (h : ∀ ε : ℝ, ε > 0 → ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, (a p j).re ≤ C + ε)
    {t : ℝ} (ht : t ∈ Icc 0 s) : (Lm U m s a t).re ≤ C := by
  have h1 := Lm_re_le_re hs ha (Bdd.const (C : ℂ)) (by simpa using h) ht
  rwa [Lm_const, Complex.ofReal_re] at h1

/-- Approximately real sequences have real limits. -/
theorem Lm_im_eq_zero (hs : 0 < s) (ha : Bdd U m a)
    (h : ∀ ε : ℝ, ε > 0 → ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, |(a p j).im| ≤ ε)
    {t : ℝ} (ht : t ∈ Icc 0 s) : (Lm U m s a t).im = 0 := by
  have h1 : |(Lm U m s a t).im| ≤ 0 := by
    refine le_of_forall_pos_le_add fun ε hε => ?_
    rw [zero_add]
    exact le_of_tendsto
      ((Complex.continuous_im.tendsto _).comp (ha.tendsto_Lm hs ht)).abs
      ((h ε hε).mono fun p hp => hp _ (idx_le hs ht.2 p))
  exact abs_nonpos_iff.mp h1

theorem Lm_im_eq_zero' (hs : 0 < s) (ha : Bdd U m a)
    (h : ∀ᶠ p in (U : Filter ι), ∀ j ≤ m p, (a p j).im = 0)
    {t : ℝ} (ht : t ∈ Icc 0 s) : (Lm U m s a t).im = 0 :=
  Lm_im_eq_zero hs ha (fun ε hε => h.mono fun p hp j hj => by
    rw [hp j hj, abs_zero]; exact hε.le) ht

/-! ### Endpoints -/

theorem Lm_zero (U : Ultrafilter ι) (m : ι → ℕ) (s : ℝ) (a : ι → ℕ → ℂ) :
    Lm U m s a 0 = limUnder (U : Filter ι) (fun p => a p 0) := by
  simp [Lm]

theorem Lm_end (hs : 0 < s) (a : ι → ℕ → ℂ) :
    Lm U m s a s = limUnder (U : Filter ι) (fun p => a p (m p)) := by
  simp only [Lm, idx_end hs]

theorem Bdd.tendsto_zero (ha : Bdd U m a) (hs : 0 < s) :
    Tendsto (fun p => a p 0) (U : Filter ι) (𝓝 (Lm U m s a 0)) := by
  simpa using ha.tendsto_Lm hs (left_mem_Icc.mpr hs.le)

theorem Bdd.tendsto_end (ha : Bdd U m a) (hs : 0 < s) :
    Tendsto (fun p => a p (m p)) (U : Filter ι) (𝓝 (Lm U m s a s)) := by
  simpa only [idx_end hs] using ha.tendsto_Lm hs (right_mem_Icc.mpr hs.le)

theorem Bdd.tendsto_end_re (ha : Bdd U m a) (hs : 0 < s) :
    Tendsto (fun p => (a p (m p)).re) (U : Filter ι) (𝓝 (Lm U m s a s).re) :=
  (Complex.continuous_re.tendsto _).comp (ha.tendsto_end hs)

theorem Lm_zero_of_tendsto {x : ℂ} (h : Tendsto (fun p => a p 0) (U : Filter ι) (𝓝 x)) :
    Lm U m s a 0 = x := by
  rw [Lm_zero]; exact h.limUnder_eq

/-! ### Lipschitz continuity of the limit -/

/-- Discrete Lipschitz estimate. -/
theorem lip_sum {x : ℕ → ℂ} {K h : ℝ} {n : ℕ} (hx : ∀ j < n, ‖x (j + 1) - x j‖ ≤ K * h)
    (j k : ℕ) (hjk : j + k ≤ n) : ‖x (j + k) - x j‖ ≤ K * (k * h) := by
  induction k with
  | zero => simp
  | succ k ih =>
    calc ‖x (j + (k + 1)) - x j‖ = ‖(x (j + k + 1) - x (j + k)) + (x (j + k) - x j)‖ := by
          rw [← add_assoc]; congr 1; ring
      _ ≤ K * h + K * (k * h) :=
          (norm_add_le _ _).trans (add_le_add (hx _ (by omega)) (ih (by omega)))
      _ = K * (((k + 1 : ℕ) : ℝ) * h) := by push_cast; ring

/-- Discrete first order Taylor estimate. -/
theorem taylor_sum {x y : ℕ → ℂ} {ε K h : ℝ} {n : ℕ} (hh : 0 ≤ h) (hK : 0 ≤ K)
    (hx : ∀ j < n, ‖x (j + 1) - x j - (h : ℂ) * y j‖ ≤ ε * h)
    (hy : ∀ j < n, ‖y (j + 1) - y j‖ ≤ K * h) (j k : ℕ) (hjk : j + k ≤ n) :
    ‖x (j + k) - x j - ((k * h : ℝ) : ℂ) * y j‖ ≤ ε * (k * h) + K * (k * h) ^ 2 := by
  induction k with
  | zero => simp
  | succ k ih =>
    have hn : ‖(h : ℂ)‖ = h := by rw [Complex.norm_real, Real.norm_of_nonneg hh]
    calc ‖x (j + (k + 1)) - x j - ((((k + 1 : ℕ) : ℝ) * h : ℝ) : ℂ) * y j‖
        = ‖(x (j + k + 1) - x (j + k) - (h : ℂ) * y (j + k))
            + (x (j + k) - x j - ((k * h : ℝ) : ℂ) * y j)
            + (h : ℂ) * (y (j + k) - y j)‖ := by
          rw [← add_assoc]; congr 1; push_cast; ring
      _ ≤ ε * h + (ε * (k * h) + K * (k * h) ^ 2) + h * (K * (k * h)) := by
          refine (norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans
            (add_le_add (hx _ (by omega)) (ih (by omega)))) ?_)
          rw [norm_mul, hn]
          exact mul_le_mul_of_nonneg_left (lip_sum hy j k (by omega)) hh
      _ = ε * (((k + 1 : ℕ) : ℝ) * h) + K * (h ^ 2 * (k * (k + 1))) := by push_cast; ring
      _ ≤ ε * (((k + 1 : ℕ) : ℝ) * h) + K * (h ^ 2 * ((k + 1) * (k + 1))) := by
          have h1 : (k : ℝ) * (k + 1) ≤ (k + 1) * (k + 1) := by nlinarith
          exact add_le_add le_rfl (mul_le_mul_of_nonneg_left
            (mul_le_mul_of_nonneg_left h1 (sq_nonneg _)) hK)
      _ = ε * (((k + 1 : ℕ) : ℝ) * h) + K * (((k + 1 : ℕ) : ℝ) * h) ^ 2 := by push_cast; ring

/-- Lipschitz bound for the limit, ordered times. -/
theorem norm_Lm_sub_le_of_le (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop)
    (ha : Bdd U m a) {K : ℝ}
    (hK : ∀ᶠ p in (U : Filter ι), ∀ j < m p, ‖a p (j + 1) - a p j‖ ≤ K * (s / m p))
    {t t' : ℝ} (ht : t ∈ Icc 0 s) (ht' : t' ∈ Icc 0 s) (htt : t ≤ t') :
    ‖Lm U m s a t' - Lm U m s a t‖ ≤ K * (t' - t) := by
  refine le_of_tendsto_of_tendsto ((ha.tendsto_Lm hs ht').sub (ha.tendsto_Lm hs ht)).norm
    (((tendsto_idx hs hm ht'.1).sub (tendsto_idx hs hm ht.1)).const_mul K) ?_
  filter_upwards [hK] with p hp
  have h1 := idx_mono (m := m) hs htt p
  have h2 := lip_sum hp _ (⌊t' * m p / s⌋₊ - ⌊t * m p / s⌋₊)
    (by rw [Nat.add_sub_cancel' h1]; exact idx_le hs ht'.2 p)
  rw [Nat.add_sub_cancel' h1, Nat.cast_sub h1, sub_mul] at h2
  exact h2

/-- Lipschitz bound for the limit. -/
theorem norm_Lm_sub_le (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop)
    (ha : Bdd U m a) {K : ℝ}
    (hK : ∀ᶠ p in (U : Filter ι), ∀ j < m p, ‖a p (j + 1) - a p j‖ ≤ K * (s / m p))
    {t t' : ℝ} (ht : t ∈ Icc 0 s) (ht' : t' ∈ Icc 0 s) :
    ‖Lm U m s a t' - Lm U m s a t‖ ≤ K * |t' - t| := by
  rcases le_total t t' with h | h
  · rw [abs_of_nonneg (sub_nonneg.mpr h)]
    exact norm_Lm_sub_le_of_le hs hm ha hK ht ht' h
  · rw [abs_of_nonpos (sub_nonpos.mpr h), neg_sub, norm_sub_rev]
    exact norm_Lm_sub_le_of_le hs hm ha hK ht' ht h

/-- Limits of nice sequences are Lipschitz. -/
theorem Nice.lipschitz (ha : Nice U m s a) (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ t ∈ Icc 0 s, ∀ t' ∈ Icc 0 s,
      ‖Lm U m s a t' - Lm U m s a t‖ ≤ C * |t' - t| := by
  obtain ⟨C, hC0, hC⟩ := ha.exists_nonneg
  exact ⟨C, hC0, fun t ht t' ht' =>
    norm_Lm_sub_le hs hm ha.bdd (hC.mono fun p hp => hp.2) ht ht'⟩

theorem Nice.continuousOn_Lm (ha : Nice U m s a) (hs : 0 < s)
    (hm : Tendsto m (U : Filter ι) atTop) : ContinuousOn (Lm U m s a) (Icc 0 s) := by
  obtain ⟨C, hC0, hC⟩ := ha.lipschitz hs hm
  refine (LipschitzOnWith.of_dist_le_mul (K := ⟨C, hC0⟩) fun x hx y hy => ?_).continuousOn
  rw [dist_eq_norm, Real.dist_eq]
  exact hC y hy x hx

/-! ### The limit of a discrete evolution is differentiable -/

/-- Taylor estimate for the limit, forward in time. -/
theorem norm_Lm_taylor_right (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop)
    (ha : Bdd U m a) (hb : Bdd U m b) {K : ℝ} (hK0 : 0 ≤ K)
    (hK : ∀ᶠ p in (U : Filter ι), ∀ j < m p, ‖b p (j + 1) - b p j‖ ≤ K * (s / m p))
    (h : Der U m s a b) {t t' : ℝ} (ht : t ∈ Icc 0 s) (ht' : t' ∈ Icc 0 s) (htt : t ≤ t') :
    ‖Lm U m s a t' - Lm U m s a t - ((t' - t : ℝ) : ℂ) * Lm U m s b t‖ ≤ K * (t' - t) ^ 2 := by
  have hτ := (tendsto_idx (U := U) hs hm ht'.1).sub (tendsto_idx hs hm ht.1)
  have hd : 0 ≤ t' - t := sub_nonneg.mpr htt
  have key : ∀ ε : ℝ, ε > 0 →
      ‖Lm U m s a t' - Lm U m s a t - ((t' - t : ℝ) : ℂ) * Lm U m s b t‖
        ≤ ε * (t' - t) + K * (t' - t) ^ 2 := by
    intro ε hε
    refine le_of_tendsto_of_tendsto
      (((ha.tendsto_Lm hs ht').sub (ha.tendsto_Lm hs ht)).sub
        (((Complex.continuous_ofReal.tendsto _).comp hτ).mul (hb.tendsto_Lm hs ht))).norm
      ((hτ.const_mul ε).add ((hτ.pow 2).const_mul K)) ?_
    filter_upwards [hK, h ε hε] with p h1 h2
    have h3 := idx_mono (m := m) hs htt p
    have h4 := taylor_sum (step_nonneg hs p) hK0 h2 h1 _ (⌊t' * m p / s⌋₊ - ⌊t * m p / s⌋₊)
      (by rw [Nat.add_sub_cancel' h3]; exact idx_le hs ht'.2 p)
    rw [Nat.add_sub_cancel' h3, Nat.cast_sub h3, sub_mul] at h4
    exact h4
  refine le_of_forall_pos_le_add fun ε hε => ?_
  have hK1 : 0 < t' - t + 1 := by linarith
  have h1 := key (ε / (t' - t + 1)) (div_pos hε hK1)
  have h2 : ε / (t' - t + 1) * (t' - t) ≤ ε := by
    rw [div_mul_eq_mul_div, div_le_iff₀ hK1]
    exact mul_le_mul_of_nonneg_left (by linarith) hε.le
  linarith

/-- Taylor estimate for the limit. -/
theorem norm_Lm_taylor (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop)
    (ha : Bdd U m a) (hb : Bdd U m b) {K : ℝ} (hK0 : 0 ≤ K)
    (hK : ∀ᶠ p in (U : Filter ι), ∀ j < m p, ‖b p (j + 1) - b p j‖ ≤ K * (s / m p))
    (h : Der U m s a b) {t t' : ℝ} (ht : t ∈ Icc 0 s) (ht' : t' ∈ Icc 0 s) :
    ‖Lm U m s a t' - Lm U m s a t - ((t' - t : ℝ) : ℂ) * Lm U m s b t‖
      ≤ 2 * K * (t' - t) ^ 2 := by
  have hsq : 0 ≤ K * (t' - t) ^ 2 := mul_nonneg hK0 (sq_nonneg _)
  rcases le_total t t' with htt | htt
  · refine (norm_Lm_taylor_right hs hm ha hb hK0 hK h ht ht' htt).trans ?_
    linarith
  · have h1 := norm_Lm_taylor_right hs hm ha hb hK0 hK h ht' ht htt
    have h2 := norm_Lm_sub_le_of_le hs hm hb hK ht' ht htt
    have hd : 0 ≤ t - t' := sub_nonneg.mpr htt
    calc ‖Lm U m s a t' - Lm U m s a t - ((t' - t : ℝ) : ℂ) * Lm U m s b t‖
        = ‖-(Lm U m s a t - Lm U m s a t' - ((t - t' : ℝ) : ℂ) * Lm U m s b t')
            + ((t - t' : ℝ) : ℂ) * (Lm U m s b t - Lm U m s b t')‖ := by
          congr 1; push_cast; ring
      _ ≤ K * (t - t') ^ 2 + (t - t') * (K * (t - t')) := by
          refine (norm_add_le _ _).trans (add_le_add (by rwa [norm_neg]) ?_)
          rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg hd]
          exact mul_le_mul_of_nonneg_left h2 hd
      _ = 2 * K * (t' - t) ^ 2 := by ring

/-- A quadratic error estimate gives differentiability. -/
theorem hasDerivWithinAt_of_quadratic {f : ℝ → ℂ} {f' : ℂ} {S : Set ℝ} {t K : ℝ}
    (h : ∀ t' ∈ S, ‖f t' - f t - ((t' - t : ℝ) : ℂ) * f'‖ ≤ K * (t' - t) ^ 2) :
    HasDerivWithinAt f f' S t := by
  rw [hasDerivWithinAt_iff_isLittleO, Asymptotics.isLittleO_iff]
  intro c hc
  have h1 : Tendsto (fun t' : ℝ => |K| * |t' - t|) (𝓝[S] t) (𝓝 0) := by
    have h2 : Continuous fun t' : ℝ => |K| * |t' - t| := by fun_prop
    have h3 := h2.tendsto t
    simp only [sub_self, abs_zero, mul_zero] at h3
    exact h3.mono_left nhdsWithin_le_nhds
  filter_upwards [self_mem_nhdsWithin, h1.eventually_le_const hc] with t' h2 h3
  rw [Complex.real_smul, Real.norm_eq_abs]
  calc ‖f t' - f t - ((t' - t : ℝ) : ℂ) * f'‖ ≤ K * (t' - t) ^ 2 := h t' h2
    _ ≤ |K| * (t' - t) ^ 2 := mul_le_mul_of_nonneg_right (le_abs_self K) (sq_nonneg _)
    _ = |K| * |t' - t| * |t' - t| := by rw [mul_assoc, ← sq, sq_abs]
    _ ≤ c * |t' - t| := mul_le_mul_of_nonneg_right h3 (abs_nonneg _)

/-- MAIN: if `b` is the discrete derivative of `a`, then `Lm b` is the derivative of `Lm a`. -/
theorem hasDerivWithinAt_Lm (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop)
    (ha : Nice U m s a) (hb : Nice U m s b) (h : Der U m s a b) :
    ∀ t ∈ Icc 0 s, HasDerivWithinAt (Lm U m s a) (Lm U m s b t) (Icc 0 s) t := by
  intro t ht
  obtain ⟨K, hK0, hK⟩ := hb.exists_nonneg
  exact hasDerivWithinAt_of_quadratic fun t' ht' =>
    norm_Lm_taylor hs hm ha.bdd hb.bdd hK0 (hK.mono fun p hp => hp.2) h ht ht'

/-- The main theorem with the weakest hypotheses: `a` only needs to be bounded. -/
theorem hasDerivWithinAt_Lm' (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop)
    (ha : Bdd U m a) (hb : Nice U m s b) (h : Der U m s a b) :
    ∀ t ∈ Icc 0 s, HasDerivWithinAt (Lm U m s a) (Lm U m s b t) (Icc 0 s) t :=
  hasDerivWithinAt_Lm hs hm (Nice.of_der' hs ha hb.bdd h) hb h

/-- Flow equation: if the discrete derivative is a continuous function `F` of a family of bounded
sequences, then the derivative of the limit is `F` of the limits. -/
theorem hasDerivWithinAt_Lm_comp (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop) {κ : Type*}
    {f : κ → ι → ℕ → ℂ} (hf : ∀ k, Bdd U m (f k)) {F : (κ → ℂ) → ℂ} (hF : Continuous F)
    (ha : Bdd U m a) (hb : Nice U m s fun p j => F fun k => f k p j)
    (h : Der U m s a fun p j => F fun k => f k p j) :
    ∀ t ∈ Icc 0 s,
      HasDerivWithinAt (Lm U m s a) (F fun k => Lm U m s (f k) t) (Icc 0 s) t := by
  intro t ht
  rw [← Lm_comp hs hf hF ht]
  exact hasDerivWithinAt_Lm' hs hm ha hb h t ht

/-- Real part of the main theorem. -/
theorem hasDerivWithinAt_Lm_re (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop)
    (ha : Nice U m s a) (hb : Nice U m s b) (h : Der U m s a b) :
    ∀ t ∈ Icc 0 s, HasDerivWithinAt (fun x => (Lm U m s a x).re) (Lm U m s b t).re
      (Icc 0 s) t := fun t ht =>
  Complex.reCLM.hasFDerivAt.comp_hasDerivWithinAt t (hasDerivWithinAt_Lm hs hm ha hb h t ht)

/-- Integral form of the main theorem. -/
theorem integral_Lm (hs : 0 < s) (hm : Tendsto m (U : Filter ι) atTop)
    (ha : Nice U m s a) (hb : Nice U m s b) (h : Der U m s a b) {t : ℝ} (ht : t ∈ Icc 0 s) :
    ∫ x in (0 : ℝ)..t, Lm U m s b x = Lm U m s a t - Lm U m s a 0 := by
  have hsub : Icc 0 t ⊆ Icc 0 s := Icc_subset_Icc_right ht.2
  refine intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le ht.1
    ((ha.continuousOn_Lm hs hm).mono hsub) (fun x hx => ?_)
    (((hb.continuousOn_Lm hs hm).mono hsub).intervalIntegrable_of_Icc ht.1)
  exact (hasDerivWithinAt_Lm hs hm ha hb h x (hsub (Ioo_subset_Icc_self hx))).hasDerivAt
    (Icc_mem_nhds hx.1 (hx.2.trans_le ht.2))

/-- The discrete primitive of `b` has discrete derivative `b`. -/
theorem Der.of_sum (hs : 0 < s) (b : ι → ℕ → ℂ) :
    Der U m s (fun p j => ∑ i ∈ Finset.range j, ((s / m p : ℝ) : ℂ) * b p i) b := by
  intro ε hε
  refine Eventually.of_forall fun p j _ => ?_
  dsimp only
  rw [Finset.sum_range_succ, add_sub_cancel_left, sub_self, norm_zero]
  exact mul_nonneg hε.le (step_nonneg hs p)

/-- Riemann sums of a nice sequence converge to the integral of its limit. -/
theorem Nice.tendsto_riemann (hb : Nice U m s b) (hs : 0 < s)
    (hm : Tendsto m (U : Filter ι) atTop) :
    Tendsto (fun p => ∑ i ∈ Finset.range (m p), ((s / m p : ℝ) : ℂ) * b p i) (U : Filter ι)
      (𝓝 (∫ x in (0 : ℝ)..s, Lm U m s b x)) := by
  obtain ⟨B, hB0, hB⟩ := hb.bdd.exists_nonneg
  have hA : Bdd U m (fun p j => ∑ i ∈ Finset.range j, ((s / m p : ℝ) : ℂ) * b p i) := by
    refine ⟨s * B, ?_⟩
    filter_upwards [hB] with p h1 j hj
    have hh : 0 ≤ s / m p := step_nonneg hs p
    have h2 : (j : ℝ) * (s / m p) ≤ s := by
      rcases Nat.eq_zero_or_pos (m p) with h0 | h0
      · simp [h0, hs.le]
      · have h0' : (0 : ℝ) < m p := Nat.cast_pos.mpr h0
        have hj' : (j : ℝ) ≤ m p := Nat.cast_le.mpr hj
        rw [mul_div_assoc', div_le_iff₀ h0', mul_comm]
        exact mul_le_mul_of_nonneg_left hj' hs.le
    calc ‖∑ i ∈ Finset.range j, ((s / m p : ℝ) : ℂ) * b p i‖
        ≤ ∑ _i ∈ Finset.range j, (s / m p) * B := by
          refine norm_sum_le_of_le _ fun i hi => ?_
          rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg hh]
          exact mul_le_mul_of_nonneg_left
            (h1 i ((Finset.mem_range.mp hi).le.trans hj)) hh
      _ = (j : ℝ) * (s / m p) * B := by
          rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul, mul_assoc]
      _ ≤ s * B := mul_le_mul_of_nonneg_right h2 hB0
  have hD := Der.of_sum (U := U) (m := m) hs b
  have h1 := integral_Lm hs hm (Nice.of_der' hs hA hb.bdd hD) hb hD (right_mem_Icc.mpr hs.le)
  have h2 : Lm U m s (fun p j => ∑ i ∈ Finset.range j, ((s / m p : ℝ) : ℂ) * b p i) 0 = 0 :=
    Lm_zero_of_tendsto (by simp)
  rw [h2, sub_zero] at h1
  rw [h1]
  exact hA.tendsto_end hs

end seq

/-! ## Uniqueness for families of differential inequalities -/

section gronwall

/-- The iterated bound in the Gronwall argument. -/
private theorem family_gronwall_iter {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {I : Type*} {s C B : ℝ} {δ D : I → ℝ → E}
    (h0 : ∀ i, δ i 0 = 0) (hB : ∀ i, ∀ t ∈ Icc 0 s, ‖δ i t‖ ≤ B)
    (hd : ∀ i, ∀ t ∈ Icc 0 s, HasDerivWithinAt (δ i) (D i t) (Icc 0 s) t)
    (hD : ∀ t ∈ Icc 0 s, ∀ b : ℝ, (∀ i, ‖δ i t‖ ≤ b) → ∀ i, ‖D i t‖ ≤ C * b) (k : ℕ) :
    ∀ i, ∀ t ∈ Icc 0 s, ‖δ i t‖ ≤ B * ((C * t) ^ k / k.factorial) := by
  induction k with
  | zero => intro i t ht; simpa using hB i t ht
  | succ k ih =>
    intro i t ht
    have hder : ∀ x : ℝ, HasDerivAt (fun x : ℝ => B * ((C * x) ^ (k + 1) / (k + 1).factorial))
        (C * (B * ((C * x) ^ k / k.factorial))) x := by
      intro x
      have h1 : HasDerivAt (fun x : ℝ => C * x) C x := by
        simpa using (hasDerivAt_id x).const_mul C
      have h2 := ((h1.pow (k + 1)).div_const ((k + 1).factorial : ℝ)).const_mul B
      refine h2.congr_deriv ?_
      have hk : (k.factorial : ℝ) ≠ 0 := by exact_mod_cast k.factorial_ne_zero
      have hk1 : ((k : ℝ) + 1) ≠ 0 := by positivity
      rw [Nat.factorial_succ]
      push_cast
      field_simp
    refine image_norm_le_of_norm_deriv_right_le_deriv_boundary (a := 0) (b := s)
      (f := δ i) (f' := D i) (fun x hx => (hd i x hx).continuousWithinAt) (fun x hx => ?_) ?_ hder
      (fun x hx => ?_) ht
    · exact (hd i x (Ico_subset_Icc_self hx)).mono_of_mem_nhdsWithin
        (Icc_mem_nhdsGE_of_mem hx)
    · rw [h0 i]; simp
    · exact hD x (Ico_subset_Icc_self hx) _ (fun i => ih i x (Ico_subset_Icc_self hx)) i

/-- Uniqueness lemma for families of functions with values in a real normed space. -/
theorem family_gronwall_normed {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {I : Type*} {s C B : ℝ} {δ D : I → ℝ → E}
    (h0 : ∀ i, δ i 0 = 0) (hB : ∀ i, ∀ t ∈ Icc 0 s, ‖δ i t‖ ≤ B)
    (hd : ∀ i, ∀ t ∈ Icc 0 s, HasDerivWithinAt (δ i) (D i t) (Icc 0 s) t)
    (hD : ∀ t ∈ Icc 0 s, ∀ b : ℝ, (∀ i, ‖δ i t‖ ≤ b) → ∀ i, ‖D i t‖ ≤ C * b) :
    ∀ i, ∀ t ∈ Icc 0 s, δ i t = 0 := by
  intro i t ht
  have h1 := family_gronwall_iter h0 hB hd hD
  have h2 : Tendsto (fun k : ℕ => B * ((C * t) ^ k / k.factorial)) atTop (𝓝 (B * 0)) :=
    (FloorSemiring.tendsto_pow_div_factorial_atTop (C * t)).const_mul B
  rw [mul_zero] at h2
  have h3 : ‖δ i t‖ ≤ 0 := ge_of_tendsto' h2 fun k => h1 k i t ht
  exact norm_le_zero_iff.mp h3

/-- Uniqueness lemma (iterated Gronwall for a family), complex valued. -/
theorem family_gronwall {I : Type*} {s C B : ℝ} (hs : 0 ≤ s) (hC : 0 ≤ C) {δ D : I → ℝ → ℂ}
    (h0 : ∀ i, δ i 0 = 0) (hB : ∀ i, ∀ t ∈ Set.Icc 0 s, ‖δ i t‖ ≤ B)
    (hd : ∀ i, ∀ t ∈ Set.Icc 0 s, HasDerivWithinAt (δ i) (D i t) (Set.Icc 0 s) t)
    (hD : ∀ t ∈ Set.Icc 0 s, ∀ b : ℝ, (∀ i, ‖δ i t‖ ≤ b) → ∀ i, ‖D i t‖ ≤ C * b) :
    ∀ i, ∀ t ∈ Set.Icc 0 s, δ i t = 0 := by
  have _ := hs
  have _ := hC
  exact family_gronwall_normed h0 hB hd hD

/-- Uniqueness lemma (iterated Gronwall for a family), real valued. -/
theorem family_gronwall_real {I : Type*} {s C B : ℝ} (hs : 0 ≤ s) (hC : 0 ≤ C)
    {δ D : I → ℝ → ℝ}
    (h0 : ∀ i, δ i 0 = 0) (hB : ∀ i, ∀ t ∈ Set.Icc 0 s, |δ i t| ≤ B)
    (hd : ∀ i, ∀ t ∈ Set.Icc 0 s, HasDerivWithinAt (δ i) (D i t) (Set.Icc 0 s) t)
    (hD : ∀ t ∈ Set.Icc 0 s, ∀ b : ℝ, (∀ i, |δ i t| ≤ b) → ∀ i, |D i t| ≤ C * b) :
    ∀ i, ∀ t ∈ Set.Icc 0 s, δ i t = 0 := by
  have _ := hs
  have _ := hC
  exact family_gronwall_normed h0 hB hd hD

/-- Two-stage discrete Gronwall inequality. -/
theorem two_stage_gronwall {b : ℕ → ℝ} {C E h : ℝ} {n : ℕ} (hb0 : 0 ≤ b 0) (hC : 0 ≤ C)
    (hE : 0 ≤ E) (hh : 0 ≤ h) (hb : ∀ j < n, b (j + 1) ≤ b j * (1 + C * h) + E * h) :
    ∀ j ≤ n, b j ≤ (b 0 + E * (j * h)) * Real.exp (C * (j * h)) := by
  intro j
  induction j with
  | zero => intro _; simp
  | succ j ih =>
    intro hj
    have h1 := hb j hj
    have h2 := ih (Nat.le_of_succ_le hj)
    have hCh : 0 ≤ C * h := mul_nonneg hC hh
    have hpos : 0 ≤ b 0 + E * (j * h) := by positivity
    have e1 : 1 + C * h ≤ Real.exp (C * h) := by
      have := Real.add_one_le_exp (C * h); linarith
    have e2 : Real.exp (C * (((j + 1 : ℕ) : ℝ) * h))
        = Real.exp (C * (j * h)) * Real.exp (C * h) := by
      rw [← Real.exp_add]; congr 1; push_cast; ring
    have e3 : 1 ≤ Real.exp (C * (((j + 1 : ℕ) : ℝ) * h)) := Real.one_le_exp (by positivity)
    calc b (j + 1) ≤ b j * (1 + C * h) + E * h := h1
      _ ≤ (b 0 + E * (j * h)) * Real.exp (C * (j * h)) * Real.exp (C * h)
          + E * h * Real.exp (C * (((j + 1 : ℕ) : ℝ) * h)) := by
          refine add_le_add ?_ (le_mul_of_one_le_right (mul_nonneg hE hh) e3)
          exact mul_le_mul h2 e1 (by linarith) (mul_nonneg hpos (Real.exp_nonneg _))
      _ = _ := by rw [e2]; push_cast; ring

/-- Two-stage discrete Gronwall inequality with a bound that is uniform in the time index. -/
theorem two_stage_gronwall' {b : ℕ → ℝ} {C E h s : ℝ} {n : ℕ} (hb0 : 0 ≤ b 0) (hC : 0 ≤ C)
    (hE : 0 ≤ E) (hh : 0 ≤ h) (hs : n * h ≤ s)
    (hb : ∀ j < n, b (j + 1) ≤ b j * (1 + C * h) + E * h) :
    ∀ j ≤ n, b j ≤ (b 0 + E * s) * Real.exp (C * s) := by
  intro j hj
  have h1 : (j : ℝ) * h ≤ s :=
    (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hj) hh).trans hs
  have h0 : 0 ≤ (j : ℝ) * h := mul_nonneg (Nat.cast_nonneg _) hh
  refine (two_stage_gronwall hb0 hC hE hh hb j hj).trans ?_
  exact mul_le_mul (add_le_add le_rfl (mul_le_mul_of_nonneg_left h1 hE))
    (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left h1 hC)) (Real.exp_nonneg _)
    (add_nonneg hb0 (mul_nonneg hE (h0.trans h1)))

end gronwall

/-! ## Iterated limits and ultrafilters -/

section filters

/-- Iterated eventually is eventually along the curried filter. -/
theorem eventually_iter_iff {P : ℕ × ℕ → Prop} :
    (∀ᶠ N in atTop, ∀ᶠ n in atTop, P (N, n)) ↔
      ∀ᶠ p in (atTop : Filter ℕ).curry (atTop : Filter ℕ), P p :=
  Iff.rfl

theorem eventually_of_iter {U : Ultrafilter (ℕ × ℕ)}
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry (atTop : Filter ℕ)) {P : ℕ × ℕ → Prop}
    (h : ∀ᶠ N in atTop, ∀ᶠ n in atTop, P (N, n)) : ∀ᶠ p in (U : Filter (ℕ × ℕ)), P p :=
  hU (eventually_iter_iff.mp h)

theorem tendsto_fst_curry :
    Tendsto Prod.fst ((atTop : Filter ℕ).curry (atTop : Filter ℕ)) atTop :=
  tendsto_atTop.mpr fun a => eventually_iter_iff.mp <|
    (eventually_ge_atTop a).mono fun _ hN => Eventually.of_forall fun _ => hN

theorem tendsto_snd_curry :
    Tendsto Prod.snd ((atTop : Filter ℕ).curry (atTop : Filter ℕ)) atTop :=
  tendsto_atTop.mpr fun a => eventually_iter_iff.mp <|
    Eventually.of_forall fun _ => eventually_ge_atTop a

theorem tendsto_fst_of_le {U : Ultrafilter (ℕ × ℕ)}
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry (atTop : Filter ℕ)) :
    Tendsto Prod.fst (U : Filter (ℕ × ℕ)) atTop :=
  tendsto_fst_curry.mono_left hU

theorem tendsto_snd_of_le {U : Ultrafilter (ℕ × ℕ)}
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry (atTop : Filter ℕ)) :
    Tendsto Prod.snd (U : Filter (ℕ × ℕ)) atTop :=
  tendsto_snd_curry.mono_left hU

/-- A property that holds along every ultrafilter below the curried filter holds iteratively. -/
theorem eventually_iter_of_ultrafilter {P : ℕ × ℕ → Prop}
    (h : ∀ U : Ultrafilter (ℕ × ℕ),
      (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry (atTop : Filter ℕ) →
        ∀ᶠ p in (U : Filter (ℕ × ℕ)), P p) :
    ∀ᶠ N in atTop, ∀ᶠ n in atTop, P (N, n) :=
  eventually_iter_iff.mpr (mem_iff_ultrafilter.mpr h)

theorem tendsto_curry_of_ultrafilter {f : ℕ × ℕ → ℝ} {L : ℝ}
    (h : ∀ U : Ultrafilter (ℕ × ℕ),
      (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry (atTop : Filter ℕ) →
        Tendsto f (U : Filter (ℕ × ℕ)) (𝓝 L)) :
    Tendsto f ((atTop : Filter ℕ).curry (atTop : Filter ℕ)) (𝓝 L) :=
  (tendsto_iff_ultrafilter f _ _).mpr h

/-- Existence criterion for iterated limits. -/
theorem iter_lim_of_ultrafilter {f : ℕ × ℕ → ℝ} {L : ℝ}
    (h : ∀ U : Ultrafilter (ℕ × ℕ),
      (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry (atTop : Filter ℕ) →
        Tendsto f (U : Filter (ℕ × ℕ)) (𝓝 L)) :
    ∀ ε > 0, ∀ᶠ N in atTop, ∀ᶠ n in atTop, |f (N, n) - L| ≤ ε := by
  intro ε hε
  refine (eventually_iter_iff (P := fun p => |f p - L| ≤ ε)).mpr ?_
  filter_upwards [(tendsto_curry_of_ultrafilter h).eventually (Metric.closedBall_mem_nhds L hε)]
    with p hp
  rwa [Real.dist_eq] at hp

instance curry_neBot : NeBot ((atTop : Filter ℕ).curry (atTop : Filter ℕ)) :=
  ⟨fun h => by
    have h1 : ∀ᶠ N in (atTop : Filter ℕ), ∀ᶠ n in (atTop : Filter ℕ), False :=
      (eventually_iter_iff (P := fun _ => False)).mpr (eventually_false_iff_eq_bot.mpr h)
    obtain ⟨_, hN⟩ := h1.exists
    exact hN.exists.elim fun _ h => h⟩

theorem exists_ultrafilter_le_curry :
    ∃ U : Ultrafilter (ℕ × ℕ),
      (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry (atTop : Filter ℕ) :=
  ⟨Ultrafilter.of _, Ultrafilter.of_le _⟩

/-- Existence of an iterated limit: it is enough that the limits along all ultrafilters below the
curried filter exist and agree. -/
theorem exists_iter_lim_of_ultrafilter {f : ℕ × ℕ → ℝ}
    (h : ∀ U : Ultrafilter (ℕ × ℕ),
      (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry (atTop : Filter ℕ) →
        ∃ x, Tendsto f (U : Filter (ℕ × ℕ)) (𝓝 x))
    (huniq : ∀ U V : Ultrafilter (ℕ × ℕ),
      (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry (atTop : Filter ℕ) →
      (V : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry (atTop : Filter ℕ) →
        ∀ x y, Tendsto f (U : Filter (ℕ × ℕ)) (𝓝 x) →
          Tendsto f (V : Filter (ℕ × ℕ)) (𝓝 y) → x = y) :
    ∃ L : ℝ, ∀ ε > 0, ∀ᶠ N in atTop, ∀ᶠ n in atTop, |f (N, n) - L| ≤ ε := by
  obtain ⟨V, hV⟩ := exists_ultrafilter_le_curry
  obtain ⟨L, hL⟩ := h V hV
  refine ⟨L, iter_lim_of_ultrafilter fun U hU => ?_⟩
  obtain ⟨x, hx⟩ := h U hU
  rwa [huniq U V hU hV x L hx hL] at hx

/-- An iterated limit is a limit along the curried filter. -/
theorem tendsto_curry_of_iter {X : Type*} [PseudoMetricSpace X] {f : ℕ × ℕ → X} {g : ℕ → X}
    {L : X} (h1 : ∀ᶠ N in atTop, Tendsto (fun n => f (N, n)) atTop (𝓝 (g N)))
    (h2 : Tendsto g atTop (𝓝 L)) :
    Tendsto f ((atTop : Filter ℕ).curry (atTop : Filter ℕ)) (𝓝 L) := by
  rw [Metric.tendsto_nhds]
  intro ε hε
  refine (eventually_iter_iff (P := fun p => dist (f p) L < ε)).mp ?_
  filter_upwards [h1, Metric.tendsto_nhds.mp h2 (ε / 2) (half_pos hε)] with N h3 h4
  filter_upwards [Metric.tendsto_nhds.mp h3 (ε / 2) (half_pos hε)] with n h5
  calc dist (f (N, n)) L ≤ dist (f (N, n)) (g N) + dist (g N) L := dist_triangle _ _ _
    _ < ε / 2 + ε / 2 := add_lt_add h5 h4
    _ = ε := by ring

end filters

end UL

end ModUltraLim

section ModFlow

/-!
# The matrix `Qm M` along a wire

`Qm M = 1 - 2 (1 + M Mᴴ)⁻¹` is a self-adjoint contraction, it is odd when `M` conserves the flux
form, and its square gives the conductance. Along `τ ↦ exp (τ X) M` it solves the closed equation
`Q' = Vf Q X`, with a Taylor expansion whose remainder is `O(τ³ ‖X‖³)`, uniformly in the size.
All norms are operator norms.
-/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped ComplexOrder Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

/-! ### The flux form and its group -/

theorem flow_flux_sq (N : ℕ) : fluxForm N * fluxForm N = 1 := by
  simp [fluxForm, fromBlocks_multiply]

theorem flow_flux_herm (N : ℕ) : (fluxForm N)ᴴ = fluxForm N := by
  simp [fluxForm, fromBlocks_conjTranspose]

theorem flow_swap_sq (N : ℕ) : swapM N * swapM N = 1 := by
  simp [swapM, fromBlocks_multiply]

theorem flow_swap_herm (N : ℕ) : (swapM N)ᴴ = swapM N := by
  simp [swapM, fromBlocks_conjTranspose]

theorem Conserving.conjTranspose {X : TransferMatrix N} (h : Conserving X) :
    Xᴴ = -(fluxForm N * X * fluxForm N) := by
  have h1 : Xᴴ * fluxForm N = -(fluxForm N * X) := eq_neg_of_add_eq_zero_left h
  calc Xᴴ = Xᴴ * fluxForm N * fluxForm N := by
        rw [Matrix.mul_assoc, flow_flux_sq, Matrix.mul_one]
    _ = _ := by rw [h1, Matrix.neg_mul]

theorem Conserving.smul {X : TransferMatrix N} (h : Conserving X) (τ : ℝ) :
    Conserving (τ • X) := by
  unfold Conserving at *
  rw [conjTranspose_smul, star_trivial, Matrix.smul_mul, Matrix.mul_smul, ← smul_add, h,
    smul_zero]

theorem PseudoUnitary.one : PseudoUnitary (1 : TransferMatrix N) := by
  simp [PseudoUnitary]

theorem PseudoUnitary.mul {A B : TransferMatrix N} (hA : PseudoUnitary A)
    (hB : PseudoUnitary B) : PseudoUnitary (A * B) := by
  unfold PseudoUnitary at *
  calc (A * B)ᴴ * fluxForm N * (A * B) = Bᴴ * (Aᴴ * fluxForm N * A) * B := by
        rw [conjTranspose_mul]; simp only [Matrix.mul_assoc]
    _ = fluxForm N := by rw [hA, hB]

theorem exp_pseudoUnitary {X : TransferMatrix N} (h : Conserving X) :
    PseudoUnitary (NormedSpace.exp X) := by
  have hJ := flow_flux_sq N
  have hinv : (fluxForm N)⁻¹ = fluxForm N := inv_eq_right_inv hJ
  have hunit : IsUnit (fluxForm N) := IsUnit.of_mul_eq_one _ hJ
  have hX : Xᴴ = fluxForm N * (-X) * (fluxForm N)⁻¹ := by
    rw [h.conjTranspose, hinv, Matrix.mul_neg, Matrix.neg_mul]
  have hdet : IsUnit (NormedSpace.exp X).det :=
    (Matrix.isUnit_iff_isUnit_det _).mp (Matrix.isUnit_exp X)
  unfold PseudoUnitary
  rw [← Matrix.exp_conjTranspose, hX, Matrix.exp_conj _ _ hunit, hinv, Matrix.exp_neg]
  calc _ = fluxForm N * (NormedSpace.exp X)⁻¹ * (fluxForm N * fluxForm N)
          * NormedSpace.exp X := by simp only [Matrix.mul_assoc]
    _ = fluxForm N := by
        rw [hJ, Matrix.mul_one, Matrix.mul_assoc, nonsing_inv_mul _ hdet, Matrix.mul_one]

theorem exp_smul_pseudoUnitary {X : TransferMatrix N} (h : Conserving X) (τ : ℝ) :
    PseudoUnitary (NormedSpace.exp (τ • X)) :=
  exp_pseudoUnitary (h.smul τ)

theorem wire_pseudoUnitary {X : Noise N → TransferMatrix N} (hX : ∀ ξ, Conserving (X ξ))
    (τ : ℝ) : ∀ (n : ℕ) (ω : Fin n → Noise N), PseudoUnitary (wire X τ n ω)
  | 0, _ => PseudoUnitary.one
  | n + 1, _ =>
      PseudoUnitary.mul (exp_smul_pseudoUnitary (hX _) τ) (wire_pseudoUnitary hX τ n _)

/-- The adjoint of a matrix that conserves the flux form conserves it as well. -/
theorem PseudoUnitary.mul_flux_mul {M : TransferMatrix N} (h : PseudoUnitary M) :
    M * fluxForm N * Mᴴ = fluxForm N := by
  have hJ := flow_flux_sq N
  have h1 : (fluxForm N * Mᴴ * fluxForm N) * M = 1 := by
    calc _ = fluxForm N * (Mᴴ * fluxForm N * M) := by simp only [Matrix.mul_assoc]
      _ = 1 := by rw [h, hJ]
  have h2 : M * (fluxForm N * Mᴴ * fluxForm N) = 1 := mul_eq_one_comm.mp h1
  calc _ = M * (fluxForm N * Mᴴ * fluxForm N) * fluxForm N := by
        simp only [Matrix.mul_assoc, hJ, Matrix.mul_one]
    _ = fluxForm N := by rw [h2, Matrix.one_mul]

/-! ### The inverse of `1 + M Mᴴ` -/

theorem flow_posDef (M : TransferMatrix N) : (1 + M * Mᴴ).PosDef :=
  PosDef.one.add_posSemidef (posSemidef_self_mul_conjTranspose M)

theorem flow_isUnit_det (M : TransferMatrix N) : IsUnit (1 + M * Mᴴ).det :=
  (Matrix.isUnit_iff_isUnit_det _).mp (flow_posDef M).isUnit

theorem flow_mul_inv (M : TransferMatrix N) : (1 + M * Mᴴ) * (1 + M * Mᴴ)⁻¹ = 1 :=
  mul_nonsing_inv _ (flow_isUnit_det M)

theorem flow_inv_mul (M : TransferMatrix N) : (1 + M * Mᴴ)⁻¹ * (1 + M * Mᴴ) = 1 :=
  nonsing_inv_mul _ (flow_isUnit_det M)

theorem flow_inv_herm (M : TransferMatrix N) : ((1 + M * Mᴴ)⁻¹)ᴴ = (1 + M * Mᴴ)⁻¹ :=
  (flow_posDef M).inv.isHermitian.eq

/-- `H (1 + H)⁻¹ = 1 - (1 + H)⁻¹` for `H = M Mᴴ`. -/
theorem flow_gram_mul_inv (M : TransferMatrix N) :
    M * Mᴴ * (1 + M * Mᴴ)⁻¹ = 1 - (1 + M * Mᴴ)⁻¹ := by
  have h := flow_mul_inv M
  rw [Matrix.add_mul, Matrix.one_mul] at h
  exact eq_sub_of_add_eq' h

/-- `(1 + H)⁻¹ H = 1 - (1 + H)⁻¹` for `H = M Mᴴ`. -/
theorem flow_inv_mul_gram (M : TransferMatrix N) :
    (1 + M * Mᴴ)⁻¹ * (M * Mᴴ) = 1 - (1 + M * Mᴴ)⁻¹ := by
  have h := flow_inv_mul M
  rw [Matrix.mul_add, Matrix.mul_one] at h
  exact eq_sub_of_add_eq' h

/-! ### `Qm M` is a self-adjoint odd contraction -/

theorem Qm_conjTranspose (M : TransferMatrix N) : (Qm M)ᴴ = Qm M := by
  unfold Qm
  rw [conjTranspose_sub, conjTranspose_one, conjTranspose_smul, flow_inv_herm]
  simp

theorem one_sub_Qm (M : TransferMatrix N) : 1 - Qm M = (2 : ℂ) • (1 + M * Mᴴ)⁻¹ := by
  unfold Qm; abel

theorem one_add_Qm (M : TransferMatrix N) :
    1 + Qm M = (2 : ℂ) • (M * Mᴴ * (1 + M * Mᴴ)⁻¹) := by
  rw [flow_gram_mul_inv]; unfold Qm; module

theorem one_add_Qm' (M : TransferMatrix N) :
    1 + Qm M = (2 : ℂ) • ((1 + M * Mᴴ)⁻¹ * (M * Mᴴ)) := by
  rw [flow_inv_mul_gram]; unfold Qm; module

theorem flow_norm_one_le : ‖(1 : TransferMatrix N)‖ ≤ 1 := by
  have h := l2_opNorm_conjTranspose_mul_self (1 : TransferMatrix N)
  rw [conjTranspose_one, Matrix.mul_one] at h
  nlinarith [norm_nonneg (1 : TransferMatrix N)]

/-- `1 - Q² = 4 (1 + H)⁻¹ H (1 + H)⁻¹` for `H = M Mᴴ`. -/
theorem one_sub_Qm_sq (M : TransferMatrix N) :
    1 - Qm M * Qm M
      = (4 : ℂ) • (((1 + M * Mᴴ)⁻¹ * M) * ((1 + M * Mᴴ)⁻¹ * M)ᴴ) := by
  have h1 : 1 - Qm M * Qm M = (1 - Qm M) * (1 + Qm M) := by noncomm_ring
  rw [h1, one_sub_Qm, one_add_Qm, conjTranspose_mul, flow_inv_herm, Matrix.smul_mul,
    Matrix.mul_smul, smul_smul]
  norm_num
  simp only [Matrix.mul_assoc]

theorem posSemidef_one_sub_Qm_sq (M : TransferMatrix N) : (1 - Qm M * Qm M).PosSemidef := by
  rw [one_sub_Qm_sq]
  exact (posSemidef_self_mul_conjTranspose _).smul (by norm_num)

/-- `Qm M` is a contraction for every `M`. -/
theorem norm_Qm_le (M : TransferMatrix N) : ‖Qm M‖ ≤ 1 := by
  open scoped MatrixOrder in
  have h0 : (0 : TransferMatrix N) ≤ Qm M * Qm M := by
    rw [Matrix.nonneg_iff_posSemidef]
    have := posSemidef_self_mul_conjTranspose (Qm M)
    rwa [Qm_conjTranspose] at this
  open scoped MatrixOrder in
  have h1 : ‖Qm M * Qm M‖ ≤ 1 := by
    rw [CStarAlgebra.norm_le_one_iff_of_nonneg _ h0, Matrix.le_iff]
    exact posSemidef_one_sub_Qm_sq M
  have h2 := l2_opNorm_conjTranspose_mul_self (Qm M)
  rw [Qm_conjTranspose] at h2
  rw [h2] at h1
  nlinarith [norm_nonneg (Qm M)]

/-- Conjugation of the inverse by an involution. -/
theorem flow_conj_inv {S A : TransferMatrix N} (hS : S * S = 1) :
    (S * A * S)⁻¹ = S * A⁻¹ * S := by
  have hi : S⁻¹ = S := inv_eq_right_inv hS
  rw [Matrix.mul_inv_rev, Matrix.mul_inv_rev, hi, Matrix.mul_assoc]

/-- `Qm` is equivariant under self-adjoint involutions. -/
theorem flow_Qm_conj {S : TransferMatrix N} (hS : S * S = 1) (hS' : Sᴴ = S)
    (M : TransferMatrix N) : Qm (S * M * S) = S * Qm M * S := by
  have h1 : 1 + S * M * S * (S * M * S)ᴴ = S * (1 + M * Mᴴ) * S := by
    rw [conjTranspose_mul, conjTranspose_mul, hS']
    calc _ = 1 + S * M * (S * S) * Mᴴ * S := by simp only [Matrix.mul_assoc]
      _ = _ := by
        rw [hS, Matrix.mul_one, Matrix.mul_add, Matrix.mul_one, Matrix.add_mul, hS]
        simp only [Matrix.mul_assoc]
  unfold Qm
  rw [h1, flow_conj_inv hS, Matrix.mul_sub, Matrix.mul_one, Matrix.sub_mul, hS,
    Matrix.mul_smul, Matrix.smul_mul]

theorem Qm_conj_flux (M : TransferMatrix N) :
    Qm (fluxForm N * M * fluxForm N) = fluxForm N * Qm M * fluxForm N :=
  flow_Qm_conj (flow_flux_sq N) (flow_flux_herm N) M

theorem Qm_conj_swap (M : TransferMatrix N) :
    Qm (swapM N * M * swapM N) = swapM N * Qm M * swapM N :=
  flow_Qm_conj (flow_swap_sq N) (flow_swap_herm N) M

/-- `Qm M` is odd when `M` conserves the flux form. -/
theorem Qm_odd {M : TransferMatrix N} (h : PseudoUnitary M) :
    fluxForm N * Qm M * fluxForm N = -Qm M := by
  have hJ := flow_flux_sq N
  set J := fluxForm N with hJdef
  set H := M * Mᴴ with hH
  have hR := flow_mul_inv M
  rw [← hH] at hR
  -- `Σ H Σ` is the inverse of `H`
  have h1 : J * H * J * H = 1 := by
    calc J * H * J * H = J * (M * (Mᴴ * J * M) * Mᴴ) := by
          rw [hH]; simp only [Matrix.mul_assoc]
      _ = 1 := by
        have h' : Mᴴ * J * M = J := h
        rw [h', h.mul_flux_mul, hJ]
  -- hence `(1 + Σ H Σ)⁻¹ = 1 - (1 + H)⁻¹`
  have h2 : (1 + J * H * J) * (1 - (1 + H)⁻¹) = 1 := by
    have h3 : H * (1 + H)⁻¹ = 1 - (1 + H)⁻¹ := flow_gram_mul_inv M
    calc (1 + J * H * J) * (1 - (1 + H)⁻¹) = (H + J * H * J * H) * (1 + H)⁻¹ := by
          rw [← h3, Matrix.add_mul, Matrix.one_mul, Matrix.add_mul]
          simp only [Matrix.mul_assoc]
      _ = 1 := by rw [h1, add_comm H 1, hR]
  have h4 : J * (1 + H)⁻¹ * J = 1 - (1 + H)⁻¹ := by
    rw [← flow_conj_inv hJ, Matrix.mul_add, Matrix.mul_one, Matrix.add_mul, hJ]
    exact inv_eq_right_inv h2
  unfold Qm
  rw [← hH, Matrix.mul_sub, Matrix.mul_one, Matrix.sub_mul, hJ, Matrix.mul_smul,
    Matrix.smul_mul, h4]
  module

/-- `Qm M` is an admissible state when `M` conserves the flux form. -/
theorem admQ_Qm {M : TransferMatrix N} (h : PseudoUnitary M) : AdmQ (Qm M) :=
  ⟨Qm_conjTranspose M, norm_Qm_le M, Qm_odd h⟩

theorem Qm_one : Qm (1 : TransferMatrix N) = 0 := by
  have h1 : (1 + (1 : TransferMatrix N) * 1ᴴ)⁻¹ = (1 / 2 : ℂ) • (1 : TransferMatrix N) := by
    refine inv_eq_right_inv ?_
    rw [conjTranspose_one, Matrix.mul_one, Matrix.mul_smul, Matrix.mul_one]
    module
  unfold Qm
  rw [h1]
  module

/-! ### The conductance -/

/-- `M₊₊ M₊₊ᴴ = 1 + M₊₋ M₊₋ᴴ`. -/
theorem flow_forward_block {M : TransferMatrix N} (h : PseudoUnitary M) :
    M.toBlocks₁₁ * M.toBlocks₁₁ᴴ = 1 + M.toBlocks₁₂ * M.toBlocks₁₂ᴴ := by
  have h4 := congrArg toBlocks₁₁ h.mul_flux_mul
  rw [← fromBlocks_toBlocks M] at h4
  simp only [fluxForm, fromBlocks_conjTranspose, fromBlocks_multiply, toBlocks_fromBlocks₁₁,
    Matrix.mul_one, Matrix.mul_zero, add_zero, zero_add, Matrix.mul_neg, Matrix.neg_mul] at h4
  rw [← sub_eq_iff_eq_add, sub_eq_add_neg]
  exact h4

/-- The diagonal blocks of an odd matrix vanish. -/
theorem flow_odd_blocks {Q : TransferMatrix N} (h : fluxForm N * Q * fluxForm N = -Q) :
    Q.toBlocks₁₁ = 0 ∧ Q.toBlocks₂₂ = 0 := by
  have h1 := congrArg toBlocks₁₁ h
  have h2 := congrArg toBlocks₂₂ h
  rw [← fromBlocks_toBlocks Q] at h1 h2
  simp only [fluxForm, fromBlocks_multiply, fromBlocks_neg, toBlocks_fromBlocks₁₁,
    toBlocks_fromBlocks₂₂, Matrix.mul_one, Matrix.one_mul, Matrix.mul_zero, Matrix.zero_mul,
    add_zero, zero_add, Matrix.mul_neg, Matrix.neg_mul, neg_neg] at h1 h2
  constructor
  · ext i j; exact self_eq_neg.mp (congrFun (congrFun h1 i) j)
  · ext i j; exact self_eq_neg.mp (congrFun (congrFun h2 i) j)

/-- `(M₊₊ M₊₊ᴴ)⁻¹ = 1 - Q₊₋ Q₋₊` for `Q = Qm M`. -/
theorem flow_forward_inv {M : TransferMatrix N} (h : PseudoUnitary M) :
    (M.toBlocks₁₁ * M.toBlocks₁₁ᴴ)⁻¹
      = 1 - (Qm M).toBlocks₁₂ * (Qm M).toBlocks₂₁ := by
  obtain ⟨hq1, hq2⟩ := flow_odd_blocks (Qm_odd h)
  have hA := flow_forward_block h
  have e : (1 + M * Mᴴ) * (1 - Qm M) = (2 : ℂ) • (1 : TransferMatrix N) := by
    rw [one_sub_Qm, Matrix.mul_smul, flow_mul_inv]
  set Q := Qm M with hQ
  set H := M * Mᴴ with hH
  have hH11 : H.toBlocks₁₁ = M.toBlocks₁₁ * M.toBlocks₁₁ᴴ + M.toBlocks₁₂ * M.toBlocks₁₂ᴴ := by
    rw [hH]
    conv_lhs => rw [← fromBlocks_toBlocks M]
    rw [fromBlocks_conjTranspose, fromBlocks_multiply, toBlocks_fromBlocks₁₁]
  have e' : (fromBlocks 1 0 0 1 + fromBlocks H.toBlocks₁₁ H.toBlocks₁₂ H.toBlocks₂₁ H.toBlocks₂₂)
      * (fromBlocks 1 0 0 1 - fromBlocks 0 Q.toBlocks₁₂ Q.toBlocks₂₁ 0)
      = (2 : ℂ) • (fromBlocks 1 0 0 1 : TransferMatrix N) := by
    have q : fromBlocks 0 Q.toBlocks₁₂ Q.toBlocks₂₁ 0 = Q := by
      conv_rhs => rw [← fromBlocks_toBlocks Q, hq1, hq2]
    rw [q, fromBlocks_toBlocks, fromBlocks_one]
    exact e
  rw [sub_eq_add_neg, fromBlocks_neg, fromBlocks_add, fromBlocks_add, fromBlocks_multiply,
    fromBlocks_smul] at e'
  have e1 := congrArg toBlocks₁₁ e'
  have e2 := congrArg toBlocks₁₂ e'
  simp only [toBlocks_fromBlocks₁₁, toBlocks_fromBlocks₁₂, neg_zero, add_zero, zero_add,
    Matrix.mul_one, Matrix.mul_neg, smul_zero] at e1 e2
  have e3 : H.toBlocks₁₂ = (1 + H.toBlocks₁₁) * Q.toBlocks₁₂ := by
    have := eq_neg_of_add_eq_zero_right e2
    rwa [neg_neg] at this
  have e4 : (1 + H.toBlocks₁₁) * (1 - Q.toBlocks₁₂ * Q.toBlocks₂₁) = (2 : ℂ) • 1 := by
    rw [Matrix.mul_sub, Matrix.mul_one, ← Matrix.mul_assoc, ← e3, ← e1]
    abel
  refine inv_eq_right_inv ?_
  have e5 : 1 + H.toBlocks₁₁ = (2 : ℂ) • (M.toBlocks₁₁ * M.toBlocks₁₁ᴴ) := by
    rw [hH11, add_left_comm, ← hA, two_smul]
  rw [e5, Matrix.smul_mul] at e4
  exact (smul_right_injective _ (two_ne_zero : (2 : ℂ) ≠ 0)) e4

/-- The trace of the square of an odd matrix. -/
theorem flow_trace_sq {Q : TransferMatrix N} (h : fluxForm N * Q * fluxForm N = -Q) :
    trace (Q * Q) = 2 * trace (Q.toBlocks₁₂ * Q.toBlocks₂₁) := by
  obtain ⟨hq1, hq2⟩ := flow_odd_blocks h
  have h1 : trace (Q * Q) = trace (Q.toBlocks₁₂ * Q.toBlocks₂₁)
      + trace (Q.toBlocks₂₁ * Q.toBlocks₁₂) := by
    conv_lhs => rw [← fromBlocks_toBlocks Q]
    rw [hq1, hq2, fromBlocks_multiply]
    simp [Matrix.trace, Fintype.sum_sum_type]
  rw [h1, trace_mul_comm Q.toBlocks₂₁, two_mul]

/-- The conductance is a quadratic function of `Qm M`. -/
theorem conductance_eq {M : TransferMatrix N} (h : PseudoUnitary M) :
    conductance M = N - (1 / 2) * (trace (Qm M * Qm M)).re := by
  unfold conductance
  rw [flow_forward_inv h, flow_trace_sq (Qm_odd h)]
  simp

/-! ### Symmetries -/

theorem flow_map_star (A : TransferMatrix N) : A.map star = (Aᴴ)ᵀ := by
  ext i j; simp [conjTranspose_apply]

theorem flow_map_star_mul (A B : TransferMatrix N) :
    (A * B).map star = A.map star * B.map star := by
  rw [flow_map_star, flow_map_star, flow_map_star, conjTranspose_mul, transpose_mul]

theorem flow_map_star_one : (1 : TransferMatrix N).map star = 1 := by
  rw [flow_map_star, conjTranspose_one, transpose_one]

/-- Complex conjugation of `M` transposes the self-adjoint matrix `Qm M`. -/
theorem Qm_map_star (M : TransferMatrix N) : Qm (M.map star) = (Qm M)ᵀ := by
  have h1 : 1 + M.map star * (M.map star)ᴴ = (1 + M * Mᴴ)ᵀ := by
    rw [transpose_add, transpose_one, transpose_mul, flow_map_star]
    congr 2
    ext i j
    simp [conjTranspose_apply]
  unfold Qm
  rw [h1, ← transpose_nonsing_inv, transpose_sub, transpose_one, transpose_smul]

/-- Time reversal: `Qm_swap` without the superfluous flux condition. -/
theorem Qm_swap_of_map_star {M : TransferMatrix N}
    (hM : swapM N * M * swapM N = M.map star) : swapM N * Qm M * swapM N = (Qm M)ᵀ := by
  rw [← Qm_conj_swap, hM, Qm_map_star]

/-- Time reversal. -/
theorem Qm_swap {M : TransferMatrix N} (_h : PseudoUnitary M)
    (hM : swapM N * M * swapM N = M.map star) : swapM N * Qm M * swapM N = (Qm M)ᵀ :=
  Qm_swap_of_map_star hM

theorem flow_exp_conj {S : TransferMatrix N} (hS : S * S = 1) (A : TransferMatrix N) :
    NormedSpace.exp (S * A * S) = S * NormedSpace.exp A * S := by
  have hi : S⁻¹ = S := inv_eq_right_inv hS
  have := Matrix.exp_conj S A (IsUnit.of_mul_eq_one _ hS)
  rwa [hi] at this

theorem flow_exp_map_star (A : TransferMatrix N) :
    NormedSpace.exp (A.map star) = (NormedSpace.exp A).map star := by
  rw [flow_map_star, flow_map_star, Matrix.exp_transpose, Matrix.exp_conjTranspose]

theorem flow_conj_mul {S : TransferMatrix N} (hS : S * S = 1) (A B : TransferMatrix N) :
    S * (A * B) * S = (S * A * S) * (S * B * S) := by
  calc S * (A * B) * S = S * A * (S * S) * B * S := by
        rw [hS, Matrix.mul_one]; simp only [Matrix.mul_assoc]
    _ = _ := by simp only [Matrix.mul_assoc]

/-- A wire inherits the time reversal symmetry of its slabs. -/
theorem wire_swap {X : Noise N → TransferMatrix N}
    (hX : ∀ ξ, swapM N * X ξ * swapM N = (X ξ).map star) (τ : ℝ) :
    ∀ (n : ℕ) (ω : Fin n → Noise N),
      swapM N * wire X τ n ω * swapM N = (wire X τ n ω).map star
  | 0, _ => by
      simp only [wire]
      rw [Matrix.mul_one, flow_swap_sq, flow_map_star_one]
  | n + 1, ω => by
      simp only [wire]
      rw [flow_conj_mul (flow_swap_sq N), wire_swap hX τ n, flow_map_star_mul,
        ← flow_exp_conj (flow_swap_sq N), Matrix.mul_smul, Matrix.smul_mul, hX,
        ← flow_exp_map_star]
      congr 2
      ext i j
      simp

/-- A transformation of the noise that conjugates every slab by the flux form conjugates the
wire by the flux form. -/
theorem wire_flux {X : Noise N → TransferMatrix N} {σ : Noise N → Noise N}
    (hX : ∀ ξ, X (σ ξ) = fluxForm N * X ξ * fluxForm N) (τ : ℝ) :
    ∀ (n : ℕ) (ω : Fin n → Noise N),
      wire X τ n (fun j => σ (ω j)) = fluxForm N * wire X τ n ω * fluxForm N
  | 0, _ => by
      simp only [wire]
      rw [Matrix.mul_one, flow_flux_sq]
  | n + 1, ω => by
      simp only [wire]
      rw [flow_conj_mul (flow_flux_sq N), ← wire_flux hX τ n,
        ← flow_exp_conj (flow_flux_sq N), Matrix.mul_smul, Matrix.smul_mul, hX]

/-! ### The flow equation -/

/-- `Vf (Qm G) X = 2 (1 + H)⁻¹ (X H + H Xᴴ) (1 + H)⁻¹` for `H = G Gᴴ`. -/
theorem flow_Vf_eq (G X : TransferMatrix N) :
    Vf (Qm G) X
      = (2 : ℂ) • ((1 + G * Gᴴ)⁻¹ * (X * G * Gᴴ + G * (X * G)ᴴ) * (1 + G * Gᴴ)⁻¹) := by
  unfold Vf
  rw [one_sub_Qm]
  have h1 : (2 : ℂ) • (1 + G * Gᴴ)⁻¹ * X * (1 + Qm G)
      = (4 : ℂ) • ((1 + G * Gᴴ)⁻¹ * (X * G * Gᴴ) * (1 + G * Gᴴ)⁻¹) := by
    rw [one_add_Qm, Matrix.smul_mul, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
    norm_num
    simp only [Matrix.mul_assoc]
  have h2 : (1 + Qm G) * Xᴴ * ((2 : ℂ) • (1 + G * Gᴴ)⁻¹)
      = (4 : ℂ) • ((1 + G * Gᴴ)⁻¹ * (G * (X * G)ᴴ) * (1 + G * Gᴴ)⁻¹) := by
    rw [one_add_Qm', Matrix.mul_smul, Matrix.smul_mul, Matrix.smul_mul, smul_smul,
      conjTranspose_mul]
    norm_num
    simp only [Matrix.mul_assoc]
  rw [h1, h2, Matrix.mul_add, Matrix.add_mul]
  module

theorem flow_hasDerivAt_inv {F : ℝ → TransferMatrix N} {F' : TransferMatrix N} {τ : ℝ}
    (hF : HasDerivAt F F' τ) (hu : IsUnit (F τ)) :
    HasDerivAt (fun t => (F t)⁻¹) (-((F τ)⁻¹ * F' * (F τ)⁻¹)) τ := by
  obtain ⟨u, hu⟩ := hu
  have h1 := (hasFDerivAt_ringInverse (𝕜 := ℝ) u)
  rw [hu] at h1
  have h2 := h1.comp_hasDerivAt τ hF
  have h3 : ((u⁻¹ : (TransferMatrix N)ˣ) : TransferMatrix N) = (F τ)⁻¹ := by
    rw [← hu, Matrix.coe_units_inv]
  simp only [h3] at h2
  have e : (fun t => (F t)⁻¹) = Ring.inverse ∘ F := by
    funext t; simp [Matrix.nonsing_inv_eq_ringInverse]
  rw [e]
  simpa only [_root_.neg_apply, ContinuousLinearMap.mulLeftRight_apply] using h2

/-- The flow equation, for every `M` and `X`. -/
theorem Qm_flow_hasDerivAt (M X : TransferMatrix N) (τ : ℝ) :
    HasDerivAt (fun t : ℝ => Qm (NormedSpace.exp (t • X) * M))
      (Vf (Qm (NormedSpace.exp (τ • X) * M)) X) τ := by
  have h1 : HasDerivAt (fun t : ℝ => NormedSpace.exp (t • X)) (X * NormedSpace.exp (τ • X)) τ :=
    hasDerivAt_exp_smul_const' X τ
  have h2 : HasDerivAt (fun t : ℝ => NormedSpace.exp (t • X) * M)
      (X * (NormedSpace.exp (τ • X) * M)) τ := by
    have := h1.mul_const M
    rwa [Matrix.mul_assoc] at this
  have h3 : HasDerivAt (fun t : ℝ => (NormedSpace.exp (t • X) * M)ᴴ)
      ((X * (NormedSpace.exp (τ • X) * M))ᴴ) τ := h2.star
  set G : ℝ → TransferMatrix N := fun t => NormedSpace.exp (t • X) * M with hG
  have h4 : HasDerivAt (fun t : ℝ => 1 + G t * (G t)ᴴ)
      (X * G τ * (G τ)ᴴ + G τ * (X * G τ)ᴴ) τ := (h2.mul h3).const_add 1
  have h5 := flow_hasDerivAt_inv h4 (flow_posDef (G τ)).isUnit
  have h6 : HasDerivAt (fun t : ℝ => Qm (G t))
      (-((2 : ℂ) • (-((1 + G τ * (G τ)ᴴ)⁻¹ * (X * G τ * (G τ)ᴴ + G τ * (X * G τ)ᴴ)
        * (1 + G τ * (G τ)ᴴ)⁻¹)))) τ := (h5.const_smul (2 : ℂ)).const_sub 1
  have h7 : Vf (Qm (G τ)) X = -((2 : ℂ) • (-((1 + G τ * (G τ)ᴴ)⁻¹
      * (X * G τ * (G τ)ᴴ + G τ * (X * G τ)ᴴ) * (1 + G τ * (G τ)ᴴ)⁻¹))) := by
    rw [flow_Vf_eq, smul_neg, neg_neg]
  rw [h7]
  exact h6

/-- The flow equation on the group of the flux form. The two hypotheses are not needed, see
`Qm_flow_hasDerivAt`. -/
theorem hasDerivAt_Qm_flow {M X : TransferMatrix N} (_hM : PseudoUnitary M) (_hX : Conserving X)
    (τ : ℝ) : HasDerivAt (fun τ : ℝ => Qm (NormedSpace.exp (τ • X) * M))
      (Vf (Qm (NormedSpace.exp (τ • X) * M)) X) τ :=
  Qm_flow_hasDerivAt M X τ

/-! ### Bounds for the vector field -/

/-- The derivative of `Q ↦ Vf Q X` in the direction `D`. -/
noncomputable def flowLin (Q X D : TransferMatrix N) : TransferMatrix N :=
  (1 / 2 : ℂ) • ((1 - Q) * X * D - D * X * (1 + Q) + D * Xᴴ * (1 - Q) - (1 + Q) * Xᴴ * D)

theorem V2f_eq_flowLin (Q X : TransferMatrix N) :
    V2f Q X = (1 / 2 : ℂ) • flowLin Q X (Vf Q X) := by
  unfold V2f flowLin
  rw [smul_smul]
  norm_num

theorem flowLin_sub (Q X D E : TransferMatrix N) :
    flowLin Q X (D - E) = flowLin Q X D - flowLin Q X E := by
  unfold flowLin
  simp only [Matrix.mul_sub, Matrix.sub_mul]
  module

theorem flowLin_smul (Q X D : TransferMatrix N) (t : ℝ) :
    flowLin Q X (t • D) = t • flowLin Q X D := by
  unfold flowLin
  simp only [Matrix.mul_smul, Matrix.smul_mul]
  module

/-- `Vf` is a quadratic polynomial in its first argument. -/
theorem flow_Vf_add (Q X D : TransferMatrix N) :
    Vf (Q + D) X - Vf Q X = flowLin Q X D - (1 / 2 : ℂ) • (D * X * D + D * Xᴴ * D) := by
  unfold Vf flowLin
  simp only [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_add, Matrix.add_mul, Matrix.mul_one,
    Matrix.one_mul]
  module

theorem flow_norm_half (A : TransferMatrix N) : ‖(1 / 2 : ℂ) • A‖ = 1 / 2 * ‖A‖ := by
  rw [norm_smul]; norm_num

theorem flow_norm_one_sub {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) : ‖1 - Q‖ ≤ 2 := by
  linarith [norm_sub_le (1 : TransferMatrix N) Q, flow_norm_one_le (N := N)]

theorem flow_norm_one_add {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) : ‖1 + Q‖ ≤ 2 := by
  linarith [norm_add_le (1 : TransferMatrix N) Q, flow_norm_one_le (N := N)]

theorem flow_mul3_le {A B C : TransferMatrix N} {a b c : ℝ} (hA : ‖A‖ ≤ a) (hB : ‖B‖ ≤ b)
    (hC : ‖C‖ ≤ c) : ‖A * B * C‖ ≤ a * b * c := by
  have ha : 0 ≤ a := (norm_nonneg _).trans hA
  have hb : 0 ≤ b := (norm_nonneg _).trans hB
  calc ‖A * B * C‖ ≤ ‖A * B‖ * ‖C‖ := norm_mul_le _ _
    _ ≤ ‖A‖ * ‖B‖ * ‖C‖ := by gcongr; exact norm_mul_le _ _
    _ ≤ a * b * c := by gcongr

theorem flow_norm_ct (X : TransferMatrix N) : ‖Xᴴ‖ = ‖X‖ := l2_opNorm_conjTranspose X

theorem norm_Vf_le {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) (X : TransferMatrix N) :
    ‖Vf Q X‖ ≤ 4 * ‖X‖ := by
  unfold Vf
  rw [flow_norm_half]
  have h1 := flow_mul3_le (flow_norm_one_sub hQ) (le_refl ‖X‖) (flow_norm_one_add hQ)
  have h2 := flow_mul3_le (flow_norm_one_add hQ) (flow_norm_ct X).le (flow_norm_one_sub hQ)
  linarith [norm_add_le ((1 - Q) * X * (1 + Q)) ((1 + Q) * Xᴴ * (1 - Q))]

theorem norm_flowLin_le {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) (X D : TransferMatrix N) :
    ‖flowLin Q X D‖ ≤ 4 * ‖X‖ * ‖D‖ := by
  unfold flowLin
  rw [flow_norm_half]
  have h1 := flow_mul3_le (flow_norm_one_sub hQ) (le_refl ‖X‖) (le_refl ‖D‖)
  have h2 := flow_mul3_le (le_refl ‖D‖) (le_refl ‖X‖) (flow_norm_one_add hQ)
  have h3 := flow_mul3_le (le_refl ‖D‖) (flow_norm_ct X).le (flow_norm_one_sub hQ)
  have h4 := flow_mul3_le (flow_norm_one_add hQ) (flow_norm_ct X).le (le_refl ‖D‖)
  have t1 := norm_sub_le ((1 - Q) * X * D - D * X * (1 + Q) + D * Xᴴ * (1 - Q))
    ((1 + Q) * Xᴴ * D)
  have t2 := norm_add_le ((1 - Q) * X * D - D * X * (1 + Q)) (D * Xᴴ * (1 - Q))
  have t3 := norm_sub_le ((1 - Q) * X * D) (D * X * (1 + Q))
  nlinarith

theorem norm_V2f_le {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) (X : TransferMatrix N) :
    ‖V2f Q X‖ ≤ 8 * ‖X‖ ^ 2 := by
  rw [V2f_eq_flowLin, flow_norm_half]
  have h1 := norm_flowLin_le hQ X (Vf Q X)
  have h2 := norm_Vf_le hQ X
  nlinarith [norm_nonneg X, mul_le_mul_of_nonneg_left h2 (norm_nonneg X)]

/-- `Vf` is Lipschitz on the unit ball. -/
theorem norm_Vf_sub_le {Q Q' : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) (hQ' : ‖Q'‖ ≤ 1)
    (X : TransferMatrix N) : ‖Vf Q' X - Vf Q X‖ ≤ 4 * ‖X‖ * ‖Q' - Q‖ := by
  have e : Vf Q' X - Vf Q X = (1 / 2 : ℂ) • ((1 - Q) * X * (Q' - Q) - (Q' - Q) * X * (1 + Q')
      + (Q' - Q) * Xᴴ * (1 - Q) - (1 + Q') * Xᴴ * (Q' - Q)) := by
    unfold Vf
    simp only [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_add, Matrix.add_mul, Matrix.mul_one,
      Matrix.one_mul]
    module
  rw [e, flow_norm_half]
  have h1 := flow_mul3_le (flow_norm_one_sub hQ) (le_refl ‖X‖) (le_refl ‖Q' - Q‖)
  have h2 := flow_mul3_le (le_refl ‖Q' - Q‖) (le_refl ‖X‖) (flow_norm_one_add hQ')
  have h3 := flow_mul3_le (le_refl ‖Q' - Q‖) (flow_norm_ct X).le (flow_norm_one_sub hQ)
  have h4 := flow_mul3_le (flow_norm_one_add hQ') (flow_norm_ct X).le (le_refl ‖Q' - Q‖)
  have t1 := norm_sub_le ((1 - Q) * X * (Q' - Q) - (Q' - Q) * X * (1 + Q')
    + (Q' - Q) * Xᴴ * (1 - Q)) ((1 + Q') * Xᴴ * (Q' - Q))
  have t2 := norm_add_le ((1 - Q) * X * (Q' - Q) - (Q' - Q) * X * (1 + Q'))
    ((Q' - Q) * Xᴴ * (1 - Q))
  have t3 := norm_sub_le ((1 - Q) * X * (Q' - Q)) ((Q' - Q) * X * (1 + Q'))
  nlinarith

/-! ### Taylor expansion of the flow -/

section taylor

variable {f : ℝ → TransferMatrix N} {X : TransferMatrix N}

theorem flow_taylor0 (hf : ∀ t, HasDerivAt f (Vf (f t) X) t) (hb : ∀ t, ‖f t‖ ≤ 1)
    {T t : ℝ} (ht : t ∈ Set.Icc 0 T) : ‖f t - f 0‖ ≤ 4 * ‖X‖ * t := by
  have h := norm_image_sub_le_of_norm_deriv_le_segment' (f := f) (f' := fun t => Vf (f t) X)
    (a := 0) (b := T) (C := 4 * ‖X‖) (fun x _ => (hf x).hasDerivWithinAt)
    (fun x _ => norm_Vf_le (hb x) X) t ht
  simpa using h

theorem flow_taylor1 (hf : ∀ t, HasDerivAt f (Vf (f t) X) t) (hb : ∀ t, ‖f t‖ ≤ 1)
    {T t : ℝ} (ht : t ∈ Set.Icc 0 T) :
    ‖f t - f 0 - t • Vf (f 0) X‖ ≤ 8 * ‖X‖ ^ 2 * t ^ 2 := by
  have hg : ∀ s, HasDerivAt (fun s => f s - f 0 - s • Vf (f 0) X)
      (Vf (f s) X - Vf (f 0) X) s := by
    intro s
    have h1 := ((hf s).sub_const (f 0)).fun_sub ((hasDerivAt_id s).smul_const (Vf (f 0) X))
    simpa using h1
  refine image_norm_le_of_norm_deriv_right_le_deriv_boundary
    (f := fun s => f s - f 0 - s • Vf (f 0) X)
    (f' := fun s => Vf (f s) X - Vf (f 0) X) (a := 0) (b := T)
    (B := fun s => 8 * ‖X‖ ^ 2 * s ^ 2) (B' := fun s => 16 * ‖X‖ ^ 2 * s)
    (fun s _ => (hg s).continuousAt.continuousWithinAt) (fun s _ => (hg s).hasDerivWithinAt)
    (by simp) (fun s => ?_) (fun s hs => ?_) ht
  · have := (hasDerivAt_pow 2 s).const_mul (8 * ‖X‖ ^ 2)
    convert this using 1
    simp; ring
  · have h1 := norm_Vf_sub_le (hb 0) (hb s) X
    have h2 := flow_taylor0 hf hb (Set.Ico_subset_Icc_self hs)
    nlinarith [norm_nonneg X, mul_le_mul_of_nonneg_left h2 (norm_nonneg X)]

theorem flow_taylor2 (hf : ∀ t, HasDerivAt f (Vf (f t) X) t) (hb : ∀ t, ‖f t‖ ≤ 1)
    {T t : ℝ} (ht : t ∈ Set.Icc 0 T) :
    ‖f t - f 0 - t • Vf (f 0) X - t ^ 2 • V2f (f 0) X‖ ≤ 16 * ‖X‖ ^ 3 * t ^ 3 := by
  have hg : ∀ s, HasDerivAt (fun s => f s - f 0 - s • Vf (f 0) X - s ^ 2 • V2f (f 0) X)
      (Vf (f s) X - Vf (f 0) X - (2 * s) • V2f (f 0) X) s := by
    intro s
    have h1 := (((hf s).sub_const (f 0)).fun_sub
      ((hasDerivAt_id s).smul_const (Vf (f 0) X))).fun_sub
      ((hasDerivAt_pow 2 s).smul_const (V2f (f 0) X))
    simpa using h1
  refine image_norm_le_of_norm_deriv_right_le_deriv_boundary
    (f := fun s => f s - f 0 - s • Vf (f 0) X - s ^ 2 • V2f (f 0) X)
    (f' := fun s => Vf (f s) X - Vf (f 0) X - (2 * s) • V2f (f 0) X) (a := 0) (b := T)
    (B := fun s => 16 * ‖X‖ ^ 3 * s ^ 3) (B' := fun s => 48 * ‖X‖ ^ 3 * s ^ 2)
    (fun s _ => (hg s).continuousAt.continuousWithinAt) (fun s _ => (hg s).hasDerivWithinAt)
    (by simp) (fun s => ?_) (fun s hs => ?_) ht
  · have := (hasDerivAt_pow 3 s).const_mul (16 * ‖X‖ ^ 3)
    convert this using 1
    simp; ring
  · have hs' := Set.Ico_subset_Icc_self hs
    have h1 := flow_taylor0 hf hb hs'
    have h2 := flow_taylor1 hf hb hs'
    set D := f s - f 0 with hD
    have e : Vf (f s) X - Vf (f 0) X - (2 * s) • V2f (f 0) X
        = flowLin (f 0) X (D - s • Vf (f 0) X) - (1 / 2 : ℂ) • (D * X * D + D * Xᴴ * D) := by
      have e1 := flow_Vf_add (f 0) X D
      rw [hD, add_sub_cancel, ← hD] at e1
      rw [e1, flowLin_sub _ _ D, flowLin_smul, V2f_eq_flowLin]
      module
    have hx := norm_nonneg X
    have hs0 : 0 ≤ s := hs'.1
    have h3 := norm_flowLin_le (hb 0) X (D - s • Vf (f 0) X)
    have h4 := flow_mul3_le (le_refl ‖D‖) (le_refl ‖X‖) (le_refl ‖D‖)
    have h5 := flow_mul3_le (le_refl ‖D‖) (flow_norm_ct X).le (le_refl ‖D‖)
    have h6 : ‖(1 / 2 : ℂ) • (D * X * D + D * Xᴴ * D)‖ ≤ ‖D‖ * ‖X‖ * ‖D‖ := by
      rw [flow_norm_half]
      linarith [norm_add_le (D * X * D) (D * Xᴴ * D)]
    have h7 : ‖D‖ * ‖X‖ * ‖D‖ ≤ 16 * ‖X‖ ^ 3 * s ^ 2 := by
      calc ‖D‖ * ‖X‖ * ‖D‖ ≤ (4 * ‖X‖ * s) * ‖X‖ * (4 * ‖X‖ * s) := by gcongr
        _ = _ := by ring
    have h8 : 4 * ‖X‖ * ‖D - s • Vf (f 0) X‖ ≤ 32 * ‖X‖ ^ 3 * s ^ 2 := by
      calc 4 * ‖X‖ * ‖D - s • Vf (f 0) X‖ ≤ 4 * ‖X‖ * (8 * ‖X‖ ^ 2 * s ^ 2) := by gcongr
        _ = _ := by ring
    rw [e]
    calc _ ≤ ‖flowLin (f 0) X (D - s • Vf (f 0) X)‖
          + ‖(1 / 2 : ℂ) • (D * X * D + D * Xᴴ * D)‖ := norm_sub_le _ _
      _ ≤ 48 * ‖X‖ ^ 3 * s ^ 2 := by linarith

end taylor

/-- Taylor expansion of the flow with an absolute constant, for every `M` and `X`. -/
theorem jet_Qm_explicit (M X : TransferMatrix N) :
    Jet (fun τ : ℝ => Qm (NormedSpace.exp (τ • X) * M)) (Qm M) (Vf (Qm M) X) (V2f (Qm M) X)
      (16 * (1 + ‖X‖) ^ 3) := by
  have hx := norm_nonneg X
  have hf := Qm_flow_hasDerivAt M X
  have hb : ∀ t : ℝ, ‖Qm (NormedSpace.exp (t • X) * M)‖ ≤ 1 := fun t => norm_Qm_le _
  have h0 : Qm (NormedSpace.exp ((0 : ℝ) • X) * M) = Qm M := by
    rw [zero_smul, NormedSpace.exp_zero, Matrix.one_mul]
  have hp : 1 ≤ (1 + ‖X‖) ^ 3 := one_le_pow₀ (by linarith)
  have hQ := norm_Qm_le M
  refine ⟨by linarith, by linarith, ?_, ?_, fun τ hτ => ?_⟩
  · refine (norm_Vf_le hQ X).trans ?_
    nlinarith [pow_nonneg hx 2, pow_nonneg hx 3]
  · refine (norm_V2f_le hQ X).trans ?_
    nlinarith [pow_nonneg hx 2, pow_nonneg hx 3]
  · have h := flow_taylor2 hf hb hτ
    rw [h0] at h
    refine h.trans ?_
    have h1 : ‖X‖ ^ 3 ≤ (1 + ‖X‖) ^ 3 := pow_le_pow_left₀ hx (by linarith) 3
    have h2 : 0 ≤ τ ^ 3 := pow_nonneg hτ.1 3
    nlinarith [mul_le_mul_of_nonneg_right h1 h2]

/-- Taylor expansion of the flow on the group of the flux form. The constant is absolute and the
two hypotheses are not needed, see `jet_Qm_explicit`. -/
theorem jet_Qm : ∃ C : ℝ, 1 ≤ C ∧ ∀ (M X : TransferMatrix N), PseudoUnitary M → Conserving X →
    Jet (fun τ : ℝ => Qm (NormedSpace.exp (τ • X) * M)) (Qm M) (Vf (Qm M) X) (V2f (Qm M) X)
      (C * (1 + ‖X‖) ^ 3) :=
  ⟨16, by norm_num, fun M X _ _ => jet_Qm_explicit M X⟩

/-! ### Continuity and measurability -/

theorem continuous_Qm : Continuous (Qm : TransferMatrix N → TransferMatrix N) := by
  have h1 : Continuous fun M : TransferMatrix N => 1 + M * Mᴴ :=
    continuous_const.add (continuous_id.mul continuous_id.matrix_conjTranspose)
  have h2 : Continuous fun M : TransferMatrix N => (1 + M * Mᴴ)⁻¹ := by
    simp only [Matrix.inv_def, Ring.inverse_eq_inv']
    exact (h1.matrix_det.inv₀ fun M => (flow_isUnit_det M).ne_zero).smul h1.matrix_adjugate
  exact continuous_const.sub (h2.const_smul (2 : ℂ))

theorem continuous_wire {X : Noise N → TransferMatrix N} (hX : Continuous X) (τ : ℝ) :
    ∀ n : ℕ, Continuous (wire X τ n)
  | 0 => by simpa [wire] using continuous_const
  | n + 1 => by
      have hexp : Continuous (NormedSpace.exp : TransferMatrix N → TransferMatrix N) := by
        let _ : NormedAlgebra ℚ (TransferMatrix N) := NormedAlgebra.restrictScalars ℚ ℂ _
        exact NormedSpace.exp_continuous
      have h1 : Continuous fun ω : Fin (n + 1) → Noise N => X (ω (Fin.last n)) :=
        hX.comp (continuous_apply _)
      have h2 : Continuous fun ω : Fin (n + 1) → Noise N => wire X τ n fun j => ω j.castSucc :=
        (continuous_wire hX τ n).comp (continuous_pi fun j => continuous_apply _)
      exact (hexp.comp (h1.const_smul τ)).mul h2

theorem continuous_Qm_wire {X : Noise N → TransferMatrix N} (hX : Continuous X) (τ : ℝ) (n : ℕ) :
    Continuous fun ω => Qm (wire X τ n ω) :=
  continuous_Qm.comp (continuous_wire hX τ n)

theorem measurable_Qm : Measurable (Qm : TransferMatrix N → TransferMatrix N) :=
  continuous_Qm.measurable

theorem measurable_Qm_apply (i j : Chan N) : Measurable fun M : TransferMatrix N => Qm M i j :=
  measurable_Qm.eval_matrix

theorem measurable_Qm_wire {X : Noise N → TransferMatrix N} (hX : Continuous X) (τ : ℝ) (n : ℕ)
    (i j : Chan N) : Measurable fun ω => Qm (wire X τ n ω) i j :=
  ((continuous_Qm_wire hX τ n).matrix_elem i j).measurable

end Wire

end ModFlow

section ModNoiseMoments

/-! Moments of the slab noise: linear images of the noise have moments of all orders, linear
functions have mean zero, and the mean of a quadratic form is its trace. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF

namespace Wire

theorem noise_isProbabilityMeasure (N : ℕ) : IsProbabilityMeasure (noiseLaw N) := by
  unfold noiseLaw; infer_instance

/-- Coordinates of the noise lie in every `L^p`, `p < ∞`. -/
theorem noise_memLp_coord {N : ℕ} (k : NoiseIndex N) (p : ENNReal) (hp : p ≠ ⊤) :
    MemLp (fun ξ : Noise N => ξ k) p (noiseLaw N) :=
  (memLp_id_gaussianReal' (μ := 0) (v := 1) p hp).comp_measurePreserving
    (measurePreserving_eval (fun _ : NoiseIndex N => gaussianReal 0 1) k)

theorem noise_integrable_coord {N : ℕ} (k : NoiseIndex N) :
    Integrable (fun ξ : Noise N => ξ k) (noiseLaw N) :=
  memLp_one_iff_integrable.mp (noise_memLp_coord k 1 (by norm_num))

theorem noise_integral_coord {N : ℕ} (k : NoiseIndex N) :
    ∫ ξ : Noise N, ξ k ∂noiseLaw N = 0 := by
  unfold noiseLaw
  rw [integral_eval]
  exact integral_id_gaussianReal

theorem noise_integrable_coord_mul {N : ℕ} (k l : NoiseIndex N) :
    Integrable (fun ξ : Noise N => ξ k * ξ l) (noiseLaw N) :=
  (noise_memLp_coord k 2 (by norm_num)).integrable_mul (noise_memLp_coord l 2 (by norm_num))

theorem noise_integral_coord_sq {N : ℕ} (k : NoiseIndex N) :
    ∫ ξ : Noise N, ξ k * ξ k ∂noiseLaw N = 1 := by
  have h1 : ∫ ξ : Noise N, ξ k * ξ k ∂noiseLaw N = ∫ x : ℝ, x * x ∂gaussianReal 0 1 := by
    unfold noiseLaw
    exact integral_comp_eval (μ := fun _ : NoiseIndex N => gaussianReal 0 1) (i := k)
      (f := fun x : ℝ => x * x) (by fun_prop)
  have h2 := variance_fun_id_gaussianReal (μ := 0) (v := 1)
  rw [variance_eq_integral (by fun_prop), integral_id_gaussianReal] at h2
  rw [h1]
  simpa [sq] using h2

theorem noise_integral_coord_mul_ne {N : ℕ} {k l : NoiseIndex N} (h : k ≠ l) :
    ∫ ξ : Noise N, ξ k * ξ l ∂noiseLaw N = 0 := by
  have hind : IndepFun (fun ξ : Noise N => ξ k) (fun ξ : Noise N => ξ l) (noiseLaw N) :=
    (iIndepFun_pi (μ := fun _ : NoiseIndex N => gaussianReal 0 1) (X := fun _ x => x)
      (fun _ => aemeasurable_id)).indepFun h
  rw [hind.integral_fun_mul_eq_mul_integral (noise_integrable_coord k).aestronglyMeasurable
    (noise_integrable_coord l).aestronglyMeasurable, noise_integral_coord, zero_mul]

/-- The coordinates of the noise are orthonormal. -/
theorem noise_integral_coord_mul {N : ℕ} (k l : NoiseIndex N) :
    ∫ ξ : Noise N, ξ k * ξ l ∂noiseLaw N = if k = l then 1 else 0 := by
  split_ifs with h
  · subst h; exact noise_integral_coord_sq k
  · exact noise_integral_coord_mul_ne h

/-- Expansion of a linear map in the coordinates of the noise. -/
theorem noise_linear_expand {N : ℕ} {E : Type*} [AddCommMonoid E] [Module ℝ E]
    (T : Noise N →ₗ[ℝ] E) (ξ : Noise N) : T ξ = ∑ k, ξ k • T (Pi.single k 1) := by
  conv_lhs => rw [← Finset.univ_sum_single ξ]
  rw [map_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [← map_smul, ← Pi.single_smul, smul_eq_mul, mul_one]

/-- Expansion of a quadratic map in the coordinates of the noise. -/
theorem noise_quadratic_expand {N : ℕ} {E : Type*} [AddCommMonoid E] [Module ℝ E]
    (B : Noise N →ₗ[ℝ] Noise N →ₗ[ℝ] E) (ξ : Noise N) :
    B ξ ξ = ∑ k, ∑ l, (ξ k * ξ l) • B (Pi.single k 1) (Pi.single l 1) := by
  rw [noise_linear_expand B ξ, LinearMap.sum_apply]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [LinearMap.smul_apply, noise_linear_expand (B (Pi.single k 1)) ξ, Finset.smul_sum]
  exact Finset.sum_congr rfl fun l _ => smul_smul _ _ _

section
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- Linear images of the noise lie in every `L^p`, `p < ∞`. -/
theorem noise_memLp_linear {N : ℕ} (T : Noise N →ₗ[ℝ] E) (p : ENNReal) (hp : p ≠ ⊤) :
    MemLp (fun ξ => T ξ) p (noiseLaw N) := by
  have h : (fun ξ => T ξ) = fun ξ : Noise N => ∑ k, ξ k • T (Pi.single k 1) :=
    funext fun ξ => noise_linear_expand T ξ
  rw [h]
  refine memLp_finsetSum _ fun k _ => ?_
  exact (ContinuousLinearMap.toSpanSingleton ℝ (T (Pi.single k 1))).comp_memLp'
    (noise_memLp_coord k p hp)

/-- All moments of a linear image of the noise are finite. General target space. -/
theorem noise_integrable_norm_pow {N : ℕ} (T : Noise N →ₗ[ℝ] E) (p : ℕ) :
    Integrable (fun ξ => (1 + ‖T ξ‖) ^ p) (noiseLaw N) := by
  have := noise_isProbabilityMeasure N
  have h1 : MemLp (fun ξ => 1 + ‖T ξ‖) p (noiseLaw N) :=
    (memLp_const (1 : ℝ)).add (noise_memLp_linear T p (ENNReal.natCast_ne_top p)).norm
  have h2 := h1.integrable_norm_pow'
  refine h2.congr (Eventually.of_forall fun ξ => ?_)
  have : 0 ≤ 1 + ‖T ξ‖ := by positivity
  simp only [Real.norm_of_nonneg this]

theorem integrable_linear {N : ℕ} (T : Noise N →ₗ[ℝ] E) :
    Integrable (fun ξ => T ξ) (noiseLaw N) :=
  memLp_one_iff_integrable.mp (noise_memLp_linear T 1 (by norm_num))

/-- A linear function of the noise has mean zero. -/
theorem integral_linear {N : ℕ} (T : Noise N →ₗ[ℝ] E) : ∫ ξ, T ξ ∂noiseLaw N = 0 := by
  by_cases hE : CompleteSpace E
  · have h : (fun ξ => T ξ) = fun ξ : Noise N => ∑ k, ξ k • T (Pi.single k 1) :=
      funext fun ξ => noise_linear_expand T ξ
    rw [h, integral_finsetSum _ fun k _ => (noise_integrable_coord k).smul_const _]
    refine Finset.sum_eq_zero fun k _ => ?_
    rw [integral_smul_const, noise_integral_coord, zero_smul]
  · simp [integral, hE]

theorem integrable_quadratic {N : ℕ} (B : Noise N →ₗ[ℝ] Noise N →ₗ[ℝ] E) :
    Integrable (fun ξ => B ξ ξ) (noiseLaw N) := by
  have h : (fun ξ => B ξ ξ) = fun ξ : Noise N =>
      ∑ k, ∑ l, (ξ k * ξ l) • B (Pi.single k 1) (Pi.single l 1) :=
    funext fun ξ => noise_quadratic_expand B ξ
  rw [h]
  exact integrable_finsetSum _ fun k _ => integrable_finsetSum _ fun l _ =>
    (noise_integrable_coord_mul k l).smul_const _

/-- The mean of a quadratic function of the noise is its trace. -/
theorem integral_quadratic [CompleteSpace E] {N : ℕ} (B : Noise N →ₗ[ℝ] Noise N →ₗ[ℝ] E) :
    ∫ ξ, B ξ ξ ∂noiseLaw N = ∑ k, B (Pi.single k 1) (Pi.single k 1) := by
  have h : (fun ξ => B ξ ξ) = fun ξ : Noise N =>
      ∑ k, ∑ l, (ξ k * ξ l) • B (Pi.single k 1) (Pi.single l 1) :=
    funext fun ξ => noise_quadratic_expand B ξ
  rw [h, integral_finsetSum _ fun k _ => integrable_finsetSum _ fun l _ =>
    (noise_integrable_coord_mul k l).smul_const _]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [integral_finsetSum _ fun l _ => (noise_integrable_coord_mul k l).smul_const _]
  simp only [integral_smul_const, noise_integral_coord_mul]
  simp

end

section
open scoped Matrix.Norms.L2Operator

/-- All moments of the operator norm of a linear image of the noise are finite. -/
theorem integrable_norm_pow {N : ℕ} (L : Noise N →ₗ[ℝ] TransferMatrix N) (p : ℕ) :
    Integrable (fun ξ => (1 + ‖L ξ‖) ^ p) (noiseLaw N) :=
  noise_integrable_norm_pow L p

end

end Wire

end ModNoiseMoments

section ModJets

/-! Second order expansions along one slab and their calculus. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

section jets
variable {A : Type*} [NormedRing A] [NormedAlgebra ℝ A] {F G : ℝ → A} {F0 F1 F2 G0 G1 G2 : A}
  {K K' : ℝ}

theorem Jet.mono (h : Jet F F0 F1 F2 K) (hK : K ≤ K') : Jet F F0 F1 F2 K' where
  one_le := h.one_le.trans hK
  h0 := h.h0.trans hK
  h1 := h.h1.trans hK
  h2 := h.h2.trans hK
  rem τ hτ := (h.rem τ hτ).trans (mul_le_mul_of_nonneg_right hK (pow_nonneg hτ.1 3))

theorem Jet.const (a : A) (hK : 1 ≤ K) (ha : ‖a‖ ≤ K) : Jet (fun _ => a) a 0 0 K where
  one_le := hK
  h0 := ha
  h1 := by simpa using zero_le_one.trans hK
  h2 := by simpa using zero_le_one.trans hK
  rem τ hτ := by
    simp only [sub_self, smul_zero, norm_zero]
    exact mul_nonneg (zero_le_one.trans hK) (pow_nonneg hτ.1 3)

theorem Jet.add (h : Jet F F0 F1 F2 K) (h' : Jet G G0 G1 G2 K') :
    Jet (fun τ => F τ + G τ) (F0 + G0) (F1 + G1) (F2 + G2) (K + K') where
  one_le := by linarith [h.one_le, h'.one_le]
  h0 := (norm_add_le _ _).trans (add_le_add h.h0 h'.h0)
  h1 := (norm_add_le _ _).trans (add_le_add h.h1 h'.h1)
  h2 := (norm_add_le _ _).trans (add_le_add h.h2 h'.h2)
  rem τ hτ := by
    have e : F τ + G τ - (F0 + G0) - τ • (F1 + G1) - τ ^ 2 • (F2 + G2)
        = (F τ - F0 - τ • F1 - τ ^ 2 • F2) + (G τ - G0 - τ • G1 - τ ^ 2 • G2) := by
      simp only [smul_add]; abel
    rw [e, add_mul]
    exact (norm_add_le _ _).trans (add_le_add (h.rem τ hτ) (h'.rem τ hτ))

theorem Jet.mul (h : Jet F F0 F1 F2 K) (h' : Jet G G0 G1 G2 K') :
    Jet (fun τ => F τ * G τ) (F0 * G0) (F1 * G0 + F0 * G1) (F2 * G0 + F1 * G1 + F0 * G2)
      (10 * (K * K')) := by
  have hK := h.one_le
  have hK' := h'.one_le
  have hKK : 1 ≤ K * K' := one_le_mul_of_one_le_of_one_le hK hK'
  have m : ∀ {a b : A}, ‖a‖ ≤ K → ‖b‖ ≤ K' → ‖a * b‖ ≤ K * K' := fun ha hb =>
    (norm_mul_le _ _).trans (mul_le_mul ha hb (norm_nonneg _) (by linarith))
  refine ⟨by linarith, (m h.h0 h'.h0).trans (by linarith), ?_, ?_, fun τ hτ => ?_⟩
  · refine (norm_add_le _ _).trans ?_
    linarith [m h.h1 h'.h0, m h.h0 h'.h1]
  · refine (norm_add_le _ _).trans ?_
    have := norm_add_le (F2 * G0) (F1 * G1)
    linarith [m h.h2 h'.h0, m h.h1 h'.h1, m h.h0 h'.h2]
  · obtain ⟨t0, t1⟩ := hτ
    set r := F τ - F0 - τ • F1 - τ ^ 2 • F2 with hr
    set r' := G τ - G0 - τ • G1 - τ ^ 2 • G2 with hr'
    have hrn : ‖r‖ ≤ K * τ ^ 3 := h.rem τ ⟨t0, t1⟩
    have hrn' : ‖r'‖ ≤ K' * τ ^ 3 := h'.rem τ ⟨t0, t1⟩
    have t3 : 0 ≤ τ ^ 3 := by positivity
    have t31 : τ ^ 3 ≤ 1 := pow_le_one₀ t0 t1
    have t2 : 0 ≤ τ ^ 2 := by positivity
    have t21 : τ ^ 2 ≤ 1 := pow_le_one₀ t0 t1
    have t43 : τ ^ 4 ≤ τ ^ 3 := pow_le_pow_of_le_one t0 t1 (by norm_num)
    have ns : ∀ {a : A} {c B : ℝ}, 0 ≤ c → c ≤ 1 → ‖a‖ ≤ B → ‖c • a‖ ≤ B := by
      intro a c B hc hc1 ha
      rw [norm_smul, Real.norm_of_nonneg hc]
      nlinarith [norm_nonneg a]
    have hP : ‖F0 + τ • F1 + τ ^ 2 • F2‖ ≤ 3 * K := by
      refine (norm_add₃_le).trans ?_
      linarith [h.h0, ns t0 t1 h.h1, ns t2 t21 h.h2]
    have hG : ‖G τ‖ ≤ 4 * K' := by
      have e : G τ = (G0 + τ • G1 + τ ^ 2 • G2) + r' := by rw [hr']; abel
      rw [e]
      refine (norm_add_le _ _).trans ?_
      have := norm_add₃_le (a := G0) (b := τ • G1) (c := τ ^ 2 • G2)
      nlinarith [h'.h0, ns t0 t1 h'.h1, ns t2 t21 h'.h2]
    have e : F τ * G τ - F0 * G0 - τ • (F1 * G0 + F0 * G1)
        - τ ^ 2 • (F2 * G0 + F1 * G1 + F0 * G2)
        = r * G τ + (F0 + τ • F1 + τ ^ 2 • F2) * r'
          + (τ ^ 3 • (F1 * G2 + F2 * G1) + τ ^ 4 • (F2 * G2)) := by
      have eF : F τ = (F0 + τ • F1 + τ ^ 2 • F2) + r := by rw [hr]; abel
      have eG : r' = G τ - (G0 + τ • G1 + τ ^ 2 • G2) := by rw [hr']; abel
      rw [eG, mul_sub]
      conv_lhs => rw [eF]
      simp only [add_mul, mul_add, smul_add, smul_mul_assoc, mul_smul_comm, smul_smul]
      have p1 : τ * τ = τ ^ 2 := by ring
      have p2 : τ * τ ^ 2 = τ ^ 3 := by ring
      have p3 : τ ^ 2 * τ = τ ^ 3 := by ring
      have p4 : τ ^ 2 * τ ^ 2 = τ ^ 4 := by ring
      simp only [p1, p2, p3, p4]
      abel
    rw [e]
    have b1 : ‖r * G τ‖ ≤ (K * τ ^ 3) * (4 * K') :=
      (norm_mul_le _ _).trans (mul_le_mul hrn hG (norm_nonneg _) (by positivity))
    have b2 : ‖(F0 + τ • F1 + τ ^ 2 • F2) * r'‖ ≤ (3 * K) * (K' * τ ^ 3) :=
      (norm_mul_le _ _).trans (mul_le_mul hP hrn' (norm_nonneg _) (by positivity))
    have b3 : ‖τ ^ 3 • (F1 * G2 + F2 * G1)‖ ≤ τ ^ 3 * (2 * (K * K')) := by
      rw [norm_smul, Real.norm_of_nonneg t3]
      refine mul_le_mul_of_nonneg_left ((norm_add_le _ _).trans ?_) t3
      linarith [m h.h1 h'.h2, m h.h2 h'.h1]
    have b4 : ‖τ ^ 4 • (F2 * G2)‖ ≤ τ ^ 3 * (K * K') := by
      rw [norm_smul, Real.norm_of_nonneg (by positivity)]
      exact mul_le_mul t43 (m h.h2 h'.h2) (norm_nonneg _) t3
    have c1 := norm_add_le (r * G τ + (F0 + τ • F1 + τ ^ 2 • F2) * r')
      (τ ^ 3 • (F1 * G2 + F2 * G1) + τ ^ 4 • (F2 * G2))
    have c2 := norm_add_le (r * G τ) ((F0 + τ • F1 + τ ^ 2 • F2) * r')
    have c3 := norm_add_le (τ ^ 3 • (F1 * G2 + F2 * G1)) (τ ^ 4 • (F2 * G2))
    linarith

theorem Jet.map {B : Type*} [NormedRing B] [NormedAlgebra ℝ B] (φ : A →ₗ[ℝ] B) {C : ℝ}
    (hC : 1 ≤ C) (hφ : ∀ a, ‖φ a‖ ≤ C * ‖a‖) (h : Jet F F0 F1 F2 K) :
    Jet (fun τ => φ (F τ)) (φ F0) (φ F1) (φ F2) (C * K) := by
  have m : ∀ {a : A} {b : ℝ}, ‖a‖ ≤ b → ‖φ a‖ ≤ C * b := fun ha =>
    (hφ _).trans (mul_le_mul_of_nonneg_left ha (by linarith))
  refine ⟨one_le_mul_of_one_le_of_one_le hC h.one_le, m h.h0, m h.h1, m h.h2, fun τ hτ => ?_⟩
  have := m (h.rem τ hτ)
  rw [map_sub, map_sub, map_sub, map_smul, map_smul] at this
  rwa [mul_assoc]

end jets

/-- An observable of the wire together with its first and second variation along a slab. -/
structure IsObs {N : ℕ} {A : Type*} [NormedRing A] [NormedAlgebra ℝ A]
    (X : Noise N → TransferMatrix N) (F : TransferMatrix N → A)
    (F1 F2 : TransferMatrix N → Noise N → A) (c : ℝ) (p : ℕ) : Prop where
  one_le : 1 ≤ c
  cont : Continuous F
  cont1 : ∀ ξ, Continuous fun M => F1 M ξ
  cont2 : ∀ ξ, Continuous fun M => F2 M ξ
  lin : ∀ M, ∃ L : Noise N →ₗ[ℝ] A, ∀ ξ, F1 M ξ = L ξ
  quad : ∀ M, ∃ B : Noise N →ₗ[ℝ] Noise N →ₗ[ℝ] A, ∀ ξ, F2 M ξ = B ξ ξ
  jet : ∀ M, PseudoUnitary M → ∀ ξ,
    Jet (fun τ : ℝ => F (NormedSpace.exp (τ • X ξ) * M)) (F M) (F1 M ξ) (F2 M ξ)
      (c * (1 + ‖X ξ‖) ^ p)

namespace IsObs
variable {N : ℕ} {A : Type*} [NormedRing A] [NormedAlgebra ℝ A] {X : Noise N → TransferMatrix N}
  {F G : TransferMatrix N → A} {F1 F2 G1 G2 : TransferMatrix N → Noise N → A} {c c' : ℝ} {p p' : ℕ}

theorem const_one_le (hc : 1 ≤ c) (M : TransferMatrix N) (p : ℕ) : 1 ≤ c * (1 + ‖M‖) ^ p :=
  one_le_mul_of_one_le_of_one_le hc (one_le_pow₀ (by linarith [norm_nonneg M]))

theorem mono (h : IsObs X F F1 F2 c p) (hc : c ≤ c') (hp : p ≤ p') : IsObs X F F1 F2 c' p' where
  one_le := h.one_le.trans hc
  cont := h.cont
  cont1 := h.cont1
  cont2 := h.cont2
  lin := h.lin
  quad := h.quad
  jet M hM ξ := (h.jet M hM ξ).mono (by
    have h1 : 1 ≤ 1 + ‖X ξ‖ := by linarith [norm_nonneg (X ξ)]
    exact mul_le_mul hc (pow_le_pow_right₀ h1 hp) (by positivity)
      (by linarith [h.one_le]))

theorem const (a : A) (hc : 1 ≤ c) (ha : ‖a‖ ≤ c) :
    IsObs X (fun _ => a) (fun _ _ => 0) (fun _ _ => 0) c 0 where
  one_le := hc
  cont := continuous_const
  cont1 _ := continuous_const
  cont2 _ := continuous_const
  lin _ := ⟨0, fun _ => rfl⟩
  quad _ := ⟨0, fun _ => rfl⟩
  jet M hM ξ := by simpa using Jet.const a hc ha

theorem add (h : IsObs X F F1 F2 c p) (h' : IsObs X G G1 G2 c' p) :
    IsObs X (fun M => F M + G M) (fun M ξ => F1 M ξ + G1 M ξ) (fun M ξ => F2 M ξ + G2 M ξ)
      (c + c') p where
  one_le := by linarith [h.one_le, h'.one_le]
  cont := h.cont.add h'.cont
  cont1 ξ := (h.cont1 ξ).add (h'.cont1 ξ)
  cont2 ξ := (h.cont2 ξ).add (h'.cont2 ξ)
  lin M := by
    obtain ⟨L, hL⟩ := h.lin M
    obtain ⟨L', hL'⟩ := h'.lin M
    exact ⟨L + L', fun ξ => by simp [hL, hL']⟩
  quad M := by
    obtain ⟨L, hL⟩ := h.quad M
    obtain ⟨L', hL'⟩ := h'.quad M
    exact ⟨L + L', fun ξ => by simp [hL, hL']⟩
  jet M hM ξ := by
    rw [add_mul]
    exact (h.jet M hM ξ).add (h'.jet M hM ξ)

theorem mul (h : IsObs X F F1 F2 c p) (h' : IsObs X G G1 G2 c' p') :
    IsObs X (fun M => F M * G M) (fun M ξ => F1 M ξ * G M + F M * G1 M ξ)
      (fun M ξ => F2 M ξ * G M + F1 M ξ * G1 M ξ + F M * G2 M ξ) (10 * (c * c')) (p + p') where
  one_le := by
    have := one_le_mul_of_one_le_of_one_le h.one_le h'.one_le
    linarith
  cont := h.cont.mul h'.cont
  cont1 ξ := ((h.cont1 ξ).mul h'.cont).add (h.cont.mul (h'.cont1 ξ))
  cont2 ξ := (((h.cont2 ξ).mul h'.cont).add ((h.cont1 ξ).mul (h'.cont1 ξ))).add
    (h.cont.mul (h'.cont2 ξ))
  lin M := by
    obtain ⟨L, hL⟩ := h.lin M
    obtain ⟨L', hL'⟩ := h'.lin M
    exact ⟨(LinearMap.mulRight ℝ (G M)).comp L + (LinearMap.mulLeft ℝ (F M)).comp L',
      fun ξ => by simp [hL, hL']⟩
  quad M := by
    obtain ⟨L, hL⟩ := h.lin M
    obtain ⟨L', hL'⟩ := h'.lin M
    obtain ⟨B, hB⟩ := h.quad M
    obtain ⟨B', hB'⟩ := h'.quad M
    exact ⟨B.compr₂ (LinearMap.mulRight ℝ (G M)) + (LinearMap.mul ℝ A).compl₁₂ L L'
      + B'.compr₂ (LinearMap.mulLeft ℝ (F M)), fun ξ => by simp [hL, hL', hB, hB']⟩
  jet M hM ξ := by
    refine ((h.jet M hM ξ).mul (h'.jet M hM ξ)).mono (le_of_eq ?_)
    rw [pow_add]; ring

theorem left_mul (a : A) (ha : ‖a‖ ≤ 1) (h : IsObs X F F1 F2 c p) :
    IsObs X (fun M => a * F M) (fun M ξ => a * F1 M ξ) (fun M ξ => a * F2 M ξ) c p where
  one_le := h.one_le
  cont := continuous_const.mul h.cont
  cont1 ξ := continuous_const.mul (h.cont1 ξ)
  cont2 ξ := continuous_const.mul (h.cont2 ξ)
  lin M := by
    obtain ⟨L, hL⟩ := h.lin M
    exact ⟨(LinearMap.mulLeft ℝ a).comp L, fun ξ => by simp [hL]⟩
  quad M := by
    obtain ⟨B, hB⟩ := h.quad M
    exact ⟨B.compr₂ (LinearMap.mulLeft ℝ a), fun ξ => by simp [hB]⟩
  jet M hM ξ := by
    have := (h.jet M hM ξ).map (LinearMap.mulLeft ℝ a) le_rfl fun b => by
      rw [one_mul]
      exact (norm_mul_le _ _).trans (mul_le_of_le_one_left (norm_nonneg _) ha)
    simpa using this

theorem map {B : Type*} [NormedRing B] [NormedAlgebra ℝ B] (φ : A →ₗ[ℝ] B) {C : ℝ}
    (hC : 1 ≤ C) (hφ : ∀ a, ‖φ a‖ ≤ C * ‖a‖) (h : IsObs X F F1 F2 c p) :
    IsObs X (fun M => φ (F M)) (fun M ξ => φ (F1 M ξ)) (fun M ξ => φ (F2 M ξ)) (C * c) p := by
  have hc : Continuous φ := (φ.mkContinuous C hφ).continuous
  refine ⟨one_le_mul_of_one_le_of_one_le hC h.one_le, hc.comp h.cont,
    fun ξ => hc.comp (h.cont1 ξ), fun ξ => hc.comp (h.cont2 ξ), fun M => ?_, fun M => ?_,
    fun M hM ξ => ?_⟩
  · obtain ⟨L, hL⟩ := h.lin M
    exact ⟨φ.comp L, fun ξ => by simp [hL]⟩
  · obtain ⟨L, hL⟩ := h.quad M
    exact ⟨L.compr₂ φ, fun ξ => by simp [hL]⟩
  · rw [mul_assoc]
    exact (h.jet M hM ξ).map φ hC hφ

/-- Rewriting the functions of an observable. -/
theorem congr {F' : TransferMatrix N → A} {F1' F2' : TransferMatrix N → Noise N → A}
    (h : IsObs X F F1 F2 c p) (e : ∀ M, F M = F' M) (e1 : ∀ M ξ, F1 M ξ = F1' M ξ)
    (e2 : ∀ M ξ, F2 M ξ = F2' M ξ) : IsObs X F' F1' F2' c p := by
  obtain rfl : F = F' := funext e
  obtain rfl : F1 = F1' := funext fun M => funext (e1 M)
  obtain rfl : F2 = F2' := funext fun M => funext (e2 M)
  exact h

theorem bound (h : IsObs X F F1 F2 c p) (hX : X 0 = 0) {M : TransferMatrix N}
    (hM : PseudoUnitary M) : ‖F M‖ ≤ c := by
  have := (h.jet M hM 0).h0
  simpa [hX] using this

end IsObs

end Wire

end ModJets

section ModEngine

/-! Expectations along the discrete wire: Fubini and the one step expansion. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

instance instProbNoise (N : ℕ) : IsProbabilityMeasure (noiseLaw N) := noise_isProbabilityMeasure N

/-- Law of `j` independent slabs. -/
noncomputable abbrev wlaw (N j : ℕ) : Measure (Fin j → Noise N) :=
  Measure.pi fun _ : Fin j => noiseLaw N

/-- Expectation over a wire of `j` slabs of strength `τ`. -/
noncomputable def EV {A : Type*} [NormedAddCommGroup A] [NormedSpace ℝ A]
    (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ) (f : TransferMatrix N → A) : A :=
  ∫ ω, f (wire X τ j ω) ∂wlaw N j

/-- What the engine needs from a slab generator. -/
structure Slab (X : Noise N → TransferMatrix N) : Prop where
  lin : ∃ L : Noise N →ₗ[ℝ] TransferMatrix N, ∀ ξ, X ξ = L ξ
  cons : ∀ ξ, Conserving (X ξ)

theorem Gen.slab {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X) :
    Slab X := ⟨h.lin, h.cons⟩

namespace Slab
variable {X : Noise N → TransferMatrix N}

theorem cont (h : Slab X) : Continuous X := by
  obtain ⟨L, hL⟩ := h.lin
  rw [show X = L from funext hL]
  exact L.continuous_of_finiteDimensional

theorem zero (h : Slab X) : X 0 = 0 := by
  obtain ⟨L, hL⟩ := h.lin
  rw [hL, map_zero]

theorem pu (h : Slab X) (τ : ℝ) (j : ℕ) (ω : Fin j → Noise N) : PseudoUnitary (wire X τ j ω) :=
  wire_pseudoUnitary h.cons τ j ω

theorem pu_exp (h : Slab X) (τ : ℝ) (ξ : Noise N) {M : TransferMatrix N} (hM : PseudoUnitary M) :
    PseudoUnitary (NormedSpace.exp (τ • X ξ) * M) :=
  (exp_smul_pseudoUnitary (h.cons ξ) τ).mul hM

theorem cont_exp (h : Slab X) (τ : ℝ) : Continuous fun ξ => NormedSpace.exp (τ • X ξ) := by
  have := continuous_wire h.cont τ 1
  have e : (fun ξ => NormedSpace.exp (τ • X ξ)) = fun ξ => wire X τ 1 (fun _ => ξ) := by
    funext ξ; simp [wire]
  rw [e]
  exact this.comp (continuous_pi fun _ => continuous_id)

end Slab

/-- Continuous functions that are bounded on the group. -/
structure Bd {A : Type*} [NormedAddCommGroup A] (F : TransferMatrix N → A) (c : ℝ) : Prop where
  cont : Continuous F
  bd : ∀ M, PseudoUnitary M → ‖F M‖ ≤ c

/-- Moments of the norm of the slab generator. -/
noncomputable def mom (X : Noise N → TransferMatrix N) (p : ℕ) : ℝ :=
  ∫ ξ, (1 + ‖X ξ‖) ^ p ∂noiseLaw N

/-- Sum over the noise directions of the second variation. -/
noncomputable def gen {A : Type*} [AddCommMonoid A] (F2 : TransferMatrix N → Noise N → A)
    (M : TransferMatrix N) : A := ∑ k, F2 M (ek k)

section
variable {A : Type*} [NormedAddCommGroup A] [NormedSpace ℝ A]
  {X : Noise N → TransferMatrix N} {F G : TransferMatrix N → A} {c c' : ℝ}

omit [NormedSpace ℝ A] in
theorem Bd.integrable (h : Bd F c) (hX : Slab X) (τ : ℝ) (j : ℕ) :
    Integrable (fun ω => F (wire X τ j ω)) (wlaw N j) := by
  refine Integrable.of_bound (C := c) ?_ (Eventually.of_forall fun ω => h.bd _ (hX.pu τ j ω))
  exact (h.cont.comp (continuous_wire hX.cont τ j)).aestronglyMeasurable

omit [NormedSpace ℝ A] in
theorem Bd.integrable_slab (h : Bd F c) (hX : Slab X) (τ : ℝ) {M : TransferMatrix N}
    (hM : PseudoUnitary M) :
    Integrable (fun ξ => F (NormedSpace.exp (τ • X ξ) * M)) (noiseLaw N) := by
  refine Integrable.of_bound (C := c) ?_ (Eventually.of_forall fun ξ => h.bd _ (hX.pu_exp τ ξ hM))
  exact (h.cont.comp ((hX.cont_exp τ).mul continuous_const)).aestronglyMeasurable

theorem EV_zero [CompleteSpace A] (F : TransferMatrix N → A) (τ : ℝ) : EV X τ 0 F = F 1 := by
  unfold EV
  simp [wire]

/-- Splitting off the last slab. -/
theorem EV_succ (h : Bd F c) (hX : Slab X) (τ : ℝ) (j : ℕ) :
    EV X τ (j + 1) F
      = ∫ ω, (∫ ξ, F (NormedSpace.exp (τ • X ξ) * wire X τ j ω) ∂noiseLaw N) ∂wlaw N j
    ∧ Integrable (fun ω => ∫ ξ, F (NormedSpace.exp (τ • X ξ) * wire X τ j ω) ∂noiseLaw N)
        (wlaw N j) := by
  have mp := measurePreserving_piFinSuccAbove (fun _ : Fin (j + 1) => noiseLaw N) (Fin.last j)
  set e := MeasurableEquiv.piFinSuccAbove (fun _ : Fin (j + 1) => Noise N) (Fin.last j) with he
  let g : Noise N × (Fin j → Noise N) → A :=
    fun q => F (NormedSpace.exp (τ • X q.1) * wire X τ j q.2)
  have hg : ∀ ω : Fin (j + 1) → Noise N, F (wire X τ (j + 1) ω) = g (e ω) := by
    intro ω
    simp only [g, he, wire, MeasurableEquiv.piFinSuccAbove_apply]
    congr 3
    funext i
    simp [Fin.insertNthEquiv, Fin.init]
  have hgi : Integrable g ((noiseLaw N).prod (wlaw N j)) := by
    refine Integrable.of_bound (C := c) ?_
      (Eventually.of_forall fun q => h.bd _ (hX.pu_exp τ q.1 (hX.pu τ j q.2)))
    refine (h.cont.comp (((hX.cont_exp τ).comp continuous_fst).mul
      ((continuous_wire hX.cont τ j).comp continuous_snd))).aestronglyMeasurable
  constructor
  · unfold EV
    simp only [hg]
    have := mp.integral_comp' (g := g)
    rw [this, integral_prod_symm _ hgi]
  · exact hgi.integral_prod_right

theorem EV_add (hF : Bd F c) (hG : Bd G c') (hX : Slab X) (τ : ℝ) (j : ℕ) :
    EV X τ j (fun M => F M + G M) = EV X τ j F + EV X τ j G :=
  integral_add (hF.integrable hX τ j) (hG.integrable hX τ j)

theorem EV_sub (hF : Bd F c) (hG : Bd G c') (hX : Slab X) (τ : ℝ) (j : ℕ) :
    EV X τ j (fun M => F M - G M) = EV X τ j F - EV X τ j G :=
  integral_sub (hF.integrable hX τ j) (hG.integrable hX τ j)

theorem EV_smul (r : ℝ) (F : TransferMatrix N → A) (τ : ℝ) (j : ℕ) :
    EV X τ j (fun M => r • F M) = r • EV X τ j F :=
  integral_smul r _

theorem EV_const [CompleteSpace A] (a : A) (τ : ℝ) (j : ℕ) : EV X τ j (fun _ => a) = a := by
  unfold EV; simp

theorem EV_congr {F G : TransferMatrix N → A} (hX : Slab X)
    (h : ∀ M, PseudoUnitary M → F M = G M) (τ : ℝ) (j : ℕ) : EV X τ j F = EV X τ j G :=
  integral_congr_ae (Eventually.of_forall fun ω => h _ (hX.pu τ j ω))

theorem EV_norm_le {C : ℝ} (hX : Slab X) (h : ∀ M, PseudoUnitary M → ‖F M‖ ≤ C) (τ : ℝ) (j : ℕ) :
    ‖EV X τ j F‖ ≤ C := by
  unfold EV
  refine (norm_integral_le_of_norm_le_const
    (Eventually.of_forall fun ω => h _ (hX.pu τ j ω))).trans (le_of_eq ?_)
  simp

theorem norm_EV_le_EV_norm (F : TransferMatrix N → A) (τ : ℝ) (j : ℕ) :
    ‖EV X τ j F‖ ≤ EV X τ j (fun M => ‖F M‖) :=
  norm_integral_le_integral_norm _

end

theorem EV_mono {X : Noise N → TransferMatrix N} {F G : TransferMatrix N → ℝ} {c c' : ℝ}
    (hF : Bd F c) (hG : Bd G c') (hX : Slab X) (h : ∀ M, PseudoUnitary M → F M ≤ G M) (τ : ℝ)
    (j : ℕ) : EV X τ j F ≤ EV X τ j G :=
  integral_mono (hF.integrable hX τ j) (hG.integrable hX τ j) fun ω => h _ (hX.pu τ j ω)

section step
variable {A : Type*} [NormedRing A] [NormedAlgebra ℝ A] [CompleteSpace A]
  {X : Noise N → TransferMatrix N} {F : TransferMatrix N → A}
  {F1 F2 : TransferMatrix N → Noise N → A} {c : ℝ} {p : ℕ}

omit [CompleteSpace A] in
theorem IsObs.bdd (h : IsObs X F F1 F2 c p) (hX : Slab X) : Bd F c :=
  ⟨h.cont, fun _ hM => h.bound hX.zero hM⟩

/-- Bound for the generator of an observable. -/
noncomputable def gc (X : Noise N → TransferMatrix N) (p : ℕ) : ℝ := ∑ k, (1 + ‖X (ek k)‖) ^ p

theorem gc_nonneg (X : Noise N → TransferMatrix N) (p : ℕ) : 0 ≤ gc X p :=
  Finset.sum_nonneg fun _ _ => by positivity

theorem mom_nonneg (X : Noise N → TransferMatrix N) (p : ℕ) : 0 ≤ mom X p :=
  integral_nonneg fun _ => by positivity

omit [CompleteSpace A] in
theorem IsObs.gen_bdd (h : IsObs X F F1 F2 c p) : Bd (gen F2) (c * gc X p) := by
  refine ⟨continuous_finsetSum _ fun k _ => h.cont2 (ek k), fun M hM => ?_⟩
  refine (norm_sum_le _ _).trans ?_
  rw [gc, Finset.mul_sum]
  exact Finset.sum_le_sum fun k _ => (h.jet M hM (ek k)).h2

theorem slab_step (h : IsObs X F F1 F2 c p) (hX : Slab X) {τ : ℝ} (hτ : τ ∈ Set.Icc (0 : ℝ) 1)
    {M : TransferMatrix N} (hM : PseudoUnitary M) :
    ‖(∫ ξ, F (NormedSpace.exp (τ • X ξ) * M) ∂noiseLaw N) - F M - τ ^ 2 • gen F2 M‖
      ≤ τ ^ 3 * (c * mom X p) := by
  obtain ⟨L, hL⟩ := h.lin M
  obtain ⟨B, hB⟩ := h.quad M
  obtain ⟨LX, hLX⟩ := hX.lin
  have i0 := (h.bdd hX).integrable_slab hX τ hM
  have i1 : Integrable (fun ξ => τ • F1 M ξ) (noiseLaw N) := by
    simp only [hL]; exact (integrable_linear L).smul τ
  have i2 : Integrable (fun ξ => τ ^ 2 • F2 M ξ) (noiseLaw N) := by
    simp only [hB]; exact (integrable_quadratic B).smul (τ ^ 2)
  have e1 : ∫ ξ, τ • F1 M ξ ∂noiseLaw N = 0 := by
    simp only [hL]; rw [integral_smul, integral_linear, smul_zero]
  have e2 : ∫ ξ, τ ^ 2 • F2 M ξ ∂noiseLaw N = τ ^ 2 • gen F2 M := by
    simp only [hB]; rw [integral_smul, integral_quadratic]; simp only [gen, hB]; rfl
  have key : (∫ ξ, F (NormedSpace.exp (τ • X ξ) * M) ∂noiseLaw N) - F M - τ ^ 2 • gen F2 M
      = ∫ ξ, (F (NormedSpace.exp (τ • X ξ) * M) - F M - τ • F1 M ξ - τ ^ 2 • F2 M ξ)
        ∂noiseLaw N := by
    have j0 : Integrable (fun ξ => F (NormedSpace.exp (τ • X ξ) * M) - F M) (noiseLaw N) :=
      i0.sub (integrable_const _)
    have j1 : Integrable (fun ξ => F (NormedSpace.exp (τ • X ξ) * M) - F M - τ • F1 M ξ)
      (noiseLaw N) := j0.sub i1
    rw [integral_sub j1 i2, integral_sub j0 i1, integral_sub i0 (integrable_const _), e1, e2]
    simp
  rw [key]
  have ib : Integrable (fun ξ => c * (1 + ‖X ξ‖) ^ p * τ ^ 3) (noiseLaw N) := by
    simp only [hLX]; exact ((integrable_norm_pow LX p).const_mul c).mul_const _
  refine (norm_integral_le_of_norm_le ib
    (Eventually.of_forall fun ξ => (h.jet M hM ξ).rem τ hτ)).trans (le_of_eq ?_)
  rw [integral_mul_const, integral_const_mul, mom]; ring

/-- The one step expansion of expectations. -/
theorem EV_step (h : IsObs X F F1 F2 c p) (hX : Slab X) {τ : ℝ} (hτ : τ ∈ Set.Icc (0 : ℝ) 1)
    (j : ℕ) : ‖EV X τ (j + 1) F - EV X τ j F - τ ^ 2 • EV X τ j (gen F2)‖
      ≤ τ ^ 3 * (c * mom X p) := by
  obtain ⟨e, i⟩ := EV_succ (h.bdd hX) hX τ j
  have ig := (h.gen_bdd).integrable hX τ j
  have j0 : Integrable (fun ω => (∫ ξ, F (NormedSpace.exp (τ • X ξ) * wire X τ j ω) ∂noiseLaw N)
    - F (wire X τ j ω)) (wlaw N j) := i.sub ((h.bdd hX).integrable hX τ j)
  have j1 : Integrable (fun ω => τ ^ 2 • gen F2 (wire X τ j ω)) (wlaw N j) := ig.smul (τ ^ 2)
  rw [e]
  unfold EV
  rw [← integral_smul, ← integral_sub i ((h.bdd hX).integrable hX τ j), ← integral_sub j0 j1]
  refine (norm_integral_le_of_norm_le_const (C := τ ^ 3 * (c * mom X p))
    (Eventually.of_forall fun ω => slab_step h hX hτ (hX.pu τ j ω))).trans (le_of_eq ?_)
  simp

end step

end Wire

end ModEngine

section ModWordObs

/-! Traces of words as observables of the wire. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

theorem Vf_lin (Q : TransferMatrix N) {X : Noise N → TransferMatrix N} (hX : Slab X) :
    ∃ L : Noise N →ₗ[ℝ] TransferMatrix N, ∀ ξ, Vf Q (X ξ) = L ξ := by
  obtain ⟨L, hL⟩ := hX.lin
  refine ⟨⟨⟨fun ξ => Vf Q (L ξ), fun ξ η => ?_⟩, fun a ξ => ?_⟩, fun ξ => by simp [hL]⟩
  · simp only [Vf, map_add, conjTranspose_add, Matrix.mul_add, Matrix.add_mul, smul_add]; abel
  · simp only [Vf, map_smul, conjTranspose_smul, Matrix.mul_smul, Matrix.smul_mul, star_trivial,
      RingHom.id_apply, ← smul_add]
    rw [smul_comm]

theorem V2f_quad (Q : TransferMatrix N) {X : Noise N → TransferMatrix N} (hX : Slab X) :
    ∃ B : Noise N →ₗ[ℝ] Noise N →ₗ[ℝ] TransferMatrix N, ∀ ξ, V2f Q (X ξ) = B ξ ξ := by
  obtain ⟨L, hL⟩ := hX.lin
  obtain ⟨V, hV⟩ := Vf_lin Q hX
  let Ls : Noise N →ₗ[ℝ] TransferMatrix N :=
    { toFun := fun ξ => (L ξ)ᴴ
      map_add' := fun ξ η => by simp
      map_smul' := fun a ξ => by simp }
  let m := LinearMap.mul ℝ (TransferMatrix N)
  let q := (1 / 4 : ℂ)
  refine ⟨((m.compl₁₂ ((LinearMap.mulLeft ℝ (1 - Q)).comp L) V)
    - (m.compl₁₂ V ((LinearMap.mulRight ℝ (1 + Q)).comp L))
    + (m.compl₁₂ V ((LinearMap.mulRight ℝ (1 - Q)).comp Ls))
    - (m.compl₁₂ ((LinearMap.mulLeft ℝ (1 + Q)).comp Ls) V)).compr₂
      (LinearMap.mulLeft ℝ (q • (1 : TransferMatrix N))), fun ξ => ?_⟩
  simp only [V2f, hV]
  simp [m, q, Ls, hL, Matrix.mul_assoc]

theorem continuous_Vf_Qm (Y : TransferMatrix N) :
    Continuous fun M : TransferMatrix N => Vf (Qm M) Y := by
  have a : Continuous fun M : TransferMatrix N => 1 - Qm M := continuous_const.sub continuous_Qm
  have b : Continuous fun M : TransferMatrix N => 1 + Qm M := continuous_const.add continuous_Qm
  have c : Continuous fun _ : TransferMatrix N => Y := continuous_const
  have c' : Continuous fun _ : TransferMatrix N => Yᴴ := continuous_const
  unfold Vf
  exact (((a.mul c).mul b).add ((b.mul c').mul a)).const_smul (1 / 2 : ℂ)

/-- `Q` as a matrix valued observable. -/
theorem isObs_Qm {X : Noise N → TransferMatrix N} (hX : Slab X) :
    IsObs X (fun M => Qm M) (fun M ξ => Vf (Qm M) (X ξ)) (fun M ξ => V2f (Qm M) (X ξ)) 16 3 where
  one_le := by norm_num
  cont := continuous_Qm
  cont1 ξ := continuous_Vf_Qm _
  cont2 ξ := by
    have hV := continuous_Vf_Qm (N := N) (X ξ)
    have a : Continuous fun M : TransferMatrix N => 1 - Qm M := continuous_const.sub continuous_Qm
    have b : Continuous fun M : TransferMatrix N => 1 + Qm M := continuous_const.add continuous_Qm
    have c : Continuous fun _ : TransferMatrix N => X ξ := continuous_const
    have c' : Continuous fun _ : TransferMatrix N => (X ξ)ᴴ := continuous_const
    unfold V2f
    exact (((((a.mul c).mul hV).sub ((hV.mul c).mul b)).add ((hV.mul c').mul a)).sub
      ((b.mul c').mul hV)).const_smul (1 / 4 : ℂ)
  lin M := Vf_lin _ hX
  quad M := V2f_quad _ hX
  jet M _ ξ := jet_Qm_explicit M (X ξ)

/-- Constant for word observables. -/
noncomputable def cW (m : ℕ) : ℝ := 160 ^ m

/-- Words as matrix valued observables. -/
theorem isObs_Wd {X : Noise N → TransferMatrix N} (hX : Slab X) {l : List (Option (Chan N → ℂ))}
    (hl : Nz l) : IsObs X (fun M => Wd (Qm M) l) (fun M ξ => Wd1 (Qm M) (Vf (Qm M) (X ξ)) l)
      (fun M ξ => Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l) (cW (cnt l)) (3 * cnt l) := by
  induction l with
  | nil =>
      simpa [Wd1, Wd2, cW] using
        IsObs.const (X := X) (1 : TransferMatrix N) (c := 1) le_rfl norm_one_le
  | cons a l ih =>
      cases a with
      | none =>
          have := ((isObs_Qm hX).mul (ih hl.tail))
          refine (this.congr (fun M => ?_) (fun M ξ => ?_) (fun M ξ => ?_)).mono (le_of_eq ?_)
            (le_of_eq ?_)
          · simp
          · simp [Wd1]
          · simp [Wd2]
          · simp only [cW, cnt_none, pow_succ]; ring
          · simp only [cnt_none]; ring
      | some d =>
          have hd : ‖(diagonal d : TransferMatrix N)‖ ≤ 1 := by
            rw [Matrix.l2_opNorm_diagonal]; exact hl d List.mem_cons_self
          refine ((ih hl.tail).left_mul (diagonal d) hd).congr (fun M => ?_) (fun M ξ => ?_)
            (fun M ξ => ?_)
          · simp
          · simp [Wd1]
          · simp [Wd2]

/-- The trace as a real linear functional. -/
noncomputable def trL (N : ℕ) : TransferMatrix N →ₗ[ℝ] ℂ :=
  (traceLinearMap (Chan N) ℂ ℂ).restrictScalars ℝ

@[simp] theorem trL_apply (A : TransferMatrix N) : trL N A = trace A := rfl

/-- `Tr (K · word)` as an observable. -/
theorem isObs_KW {X : Noise N → TransferMatrix N} (hX : Slab X) (hN : N ≠ 0) (K : TransferMatrix N)
    (hK : ‖K‖ ≤ 1) {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    IsObs X (fun M => trace (K * Wd (Qm M) l))
      (fun M ξ => trace (K * Wd1 (Qm M) (Vf (Qm M) (X ξ)) l))
      (fun M ξ => trace (K * Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l))
      (2 * N * cW (cnt l)) (3 * cnt l) := by
  have hN' : (1 : ℝ) ≤ N := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hN
  exact ((isObs_Wd hX hl).left_mul K hK).map (trL N) (C := 2 * N) (by linarith)
    fun a => by simpa using norm_trace_le a

/-- Traces of words as observables. -/
theorem isObs_tw {X : Noise N → TransferMatrix N} (hX : Slab X) (hN : N ≠ 0)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    IsObs X (fun M => tw (Qm M) l)
      (fun M ξ => trace (Wd1 (Qm M) (Vf (Qm M) (X ξ)) l))
      (fun M ξ => trace (Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l))
      (2 * N * cW (cnt l)) (3 * cnt l) := by
  have := isObs_KW hX hN 1 norm_one_le hl
  simpa [tw] using this

theorem gen_tw {X : Noise N → TransferMatrix N} (M : TransferMatrix N) (l) :
    gen (fun M ξ => trace (Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l)) M
      = LW X (Qm M) l := rfl

end Wire

end ModWordObs

section ModFourth

/-! Calculus of fourth central moments along the wire. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

namespace Bd
variable {A : Type*} [NormedRing A] {F G : TransferMatrix N → A} {c c' : ℝ}

theorem nonneg (h : Bd F c) : 0 ≤ c := (norm_nonneg _).trans (h.bd 1 PseudoUnitary.one)

theorem const (a : A) : Bd (fun _ : TransferMatrix N => a) ‖a‖ := ⟨continuous_const, fun _ _ => le_rfl⟩

theorem mono (h : Bd F c) (hc : c ≤ c') : Bd F c' := ⟨h.cont, fun M hM => (h.bd M hM).trans hc⟩

theorem add (h : Bd F c) (h' : Bd G c') : Bd (fun M => F M + G M) (c + c') :=
  ⟨h.cont.add h'.cont, fun M hM => (norm_add_le _ _).trans (add_le_add (h.bd M hM) (h'.bd M hM))⟩

theorem sub (h : Bd F c) (h' : Bd G c') : Bd (fun M => F M - G M) (c + c') :=
  ⟨h.cont.sub h'.cont, fun M hM => (norm_sub_le _ _).trans (add_le_add (h.bd M hM) (h'.bd M hM))⟩

theorem mul (h : Bd F c) (h' : Bd G c') : Bd (fun M => F M * G M) (c * c') :=
  ⟨h.cont.mul h'.cont, fun M hM => (norm_mul_le _ _).trans
    (mul_le_mul (h.bd M hM) (h'.bd M hM) (norm_nonneg _) h.nonneg)⟩

theorem norm (h : Bd F c) : Bd (fun M => ‖F M‖) c :=
  ⟨h.cont.norm, fun M hM => by simpa using h.bd M hM⟩

theorem const_mul (a : A) (h : Bd F c) : Bd (fun M => a * F M) (‖a‖ * c) := (const a).mul h

theorem mul_const (a : A) (h : Bd F c) : Bd (fun M => F M * a) (c * ‖a‖) := h.mul (const a)

theorem pow {F : TransferMatrix N → ℝ} {c : ℝ} (h : Bd F c) (n : ℕ) :
    Bd (fun M => F M ^ n) (c ^ n) :=
  ⟨h.cont.pow n, fun M hM => by
    rw [norm_pow]; exact pow_le_pow_left₀ (norm_nonneg _) (h.bd M hM) n⟩

theorem re {F : TransferMatrix N → ℂ} {c : ℝ} (h : Bd F c) : Bd (fun M => (F M).re) c :=
  ⟨Complex.continuous_re.comp h.cont, fun M hM =>
    (Complex.abs_re_le_norm _).trans (h.bd M hM)⟩

theorem im {F : TransferMatrix N → ℂ} {c : ℝ} (h : Bd F c) : Bd (fun M => (F M).im) c :=
  ⟨Complex.continuous_im.comp h.cont, fun M hM =>
    (Complex.abs_im_le_norm _).trans (h.bd M hM)⟩

end Bd

section real
variable {X : Noise N → TransferMatrix N} {F G : TransferMatrix N → ℝ} {c c' : ℝ}

theorem EV_nonneg (hX : Slab X) (h : ∀ M, PseudoUnitary M → 0 ≤ F M) (τ : ℝ) (j : ℕ) :
    0 ≤ EV X τ j F := integral_nonneg fun ω => h _ (hX.pu τ j ω)

theorem EV_const_mul (a : ℝ) (F : TransferMatrix N → ℝ) (τ : ℝ) (j : ℕ) :
    EV X τ j (fun M => a * F M) = a * EV X τ j F := integral_const_mul a _

/-- Jensen for the square. -/
theorem EV_sq_le (hF : Bd F c) (hX : Slab X) (τ : ℝ) (j : ℕ) :
    (EV X τ j F) ^ 2 ≤ EV X τ j (fun M => F M ^ 2) := by
  set m := EV X τ j F with hm
  have h0 : 0 ≤ EV X τ j (fun M => (F M - m) ^ 2) := EV_nonneg hX (fun M _ => sq_nonneg _) τ j
  have e : EV X τ j (fun M => (F M - m) ^ 2) = EV X τ j (fun M => F M ^ 2) - m ^ 2 := by
    have e1 : (fun M => (F M - m) ^ 2) = fun M => (F M ^ 2 - (2 * m) * F M) + m ^ 2 := by
      funext M; ring
    rw [e1, EV_add ((hF.pow 2).sub (hF.const_mul (2 * m))) (Bd.const (m ^ 2)) hX,
      EV_sub (hF.pow 2) (hF.const_mul (2 * m)) hX, EV_const_mul, EV_const, ← hm]
    ring
  linarith

theorem EV_pow4_le (hF : Bd F c) (hX : Slab X) (τ : ℝ) (j : ℕ) :
    (EV X τ j F) ^ 4 ≤ EV X τ j (fun M => F M ^ 4) := by
  have h1 := EV_sq_le hF hX τ j
  have h2 := EV_sq_le (hF.pow 2) hX τ j
  have h3 : ((EV X τ j F) ^ 2) ^ 2 ≤ (EV X τ j fun M => F M ^ 2) ^ 2 :=
    pow_le_pow_left₀ (sq_nonneg _) h1 2
  calc (EV X τ j F) ^ 4 = ((EV X τ j F) ^ 2) ^ 2 := by ring
    _ ≤ _ := h3
    _ ≤ _ := h2
    _ = _ := by congr 1; funext M; ring

end real

theorem add_pow4_le {x y : ℝ} : (x + y) ^ 4 ≤ 8 * (x ^ 4 + y ^ 4) := by
  nlinarith [sq_nonneg (x - y), sq_nonneg (x + y), sq_nonneg (x ^ 2 - y ^ 2),
    mul_nonneg (sq_nonneg (x - y)) (sq_nonneg (x + y)), sq_nonneg (x * (x - y)),
    sq_nonneg (y * (x - y)), sq_nonneg (x * y)]

/-- Fourth central moment of a complex observable. -/
noncomputable def V4 (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ) (f : TransferMatrix N → ℂ) :
    ℝ := EV X τ j (fun M => ‖f M - EV X τ j f‖ ^ 4)

section V4
variable {X : Noise N → TransferMatrix N} {f g : TransferMatrix N → ℂ} {c c' : ℝ}

theorem V4_nonneg (hX : Slab X) (τ : ℝ) (j : ℕ) : 0 ≤ V4 X τ j f :=
  EV_nonneg hX (fun _ _ => by positivity) τ j

theorem V4_le_center (hf : Bd f c) (hX : Slab X) (τ : ℝ) (j : ℕ) (a : ℂ) :
    V4 X τ j f ≤ 16 * EV X τ j (fun M => ‖f M - a‖ ^ 4) := by
  have hfa := (hf.sub (Bd.const a)).norm
  have h1 : ‖a - EV X τ j f‖ ^ 4 ≤ EV X τ j (fun M => ‖f M - a‖ ^ 4) := by
    have e : EV X τ j f - a = EV X τ j (fun M => f M - a) := by
      rw [EV_sub hf (Bd.const a) hX, EV_const]
    rw [norm_sub_rev, e]
    refine (pow_le_pow_left₀ (norm_nonneg _) (norm_EV_le_EV_norm _ τ j) 4).trans ?_
    exact EV_pow4_le hfa hX τ j
  have h2 : V4 X τ j f ≤ EV X τ j (fun M => 8 * ‖f M - a‖ ^ 4 + 8 * ‖a - EV X τ j f‖ ^ 4) := by
    refine EV_mono ((hf.sub (Bd.const _)).norm.pow 4)
      (((hfa.pow 4).const_mul 8).add (Bd.const _)) hX (fun M _ => ?_) τ j
    have t : ‖f M - EV X τ j f‖ ≤ ‖f M - a‖ + ‖a - EV X τ j f‖ := norm_sub_le_norm_sub_add_norm_sub _ _ _
    refine (pow_le_pow_left₀ (norm_nonneg _) t 4).trans ?_
    linarith [add_pow4_le (x := ‖f M - a‖) (y := ‖a - EV X τ j f‖)]
  rw [EV_add ((hfa.pow 4).const_mul 8) (Bd.const _) hX, EV_const_mul, EV_const] at h2
  linarith

/-- A bounded observable with a bound for its fourth central moment. -/
structure V4B (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ) (f : TransferMatrix N → ℂ)
    (c B : ℝ) : Prop where
  bd : Bd f c
  v : V4 X τ j f ≤ B

namespace V4B
variable {τ : ℝ} {j : ℕ} {B B' : ℝ}

theorem mono (h : V4B X τ j f c B) (hc : c ≤ c') (hB : B ≤ B') : V4B X τ j f c' B' :=
  ⟨h.bd.mono hc, h.v.trans hB⟩

theorem nonneg (h : V4B X τ j f c B) (hX : Slab X) : 0 ≤ B := (V4_nonneg hX τ j).trans h.v

theorem add (hX : Slab X) (h : V4B X τ j f c B) (h' : V4B X τ j g c' B') :
    V4B X τ j (fun M => f M + g M) (c + c') (8 * (B + B')) := by
  refine ⟨h.bd.add h'.bd, ?_⟩
  have h2 : V4 X τ j (fun M => f M + g M)
      ≤ EV X τ j (fun M => 8 * ‖f M - EV X τ j f‖ ^ 4 + 8 * ‖g M - EV X τ j g‖ ^ 4) := by
    refine EV_mono (((h.bd.add h'.bd).sub (Bd.const _)).norm.pow 4)
      ((((h.bd.sub (Bd.const _)).norm.pow 4).const_mul 8).add
        (((h'.bd.sub (Bd.const _)).norm.pow 4).const_mul 8)) hX (fun M _ => ?_) τ j
    rw [EV_add h.bd h'.bd hX]
    have t : ‖f M + g M - (EV X τ j f + EV X τ j g)‖ ≤ ‖f M - EV X τ j f‖ + ‖g M - EV X τ j g‖ := by
      rw [add_sub_add_comm]; exact norm_add_le _ _
    refine (pow_le_pow_left₀ (norm_nonneg _) t 4).trans ?_
    linarith [add_pow4_le (x := ‖f M - EV X τ j f‖) (y := ‖g M - EV X τ j g‖)]
  rw [EV_add (((h.bd.sub (Bd.const _)).norm.pow 4).const_mul 8)
    (((h'.bd.sub (Bd.const _)).norm.pow 4).const_mul 8) hX, EV_const_mul, EV_const_mul] at h2
  have a := h.v
  have b := h'.v
  unfold V4 at a b
  linarith

theorem const_mul (a : ℂ) (h : V4B X τ j f c B) :
    V4B X τ j (fun M => a * f M) (‖a‖ * c) (‖a‖ ^ 4 * B) := by
  refine ⟨h.bd.const_mul a, ?_⟩
  have e : EV X τ j (fun M => a * f M) = a * EV X τ j f := integral_const_mul a _
  have e2 : V4 X τ j (fun M => a * f M) = ‖a‖ ^ 4 * V4 X τ j f := by
    unfold V4
    rw [e, ← EV_const_mul]
    congr 1; funext M
    rw [← mul_sub, norm_mul, mul_pow]
  rw [e2]
  exact mul_le_mul_of_nonneg_left h.v (by positivity)

theorem of_bd (hX : Slab X) (h : Bd f c) : V4B X τ j f c (16 * c ^ 4) := by
  refine ⟨h, ?_⟩
  refine (V4_le_center h hX τ j 0).trans (mul_le_mul_of_nonneg_left ?_ (by norm_num))
  refine (Real.le_norm_self _).trans (EV_norm_le hX (fun M hM => ?_) τ j)
  rw [sub_zero, Real.norm_of_nonneg (by positivity)]
  exact pow_le_pow_left₀ (norm_nonneg _) (h.bd M hM) 4

theorem const (a : ℂ) : V4B X τ j (fun _ => a) ‖a‖ 0 := by
  refine ⟨Bd.const a, le_of_eq ?_⟩
  unfold V4
  simp only [EV_const, sub_self, norm_zero]
  norm_num [EV_const]

theorem mul (hX : Slab X) (h : V4B X τ j f c B) (h' : V4B X τ j g c' B') :
    V4B X τ j (fun M => f M * g M) (c * c') (128 * (c ^ 4 * B' + c' ^ 4 * B)) := by
  refine ⟨h.bd.mul h'.bd, ?_⟩
  set a := EV X τ j f
  set b := EV X τ j g
  have hb : ‖b‖ ≤ c' := EV_norm_le hX (fun M hM => h'.bd.bd M hM) τ j
  refine (V4_le_center (h.bd.mul h'.bd) hX τ j (a * b)).trans ?_
  have h2 : EV X τ j (fun M => ‖f M * g M - a * b‖ ^ 4)
      ≤ EV X τ j (fun M => (8 * c ^ 4) * ‖g M - b‖ ^ 4 + (8 * c' ^ 4) * ‖f M - a‖ ^ 4) := by
    refine EV_mono (((h.bd.mul h'.bd).sub (Bd.const _)).norm.pow 4)
      ((((h'.bd.sub (Bd.const _)).norm.pow 4).const_mul _).add
        (((h.bd.sub (Bd.const _)).norm.pow 4).const_mul _)) hX (fun M hM => ?_) τ j
    have t : ‖f M * g M - a * b‖ ≤ c * ‖g M - b‖ + c' * ‖f M - a‖ := by
      have e : f M * g M - a * b = f M * (g M - b) + b * (f M - a) := by ring
      rw [e]
      refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
      · rw [norm_mul]; exact mul_le_mul_of_nonneg_right (h.bd.bd M hM) (norm_nonneg _)
      · rw [norm_mul]; exact mul_le_mul_of_nonneg_right hb (norm_nonneg _)
    refine (pow_le_pow_left₀ (norm_nonneg _) t 4).trans ?_
    have := add_pow4_le (x := c * ‖g M - b‖) (y := c' * ‖f M - a‖)
    rw [mul_pow, mul_pow] at this
    linarith
  rw [EV_add (((h'.bd.sub (Bd.const _)).norm.pow 4).const_mul _)
    (((h.bd.sub (Bd.const _)).norm.pow 4).const_mul _) hX, EV_const_mul, EV_const_mul] at h2
  have v1 := mul_le_mul_of_nonneg_left h'.v (by positivity : 0 ≤ 8 * c ^ 4)
  have v2 := mul_le_mul_of_nonneg_left h.v (by positivity : 0 ≤ 8 * c' ^ 4)
  unfold V4 at v1 v2
  linarith

theorem splitQ_sum {α : Type*} (hX : Slab X) (hB : 0 ≤ B) {l : List (Option α)}
    {φ : TransferMatrix N → List (Option α) → List (Option α) → ℂ}
    (h : ∀ a b, l = a ++ none :: b → V4B X τ j (fun M => φ M a b) c B) :
    V4B X τ j (fun M => splitQ (φ M) l) (cnt l * c) (16 ^ cnt l * B) := by
  induction l generalizing φ with
  | nil =>
      have := const (X := X) (τ := τ) (j := j) 0
      simpa [splitQ] using this.mono (by simp) hB
  | cons a l ih =>
      cases a with
      | none =>
          have h1 := h [] l rfl
          have h2 := ih (φ := fun M a b => φ M (none :: a) b)
            fun a b hab => h (none :: a) b (by rw [hab]; rfl)
          refine (h1.add hX h2).mono (le_of_eq ?_) ?_
          · simp only [cnt_none]; push_cast; ring
          · simp only [cnt_none, pow_succ]
            have : (1 : ℝ) ≤ 16 ^ cnt l := one_le_pow₀ (by norm_num)
            nlinarith
      | some d =>
          exact ih (φ := fun M a b => φ M (some d :: a) b)
            fun a b hab => h (some d :: a) b (by rw [hab]; rfl)

end V4B
end V4

end Wire

end ModFourth

section ModFourthStep

/-! One step inequality for the fourth central moment of a real observable. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

theorem young4 (x y : ℝ) : 4 * x ^ 3 * y ≤ 3 * x ^ 4 + y ^ 4 := by
  nlinarith [sq_nonneg (x ^ 2 - y ^ 2), sq_nonneg (x * (x - y)), sq_nonneg (x - y),
    sq_nonneg (x ^ 2 - x * y), mul_nonneg (sq_nonneg x) (sq_nonneg (x - y))]

theorem quartic_pt1 {v Δ c : ℝ} (hv : |v| ≤ 2 * c) (hΔ : |Δ| ≤ 2 * c) :
    (v - Δ) ^ 4 ≤ (v ^ 4 - 4 * Δ * v ^ 3) + 44 * c ^ 2 * Δ ^ 2 := by
  have a1 := abs_le.mp hv
  have a2 := abs_le.mp hΔ
  have v2 : v ^ 2 ≤ 4 * c ^ 2 := by nlinarith
  have d2 : Δ ^ 2 ≤ 4 * c ^ 2 := by nlinarith
  have vd : -(4 * v * Δ) ≤ 16 * c ^ 2 := by nlinarith [sq_nonneg (v + Δ)]
  have key : (6 * v ^ 2 - 4 * v * Δ + Δ ^ 2) ≤ 44 * c ^ 2 := by linarith
  have := mul_le_mul_of_nonneg_right key (sq_nonneg Δ)
  have e : (v - Δ) ^ 4 = (v ^ 4 - 4 * Δ * v ^ 3) + (6 * v ^ 2 - 4 * v * Δ + Δ ^ 2) * Δ ^ 2 := by
    ring
  linarith

theorem quartic_pt2 {v Δ c g G Γ Γm b b' q τ : ℝ} (hc : 0 ≤ c) (hb : 0 ≤ b) (hb' : 0 ≤ b')
    (hq : 0 ≤ q) (hΓm : 0 ≤ Γm) (hΓ0 : 0 ≤ Γ) (hΓ : Γ ≤ Γm) (hv : |v| ≤ 2 * c) (hG : |G| ≤ b)
    (t0 : 0 ≤ τ) (t43 : τ ^ 4 ≤ τ ^ 3) (hstep : |Δ - τ ^ 2 * g| ≤ τ ^ 3 * q)
    (hΔ2 : |Δ| ≤ τ ^ 2 * b') :
    (v ^ 4 - 4 * Δ * v ^ 3) + τ ^ 2 * ((4 * v ^ 3 - 12 * Δ * v ^ 2) * G
          + (6 * v ^ 2 - 12 * Δ * v) * Γ)
      ≤ ((1 + (3 + 6 * Γm) * τ ^ 2) * v ^ 4 + τ ^ 2 * (G - g) ^ 4)
        + (6 * Γm * τ ^ 2 + (32 * c ^ 3 * q + 12 * b' * (4 * c ^ 2 * b + 2 * c * Γm)) * τ ^ 3) := by
  have t2 : 0 ≤ τ ^ 2 := by positivity
  have t3 : 0 ≤ τ ^ 3 := by positivity
  have e : (v ^ 4 - 4 * Δ * v ^ 3) + τ ^ 2 * ((4 * v ^ 3 - 12 * Δ * v ^ 2) * G
        + (6 * v ^ 2 - 12 * Δ * v) * Γ)
      = v ^ 4 + τ ^ 2 * (4 * v ^ 3 * (G - g)) + 6 * τ ^ 2 * (v ^ 2 * Γ)
        - 4 * (Δ - τ ^ 2 * g) * v ^ 3 - 12 * τ ^ 2 * (Δ * (v ^ 2 * G + v * Γ)) := by ring
  rw [e]
  have a1 := mul_le_mul_of_nonneg_left (young4 v (G - g)) t2
  have a2 : v ^ 2 * Γ ≤ Γm * (1 + v ^ 4) := by
    have h1 : v ^ 2 * Γ ≤ v ^ 2 * Γm := mul_le_mul_of_nonneg_left hΓ (sq_nonneg v)
    have h2 : v ^ 2 ≤ 1 + v ^ 4 := by nlinarith [sq_nonneg (v ^ 2 - 1)]
    nlinarith [mul_le_mul_of_nonneg_left h2 hΓm]
  have hv3 : |v ^ 3| ≤ 8 * c ^ 3 := by
    rw [abs_pow]
    calc |v| ^ 3 ≤ (2 * c) ^ 3 := pow_le_pow_left₀ (abs_nonneg _) hv 3
      _ = _ := by ring
  have a3 : -(4 * (Δ - τ ^ 2 * g) * v ^ 3) ≤ 32 * c ^ 3 * q * τ ^ 3 := by
    have h1 : |4 * (Δ - τ ^ 2 * g) * v ^ 3| ≤ 4 * (τ ^ 3 * q) * (8 * c ^ 3) := by
      rw [abs_mul, abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 4)]
      exact mul_le_mul (mul_le_mul_of_nonneg_left hstep (by norm_num)) hv3 (abs_nonneg _)
        (by positivity)
    have := neg_le_of_abs_le h1
    linarith
  have a4 : -(12 * τ ^ 2 * (Δ * (v ^ 2 * G + v * Γ)))
      ≤ 12 * b' * (4 * c ^ 2 * b + 2 * c * Γm) * τ ^ 3 := by
    have h0 : |v ^ 2 * G + v * Γ| ≤ 4 * c ^ 2 * b + 2 * c * Γm := by
      refine (abs_add_le _ _).trans (add_le_add ?_ ?_)
      · rw [abs_mul, abs_pow]
        refine mul_le_mul ?_ hG (abs_nonneg _) (by positivity)
        calc |v| ^ 2 ≤ (2 * c) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) hv 2
          _ = _ := by ring
      · rw [abs_mul, abs_of_nonneg hΓ0]
        exact mul_le_mul hv hΓ hΓ0 (by positivity)
    have h1 : |Δ * (v ^ 2 * G + v * Γ)| ≤ (τ ^ 2 * b') * (4 * c ^ 2 * b + 2 * c * Γm) := by
      rw [abs_mul]
      exact mul_le_mul hΔ2 h0 (abs_nonneg _) (by positivity)
    have h2 := neg_le_of_abs_le h1
    have h3 := mul_le_mul_of_nonneg_left h2 (by positivity : 0 ≤ 12 * τ ^ 2)
    have h4 : 12 * τ ^ 2 * ((τ ^ 2 * b') * (4 * c ^ 2 * b + 2 * c * Γm))
        ≤ 12 * b' * (4 * c ^ 2 * b + 2 * c * Γm) * τ ^ 3 := by
      have h5 : 0 ≤ 12 * b' * (4 * c ^ 2 * b + 2 * c * Γm) := by positivity
      have := mul_le_mul_of_nonneg_left t43 h5
      linarith
    linarith
  have a5 := mul_le_mul_of_nonneg_left a2 (by positivity : 0 ≤ 6 * τ ^ 2)
  linarith

/-- Shifted fourth power as an observable. -/
theorem isObs_quartic {X : Noise N → TransferMatrix N} {F : TransferMatrix N → ℝ}
    {F1 F2 : TransferMatrix N → Noise N → ℝ} {c : ℝ} {p : ℕ} (h : IsObs X F F1 F2 c p)
    {μ Δ : ℝ} (hμ : |μ| ≤ c) (hΔ : |Δ| ≤ 2 * c) :
    IsObs X (fun M => (F M - μ) ^ 4 - 4 * Δ * (F M - μ) ^ 3)
      (fun M ξ => (4 * (F M - μ) ^ 3 - 12 * Δ * (F M - μ) ^ 2) * F1 M ξ)
      (fun M ξ => (4 * (F M - μ) ^ 3 - 12 * Δ * (F M - μ) ^ 2) * F2 M ξ
        + (6 * (F M - μ) ^ 2 - 12 * Δ * (F M - μ)) * F1 M ξ ^ 2)
      (10 ^ 9 * c ^ 5) (4 * p) := by
  have hc := h.one_le
  have hc0 : 0 ≤ c := by linarith
  have v : IsObs X (fun M => F M - μ) F1 F2 (2 * c) p := by
    have := h.add ((IsObs.const (X := X) (-μ) hc (by simpa using hμ)).mono le_rfl (Nat.zero_le p))
    exact (this.congr (fun M => by ring) (fun M ξ => by ring) (fun M ξ => by ring)).mono
      (by linarith) le_rfl
  have v2 := v.mul v
  have v3 := v2.mul v
  have v4 := v2.mul v2
  have k := (IsObs.const (X := X) (-(4 * Δ)) (c := 8 * c) (by linarith) (by
    rw [norm_neg, norm_mul, Real.norm_eq_abs Δ]; norm_num; linarith)).mul v3
  have k' := k.mono (c' := 10 * (8 * c * (10 * (10 * (2 * c * (2 * c)) * (2 * c))))) (p' := 4 * p)
    le_rfl (by omega)
  have v4' := v4.mono (c' := 10 * (10 * (2 * c * (2 * c)) * (10 * (2 * c * (2 * c)))))
    (p' := 4 * p) le_rfl (by omega)
  refine ((v4'.add k').congr (fun M => by ring) (fun M ξ => by ring)
    (fun M ξ => by ring)).mono ?_ le_rfl
  have h5 : c ^ 4 ≤ c ^ 5 := pow_le_pow_right₀ hc (by norm_num)
  have h4 : 0 ≤ c ^ 4 := by positivity
  nlinarith

end Wire

end ModFourthStep

section ModFourthStep2

/-! One step inequality for the fourth central moment of a real observable, main statement. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

section
variable {X : Noise N → TransferMatrix N} {F : TransferMatrix N → ℝ}
  {F1 F2 : TransferMatrix N → Noise N → ℝ} {c : ℝ} {p : ℕ}

theorem fourth_s1 (hX : Slab X) (h : IsObs X F F1 F2 c p) {μ μ' : ℝ} (hμ : |μ| ≤ c)
    (hμ' : |μ'| ≤ c) (τ : ℝ) (j : ℕ) :
    EV X τ j (fun M => (F M - μ') ^ 4)
      ≤ EV X τ j (fun M => (F M - μ) ^ 4 - 4 * (μ' - μ) * (F M - μ) ^ 3)
        + 44 * c ^ 2 * (μ' - μ) ^ 2 := by
  have hbd := h.bdd hX
  have hΔ : |μ' - μ| ≤ 2 * c := (abs_sub _ _).trans (by linarith)
  have hqb := (isObs_quartic h hμ hΔ).bdd hX
  have := EV_mono (((hbd.sub (Bd.const μ')).pow 4)) (hqb.add (Bd.const (44 * c ^ 2 * (μ' - μ) ^ 2)))
    hX (fun M hM => ?_) τ j
  · rwa [EV_add hqb (Bd.const _) hX, EV_const] at this
  · have hv : |F M - μ| ≤ 2 * c :=
      (abs_sub _ _).trans (by have := hbd.bd M hM; rw [Real.norm_eq_abs] at this; linarith)
    have e : F M - μ' = (F M - μ) - (μ' - μ) := by ring
    rw [e]
    exact quartic_pt1 hv hΔ

theorem fourth_s3 (hX : Slab X) (h : IsObs X F F1 F2 c p) {μ Δ g b b' q Γm τ : ℝ}
    (hμ : |μ| ≤ c) (hΔ : |Δ| ≤ 2 * c) (hbd : Bd F c) (hgb : Bd (gen F2) b)
    (hb : 0 ≤ b) (hb' : 0 ≤ b') (hq : 0 ≤ q) (hΓm : 0 ≤ Γm)
    (hΓ : ∀ M, PseudoUnitary M → ∑ k, F1 M (ek k) ^ 2 ≤ Γm)
    (t0 : 0 ≤ τ) (t43 : τ ^ 4 ≤ τ ^ 3) (hstep : |Δ - τ ^ 2 * g| ≤ τ ^ 3 * q)
    (hΔ2 : |Δ| ≤ τ ^ 2 * b') (j : ℕ) :
    EV X τ j (fun M => (F M - μ) ^ 4 - 4 * Δ * (F M - μ) ^ 3)
      + τ ^ 2 * EV X τ j (gen fun M ξ => (4 * (F M - μ) ^ 3 - 12 * Δ * (F M - μ) ^ 2) * F2 M ξ
        + (6 * (F M - μ) ^ 2 - 12 * Δ * (F M - μ)) * F1 M ξ ^ 2)
      ≤ ((1 + (3 + 6 * Γm) * τ ^ 2) * EV X τ j (fun M => (F M - μ) ^ 4)
        + τ ^ 2 * EV X τ j (fun M => (gen F2 M - g) ^ 4))
        + (6 * Γm * τ ^ 2 + (32 * c ^ 3 * q + 12 * b' * (4 * c ^ 2 * b + 2 * c * Γm)) * τ ^ 3) := by
  have hO := isObs_quartic h hμ hΔ
  have hqb := hO.bdd hX
  have hqg := hO.gen_bdd
  have hc0 : 0 ≤ c := by linarith [h.one_le]
  have bv := (hbd.sub (Bd.const μ)).pow 4
  have bG := (hgb.sub (Bd.const g)).pow 4
  have := EV_mono (hqb.add (hqg.const_mul (τ ^ 2)))
    (((bv.const_mul (1 + (3 + 6 * Γm) * τ ^ 2)).add (bG.const_mul (τ ^ 2))).add
      (Bd.const (6 * Γm * τ ^ 2 + (32 * c ^ 3 * q + 12 * b' * (4 * c ^ 2 * b + 2 * c * Γm)) * τ ^ 3)))
    hX (fun M hM => ?_) τ j
  · rwa [EV_add hqb (hqg.const_mul (τ ^ 2)) hX, EV_const_mul,
      EV_add ((bv.const_mul (1 + (3 + 6 * Γm) * τ ^ 2)).add (bG.const_mul (τ ^ 2))) (Bd.const _) hX,
      EV_add (bv.const_mul (1 + (3 + 6 * Γm) * τ ^ 2)) (bG.const_mul (τ ^ 2)) hX, EV_const_mul,
      EV_const_mul, EV_const] at this
  · have eg : gen (fun M ξ => (4 * (F M - μ) ^ 3 - 12 * Δ * (F M - μ) ^ 2) * F2 M ξ
        + (6 * (F M - μ) ^ 2 - 12 * Δ * (F M - μ)) * F1 M ξ ^ 2) M
        = (4 * (F M - μ) ^ 3 - 12 * Δ * (F M - μ) ^ 2) * gen F2 M
        + (6 * (F M - μ) ^ 2 - 12 * Δ * (F M - μ)) * ∑ k, F1 M (ek k) ^ 2 := by
      simp only [gen, Finset.sum_add_distrib, Finset.mul_sum]
    have hv : |F M - μ| ≤ 2 * c :=
      (abs_sub _ _).trans (by have := hbd.bd M hM; rw [Real.norm_eq_abs] at this; linarith)
    rw [eg]
    exact quartic_pt2 hc0 hb hb' hq hΓm (Finset.sum_nonneg fun _ _ => sq_nonneg _) (hΓ M hM) hv
      (hgb.bd M hM) t0 t43 hstep hΔ2

end

/-- One step inequality for the fourth central moment. The constant depends on the observable only
through its constants. -/
theorem fourth_step {X : Noise N → TransferMatrix N} (hX : Slab X) (c : ℝ) (hc : 1 ≤ c) (p : ℕ)
    (Γm : ℝ) (hΓ0 : 0 ≤ Γm) : ∃ K : ℝ, 0 ≤ K ∧ ∀ (F : TransferMatrix N → ℝ)
      (F1 F2 : TransferMatrix N → Noise N → ℝ), IsObs X F F1 F2 c p →
      (∀ M, PseudoUnitary M → ∑ k, F1 M (ek k) ^ 2 ≤ Γm) →
      ∀ τ ∈ Set.Icc (0 : ℝ) 1, ∀ j : ℕ,
        EV X τ (j + 1) (fun M => (F M - EV X τ (j + 1) F) ^ 4)
          ≤ (1 + (3 + 6 * Γm) * τ ^ 2) * EV X τ j (fun M => (F M - EV X τ j F) ^ 4)
            + τ ^ 2 * EV X τ j (fun M => (gen F2 M - EV X τ j (gen F2)) ^ 4)
            + 6 * Γm * τ ^ 2 + K * τ ^ 3 := by
  have hc0 : 0 ≤ c := by linarith
  have hmp : 0 ≤ mom X p := mom_nonneg X p
  have hmp4 : 0 ≤ mom X (4 * p) := mom_nonneg X _
  have hgc : 0 ≤ gc X p := gc_nonneg X p
  obtain ⟨b, hb⟩ : ∃ b, b = c * gc X p := ⟨_, rfl⟩
  obtain ⟨q, hq⟩ : ∃ q, q = c * mom X p := ⟨_, rfl⟩
  have hb0 : 0 ≤ b := by rw [hb]; positivity
  have hq0 : 0 ≤ q := by rw [hq]; positivity
  refine ⟨44 * c ^ 2 * (b + q) ^ 2 + (32 * c ^ 3 * q + 12 * (b + q) * (4 * c ^ 2 * b + 2 * c * Γm))
    + 10 ^ 9 * c ^ 5 * mom X (4 * p), by positivity, ?_⟩
  intro F F1 F2 h hΓ τ hτ j
  obtain ⟨t0, t1⟩ := hτ
  have hbd := h.bdd hX
  have hgb := h.gen_bdd
  rw [← hb] at hgb
  have hμc : |EV X τ j F| ≤ c := EV_norm_le hX (fun M hM => hbd.bd M hM) τ j
  have hμc' : |EV X τ (j + 1) F| ≤ c := EV_norm_le hX (fun M hM => hbd.bd M hM) τ (j + 1)
  have hgb' : |EV X τ j (gen F2)| ≤ b := EV_norm_le hX (fun M hM => hgb.bd M hM) τ j
  have hstep : |EV X τ (j + 1) F - EV X τ j F - τ ^ 2 * EV X τ j (gen F2)| ≤ τ ^ 3 * q := by
    rw [hq]; exact EV_step h hX ⟨t0, t1⟩ j
  have s1 := fourth_s1 hX h hμc hμc' τ (j + 1)
  generalize EV X τ (j + 1) F = μ' at *
  generalize EV X τ j F = μ at *
  generalize EV X τ j (gen F2) = g at *
  have hΔc : |μ' - μ| ≤ 2 * c := (abs_sub _ _).trans (by linarith)
  have t2 : 0 ≤ τ ^ 2 := by positivity
  have t3 : 0 ≤ τ ^ 3 := by positivity
  have t32 : τ ^ 3 ≤ τ ^ 2 := pow_le_pow_of_le_one t0 t1 (by norm_num)
  have t43 : τ ^ 4 ≤ τ ^ 3 := pow_le_pow_of_le_one t0 t1 (by norm_num)
  have hΔ2 : |μ' - μ| ≤ τ ^ 2 * (b + q) := by
    have e : μ' - μ = (μ' - μ - τ ^ 2 * g) + τ ^ 2 * g := by ring
    rw [e]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_of_nonneg t2]
    have : τ ^ 2 * |g| ≤ τ ^ 2 * b := mul_le_mul_of_nonneg_left hgb' t2
    have : τ ^ 3 * q ≤ τ ^ 2 * q := mul_le_mul_of_nonneg_right t32 hq0
    linarith
  have s2 := (abs_le.mp (EV_step (isObs_quartic h hμc hΔc) hX ⟨t0, t1⟩ j)).2
  have s3 := fourth_s3 hX h hμc hΔc hbd hgb hb0 (add_nonneg hb0 hq0) hq0 hΓ0 hΓ t0 t43 hstep hΔ2 j
  rw [smul_eq_mul] at s2
  have s4 : 44 * c ^ 2 * (μ' - μ) ^ 2 ≤ 44 * c ^ 2 * (b + q) ^ 2 * τ ^ 3 := by
    have h1 : (μ' - μ) ^ 2 ≤ (τ ^ 2 * (b + q)) ^ 2 := by
      rw [← sq_abs (μ' - μ)]; exact pow_le_pow_left₀ (abs_nonneg _) hΔ2 2
    have h2 : (τ ^ 2 * (b + q)) ^ 2 ≤ (b + q) ^ 2 * τ ^ 3 := by
      have := mul_le_mul_of_nonneg_left t43 (sq_nonneg (b + q))
      calc (τ ^ 2 * (b + q)) ^ 2 = (b + q) ^ 2 * τ ^ 4 := by ring
        _ ≤ _ := this
    have := mul_le_mul_of_nonneg_left (h1.trans h2) (by positivity : 0 ≤ 44 * c ^ 2)
    linarith
  linarith

end Wire

end ModFourthStep2

section ModGenV4

/-! Fourth central moment of the generator of a word in terms of those of words. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ} {X : Noise N → TransferMatrix N} {τ : ℝ} {j : ℕ}

theorem tw_norm_le {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) {l : List (Option (Chan N → ℂ))}
    (hl : Nz l) : ‖tw Q l‖ ≤ 2 * N := by
  refine (norm_trace_le _).trans ?_
  have := norm_Wd_le hQ hl
  have hN : (0 : ℝ) ≤ 2 * N := by positivity
  nlinarith

theorem continuous_tw (l : List (Option (Chan N → ℂ))) :
    Continuous fun M : TransferMatrix N => tw (Qm M) l := by
  have h : Continuous fun M : TransferMatrix N => Wd (Qm M) l := by
    induction l with
    | nil => simpa using continuous_const
    | cons a l ih =>
        cases a with
        | none => simp only [Wd_none]; exact continuous_Qm.mul ih
        | some d => simp only [Wd_some]; exact continuous_const.mul ih
  exact h.matrix_trace

theorem Bd_tw {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    Bd (fun M => tw (Qm M) l) (2 * N) :=
  ⟨continuous_tw l, fun M _ => tw_norm_le (norm_Qm_le M) hl⟩

/-- Hypothesis: all normalised words with at most `m` letters `Q` have fourth central moment at
most `b`. -/
def WordsV4 (X : Noise N → TransferMatrix N) (τ : ℝ) (j m : ℕ) (b : ℝ) : Prop :=
  ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m →
    V4B X τ j (fun M => tw (Qm M) l) (2 * N) b

theorem V4B.unit_mul {f : TransferMatrix N → ℂ} {c B : ℝ} (hX : Slab X) (h : V4B X τ j f c B)
    {a : ℂ} (ha : ‖a‖ ≤ 1) : V4B X τ j (fun M => a * f M) c B := by
  refine (h.const_mul a).mono ?_ ?_
  · exact mul_le_of_le_one_left h.bd.nonneg ha
  · exact mul_le_of_le_one_left (h.nonneg hX) (pow_le_one₀ (norm_nonneg _) ha)

theorem V4B_Om (hX : Slab X) {m : ℕ} {b : ℝ} (H : WordsV4 X τ j m b) {d : Chan N → ℂ}
    (hd : ‖d‖ ≤ 1) {e₁ e₂ : ℂ} (h1 : ‖e₁‖ ≤ 1) (h2 : ‖e₂‖ ≤ 1) {y : List (Option (Chan N → ℂ))}
    (hy : Nz y) (hc : cnt y + 2 ≤ m) :
    V4B X τ j (fun M => Om (tw (Qm M)) e₁ e₂ d y) (8 * N) (1096 * b) := by
  have a1 := H (some d :: y) (hy.cons_some hd) (by simp; omega)
  have a2 := (H (some d :: none :: y) (hy.cons_none.cons_some hd) (by simp; omega)).unit_mul hX h2
  have a3 := (H (none :: some d :: y) (hy.cons_some hd).cons_none (by simp; omega)).unit_mul hX h1
  have a4 := (H (none :: some d :: none :: y) (hy.cons_none.cons_some hd).cons_none
    (by simp; omega)).unit_mul hX (a := e₁ * e₂) (by
      rw [norm_mul]; exact mul_le_one₀ h1 (norm_nonneg _) h2)
  exact (((a1.add hX a2).add hX a3).add hX a4).mono (le_of_eq (by ring)) (le_of_eq (by ring))

theorem V4B_pairG (hX : Slab X) {m : ℕ} {b : ℝ} (H : WordsV4 X τ j m b) {dS dW : Chan N → ℂ}
    (hS : ‖dS‖ ≤ 1) (hW : ‖dW‖ ≤ 1) {y z : List (Option (Chan N → ℂ))}
    (hy : Nz y) (hz : Nz z) (hc : cnt y + 2 ≤ m) (hc' : cnt z + 2 ≤ m) :
    V4B X τ j (fun M => pairG (tw (Qm M)) dS dW y z) (256 * N ^ 2)
      (1096 * (256 * 4096 * 1096) * N ^ 4 * b) := by
  have n1 : ‖(1 : ℂ)‖ ≤ 1 := by simp
  have n2 : ‖(-1 : ℂ)‖ ≤ 1 := by simp
  have p1 := (V4B_Om hX H hS n2 n1 hy hc).mul hX (V4B_Om hX H hS n2 n1 hz hc')
  have p2 := ((V4B_Om hX H hW n1 n1 hy hc).mul hX (V4B_Om hX H hW n2 n2 hz hc')).unit_mul hX n2
  have p3 := ((V4B_Om hX H hW n2 n2 hy hc).mul hX (V4B_Om hX H hW n1 n1 hz hc')).unit_mul hX n2
  have p4 := (V4B_Om hX H hS n1 n2 hy hc).mul hX (V4B_Om hX H hS n1 n2 hz hc')
  have := ((p1.add hX p2).add hX p3).add hX p4
  have e : (fun M => pairG (tw (Qm M)) dS dW y z) = fun M =>
      Om (tw (Qm M)) (-1) 1 dS y * Om (tw (Qm M)) (-1) 1 dS z
      + -1 * (Om (tw (Qm M)) 1 1 dW y * Om (tw (Qm M)) (-1) (-1) dW z)
      + -1 * (Om (tw (Qm M)) (-1) (-1) dW y * Om (tw (Qm M)) 1 1 dW z)
      + Om (tw (Qm M)) 1 (-1) dS y * Om (tw (Qm M)) 1 (-1) dS z := by
    funext M; unfold pairG; ring
  rw [e]
  exact this.mono (le_of_eq (by ring)) (le_of_eq (by ring))

/-- The leading part of the generator in terms of unnormalised traces. -/
theorem main_eq (hN : N ≠ 0) (wb : ℂ) (w : Fin N → ℝ) (Q : TransferMatrix N) (l) :
    N * GG wb (dS w) (dW w) (ntw Q) l
      = -wb * splitQ (fun a b => singG (tw Q) (dW w) (b ++ a)) l
        + (-(1 / (4 * N)) : ℂ) * splitQ (fun a b => splitQ (fun a' b' =>
            pairG (tw Q) (dS w) (dW w) a' (b' ++ a)) b) l := by
  have hN' : (N : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hN
  have m1 : ∀ (c : ℂ) (f : List (Option (Chan N → ℂ)) → List (Option (Chan N → ℂ)) → ℂ) l,
      c * splitQ f l = splitQ (fun a b => c * f a b) l :=
    fun c f l => map_splitQ (AddMonoidHom.mulLeft c) f l
  have e1 : splitQ (fun a b => singG (tw Q) (dW w) (b ++ a)) l
      = N * splitQ (fun a b => singG (ntw Q) (dW w) (b ++ a)) l := by
    rw [m1]; refine splitQ_congr fun a b _ => ?_
    unfold singG ntw; field_simp
  have e2 : splitQ (fun a b => splitQ (fun a' b' =>
        pairG (tw Q) (dS w) (dW w) a' (b' ++ a)) b) l
      = N ^ 2 * splitQ (fun a b => splitQ (fun a' b' =>
        pairG (ntw Q) (dS w) (dW w) a' (b' ++ a)) b) l := by
    rw [m1]; refine splitQ_congr fun a b _ => ?_
    rw [m1]; refine splitQ_congr fun a' b' _ => ?_
    rw [pairG_ntw]; field_simp
  rw [e1, e2]
  unfold GG
  field_simp
  ring

/-- Constant in the bound for the generator. -/
noncomputable def cG (m : ℕ) : ℝ :=
  64 * (16 ^ m * 16 + 16 ^ m * 16 ^ m * (1096 * (256 * 4096 * 1096)) + 16 * (80 * m + 160 * m ^ 2) ^ 4)

theorem cG_nonneg (m : ℕ) : 0 ≤ cG m := by unfold cG; positivity

theorem wbar_bounds {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) :
    0 ≤ wbar w ∧ wbar w ≤ 1 := by
  unfold wbar
  constructor
  · exact mul_nonneg (by positivity) (Finset.sum_nonneg fun i _ => h0 i)
  · rcases Nat.eq_zero_or_pos N with hN | hN
    · subst hN; simp
    · have hN' : (0 : ℝ) < N := by exact_mod_cast hN
      have : ∑ i, w i ≤ N := by simpa using Finset.sum_le_sum fun i (_ : i ∈ Finset.univ) => h1 i
      rw [one_div, inv_mul_le_iff₀ hN']; linarith

theorem V4B_LW {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    (hN : N ≠ 0) {m : ℕ} {b : ℝ} (hb : 0 ≤ b) (H : WordsV4 X τ j m b)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) (hc : cnt l ≤ m) :
    V4 X τ j (fun M => LW X (Qm M) l) ≤ cG m * (b + 1) := by
  have hX := h.slab
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  have hS := dS_norm_le h0 h1
  have hW := dW_norm_le h0 h1
  obtain ⟨wb0, wb1⟩ := wbar_bounds h0 h1
  have nwb : ‖(-(wbar w : ℂ))‖ ≤ 1 := by
    rw [norm_neg, Complex.norm_real, Real.norm_of_nonneg wb0]; exact wb1
  have cm : (cnt l : ℝ) ≤ m := by exact_mod_cast hc
  -- single part
  have S : V4B X τ j (fun M => -(wbar w : ℂ)
      * splitQ (fun a b => singG (tw (Qm M)) (dW w) (b ++ a)) l) (m * (4 * N)) (16 ^ m * (16 * b)) := by
    refine ((V4B.splitQ_sum hX (c := 4 * N) (B := 16 * b) (by positivity)
      (φ := fun M a b => singG (tw (Qm M)) (dW w) (b ++ a)) fun a' b' hab => ?_).unit_mul hX
        nwb).mono (by gcongr) (by gcongr; norm_num)
    rw [hab] at hl hc
    have hz := hl.right.tail.append hl.left
    have hcz : cnt (b' ++ a') + 1 ≤ m := by simp at hc ⊢; omega
    have q1 := H (none :: some (dW w) :: (b' ++ a')) (hz.cons_some hW).cons_none
      (by simpa using hcz)
    have q2 := H (some (dW w) :: none :: (b' ++ a')) (hz.cons_none.cons_some hW)
      (by simpa using hcz)
    exact (q1.add hX q2).mono (le_of_eq (by ring)) (le_of_eq (by ring))
  -- pair part
  have P : V4B X τ j (fun M => (-(1 / (4 * N)) : ℂ) * splitQ (fun a b => splitQ (fun a' b' =>
      pairG (tw (Qm M)) (dS w) (dW w) a' (b' ++ a)) b) l) (64 * m * m * N)
      (16 ^ m * (16 ^ m * (1096 * (256 * 4096 * 1096) * b))) := by
    have P0 : V4B X τ j (fun M => splitQ (fun a b => splitQ (fun a' b' =>
        pairG (tw (Qm M)) (dS w) (dW w) a' (b' ++ a)) b) l) (cnt l * (m * (256 * N ^ 2)))
        (16 ^ cnt l * (16 ^ m * (1096 * (256 * 4096 * 1096) * N ^ 4 * b))) := by
      refine V4B.splitQ_sum hX (by positivity)
        (φ := fun M a b => splitQ (fun a' b' => pairG (tw (Qm M)) (dS w) (dW w) a' (b' ++ a)) b)
        fun a b₁ hab => ?_
      rw [hab] at hl hc
      have hb1 := hl.right.tail
      have hcb : cnt b₁ ≤ m := by simp at hc; omega
      have cb : (cnt b₁ : ℝ) ≤ m := by exact_mod_cast hcb
      refine (V4B.splitQ_sum hX (c := 256 * N ^ 2)
        (B := 1096 * (256 * 4096 * 1096) * N ^ 4 * b) (by positivity)
        (φ := fun M a' b' => pairG (tw (Qm M)) (dS w) (dW w) a' (b' ++ a))
        fun a' b' hab' => ?_).mono (by gcongr) (by gcongr; norm_num)
      rw [hab'] at hb1 hc
      exact V4B_pairG hX H hS hW hb1.left (hb1.right.tail.append hl.left)
        (by simp at hc; omega) (by simp at hc ⊢; omega)
    have P1 := P0.const_mul (-(1 / (4 * N)) : ℂ)
    have e : ‖(-(1 / (4 * N)) : ℂ)‖ = 1 / (4 * N) := by simp
    rw [e] at P1
    refine P1.mono ?_ ?_
    · have : 1 / (4 * N) * (cnt l * (m * (256 * (N : ℝ) ^ 2))) = 64 * cnt l * m * N := by
        field_simp; ring
      rw [this]; gcongr
    · have : (1 / (4 * N)) ^ 4 * (16 ^ cnt l * (16 ^ m
          * (1096 * (256 * 4096 * 1096) * (N : ℝ) ^ 4 * b)))
          = 16 ^ cnt l * (16 ^ m * (1096 * (256 * 4096 * 1096) * b)) / 256 := by
        field_simp; norm_num
      rw [this]
      have t : (16 : ℝ) ^ cnt l * (16 ^ m * (1096 * (256 * 4096 * 1096) * b))
          ≤ 16 ^ m * (16 ^ m * (1096 * (256 * 4096 * 1096) * b)) := by
        gcongr; norm_num
      have t0 : (0 : ℝ) ≤ 16 ^ m * (16 ^ m * (1096 * (256 * 4096 * 1096) * b)) := by positivity
      linarith
  -- error part
  have SP := S.add hX P
  have cL : Continuous fun M => LW X (Qm M) l := (isObs_tw hX hN hl).gen_bdd.cont
  set mainp : TransferMatrix N → ℂ := fun M => -(wbar w : ℂ)
      * splitQ (fun a b => singG (tw (Qm M)) (dW w) (b ++ a)) l
      + (-(1 / (4 * N)) : ℂ) * splitQ (fun a b => splitQ (fun a' b' =>
      pairG (tw (Qm M)) (dS w) (dW w) a' (b' ++ a)) b) l with hmain
  have E : V4B X τ j (fun M => LW X (Qm M) l - mainp M) (80 * m + 160 * m ^ 2)
      (16 * (80 * m + 160 * m ^ 2) ^ 4) := by
    refine V4B.of_bd hX ⟨cL.sub SP.bd.cont, fun M hM => ?_⟩
    have hQ := admQ_Qm hM
    rw [LW_eq h hN hQ l, main_eq hN, hmain]
    simp only [add_sub_cancel_left]
    refine (errW_norm_le h.r01 h0 h1 hN hQ hl).trans ?_
    gcongr
  have T := SP.add hX E
  have e : (fun M => LW X (Qm M) l) = fun M => mainp M + (LW X (Qm M) l - mainp M) := by
    funext M; ring
  rw [e]
  refine T.v.trans ?_
  unfold cG
  have x1 : (0 : ℝ) ≤ 16 ^ m := by positivity
  have x2 : (0 : ℝ) ≤ 16 ^ m * 16 ^ m := by positivity
  have x3 : (0 : ℝ) ≤ (80 * (m : ℝ) + 160 * m ^ 2) ^ 4 := by positivity
  nlinarith [mul_nonneg x1 hb, mul_nonneg x2 hb, mul_nonneg x3 hb]

end Wire

end ModGenV4

section ModFM

/-! Uniform bound for the fourth central moments of all words (discrete Gronwall argument). -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ} {X : Noise N → TransferMatrix N}

/-- Fourth central moment of the real part of the trace of a word. -/
noncomputable def R4 (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ)
    (l : List (Option (Chan N → ℂ))) : ℝ :=
  EV X τ j (fun M => ((tw (Qm M) l).re - EV X τ j (fun M => (tw (Qm M) l).re)) ^ 4)

theorem cW_mono {m m' : ℕ} (h : m ≤ m') : cW m ≤ cW m' := pow_le_pow_right₀ (by norm_num) h

theorem one_le_cW (m : ℕ) : 1 ≤ cW m := one_le_pow₀ (by norm_num)

theorem isObs_re (hX : Slab X) (hN : N ≠ 0) {l : List (Option (Chan N → ℂ))} (hl : Nz l) {m : ℕ}
    (hm : cnt l ≤ m) :
    IsObs X (fun M => (tw (Qm M) l).re)
      (fun M ξ => (trace (Wd1 (Qm M) (Vf (Qm M) (X ξ)) l)).re)
      (fun M ξ => (trace (Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l)).re)
      (2 * N * cW m) (3 * m) := by
  refine ((isObs_tw hX hN hl).map Complex.reLm (C := 1) le_rfl fun a => ?_).mono ?_ (by omega)
  · rw [one_mul]; exact Complex.abs_re_le_norm a
  · rw [one_mul]
    exact mul_le_mul_of_nonneg_left (cW_mono hm) (by positivity)

theorem EV_re {f : TransferMatrix N → ℂ} {c : ℝ} (hf : Bd f c) (hX : Slab X) (τ : ℝ) (j : ℕ) :
    EV X τ j (fun M => (f M).re) = (EV X τ j f).re :=
  Complex.reCLM.integral_comp_comm (hf.integrable hX τ j)

theorem EV_im {f : TransferMatrix N → ℂ} {c : ℝ} (hf : Bd f c) (hX : Slab X) (τ : ℝ) (j : ℕ) :
    EV X τ j (fun M => (f M).im) = (EV X τ j f).im :=
  Complex.imCLM.integral_comp_comm (hf.integrable hX τ j)

/-- The word whose trace is `-i` times that of `l`. -/
def rot (l : List (Option (Chan N → ℂ))) : List (Option (Chan N → ℂ)) :=
  some (fun _ => -Complex.I) :: l

theorem tw_rot (Q : TransferMatrix N) (l) : tw Q (rot l) = -Complex.I * tw Q l := by
  unfold rot tw
  have : (diagonal (fun _ => -Complex.I) : TransferMatrix N) = (-Complex.I) • 1 := by
    rw [← Matrix.diagonal_one, ← Matrix.diagonal_smul]; congr 1; funext i; simp
  rw [Wd_some, this, Matrix.smul_mul, Matrix.one_mul, trace_smul, smul_eq_mul]

theorem Nz_rot {l : List (Option (Chan N → ℂ))} (h : Nz l) : Nz (rot l) :=
  h.cons_some ((pi_norm_le_iff_of_nonneg zero_le_one).mpr fun i => by simp)

theorem V4_le_R4 (hX : Slab X) (τ : ℝ) (j : ℕ) {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    V4 X τ j (fun M => tw (Qm M) l) ≤ 2 * (R4 X τ j l + R4 X τ j (rot l)) := by
  have hb := Bd_tw hl
  have hb' := Bd_tw (Nz_rot hl)
  have b1 := (hb.re.sub (Bd.const (EV X τ j (fun M => (tw (Qm M) l).re)))).pow 4
  have b2 := (hb'.re.sub (Bd.const (EV X τ j (fun M => (tw (Qm M) (rot l)).re)))).pow 4
  have := EV_mono ((hb.sub (Bd.const (EV X τ j (fun M => tw (Qm M) l)))).norm.pow 4)
    ((b1.add b2).const_mul 2) hX (fun M _ => ?_) τ j
  · rw [EV_const_mul, EV_add b1 b2 hX] at this
    exact this
  · have e1 : EV X τ j (fun M => (tw (Qm M) (rot l)).re) = (EV X τ j (fun M => tw (Qm M) l)).im := by
      rw [← EV_im hb hX]; congr 1; funext M; rw [tw_rot]; simp
    have e2 : (tw (Qm M) (rot l)).re = (tw (Qm M) l).im := by rw [tw_rot]; simp
    rw [e1, e2, EV_re hb hX]
    set z := tw (Qm M) l - EV X τ j (fun M => tw (Qm M) l) with hz
    have hre : (tw (Qm M) l).re - (EV X τ j (fun M => tw (Qm M) l)).re = z.re := by
      rw [hz, Complex.sub_re]
    have him : (tw (Qm M) l).im - (EV X τ j (fun M => tw (Qm M) l)).im = z.im := by
      rw [hz, Complex.sub_im]
    rw [hre, him]
    have e3 : ‖z‖ ^ 4 = (z.re * z.re + z.im * z.im) ^ 2 := by
      have := Complex.sq_norm z
      rw [Complex.normSq_apply] at this
      rw [← this]; ring
    rw [e3]
    nlinarith [sq_nonneg (z.re ^ 2 - z.im ^ 2)]

theorem WordsV4_of_R4 (hX : Slab X) {τ : ℝ} {j m : ℕ} {b : ℝ}
    (H : ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m → R4 X τ j l ≤ b) :
    WordsV4 X τ j m (4 * b) := fun l hl hc => by
  refine ⟨Bd_tw hl, (V4_le_R4 hX τ j hl).trans ?_⟩
  have h1 := H l hl hc
  have h2 := H (rot l) (Nz_rot hl) (by simpa [rot] using hc)
  linarith

/-- Growth rate in the Gronwall bound. -/
noncomputable def cA (m : ℕ) : ℝ := 3 + 6 * (160 * (m : ℝ) ^ 2) + 4 * cG m

/-- Source in the Gronwall bound. -/
noncomputable def cE (m : ℕ) : ℝ := 6 * (160 * (m : ℝ) ^ 2) + cG m

theorem cA_nonneg (m : ℕ) : 0 ≤ cA m := by
  have := cG_nonneg m; unfold cA; positivity

theorem cE_nonneg (m : ℕ) : 0 ≤ cE m := by
  have := cG_nonneg m; unfold cE; positivity

theorem gronwall_step {A E h : ℝ} (hA : 0 ≤ A) (hE : 0 ≤ E) (hh : 0 ≤ h) (j : ℕ) :
    (E * (j * h) * Real.exp (A * (j * h))) * (1 + A * h) + E * h
      ≤ E * ((j + 1 : ℕ) * h) * Real.exp (A * ((j + 1 : ℕ) * h)) := by
  have e : Real.exp (A * ((j + 1 : ℕ) * h)) = Real.exp (A * (j * h)) * Real.exp (A * h) := by
    rw [← Real.exp_add]; congr 1; push_cast; ring
  have h1 : 1 + A * h ≤ Real.exp (A * h) := by linarith [Real.add_one_le_exp (A * h)]
  have h2 : 1 ≤ Real.exp (A * ((j + 1 : ℕ) * h)) := Real.one_le_exp (by positivity)
  have h3 : (E * (j * h) * Real.exp (A * (j * h))) * (1 + A * h)
      ≤ E * (j * h) * Real.exp (A * ((j + 1 : ℕ) * h)) := by
    have := mul_le_mul_of_nonneg_left h1
      (by positivity : 0 ≤ E * (j * h) * Real.exp (A * (j * h)))
    rw [e]; linarith
  have h4 : E * h ≤ E * h * Real.exp (A * ((j + 1 : ℕ) * h)) :=
    le_mul_of_one_le_right (by positivity) h2
  calc _ ≤ E * (j * h) * Real.exp (A * ((j + 1 : ℕ) * h))
        + E * h * Real.exp (A * ((j + 1 : ℕ) * h)) := add_le_add h3 h4
    _ = _ := by push_cast; ring

theorem FM_aux {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    (hN : N ≠ 0) (m : ℕ) : ∃ K : ℝ, 0 ≤ K ∧ ∀ τ ∈ Set.Icc (0 : ℝ) 1, ∀ j : ℕ,
      ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m →
        R4 X τ j l ≤ (cE m + K * τ) * (j * τ ^ 2) * Real.exp (cA m * (j * τ ^ 2)) := by
  have hX := h.slab
  have hN' : (1 : ℝ) ≤ N := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hN
  have hc : 1 ≤ 2 * N * cW m := by
    have := one_le_cW m
    nlinarith
  obtain ⟨K, hK, H⟩ := fourth_step hX (2 * N * cW m) hc (3 * m) (160 * (m : ℝ) ^ 2) (by positivity)
  refine ⟨K, hK, fun τ hτ j => ?_⟩
  induction j with
  | zero =>
      intro l hl _
      have : R4 X τ 0 l = 0 := by
        unfold R4; simp only [EV_zero, sub_self]; norm_num
      rw [this]; simp
  | succ j ih =>
      intro l hl hcl
      set b := (cE m + K * τ) * (j * τ ^ 2) * Real.exp (cA m * (j * τ ^ 2)) with hb
      have hE0 : 0 ≤ cE m + K * τ := add_nonneg (cE_nonneg m) (mul_nonneg hK hτ.1)
      have hb0 : 0 ≤ b := by positivity
      have W := WordsV4_of_R4 hX ih
      have V := V4B_LW h h0 h1 hN (by positivity) W hl hcl
      have hO := isObs_re hX hN hl hcl
      have hΓ : ∀ M, PseudoUnitary M →
          ∑ k, (trace (Wd1 (Qm M) (Vf (Qm M) (X (ek k))) l)).re ^ 2 ≤ 160 * (m : ℝ) ^ 2 :=
        fun M hM => (gamma_re_bound h h0 h1 hN (admQ_Qm hM) hl).trans (by
          have : (cnt l : ℝ) ≤ m := by exact_mod_cast hcl
          gcongr)
      have S := H _ _ _ hO hΓ τ hτ j
      have hg : ∀ M, gen (fun M ξ => (trace (Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l)).re) M
          = (LW X (Qm M) l).re := fun M => by
        unfold gen LW; rw [Complex.re_sum]
      have bL : Bd (fun M => LW X (Qm M) l) (2 * N * cW (cnt l) * gc X (3 * cnt l)) :=
        (isObs_tw hX hN hl).gen_bdd
      have S2 : EV X τ j (fun M => (gen (fun M ξ => (trace (Wd2 (Qm M) (Vf (Qm M) (X ξ))
            (V2f (Qm M) (X ξ)) l)).re) M - EV X τ j (gen fun M ξ => (trace (Wd2 (Qm M)
            (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l)).re)) ^ 4)
          ≤ V4 X τ j (fun M => LW X (Qm M) l) := by
        have e : gen (fun M ξ => (trace (Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l)).re)
            = fun M => (LW X (Qm M) l).re := funext hg
        rw [e, EV_re bL hX]
        refine EV_mono ((bL.re.sub (Bd.const _)).pow 4) ((bL.sub (Bd.const _)).norm.pow 4) hX
          (fun M _ => ?_) τ j
        rw [← Complex.sub_re, ← (by decide : Even 4).pow_abs]
        exact pow_le_pow_left₀ (abs_nonneg _) (Complex.abs_re_le_norm _) 4
      have S3 := ih l hl hcl
      have t2 : 0 ≤ τ ^ 2 := by positivity
      have hcG := cG_nonneg m
      refine le_trans ?_ (gronwall_step (cA_nonneg m) hE0 t2 j)
      rw [← hb]
      unfold R4 at S3 ⊢
      have S4 := mul_le_mul_of_nonneg_left S3
        (by positivity : 0 ≤ 1 + (3 + 6 * (160 * (m : ℝ) ^ 2)) * τ ^ 2)
      have S5 := mul_le_mul_of_nonneg_left (S2.trans V) t2
      refine S.trans ?_
      have e : b * (1 + cA m * τ ^ 2) + (cE m + K * τ) * τ ^ 2
          = (1 + (3 + 6 * (160 * (m : ℝ) ^ 2)) * τ ^ 2) * b + τ ^ 2 * (cG m * (4 * b + 1))
            + 6 * (160 * (m : ℝ) ^ 2) * τ ^ 2 + K * τ ^ 3 := by
        unfold cA cE; ring
      rw [e]
      linarith

/-- The step width tends to zero. -/
theorem step_small (s : ℝ) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ n : ℕ in atTop, √(s / n) ≤ ε := by
  have h : Tendsto (fun n : ℕ => √(s / n)) atTop (𝓝 √0) :=
    (Real.continuous_sqrt.tendsto 0).comp (tendsto_const_div_atTop_nhds_zero_nat s)
  rw [Real.sqrt_zero] at h
  exact (h.eventually (gt_mem_nhds hε)).mono fun n hn => hn.le

theorem step_time {s : ℝ} (hs : 0 ≤ s) {n j : ℕ} (hj : j ≤ n) : j * √(s / n) ^ 2 ≤ s := by
  rw [Real.sq_sqrt (by positivity)]
  rcases Nat.eq_zero_or_pos n with hn | hn
  · subst hn; simpa using hs
  · have hn' : (0 : ℝ) < n := by exact_mod_cast hn
    have : (j : ℝ) ≤ n := by exact_mod_cast hj
    rw [mul_div_assoc', div_le_iff₀ hn']
    nlinarith

/-- Uniform bound for the fourth central moments of words. -/
theorem FM (m : ℕ) (s : ℝ) (hs : 0 ≤ s) : ∃ C : ℝ, 0 ≤ C ∧ ∀ (N : ℕ) (r : ℝ) (w : Fin N → ℝ)
    (X : Noise N → TransferMatrix N), N ≠ 0 → Gen N r w X → (∀ i, 0 ≤ w i) → (∀ i, w i ≤ 1) →
      ∀ᶠ n : ℕ in atTop, ∀ j ≤ n, WordsV4 X √(s / n) j m C := by
  refine ⟨4 * ((cE m + 1) * s * Real.exp (cA m * s)), by
    have := cE_nonneg m; positivity, fun N r w X hN h h0 h1 => ?_⟩
  obtain ⟨K, hK, H⟩ := FM_aux h h0 h1 hN m
  filter_upwards [step_small s (ε := 1) one_pos, step_small s (ε := 1 / (K + 1)) (by positivity)]
    with n h2 h3 j hj
  refine WordsV4_of_R4 h.slab fun l hl hc => ?_
  refine (H _ ⟨Real.sqrt_nonneg _, h2⟩ j l hl hc).trans ?_
  have t := step_time hs hj
  have k1 : K * √(s / n) ≤ 1 := by
    have h4 : (K + 1) * √(s / n) ≤ 1 := by
      have := mul_le_mul_of_nonneg_left h3 (by positivity : 0 ≤ K + 1)
      rwa [mul_one_div_cancel (by positivity : K + 1 ≠ 0)] at this
    have := Real.sqrt_nonneg (s / n)
    nlinarith
  have t0 : 0 ≤ j * √(s / n) ^ 2 := by positivity
  have c1 := cE_nonneg m
  have c2 := cA_nonneg m
  have k0 : 0 ≤ K * √(s / n) := by positivity
  gcongr

end Wire

end ModFM

section ModLLN1

/-! Limit words: normalisation, Lipschitz bound for the quadratic generator, uniqueness. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set

namespace Wire

section
variable {K : Type*} [TopologicalSpace K] [CompactSpace K]

/-- Normalised limit words. -/
def NzC (l : List (Option (Deco K))) : Prop := ∀ d, some d ∈ l → ‖d‖ ≤ 1

namespace NzC
variable {l l' : List (Option (Deco K))}

theorem append (h : NzC l) (h' : NzC l') : NzC (l ++ l') := by
  intro d hd
  rcases List.mem_append.mp hd with hd | hd
  exacts [h d hd, h' d hd]
theorem left (h : NzC (l ++ l')) : NzC l := fun d hd => h d (List.mem_append_left _ hd)
theorem right (h : NzC (l ++ l')) : NzC l' := fun d hd => h d (List.mem_append_right _ hd)
theorem cons_some {d : Deco K} (hd : ‖d‖ ≤ 1) (h : NzC l) : NzC (some d :: l) := by
  intro e he
  rcases List.mem_cons.mp he with he | he
  · cases he; exact hd
  · exact h e he
theorem cons_none (h : NzC l) : NzC (none :: l) := by
  intro e he
  rcases List.mem_cons.mp he with he | he
  · cases he
  · exact h e he
theorem tail {a} (h : NzC (a :: l)) : NzC l := fun d hd => h d (List.mem_cons_of_mem _ hd)
theorem nil : NzC ([] : List (Option (Deco K))) := fun d hd => by simp at hd

theorem smp {N : ℕ} (p : Fin N → K) (h : NzC l) : Nz (mapW (smp p) l) := by
  intro d hd
  obtain ⟨a, ha, he⟩ := List.mem_map.mp hd
  cases a with
  | none => simp at he
  | some e =>
      have hn := h e ha
      simp only [Option.map_some, Option.some.injEq] at he
      rw [← he, pi_norm_le_iff_of_nonneg zero_le_one]
      intro c
      simp only [Wire.smp, Complex.norm_real]
      exact (e.norm_coe_le_norm _).trans hn
end NzC

theorem norm_upC_le {d : C(K, ℝ)} {c : ℝ} (hc : 0 ≤ c) (h : ‖d‖ ≤ c) : ‖upC d‖ ≤ c := by
  rw [ContinuousMap.norm_le _ hc]
  rintro (x | x)
  · exact (d.norm_coe_le_norm x).trans h
  · simpa [upC] using hc

theorem norm_dnC_le {d : C(K, ℝ)} {c : ℝ} (hc : 0 ≤ c) (h : ‖d‖ ≤ c) : ‖dnC d‖ ≤ c := by
  rw [ContinuousMap.norm_le _ hc]
  rintro (x | x)
  · simpa [dnC] using hc
  · exact (d.norm_coe_le_norm x).trans h

theorem norm_dSC_le {w : C(K, ℝ)} (h0 : ∀ x, 0 ≤ w x) (h1 : ∀ x, w x ≤ 1) : ‖dSC w‖ ≤ 1 := by
  rw [ContinuousMap.norm_le _ zero_le_one]
  rintro (x | x) <;> simp [dSC, upC, dnC, abs_of_nonneg (h0 x), h1 x]

theorem norm_dWC_le {w : C(K, ℝ)} (h0 : ∀ x, 0 ≤ w x) (h1 : ∀ x, w x ≤ 1) : ‖dWC w‖ ≤ 1 := by
  rw [ContinuousMap.norm_le _ zero_le_one]
  rintro (x | x) <;> simp [dWC, upC, dnC, abs_of_nonneg (h0 x), h1 x]

/-- Size of a word. -/
noncomputable def wn : List (Option (Deco K)) → ℝ
  | [] => 1
  | none :: l => wn l
  | some d :: l => max 1 ‖d‖ * wn l

/-- Normalisation of a decoration. -/
noncomputable def nrm (d : Deco K) : Deco K := (max 1 ‖d‖)⁻¹ • d

@[simp] theorem wn_nil : wn ([] : List (Option (Deco K))) = 1 := rfl
@[simp] theorem wn_none (l : List (Option (Deco K))) : wn (none :: l) = wn l := rfl
@[simp] theorem wn_some (d) (l : List (Option (Deco K))) : wn (some d :: l) = max 1 ‖d‖ * wn l := rfl
@[simp] theorem wn_append (l l' : List (Option (Deco K))) : wn (l ++ l') = wn l * wn l' := by
  induction l with
  | nil => simp
  | cons a l ih => cases a <;> simp [ih, mul_assoc]

theorem wn_pos (l : List (Option (Deco K))) : 0 < wn l := by
  induction l with
  | nil => simp
  | cons a l ih =>
      cases a with
      | none => simpa using ih
      | some d => rw [wn_some]; exact mul_pos (lt_max_of_lt_left one_pos) ih

theorem norm_nrm_le (d : Deco K) : ‖nrm d‖ ≤ 1 := by
  have h : 0 < max 1 ‖d‖ := lt_max_of_lt_left one_pos
  rw [nrm, norm_smul, norm_inv, Real.norm_of_nonneg h.le, inv_mul_le_iff₀ h, mul_one]
  exact le_max_right _ _

theorem nrm_of_le {d : Deco K} (h : ‖d‖ ≤ 1) : nrm d = d := by
  rw [nrm, max_eq_left h, inv_one, one_smul]

theorem NzC_nrm (l : List (Option (Deco K))) : NzC (mapW nrm l) := by
  induction l with
  | nil => exact NzC.nil
  | cons a l ih =>
      cases a with
      | none => exact ih.cons_none
      | some d => exact ih.cons_some (norm_nrm_le d)

theorem Wd_nrm {N : ℕ} (p : Fin N → K) (Q : TransferMatrix N) (l : List (Option (Deco K))) :
    Wd Q (mapW (smp p) l) = (wn l : ℂ) • Wd Q (mapW (smp p) (mapW nrm l)) := by
  induction l with
  | nil => simp
  | cons a l ih =>
      cases a with
      | none => simp only [mapW_none, Wd_none, wn_none, ih, Matrix.mul_smul]
      | some d =>
          have h : (max 1 ‖d‖ : ℝ) ≠ 0 := (lt_max_of_lt_left one_pos).ne'
          have e : (diagonal (smp p d) : TransferMatrix N)
              = ((max 1 ‖d‖ : ℝ) : ℂ) • diagonal (smp p (nrm d)) := by
            rw [← Matrix.diagonal_smul]
            congr 1; funext c
            simp only [Pi.smul_apply, smul_eq_mul, smp, nrm, ContinuousMap.smul_apply]
            push_cast
            rw [← mul_assoc, mul_inv_cancel₀ (by exact_mod_cast h), one_mul]
          simp only [mapW_some, Wd_some, wn_some, ih, e, Matrix.mul_smul, Matrix.smul_mul, smul_smul]
          congr 1; push_cast; ring

/-- Functionals that scale correctly in the decorations. -/
def Hom (φ : List (Option (Deco K)) → ℂ) : Prop := ∀ l, φ l = wn l * φ (mapW nrm l)

theorem Hom_ntw {N : ℕ} (p : Fin N → K) (Q : TransferMatrix N) :
    Hom (fun l => ntw Q (mapW (smp p) l)) := fun l => by
  simp only [ntw, tw]
  rw [Wd_nrm p Q l, trace_smul, smul_eq_mul]; ring

theorem GG_nrm {φ : List (Option (Deco K)) → ℂ} (hφ : Hom φ) {dS dW : Deco K} (hS : ‖dS‖ ≤ 1)
    (hW : ‖dW‖ ≤ 1) (wb : ℂ) (l) : GG wb dS dW φ l = wn l * GG wb dS dW φ (mapW nrm l) := by
  have e := GG_mapW nrm wb dS dW φ l
  rw [nrm_of_le hS, nrm_of_le hW] at e
  rw [e]
  have m1 : ∀ (c : ℂ) (f : List (Option (Deco K)) → List (Option (Deco K)) → ℂ) l,
      c * splitQ f l = splitQ (fun a b => c * f a b) l :=
    fun c f l => map_splitQ (AddMonoidHom.mulLeft c) f l
  have eS : max 1 ‖dS‖ = 1 := max_eq_left hS
  have eW : max 1 ‖dW‖ = 1 := max_eq_left hW
  have hOm : ∀ (e₁ e₂ : ℂ) (d : Deco K) (y), ‖d‖ ≤ 1 →
      Om φ e₁ e₂ d y = wn y * Om (fun l => φ (mapW nrm l)) e₁ e₂ d y := by
    intro e₁ e₂ d y hd
    unfold Om
    rw [hφ (some d :: y), hφ (some d :: none :: y), hφ (none :: some d :: y),
      hφ (none :: some d :: none :: y)]
    simp only [wn_some, wn_none, max_eq_left hd, one_mul]
    ring
  have A : splitQ (fun a b => singG φ dW (b ++ a)) l
      = wn l * splitQ (fun a b => singG (fun l => φ (mapW nrm l)) dW (b ++ a)) l := by
    rw [m1]
    refine splitQ_congr fun a b hab => ?_
    unfold singG
    rw [hφ (none :: some dW :: (b ++ a)), hφ (some dW :: none :: (b ++ a)), hab]
    simp only [wn_some, wn_none, eW, one_mul, wn_append]
    push_cast; ring
  have B : splitQ (fun a b => splitQ (fun a' b' => pairG φ dS dW a' (b' ++ a)) b) l
      = wn l * splitQ (fun a b => splitQ (fun a' b' =>
        pairG (fun l => φ (mapW nrm l)) dS dW a' (b' ++ a)) b) l := by
    rw [m1]
    refine splitQ_congr fun a b hab => ?_
    rw [m1]
    refine splitQ_congr fun a' b' hab' => ?_
    unfold pairG
    simp only [hOm _ _ _ _ hS, hOm _ _ _ _ hW]
    rw [hab, hab']
    simp only [wn_none, wn_append]
    push_cast; ring
  unfold GG
  rw [A, B]
  ring

/-- Lipschitz constant of the quadratic generator. -/
noncomputable def cL (m : ℕ) : ℝ := 2 * m + 64 * m ^ 2

theorem norm_Om_le {φ : List (Option (Deco K)) → ℂ} {m : ℕ} {B : ℝ}
    (h : ∀ l, NzC l → cnt l ≤ m → ‖φ l‖ ≤ B) {e₁ e₂ : ℂ} (h1 : ‖e₁‖ ≤ 1) (h2 : ‖e₂‖ ≤ 1)
    {d : Deco K} (hd : ‖d‖ ≤ 1) {y} (hy : NzC y) (hc : cnt y + 2 ≤ m) :
    ‖Om φ e₁ e₂ d y‖ ≤ 4 * B := by
  have a1 := h (some d :: y) (hy.cons_some hd) (by simp; omega)
  have a2 := h (some d :: none :: y) (hy.cons_none.cons_some hd) (by simp; omega)
  have a3 := h (none :: some d :: y) (hy.cons_some hd).cons_none (by simp; omega)
  have a4 := h (none :: some d :: none :: y) (hy.cons_none.cons_some hd).cons_none (by simp; omega)
  have u : ∀ {e z : ℂ}, ‖e‖ ≤ 1 → ‖z‖ ≤ B → ‖e * z‖ ≤ B := fun he hz => by
    rw [norm_mul]; exact (mul_le_of_le_one_left (norm_nonneg _) he).trans hz
  unfold Om
  have t1 := norm_add_le (φ (some d :: y) + e₂ * φ (some d :: none :: y)
    + e₁ * φ (none :: some d :: y)) (e₁ * e₂ * φ (none :: some d :: none :: y))
  have t2 := norm_add_le (φ (some d :: y) + e₂ * φ (some d :: none :: y))
    (e₁ * φ (none :: some d :: y))
  have t3 := norm_add_le (φ (some d :: y)) (e₂ * φ (some d :: none :: y))
  have h12 : ‖e₁ * e₂‖ ≤ 1 := by
    rw [norm_mul]; exact (mul_le_of_le_one_left (norm_nonneg _) h1).trans h2
  linarith [u h2 a2, u h1 a3, u h12 a4]

omit [CompactSpace K] in
theorem Om_sub (φ ψ : List (Option (Deco K)) → ℂ) (e₁ e₂ : ℂ) (d y) :
    Om φ e₁ e₂ d y - Om ψ e₁ e₂ d y = Om (fun l => φ l - ψ l) e₁ e₂ d y := by
  unfold Om; ring

theorem GG_lip {φ ψ : List (Option (Deco K)) → ℂ} {m : ℕ} {b : ℝ}
    (hφ : ∀ l, NzC l → cnt l ≤ m → ‖φ l‖ ≤ 2) (hψ : ∀ l, NzC l → cnt l ≤ m → ‖ψ l‖ ≤ 2)
    (h : ∀ l, NzC l → cnt l ≤ m → ‖φ l - ψ l‖ ≤ b) {wb : ℂ} (hwb : ‖wb‖ ≤ 1) {dS dW : Deco K}
    (hS : ‖dS‖ ≤ 1) (hW : ‖dW‖ ≤ 1) {l} (hl : NzC l) (hc : cnt l ≤ m) :
    ‖GG wb dS dW φ l - GG wb dS dW ψ l‖ ≤ cL m * b := by
  have hb : 0 ≤ b := (norm_nonneg _).trans (h [] NzC.nil (by simp))
  have sub_split : ∀ (f g : List (Option (Deco K)) → List (Option (Deco K)) → ℂ) l,
      splitQ f l - splitQ g l = splitQ (fun a b => f a b - g a b) l := by
    intro f g l
    have := splitQ_add (fun a b => f a b - g a b) g l
    simp only [sub_add_cancel] at this
    rw [this, add_sub_cancel_right]
  have cm : (cnt l : ℝ) ≤ m := by exact_mod_cast hc
  have e : GG wb dS dW φ l - GG wb dS dW ψ l
      = -wb * splitQ (fun a b => singG φ dW (b ++ a) - singG ψ dW (b ++ a)) l
        - (1 / 4) * splitQ (fun a b => splitQ (fun a' b' =>
          pairG φ dS dW a' (b' ++ a) - pairG ψ dS dW a' (b' ++ a)) b) l := by
    unfold GG
    rw [← sub_split]
    have : splitQ (fun a b => splitQ (fun a' b' =>
          pairG φ dS dW a' (b' ++ a) - pairG ψ dS dW a' (b' ++ a)) b) l
        = splitQ (fun a b => splitQ (fun a' b' => pairG φ dS dW a' (b' ++ a)) b
          - splitQ (fun a' b' => pairG ψ dS dW a' (b' ++ a)) b) l :=
      splitQ_congr fun a b _ => (sub_split _ _ _).symm
    rw [this, ← sub_split]
    ring
  rw [e]
  have s1 : ‖splitQ (fun a b => singG φ dW (b ++ a) - singG ψ dW (b ++ a)) l‖ ≤ cnt l * (2 * b) := by
    refine norm_splitQ_le fun a b' hab => ?_
    rw [hab] at hl hc
    have hz := hl.right.tail.append hl.left
    have hcz : cnt (b' ++ a) + 1 ≤ m := by simp at hc ⊢; omega
    unfold singG
    have a1 := h (none :: some dW :: (b' ++ a)) (hz.cons_some hW).cons_none (by simpa using hcz)
    have a2 := h (some dW :: none :: (b' ++ a)) (hz.cons_none.cons_some hW) (by simpa using hcz)
    rw [add_sub_add_comm]
    refine (norm_add_le _ _).trans (by linarith)
  have s2 : ‖splitQ (fun a b => splitQ (fun a' b' =>
      pairG φ dS dW a' (b' ++ a) - pairG ψ dS dW a' (b' ++ a)) b) l‖ ≤ cnt l * (m * (256 * b)) := by
    refine norm_splitQ_le fun a b₁ hab => ?_
    rw [hab] at hl hc
    have hb1 := hl.right.tail
    have hcb : cnt b₁ ≤ m := by simp at hc; omega
    have cb : (cnt b₁ : ℝ) ≤ m := by exact_mod_cast hcb
    refine (norm_splitQ_le (C := 256 * b) fun a' b' hab' => ?_).trans
      (mul_le_mul_of_nonneg_right cb (by positivity))
    rw [hab'] at hb1 hc
    have hy := hb1.left
    have hz := hb1.right.tail.append hl.left
    have cy : cnt a' + 2 ≤ m := by simp at hc; omega
    have cz : cnt (b' ++ a) + 2 ≤ m := by simp at hc ⊢; omega
    have n1 : ‖(1 : ℂ)‖ ≤ 1 := by simp
    have n2 : ‖(-1 : ℂ)‖ ≤ 1 := by simp
    have pr : ∀ {e₁ e₂ e₃ e₄ : ℂ} {d d' : Deco K}, ‖e₁‖ ≤ 1 → ‖e₂‖ ≤ 1 → ‖e₃‖ ≤ 1 → ‖e₄‖ ≤ 1 →
        ‖d‖ ≤ 1 → ‖d'‖ ≤ 1 → ‖Om φ e₁ e₂ d a' * Om φ e₃ e₄ d' (b' ++ a)
          - Om ψ e₁ e₂ d a' * Om ψ e₃ e₄ d' (b' ++ a)‖ ≤ 64 * b := by
      intro e₁ e₂ e₃ e₄ d d' h1 h2 h3 h4 hd hd'
      have x1 := norm_Om_le hφ h1 h2 hd hy cy
      have x2 := norm_Om_le hψ h3 h4 hd' hz cz
      have x3 := norm_Om_le (φ := fun l => φ l - ψ l) h h1 h2 hd hy cy
      have x4 := norm_Om_le (φ := fun l => φ l - ψ l) h h3 h4 hd' hz cz
      rw [← Om_sub] at x3 x4
      have e : Om φ e₁ e₂ d a' * Om φ e₃ e₄ d' (b' ++ a) - Om ψ e₁ e₂ d a' * Om ψ e₃ e₄ d' (b' ++ a)
          = Om φ e₁ e₂ d a' * (Om φ e₃ e₄ d' (b' ++ a) - Om ψ e₃ e₄ d' (b' ++ a))
            + (Om φ e₁ e₂ d a' - Om ψ e₁ e₂ d a') * Om ψ e₃ e₄ d' (b' ++ a) := by ring
      rw [e]
      refine (norm_add_le _ _).trans ?_
      rw [norm_mul, norm_mul]
      have y1 := mul_le_mul x1 x4 (norm_nonneg _) (by norm_num)
      have y2 := mul_le_mul x3 x2 (norm_nonneg _) (by positivity)
      linarith
    have p1 := pr (d := dS) (d' := dS) n2 n1 n2 n1 hS hS
    have p2 := pr (d := dW) (d' := dW) n1 n1 n2 n2 hW hW
    have p3 := pr (d := dW) (d' := dW) n2 n2 n1 n1 hW hW
    have p4 := pr (d := dS) (d' := dS) n1 n2 n1 n2 hS hS
    unfold pairG
    set x1 := Om φ (-1) 1 dS a' * Om φ (-1) 1 dS (b' ++ a)
    set x2 := Om φ 1 1 dW a' * Om φ (-1) (-1) dW (b' ++ a)
    set x3 := Om φ (-1) (-1) dW a' * Om φ 1 1 dW (b' ++ a)
    set x4 := Om φ 1 (-1) dS a' * Om φ 1 (-1) dS (b' ++ a)
    set z1 := Om ψ (-1) 1 dS a' * Om ψ (-1) 1 dS (b' ++ a)
    set z2 := Om ψ 1 1 dW a' * Om ψ (-1) (-1) dW (b' ++ a)
    set z3 := Om ψ (-1) (-1) dW a' * Om ψ 1 1 dW (b' ++ a)
    set z4 := Om ψ 1 (-1) dS a' * Om ψ 1 (-1) dS (b' ++ a)
    have e : x1 - x2 - x3 + x4 - (z1 - z2 - z3 + z4)
        = (x1 - z1) - (x2 - z2) - (x3 - z3) + (x4 - z4) := by ring
    rw [e]
    have t1 := norm_add_le ((x1 - z1) - (x2 - z2) - (x3 - z3)) (x4 - z4)
    have t2 := norm_sub_le ((x1 - z1) - (x2 - z2)) (x3 - z3)
    have t3 := norm_sub_le (x1 - z1) (x2 - z2)
    linarith
  refine (norm_sub_le _ _).trans ?_
  rw [norm_mul, norm_mul, norm_neg]
  have q : ‖(1 / 4 : ℂ)‖ = 1 / 4 := by simp
  rw [q]
  have r1 : ‖wb‖ * ‖splitQ (fun a b => singG φ dW (b ++ a) - singG ψ dW (b ++ a)) l‖ ≤ m * (2 * b) :=
    (mul_le_of_le_one_left (norm_nonneg _) hwb).trans
      (s1.trans (mul_le_mul_of_nonneg_right cm (by positivity)))
  have r2 := s2.trans (mul_le_mul_of_nonneg_right cm (by positivity : 0 ≤ (m : ℝ) * (256 * b)))
  unfold cL
  nlinarith

/-- Uniqueness for the limiting evolution of word functionals. -/
theorem lln_unique {s wb : ℝ} (hs : 0 ≤ s) (hwb : |wb| ≤ 1) {dS dW : Deco K} (hS : ‖dS‖ ≤ 1)
    (hW : ‖dW‖ ≤ 1) {φ ψ : ℝ → List (Option (Deco K)) → ℂ}
    (hφ : ∀ t ∈ Icc 0 s, ∀ l, NzC l → ‖φ t l‖ ≤ 2) (hψ : ∀ t ∈ Icc 0 s, ∀ l, NzC l → ‖ψ t l‖ ≤ 2)
    (oφ : ∀ l, ∀ t ∈ Icc 0 s,
      HasDerivWithinAt (fun r => φ r l) (GG wb dS dW (φ t) l) (Icc 0 s) t)
    (oψ : ∀ l, ∀ t ∈ Icc 0 s,
      HasDerivWithinAt (fun r => ψ r l) (GG wb dS dW (ψ t) l) (Icc 0 s) t)
    (h0 : ∀ l, NzC l → φ 0 l = ψ 0 l) : ∀ t ∈ Icc 0 s, ∀ l, NzC l → φ t l = ψ t l := by
  intro t ht l hl
  have hw : ‖(wb : ℂ)‖ ≤ 1 := by rw [Complex.norm_real]; exact hwb
  let I := {k : List (Option (Deco K)) // NzC k ∧ cnt k ≤ cnt l}
  have key := UL.family_gronwall (I := I) (s := s) (C := cL (cnt l)) (B := 4) hs
    (by unfold cL; positivity) (δ := fun i t => φ t i.1 - ψ t i.1)
    (D := fun i t => GG wb dS dW (φ t) i.1 - GG wb dS dW (ψ t) i.1)
    (fun i => by simp only [h0 i.1 i.2.1, sub_self])
    (fun i t ht => (norm_sub_le _ _).trans (by linarith [hφ t ht i.1 i.2.1, hψ t ht i.1 i.2.1]))
    (fun i t ht => (oφ i.1 t ht).sub (oψ i.1 t ht))
    (fun t ht b hb i => GG_lip (fun k hk _ => hφ t ht k hk) (fun k hk _ => hψ t ht k hk)
      (fun k hk hc => hb ⟨k, hk, hc⟩) hw hS hW i.2.1 i.2.2)
  exact sub_eq_zero.mp (key ⟨l, hl, le_rfl⟩ t ht)

end

end Wire

end ModLLN1

section ModLLN2

/-! Finite `N`: the expected word functional almost solves the closed quadratic evolution. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

section formal
variable {α β : Type*}

theorem splitQ_sub [AddCommGroup β] (f g : List (Option α) → List (Option α) → β) (l) :
    splitQ (fun a b => f a b - g a b) l = splitQ f l - splitQ g l := by
  have := splitQ_add (fun a b => f a b - g a b) g l
  simp only [sub_add_cancel] at this
  rw [this, add_sub_cancel_right]

theorem continuous_splitQ {T : Type*} [TopologicalSpace T] [AddCommMonoid β] [TopologicalSpace β]
    [ContinuousAdd β] {f : T → List (Option α) → List (Option α) → β}
    (h : ∀ a b, Continuous fun x => f x a b) (l) : Continuous fun x => splitQ (f x) l := by
  induction l generalizing f with
  | nil => exact continuous_const
  | cons a l ih =>
      cases a with
      | none => exact (h [] l).add (ih fun a b => h (none :: a) b)
      | some d => exact ih fun a b => h (some d :: a) b

/-- The quadratic generator is a continuous function of the word functional. -/
theorem continuous_GG (wb : ℂ) (dS dW : α) (l : List (Option α)) :
    Continuous fun φ : List (Option α) → ℂ => GG wb dS dW φ l := by
  unfold GG
  refine Continuous.sub (Continuous.mul continuous_const (continuous_splitQ (fun a b => ?_) l))
    (Continuous.mul continuous_const (continuous_splitQ (fun a b =>
      continuous_splitQ (fun a' b' => ?_) b) l))
  · unfold singG; fun_prop
  · unfold pairG Om; fun_prop

end formal

variable {N : ℕ} {X : Noise N → TransferMatrix N} {τ : ℝ} {j : ℕ}

theorem EV_mul_left (a : ℂ) (f : TransferMatrix N → ℂ) :
    EV X τ j (fun M => a * f M) = a * EV X τ j f := integral_const_mul a _

/-- Second central moment. -/
noncomputable def V2 (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ) (f : TransferMatrix N → ℂ) :
    ℝ := EV X τ j (fun M => ‖f M - EV X τ j f‖ ^ 2)

theorem V2_le_V4 {f : TransferMatrix N → ℂ} {c B : ℝ} (hX : Slab X) (h : V4B X τ j f c B) :
    V2 X τ j f ≤ (1 + B) / 2 := by
  have b := (h.bd.sub (Bd.const (EV X τ j f))).norm
  have := EV_mono (b.pow 2) (((Bd.const (1 : ℝ)).add (b.pow 4)).const_mul (1 / 2)) hX
    (fun M _ => by nlinarith [sq_nonneg (‖f M - EV X τ j f‖ ^ 2 - 1)]) τ j
  rw [EV_const_mul, EV_add (Bd.const 1) (b.pow 4) hX, EV_const] at this
  have hv := h.v
  unfold V4 at hv
  unfold V2
  linarith

/-- Expectation of a product versus the product of the expectations. -/
theorem cov_le_V2 {f g : TransferMatrix N → ℂ} {c c' : ℝ} (hX : Slab X) (hf : Bd f c)
    (hg : Bd g c') : ‖EV X τ j (fun M => f M * g M) - EV X τ j f * EV X τ j g‖
      ≤ (V2 X τ j f + V2 X τ j g) / 2 := by
  set a := EV X τ j f with ha
  set b := EV X τ j g with hb
  have fa := hf.sub (Bd.const a)
  have gb := hg.sub (Bd.const b)
  have e : EV X τ j (fun M => f M * g M) - a * b = EV X τ j (fun M => (f M - a) * (g M - b)) := by
    have e1 : (fun M => (f M - a) * (g M - b))
        = fun M => (f M * g M - (a * g M + b * f M)) + a * b := by funext M; ring
    rw [e1, EV_add ((hf.mul hg).sub ((hg.const_mul a).add (hf.const_mul b))) (Bd.const _) hX,
      EV_sub (hf.mul hg) ((hg.const_mul a).add (hf.const_mul b)) hX,
      EV_add (hg.const_mul a) (hf.const_mul b) hX, EV_mul_left, EV_mul_left, EV_const, ← ha, ← hb]
    ring
  rw [e]
  refine (norm_EV_le_EV_norm _ τ j).trans ?_
  have := EV_mono (fa.mul gb).norm (((fa.norm.pow 2).add (gb.norm.pow 2)).const_mul (1 / 2)) hX
    (fun M _ => by
      rw [norm_mul]
      nlinarith [sq_nonneg (‖f M - a‖ - ‖g M - b‖)]) τ j
  rw [EV_const_mul, EV_add (fa.norm.pow 2) (gb.norm.pow 2) hX] at this
  unfold V2
  linarith

theorem cov_V4B {f g : TransferMatrix N → ℂ} {c c' B B' : ℝ} (hX : Slab X) (hf : V4B X τ j f c B)
    (hg : V4B X τ j g c' B') :
    ‖EV X τ j (fun M => f M * g M) - EV X τ j f * EV X τ j g‖ ≤ 1 + B + B' := by
  have h1 := cov_le_V2 (τ := τ) (j := j) hX hf.bd hg.bd
  have h2 := V2_le_V4 hX hf
  have h3 := V2_le_V4 hX hg
  linarith [hf.nonneg hX, hg.nonneg hX]

theorem EV_splitQ {α : Type*} (hX : Slab X) {c : ℝ} {l : List (Option α)}
    {φ : TransferMatrix N → List (Option α) → List (Option α) → ℂ}
    (h : ∀ a b, l = a ++ none :: b → Bd (fun M => φ M a b) c) :
    EV X τ j (fun M => splitQ (φ M) l) = splitQ (fun a b => EV X τ j (fun M => φ M a b)) l
      ∧ Bd (fun M => splitQ (φ M) l) (cnt l * c) := by
  induction l generalizing φ with
  | nil =>
      refine ⟨?_, ?_⟩
      · simp only [splitQ]; exact EV_const 0 τ j
      · simpa [splitQ] using (Bd.const (N := N) (0 : ℂ))
  | cons a l ih =>
      cases a with
      | none =>
          have h1 := h [] l rfl
          obtain ⟨e2, b2⟩ := ih (φ := fun M a b => φ M (none :: a) b)
            fun a b hab => h (none :: a) b (by rw [hab]; rfl)
          refine ⟨?_, ?_⟩
          · simp only [splitQ]
            rw [EV_add h1 b2 hX, e2]
          · refine (h1.add b2).mono (le_of_eq ?_)
            simp only [cnt_none]; push_cast; ring
      | some d =>
          exact ih (φ := fun M a b => φ M (some d :: a) b)
            fun a b hab => h (some d :: a) b (by rw [hab]; rfl)

/-- Expected word functional. -/
noncomputable def aN (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ)
    (l : List (Option (Chan N → ℂ))) : ℂ := EV X τ j (fun M => ntw (Qm M) l)

theorem aN_eq (l : List (Option (Chan N → ℂ))) :
    aN X τ j l = EV X τ j (fun M => tw (Qm M) l) / N := by
  unfold aN ntw
  simp only [div_eq_inv_mul]
  exact EV_mul_left _ _

theorem Om_aN {m : ℕ} {b : ℝ} (hX : Slab X) (H : WordsV4 X τ j m b) {d : Chan N → ℂ}
    (hd : ‖d‖ ≤ 1) (e₁ e₂ : ℂ) {y : List (Option (Chan N → ℂ))} (hy : Nz y) (hc : cnt y + 2 ≤ m) :
    Om (aN X τ j) e₁ e₂ d y = EV X τ j (fun M => Om (tw (Qm M)) e₁ e₂ d y) / N := by
  have a1 := (H (some d :: y) (hy.cons_some hd) (by simp; omega)).bd
  have a2 := (H (some d :: none :: y) (hy.cons_none.cons_some hd) (by simp; omega)).bd.const_mul e₂
  have a3 := (H (none :: some d :: y) (hy.cons_some hd).cons_none (by simp; omega)).bd.const_mul e₁
  have a4 := (H (none :: some d :: none :: y) (hy.cons_none.cons_some hd).cons_none
    (by simp; omega)).bd.const_mul (e₁ * e₂)
  unfold Om
  rw [EV_add ((a1.add a2).add a3) a4 hX, EV_add (a1.add a2) a3 hX, EV_add a1 a2 hX, EV_mul_left,
    EV_mul_left, EV_mul_left]
  simp only [aN_eq]
  ring

theorem pairG_aN {m : ℕ} {b : ℝ} (hX : Slab X) (H : WordsV4 X τ j m b)
    {dS dW : Chan N → ℂ} (hS : ‖dS‖ ≤ 1) (hW : ‖dW‖ ≤ 1) {y z : List (Option (Chan N → ℂ))}
    (hy : Nz y) (hz : Nz z) (hc : cnt y + 2 ≤ m) (hc' : cnt z + 2 ≤ m) :
    ‖EV X τ j (fun M => pairG (ntw (Qm M)) dS dW y z) - pairG (aN X τ j) dS dW y z‖
      ≤ 4 * (1 + 2192 * b) / N ^ 2 := by
  have n1 : ‖(1 : ℂ)‖ ≤ 1 := by simp
  have n2 : ‖(-1 : ℂ)‖ ≤ 1 := by simp
  have pr : ∀ {e₁ e₂ e₃ e₄ : ℂ} {d d' : Chan N → ℂ}, ‖e₁‖ ≤ 1 → ‖e₂‖ ≤ 1 → ‖e₃‖ ≤ 1 → ‖e₄‖ ≤ 1 →
      ‖d‖ ≤ 1 → ‖d'‖ ≤ 1 →
      Bd (fun M => Om (tw (Qm M)) e₁ e₂ d y * Om (tw (Qm M)) e₃ e₄ d' z) ((8 * N) * (8 * N)) ∧
      ‖EV X τ j (fun M => Om (tw (Qm M)) e₁ e₂ d y * Om (tw (Qm M)) e₃ e₄ d' z)
        - EV X τ j (fun M => Om (tw (Qm M)) e₁ e₂ d y) * EV X τ j (fun M => Om (tw (Qm M)) e₃ e₄ d' z)‖
        ≤ 1 + 2192 * b := by
    intro e₁ e₂ e₃ e₄ d d' h1 h2 h3 h4 hd hd'
    have x1 := V4B_Om hX H hd h1 h2 hy hc
    have x2 := V4B_Om hX H hd' h3 h4 hz hc'
    exact ⟨x1.bd.mul x2.bd, (cov_V4B hX x1 x2).trans (by linarith)⟩
  obtain ⟨b1, p1⟩ := pr (d := dS) (d' := dS) n2 n1 n2 n1 hS hS
  obtain ⟨b2, p2⟩ := pr (d := dW) (d' := dW) n1 n1 n2 n2 hW hW
  obtain ⟨b3, p3⟩ := pr (d := dW) (d' := dW) n2 n2 n1 n1 hW hW
  obtain ⟨b4, p4⟩ := pr (d := dS) (d' := dS) n1 n2 n1 n2 hS hS
  have e : EV X τ j (fun M => pairG (ntw (Qm M)) dS dW y z)
      = (EV X τ j (fun M => Om (tw (Qm M)) (-1) 1 dS y * Om (tw (Qm M)) (-1) 1 dS z)
        - EV X τ j (fun M => Om (tw (Qm M)) 1 1 dW y * Om (tw (Qm M)) (-1) (-1) dW z)
        - EV X τ j (fun M => Om (tw (Qm M)) (-1) (-1) dW y * Om (tw (Qm M)) 1 1 dW z)
        + EV X τ j (fun M => Om (tw (Qm M)) 1 (-1) dS y * Om (tw (Qm M)) 1 (-1) dS z)) / N ^ 2 := by
    rw [← EV_sub b1 b2 hX, ← EV_sub (b1.sub b2) b3 hX, ← EV_add ((b1.sub b2).sub b3) b4 hX,
      div_eq_inv_mul, ← EV_mul_left]
    congr 1; funext M
    unfold pairG; simp only [Om_ntw]; ring
  rw [e]
  unfold pairG
  rw [Om_aN hX H hS _ _ hy hc, Om_aN hX H hS _ _ hz hc', Om_aN hX H hW _ _ hy hc,
    Om_aN hX H hW _ _ hz hc', Om_aN hX H hW _ _ hy hc, Om_aN hX H hW _ _ hz hc',
    Om_aN hX H hS _ _ hy hc, Om_aN hX H hS _ _ hz hc']
  set E1 := EV X τ j (fun M => Om (tw (Qm M)) (-1) 1 dS y * Om (tw (Qm M)) (-1) 1 dS z)
  set E2 := EV X τ j (fun M => Om (tw (Qm M)) 1 1 dW y * Om (tw (Qm M)) (-1) (-1) dW z)
  set E3 := EV X τ j (fun M => Om (tw (Qm M)) (-1) (-1) dW y * Om (tw (Qm M)) 1 1 dW z)
  set E4 := EV X τ j (fun M => Om (tw (Qm M)) 1 (-1) dS y * Om (tw (Qm M)) 1 (-1) dS z)
  set P1 := EV X τ j (fun M => Om (tw (Qm M)) (-1) 1 dS y) * EV X τ j (fun M => Om (tw (Qm M)) (-1) 1 dS z)
    with hP1
  set P2 := EV X τ j (fun M => Om (tw (Qm M)) 1 1 dW y) * EV X τ j (fun M => Om (tw (Qm M)) (-1) (-1) dW z)
    with hP2
  set P3 := EV X τ j (fun M => Om (tw (Qm M)) (-1) (-1) dW y) * EV X τ j (fun M => Om (tw (Qm M)) 1 1 dW z)
    with hP3
  set P4 := EV X τ j (fun M => Om (tw (Qm M)) 1 (-1) dS y) * EV X τ j (fun M => Om (tw (Qm M)) 1 (-1) dS z)
    with hP4
  have e2 : (E1 - E2 - E3 + E4) / N ^ 2
      - (EV X τ j (fun M => Om (tw (Qm M)) (-1) 1 dS y) / N * (EV X τ j (fun M => Om (tw (Qm M)) (-1) 1 dS z) / N)
        - EV X τ j (fun M => Om (tw (Qm M)) 1 1 dW y) / N * (EV X τ j (fun M => Om (tw (Qm M)) (-1) (-1) dW z) / N)
        - EV X τ j (fun M => Om (tw (Qm M)) (-1) (-1) dW y) / N * (EV X τ j (fun M => Om (tw (Qm M)) 1 1 dW z) / N)
        + EV X τ j (fun M => Om (tw (Qm M)) 1 (-1) dS y) / N * (EV X τ j (fun M => Om (tw (Qm M)) 1 (-1) dS z) / N))
      = ((E1 - P1) - (E2 - P2) - (E3 - P3) + (E4 - P4)) / N ^ 2 := by
    rw [hP1, hP2, hP3, hP4]; ring
  rw [e2, norm_div]
  have hn : ‖((N : ℂ) ^ 2)‖ = (N : ℝ) ^ 2 := by simp
  rw [hn]
  refine div_le_div_of_nonneg_right ?_ (by positivity)
  have t1 := norm_add_le ((E1 - P1) - (E2 - P2) - (E3 - P3)) (E4 - P4)
  have t2 := norm_sub_le ((E1 - P1) - (E2 - P2)) (E3 - P3)
  have t3 := norm_sub_le (E1 - P1) (E2 - P2)
  linarith

end Wire

end ModLLN2

section ModLLN3

/-! One step of the expected word functional. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ} {X : Noise N → TransferMatrix N} {τ : ℝ} {j : ℕ}

theorem continuous_ntw (l : List (Option (Chan N → ℂ))) :
    Continuous fun M : TransferMatrix N => ntw (Qm M) l := by
  unfold ntw; exact (continuous_tw l).div_const _

theorem two_N_div (N : ℕ) : 2 * (N : ℝ) / N ≤ 2 := by
  rcases Nat.eq_zero_or_pos N with h | h
  · subst h; simp
  · have : (N : ℝ) ≠ 0 := by exact_mod_cast h.ne'
    rw [mul_div_assoc, div_self this, mul_one]

theorem Bd_ntw {l : List (Option (Chan N → ℂ))} (hl : Nz l) : Bd (fun M => ntw (Qm M) l) 2 := by
  refine ⟨continuous_ntw l, fun M _ => ?_⟩
  unfold ntw
  rw [norm_div, Complex.norm_natCast]
  exact (div_le_div_of_nonneg_right (tw_norm_le (norm_Qm_le M) hl) (by positivity)).trans
    (two_N_div N)

theorem continuous_GG_ntw (wb : ℂ) (dS dW : Chan N → ℂ) (l) :
    Continuous fun M : TransferMatrix N => GG wb dS dW (ntw (Qm M)) l :=
  (continuous_GG wb dS dW l).comp (continuous_pi fun k => continuous_ntw k)

theorem Bd_Om_ntw {d : Chan N → ℂ} (hd : ‖d‖ ≤ 1) {e₁ e₂ : ℂ} (h1 : ‖e₁‖ ≤ 1) (h2 : ‖e₂‖ ≤ 1)
    {y : List (Option (Chan N → ℂ))} (hy : Nz y) :
    Bd (fun M => Om (ntw (Qm M)) e₁ e₂ d y) 8 := by
  have u : ∀ {e : ℂ} {f : TransferMatrix N → ℂ}, ‖e‖ ≤ 1 → Bd f 2 → Bd (fun M => e * f M) 2 :=
    fun he hf => (hf.const_mul _).mono (by linarith)
  have a1 := Bd_ntw (hy.cons_some hd)
  have a2 := u h2 (Bd_ntw (hy.cons_none.cons_some hd))
  have a3 := u h1 (Bd_ntw (hy.cons_some hd).cons_none)
  have a4 := u (e := e₁ * e₂) (by
    rw [norm_mul]; exact (mul_le_of_le_one_left (norm_nonneg _) h1).trans h2)
    (Bd_ntw (hy.cons_none.cons_some hd).cons_none)
  exact (((a1.add a2).add a3).add a4).mono (by norm_num)

theorem Bd_pairG_ntw {dS dW : Chan N → ℂ} (hS : ‖dS‖ ≤ 1) (hW : ‖dW‖ ≤ 1)
    {y z : List (Option (Chan N → ℂ))} (hy : Nz y) (hz : Nz z) :
    Bd (fun M => pairG (ntw (Qm M)) dS dW y z) 256 := by
  have n1 : ‖(1 : ℂ)‖ ≤ 1 := by simp
  have n2 : ‖(-1 : ℂ)‖ ≤ 1 := by simp
  exact ((((Bd_Om_ntw hS n2 n1 hy).mul (Bd_Om_ntw hS n2 n1 hz)).sub
    ((Bd_Om_ntw hW n1 n1 hy).mul (Bd_Om_ntw hW n2 n2 hz))).sub
    ((Bd_Om_ntw hW n2 n2 hy).mul (Bd_Om_ntw hW n1 n1 hz))).add
    ((Bd_Om_ntw hS n1 n2 hy).mul (Bd_Om_ntw hS n1 n2 hz)) |>.mono (by norm_num)

/-- Expectation of the quadratic generator versus the generator of the expectation. -/
theorem GG_factor (hX : Slab X) {m : ℕ} {b : ℝ} (hb : 0 ≤ b) (H : WordsV4 X τ j m b) (wb : ℂ)
    {dS dW : Chan N → ℂ} (hS : ‖dS‖ ≤ 1) (hW : ‖dW‖ ≤ 1) {l : List (Option (Chan N → ℂ))}
    (hl : Nz l) (hc : cnt l ≤ m) :
    (∃ c, Bd (fun M => GG wb dS dW (ntw (Qm M)) l) c) ∧
    ‖EV X τ j (fun M => GG wb dS dW (ntw (Qm M)) l) - GG wb dS dW (aN X τ j) l‖
      ≤ m ^ 2 * (1 + 2192 * b) / N ^ 2 := by
  have cm : (cnt l : ℝ) ≤ m := by exact_mod_cast hc
  -- single part
  have S := EV_splitQ (X := X) (τ := τ) (j := j) hX (c := 4) (l := l)
    (φ := fun M a b => singG (ntw (Qm M)) dW (b ++ a)) fun a b' hab => by
      rw [hab] at hl
      have hz := hl.right.tail.append hl.left
      exact ((Bd_ntw (hz.cons_some hW).cons_none).add (Bd_ntw (hz.cons_none.cons_some hW))).mono
        (by norm_num)
  have S2 : splitQ (fun a b => EV X τ j (fun M => singG (ntw (Qm M)) dW (b ++ a))) l
      = splitQ (fun a b => singG (aN X τ j) dW (b ++ a)) l := by
    refine splitQ_congr fun a b' hab => ?_
    rw [hab] at hl
    have hz := hl.right.tail.append hl.left
    exact EV_add (Bd_ntw (hz.cons_some hW).cons_none) (Bd_ntw (hz.cons_none.cons_some hW)) hX τ j
  -- pair part
  have P1 : ∀ a b₁, l = a ++ none :: b₁ →
      EV X τ j (fun M => splitQ (fun a' b' => pairG (ntw (Qm M)) dS dW a' (b' ++ a)) b₁)
        = splitQ (fun a' b' => EV X τ j (fun M => pairG (ntw (Qm M)) dS dW a' (b' ++ a))) b₁ ∧
      Bd (fun M => splitQ (fun a' b' => pairG (ntw (Qm M)) dS dW a' (b' ++ a)) b₁) (m * 256) := by
    intro a b₁ hab
    rw [hab] at hl hc
    have hb1 := hl.right.tail
    have hcb : cnt b₁ ≤ m := by simp at hc; omega
    have cb : (cnt b₁ : ℝ) ≤ m := by exact_mod_cast hcb
    have := EV_splitQ (X := X) (τ := τ) (j := j) hX (c := 256) (l := b₁)
      (φ := fun M a' b' => pairG (ntw (Qm M)) dS dW a' (b' ++ a)) fun a' b' hab' => by
        rw [hab'] at hb1
        exact Bd_pairG_ntw hS hW hb1.left (hb1.right.tail.append hl.left)
    exact ⟨this.1, this.2.mono (by gcongr)⟩
  have P := EV_splitQ (X := X) (τ := τ) (j := j) hX (c := m * 256) (l := l)
    (φ := fun M a b => splitQ (fun a' b' => pairG (ntw (Qm M)) dS dW a' (b' ++ a)) b)
    fun a b₁ hab => (P1 a b₁ hab).2
  have hBd := (S.2.const_mul (-wb)).sub (P.2.const_mul (1 / 4))
  refine ⟨⟨_, hBd⟩, ?_⟩
  have e : EV X τ j (fun M => GG wb dS dW (ntw (Qm M)) l) - GG wb dS dW (aN X τ j) l
      = -(1 / 4) * splitQ (fun a b => splitQ (fun a' b' =>
          EV X τ j (fun M => pairG (ntw (Qm M)) dS dW a' (b' ++ a))
            - pairG (aN X τ j) dS dW a' (b' ++ a)) b) l := by
    have e1 : EV X τ j (fun M => GG wb dS dW (ntw (Qm M)) l)
        = -wb * splitQ (fun a b => singG (aN X τ j) dW (b ++ a)) l
          - (1 / 4) * splitQ (fun a b => splitQ (fun a' b' =>
            EV X τ j (fun M => pairG (ntw (Qm M)) dS dW a' (b' ++ a))) b) l := by
      unfold GG
      rw [EV_sub (S.2.const_mul (-wb)) (P.2.const_mul (1 / 4)) hX, EV_mul_left, EV_mul_left, S.1,
        S2, P.1]
      congr 2
      exact splitQ_congr fun a b₁ hab => (P1 a b₁ hab).1
    rw [e1]
    unfold GG
    have : splitQ (fun a b => splitQ (fun a' b' =>
          EV X τ j (fun M => pairG (ntw (Qm M)) dS dW a' (b' ++ a))
            - pairG (aN X τ j) dS dW a' (b' ++ a)) b) l
        = splitQ (fun a b => splitQ (fun a' b' =>
            EV X τ j (fun M => pairG (ntw (Qm M)) dS dW a' (b' ++ a))) b
          - splitQ (fun a' b' => pairG (aN X τ j) dS dW a' (b' ++ a)) b) l :=
      splitQ_congr fun a b _ => splitQ_sub _ _ _
    rw [this, splitQ_sub]
    ring
  rw [e, norm_mul]
  have q : ‖(-(1 / 4) : ℂ)‖ = 1 / 4 := by simp
  rw [q]
  have B : ‖splitQ (fun a b => splitQ (fun a' b' =>
      EV X τ j (fun M => pairG (ntw (Qm M)) dS dW a' (b' ++ a))
        - pairG (aN X τ j) dS dW a' (b' ++ a)) b) l‖
      ≤ cnt l * (m * (4 * (1 + 2192 * b) / N ^ 2)) := by
    refine norm_splitQ_le fun a b₁ hab => ?_
    rw [hab] at hl hc
    have hb1 := hl.right.tail
    have hcb : cnt b₁ ≤ m := by simp at hc; omega
    have cb : (cnt b₁ : ℝ) ≤ m := by exact_mod_cast hcb
    refine (norm_splitQ_le (C := 4 * (1 + 2192 * b) / N ^ 2) fun a' b' hab' => ?_).trans
      (mul_le_mul_of_nonneg_right cb (by positivity))
    rw [hab'] at hb1 hc
    exact pairG_aN hX H hS hW hb1.left (hb1.right.tail.append hl.left)
      (by simp at hc; omega) (by simp at hc ⊢; omega)
  have B2 := B.trans (mul_le_mul_of_nonneg_right cm (by positivity :
    0 ≤ (m : ℝ) * (4 * (1 + 2192 * b) / N ^ 2)))
  calc 1 / 4 * _ ≤ 1 / 4 * ((m : ℝ) * (m * (4 * (1 + 2192 * b) / N ^ 2))) :=
        mul_le_mul_of_nonneg_left B2 (by norm_num)
    _ = _ := by ring

/-- One step of the expected word functional. -/
theorem aN_step {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) (hN : N ≠ 0) {m : ℕ} {b : ℝ} (hb : 0 ≤ b) (H : WordsV4 X τ j m b)
    (hτ : τ ∈ Set.Icc (0 : ℝ) 1) {l : List (Option (Chan N → ℂ))} (hl : Nz l) (hc : cnt l ≤ m) :
    ‖aN X τ (j + 1) l - aN X τ j l
        - ((τ ^ 2 : ℝ) : ℂ) * GG (wbar w) (dS w) (dW w) (aN X τ j) l‖
      ≤ τ ^ 2 * ((m ^ 2 * (1 + 2192 * b) + (80 * m + 160 * m ^ 2)) / N)
        + τ ^ 3 * (2 * cW m * mom X (3 * m)) := by
  have hX := h.slab
  have hN' : (1 : ℝ) ≤ N := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hN
  have hN0 : (0 : ℝ) < N := by linarith
  have cm : (cnt l : ℝ) ≤ m := by exact_mod_cast hc
  have hS := dS_norm_le h0 h1
  have hW := dW_norm_le h0 h1
  have hO := (isObs_tw hX hN hl).mono (c' := 2 * N * cW m) (p' := 3 * m)
    (mul_le_mul_of_nonneg_left (cW_mono hc) (by positivity)) (by omega)
  have st := EV_step hO hX hτ j
  have eg : gen (fun M ξ => trace (Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l))
      = fun M => LW X (Qm M) l := funext fun M => gen_tw M l
  rw [eg] at st
  obtain ⟨⟨c, bG⟩, F⟩ := GG_factor hX hb H (wbar w) hS hW hl hc
  have bL : Bd (fun M => LW X (Qm M) l) (2 * N * cW m * gc X (3 * m)) := by
    have := hO.gen_bdd; rwa [eg] at this
  -- the error term
  have E : ‖EV X τ j (fun M => LW X (Qm M) l) - N * EV X τ j (fun M =>
      GG (wbar w) (dS w) (dW w) (ntw (Qm M)) l)‖ ≤ 80 * m + 160 * m ^ 2 := by
    rw [← EV_mul_left, ← EV_sub bL (bG.const_mul _) hX]
    refine EV_norm_le hX (fun M hM => ?_) τ j
    have hQ := admQ_Qm hM
    rw [LW_eq h hN hQ l, add_sub_cancel_left]
    refine (errW_norm_le h.r01 h0 h1 hN hQ hl).trans ?_
    gcongr
  rw [aN_eq, aN_eq]
  set G := GG (wbar w) (dS w) (dW w) (aN X τ j) l
  set EG := EV X τ j (fun M => GG (wbar w) (dS w) (dW w) (ntw (Qm M)) l)
  set EL := EV X τ j (fun M => LW X (Qm M) l)
  set a' := EV X τ (j + 1) (fun M => tw (Qm M) l)
  set a := EV X τ j (fun M => tw (Qm M) l)
  have hNc : (N : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hN
  have e : a' / N - a / N - ((τ ^ 2 : ℝ) : ℂ) * G
      = (a' - a - τ ^ 2 • EL) / N + ((τ ^ 2 : ℝ) : ℂ) * ((EL - N * EG) / N + (EG - G)) := by
    rw [Complex.real_smul]
    field_simp
    ring
  rw [e]
  have nN : ‖(N : ℂ)‖ = N := Complex.norm_natCast N
  have t2 : 0 ≤ τ ^ 2 := by positivity
  refine (norm_add_le _ _).trans ?_
  have x1 : ‖(a' - a - τ ^ 2 • EL) / (N : ℂ)‖ ≤ τ ^ 3 * (2 * cW m * mom X (3 * m)) := by
    rw [norm_div, nN, div_le_iff₀ hN0]
    refine st.trans (le_of_eq (by ring))
  have x2 : ‖(EL - N * EG) / (N : ℂ) + (EG - G)‖
      ≤ (m ^ 2 * (1 + 2192 * b) + (80 * m + 160 * m ^ 2)) / N := by
    refine (norm_add_le _ _).trans ?_
    rw [norm_div, nN]
    have y1 : ‖EL - N * EG‖ / N ≤ (80 * m + 160 * m ^ 2) / N :=
      div_le_div_of_nonneg_right E hN0.le
    have y2 : (m : ℝ) ^ 2 * (1 + 2192 * b) / N ^ 2 ≤ m ^ 2 * (1 + 2192 * b) / N :=
      div_le_div_of_nonneg_left (by positivity) hN0 (by nlinarith)
    rw [add_div]
    linarith
  have x3 : ‖((τ ^ 2 : ℝ) : ℂ) * ((EL - N * EG) / N + (EG - G))‖
      ≤ τ ^ 2 * ((m ^ 2 * (1 + 2192 * b) + (80 * m + 160 * m ^ 2)) / N) := by
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg t2]
    exact mul_le_mul_of_nonneg_left x2 t2
  linarith

end Wire

end ModLLN3

section ModLLN4

/-! Limit along an ultrafilter: the limiting word functionals solve the closed evolution. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {K : Type*} [TopologicalSpace K] [CompactSpace K]

/-- An ensemble of slab generators whose weights are samples of a continuous function. -/
structure Model (r : ℝ) (w : C(K, ℝ)) (av : C(K, ℝ) → ℝ) (X : Ensemble)
    (p : (N : ℕ) → Fin N → K) : Prop where
  gen : ∀ N, Gen N r (fun i => w (p N i)) (X N)
  nonneg : ∀ x, 0 ≤ w x
  le_one : ∀ x, w x ≤ 1
  lim : ∀ d : C(K, ℝ), Tendsto (fun N : ℕ => (1 / (N : ℝ)) * ∑ i, d (p N i)) atTop (𝓝 (av d))

/-- Expected value of a limit word, sampled at `N` channels, for `n` slabs. -/
noncomputable def seqA (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ)
    (l : List (Option (Deco K))) : ℕ × ℕ → ℕ → ℂ :=
  fun q j => aN (X q.1) √(s / q.2) j (mapW (smp (p q.1)) l)

/-- The limiting word functional at time `t`. -/
noncomputable def phiL (U : Ultrafilter (ℕ × ℕ)) (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ)
    (t : ℝ) (l : List (Option (Deco K))) : ℂ := UL.Lm U Prod.snd s (seqA X p s l) t

theorem seqA_hom (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (l : List (Option (Deco K)))
    (q : ℕ × ℕ) (j : ℕ) : seqA X p s l q j = wn l * seqA X p s (mapW nrm l) q j := by
  unfold seqA aN
  rw [← EV_mul_left]
  congr 1; funext M
  exact Hom_ntw (p q.1) (Qm M) l

section closure
variable {ι : Type*} {U : Ultrafilter ι} {m : ι → ℕ} {s : ℝ} {α : Type*}

theorem Nice_splitQ (hs : 0 < s) {f : List (Option α) → List (Option α) → ι → ℕ → ℂ}
    (h : ∀ a b, UL.Nice U m s (f a b)) (l) :
    UL.Nice U m s (fun q j => splitQ (fun a b => f a b q j) l) := by
  induction l generalizing f with
  | nil => exact UL.Nice.const hs 0
  | cons a l ih =>
      cases a with
      | none => exact (h [] l).add (ih fun a b => h (none :: a) b)
      | some d => exact ih fun a b => h (some d :: a) b

theorem Nice_GG (hs : 0 < s) {A : List (Option α) → ι → ℕ → ℂ} (h : ∀ k, UL.Nice U m s (A k))
    (wb : ℂ) (dS dW : α) (l) :
    UL.Nice U m s (fun q j => GG wb dS dW (fun k => A k q j) l) := by
  have hO : ∀ e₁ e₂ d y, UL.Nice U m s (fun q j => Om (fun k => A k q j) e₁ e₂ d y) :=
    fun e₁ e₂ d y => (((h _).add ((h _).const_mul e₂)).add ((h _).const_mul e₁)).add
      ((h _).const_mul (e₁ * e₂))
  exact ((Nice_splitQ hs (fun a b => (h _).add (h _)) l).const_mul (-wb)).sub
    ((Nice_splitQ hs (fun a b => Nice_splitQ hs (fun a' b' =>
      ((((hO _ _ _ _).mul (hO _ _ _ _)).sub ((hO _ _ _ _).mul (hO _ _ _ _))).sub
        ((hO _ _ _ _).mul (hO _ _ _ _))).add ((hO _ _ _ _).mul (hO _ _ _ _))) b) l).const_mul (1 / 4))

theorem Bdd_splitQ {f : List (Option α) → List (Option α) → ι → ℕ → ℂ}
    (h : ∀ a b, UL.Bdd U m (f a b)) (l) :
    UL.Bdd U m (fun q j => splitQ (fun a b => f a b q j) l) := by
  induction l generalizing f with
  | nil => exact UL.Bdd.const 0
  | cons a l ih =>
      cases a with
      | none => exact (h [] l).add (ih fun a b => h (none :: a) b)
      | some d => exact ih fun a b => h (some d :: a) b

theorem Bdd_GG {A : List (Option α) → ι → ℕ → ℂ} (h : ∀ k, UL.Bdd U m (A k))
    (wb : ℂ) (dS dW : α) (l) :
    UL.Bdd U m (fun q j => GG wb dS dW (fun k => A k q j) l) := by
  have hO : ∀ e₁ e₂ d y, UL.Bdd U m (fun q j => Om (fun k => A k q j) e₁ e₂ d y) :=
    fun e₁ e₂ d y => (((h _).add ((h _).const_mul e₂)).add ((h _).const_mul e₁)).add
      ((h _).const_mul (e₁ * e₂))
  exact ((Bdd_splitQ (fun a b => (h _).add (h _)) l).const_mul (-wb)).sub
    ((Bdd_splitQ (fun a b => Bdd_splitQ (fun a' b' =>
      ((((hO _ _ _ _).mul (hO _ _ _ _)).sub ((hO _ _ _ _).mul (hO _ _ _ _))).sub
        ((hO _ _ _ _).mul (hO _ _ _ _))).add ((hO _ _ _ _).mul (hO _ _ _ _))) b) l).const_mul (1 / 4))

end closure

theorem norm_aN_le {N : ℕ} {X : Noise N → TransferMatrix N} (hX : Slab X) (τ : ℝ) (j : ℕ)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) : ‖aN X τ j l‖ ≤ 2 :=
  EV_norm_le hX (fun M hM => (Bd_ntw hl).bd M hM) τ j

namespace Model
variable {r : ℝ} {w : C(K, ℝ)} {av : C(K, ℝ) → ℝ} {X : Ensemble} {p : (N : ℕ) → Fin N → K}
  {s : ℝ} {U : Ultrafilter (ℕ × ℕ)}

theorem norm_seqA_le (M : Model r w av X p) {l : List (Option (Deco K))} (hl : NzC l)
    (q : ℕ × ℕ) (j : ℕ) : ‖seqA X p s l q j‖ ≤ 2 :=
  norm_aN_le (M.gen q.1).slab _ j (hl.smp (p q.1))

theorem bdd (M : Model r w av X p) (l : List (Option (Deco K))) :
    UL.Bdd U Prod.snd (seqA X p s l) := by
  refine UL.Bdd.of_forall (C := wn l * 2) fun q j => ?_
  rw [seqA_hom, norm_mul, Complex.norm_real, Real.norm_of_nonneg (wn_pos l).le]
  exact mul_le_mul_of_nonneg_left (M.norm_seqA_le (NzC_nrm l) q j) (wn_pos l).le

/-- The weights at `N` channels. -/
abbrev wN (w : C(K, ℝ)) (p : (N : ℕ) → Fin N → K) (N : ℕ) : Fin N → ℝ := fun i => w (p N i)

theorem ev_words (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (m : ℕ) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ᶠ q in (U : Filter (ℕ × ℕ)), q.1 ≠ 0 ∧ √(s / q.2) ≤ 1 ∧
      ∀ j ≤ q.2, WordsV4 (X q.1) √(s / q.2) j m C := by
  obtain ⟨C, hC, H⟩ := FM m s hs.le
  refine ⟨C, hC, UL.eventually_of_iter (P := fun q => q.1 ≠ 0 ∧ √(s / q.2) ≤ 1 ∧
      ∀ j ≤ q.2, WordsV4 (X q.1) √(s / q.2) j m C) hU ?_⟩
  filter_upwards [eventually_ne_atTop 0] with N hN
  filter_upwards [H N r _ (X N) hN (M.gen N) (fun i => M.nonneg _) (fun i => M.le_one _),
    step_small s (ε := 1) one_pos] with n h1 h2
  exact ⟨hN, h2, h1⟩

theorem wbar_tendsto (M : Model r w av X p)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (d : C(K, ℝ)) :
    Tendsto (fun q : ℕ × ℕ => wbar (wN d p q.1)) U (𝓝 (av d)) :=
  (M.lim d).comp (UL.tendsto_fst_of_le hU)

/-- Discrete evolution of the expected words. -/
theorem der_aux (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {l : List (Option (Deco K))}
    (hl : NzC l) : UL.Der U Prod.snd s (seqA X p s l)
      (fun q j => GG (wbar (wN w p q.1)) (dSC w) (dWC w) (fun k => seqA X p s k q j) l) := by
  intro ε hε
  set m := cnt l with hm
  obtain ⟨C, hC, HC⟩ := M.ev_words (U := U) hs hU m
  set A : ℝ := m ^ 2 * (1 + 2192 * C) + (80 * m + 160 * m ^ 2) with hA
  have hA0 : 0 ≤ A := by positivity
  have e1 : ∀ᶠ q in (U : Filter (ℕ × ℕ)), A / q.1 ≤ ε / 2 := by
    have : Tendsto (fun q : ℕ × ℕ => A / (q.1 : ℝ)) U (𝓝 0) :=
      (tendsto_const_div_atTop_nhds_zero_nat A).comp (UL.tendsto_fst_of_le hU)
    exact (this.eventually (gt_mem_nhds (half_pos hε))).mono fun q hq => hq.le
  have e2 : ∀ᶠ q in (U : Filter (ℕ × ℕ)),
      √(s / q.2) * (2 * cW m * mom (X q.1) (3 * m)) ≤ ε / 2 := by
    refine UL.eventually_of_iter (P := fun q =>
      √(s / q.2) * (2 * cW m * mom (X q.1) (3 * m)) ≤ ε / 2) hU (Eventually.of_forall fun N => ?_)
    set B := 2 * cW m * mom (X N) (3 * m) with hB
    have hB0 : 0 ≤ B := by
      have := mom_nonneg (X N) (3 * m); have := one_le_cW m; positivity
    filter_upwards [step_small s (ε := ε / 2 / (B + 1)) (by positivity)] with n hn
    have h1 : √(s / n) * (B + 1) ≤ ε / 2 := by
      rwa [le_div_iff₀ (by positivity)] at hn
    have := Real.sqrt_nonneg (s / n)
    show √(s / n) * B ≤ ε / 2
    nlinarith
  filter_upwards [HC, e1, e2] with q hq h1 h2 j hj
  obtain ⟨hN, ht, hW⟩ := hq
  have hG := M.gen q.1
  have st := aN_step hG (fun i => M.nonneg _) (fun i => M.le_one _) hN hC (hW j hj.le)
    ⟨Real.sqrt_nonneg _, ht⟩ (hl.smp (p q.1)) (by rw [cnt_mapW])
  have sq : √(s / q.2) ^ 2 = s / q.2 := Real.sq_sqrt (by positivity)
  have eG : GG (wbar (wN w p q.1)) (dSC w) (dWC w) (fun k => seqA X p s k q j) l
      = GG (wbar (wN w p q.1)) (dS (wN w p q.1)) (dW (wN w p q.1))
        (aN (X q.1) √(s / q.2) j) (mapW (smp (p q.1)) l) := by
    rw [← smp_dSC, ← smp_dWC, GG_mapW]; rfl
  rw [eG]
  rw [sq] at st
  refine le_trans (by exact st) ?_
  have hsn : 0 ≤ s / (q.2 : ℝ) := by positivity
  have t3 : √(s / q.2) ^ 3 = (s / q.2) * √(s / q.2) := by rw [pow_succ, sq]
  rw [t3]
  have x1 := mul_le_mul_of_nonneg_left h1 hsn
  have x2 := mul_le_mul_of_nonneg_left h2 hsn
  show s / (q.2 : ℝ) * (A / q.1) + s / q.2 * √(s / q.2) * (2 * cW m * mom (X q.1) (3 * m))
    ≤ ε * (s / q.2)
  linarith

theorem der (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {l : List (Option (Deco K))}
    (hl : NzC l) : UL.Der U Prod.snd s (seqA X p s l)
      (fun q j => GG (av w) (dSC w) (dWC w) (fun k => seqA X p s k q j) l) := by
  refine (M.der_aux hs hU hl).congr_close hs ?_
  have c1 : UL.Close U Prod.snd (fun q _ => -((wbar (wN w p q.1) : ℝ) : ℂ)) (fun _ _ => -((av w : ℝ) : ℂ)) :=
    UL.Close.of_tendsto (((Complex.continuous_ofReal.tendsto _).comp (M.wbar_tendsto hU w)).neg)
  have bS : UL.Bdd U Prod.snd (fun q j => splitQ (fun a b =>
      singG (fun k => seqA X p s k q j) (dWC w) (b ++ a)) l) :=
    Bdd_splitQ (fun a b => (M.bdd _).add (M.bdd _)) l
  have c2 := c1.mul (UL.Close.refl (U := U) (m := Prod.snd) (fun q j => splitQ (fun a b =>
      singG (fun k => seqA X p s k q j) (dWC w) (b ++ a)) l)) bS (UL.Bdd.const _)
  exact c2.sub (UL.Close.refl _)

theorem nice (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (l : List (Option (Deco K))) :
    UL.Nice U Prod.snd s (seqA X p s l) := by
  have h := UL.Nice.of_der' hs (M.bdd (mapW nrm l)) (Bdd_GG (fun k => M.bdd k) _ _ _ _)
    (M.der (U := U) hs hU (NzC_nrm l))
  have e : seqA X p s l = fun q j => (wn l : ℂ) * seqA X p s (mapW nrm l) q j := by
    funext q j; exact seqA_hom X p s l q j
  rw [e]
  exact h.const_mul _

theorem phi_hom (M : Model r w av X p) (hs : 0 < s) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Hom (phiL U X p s t) := fun l => by
  unfold phiL
  have e : seqA X p s l = fun q j => (wn l : ℂ) * seqA X p s (mapW nrm l) q j := by
    funext q j; exact seqA_hom X p s l q j
  rw [e]
  exact UL.Lm_const_mul hs _ (M.bdd _) ht

theorem phi_norm_le (M : Model r w av X p) (hs : 0 < s) {t : ℝ} (ht : t ∈ Icc 0 s)
    {l : List (Option (Deco K))} (hl : NzC l) : ‖phiL U X p s t l‖ ≤ 2 :=
  UL.norm_Lm_le hs (Eventually.of_forall fun q j _ => M.norm_seqA_le hl q j) ht

/-- The limiting evolution. -/
theorem ode (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (l : List (Option (Deco K)))
    {t : ℝ} (ht : t ∈ Icc 0 s) :
    HasDerivWithinAt (fun r => phiL U X p s r l)
      (GG (av w) (dSC w) (dWC w) (phiL U X p s t) l) (Icc 0 s) t := by
  have main : ∀ l : List (Option (Deco K)), NzC l → ∀ t ∈ Icc 0 s,
      HasDerivWithinAt (fun r => phiL U X p s r l)
        (GG (av w) (dSC w) (dWC w) (phiL U X p s t) l) (Icc 0 s) t := fun l hl =>
    UL.hasDerivWithinAt_Lm_comp hs (UL.tendsto_snd_of_le hU) (f := fun k => seqA X p s k)
      (fun k => M.bdd k) (F := fun φ => GG (av w) (dSC w) (dWC w) φ l)
      (continuous_GG _ _ _ l) (M.bdd l) (Nice_GG hs (fun k => M.nice hs hU k) _ _ _ _)
      (M.der hs hU hl)
  have h := (main _ (NzC_nrm l) t ht).const_mul (wn l : ℂ)
  rw [← GG_nrm (M.phi_hom hs ht) (norm_dSC_le M.nonneg M.le_one) (norm_dWC_le M.nonneg M.le_one)] at h
  refine h.congr (fun x hx => ?_) ?_
  · exact M.phi_hom hs hx l
  · exact M.phi_hom hs ht l

end Model

end Wire

end ModLLN4

section ModLLN5

/-! The limit along an ultrafilter is a limit state, and it does not depend on the ultrafilter. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set
open scoped Matrix.Norms.L2Operator

namespace Wire

section ev
variable {N : ℕ} {X : Noise N → TransferMatrix N} {τ : ℝ} {j : ℕ}

theorem Bd.sum {ι : Type*} (I : Finset ι) {F : ι → TransferMatrix N → ℝ} {c : ι → ℝ}
    (h : ∀ i ∈ I, Bd (F i) (c i)) : Bd (fun M => ∑ i ∈ I, F i M) (∑ i ∈ I, c i) where
  cont := continuous_finsetSum _ fun i hi => (h i hi).cont
  bd := fun M hM => (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi => (h i hi).bd M hM)

theorem EV_sum {ι : Type*} (I : Finset ι) {F : ι → TransferMatrix N → ℝ} {c : ι → ℝ}
    (h : ∀ i ∈ I, Bd (F i) (c i)) (hX : Slab X) (τ : ℝ) (j : ℕ) :
    EV X τ j (fun M => ∑ i ∈ I, F i M) = ∑ i ∈ I, EV X τ j (F i) :=
  integral_finsetSum _ fun i hi => (h i hi).integrable hX τ j

/-- A function with small expectation is small somewhere. -/
theorem exists_lt_of_EV_lt {F : TransferMatrix N → ℝ} {c a : ℝ} (hF : Bd F c) (hX : Slab X)
    (h : EV X τ j F < a) : ∃ M, PseudoUnitary M ∧ F M < a := by
  by_contra hc
  push Not at hc
  have := EV_mono (Bd.const a) hF hX hc τ j
  rw [EV_const] at this
  linarith

theorem V2_ntw (l : List (Option (Chan N → ℂ))) :
    V2 X τ j (fun M => ntw (Qm M) l) = (1 / (N : ℝ) ^ 2) * V2 X τ j (fun M => tw (Qm M) l) := by
  unfold V2
  rw [← EV_const_mul]
  congr 1; funext M
  have e : EV X τ j (fun M => ntw (Qm M) l) = EV X τ j (fun M => tw (Qm M) l) / N := aN_eq l
  rw [e]
  have : ntw (Qm M) l - EV X τ j (fun M => tw (Qm M) l) / N
      = (tw (Qm M) l - EV X τ j (fun M => tw (Qm M) l)) / N := by unfold ntw; ring
  rw [this, norm_div, Complex.norm_natCast, div_pow]; ring

theorem V2_ntw_le (hX : Slab X) (hN : N ≠ 0) {m : ℕ} {b : ℝ} (H : WordsV4 X τ j m b)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) (hc : cnt l ≤ m) :
    V2 X τ j (fun M => ntw (Qm M) l) ≤ (1 + b) / 2 / (N : ℝ) ^ 2 := by
  rw [V2_ntw, one_div, inv_mul_eq_div]
  exact div_le_div_of_nonneg_right (V2_le_V4 hX (H l hl hc)) (by positivity)

/-- Second moment around any point. -/
theorem EV_sq_center {f : TransferMatrix N → ℂ} {c : ℝ} (hf : Bd f c) (hX : Slab X) (a : ℂ) :
    EV X τ j (fun M => ‖f M - a‖ ^ 2) ≤ 2 * V2 X τ j f + 2 * ‖EV X τ j f - a‖ ^ 2 := by
  have b1 := ((hf.sub (Bd.const (EV X τ j f))).norm.pow 2)
  have b2 := b1.const_mul 2
  have b3 := b2.add (Bd.const (N := N) (2 * ‖EV X τ j f - a‖ ^ 2))
  refine (EV_mono ((hf.sub (Bd.const a)).norm.pow 2) b3 hX (fun M _ => ?_) τ j).trans (le_of_eq ?_)
  · have := norm_sub_le_norm_sub_add_norm_sub (f M) (EV X τ j f) a
    have h0 := norm_nonneg (f M - a)
    nlinarith [sq_nonneg (‖f M - EV X τ j f‖ - ‖EV X τ j f - a‖)]
  · rw [EV_add b2 (Bd.const _) hX, EV_const_mul, EV_const]; rfl

end ev

section cl
variable {K : Type*} [TopologicalSpace K]

theorem closure_eq {f : List (Option (Deco K)) → ℂ} (hf : f ∈ closure (StateSet K))
    {A B : (List (Option (Deco K)) → ℂ) → ℂ} (hA : Continuous A) (hB : Continuous B)
    (h : ∀ (N : ℕ) (p : Fin N → K) (Q : TransferMatrix N), N ≠ 0 → AdmQ Q →
      A (fun l => ntw Q (mapW (smp p) l)) = B (fun l => ntw Q (mapW (smp p) l))) : A f = B f := by
  have : closure (StateSet K) ⊆ {f | A f = B f} := by
    refine closure_minimal ?_ (isClosed_eq hA hB)
    rintro _ ⟨N, p, Q, hN, hQ, rfl⟩
    exact h N p Q hN hQ
  exact this hf

theorem closure_le {f : List (Option (Deco K)) → ℂ} (hf : f ∈ closure (StateSet K))
    {A B : (List (Option (Deco K)) → ℂ) → ℝ} (hA : Continuous A) (hB : Continuous B)
    (h : ∀ (N : ℕ) (p : Fin N → K) (Q : TransferMatrix N), N ≠ 0 → AdmQ Q →
      A (fun l => ntw Q (mapW (smp p) l)) ≤ B (fun l => ntw Q (mapW (smp p) l))) : A f ≤ B f := by
  have : closure (StateSet K) ⊆ {f | A f ≤ B f} := by
    refine closure_minimal ?_ (isClosed_le hA hB)
    rintro _ ⟨N, p, Q, hN, hQ, rfl⟩
    exact h N p Q hN hQ
  exact this hf

theorem smp_neg {N : ℕ} (p : Fin N → K) (d : Deco K) : smp p (-d) = -smp p d := by
  funext c; simp [smp]

theorem smp_mul {N : ℕ} (p : Fin N → K) (d e : Deco K) : smp p (d * e) = smp p d * smp p e := by
  funext c; simp [smp]

theorem smp_one {N : ℕ} (p : Fin N → K) : smp p (1 : Deco K) = 1 := by
  funext c; simp [smp]

theorem cl_neg {f : List (Option (Deco K)) → ℂ} (hf : f ∈ closure (StateSet K))
    (a b : List (Option (Deco K))) (d : Deco K) :
    f (a ++ some (-d) :: b) = -f (a ++ some d :: b) := by
  refine closure_eq hf (A := fun f => f (a ++ some (-d) :: b))
    (B := fun f => -f (a ++ some d :: b)) (continuous_apply _) (continuous_apply _).neg ?_
  intro N p Q _ _
  have := ntw_smul Q (mapW (smp p) a) (mapW (smp p) b) (-1) (smp p d)
  simp only [mapW_append, mapW_some, smp_neg]
  rw [neg_one_smul] at this
  rw [this]; ring

/-- The quadratic generator does not see the sign of `dS`. -/
theorem GG_neg {α : Type*} [Neg α] (wb : ℂ) (dS dW : α) {φ : List (Option α) → ℂ}
    (h : ∀ a b d, φ (a ++ some (-d) :: b) = -φ (a ++ some d :: b)) (l) :
    GG wb (-dS) dW φ l = GG wb dS dW φ l := by
  have hO : ∀ e₁ e₂ y, Om φ e₁ e₂ (-dS) y = -Om φ e₁ e₂ dS y := by
    intro e₁ e₂ y
    have h1 := h [] y dS
    have h2 := h [] (none :: y) dS
    have h3 := h [none] y dS
    have h4 := h [none] (none :: y) dS
    simp only [List.nil_append, List.cons_append] at h1 h2 h3 h4
    unfold Om
    rw [h1, h2, h3, h4]; ring
  unfold GG pairG
  simp only [hO, neg_mul_neg]

theorem swC_swC (d : Deco K) : swC (swC d) = d := by
  ext c; rcases c with c | c <;> rfl

theorem swC_neg (d : Deco K) : swC (-d) = -swC d := by
  ext c; rcases c with c | c <;> rfl

theorem swC_mul (d e : Deco K) : swC (d * e) = swC d * swC e := by
  ext c; rcases c with c | c <;> rfl

theorem swC_one : swC (1 : Deco K) = 1 := by
  ext c; rcases c with c | c <;> rfl

theorem swC_dSC (w : C(K, ℝ)) : swC (-dSC w) = dSC w := by
  ext c; rcases c with c | c <;> simp [swC, dSC, upC, dnC]

theorem swC_dWC (w : C(K, ℝ)) : swC (dWC w) = dWC w := by
  ext c; rcases c with c | c <;> simp [swC, dWC, upC, dnC]

theorem GG_swap (wb : ℂ) (w : C(K, ℝ)) {φ : List (Option (Deco K)) → ℂ}
    (h : ∀ a b d, φ (a ++ some (-d) :: b) = -φ (a ++ some d :: b)) (l) :
    GG wb (dSC w) (dWC w) φ (mapW swC l) = GG wb (dSC w) (dWC w) (fun l => φ (mapW swC l)) l := by
  have e := GG_mapW swC wb (-dSC w) (dWC w) φ l
  rw [swC_dSC, swC_dWC] at e
  rw [e]
  refine GG_neg wb _ _ (fun a b d => ?_) l
  simp only [mapW_append, mapW_some, swC_neg]
  exact h _ _ _

/-- Product of the decorations of a word. -/
def prW : List (Option (Deco K)) → Deco K
  | [] => 1
  | none :: l => prW l
  | some d :: l => d * prW l

theorem prW_swC (l : List (Option (Deco K))) : prW (mapW swC l) = swC (prW l) := by
  induction l with
  | nil => exact swC_one.symm
  | cons a l ih => cases a <;> simp [prW, ih, swC_mul]

theorem Wd_prW {N : ℕ} (p : Fin N → K) (Q : TransferMatrix N) {l : List (Option (Deco K))}
    (hl : cnt l = 0) : Wd Q (mapW (smp p) l) = diagonal (smp p (prW l)) := by
  induction l with
  | nil => simp [prW, smp_one]
  | cons a l ih =>
      cases a with
      | none => simp at hl
      | some d =>
          rw [mapW_some, Wd_some, ih (by simpa using hl), diagonal_mul_diagonal, prW, smp_mul]
          rfl

/-- Restriction of a decoration to the two halves. -/
def fstC (d : Deco K) : C(K, ℝ) := d.comp ⟨Sum.inl, continuous_inl⟩
/-- Restriction of a decoration to the second half. -/
def sndC (d : Deco K) : C(K, ℝ) := d.comp ⟨Sum.inr, continuous_inr⟩

theorem ntw_prW {N : ℕ} (p : Fin N → K) (Q : TransferMatrix N) {l : List (Option (Deco K))}
    (hl : cnt l = 0) : ntw Q (mapW (smp p) l)
      = (((1 / (N : ℝ)) * ∑ i, fstC (prW l) (p i) + (1 / (N : ℝ)) * ∑ i, sndC (prW l) (p i) : ℝ) : ℂ) := by
  unfold ntw tw
  rw [Wd_prW p Q hl, trace_diagonal, Fintype.sum_sum_type]
  push_cast
  have h1 : ∀ i, smp p (prW l) (Sum.inl i) = ((fstC (prW l) (p i) : ℝ) : ℂ) := fun i => rfl
  have h2 : ∀ i, smp p (prW l) (Sum.inr i) = ((sndC (prW l) (p i) : ℝ) : ℂ) := fun i => rfl
  simp only [h1, h2]
  ring

theorem Wd_zero {N : ℕ} {l : List (Option (Chan N → ℂ))} (hl : cnt l ≠ 0) :
    Wd (0 : TransferMatrix N) l = 0 := by
  induction l with
  | nil => simp at hl
  | cons a l ih =>
      cases a with
      | none => simp
      | some d => rw [Wd_some, ih (by simpa using hl), Matrix.mul_zero]

end cl

namespace Model
variable {K : Type*} [TopologicalSpace K] [CompactSpace K]
  {r : ℝ} {w : C(K, ℝ)} {av : C(K, ℝ) → ℝ} {X : Ensemble} {p : (N : ℕ) → Fin N → K}
  {s : ℝ} {U : Ultrafilter (ℕ × ℕ)}

theorem var_aux (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {l : List (Option (Deco K))}
    (hl : NzC l) {t : ℝ} (ht : t ∈ Icc 0 s) :
    Tendsto (fun q : ℕ × ℕ => EV (X q.1) √(s / q.2) ⌊t * q.2 / s⌋₊
      (fun M => ‖ntw (Qm M) (mapW (smp (p q.1)) l) - phiL U X p s t l‖ ^ 2)) U (𝓝 0) := by
  obtain ⟨C, hC, HC⟩ := M.ev_words (U := U) hs hU (cnt l)
  have e1 : Tendsto (fun q : ℕ × ℕ => 2 * ((1 + C) / 2 / (q.1 : ℝ) ^ 2)) U (𝓝 0) := by
    have h1 : Tendsto (fun N : ℕ => (N : ℝ) ^ 2) atTop atTop :=
      (tendsto_pow_atTop two_ne_zero).comp tendsto_natCast_atTop_atTop
    have h2 := (tendsto_const_nhds (x := (1 + C) / 2)).div_atTop h1
    have h3 := (h2.comp (UL.tendsto_fst_of_le hU)).const_mul 2
    rw [mul_zero] at h3
    exact h3
  have e2 : Tendsto (fun q : ℕ × ℕ =>
      2 * ‖seqA X p s l q ⌊t * q.2 / s⌋₊ - phiL U X p s t l‖ ^ 2) U (𝓝 0) := by
    have h := (((M.bdd (U := U) (s := s) l).tendsto_Lm hs ht).sub_const (phiL U X p s t l)).norm.pow 2
    have h' := h.const_mul 2
    simpa [phiL] using h'
  have e3 := e1.add e2
  rw [add_zero] at e3
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds e3
    (Eventually.of_forall fun q => EV_nonneg (M.gen q.1).slab (fun _ _ => by positivity) _ _) ?_
  filter_upwards [HC] with q hq
  obtain ⟨hN, ht1, hW⟩ := hq
  have hX := (M.gen q.1).slab
  have hj : ⌊t * q.2 / s⌋₊ ≤ q.2 := UL.idx_le (m := Prod.snd) hs ht.2 q
  have hz := hl.smp (p q.1)
  refine (EV_sq_center (Bd_ntw hz) hX _).trans ?_
  have := V2_ntw_le hX hN (hW _ hj) hz (by rw [cnt_mapW])
  exact add_le_add (mul_le_mul_of_nonneg_left this (by norm_num)) le_rfl

/-- Law of large numbers for the words. -/
theorem var_tendsto (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (l : List (Option (Deco K)))
    {t : ℝ} (ht : t ∈ Icc 0 s) :
    Tendsto (fun q : ℕ × ℕ => EV (X q.1) √(s / q.2) ⌊t * q.2 / s⌋₊
      (fun M => ‖ntw (Qm M) (mapW (smp (p q.1)) l) - phiL U X p s t l‖ ^ 2)) U (𝓝 0) := by
  have h := (M.var_aux hs hU (NzC_nrm l) ht).const_mul (wn l ^ 2)
  rw [mul_zero] at h
  refine h.congr fun q => ?_
  rw [← EV_const_mul]
  congr 1; funext T
  rw [show ntw (Qm T) (mapW (smp (p q.1)) l) = wn l * ntw (Qm T) (mapW (smp (p q.1)) (mapW nrm l))
    from Hom_ntw (p q.1) (Qm T) l, M.phi_hom hs ht l, ← mul_sub, norm_mul, Complex.norm_real,
    Real.norm_of_nonneg (wn_pos l).le, mul_pow]

theorem mem (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {t : ℝ} (ht : t ∈ Icc 0 s) :
    phiL U X p s t ∈ closure (StateSet K) := by
  rw [mem_closure_iff_nhds]
  intro O hO
  rw [nhds_pi, Filter.mem_pi'] at hO
  obtain ⟨I, T, hT, hsub⟩ := hO
  choose ε hε hb using fun i => Metric.mem_nhds_iff.mp (hT i)
  have h1 : Tendsto (fun q : ℕ × ℕ => ∑ l ∈ I, (1 / ε l ^ 2) *
      EV (X q.1) √(s / q.2) ⌊t * q.2 / s⌋₊
        (fun M => ‖ntw (Qm M) (mapW (smp (p q.1)) l) - phiL U X p s t l‖ ^ 2)) U (𝓝 0) := by
    have := tendsto_finsetSum I fun l _ => (M.var_tendsto hs hU l ht).const_mul (1 / ε l ^ 2)
    simpa using this
  have h2 := h1.eventually (gt_mem_nhds one_pos)
  have h3 : ∀ᶠ q in (U : Filter (ℕ × ℕ)), q.1 ≠ 0 :=
    (UL.tendsto_fst_of_le hU).eventually (eventually_ne_atTop 0)
  obtain ⟨q, hq, hN⟩ := (h2.and h3).exists
  have hX := (M.gen q.1).slab
  have b : ∀ l ∈ I, Bd (fun M => (1 / ε l ^ 2) *
      ‖ntw (Qm M) (mapW (smp (p q.1)) l) - phiL U X p s t l‖ ^ 2)
        (‖(1 / ε l ^ 2 : ℝ)‖ * (wn l * 2 + ‖phiL U X p s t l‖) ^ 2) := by
    intro l _
    refine (Bd.pow (Bd.norm (Bd.sub (c := wn l * 2) ⟨continuous_ntw _, fun M hM => ?_⟩
      (Bd.const _))) 2).const_mul _
    rw [show ntw (Qm M) (mapW (smp (p q.1)) l) = wn l * ntw (Qm M) (mapW (smp (p q.1)) (mapW nrm l))
      from Hom_ntw (p q.1) (Qm M) l, norm_mul, Complex.norm_real, Real.norm_of_nonneg (wn_pos l).le]
    exact mul_le_mul_of_nonneg_left ((Bd_ntw ((NzC_nrm l).smp _)).bd M hM) (wn_pos l).le
  have e : EV (X q.1) √(s / q.2) ⌊t * q.2 / s⌋₊ (fun M => ∑ l ∈ I, (1 / ε l ^ 2) *
      ‖ntw (Qm M) (mapW (smp (p q.1)) l) - phiL U X p s t l‖ ^ 2) < 1 := by
    rw [EV_sum I b hX]
    refine lt_of_eq_of_lt (Finset.sum_congr rfl fun l _ => ?_) hq
    rw [EV_const_mul]
  obtain ⟨T', hT', hlt⟩ := exists_lt_of_EV_lt (Bd.sum I b) hX e
  refine ⟨fun l => ntw (Qm T') (mapW (smp (p q.1)) l), hsub ?_, q.1, p q.1, Qm T', hN,
    admQ_Qm hT', rfl⟩
  intro l hl
  refine hb l ?_
  rw [Metric.mem_ball, dist_eq_norm]
  have h4 := Finset.single_le_sum (f := fun l => (1 / ε l ^ 2) *
      ‖ntw (Qm T') (mapW (smp (p q.1)) l) - phiL U X p s t l‖ ^ 2)
      (fun l _ => by positivity) (Finset.mem_coe.mp hl)
  have h5 := lt_of_le_of_lt h4 hlt
  rw [one_div, inv_mul_eq_div, div_lt_one (pow_pos (hε l) 2)] at h5
  exact lt_of_pow_lt_pow_left₀ 2 (hε l).le h5

/-- Words without the letter `Q`. -/
theorem phi_cnt0 (M : Model r w av X p)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {l : List (Option (Deco K))}
    (hl : cnt l = 0) (t : ℝ) :
    phiL U X p s t l = ((av (fstC (prW l)) + av (sndC (prW l)) : ℝ) : ℂ) := by
  have e : seqA X p s l = fun q _ => (((1 / (q.1 : ℝ)) * ∑ i, fstC (prW l) (p q.1 i)
      + (1 / (q.1 : ℝ)) * ∑ i, sndC (prW l) (p q.1 i) : ℝ) : ℂ) := by
    funext q j
    unfold seqA aN
    rw [show (fun M => ntw (Qm M) (mapW (smp (p q.1)) l)) = fun _ => _ from
      funext fun M => ntw_prW (p q.1) (Qm M) hl]
    exact EV_const _ _ _
  unfold phiL
  rw [e]
  exact UL.Lm_index_of_tendsto ((Complex.continuous_ofReal.tendsto _).comp
    (((M.lim (fstC (prW l))).add (M.lim (sndC (prW l)))).comp (UL.tendsto_fst_of_le hU))) t

theorem phi_zero {l : List (Option (Deco K))} (hl : cnt l ≠ 0) : phiL U X p s 0 l = 0 := by
  refine UL.Lm_zero_of_tendsto ?_
  have : ∀ q : ℕ × ℕ, seqA X p s l q 0 = 0 := by
    intro q
    unfold seqA aN
    rw [EV_zero, Qm_one]
    unfold ntw tw
    rw [Wd_zero (by rwa [cnt_mapW])]; simp
  exact tendsto_const_nhds.congr fun q => (this q).symm

theorem av_zero (M : Model r w av X p) : av 0 = 0 :=
  tendsto_nhds_unique (M.lim 0) (by simp)

theorem abs_av_le_one (M : Model r w av X p) : |av w| ≤ 1 := by
  have h0 : 0 ≤ av w := ge_of_tendsto' (M.lim w) fun N =>
    mul_nonneg (by positivity) (Finset.sum_nonneg fun i _ => M.nonneg _)
  have h1 : av w ≤ 1 := le_of_tendsto' (M.lim w) fun N =>
    (wbar_bounds (w := fun i => w (p N i)) (fun i => M.nonneg _) (fun i => M.le_one _)).2
  rw [abs_of_nonneg h0]; exact h1

theorem unique (M : Model r w av X p) (hs : 0 < s) {φ ψ : ℝ → List (Option (Deco K)) → ℂ}
    (hφ : ∀ t ∈ Icc 0 s, ∀ l, NzC l → ‖φ t l‖ ≤ 2) (hψ : ∀ t ∈ Icc 0 s, ∀ l, NzC l → ‖ψ t l‖ ≤ 2)
    (oφ : ∀ l, ∀ t ∈ Icc 0 s, HasDerivWithinAt (fun r => φ r l)
      (GG (av w) (dSC w) (dWC w) (φ t) l) (Icc 0 s) t)
    (oψ : ∀ l, ∀ t ∈ Icc 0 s, HasDerivWithinAt (fun r => ψ r l)
      (GG (av w) (dSC w) (dWC w) (ψ t) l) (Icc 0 s) t)
    (h0 : ∀ l, NzC l → φ 0 l = ψ 0 l) (hh : ∀ t ∈ Icc 0 s, Hom (φ t))
    (hh' : ∀ t ∈ Icc 0 s, Hom (ψ t)) : ∀ t ∈ Icc 0 s, ∀ l, φ t l = ψ t l := by
  intro t ht l
  rw [hh t ht l, hh' t ht l, lln_unique hs.le M.abs_av_le_one (norm_dSC_le M.nonneg M.le_one)
    (norm_dWC_le M.nonneg M.le_one) hφ hψ oφ oψ h0 t ht _ (NzC_nrm l)]

/-- The limit along an ultrafilter is a limit state. -/
theorem limState (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) :
    LimState w av s (phiL U X p s) where
  mem := fun t ht => M.mem hs hU ht
  ode := fun l t ht => M.ode hs hU l ht
  len0 := fun t _ d => by
    rw [M.phi_cnt0 hU (by simp) t]
    have h1 : fstC (prW [some (upC d)]) = d := by
      ext x; simp [fstC, prW, upC]
    have h2 : sndC (prW [some (upC d)]) = 0 := by
      ext x; simp [sndC, prW, upC]
    rw [h1, h2, M.av_zero, add_zero]
  zero := fun l hl => phi_zero hl
  swap := by
    have neg : ∀ t ∈ Icc 0 s, ∀ a b d, phiL U X p s t (a ++ some (-d) :: b)
        = -phiL U X p s t (a ++ some d :: b) := fun t ht a b d => cl_neg (M.mem hs hU ht) a b d
    have sn : ∀ d : Deco K, ‖swC d‖ ≤ ‖d‖ := fun d =>
      (ContinuousMap.norm_le _ (norm_nonneg d)).mpr fun x => d.norm_coe_le_norm _
    have sn' : ∀ d : Deco K, ‖swC d‖ = ‖d‖ := fun d =>
      le_antisymm (sn d) (by conv_lhs => rw [← swC_swC d]
                             exact sn _)
    have nz : ∀ l : List (Option (Deco K)), NzC l → NzC (mapW swC l) := by
      intro l hl
      induction l with
      | nil => exact NzC.nil
      | cons a l ih =>
          cases a with
          | none => exact (ih fun d hd => hl d (List.mem_cons_of_mem _ hd)).cons_none
          | some d =>
              have h1 : ‖swC d‖ ≤ 1 := (sn' d).le.trans (hl d List.mem_cons_self)
              exact NzC.cons_some h1 (ih fun d hd => hl d (List.mem_cons_of_mem _ hd))
    have wn_sw : ∀ l : List (Option (Deco K)), wn (mapW swC l) = wn l := by
      intro l
      induction l with
      | nil => rfl
      | cons a l ih => cases a <;> simp [ih, sn']
    have nrm_sw : ∀ l : List (Option (Deco K)), mapW nrm (mapW swC l) = mapW swC (mapW nrm l) := by
      intro l
      induction l with
      | nil => rfl
      | cons a l ih =>
          cases a with
          | none => simp [ih]
          | some d =>
              simp only [mapW_some, ih, List.cons.injEq, Option.some.injEq, and_true]
              unfold nrm
              rw [sn' d]
              ext c; rcases c with c | c <;> rfl
    refine M.unique hs (φ := fun t l => phiL U X p s t (mapW swC l)) (ψ := phiL U X p s)
      (fun t ht l hl => M.phi_norm_le hs ht (nz l hl)) (fun t ht l hl => M.phi_norm_le hs ht hl)
      (fun l t ht => ?_) (fun l t ht => M.ode hs hU l ht) (fun l _ => ?_) (fun t ht l => ?_)
      (fun t ht => M.phi_hom hs ht)
    · have := M.ode hs hU (mapW swC l) ht
      rwa [GG_swap _ _ (neg t ht)] at this
    · by_cases hc : cnt l = 0
      · show phiL U X p s 0 (mapW swC l) = phiL U X p s 0 l
        rw [M.phi_cnt0 hU hc, M.phi_cnt0 hU (by rwa [cnt_mapW]), prW_swC]
        have h1 : fstC (swC (prW l)) = sndC (prW l) := by ext x; rfl
        have h2 : sndC (swC (prW l)) = fstC (prW l) := by ext x; rfl
        rw [h1, h2, add_comm]
      · show phiL U X p s 0 (mapW swC l) = phiL U X p s 0 l
        rw [phi_zero hc, phi_zero (by rwa [cnt_mapW])]
    · show phiL U X p s t (mapW swC l) = wn l * phiL U X p s t (mapW swC (mapW nrm l))
      rw [M.phi_hom hs ht (mapW swC l), wn_sw, nrm_sw]

/-- The limiting word functionals do not depend on the ultrafilter. -/
theorem phi_indep (M : Model r w av X p) (hs : 0 < s) {V : Ultrafilter (ℕ × ℕ)}
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop)
    (hV : (V : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) :
    ∀ t ∈ Icc 0 s, phiL U X p s t = phiL V X p s t := by
  intro t ht
  funext l
  refine M.unique hs (φ := phiL U X p s) (ψ := phiL V X p s)
    (fun t ht l hl => M.phi_norm_le hs ht hl) (fun t ht l hl => M.phi_norm_le hs ht hl)
    (fun l t ht => M.ode hs hU l ht) (fun l t ht => M.ode hs hV l ht) (fun l _ => ?_)
    (fun t ht => M.phi_hom hs ht) (fun t ht => M.phi_hom hs ht) t ht l
  by_cases hc : cnt l = 0
  · rw [M.phi_cnt0 hU hc, M.phi_cnt0 hV hc]
  · rw [phi_zero hc, phi_zero hc]

end Model

end Wire

end ModLLN5

section ModGamma

/-! The carré du champ of two-letter words `Tr (a⁻ Q b⁺ Q)`.

* `gam0_eq`: `gam0` of a state is `-(1/N) Tr (S L S L')`, with `L = LL Q a b`, `L' = LL Q a' b'`.
* `gamma_two_letter`: the covariance contraction of two such words is `gamN` minus an explicit sum
  over the cross diagonal; `gamma_EV`: in expectation along the wire that sum is `O(1/N)`.
* `gam0_norm_le`, `gam0_one_right_le`, `gam0_one_left_le`, `gam0_one_one`, `gam0_im`, `gam0_symm`,
  `gam0_add₁`, ..., `gam0_smul₄`: size, value at the constants, reality and linearity for one state.
* The same names with the suffix `_lim`: the same facts for all limits of word functionals, i.e. on
  the closure of `StateSet K`.

Helpers carry the prefix `gm`. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set
open scoped Matrix.Norms.L2Operator ComplexOrder

namespace Wire

variable {N : ℕ}

/-- `(1+Q) (b⁺ Q a⁻ + a⁻ Q b⁺) (1-Q)`: gradient of `Tr (a⁻ Q b⁺ Q)`, transported to the noise. -/
def LL (Q : TransferMatrix N) (a b : Fin N → ℝ) : TransferMatrix N :=
  (1 + Q) * (diagonal (up b) * Q * diagonal (dn a) + diagonal (dn a) * Q * diagonal (up b))
    * (1 - Q)

/-! ### `gam0` as a trace -/

/-- `quadF` of the normalised trace. -/
theorem gm_quadF (Q : TransferMatrix N) (d : Chan N → ℂ) (k k' : List (Option (Chan N → ℂ))) :
    quadF (ntw Q) d k k' = (1 / N : ℂ) * trace (diagonal d * ((1 + Q) * Wd Q k * (1 - Q))
      * diagonal d * ((1 + Q) * Wd Q k' * (1 - Q))) := by
  unfold quadF pm ntw tw
  simp only [List.nil_append, List.append_nil, List.cons_append, Wd_some, Wd_none, Wd_append,
    Wd_nil, Matrix.mul_one, Matrix.one_mul, Matrix.mul_add, Matrix.mul_sub, Matrix.add_mul,
    Matrix.sub_mul, trace_add, trace_sub, Matrix.mul_assoc]
  ring

/-- `gam0` of the normalised trace, for every matrix `Q`. -/
theorem gam0_eq (Q : TransferMatrix N) (w a b a' b' : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b')
      = -(1 / N : ℂ) * trace (diagonal (dS w) * LL Q a b * diagonal (dS w) * LL Q a' b') := by
  unfold gam0 LL
  simp only [gm_quadF, Wd_some, Wd_none, Wd_nil, Matrix.mul_one]
  simp only [Matrix.mul_add, Matrix.add_mul, trace_add, Matrix.mul_assoc]
  ring

/-! ### The exact covariance contraction -/

/-- The middle factor of `LL`. -/
def gmK (Q : TransferMatrix N) (a b : Fin N → ℝ) : TransferMatrix N :=
  diagonal (up b) * Q * diagonal (dn a) + diagonal (dn a) * Q * diagonal (up b)

theorem gm_LL_eq (Q : TransferMatrix N) (a b : Fin N → ℝ) :
    LL Q a b = (1 + Q) * gmK Q a b * (1 - Q) := rfl

theorem gm_flux_conj_mul (A B : TransferMatrix N) :
    fluxForm N * (A * B) * fluxForm N
      = (fluxForm N * A * fluxForm N) * (fluxForm N * B * fluxForm N) := by
  simp only [Matrix.mul_assoc, flux_mul_flux_mul]

/-- `K` is odd. -/
theorem gm_K_odd {Q : TransferMatrix N} (hQ : AdmQ Q) (a b : Fin N → ℝ) :
    fluxForm N * gmK Q a b * fluxForm N = -gmK Q a b := by
  unfold gmK
  rw [Matrix.mul_add, Matrix.add_mul]
  simp only [gm_flux_conj_mul, flux_diag_flux, hQ.odd, Matrix.mul_neg, Matrix.neg_mul, neg_add]

/-- An odd matrix has zero diagonal. -/
theorem gm_odd_diag {A : TransferMatrix N} (h : fluxForm N * A * fluxForm N = -A) (i : Chan N) :
    A i i = 0 := by
  have h1 := congrFun (congrFun h i) i
  rw [flux_eq_diag, mul_diagonal, diagonal_mul, neg_apply] at h1
  have h2 : ((eps i : ℝ) : ℂ) * ((eps i : ℝ) : ℂ) = 1 := by
    rw [← Complex.ofReal_mul, eps_sq]; simp
  have h3 : A i i = -A i i := by
    calc A i i = ((eps i : ℝ) : ℂ) * ((eps i : ℝ) : ℂ) * A i i := by rw [h2, one_mul]
      _ = ((eps i : ℝ) : ℂ) * A i i * ((eps i : ℝ) : ℂ) := by ring
      _ = _ := h1
  exact self_eq_neg.mp h3

/-- Gradient of the trace of a two-letter word. -/
theorem gm_Gr (Q : TransferMatrix N) (a b : Fin N → ℝ) : Gr Q (lR a b) = gmK Q a b := by
  unfold Gr lR gmK
  simp only [splitQ, List.nil_append, List.cons_append, Wd_some, Wd_none, Wd_nil, Matrix.mul_one,
    add_zero, Matrix.mul_assoc]

/-- The transported gradient of a two-letter word is `LL`. -/
theorem gm_Gd {Q : TransferMatrix N} (hQ : AdmQ Q) (a b : Fin N → ℝ) :
    Gd Q (gmK Q a b) = LL Q a b := by
  have e : fluxForm N * (1 - Q) * gmK Q a b * (1 + Q) * fluxForm N
      = -((1 + Q) * gmK Q a b * (1 - Q)) := by
    calc fluxForm N * (1 - Q) * gmK Q a b * (1 + Q) * fluxForm N
        = (fluxForm N * (1 - Q)) * gmK Q a b * ((1 + Q) * fluxForm N) := by
          simp only [Matrix.mul_assoc]
      _ = ((1 + Q) * fluxForm N) * gmK Q a b * (fluxForm N * (1 - Q)) := by
          rw [← hQ.flux_one_sub]
      _ = (1 + Q) * (fluxForm N * gmK Q a b * fluxForm N) * (1 - Q) := by
          simp only [Matrix.mul_assoc]
      _ = _ := by rw [gm_K_odd hQ]; simp only [Matrix.mul_neg, Matrix.neg_mul]
  unfold Gd
  rw [e, sub_neg_eq_add, ← two_smul ℂ, smul_smul, gm_LL_eq]
  norm_num

/-- `LL` has zero diagonal. -/
theorem gm_LL_diag {Q : TransferMatrix N} (hQ : AdmQ Q) (a b : Fin N → ℝ) (i : Chan N) :
    LL Q a b i i = 0 := by
  have h1 := gm_odd_diag (gm_K_odd hQ a b) i
  have h2 : (Q * gmK Q a b * Q) i i = 0 := by
    refine gm_odd_diag ?_ i
    rw [gm_flux_conj_mul, gm_flux_conj_mul, hQ.odd, gm_K_odd hQ]
    simp only [Matrix.mul_neg, Matrix.neg_mul, neg_neg]
  have h3 : LL Q a b = gmK Q a b - Q * gmK Q a b * Q
      + ((Q * diagonal (up b) * Q) * diagonal (dn a) - diagonal (dn a) * (Q * diagonal (up b) * Q))
      + ((Q * diagonal (dn a) * Q) * diagonal (up b)
        - diagonal (up b) * (Q * diagonal (dn a) * Q)) := by
    rw [gm_LL_eq]; unfold gmK; noncomm_ring
  rw [h3]
  simp only [Matrix.add_apply, Matrix.sub_apply, h1, h2, mul_diagonal, diagonal_mul]
  ring

/-! ### Time reversal -/

theorem gm_swap_up (d : Fin N → ℝ) :
    swapM N * diagonal (up d) * swapM N = diagonal (dn d) := by
  rw [tg_up, tg_dn]
  simp [swapM, fromBlocks_multiply]

theorem gm_swap_dn (d : Fin N → ℝ) :
    swapM N * diagonal (dn d) * swapM N = diagonal (up d) := by
  rw [tg_up, tg_dn]
  simp [swapM, fromBlocks_multiply]

theorem gm_swap_conj_mul (A B : TransferMatrix N) :
    swapM N * (A * B) * swapM N = (swapM N * A * swapM N) * (swapM N * B * swapM N) := by
  have h : ∀ X : TransferMatrix N, swapM N * (swapM N * X) = X := fun X => by
    rw [← Matrix.mul_assoc, flow_swap_sq, Matrix.one_mul]
  simp only [Matrix.mul_assoc, h]

theorem gm_swap_apply (A : TransferMatrix N) (i j : Chan N) :
    (swapM N * A * swapM N) i j = A i.swap j.swap := by
  rcases i with i | i <;> rcases j with j | j <;>
    simp [swapM, mul_apply, fromBlocks, Fintype.sum_sum_type, Matrix.one_apply]

/-- Transposition and exchange of the two halves map `LL (a', b')` to `-Σ LL (b', a') Σ`. -/
theorem gm_LL_reversal {Q : TransferMatrix N} (hQ : AdmQ Q)
    (hsym : swapM N * Q * swapM N = Qᵀ) (a b : Fin N → ℝ) :
    (swapM N * LL Q a b * swapM N)ᵀ = -(fluxForm N * LL Q b a * fluxForm N) := by
  have h1 : swapM N * (1 + Q) * swapM N = 1 + Qᵀ := by
    rw [Matrix.mul_add, Matrix.add_mul, hsym, Matrix.mul_one, flow_swap_sq]
  have h2 : swapM N * (1 - Q) * swapM N = 1 - Qᵀ := by
    rw [Matrix.mul_sub, Matrix.sub_mul, hsym, Matrix.mul_one, flow_swap_sq]
  have h3 : swapM N * gmK Q a b * swapM N
      = diagonal (dn b) * Qᵀ * diagonal (up a) + diagonal (up a) * Qᵀ * diagonal (dn b) := by
    unfold gmK
    rw [Matrix.mul_add, Matrix.add_mul]
    simp only [gm_swap_conj_mul, gm_swap_up, gm_swap_dn, hsym]
  have h4 : (swapM N * LL Q a b * swapM N)ᵀ = (1 - Q) * gmK Q b a * (1 + Q) := by
    rw [gm_LL_eq, gm_swap_conj_mul, gm_swap_conj_mul, h1, h2, h3]
    unfold gmK
    simp only [transpose_mul, transpose_add, transpose_sub, transpose_one, transpose_transpose,
      diagonal_transpose, Matrix.mul_assoc]
  have h5 : fluxForm N * LL Q b a * fluxForm N = -((1 - Q) * gmK Q b a * (1 + Q)) := by
    have e1 : fluxForm N * (1 + Q) * fluxForm N = 1 - Q := by
      rw [hQ.flux_one_add, Matrix.mul_assoc, flux_sq, Matrix.mul_one]
    have e2 : fluxForm N * (1 - Q) * fluxForm N = 1 + Q := by
      rw [hQ.flux_one_sub, Matrix.mul_assoc, flux_sq, Matrix.mul_one]
    rw [gm_LL_eq, gm_flux_conj_mul, gm_flux_conj_mul, e1, e2, gm_K_odd hQ]
    simp only [Matrix.mul_neg, Matrix.neg_mul]
  rw [h4, h5, neg_neg]

/-- The time reversal part of the covariance as a trace. -/
theorem gm_reversal_sum {Q : TransferMatrix N} (hQ : AdmQ Q)
    (hsym : swapM N * Q * swapM N = Qᵀ) (w a b a' b' : Fin N → ℝ) :
    ∑ i, ∑ j, (ww w i : ℂ) * ww w j * LL Q a b j i * LL Q a' b' j.swap i.swap
      = -trace (diagonal (dS w) * LL Q a b * diagonal (dS w) * LL Q b' a') := by
  have e1 : ∑ i, ∑ j, (ww w i : ℂ) * ww w j * LL Q a b j i * LL Q a' b' j.swap i.swap
      = trace (diagonal (dW w) * LL Q a b * diagonal (dW w)
          * (swapM N * LL Q a' b' * swapM N)ᵀ) := by
    rw [trace_diag_mul_diag_mul, Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [transpose_apply, gm_swap_apply]
    simp only [dW]; ring
  rw [e1, gm_LL_reversal hQ hsym, Matrix.mul_neg, trace_neg, neg_inj]
  have h1 : fluxForm N * diagonal (dW w) = diagonal (dS w) := by
    rw [← flux_mul_dS, flux_mul_flux_mul]
  have h2 : diagonal (dW w) * fluxForm N = diagonal (dS w) := by
    rw [← dS_mul_flux, Matrix.mul_assoc, flux_sq, Matrix.mul_one]
  calc trace (diagonal (dW w) * LL Q a b * diagonal (dW w)
        * (fluxForm N * LL Q b' a' * fluxForm N))
      = trace ((diagonal (dW w) * LL Q a b * (diagonal (dW w) * fluxForm N) * LL Q b' a')
          * fluxForm N) := by simp only [Matrix.mul_assoc]
    _ = trace ((fluxForm N * diagonal (dW w)) * LL Q a b * (diagonal (dW w) * fluxForm N)
          * LL Q b' a') := by rw [trace_cyc]; simp only [Matrix.mul_assoc]
    _ = _ := by rw [h1, h2]

/-- Exact covariance contraction for two-letter words. -/
theorem gamma_two_letter {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N}
    (h : Gen N r w X) {Q : TransferMatrix N} (hQ : AdmQ Q)
    (hsym : r ≠ 0 → swapM N * Q * swapM N = Qᵀ) (a b a' b' : Fin N → ℝ) :
    ∑ k, trace (Wd1 Q (Vf Q (X (ek k))) (lR a b)) * trace (Wd1 Q (Vf Q (X (ek k))) (lR a' b'))
      = gamN r w Q a b a' b'
        - (r / N : ℂ) * ∑ i, (ww w i : ℂ) ^ 2 * LL Q a b i i.swap * LL Q a' b' i.swap i := by
  have hS : ∀ c d, trace (diagonal (dS w) * LL Q c d) = 0 := fun c d => by
    rw [Wire.trace_diag_mul]
    exact Finset.sum_eq_zero fun i _ => by rw [gm_LL_diag hQ, mul_zero]
  have hcross : ∑ i, (ww w i : ℂ) ^ 2 * LL Q a b i.swap i * LL Q a' b' i i.swap
      = ∑ i, (ww w i : ℂ) ^ 2 * LL Q a b i i.swap * LL Q a' b' i.swap i := by
    refine (Equiv.sum_comp (Equiv.sumComm (Fin N) (Fin N))
      (fun i => (ww w i : ℂ) ^ 2 * LL Q a b i i.swap * LL Q a' b' i.swap i)).symm.trans ?_ |>.symm
    refine Finset.sum_congr rfl fun i _ => ?_
    simp only [Equiv.sumComm_apply, Sum.swap_swap, ww_swap]
  simp only [trace_Wd1, gm_Gr]
  rw [gamma_sum h, gm_Gd hQ, gm_Gd hQ]
  unfold ED gamN
  rw [hS, hS, hcross, gam0_eq, gam0_eq]
  simp only [gm_LL_diag hQ, mul_zero, Finset.sum_const_zero, sub_zero]
  rcases eq_or_ne r 0 with hr | hr
  · subst hr
    push_cast; ring
  · rw [gm_reversal_sum hQ (hsym hr)]
    ring

/-! ### Bounds -/

section bounds
variable {Q : TransferMatrix N} {w a b a' b' : Fin N → ℝ} {A B A' B' : ℝ}

theorem gm_norm_up {d : Fin N → ℝ} {D : ℝ} (hD : 0 ≤ D) (hd : ∀ i, |d i| ≤ D) :
    ‖(diagonal (up d) : TransferMatrix N)‖ ≤ D := by
  rw [Matrix.l2_opNorm_diagonal, pi_norm_le_iff_of_nonneg hD]
  rintro (i | i)
  · simpa [up] using hd i
  · simpa [up] using hD

theorem gm_norm_dn {d : Fin N → ℝ} {D : ℝ} (hD : 0 ≤ D) (hd : ∀ i, |d i| ≤ D) :
    ‖(diagonal (dn d) : TransferMatrix N)‖ ≤ D := by
  rw [Matrix.l2_opNorm_diagonal, pi_norm_le_iff_of_nonneg hD]
  rintro (i | i)
  · simpa [dn] using hD
  · simpa [dn] using hd i

/-- The constant in a pointwise bound is nonnegative. -/
theorem gm_bd_nonneg (hN : N ≠ 0) {d : Fin N → ℝ} {D : ℝ} (hd : ∀ i, |d i| ≤ D) : 0 ≤ D :=
  (abs_nonneg _).trans (hd ⟨0, Nat.pos_of_ne_zero hN⟩)

theorem gm_LL_norm_le (hQ : AdmQ Q) (hA : 0 ≤ A) (hB : 0 ≤ B) (ha : ∀ i, |a i| ≤ A)
    (hb : ∀ i, |b i| ≤ B) : ‖LL Q a b‖ ≤ 8 * (A * B) := by
  have h1 := mul_bd (mul_bd (gm_norm_up hB hb) hQ.norm_le) (gm_norm_dn hA ha)
  have h2 := mul_bd (mul_bd (gm_norm_dn hA ha) hQ.norm_le) (gm_norm_up hB hb)
  have h3 : ‖gmK Q a b‖ ≤ 2 * (A * B) := by
    unfold gmK
    refine (norm_add_le _ _).trans ?_
    linarith
  refine (mul_bd (mul_bd hQ.norm_add h3) hQ.norm_sub).trans (le_of_eq ?_)
  ring

theorem gm_one_div_norm : ‖(-(1 / N : ℂ))‖ = 1 / N := by simp

/-- Size of `gam0`. -/
theorem gam0_norm_le (hN : N ≠ 0) (hQ : AdmQ Q) (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    (ha : ∀ i, |a i| ≤ A) (hb : ∀ i, |b i| ≤ B) (ha' : ∀ i, |a' i| ≤ A') (hb' : ∀ i, |b' i| ≤ B') :
    ‖gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b')‖ ≤ 200 * A * B * A' * B' := by
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  have hA := gm_bd_nonneg hN ha
  have hB := gm_bd_nonneg hN hb
  have hA' := gm_bd_nonneg hN ha'
  have hB' := gm_bd_nonneg hN hb'
  have l1 := gm_LL_norm_le hQ hA hB ha hb
  have l2 := gm_LL_norm_le hQ hA' hB' ha' hb'
  have l3 := trace_SASB_le h0 h1 (LL Q a b) (LL Q a' b')
  have l4 : ‖LL Q a b‖ * ‖LL Q a' b'‖ ≤ 8 * (A * B) * (8 * (A' * B')) :=
    mul_le_mul l1 l2 (norm_nonneg _) (by positivity)
  rw [gam0_eq, norm_mul, gm_one_div_norm, one_div, inv_mul_le_iff₀ hN']
  have l5 : 0 ≤ A * B * A' * B' := by positivity
  calc _ ≤ 2 * N * ‖LL Q a b‖ * ‖LL Q a' b'‖ := l3
    _ = 2 * N * (‖LL Q a b‖ * ‖LL Q a' b'‖) := by ring
    _ ≤ 2 * N * (8 * (A * B) * (8 * (A' * B'))) := by gcongr
    _ = N * (128 * (A * B * A' * B')) := by ring
    _ ≤ N * (200 * (A * B * A' * B')) := by gcongr; norm_num
    _ = _ := by ring

/-- `|Tr (A T)| ≤ c Tr T` for `‖A‖ ≤ c` and a positive matrix `T`. -/
theorem gm_norm_trace_mul_le {M T : TransferMatrix N} {c : ℝ} (hM : ‖M‖ ≤ c)
    (hT : T.PosSemidef) : ‖trace (M * T)‖ ≤ c * (trace T).re := by
  rcases eq_or_lt_of_le ((norm_nonneg _).trans hM) with hc | hc
  · have : M = 0 := by rw [← hc] at hM; exact norm_le_zero_iff.mp hM
    simp [this, ← hc]
  · have hc' : (0 : ℝ) ≤ c⁻¹ := by positivity
    have h1 : ‖((c⁻¹ : ℝ) : ℂ) • M‖ ≤ 1 := by
      rw [norm_smul, Complex.norm_real, Real.norm_of_nonneg hc', inv_mul_le_iff₀ hc, mul_one]
      exact hM
    have h2 := sf_norm_trace_mul_le h1 hT
    rwa [Matrix.smul_mul, trace_smul, smul_eq_mul, norm_mul, Complex.norm_real,
      Real.norm_of_nonneg hc', inv_mul_le_iff₀ hc] at h2

theorem gm_trace_T (hN : N ≠ 0) (hQ : AdmQ Q) :
    (trace (sfT Q)).re = N * (2 * (fT1 (ntw Q) (up 1)).re) := by
  have hN' : (N : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hN
  have h2 : trace (sfT Q) = 2 * trace (diagonal (up 1) * sfT Q) := by
    calc trace (sfT Q) = trace ((diagonal (up 1) + diagonal (dn 1)) * sfT Q) := by
          rw [← sf_one_split, Matrix.one_mul]
      _ = _ := by rw [Matrix.add_mul, trace_add, ← sf_trace_up_dn hQ]; ring
  have h3 : (trace (sfT Q)).re = 2 * (trace (diagonal (up 1) * sfT Q)).re := by
    rw [h2, Complex.mul_re]; simp
  rw [h3, sf_fT1, sf_re_div]
  field_simp

/-- For constant decorations `LL` is `Q T`. -/
theorem gm_LL_one (hQ : AdmQ Q) : LL Q 1 1 = Q * sfT Q := by
  have h : gmK Q 1 1 = Q := by
    unfold gmK
    rw [sf_up_Q hQ, sf_dn_Q hQ, Matrix.mul_assoc, Matrix.mul_assoc, sf_dn_mul_one, sf_up_mul_one,
      ← Matrix.mul_add, add_comm, ← sf_one_split, Matrix.mul_one]
  rw [gm_LL_eq, h]
  unfold sfT; noncomm_ring

/-- `gam0` is symmetric. -/
theorem gam0_symm (Q : TransferMatrix N) (w a b a' b' : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b')
      = gam0 (ntw Q) (dS w) (dn a') (up b') (dn a) (up b) := by
  rw [gam0_eq, gam0_eq, Matrix.mul_assoc (diagonal (dS w) * LL Q a b), trace_cyc]
  simp only [Matrix.mul_assoc]

/-- `gam0` against the constants is controlled by `φ (T)`. -/
theorem gam0_one_right_le (hN : N ≠ 0) (hQ : AdmQ Q) (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    (ha : ∀ i, |a i| ≤ A) (hb : ∀ i, |b i| ≤ B) :
    ‖gam0 (ntw Q) (dS w) (dn a) (up b) (dn 1) (up 1)‖
      ≤ 200 * A * B * (fT1 (ntw Q) (up 1)).re := by
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  have hA := gm_bd_nonneg hN ha
  have hB := gm_bd_nonneg hN hb
  have hS : ‖(diagonal (dS w) : TransferMatrix N)‖ ≤ 1 := by
    rw [Matrix.l2_opNorm_diagonal]; exact dS_norm_le h0 h1
  have l1 := gm_LL_norm_le hQ hA hB ha hb
  have l2 := mul_bd (mul_bd (mul_bd hS l1) hS) hQ.norm_le
  have l3 := gm_norm_trace_mul_le l2 (sfT_psd hQ)
  rw [gm_trace_T hN hQ, Matrix.mul_assoc _ Q] at l3
  have hT := S4_fT1_up_one_nonneg hQ
  rw [gam0_eq, gm_LL_one hQ, norm_mul, gm_one_div_norm, one_div, inv_mul_le_iff₀ hN']
  refine l3.trans ?_
  have l5 : 0 ≤ A * B * (fT1 (ntw Q) (up 1)).re := by positivity
  calc _ = N * (16 * (A * B * (fT1 (ntw Q) (up 1)).re)) := by ring
    _ ≤ N * (200 * (A * B * (fT1 (ntw Q) (up 1)).re)) := by gcongr; norm_num
    _ = _ := by ring

/-- `gam0` against the constants is controlled by `φ (T)`. -/
theorem gam0_one_left_le (hN : N ≠ 0) (hQ : AdmQ Q) (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    (ha' : ∀ i, |a' i| ≤ A') (hb' : ∀ i, |b' i| ≤ B') :
    ‖gam0 (ntw Q) (dS w) (dn 1) (up 1) (dn a') (up b')‖
      ≤ 200 * A' * B' * (fT1 (ntw Q) (up 1)).re := by
  rw [gam0_symm]
  exact gam0_one_right_le hN hQ h0 h1 ha' hb'

end bounds

/-! ### Constant decorations, reality, linearity -/

theorem gm_dS_split (w : Fin N → ℝ) :
    (diagonal (dS w) : TransferMatrix N) = diagonal (up w) - diagonal (dn w) := by
  rw [diagonal_sub]
  congr 1; funext i
  rcases i with i | i <;> simp [up, dn, dS, eps, ww]

theorem gm_up_QT_up {Q : TransferMatrix N} (hQ : AdmQ Q) (w : Fin N → ℝ) :
    diagonal (up w) * (Q * sfT Q) * diagonal (up w) = 0 := by
  have h1 : diagonal (up (1 : Fin N → ℝ)) * diagonal (up w) = diagonal (up w) := by
    rw [sf_diag_mul, ← sf_up_mul, one_mul]
  calc diagonal (up w) * (Q * sfT Q) * diagonal (up w)
      = diagonal (up w) * (Q * sfT Q * diagonal (up 1)) * diagonal (up w) := by
        rw [Matrix.mul_assoc, Matrix.mul_assoc (diagonal (up w)), Matrix.mul_assoc (Q * sfT Q), h1]
    _ = (diagonal (up w) * diagonal (dn 1)) * (Q * sfT Q) * diagonal (up w) := by
        rw [sf_QT_up_one hQ]; simp only [Matrix.mul_assoc]
    _ = 0 := by rw [sf_diag_mul, sf_up_mul_dn]; simp

theorem gm_dn_QT_dn {Q : TransferMatrix N} (hQ : AdmQ Q) (w : Fin N → ℝ) :
    diagonal (dn w) * (Q * sfT Q) * diagonal (dn w) = 0 := by
  calc diagonal (dn w) * (Q * sfT Q) * diagonal (dn w)
      = diagonal (dn w) * (diagonal (dn 1) * (Q * sfT Q)) * diagonal (dn w) := by
        rw [← Matrix.mul_assoc (diagonal (dn w)) (diagonal (dn 1)), sf_dn_mul_one]
    _ = diagonal (dn w) * (Q * sfT Q) * (diagonal (up 1) * diagonal (dn w)) := by
        rw [← sf_QT_up_one hQ]; simp only [Matrix.mul_assoc]
    _ = 0 := by rw [sf_diag_mul, sf_up_mul_dn]; simp

/-- Value at the constants. -/
theorem gam0_one_one {Q : TransferMatrix N} (hQ : AdmQ Q) (w : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn 1) (up 1) (dn 1) (up 1) = 2 * fq (ntw Q) (dn w) (up w) := by
  rw [gam0_eq, gm_LL_one hQ, gm_dS_split, sf_fq]
  set Y := Q * sfT Q with hY
  have e0 : diagonal (dn w) * (Y * diagonal (up w) * sfT Q * Q)
      = diagonal (dn w) * Y * diagonal (up w) * Y := by
    rw [Matrix.mul_assoc _ (sfT Q) Q, sfT_comm, ← hY]; simp only [Matrix.mul_assoc]
  have e1 : (diagonal (up w) - diagonal (dn w)) * Y * (diagonal (up w) - diagonal (dn w)) * Y
      = -(diagonal (up w) * Y * (diagonal (dn w) * Y))
        - diagonal (dn w) * Y * diagonal (up w) * Y := by
    have u := gm_up_QT_up hQ w
    have d := gm_dn_QT_dn hQ w
    rw [← hY] at u d
    calc _ = diagonal (up w) * Y * diagonal (up w) * Y - diagonal (up w) * Y * (diagonal (dn w) * Y)
          - diagonal (dn w) * Y * diagonal (up w) * Y
          + diagonal (dn w) * Y * diagonal (dn w) * Y := by noncomm_ring
      _ = _ := by rw [u, d]; simp
  have e2 : trace (diagonal (up w) * Y * (diagonal (dn w) * Y))
      = trace (diagonal (dn w) * Y * diagonal (up w) * Y) := by
    rw [trace_cyc]; simp only [Matrix.mul_assoc]
  rw [e0, e1, trace_sub, trace_neg, e2]
  ring

/-- `K` is self-adjoint. -/
theorem gm_K_herm {Q : TransferMatrix N} (hQ : AdmQ Q) (a b : Fin N → ℝ) :
    (gmK Q a b)ᴴ = gmK Q a b := by
  unfold gmK
  simp only [conjTranspose_add, conjTranspose_mul, sf_up_herm, sf_dn_herm, hQ.herm]
  rw [add_comm]; simp only [Matrix.mul_assoc]

/-- `LLᴴ = -Σ LL Σ`. -/
theorem gm_LL_star {Q : TransferMatrix N} (hQ : AdmQ Q) (a b : Fin N → ℝ) :
    (LL Q a b)ᴴ = -(fluxForm N * LL Q a b * fluxForm N) := by
  have e1 : fluxForm N * (1 + Q) * fluxForm N = 1 - Q := by
    rw [hQ.flux_one_add, Matrix.mul_assoc, flux_sq, Matrix.mul_one]
  have e2 : fluxForm N * (1 - Q) * fluxForm N = 1 + Q := by
    rw [hQ.flux_one_sub, Matrix.mul_assoc, flux_sq, Matrix.mul_one]
  rw [gm_LL_eq, gm_flux_conj_mul, gm_flux_conj_mul, e1, e2, gm_K_odd hQ, conjTranspose_mul,
    conjTranspose_mul, gm_K_herm hQ, conjTranspose_add, conjTranspose_sub, conjTranspose_one,
    hQ.herm]
  simp only [Matrix.mul_neg, Matrix.neg_mul, neg_neg, Matrix.mul_assoc]

theorem gm_dS_herm (w : Fin N → ℝ) :
    (diagonal (dS w) : TransferMatrix N)ᴴ = diagonal (dS w) := by
  rw [diagonal_conjTranspose]
  congr 1; funext i
  simp [dS]

theorem gm_trace_real {Q : TransferMatrix N} (hQ : AdmQ Q) (w a b a' b' : Fin N → ℝ) :
    star (trace (diagonal (dS w) * LL Q a b * diagonal (dS w) * LL Q a' b'))
      = trace (diagonal (dS w) * LL Q a b * diagonal (dS w) * LL Q a' b') := by
  rw [← trace_conjTranspose]
  simp only [conjTranspose_mul, gm_dS_herm, gm_LL_star hQ, Matrix.mul_neg, Matrix.neg_mul, neg_neg]
  calc trace (fluxForm N * LL Q a' b' * fluxForm N
        * (diagonal (dS w) * (fluxForm N * LL Q a b * fluxForm N * diagonal (dS w))))
      = trace (fluxForm N * (LL Q a' b' * (fluxForm N * diagonal (dS w) * fluxForm N)
          * LL Q a b * fluxForm N * diagonal (dS w))) := by simp only [Matrix.mul_assoc]
    _ = trace (LL Q a' b' * (fluxForm N * diagonal (dS w) * fluxForm N)
          * LL Q a b * (fluxForm N * diagonal (dS w) * fluxForm N)) := by
        rw [trace_cyc]; simp only [Matrix.mul_assoc]
    _ = trace (LL Q a' b' * (diagonal (dS w) * LL Q a b * diagonal (dS w))) := by
        rw [flux_dS_flux]; simp only [Matrix.mul_assoc]
    _ = _ := trace_cyc _ _

/-- `gam0` is real. -/
theorem gam0_im {Q : TransferMatrix N} (hQ : AdmQ Q) (w a b a' b' : Fin N → ℝ) :
    (gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b')).im = 0 := by
  have h := Complex.conj_eq_iff_im.mp (gm_trace_real hQ w a b a' b')
  rw [gam0_eq, show (-(1 / N : ℂ)) = ((-(1 / N) : ℝ) : ℂ) by push_cast; rfl, Complex.im_ofReal_mul,
    h, mul_zero]

theorem gm_LL_add_left (Q : TransferMatrix N) (a₁ a₂ b : Fin N → ℝ) :
    LL Q (a₁ + a₂) b = LL Q a₁ b + LL Q a₂ b := by
  have h : (diagonal (dn (a₁ + a₂)) : TransferMatrix N) = diagonal (dn a₁) + diagonal (dn a₂) := by
    rw [sf_dn_add, diagonal_add]; rfl
  unfold LL
  rw [h]; noncomm_ring

theorem gm_LL_add_right (Q : TransferMatrix N) (a b₁ b₂ : Fin N → ℝ) :
    LL Q a (b₁ + b₂) = LL Q a b₁ + LL Q a b₂ := by
  have h : (diagonal (up (b₁ + b₂)) : TransferMatrix N) = diagonal (up b₁) + diagonal (up b₂) := by
    rw [sf_up_add, diagonal_add]; rfl
  unfold LL
  rw [h]; noncomm_ring

theorem gm_LL_smul_left (Q : TransferMatrix N) (c : ℝ) (a b : Fin N → ℝ) :
    LL Q (c • a) b = (c : ℂ) • LL Q a b := by
  have h : (diagonal (dn (c • a)) : TransferMatrix N) = (c : ℂ) • diagonal (dn a) := by
    rw [sf_dn_smul, ← diagonal_smul]
  unfold LL
  rw [h]
  simp only [Matrix.smul_mul, Matrix.mul_smul, ← smul_add]

theorem gm_LL_smul_right (Q : TransferMatrix N) (c : ℝ) (a b : Fin N → ℝ) :
    LL Q a (c • b) = (c : ℂ) • LL Q a b := by
  have h : (diagonal (up (c • b)) : TransferMatrix N) = (c : ℂ) • diagonal (up b) := by
    rw [sf_up_smul, ← diagonal_smul]
  unfold LL
  rw [h]
  simp only [Matrix.smul_mul, Matrix.mul_smul, ← smul_add]

section linear
variable (Q : TransferMatrix N) (w : Fin N → ℝ)

theorem gam0_add₁ (a₁ a₂ b a' b' : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn (a₁ + a₂)) (up b) (dn a') (up b')
      = gam0 (ntw Q) (dS w) (dn a₁) (up b) (dn a') (up b')
        + gam0 (ntw Q) (dS w) (dn a₂) (up b) (dn a') (up b') := by
  simp only [gam0_eq, gm_LL_add_left, Matrix.add_mul, trace_add, mul_add]

theorem gam0_add₂ (a b₁ b₂ a' b' : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn a) (up (b₁ + b₂)) (dn a') (up b')
      = gam0 (ntw Q) (dS w) (dn a) (up b₁) (dn a') (up b')
        + gam0 (ntw Q) (dS w) (dn a) (up b₂) (dn a') (up b') := by
  simp only [gam0_eq, gm_LL_add_right, Matrix.add_mul, trace_add, mul_add]

theorem gam0_add₃ (a b a'₁ a'₂ b' : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn a) (up b) (dn (a'₁ + a'₂)) (up b')
      = gam0 (ntw Q) (dS w) (dn a) (up b) (dn a'₁) (up b')
        + gam0 (ntw Q) (dS w) (dn a) (up b) (dn a'₂) (up b') := by
  simp only [gam0_eq, gm_LL_add_left, trace_add, mul_add]

theorem gam0_add₄ (a b a' b'₁ b'₂ : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up (b'₁ + b'₂))
      = gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b'₁)
        + gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b'₂) := by
  simp only [gam0_eq, gm_LL_add_right, trace_add, mul_add]

theorem gam0_smul₁ (c : ℝ) (a b a' b' : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn (c • a)) (up b) (dn a') (up b')
      = (c : ℂ) * gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b') := by
  simp only [gam0_eq, gm_LL_smul_left, Matrix.mul_smul, Matrix.smul_mul, trace_smul, smul_eq_mul]
  ring

theorem gam0_smul₂ (c : ℝ) (a b a' b' : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn a) (up (c • b)) (dn a') (up b')
      = (c : ℂ) * gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b') := by
  simp only [gam0_eq, gm_LL_smul_right, Matrix.mul_smul, Matrix.smul_mul, trace_smul, smul_eq_mul]
  ring

theorem gam0_smul₃ (c : ℝ) (a b a' b' : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn a) (up b) (dn (c • a')) (up b')
      = (c : ℂ) * gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b') := by
  simp only [gam0_eq, gm_LL_smul_left, Matrix.mul_smul, trace_smul, smul_eq_mul]
  ring

theorem gam0_smul₄ (c : ℝ) (a b a' b' : Fin N → ℝ) :
    gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up (c • b'))
      = (c : ℂ) * gam0 (ntw Q) (dS w) (dn a) (up b) (dn a') (up b') := by
  simp only [gam0_eq, gm_LL_smul_right, Matrix.mul_smul, trace_smul, smul_eq_mul]
  ring

end linear

/-! ### Expectation of the covariance contraction -/

/-- The eight words of `LL`. -/
def gmW (a b : Fin N → ℝ) : Fin 8 → List (Option (Chan N → ℂ)) :=
  ![[some (up b), none, some (dn a)], [some (dn a), none, some (up b)],
    [none, some (up b), none, some (dn a)], [none, some (dn a), none, some (up b)],
    [some (up b), none, some (dn a), none], [some (dn a), none, some (up b), none],
    [none, some (up b), none, some (dn a), none], [none, some (dn a), none, some (up b), none]]

/-- The signs of the eight words of `LL`. -/
def gmS : Fin 8 → ℂ := ![1, 1, 1, 1, -1, -1, -1, -1]

/-- Expansion of `LL` into words. -/
theorem gm_LL_words (Q : TransferMatrix N) (a b : Fin N → ℝ) :
    LL Q a b = ∑ e, gmS e • Wd Q (gmW a b e) := by
  rw [Fin.sum_univ_eight]
  simp only [gmS, gmW, Matrix.cons_val, Wd_some, Wd_none, Wd_nil, Matrix.mul_one, one_smul,
    neg_smul]
  unfold LL
  noncomm_ring

/-- The words of `LL` are normalised and have at most three letters `Q`. -/
theorem gm_words_ok {a b : Fin N → ℝ} (ha : ∀ i, |a i| ≤ 1) (hb : ∀ i, |b i| ≤ 1) (e : Fin 8) :
    Nz (gmW a b e) ∧ cnt (gmW a b e) ≤ 3 := by
  have u : ‖up b‖ ≤ 1 := by
    rw [pi_norm_le_iff_of_nonneg zero_le_one]
    rintro (i | i)
    · simpa [up] using hb i
    · simp [up]
  have d : ‖dn a‖ ≤ 1 := by
    rw [pi_norm_le_iff_of_nonneg zero_le_one]
    rintro (i | i)
    · simp [dn]
    · simpa [dn] using ha i
  have k1 : Nz [some (up b), none, some (dn a)] := .cons_some u (.cons_none (.cons_some d .nil))
  have k2 : Nz [some (dn a), none, some (up b)] := .cons_some d (.cons_none (.cons_some u .nil))
  have k3 : Nz [some (up b), none, some (dn a), none] :=
    .cons_some u (.cons_none (.cons_some d (.cons_none .nil)))
  have k4 : Nz [some (dn a), none, some (up b), none] :=
    .cons_some d (.cons_none (.cons_some u (.cons_none .nil)))
  constructor
  · fin_cases e
    exacts [k1, k2, k1.cons_none, k2.cons_none, k3, k4, k3.cons_none, k4.cons_none]
  · fin_cases e <;> simp [gmW]

theorem gm_LL_entry_sq (Q : TransferMatrix N) (a b : Fin N → ℝ) (i j : Chan N) :
    ‖LL Q a b i j‖ ^ 2 ≤ 8 * ∑ e, ‖Wd Q (gmW a b e) i j‖ ^ 2 := by
  have h1 : ‖LL Q a b i j‖ ≤ ∑ e, ‖Wd Q (gmW a b e) i j‖ := by
    rw [gm_LL_words, Matrix.sum_apply]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun e _ => ?_)
    rw [Matrix.smul_apply, smul_eq_mul, norm_mul]
    have : ‖gmS e‖ = 1 := by fin_cases e <;> simp [gmS]
    rw [this, one_mul]
  have h2 := sq_sum_le_card_mul_sum_sq (s := (Finset.univ : Finset (Fin 8)))
    (f := fun e => ‖Wd Q (gmW a b e) i j‖)
  calc _ ≤ (∑ e, ‖Wd Q (gmW a b e) i j‖) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h1 2
    _ ≤ _ := h2
    _ = _ := by simp

theorem gm_cont_LL (a b : Fin N → ℝ) : Continuous fun M : TransferMatrix N => LL (Qm M) a b := by
  have c : Continuous (Qm : TransferMatrix N → TransferMatrix N) := continuous_Qm
  have k : ∀ A : TransferMatrix N, Continuous fun _ : TransferMatrix N => A :=
    fun A => continuous_const
  unfold LL
  exact (((k 1).add c).mul ((((k _).mul c).mul (k _)).add (((k _).mul c).mul (k _)))).mul
    ((k 1).sub c)

theorem gm_cont_LL_entry (a b : Fin N → ℝ) (i j : Chan N) :
    Continuous fun M : TransferMatrix N => LL (Qm M) a b i j :=
  (gm_cont_LL a b).matrix_elem i j

/-- Cross diagonal entries of a word as an observable. -/
theorem gm_bd_word {X : Noise N → TransferMatrix N} (hX : Slab X)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    Bd (fun M : TransferMatrix N => ∑ i, ‖Wd (Qm M) l i i.swap‖ ^ 2) (2 * N) where
  cont := continuous_finsetSum _ fun i _ =>
    (((isObs_Wd hX hl).cont.matrix_elem i i.swap).norm).pow 2
  bd M _ := by
    rw [Real.norm_of_nonneg (by positivity)]
    calc _ ≤ ∑ _i : Chan N, (1 : ℝ) := Finset.sum_le_sum fun i _ =>
          pow_le_one₀ (norm_nonneg _) ((norm_entry_le _ _ _).trans (norm_Wd_le (norm_Qm_le M) hl))
      _ = _ := by
          rw [Finset.sum_const, Finset.card_univ, Fintype.card_sum, Fintype.card_fin, nsmul_eq_mul]
          push_cast; ring

/-- Cross diagonal entries of `LL` as an observable. -/
theorem gm_bd_LL {a b : Fin N → ℝ} (ha : ∀ i, |a i| ≤ 1) (hb : ∀ i, |b i| ≤ 1) :
    Bd (fun M : TransferMatrix N => ∑ i, ‖LL (Qm M) a b i i.swap‖ ^ 2) (2 * N * 64) where
  cont := continuous_finsetSum _ fun i _ => ((gm_cont_LL_entry a b i i.swap).norm).pow 2
  bd M hM := by
    rw [Real.norm_of_nonneg (by positivity)]
    calc _ ≤ ∑ _i : Chan N, (64 : ℝ) := Finset.sum_le_sum fun i _ => by
          have h1 := (norm_entry_le (LL (Qm M) a b) i i.swap).trans
            (gm_LL_norm_le (admQ_Qm hM) zero_le_one zero_le_one ha hb)
          calc _ ≤ (8 * (1 * 1) : ℝ) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h1 2
            _ = 64 := by norm_num
      _ = _ := by
          rw [Finset.sum_const, Finset.card_univ, Fintype.card_sum, Fintype.card_fin, nsmul_eq_mul]
          push_cast; ring

/-- Expected square sum of the cross diagonal of `LL`. -/
theorem gm_EV_LL {X : Noise N → TransferMatrix N} (hX : Slab X) {a b : Fin N → ℝ}
    (ha : ∀ i, |a i| ≤ 1) (hb : ∀ i, |b i| ≤ 1) (τ : ℝ) (j : ℕ) {C0 : ℝ}
    (H : ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ 3 →
      EV X τ j (fun M => ∑ i, ‖Wd (Qm M) l i i.swap‖ ^ 2) ≤ C0) :
    EV X τ j (fun M => ∑ i, ‖LL (Qm M) a b i i.swap‖ ^ 2) ≤ 64 * C0 := by
  have hw := gm_words_ok ha hb
  have hi : ∀ e, Integrable (fun ω => ∑ i, ‖Wd (Qm (wire X τ j ω)) (gmW a b e) i i.swap‖ ^ 2)
      (wlaw N j) := fun e => (gm_bd_word hX (hw e).1).integrable hX τ j
  have h1 : EV X τ j (fun M => ∑ i, ‖LL (Qm M) a b i i.swap‖ ^ 2)
      ≤ ∫ ω, 8 * ∑ e, ∑ i, ‖Wd (Qm (wire X τ j ω)) (gmW a b e) i i.swap‖ ^ 2 ∂wlaw N j := by
    refine integral_mono ((gm_bd_LL ha hb).integrable hX τ j)
      ((integrable_finsetSum _ fun e _ => hi e).const_mul 8) fun ω => ?_
    dsimp only
    rw [Finset.sum_comm, Finset.mul_sum]
    exact Finset.sum_le_sum fun i _ => gm_LL_entry_sq _ a b i i.swap
  refine h1.trans ?_
  rw [integral_const_mul, integral_finsetSum _ fun e _ => hi e]
  calc _ ≤ 8 * ∑ _e : Fin 8, C0 := by
        gcongr with e _
        exact H _ (hw e).1 (hw e).2
    _ = _ := by simp; ring

theorem gm_cont_gam0 (w a b a' b' : Fin N → ℝ) : Continuous fun M : TransferMatrix N =>
    gam0 (ntw (Qm M)) (dS w) (dn a) (up b) (dn a') (up b') := by
  simp only [gam0_eq]
  have k : ∀ A : TransferMatrix N, Continuous fun _ : TransferMatrix N => A :=
    fun A => continuous_const
  exact continuous_const.mul
    ((((k _).mul (gm_cont_LL a b)).mul (k _)).mul (gm_cont_LL a' b')).matrix_trace

/-- The leading part of the carré du champ as an observable. -/
theorem gm_bd_gamN (r : ℝ) (hN : N ≠ 0) {w a b a' b' : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) (ha : ∀ i, |a i| ≤ 1) (hb : ∀ i, |b i| ≤ 1) (ha' : ∀ i, |a' i| ≤ 1)
    (hb' : ∀ i, |b' i| ≤ 1) :
    Bd (fun M : TransferMatrix N => gamN r w (Qm M) a b a' b') (200 + ‖(r : ℂ)‖ * 200) where
  cont := (gm_cont_gam0 w a b a' b').add (continuous_const.mul (gm_cont_gam0 w a b b' a'))
  bd M hM := by
    have hQ := admQ_Qm hM
    have t1 := gam0_norm_le hN hQ h0 h1 ha hb ha' hb'
    have t2 := gam0_norm_le hN hQ h0 h1 ha hb hb' ha'
    unfold gamN
    refine (norm_add_le _ _).trans (add_le_add (t1.trans (by norm_num)) ?_)
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_left (t2.trans (by norm_num)) (norm_nonneg _)

/-- The cross diagonal remainder of the carré du champ. -/
noncomputable def gmC (r : ℝ) (w a b a' b' : Fin N → ℝ) (Q : TransferMatrix N) : ℂ :=
  (r / N : ℂ) * ∑ i, (ww w i : ℂ) ^ 2 * LL Q a b i i.swap * LL Q a' b' i.swap i

theorem gm_C_norm_le {r : ℝ} (hr : r = 0 ∨ r = 1) {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) (a b a' b' : Fin N → ℝ) (Q : TransferMatrix N) :
    ‖gmC r w a b a' b' Q‖ ≤ 1 / (2 * N) * (∑ i, ‖LL Q a b i i.swap‖ ^ 2
      + ∑ i, ‖LL Q a' b' i i.swap‖ ^ 2) := by
  have e1 : ∑ i, ‖LL Q a' b' i i.swap‖ ^ 2 = ∑ i, ‖LL Q a' b' i.swap i‖ ^ 2 := by
    refine (Equiv.sum_comp (Equiv.sumComm (Fin N) (Fin N))
      (fun i => ‖LL Q a' b' i i.swap‖ ^ 2)).symm.trans ?_
    refine Finset.sum_congr rfl fun i _ => ?_
    simp only [Equiv.sumComm_apply, Sum.swap_swap]
  have e2 : ‖(r / N : ℂ)‖ ≤ 1 / N := by
    rcases hr with h | h <;> simp [h]
  have e3 : ‖∑ i, (ww w i : ℂ) ^ 2 * LL Q a b i i.swap * LL Q a' b' i.swap i‖
      ≤ ∑ i, (1 / 2 * ‖LL Q a b i i.swap‖ ^ 2 + 1 / 2 * ‖LL Q a' b' i.swap i‖ ^ 2) := by
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    rw [norm_mul, norm_mul, norm_pow, Complex.norm_real, Real.norm_of_nonneg (ww_nonneg h0 i)]
    have c : ww w i ^ 2 ≤ 1 := pow_le_one₀ (ww_nonneg h0 i) (ww_le h1 i)
    calc _ ≤ 1 * ‖LL Q a b i i.swap‖ * ‖LL Q a' b' i.swap i‖ := by gcongr
      _ ≤ _ := by nlinarith [sq_nonneg (‖LL Q a b i i.swap‖ - ‖LL Q a' b' i.swap i‖)]
  unfold gmC
  rw [norm_mul, e1]
  refine (mul_le_mul e2 e3 (norm_nonneg _) (by positivity)).trans (le_of_eq ?_)
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
  rcases eq_or_ne N 0 with hN | hN
  · subst hN; simp
  · have : (N : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hN
    field_simp

/-- Along the wire the expected carré du champ of two-letter words is its leading part up to
`O(1/N)`. -/
theorem gamma_EV {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X)
    (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) (hN : N ≠ 0) {a b a' b' : Fin N → ℝ}
    (ha : ∀ i, |a i| ≤ 1) (hb : ∀ i, |b i| ≤ 1) (ha' : ∀ i, |a' i| ≤ 1) (hb' : ∀ i, |b' i| ≤ 1)
    (τ : ℝ) (j : ℕ) {C0 : ℝ} (hC0 : 0 ≤ C0)
    (H : ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ 3 →
      EV X τ j (fun M => ∑ i, ‖Wd (Qm M) l i i.swap‖ ^ 2) ≤ C0) :
    ‖EV X τ j (fun M => ∑ k, trace (Wd1 (Qm M) (Vf (Qm M) (X (ek k))) (lR a b))
          * trace (Wd1 (Qm M) (Vf (Qm M) (X (ek k))) (lR a' b')))
        - EV X τ j (fun M => gamN r w (Qm M) a b a' b')‖ ≤ 100 * C0 / N := by
  have hX := h.slab
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  have iG := (gm_bd_gamN r hN h0 h1 ha hb ha' hb').integrable hX τ j
  have iP := (gm_bd_LL ha hb).integrable hX τ j
  have iP' := (gm_bd_LL ha' hb').integrable hX τ j
  have iB : Integrable (fun ω => 1 / (2 * N : ℝ) *
      (∑ i, ‖LL (Qm (wire X τ j ω)) a b i i.swap‖ ^ 2
        + ∑ i, ‖LL (Qm (wire X τ j ω)) a' b' i i.swap‖ ^ 2)) (wlaw N j) :=
    (iP.add iP').const_mul _
  have cC : Continuous fun M : TransferMatrix N => gmC r w a b a' b' (Qm M) :=
    continuous_const.mul (continuous_finsetSum _ fun i _ =>
      (continuous_const.mul (gm_cont_LL_entry a b i i.swap)).mul
        (gm_cont_LL_entry a' b' i.swap i))
  have iC : Integrable (fun ω => gmC r w a b a' b' (Qm (wire X τ j ω))) (wlaw N j) :=
    iB.mono' (cC.comp (continuous_wire hX.cont τ j)).aestronglyMeasurable
      (Eventually.of_forall fun ω => gm_C_norm_le h.r01 h0 h1 a b a' b' _)
  -- the exact identity on the wire
  have key : ∀ ω, ∑ k, trace (Wd1 (Qm (wire X τ j ω)) (Vf (Qm (wire X τ j ω)) (X (ek k))) (lR a b))
        * trace (Wd1 (Qm (wire X τ j ω)) (Vf (Qm (wire X τ j ω)) (X (ek k))) (lR a' b'))
      = gamN r w (Qm (wire X τ j ω)) a b a' b' - gmC r w a b a' b' (Qm (wire X τ j ω)) := by
    intro ω
    have hM := hX.pu τ j ω
    exact gamma_two_letter h (admQ_Qm hM)
      (fun hr => Qm_swap hM (wire_swap (h.tr hr) τ j ω)) a b a' b'
  have e1 : EV X τ j (fun M => ∑ k, trace (Wd1 (Qm M) (Vf (Qm M) (X (ek k))) (lR a b))
          * trace (Wd1 (Qm M) (Vf (Qm M) (X (ek k))) (lR a' b')))
        - EV X τ j (fun M => gamN r w (Qm M) a b a' b')
      = -∫ ω, gmC r w a b a' b' (Qm (wire X τ j ω)) ∂wlaw N j := by
    unfold EV
    rw [integral_congr_ae (Eventually.of_forall key), integral_sub iG iC]
    ring
  rw [e1, norm_neg]
  refine (norm_integral_le_of_norm_le iB
    (Eventually.of_forall fun ω => gm_C_norm_le h.r01 h0 h1 a b a' b' _)).trans ?_
  have s1 := gm_EV_LL hX ha hb τ j H
  have s2 := gm_EV_LL hX ha' hb' τ j H
  unfold EV at s1 s2
  rw [integral_const_mul, integral_add iP iP']
  calc _ ≤ 1 / (2 * N : ℝ) * (64 * C0 + 64 * C0) := by gcongr
    _ = 64 * C0 / N := by field_simp; ring
    _ ≤ _ := by gcongr; norm_num

/-! ### Limits of word functionals -/

/-- `gam0` is continuous in the functional, for pointwise convergence on words. -/
theorem continuous_gam0 {α : Type*} (d a b a' b' : α) :
    Continuous fun f : List (Option α) → ℂ => gam0 f d a b a' b' := by
  unfold gam0 quadF pm
  fun_prop

theorem gm_cont_fT1 {α : Type*} (d : α) : Continuous fun f : List (Option α) → ℂ => fT1 f d := by
  unfold fT1
  fun_prop

theorem gm_cont_fq {α : Type*} (a b : α) : Continuous fun f : List (Option α) → ℂ => fq f a b := by
  unfold fq
  fun_prop

/-- Change of alphabet. -/
theorem gam0_mapW {α β : Type*} (g : α → β) (φ : List (Option β) → ℂ) (d a b a' b' : α) :
    gam0 (fun l => φ (mapW g l)) d a b a' b' = gam0 φ (g d) (g a) (g b) (g a') (g b') := by
  unfold gam0 quadF pm
  simp only [mapW_some, mapW_append, mapW_none, mapW_nil]

section limit
variable {K : Type*} [TopologicalSpace K]

/-- `gam0` of a state with sampled decorations. -/
theorem gm_smp_gam0 (p : Fin N → K) (Q : TransferMatrix N) (w a b a' b' : C(K, ℝ)) :
    gam0 (fun l => ntw Q (mapW (smp p) l)) (dSC w) (dnC a) (upC b) (dnC a') (upC b')
      = gam0 (ntw Q) (dS fun i => w (p i)) (dn fun i => a (p i)) (up fun i => b (p i))
        (dn fun i => a' (p i)) (up fun i => b' (p i)) := by
  rw [gam0_mapW]
  simp only [smp_dSC, smp_dnC, smp_upC]

theorem gm_smp_fT1 (p : Fin N → K) (Q : TransferMatrix N) :
    fT1 (fun l => ntw Q (mapW (smp p) l)) (upC 1) = fT1 (ntw Q) (up 1) := by
  unfold fT1
  simp only [mapW_some, mapW_none, mapW_nil, smp_upC]
  rfl

theorem gm_smp_fq (p : Fin N → K) (Q : TransferMatrix N) (w : C(K, ℝ)) :
    fq (fun l => ntw Q (mapW (smp p) l)) (dnC w) (upC w)
      = fq (ntw Q) (dn fun i => w (p i)) (up fun i => w (p i)) := by
  unfold fq
  simp only [mapW_some, mapW_none, mapW_nil, smp_upC, smp_dnC]

/-- A closed condition that holds for all states holds for their limits. -/
theorem gm_transfer {P : (List (Option (Deco K)) → ℂ) → Prop} (hP : IsClosed {f | P f})
    (h : ∀ (N : ℕ) (p : Fin N → K) (Q : TransferMatrix N), N ≠ 0 → AdmQ Q →
      P fun l => ntw Q (mapW (smp p) l))
    {f : List (Option (Deco K)) → ℂ} (hf : f ∈ closure (StateSet K)) : P f := by
  refine closure_minimal (t := {f | P f}) ?_ hP hf
  rintro _ ⟨N, p, Q, hN, hQ, rfl⟩
  exact h N p Q hN hQ

variable {f : List (Option (Deco K)) → ℂ}

/-- Size of `gam0` in the limit. -/
theorem gam0_norm_le_lim [CompactSpace K] (hf : f ∈ closure (StateSet K)) {w : C(K, ℝ)}
    (h0 : ∀ x, 0 ≤ w x) (h1 : ∀ x, w x ≤ 1) (a b a' b' : C(K, ℝ)) :
    ‖gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b')‖ ≤ 200 * ‖a‖ * ‖b‖ * ‖a'‖ * ‖b'‖ := by
  refine gm_transfer (P := fun f => ‖gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b')‖
    ≤ 200 * ‖a‖ * ‖b‖ * ‖a'‖ * ‖b'‖)
    (isClosed_le (continuous_gam0 _ _ _ _ _).norm continuous_const) (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0]
  exact gam0_norm_le hN hQ (fun i => h0 _) (fun i => h1 _) (fun i => a.norm_coe_le_norm _)
    (fun i => b.norm_coe_le_norm _) (fun i => a'.norm_coe_le_norm _) fun i => b'.norm_coe_le_norm _

/-- `gam0` against the constants in the limit. -/
theorem gam0_one_right_le_lim [CompactSpace K] (hf : f ∈ closure (StateSet K)) {w : C(K, ℝ)}
    (h0 : ∀ x, 0 ≤ w x) (h1 : ∀ x, w x ≤ 1) (a b : C(K, ℝ)) :
    ‖gam0 f (dSC w) (dnC a) (upC b) (dnC 1) (upC 1)‖
      ≤ 200 * ‖a‖ * ‖b‖ * (fT1 f (upC 1)).re := by
  refine gm_transfer (P := fun f => ‖gam0 f (dSC w) (dnC a) (upC b) (dnC 1) (upC 1)‖
    ≤ 200 * ‖a‖ * ‖b‖ * (fT1 f (upC 1)).re)
    (isClosed_le (continuous_gam0 _ _ _ _ _).norm
      (continuous_const.mul (Complex.continuous_re.comp (gm_cont_fT1 _))))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_fT1]
  exact gam0_one_right_le hN hQ (fun i => h0 _) (fun i => h1 _) (fun i => a.norm_coe_le_norm _)
    (fun i => b.norm_coe_le_norm _)

/-- `gam0` against the constants in the limit. -/
theorem gam0_one_left_le_lim [CompactSpace K] (hf : f ∈ closure (StateSet K)) {w : C(K, ℝ)}
    (h0 : ∀ x, 0 ≤ w x) (h1 : ∀ x, w x ≤ 1) (a' b' : C(K, ℝ)) :
    ‖gam0 f (dSC w) (dnC 1) (upC 1) (dnC a') (upC b')‖
      ≤ 200 * ‖a'‖ * ‖b'‖ * (fT1 f (upC 1)).re := by
  refine gm_transfer (P := fun f => ‖gam0 f (dSC w) (dnC 1) (upC 1) (dnC a') (upC b')‖
    ≤ 200 * ‖a'‖ * ‖b'‖ * (fT1 f (upC 1)).re)
    (isClosed_le (continuous_gam0 _ _ _ _ _).norm
      (continuous_const.mul (Complex.continuous_re.comp (gm_cont_fT1 _))))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_fT1]
  exact gam0_one_left_le hN hQ (fun i => h0 _) (fun i => h1 _) (fun i => a'.norm_coe_le_norm _)
    (fun i => b'.norm_coe_le_norm _)

/-- Value at the constants in the limit. -/
theorem gam0_one_one_lim (hf : f ∈ closure (StateSet K)) (w : C(K, ℝ)) :
    gam0 f (dSC w) (dnC 1) (upC 1) (dnC 1) (upC 1) = 2 * fq f (dnC w) (upC w) := by
  refine gm_transfer (P := fun f => gam0 f (dSC w) (dnC 1) (upC 1) (dnC 1) (upC 1)
      = 2 * fq f (dnC w) (upC w))
    (isClosed_eq (continuous_gam0 _ _ _ _ _) (continuous_const.mul (gm_cont_fq _ _)))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_fq]
  exact gam0_one_one hQ _

/-- `gam0` is real in the limit. -/
theorem gam0_im_lim (hf : f ∈ closure (StateSet K)) (w a b a' b' : C(K, ℝ)) :
    (gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b')).im = 0 := by
  refine gm_transfer (P := fun f => (gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b')).im = 0)
    (isClosed_eq (Complex.continuous_im.comp (continuous_gam0 _ _ _ _ _)) continuous_const)
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0]
  exact gam0_im hQ _ _ _ _ _

/-- `gam0` is symmetric in the limit. -/
theorem gam0_symm_lim (hf : f ∈ closure (StateSet K)) (w a b a' b' : C(K, ℝ)) :
    gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b')
      = gam0 f (dSC w) (dnC a') (upC b') (dnC a) (upC b) := by
  refine gm_transfer (P := fun f => gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b')
      = gam0 f (dSC w) (dnC a') (upC b') (dnC a) (upC b))
    (isClosed_eq (continuous_gam0 _ _ _ _ _) (continuous_gam0 _ _ _ _ _))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_gam0]
  exact gam0_symm _ _ _ _ _ _

theorem gam0_add₁_lim (hf : f ∈ closure (StateSet K)) (w a₁ a₂ b a' b' : C(K, ℝ)) :
    gam0 f (dSC w) (dnC (a₁ + a₂)) (upC b) (dnC a') (upC b')
      = gam0 f (dSC w) (dnC a₁) (upC b) (dnC a') (upC b')
        + gam0 f (dSC w) (dnC a₂) (upC b) (dnC a') (upC b') := by
  refine gm_transfer (P := fun f => gam0 f (dSC w) (dnC (a₁ + a₂)) (upC b) (dnC a') (upC b')
      = gam0 f (dSC w) (dnC a₁) (upC b) (dnC a') (upC b')
        + gam0 f (dSC w) (dnC a₂) (upC b) (dnC a') (upC b'))
    (isClosed_eq (continuous_gam0 _ _ _ _ _)
      ((continuous_gam0 _ _ _ _ _).add (continuous_gam0 _ _ _ _ _)))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_gam0, gm_smp_gam0]
  exact gam0_add₁ _ _ _ _ _ _ _

theorem gam0_add₂_lim (hf : f ∈ closure (StateSet K)) (w a b₁ b₂ a' b' : C(K, ℝ)) :
    gam0 f (dSC w) (dnC a) (upC (b₁ + b₂)) (dnC a') (upC b')
      = gam0 f (dSC w) (dnC a) (upC b₁) (dnC a') (upC b')
        + gam0 f (dSC w) (dnC a) (upC b₂) (dnC a') (upC b') := by
  refine gm_transfer (P := fun f => gam0 f (dSC w) (dnC a) (upC (b₁ + b₂)) (dnC a') (upC b')
      = gam0 f (dSC w) (dnC a) (upC b₁) (dnC a') (upC b')
        + gam0 f (dSC w) (dnC a) (upC b₂) (dnC a') (upC b'))
    (isClosed_eq (continuous_gam0 _ _ _ _ _)
      ((continuous_gam0 _ _ _ _ _).add (continuous_gam0 _ _ _ _ _)))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_gam0, gm_smp_gam0]
  exact gam0_add₂ _ _ _ _ _ _ _

theorem gam0_add₃_lim (hf : f ∈ closure (StateSet K)) (w a b a'₁ a'₂ b' : C(K, ℝ)) :
    gam0 f (dSC w) (dnC a) (upC b) (dnC (a'₁ + a'₂)) (upC b')
      = gam0 f (dSC w) (dnC a) (upC b) (dnC a'₁) (upC b')
        + gam0 f (dSC w) (dnC a) (upC b) (dnC a'₂) (upC b') := by
  refine gm_transfer (P := fun f => gam0 f (dSC w) (dnC a) (upC b) (dnC (a'₁ + a'₂)) (upC b')
      = gam0 f (dSC w) (dnC a) (upC b) (dnC a'₁) (upC b')
        + gam0 f (dSC w) (dnC a) (upC b) (dnC a'₂) (upC b'))
    (isClosed_eq (continuous_gam0 _ _ _ _ _)
      ((continuous_gam0 _ _ _ _ _).add (continuous_gam0 _ _ _ _ _)))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_gam0, gm_smp_gam0]
  exact gam0_add₃ _ _ _ _ _ _ _

theorem gam0_add₄_lim (hf : f ∈ closure (StateSet K)) (w a b a' b'₁ b'₂ : C(K, ℝ)) :
    gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC (b'₁ + b'₂))
      = gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b'₁)
        + gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b'₂) := by
  refine gm_transfer (P := fun f => gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC (b'₁ + b'₂))
      = gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b'₁)
        + gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b'₂))
    (isClosed_eq (continuous_gam0 _ _ _ _ _)
      ((continuous_gam0 _ _ _ _ _).add (continuous_gam0 _ _ _ _ _)))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_gam0, gm_smp_gam0]
  exact gam0_add₄ _ _ _ _ _ _ _

theorem gam0_smul₁_lim (hf : f ∈ closure (StateSet K)) (w : C(K, ℝ)) (c : ℝ)
    (a b a' b' : C(K, ℝ)) :
    gam0 f (dSC w) (dnC (c • a)) (upC b) (dnC a') (upC b')
      = (c : ℂ) * gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b') := by
  refine gm_transfer (P := fun f => gam0 f (dSC w) (dnC (c • a)) (upC b) (dnC a') (upC b')
      = (c : ℂ) * gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b'))
    (isClosed_eq (continuous_gam0 _ _ _ _ _) (continuous_const.mul (continuous_gam0 _ _ _ _ _)))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_gam0]
  exact gam0_smul₁ _ _ _ _ _ _ _

theorem gam0_smul₂_lim (hf : f ∈ closure (StateSet K)) (w : C(K, ℝ)) (c : ℝ)
    (a b a' b' : C(K, ℝ)) :
    gam0 f (dSC w) (dnC a) (upC (c • b)) (dnC a') (upC b')
      = (c : ℂ) * gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b') := by
  refine gm_transfer (P := fun f => gam0 f (dSC w) (dnC a) (upC (c • b)) (dnC a') (upC b')
      = (c : ℂ) * gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b'))
    (isClosed_eq (continuous_gam0 _ _ _ _ _) (continuous_const.mul (continuous_gam0 _ _ _ _ _)))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_gam0]
  exact gam0_smul₂ _ _ _ _ _ _ _

theorem gam0_smul₃_lim (hf : f ∈ closure (StateSet K)) (w : C(K, ℝ)) (c : ℝ)
    (a b a' b' : C(K, ℝ)) :
    gam0 f (dSC w) (dnC a) (upC b) (dnC (c • a')) (upC b')
      = (c : ℂ) * gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b') := by
  refine gm_transfer (P := fun f => gam0 f (dSC w) (dnC a) (upC b) (dnC (c • a')) (upC b')
      = (c : ℂ) * gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b'))
    (isClosed_eq (continuous_gam0 _ _ _ _ _) (continuous_const.mul (continuous_gam0 _ _ _ _ _)))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_gam0]
  exact gam0_smul₃ _ _ _ _ _ _ _

theorem gam0_smul₄_lim (hf : f ∈ closure (StateSet K)) (w : C(K, ℝ)) (c : ℝ)
    (a b a' b' : C(K, ℝ)) :
    gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC (c • b'))
      = (c : ℂ) * gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b') := by
  refine gm_transfer (P := fun f => gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC (c • b'))
      = (c : ℂ) * gam0 f (dSC w) (dnC a) (upC b) (dnC a') (upC b'))
    (isClosed_eq (continuous_gam0 _ _ _ _ _) (continuous_const.mul (continuous_gam0 _ _ _ _ _)))
    (fun N p Q hN hQ => ?_) hf
  rw [gm_smp_gam0, gm_smp_gam0]
  exact gam0_smul₄ _ _ _ _ _ _ _

end limit

end Wire

end ModGamma

section ModCv

/-! Covariances: algebra, and one time step. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set
open scoped Matrix.Norms.L2Operator

namespace Wire

section cv
variable {N : ℕ} {X : Noise N → TransferMatrix N} {τ : ℝ} {j : ℕ}
  {f g h f' g' : TransferMatrix N → ℂ} {c c' c'' : ℝ}

/-- Covariance (without conjugation). -/
noncomputable def cv (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ)
    (f g : TransferMatrix N → ℂ) : ℂ :=
  EV X τ j (fun M => f M * g M) - EV X τ j f * EV X τ j g

theorem cv_comm (f g : TransferMatrix N → ℂ) : cv X τ j f g = cv X τ j g f := by
  unfold cv
  rw [mul_comm (EV X τ j f)]
  congr 2; funext M; ring

theorem cv_mul_left (a : ℂ) (f g : TransferMatrix N → ℂ) :
    cv X τ j (fun M => a * f M) g = a * cv X τ j f g := by
  unfold cv
  have e : (fun M => a * f M * g M) = fun M => a * (f M * g M) := by funext M; ring
  rw [e, EV_mul_left, EV_mul_left]; ring

theorem cv_add_left (hX : Slab X) (hf : Bd f c) (hf' : Bd f' c') (hg : Bd g c'') :
    cv X τ j (fun M => f M + f' M) g = cv X τ j f g + cv X τ j f' g := by
  unfold cv
  rw [EV_add hf hf' hX]
  have : EV X τ j (fun M => (f M + f' M) * g M)
      = EV X τ j (fun M => f M * g M) + EV X τ j (fun M => f' M * g M) := by
    rw [← EV_add (hf.mul hg) (hf'.mul hg) hX]
    congr 1; funext M; ring
  rw [this]; ring

theorem cv_sub_left (hX : Slab X) (hf : Bd f c) (hf' : Bd f' c') (hg : Bd g c'') :
    cv X τ j (fun M => f M - f' M) g = cv X τ j f g - cv X τ j f' g := by
  unfold cv
  rw [EV_sub hf hf' hX]
  have : EV X τ j (fun M => (f M - f' M) * g M)
      = EV X τ j (fun M => f M * g M) - EV X τ j (fun M => f' M * g M) := by
    rw [← EV_sub (hf.mul hg) (hf'.mul hg) hX]
    congr 1; funext M; ring
  rw [this]; ring

theorem cv_const_left (a : ℂ) (g : TransferMatrix N → ℂ) : cv X τ j (fun _ => a) g = 0 := by
  unfold cv
  rw [EV_mul_left, EV_const, sub_self]

theorem cv_congr (hX : Slab X) (h1 : ∀ M, PseudoUnitary M → f M = f' M)
    (h2 : ∀ M, PseudoUnitary M → g M = g' M) : cv X τ j f g = cv X τ j f' g' := by
  unfold cv
  rw [EV_congr hX h1, EV_congr hX h2, EV_congr hX (F := fun M => f M * g M)
    (G := fun M => f' M * g' M) fun M hM => by rw [h1 M hM, h2 M hM]]

theorem V2_nonneg (hX : Slab X) (f : TransferMatrix N → ℂ) : 0 ≤ V2 X τ j f :=
  EV_nonneg hX (fun _ _ => by positivity) _ _

theorem V2_mul_left (a : ℂ) (f : TransferMatrix N → ℂ) :
    V2 X τ j (fun M => a * f M) = ‖a‖ ^ 2 * V2 X τ j f := by
  unfold V2
  rw [← EV_const_mul]
  congr 1; funext M
  rw [EV_mul_left, ← mul_sub, norm_mul, mul_pow]

theorem cv_norm_le (hX : Slab X) (hf : Bd f c) (hg : Bd g c') :
    ‖cv X τ j f g‖ ≤ (V2 X τ j f + V2 X τ j g) / 2 := cov_le_V2 hX hf hg

/-- Weighted Cauchy-Schwarz inequality. -/
theorem cv_weight (hX : Slab X) (hf : Bd f c) (hg : Bd g c') {a : ℝ} (ha : 0 < a) :
    ‖cv X τ j f g‖ ≤ (a ^ 2 * V2 X τ j f + V2 X τ j g / a ^ 2) / 2 := by
  have h1 := cv_norm_le (τ := τ) (j := j) hX (hf.const_mul (a : ℂ)) (hg.const_mul ((a⁻¹ : ℝ) : ℂ))
  have e : cv X τ j (fun M => (a : ℂ) * f M) (fun M => ((a⁻¹ : ℝ) : ℂ) * g M) = cv X τ j f g := by
    rw [cv_mul_left, cv_comm, cv_mul_left, cv_comm, ← mul_assoc, ← Complex.ofReal_mul,
      mul_inv_cancel₀ ha.ne', Complex.ofReal_one, one_mul]
  rw [e, V2_mul_left, V2_mul_left, Complex.norm_real, Complex.norm_real,
    Real.norm_of_nonneg ha.le, Real.norm_of_nonneg (inv_pos.mpr ha).le, inv_pow,
    inv_mul_eq_div] at h1
  exact h1

/-- Covariance of a product. -/
theorem cv_prod (hX : Slab X) (hf : Bd f c) (hg : Bd g c') (hh : Bd h c'') :
    cv X τ j (fun M => f M * g M) h = EV X τ j f * cv X τ j g h + EV X τ j g * cv X τ j f h
      + EV X τ j (fun M => (f M - EV X τ j f) * (g M - EV X τ j g) * (h M - EV X τ j h)) := by
  obtain ⟨α, hα⟩ : ∃ α, α = EV X τ j f := ⟨_, rfl⟩
  obtain ⟨β, hβ⟩ : ∃ β, β = EV X τ j g := ⟨_, rfl⟩
  obtain ⟨γ, hγ⟩ : ∃ γ, γ = EV X τ j h := ⟨_, rfl⟩
  have b3 := (hf.mul hg).mul hh
  have bfg := hf.mul hg
  have bfh := hf.mul hh
  have bgh := hg.mul hh
  have e : EV X τ j (fun M => (f M - α) * (g M - β) * (h M - γ))
      = EV X τ j (fun M => f M * g M * h M) - α * EV X τ j (fun M => g M * h M)
        - β * EV X τ j (fun M => f M * h M) - γ * EV X τ j (fun M => f M * g M)
        + 2 * α * β * γ := by
    have s1 : (fun M => (f M - α) * (g M - β) * (h M - γ)) = fun M =>
        (((f M * g M * h M - α * (g M * h M)) - β * (f M * h M)) - γ * (f M * g M))
          + ((β * γ * f M + α * γ * g M) + (α * β * h M + -(α * β * γ))) := by
      funext M; ring
    have t1 := b3.sub (bgh.const_mul α)
    have t2 := t1.sub (bfh.const_mul β)
    have t3 := t2.sub (bfg.const_mul γ)
    have t4 := (hf.const_mul (β * γ)).add (hg.const_mul (α * γ))
    have t5 := (hh.const_mul (α * β)).add (Bd.const (N := N) (-(α * β * γ)))
    rw [s1, EV_add t3 (t4.add t5) hX, EV_sub t2 (bfg.const_mul γ) hX, EV_sub t1 (bfh.const_mul β) hX,
      EV_sub b3 (bgh.const_mul α) hX, EV_add t4 t5 hX,
      EV_add (hf.const_mul (β * γ)) (hg.const_mul (α * γ)) hX,
      EV_add (hh.const_mul (α * β)) (Bd.const _) hX]
    simp only [EV_mul_left, EV_const, ← hα, ← hβ, ← hγ]
    ring
  rw [← hα, ← hβ, ← hγ, e]
  unfold cv
  rw [← hα, ← hβ, ← hγ]
  ring

theorem cv_prod_rem (hX : Slab X) (hf : Bd f c) (hg : Bd g c') (hh : Bd h c'') :
    ‖EV X τ j (fun M => (f M - EV X τ j f) * (g M - EV X τ j g) * (h M - EV X τ j h))‖
      ≤ 1 + V4 X τ j f + V4 X τ j g + V4 X τ j h := by
  have bf := hf.sub (Bd.const (EV X τ j f))
  have bg := hg.sub (Bd.const (EV X τ j g))
  have bh := hh.sub (Bd.const (EV X τ j h))
  have b4f := bf.norm.pow 4
  have b4g := bg.norm.pow 4
  have b4h := bh.norm.pow 4
  have b1 := Bd.const (N := N) (1 : ℝ)
  refine (norm_EV_le_EV_norm _ _ _).trans ?_
  refine (EV_mono ((bf.mul bg).mul bh).norm (((b1.add b4f).add b4g).add b4h) hX
    (fun M _ => ?_) τ j).trans (le_of_eq ?_)
  · rw [norm_mul, norm_mul]
    obtain ⟨x, hx⟩ : ∃ x, x = ‖f M - EV X τ j f‖ := ⟨_, rfl⟩
    obtain ⟨y, hy⟩ : ∃ y, y = ‖g M - EV X τ j g‖ := ⟨_, rfl⟩
    obtain ⟨z, hz⟩ : ∃ z, z = ‖h M - EV X τ j h‖ := ⟨_, rfl⟩
    rw [← hx, ← hy, ← hz]
    have h1 : x * y * z ≤ (x * y) ^ 2 / 2 + z ^ 2 / 2 := by nlinarith [sq_nonneg (x * y - z)]
    have h2 : (x * y) ^ 2 ≤ (x ^ 4 + y ^ 4) / 2 := by nlinarith [sq_nonneg (x ^ 2 - y ^ 2)]
    have h3 : z ^ 2 ≤ (1 + z ^ 4) / 2 := by nlinarith [sq_nonneg (z ^ 2 - 1)]
    have h4 : 0 ≤ x ^ 4 := by positivity
    have h5 : 0 ≤ y ^ 4 := by positivity
    have h6 : 0 ≤ z ^ 4 := by positivity
    linarith
  · rw [EV_add ((b1.add b4f).add b4g) b4h hX, EV_add (b1.add b4f) b4g hX, EV_add b1 b4f hX,
      EV_const]
    rfl

end cv

section step
variable {N : ℕ} {X : Noise N → TransferMatrix N}

/-- Carré du champ of two words. -/
noncomputable def GamW (X : Noise N → TransferMatrix N) (l l' : List (Option (Chan N → ℂ)))
    (M : TransferMatrix N) : ℂ :=
  ∑ k, trace (Wd1 (Qm M) (Vf (Qm M) (X (ek k))) l) * trace (Wd1 (Qm M) (Vf (Qm M) (X (ek k))) l')

/-- Constant of the time step. -/
noncomputable def cStep (X : Noise N → TransferMatrix N) (m : ℕ) : ℝ :=
  let c := 2 * N * cW m
  let p := 3 * m
  10 * (c * c) * mom X (p + p) + 2 * (c * c * mom X p)
    + (c * gc X p + c * mom X p) * (c * gc X p + c * mom X p)

theorem step_alg {P P₁ A A₁ B B₁ p a b : ℂ} {c e₁ e₂ g τ : ℝ} (hτ : τ ∈ Set.Icc (0 : ℝ) 1)
    (h1 : ‖P₁ - P - ((τ ^ 2 : ℝ) : ℂ) * p‖ ≤ τ ^ 3 * e₁)
    (h2 : ‖A₁ - A - ((τ ^ 2 : ℝ) : ℂ) * a‖ ≤ τ ^ 3 * e₂)
    (h3 : ‖B₁ - B - ((τ ^ 2 : ℝ) : ℂ) * b‖ ≤ τ ^ 3 * e₂) (hA : ‖A‖ ≤ c) (hB : ‖B‖ ≤ c)
    (ha : ‖a‖ ≤ g) (hb : ‖b‖ ≤ g) (he : 0 ≤ e₂) (hc : 0 ≤ c) (hg : 0 ≤ g) :
    ‖(P₁ - A₁ * B₁) - (P - A * B) - ((τ ^ 2 : ℝ) : ℂ) * (p - a * B - A * b)‖
      ≤ τ ^ 3 * (e₁ + 2 * (c * e₂) + (g + e₂) * (g + e₂)) := by
  obtain ⟨x, hx⟩ : ∃ x, x = P₁ - P - ((τ ^ 2 : ℝ) : ℂ) * p := ⟨_, rfl⟩
  obtain ⟨y, hy⟩ : ∃ y, y = A₁ - A - ((τ ^ 2 : ℝ) : ℂ) * a := ⟨_, rfl⟩
  obtain ⟨z, hz⟩ : ∃ z, z = B₁ - B - ((τ ^ 2 : ℝ) : ℂ) * b := ⟨_, rfl⟩
  rw [← hx] at h1; rw [← hy] at h2; rw [← hz] at h3
  have hτ0 := hτ.1
  have hτ1 := hτ.2
  have τ3 : 0 ≤ τ ^ 3 := by positivity
  have e : (P₁ - A₁ * B₁) - (P - A * B) - ((τ ^ 2 : ℝ) : ℂ) * (p - a * B - A * b)
      = x - A * z - y * B - (((τ ^ 2 : ℝ) : ℂ) * a + y) * (((τ ^ 2 : ℝ) : ℂ) * b + z) := by
    have h1 : P₁ = x + P + ((τ ^ 2 : ℝ) : ℂ) * p := by rw [hx]; ring
    have h2 : A₁ = y + A + ((τ ^ 2 : ℝ) : ℂ) * a := by rw [hy]; ring
    have h3 : B₁ = z + B + ((τ ^ 2 : ℝ) : ℂ) * b := by rw [hz]; ring
    rw [h1, h2, h3]; ring
  have t32 : τ ^ 3 ≤ τ ^ 2 := by nlinarith [sq_nonneg τ]
  have n1 : ‖((τ ^ 2 : ℝ) : ℂ) * a + y‖ ≤ τ ^ 2 * (g + e₂) := by
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (sq_nonneg τ), mul_add]
    exact add_le_add (mul_le_mul_of_nonneg_left ha (sq_nonneg τ))
      (h2.trans (mul_le_mul_of_nonneg_right t32 he))
  have n2 : ‖((τ ^ 2 : ℝ) : ℂ) * b + z‖ ≤ τ ^ 2 * (g + e₂) := by
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (sq_nonneg τ), mul_add]
    exact add_le_add (mul_le_mul_of_nonneg_left hb (sq_nonneg τ))
      (h3.trans (mul_le_mul_of_nonneg_right t32 he))
  have n3 : ‖(((τ ^ 2 : ℝ) : ℂ) * a + y) * (((τ ^ 2 : ℝ) : ℂ) * b + z)‖
      ≤ τ ^ 3 * ((g + e₂) * (g + e₂)) := by
    rw [norm_mul]
    refine (mul_le_mul n1 n2 (norm_nonneg _) (by positivity)).trans ?_
    have : τ ^ 2 * (g + e₂) * (τ ^ 2 * (g + e₂)) = τ ^ 3 * τ * ((g + e₂) * (g + e₂)) := by ring
    rw [this]
    refine mul_le_mul_of_nonneg_right ?_ (by positivity)
    exact mul_le_of_le_one_right τ3 hτ1
  have n4 : ‖A * z‖ ≤ τ ^ 3 * (c * e₂) := by
    rw [norm_mul]
    refine (mul_le_mul hA h3 (norm_nonneg _) hc).trans (le_of_eq (by ring))
  have n5 : ‖y * B‖ ≤ τ ^ 3 * (c * e₂) := by
    rw [norm_mul]
    refine (mul_le_mul h2 hB (norm_nonneg _) (by positivity)).trans (le_of_eq (by ring))
  rw [e]
  calc _ ≤ ‖x‖ + ‖A * z‖ + ‖y * B‖
        + ‖(((τ ^ 2 : ℝ) : ℂ) * a + y) * (((τ ^ 2 : ℝ) : ℂ) * b + z)‖ :=
      (norm_sub_le _ _).trans (add_le_add ((norm_sub_le _ _).trans
        (add_le_add (norm_sub_le _ _) le_rfl)) le_rfl)
    _ ≤ τ ^ 3 * e₁ + τ ^ 3 * (c * e₂) + τ ^ 3 * (c * e₂) + τ ^ 3 * ((g + e₂) * (g + e₂)) := by
      linarith
    _ = _ := by ring

theorem gc_mono_word (hX : Slab X) (hN : N ≠ 0) {l : List (Option (Chan N → ℂ))} (hl : Nz l) {m : ℕ}
    (hm : cnt l = m) : Bd (fun M => LW X (Qm M) l) (2 * N * cW m * gc X (3 * m)) := by
  subst hm
  exact (isObs_tw hX hN hl).gen_bdd

/-- One time step for the covariance of two words. -/
theorem cov_step (hX : Slab X) (hN : N ≠ 0) {l l' : List (Option (Chan N → ℂ))} (hl : Nz l)
    (hl' : Nz l') {m : ℕ} (hm : cnt l = m) (hm' : cnt l' = m) {τ : ℝ} (hτ : τ ∈ Set.Icc (0 : ℝ) 1)
    (j : ℕ) :
    (∃ c, Bd (GamW X l l') c) ∧
    ‖cv X τ (j + 1) (fun M => tw (Qm M) l) (fun M => tw (Qm M) l')
        - cv X τ j (fun M => tw (Qm M) l) (fun M => tw (Qm M) l')
        - ((τ ^ 2 : ℝ) : ℂ) * (cv X τ j (fun M => LW X (Qm M) l) (fun M => tw (Qm M) l')
          + cv X τ j (fun M => LW X (Qm M) l') (fun M => tw (Qm M) l)
          + EV X τ j (GamW X l l'))‖ ≤ τ ^ 3 * cStep X m := by
  have o := isObs_tw hX hN hl
  have o' := isObs_tw hX hN hl'
  rw [hm] at o
  rw [hm'] at o'
  have oo := o.mul o'
  have b := o.bdd hX
  have b' := o'.bdd hX
  have bL := gc_mono_word hX hN hl hm
  have bL' := gc_mono_word hX hN hl' hm'
  have g1 : ∀ M, gen (fun M ξ => trace (Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l)
        * tw (Qm M) l' + trace (Wd1 (Qm M) (Vf (Qm M) (X ξ)) l)
          * trace (Wd1 (Qm M) (Vf (Qm M) (X ξ)) l')
        + tw (Qm M) l * trace (Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l')) M
      = LW X (Qm M) l * tw (Qm M) l' + LW X (Qm M) l' * tw (Qm M) l + GamW X l l' M := by
    intro M
    unfold gen LW GamW
    rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum]
    ring
  have bG : Bd (GamW X l l') (10 * (2 * N * cW m * (2 * N * cW m)) * gc X (3 * m + 3 * m)
      + 2 * N * cW m * gc X (3 * m) * (2 * N * cW m)
      + 2 * N * cW m * gc X (3 * m) * (2 * N * cW m)) := by
    have := (oo.gen_bdd.sub (bL.mul b')).sub (bL'.mul b)
    refine ⟨this.cont.congr fun M => ?_, fun M hM => ?_⟩
    · rw [g1]; ring
    · have h1 := this.bd M hM
      rw [g1] at h1
      refine le_trans (le_of_eq ?_) h1
      congr 1; ring
  refine ⟨⟨_, bG⟩, ?_⟩
  have s1 := EV_step oo hX hτ j
  have s2 := EV_step o hX hτ j
  have s3 := EV_step o' hX hτ j
  rw [show ∀ x : ℂ, τ ^ 2 • x = ((τ ^ 2 : ℝ) : ℂ) * x from fun x => Complex.real_smul] at s1 s2 s3
  have e1 : EV X τ j (gen (fun M ξ => trace (Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l)
        * tw (Qm M) l' + trace (Wd1 (Qm M) (Vf (Qm M) (X ξ)) l)
          * trace (Wd1 (Qm M) (Vf (Qm M) (X ξ)) l')
        + tw (Qm M) l * trace (Wd2 (Qm M) (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l')))
      = EV X τ j (fun M => LW X (Qm M) l * tw (Qm M) l')
        + EV X τ j (fun M => LW X (Qm M) l' * tw (Qm M) l) + EV X τ j (GamW X l l') := by
    rw [← EV_add (bL.mul b') (bL'.mul b) hX, ← EV_add ((bL.mul b').add (bL'.mul b)) bG hX]
    congr 1; funext M; exact g1 M
  rw [e1] at s1
  have cW0 := one_le_cW m
  have m0 := mom_nonneg X (3 * m)
  have g0 := gc_nonneg X (3 * m)
  have key := step_alg (e₁ := 10 * (2 * N * cW m * (2 * N * cW m)) * mom X (3 * m + 3 * m))
    (e₂ := 2 * N * cW m * mom X (3 * m)) (c := 2 * N * cW m)
    (g := 2 * N * cW m * gc X (3 * m)) hτ s1 s2 s3
    (EV_norm_le hX b.bd τ j) (EV_norm_le hX b'.bd τ j) (EV_norm_le hX bL.bd τ j)
    (EV_norm_le hX bL'.bd τ j) (by positivity) (by positivity) (by positivity)
  refine le_trans (le_of_eq ?_) (key.trans (le_of_eq ?_))
  · unfold cv
    congr 1
    show _ = _ - ((τ ^ 2 : ℝ) : ℂ) * (_ - EV X τ j (fun M => LW X (Qm M) l) * _
      - _ * EV X τ j (fun M => LW X (Qm M) l'))
    ring
  · unfold cStep
    ring

end step

end Wire

end ModCv

section ModJM

/-! Second moments of traces of words with one exchange of the two halves of the channel space. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ} {X : Noise N → TransferMatrix N} {τ : ℝ} {j : ℕ}

/-! ### Calculus of second moments -/

/-- A continuous observable, bounded on the group, with a bound for its second moment. -/
structure JM2 (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ) (f : TransferMatrix N → ℂ)
    (B : ℝ) : Prop where
  bd : ∃ c, Bd f c
  m : EV X τ j (fun M => ‖f M‖ ^ 2) ≤ B

theorem jm_add_sq_le (x y : ℂ) : ‖x + y‖ ^ 2 ≤ 2 * ‖x‖ ^ 2 + 2 * ‖y‖ ^ 2 := by
  have h := pow_le_pow_left₀ (norm_nonneg _) (norm_add_le x y) 2
  nlinarith [sq_nonneg (‖x‖ - ‖y‖)]

theorem jm_norm_mul_le_one {a b : ℂ} (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1) : ‖a * b‖ ≤ 1 := by
  rw [norm_mul]
  exact (mul_le_mul ha hb (norm_nonneg _) zero_le_one).trans_eq (one_mul 1)

theorem Bd.jm_normsq {f : TransferMatrix N → ℂ} {c : ℝ} (h : Bd f c) :
    Bd (fun M => ‖f M‖ ^ 2) (c ^ 2) := h.norm.pow 2

namespace JM2
variable {f g : TransferMatrix N → ℂ} {B B' : ℝ}

theorem nonneg (h : JM2 X τ j f B) (hX : Slab X) : 0 ≤ B :=
  (EV_nonneg hX (fun _ _ => sq_nonneg _) τ j).trans h.m

theorem mono (h : JM2 X τ j f B) (hB : B ≤ B') : JM2 X τ j f B' := ⟨h.bd, h.m.trans hB⟩

theorem congr (h : JM2 X τ j f B) (hX : Slab X) (hg : ∃ c, Bd g c)
    (e : ∀ M, PseudoUnitary M → g M = f M) : JM2 X τ j g B := by
  refine ⟨hg, le_trans (le_of_eq ?_) h.m⟩
  exact EV_congr hX (fun M hM => by rw [e M hM]) τ j

theorem add (hX : Slab X) (h : JM2 X τ j f B) (h' : JM2 X τ j g B') :
    JM2 X τ j (fun M => f M + g M) (2 * (B + B')) := by
  obtain ⟨c, hc⟩ := h.bd
  obtain ⟨c', hc'⟩ := h'.bd
  refine ⟨⟨_, hc.add hc'⟩, ?_⟩
  have b1 := hc.jm_normsq.const_mul 2
  have b2 := hc'.jm_normsq.const_mul 2
  have h2 := EV_mono (hc.add hc').jm_normsq (b1.add b2) hX
    (fun M _ => jm_add_sq_le (f M) (g M)) τ j
  rw [EV_add b1 b2 hX, EV_const_mul, EV_const_mul] at h2
  linarith [h.m, h'.m]

theorem mul_left (hX : Slab X) (h : JM2 X τ j f B) {c : ℝ} (hg : Bd g c) :
    JM2 X τ j (fun M => g M * f M) (c ^ 2 * B) := by
  obtain ⟨c', hc'⟩ := h.bd
  refine ⟨⟨_, hg.mul hc'⟩, ?_⟩
  have h2 := EV_mono (hg.mul hc').jm_normsq (hc'.jm_normsq.const_mul (c ^ 2)) hX
    (fun M hM => ?_) τ j
  · rw [EV_const_mul] at h2
    exact h2.trans (mul_le_mul_of_nonneg_left h.m (sq_nonneg c))
  · rw [norm_mul, mul_pow]
    exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg _) (hg.bd M hM) 2)
      (sq_nonneg _)

theorem const_mul (hX : Slab X) (a : ℂ) (h : JM2 X τ j f B) :
    JM2 X τ j (fun M => a * f M) (‖a‖ ^ 2 * B) := h.mul_left hX (Bd.const a)

theorem unit_mul (hX : Slab X) (h : JM2 X τ j f B) {a : ℂ} (ha : ‖a‖ ≤ 1) :
    JM2 X τ j (fun M => a * f M) B :=
  (h.const_mul hX a).mono (mul_le_of_le_one_left (h.nonneg hX) (pow_le_one₀ (norm_nonneg _) ha))

theorem of_bd (hX : Slab X) {c : ℝ} (h : Bd f c) : JM2 X τ j f (c ^ 2) := by
  refine ⟨⟨c, h⟩, (Real.le_norm_self _).trans (EV_norm_le hX (fun M hM => ?_) τ j)⟩
  exact h.jm_normsq.bd M hM

theorem splitQ_sum {α : Type*} (hX : Slab X) (hB : 0 ≤ B) {l : List (Option α)}
    {φ : TransferMatrix N → List (Option α) → List (Option α) → ℂ}
    (h : ∀ a b, l = a ++ none :: b → JM2 X τ j (fun M => φ M a b) B) :
    JM2 X τ j (fun M => splitQ (φ M) l) (4 ^ cnt l * B) := by
  induction l generalizing φ with
  | nil =>
      have h0 := of_bd (X := X) (τ := τ) (j := j) hX (Bd.const (0 : ℂ))
      refine h0.mono ?_
      simpa using hB
  | cons a l ih =>
      cases a with
      | none =>
          have h1 := h [] l rfl
          have h2 := ih (φ := fun M a b => φ M (none :: a) b)
            fun a b hab => h (none :: a) b (by rw [hab]; rfl)
          refine (h1.add hX h2).mono ?_
          simp only [cnt_none, pow_succ]
          have : (1 : ℝ) ≤ 4 ^ cnt l := one_le_pow₀ (by norm_num)
          nlinarith
      | some d =>
          exact ih (φ := fun M a b => φ M (some d :: a) b)
            fun a b hab => h (some d :: a) b (by rw [hab]; rfl)

end JM2

/-! ### Traces of words with one swap -/

/-- Trace of a word with the swap of the two halves in front. -/
noncomputable def jtw (Q : TransferMatrix N) (l : List (Option (Chan N → ℂ))) : ℂ :=
  trace (swapM N * Wd Q l)

theorem jm_norm_swapM_le (N : ℕ) : ‖swapM N‖ ≤ 1 := by
  have h := l2_opNorm_conjTranspose_mul_self (swapM N)
  rw [flow_swap_herm, flow_swap_sq] at h
  have h1 := norm_one_le (N := N)
  rw [h] at h1
  nlinarith [norm_nonneg (swapM N)]

theorem jtw_norm_le {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) {l : List (Option (Chan N → ℂ))}
    (hl : Nz l) : ‖jtw Q l‖ ≤ 2 * N := by
  refine (norm_trace_le _).trans ?_
  have := mul_bd (jm_norm_swapM_le N) (norm_Wd_le hQ hl)
  have hN : (0 : ℝ) ≤ 2 * N := by positivity
  nlinarith

theorem jm_continuous_Wd (l : List (Option (Chan N → ℂ))) :
    Continuous fun M : TransferMatrix N => Wd (Qm M) l := by
  induction l with
  | nil => simpa using continuous_const
  | cons a l ih =>
      cases a with
      | none => simp only [Wd_none]; exact continuous_Qm.mul ih
      | some d => simp only [Wd_some]; exact continuous_const.mul ih

theorem Bd_jtw {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    Bd (fun M => jtw (Qm M) l) (2 * N) :=
  ⟨(continuous_const.mul (jm_continuous_Wd l)).matrix_trace,
    fun M _ => jtw_norm_le (norm_Qm_le M) hl⟩

/-- For `Q = 0` every word is diagonal, so its trace with one swap vanishes. -/
theorem jtw_zero (l : List (Option (Chan N → ℂ))) : jtw (0 : TransferMatrix N) l = 0 := by
  have h : ∃ d : Chan N → ℂ, Wd (0 : TransferMatrix N) l = diagonal d := by
    induction l with
    | nil => exact ⟨1, by simp⟩
    | cons a l ih =>
        obtain ⟨d, hd⟩ := ih
        cases a with
        | none => exact ⟨0, by simp⟩
        | some e => exact ⟨fun i => e i * d i, by rw [Wd_some, hd, diagonal_mul_diagonal]⟩
  obtain ⟨d, hd⟩ := h
  unfold jtw
  rw [hd, trace_cyc, trace_diag_mul]
  refine Finset.sum_eq_zero fun i _ => ?_
  rcases i with i | i <;> simp [swapM]

/-! ### One slab -/

/-- One step inequality for the second moment of a complex observable. -/
theorem jm_step (hX : Slab X) {F : TransferMatrix N → ℂ} {F1 F2 : TransferMatrix N → Noise N → ℂ}
    {c : ℝ} {p : ℕ} (h : IsObs X F F1 F2 c p) {G : TransferMatrix N → ℝ} {g : ℝ} (hG : Bd G g)
    (hΓ : ∀ M, PseudoUnitary M → ∑ k, ‖F1 M (ek k)‖ ^ 2 ≤ G M) (hτ : τ ∈ Set.Icc (0 : ℝ) 1)
    (j : ℕ) :
    EV X τ (j + 1) (fun M => ‖F M‖ ^ 2)
      ≤ (1 + τ ^ 2) * EV X τ j (fun M => ‖F M‖ ^ 2)
        + τ ^ 2 * (EV X τ j (fun M => ‖gen F2 M‖ ^ 2) + EV X τ j G)
        + τ ^ 3 * (10 * (c * c) * mom X (p + p)) := by
  have hc := h.map Complex.conjAe.toLinearMap (C := 1) le_rfl fun a => by simp
  have O := ((h.mul hc).map Complex.reLm (C := 1) le_rfl fun a => by
    rw [one_mul]; exact Complex.abs_re_le_norm a).congr (F' := fun M => ‖F M‖ ^ 2)
    (F1' := fun M ξ => 2 * (F1 M ξ * (starRingEnd ℂ) (F M)).re)
    (F2' := fun M ξ => 2 * (F2 M ξ * (starRingEnd ℂ) (F M)).re + ‖F1 M ξ‖ ^ 2)
    (fun M => by
      rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply]; simp)
    (fun M ξ => by simp; ring)
    (fun M ξ => by
      rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply]; simp; ring)
  have S := EV_step O hX hτ j
  rw [smul_eq_mul, Real.norm_eq_abs] at S
  have S1 := (abs_le.mp S).2
  have b1 := (h.bdd hX).jm_normsq
  have b2 := h.gen_bdd.jm_normsq
  have T := EV_mono O.gen_bdd ((b1.add b2).add hG) hX (fun M hM => ?_) τ j
  · rw [EV_add (b1.add b2) hG hX, EV_add b1 b2 hX] at T
    have T1 := mul_le_mul_of_nonneg_left T (sq_nonneg τ)
    simp only [one_mul] at S1
    linarith
  · have e : gen (fun M ξ => 2 * (F2 M ξ * (starRingEnd ℂ) (F M)).re + ‖F1 M ξ‖ ^ 2) M
        = 2 * (gen F2 M * (starRingEnd ℂ) (F M)).re + ∑ k, ‖F1 M (ek k)‖ ^ 2 := by
      simp only [gen, Finset.sum_add_distrib, Finset.sum_mul, Complex.re_sum, Finset.mul_sum]
    rw [e]
    have h1 : (gen F2 M * (starRingEnd ℂ) (F M)).re ≤ ‖gen F2 M‖ * ‖F M‖ := by
      refine (Complex.re_le_norm _).trans (le_of_eq ?_)
      rw [norm_mul, RCLike.norm_conj]
    nlinarith [hΓ M hM, sq_nonneg (‖gen F2 M‖ - ‖F M‖)]

/-! ### The generator -/

theorem jm_trace_splitQ (f : List (Option (Chan N → ℂ)) → List (Option (Chan N → ℂ)) →
    TransferMatrix N) (l) : trace (splitQ f l) = splitQ (fun a b => trace (f a b)) l :=
  map_splitQ (traceAddMonoidHom (Chan N) ℂ) f l

/-- Generator on the trace of a word with one swap. -/
noncomputable def jmGen (X : Noise N → TransferMatrix N) (Q : TransferMatrix N)
    (l : List (Option (Chan N → ℂ))) : ℂ :=
  ∑ k, trace (swapM N * Wd2 Q (Vf Q (X (ek k))) (V2f Q (X (ek k))) l)

theorem jm_trace_Wd2 (Q V V2 : TransferMatrix N) (l) :
    trace (swapM N * Wd2 Q V V2 l)
      = splitQ (fun a b => trace (V2 * (Wd Q b * swapM N * Wd Q a))) l
        + splitQ (fun a b => splitQ (fun a' b' =>
          trace (V * Wd Q a' * V * (Wd Q b' * swapM N * Wd Q a))) b) l := by
  rw [Wd2_eq, Matrix.mul_add, trace_add, mul_splitQ, mul_splitQ, jm_trace_splitQ, jm_trace_splitQ]
  congr 1
  · refine splitQ_congr fun a b _ => ?_
    rw [show swapM N * (Wd Q a * V2 * Wd Q b) = (swapM N * Wd Q a) * (V2 * Wd Q b) by
      simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]
  · refine splitQ_congr fun a b _ => ?_
    rw [mul_splitQ, jm_trace_splitQ]
    refine splitQ_congr fun a' b' _ => ?_
    rw [show swapM N * (Wd Q a * V * Wd Q a' * V * Wd Q b')
      = (swapM N * Wd Q a) * (V * Wd Q a' * V * Wd Q b') by
      simp only [Matrix.mul_assoc], trace_cyc]
    simp only [Matrix.mul_assoc]

/-- The generator on the trace of a word with one swap: leading parts and errors. -/
theorem jm_gen_eq {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hN : N ≠ 0) {Q : TransferMatrix N}
    (hQ : AdmQ Q) (l) :
    jmGen X Q l = splitQ (fun a b => -(wbar w : ℂ) * (jtw Q (a ++ none :: some (dW w) :: b)
          + jtw Q (a ++ some (dW w) :: none :: b))
          + (1 / (8 * N) : ℂ) * singleE r w Q (Wd Q b * swapM N * Wd Q a)) l
      + splitQ (fun a b => splitQ (fun a' b' => (1 / (4 * N) : ℂ) *
          (-(pairL w Q (Wd Q a') (Wd Q b' * swapM N * Wd Q a))
            + pairE r w Q (Wd Q a') (Wd Q b' * swapM N * Wd Q a))) b) l := by
  unfold jmGen
  simp only [jm_trace_Wd2]
  rw [Finset.sum_add_distrib, splitQ_sum, splitQ_sum]
  congr 1
  · refine splitQ_congr fun a b _ => ?_
    rw [single_sum h hN hQ]
    congr 2
    unfold jtw
    simp only [Wd_append, Wd_none, Wd_some]
    rw [show (Q * diagonal (dW w) + diagonal (dW w) * Q) * (Wd Q b * swapM N * Wd Q a)
      = ((Q * diagonal (dW w) + diagonal (dW w) * Q) * Wd Q b) * (swapM N * Wd Q a) by
      simp only [Matrix.mul_assoc], trace_cyc, ← trace_add]
    congr 1
    simp only [Matrix.add_mul, Matrix.mul_add, Matrix.mul_assoc]
  · refine splitQ_congr fun a b _ => ?_
    rw [splitQ_sum]
    exact splitQ_congr fun a' b' _ => pair_sum h _ _ _

/-- Traces of words with one swap in the leading pair part. -/
theorem jm_trace_Om (Q : TransferMatrix N) (e₁ e₂ : ℂ) (d : Chan N → ℂ) (a b) :
    trace ((1 + e₁ • Q) * diagonal d * (1 + e₂ • Q) * (Wd Q b * swapM N * Wd Q a))
      = Om (fun y => jtw Q (a ++ y)) e₁ e₂ d b := by
  rw [show (1 + e₁ • Q) * diagonal d * (1 + e₂ • Q) * (Wd Q b * swapM N * Wd Q a)
    = ((1 + e₁ • Q) * diagonal d * (1 + e₂ • Q) * Wd Q b) * (swapM N * Wd Q a) by
    simp only [Matrix.mul_assoc], trace_cyc]
  unfold Om jtw
  simp only [Wd_some, Wd_none, Wd_append, Matrix.add_mul, Matrix.mul_add, Matrix.one_mul,
    Matrix.mul_one, trace_add, Matrix.smul_mul, Matrix.mul_smul, trace_smul, smul_eq_mul,
    Matrix.mul_assoc]
  ring

theorem jm_pairL (w : Fin N → ℝ) (Q : TransferMatrix N) (a a' b) :
    pairL w Q (Wd Q a') (Wd Q b * swapM N * Wd Q a)
      = Om (tw Q) (-1) 1 (dS w) a' * Om (fun y => jtw Q (a ++ y)) (-1) 1 (dS w) b
        + -1 * (Om (tw Q) 1 1 (dW w) a' * Om (fun y => jtw Q (a ++ y)) (-1) (-1) (dW w) b)
        + -1 * (Om (tw Q) (-1) (-1) (dW w) a' * Om (fun y => jtw Q (a ++ y)) 1 1 (dW w) b)
        + Om (tw Q) 1 (-1) (dS w) a' * Om (fun y => jtw Q (a ++ y)) 1 (-1) (dS w) b := by
  have h1 : (1 : TransferMatrix N) - Q = 1 + (-1 : ℂ) • Q := by
    rw [neg_one_smul, sub_eq_add_neg]
  have h2 : (1 : TransferMatrix N) + Q = 1 + (1 : ℂ) • Q := by rw [one_smul]
  unfold pairL
  rw [h1, h2]
  simp only [trace_Om, jm_trace_Om]
  ring

/-! ### Continuity of the error terms -/

section continuity
variable {α : Type*} [TopologicalSpace α]

theorem jm_continuous_EB (r : ℝ) (w : Fin N → ℝ) {A B : α → TransferMatrix N} (hA : Continuous A)
    (hB : Continuous B) : Continuous fun x => EB r w (A x) (B x) := by
  have eA : ∀ i j, Continuous fun x => A x i j := fun i j => hA.matrix_elem i j
  have eB : ∀ i j, Continuous fun x => B x i j := fun i j => hB.matrix_elem i j
  have t : Continuous fun x => trace (diagonal (dS w) * A x * diagonal (dS w) * B x) :=
    (((continuous_const.mul hA).mul continuous_const).mul hB).matrix_trace
  have d : ∀ e f g h : Chan N → Chan N, Continuous fun x =>
      ∑ i, (ww w i : ℂ) ^ 2 * A x (e i) (f i) * B x (g i) (h i) := fun e f g h =>
    continuous_finsetSum _ fun i _ => (continuous_const.mul (eA _ _)).mul (eB _ _)
  have dd : Continuous fun x =>
      ∑ i, ∑ j, (ww w i : ℂ) * ww w j * A x j i.swap * B x j.swap i :=
    continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ =>
      (continuous_const.mul (eA _ _)).mul (eB _ _)
  unfold EB
  exact (t.neg.add (d id id id id)).add (continuous_const.mul
    ((dd.sub (d id Sum.swap Sum.swap id)).sub (d Sum.swap Sum.swap id id)))

theorem jm_continuous_singleE (r : ℝ) (w : Fin N → ℝ) {Q Z : α → TransferMatrix N}
    (hQ : Continuous Q) (hZ : Continuous Z) : Continuous fun x => singleE r w (Q x) (Z x) := by
  have p : Continuous fun x => 1 - Q x := continuous_const.sub hQ
  have p' : Continuous fun x => 1 + Q x := continuous_const.add hQ
  have f : Continuous fun _ : α => fluxForm N := continuous_const
  have e1 := jm_continuous_EB r w p ((p'.mul hZ).mul p)
  have e2 := jm_continuous_EB r w p' ((p'.mul hZ).mul p)
  have e3 := jm_continuous_EB r w (p'.mul f) (((f.mul p).mul hZ).mul p)
  have e4 := jm_continuous_EB r w (f.mul p) (((p'.mul hZ).mul p').mul f)
  have e5 := jm_continuous_EB r w p' ((((f.mul p).mul hZ).mul p').mul f)
  have e6 := jm_continuous_EB r w p ((((f.mul p).mul hZ).mul p').mul f)
  unfold singleE
  exact ((((e1.sub e2).sub (continuous_const.mul e3)).add (continuous_const.mul e4)).add e5).sub e6

theorem jm_continuous_pairE (r : ℝ) (w : Fin N → ℝ) {Q Y Z : α → TransferMatrix N}
    (hQ : Continuous Q) (hY : Continuous Y) (hZ : Continuous Z) :
    Continuous fun x => pairE r w (Q x) (Y x) (Z x) := by
  have p : Continuous fun x => 1 - Q x := continuous_const.sub hQ
  have p' : Continuous fun x => 1 + Q x := continuous_const.add hQ
  have f : Continuous fun _ : α => fluxForm N := continuous_const
  have e1 := jm_continuous_EB r w ((p'.mul hY).mul p) ((p'.mul hZ).mul p)
  have e2 := jm_continuous_EB r w (((p'.mul hY).mul p').mul f) (((f.mul p).mul hZ).mul p)
  have e3 := jm_continuous_EB r w (((f.mul p).mul hY).mul p) (((p'.mul hZ).mul p').mul f)
  have e4 := jm_continuous_EB r w ((((f.mul p).mul hY).mul p').mul f)
    ((((f.mul p).mul hZ).mul p').mul f)
  unfold pairE
  exact ((e1.sub e2).sub e3).add e4

end continuity

/-! ### Second moment of the generator -/

/-- Hypothesis: all normalised words with at most `m` letters `Q` and one swap have second moment
at most `b`. -/
def JMWords (X : Noise N → TransferMatrix N) (τ : ℝ) (j m : ℕ) (b : ℝ) : Prop :=
  ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m →
    EV X τ j (fun M => ‖jtw (Qm M) l‖ ^ 2) ≤ b

theorem JMWords.jm2 {m : ℕ} {b : ℝ} (H : JMWords X τ j m b) {l : List (Option (Chan N → ℂ))}
    (hl : Nz l) (hc : cnt l ≤ m) : JM2 X τ j (fun M => jtw (Qm M) l) b :=
  ⟨⟨_, Bd_jtw hl⟩, H l hl hc⟩

theorem jm_Om (hX : Slab X) {m : ℕ} {b : ℝ} (H : JMWords X τ j m b) {d : Chan N → ℂ}
    (hd : ‖d‖ ≤ 1) {e₁ e₂ : ℂ} (h1 : ‖e₁‖ ≤ 1) (h2 : ‖e₂‖ ≤ 1) {a y : List (Option (Chan N → ℂ))}
    (ha : Nz a) (hy : Nz y) (hc : cnt a + cnt y + 2 ≤ m) :
    JM2 X τ j (fun M => Om (fun y => jtw (Qm M) (a ++ y)) e₁ e₂ d y) (22 * b) := by
  have a1 := H.jm2 (l := a ++ some d :: y) (ha.append (hy.cons_some hd)) (by simp; omega)
  have a2 := (H.jm2 (l := a ++ some d :: none :: y) (ha.append (hy.cons_none.cons_some hd))
    (by simp; omega)).unit_mul hX h2
  have a3 := (H.jm2 (l := a ++ none :: some d :: y) (ha.append (hy.cons_some hd).cons_none)
    (by simp; omega)).unit_mul hX h1
  have a4 := (H.jm2 (l := a ++ none :: some d :: none :: y)
    (ha.append (hy.cons_none.cons_some hd).cons_none) (by simp; omega)).unit_mul hX
    (a := e₁ * e₂) (jm_norm_mul_le_one h1 h2)
  exact (((a1.add hX a2).add hX a3).add hX a4).mono (le_of_eq (by ring))

theorem jm_Bd_Om {d : Chan N → ℂ} (hd : ‖d‖ ≤ 1) {e₁ e₂ : ℂ} (h1 : ‖e₁‖ ≤ 1) (h2 : ‖e₂‖ ≤ 1)
    {y : List (Option (Chan N → ℂ))} (hy : Nz y) :
    Bd (fun M => Om (tw (Qm M)) e₁ e₂ d y) (8 * N) := by
  have hN : (0 : ℝ) ≤ 2 * N := by positivity
  have a1 := Bd_tw (hy.cons_some hd)
  have a2 := ((Bd_tw (hy.cons_none.cons_some hd)).const_mul e₂).mono (c' := 2 * N)
    (mul_le_of_le_one_left hN h2)
  have a3 := ((Bd_tw (hy.cons_some hd).cons_none).const_mul e₁).mono (c' := 2 * N)
    (mul_le_of_le_one_left hN h1)
  have a4 := ((Bd_tw (hy.cons_none.cons_some hd).cons_none).const_mul (e₁ * e₂)).mono
    (c' := 2 * N) (mul_le_of_le_one_left hN (jm_norm_mul_le_one h1 h2))
  exact (((a1.add a2).add a3).add a4).mono (le_of_eq (by ring))

theorem jm_pair_main (hX : Slab X) (hN : N ≠ 0) {m : ℕ} {b : ℝ} (H : JMWords X τ j m b)
    {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    {a a' y : List (Option (Chan N → ℂ))} (ha : Nz a) (ha' : Nz a') (hy : Nz y)
    (hc : cnt a + cnt y + 2 ≤ m) :
    JM2 X τ j (fun M => (-(1 / (4 * N)) : ℂ) *
      pairL w (Qm M) (Wd (Qm M) a') (Wd (Qm M) y * swapM N * Wd (Qm M) a)) (1936 * b) := by
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  have hS := dS_norm_le h0 h1
  have hW := dW_norm_le h0 h1
  have n1 : ‖(1 : ℂ)‖ ≤ 1 := by simp
  have n2 : ‖(-1 : ℂ)‖ ≤ 1 := by simp
  have p1 := (jm_Om hX H hS n2 n1 ha hy hc).mul_left hX (jm_Bd_Om hS n2 n1 ha')
  have p2 := ((jm_Om hX H hW n2 n2 ha hy hc).mul_left hX (jm_Bd_Om hW n1 n1 ha')).unit_mul hX n2
  have p3 := ((jm_Om hX H hW n1 n1 ha hy hc).mul_left hX (jm_Bd_Om hW n2 n2 ha')).unit_mul hX n2
  have p4 := (jm_Om hX H hS n1 n2 ha hy hc).mul_left hX (jm_Bd_Om hS n1 n2 ha')
  have T := (((p1.add hX p2).add hX p3).add hX p4).const_mul hX (-(1 / (4 * N)) : ℂ)
  simp only [jm_pairL]
  refine T.mono (le_of_eq ?_)
  have e : ‖(-(1 / (4 * N)) : ℂ)‖ = 1 / (4 * N) := by simp
  rw [e]
  field_simp
  ring

theorem jm_norm_BJA {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) {a b : List (Option (Chan N → ℂ))}
    (ha : Nz a) (hb : Nz b) : ‖Wd Q b * swapM N * Wd Q a‖ ≤ 1 := by
  have := mul_bd (mul_bd (norm_Wd_le hQ hb) (jm_norm_swapM_le N)) (norm_Wd_le hQ ha)
  linarith

theorem jm_continuous_BJA (a b : List (Option (Chan N → ℂ))) :
    Continuous fun M : TransferMatrix N => Wd (Qm M) b * swapM N * Wd (Qm M) a :=
  ((jm_continuous_Wd b).mul continuous_const).mul (jm_continuous_Wd a)

theorem jm_single_err {r : ℝ} (hr : r = 0 ∨ r = 1) (hN : N ≠ 0) {w : Fin N → ℝ}
    (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) {a b : List (Option (Chan N → ℂ))} (ha : Nz a)
    (hb : Nz b) :
    Bd (fun M => (1 / (8 * N) : ℂ) *
      singleE r w (Qm M) (Wd (Qm M) b * swapM N * Wd (Qm M) a)) 80 := by
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  refine ⟨continuous_const.mul (jm_continuous_singleE r w continuous_Qm (jm_continuous_BJA a b)),
    fun M hM => ?_⟩
  have := singleE_norm_le hr h0 h1 (admQ_Qm hM) (jm_norm_BJA (norm_Qm_le M) ha hb)
  have e : ‖(1 / (8 * N) : ℂ)‖ = 1 / (8 * N) := by simp
  rw [norm_mul, e, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  linarith

theorem jm_pair_err {r : ℝ} (hr : r = 0 ∨ r = 1) (hN : N ≠ 0) {w : Fin N → ℝ}
    (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) {a a' b : List (Option (Chan N → ℂ))} (ha : Nz a)
    (ha' : Nz a') (hb : Nz b) :
    Bd (fun M => (1 / (4 * N) : ℂ) *
      pairE r w (Qm M) (Wd (Qm M) a') (Wd (Qm M) b * swapM N * Wd (Qm M) a)) 160 := by
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  refine ⟨continuous_const.mul (jm_continuous_pairE r w continuous_Qm (jm_continuous_Wd a')
    (jm_continuous_BJA a b)), fun M hM => ?_⟩
  have := pairE_norm_le hr h0 h1 (admQ_Qm hM) (norm_Wd_le (norm_Qm_le M) ha')
    (jm_norm_BJA (norm_Qm_le M) ha hb)
  have e : ‖(1 / (4 * N) : ℂ)‖ = 1 / (4 * N) := by simp
  rw [norm_mul, e, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  linarith

/-- Constant in the bound for the generator on words with one swap. -/
noncomputable def jmCst (m : ℕ) : ℝ := 2 * (4 ^ m * 12800 + 4 ^ m * (4 ^ m * 51200))

theorem jmCst_nonneg (m : ℕ) : 0 ≤ jmCst m := by unfold jmCst; positivity

/-- Second moment of the generator on words with one swap in terms of the second moments of such
words. -/
theorem jm_gen_bound {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) (hN : N ≠ 0) {m : ℕ} {b : ℝ} (hb : 0 ≤ b) (H : JMWords X τ j m b)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) (hc : cnt l ≤ m) :
    JM2 X τ j (fun M => jmGen X (Qm M) l) (jmCst m * (b + 1)) := by
  have hX := h.slab
  have hS := dS_norm_le h0 h1
  have hW := dW_norm_le h0 h1
  obtain ⟨wb0, wb1⟩ := wbar_bounds h0 h1
  have nwb : ‖(-(wbar w : ℂ))‖ ≤ 1 := by
    rw [norm_neg, Complex.norm_real, Real.norm_of_nonneg wb0]; exact wb1
  have cm : (4 : ℝ) ^ cnt l ≤ 4 ^ m := pow_le_pow_right₀ (by norm_num) hc
  have S : JM2 X τ j (fun M => splitQ (fun a b => -(wbar w : ℂ) *
      (jtw (Qm M) (a ++ none :: some (dW w) :: b) + jtw (Qm M) (a ++ some (dW w) :: none :: b))
        + (1 / (8 * N) : ℂ) * singleE r w (Qm M) (Wd (Qm M) b * swapM N * Wd (Qm M) a)) l)
      (4 ^ m * (12800 * (b + 1))) := by
    refine (JM2.splitQ_sum hX (B := 12800 * (b + 1)) (by positivity)
      (φ := fun M a b => -(wbar w : ℂ) *
      (jtw (Qm M) (a ++ none :: some (dW w) :: b) + jtw (Qm M) (a ++ some (dW w) :: none :: b))
        + (1 / (8 * N) : ℂ) * singleE r w (Qm M) (Wd (Qm M) b * swapM N * Wd (Qm M) a))
      fun a b' hab => ?_).mono (by gcongr)
    rw [hab] at hl hc
    have ha := hl.left
    have hb' := hl.right.tail
    have q1 := H.jm2 (l := a ++ none :: some (dW w) :: b')
      (ha.append (hb'.cons_some hW).cons_none) (by simpa using hc)
    have q2 := H.jm2 (l := a ++ some (dW w) :: none :: b')
      (ha.append (hb'.cons_none.cons_some hW)) (by simpa using hc)
    refine (((q1.add hX q2).unit_mul hX nwb).add hX
      (JM2.of_bd hX (jm_single_err h.r01 hN h0 h1 ha hb'))).mono ?_
    linarith
  have P : JM2 X τ j (fun M => splitQ (fun a b => splitQ (fun a' b' => (1 / (4 * N) : ℂ) *
          (-(pairL w (Qm M) (Wd (Qm M) a') (Wd (Qm M) b' * swapM N * Wd (Qm M) a))
            + pairE r w (Qm M) (Wd (Qm M) a') (Wd (Qm M) b' * swapM N * Wd (Qm M) a))) b) l)
      (4 ^ m * (4 ^ m * (51200 * (b + 1)))) := by
    refine (JM2.splitQ_sum hX (B := 4 ^ m * (51200 * (b + 1))) (by positivity)
      (φ := fun M a b => splitQ (fun a' b' => (1 / (4 * N) : ℂ) *
          (-(pairL w (Qm M) (Wd (Qm M) a') (Wd (Qm M) b' * swapM N * Wd (Qm M) a))
            + pairE r w (Qm M) (Wd (Qm M) a') (Wd (Qm M) b' * swapM N * Wd (Qm M) a))) b)
      fun a b₁ hab => ?_).mono (by gcongr)
    rw [hab] at hl hc
    have ha := hl.left
    have hb1 := hl.right.tail
    have hcb : cnt b₁ ≤ m := by simp at hc; omega
    refine (JM2.splitQ_sum hX (B := 51200 * (b + 1)) (by positivity)
      (φ := fun M a' b' => (1 / (4 * N) : ℂ) *
          (-(pairL w (Qm M) (Wd (Qm M) a') (Wd (Qm M) b' * swapM N * Wd (Qm M) a))
            + pairE r w (Qm M) (Wd (Qm M) a') (Wd (Qm M) b' * swapM N * Wd (Qm M) a)))
      fun a' b' hab' => ?_).mono (by gcongr; norm_num)
    rw [hab'] at hb1 hc
    have T := (jm_pair_main hX hN H h0 h1 ha hb1.left hb1.right.tail (by simp at hc; omega)).add hX
      (JM2.of_bd hX (jm_pair_err h.r01 hN h0 h1 ha hb1.left hb1.right.tail))
    have e : ∀ x y z : ℂ, z * (-x + y) = -z * x + z * y := fun x y z => by ring
    simp only [e]
    refine T.mono ?_
    linarith
  refine ((S.add hX P).congr hX ⟨_, (isObs_KW hX hN _ (jm_norm_swapM_le N) hl).gen_bdd⟩
    fun M hM => jm_gen_eq h hN (admQ_Qm hM) l).mono (le_of_eq ?_)
  unfold jmCst; ring

/-! ### First variation -/

/-- Gradient of the trace of a word with one swap. -/
noncomputable def jmGrad (Q : TransferMatrix N) (l : List (Option (Chan N → ℂ))) :
    TransferMatrix N :=
  splitQ (fun a b => Wd Q b * swapM N * Wd Q a) l

theorem jm_trace_Wd1 (Q V : TransferMatrix N) (l) :
    trace (swapM N * Wd1 Q V l) = trace (V * jmGrad Q l) := by
  rw [Wd1_eq, jmGrad, mul_splitQ, mul_splitQ, jm_trace_splitQ, jm_trace_splitQ]
  refine splitQ_congr fun a b _ => ?_
  rw [show swapM N * (Wd Q a * V * Wd Q b) = (swapM N * Wd Q a) * (V * Wd Q b) by
    simp only [Matrix.mul_assoc], trace_cyc]
  simp only [Matrix.mul_assoc]

theorem jm_grad_norm_le {Q : TransferMatrix N} (hQ : ‖Q‖ ≤ 1) {l : List (Option (Chan N → ℂ))}
    (hl : Nz l) : ‖jmGrad Q l‖ ≤ cnt l := by
  refine (norm_splitQ_le (C := 1) fun a b hab => ?_).trans (by simp)
  rw [hab] at hl
  exact jm_norm_BJA hQ hl.left hl.right.tail

/-- The commutator with a diagonal matrix acts on a word with one swap as a boundary term. -/
theorem jm_trace_comm (Q : TransferMatrix N) (s : Chan N → ℂ) (l) :
    trace ((diagonal s * Q - Q * diagonal s) * jmGrad Q l)
      = jtw Q (some s :: l) - jtw Q (l ++ [some s]) := by
  rw [← jm_trace_Wd1, Wd1_comm]
  unfold jtw
  rw [Matrix.mul_sub, trace_sub, Wd_some, Wd_append, Wd_some, Wd_nil, Matrix.mul_one]

theorem jm_dS_herm (w : Fin N → ℝ) : (diagonal (dS w) : TransferMatrix N)ᴴ = diagonal (dS w) := by
  rw [diagonal_conjTranspose]
  congr 1; funext i
  simp [dS]

theorem jm_trace_comm_adj {Q : TransferMatrix N} (hQ : Qᴴ = Q) (w : Fin N → ℝ)
    (G : TransferMatrix N) :
    ‖trace ((diagonal (dS w) * Q - Q * diagonal (dS w)) * Gᴴ)‖
      = ‖trace ((diagonal (dS w) * Q - Q * diagonal (dS w)) * G)‖ := by
  have e : trace ((diagonal (dS w) * Q - Q * diagonal (dS w)) * Gᴴ)
      = -star (trace ((diagonal (dS w) * Q - Q * diagonal (dS w)) * G)) := by
    rw [← trace_conjTranspose, conjTranspose_mul, conjTranspose_sub, conjTranspose_mul,
      conjTranspose_mul, jm_dS_herm, hQ, trace_cyc, ← trace_neg, ← Matrix.mul_neg, neg_sub]
  rw [e, norm_neg, norm_star]

/-- Bound for the sum of squares of the first variation of the trace of a word with one swap. -/
theorem jm_gamma {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X)
    (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) (hN : N ≠ 0) {Q : TransferMatrix N} (hQ : AdmQ Q)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    ∑ k, ‖trace (swapM N * Wd1 Q (Vf Q (X (ek k))) l)‖ ^ 2
      ≤ 160 * (cnt l : ℝ) ^ 2 + ‖jtw Q (some (dS w) :: l) - jtw Q (l ++ [some (dS w)])‖ ^ 2 := by
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  have hN1 : (1 : ℝ) ≤ N := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hN
  have hG := jm_grad_norm_le hQ.norm_le hl
  have hG' : ‖(jmGrad Q l)ᴴ‖ ≤ cnt l := by rwa [Matrix.l2_opNorm_conjTranspose]
  have e : ∑ k, trace (Vf Q (X (ek k)) * jmGrad Q l) * trace (Vf Q (X (ek k)) * (jmGrad Q l)ᴴ)
      = ((∑ k, ‖trace (Vf Q (X (ek k)) * jmGrad Q l)‖ ^ 2 : ℝ) : ℂ) := by
    push_cast
    refine Finset.sum_congr rfl fun k _ => ?_
    have : trace (Vf Q (X (ek k)) * (jmGrad Q l)ᴴ)
        = star (trace (Vf Q (X (ek k)) * jmGrad Q l)) := by
      rw [← trace_conjTranspose, conjTranspose_mul, Vf_herm hQ.herm, trace_cyc]
    rw [this, Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq]; push_cast; rfl
  have key := gamma_sum h Q (jmGrad Q l) (jmGrad Q l)ᴴ
  rw [e] at key
  have key2 := congrArg norm key
  rw [Complex.norm_real, Real.norm_of_nonneg (by positivity), norm_mul] at key2
  have gA := Gd_norm_le hQ hG
  have gB := Gd_norm_le hQ hG'
  have s1 := trace_SASB_le h0 h1 (Gd Q (jmGrad Q l)) (Gd Q (jmGrad Q l)ᴴ)
  have s2 := ED_norm_le h.r01 h0 h1 (Gd Q (jmGrad Q l)) (Gd Q (jmGrad Q l)ᴴ)
  rw [trace_dS_Gd, trace_dS_Gd, jm_trace_comm_adj hQ.herm, jm_trace_comm, ← sq] at s2
  have s3 := norm_add_le (-trace (diagonal (dS w) * Gd Q (jmGrad Q l) * diagonal (dS w)
    * Gd Q (jmGrad Q l)ᴴ)) (ED r w (Gd Q (jmGrad Q l)) (Gd Q (jmGrad Q l)ᴴ))
  rw [norm_neg] at s3
  have s4 : ‖Gd Q (jmGrad Q l)‖ * ‖Gd Q (jmGrad Q l)ᴴ‖ ≤ (4 * cnt l) * (4 * cnt l) :=
    mul_le_mul gA gB (norm_nonneg _) ((norm_nonneg _).trans gA)
  simp only [jm_trace_Wd1]
  rw [key2]
  have e' : ‖(1 / N : ℂ)‖ = 1 / N := by simp
  rw [e', one_div, inv_mul_le_iff₀ hN']
  have s5 := sq_nonneg ‖jtw Q (some (dS w) :: l) - jtw Q (l ++ [some (dS w)])‖
  nlinarith

/-! ### Discrete Gronwall argument -/

/-- Growth rate in the Gronwall bound. -/
noncomputable def jmRate (m : ℕ) : ℝ := 1 + jmCst m + 4

/-- Source in the Gronwall bound. -/
noncomputable def jmSrc (m : ℕ) : ℝ := jmCst m + 160 * (m : ℝ) ^ 2

theorem jmRate_nonneg (m : ℕ) : 0 ≤ jmRate m := by
  have := jmCst_nonneg m; unfold jmRate; positivity

theorem jmSrc_nonneg (m : ℕ) : 0 ≤ jmSrc m := by
  have := jmCst_nonneg m; unfold jmSrc; positivity

theorem jm_aux {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    (hN : N ≠ 0) (m : ℕ) : ∃ K : ℝ, 0 ≤ K ∧ ∀ τ ∈ Set.Icc (0 : ℝ) 1, ∀ j : ℕ,
      JMWords X τ j m ((jmSrc m + K * τ) * (j * τ ^ 2) * Real.exp (jmRate m * (j * τ ^ 2))) := by
  have hX := h.slab
  have hmp := mom_nonneg X (3 * m + 3 * m)
  have hcW : 0 ≤ cW m := zero_le_one.trans (one_le_cW m)
  refine ⟨10 * ((2 * N * cW m) * (2 * N * cW m)) * mom X (3 * m + 3 * m), by positivity,
    fun τ hτ j => ?_⟩
  set K := 10 * ((2 * N * cW m) * (2 * N * cW m)) * mom X (3 * m + 3 * m) with hK
  have hK0 : 0 ≤ K := by positivity
  induction j with
  | zero =>
      intro l _ _
      have : EV X τ 0 (fun M => ‖jtw (Qm M) l‖ ^ 2) = 0 := by
        rw [EV_zero, Qm_one, jtw_zero]; norm_num
      rw [this]; simp
  | succ j ih =>
      intro l hl hcl
      set b := (jmSrc m + K * τ) * (j * τ ^ 2) * Real.exp (jmRate m * (j * τ ^ 2)) with hb
      have hE0 : 0 ≤ jmSrc m + K * τ := add_nonneg (jmSrc_nonneg m) (mul_nonneg hK0 hτ.1)
      have hb0 : 0 ≤ b := by positivity
      have V := jm_gen_bound h h0 h1 hN hb0 ih hl hcl
      have hO := (isObs_KW hX hN (swapM N) (jm_norm_swapM_le N) hl).mono (c' := 2 * N * cW m)
        (p' := 3 * m) (mul_le_mul_of_nonneg_left (cW_mono hcl) (by positivity)) (by omega)
      have hS := dS_norm_le h0 h1
      have D : JM2 X τ j (fun M => jtw (Qm M) (some (dS w) :: l)
          + -1 * jtw (Qm M) (l ++ [some (dS w)])) (4 * b) := by
        have q1 := ih.jm2 (l := some (dS w) :: l) (hl.cons_some hS) (by simpa using hcl)
        have q2 := ih.jm2 (l := l ++ [some (dS w)]) (hl.append (Nz.nil.cons_some hS))
          (by simpa using hcl)
        exact (q1.add hX (q2.unit_mul hX (a := -1) (by simp))).mono (le_of_eq (by ring))
      obtain ⟨cD, hcD⟩ := D.bd
      have bG := (Bd.const (N := N) (160 * (m : ℝ) ^ 2)).add hcD.jm_normsq
      have S := jm_step hX hO bG (fun M hM => ?_) hτ j
      · rw [EV_add (Bd.const _) hcD.jm_normsq hX, EV_const, ← hK] at S
        have S3 := ih l hl hcl
        have V2 : EV X τ j (fun M => ‖gen (fun M ξ => trace (swapM N * Wd2 (Qm M)
            (Vf (Qm M) (X ξ)) (V2f (Qm M) (X ξ)) l)) M‖ ^ 2) ≤ jmCst m * (b + 1) := V.m
        refine le_trans ?_ (gronwall_step (jmRate_nonneg m) hE0 (sq_nonneg τ) j)
        rw [← hb]
        refine S.trans ?_
        have t2 : 0 ≤ τ ^ 2 := by positivity
        have S4 := mul_le_mul_of_nonneg_left S3 (by positivity : 0 ≤ 1 + τ ^ 2)
        have S5 := mul_le_mul_of_nonneg_left (add_le_add V2 (add_le_add_right D.m
          (160 * (m : ℝ) ^ 2))) t2
        have e : b * (1 + jmRate m * τ ^ 2) + (jmSrc m + K * τ) * τ ^ 2
            = (1 + τ ^ 2) * b + τ ^ 2 * (jmCst m * (b + 1) + (160 * (m : ℝ) ^ 2 + 4 * b))
              + τ ^ 3 * K := by
          unfold jmRate jmSrc; ring
        rw [e]
        exact add_le_add (add_le_add S4 S5) le_rfl
      · refine (jm_gamma h h0 h1 hN (admQ_Qm hM) hl).trans ?_
        have : (cnt l : ℝ) ≤ m := by exact_mod_cast hcl
        rw [neg_one_mul, ← sub_eq_add_neg]
        gcongr

/-- Uniform bound for the second moments of words with one swap. -/
theorem J_moment (m : ℕ) (s : ℝ) (hs : 0 ≤ s) : ∃ C : ℝ, 0 ≤ C ∧ ∀ (N : ℕ) (r : ℝ) (w : Fin N → ℝ)
    (X : Noise N → TransferMatrix N), N ≠ 0 → Gen N r w X →
    (∀ i, 0 ≤ w i) → (∀ i, w i ≤ 1) → ∀ᶠ n : ℕ in atTop, ∀ j ≤ n,
      ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m →
        EV X √(s / n) j (fun M => ‖trace (swapM N * Wd (Qm M) l)‖ ^ 2) ≤ C := by
  refine ⟨(jmSrc m + 1) * s * Real.exp (jmRate m * s), by
    have := jmSrc_nonneg m; positivity, fun N r w X hN h h0 h1 => ?_⟩
  obtain ⟨K, hK, H⟩ := jm_aux h h0 h1 hN m
  filter_upwards [step_small s (ε := 1) one_pos, step_small s (ε := 1 / (K + 1)) (by positivity)]
    with n h2 h3 j hj l hl hc
  refine (H _ ⟨Real.sqrt_nonneg _, h2⟩ j l hl hc).trans ?_
  have t := step_time hs hj
  have k1 : K * √(s / n) ≤ 1 := by
    have h4 : (K + 1) * √(s / n) ≤ 1 := by
      have := mul_le_mul_of_nonneg_left h3 (by positivity : 0 ≤ K + 1)
      rwa [mul_one_div_cancel (by positivity : K + 1 ≠ 0)] at this
    have := Real.sqrt_nonneg (s / n)
    nlinarith
  have t0 : 0 ≤ j * √(s / n) ^ 2 := by positivity
  have c1 := jmSrc_nonneg m
  have c2 := jmRate_nonneg m
  have k0 : 0 ≤ K * √(s / n) := by positivity
  gcongr

end Wire

end ModJM

section ModErrVar

/-! Diagonal and cross diagonal entries of words, and the small variance of the error term of the
generator on words. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ} {X : Noise N → TransferMatrix N} {τ : ℝ} {j : ℕ}

/-! ### Finite sums of observables and greedy signs -/

theorem Bd.errv_sum {A ι : Type*} [NormedRing A] {f : ι → TransferMatrix N → A} {c : ι → ℝ}
    (t : Finset ι) (h : ∀ i ∈ t, Bd (f i) (c i)) :
    Bd (fun M => ∑ i ∈ t, f i M) (∑ i ∈ t, c i) :=
  ⟨continuous_finsetSum _ fun i hi => (h i hi).cont, fun M hM =>
    (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi => (h i hi).bd M hM)⟩

theorem errv_EV_sum {A ι : Type*} [NormedRing A] [NormedSpace ℝ A] (hX : Slab X)
    {f : ι → TransferMatrix N → A} {c : ι → ℝ} (t : Finset ι) (h : ∀ i ∈ t, Bd (f i) (c i)) :
    EV X τ j (fun M => ∑ i ∈ t, f i M) = ∑ i ∈ t, EV X τ j (f i) :=
  integral_finsetSum _ fun i hi => (h i hi).integrable hX τ j

/-- Greedy choice of signs: some signed sum has at least the sum of the second moments. -/
theorem errv_greedy {ι : Type*} (hX : Slab X) (t : Finset ι) {x : ι → TransferMatrix N → ℂ}
    {c : ℝ} (hx : ∀ i, Bd (x i) c) :
    ∃ ε : ι → ℂ, (∀ i, ε i = 1 ∨ ε i = -1) ∧
      ∑ i ∈ t, EV X τ j (fun M => ‖x i M‖ ^ 2)
        ≤ EV X τ j (fun M => ‖∑ i ∈ t, ε i * x i M‖ ^ 2) := by
  classical
  induction t using Finset.induction_on with
  | empty => exact ⟨fun _ => 1, fun _ => Or.inl rfl, by simp [EV_const]⟩
  | insert i₀ t hi ih =>
      obtain ⟨ε, hε, H⟩ := ih
      have hu : Bd (fun M => ∑ i ∈ t, ε i * x i M) (∑ i ∈ t, ‖ε i‖ * c) :=
        Bd.errv_sum t fun i _ => (hx i).const_mul (ε i)
      have hx0 := hx i₀
      have b1 := (hu.add hx0).jm_normsq
      have b2 := (hu.sub hx0).jm_normsq
      have key : EV X τ j (fun M => ‖(∑ i ∈ t, ε i * x i M) + x i₀ M‖ ^ 2)
          + EV X τ j (fun M => ‖(∑ i ∈ t, ε i * x i M) - x i₀ M‖ ^ 2)
          = 2 * EV X τ j (fun M => ‖∑ i ∈ t, ε i * x i M‖ ^ 2)
            + 2 * EV X τ j (fun M => ‖x i₀ M‖ ^ 2) := by
        rw [← EV_add b1 b2 hX, ← EV_const_mul, ← EV_const_mul,
          ← EV_add (hu.jm_normsq.const_mul 2) (hx0.jm_normsq.const_mul 2) hX]
        congr 1; funext M
        have := parallelogram_law_with_norm ℝ (∑ i ∈ t, ε i * x i M) (x i₀ M)
        nlinarith
      have choice : ∀ δ : ℂ, (δ = 1 ∨ δ = -1) →
          EV X τ j (fun M => ‖∑ i ∈ t, ε i * x i M‖ ^ 2) + EV X τ j (fun M => ‖x i₀ M‖ ^ 2)
            ≤ EV X τ j (fun M => ‖(∑ i ∈ t, ε i * x i M) + δ * x i₀ M‖ ^ 2) →
          ∃ ε : ι → ℂ, (∀ i, ε i = 1 ∨ ε i = -1) ∧
            ∑ i ∈ insert i₀ t, EV X τ j (fun M => ‖x i M‖ ^ 2)
              ≤ EV X τ j (fun M => ‖∑ i ∈ insert i₀ t, ε i * x i M‖ ^ 2) := by
        intro δ hδ hle
        refine ⟨Function.update ε i₀ δ, fun i => ?_, ?_⟩
        · by_cases h : i = i₀
          · subst h; simpa using hδ
          · simpa [Function.update_of_ne h] using hε i
        · have e : ∀ M, ∑ i ∈ insert i₀ t, Function.update ε i₀ δ i * x i M
              = (∑ i ∈ t, ε i * x i M) + δ * x i₀ M := by
            intro M
            rw [Finset.sum_insert hi, Function.update_self, add_comm]
            congr 1
            refine Finset.sum_congr rfl fun i hit => ?_
            rw [Function.update_of_ne (fun h : i = i₀ => hi (h ▸ hit))]
          simp only [e]
          rw [Finset.sum_insert hi]
          linarith
      rcases le_total (EV X τ j (fun M => ‖(∑ i ∈ t, ε i * x i M) + x i₀ M‖ ^ 2))
        (EV X τ j (fun M => ‖(∑ i ∈ t, ε i * x i M) - x i₀ M‖ ^ 2)) with hle | hle
      · refine choice (-1) (Or.inr rfl) ?_
        simp only [neg_one_mul, ← sub_eq_add_neg]
        linarith
      · refine choice 1 (Or.inl rfl) ?_
        simp only [one_mul]
        linarith

theorem errv_sign_norm {ι : Type*} [Fintype ι] {ε : ι → ℂ} (h : ∀ i, ε i = 1 ∨ ε i = -1) :
    ‖ε‖ ≤ 1 := by
  refine (pi_norm_le_iff_of_nonneg zero_le_one).mpr fun i => ?_
  rcases h i with h | h <;> simp [h]

/-! ### Cross diagonal entries -/

theorem errv_mul_swapM (A : TransferMatrix N) (i k : Chan N) :
    (A * swapM N) i k = A i k.swap := by
  rw [mul_apply]
  rcases k with k | k <;> simp [swapM, Matrix.one_apply]

theorem errv_trace_swap_diag (ε : Chan N → ℂ) (A : TransferMatrix N) :
    trace (swapM N * (diagonal ε * A)) = ∑ i, ε i * A i i.swap := by
  rw [trace_cyc, trace]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [diag_apply, errv_mul_swapM, diagonal_mul]

theorem errv_Bd_entry {l : List (Option (Chan N → ℂ))} (hl : Nz l) (i k : Chan N) :
    Bd (fun M => Wd (Qm M) l i k) 1 :=
  ⟨(jm_continuous_Wd l).matrix_elem i k, fun M _ =>
    (norm_entry_le _ i k).trans (norm_Wd_le (norm_Qm_le M) hl)⟩

/-- Uniform bound for the sum of the second moments of the cross diagonal entries of words. -/
theorem cross_bound (m : ℕ) (s : ℝ) (hs : 0 ≤ s) : ∃ C : ℝ, 0 ≤ C ∧ ∀ (N : ℕ) (r : ℝ)
    (w : Fin N → ℝ) (X : Noise N → TransferMatrix N), N ≠ 0 → Gen N r w X →
    (∀ i, 0 ≤ w i) → (∀ i, w i ≤ 1) → ∀ᶠ n : ℕ in atTop, ∀ j ≤ n,
      ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m →
        EV X √(s / n) j (fun M => ∑ i, ‖Wd (Qm M) l i i.swap‖ ^ 2) ≤ C := by
  obtain ⟨C, hC, H⟩ := J_moment m s hs
  refine ⟨C, hC, fun N r w X hN h h0 h1 => ?_⟩
  filter_upwards [H N r w X hN h h0 h1] with n hn j hj l hl hc
  have hX := h.slab
  obtain ⟨ε, hε, G⟩ := errv_greedy (τ := √(s / n)) (j := j) hX Finset.univ
    (x := fun (i : Chan N) M => Wd (Qm M) l i i.swap) fun i => errv_Bd_entry hl i i.swap
  rw [errv_EV_sum hX _ fun i _ => (errv_Bd_entry hl i i.swap).jm_normsq]
  refine G.trans ?_
  have := hn j hj (some ε :: l) (hl.cons_some (errv_sign_norm hε)) hc
  simpa only [Wd_some, errv_trace_swap_diag] using this

/-! ### Diagonal entries -/

/-- Second central moment in terms of the fourth one. -/
theorem errv_var_le_V4 (hX : Slab X) {f : TransferMatrix N → ℂ} {c : ℝ} (hf : Bd f c) :
    EV X τ j (fun M => ‖f M - EV X τ j f‖ ^ 2) ≤ 1 + V4 X τ j f := by
  have b := (hf.sub (Bd.const (EV X τ j f)))
  have := EV_mono b.jm_normsq ((Bd.const (1 : ℝ)).add (b.norm.pow 4)) hX (fun M _ => ?_) τ j
  · rwa [EV_add (Bd.const 1) (b.norm.pow 4) hX, EV_const] at this
  · nlinarith [sq_nonneg (‖f M - EV X τ j f‖ ^ 2 - 1)]

/-- Uniform bound for the sum of the variances of the diagonal entries of words. -/
theorem diag_bound (m : ℕ) (s : ℝ) (hs : 0 ≤ s) : ∃ C : ℝ, 0 ≤ C ∧ ∀ (N : ℕ) (r : ℝ)
    (w : Fin N → ℝ) (X : Noise N → TransferMatrix N), N ≠ 0 → Gen N r w X →
    (∀ i, 0 ≤ w i) → (∀ i, w i ≤ 1) → ∀ᶠ n : ℕ in atTop, ∀ j ≤ n,
      ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m →
        EV X √(s / n) j (fun M => ∑ i, ‖Wd (Qm M) l i i
          - EV X √(s / n) j (fun M => Wd (Qm M) l i i)‖ ^ 2) ≤ C := by
  obtain ⟨C, hC, H⟩ := FM m s hs
  refine ⟨1 + C, by positivity, fun N r w X hN h h0 h1 => ?_⟩
  filter_upwards [H N r w X hN h h0 h1] with n hn j hj l hl hc
  have hX := h.slab
  have b : ∀ i : Chan N, Bd (fun M => Wd (Qm M) l i i
      - EV X √(s / n) j (fun M => Wd (Qm M) l i i)) (1 + 1) := fun i =>
    ((errv_Bd_entry hl i i).sub (Bd.const _)).mono (add_le_add_right
      (EV_norm_le hX (fun M hM => (errv_Bd_entry hl i i).bd M hM) _ _) 1)
  obtain ⟨ε, hε, G⟩ := errv_greedy (τ := √(s / n)) (j := j) hX Finset.univ
    (x := fun (i : Chan N) M => Wd (Qm M) l i i
      - EV X √(s / n) j (fun M => Wd (Qm M) l i i)) b
  rw [errv_EV_sum hX _ fun i _ => (b i).jm_normsq]
  refine G.trans ?_
  have hl' : Nz (some ε :: l) := hl.cons_some (errv_sign_norm hε)
  have W := hn j hj (some ε :: l) hl' hc
  refine le_trans (le_of_eq ?_) ((errv_var_le_V4 hX W.bd).trans (add_le_add_right W.v 1))
  have e : ∀ M, tw (Qm M) (some ε :: l) = ∑ i, ε i * Wd (Qm M) l i i := fun M => by
    rw [tw, Wd_some, trace_diag_mul]
  simp only [e]
  rw [errv_EV_sum hX _ fun i _ => (errv_Bd_entry hl i i).const_mul (ε i)]
  congr 1; funext M
  rw [← Finset.sum_sub_distrib]
  congr 2
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [mul_sub]
  congr 1
  exact (integral_const_mul (ε i) _).symm

/-! ### Second moments about some constant -/

/-- Small second moment about some constant. -/
def ErrvV (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ) (f : TransferMatrix N → ℂ) (B : ℝ) :
    Prop := ∃ a : ℂ, JM2 X τ j (fun M => f M - a) B

namespace ErrvV
variable {f g : TransferMatrix N → ℂ} {B B' : ℝ}

theorem of_jm2 (h : JM2 X τ j f B) : ErrvV X τ j f B := ⟨0, by simpa using h⟩

theorem nonneg (h : ErrvV X τ j f B) (hX : Slab X) : 0 ≤ B := by
  obtain ⟨a, ha⟩ := h; exact ha.nonneg hX

theorem mono (h : ErrvV X τ j f B) (hB : B ≤ B') : ErrvV X τ j f B' := by
  obtain ⟨a, ha⟩ := h; exact ⟨a, ha.mono hB⟩

theorem congr (h : ErrvV X τ j f B) (e : ∀ M, g M = f M) : ErrvV X τ j g B := by
  obtain rfl : g = f := funext e
  exact h

theorem bd (h : ErrvV X τ j f B) : ∃ c, Bd f c := by
  obtain ⟨a, ⟨c, hc⟩, -⟩ := h
  exact ⟨c + ‖a‖, by simpa using hc.add (Bd.const a)⟩

/-- Only the values on the wire matter. -/
theorem congr_wire (h : ErrvV X τ j f B) (hg : ∃ c, Bd g c)
    (e : ∀ ω, g (wire X τ j ω) = f (wire X τ j ω)) : ErrvV X τ j g B := by
  obtain ⟨a, ha⟩ := h
  obtain ⟨c, hc⟩ := hg
  refine ⟨a, ⟨_, hc.sub (Bd.const a)⟩, le_trans (le_of_eq ?_) ha.m⟩
  unfold EV
  simp only [e]

theorem add (hX : Slab X) (h : ErrvV X τ j f B) (h' : ErrvV X τ j g B') :
    ErrvV X τ j (fun M => f M + g M) (2 * (B + B')) := by
  obtain ⟨a, ha⟩ := h
  obtain ⟨b, hb⟩ := h'
  refine ⟨a + b, ?_⟩
  have e : (fun M => f M + g M - (a + b)) = fun M => (f M - a) + (g M - b) := by funext M; ring
  rw [e]; exact ha.add hX hb

theorem const_mul (hX : Slab X) (c : ℂ) (h : ErrvV X τ j f B) :
    ErrvV X τ j (fun M => c * f M) (‖c‖ ^ 2 * B) := by
  obtain ⟨a, ha⟩ := h
  refine ⟨c * a, ?_⟩
  have e : (fun M => c * f M - c * a) = fun M => c * (f M - a) := by funext M; ring
  rw [e]; exact ha.const_mul hX c

theorem unit_mul (hX : Slab X) {c : ℂ} (hc : ‖c‖ ≤ 1) (h : ErrvV X τ j f B) :
    ErrvV X τ j (fun M => c * f M) B :=
  (h.const_mul hX c).mono
    (mul_le_of_le_one_left (h.nonneg hX) (pow_le_one₀ (norm_nonneg _) hc))

theorem zero (hX : Slab X) : ErrvV X τ j (fun _ => (0 : ℂ)) 0 := by
  have := JM2.of_bd (X := X) (τ := τ) (j := j) hX (Bd.const (0 : ℂ))
  exact of_jm2 (this.mono (by simp))

theorem splitQ_sum {α : Type*} (hX : Slab X) (hB : 0 ≤ B) {l : List (Option α)}
    {φ : TransferMatrix N → List (Option α) → List (Option α) → ℂ}
    (h : ∀ a b, l = a ++ none :: b → ErrvV X τ j (fun M => φ M a b) B) :
    ErrvV X τ j (fun M => splitQ (φ M) l) (4 ^ cnt l * B) := by
  induction l generalizing φ with
  | nil => exact (zero hX).mono (by simpa using hB)
  | cons a l ih =>
      cases a with
      | none =>
          have h1 := h [] l rfl
          have h2 := ih (φ := fun M a b => φ M (none :: a) b)
            fun a b hab => h (none :: a) b (by rw [hab]; rfl)
          refine (h1.add hX h2).mono ?_
          simp only [cnt_none, pow_succ]
          have : (1 : ℝ) ≤ 4 ^ cnt l := one_le_pow₀ (by norm_num)
          nlinarith
      | some d =>
          exact ih (φ := fun M a b => φ M (some d :: a) b)
            fun a b hab => h (some d :: a) b (by rw [hab]; rfl)

/-- The variance is controlled by the second moment about any constant. -/
theorem var (hX : Slab X) (h : ErrvV X τ j f B) :
    EV X τ j (fun M => ‖f M - EV X τ j f‖ ^ 2) ≤ 4 * B := by
  obtain ⟨cf, hf⟩ := h.bd
  obtain ⟨a, ha⟩ := h
  have hfa := hf.sub (Bd.const a)
  have h1 : ‖a - EV X τ j f‖ ^ 2 ≤ EV X τ j (fun M => ‖f M - a‖ ^ 2) := by
    have e : EV X τ j f - a = EV X τ j (fun M => f M - a) := by
      rw [EV_sub hf (Bd.const a) hX, EV_const]
    rw [norm_sub_rev, e]
    exact (pow_le_pow_left₀ (norm_nonneg _) (norm_EV_le_EV_norm _ τ j) 2).trans
      (EV_sq_le hfa.norm hX τ j)
  have h2 := EV_mono (hf.sub (Bd.const (EV X τ j f))).jm_normsq
    ((hfa.jm_normsq.const_mul 2).add (Bd.const (2 * ‖a - EV X τ j f‖ ^ 2))) hX (fun M _ => ?_) τ j
  · rw [EV_add (hfa.jm_normsq.const_mul 2) (Bd.const _) hX, EV_const_mul, EV_const] at h2
    linarith [ha.m]
  · have e : f M - EV X τ j f = (f M - a) + (a - EV X τ j f) := by ring
    rw [e]
    exact jm_add_sq_le _ _

end ErrvV

/-! ### Transposition and the reversed word -/

theorem errv_swapM_mul (A : TransferMatrix N) (i k : Chan N) :
    (swapM N * A) i k = A i.swap k := by
  rw [mul_apply]
  rcases i with i | i <;> simp [swapM, Matrix.one_apply]

theorem errv_conj_swapM (A : TransferMatrix N) (i k : Chan N) :
    (swapM N * A * swapM N) i k = A i.swap k.swap := by
  rw [errv_mul_swapM, errv_swapM_mul]

/-- The reversed word with exchanged decorations. -/
def errvRev : List (Option (Chan N → ℂ)) → List (Option (Chan N → ℂ))
  | [] => []
  | none :: l => errvRev l ++ [none]
  | some d :: l => errvRev l ++ [some fun i => d i.swap]

theorem cnt_errvRev (l : List (Option (Chan N → ℂ))) : cnt (errvRev l) = cnt l := by
  induction l with
  | nil => rfl
  | cons a l ih => cases a <;> simp [errvRev, ih]

theorem Nz_errvRev {l : List (Option (Chan N → ℂ))} (h : Nz l) : Nz (errvRev l) := by
  induction l with
  | nil => exact Nz.nil
  | cons a l ih =>
      cases a with
      | none => exact (ih h.tail).append Nz.nil.cons_none
      | some d =>
          refine (ih h.tail).append (Nz.nil.cons_some ?_)
          refine (pi_norm_le_iff_of_nonneg zero_le_one).mpr fun i => ?_
          exact (norm_le_pi_norm d _).trans (h d List.mem_cons_self)

theorem errv_transpose {Q : TransferMatrix N} (hQ : swapM N * Q * swapM N = Qᵀ)
    (l : List (Option (Chan N → ℂ))) :
    (Wd Q l)ᵀ = swapM N * Wd Q (errvRev l) * swapM N := by
  have hS := flow_swap_sq N
  have hd : ∀ d : Chan N → ℂ, (diagonal d : TransferMatrix N)
      = swapM N * diagonal (fun i => d i.swap) * swapM N := by
    intro d
    ext i k
    rw [errv_conj_swapM, diagonal_apply, diagonal_apply, Sum.swap_swap]
    by_cases h : i = k
    · subst h; simp
    · have h' : i.swap ≠ k.swap := fun h2 => h (by
        have := congrArg Sum.swap h2; simpa using this)
      simp [h, h']
  induction l with
  | nil => simp [errvRev, hS]
  | cons a l ih =>
      cases a with
      | none =>
          rw [Wd_none, transpose_mul, ih, ← hQ, errvRev, Wd_append, Wd_none, Wd_nil,
            Matrix.mul_one, ← flow_conj_mul hS]
      | some d =>
          rw [Wd_some, transpose_mul, ih, diagonal_transpose, hd d, errvRev, Wd_append, Wd_some,
            Wd_nil, Matrix.mul_one, ← flow_conj_mul hS]

/-- The time reversed double sum is the trace of a word. -/
theorem errv_T3_eq (w : Fin N → ℝ) {Q : TransferMatrix N} (hQ : swapM N * Q * swapM N = Qᵀ)
    (la lb : List (Option (Chan N → ℂ))) :
    ∑ i, ∑ j, (ww w i : ℂ) * ww w j * Wd Q la j i.swap * Wd Q lb j.swap i
      = tw Q (some (dW w) :: (la ++ some (dW w) :: errvRev lb)) := by
  have e : tw Q (some (dW w) :: (la ++ some (dW w) :: errvRev lb))
      = trace (diagonal (dW w) * Wd Q la * diagonal (dW w) * Wd Q (errvRev lb)) := by
    simp only [tw, Wd_some, Wd_append, Matrix.mul_assoc]
  rw [e, trace_diag_mul_diag_mul, Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [← Equiv.sum_comp (Equiv.sumComm (Fin N) (Fin N))]
  refine Finset.sum_congr rfl fun i _ => ?_
  have hB : Wd Q (errvRev lb) i j = Wd Q lb j.swap i.swap := by
    have := congrFun (congrFun (errv_transpose hQ lb) i.swap) j.swap
    rw [errv_conj_swapM, transpose_apply, Sum.swap_swap, Sum.swap_swap] at this
    exact this.symm
  simp only [Equiv.sumComm_apply, Sum.swap_swap]
  rw [hB]
  simp only [dW, ww_swap]
  ring

/-! ### The five parts of the error form on words -/

/-- Control of words used for the error term: variances of traces, sums of second moments of the
cross diagonal entries, sums of variances of the diagonal entries. -/
structure ErrvH (X : Noise N → TransferMatrix N) (τ : ℝ) (j m : ℕ) (C : ℝ) : Prop where
  word : ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m →
    ErrvV X τ j (fun M => tw (Qm M) l) C
  cross : ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m →
    EV X τ j (fun M => ∑ i, ‖Wd (Qm M) l i i.swap‖ ^ 2) ≤ C
  diag : ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m →
    EV X τ j (fun M => ∑ i, ‖Wd (Qm M) l i i - EV X τ j (fun M => Wd (Qm M) l i i)‖ ^ 2) ≤ C

theorem ErrvH.nonneg {m : ℕ} {C : ℝ} (H : ErrvH X τ j m C) (hX : Slab X) : 0 ≤ C :=
  (H.word [] Nz.nil (by simp)).nonneg hX

theorem errv_T1 {m : ℕ} {C : ℝ} (H : ErrvH X τ j m C) {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {la lb : List (Option (Chan N → ℂ))} (ha : Nz la) (hb : Nz lb)
    (hc : cnt la + cnt lb ≤ m) :
    ErrvV X τ j (fun M => trace (diagonal (dS w) * Wd (Qm M) la * diagonal (dS w)
      * Wd (Qm M) lb)) C := by
  have hS := dS_norm_le h0 h1
  refine (H.word (some (dS w) :: (la ++ some (dS w) :: lb))
    ((ha.append (hb.cons_some hS)).cons_some hS) (by simpa using hc)).congr fun M => ?_
  simp only [tw, Wd_some, Wd_append, Matrix.mul_assoc]

theorem errv_norm_sq_weight {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    (i : Chan N) : ‖(ww w i : ℂ) ^ 2‖ ≤ 1 := by
  rw [norm_pow, Complex.norm_real, Real.norm_of_nonneg (ww_nonneg h0 i)]
  exact pow_le_one₀ (ww_nonneg h0 i) (ww_le h1 i)

theorem errv_Bd_term {la lb : List (Option (Chan N → ℂ))} (ha : Nz la) (hb : Nz lb) (c : ℂ)
    (i k i' k' : Chan N) :
    Bd (fun M => c * Wd (Qm M) la i k * Wd (Qm M) lb i' k') (‖c‖ * 1 * 1) :=
  ((errv_Bd_entry ha i k).const_mul c).mul (errv_Bd_entry hb i' k')

/-- Numerical inequality for products of numbers of norm at most one. -/
theorem errv_prod_sub_le {c a b α β : ℂ} (hc : ‖c‖ ≤ 1) (hb : ‖b‖ ≤ 1) (hα : ‖α‖ ≤ 1) :
    ‖c * a * b - c * α * β‖ ≤ ‖a - α‖ + ‖b - β‖ := by
  have e : c * a * b - c * α * β = c * ((a - α) * b + α * (b - β)) := by ring
  rw [e, norm_mul]
  refine (mul_le_of_le_one_left (norm_nonneg _) hc).trans ((norm_add_le _ _).trans ?_)
  rw [norm_mul, norm_mul]
  exact add_le_add (mul_le_of_le_one_right (norm_nonneg _) hb)
    (mul_le_of_le_one_left (norm_nonneg _) hα)

theorem errv_card (N : ℕ) : ((Finset.univ : Finset (Chan N)).card : ℝ) = 2 * N := by
  rw [Finset.card_univ, Fintype.card_sum, Fintype.card_fin]; push_cast; ring

theorem errv_T2_pt {w : Fin N → ℝ} (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    (σ : Chan N ≃ Chan N) {a b α β : Chan N → ℂ} (hb : ∀ i, ‖b i‖ ≤ 1) (hα : ∀ i, ‖α i‖ ≤ 1) :
    ‖(∑ i, (ww w i : ℂ) ^ 2 * a (σ i) * b i) - ∑ i, (ww w i : ℂ) ^ 2 * α (σ i) * β i‖ ^ 2
      ≤ (4 * N) * ((∑ i, ‖a i - α i‖ ^ 2) + ∑ i, ‖b i - β i‖ ^ 2) := by
  rw [← Finset.sum_sub_distrib]
  have h2 : ‖∑ i, ((ww w i : ℂ) ^ 2 * a (σ i) * b i - (ww w i : ℂ) ^ 2 * α (σ i) * β i)‖
      ≤ ∑ i, (‖a (σ i) - α (σ i)‖ + ‖b i - β i‖) :=
    (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ =>
      errv_prod_sub_le (errv_norm_sq_weight h0 h1 i) (hb i) (hα (σ i)))
  refine (pow_le_pow_left₀ (norm_nonneg _) h2 2).trans ?_
  refine (sq_sum_le_card_mul_sum_sq).trans ?_
  rw [errv_card]
  have h3 : ∑ i, (‖a (σ i) - α (σ i)‖ + ‖b i - β i‖) ^ 2
      ≤ 2 * ((∑ i, ‖a i - α i‖ ^ 2) + ∑ i, ‖b i - β i‖ ^ 2) := by
    rw [← Equiv.sum_comp σ (fun i => ‖a i - α i‖ ^ 2), ← Finset.sum_add_distrib, Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => ?_
    nlinarith [sq_nonneg (‖a (σ i) - α (σ i)‖ - ‖b i - β i‖)]
  have hN : (0 : ℝ) ≤ 2 * N := by positivity
  calc _ ≤ 2 * (N : ℝ) * (2 * ((∑ i, ‖a i - α i‖ ^ 2) + ∑ i, ‖b i - β i‖ ^ 2)) :=
        mul_le_mul_of_nonneg_left h3 hN
    _ = _ := by ring

theorem errv_T2 (hX : Slab X) {m : ℕ} {C : ℝ} (H : ErrvH X τ j m C) {w : Fin N → ℝ}
    (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) {la lb : List (Option (Chan N → ℂ))} (ha : Nz la)
    (hb : Nz lb) (hca : cnt la ≤ m) (hcb : cnt lb ≤ m) (σ : Chan N ≃ Chan N) :
    ErrvV X τ j (fun M => ∑ i, (ww w i : ℂ) ^ 2 * Wd (Qm M) la (σ i) (σ i) * Wd (Qm M) lb i i)
      (8 * N * C) := by
  have bA : ∀ i : Chan N, Bd (fun M => ‖Wd (Qm M) la i i
      - EV X τ j (fun M => Wd (Qm M) la i i)‖ ^ 2) _ := fun i =>
    ((errv_Bd_entry ha i i).sub (Bd.const _)).jm_normsq
  have bB : ∀ i : Chan N, Bd (fun M => ‖Wd (Qm M) lb i i
      - EV X τ j (fun M => Wd (Qm M) lb i i)‖ ^ 2) _ := fun i =>
    ((errv_Bd_entry hb i i).sub (Bd.const _)).jm_normsq
  have sA := Bd.errv_sum Finset.univ fun i _ => bA i
  have sB := Bd.errv_sum Finset.univ fun i _ => bB i
  have bT := Bd.errv_sum Finset.univ fun (i : Chan N) _ =>
    errv_Bd_term ha hb ((ww w i : ℂ) ^ 2) (σ i) (σ i) i i
  refine ⟨∑ i, (ww w i : ℂ) ^ 2 * EV X τ j (fun M => Wd (Qm M) la (σ i) (σ i))
    * EV X τ j (fun M => Wd (Qm M) lb i i), ⟨_, bT.sub (Bd.const _)⟩, ?_⟩
  have := EV_mono (bT.sub (Bd.const _)).jm_normsq ((sA.add sB).const_mul (4 * (N : ℝ))) hX
    (fun M _ => errv_T2_pt h0 h1 σ (a := fun i => Wd (Qm M) la i i)
      (b := fun i => Wd (Qm M) lb i i) (α := fun i => EV X τ j (fun M => Wd (Qm M) la i i))
      (β := fun i => EV X τ j (fun M => Wd (Qm M) lb i i))
      (fun i => (norm_entry_le _ i i).trans (norm_Wd_le (norm_Qm_le M) hb))
      fun i => EV_norm_le hX (fun M hM => (errv_Bd_entry ha i i).bd M hM) τ j) τ j
  refine this.trans ?_
  rw [EV_const_mul, EV_add sA sB hX]
  have a1 := H.diag la ha hca
  have a2 := H.diag lb hb hcb
  have hN : (0 : ℝ) ≤ 4 * N := by positivity
  calc _ ≤ 4 * (N : ℝ) * (C + C) := mul_le_mul_of_nonneg_left (add_le_add a1 a2) hN
    _ = _ := by ring

theorem errv_T4 (hX : Slab X) {m : ℕ} {C : ℝ} (H : ErrvH X τ j m C) {w : Fin N → ℝ}
    (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1) {la lb : List (Option (Chan N → ℂ))} (ha : Nz la)
    (hb : Nz lb) (hca : cnt la ≤ m) (hcb : cnt lb ≤ m) :
    JM2 X τ j (fun M => ∑ i, (ww w i : ℂ) ^ 2 * Wd (Qm M) la i i.swap * Wd (Qm M) lb i.swap i)
      (2 * N * C) := by
  have sA := Bd.errv_sum Finset.univ fun (i : Chan N) _ => (errv_Bd_entry ha i i.swap).jm_normsq
  have sB := Bd.errv_sum Finset.univ fun (i : Chan N) _ => (errv_Bd_entry hb i i.swap).jm_normsq
  have bT := Bd.errv_sum Finset.univ fun (i : Chan N) _ =>
    errv_Bd_term ha hb ((ww w i : ℂ) ^ 2) i i.swap i.swap i
  refine ⟨⟨_, bT⟩, ?_⟩
  have := EV_mono bT.jm_normsq ((sA.add sB).const_mul (N : ℝ)) hX (fun M _ => ?_) τ j
  · refine this.trans ?_
    rw [EV_const_mul, EV_add sA sB hX]
    have a1 := H.cross la ha hca
    have a2 := H.cross lb hb hcb
    have hN : (0 : ℝ) ≤ N := by positivity
    calc _ ≤ (N : ℝ) * (C + C) := mul_le_mul_of_nonneg_left (add_le_add a1 a2) hN
      _ = _ := by ring
  · have eA : ∀ i k, ‖Wd (Qm M) la i k‖ ≤ 1 := fun i k =>
      (norm_entry_le _ i k).trans (norm_Wd_le (norm_Qm_le M) ha)
    have eB : ∀ i k, ‖Wd (Qm M) lb i k‖ ≤ 1 := fun i k =>
      (norm_entry_le _ i k).trans (norm_Wd_le (norm_Qm_le M) hb)
    have t : ∀ i : Chan N, ‖(ww w i : ℂ) ^ 2 * Wd (Qm M) la i i.swap * Wd (Qm M) lb i.swap i‖
        ≤ ‖Wd (Qm M) la i i.swap‖ * ‖Wd (Qm M) lb i.swap i‖ := fun i => by
      rw [norm_mul, norm_mul]
      exact mul_le_mul_of_nonneg_right
        (mul_le_of_le_one_left (norm_nonneg _) (errv_norm_sq_weight h0 h1 i)) (norm_nonneg _)
    have r : ∑ i : Chan N, ‖Wd (Qm M) lb i.swap i‖ ^ 2
        = ∑ i : Chan N, ‖Wd (Qm M) lb i i.swap‖ ^ 2 := by
      rw [← Equiv.sum_comp (Equiv.sumComm (Fin N) (Fin N))]
      refine Finset.sum_congr rfl fun i _ => ?_
      simp only [Equiv.sumComm_apply, Sum.swap_swap]
    have u1 : ‖∑ i, (ww w i : ℂ) ^ 2 * Wd (Qm M) la i i.swap * Wd (Qm M) lb i.swap i‖
        ≤ 2 * N := by
      refine (norm_sum_le _ _).trans ((Finset.sum_le_sum fun i _ => (t i).trans
        (mul_le_mul (eA _ _) (eB _ _) (norm_nonneg _) zero_le_one)).trans (le_of_eq ?_))
      rw [Finset.sum_const, nsmul_eq_mul, errv_card]; ring
    have u2 : 2 * ‖∑ i, (ww w i : ℂ) ^ 2 * Wd (Qm M) la i i.swap * Wd (Qm M) lb i.swap i‖
        ≤ (∑ i, ‖Wd (Qm M) la i i.swap‖ ^ 2) + ∑ i, ‖Wd (Qm M) lb i i.swap‖ ^ 2 := by
      rw [← r, ← Finset.sum_add_distrib]
      refine (mul_le_mul_of_nonneg_left (norm_sum_le _ _) zero_le_two).trans ?_
      rw [Finset.mul_sum]
      refine Finset.sum_le_sum fun i _ => ?_
      nlinarith [t i, sq_nonneg (‖Wd (Qm M) la i i.swap‖ - ‖Wd (Qm M) lb i.swap i‖)]
    set x := ‖∑ i, (ww w i : ℂ) ^ 2 * Wd (Qm M) la i i.swap * Wd (Qm M) lb i.swap i‖ with hx
    have x0 : 0 ≤ x := norm_nonneg _
    have hN : (0 : ℝ) ≤ N := by positivity
    calc x ^ 2 = x * x := sq x
      _ ≤ (2 * N) * x := mul_le_mul_of_nonneg_right u1 x0
      _ = N * (2 * x) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left u2 hN

theorem errv_T3 {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hr : r ≠ 0) {m : ℕ} {C : ℝ}
    (H : ErrvH X τ j m C) (h0 : ∀ i, 0 ≤ w i) (h1 : ∀ i, w i ≤ 1)
    {la lb : List (Option (Chan N → ℂ))} (ha : Nz la) (hb : Nz lb) (hc : cnt la + cnt lb ≤ m) :
    ErrvV X τ j (fun M => ∑ i, ∑ j, (ww w i : ℂ) * ww w j * Wd (Qm M) la j i.swap
      * Wd (Qm M) lb j.swap i) C := by
  have hW := dW_norm_le h0 h1
  refine (H.word (some (dW w) :: (la ++ some (dW w) :: errvRev lb))
    ((ha.append ((Nz_errvRev hb).cons_some hW)).cons_some hW)
    (by simpa [cnt_errvRev] using hc)).congr_wire ?_ fun ω => ?_
  · exact ⟨_, Bd.errv_sum Finset.univ fun (i : Chan N) _ =>
      Bd.errv_sum Finset.univ fun (k : Chan N) _ =>
        errv_Bd_term ha hb ((ww w i : ℂ) * ww w k) k i.swap k.swap i⟩
  · exact errv_T3_eq w (Qm_swap (h.slab.pu τ j ω) (wire_swap (h.tr hr) τ j ω)) la lb

/-- Variance of the error form on a pair of words. -/
theorem errv_word {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hN : N ≠ 0) (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {m : ℕ} {C : ℝ} (H : ErrvH X τ j m C)
    {la lb : List (Option (Chan N → ℂ))} (ha : Nz la) (hb : Nz lb) (hc : cnt la + cnt lb ≤ m) :
    ErrvV X τ j (fun M => (1 / N : ℂ) * EB r w (Wd (Qm M) la) (Wd (Qm M) lb)) (224 * C / N) := by
  have hX := h.slab
  have hC := H.nonneg hX
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  have hN1 : (1 : ℝ) ≤ N := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hN
  have n2 : ‖(-1 : ℂ)‖ ≤ 1 := by simp
  have hCN : C ≤ N * C := le_mul_of_one_le_left hC hN1
  have hca : cnt la ≤ m := by omega
  have hcb : cnt lb ≤ m := by omega
  have t1 := ((errv_T1 H h0 h1 ha hb hc).unit_mul hX n2).add hX
    (errv_T2 hX H h0 h1 ha hb hca hcb (Equiv.refl _))
  have R : ErrvV X τ j (fun M => (r : ℂ) *
      (∑ i, ∑ j, (ww w i : ℂ) * ww w j * Wd (Qm M) la j i.swap * Wd (Qm M) lb j.swap i
      - ∑ i, (ww w i : ℂ) ^ 2 * Wd (Qm M) la i i.swap * Wd (Qm M) lb i.swap i
      - ∑ i, (ww w i : ℂ) ^ 2 * Wd (Qm M) la i.swap i.swap * Wd (Qm M) lb i i)) (80 * N * C) := by
    rcases eq_or_ne r 0 with hr | hr
    · refine ((ErrvV.zero hX).mono (by positivity)).congr fun M => ?_
      rw [hr]; simp
    · have hr1 : ‖(r : ℂ)‖ ≤ 1 := by rcases h.r01 with h | h <;> simp [h]
      have q3 := errv_T3 h hr H h0 h1 ha hb hc
      have q4 := (ErrvV.of_jm2 (errv_T4 hX H h0 h1 ha hb hca hcb)).unit_mul hX n2
      have q5 := (errv_T2 hX H h0 h1 ha hb hca hcb (Equiv.sumComm _ _)).unit_mul hX n2
      refine ((((q3.add hX q4).add hX q5).unit_mul hX hr1).mono ?_).congr fun M => ?_
      · nlinarith
      · simp only [Equiv.sumComm_apply]; ring
  refine (((t1.add hX R).const_mul hX (1 / N : ℂ)).mono ?_).congr fun M => ?_
  · have e : ‖(1 / N : ℂ)‖ = 1 / N := by simp
    rw [e, div_pow, one_pow, div_mul_eq_mul_div, one_mul, div_le_div_iff₀ (by positivity) hN']
    nlinarith [mul_nonneg hC hN'.le, mul_nonneg (mul_nonneg hC hN'.le) hN'.le]
  · unfold EB
    simp only [Equiv.refl_apply]; ring

/-! ### Short combinations of words -/

/-- Combinations of `2 ^ k` normalised words with at most `m` letters `Q`, with coefficients of
norm at most one. -/
inductive ErrvLC {N : ℕ} (m : ℕ) : ℕ → (TransferMatrix N → TransferMatrix N) → Prop
  | word (l : List (Option (Chan N → ℂ))) : Nz l → cnt l ≤ m → ErrvLC m 0 (fun Q => Wd Q l)
  | add {k : ℕ} {A B : TransferMatrix N → TransferMatrix N} (e : ℂ) : ‖e‖ ≤ 1 → ErrvLC m k A →
      ErrvLC m k B → ErrvLC m (k + 1) (fun Q => A Q + e • B Q)

namespace ErrvLC
variable {m m' k : ℕ} {A B : TransferMatrix N → TransferMatrix N}

theorem congr (h : ErrvLC m k A) (e : ∀ Q, B Q = A Q) : ErrvLC m k B := by
  obtain rfl : B = A := funext e
  exact h

theorem mono (h : ErrvLC m k A) (hm : m ≤ m') : ErrvLC m' k A := by
  induction h with
  | word l hl hc => exact word l hl (hc.trans hm)
  | add e he _ _ ihA ihB => exact add e he ihA ihB

/-- Multiplication with words from both sides. -/
theorem mul_word (h : ErrvLC m k A) {u v : List (Option (Chan N → ℂ))} (hu : Nz u) (hv : Nz v)
    (hc : cnt u + cnt v + m ≤ m') : ErrvLC m' k (fun Q => Wd Q u * A Q * Wd Q v) := by
  induction h with
  | word l hl hl' =>
      refine (word (u ++ (l ++ v)) (hu.append (hl.append hv)) (by simp; omega)).congr fun Q => ?_
      simp only [Wd_append, Matrix.mul_assoc]
  | add e he _ _ ihA ihB =>
      refine (add e he ihA ihB).congr fun Q => ?_
      simp only [Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul]

theorem left (h : ErrvLC m k A) (e : ℂ) (he : ‖e‖ ≤ 1) :
    ErrvLC (m + 1) (k + 1) (fun Q => (1 + e • Q) * A Q) := by
  have h1 := h.mul_word (m' := m + 1) (u := [none]) (v := []) Nz.nil.cons_none Nz.nil
    (by simp; omega)
  refine (add e he (h.mono (Nat.le_succ m)) h1).congr fun Q => ?_
  simp [Matrix.add_mul]

theorem right (h : ErrvLC m k A) (e : ℂ) (he : ‖e‖ ≤ 1) :
    ErrvLC (m + 1) (k + 1) (fun Q => A Q * (1 + e • Q)) := by
  have h1 := h.mul_word (m' := m + 1) (u := []) (v := [none]) Nz.nil Nz.nil.cons_none
    (by simp; omega)
  refine (add e he (h.mono (Nat.le_succ m)) h1).congr fun Q => ?_
  simp [Matrix.mul_add]

theorem norm_eps_le : ‖(fun i : Chan N => ((eps i : ℝ) : ℂ))‖ ≤ 1 :=
  (pi_norm_le_iff_of_nonneg zero_le_one).mpr fun i => by rcases i with i | i <;> simp [eps]

theorem flux_left (h : ErrvLC m k A) : ErrvLC m k (fun Q => fluxForm N * A Q) := by
  refine (h.mul_word (m' := m) (u := [some fun i => ((eps i : ℝ) : ℂ)]) (v := [])
    (Nz.nil.cons_some norm_eps_le) Nz.nil (by simp)).congr fun Q => ?_
  simp [flux_eq_diag]

theorem flux_right (h : ErrvLC m k A) : ErrvLC m k (fun Q => A Q * fluxForm N) := by
  refine (h.mul_word (m' := m) (u := []) (v := [some fun i => ((eps i : ℝ) : ℂ)]) Nz.nil
    (Nz.nil.cons_some norm_eps_le) (by simp)).congr fun Q => ?_
  simp [flux_eq_diag]

theorem sub_left (h : ErrvLC m k A) : ErrvLC (m + 1) (k + 1) (fun Q => (1 - Q) * A Q) :=
  (h.left (-1) (by simp)).congr fun Q => by rw [neg_one_smul, ← sub_eq_add_neg]

theorem add_left (h : ErrvLC m k A) : ErrvLC (m + 1) (k + 1) (fun Q => (1 + Q) * A Q) :=
  (h.left 1 (by simp)).congr fun Q => by rw [one_smul]

theorem sub_right (h : ErrvLC m k A) : ErrvLC (m + 1) (k + 1) (fun Q => A Q * (1 - Q)) :=
  (h.right (-1) (by simp)).congr fun Q => by rw [neg_one_smul, ← sub_eq_add_neg]

theorem add_right (h : ErrvLC m k A) : ErrvLC (m + 1) (k + 1) (fun Q => A Q * (1 + Q)) :=
  (h.right 1 (by simp)).congr fun Q => by rw [one_smul]

/-- `flux_left` for a product with the parentheses on the left. -/
theorem flux_left_assoc {F G : TransferMatrix N → TransferMatrix N}
    (h : ErrvLC m k (fun Q => F Q * G Q)) : ErrvLC m k (fun Q => fluxForm N * F Q * G Q) :=
  h.flux_left.congr fun Q => by rw [Matrix.mul_assoc]

theorem one : ErrvLC (N := N) 0 0 (fun _ => 1) :=
  (word [] Nz.nil (by simp)).congr fun Q => by simp

end ErrvLC

/-! ### Bilinearity of the error form -/

theorem errv_EB_left (r : ℝ) (w : Fin N → ℝ) (A A' B : TransferMatrix N) (e : ℂ) :
    EB r w (A + e • A') B = EB r w A B + e * EB r w A' B := by
  unfold EB
  simp only [Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul, trace_add,
    trace_smul, smul_eq_mul, Matrix.add_apply, Matrix.smul_apply]
  have d : ∀ f g h k : Chan N → Chan N,
      ∑ i, (ww w i : ℂ) ^ 2 * (A (f i) (g i) + e * A' (f i) (g i)) * B (h i) (k i)
        = ∑ i, (ww w i : ℂ) ^ 2 * A (f i) (g i) * B (h i) (k i)
          + e * ∑ i, (ww w i : ℂ) ^ 2 * A' (f i) (g i) * B (h i) (k i) := fun f g h k => by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  have dd : ∑ i, ∑ j, (ww w i : ℂ) * ww w j * (A j i.swap + e * A' j i.swap) * B j.swap i
      = ∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i.swap * B j.swap i
        + e * ∑ i, ∑ j, (ww w i : ℂ) * ww w j * A' j i.swap * B j.swap i := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring
  have d1 := d id id id id
  have d2 := d id Sum.swap Sum.swap id
  have d3 := d Sum.swap Sum.swap id id
  simp only [id_eq] at d1 d2 d3
  rw [d1, d2, d3, dd]
  ring

theorem errv_EB_right (r : ℝ) (w : Fin N → ℝ) (A B B' : TransferMatrix N) (e : ℂ) :
    EB r w A (B + e • B') = EB r w A B + e * EB r w A B' := by
  unfold EB
  simp only [Matrix.mul_add, Matrix.mul_smul, trace_add,
    trace_smul, smul_eq_mul, Matrix.add_apply, Matrix.smul_apply]
  have d : ∀ f g h k : Chan N → Chan N,
      ∑ i, (ww w i : ℂ) ^ 2 * A (f i) (g i) * (B (h i) (k i) + e * B' (h i) (k i))
        = ∑ i, (ww w i : ℂ) ^ 2 * A (f i) (g i) * B (h i) (k i)
          + e * ∑ i, (ww w i : ℂ) ^ 2 * A (f i) (g i) * B' (h i) (k i) := fun f g h k => by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  have dd : ∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i.swap * (B j.swap i + e * B' j.swap i)
      = ∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i.swap * B j.swap i
        + e * ∑ i, ∑ j, (ww w i : ℂ) * ww w j * A j i.swap * B' j.swap i := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring
  have d1 := d id id id id
  have d2 := d id Sum.swap Sum.swap id
  have d3 := d Sum.swap Sum.swap id id
  simp only [id_eq] at d1 d2 d3
  rw [d1, d2, d3, dd]
  ring

/-- Variance of the error form on short combinations of words. -/
theorem errv_LC {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hN : N ≠ 0) (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {m m' M0 : ℕ} {C : ℝ} (H : ErrvH X τ j M0 C) (hm : m + m' ≤ M0)
    {k k' : ℕ} {A B : TransferMatrix N → TransferMatrix N} (hA : ErrvLC m k A)
    (hB : ErrvLC m' k' B) :
    ErrvV X τ j (fun M => (1 / N : ℂ) * EB r w (A (Qm M)) (B (Qm M)))
      (4 ^ (k + k') * (224 * C / N)) := by
  have hX := h.slab
  induction hA with
  | word la hla hca =>
      induction hB with
      | word lb hlb hcb =>
          simpa using errv_word h hN h0 h1 H hla hlb (by omega)
      | add e he _ _ ihA ihB =>
          refine ((ihA.add hX (ihB.unit_mul hX he)).mono (le_of_eq ?_)).congr fun M => ?_
          · rw [← add_assoc, pow_succ]; ring
          · rw [errv_EB_right]; ring
  | add e he _ _ ihA ihB =>
      refine ((ihA.add hX (ihB.unit_mul hX he)).mono (le_of_eq ?_)).congr fun M => ?_
      · rw [add_right_comm, pow_succ]; ring
      · rw [errv_EB_left]; ring

/-! ### The error term of the generator on words -/

theorem errv_single {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hN : N ≠ 0) (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {m M0 : ℕ} {C : ℝ} (H : ErrvH X τ j M0 C) (hm : 2 * (m + 2) ≤ M0)
    {z : List (Option (Chan N → ℂ))} (hz : Nz z) (hc : cnt z ≤ m) :
    ErrvV X τ j (fun M => (1 / (8 * N) : ℂ) * singleE r w (Qm M) (Wd (Qm M) z))
      (3 * (256 * (224 * C / N))) := by
  have hX := h.slab
  have hC := H.nonneg hX
  obtain ⟨D, hD⟩ : ∃ D, D = 224 * C / N := ⟨_, rfl⟩
  have hD0 : 0 ≤ D := by rw [hD]; positivity
  have Z : ErrvLC m 0 (fun Q => Wd Q z) := ErrvLC.word z hz hc
  have P : ErrvLC (N := N) 1 1 (fun Q => 1 - Q) :=
    (ErrvLC.one.sub_left).congr fun Q => by rw [Matrix.mul_one]
  have P' : ErrvLC (N := N) 1 1 (fun Q => 1 + Q) :=
    (ErrvLC.one.add_left).congr fun Q => by rw [Matrix.mul_one]
  have K : ∀ {A B : TransferMatrix N → TransferMatrix N}, ErrvLC 1 1 A → ErrvLC (m + 2) 2 B →
      ErrvV X τ j (fun M => (1 / N : ℂ) * EB r w (A (Qm M)) (B (Qm M))) (64 * D) :=
    fun hA hB => (errv_LC h hN h0 h1 H (by omega) hA hB).mono (le_of_eq (by rw [hD]; norm_num))
  have e1 := K P Z.add_left.sub_right
  have e2 := K P' Z.add_left.sub_right
  have e3 := K P'.flux_right Z.sub_left.flux_left_assoc.sub_right
  have e4 := K P.flux_left Z.add_left.add_right.flux_right
  have e5 := K P' Z.sub_left.flux_left_assoc.add_right.flux_right
  have e6 := K P Z.sub_left.flux_left_assoc.add_right.flux_right
  have T := (((((e1.add hX (e2.const_mul hX (-1))).add hX (e3.const_mul hX (-2))).add hX
    (e4.const_mul hX 2)).add hX e5).add hX (e6.const_mul hX (-1))).const_mul hX (1 / 8)
  refine (T.mono ?_).congr fun M => ?_
  · rw [← hD]
    norm_num
    linarith
  · unfold singleE
    rw [← one_div_mul_one_div]
    ring

theorem errv_pair {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hN : N ≠ 0) (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {m M0 : ℕ} {C : ℝ} (H : ErrvH X τ j M0 C) (hm : 2 * (m + 2) ≤ M0)
    {y z : List (Option (Chan N → ℂ))} (hy : Nz y) (hcy : cnt y ≤ m) (hz : Nz z)
    (hcz : cnt z ≤ m) :
    ErrvV X τ j (fun M => (1 / (4 * N) : ℂ) * pairE r w (Qm M) (Wd (Qm M) y) (Wd (Qm M) z))
      (2 * (256 * (224 * C / N))) := by
  have hX := h.slab
  have hC := H.nonneg hX
  obtain ⟨D, hD⟩ : ∃ D, D = 224 * C / N := ⟨_, rfl⟩
  have hD0 : 0 ≤ D := by rw [hD]; positivity
  have Y : ErrvLC m 0 (fun Q => Wd Q y) := ErrvLC.word y hy hcy
  have Z : ErrvLC m 0 (fun Q => Wd Q z) := ErrvLC.word z hz hcz
  have K : ∀ {A B : TransferMatrix N → TransferMatrix N}, ErrvLC (m + 2) 2 A →
      ErrvLC (m + 2) 2 B →
      ErrvV X τ j (fun M => (1 / N : ℂ) * EB r w (A (Qm M)) (B (Qm M))) (256 * D) :=
    fun hA hB => (errv_LC h hN h0 h1 H (by omega) hA hB).mono (le_of_eq (by rw [hD]; norm_num))
  have e1 := K Y.add_left.sub_right Z.add_left.sub_right
  have e2 := K Y.add_left.add_right.flux_right Z.sub_left.flux_left_assoc.sub_right
  have e3 := K Y.sub_left.flux_left_assoc.sub_right Z.add_left.add_right.flux_right
  have e4 := K Y.sub_left.flux_left_assoc.add_right.flux_right
    Z.sub_left.flux_left_assoc.add_right.flux_right
  have T := (((e1.add hX (e2.const_mul hX (-1))).add hX (e3.const_mul hX (-1))).add hX
    e4).const_mul hX (1 / 4)
  refine (T.mono ?_).congr fun M => ?_
  · rw [← hD]
    norm_num
    linarith
  · unfold pairE
    rw [← one_div_mul_one_div]
    ring

theorem errv_continuous_splitQ {α β : Type*} [TopologicalSpace β]
    {f : β → List (Option α) → List (Option α) → ℂ} (h : ∀ a b, Continuous fun x => f x a b)
    (l : List (Option α)) : Continuous fun x => splitQ (f x) l := by
  induction l generalizing f with
  | nil => exact continuous_const
  | cons a l ih =>
      cases a with
      | none => exact (h [] l).add (ih fun a b => h (none :: a) b)
      | some d => exact ih fun a b => h (some d :: a) b

/-- The error term of the generator on words is a continuous observable. -/
theorem continuous_errW (r : ℝ) (w : Fin N → ℝ) (l : List (Option (Chan N → ℂ))) :
    Continuous fun M : TransferMatrix N => errW r w (Qm M) l := by
  unfold errW
  refine (errv_continuous_splitQ (fun a b => ?_) l).add
    (errv_continuous_splitQ (fun a b => errv_continuous_splitQ (fun a' b' => ?_) b) l)
  · exact continuous_const.mul
      (jm_continuous_singleE r w continuous_Qm (jm_continuous_Wd (b ++ a)))
  · exact continuous_const.mul
      (jm_continuous_pairE r w continuous_Qm (jm_continuous_Wd a') (jm_continuous_Wd (b' ++ a)))

/-- Constant in the bound for the variance of the error term. -/
noncomputable def cErrv (m : ℕ) : ℝ :=
  4 * (2 * (4 ^ m * (3 * (256 * 224)) + 4 ^ m * (4 ^ m * (2 * (256 * 224)))))

theorem errv_errW {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hN : N ≠ 0) (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {m : ℕ} {C : ℝ} (H : ErrvH X τ j (2 * (m + 2)) C)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) (hc : cnt l ≤ m) :
    EV X τ j (fun M => ‖errW r w (Qm M) l - EV X τ j (fun M => errW r w (Qm M) l)‖ ^ 2)
      ≤ cErrv m * C / N := by
  have hX := h.slab
  have hC := H.nonneg hX
  obtain ⟨D, hD⟩ : ∃ D, D = 224 * C / N := ⟨_, rfl⟩
  have hD0 : 0 ≤ D := by rw [hD]; positivity
  have cm : (4 : ℝ) ^ cnt l ≤ 4 ^ m := pow_le_pow_right₀ (by norm_num) hc
  have S : ErrvV X τ j (fun M => splitQ (fun a b => (1 / (8 * N) : ℂ) *
      singleE r w (Qm M) (Wd (Qm M) (b ++ a))) l) (4 ^ m * (3 * (256 * D))) := by
    refine (ErrvV.splitQ_sum hX (B := 3 * (256 * D)) (by positivity)
      (φ := fun M a b => (1 / (8 * N) : ℂ) * singleE r w (Qm M) (Wd (Qm M) (b ++ a)))
      fun a b hab => ?_).mono (by gcongr)
    rw [hab] at hl hc
    rw [hD]
    exact errv_single h hN h0 h1 H le_rfl (hl.right.tail.append hl.left)
      (by simp at hc ⊢; omega)
  have P : ErrvV X τ j (fun M => splitQ (fun a b => splitQ (fun a' b' =>
        (1 / (4 * N) : ℂ) * pairE r w (Qm M) (Wd (Qm M) a') (Wd (Qm M) (b' ++ a))) b) l)
      (4 ^ m * (4 ^ m * (2 * (256 * D)))) := by
    refine (ErrvV.splitQ_sum hX (B := 4 ^ m * (2 * (256 * D))) (by positivity)
      (φ := fun M a b => splitQ (fun a' b' =>
        (1 / (4 * N) : ℂ) * pairE r w (Qm M) (Wd (Qm M) a') (Wd (Qm M) (b' ++ a))) b)
      fun a b hab => ?_).mono (by gcongr)
    rw [hab] at hl hc
    have hb := hl.right.tail
    have hcb : cnt b ≤ m := by simp at hc; omega
    refine (ErrvV.splitQ_sum hX (B := 2 * (256 * D)) (by positivity)
      (φ := fun M a' b' =>
        (1 / (4 * N) : ℂ) * pairE r w (Qm M) (Wd (Qm M) a') (Wd (Qm M) (b' ++ a)))
      fun a' b' hab' => ?_).mono (by gcongr; norm_num)
    rw [hab'] at hb hc
    rw [hD]
    exact errv_pair h hN h0 h1 H le_rfl hb.left (by simp at hc; omega)
      (hb.right.tail.append hl.left) (by simp at hc ⊢; omega)
  refine ((S.add hX P).var hX).trans (le_of_eq ?_)
  rw [hD]
  unfold cErrv
  ring

/-- The error term of the generator on words has variance of order `1 / N`. -/
theorem errW_var (m : ℕ) (s : ℝ) (hs : 0 ≤ s) : ∃ C : ℝ, 0 ≤ C ∧ ∀ (N : ℕ) (r : ℝ) (w : Fin N → ℝ)
    (X : Noise N → TransferMatrix N), N ≠ 0 → Gen N r w X →
    (∀ i, 0 ≤ w i) → (∀ i, w i ≤ 1) → ∀ᶠ n : ℕ in atTop, ∀ j ≤ n,
      ∀ l : List (Option (Chan N → ℂ)), Nz l → cnt l ≤ m →
        EV X √(s / n) j (fun M => ‖errW r w (Qm M) l
          - EV X √(s / n) j (fun M => errW r w (Qm M) l)‖ ^ 2) ≤ C / N := by
  obtain ⟨C1, hC1, H1⟩ := FM (2 * (m + 2)) s hs
  obtain ⟨C2, hC2, H2⟩ := cross_bound (2 * (m + 2)) s hs
  obtain ⟨C3, hC3, H3⟩ := diag_bound (2 * (m + 2)) s hs
  have hm : 0 ≤ cErrv m := by unfold cErrv; positivity
  refine ⟨cErrv m * (1 + C1 + C2 + C3), by positivity, fun N r w X hN h h0 h1 => ?_⟩
  filter_upwards [H1 N r w X hN h h0 h1, H2 N r w X hN h h0 h1, H3 N r w X hN h h0 h1]
    with n n1 n2 n3 j hj l hl hc
  have hX := h.slab
  refine errv_errW h hN h0 h1 ⟨fun l hl hc => ?_, fun l hl hc => ?_, fun l hl hc => ?_⟩ hl hc
  · have W := n1 j hj l hl hc
    refine ⟨EV X √(s / n) j (fun M => tw (Qm M) l), ⟨_, W.bd.sub (Bd.const _)⟩, ?_⟩
    have := W.v
    exact (errv_var_le_V4 hX W.bd).trans (by linarith)
  · exact (n2 j hj l hl hc).trans (by linarith)
  · exact (n3 j hj l hl hc).trans (by linarith)

end Wire

end ModErrVar

section ModCvLW

/-! The generator inside a covariance, at a fixed number of channels. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set
open scoped Matrix.Norms.L2Operator

namespace Wire
variable {N : ℕ} {X : Noise N → TransferMatrix N} {τ : ℝ} {j : ℕ}

theorem Nz_lR {a b : Fin N → ℝ} (ha : ∀ i, |a i| ≤ 1) (hb : ∀ i, |b i| ≤ 1) : Nz (lR a b) := by
  intro d hd
  simp only [lR, List.mem_cons, Option.some.injEq, reduceCtorEq, List.not_mem_nil, or_false,
    false_or] at hd
  rcases hd with hd | hd
  · rw [hd, pi_norm_le_iff_of_nonneg zero_le_one]
    rintro (i | i)
    · simp [dn]
    · simpa [dn] using ha i
  · rw [hd, pi_norm_le_iff_of_nonneg zero_le_one]
    rintro (i | i)
    · simpa [up] using hb i
    · simp [up]

@[simp] theorem cnt_lR (a b : Fin N → ℝ) : cnt (lR a b) = 2 := by simp [lR]

theorem abs_mul_le_one {a b : Fin N → ℝ} (ha : ∀ i, |a i| ≤ 1) (hb : ∀ i, |b i| ≤ 1) (i) :
    |(a * b) i| ≤ 1 := by
  rw [Pi.mul_apply, abs_mul]
  exact (mul_le_mul (ha i) (hb i) (abs_nonneg _) zero_le_one).trans (one_mul 1).le

/-- The coefficient `⟨w a⟩ + E φ (a R w R*)`. -/
noncomputable def kN (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ) (w a : Fin N → ℝ) : ℂ :=
  (wbar (w * a) : ℂ) + aN X τ j (lR a w)

/-- The coefficient `⟨w b⟩ + E φ (w R b R*)`. -/
noncomputable def kN' (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ) (w b : Fin N → ℝ) : ℂ :=
  (wbar (w * b) : ℂ) + aN X τ j (lR w b)

/-- Trace of the two letter word. -/
noncomputable def FF (a b : Fin N → ℝ) (M : TransferMatrix N) : ℂ := tw (Qm M) (lR a b)

theorem Bd_FF {a b : Fin N → ℝ} (ha : ∀ i, |a i| ≤ 1) (hb : ∀ i, |b i| ≤ 1) :
    Bd (FF a b) (2 * N) := Bd_tw (Nz_lR ha hb)

theorem LW_lR {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hN : N ≠ 0) (a b : Fin N → ℝ)
    {M : TransferMatrix N} (hM : PseudoUnitary M) :
    LW X (Qm M) (lR a b)
      = (((1 / N : ℂ) * ((((N * wbar (w * a) : ℝ) : ℂ) + FF a w M)
            * (((N * wbar (w * b) : ℝ) : ℂ) + FF w b M))
          - 2 * wbar w * FF (w * a) b M) - 2 * wbar w * FF a (w * b) M)
        + errW r w (Qm M) (lR a b) := by
  have hN' : (N : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hN
  rw [LW_eq h hN (admQ_Qm hM)]
  congr 1
  have := gg_R (admQ_Qm hM) (wbar w) w a b
  unfold lR
  rw [this, S8_up_wbar, S8_up_wbar]
  unfold fR FF lR ntw
  push_cast
  field_simp

theorem Bd_errW {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hN : N ≠ 0) (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    Bd (fun M => errW r w (Qm M) l) (80 * cnt l + 160 * (cnt l) ^ 2) :=
  ⟨continuous_errW r w l, fun _ hM => errW_norm_le h.r01 h0 h1 hN (admQ_Qm hM) hl⟩

theorem V2_tw_le (hX : Slab X) {m : ℕ} {C : ℝ} (H : WordsV4 X τ j m C)
    {l : List (Option (Chan N → ℂ))} (hl : Nz l) (hc : cnt l ≤ m) :
    V2 X τ j (fun M => tw (Qm M) l) ≤ (1 + C) / 2 := V2_le_V4 hX (H l hl hc)

theorem cv_err {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hN : N ≠ 0) (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {C Cv : ℝ} (H : WordsV4 X τ j 2 C) {l l' : List (Option (Chan N → ℂ))}
    (hl : Nz l) (hl' : Nz l') (hc' : cnt l' ≤ 2)
    (HE : V2 X τ j (fun M => errW r w (Qm M) l) ≤ Cv / N) :
    ‖cv X τ j (fun M => errW r w (Qm M) l) (fun M => tw (Qm M) l')‖
      ≤ (Cv + (1 + C) / 2) / 2 / √N := by
  have hX := h.slab
  have hN' : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero hN
  have hq : 0 < √(N : ℝ) := Real.sqrt_pos.mpr hN'
  have key := cv_weight (τ := τ) (j := j) hX (Bd_errW h hN h0 h1 hl) (Bd_tw hl')
    (a := √(√(N : ℝ))) (Real.sqrt_pos.mpr hq)
  rw [Real.sq_sqrt hq.le] at key
  have v := V2_tw_le hX H hl' hc'
  have e1 : √(N : ℝ) * (Cv / N) = Cv / √N := by
    rw [mul_div_assoc', div_eq_div_iff hN'.ne' hq.ne']
    rw [show √(N : ℝ) * Cv * √N = Cv * (√N * √N) by ring, Real.mul_self_sqrt hN'.le]
  have h2 : √(N : ℝ) * V2 X τ j (fun M => errW r w (Qm M) l) ≤ Cv / √N := by
    rw [← e1]; exact mul_le_mul_of_nonneg_left HE hq.le
  have h3 : V2 X τ j (fun M => tw (Qm M) l') / √N ≤ (1 + C) / 2 / √N :=
    div_le_div_of_nonneg_right v hq.le
  refine key.trans ?_
  have : (Cv + (1 + C) / 2) / 2 / √N = (Cv / √N + (1 + C) / 2 / √N) / 2 := by ring
  rw [this]
  linarith

/-- The covariance of the generator with another word. -/
theorem cov_LW {r : ℝ} {w : Fin N → ℝ} (h : Gen N r w X) (hN : N ≠ 0) (h0 : ∀ i, 0 ≤ w i)
    (h1 : ∀ i, w i ≤ 1) {C Cv : ℝ} (H : WordsV4 X τ j 2 C) {a b a' b' : Fin N → ℝ}
    (ha : ∀ i, |a i| ≤ 1) (hb : ∀ i, |b i| ≤ 1) (ha' : ∀ i, |a' i| ≤ 1) (hb' : ∀ i, |b' i| ≤ 1)
    (HE : V2 X τ j (fun M => errW r w (Qm M) (lR a b)) ≤ Cv / N) :
    ‖cv X τ j (fun M => LW X (Qm M) (lR a b)) (FF a' b')
      - (kN X τ j w a * cv X τ j (FF w b) (FF a' b') + kN' X τ j w b * cv X τ j (FF a w) (FF a' b')
        - 2 * wbar w * cv X τ j (FF (w * a) b) (FF a' b')
        - 2 * wbar w * cv X τ j (FF a (w * b)) (FF a' b'))‖
      ≤ (1 + 3 * C) / N + (Cv + (1 + C) / 2) / 2 / √N := by
  have hX := h.slab
  have hN' : (N : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hN
  have hw : ∀ i, |w i| ≤ 1 := fun i => abs_le.mpr ⟨by linarith [h0 i], h1 i⟩
  have bG := Bd_FF ha' hb'
  have bA := Bd_FF ha hw
  have bB := Bd_FF hw hb
  have b1 := (Bd_FF (abs_mul_le_one hw ha) hb).const_mul (2 * wbar w : ℂ)
  have b2 := (Bd_FF ha (abs_mul_le_one hw hb)).const_mul (2 * wbar w : ℂ)
  have bA' := (Bd.const (N := N) ((N * wbar (w * a) : ℝ) : ℂ)).add bA
  have bB' := (Bd.const (N := N) ((N * wbar (w * b) : ℝ) : ℂ)).add bB
  have bAB := (bA'.mul bB').const_mul (1 / N : ℂ)
  have bE := Bd_errW h hN h0 h1 (Nz_lR ha hb)
  have eA : EV X τ j (fun M => ((N * wbar (w * a) : ℝ) : ℂ) + FF a w M) = N * kN X τ j w a := by
    rw [EV_add (Bd.const _) bA hX, EV_const, kN, aN_eq]
    unfold FF; push_cast; field_simp
  have eB : EV X τ j (fun M => ((N * wbar (w * b) : ℝ) : ℂ) + FF w b M) = N * kN' X τ j w b := by
    rw [EV_add (Bd.const _) bB hX, EV_const, kN', aN_eq]
    unfold FF; push_cast; field_simp
  have cA : cv X τ j (fun M => ((N * wbar (w * a) : ℝ) : ℂ) + FF a w M) (FF a' b')
      = cv X τ j (FF a w) (FF a' b') := by
    rw [cv_add_left hX (Bd.const _) bA bG, cv_const_left, zero_add]
  have cB : cv X τ j (fun M => ((N * wbar (w * b) : ℝ) : ℂ) + FF w b M) (FF a' b')
      = cv X τ j (FF w b) (FF a' b') := by
    rw [cv_add_left hX (Bd.const _) bB bG, cv_const_left, zero_add]
  have e0 := cv_congr (τ := τ) (j := j) hX (g := FF a' b') (g' := FF a' b')
    (fun M hM => LW_lR h hN a b hM) (fun _ _ => rfl)
  rw [e0, cv_add_left hX ((bAB.sub b1).sub b2) bE bG, cv_sub_left hX (bAB.sub b1) b2 bG,
    cv_sub_left hX bAB b1 bG, cv_mul_left, cv_mul_left, cv_mul_left, cv_prod hX bA' bB' bG, cA, cB,
    eA, eB]
  have rem := cv_prod_rem (τ := τ) (j := j) hX bA bB bG
  have remE : EV X τ j (fun M => (((N * wbar (w * a) : ℝ) : ℂ) + FF a w M - N * kN X τ j w a)
        * (((N * wbar (w * b) : ℝ) : ℂ) + FF w b M - N * kN' X τ j w b)
        * (FF a' b' M - EV X τ j (FF a' b')))
      = EV X τ j (fun M => (FF a w M - EV X τ j (FF a w)) * (FF w b M - EV X τ j (FF w b))
        * (FF a' b' M - EV X τ j (FF a' b'))) := by
    congr 1; funext M
    rw [← eA, ← eB, EV_add (Bd.const _) bA hX, EV_add (Bd.const _) bB hX, EV_const, EV_const]
    ring
  rw [remE]
  have v1 : V4 X τ j (FF a w) ≤ C := (H _ (Nz_lR ha hw) (by simp)).v
  have v2 : V4 X τ j (FF w b) ≤ C := (H _ (Nz_lR hw hb) (by simp)).v
  have v3 : V4 X τ j (FF a' b') ≤ C := (H _ (Nz_lR ha' hb') (by simp)).v
  have err := cv_err h hN h0 h1 H (Nz_lR ha hb) (Nz_lR ha' hb') (by simp) HE
  obtain ⟨R, hR⟩ : ∃ R, R = EV X τ j (fun M => (FF a w M - EV X τ j (FF a w))
    * (FF w b M - EV X τ j (FF w b)) * (FF a' b' M - EV X τ j (FF a' b'))) := ⟨_, rfl⟩
  rw [← hR] at rem ⊢
  have split : (1 / N : ℂ) * (N * kN X τ j w a * cv X τ j (FF w b) (FF a' b')
        + N * kN' X τ j w b * cv X τ j (FF a w) (FF a' b') + R)
        - 2 * wbar w * cv X τ j (FF (w * a) b) (FF a' b')
        - 2 * wbar w * cv X τ j (FF a (w * b)) (FF a' b')
        + cv X τ j (fun M => errW r w (Qm M) (lR a b)) (FF a' b')
        - (kN X τ j w a * cv X τ j (FF w b) (FF a' b')
          + kN' X τ j w b * cv X τ j (FF a w) (FF a' b')
          - 2 * wbar w * cv X τ j (FF (w * a) b) (FF a' b')
          - 2 * wbar w * cv X τ j (FF a (w * b)) (FF a' b'))
      = (1 / N : ℂ) * R + cv X τ j (fun M => errW r w (Qm M) (lR a b)) (FF a' b') := by
    field_simp; ring
  rw [split]
  refine (norm_add_le _ _).trans (add_le_add ?_ err)
  rw [norm_mul, norm_div, norm_one, Complex.norm_natCast, one_div, inv_mul_eq_div]
  exact div_le_div_of_nonneg_right (rem.trans (by linarith)) (Nat.cast_nonneg N)

end Wire

end ModCvLW

section ModAnaDefs

/-! Interface of the analytic part: the limit functionals (after `n → ∞`, `N → ∞`) on `[0,s]`. -/

open Set Filter Topology

namespace Ana

variable {K : Type*} [TopologicalSpace K] [CompactSpace K]

/-- The generator `𝒦 d = w (κ(d) - 2 w̄ d)`. -/
noncomputable def Kop (w : C(K, ℝ)) (wb : ℝ) (kap : C(K, ℝ) → ℝ) (d : C(K, ℝ)) : C(K, ℝ) :=
  w * (ContinuousMap.const K (kap d) - (2 * wb) • d)

/-- First level: the classical transport functionals. `l t d = φ_t(d T)`,
`kap t d = ⟨w d⟩ + φ_t(w R d R*)`. -/
structure Sys1 (w : C(K, ℝ)) (w0 w1 : ℝ) (s : ℝ) (av : C(K, ℝ) → ℝ)
    (l kap : ℝ → C(K, ℝ) → ℝ) : Prop where
  s_nonneg : 0 ≤ s
  w0_pos : 0 < w0
  w_ge : ∀ x, w0 ≤ w x
  w_le : ∀ x, w x ≤ w1
  av_add : ∀ d e, av (d + e) = av d + av e
  av_smul : ∀ (c : ℝ) d, av (c • d) = c * av d
  av_one : av 1 = 1
  av_nonneg : ∀ d, 0 ≤ d → 0 ≤ av d
  l_add : ∀ t ∈ Icc 0 s, ∀ d e, l t (d + e) = l t d + l t e
  l_smul : ∀ t ∈ Icc 0 s, ∀ (c : ℝ) d, l t (c • d) = c * l t d
  l_nonneg : ∀ t ∈ Icc 0 s, ∀ d, 0 ≤ d → 0 ≤ l t d
  l_le : ∀ t ∈ Icc 0 s, ∀ d, 0 ≤ d → l t d ≤ av d
  l_zero : ∀ d, l 0 d = av d
  kap_add : ∀ t ∈ Icc 0 s, ∀ d e, kap t (d + e) = kap t d + kap t e
  kap_smul : ∀ t ∈ Icc 0 s, ∀ (c : ℝ) d, kap t (c • d) = c * kap t d
  kap_ge : ∀ t ∈ Icc 0 s, ∀ d, 0 ≤ d → w0 * av d ≤ kap t d
  kap_le : ∀ t ∈ Icc 0 s, ∀ d, 0 ≤ d → kap t d ≤ 2 * w1 * av d
  kap_one : ∀ t ∈ Icc 0 s, kap t 1 = 2 * av w - l t w
  kap_cont : ∀ d, ContinuousOn (fun t => kap t d) (Icc 0 s)
  l_deriv : ∀ t ∈ Icc 0 s, ∀ d,
    HasDerivWithinAt (fun r => l r d) (l t w * kap t d - 2 * av w * l t (w * d)) (Icc 0 s) t

/-- Second and third level. `Th t d e = φ_t(d T e T)`, `y3 = φ(T³)`, `x3 = φ(w T³)`,
`q = φ(w R T w T R*)`. -/
structure Sys2 (w : C(K, ℝ)) (w0 w1 : ℝ) (s C0 : ℝ) (av : C(K, ℝ) → ℝ)
    (l kap : ℝ → C(K, ℝ) → ℝ) (Th : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ) (y3 x3 q : ℝ → ℝ) : Prop
    extends Sys1 w w0 w1 s av l kap where
  Th_add_left : ∀ t ∈ Icc 0 s, ∀ d d' e, Th t (d + d') e = Th t d e + Th t d' e
  Th_add_right : ∀ t ∈ Icc 0 s, ∀ d e e', Th t d (e + e') = Th t d e + Th t d e'
  Th_smul_left : ∀ t ∈ Icc 0 s, ∀ (c : ℝ) d e, Th t (c • d) e = c * Th t d e
  Th_smul_right : ∀ t ∈ Icc 0 s, ∀ (c : ℝ) d e, Th t d (c • e) = c * Th t d e
  Th_comm : ∀ t ∈ Icc 0 s, ∀ d e, Th t d e = Th t e d
  Th_bound : ∀ t ∈ Icc 0 s, ∀ d e, |Th t d e| ≤ ‖d‖ * ‖e‖ * l t 1
  Th_deriv : ∀ d e, ∃ rho : ℝ → ℝ,
    (∀ t ∈ Icc 0 s, |rho t| ≤ C0 * ‖d‖ * ‖e‖ * (l t 1) ^ 2) ∧
    ∀ t ∈ Icc 0 s, HasDerivWithinAt (fun r => Th r d e)
      (Th t (Kop w (av w) (kap t) d) e + Th t d (Kop w (av w) (kap t) e) + rho t) (Icc 0 s) t
  y2_deriv : ∀ t ∈ Icc 0 s, HasDerivWithinAt (fun r => Th r 1 1)
    (2 * (l t w) ^ 2 - 4 * l t w * Th t w 1) (Icc 0 s) t
  y3_bound : ∀ t ∈ Icc 0 s, |y3 t| ≤ l t 1
  y3_deriv : ∀ t ∈ Icc 0 s, HasDerivWithinAt y3
    (6 * l t w * Th t w 1 - 6 * l t w * x3 t - 3 * (Th t w 1) ^ 2) (Icc 0 s) t
  x3_cs : ∀ t ∈ Icc 0 s, ∀ om : ℝ, (x3 t - om * y3 t) ^ 2 ≤
    Th t (w - ContinuousMap.const K om) (w - ContinuousMap.const K om) * l t 1
  q_cs : ∀ t ∈ Icc 0 s, ∀ om : ℝ, |q t - om ^ 2 * (Th t 1 1 - y3 t)| ≤
    2 * |om| * √(l t 1 * Th t (w - ContinuousMap.const K om) (w - ContinuousMap.const K om))
      + Th t (w - ContinuousMap.const K om) (w - ContinuousMap.const K om)

/-- Covariance level. `c t d1 d2 d3 d4 = lim Cov(Tr D1 R D2 R*, Tr D3 R D4 R*)`; `gam` is the limit
of the carré du champ. -/
structure Sys3 (w : C(K, ℝ)) (w0 w1 : ℝ) (s C0 bt : ℝ) (av : C(K, ℝ) → ℝ)
    (l kap : ℝ → C(K, ℝ) → ℝ) (Th : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ) (y3 x3 q : ℝ → ℝ)
    (gam c : ℝ → C(K, ℝ) → C(K, ℝ) → C(K, ℝ) → C(K, ℝ) → ℝ) : Prop
    extends Sys2 w w0 w1 s C0 av l kap Th y3 x3 q where
  bt_pos : 0 < bt
  gam_add1 : ∀ t ∈ Icc 0 s, ∀ a a' b d e, gam t (a + a') b d e = gam t a b d e + gam t a' b d e
  gam_add2 : ∀ t ∈ Icc 0 s, ∀ a b b' d e, gam t a (b + b') d e = gam t a b d e + gam t a b' d e
  gam_add3 : ∀ t ∈ Icc 0 s, ∀ a b d d' e, gam t a b (d + d') e = gam t a b d e + gam t a b d' e
  gam_add4 : ∀ t ∈ Icc 0 s, ∀ a b d e e', gam t a b d (e + e') = gam t a b d e + gam t a b d e'
  gam_smul1 : ∀ t ∈ Icc 0 s, ∀ (r : ℝ) a b d e, gam t (r • a) b d e = r * gam t a b d e
  gam_smul2 : ∀ t ∈ Icc 0 s, ∀ (r : ℝ) a b d e, gam t a (r • b) d e = r * gam t a b d e
  gam_smul3 : ∀ t ∈ Icc 0 s, ∀ (r : ℝ) a b d e, gam t a b (r • d) e = r * gam t a b d e
  gam_smul4 : ∀ t ∈ Icc 0 s, ∀ (r : ℝ) a b d e, gam t a b d (r • e) = r * gam t a b d e
  gam_bound : ∀ t ∈ Icc 0 s, ∀ a b d e, |gam t a b d e| ≤ C0 * ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖
  gam_one_right : ∀ t ∈ Icc 0 s, ∀ a b, |gam t a b 1 1| ≤ C0 * ‖a‖ * ‖b‖ * l t 1
  gam_one_left : ∀ t ∈ Icc 0 s, ∀ d e, |gam t 1 1 d e| ≤ C0 * ‖d‖ * ‖e‖ * l t 1
  gam_ones : ∀ t ∈ Icc 0 s, gam t 1 1 1 1 = 4 / bt * q t
  c_add1 : ∀ t ∈ Icc 0 s, ∀ a a' b d e, c t (a + a') b d e = c t a b d e + c t a' b d e
  c_add2 : ∀ t ∈ Icc 0 s, ∀ a b b' d e, c t a (b + b') d e = c t a b d e + c t a b' d e
  c_add3 : ∀ t ∈ Icc 0 s, ∀ a b d d' e, c t a b (d + d') e = c t a b d e + c t a b d' e
  c_add4 : ∀ t ∈ Icc 0 s, ∀ a b d e e', c t a b d (e + e') = c t a b d e + c t a b d e'
  c_smul1 : ∀ t ∈ Icc 0 s, ∀ (r : ℝ) a b d e, c t (r • a) b d e = r * c t a b d e
  c_smul2 : ∀ t ∈ Icc 0 s, ∀ (r : ℝ) a b d e, c t a (r • b) d e = r * c t a b d e
  c_smul3 : ∀ t ∈ Icc 0 s, ∀ (r : ℝ) a b d e, c t a b (r • d) e = r * c t a b d e
  c_smul4 : ∀ t ∈ Icc 0 s, ∀ (r : ℝ) a b d e, c t a b d (r • e) = r * c t a b d e
  /-- some bound, whose constant may depend on `s` -/
  c_bound : ∃ B : ℝ, ∀ t ∈ Icc 0 s, ∀ a b d e, |c t a b d e| ≤ B * ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖
  c_zero : ∀ a b d e, c 0 a b d e = 0
  c_deriv : ∀ t ∈ Icc 0 s, ∀ a b d e, HasDerivWithinAt (fun r => c r a b d e)
    (c t (Kop w (av w) (kap t) a) b d e + c t a (Kop w (av w) (kap t) b) d e
      + c t a b (Kop w (av w) (kap t) d) e + c t a b d (Kop w (av w) (kap t) e)
      + gam t a b d e) (Icc 0 s) t

/-- `p` solves the backward equation `p' = -𝒦_t p` on `[0,t0]` with `p t0 = D`. -/
def IsBackward (w : C(K, ℝ)) (av : C(K, ℝ) → ℝ) (kap : ℝ → C(K, ℝ) → ℝ) (t0 : ℝ) (D : C(K, ℝ))
    (p : ℝ → C(K, ℝ)) : Prop :=
  p t0 = D ∧ ∀ t ∈ Icc 0 t0, HasDerivWithinAt p (-(Kop w (av w) (kap t) (p t))) (Icc 0 t0) t

end Ana

end ModAnaDefs

section ModLimSys2

/-! The limiting word functionals satisfy the structure `Ana.Sys2`. The main result is
`LimState.sys2`; all helpers carry the prefix `ls`.

Method. `φ t` lies in the closure of the set `StateSet K` of the word functionals of all states, for
the product topology, so every closed condition on finitely many values that holds for all states
holds for `φ t` (`ls_transfer`, `ls_transfer_eq`, `ls_transfer_le`, and `ls_transfer_GG` for
identities that contain the generator). In this way the facts of the files on single states and on
the generator become statements on every `f ∈ closure (StateSet K)`. The remaining input is the
equation, the exchange of the two halves and the words without letter `Q` in `LimState`.

In the comments `φ (d T)` etc. are the functionals built from words with `T = 1 - Q²`; `d⁺` and `d⁻`
are the decorations `upC d` and `dnC d`. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set

namespace Wire

/-! ### Continuity in the word functional -/

section formal
variable {α β X : Type*} [TopologicalSpace X]

theorem ls_continuous_splitQ {F : X → List (Option α) → List (Option α) → ℂ}
    (h : ∀ a b, Continuous fun x => F x a b) (l : List (Option α)) :
    Continuous fun x => splitQ (F x) l := by
  induction l generalizing F with
  | nil => simpa only [splitQ] using continuous_const
  | cons a l ih =>
      cases a with
      | none =>
          simp only [splitQ]
          exact (h _ _).add (ih fun a b => h _ _)
      | some d =>
          simp only [splitQ]
          exact ih fun a b => h _ _

/-- The generator depends continuously on the parameter `wb` and on the word functional. -/
theorem ls_continuous_GG {wb : X → ℂ} (hwb : Continuous wb) (dS dW : α)
    {φ : X → List (Option α) → ℂ} (hφ : ∀ l, Continuous fun x => φ x l) (l : List (Option α)) :
    Continuous fun x => GG (wb x) dS dW (φ x) l := by
  have hO : ∀ e₁ e₂ d y, Continuous fun x => Om (φ x) e₁ e₂ d y := fun e₁ e₂ d y => by
    unfold Om; fun_prop
  have hP : ∀ y z, Continuous fun x => pairG (φ x) dS dW y z := fun y z => by
    unfold pairG; fun_prop
  have hS : ∀ y, Continuous fun x => singG (φ x) dW y := fun y => by
    unfold singG; fun_prop
  unfold GG
  exact ((hwb.neg.mul (ls_continuous_splitQ (fun a b => hS _) l))).sub
    (continuous_const.mul (ls_continuous_splitQ (fun a b => ls_continuous_splitQ
      (fun a' b' => hP _ _) b) l))

variable {φ : X → List (Option α) → ℂ}

theorem ls_continuous_fT1 (hφ : ∀ l, Continuous fun x => φ x l) (d : α) :
    Continuous fun x => fT1 (φ x) d := by unfold fT1; fun_prop

theorem ls_continuous_fT2 (hφ : ∀ l, Continuous fun x => φ x l) (d e : α) :
    Continuous fun x => fT2 (φ x) d e := by unfold fT2; fun_prop

theorem ls_continuous_fT3 (hφ : ∀ l, Continuous fun x => φ x l) (d : α) :
    Continuous fun x => fT3 (φ x) d := by unfold fT3; fun_prop

theorem ls_continuous_fR (hφ : ∀ l, Continuous fun x => φ x l) (a b : α) :
    Continuous fun x => fR (φ x) a b := by unfold fR; fun_prop

theorem ls_continuous_fU1 (hφ : ∀ l, Continuous fun x => φ x l) (d w e : α) :
    Continuous fun x => fU1 (φ x) d w e := by unfold fU1; fun_prop

theorem ls_continuous_fU2 (hφ : ∀ l, Continuous fun x => φ x l) (d e w : α) :
    Continuous fun x => fU2 (φ x) d e w := by unfold fU2; fun_prop

theorem ls_continuous_fq (hφ : ∀ l, Continuous fun x => φ x l) (a b : α) :
    Continuous fun x => fq (φ x) a b := by unfold fq; fun_prop

end formal

/-! ### Change of alphabet in the functionals -/

section mapped
variable {α β : Type*} (φ : List (Option β) → ℂ) (g : α → β)

theorem ls_fT1_map (d : α) : fT1 (fun l => φ (mapW g l)) d = fT1 φ (g d) := rfl
theorem ls_fT2_map (d e : α) : fT2 (fun l => φ (mapW g l)) d e = fT2 φ (g d) (g e) := rfl
theorem ls_fT3_map (d : α) : fT3 (fun l => φ (mapW g l)) d = fT3 φ (g d) := rfl
theorem ls_fR_map (a b : α) : fR (fun l => φ (mapW g l)) a b = fR φ (g a) (g b) := rfl
theorem ls_fU1_map (d w e : α) :
    fU1 (fun l => φ (mapW g l)) d w e = fU1 φ (g d) (g w) (g e) := rfl
theorem ls_fU2_map (d e w : α) :
    fU2 (fun l => φ (mapW g l)) d e w = fU2 φ (g d) (g e) (g w) := rfl
theorem ls_fq_map (a b : α) : fq (fun l => φ (mapW g l)) a b = fq φ (g a) (g b) := rfl

end mapped

/-! ### Transfer from states to their closure -/

section closure
variable {K : Type*} [TopologicalSpace K]

/-- Transfer principle: a closed condition on word functionals that holds for all states holds for
all functionals in the closure of the set of states. -/
theorem ls_transfer {P : (List (Option (Deco K)) → ℂ) → Prop} (hc : IsClosed {f | P f})
    (h : ∀ (N : ℕ) (p : Fin N → K) (Q : TransferMatrix N), N ≠ 0 → AdmQ Q →
      P fun l => ntw Q (mapW (smp p) l))
    {f : List (Option (Deco K)) → ℂ} (hf : f ∈ closure (StateSet K)) : P f := by
  refine closure_minimal (s := StateSet K) (t := {f | P f}) ?_ hc hf
  rintro _ ⟨N, p, Q, hN, hQ, rfl⟩
  exact h N p Q hN hQ

/-- Transfer of an identity. -/
theorem ls_transfer_eq {Y : Type*} [TopologicalSpace Y] [T2Space Y]
    {F G : (List (Option (Deco K)) → ℂ) → Y} (hF : Continuous F) (hG : Continuous G)
    (h : ∀ (N : ℕ) (p : Fin N → K) (Q : TransferMatrix N), N ≠ 0 → AdmQ Q →
      F (fun l => ntw Q (mapW (smp p) l)) = G fun l => ntw Q (mapW (smp p) l))
    {f : List (Option (Deco K)) → ℂ} (hf : f ∈ closure (StateSet K)) : F f = G f :=
  ls_transfer (P := fun f => F f = G f) (isClosed_eq hF hG) h hf

/-- Transfer of an inequality. -/
theorem ls_transfer_le {F G : (List (Option (Deco K)) → ℂ) → ℝ} (hF : Continuous F)
    (hG : Continuous G)
    (h : ∀ (N : ℕ) (p : Fin N → K) (Q : TransferMatrix N), N ≠ 0 → AdmQ Q →
      F (fun l => ntw Q (mapW (smp p) l)) ≤ G fun l => ntw Q (mapW (smp p) l))
    {f : List (Option (Deco K)) → ℂ} (hf : f ∈ closure (StateSet K)) : F f ≤ G f :=
  ls_transfer (P := fun f => F f ≤ G f) (isClosed_le hF hG) h hf

/-- The generator on the functional of a state, for limit decorations. -/
theorem ls_GG_state {N : ℕ} (p : Fin N → K) (Q : TransferMatrix N) (w : C(K, ℝ)) :
    GG (ntw Q (mapW (smp p) [some (upC w)])) (dSC w) (dWC w) (fun l => ntw Q (mapW (smp p) l))
      = fun l => GG (wbar (fun i => w (p i)) : ℂ) (dS fun i => w (p i)) (dW fun i => w (p i))
          (ntw Q) (mapW (smp p) l) := by
  funext l
  rw [← GG_mapW, smp_dSC, smp_dWC, mapW_some, mapW_nil, smp_upC, S8_up_wbar]

/-! ### Decorations -/

theorem ls_upC_add (d e : C(K, ℝ)) : upC (d + e) = upC d + upC e := by
  ext c; rcases c with c | c <;> simp [upC]

theorem ls_upC_smul (c : ℝ) (d : C(K, ℝ)) : upC (c • d) = c • upC d := by
  ext c; rcases c with c | c <;> simp [upC]

theorem ls_dnC_add (d e : C(K, ℝ)) : dnC (d + e) = dnC d + dnC e := by
  ext c; rcases c with c | c <;> simp [dnC]

theorem ls_dnC_smul (c : ℝ) (d : C(K, ℝ)) : dnC (c • d) = c • dnC d := by
  ext c; rcases c with c | c <;> simp [dnC]

theorem ls_smp_add {N : ℕ} (p : Fin N → K) (d e : Deco K) :
    smp p (d + e) = smp p d + smp p e := by
  funext c; simp [smp]

theorem ls_smp_smul {N : ℕ} (p : Fin N → K) (c : ℝ) (d : Deco K) :
    smp p (c • d) = (c : ℂ) • smp p d := by
  funext i; simp [smp]

/-! ### Algebra of words for functionals in the closure -/

variable {f : List (Option (Deco K)) → ℂ}

/-- Additivity in one decoration. -/
theorem ls_add (hf : f ∈ closure (StateSet K)) (a b : List (Option (Deco K))) (d e : Deco K) :
    f (a ++ some (d + e) :: b) = f (a ++ some d :: b) + f (a ++ some e :: b) := by
  refine ls_transfer_eq (F := fun f => f (a ++ some (d + e) :: b))
    (G := fun f => f (a ++ some d :: b) + f (a ++ some e :: b)) (by fun_prop) (by fun_prop)
    (fun N p Q _ _ => ?_) hf
  simp only [mapW_append, mapW_some, ls_smp_add]
  exact ntw_add Q _ _ _ _

/-- Homogeneity in one decoration. -/
theorem ls_smul (hf : f ∈ closure (StateSet K)) (a b : List (Option (Deco K))) (c : ℝ)
    (d : Deco K) : f (a ++ some (c • d) :: b) = c * f (a ++ some d :: b) := by
  refine ls_transfer_eq (F := fun f => f (a ++ some (c • d) :: b))
    (G := fun f => c * f (a ++ some d :: b)) (by fun_prop) (by fun_prop)
    (fun N p Q _ _ => ?_) hf
  simp only [mapW_append, mapW_some, ls_smp_smul]
  exact ntw_smul Q _ _ _ _

/-- Cyclicity. -/
theorem ls_rotate (hf : f ∈ closure (StateSet K)) (a b : List (Option (Deco K))) :
    f (a ++ b) = f (b ++ a) := by
  refine ls_transfer_eq (F := fun f => f (a ++ b)) (G := fun f => f (b ++ a)) (by fun_prop)
    (by fun_prop) (fun N p Q _ _ => ?_) hf
  simp only [mapW_append]
  exact ntw_rotate Q _ _

/-! ### Multilinearity of the functionals in the decorations -/

theorem ls_fT1_add (hf : f ∈ closure (StateSet K)) (d e : Deco K) :
    fT1 f (d + e) = fT1 f d + fT1 f e := by
  have h1 := ls_add hf [] [] d e
  have h2 := ls_add hf [] [none, none] d e
  simp only [List.nil_append] at h1 h2
  unfold fT1; rw [h1, h2]; ring

theorem ls_fT1_smul (hf : f ∈ closure (StateSet K)) (c : ℝ) (d : Deco K) :
    fT1 f (c • d) = c * fT1 f d := by
  have h1 := ls_smul hf [] [] c d
  have h2 := ls_smul hf [] [none, none] c d
  simp only [List.nil_append] at h1 h2
  unfold fT1; rw [h1, h2]; ring

theorem ls_fT2_symm (hf : f ∈ closure (StateSet K)) (d e : Deco K) : fT2 f d e = fT2 f e d :=
  ls_transfer_eq (F := fun f => fT2 f d e) (G := fun f => fT2 f e d)
    (ls_continuous_fT2 continuous_apply _ _) (ls_continuous_fT2 continuous_apply _ _)
    (fun _ p Q _ _ => S0_fT2_symm Q (smp p d) (smp p e)) hf

theorem ls_fT2_add_left (hf : f ∈ closure (StateSet K)) (d d' e : Deco K) :
    fT2 f (d + d') e = fT2 f d e + fT2 f d' e := by
  have h1 := ls_add hf [] [some e] d d'
  have h2 := ls_add hf [] [none, none, some e] d d'
  have h3 := ls_add hf [] [some e, none, none] d d'
  have h4 := ls_add hf [] [none, none, some e, none, none] d d'
  simp only [List.nil_append] at h1 h2 h3 h4
  unfold fT2; rw [h1, h2, h3, h4]; ring

theorem ls_fT2_smul_left (hf : f ∈ closure (StateSet K)) (c : ℝ) (d e : Deco K) :
    fT2 f (c • d) e = c * fT2 f d e := by
  have h1 := ls_smul hf [] [some e] c d
  have h2 := ls_smul hf [] [none, none, some e] c d
  have h3 := ls_smul hf [] [some e, none, none] c d
  have h4 := ls_smul hf [] [none, none, some e, none, none] c d
  simp only [List.nil_append] at h1 h2 h3 h4
  unfold fT2; rw [h1, h2, h3, h4]; ring

theorem ls_fT2_add_right (hf : f ∈ closure (StateSet K)) (d e e' : Deco K) :
    fT2 f d (e + e') = fT2 f d e + fT2 f d e' := by
  rw [ls_fT2_symm hf, ls_fT2_add_left hf, ls_fT2_symm hf e, ls_fT2_symm hf e']

theorem ls_fT2_smul_right (hf : f ∈ closure (StateSet K)) (c : ℝ) (d e : Deco K) :
    fT2 f d (c • e) = c * fT2 f d e := by
  rw [ls_fT2_symm hf, ls_fT2_smul_left hf, ls_fT2_symm hf e]

theorem ls_fT3_add (hf : f ∈ closure (StateSet K)) (d e : Deco K) :
    fT3 f (d + e) = fT3 f d + fT3 f e := by
  have h1 := ls_add hf [] [] d e
  have h2 := ls_add hf [] [none, none] d e
  have h3 := ls_add hf [] [none, none, none, none] d e
  have h4 := ls_add hf [] [none, none, none, none, none, none] d e
  simp only [List.nil_append] at h1 h2 h3 h4
  unfold fT3; rw [h1, h2, h3, h4]; ring

theorem ls_fT3_smul (hf : f ∈ closure (StateSet K)) (c : ℝ) (d : Deco K) :
    fT3 f (c • d) = c * fT3 f d := by
  have h1 := ls_smul hf [] [] c d
  have h2 := ls_smul hf [] [none, none] c d
  have h3 := ls_smul hf [] [none, none, none, none] c d
  have h4 := ls_smul hf [] [none, none, none, none, none, none] c d
  simp only [List.nil_append] at h1 h2 h3 h4
  unfold fT3; rw [h1, h2, h3, h4]; ring

theorem ls_fR_add_left (hf : f ∈ closure (StateSet K)) (a a' b : Deco K) :
    fR f (a + a') b = fR f a b + fR f a' b :=
  ls_add hf [] [none, some b, none] a a'

theorem ls_fR_smul_left (hf : f ∈ closure (StateSet K)) (c : ℝ) (a b : Deco K) :
    fR f (c • a) b = c * fR f a b :=
  ls_smul hf [] [none, some b, none] c a

theorem ls_fR_add_right (hf : f ∈ closure (StateSet K)) (a b b' : Deco K) :
    fR f a (b + b') = fR f a b + fR f a b' :=
  ls_add hf [some a, none] [none] b b'

theorem ls_fR_smul_right (hf : f ∈ closure (StateSet K)) (c : ℝ) (a b : Deco K) :
    fR f a (c • b) = c * fR f a b :=
  ls_smul hf [some a, none] [none] c b

theorem ls_fU1_smul_left (hf : f ∈ closure (StateSet K)) (c : ℝ) (d w e : Deco K) :
    fU1 f (c • d) w e = c * fU1 f d w e := by
  have h1 := ls_smul hf [] [none, some w, none, some e] c d
  have h2 := ls_smul hf [] [none, some w, none, some e, none, none] c d
  simp only [List.nil_append] at h1 h2
  unfold fU1; rw [h1, h2]; ring

theorem ls_fU1_smul_right (hf : f ∈ closure (StateSet K)) (c : ℝ) (d w e : Deco K) :
    fU1 f d w (c • e) = c * fU1 f d w e := by
  have h1 := ls_smul hf [some d, none, some w, none] [] c e
  have h2 := ls_smul hf [some d, none, some w, none] [none, none] c e
  simp only [List.cons_append, List.nil_append] at h1 h2
  unfold fU1; rw [h1, h2]; ring

/-- The two functionals of the remainder in the equation for `fT2` agree up to a rotation. -/
theorem ls_fU2_eq (hf : f ∈ closure (StateSet K)) (d e w : Deco K) :
    fU2 f d e w = fU1 f e w d := by
  have h1 := ls_rotate hf [some d] [some e, none, some w, none]
  have h2 := ls_rotate hf [some d, none, none] [some e, none, some w, none]
  simp only [List.cons_append, List.nil_append] at h1 h2
  unfold fU1 fU2; rw [h1, h2]

/-! ### Reality -/

theorem ls_continuous_re {X : Type*} [TopologicalSpace X] {F : X → ℂ} (h : Continuous F) :
    Continuous fun x => (F x).re := Complex.continuous_re.comp h

theorem ls_continuous_im {X : Type*} [TopologicalSpace X] {F : X → ℂ} (h : Continuous F) :
    Continuous fun x => (F x).im := Complex.continuous_im.comp h

theorem ls_im_fT1_up (hf : f ∈ closure (StateSet K)) (d : C(K, ℝ)) :
    (fT1 f (upC d)).im = 0 :=
  ls_transfer_eq (F := fun f => (fT1 f (upC d)).im) (G := fun _ => 0)
    (ls_continuous_im (ls_continuous_fT1 continuous_apply _)) continuous_const
    (fun N p Q _ hQ => by rw [ls_fT1_map, smp_upC]; exact S0_im_fT1_up hQ _) hf

theorem ls_im_fT1_dn (hf : f ∈ closure (StateSet K)) (d : C(K, ℝ)) :
    (fT1 f (dnC d)).im = 0 :=
  ls_transfer_eq (F := fun f => (fT1 f (dnC d)).im) (G := fun _ => 0)
    (ls_continuous_im (ls_continuous_fT1 continuous_apply _)) continuous_const
    (fun N p Q _ hQ => by rw [ls_fT1_map, smp_dnC]; exact S0_im_fT1_dn hQ _) hf

theorem ls_im_fT2_up (hf : f ∈ closure (StateSet K)) (d e : C(K, ℝ)) :
    (fT2 f (upC d) (upC e)).im = 0 :=
  ls_transfer_eq (F := fun f => (fT2 f (upC d) (upC e)).im) (G := fun _ => 0)
    (ls_continuous_im (ls_continuous_fT2 continuous_apply _ _)) continuous_const
    (fun N p Q _ hQ => by rw [ls_fT2_map, smp_upC, smp_upC]; exact S0_im_fT2_up hQ _ _) hf

theorem ls_im_fT2_dn (hf : f ∈ closure (StateSet K)) (d e : C(K, ℝ)) :
    (fT2 f (dnC d) (dnC e)).im = 0 :=
  ls_transfer_eq (F := fun f => (fT2 f (dnC d) (dnC e)).im) (G := fun _ => 0)
    (ls_continuous_im (ls_continuous_fT2 continuous_apply _ _)) continuous_const
    (fun N p Q _ hQ => by rw [ls_fT2_map, smp_dnC, smp_dnC]; exact S0_im_fT2_dn hQ _ _) hf

theorem ls_im_fT3_up (hf : f ∈ closure (StateSet K)) (d : C(K, ℝ)) :
    (fT3 f (upC d)).im = 0 :=
  ls_transfer_eq (F := fun f => (fT3 f (upC d)).im) (G := fun _ => 0)
    (ls_continuous_im (ls_continuous_fT3 continuous_apply _)) continuous_const
    (fun N p Q _ hQ => by rw [ls_fT3_map, smp_upC]; exact S0_im_fT3_up hQ _) hf

theorem ls_im_fT3_dn (hf : f ∈ closure (StateSet K)) (d : C(K, ℝ)) :
    (fT3 f (dnC d)).im = 0 :=
  ls_transfer_eq (F := fun f => (fT3 f (dnC d)).im) (G := fun _ => 0)
    (ls_continuous_im (ls_continuous_fT3 continuous_apply _)) continuous_const
    (fun N p Q _ hQ => by rw [ls_fT3_map, smp_dnC]; exact S0_im_fT3_dn hQ _) hf

theorem ls_im_fR (hf : f ∈ closure (StateSet K)) (d e : C(K, ℝ)) :
    (fR f (dnC d) (upC e)).im = 0 :=
  ls_transfer_eq (F := fun f => (fR f (dnC d) (upC e)).im) (G := fun _ => 0)
    (ls_continuous_im (ls_continuous_fR continuous_apply _ _)) continuous_const
    (fun N p Q _ hQ => by rw [ls_fR_map, smp_dnC, smp_upC]; exact S0_im_fR hQ _ _) hf

theorem ls_im_fq (hf : f ∈ closure (StateSet K)) (d e : C(K, ℝ)) :
    (fq f (dnC d) (upC e)).im = 0 :=
  ls_transfer_eq (F := fun f => (fq f (dnC d) (upC e)).im) (G := fun _ => 0)
    (ls_continuous_im (ls_continuous_fq continuous_apply _ _)) continuous_const
    (fun N p Q _ hQ => by rw [ls_fq_map, smp_dnC, smp_upC]; exact S0_im_fq hQ _ _) hf

theorem ls_im_len0_up (hf : f ∈ closure (StateSet K)) (d : C(K, ℝ)) :
    (f [some (upC d)]).im = 0 :=
  ls_transfer_eq (F := fun f => (f [some (upC d)]).im) (G := fun _ => 0)
    (ls_continuous_im (continuous_apply _)) continuous_const
    (fun N p Q _ _ => by
      simp only [mapW_some, mapW_nil, smp_upC]; exact S0_im_ntw_up Q _) hf

theorem ls_im_len0_dn (hf : f ∈ closure (StateSet K)) (d : C(K, ℝ)) :
    (f [some (dnC d)]).im = 0 :=
  ls_transfer_eq (F := fun f => (f [some (dnC d)]).im) (G := fun _ => 0)
    (ls_continuous_im (continuous_apply _)) continuous_const
    (fun N p Q _ _ => by
      simp only [mapW_some, mapW_nil, smp_dnC]; exact S0_im_ntw_dn Q _) hf

/-! ### Inequalities -/

/-- `0 ≤ φ (d T)` for `0 ≤ d`. -/
theorem ls_S1_nonneg (hf : f ∈ closure (StateSet K)) {d : C(K, ℝ)} (hd : ∀ x, 0 ≤ d x) :
    0 ≤ (fT1 f (upC d)).re :=
  ls_transfer_le (F := fun _ => 0) (G := fun f => (fT1 f (upC d)).re) continuous_const
    (ls_continuous_re (ls_continuous_fT1 continuous_apply _))
    (fun N p Q _ hQ => by
      rw [ls_fT1_map, smp_upC]; exact (S1_fT1_up hQ fun i => hd (p i)).1) hf

/-- `φ (d T) ≤ φ d` for `0 ≤ d`. -/
theorem ls_S1_le (hf : f ∈ closure (StateSet K)) {d : C(K, ℝ)} (hd : ∀ x, 0 ≤ d x) :
    (fT1 f (upC d)).re ≤ (f [some (upC d)]).re :=
  ls_transfer_le (F := fun f => (fT1 f (upC d)).re) (G := fun f => (f [some (upC d)]).re)
    (ls_continuous_re (ls_continuous_fT1 continuous_apply _))
    (ls_continuous_re (continuous_apply _))
    (fun N p Q _ hQ => by
      simp only [ls_fT1_map, mapW_some, mapW_nil, smp_upC]
      exact (S1_fT1_up hQ fun i => hd (p i)).2) hf

/-- `0 ≤ φ (w Q d Q)` for `0 ≤ d` and `0 ≤ w ≤ 1`. -/
theorem ls_S2_nonneg (hf : f ∈ closure (StateSet K)) {d w : C(K, ℝ)} (hd : ∀ x, 0 ≤ d x)
    (hw : ∀ x, 0 ≤ w x ∧ w x ≤ 1) : 0 ≤ (fR f (dnC w) (upC d)).re :=
  ls_transfer_le (F := fun _ => 0) (G := fun f => (fR f (dnC w) (upC d)).re) continuous_const
    (ls_continuous_re (ls_continuous_fR continuous_apply _ _))
    (fun N p Q _ hQ => by
      rw [ls_fR_map, smp_upC, smp_dnC]
      exact (S2_fR hQ (fun i => hd (p i)) fun i => hw (p i)).1) hf

/-- `φ (w Q d Q) ≤ φ d` for `0 ≤ d` and `0 ≤ w ≤ 1`. -/
theorem ls_S2_le (hf : f ∈ closure (StateSet K)) {d w : C(K, ℝ)} (hd : ∀ x, 0 ≤ d x)
    (hw : ∀ x, 0 ≤ w x ∧ w x ≤ 1) :
    (fR f (dnC w) (upC d)).re ≤ (f [some (upC d)]).re :=
  ls_transfer_le (F := fun f => (fR f (dnC w) (upC d)).re) (G := fun f => (f [some (upC d)]).re)
    (ls_continuous_re (ls_continuous_fR continuous_apply _ _))
    (ls_continuous_re (continuous_apply _))
    (fun N p Q _ hQ => by
      simp only [ls_fR_map, mapW_some, mapW_nil, smp_upC, smp_dnC]
      exact (S2_fR hQ (fun i => hd (p i)) fun i => hw (p i)).2) hf

/-- `|φ (T³)| ≤ φ (T)`. -/
theorem ls_S4 (hf : f ∈ closure (StateSet K)) :
    |(fT3 f (upC 1)).re| ≤ (fT1 f (upC 1)).re :=
  ls_transfer_le (F := fun f => |(fT3 f (upC 1)).re|) (G := fun f => (fT1 f (upC 1)).re)
    (ls_continuous_re (ls_continuous_fT3 continuous_apply _)).abs
    (ls_continuous_re (ls_continuous_fT1 continuous_apply _))
    (fun N p Q _ hQ => by
      simp only [ls_fT3_map, ls_fT1_map, smp_upC]; exact S4_fT3_up_one hQ) hf

/-- `φ (v T³)² ≤ φ (v T v T) φ (T)`. -/
theorem ls_S5 (hf : f ∈ closure (StateSet K)) (v : C(K, ℝ)) :
    (fT3 f (upC v)).re ^ 2 ≤ (fT2 f (upC v) (upC v)).re * (fT1 f (upC 1)).re :=
  ls_transfer_le (F := fun f => (fT3 f (upC v)).re ^ 2)
    (G := fun f => (fT2 f (upC v) (upC v)).re * (fT1 f (upC 1)).re)
    ((ls_continuous_re (ls_continuous_fT3 continuous_apply _)).pow 2)
    ((ls_continuous_re (ls_continuous_fT2 continuous_apply _ _)).mul
      (ls_continuous_re (ls_continuous_fT1 continuous_apply _)))
    (fun N p Q _ hQ => by
      simp only [ls_fT3_map, ls_fT2_map, ls_fT1_map, smp_upC]; exact S5_fT3_up hQ _) hf

/-- `0 ≤ φ (v T v T)`. -/
theorem ls_S5_nonneg (hf : f ∈ closure (StateSet K)) (v : C(K, ℝ)) :
    0 ≤ (fT2 f (upC v) (upC v)).re :=
  ls_transfer_le (F := fun _ => 0) (G := fun f => (fT2 f (upC v) (upC v)).re) continuous_const
    (ls_continuous_re (ls_continuous_fT2 continuous_apply _ _))
    (fun N p Q _ hQ => by
      simp only [ls_fT2_map, smp_upC]; exact S5_fT2_up_nonneg hQ _) hf

/-- `φ (v⁻ Q T 1⁺ T Q)² ≤ φ (v⁻ T v⁻ T) φ (1⁻ T)`. -/
theorem ls_S6a (hf : f ∈ closure (StateSet K)) (v : C(K, ℝ)) :
    (fq f (dnC v) (upC 1)).re ^ 2 ≤ (fT2 f (dnC v) (dnC v)).re * (fT1 f (dnC 1)).re :=
  ls_transfer_le (F := fun f => (fq f (dnC v) (upC 1)).re ^ 2)
    (G := fun f => (fT2 f (dnC v) (dnC v)).re * (fT1 f (dnC 1)).re)
    ((ls_continuous_re (ls_continuous_fq continuous_apply _ _)).pow 2)
    ((ls_continuous_re (ls_continuous_fT2 continuous_apply _ _)).mul
      (ls_continuous_re (ls_continuous_fT1 continuous_apply _)))
    (fun N p Q _ hQ => by
      simp only [ls_fq_map, ls_fT2_map, ls_fT1_map, smp_upC, smp_dnC]
      have h := S6a hQ fun i => v (p i)
      rw [← S6d_fA hQ] at h
      exact h) hf

/-- `φ (1⁻ Q T v⁺ T Q)² ≤ φ (v⁺ T v⁺ T) φ (1⁺ T)`. -/
theorem ls_S6b (hf : f ∈ closure (StateSet K)) (v : C(K, ℝ)) :
    (fq f (dnC 1) (upC v)).re ^ 2 ≤ (fT2 f (upC v) (upC v)).re * (fT1 f (upC 1)).re :=
  ls_transfer_le (F := fun f => (fq f (dnC 1) (upC v)).re ^ 2)
    (G := fun f => (fT2 f (upC v) (upC v)).re * (fT1 f (upC 1)).re)
    ((ls_continuous_re (ls_continuous_fq continuous_apply _ _)).pow 2)
    ((ls_continuous_re (ls_continuous_fT2 continuous_apply _ _)).mul
      (ls_continuous_re (ls_continuous_fT1 continuous_apply _)))
    (fun N p Q _ hQ => by
      simp only [ls_fq_map, ls_fT2_map, ls_fT1_map, smp_upC, smp_dnC]
      exact S6b_fq hQ _) hf

/-- `φ (v⁻ Q T v⁺ T Q)² ≤ φ (v⁻ T v⁻ T) φ (v⁺ T v⁺ T)`. -/
theorem ls_S6c (hf : f ∈ closure (StateSet K)) (v : C(K, ℝ)) :
    (fq f (dnC v) (upC v)).re ^ 2
      ≤ (fT2 f (dnC v) (dnC v)).re * (fT2 f (upC v) (upC v)).re :=
  ls_transfer_le (F := fun f => (fq f (dnC v) (upC v)).re ^ 2)
    (G := fun f => (fT2 f (dnC v) (dnC v)).re * (fT2 f (upC v) (upC v)).re)
    ((ls_continuous_re (ls_continuous_fq continuous_apply _ _)).pow 2)
    ((ls_continuous_re (ls_continuous_fT2 continuous_apply _ _)).mul
      (ls_continuous_re (ls_continuous_fT2 continuous_apply _ _)))
    (fun N p Q _ hQ => by
      simp only [ls_fq_map, ls_fT2_map, smp_upC, smp_dnC]
      exact S6c hQ _) hf

/-- `φ (1⁻ Q T 1⁺ T Q) = φ (1⁺ T 1⁺ T) - φ (T³)`. -/
theorem ls_S6_one (hf : f ∈ closure (StateSet K)) :
    fq f (dnC 1) (upC 1) = fT2 f (upC 1) (upC 1) - fT3 f (upC 1) :=
  ls_transfer_eq (F := fun f => fq f (dnC 1) (upC 1))
    (G := fun f => fT2 f (upC 1) (upC 1) - fT3 f (upC 1))
    (ls_continuous_fq continuous_apply _ _)
    ((ls_continuous_fT2 continuous_apply _ _).sub (ls_continuous_fT3 continuous_apply _))
    (fun N p Q _ hQ => by
      simp only [ls_fq_map, ls_fT2_map, ls_fT3_map, smp_upC, smp_dnC]
      exact S6d_one hQ) hf

/-- Expansion of `φ (a⁻ Q T a⁺ T Q)` around constants. -/
theorem ls_S6_expand (hf : f ∈ closure (StateSet K)) (c : ℝ) (v : C(K, ℝ)) :
    fq f (dnC (c • 1 + v)) (upC (c • 1 + v))
      = (c : ℂ) ^ 2 * fq f (dnC 1) (upC 1) + c * fq f (dnC v) (upC 1)
        + c * fq f (dnC 1) (upC v) + fq f (dnC v) (upC v) :=
  ls_transfer_eq (F := fun f => fq f (dnC (c • 1 + v)) (upC (c • 1 + v)))
    (G := fun f => (c : ℂ) ^ 2 * fq f (dnC 1) (upC 1) + c * fq f (dnC v) (upC 1)
        + c * fq f (dnC 1) (upC v) + fq f (dnC v) (upC v))
    (ls_continuous_fq continuous_apply _ _)
    ((((continuous_const.mul (ls_continuous_fq continuous_apply _ _)).add
      (continuous_const.mul (ls_continuous_fq continuous_apply _ _))).add
      (continuous_const.mul (ls_continuous_fq continuous_apply _ _))).add
      (ls_continuous_fq continuous_apply _ _))
    (fun N p Q _ _ => by
      simp only [ls_fq_map, smp_upC, smp_dnC]
      exact S6d_bilin Q c fun i => v (p i)) hf

/-- `φ (w⁻ Q 1⁺ Q) = φ (w⁻) - φ (w⁻ T)`. -/
theorem ls_fR_one (hf : f ∈ closure (StateSet K)) (w : C(K, ℝ)) :
    fR f (dnC w) (upC 1) = f [some (dnC w)] - fT1 f (dnC w) := by
  refine ls_transfer_eq (F := fun f => fR f (dnC w) (upC 1))
    (G := fun f => f [some (dnC w)] - fT1 f (dnC w)) (ls_continuous_fR continuous_apply _ _)
    ((continuous_apply _).sub (ls_continuous_fT1 continuous_apply _)) (fun N p Q _ hQ => ?_) hf
  simp only [ls_fR_map, ls_fT1_map, mapW_some, mapW_nil, smp_upC, smp_dnC]
  have h1 := ntw_one Q [some (dn fun i => w (p i)), none] [none]
  have h2 := ntw_dn_Q_dn hQ [] [none] (fun i => w (p i)) 1
  rw [← sf_up_one_add_dn_one, ntw_add] at h1
  simp only [List.cons_append, List.nil_append] at h1 h2
  rw [h2, add_zero] at h1
  unfold fR fT1
  rw [sub_sub_cancel, ← h1]
  rfl

/-! ### The generator -/

/-- Transfer of an identity whose left-hand side contains the generator. -/
theorem ls_transfer_GG {Y : Type*} [TopologicalSpace Y] [T2Space Y]
    {F G : (List (Option (Deco K)) → ℂ) → Y} (hF : Continuous F) (hG : Continuous G)
    (w : C(K, ℝ))
    (h : ∀ (N : ℕ) (p : Fin N → K) (Q : TransferMatrix N), N ≠ 0 → AdmQ Q →
      F (fun l => GG (wbar (fun i => w (p i)) : ℂ) (dS fun i => w (p i)) (dW fun i => w (p i))
          (ntw Q) (mapW (smp p) l)) = G fun l => ntw Q (mapW (smp p) l))
    (hf : f ∈ closure (StateSet K)) :
    F (GG (f [some (upC w)]) (dSC w) (dWC w) f) = G f := by
  refine ls_transfer_eq (F := fun f => F (GG (f [some (upC w)]) (dSC w) (dWC w) f)) (G := G)
    (hF.comp (continuous_pi fun l => ls_continuous_GG (continuous_apply _) _ _
      continuous_apply l)) hG (fun N p Q hN hQ => ?_) hf
  rw [← h N p Q hN hQ, ← ls_GG_state p Q w]

/-- The generator on `φ (d⁺ T)`. -/
theorem ls_gg_T1 (hf : f ∈ closure (StateSet K)) (w d : C(K, ℝ)) :
    fT1 (GG (f [some (upC w)]) (dSC w) (dWC w) f) (upC d)
      = fT1 f (upC w) * (f [some (upC (w * d))] + fR f (dnC w) (upC d))
        - 2 * f [some (upC w)] * fT1 f (upC (w * d)) := by
  refine ls_transfer_GG (F := fun f => fT1 f (upC d))
    (G := fun f => fT1 f (upC w) * (f [some (upC (w * d))] + fR f (dnC w) (upC d))
        - 2 * f [some (upC w)] * fT1 f (upC (w * d)))
    (ls_continuous_fT1 continuous_apply _) ?_ w (fun N p Q _ hQ => ?_) hf
  · exact ((ls_continuous_fT1 continuous_apply _).mul ((continuous_apply _).add
      (ls_continuous_fR continuous_apply _ _))).sub
      ((continuous_const.mul (continuous_apply _)).mul (ls_continuous_fT1 continuous_apply _))
  · simp only [ls_fT1_map, ls_fR_map, mapW_some, mapW_nil, smp_upC, smp_dnC]
    rw [S8_up_wbar Q fun i => w (p i)]
    exact gg_T1 hQ (fun i => w (p i)) fun i => d (p i)

/-- The generator on `φ (d⁺ T e⁺ T)`. -/
theorem ls_gg_T2 (hf : f ∈ closure (StateSet K)) (w d e : C(K, ℝ)) :
    fT2 (GG (f [some (upC w)]) (dSC w) (dWC w) f) (upC d) (upC e)
      = ((f [some (upC (w * e))] + fR f (dnC w) (upC e)) * fT2 f (upC d) (upC w)
          - 2 * f [some (upC w)] * fT2 f (upC d) (upC (w * e)))
        + ((f [some (upC (w * d))] + fR f (dnC w) (upC d)) * fT2 f (upC w) (upC e)
          - 2 * f [some (upC w)] * fT2 f (upC (w * d)) (upC e))
        - 2 * fT1 f (upC (d * w)) * fT1 f (upC (w * e))
        + fT1 f (upC w) * (2 * fT1 f (upC (w * d * e))
          + fU1 f (upC d) (dnC w) (upC e) + fU2 f (upC d) (upC e) (dnC w)) := by
  have c0 : ∀ l, Continuous fun f : List (Option (Deco K)) → ℂ => f l := continuous_apply
  have c1 := fun d => ls_continuous_fT1 (φ := fun f : List (Option (Deco K)) → ℂ => f) c0 d
  have c2 := fun d e => ls_continuous_fT2 (φ := fun f : List (Option (Deco K)) → ℂ => f) c0 d e
  have cR := fun d e => ls_continuous_fR (φ := fun f : List (Option (Deco K)) → ℂ => f) c0 d e
  have cU := fun d e w =>
    ls_continuous_fU1 (φ := fun f : List (Option (Deco K)) → ℂ => f) c0 d e w
  have cV := fun d e w =>
    ls_continuous_fU2 (φ := fun f : List (Option (Deco K)) → ℂ => f) c0 d e w
  refine ls_transfer_GG (F := fun f => fT2 f (upC d) (upC e))
    (G := fun f => ((f [some (upC (w * e))] + fR f (dnC w) (upC e)) * fT2 f (upC d) (upC w)
          - 2 * f [some (upC w)] * fT2 f (upC d) (upC (w * e)))
        + ((f [some (upC (w * d))] + fR f (dnC w) (upC d)) * fT2 f (upC w) (upC e)
          - 2 * f [some (upC w)] * fT2 f (upC (w * d)) (upC e))
        - 2 * fT1 f (upC (d * w)) * fT1 f (upC (w * e))
        + fT1 f (upC w) * (2 * fT1 f (upC (w * d * e))
          + fU1 f (upC d) (dnC w) (upC e) + fU2 f (upC d) (upC e) (dnC w)))
    (c2 _ _) (by fun_prop) w (fun N p Q _ hQ => ?_) hf
  simp only [ls_fT1_map, ls_fT2_map, ls_fU1_map, ls_fU2_map, ls_fR_map, mapW_some, mapW_nil,
    smp_upC, smp_dnC]
  rw [S8_up_wbar Q fun i => w (p i)]
  exact gg_T2 hQ (fun i => w (p i)) (fun i => d (p i)) fun i => e (p i)

/-- The generator on `φ (1⁺ T²)`. -/
theorem ls_gg_T2_one (hf : f ∈ closure (StateSet K)) (w : C(K, ℝ)) :
    fT2 (GG (f [some (upC w)]) (dSC w) (dWC w) f) (upC 1) (upC 1)
      = 2 * fT1 f (upC w) * fT1 f (dnC w) - 2 * fT1 f (dnC w) * fT2 f (upC w) (upC 1)
        - 2 * fT1 f (upC w) * fT2 f (dnC w) (dnC 1) := by
  have c0 : ∀ l, Continuous fun f : List (Option (Deco K)) → ℂ => f l := continuous_apply
  have c1 := fun d => ls_continuous_fT1 (φ := fun f : List (Option (Deco K)) → ℂ => f) c0 d
  have c2 := fun d e => ls_continuous_fT2 (φ := fun f : List (Option (Deco K)) → ℂ => f) c0 d e
  refine ls_transfer_GG (F := fun f => fT2 f (upC 1) (upC 1))
    (G := fun f => 2 * fT1 f (upC w) * fT1 f (dnC w)
        - 2 * fT1 f (dnC w) * fT2 f (upC w) (upC 1)
        - 2 * fT1 f (upC w) * fT2 f (dnC w) (dnC 1))
    (c2 _ _) (by fun_prop) w (fun N p Q _ hQ => ?_) hf
  simp only [ls_fT1_map, ls_fT2_map, smp_upC, smp_dnC]
  exact gg_T2_one hQ fun i => w (p i)

/-- The generator on `φ (1⁺ T³)`. -/
theorem ls_gg_T3 (hf : f ∈ closure (StateSet K)) (w : C(K, ℝ)) :
    fT3 (GG (f [some (upC w)]) (dSC w) (dWC w) f) (upC 1)
      = 3 * (fT1 f (upC w) * fT2 f (dnC w) (dnC 1) - fT1 f (upC w) * fT3 f (dnC w)
        - fT3 f (upC w) * fT1 f (dnC w) + fT1 f (dnC w) * fT2 f (upC w) (upC 1)
        - fT2 f (dnC w) (dnC 1) * fT2 f (upC w) (upC 1)) := by
  have c0 : ∀ l, Continuous fun f : List (Option (Deco K)) → ℂ => f l := continuous_apply
  have c1 := fun d => ls_continuous_fT1 (φ := fun f : List (Option (Deco K)) → ℂ => f) c0 d
  have c2 := fun d e => ls_continuous_fT2 (φ := fun f : List (Option (Deco K)) → ℂ => f) c0 d e
  have c3 := fun d => ls_continuous_fT3 (φ := fun f : List (Option (Deco K)) → ℂ => f) c0 d
  refine ls_transfer_GG (F := fun f => fT3 f (upC 1))
    (G := fun f => 3 * (fT1 f (upC w) * fT2 f (dnC w) (dnC 1) - fT1 f (upC w) * fT3 f (dnC w)
        - fT3 f (upC w) * fT1 f (dnC w) + fT1 f (dnC w) * fT2 f (upC w) (upC 1)
        - fT2 f (dnC w) (dnC 1) * fT2 f (upC w) (upC 1)))
    (c3 _) (by fun_prop) w (fun N p Q _ hQ => ?_) hf
  simp only [ls_fT1_map, ls_fT2_map, ls_fT3_map, smp_upC, smp_dnC]
  exact gg_T3 hQ fun i => w (p i)

/-! ### Bounds in terms of the sup norm of the decorations -/

section compact
variable [CompactSpace K]

theorem ls_norm_smp_le {N : ℕ} (p : Fin N → K) (d : Deco K) : ‖smp p d‖ ≤ ‖d‖ := by
  refine (pi_norm_le_iff_of_nonneg (norm_nonneg _)).mpr fun i => ?_
  unfold smp
  rw [Complex.norm_real]
  exact d.norm_coe_le_norm _

theorem ls_norm_upC_le (d : C(K, ℝ)) : ‖upC d‖ ≤ ‖d‖ := by
  refine (ContinuousMap.norm_le _ (norm_nonneg _)).mpr fun x => ?_
  rcases x with x | x
  · exact d.norm_coe_le_norm x
  · simp [upC]

theorem ls_norm_dnC_le (d : C(K, ℝ)) : ‖dnC d‖ ≤ ‖d‖ := by
  refine (ContinuousMap.norm_le _ (norm_nonneg _)).mpr fun x => ?_
  rcases x with x | x
  · simp [dnC]
  · exact d.norm_coe_le_norm x

/-- `|φ (d T e T)| ≤ ‖d‖ ‖e‖ φ (T)`. -/
theorem ls_S3 (hf : f ∈ closure (StateSet K)) (d e : C(K, ℝ)) :
    |(fT2 f (upC d) (upC e)).re| ≤ ‖d‖ * ‖e‖ * (fT1 f (upC 1)).re :=
  ls_transfer_le (F := fun f => |(fT2 f (upC d) (upC e)).re|)
    (G := fun f => ‖d‖ * ‖e‖ * (fT1 f (upC 1)).re)
    (ls_continuous_re (ls_continuous_fT2 continuous_apply _ _)).abs
    (continuous_const.mul (ls_continuous_re (ls_continuous_fT1 continuous_apply _)))
    (fun N p Q _ hQ => by
      simp only [ls_fT2_map, ls_fT1_map, smp_upC]
      exact S3_fT2_up hQ (fun i => d.norm_coe_le_norm (p i)) fun i => e.norm_coe_le_norm (p i))
    hf

/-- Two more letters `Q` cost at most `2 φ (T)` on normalised words. -/
theorem ls_S7 (hf : f ∈ closure (StateSet K)) {l : List (Option (Deco K))}
    (hl : ∀ d, some d ∈ l → ‖d‖ ≤ 1) :
    ‖f l - f (l ++ [none, none])‖ ≤ 2 * (fT1 f (upC 1)).re :=
  ls_transfer_le (F := fun f => ‖f l - f (l ++ [none, none])‖)
    (G := fun f => 2 * (fT1 f (upC 1)).re)
    ((continuous_apply l).sub (continuous_apply (l ++ [none, none]))).norm
    (continuous_const.mul (ls_continuous_re (ls_continuous_fT1 continuous_apply _)))
    (fun N p Q _ hQ => by
      simp only [ls_fT1_map, mapW_append, mapW_none, mapW_nil, smp_upC]
      refine S7 hQ fun e he => ?_
      obtain ⟨a, ha, hae⟩ := List.mem_map.mp he
      cases a with
      | none => simp at hae
      | some d =>
          simp only [Option.map_some, Option.some.injEq] at hae
          rw [← hae]
          exact (ls_norm_smp_le p d).trans (hl d ha)) hf

/-- Every decoration is a multiple of a normalised one. -/
theorem ls_normalize (d : C(K, ℝ)) : ∃ d' : C(K, ℝ), ‖d'‖ ≤ 1 ∧ d = ‖d‖ • d' := by
  refine ⟨‖d‖⁻¹ • d, ?_, ?_⟩
  · rw [norm_smul, norm_inv, norm_norm]
    exact inv_mul_le_one
  · rcases eq_or_ne d 0 with h | h
    · simp [h]
    · rw [smul_smul, mul_inv_cancel₀ (norm_ne_zero_iff.mpr h), one_smul]

/-- `|φ (d Q w Q e T)| ≤ 2 ‖d‖ ‖e‖ φ (T)` for `‖w‖ ≤ 1`. -/
theorem ls_fU1_bound (hf : f ∈ closure (StateSet K)) (d e : C(K, ℝ)) {w : C(K, ℝ)}
    (hw : ‖w‖ ≤ 1) :
    ‖fU1 f (upC d) (dnC w) (upC e)‖ ≤ 2 * ‖d‖ * ‖e‖ * (fT1 f (upC 1)).re := by
  obtain ⟨d', hd', hd⟩ := ls_normalize d
  obtain ⟨e', he', he⟩ := ls_normalize e
  have h : ‖fU1 f (upC d') (dnC w) (upC e')‖ ≤ 2 * (fT1 f (upC 1)).re := by
    refine ls_S7 hf (l := [some (upC d'), none, some (dnC w), none, some (upC e')]) ?_
    intro a ha
    simp only [List.mem_cons, Option.some.injEq, reduceCtorEq, List.not_mem_nil, or_false,
      false_or] at ha
    rcases ha with rfl | rfl | rfl
    · exact (ls_norm_upC_le d').trans hd'
    · exact (ls_norm_dnC_le w).trans hw
    · exact (ls_norm_upC_le e').trans he'
  have e1 : fU1 f (upC d) (dnC w) (upC e)
      = (‖d‖ : ℂ) * ((‖e‖ : ℂ) * fU1 f (upC d') (dnC w) (upC e')) := by
    conv_lhs => rw [hd, he]
    rw [ls_upC_smul, ls_upC_smul, ls_fU1_smul_left hf, ls_fU1_smul_right hf]
  rw [e1, norm_mul, norm_mul, Complex.norm_real, Complex.norm_real, norm_norm, norm_norm]
  calc ‖d‖ * (‖e‖ * ‖fU1 f (upC d') (dnC w) (upC e')‖)
      ≤ ‖d‖ * (‖e‖ * (2 * (fT1 f (upC 1)).re)) := by gcongr
    _ = _ := by ring

/-- `|φ (d T e Q w Q)| ≤ 2 ‖d‖ ‖e‖ φ (T)` for `‖w‖ ≤ 1`. -/
theorem ls_fU2_bound (hf : f ∈ closure (StateSet K)) (d e : C(K, ℝ)) {w : C(K, ℝ)}
    (hw : ‖w‖ ≤ 1) :
    ‖fU2 f (upC d) (upC e) (dnC w)‖ ≤ 2 * ‖d‖ * ‖e‖ * (fT1 f (upC 1)).re := by
  rw [ls_fU2_eq hf]
  refine (ls_fU1_bound hf e d hw).trans (le_of_eq (by ring))

/-- `|φ (d T)| ≤ ‖d‖ φ (T)`. -/
theorem ls_fT1_bound (hf : f ∈ closure (StateSet K)) (d : C(K, ℝ)) :
    |(fT1 f (upC d)).re| ≤ ‖d‖ * (fT1 f (upC 1)).re := by
  have h1 := ls_S1_nonneg hf (d := ‖d‖ • 1 + d) fun x => by
    have := d.neg_norm_le_apply x
    simp only [ContinuousMap.add_apply, ContinuousMap.smul_apply, ContinuousMap.one_apply,
      smul_eq_mul, mul_one]
    linarith
  have h2 := ls_S1_nonneg hf (d := ‖d‖ • 1 + (-1 : ℝ) • d) fun x => by
    have := d.apply_le_norm x
    simp only [ContinuousMap.add_apply, ContinuousMap.smul_apply, ContinuousMap.one_apply,
      smul_eq_mul, mul_one]
    linarith
  rw [ls_upC_add, ls_fT1_add hf, ls_upC_smul, ls_fT1_smul hf, Complex.add_re,
    Complex.re_ofReal_mul] at h1 h2
  rw [ls_upC_smul, ls_fT1_smul hf, Complex.re_ofReal_mul] at h2
  exact abs_le.mpr ⟨by linarith, by linarith⟩

end compact

end closure

/-! ### Mean values -/

section mean
variable {K : Type*} [TopologicalSpace K] {av : C(K, ℝ) → ℝ}

/-- A mean value is monotone. -/
theorem Mean.ls_mono (hav : Mean av) {d e : C(K, ℝ)} (h : ∀ x, d x ≤ e x) : av d ≤ av e := by
  have h1 := hav.nonneg (e - d) fun x => by simpa using h x
  have h2 := hav.add d (e - d)
  rw [add_sub_cancel] at h2
  linarith

end mean

/-! ### The limit functionals -/

section limState
variable {K : Type*} [TopologicalSpace K] {w : C(K, ℝ)} {av : C(K, ℝ) → ℝ} {s : ℝ}
  {φ : ℝ → List (Option (Deco K)) → ℂ} {t : ℝ}

/-- A complex number without imaginary part is its real part. -/
theorem ls_coe_re {z : ℂ} (h : z.im = 0) : z = (z.re : ℂ) :=
  Complex.ext (Complex.ofReal_re _).symm (by rw [h, Complex.ofReal_im])

/-- Real part of a derivative. -/
theorem ls_hasDeriv_re {g : ℝ → ℂ} {g' : ℂ} {S : Set ℝ} (h : HasDerivWithinAt g g' S t) :
    HasDerivWithinAt (fun r => (g r).re) g'.re S t :=
  Complex.reCLM.hasFDerivAt.comp_hasDerivWithinAt t h

/-- Exchange of the two halves for the functional `φ (d T)`. -/
theorem LimState.ls_fT1_dn (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    fT1 (φ t) (dnC d) = fT1 (φ t) (upC d) := by
  rw [← swC_upC]
  exact congrArg (fun f => fT1 f (upC d)) (funext (h.swap t ht))

theorem LimState.ls_fT2_dn (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d e : C(K, ℝ)) :
    fT2 (φ t) (dnC d) (dnC e) = fT2 (φ t) (upC d) (upC e) := by
  rw [← swC_upC, ← swC_upC]
  exact congrArg (fun f => fT2 f (upC d) (upC e)) (funext (h.swap t ht))

theorem LimState.ls_fT3_dn (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    fT3 (φ t) (dnC d) = fT3 (φ t) (upC d) := by
  rw [← swC_upC]
  exact congrArg (fun f => fT3 f (upC d)) (funext (h.swap t ht))

theorem LimState.ls_len0_dn (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    φ t [some (dnC d)] = av d := by
  rw [← swC_upC, ← h.len0 t ht d]
  exact h.swap t ht [some (upC d)]

/-- Exchange of the two decorations in `φ (a⁻ Q b⁺ Q)`. -/
theorem LimState.ls_fR_comm (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (a b : C(K, ℝ)) :
    fR (φ t) (dnC a) (upC b) = fR (φ t) (dnC b) (upC a) := by
  have h1 := h.swap t ht [some (upC a), none, some (dnC b), none]
  simp only [mapW_some, mapW_none, mapW_nil, swC_upC, swC_dnC] at h1
  exact h1.trans (ls_rotate (h.mem t ht) [some (upC a), none] [some (dnC b), none])

/-! The functionals are real. -/

theorem LimState.ls_coe_lL (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    fT1 (φ t) (upC d) = (lL φ t d : ℂ) := ls_coe_re (ls_im_fT1_up (h.mem t ht) d)

theorem LimState.ls_coe_ThL (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d e : C(K, ℝ)) :
    fT2 (φ t) (upC d) (upC e) = (ThL φ t d e : ℂ) := ls_coe_re (ls_im_fT2_up (h.mem t ht) d e)

theorem LimState.ls_coe_y3L (h : LimState w av s φ) (ht : t ∈ Icc 0 s) :
    fT3 (φ t) (upC 1) = (y3L φ t : ℂ) := ls_coe_re (ls_im_fT3_up (h.mem t ht) 1)

theorem LimState.ls_coe_x3L (h : LimState w av s φ) (ht : t ∈ Icc 0 s) :
    fT3 (φ t) (upC w) = (x3L w φ t : ℂ) := ls_coe_re (ls_im_fT3_up (h.mem t ht) w)

theorem LimState.ls_coe_qL (h : LimState w av s φ) (ht : t ∈ Icc 0 s) :
    fq (φ t) (dnC w) (upC w) = (qL w φ t : ℂ) := ls_coe_re (ls_im_fq (h.mem t ht) w w)

/-- `κ_t (d) = ⟨w d⟩ + φ_t (w⁻ Q d⁺ Q)`. -/
theorem LimState.ls_coe_kapL (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    φ t [some (upC (w * d))] + fR (φ t) (dnC w) (upC d) = (kapL w av φ t d : ℂ) := by
  rw [h.len0 t ht, ls_coe_re (ls_im_fR (h.mem t ht) w d), ← Complex.ofReal_add]
  rfl

/-- The same with the weight on the other side. -/
theorem LimState.ls_coe_kapL' (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    φ t [some (upC (w * d))] + fR (φ t) (dnC d) (upC w) = (kapL w av φ t d : ℂ) := by
  rw [h.ls_fR_comm ht, h.ls_coe_kapL ht]

/-! The equations for the functionals. -/

theorem LimState.ls_deriv_fT1 (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d : Deco K) :
    HasDerivWithinAt (fun r => fT1 (φ r) d) (fT1 (GG (av w) (dSC w) (dWC w) (φ t)) d)
      (Icc 0 s) t := by
  unfold fT1
  exact (h.ode _ t ht).sub (h.ode _ t ht)

theorem LimState.ls_deriv_fT2 (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d e : Deco K) :
    HasDerivWithinAt (fun r => fT2 (φ r) d e) (fT2 (GG (av w) (dSC w) (dWC w) (φ t)) d e)
      (Icc 0 s) t := by
  unfold fT2
  exact (((h.ode _ t ht).sub (h.ode _ t ht)).sub (h.ode _ t ht)).add (h.ode _ t ht)

theorem LimState.ls_deriv_fT3 (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d : Deco K) :
    HasDerivWithinAt (fun r => fT3 (φ r) d) (fT3 (GG (av w) (dSC w) (dWC w) (φ t)) d)
      (Icc 0 s) t := by
  unfold fT3
  exact (((h.ode _ t ht).sub ((h.ode _ t ht).const_mul 3)).add
    ((h.ode _ t ht).const_mul 3)).sub (h.ode _ t ht)

/-- First level. -/
theorem LimState.ls_l_deriv (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    HasDerivWithinAt (fun r => lL φ r d)
      (lL φ t w * kapL w av φ t d - 2 * av w * lL φ t (w * d)) (Icc 0 s) t := by
  have h1 := ls_hasDeriv_re (h.ls_deriv_fT1 ht (upC d))
  have e := ls_gg_T1 (h.mem t ht) w d
  rw [h.ls_coe_kapL ht, h.len0 t ht, h.ls_coe_lL ht, h.ls_coe_lL ht] at e
  rw [e] at h1
  refine h1.congr_deriv ?_
  norm_cast

/-- Second level. -/
theorem LimState.ls_y2_deriv (h : LimState w av s φ) (ht : t ∈ Icc 0 s) :
    HasDerivWithinAt (fun r => ThL φ r 1 1)
      (2 * (lL φ t w) ^ 2 - 4 * lL φ t w * ThL φ t w 1) (Icc 0 s) t := by
  have h1 := ls_hasDeriv_re (h.ls_deriv_fT2 ht (upC 1) (upC 1))
  have e := ls_gg_T2_one (h.mem t ht) w
  rw [h.len0 t ht, h.ls_fT1_dn ht, h.ls_fT2_dn ht, h.ls_coe_lL ht, h.ls_coe_ThL ht] at e
  rw [e] at h1
  refine h1.congr_deriv ?_
  norm_cast
  ring

/-- Third level. -/
theorem LimState.ls_y3_deriv (h : LimState w av s φ) (ht : t ∈ Icc 0 s) :
    HasDerivWithinAt (y3L φ)
      (6 * lL φ t w * ThL φ t w 1 - 6 * lL φ t w * x3L w φ t - 3 * (ThL φ t w 1) ^ 2)
      (Icc 0 s) t := by
  have h1 := ls_hasDeriv_re (h.ls_deriv_fT3 ht (upC 1))
  have e := ls_gg_T3 (h.mem t ht) w
  rw [h.len0 t ht, h.ls_fT1_dn ht, h.ls_fT2_dn ht, h.ls_fT3_dn ht, h.ls_coe_lL ht,
    h.ls_coe_ThL ht, h.ls_coe_x3L ht] at e
  rw [e] at h1
  refine h1.congr_deriv ?_
  norm_cast
  ring

/-! ### Linearity of the limit functionals in the decorations -/

theorem LimState.ls_lL_add (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d e : C(K, ℝ)) :
    lL φ t (d + e) = lL φ t d + lL φ t e := by
  unfold lL
  rw [ls_upC_add, ls_fT1_add (h.mem t ht), Complex.add_re]

theorem LimState.ls_lL_smul (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (c : ℝ) (d : C(K, ℝ)) :
    lL φ t (c • d) = c * lL φ t d := by
  unfold lL
  rw [ls_upC_smul, ls_fT1_smul (h.mem t ht), Complex.re_ofReal_mul]

theorem LimState.ls_kapL_add (h : LimState w av s φ) (hav : Mean av) (ht : t ∈ Icc 0 s)
    (d e : C(K, ℝ)) : kapL w av φ t (d + e) = kapL w av φ t d + kapL w av φ t e := by
  unfold kapL
  rw [ls_upC_add, ls_fR_add_right (h.mem t ht), Complex.add_re, mul_add, hav.add]
  ring

theorem LimState.ls_kapL_smul (h : LimState w av s φ) (hav : Mean av) (ht : t ∈ Icc 0 s)
    (c : ℝ) (d : C(K, ℝ)) : kapL w av φ t (c • d) = c * kapL w av φ t d := by
  unfold kapL
  rw [ls_upC_smul, ls_fR_smul_right (h.mem t ht), Complex.re_ofReal_mul, mul_smul_comm, hav.smul]
  ring

theorem LimState.ls_ThL_comm (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d e : C(K, ℝ)) :
    ThL φ t d e = ThL φ t e d := by
  unfold ThL
  rw [ls_fT2_symm (h.mem t ht)]

theorem LimState.ls_ThL_add_left (h : LimState w av s φ) (ht : t ∈ Icc 0 s)
    (d d' e : C(K, ℝ)) : ThL φ t (d + d') e = ThL φ t d e + ThL φ t d' e := by
  unfold ThL
  rw [ls_upC_add, ls_fT2_add_left (h.mem t ht), Complex.add_re]

theorem LimState.ls_ThL_smul_left (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (c : ℝ)
    (d e : C(K, ℝ)) : ThL φ t (c • d) e = c * ThL φ t d e := by
  unfold ThL
  rw [ls_upC_smul, ls_fT2_smul_left (h.mem t ht), Complex.re_ofReal_mul]

theorem LimState.ls_ThL_add_right (h : LimState w av s φ) (ht : t ∈ Icc 0 s)
    (d e e' : C(K, ℝ)) : ThL φ t d (e + e') = ThL φ t d e + ThL φ t d e' := by
  rw [h.ls_ThL_comm ht, h.ls_ThL_add_left ht, h.ls_ThL_comm ht e, h.ls_ThL_comm ht e']

theorem LimState.ls_ThL_smul_right (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (c : ℝ)
    (d e : C(K, ℝ)) : ThL φ t d (c • e) = c * ThL φ t d e := by
  rw [h.ls_ThL_comm ht, h.ls_ThL_smul_left ht, h.ls_ThL_comm ht e]

/-! ### Values at time zero and at the constant one -/

theorem LimState.ls_lL_zero (h : LimState w av s φ) (hs : 0 ≤ s) (d : C(K, ℝ)) :
    lL φ 0 d = av d := by
  unfold lL fT1
  rw [h.len0 0 ⟨le_rfl, hs⟩, h.zero [some (upC d), none, none] (by simp), sub_zero,
    Complex.ofReal_re]

theorem LimState.ls_kapL_one (h : LimState w av s φ) (ht : t ∈ Icc 0 s) :
    kapL w av φ t 1 = 2 * av w - lL φ t w := by
  unfold kapL lL
  rw [ls_fR_one (h.mem t ht), h.ls_len0_dn ht, h.ls_fT1_dn ht, Complex.sub_re, Complex.ofReal_re,
    mul_one]
  ring

theorem LimState.ls_kapL_cont (h : LimState w av s φ) (d : C(K, ℝ)) :
    ContinuousOn (fun t => kapL w av φ t d) (Icc 0 s) := by
  unfold kapL fR
  refine continuousOn_const.add (Complex.continuous_re.comp_continuousOn fun t ht => ?_)
  exact (h.ode _ t ht).continuousWithinAt

/-! ### Cauchy-Schwarz -/

theorem LimState.ls_ThL_nonneg (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (v : C(K, ℝ)) :
    0 ≤ ThL φ t v v := ls_S5_nonneg (h.mem t ht) v

theorem LimState.ls_x3_cs (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (om : ℝ) :
    (x3L w φ t - om * y3L φ t) ^ 2 ≤
      ThL φ t (w - ContinuousMap.const K om) (w - ContinuousMap.const K om) * lL φ t 1 := by
  have hf := h.mem t ht
  have e : w - ContinuousMap.const K om = w + (-om) • 1 := by
    ext x; simp [sub_eq_add_neg]
  have h1 := ls_S5 hf (w + (-om) • 1)
  have h2 : (fT3 (φ t) (upC (w + (-om) • 1))).re = x3L w φ t - om * y3L φ t := by
    rw [ls_upC_add, ls_fT3_add hf, ls_upC_smul, ls_fT3_smul hf, Complex.add_re,
      Complex.re_ofReal_mul]
    unfold x3L y3L
    ring
  rw [h2] at h1
  rw [e]
  exact h1

theorem LimState.ls_q_cs (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (om : ℝ) :
    |qL w φ t - om ^ 2 * (ThL φ t 1 1 - y3L φ t)| ≤
      2 * |om| * √(lL φ t 1 *
          ThL φ t (w - ContinuousMap.const K om) (w - ContinuousMap.const K om))
        + ThL φ t (w - ContinuousMap.const K om) (w - ContinuousMap.const K om) := by
  have hf := h.mem t ht
  set v := w - ContinuousMap.const K om with hv
  have hw : om • 1 + v = w := by
    ext x; simp [hv]
  have hA := ls_S6a hf v
  have hB := ls_S6b hf v
  have hC := ls_S6c hf v
  have hq := congrArg Complex.re (ls_S6_expand hf om v)
  rw [hw, ls_S6_one hf, ← Complex.ofReal_pow] at hq
  simp only [Complex.add_re, Complex.sub_re, Complex.re_ofReal_mul] at hq
  rw [h.ls_fT2_dn ht, h.ls_fT1_dn ht] at hA
  rw [h.ls_fT2_dn ht] at hC
  set A := (fq (φ t) (dnC v) (upC 1)).re
  set B := (fq (φ t) (dnC 1) (upC v)).re
  set C := (fq (φ t) (dnC v) (upC v)).re
  have hA' : |A| ≤ √(lL φ t 1 * ThL φ t v v) :=
    Real.abs_le_sqrt (hA.trans (le_of_eq (mul_comm _ _)))
  have hB' : |B| ≤ √(lL φ t 1 * ThL φ t v v) :=
    Real.abs_le_sqrt (hB.trans (le_of_eq (mul_comm _ _)))
  have hC' : |C| ≤ ThL φ t v v :=
    abs_le_of_sq_le_sq (hC.trans (le_of_eq (sq _).symm)) (h.ls_ThL_nonneg ht v)
  have e : qL w φ t - om ^ 2 * (ThL φ t 1 1 - y3L φ t) = om * A + om * B + C := by
    unfold qL ThL y3L
    rw [hq]; ring
  rw [e]
  calc |om * A + om * B + C| ≤ |om * A + om * B| + |C| := abs_add_le _ _
    _ ≤ (|om * A| + |om * B|) + |C| := by gcongr; exact abs_add_le _ _
    _ = |om| * |A| + |om| * |B| + |C| := by rw [abs_mul, abs_mul]
    _ ≤ |om| * √(lL φ t 1 * ThL φ t v v) + |om| * √(lL φ t 1 * ThL φ t v v) + ThL φ t v v := by
        gcongr
    _ = _ := by ring

/-! ### The equation for `φ_t (d T e T)` -/

/-- The remainder in the equation for `ThL`. -/
def lsRho (w : C(K, ℝ)) (φ : ℝ → List (Option (Deco K)) → ℂ) (d e : C(K, ℝ)) (t : ℝ) : ℝ :=
  -2 * lL φ t (d * w) * lL φ t (w * e) + lL φ t w * (2 * lL φ t (w * d * e)
    + (fU1 (φ t) (upC d) (dnC w) (upC e)).re + (fU2 (φ t) (upC d) (upC e) (dnC w)).re)

/-- Second level, general decorations. -/
theorem LimState.ls_Th_deriv (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d e : C(K, ℝ)) :
    HasDerivWithinAt (fun r => ThL φ r d e)
      (ThL φ t (Ana.Kop w (av w) (kapL w av φ t) d) e
        + ThL φ t d (Ana.Kop w (av w) (kapL w av φ t) e) + lsRho w φ d e t) (Icc 0 s) t := by
  have hK : ∀ d : C(K, ℝ), Ana.Kop w (av w) (kapL w av φ t) d
      = kapL w av φ t d • w + (-(2 * av w)) • (w * d) := fun d => by
    ext x; simp [Ana.Kop]; ring
  have h1 := ls_hasDeriv_re (h.ls_deriv_fT2 ht (upC d) (upC e))
  have hG := ls_gg_T2 (h.mem t ht) w d e
  rw [h.ls_coe_kapL ht, h.ls_coe_kapL ht, h.len0 t ht] at hG
  simp only [h.ls_coe_lL ht, h.ls_coe_ThL ht] at hG
  rw [hG] at h1
  refine h1.congr_deriv ?_
  rw [hK, hK, h.ls_ThL_add_left ht, h.ls_ThL_add_right ht, h.ls_ThL_smul_left ht,
    h.ls_ThL_smul_left ht, h.ls_ThL_smul_right ht, h.ls_ThL_smul_right ht]
  unfold lsRho
  simp only [Complex.add_re, Complex.sub_re, Complex.mul_re, Complex.add_im, Complex.mul_im,
    Complex.ofReal_re, Complex.ofReal_im, Complex.re_ofNat, Complex.im_ofNat]
  ring

/-! ### Bounds in terms of `φ_t (T)` -/

section compact
variable [CompactSpace K]

/-- `|φ_t (d T)| ≤ ‖d‖ φ_t (T)`. -/
theorem LimState.ls_lL_bound (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    |lL φ t d| ≤ ‖d‖ * lL φ t 1 := ls_fT1_bound (h.mem t ht) d

/-- `|φ_t (d T e T)| ≤ ‖d‖ ‖e‖ φ_t (T)`. -/
theorem LimState.ls_ThL_bound (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (d e : C(K, ℝ)) :
    |ThL φ t d e| ≤ ‖d‖ * ‖e‖ * lL φ t 1 := ls_S3 (h.mem t ht) d e

/-- The remainder is quadratic in `φ_t (T)`. -/
theorem LimState.ls_rho_bound (h : LimState w av s φ) (ht : t ∈ Icc 0 s) (hw : ‖w‖ ≤ 1)
    (d e : C(K, ℝ)) : |lsRho w φ d e t| ≤ 8 * ‖d‖ * ‖e‖ * (lL φ t 1) ^ 2 := by
  have hf := h.mem t ht
  have h0 : 0 ≤ lL φ t 1 := ls_S1_nonneg hf fun _ => zero_le_one
  have hd := norm_nonneg d
  have he := norm_nonneg e
  have b1 : |lL φ t (d * w)| ≤ ‖d‖ * lL φ t 1 := by
    refine (h.ls_lL_bound ht _).trans (mul_le_mul_of_nonneg_right ?_ h0)
    exact (norm_mul_le _ _).trans (mul_le_of_le_one_right hd hw)
  have b2 : |lL φ t (w * e)| ≤ ‖e‖ * lL φ t 1 := by
    refine (h.ls_lL_bound ht _).trans (mul_le_mul_of_nonneg_right ?_ h0)
    exact (norm_mul_le _ _).trans (mul_le_of_le_one_left he hw)
  have b3 : |lL φ t w| ≤ lL φ t 1 :=
    (h.ls_lL_bound ht _).trans (mul_le_of_le_one_left h0 hw)
  have b4 : |lL φ t (w * d * e)| ≤ ‖d‖ * ‖e‖ * lL φ t 1 := by
    refine (h.ls_lL_bound ht _).trans (mul_le_mul_of_nonneg_right ?_ h0)
    refine (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right ?_ he)
    exact (norm_mul_le _ _).trans (mul_le_of_le_one_left hd hw)
  have b5 : |(fU1 (φ t) (upC d) (dnC w) (upC e)).re| ≤ 2 * ‖d‖ * ‖e‖ * lL φ t 1 :=
    (Complex.abs_re_le_norm _).trans (ls_fU1_bound hf d e hw)
  have b6 : |(fU2 (φ t) (upC d) (upC e) (dnC w)).re| ≤ 2 * ‖d‖ * ‖e‖ * lL φ t 1 :=
    (Complex.abs_re_le_norm _).trans (ls_fU2_bound hf d e hw)
  have c1 : |-2 * lL φ t (d * w) * lL φ t (w * e)|
      ≤ 2 * ((‖d‖ * lL φ t 1) * (‖e‖ * lL φ t 1)) := by
    rw [mul_assoc, abs_mul, abs_mul]
    have := mul_le_mul b1 b2 (abs_nonneg _) (by positivity)
    norm_num
    linarith
  have c2 : |2 * lL φ t (w * d * e) + (fU1 (φ t) (upC d) (dnC w) (upC e)).re
      + (fU2 (φ t) (upC d) (upC e) (dnC w)).re| ≤ 6 * (‖d‖ * ‖e‖ * lL φ t 1) := by
    refine (abs_add_three _ _ _).trans ?_
    rw [abs_mul, abs_two]
    linarith
  have c3 := mul_le_mul b3 c2 (abs_nonneg _) h0
  rw [← abs_mul] at c3
  unfold lsRho
  refine (abs_add_le _ _).trans ((add_le_add c1 c3).trans (le_of_eq ?_))
  ring

end compact

end limState

/-- The limiting word functionals satisfy the hypotheses of the analytic part on the first three
levels. -/
theorem LimState.sys2 {K : Type*} [TopologicalSpace K] [CompactSpace K] {w : C(K, ℝ)}
    {av : C(K, ℝ) → ℝ} {s : ℝ} {φ : ℝ → List (Option (Deco K)) → ℂ} (h : LimState w av s φ)
    (hav : Mean av) (hs : 0 ≤ s) {w0 : ℝ} (hw0 : 0 < w0) (hw : ∀ x, w0 ≤ w x)
    (hw1 : ∀ x, w x ≤ 1) :
    Ana.Sys2 w w0 1 s 20 av (lL φ) (kapL w av φ) (ThL φ) (y3L φ) (x3L w φ) (qL w φ) := by
  have hw01 : ∀ x, 0 ≤ w x ∧ w x ≤ 1 := fun x => ⟨hw0.le.trans (hw x), hw1 x⟩
  have hwn : ‖w‖ ≤ 1 := (ContinuousMap.norm_le _ zero_le_one).mpr fun x => by
    rw [Real.norm_of_nonneg (hw01 x).1]; exact hw1 x
  have s1 : Ana.Sys1 w w0 1 s av (lL φ) (kapL w av φ) :=
    { s_nonneg := hs
      w0_pos := hw0
      w_ge := hw
      w_le := hw1
      av_add := hav.add
      av_smul := hav.smul
      av_one := hav.one
      av_nonneg := hav.nonneg
      l_add := fun t ht => h.ls_lL_add ht
      l_smul := fun t ht => h.ls_lL_smul ht
      l_nonneg := fun t ht d hd => ls_S1_nonneg (h.mem t ht) hd
      l_le := fun t ht d hd => by
        have := ls_S1_le (h.mem t ht) hd
        rwa [h.len0 t ht, Complex.ofReal_re] at this
      l_zero := h.ls_lL_zero hs
      kap_add := fun t ht => h.ls_kapL_add hav ht
      kap_smul := fun t ht => h.ls_kapL_smul hav ht
      kap_ge := fun t ht d hd => by
        have h1 := ls_S2_nonneg (h.mem t ht) hd hw01
        have h2 : av (w0 • d) ≤ av (w * d) := hav.ls_mono fun x => by
          simpa using mul_le_mul_of_nonneg_right (hw x) (hd x)
        rw [hav.smul] at h2
        unfold kapL
        linarith
      kap_le := fun t ht d hd => by
        have h1 := ls_S2_le (h.mem t ht) hd hw01
        have h2 : av (w * d) ≤ av d := hav.ls_mono fun x => by
          simpa using mul_le_of_le_one_left (hd x) (hw1 x)
        rw [h.len0 t ht, Complex.ofReal_re] at h1
        unfold kapL
        linarith
      kap_one := fun t ht => h.ls_kapL_one ht
      kap_cont := h.ls_kapL_cont
      l_deriv := fun t ht => h.ls_l_deriv ht }
  exact
    { s1 with
      Th_add_left := fun t ht => h.ls_ThL_add_left ht
      Th_add_right := fun t ht => h.ls_ThL_add_right ht
      Th_smul_left := fun t ht => h.ls_ThL_smul_left ht
      Th_smul_right := fun t ht => h.ls_ThL_smul_right ht
      Th_comm := fun t ht => h.ls_ThL_comm ht
      Th_bound := fun t ht => h.ls_ThL_bound ht
      Th_deriv := fun d e => ⟨lsRho w φ d e, fun t ht => by
        refine (h.ls_rho_bound ht hwn d e).trans ?_
        gcongr
        norm_num, fun t ht => h.ls_Th_deriv ht d e⟩
      y2_deriv := fun t ht => h.ls_y2_deriv ht
      y3_bound := fun t ht => ls_S4 (h.mem t ht)
      y3_deriv := fun t ht => h.ls_y3_deriv ht
      x3_cs := fun t ht => h.ls_x3_cs ht
      q_cs := fun t ht => h.ls_q_cs ht }

end Wire

end ModLimSys2

section ModCvLin

/-! The covariances of two letter words: linearity, reality, and the expected carré du champ. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set
open scoped Matrix.Norms.L2Operator

namespace Wire

section lin
variable {N : ℕ} {X : Noise N → TransferMatrix N} {τ : ℝ} {j : ℕ}

theorem FF_eq (a b : Fin N → ℝ) (M : TransferMatrix N) :
    FF a b M = trace (diagonal (dn a) * Qm M * diagonal (up b) * Qm M) := by
  unfold FF tw lR
  simp [Matrix.mul_assoc]

theorem Bd_FF' (a b : Fin N → ℝ) : ∃ c, Bd (FF a b) c := by
  refine ⟨2 * N * (‖diagonal (dn a)‖ * ‖diagonal (up b)‖), continuous_tw _, fun M _ => ?_⟩
  rw [FF_eq]
  have hq := norm_Qm_le M
  refine (norm_trace_le _).trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
  calc ‖diagonal (dn a) * Qm M * diagonal (up b) * Qm M‖
      ≤ ‖diagonal (dn a) * Qm M * diagonal (up b)‖ * ‖Qm M‖ := norm_mul_le _ _
    _ ≤ ‖diagonal (dn a) * Qm M * diagonal (up b)‖ * 1 :=
        mul_le_mul_of_nonneg_left hq (norm_nonneg _)
    _ ≤ ‖diagonal (dn a) * Qm M‖ * ‖diagonal (up b)‖ := by rw [mul_one]; exact norm_mul_le _ _
    _ ≤ (‖diagonal (dn a)‖ * ‖Qm M‖) * ‖diagonal (up b)‖ :=
        mul_le_mul_of_nonneg_right (norm_mul_le _ _) (norm_nonneg _)
    _ ≤ (‖diagonal (dn a)‖ * 1) * ‖diagonal (up b)‖ :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hq (norm_nonneg _)) (norm_nonneg _)
    _ = _ := by rw [mul_one]

theorem FF_add_left (a a' b : Fin N → ℝ) :
    FF (a + a') b = fun M => FF a b M + FF a' b M := by
  funext M
  simp only [FF_eq, sf_dn_add]
  rw [← trace_add]; congr 1
  rw [← Matrix.add_mul, ← Matrix.add_mul, ← Matrix.add_mul]
  congr 3
  exact (diagonal_add _ _).symm

theorem FF_add_right (a b b' : Fin N → ℝ) :
    FF a (b + b') = fun M => FF a b M + FF a b' M := by
  funext M
  simp only [FF_eq, sf_up_add]
  rw [← trace_add]; congr 1
  rw [← Matrix.add_mul, ← Matrix.mul_add]
  congr 2
  exact (diagonal_add _ _).symm

theorem FF_smul_left (c : ℝ) (a b : Fin N → ℝ) : FF (c • a) b = fun M => (c : ℂ) * FF a b M := by
  funext M
  simp only [FF_eq, sf_dn_smul]
  rw [diagonal_smul, Matrix.smul_mul, Matrix.smul_mul, Matrix.smul_mul, trace_smul, smul_eq_mul]

theorem FF_smul_right (c : ℝ) (a b : Fin N → ℝ) : FF a (c • b) = fun M => (c : ℂ) * FF a b M := by
  funext M
  simp only [FF_eq, sf_up_smul]
  rw [diagonal_smul, Matrix.mul_smul, Matrix.smul_mul, trace_smul, smul_eq_mul]

theorem FF_im (a b : Fin N → ℝ) {M : TransferMatrix N} (hM : PseudoUnitary M) :
    (FF a b M).im = 0 := by
  have h := S0_im_fR (admQ_Qm hM) a b
  rcases Nat.eq_zero_or_pos N with hN | hN
  · subst hN; rw [FF_eq]; simp [trace]
  · have hN' : (N : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hN.ne'
    have e : FF a b M = ((N : ℝ) : ℂ) * fR (ntw (Qm M)) (dn a) (up b) := by
      unfold FF fR ntw lR; push_cast; field_simp
    rw [e, Complex.im_ofReal_mul, h, mul_zero]

theorem EV_im_zero (hX : Slab X) {f : TransferMatrix N → ℂ} {c : ℝ} (hf : Bd f c)
    (h : ∀ M, PseudoUnitary M → (f M).im = 0) : (EV X τ j f).im = 0 := by
  rw [← EV_im hf hX, EV_congr hX (G := fun _ => (0 : ℝ)) h, EV_const]

theorem cv_im_zero (hX : Slab X) {f g : TransferMatrix N → ℂ} {c c' : ℝ} (hf : Bd f c)
    (hg : Bd g c') (h : ∀ M, PseudoUnitary M → (f M).im = 0)
    (h' : ∀ M, PseudoUnitary M → (g M).im = 0) : (cv X τ j f g).im = 0 := by
  unfold cv
  rw [Complex.sub_im, Complex.mul_im, EV_im_zero hX hf h, EV_im_zero hX hg h',
    EV_im_zero hX (hf.mul hg) fun M hM => by rw [Complex.mul_im, h M hM, h' M hM]; ring]
  ring

/-! Expectation of functionals that are linear in the words. -/

/-- `G` is bounded with expectation `v`. -/
structure EVl (X : Noise N → TransferMatrix N) (τ : ℝ) (j : ℕ) (G : TransferMatrix N → ℂ) (v : ℂ) :
    Prop where
  bd : ∃ c, Bd G c
  ev : EV X τ j G = v

theorem EVl.add (hX : Slab X) {G G' : TransferMatrix N → ℂ} {v v' : ℂ} (h : EVl X τ j G v)
    (h' : EVl X τ j G' v') : EVl X τ j (fun M => G M + G' M) (v + v') := by
  obtain ⟨c, hc⟩ := h.bd
  obtain ⟨c', hc'⟩ := h'.bd
  exact ⟨⟨_, hc.add hc'⟩, by rw [EV_add hc hc' hX, h.ev, h'.ev]⟩

theorem EVl.const_mul {G : TransferMatrix N → ℂ} {v : ℂ} (a : ℂ) (h : EVl X τ j G v) :
    EVl X τ j (fun M => a * G M) (a * v) := by
  obtain ⟨c, hc⟩ := h.bd
  exact ⟨⟨_, hc.const_mul a⟩, by rw [EV_mul_left, h.ev]⟩

theorem EVl.neg {G : TransferMatrix N → ℂ} {v : ℂ} (h : EVl X τ j G v) :
    EVl X τ j (fun M => -G M) (-v) := by
  have := h.const_mul (-1)
  simpa only [neg_one_mul] using this

theorem EVl.pm (hX : Slab X) {α : Type*} {F : TransferMatrix N → List (Option α) → ℂ}
    {v : List (Option α) → ℂ} (e : ℂ) (h0 : EVl X τ j (fun M => F M []) (v []))
    (h1 : EVl X τ j (fun M => F M [none]) (v [none])) :
    EVl X τ j (fun M => Wire.pm e (F M)) (Wire.pm e v) :=
  h0.add hX (h1.const_mul e)

theorem Nz_none : Nz ([none] : List (Option (Chan N → ℂ))) := Nz.nil.cons_none

theorem EVl_ntw {l : List (Option (Chan N → ℂ))} (hl : Nz l) :
    EVl X τ j (fun M => ntw (Qm M) l) (aN X τ j l) := ⟨⟨_, Bd_ntw hl⟩, rfl⟩

theorem EVl_quadF (hX : Slab X) {d : Chan N → ℂ} (hd : ‖d‖ ≤ 1)
    {k k' : List (Option (Chan N → ℂ))} (hk : Nz k) (hk' : Nz k') :
    EVl X τ j (fun M => quadF (ntw (Qm M)) d k k') (quadF (aN X τ j) d k k') := by
  have key : ∀ x₁ x₂ x₃ x₄ : List (Option (Chan N → ℂ)), Nz x₁ → Nz x₂ → Nz x₃ → Nz x₄ →
      EVl X τ j (fun M => ntw (Qm M)
        (some d :: (x₁ ++ (k ++ (x₂ ++ (some d :: (x₃ ++ (k' ++ x₄))))))))
        (aN X τ j (some d :: (x₁ ++ (k ++ (x₂ ++ (some d :: (x₃ ++ (k' ++ x₄)))))))) :=
    fun x₁ x₂ x₃ x₄ h1 h2 h3 h4 => EVl_ntw
      ((h1.append (hk.append (h2.append ((h3.append (hk'.append h4)).cons_some hd)))).cons_some hd)
  have n0 : Nz ([] : List (Option (Chan N → ℂ))) := Nz.nil
  have n1 := Nz_none (N := N)
  let W : List (Option (Chan N → ℂ)) → List (Option (Chan N → ℂ)) → List (Option (Chan N → ℂ)) →
      List (Option (Chan N → ℂ)) → List (Option (Chan N → ℂ)) := fun x₁ x₂ x₃ x₄ =>
    some d :: (x₁ ++ (k ++ (x₂ ++ (some d :: (x₃ ++ (k' ++ x₄))))))
  have s4 : ∀ x₁ x₂ x₃ : List (Option (Chan N → ℂ)), Nz x₁ → Nz x₂ → Nz x₃ →
      EVl X τ j (fun M => Wire.pm (-1) fun x₄ => ntw (Qm M) (W x₁ x₂ x₃ x₄))
        (Wire.pm (-1) fun x₄ => aN X τ j (W x₁ x₂ x₃ x₄)) :=
    fun x₁ x₂ x₃ h1 h2 h3 => EVl.pm (F := fun M x₄ => ntw (Qm M) (W x₁ x₂ x₃ x₄))
      (v := fun x₄ => aN X τ j (W x₁ x₂ x₃ x₄)) hX (-1) (key x₁ x₂ x₃ [] h1 h2 h3 n0)
      (key x₁ x₂ x₃ [none] h1 h2 h3 n1)
  have s3 : ∀ x₁ x₂ : List (Option (Chan N → ℂ)), Nz x₁ → Nz x₂ →
      EVl X τ j (fun M => Wire.pm 1 fun x₃ => Wire.pm (-1) fun x₄ => ntw (Qm M) (W x₁ x₂ x₃ x₄))
        (Wire.pm 1 fun x₃ => Wire.pm (-1) fun x₄ => aN X τ j (W x₁ x₂ x₃ x₄)) :=
    fun x₁ x₂ h1 h2 => EVl.pm
      (F := fun M x₃ => Wire.pm (-1) fun x₄ => ntw (Qm M) (W x₁ x₂ x₃ x₄))
      (v := fun x₃ => Wire.pm (-1) fun x₄ => aN X τ j (W x₁ x₂ x₃ x₄)) hX 1
      (s4 x₁ x₂ [] h1 h2 n0) (s4 x₁ x₂ [none] h1 h2 n1)
  have s2 : ∀ x₁ : List (Option (Chan N → ℂ)), Nz x₁ →
      EVl X τ j (fun M => Wire.pm (-1) fun x₂ => Wire.pm 1 fun x₃ => Wire.pm (-1) fun x₄ =>
          ntw (Qm M) (W x₁ x₂ x₃ x₄))
        (Wire.pm (-1) fun x₂ => Wire.pm 1 fun x₃ => Wire.pm (-1) fun x₄ =>
          aN X τ j (W x₁ x₂ x₃ x₄)) :=
    fun x₁ h1 => EVl.pm
      (F := fun M x₂ => Wire.pm 1 fun x₃ => Wire.pm (-1) fun x₄ => ntw (Qm M) (W x₁ x₂ x₃ x₄))
      (v := fun x₂ => Wire.pm 1 fun x₃ => Wire.pm (-1) fun x₄ => aN X τ j (W x₁ x₂ x₃ x₄)) hX (-1)
      (s3 x₁ [] h1 n0) (s3 x₁ [none] h1 n1)
  exact EVl.pm
    (F := fun M x₁ => Wire.pm (-1) fun x₂ => Wire.pm 1 fun x₃ => Wire.pm (-1) fun x₄ =>
      ntw (Qm M) (W x₁ x₂ x₃ x₄))
    (v := fun x₁ => Wire.pm (-1) fun x₂ => Wire.pm 1 fun x₃ => Wire.pm (-1) fun x₄ =>
      aN X τ j (W x₁ x₂ x₃ x₄)) hX 1 (s2 [] n0) (s2 [none] n1)

theorem EVl_gam0 (hX : Slab X) {dS a b a' b' : Chan N → ℂ} (hd : ‖dS‖ ≤ 1) (ha : ‖a‖ ≤ 1)
    (hb : ‖b‖ ≤ 1) (ha' : ‖a'‖ ≤ 1) (hb' : ‖b'‖ ≤ 1) :
    EVl X τ j (fun M => gam0 (ntw (Qm M)) dS a b a' b') (gam0 (aN X τ j) dS a b a' b') := by
  have n : ∀ {x y : Chan N → ℂ}, ‖x‖ ≤ 1 → ‖y‖ ≤ 1 → Nz [some x, none, some y] :=
    fun hx hy => ((Nz.nil.cons_some hy).cons_none).cons_some hx
  exact ((((EVl_quadF hX hd (n hb ha) (n hb' ha')).add hX (EVl_quadF hX hd (n hb ha) (n ha' hb'))).add
    hX (EVl_quadF hX hd (n ha hb) (n hb' ha'))).add hX (EVl_quadF hX hd (n ha hb) (n ha' hb'))).neg

end lin

end Wire

end ModCvLin

section ModCovDer

/-! Discrete evolution of the covariances of two letter words. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {K : Type*} [TopologicalSpace K]

theorem tendsto_U_of_iter {U : Ultrafilter (ℕ × ℕ)}
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {f : ℕ × ℕ → ℝ}
    (h : ∀ N, Tendsto (fun n => f (N, n)) atTop (𝓝 0)) : Tendsto f U (𝓝 0) :=
  (UL.tendsto_curry_of_iter (g := fun _ => 0) (Eventually.of_forall h) tendsto_const_nhds).mono_left
    hU

/-- Samples of a continuous function. -/
abbrev sm (p : (N : ℕ) → Fin N → K) (N : ℕ) (a : C(K, ℝ)) : Fin N → ℝ := fun i => a (p N i)

/-- Covariance of two sampled two letter words. -/
noncomputable def covA (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (a b d e : C(K, ℝ)) :
    ℕ × ℕ → ℕ → ℂ :=
  fun q j => cv (X q.1) √(s / q.2) j (FF (sm p q.1 a) (sm p q.1 b)) (FF (sm p q.1 d) (sm p q.1 e))

/-- `⟨w a⟩ + E φ (a R w R*)`. -/
noncomputable def kA (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (w a : C(K, ℝ)) :
    ℕ × ℕ → ℕ → ℂ :=
  fun q j => (wbar (sm p q.1 (w * a)) : ℂ)
    + seqA X p s [some (dnC a), none, some (upC w), none] q j

/-- `⟨w b⟩ + E φ (w R b R*)`. -/
noncomputable def kA' (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (w b : C(K, ℝ)) :
    ℕ × ℕ → ℕ → ℂ :=
  fun q j => (wbar (sm p q.1 (w * b)) : ℂ)
    + seqA X p s [some (dnC w), none, some (upC b), none] q j

/-- Expected carré du champ, leading part. -/
noncomputable def gA (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s r : ℝ) (w a b d e : C(K, ℝ)) :
    ℕ × ℕ → ℕ → ℂ :=
  fun q j => gam0 (fun k => seqA X p s k q j) (dSC w) (dnC a) (upC b) (dnC d) (upC e)
    + r * gam0 (fun k => seqA X p s k q j) (dSC w) (dnC a) (upC b) (dnC e) (upC d)

/-- Transport part of the covariance equation. -/
noncomputable def tA (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (w a b d e : C(K, ℝ)) :
    ℕ × ℕ → ℕ → ℂ :=
  fun q j => kA X p s w a q j * covA X p s w b d e q j + kA' X p s w b q j * covA X p s a w d e q j
    - 2 * wbar (sm p q.1 w) * covA X p s (w * a) b d e q j
    - 2 * wbar (sm p q.1 w) * covA X p s a (w * b) d e q j

theorem step_comb {c₁ c₀ x₁ x₂ g y₁ y₂ g' : ℂ} {T K E G : ℝ} (hT : 0 ≤ T)
    (h : ‖c₁ - c₀ - (T : ℂ) * (x₁ + x₂ + g)‖ ≤ K) (h1 : ‖x₁ - y₁‖ ≤ E) (h2 : ‖x₂ - y₂‖ ≤ E)
    (h3 : ‖g - g'‖ ≤ G) :
    ‖c₁ - c₀ - (T : ℂ) * (y₁ + y₂ + g')‖ ≤ K + T * (2 * E + G) := by
  have e : c₁ - c₀ - (T : ℂ) * (y₁ + y₂ + g') = (c₁ - c₀ - (T : ℂ) * (x₁ + x₂ + g))
      + (T : ℂ) * ((x₁ - y₁) + (x₂ - y₂) + (g - g')) := by ring
  rw [e]
  refine (norm_add_le _ _).trans (add_le_add h ?_)
  rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg hT]
  refine mul_le_mul_of_nonneg_left ?_ hT
  refine (norm_add₃_le).trans ?_
  linarith

theorem abs_sm_le [CompactSpace K] {a : C(K, ℝ)} (ha : ‖a‖ ≤ 1) (p : (N : ℕ) → Fin N → K) (N : ℕ)
    (i : Fin N) : |sm p N a i| ≤ 1 := (a.norm_coe_le_norm _).trans ha

namespace Model
variable [CompactSpace K]
  {r : ℝ} {w : C(K, ℝ)} {av : C(K, ℝ) → ℝ} {X : Ensemble} {p : (N : ℕ) → Fin N → K}
  {s : ℝ} {U : Ultrafilter (ℕ × ℕ)}

theorem norm_w_le (M : Model r w av X p) : ‖w‖ ≤ 1 :=
  (ContinuousMap.norm_le _ zero_le_one).mpr fun x => by
    rw [Real.norm_of_nonneg (M.nonneg x)]; exact M.le_one x

theorem gA_eq (M : Model r w av X p) {a b d e : C(K, ℝ)} (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1)
    (hd : ‖d‖ ≤ 1) (he : ‖e‖ ≤ 1) (q : ℕ × ℕ) (j : ℕ) :
    EV (X q.1) √(s / q.2) j (fun T => gamN r (sm p q.1 w) (Qm T) (sm p q.1 a) (sm p q.1 b)
      (sm p q.1 d) (sm p q.1 e)) = gA X p s r w a b d e q j := by
  have hX := (M.gen q.1).slab
  have nS : ‖dS (sm p q.1 w)‖ ≤ 1 := by
    rw [← smp_dSC]
    exact (pi_norm_le_iff_of_nonneg zero_le_one).mpr fun c => by
      unfold smp
      rw [Complex.norm_real]
      exact ((dSC w).norm_coe_le_norm _).trans (norm_dSC_le M.nonneg M.le_one)
  have nd : ∀ {f : C(K, ℝ)}, ‖f‖ ≤ 1 → ‖dn (sm p q.1 f)‖ ≤ 1 := by
    intro f hf
    refine (pi_norm_le_iff_of_nonneg zero_le_one).mpr ?_
    rintro (i | i)
    · simp [dn]
    · simpa [dn] using abs_sm_le hf p q.1 i
  have nu : ∀ {f : C(K, ℝ)}, ‖f‖ ≤ 1 → ‖up (sm p q.1 f)‖ ≤ 1 := by
    intro f hf
    refine (pi_norm_le_iff_of_nonneg zero_le_one).mpr ?_
    rintro (i | i)
    · simpa [up] using abs_sm_le hf p q.1 i
    · simp [up]
  have h1 := (EVl_gam0 (τ := √(s / q.2)) (j := j) hX nS (nd ha) (nu hb) (nd hd) (nu he)).add hX
    ((EVl_gam0 (τ := √(s / q.2)) (j := j) hX nS (nd ha) (nu hb) (nd he) (nu hd)).const_mul (r : ℂ))
  have h2 := h1.ev
  unfold gamN
  rw [h2]
  unfold gA
  have e1 : ∀ x y z u : C(K, ℝ), gam0 (fun k => seqA X p s k q j) (dSC w) (dnC x) (upC y) (dnC z)
      (upC u) = gam0 (aN (X q.1) √(s / q.2) j) (dS (sm p q.1 w)) (dn (sm p q.1 x))
        (up (sm p q.1 y)) (dn (sm p q.1 z)) (up (sm p q.1 u)) := by
    intro x y z u
    have := gam0_mapW (smp (p q.1)) (aN (X q.1) √(s / q.2) j) (dSC w) (dnC x) (upC y) (dnC z) (upC u)
    rw [smp_dSC, smp_dnC, smp_dnC, smp_upC, smp_upC] at this
    exact this
  rw [e1, e1]

theorem kA_eq (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (w a : C(K, ℝ)) (q : ℕ × ℕ) (j : ℕ) :
    kN (X q.1) √(s / q.2) j (sm p q.1 w) (sm p q.1 a) = kA X p s w a q j := by
  unfold kN kA seqA
  simp only [mapW_some, mapW_none, mapW_nil, smp_dnC, smp_upC]
  rfl

theorem kA'_eq (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (w b : C(K, ℝ)) (q : ℕ × ℕ)
    (j : ℕ) : kN' (X q.1) √(s / q.2) j (sm p q.1 w) (sm p q.1 b) = kA' X p s w b q j := by
  unfold kN' kA' seqA
  simp only [mapW_some, mapW_none, mapW_nil, smp_dnC, smp_upC]
  rfl

theorem cov_LW_A (M : Model r w av X p) {a b d e : C(K, ℝ)} (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1)
    (hd : ‖d‖ ≤ 1) (he : ‖e‖ ≤ 1) {q : ℕ × ℕ} {j : ℕ} (hN : q.1 ≠ 0) {C Cv : ℝ}
    (H : WordsV4 (X q.1) √(s / q.2) j 2 C)
    (HE : V2 (X q.1) √(s / q.2) j (fun T => errW r (sm p q.1 w) (Qm T)
      (lR (sm p q.1 a) (sm p q.1 b))) ≤ Cv / q.1) :
    ‖cv (X q.1) √(s / q.2) j (fun T => LW (X q.1) (Qm T) (lR (sm p q.1 a) (sm p q.1 b)))
        (FF (sm p q.1 d) (sm p q.1 e)) - tA X p s w a b d e q j‖
      ≤ (1 + 3 * C) / q.1 + (Cv + (1 + C) / 2) / 2 / √q.1 := by
  have := cov_LW (M.gen q.1) hN (fun i => M.nonneg _) (fun i => M.le_one _) H (abs_sm_le ha p q.1)
    (abs_sm_le hb p q.1) (abs_sm_le hd p q.1) (abs_sm_le he p q.1) HE
  rw [kA_eq, kA'_eq] at this
  exact this

theorem cov_der (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {a b d e : C(K, ℝ)}
    (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1) (hd : ‖d‖ ≤ 1) (he : ‖e‖ ≤ 1) :
    UL.Der U Prod.snd s (covA X p s a b d e) (fun q j =>
      tA X p s w a b d e q j + tA X p s w d e a b q j + gA X p s r w a b d e q j) := by
  obtain ⟨C, hC, HC⟩ := M.ev_words (U := U) hs hU 2
  obtain ⟨Cv, hCv, Hv⟩ := errW_var 2 s hs.le
  obtain ⟨C0, hC0, H0⟩ := cross_bound 3 s hs.le
  have hv : ∀ᶠ q in (U : Filter (ℕ × ℕ)), ∀ j ≤ q.2, ∀ l : List (Option (Chan q.1 → ℂ)), Nz l →
      cnt l ≤ 2 → V2 (X q.1) √(s / q.2) j (fun T => errW r (sm p q.1 w) (Qm T) l) ≤ Cv / q.1 := by
    refine UL.eventually_of_iter (P := fun q => ∀ j ≤ q.2, ∀ l : List (Option (Chan q.1 → ℂ)),
      Nz l → cnt l ≤ 2 →
        V2 (X q.1) √(s / q.2) j (fun T => errW r (sm p q.1 w) (Qm T) l) ≤ Cv / q.1) hU ?_
    filter_upwards [eventually_ne_atTop 0] with N hN
    exact Hv N r _ (X N) hN (M.gen N) (fun i => M.nonneg _) (fun i => M.le_one _)
  have h0 : ∀ᶠ q in (U : Filter (ℕ × ℕ)), ∀ j ≤ q.2, ∀ l : List (Option (Chan q.1 → ℂ)), Nz l →
      cnt l ≤ 3 → EV (X q.1) √(s / q.2) j (fun T => ∑ i, ‖Wd (Qm T) l i i.swap‖ ^ 2) ≤ C0 := by
    refine UL.eventually_of_iter (P := fun q => ∀ j ≤ q.2, ∀ l : List (Option (Chan q.1 → ℂ)),
      Nz l → cnt l ≤ 3 →
        EV (X q.1) √(s / q.2) j (fun T => ∑ i, ‖Wd (Qm T) l i i.swap‖ ^ 2) ≤ C0) hU ?_
    filter_upwards [eventually_ne_atTop 0] with N hN
    exact H0 N r _ (X N) hN (M.gen N) (fun i => M.nonneg _) (fun i => M.le_one _)
  refine UL.Der.of_bound hs (e := fun q => √(s / q.2) * cStep (X q.1) 2
    + (2 * ((1 + 3 * C) / q.1 + (Cv + (1 + C) / 2) / 2 / √q.1) + 100 * C0 / q.1)) ?_ ?_
  · have f1 := UL.tendsto_fst_of_le hU
    have t1 : Tendsto (fun q : ℕ × ℕ => √(s / q.2) * cStep (X q.1) 2) U (𝓝 0) := by
      refine tendsto_U_of_iter hU fun N => ?_
      have h : Tendsto (fun n : ℕ => √(s / n)) atTop (𝓝 √0) :=
        (Real.continuous_sqrt.tendsto 0).comp (tendsto_const_div_atTop_nhds_zero_nat s)
      have := h.mul_const (cStep (X N) 2)
      rwa [Real.sqrt_zero, zero_mul] at this
    have t2 : Tendsto (fun q : ℕ × ℕ => (1 + 3 * C) / (q.1 : ℝ)) U (𝓝 0) :=
      (tendsto_const_div_atTop_nhds_zero_nat _).comp f1
    have t3 : Tendsto (fun q : ℕ × ℕ => (Cv + (1 + C) / 2) / 2 / √(q.1 : ℝ)) U (𝓝 0) :=
      (tendsto_const_nhds.div_atTop
        (Real.tendsto_sqrt_atTop.comp tendsto_natCast_atTop_atTop)).comp f1
    have t4 : Tendsto (fun q : ℕ × ℕ => 100 * C0 / (q.1 : ℝ)) U (𝓝 0) :=
      (tendsto_const_div_atTop_nhds_zero_nat _).comp f1
    have := t1.add (((t2.add t3).const_mul 2).add t4)
    simpa using this
  · filter_upwards [HC, hv, h0] with q h1 h2 h3 j hj
    obtain ⟨hN, ht, hW⟩ := h1
    have G := M.gen q.1
    have hX := G.slab
    have za := abs_sm_le ha p q.1
    have zb := abs_sm_le hb p q.1
    have zd := abs_sm_le hd p q.1
    have ze := abs_sm_le he p q.1
    have sq : √(s / q.2) ^ 2 = s / q.2 := Real.sq_sqrt (by positivity)
    have st := (cov_step hX hN (Nz_lR za zb) (Nz_lR zd ze) (cnt_lR _ _) (cnt_lR _ _)
      ⟨Real.sqrt_nonneg (s / q.2), ht⟩ j).2
    have p1 := M.cov_LW_A ha hb hd he hN (hW j hj.le) (h2 j hj.le _ (Nz_lR za zb) (by simp))
    have p2 := M.cov_LW_A hd he ha hb hN (hW j hj.le) (h2 j hj.le _ (Nz_lR zd ze) (by simp))
    have p3 := gamma_EV G (fun i => M.nonneg _) (fun i => M.le_one _) hN za zb zd ze √(s / q.2) j hC0
      (h3 j hj.le)
    rw [M.gA_eq ha hb hd he q j] at p3
    have key := step_comb (sq_nonneg √(s / q.2)) st p1 p2 p3
    rw [sq] at key
    refine le_trans key (le_of_eq ?_)
    rw [show √(s / q.2) ^ 3 = (s / q.2) * √(s / q.2) by rw [pow_succ, sq]]
    ring

end Model

end Wire

end ModCovDer

section ModCovLim

/-! The limit of the covariances along an ultrafilter: linearity, bounds, evolution. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {K : Type*} [TopologicalSpace K]

/-- Limiting covariance. -/
noncomputable def covL (U : Ultrafilter (ℕ × ℕ)) (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ)
    (t : ℝ) (a b d e : C(K, ℝ)) : ℝ := (UL.Lm U Prod.snd s (covA X p s a b d e) t).re

theorem unit_rep [CompactSpace K] (a : C(K, ℝ)) : ∃ a₁ : C(K, ℝ), ‖a₁‖ ≤ 1 ∧ a = ‖a‖ • a₁ := by
  rcases eq_or_ne a 0 with h | h
  · exact ⟨0, by simp, by simp [h]⟩
  · have hn : ‖a‖ ≠ 0 := norm_ne_zero_iff.mpr h
    refine ⟨‖a‖⁻¹ • a, ?_, ?_⟩
    · rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hn]
    · rw [smul_smul, mul_inv_cancel₀ hn, one_smul]

section seq
variable {U : Ultrafilter (ℕ × ℕ)} {s : ℝ}

theorem Bdd_of_tendsto {x : ℕ × ℕ → ℂ} {y : ℂ} (h : Tendsto x U (𝓝 y)) :
    UL.Bdd U Prod.snd (fun q _ => x q) :=
  UL.Bdd.of_index ⟨‖y‖ + 1, (h.norm.eventually (gt_mem_nhds (lt_add_one _))).mono fun _ hq => hq.le⟩

theorem Nice_of_tendsto (hs : 0 < s) {x : ℕ × ℕ → ℂ} {y : ℂ} (h : Tendsto x U (𝓝 y)) :
    UL.Nice U Prod.snd s (fun q _ => x q) :=
  UL.Nice.of_index hs ⟨‖y‖ + 1,
    (h.norm.eventually (gt_mem_nhds (lt_add_one _))).mono fun _ hq => hq.le⟩

end seq

namespace Model
variable [CompactSpace K]
  {r : ℝ} {w : C(K, ℝ)} {av : C(K, ℝ) → ℝ} {X : Ensemble} {p : (N : ℕ) → Fin N → K}
  {s : ℝ} {U : Ultrafilter (ℕ × ℕ)}

theorem covA_symm (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (a b d e : C(K, ℝ)) :
    covA X p s a b d e = covA X p s d e a b := by
  funext q j; exact cv_comm _ _

theorem covA_add1 (M : Model r w av X p) (a a' b d e : C(K, ℝ)) :
    covA X p s (a + a') b d e = fun q j => covA X p s a b d e q j + covA X p s a' b d e q j := by
  funext q j
  unfold covA
  obtain ⟨c, hc⟩ := Bd_FF' (sm p q.1 a) (sm p q.1 b)
  obtain ⟨c', hc'⟩ := Bd_FF' (sm p q.1 a') (sm p q.1 b)
  obtain ⟨c'', hc''⟩ := Bd_FF' (sm p q.1 d) (sm p q.1 e)
  rw [show sm p q.1 (a + a') = sm p q.1 a + sm p q.1 a' from rfl, FF_add_left]
  exact cv_add_left (M.gen q.1).slab hc hc' hc''

theorem covA_add2 (M : Model r w av X p) (a b b' d e : C(K, ℝ)) :
    covA X p s a (b + b') d e = fun q j => covA X p s a b d e q j + covA X p s a b' d e q j := by
  funext q j
  unfold covA
  obtain ⟨c, hc⟩ := Bd_FF' (sm p q.1 a) (sm p q.1 b)
  obtain ⟨c', hc'⟩ := Bd_FF' (sm p q.1 a) (sm p q.1 b')
  obtain ⟨c'', hc''⟩ := Bd_FF' (sm p q.1 d) (sm p q.1 e)
  rw [show sm p q.1 (b + b') = sm p q.1 b + sm p q.1 b' from rfl, FF_add_right]
  exact cv_add_left (M.gen q.1).slab hc hc' hc''

theorem covA_smul1 (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (c : ℝ) (a b d e : C(K, ℝ)) :
    covA X p s (c • a) b d e = fun q j => (c : ℂ) * covA X p s a b d e q j := by
  funext q j
  unfold covA
  rw [show sm p q.1 (c • a) = c • sm p q.1 a from rfl, FF_smul_left]
  exact cv_mul_left _ _ _

theorem covA_smul2 (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (c : ℝ) (a b d e : C(K, ℝ)) :
    covA X p s a (c • b) d e = fun q j => (c : ℂ) * covA X p s a b d e q j := by
  funext q j
  unfold covA
  rw [show sm p q.1 (c • b) = c • sm p q.1 b from rfl, FF_smul_right]
  exact cv_mul_left _ _ _

theorem covA_im (M : Model r w av X p) (a b d e : C(K, ℝ)) (q : ℕ × ℕ) (j : ℕ) :
    (covA X p s a b d e q j).im = 0 := by
  obtain ⟨c, hc⟩ := Bd_FF' (sm p q.1 a) (sm p q.1 b)
  obtain ⟨c', hc'⟩ := Bd_FF' (sm p q.1 d) (sm p q.1 e)
  exact cv_im_zero (M.gen q.1).slab hc hc' (fun _ hT => FF_im _ _ hT) (fun _ hT => FF_im _ _ hT)

theorem covA_bound (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) :
    ∃ B : ℝ, 0 ≤ B ∧ ∀ a b d e : C(K, ℝ), ‖a‖ ≤ 1 → ‖b‖ ≤ 1 → ‖d‖ ≤ 1 → ‖e‖ ≤ 1 →
      ∀ᶠ q in (U : Filter (ℕ × ℕ)), ∀ j ≤ q.2, ‖covA X p s a b d e q j‖ ≤ B := by
  obtain ⟨C, hC, HC⟩ := M.ev_words (U := U) hs hU 2
  refine ⟨(1 + C) / 2, by positivity, fun a b d e ha hb hd he => ?_⟩
  filter_upwards [HC] with q hq j hj
  have hX := (M.gen q.1).slab
  have z1 := Nz_lR (abs_sm_le ha p q.1) (abs_sm_le hb p q.1)
  have z2 := Nz_lR (abs_sm_le hd p q.1) (abs_sm_le he p q.1)
  have v1 := V2_tw_le hX (hq.2.2 j hj) z1 (by simp)
  have v2 := V2_tw_le hX (hq.2.2 j hj) z2 (by simp)
  have := cv_norm_le (τ := √(s / q.2)) (j := j) hX (Bd_tw z1) (Bd_tw z2)
  exact this.trans (by linarith)

theorem covA_bdd (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a b d e : C(K, ℝ)) :
    UL.Bdd U Prod.snd (covA X p s a b d e) := by
  obtain ⟨B, _, hB⟩ := M.covA_bound (U := U) hs hU
  obtain ⟨a₁, ha, ea⟩ := unit_rep a
  obtain ⟨b₁, hb, eb⟩ := unit_rep b
  obtain ⟨d₁, hd, ed⟩ := unit_rep d
  obtain ⟨e₁, he, ee⟩ := unit_rep e
  have h : UL.Bdd U Prod.snd (covA X p s a₁ b₁ d₁ e₁) := ⟨B, hB _ _ _ _ ha hb hd he⟩
  rw [ea, eb, ed, ee, covA_smul1, covA_smul2, covA_symm, covA_smul1, covA_smul2, covA_symm]
  exact ((h.const_mul _).const_mul _).const_mul _ |>.const_mul _

theorem Lm_covA (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a b d e : C(K, ℝ)) {t : ℝ}
    (ht : t ∈ Icc 0 s) :
    UL.Lm U Prod.snd s (covA X p s a b d e) t = ((covL U X p s t a b d e : ℝ) : ℂ) := by
  refine Complex.ext rfl ?_
  rw [Complex.ofReal_im]
  exact UL.Lm_im_eq_zero' hs (M.covA_bdd hs hU a b d e)
    (Eventually.of_forall fun q j _ => M.covA_im a b d e q j) ht

theorem tendsto_covA (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a b d e : C(K, ℝ)) {t : ℝ}
    (ht : t ∈ Icc 0 s) :
    Tendsto (fun q => covA X p s a b d e q ⌊t * q.2 / s⌋₊) U
      (𝓝 ((covL U X p s t a b d e : ℝ) : ℂ)) := by
  rw [← M.Lm_covA hs hU a b d e ht]
  exact (M.covA_bdd hs hU a b d e).tendsto_Lm hs ht

/-! Linearity of the limit. -/

theorem covL_symm (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s t : ℝ) (a b d e : C(K, ℝ)) :
    covL U X p s t a b d e = covL U X p s t d e a b := by
  unfold covL; rw [covA_symm]

theorem covL_add1 (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {t : ℝ} (ht : t ∈ Icc 0 s)
    (a a' b d e : C(K, ℝ)) :
    covL U X p s t (a + a') b d e = covL U X p s t a b d e + covL U X p s t a' b d e := by
  unfold covL
  rw [M.covA_add1, UL.Lm_add hs (M.covA_bdd hs hU _ _ _ _) (M.covA_bdd hs hU _ _ _ _) ht,
    Complex.add_re]

theorem covL_add2 (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {t : ℝ} (ht : t ∈ Icc 0 s)
    (a b b' d e : C(K, ℝ)) :
    covL U X p s t a (b + b') d e = covL U X p s t a b d e + covL U X p s t a b' d e := by
  unfold covL
  rw [M.covA_add2, UL.Lm_add hs (M.covA_bdd hs hU _ _ _ _) (M.covA_bdd hs hU _ _ _ _) ht,
    Complex.add_re]

theorem covL_smul1 (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {t : ℝ} (ht : t ∈ Icc 0 s)
    (c : ℝ) (a b d e : C(K, ℝ)) : covL U X p s t (c • a) b d e = c * covL U X p s t a b d e := by
  unfold covL
  rw [covA_smul1, UL.Lm_const_mul hs _ (M.covA_bdd hs hU _ _ _ _) ht, Complex.re_ofReal_mul]

theorem covL_smul2 (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {t : ℝ} (ht : t ∈ Icc 0 s)
    (c : ℝ) (a b d e : C(K, ℝ)) : covL U X p s t a (c • b) d e = c * covL U X p s t a b d e := by
  unfold covL
  rw [covA_smul2, UL.Lm_const_mul hs _ (M.covA_bdd hs hU _ _ _ _) ht, Complex.re_ofReal_mul]

theorem covL_scale (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {t : ℝ} (ht : t ∈ Icc 0 s)
    (A B D E : ℝ) (a b d e : C(K, ℝ)) :
    covL U X p s t (A • a) (B • b) (D • d) (E • e) = A * B * D * E * covL U X p s t a b d e := by
  rw [M.covL_smul1 hs hU ht, M.covL_smul2 hs hU ht, covL_symm, M.covL_smul1 hs hU ht, M.covL_smul2 hs hU ht,
    covL_symm]
  ring

theorem covL_bound (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) :
    ∃ B : ℝ, ∀ t ∈ Icc 0 s, ∀ a b d e, |covL U X p s t a b d e| ≤ B * ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖ := by
  obtain ⟨B, hB0, hB⟩ := M.covA_bound (U := U) hs hU
  refine ⟨B, fun t ht a b d e => ?_⟩
  obtain ⟨a₁, ha, ea⟩ := unit_rep a
  obtain ⟨b₁, hb, eb⟩ := unit_rep b
  obtain ⟨d₁, hd, ed⟩ := unit_rep d
  obtain ⟨e₁, he, ee⟩ := unit_rep e
  have h1 : |covL U X p s t a₁ b₁ d₁ e₁| ≤ B :=
    (Complex.abs_re_le_norm _).trans (UL.norm_Lm_le hs (hB _ _ _ _ ha hb hd he) ht)
  have h2 : covL U X p s t a b d e = ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖ * covL U X p s t a₁ b₁ d₁ e₁ := by
    conv_lhs => rw [ea, eb, ed, ee]
    exact M.covL_scale hs hU ht _ _ _ _ _ _ _ _
  have h0 : 0 ≤ ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖ := by positivity
  rw [h2, abs_mul, abs_of_nonneg h0]
  calc _ ≤ ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖ * B := mul_le_mul_of_nonneg_left h1 h0
    _ = _ := by ring

theorem covL_zero (X : Ensemble) (p : (N : ℕ) → Fin N → K) (s : ℝ) (a b d e : C(K, ℝ)) :
    covL U X p s 0 a b d e = 0 := by
  have : UL.Lm U Prod.snd s (covA X p s a b d e) 0 = 0 := by
    refine UL.Lm_zero_of_tendsto (tendsto_const_nhds.congr fun q => ?_)
    unfold covA cv
    rw [EV_zero, EV_zero, EV_zero, sub_self]
  unfold covL
  rw [this, Complex.zero_re]

/-! The evolution. -/

theorem tendsto_wbar (M : Model r w av X p)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (d : C(K, ℝ)) :
    Tendsto (fun q : ℕ × ℕ => ((wbar (sm p q.1 d) : ℝ) : ℂ)) U (𝓝 ((av d : ℝ) : ℂ)) :=
  (Complex.continuous_ofReal.tendsto _).comp (M.wbar_tendsto hU d)

theorem kA_nice (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a : C(K, ℝ)) :
    UL.Nice U Prod.snd s (kA X p s w a) :=
  (Nice_of_tendsto hs (M.tendsto_wbar hU _)).add (M.nice hs hU _)

theorem kA'_nice (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a : C(K, ℝ)) :
    UL.Nice U Prod.snd s (kA' X p s w a) :=
  (Nice_of_tendsto hs (M.tendsto_wbar hU _)).add (M.nice hs hU _)

theorem Nice_quadF {α : Type*} {ι : Type*} {V : Ultrafilter ι} {m : ι → ℕ}
    {A : List (Option α) → ι → ℕ → ℂ} (h : ∀ k, UL.Nice V m s (A k)) (d : α) (k k') :
    UL.Nice V m s (fun q j => quadF (fun l => A l q j) d k k') := by
  have hp : ∀ (e : ℂ) (F : List (Option α) → ι → ℕ → ℂ), (∀ x, UL.Nice V m s (F x)) →
      UL.Nice V m s (fun q j => pm e fun x => F x q j) := fun e F hF =>
    (hF []).add ((hF [none]).const_mul e)
  exact hp 1 _ fun x₁ => hp (-1) _ fun x₂ => hp 1 _ fun x₃ => hp (-1) _ fun x₄ => h _

theorem Nice_gam0 {α : Type*} {ι : Type*} {V : Ultrafilter ι} {m : ι → ℕ}
    {A : List (Option α) → ι → ℕ → ℂ} (h : ∀ k, UL.Nice V m s (A k)) (d a b a' b' : α) :
    UL.Nice V m s (fun q j => gam0 (fun l => A l q j) d a b a' b') :=
  ((((Nice_quadF h _ _ _).add (Nice_quadF h _ _ _)).add (Nice_quadF h _ _ _)).add
    (Nice_quadF h _ _ _)).neg

theorem gA_nice (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a b d e : C(K, ℝ)) :
    UL.Nice U Prod.snd s (gA X p s r w a b d e) :=
  (Nice_gam0 (fun k => M.nice hs hU k) _ _ _ _ _).add
    ((Nice_gam0 (fun k => M.nice hs hU k) _ _ _ _ _).const_mul _)

theorem tA_bdd (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a b d e : C(K, ℝ)) :
    UL.Bdd U Prod.snd (tA X p s w a b d e) := by
  have hw := (Bdd_of_tendsto (M.tendsto_wbar hU w)).const_mul 2
  exact ((((M.kA_nice hs hU a).bdd.mul (M.covA_bdd hs hU _ _ _ _)).add
    ((M.kA'_nice hs hU b).bdd.mul (M.covA_bdd hs hU _ _ _ _))).sub
      (hw.mul (M.covA_bdd hs hU _ _ _ _))).sub (hw.mul (M.covA_bdd hs hU _ _ _ _))

theorem covA_nice (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a b d e : C(K, ℝ)) :
    UL.Nice U Prod.snd s (covA X p s a b d e) := by
  obtain ⟨a₁, ha, ea⟩ := unit_rep a
  obtain ⟨b₁, hb, eb⟩ := unit_rep b
  obtain ⟨d₁, hd, ed⟩ := unit_rep d
  obtain ⟨e₁, he, ee⟩ := unit_rep e
  have h : UL.Nice U Prod.snd s (covA X p s a₁ b₁ d₁ e₁) :=
    UL.Nice.of_der' hs (M.covA_bdd hs hU _ _ _ _)
      (((M.tA_bdd hs hU _ _ _ _).add (M.tA_bdd hs hU _ _ _ _)).add (M.gA_nice hs hU _ _ _ _).bdd)
      (M.cov_der hs hU ha hb hd he)
  rw [ea, eb, ed, ee, covA_smul1, covA_smul2, covA_symm, covA_smul1, covA_smul2, covA_symm]
  exact ((h.const_mul _).const_mul _).const_mul _ |>.const_mul _

theorem tA_nice (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a b d e : C(K, ℝ)) :
    UL.Nice U Prod.snd s (tA X p s w a b d e) := by
  have hw := (Nice_of_tendsto hs (M.tendsto_wbar hU w)).const_mul 2
  exact ((((M.kA_nice hs hU a).mul (M.covA_nice hs hU _ _ _ _)).add
    ((M.kA'_nice hs hU b).mul (M.covA_nice hs hU _ _ _ _))).sub
      (hw.mul (M.covA_nice hs hU _ _ _ _))).sub (hw.mul (M.covA_nice hs hU _ _ _ _))

theorem tendsto_kA (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a : C(K, ℝ)) {t : ℝ}
    (ht : t ∈ Icc 0 s) : Tendsto (fun q => kA X p s w a q ⌊t * q.2 / s⌋₊) U
      (𝓝 ((kapL w av (phiL U X p s) t a : ℝ) : ℂ)) := by
  have L := M.limState hs hU
  rw [← L.ls_coe_kapL' ht a, L.len0 t ht]
  exact (M.tendsto_wbar hU (w * a)).add ((M.bdd _).tendsto_Lm hs ht)

theorem tendsto_kA' (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a : C(K, ℝ)) {t : ℝ}
    (ht : t ∈ Icc 0 s) : Tendsto (fun q => kA' X p s w a q ⌊t * q.2 / s⌋₊) U
      (𝓝 ((kapL w av (phiL U X p s) t a : ℝ) : ℂ)) := by
  have L := M.limState hs hU
  rw [← L.ls_coe_kapL ht a, L.len0 t ht]
  exact (M.tendsto_wbar hU (w * a)).add ((M.bdd _).tendsto_Lm hs ht)

/-- The generator acting on the first two slots. -/
theorem covL_Kop (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {t : ℝ} (ht : t ∈ Icc 0 s)
    (k : C(K, ℝ) → ℝ) (a b d e : C(K, ℝ)) :
    covL U X p s t (Ana.Kop w (av w) k a) b d e + covL U X p s t a (Ana.Kop w (av w) k b) d e
      = k a * covL U X p s t w b d e + k b * covL U X p s t a w d e
        - 2 * av w * covL U X p s t (w * a) b d e - 2 * av w * covL U X p s t a (w * b) d e := by
  have e1 : ∀ x : C(K, ℝ), Ana.Kop w (av w) k x = k x • w + (-(2 * av w)) • (w * x) := by
    intro x; ext y; simp [Ana.Kop]; ring
  rw [e1, e1, M.covL_add1 hs hU ht, M.covL_add2 hs hU ht, M.covL_smul1 hs hU ht, M.covL_smul1 hs hU ht,
    M.covL_smul2 hs hU ht, M.covL_smul2 hs hU ht]
  ring

theorem tendsto_tA (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) (a b d e : C(K, ℝ)) {t : ℝ}
    (ht : t ∈ Icc 0 s) : Tendsto (fun q => tA X p s w a b d e q ⌊t * q.2 / s⌋₊) U
      (𝓝 (((covL U X p s t (Ana.Kop w (av w) (kapL w av (phiL U X p s) t) a) b d e
        + covL U X p s t a (Ana.Kop w (av w) (kapL w av (phiL U X p s) t) b) d e : ℝ)) : ℂ)) := by
  rw [M.covL_Kop hs hU ht]
  push_cast
  have hw := (M.tendsto_wbar hU w).const_mul 2
  exact ((((M.tendsto_kA hs hU a ht).mul (M.tendsto_covA hs hU _ _ _ _ ht)).add
    ((M.tendsto_kA' hs hU b ht).mul (M.tendsto_covA hs hU _ _ _ _ ht))).sub
      (hw.mul (M.tendsto_covA hs hU _ _ _ _ ht))).sub (hw.mul (M.tendsto_covA hs hU _ _ _ _ ht))

theorem tendsto_gA (M : Model r w av X p) (hs : 0 < s) (a b d e : C(K, ℝ)) {t : ℝ}
    (ht : t ∈ Icc 0 s) : Tendsto (fun q => gA X p s r w a b d e q ⌊t * q.2 / s⌋₊) U
      (𝓝 (gam0 (phiL U X p s t) (dSC w) (dnC a) (upC b) (dnC d) (upC e)
        + r * gam0 (phiL U X p s t) (dSC w) (dnC a) (upC b) (dnC e) (upC d))) := by
  have h := UL.tendsto_Lm_pi (U := U) (m := Prod.snd) hs (f := fun k => seqA X p s k)
    (fun k => M.bdd k) ht
  exact (((continuous_gam0 _ _ _ _ _).tendsto _).comp h).add
    ((((continuous_gam0 _ _ _ _ _).tendsto _).comp h).const_mul _)

theorem covL_deriv_unit (M : Model r w av X p) (hs : 0 < s)
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {a b d e : C(K, ℝ)}
    (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1) (hd : ‖d‖ ≤ 1) (he : ‖e‖ ≤ 1) {t : ℝ} (ht : t ∈ Icc 0 s) :
    HasDerivWithinAt (fun x => covL U X p s x a b d e)
      (covL U X p s t (Ana.Kop w (av w) (kapL w av (phiL U X p s) t) a) b d e
        + covL U X p s t a (Ana.Kop w (av w) (kapL w av (phiL U X p s) t) b) d e
        + covL U X p s t a b (Ana.Kop w (av w) (kapL w av (phiL U X p s) t) d) e
        + covL U X p s t a b d (Ana.Kop w (av w) (kapL w av (phiL U X p s) t) e)
        + gamL r w (phiL U X p s) t a b d e) (Icc 0 s) t := by
  have h := UL.hasDerivWithinAt_Lm_re hs (UL.tendsto_snd_of_le hU) (M.covA_nice hs hU a b d e)
    (((M.tA_nice hs hU a b d e).add (M.tA_nice hs hU d e a b)).add (M.gA_nice hs hU a b d e))
    (M.cov_der hs hU ha hb hd he) t ht
  have e1 := UL.Lm_eq_of_tendsto (U := U) (m := Prod.snd) (s := s) (t := t) (a := fun q j =>
    tA X p s w a b d e q j + tA X p s w d e a b q j + gA X p s r w a b d e q j) (((M.tendsto_tA hs hU a b d e ht).add
    (M.tendsto_tA hs hU d e a b ht)).add (M.tendsto_gA (U := U) hs a b d e ht))
  rw [e1] at h
  refine h.congr_deriv ?_
  rw [Complex.add_re, Complex.add_re, Complex.ofReal_re, Complex.ofReal_re]
  unfold gamL
  rw [covL_symm X p s t a b _ e, covL_symm X p s t a b d _]
  ring

end Model

end Wire

end ModCovLim

section ModAnaFlow

/-! Scalar facts, existence, conservation and contraction for the backward equation of `Sys1`.

Notation in the comments: `w̄ = av w`, `x = l t w`, `y = l t 1`, `θ = 1 / y`, `ω = x θ`. -/

open Set Filter Topology

set_option linter.unusedSectionVars false

namespace Ana

variable {K : Type*} [TopologicalSpace K] [CompactSpace K]
  {w : C(K, ℝ)} {w0 w1 s : ℝ} {av : C(K, ℝ) → ℝ} {l kap : ℝ → C(K, ℝ) → ℝ}

/-! ## Part 0: scalar facts -/

/-- A function with nonnegative derivative on a closed interval is monotone there. -/
private theorem flow_monotoneOn {a b : ℝ} {f f' : ℝ → ℝ}
    (hf : ∀ t ∈ Icc a b, HasDerivWithinAt f (f' t) (Icc a b) t)
    (h0 : ∀ t ∈ Icc a b, 0 ≤ f' t) : MonotoneOn f (Icc a b) :=
  monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc a b)
    (fun t ht => (hf t ht).continuousWithinAt)
    (fun t ht => (hf t (interior_subset ht)).mono interior_subset)
    (fun t ht => h0 t (interior_subset ht))

/-- A function with nonpositive derivative on a closed interval is antitone there. -/
private theorem flow_antitoneOn {a b : ℝ} {f f' : ℝ → ℝ}
    (hf : ∀ t ∈ Icc a b, HasDerivWithinAt f (f' t) (Icc a b) t)
    (h0 : ∀ t ∈ Icc a b, f' t ≤ 0) : AntitoneOn f (Icc a b) :=
  antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc a b)
    (fun t ht => (hf t ht).continuousWithinAt)
    (fun t ht => (hf t (interior_subset ht)).mono interior_subset)
    (fun t ht => h0 t (interior_subset ht))

private theorem flow_const_eq (c : ℝ) : ContinuousMap.const K c = c • (1 : C(K, ℝ)) := by
  ext x
  simp

private theorem flow_sub {φ : C(K, ℝ) → ℝ} (hadd : ∀ d e, φ (d + e) = φ d + φ e)
    (d e : C(K, ℝ)) : φ (d - e) = φ d - φ e := by
  have := hadd (d - e) e
  rw [sub_add_cancel] at this
  linarith

private theorem flow_mono {φ : C(K, ℝ) → ℝ} (hadd : ∀ d e, φ (d + e) = φ d + φ e)
    (hpos : ∀ d, 0 ≤ d → 0 ≤ φ d) {d e : C(K, ℝ)} (hde : d ≤ e) : φ d ≤ φ e := by
  have h1 := hpos (e - d) (sub_nonneg.mpr hde)
  rw [flow_sub hadd] at h1
  linarith

private theorem flow_abs_le {φ : C(K, ℝ) → ℝ} (hadd : ∀ d e, φ (d + e) = φ d + φ e)
    (hsmul : ∀ (c : ℝ) d, φ (c • d) = c * φ d) (hpos : ∀ d, 0 ≤ d → 0 ≤ φ d) (d : C(K, ℝ)) :
    |φ d| ≤ ‖d‖ * φ 1 := by
  have h1 : d ≤ ‖d‖ • (1 : C(K, ℝ)) := by
    intro x
    have := d.apply_le_norm x
    simpa using this
  have h2 : (-‖d‖) • (1 : C(K, ℝ)) ≤ d := by
    intro x
    have := d.neg_norm_le_apply x
    simpa using this
  have h3 := flow_mono hadd hpos h1
  have h4 := flow_mono hadd hpos h2
  rw [hsmul] at h3 h4
  rw [abs_le]
  constructor <;> linarith

namespace Sys1

theorem nonempty (h : Sys1 w w0 w1 s av l kap) : Nonempty K := by
  by_contra hK
  rw [not_nonempty_iff] at hK
  have h1 : (1 : C(K, ℝ)) = (0 : ℝ) • (1 : C(K, ℝ)) := by
    ext x
    exact (hK.false x).elim
  have h2 := h.av_one
  rw [h1, h.av_smul, zero_mul] at h2
  exact zero_ne_one h2

theorem w0_le_w1 (h : Sys1 w w0 w1 s av l kap) : w0 ≤ w1 := by
  obtain ⟨x⟩ := h.nonempty
  exact (h.w_ge x).trans (h.w_le x)

theorem w1_pos (h : Sys1 w w0 w1 s av l kap) : 0 < w1 := h.w0_pos.trans_le h.w0_le_w1

theorem w_apply_pos (h : Sys1 w w0 w1 s av l kap) (x : K) : 0 < w x :=
  h.w0_pos.trans_le (h.w_ge x)

theorem w_nonneg (h : Sys1 w w0 w1 s av l kap) : 0 ≤ w :=
  fun x => (h.w_apply_pos x).le

theorem smul_one_le_w (h : Sys1 w w0 w1 s av l kap) : w0 • (1 : C(K, ℝ)) ≤ w := by
  intro x
  simpa using h.w_ge x

theorem w_le_smul_one (h : Sys1 w w0 w1 s av l kap) : w ≤ w1 • (1 : C(K, ℝ)) := by
  intro x
  simpa using h.w_le x

theorem norm_w_le (h : Sys1 w w0 w1 s av l kap) : ‖w‖ ≤ w1 := by
  rw [ContinuousMap.norm_le _ h.w1_pos.le]
  intro x
  rw [Real.norm_eq_abs, abs_of_pos (h.w_apply_pos x)]
  exact h.w_le x

theorem av_sub (h : Sys1 w w0 w1 s av l kap) (d e : C(K, ℝ)) : av (d - e) = av d - av e :=
  flow_sub h.av_add d e

theorem l_sub (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (d e : C(K, ℝ)) :
    l t (d - e) = l t d - l t e :=
  flow_sub (h.l_add t ht) d e

theorem kap_sub (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (d e : C(K, ℝ)) :
    kap t (d - e) = kap t d - kap t e :=
  flow_sub (h.kap_add t ht) d e

theorem av_mono (h : Sys1 w w0 w1 s av l kap) {d e : C(K, ℝ)} (hde : d ≤ e) : av d ≤ av e :=
  flow_mono h.av_add h.av_nonneg hde

theorem l_mono (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) {d e : C(K, ℝ)}
    (hde : d ≤ e) : l t d ≤ l t e :=
  flow_mono (h.l_add t ht) (h.l_nonneg t ht) hde

theorem kap_nonneg (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (d : C(K, ℝ))
    (hd : 0 ≤ d) : 0 ≤ kap t d :=
  (mul_nonneg h.w0_pos.le (h.av_nonneg d hd)).trans (h.kap_ge t ht d hd)

theorem w0_le_wb (h : Sys1 w w0 w1 s av l kap) : w0 ≤ av w := by
  have := h.av_mono h.smul_one_le_w
  rwa [h.av_smul, h.av_one, mul_one] at this

theorem wb_le_w1 (h : Sys1 w w0 w1 s av l kap) : av w ≤ w1 := by
  have := h.av_mono h.w_le_smul_one
  rwa [h.av_smul, h.av_one, mul_one] at this

theorem av_const (h : Sys1 w w0 w1 s av l kap) (c : ℝ) : av (ContinuousMap.const K c) = c := by
  rw [flow_const_eq, h.av_smul, h.av_one, mul_one]

theorem l_const (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (c : ℝ) :
    l t (ContinuousMap.const K c) = c * l t 1 := by
  rw [flow_const_eq, h.l_smul t ht]

theorem kap_const (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (c : ℝ) :
    kap t (ContinuousMap.const K c) = c * (2 * av w - l t w) := by
  rw [flow_const_eq, h.kap_smul t ht, h.kap_one t ht]

theorem abs_av_le (h : Sys1 w w0 w1 s av l kap) (d : C(K, ℝ)) : |av d| ≤ ‖d‖ := by
  have := flow_abs_le h.av_add h.av_smul h.av_nonneg d
  rwa [h.av_one, mul_one] at this

theorem abs_l_le (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    |l t d| ≤ ‖d‖ * l t 1 :=
  flow_abs_le (h.l_add t ht) (h.l_smul t ht) (h.l_nonneg t ht) d

theorem y_nonneg (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) : 0 ≤ l t 1 :=
  h.l_nonneg t ht 1 (fun _ => zero_le_one)

theorem y_le_one (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) : l t 1 ≤ 1 := by
  have := h.l_le t ht 1 (fun _ => zero_le_one)
  rwa [h.av_one] at this

theorem abs_l_le_norm (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    |l t d| ≤ ‖d‖ :=
  (h.abs_l_le ht d).trans (mul_le_of_le_one_right (norm_nonneg d) (h.y_le_one ht))

theorem x_nonneg (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) : 0 ≤ l t w :=
  h.l_nonneg t ht w h.w_nonneg

theorem abs_kap_le (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    |kap t d| ≤ (2 * av w - l t w) * ‖d‖ := by
  have := flow_abs_le (h.kap_add t ht) (h.kap_smul t ht) (h.kap_nonneg ht) d
  rw [h.kap_one t ht] at this
  linarith

theorem abs_kap_le' (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    |kap t d| ≤ 2 * w1 * ‖d‖ := by
  refine (h.abs_kap_le ht d).trans (mul_le_mul_of_nonneg_right ?_ (norm_nonneg d))
  have h1 := h.wb_le_w1
  have h2 := h.x_nonneg ht
  linarith

theorem norm_Kop_le (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    ‖Kop w (av w) (kap t) d‖ ≤ 4 * w1 ^ 2 * ‖d‖ := by
  have hw1 := h.w1_pos.le
  have hwb : 0 ≤ av w := h.w0_pos.le.trans h.w0_le_wb
  have hd := norm_nonneg d
  rw [ContinuousMap.norm_le _ (by positivity)]
  intro x
  have h1 : Kop w (av w) (kap t) d x = w x * (kap t d - 2 * av w * d x) := by
    simp [Kop]
  rw [h1, Real.norm_eq_abs, abs_mul, abs_of_pos (h.w_apply_pos x)]
  have h2 : |kap t d - 2 * av w * d x| ≤ 4 * w1 * ‖d‖ := by
    have h3 := h.abs_kap_le' ht d
    have h4 : |2 * av w * d x| ≤ 2 * w1 * ‖d‖ := by
      rw [abs_mul, abs_of_nonneg (by positivity)]
      have h5 : |d x| ≤ ‖d‖ := d.norm_coe_le_norm x
      exact mul_le_mul (by linarith [h.wb_le_w1]) h5 (abs_nonneg _) (by positivity)
    calc |kap t d - 2 * av w * d x| ≤ |kap t d| + |2 * av w * d x| := abs_sub _ _
      _ ≤ 4 * w1 * ‖d‖ := by linarith
  calc w x * |kap t d - 2 * av w * d x| ≤ w1 * (4 * w1 * ‖d‖) :=
        mul_le_mul (h.w_le x) h2 (abs_nonneg _) hw1
    _ = 4 * w1 ^ 2 * ‖d‖ := by ring

/-- `x ≥ w0 y`. -/
theorem x_ge (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) : w0 * l t 1 ≤ l t w := by
  have := h.l_mono ht h.smul_one_le_w
  rwa [h.l_smul t ht] at this

/-- `x ≤ w1 y`. -/
theorem x_le (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) : l t w ≤ w1 * l t 1 := by
  have := h.l_mono ht h.w_le_smul_one
  rwa [h.l_smul t ht] at this

theorem y_zero (h : Sys1 w w0 w1 s av l kap) : l 0 1 = 1 := by
  rw [h.l_zero, h.av_one]

theorem zero_mem_Icc (h : Sys1 w w0 w1 s av l kap) : (0 : ℝ) ∈ Icc 0 s := ⟨le_rfl, h.s_nonneg⟩

/-- `y' = -x²`. -/
theorem y_deriv (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) :
    HasDerivWithinAt (fun r => l r 1) (-(l t w) ^ 2) (Icc 0 s) t := by
  have := h.l_deriv t ht 1
  rw [mul_one, h.kap_one t ht] at this
  convert this using 1
  ring

theorem y_pos (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) : 0 < l t 1 := by
  have hmono : MonotoneOn (fun r => l r 1 * Real.exp (w1 ^ 2 * r)) (Icc 0 s) := by
    refine flow_monotoneOn
      (f' := fun r => -(l r w) ^ 2 * Real.exp (w1 ^ 2 * r)
        + l r 1 * (Real.exp (w1 ^ 2 * r) * (w1 ^ 2))) (fun r hr => ?_) (fun r hr => ?_)
    · have h1 : HasDerivWithinAt (fun r => Real.exp (w1 ^ 2 * r))
          (Real.exp (w1 ^ 2 * r) * (w1 ^ 2)) (Icc 0 s) r := by
        have := ((hasDerivAt_id r).const_mul (w1 ^ 2)).exp
        simpa using this.hasDerivWithinAt
      exact (h.y_deriv hr).mul h1
    · have h2 := h.y_nonneg hr
      have h3 := h.y_le_one hr
      have h4 := h.x_nonneg hr
      have h5 := h.x_le hr
      have h6 : (l r w) ^ 2 ≤ w1 ^ 2 * l r 1 := by
        calc (l r w) ^ 2 ≤ (w1 * l r 1) ^ 2 := pow_le_pow_left₀ h4 h5 2
          _ = w1 ^ 2 * l r 1 * l r 1 := by ring
          _ ≤ w1 ^ 2 * l r 1 * 1 := by gcongr
          _ = w1 ^ 2 * l r 1 := mul_one _
      have h7 := Real.exp_pos (w1 ^ 2 * r)
      have : -(l r w) ^ 2 * Real.exp (w1 ^ 2 * r) + l r 1 * (Real.exp (w1 ^ 2 * r) * (w1 ^ 2))
          = Real.exp (w1 ^ 2 * r) * (w1 ^ 2 * l r 1 - (l r w) ^ 2) := by ring
      rw [this]
      exact mul_nonneg h7.le (by linarith)
  have h1 := hmono h.zero_mem_Icc ht ht.1
  simp only [h.y_zero, mul_zero, Real.exp_zero, mul_one] at h1
  have h2 := Real.exp_pos (w1 ^ 2 * t)
  by_contra h3
  have h4 : l t 1 * Real.exp (w1 ^ 2 * t) ≤ 0 :=
    mul_nonpos_of_nonpos_of_nonneg (not_lt.mp h3) h2.le
  linarith

theorem th_pos (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) : 0 < 1 / l t 1 :=
  one_div_pos.mpr (h.y_pos ht)

theorem one_le_th (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) : 1 ≤ 1 / l t 1 :=
  one_le_one_div (h.y_pos ht) (h.y_le_one ht)

/-- `ω ≥ w0`. -/
theorem om_ge (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) :
    w0 ≤ l t w * (1 / l t 1) := by
  rw [mul_one_div, le_div_iff₀ (h.y_pos ht)]
  exact h.x_ge ht

/-- `ω ≤ w1`. -/
theorem om_le (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) :
    l t w * (1 / l t 1) ≤ w1 := by
  rw [mul_one_div, div_le_iff₀ (h.y_pos ht)]
  exact h.x_le ht

/-- `θ' = ω²` with `ω = x θ`. -/
theorem th_deriv (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) :
    HasDerivWithinAt (fun r => 1 / l r 1) ((l t w * (1 / l t 1)) ^ 2) (Icc 0 s) t := by
  have h1 := (h.y_deriv ht).fun_inv (h.y_pos ht).ne'
  simp only [one_div]
  convert h1 using 1
  rw [mul_pow, inv_pow]
  ring

theorem th_zero (h : Sys1 w w0 w1 s av l kap) : 1 / l 0 1 = 1 := by
  rw [h.y_zero, one_div_one]

theorem th_mono (h : Sys1 w w0 w1 s av l kap) : MonotoneOn (fun r => 1 / l r 1) (Icc 0 s) :=
  flow_monotoneOn (fun _ hr => h.th_deriv hr) (fun _ _ => sq_nonneg _)

theorem th_ge (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) :
    1 + w0 ^ 2 * t ≤ 1 / l t 1 := by
  have hmono : MonotoneOn (fun r => 1 / l r 1 - w0 ^ 2 * r) (Icc 0 s) := by
    refine flow_monotoneOn
      (f' := fun r => (l r w * (1 / l r 1)) ^ 2 - w0 ^ 2) (fun r hr => ?_) (fun r hr => ?_)
    · have h1 : HasDerivWithinAt (fun r => w0 ^ 2 * r) (w0 ^ 2) (Icc 0 s) r := by
        simpa using ((hasDerivAt_id r).const_mul (w0 ^ 2)).hasDerivWithinAt
      exact (h.th_deriv hr).sub h1
    · exact sub_nonneg.mpr (pow_le_pow_left₀ h.w0_pos.le (h.om_ge hr) 2)
  have h1 := hmono h.zero_mem_Icc ht ht.1
  simp only [h.th_zero, mul_zero, sub_zero] at h1
  linarith

theorem th_le (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) :
    1 / l t 1 ≤ 1 + w1 ^ 2 * t := by
  have hmono : AntitoneOn (fun r => 1 / l r 1 - w1 ^ 2 * r) (Icc 0 s) := by
    refine flow_antitoneOn
      (f' := fun r => (l r w * (1 / l r 1)) ^ 2 - w1 ^ 2) (fun r hr => ?_) (fun r hr => ?_)
    · have h1 : HasDerivWithinAt (fun r => w1 ^ 2 * r) (w1 ^ 2) (Icc 0 s) r := by
        simpa using ((hasDerivAt_id r).const_mul (w1 ^ 2)).hasDerivWithinAt
      exact (h.th_deriv hr).sub h1
    · exact sub_nonpos.mpr (pow_le_pow_left₀ (h.w0_pos.le.trans (h.om_ge hr)) (h.om_le hr) 2)
  have h1 := hmono h.zero_mem_Icc ht ht.1
  simp only [h.th_zero, mul_zero, sub_zero] at h1
  linarith

theorem y_ge (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) :
    1 / (1 + w1 ^ 2 * t) ≤ l t 1 := by
  have h1 : 0 < 1 + w1 ^ 2 * t := by
    have := mul_nonneg (sq_nonneg w1) ht.1
    linarith
  exact (one_div_le (h.y_pos ht) h1).mp (h.th_le ht)

theorem y_le (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) :
    l t 1 ≤ 1 / (1 + w0 ^ 2 * t) := by
  have h1 : 0 < 1 + w0 ^ 2 * t := by
    have := mul_nonneg (sq_nonneg w0) ht.1
    linarith
  exact (le_one_div h1 (h.y_pos ht)).mp (h.th_ge ht)

end Sys1

theorem Sys1.l_w_mul_ge (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) {d : C(K, ℝ)}
    (hd : 0 ≤ d) : w0 * l t d ≤ l t (w * d) := by
  rw [← h.l_smul t ht]
  refine h.l_mono ht (fun x => ?_)
  have := mul_le_mul_of_nonneg_right (h.w_ge x) (hd x)
  simpa using this

/-- Harnack bound, with a constant that depends on `w0, w1` only. -/
theorem harnack (w0 w1 : ℝ) (h0 : 0 < w0) :
    ∃ B : ℝ, 1 ≤ B ∧ ∀ (w : C(K, ℝ)) (s : ℝ) (av : C(K, ℝ) → ℝ) (l kap : ℝ → C(K, ℝ) → ℝ),
      Sys1 w w0 w1 s av l kap → ∀ t ∈ Icc 0 s, ∀ d, 0 ≤ d → l t d ≤ B * l t 1 * av d := by
  set q : ℝ := w1 ^ 2 / w0 ^ 2 with hq
  have hw02 : 0 < w0 ^ 2 := by positivity
  have hq0 : 0 ≤ q := by positivity
  have hqw : q * w0 ^ 2 = w1 ^ 2 := div_mul_cancel₀ _ hw02.ne'
  set T : ℝ := q / w0 ^ 2 with hT
  have hT0 : 0 ≤ T := by positivity
  have hTw : T * w0 ^ 2 = q := div_mul_cancel₀ _ hw02.ne'
  set B : ℝ := (1 + q) ^ 2 with hB
  have hB1 : 1 + q ^ 2 ≤ B := by nlinarith
  have hB2 : 2 * q ≤ B := by nlinarith [sq_nonneg q]
  have hB0 : 0 ≤ B := by positivity
  refine ⟨B, by nlinarith [sq_nonneg q], ?_⟩
  intro w s av l kap h t ht d hd
  have hav := h.av_nonneg d hd
  have hearly : ∀ r ∈ Icc 0 s, r ≤ T → l r d ≤ B * l r 1 * av d := by
    intro r hr hrT
    have h2 : 1 / l r 1 ≤ B := by
      refine (h.th_le hr).trans (le_trans ?_ hB1)
      have h3 : w1 ^ 2 * r ≤ w1 ^ 2 * T := mul_le_mul_of_nonneg_left hrT (sq_nonneg w1)
      have h4 : w1 ^ 2 * T = q ^ 2 := by rw [← hqw, mul_assoc, mul_comm (w0 ^ 2) T, hTw, sq]
      linarith
    have h3 : 1 ≤ B * l r 1 := by rwa [div_le_iff₀ (h.y_pos hr)] at h2
    calc l r d ≤ av d := h.l_le r hr d hd
      _ = 1 * av d := (one_mul _).symm
      _ ≤ B * l r 1 * av d := mul_le_mul_of_nonneg_right h3 hav
  rcases le_total t T with htT | htT
  · exact hearly t ht htT
  have hTmem : T ∈ Icc 0 s := ⟨hT0, htT.trans ht.2⟩
  have hsub : Icc T s ⊆ Icc 0 s := Icc_subset_Icc_left hT0
  have hanti : AntitoneOn
      (fun r => (l r d - B * l r 1 * av d) * Real.exp (2 * w0 ^ 2 * r)) (Icc T s) := by
    refine flow_antitoneOn
      (f' := fun r => ((l r w * kap r d - 2 * av w * l r (w * d))
          - B * (-(l r w) ^ 2) * av d) * Real.exp (2 * w0 ^ 2 * r)
        + (l r d - B * l r 1 * av d) * (Real.exp (2 * w0 ^ 2 * r) * (2 * w0 ^ 2)))
      (fun r hr => ?_) (fun r hr => ?_)
    · have h1 : HasDerivWithinAt (fun r => Real.exp (2 * w0 ^ 2 * r))
          (Real.exp (2 * w0 ^ 2 * r) * (2 * w0 ^ 2)) (Icc T s) r := by
        have := ((hasDerivAt_id r).const_mul (2 * w0 ^ 2)).exp
        simpa using this.hasDerivWithinAt
      have h2 := (h.l_deriv r (hsub hr) d).mono hsub
      have h3 := (h.y_deriv (hsub hr)).mono hsub
      exact (h2.sub ((h3.const_mul B).mul_const (av d))).mul h1
    · have hr0 := hsub hr
      have hy := h.y_pos hr0
      have hyav : 0 ≤ l r 1 * av d := mul_nonneg hy.le hav
      have hx0 := h.x_nonneg hr0
      have hx := h.x_le hr0
      have hld := h.l_nonneg r hr0 d hd
      -- `w1² y ≤ w0²`
      have e1 : w1 ^ 2 * l r 1 ≤ w0 ^ 2 := by
        have h5 := h.th_ge hr0
        rw [le_div_iff₀ hy] at h5
        have h6 : q ≤ 1 + w0 ^ 2 * r := by
          have : T * w0 ^ 2 ≤ r * w0 ^ 2 := mul_le_mul_of_nonneg_right hr.1 hw02.le
          linarith
        have h7 : q * l r 1 ≤ 1 := (mul_le_mul_of_nonneg_right h6 hy.le).trans h5
        calc w1 ^ 2 * l r 1 = w0 ^ 2 * (q * l r 1) := by rw [← hqw]; ring
          _ ≤ w0 ^ 2 * 1 := mul_le_mul_of_nonneg_left h7 hw02.le
          _ = w0 ^ 2 := mul_one _
      have e2 : l r w * kap r d ≤ 2 * w1 ^ 2 * (l r 1 * av d) := by
        calc l r w * kap r d ≤ (w1 * l r 1) * (2 * w1 * av d) :=
              mul_le_mul hx (h.kap_le r hr0 d hd) (h.kap_nonneg hr0 d hd)
                (mul_nonneg h.w1_pos.le hy.le)
          _ = 2 * w1 ^ 2 * (l r 1 * av d) := by ring
      have e3 : 2 * w0 ^ 2 * l r d ≤ 2 * av w * l r (w * d) := by
        have h5 := h.l_w_mul_ge hr0 hd
        have h6 := h.w0_le_wb
        have h7 : w0 * (w0 * l r d) ≤ av w * l r (w * d) :=
          mul_le_mul h6 h5 (mul_nonneg h0.le hld) (h0.le.trans h6)
        nlinarith
      have e4 : B * (l r w) ^ 2 * av d ≤ B * w0 ^ 2 * (l r 1 * av d) := by
        have h5 : (l r w) ^ 2 ≤ w0 ^ 2 * l r 1 := by
          calc (l r w) ^ 2 ≤ (w1 * l r 1) ^ 2 := pow_le_pow_left₀ hx0 hx 2
            _ = (w1 ^ 2 * l r 1) * l r 1 := by ring
            _ ≤ w0 ^ 2 * l r 1 := mul_le_mul_of_nonneg_right e1 hy.le
        have h6 : B * (l r w) ^ 2 ≤ B * (w0 ^ 2 * l r 1) := mul_le_mul_of_nonneg_left h5 hB0
        calc B * (l r w) ^ 2 * av d ≤ B * (w0 ^ 2 * l r 1) * av d :=
              mul_le_mul_of_nonneg_right h6 hav
          _ = B * w0 ^ 2 * (l r 1 * av d) := by ring
      have e5 : 2 * w1 ^ 2 * (l r 1 * av d) ≤ B * w0 ^ 2 * (l r 1 * av d) := by
        refine mul_le_mul_of_nonneg_right ?_ hyav
        rw [← hqw]
        nlinarith
      have e6 : (l r w * kap r d - 2 * av w * l r (w * d)) - B * (-(l r w) ^ 2) * av d
          + (l r d - B * l r 1 * av d) * (2 * w0 ^ 2) ≤ 0 := by
        have : (l r w * kap r d - 2 * av w * l r (w * d)) - B * (-(l r w) ^ 2) * av d
          + (l r d - B * l r 1 * av d) * (2 * w0 ^ 2)
          = (l r w * kap r d) - (2 * av w * l r (w * d)) + B * (l r w) ^ 2 * av d
            + 2 * w0 ^ 2 * l r d - 2 * (B * w0 ^ 2 * (l r 1 * av d)) := by ring
        rw [this]
        linarith
      have h8 := Real.exp_pos (2 * w0 ^ 2 * r)
      have h9 := mul_nonpos_of_nonneg_of_nonpos h8.le e6
      refine le_trans (le_of_eq ?_) h9
      ring
  have h1 := hanti ⟨le_rfl, hTmem.2⟩ ⟨htT, ht.2⟩ htT
  have h2 : (l T d - B * l T 1 * av d) * Real.exp (2 * w0 ^ 2 * T) ≤ 0 :=
    mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (hearly T hTmem le_rfl)) (Real.exp_pos _).le
  have h3 : (l t d - B * l t 1 * av d) * Real.exp (2 * w0 ^ 2 * t) ≤ 0 := h1.trans h2
  have h4 := Real.exp_pos (2 * w0 ^ 2 * t)
  by_contra h5
  have h6 : 0 < l t d - B * l t 1 * av d := sub_pos.mpr (not_le.mp h5)
  exact absurd (mul_pos h6 h4) (not_lt.mpr h3)

private theorem flow_Kop_eq (w : C(K, ℝ)) (wb : ℝ) (kp : C(K, ℝ) → ℝ) (d : C(K, ℝ)) :
    Kop w wb kp d = kp d • w - (2 * wb) • (w * d) := by
  ext x
  simp [Kop]
  ring

private theorem flow_Kop_apply (w : C(K, ℝ)) (wb : ℝ) (kp : C(K, ℝ) → ℝ) (d : C(K, ℝ)) (x : K) :
    Kop w wb kp d x = w x * (kp d - 2 * wb * d x) := by
  simp [Kop]

/-! ## Part 1: existence -/

/-- Gluing two solutions of an ODE at a common time. -/
private theorem flow_ode_glue {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {v : ℝ → E → E} {a m b : ℝ} (ham : a ≤ m) (hmb : m ≤ b) {p1 p2 : ℝ → E} (hm : p1 m = p2 m)
    (h1 : ∀ t ∈ Icc a m, HasDerivWithinAt p1 (v t (p1 t)) (Icc a m) t)
    (h2 : ∀ t ∈ Icc m b, HasDerivWithinAt p2 (v t (p2 t)) (Icc m b) t) :
    ∃ p : ℝ → E, p b = p2 b ∧ ∀ t ∈ Icc a b, HasDerivWithinAt p (v t (p t)) (Icc a b) t := by
  classical
  set p : ℝ → E := fun t => if t ≤ m then p1 t else p2 t with hp
  have hp1 : ∀ t ∈ Icc a m, p t = p1 t := fun t ht => ite_eq_left ht.2
  have hp2 : ∀ t ∈ Icc m b, p t = p2 t := by
    intro t ht
    rcases eq_or_lt_of_le ht.1 with h | h
    · rw [← h, ← hm]
      exact ite_eq_left le_rfl
    · exact ite_eq_right (not_le.mpr h)
  refine ⟨p, hp2 b ⟨hmb, le_rfl⟩, fun t ht => ?_⟩
  rw [← Icc_union_Icc_eq_Icc ham hmb]
  refine HasDerivWithinAt.union ?_ ?_
  · by_cases h : t ≤ m
    · have ht' : t ∈ Icc a m := ⟨ht.1, h⟩
      rw [hp1 t ht']
      exact (h1 t ht').congr hp1 (hp1 t ht')
    · refine HasFDerivWithinAt.of_notMem_closure ?_
      rw [isClosed_Icc.closure_eq]
      exact fun h' => h h'.2
  · by_cases h : m ≤ t
    · have ht' : t ∈ Icc m b := ⟨h, ht.2⟩
      rw [hp2 t ht']
      exact (h2 t ht').congr hp2 (hp2 t ht')
    · refine HasFDerivWithinAt.of_notMem_closure ?_
      rw [isClosed_Icc.closure_eq]
      exact fun h' => h h'.1

/-- Short time existence for a vector field with linear growth, with terminal condition. -/
private theorem flow_ode_exists_short {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [CompleteSpace E] {v : ℝ → E → E} {L : NNReal} {a b : ℝ} (hab : a ≤ b)
    (hlip : ∀ t ∈ Icc a b, ∀ x y, ‖v t x - v t y‖ ≤ L * ‖x - y‖)
    (hzero : ∀ t ∈ Icc a b, v t 0 = 0)
    (hcont : ∀ x, ContinuousOn (fun t => v t x) (Icc a b))
    (hshort : L * (b - a) ≤ 1 / 2) (D : E) :
    ∃ p : ℝ → E, p b = D ∧ ∀ t ∈ Icc a b, HasDerivWithinAt p (v t (p t)) (Icc a b) t := by
  have hpl : IsPicardLindelof v (⟨b, right_mem_Icc.mpr hab⟩ : Icc a b) D ‖D‖₊ 0
      (2 * L * ‖D‖₊) L := by
    refine ⟨fun t ht => ?_, fun x _ => hcont x, fun t ht x hx => ?_, ?_⟩
    · refine LipschitzOnWith.of_dist_le_mul fun x _ y _ => ?_
      rw [dist_eq_norm, dist_eq_norm]
      exact hlip t ht x y
    · have h1 := hlip t ht x 0
      rw [hzero t ht, sub_zero, sub_zero] at h1
      have h2 : ‖x‖ ≤ 2 * ‖D‖ := by
        have h3 : ‖x - D‖ ≤ ‖D‖ := by simpa [dist_eq_norm] using hx
        have h4 : ‖x‖ ≤ ‖x - D‖ + ‖D‖ := by simpa using norm_add_le (x - D) D
        linarith
      calc ‖v t x‖ ≤ L * ‖x‖ := h1
        _ ≤ L * (2 * ‖D‖) := mul_le_mul_of_nonneg_left h2 L.2
        _ = ((2 * L * ‖D‖₊ : NNReal) : ℝ) := by push_cast; ring
    · have h1 : max (b - ((⟨b, right_mem_Icc.mpr hab⟩ : Icc a b) : ℝ))
          (((⟨b, right_mem_Icc.mpr hab⟩ : Icc a b) : ℝ) - a) = b - a := by
        simp [hab]
      rw [h1]
      push_cast
      have h2 := mul_le_mul_of_nonneg_right hshort (norm_nonneg D)
      nlinarith
  exact hpl.exists_eq_forall_mem_Icc_hasDerivWithinAt₀

/-- Global existence on a compact interval for a vector field with linear growth, with terminal
condition. -/
private theorem flow_ode_exists {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [CompleteSpace E] {v : ℝ → E → E} {L : NNReal} (n : ℕ) : ∀ {a b : ℝ}, a ≤ b →
    (∀ t ∈ Icc a b, ∀ x y, ‖v t x - v t y‖ ≤ L * ‖x - y‖) →
    (∀ t ∈ Icc a b, v t 0 = 0) →
    (∀ x, ContinuousOn (fun t => v t x) (Icc a b)) →
    L * (b - a) ≤ 2 ^ n / 2 → ∀ D : E,
    ∃ p : ℝ → E, p b = D ∧ ∀ t ∈ Icc a b, HasDerivWithinAt p (v t (p t)) (Icc a b) t := by
  induction n with
  | zero =>
    intro a b hab hlip hzero hcont hshort D
    exact flow_ode_exists_short hab hlip hzero hcont (by simpa using hshort) D
  | succ n ih =>
    intro a b hab hlip hzero hcont hshort D
    set m : ℝ := (a + b) / 2 with hm
    have ham : a ≤ m := by rw [hm]; linarith
    have hmb : m ≤ b := by rw [hm]; linarith
    have hs1 : Icc a m ⊆ Icc a b := Icc_subset_Icc_right hmb
    have hs2 : Icc m b ⊆ Icc a b := Icc_subset_Icc_left ham
    rw [pow_succ] at hshort
    obtain ⟨p2, hp2, hp2'⟩ := ih hmb (fun t ht => hlip t (hs2 ht)) (fun t ht => hzero t (hs2 ht))
      (fun x => (hcont x).mono hs2) (by
        have : (L : ℝ) * (b - m) = L * (b - a) / 2 := by rw [hm]; ring
        rw [this]
        linarith) D
    obtain ⟨p1, hp1, hp1'⟩ := ih ham (fun t ht => hlip t (hs1 ht)) (fun t ht => hzero t (hs1 ht))
      (fun x => (hcont x).mono hs1) (by
        have : (L : ℝ) * (m - a) = L * (b - a) / 2 := by rw [hm]; ring
        rw [this]
        linarith) (p2 m)
    obtain ⟨p, hp, hp'⟩ := flow_ode_glue ham hmb hp1 hp1' hp2'
    exact ⟨p, hp.trans hp2, hp'⟩

theorem Sys1.exists_backward (h : Sys1 w w0 w1 s av l kap) {t0 : ℝ} (ht0 : t0 ∈ Icc 0 s)
    (D : C(K, ℝ)) : ∃ p : ℝ → C(K, ℝ), IsBackward w av kap t0 D p := by
  have hsub : Icc 0 t0 ⊆ Icc 0 s := Icc_subset_Icc_right ht0.2
  set L : NNReal := ⟨4 * w1 ^ 2, by positivity⟩ with hL
  have hLv : (L : ℝ) = 4 * w1 ^ 2 := rfl
  obtain ⟨n, hn⟩ : ∃ n : ℕ, (L : ℝ) * (t0 - 0) * 2 < 2 ^ n :=
    pow_unbounded_of_one_lt _ one_lt_two
  refine flow_ode_exists (v := fun t d => -(Kop w (av w) (kap t) d)) (L := L) n ht0.1
    (fun t ht x y => ?_) (fun t ht => ?_) (fun x => ?_) (by linarith) D
  · have h1 : -(Kop w (av w) (kap t) x) - -(Kop w (av w) (kap t) y)
        = -(Kop w (av w) (kap t) (x - y)) := by
      rw [flow_Kop_eq, flow_Kop_eq, flow_Kop_eq, h.kap_sub (hsub ht), sub_smul, mul_sub, smul_sub]
      abel
    rw [h1, norm_neg, hLv]
    exact h.norm_Kop_le (hsub ht) (x - y)
  · have h1 : kap t 0 = 0 := by
      have := h.kap_smul t (hsub ht) 0 0
      rwa [zero_smul, zero_mul] at this
    rw [flow_Kop_eq, h1, zero_smul, mul_zero, smul_zero, sub_zero, neg_zero]
  · simp only [flow_Kop_eq]
    exact ((((h.kap_cont x).mono hsub).smul continuousOn_const).sub continuousOn_const).neg

/-! ## Part 2: conservation -/

/-- Product rule for a time dependent, uniformly bounded linear functional along a curve. -/
private theorem flow_deriv_functional {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {φ : ℝ → E → ℝ} {S : Set ℝ} {t M φ' : ℝ} {p : ℝ → E} {p' : E}
    (hadd : ∀ r ∈ S, ∀ d e, φ r (d + e) = φ r d + φ r e)
    (hsmul : ∀ r ∈ S, ∀ (c : ℝ) d, φ r (c • d) = c * φ r d)
    (hbd : ∀ r ∈ S, ∀ d, |φ r d| ≤ M * ‖d‖)
    (hφ : HasDerivWithinAt (fun r => φ r (p t)) φ' S t)
    (hcont : ContinuousWithinAt (fun r => φ r p') S t)
    (hp : HasDerivWithinAt p p' S t) :
    HasDerivWithinAt (fun r => φ r (p r)) (φ' + φ t p') S t := by
  have hsub : ∀ r ∈ S, ∀ d e, φ r (d - e) = φ r d - φ r e := by
    intro r hr d e
    have := hadd r hr (d - e) e
    rw [sub_add_cancel] at this
    linarith
  rw [hasDerivWithinAt_iff_isLittleO] at hp hφ ⊢
  have h1 : (fun r => φ r (p r - p t - (r - t) • p')) =o[𝓝[S] t] fun r => r - t := by
    refine Asymptotics.IsBigO.trans_isLittleO (Asymptotics.IsBigO.of_bound M ?_) hp
    filter_upwards [self_mem_nhdsWithin] with r hr
    exact hbd r hr _
  have h2 : (fun r => (r - t) * (φ r p' - φ t p')) =o[𝓝[S] t] fun r => r - t := by
    have h3 : (fun r => φ r p' - φ t p') =o[𝓝[S] t] fun _ => (1 : ℝ) := by
      rw [Asymptotics.isLittleO_one_iff]
      have := hcont.tendsto.sub_const (φ t p')
      rwa [sub_self] at this
    simpa using (Asymptotics.isBigO_refl (fun r => r - t) (𝓝[S] t)).mul_isLittleO h3
  refine ((hφ.add h1).add h2).congr' ?_ (Eventually.of_forall fun _ => rfl)
  filter_upwards [self_mem_nhdsWithin] with r hr
  rw [hsub r hr, hsub r hr, hsmul r hr]
  simp only [smul_eq_mul]
  ring

theorem Sys1.l_neg (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s) (d : C(K, ℝ)) :
    l t (-d) = -l t d := by
  rw [← neg_one_smul ℝ d, h.l_smul t ht, neg_one_mul]

theorem Sys1.conservation (h : Sys1 w w0 w1 s av l kap) {t0 : ℝ} (ht0 : t0 ≤ s) {D : C(K, ℝ)}
    {p : ℝ → C(K, ℝ)} (hp : IsBackward w av kap t0 D p) : ∀ t ∈ Icc 0 t0, l t (p t) = l t0 D := by
  have hsub : Icc 0 t0 ⊆ Icc 0 s := Icc_subset_Icc_right ht0
  have hder : ∀ r ∈ Icc 0 t0, HasDerivWithinAt (fun r => l r (p r)) 0 (Icc 0 t0) r := by
    intro r hr
    have hr' := hsub hr
    have h1 := flow_deriv_functional (M := 1) (fun q hq => h.l_add q (hsub hq))
      (fun q hq => h.l_smul q (hsub hq))
      (fun q hq d => by rw [one_mul]; exact h.abs_l_le_norm (hsub hq) d)
      ((h.l_deriv r hr' (p r)).mono hsub)
      (((h.l_deriv r hr' _).mono hsub).continuousWithinAt) (hp.2 r hr)
    convert h1 using 1
    rw [h.l_neg hr', flow_Kop_eq, h.l_sub hr', h.l_smul r hr', h.l_smul r hr']
    ring
  intro t ht
  have ht0' : t0 ∈ Icc 0 t0 := ⟨ht.1.trans ht.2, le_rfl⟩
  have h1 := flow_monotoneOn hder (fun _ _ => le_rfl) ht ht0' ht.2
  have h2 := flow_antitoneOn hder (fun _ _ => le_rfl) ht ht0' ht.2
  have h3 := le_antisymm h1 h2
  simp only [hp.1] at h3
  exact h3

/-! ## Part 3: contraction -/

/-- Gronwall estimate from a one-sided bound on the norm of a short Euler step. -/
private theorem flow_euler_gronwall {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {g g' : ℝ → E} {T k b : ℝ}
    (hg : ∀ u ∈ Icc 0 T, HasDerivWithinAt g (g' u) (Icc 0 T) u)
    (hstep : ∀ u ∈ Ico 0 T, ∃ δ > 0, ∀ η ∈ Ioo 0 δ,
      ‖g u + η • g' u‖ ≤ (1 - k * η) * ‖g u‖ + η * b) :
    ∀ u ∈ Icc 0 T, ‖g u‖ ≤ gronwallBound ‖g 0‖ (-k) b u := by
  have hcont : ContinuousOn (fun u => ‖g u‖) (Icc 0 T) :=
    fun u hu => (hg u hu).continuousWithinAt.norm
  have key := le_gronwallBound_of_liminf_deriv_right_le (f := fun u => ‖g u‖)
    (f' := fun u => -k * ‖g u‖ + b) (δ := ‖g 0‖) (K := -k) (ε := b) hcont ?_ le_rfl
    (fun x _ => le_rfl)
  · intro u hu
    have := key u hu
    rwa [sub_zero] at this
  · intro x hx r hr
    refine Eventually.frequently ?_
    obtain ⟨δ, hδ, hstep'⟩ := hstep x hx
    have hx' : x ∈ Icc 0 T := Ico_subset_Icc_self hx
    have hd : HasDerivWithinAt g (g' x) (Ioi x) x := by
      refine (hg x hx').mono_of_mem_nhdsWithin ?_
      exact mem_of_superset (Ioc_mem_nhdsGT hx.2) (fun z hz => ⟨hx.1.trans hz.1.le, hz.2⟩)
    rw [hasDerivWithinAt_iff_isLittleO] at hd
    set ε : ℝ := (r - (-k * ‖g x‖ + b)) / 2 with hε
    have hε0 : 0 < ε := by
      rw [hε]
      linarith
    have h1 := hd.bound hε0
    have h2 : ∀ᶠ z in 𝓝[>] x, z ∈ Ioo x (x + δ) := Ioo_mem_nhdsGT (by linarith)
    filter_upwards [h1, h2] with z hz1 hz2
    have hzx : 0 < z - x := sub_pos.mpr hz2.1
    have h3 := hstep' (z - x) ⟨hzx, by linarith [hz2.2]⟩
    rw [Real.norm_eq_abs, abs_of_pos hzx] at hz1
    have h4 : ‖g z‖ ≤ ‖g z - g x - (z - x) • g' x‖ + ‖g x + (z - x) • g' x‖ := by
      have : g z = (g z - g x - (z - x) • g' x) + (g x + (z - x) • g' x) := by abel
      calc ‖g z‖ = ‖(g z - g x - (z - x) • g' x) + (g x + (z - x) • g' x)‖ := by rw [← this]
        _ ≤ _ := norm_add_le _ _
    rw [inv_mul_lt_iff₀ hzx]
    have h5 : r = 2 * ε + (-k * ‖g x‖ + b) := by rw [hε]; ring
    have h6 : 0 < ε * (z - x) := mul_pos hε0 hzx
    rw [h5]
    nlinarith

/-- `|κ d| ≤ (2 w̄ - w0 / B) ‖d‖` on the kernel of `l t`, where `B` is a Harnack constant. -/
theorem Sys1.abs_kap_le_of_l_eq_zero (h : Sys1 w w0 w1 s av l kap) {t : ℝ} (ht : t ∈ Icc 0 s)
    {B : ℝ} (hB : 0 < B) (hH : ∀ d, 0 ≤ d → l t d ≤ B * l t 1 * av d) {d : C(K, ℝ)}
    (hd : l t d = 0) : |kap t d| ≤ (2 * av w - w0 / B) * ‖d‖ := by
  have hy := h.y_pos ht
  have hBy : 0 < B * l t 1 := mul_pos hB hy
  have key := flow_abs_le (φ := fun e => kap t e - w0 / (B * l t 1) * l t e)
    (fun e f => by simp only [h.kap_add t ht, h.l_add t ht]; ring)
    (fun c e => by simp only [h.kap_smul t ht, h.l_smul t ht]; ring)
    (fun e he => by
      have h1 := h.kap_ge t ht e he
      have h2 : w0 / (B * l t 1) * l t e ≤ w0 * av e := by
        rw [div_mul_eq_mul_div, div_le_iff₀ hBy, mul_assoc]
        refine mul_le_mul_of_nonneg_left ?_ h.w0_pos.le
        rw [mul_comm (av e)]
        exact hH e he
      linarith) d
  simp only [hd, mul_zero, sub_zero, h.kap_one t ht] at key
  have h3 : w0 / (B * l t 1) * l t 1 = w0 / B := by
    field_simp
  rw [h3] at key
  refine key.trans ?_
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_right (by linarith [h.x_nonneg ht]) (norm_nonneg d)

/-- The derivative of `u ↦ g (t0 - u)`. -/
private theorem flow_deriv_reverse {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {q : ℝ → E} {q' : E} {t0 u : ℝ} (hq : HasDerivWithinAt q q' (Icc 0 t0) (t0 - u)) :
    HasDerivWithinAt (fun v => q (t0 - v)) (-q') (Icc 0 t0) u := by
  have h1 : HasDerivWithinAt (fun v : ℝ => t0 - v) (-1) (Icc 0 t0) u := by
    simpa using ((hasDerivAt_id u).const_sub t0).hasDerivWithinAt
  have h2 : MapsTo (fun v : ℝ => t0 - v) (Icc 0 t0) (Icc 0 t0) :=
    fun v hv => ⟨sub_nonneg.mpr hv.2, by linarith [hv.1]⟩
  have h3 := HasDerivWithinAt.scomp (h := fun v : ℝ => t0 - v) u hq h1 h2
  rw [neg_one_smul] at h3
  exact h3

/-- Maximum principle: backward solutions are bounded by their terminal value. -/
theorem Sys1.norm_backward_le (h : Sys1 w w0 w1 s av l kap) {t0 : ℝ} (ht0 : t0 ≤ s) {D : C(K, ℝ)}
    {p : ℝ → C(K, ℝ)} (hp : IsBackward w av kap t0 D p) : ∀ t ∈ Icc 0 t0, ‖p t‖ ≤ ‖D‖ := by
  intro t ht
  have hw1 := h.w1_pos
  have hwb : 0 < av w := h.w0_pos.trans_le h.w0_le_wb
  have hrev : ∀ u ∈ Icc 0 t0, t0 - u ∈ Icc 0 t0 :=
    fun v hv => ⟨sub_nonneg.mpr hv.2, by linarith [hv.1]⟩
  have hsub : Icc 0 t0 ⊆ Icc 0 s := Icc_subset_Icc_right ht0
  have key := flow_euler_gronwall (g := fun u => p (t0 - u))
    (g' := fun u => Kop w (av w) (kap (t0 - u)) (p (t0 - u))) (T := t0) (k := 0) (b := 0)
    (fun u hu => by
      have := flow_deriv_reverse (hp.2 (t0 - u) (hrev u hu))
      rwa [neg_neg] at this)
    (fun u hu => by
      refine ⟨1 / (2 * w1 ^ 2), by positivity, fun η hη => ?_⟩
      have hu' := hsub (hrev u (Ico_subset_Icc_self hu))
      set r := t0 - u
      set d := p r
      have hd := norm_nonneg d
      rw [zero_mul, sub_zero, one_mul, mul_zero, add_zero, ContinuousMap.norm_le _ hd]
      intro x
      have hwx := h.w_apply_pos x
      have h1 : (d + η • Kop w (av w) (kap r) d) x
          = (1 - η * (2 * av w * w x)) * d x + η * w x * kap r d := by
        simp only [ContinuousMap.add_apply, ContinuousMap.smul_apply, flow_Kop_apply, smul_eq_mul]
        ring
      have h2 : η * (2 * av w * w x) ≤ 1 := by
        have h3 : 2 * av w * w x ≤ 2 * w1 ^ 2 := by
          nlinarith [h.wb_le_w1, h.w_le x]
        have h4 := hη.2.le
        rw [le_div_iff₀ (by positivity)] at h4
        exact (mul_le_mul_of_nonneg_left h3 hη.1.le).trans h4
      have h5 : |d x| ≤ ‖d‖ := d.norm_coe_le_norm x
      have h6 := h.abs_kap_le hu' d
      have h7 : 0 ≤ η * w x := mul_nonneg hη.1.le hwx.le
      rw [h1, Real.norm_eq_abs]
      calc |(1 - η * (2 * av w * w x)) * d x + η * w x * kap r d|
          ≤ |(1 - η * (2 * av w * w x)) * d x| + |η * w x * kap r d| := abs_add_le _ _
        _ = (1 - η * (2 * av w * w x)) * |d x| + η * w x * |kap r d| := by
            rw [abs_mul, abs_mul, abs_of_nonneg (sub_nonneg.mpr h2), abs_of_nonneg h7]
        _ ≤ (1 - η * (2 * av w * w x)) * ‖d‖ + η * w x * ((2 * av w - l r w) * ‖d‖) :=
            add_le_add (mul_le_mul_of_nonneg_left h5 (sub_nonneg.mpr h2))
              (mul_le_mul_of_nonneg_left h6 h7)
        _ = ‖d‖ - η * w x * l r w * ‖d‖ := by ring
        _ ≤ ‖d‖ := by
            have := mul_nonneg (mul_nonneg h7 (h.x_nonneg hu')) hd
            linarith)
    (t0 - t) (hrev t ht)
  simp only [sub_sub_cancel, sub_zero, hp.1, gronwallBound_ε0, neg_zero, zero_mul, Real.exp_zero,
    mul_one] at key
  exact key

private theorem flow_gronwallBound_le {δ k b u : ℝ} (hk : 0 < k) (hb : 0 ≤ b) :
    gronwallBound δ (-k) b u ≤ δ * Real.exp (-k * u) + b / k := by
  rw [gronwallBound_of_K_ne_0 (neg_ne_zero.mpr hk.ne')]
  have h1 : 0 ≤ b / k * Real.exp (-k * u) :=
    mul_nonneg (div_nonneg hb hk.le) (Real.exp_pos _).le
  have h2 : b / -k * (Real.exp (-k * u) - 1) = b / k - b / k * Real.exp (-k * u) := by
    rw [div_neg]
    ring
  simp only [h2]
  linarith

/-- Contraction with the explicit rate `w0² / B`, where `B` is a Harnack constant. -/
theorem Sys1.contraction_aux (h : Sys1 w w0 w1 s av l kap) {B : ℝ} (hB : 1 ≤ B)
    (hH : ∀ t ∈ Icc 0 s, ∀ d, 0 ≤ d → l t d ≤ B * l t 1 * av d)
    {t0 : ℝ} (ht0 : t0 ≤ s) {D : C(K, ℝ)} {p : ℝ → C(K, ℝ)}
    (hp : IsBackward w av kap t0 D p) :
    ∀ t ∈ Icc 0 t0, ‖p t - ContinuousMap.const K (l t0 D * (1 / l t 1))‖ ≤
      ‖D - ContinuousMap.const K (l t0 D * (1 / l t0 1))‖ * Real.exp (-(w0 ^ 2 / B) * (t0 - t))
        + w1 ^ 2 * |l t0 D| / (w0 ^ 2 / B) := by
  intro t ht
  have hB0 : 0 < B := one_pos.trans_le hB
  have hw0 := h.w0_pos
  have hw1 := h.w1_pos
  have hwb : 0 < av w := h.w0_pos.trans_le h.w0_le_wb
  have hrev : ∀ u ∈ Icc 0 t0, t0 - u ∈ Icc 0 t0 :=
    fun v hv => ⟨sub_nonneg.mpr hv.2, by linarith [hv.1]⟩
  have hsub : Icc 0 t0 ⊆ Icc 0 s := Icc_subset_Icc_right ht0
  set a := l t0 D with ha
  set q : ℝ → C(K, ℝ) := fun r => p r - ContinuousMap.const K (a * (1 / l r 1)) with hq
  have hqd : ∀ r ∈ Icc 0 t0, HasDerivWithinAt q
      (-(Kop w (av w) (kap r) (p r) + ContinuousMap.const K (a * (l r w * (1 / l r 1)) ^ 2)))
      (Icc 0 t0) r := by
    intro r hr
    have h1 := (((h.th_deriv (hsub hr)).mono hsub).const_mul a).smul_const (1 : C(K, ℝ))
    have h2 := (hp.2 r hr).sub h1
    simp only [← flow_const_eq] at h2
    convert h2 using 1
    rw [neg_add, sub_eq_add_neg]
  have hlq : ∀ r ∈ Icc 0 t0, l r (q r) = 0 := by
    intro r hr
    rw [hq]
    simp only
    rw [h.l_sub (hsub hr), h.l_const (hsub hr), h.conservation ht0 hp r hr, mul_assoc,
      one_div_mul_cancel (h.y_pos (hsub hr)).ne', mul_one, sub_self]
  have key := flow_euler_gronwall (g := fun u => q (t0 - u))
    (g' := fun u => Kop w (av w) (kap (t0 - u)) (p (t0 - u))
      + ContinuousMap.const K (a * (l (t0 - u) w * (1 / l (t0 - u) 1)) ^ 2))
    (T := t0) (k := w0 ^ 2 / B) (b := w1 ^ 2 * |a|)
    (fun u hu => by
      have := flow_deriv_reverse (hqd (t0 - u) (hrev u hu))
      rwa [neg_neg] at this)
    (fun u hu => by
      refine ⟨1 / (2 * w1 ^ 2), by positivity, fun η hη => ?_⟩
      have hru := hrev u (Ico_subset_Icc_self hu)
      have hu' := hsub hru
      have hl0 := hlq _ hru
      generalize t0 - u = r at hru hu' hl0 ⊢
      have hom0 := h.om_ge hu'
      have hom1 := h.om_le hu'
      set om := l r w * (1 / l r 1) with hom
      have hpq : p r = q r + ContinuousMap.const K (a * (1 / l r 1)) := by
        rw [hq]
        simp only [sub_add_cancel]
      generalize q r = d at hl0 hpq ⊢
      have hd := norm_nonneg d
      have hη0 := hη.1
      have hcontr := h.abs_kap_le_of_l_eq_zero hu' hB0 (hH r hu') hl0
      have hηs : η * (2 * w1 ^ 2) ≤ 1 := by
        have h4 := hη.2.le
        rwa [le_div_iff₀ (by positivity)] at h4
      have hwB : w0 / B ≤ w0 := div_le_self hw0.le hB
      have hrate : η * (w0 ^ 2 / B) ≤ 1 := by
        have h4 : w0 ^ 2 / B ≤ w0 ^ 2 := div_le_self (sq_nonneg _) hB
        have h5 : w0 ^ 2 ≤ w1 ^ 2 := pow_le_pow_left₀ hw0.le h.w0_le_w1 2
        have h6 : η * (w0 ^ 2 / B) ≤ η * (2 * w1 ^ 2) :=
          mul_le_mul_of_nonneg_left (by nlinarith [sq_nonneg w1]) hη0.le
        exact h6.trans hηs
      have hrhs : 0 ≤ (1 - w0 ^ 2 / B * η) * ‖d‖ + η * (w1 ^ 2 * |a|) := by
        have h1 : 0 ≤ 1 - w0 ^ 2 / B * η := by linarith
        have h2 := abs_nonneg a
        positivity
      rw [ContinuousMap.norm_le _ hrhs]
      intro x
      have hwx := h.w_apply_pos x
      have hwx1 := h.w_le x
      have h1 : (d + η • (Kop w (av w) (kap r) (p r) + ContinuousMap.const K (a * om ^ 2))) x
          = (1 - η * (2 * av w * w x)) * d x + η * w x * kap r d
            + η * (a * (om * (om - w x))) := by
        simp only [ContinuousMap.add_apply, ContinuousMap.smul_apply, flow_Kop_apply, smul_eq_mul,
          hpq, h.kap_add r hu', h.kap_const hu', ContinuousMap.const_apply]
        rw [hom]
        ring
      have h2 : η * (2 * av w * w x) ≤ 1 := by
        have h3 : 2 * av w * w x ≤ 2 * w1 ^ 2 := by
          nlinarith [h.wb_le_w1, h.w_le x]
        exact (mul_le_mul_of_nonneg_left h3 hη0.le).trans hηs
      have h5 : |d x| ≤ ‖d‖ := d.norm_coe_le_norm x
      have h7 : 0 ≤ η * w x := mul_nonneg hη0.le hwx.le
      have h8 : |a * (om * (om - w x))| ≤ w1 ^ 2 * |a| := by
        rw [abs_mul, abs_mul, mul_comm]
        refine mul_le_mul_of_nonneg_right ?_ (abs_nonneg a)
        have h9 : |om| ≤ w1 := abs_le.mpr ⟨by linarith, hom1⟩
        have h10 : |om - w x| ≤ w1 := abs_le.mpr ⟨by linarith, by linarith⟩
        calc |om| * |om - w x| ≤ w1 * w1 := mul_le_mul h9 h10 (abs_nonneg _) hw1.le
          _ = w1 ^ 2 := by ring
      rw [h1, Real.norm_eq_abs]
      calc |(1 - η * (2 * av w * w x)) * d x + η * w x * kap r d
            + η * (a * (om * (om - w x)))|
          ≤ |(1 - η * (2 * av w * w x)) * d x + η * w x * kap r d|
            + |η * (a * (om * (om - w x)))| := abs_add_le _ _
        _ ≤ |(1 - η * (2 * av w * w x)) * d x| + |η * w x * kap r d|
            + |η * (a * (om * (om - w x)))| := by gcongr; exact abs_add_le _ _
        _ = (1 - η * (2 * av w * w x)) * |d x| + η * w x * |kap r d|
            + η * |a * (om * (om - w x))| := by
            rw [abs_mul, abs_mul (η * w x), abs_of_nonneg h7, abs_mul η,
              abs_of_nonneg (sub_nonneg.mpr h2), abs_of_pos hη0]
        _ ≤ (1 - η * (2 * av w * w x)) * ‖d‖ + η * w x * ((2 * av w - w0 / B) * ‖d‖)
            + η * (w1 ^ 2 * |a|) :=
            add_le_add (add_le_add (mul_le_mul_of_nonneg_left h5 (sub_nonneg.mpr h2))
              (mul_le_mul_of_nonneg_left hcontr h7)) (mul_le_mul_of_nonneg_left h8 hη0.le)
        _ = ‖d‖ - w x * (w0 / B * (η * ‖d‖)) + η * (w1 ^ 2 * |a|) := by ring
        _ ≤ ‖d‖ - w0 * (w0 / B * (η * ‖d‖)) + η * (w1 ^ 2 * |a|) := by
            have h9 : 0 ≤ w0 / B * (η * ‖d‖) := by positivity
            have := mul_le_mul_of_nonneg_right (h.w_ge x) h9
            linarith
        _ = (1 - w0 ^ 2 / B * η) * ‖d‖ + η * (w1 ^ 2 * |a|) := by ring)
    (t0 - t) (hrev t ht)
  have h2 := key.trans (flow_gronwallBound_le (by positivity) (by positivity))
  simp only [sub_sub_cancel, sub_zero, hq, hp.1] at h2
  exact h2

/-- Contraction: every backward solution approaches `l t0 D * θ t`, with constants that depend on
`w0, w1` only. -/
theorem contraction (w0 w1 : ℝ) (h0 : 0 < w0) :
    ∃ C lam : ℝ, 1 ≤ C ∧ 0 < lam ∧
      ∀ (w : C(K, ℝ)) (s : ℝ) (av : C(K, ℝ) → ℝ) (l kap : ℝ → C(K, ℝ) → ℝ),
      Sys1 w w0 w1 s av l kap → ∀ t0 ∈ Icc 0 s, ∀ (D : C(K, ℝ)) (p : ℝ → C(K, ℝ)),
      IsBackward w av kap t0 D p → ∀ t ∈ Icc 0 t0,
        ‖p t - ContinuousMap.const K (l t0 D * (1 / l t 1))‖ ≤
          C * (‖D - ContinuousMap.const K (l t0 D * (1 / l t0 1))‖ * Real.exp (-lam * (t0 - t))
            + ‖D‖ / (1 / l t0 1)) := by
  obtain ⟨B, hB, hH⟩ := harnack (K := K) w0 w1 h0
  have hB0 : 0 < B := one_pos.trans_le hB
  have hk : 0 < w0 ^ 2 / B := by positivity
  have hc : 0 ≤ w1 ^ 2 / (w0 ^ 2 / B) := by positivity
  refine ⟨1 + w1 ^ 2 / (w0 ^ 2 / B), w0 ^ 2 / B, by linarith, hk, ?_⟩
  intro w s av l kap h t0 ht0 D p hp t ht
  have h1 := h.contraction_aux hB (hH w s av l kap h) ht0.2 hp t ht
  refine h1.trans ?_
  have h2 := h.abs_l_le ht0 D
  have h3 : ‖D‖ / (1 / l t0 1) = ‖D‖ * l t0 1 := by rw [div_div_eq_mul_div, div_one]
  rw [h3]
  set X := ‖D - ContinuousMap.const K (l t0 D * (1 / l t0 1))‖ *
    Real.exp (-(w0 ^ 2 / B) * (t0 - t)) with hX
  have hX0 : 0 ≤ X := by positivity
  have hY0 : 0 ≤ ‖D‖ * l t0 1 := mul_nonneg (norm_nonneg _) (h.y_nonneg ht0)
  have h4 : w1 ^ 2 * |l t0 D| / (w0 ^ 2 / B) ≤ w1 ^ 2 / (w0 ^ 2 / B) * (‖D‖ * l t0 1) := by
    rw [mul_div_right_comm]
    exact mul_le_mul_of_nonneg_left h2 hc
  have h5 := mul_nonneg hc hX0
  calc X + w1 ^ 2 * |l t0 D| / (w0 ^ 2 / B)
      ≤ X + w1 ^ 2 / (w0 ^ 2 / B) * (‖D‖ * l t0 1) := by linarith
    _ ≤ (1 + w1 ^ 2 / (w0 ^ 2 / B)) * (X + ‖D‖ * l t0 1) := by linarith

/-- Backward solutions are bounded by their terminal value, uniformly in `s`. -/
theorem backward_bounded (w0 w1 : ℝ) (h0 : 0 < w0) :
    ∃ C : ℝ, 1 ≤ C ∧
      ∀ (w : C(K, ℝ)) (s : ℝ) (av : C(K, ℝ) → ℝ) (l kap : ℝ → C(K, ℝ) → ℝ),
      Sys1 w w0 w1 s av l kap → ∀ t0 ∈ Icc 0 s, ∀ (D : C(K, ℝ)) (p : ℝ → C(K, ℝ)),
      IsBackward w av kap t0 D p → ∀ t ∈ Icc 0 t0, ‖p t‖ ≤ C * ‖D‖ := by
  have _ := h0
  refine ⟨1, le_rfl, ?_⟩
  intro w s av l kap h t0 ht0 D p hp t ht
  rw [one_mul]
  exact h.norm_backward_le ht0.2 hp t ht

/-- The case `D = 1`, `t0 = s` of the contraction theorem. -/
theorem contraction_one (w0 w1 : ℝ) (h0 : 0 < w0) :
    ∃ C : ℝ, 1 ≤ C ∧
      ∀ (w : C(K, ℝ)) (s : ℝ) (av : C(K, ℝ) → ℝ) (l kap : ℝ → C(K, ℝ) → ℝ),
      Sys1 w w0 w1 s av l kap → ∀ p : ℝ → C(K, ℝ), IsBackward w av kap s 1 p → ∀ t ∈ Icc 0 s,
        ‖p t - ContinuousMap.const K ((1 / l t 1) / (1 / l s 1))‖ ≤ C / (1 / l s 1) := by
  obtain ⟨C, lam, hC, -, H⟩ := contraction (K := K) w0 w1 h0
  refine ⟨C, hC, ?_⟩
  intro w s av l kap h p hp t ht
  have hs : s ∈ Icc 0 s := ⟨h.s_nonneg, le_rfl⟩
  have hne := h.nonempty
  have h1 := H w s av l kap h s hs 1 p hp t ht
  have h2 : (1 : C(K, ℝ)) - ContinuousMap.const K (l s 1 * (1 / l s 1)) = 0 := by
    rw [mul_one_div_cancel (h.y_pos hs).ne']
    ext x
    simp
  have h3 : l s 1 * (1 / l t 1) = (1 / l t 1) / (1 / l s 1) := by
    rw [div_div_eq_mul_div, div_one, mul_comm]
  rw [h2, h3, norm_zero, zero_mul, zero_add, norm_one, mul_one_div] at h1
  exact h1

end Ana

end ModAnaFlow

section ModAnaMain

/-! Universality of the limit `s → ∞` of the covariance functional: `c_s(1,1,1,1) → 2/(15 β)`.

Notation in comments: `x = l t w`, `y = l t 1`, `θ = 1 / y`, `ω = x θ ∈ [w0, w1]`, `θ' = ω²`.
All error terms are kept in the form `ε y + A_ε y²` with `ε > 0` arbitrary. -/

open Set Filter Topology Asymptotics

namespace Ana

/-! ## Two calculus lemmas -/

/-- Comparison lemma: `|f'| ≤ g'` on `[a,b]` implies `|f b - f a| ≤ g b - g a`. -/
theorem main_abs_sub_le {f g f' g' : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (hf : ∀ t ∈ Icc a b, HasDerivWithinAt f (f' t) (Icc a b) t)
    (hg : ∀ t ∈ Icc a b, HasDerivWithinAt g (g' t) (Icc a b) t)
    (h : ∀ t ∈ Icc a b, |f' t| ≤ g' t) : |f b - f a| ≤ g b - g a := by
  have h1 : MonotoneOn (fun t => g t - f t) (Icc a b) := by
    refine monotoneOn_of_hasDerivWithinAt_nonneg (f' := fun t => g' t - f' t) (convex_Icc a b)
      (fun t ht => ((hg t ht).sub (hf t ht)).continuousWithinAt)
      (fun t ht => ((hg t (interior_subset ht)).sub (hf t (interior_subset ht))).mono
        interior_subset) (fun t ht => ?_)
    have := (abs_le.mp (h t (interior_subset ht))).2
    linarith
  have h2 : MonotoneOn (fun t => g t + f t) (Icc a b) := by
    refine monotoneOn_of_hasDerivWithinAt_nonneg (f' := fun t => g' t + f' t) (convex_Icc a b)
      (fun t ht => ((hg t ht).add (hf t ht)).continuousWithinAt)
      (fun t ht => ((hg t (interior_subset ht)).add (hf t (interior_subset ht))).mono
        interior_subset) (fun t ht => ?_)
    have := (abs_le.mp (h t (interior_subset ht))).1
    linarith
  have h3 := h1 (left_mem_Icc.mpr hab) (right_mem_Icc.mpr hab) hab
  have h4 := h2 (left_mem_Icc.mpr hab) (right_mem_Icc.mpr hab) hab
  simp only at h3 h4
  rw [abs_le]
  constructor <;> linarith

/-- One-argument product rule for a pointwise differentiable family of bounded functionals. -/
theorem main_apply_deriv {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {S : Set ℝ} {v0 : ℝ} {B : ℝ → E → ℝ} {p : ℝ → E} {p' : E} {D M : ℝ}
    (hadd : ∀ v ∈ S, ∀ a b, B v (a + b) = B v a + B v b)
    (hsmul : ∀ v ∈ S, ∀ (c : ℝ) a, B v (c • a) = c * B v a)
    (hbd : ∀ v ∈ S, ∀ a, |B v a| ≤ M * ‖a‖)
    (hp : HasDerivWithinAt p p' S v0)
    (hB : HasDerivWithinAt (fun v => B v (p v0)) D S v0)
    (hB' : ContinuousWithinAt (fun v => B v p') S v0) :
    HasDerivWithinAt (fun v => B v (p v)) (D + B v0 p') S v0 := by
  rw [hasDerivWithinAt_iff_isLittleO] at hp hB ⊢
  have e1 : (fun v => (v - v0) * (B v p' - B v0 p')) =o[𝓝[S] v0] fun v => v - v0 := by
    have h1 : (fun v => (B v p' - B v0 p')) =o[𝓝[S] v0] fun _ => (1 : ℝ) := by
      rw [isLittleO_one_iff]
      have := (hB'.sub (continuousWithinAt_const (b := B v0 p'))).tendsto
      simpa [Pi.sub_def] using this
    have h2 : (fun v => v - v0) =O[𝓝[S] v0] fun v => v - v0 := isBigO_refl _ _
    simpa using h2.mul_isLittleO h1
  have e2 : (fun v => B v (p v - p v0 - (v - v0) • p')) =o[𝓝[S] v0] fun v => v - v0 := by
    refine IsBigO.trans_isLittleO ?_ hp
    refine IsBigO.of_bound M ?_
    filter_upwards [self_mem_nhdsWithin] with v hv
    simpa using hbd v hv (p v - p v0 - (v - v0) • p')
  have e3 := (hB.add e2).add e1
  refine e3.congr' ?_ (EventuallyEq.refl _ _)
  filter_upwards [self_mem_nhdsWithin] with v hv
  have h1 : B v (p v) = B v (p v0) + B v (p v - p v0 - (v - v0) • p') + (v - v0) * B v p' := by
    rw [← hsmul v hv, ← hadd v hv, ← hadd v hv]
    congr 1
    abel
  simp only [smul_eq_mul]
  rw [h1]
  ring

variable {K : Type*} [TopologicalSpace K] [CompactSpace K]
  {w : C(K, ℝ)} {w0 w1 s C0 bt : ℝ} {av : C(K, ℝ) → ℝ} {l kap : ℝ → C(K, ℝ) → ℝ}
  {Th : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ} {y3 x3 q : ℝ → ℝ}
  {gam c : ℝ → C(K, ℝ) → C(K, ℝ) → C(K, ℝ) → C(K, ℝ) → ℝ}

/-! ## Product rules along backward solutions -/

theorem main_backward_bdd {t0 : ℝ} {D : C(K, ℝ)} {p : ℝ → C(K, ℝ)}
    (hp : IsBackward w av kap t0 D p) : ∃ P : ℝ, 0 ≤ P ∧ ∀ v ∈ Icc 0 t0, ‖p v‖ ≤ P := by
  obtain ⟨P, hP⟩ := isCompact_Icc.exists_bound_of_continuousOn
    (fun v hv => (hp.2 v hv).continuousWithinAt)
  exact ⟨max P 0, le_max_right _ _, fun v hv => (hP v hv).trans (le_max_left _ _)⟩

/-- Product rule for `r ↦ Θ_r(P_r, Q_r)` along two backward solutions. -/
theorem main_Th_deriv (h : Sys2 w w0 w1 s C0 av l kap Th y3 x3 q) {t0 : ℝ} (ht0 : t0 ≤ s)
    {D E : C(K, ℝ)} {P Q : ℝ → C(K, ℝ)} (hP : IsBackward w av kap t0 D P)
    (hQ : IsBackward w av kap t0 E Q) {v : ℝ} (hv : v ∈ Icc 0 t0) :
    ∃ r : ℝ, |r| ≤ C0 * ‖P v‖ * ‖Q v‖ * (l v 1) ^ 2 ∧
      HasDerivWithinAt (fun r => Th r (P r) (Q r)) r (Icc 0 t0) v := by
  have hsub : Icc 0 t0 ⊆ Icc 0 s := Icc_subset_Icc_right ht0
  obtain ⟨BQ, hBQ0, hBQ⟩ := main_backward_bdd hQ
  have hTh : ∀ r ∈ Icc 0 t0, ∀ a b, |Th r a b| ≤ ‖a‖ * ‖b‖ := by
    intro r hr a b
    refine (h.Th_bound r (hsub hr) a b).trans ?_
    exact mul_le_of_le_one_right (by positivity) (h.toSys1.y_le_one (hsub hr))
  have lev1 : ∀ a, ∃ r : ℝ, |r| ≤ C0 * ‖a‖ * ‖Q v‖ * (l v 1) ^ 2 ∧
      HasDerivWithinAt (fun r => Th r a (Q r))
        (Th v (Kop w (av w) (kap v) a) (Q v) + r) (Icc 0 t0) v := by
    intro a
    obtain ⟨rho, hrho, hd⟩ := h.Th_deriv a (Q v)
    refine ⟨rho v, hrho v (hsub hv), ?_⟩
    obtain ⟨rho', -, hd'⟩ := h.Th_deriv a (-(Kop w (av w) (kap v) (Q v)))
    have h1 := main_apply_deriv (S := Icc 0 t0) (v0 := v) (B := fun r e => Th r a e) (M := ‖a‖)
      (fun r hr e e' => h.Th_add_right r (hsub hr) a e e')
      (fun r hr c e => h.Th_smul_right r (hsub hr) c a e)
      (fun r hr e => hTh r hr a e) (hQ.2 v hv) ((hd v (hsub hv)).mono hsub)
      ((hd' v (hsub hv)).mono hsub).continuousWithinAt
    have h2 : Th v a (-(Kop w (av w) (kap v) (Q v))) = -Th v a (Kop w (av w) (kap v) (Q v)) := by
      rw [← neg_one_smul ℝ (Kop w (av w) (kap v) (Q v)), h.Th_smul_right v (hsub hv)]
      ring
    convert h1 using 1
    simp only [h2]
    ring
  obtain ⟨r, hr, hd⟩ := lev1 (P v)
  refine ⟨r, hr, ?_⟩
  obtain ⟨r', -, hd'⟩ := lev1 (-(Kop w (av w) (kap v) (P v)))
  have h1 := main_apply_deriv (S := Icc 0 t0) (v0 := v) (B := fun r a => Th r a (Q r)) (M := BQ)
    (fun r hr e e' => h.Th_add_left r (hsub hr) e e' (Q r))
    (fun r hr c e => h.Th_smul_left r (hsub hr) c e (Q r))
    (fun r hr e => (hTh r hr e (Q r)).trans (by
      rw [mul_comm]; exact mul_le_mul_of_nonneg_right (hBQ r hr) (norm_nonneg _)))
    (hP.2 v hv) hd hd'.continuousWithinAt
  have h2 : Th v (-(Kop w (av w) (kap v) (P v))) (Q v)
      = -Th v (Kop w (av w) (kap v) (P v)) (Q v) := by
    rw [← neg_one_smul ℝ (Kop w (av w) (kap v) (P v)), h.Th_smul_left v (hsub hv)]
    ring
  convert h1 using 1
  simp only [h2]
  ring

/-- Product rule for `r ↦ c_r(p_r, p_r, p_r, p_r)` along a backward solution. -/
theorem main_c_deriv (h : Sys3 w w0 w1 s C0 bt av l kap Th y3 x3 q gam c)
    {D : C(K, ℝ)} {p : ℝ → C(K, ℝ)} (hp : IsBackward w av kap s D p)
    {v : ℝ} (hv : v ∈ Icc 0 s) :
    HasDerivWithinAt (fun r => c r (p r) (p r) (p r) (p r))
      (gam v (p v) (p v) (p v) (p v)) (Icc 0 s) v := by
  obtain ⟨P, hP0, hP⟩ := main_backward_bdd hp
  obtain ⟨B, hB⟩ := h.c_bound
  have hB' : ∀ r ∈ Icc 0 s, ∀ a b d e, |c r a b d e| ≤ |B| * ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖ := by
    intro r hr a b d e
    refine (hB r hr a b d e).trans ?_
    gcongr
    exact le_abs_self B
  set k : C(K, ℝ) → C(K, ℝ) := Kop w (av w) (kap v) with hk
  have lev1 : ∀ a b d, HasDerivWithinAt (fun r => c r a b d (p r))
      (c v (k a) b d (p v) + c v a (k b) d (p v) + c v a b (k d) (p v) + gam v a b d (p v))
      (Icc 0 s) v := by
    intro a b d
    have h1 := main_apply_deriv (S := Icc 0 s) (v0 := v) (B := fun r e => c r a b d e)
      (M := |B| * ‖a‖ * ‖b‖ * ‖d‖)
      (fun r hr e e' => h.c_add4 r hr a b d e e')
      (fun r hr x e => h.c_smul4 r hr x a b d e)
      (fun r hr e => hB' r hr a b d e) (hp.2 v hv) (h.c_deriv v hv a b d (p v))
      (h.c_deriv v hv a b d (-(k (p v)))).continuousWithinAt
    have h2 : c v a b d (-(k (p v))) = -c v a b d (k (p v)) := by
      rw [← neg_one_smul ℝ (k (p v)), h.c_smul4 v hv]
      ring
    convert h1 using 1
    simp only [← hk, h2]
    ring
  have lev2 : ∀ a b, HasDerivWithinAt (fun r => c r a b (p r) (p r))
      (c v (k a) b (p v) (p v) + c v a (k b) (p v) (p v) + gam v a b (p v) (p v))
      (Icc 0 s) v := by
    intro a b
    have h1 := main_apply_deriv (S := Icc 0 s) (v0 := v) (B := fun r d => c r a b d (p r))
      (M := |B| * ‖a‖ * ‖b‖ * P)
      (fun r hr e e' => h.c_add3 r hr a b e e' (p r))
      (fun r hr x e => h.c_smul3 r hr x a b e (p r))
      (fun r hr e => (hB' r hr a b e (p r)).trans (by
        have := hP r hr
        calc |B| * ‖a‖ * ‖b‖ * ‖e‖ * ‖p r‖ ≤ |B| * ‖a‖ * ‖b‖ * ‖e‖ * P := by gcongr
          _ = |B| * ‖a‖ * ‖b‖ * P * ‖e‖ := by ring))
      (hp.2 v hv) (lev1 a b (p v)) (lev1 a b (-(k (p v)))).continuousWithinAt
    have h2 : c v a b (-(k (p v))) (p v) = -c v a b (k (p v)) (p v) := by
      rw [← neg_one_smul ℝ (k (p v)), h.c_smul3 v hv]
      ring
    convert h1 using 1
    simp only [← hk, h2]
    ring
  have lev3 : ∀ a, HasDerivWithinAt (fun r => c r a (p r) (p r) (p r))
      (c v (k a) (p v) (p v) (p v) + gam v a (p v) (p v) (p v))
      (Icc 0 s) v := by
    intro a
    have h1 := main_apply_deriv (S := Icc 0 s) (v0 := v) (B := fun r b => c r a b (p r) (p r))
      (M := |B| * ‖a‖ * P * P)
      (fun r hr e e' => h.c_add2 r hr a e e' (p r) (p r))
      (fun r hr x e => h.c_smul2 r hr x a e (p r) (p r))
      (fun r hr e => (hB' r hr a e (p r) (p r)).trans (by
        have := hP r hr
        calc |B| * ‖a‖ * ‖e‖ * ‖p r‖ * ‖p r‖ ≤ |B| * ‖a‖ * ‖e‖ * P * P := by gcongr
          _ = |B| * ‖a‖ * P * P * ‖e‖ := by ring))
      (hp.2 v hv) (lev2 a (p v)) (lev2 a (-(k (p v)))).continuousWithinAt
    have h2 : c v a (-(k (p v))) (p v) (p v) = -c v a (k (p v)) (p v) (p v) := by
      rw [← neg_one_smul ℝ (k (p v)), h.c_smul2 v hv]
      ring
    convert h1 using 1
    simp only [← hk, h2]
    ring
  have h1 := main_apply_deriv (S := Icc 0 s) (v0 := v)
    (B := fun r a => c r a (p r) (p r) (p r))
    (M := |B| * P * P * P)
    (fun r hr e e' => h.c_add1 r hr e e' (p r) (p r) (p r))
    (fun r hr x e => h.c_smul1 r hr x e (p r) (p r) (p r))
    (fun r hr e => (hB' r hr e (p r) (p r) (p r)).trans (by
      have := hP r hr
      calc |B| * ‖e‖ * ‖p r‖ * ‖p r‖ * ‖p r‖ ≤ |B| * ‖e‖ * P * P * P := by gcongr
        _ = |B| * P * P * P * ‖e‖ := by ring))
    (hp.2 v hv) (lev3 (p v)) (lev3 (-(k (p v)))).continuousWithinAt
  have h2 : c v (-(k (p v))) (p v) (p v) (p v) = -c v (k (p v)) (p v) (p v) (p v) := by
    rw [← neg_one_smul ℝ (k (p v)), h.c_smul1 v hv]
    ring
  convert h1 using 1
  simp only [← hk, h2]
  ring

/-! ## Step 1: isotropisation, comparison with an earlier time -/

theorem main_norm_const_le (a : ℝ) : ‖ContinuousMap.const K a‖ ≤ |a| := by
  rw [ContinuousMap.norm_le _ (abs_nonneg a)]
  intro x
  simp

theorem main_y_anti (h : Sys1 w w0 w1 s av l kap) {r t : ℝ} (hr : r ∈ Icc 0 s) (ht : t ∈ Icc 0 s)
    (hrt : r ≤ t) : l t 1 ≤ l r 1 :=
  le_of_one_div_le_one_div (h.y_pos hr) (h.th_mono hr ht hrt)

theorem main_abs_l_th (h : Sys1 w w0 w1 s av l kap) {r t : ℝ} (hr : r ∈ Icc 0 s)
    (ht : t ∈ Icc 0 s) (hrt : r ≤ t) (d : C(K, ℝ)) : |l t d * (1 / l r 1)| ≤ ‖d‖ := by
  have hy := h.y_pos hr
  rw [mul_one_div, abs_div, abs_of_pos hy, div_le_iff₀ hy]
  exact (h.abs_l_le ht d).trans
    (mul_le_mul_of_nonneg_left (main_y_anti h hr ht hrt) (norm_nonneg _))

/-- First form of the isotropisation estimate: comparison with an earlier time `r`. -/
theorem main_iso_one (w : C(K, ℝ)) (w0 w1 C0 : ℝ) (h0 : 0 < w0) :
    ∃ C lam : ℝ, 0 < C ∧ 0 < lam ∧
      ∀ (s : ℝ) (av : C(K, ℝ) → ℝ) (l kap : ℝ → C(K, ℝ) → ℝ)
        (Th : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ) (y3 x3 q : ℝ → ℝ),
      Sys2 w w0 w1 s C0 av l kap Th y3 x3 q → ∀ t ∈ Icc 0 s, ∀ r ∈ Icc 0 t, ∀ d e : C(K, ℝ),
        |Th t d e - (l t d * (1 / l r 1)) * (l t e * (1 / l r 1)) * Th r 1 1| ≤
          C * (‖d‖ * ‖e‖) * ((l r 1) ^ 2 * (t - r)
            + l r 1 * (Real.exp (-lam * (t - r)) + l t 1)) := by
  obtain ⟨C1, lam, hC1, hlam, hc⟩ := contraction (K := K) w0 w1 h0
  obtain ⟨C2, hC2, hb⟩ := backward_bounded (K := K) w0 w1 h0
  refine ⟨|C0| * C2 ^ 2 + 2 * C1 * (1 + C2), lam, by positivity, hlam, ?_⟩
  intro s av l kap Th y3 x3 q h t ht r hr d e
  have h1 := h.toSys1
  have hrs : r ∈ Icc 0 s := ⟨hr.1, hr.2.trans ht.2⟩
  obtain ⟨P, hP⟩ := h1.exists_backward ht d
  obtain ⟨Q, hQ⟩ := h1.exists_backward ht e
  have hyr := h1.y_pos hrs
  have hyt := h1.y_pos ht
  have hd0 := norm_nonneg d
  have he0 := norm_nonneg e
  -- mean value inequality on `[r,t]`
  have hmv : |Th t d e - Th r (P r) (Q r)| ≤
      |C0| * C2 ^ 2 * (‖d‖ * ‖e‖) * (l r 1) ^ 2 * (t - r) := by
    have hex : ∀ v ∈ Icc r t, ∃ x : ℝ, |x| ≤ |C0| * C2 ^ 2 * (‖d‖ * ‖e‖) * (l r 1) ^ 2 ∧
        HasDerivWithinAt (fun r => Th r (P r) (Q r)) x (Icc r t) v := by
      intro v hv
      have hv' : v ∈ Icc 0 t := ⟨hr.1.trans hv.1, hv.2⟩
      have hvs : v ∈ Icc 0 s := ⟨hv'.1, hv'.2.trans ht.2⟩
      obtain ⟨x, hx, hd⟩ := main_Th_deriv h ht.2 hP hQ hv'
      refine ⟨x, hx.trans ?_, hd.mono (Icc_subset_Icc_left hr.1)⟩
      have b1 := hb w s av l kap h1 t ht d P hP v hv'
      have b2 := hb w s av l kap h1 t ht e Q hQ v hv'
      have b3 := main_y_anti h1 hrs hvs hv.1
      have b4 := (h1.y_pos hvs).le
      calc C0 * ‖P v‖ * ‖Q v‖ * (l v 1) ^ 2
          ≤ |C0| * (C2 * ‖d‖) * (C2 * ‖e‖) * (l r 1) ^ 2 := by
            gcongr
            exact le_abs_self C0
        _ = |C0| * C2 ^ 2 * (‖d‖ * ‖e‖) * (l r 1) ^ 2 := by ring
    choose! f hf hd using hex
    have h2 := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
      (f := fun r => Th r (P r) (Q r)) hd hf (convex_Icc r t) (left_mem_Icc.mpr hr.2)
      (right_mem_Icc.mpr hr.2)
    simp only [hP.1, hQ.1, Real.norm_eq_abs] at h2
    rwa [abs_of_nonneg (sub_nonneg.mpr hr.2)] at h2
  set X := Real.exp (-lam * (t - r)) + l t 1 with hX
  have hX0 : 0 ≤ X := by positivity
  have key : ∀ D p, IsBackward w av kap t D p →
      ‖p r - ContinuousMap.const K (l t D * (1 / l r 1))‖ ≤ 2 * C1 * ‖D‖ * X := by
    intro D p hp
    have h2 := hc w s av l kap h1 t ht D p hp r hr
    have h3 : ‖D - ContinuousMap.const K (l t D * (1 / l t 1))‖ ≤ 2 * ‖D‖ := by
      have h4 := norm_sub_le D (ContinuousMap.const K (l t D * (1 / l t 1)))
      have h5 := main_norm_const_le (K := K) (l t D * (1 / l t 1))
      have h6 := main_abs_l_th h1 ht ht le_rfl D
      linarith
    have h7 : ‖D‖ / (1 / l t 1) = ‖D‖ * l t 1 := by field_simp
    rw [h7] at h2
    have hD := norm_nonneg D
    calc _ ≤ C1 * (‖D - ContinuousMap.const K (l t D * (1 / l t 1))‖
          * Real.exp (-lam * (t - r)) + ‖D‖ * l t 1) := h2
      _ ≤ C1 * (2 * ‖D‖ * Real.exp (-lam * (t - r)) + 2 * ‖D‖ * l t 1) := by
          gcongr
          linarith
      _ = 2 * C1 * ‖D‖ * X := by rw [hX]; ring
  have hδ := key d P hP
  have hη := key e Q hQ
  have hα := main_abs_l_th h1 hrs ht hr.2 d
  have hβ := main_abs_l_th h1 hrs ht hr.2 e
  have hQr := hb w s av l kap h1 t ht e Q hQ r hr
  set α := l t d * (1 / l r 1)
  set β := l t e * (1 / l r 1)
  have e1 : Th r (P r) (Q r) = α * Th r 1 (Q r)
      + Th r (P r - ContinuousMap.const K α) (Q r) := by
    rw [← h.Th_smul_left r hrs, ← h.Th_add_left r hrs]
    congr 1
    ext x
    simp
  have e2 : Th r 1 (Q r) = β * Th r 1 1 + Th r 1 (Q r - ContinuousMap.const K β) := by
    rw [← h.Th_smul_right r hrs, ← h.Th_add_right r hrs]
    congr 1
    ext x
    simp
  have n1 : ‖(1 : C(K, ℝ))‖ ≤ 1 := by
    have := main_norm_const_le (K := K) 1
    simpa using this
  have b1 : |Th r 1 (Q r - ContinuousMap.const K β)| ≤ (2 * C1 * ‖e‖ * X) * l r 1 := by
    refine (h.Th_bound r hrs _ _).trans ?_
    calc ‖(1 : C(K, ℝ))‖ * ‖Q r - ContinuousMap.const K β‖ * l r 1
        ≤ 1 * (2 * C1 * ‖e‖ * X) * l r 1 := by gcongr
      _ = _ := by ring
  have b2 : |Th r (P r - ContinuousMap.const K α) (Q r)| ≤
      (2 * C1 * ‖d‖ * X) * (C2 * ‖e‖) * l r 1 := by
    refine (h.Th_bound r hrs _ _).trans ?_
    gcongr
  have b3 : |α * Th r 1 (Q r - ContinuousMap.const K β)| ≤ ‖d‖ * ((2 * C1 * ‖e‖ * X) * l r 1) := by
    rw [abs_mul]
    gcongr
  have b4 : |Th r (P r) (Q r) - α * β * Th r 1 1| ≤
      2 * C1 * (1 + C2) * (‖d‖ * ‖e‖) * (l r 1 * X) := by
    have : Th r (P r) (Q r) - α * β * Th r 1 1 = α * Th r 1 (Q r - ContinuousMap.const K β)
        + Th r (P r - ContinuousMap.const K α) (Q r) := by
      rw [e1, e2]; ring
    rw [this]
    refine (abs_add_le _ _).trans ((add_le_add b3 b2).trans (le_of_eq ?_))
    ring
  have b5 : |Th t d e - α * β * Th r 1 1| ≤
      |C0| * C2 ^ 2 * (‖d‖ * ‖e‖) * (l r 1) ^ 2 * (t - r)
        + 2 * C1 * (1 + C2) * (‖d‖ * ‖e‖) * (l r 1 * X) := by
    have : Th t d e - α * β * Th r 1 1 = (Th t d e - Th r (P r) (Q r))
        + (Th r (P r) (Q r) - α * β * Th r 1 1) := by ring
    rw [this]
    exact (abs_add_le _ _).trans (add_le_add hmv b4)
  refine b5.trans ?_
  have htr : 0 ≤ t - r := sub_nonneg.mpr hr.2
  have z1 : 0 ≤ 2 * C1 * (1 + C2) * (‖d‖ * ‖e‖) * ((l r 1) ^ 2 * (t - r)) := by positivity
  have z2 : 0 ≤ |C0| * C2 ^ 2 * (‖d‖ * ‖e‖) * (l r 1 * X) := by positivity
  nlinarith [z1, z2]

/-! ## Step 1: isotropisation, `ε`-version -/

theorem main_exists_L (C M lam ε : ℝ) (hlam : 0 < lam) (hε : 0 < ε) :
    ∃ L : ℝ, 0 < L ∧ C * (1 + M * L) * Real.exp (-lam * L) ≤ ε := by
  have h1 := Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 0
  have h2 := Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 1
  have h3 := (h1.const_mul C).add (h2.const_mul (C * (M / lam)))
  simp only [mul_zero, add_zero] at h3
  obtain ⟨x, hx1, hx2⟩ := ((h3.eventually_lt_const hε).and (eventually_gt_atTop 0)).exists
  refine ⟨x / lam, by positivity, ?_⟩
  have h4 : -lam * (x / lam) = -x := by field_simp
  rw [h4]
  refine le_trans (le_of_eq ?_) hx1.le
  field_simp

theorem main_th_lip (h : Sys1 w w0 w1 s av l kap) {r t : ℝ} (hr : r ∈ Icc 0 s)
    (ht : t ∈ Icc 0 s) (hrt : r ≤ t) : 1 / l t 1 - 1 / l r 1 ≤ w1 ^ 2 * (t - r) := by
  have hsub : Icc r t ⊆ Icc 0 s := Icc_subset_Icc hr.1 ht.2
  have h1 := main_abs_sub_le (f := fun r => 1 / l r 1) (g := fun r => w1 ^ 2 * r)
    (f' := fun t => (l t w * (1 / l t 1)) ^ 2) (g' := fun _ => w1 ^ 2) hrt
    (fun v hv => (h.th_deriv (hsub hv)).mono hsub)
    (fun v _ => by simpa using ((hasDerivWithinAt_id v (Icc r t)).const_mul (w1 ^ 2)))
    (fun v hv => by
      have a1 := h.om_ge (hsub hv)
      have a2 := h.om_le (hsub hv)
      have a3 : 0 ≤ l v w * (1 / l v 1) := h.w0_pos.le.trans a1
      rw [abs_of_nonneg (sq_nonneg _)]
      gcongr)
  have h2 := (abs_le.mp h1).2
  linarith

/-- `y_r ≤ (1 + w1² L) y_t` when `t - r ≤ L`. -/
theorem main_y_compare (h : Sys1 w w0 w1 s av l kap) {r t L : ℝ} (hr : r ∈ Icc 0 s)
    (ht : t ∈ Icc 0 s) (hrt : r ≤ t) (hL : t - r ≤ L) : l r 1 ≤ (1 + w1 ^ 2 * L) * l t 1 := by
  have h1 := main_th_lip h hr ht hrt
  have hyr := h.y_pos hr
  have hyt := h.y_pos ht
  have hyr1 := h.y_le_one hr
  have h2 : 1 / l t 1 ≤ 1 / l r 1 + w1 ^ 2 * L := by
    have : w1 ^ 2 * (t - r) ≤ w1 ^ 2 * L := by gcongr
    linarith
  have h3 : l t 1 * l r 1 * (1 / l t 1) ≤ l t 1 * l r 1 * (1 / l r 1 + w1 ^ 2 * L) := by
    gcongr
  have h4 : l t 1 * l r 1 * (1 / l t 1) = l r 1 := by field_simp
  have h5 : l t 1 * l r 1 * (1 / l r 1 + w1 ^ 2 * L) = l t 1 + w1 ^ 2 * L * l t 1 * l r 1 := by
    field_simp
  rw [h4, h5] at h3
  have hL0 : 0 ≤ L := (sub_nonneg.mpr hrt).trans hL
  have h6 : w1 ^ 2 * L * l t 1 * l r 1 ≤ w1 ^ 2 * L * l t 1 * 1 := by gcongr
  linarith

/-- Isotropisation, `ε`-version. -/
theorem main_iso (w : C(K, ℝ)) (w0 w1 C0 : ℝ) (h0 : 0 < w0) {ε : ℝ} (hε : 0 < ε) :
    ∃ A : ℝ, 0 ≤ A ∧
      ∀ (s : ℝ) (av : C(K, ℝ) → ℝ) (l kap : ℝ → C(K, ℝ) → ℝ)
        (Th : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ) (y3 x3 q : ℝ → ℝ),
      Sys2 w w0 w1 s C0 av l kap Th y3 x3 q → ∀ t ∈ Icc 0 s, ∀ d e : C(K, ℝ),
        |Th t d e - (l t d * (1 / l t 1)) * (l t e * (1 / l t 1)) * Th t 1 1| ≤
          (‖d‖ * ‖e‖) * (ε * l t 1 + A * (l t 1) ^ 2) := by
  obtain ⟨C, lam, hC, hlam, hiso⟩ := main_iso_one (K := K) w w0 w1 C0 h0
  obtain ⟨L, hL, hLε⟩ := main_exists_L (2 * C) (w1 ^ 2) lam ε hlam hε
  set M := 1 + w1 ^ 2 * L with hM
  have hM1 : 1 ≤ M := by
    have : 0 ≤ w1 ^ 2 * L := by positivity
    linarith
  refine ⟨2 * C * (M ^ 2 * L + M) + 2 * M, by positivity, ?_⟩
  intro s av l kap Th y3 x3 q h t ht d e
  have h1 := h.toSys1
  have hyt := h1.y_pos ht
  have hd0 := norm_nonneg d
  have he0 := norm_nonneg e
  have hα := main_abs_l_th h1 ht ht le_rfl d
  have hβ := main_abs_l_th h1 ht ht le_rfl e
  have n1 : ‖(1 : C(K, ℝ))‖ ≤ 1 := by
    have := main_norm_const_le (K := K) 1
    simpa using this
  set α := l t d * (1 / l t 1) with hαdef
  set β := l t e * (1 / l t 1) with hβdef
  rcases le_total L t with hLt | hLt
  · -- compare with `r = t - L`
    have hr : t - L ∈ Icc 0 t := ⟨sub_nonneg.mpr hLt, by linarith⟩
    have hrs : t - L ∈ Icc 0 s := ⟨hr.1, hr.2.trans ht.2⟩
    have hyr := h1.y_pos hrs
    have hcmp : l (t - L) 1 ≤ M * l t 1 := main_y_compare h1 hrs ht hr.2 (by linarith)
    have a1 := hiso s av l kap Th y3 x3 q h t ht (t - L) hr d e
    have a2 := hiso s av l kap Th y3 x3 q h t ht (t - L) hr 1 1
    have hsimp : t - (t - L) = L := by ring
    rw [hsimp] at a1 a2
    set r := t - L
    set E := (l r 1) ^ 2 * L + l r 1 * (Real.exp (-lam * L) + l t 1) with hE
    have hE0 : 0 ≤ E := by positivity
    have a3 : |Th t 1 1 - (l t 1 * (1 / l r 1)) * (l t 1 * (1 / l r 1)) * Th r 1 1| ≤ C * E := by
      refine a2.trans ?_
      have : ‖(1 : C(K, ℝ))‖ * ‖(1 : C(K, ℝ))‖ ≤ 1 := by
        have := norm_nonneg (1 : C(K, ℝ))
        nlinarith
      calc C * (‖(1 : C(K, ℝ))‖ * ‖(1 : C(K, ℝ))‖) * E ≤ C * 1 * E := by gcongr
        _ = C * E := by ring
    have a4 : |α * β * (Th t 1 1 - (l t 1 * (1 / l r 1)) * (l t 1 * (1 / l r 1)) * Th r 1 1)| ≤
        (‖d‖ * ‖e‖) * (C * E) := by
      rw [abs_mul, abs_mul]
      gcongr
    have a5 : α * β * ((l t 1 * (1 / l r 1)) * (l t 1 * (1 / l r 1)) * Th r 1 1) =
        (l t d * (1 / l r 1)) * (l t e * (1 / l r 1)) * Th r 1 1 := by
      rw [hαdef, hβdef]
      field_simp
    have a6 : |Th t d e - α * β * Th t 1 1| ≤ 2 * C * E * (‖d‖ * ‖e‖) := by
      have : Th t d e - α * β * Th t 1 1 =
          (Th t d e - (l t d * (1 / l r 1)) * (l t e * (1 / l r 1)) * Th r 1 1) -
          α * β * (Th t 1 1 - (l t 1 * (1 / l r 1)) * (l t 1 * (1 / l r 1)) * Th r 1 1) := by
        rw [← a5]; ring
      rw [this]
      refine (abs_sub _ _).trans ((add_le_add a1 a4).trans (le_of_eq ?_))
      ring
    refine a6.trans ?_
    rw [mul_comm]
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    have a7 : E ≤ (M * l t 1) ^ 2 * L + (M * l t 1) * (Real.exp (-lam * L) + l t 1) := by
      rw [hE]
      gcongr
    calc 2 * C * E ≤ 2 * C * ((M * l t 1) ^ 2 * L
          + (M * l t 1) * (Real.exp (-lam * L) + l t 1)) := by gcongr
      _ = (2 * C * M * Real.exp (-lam * L)) * l t 1
          + 2 * C * (M ^ 2 * L + M) * (l t 1) ^ 2 := by ring
      _ ≤ ε * l t 1 + (2 * C * (M ^ 2 * L + M) + 2 * M) * (l t 1) ^ 2 := by
          have : 0 ≤ 2 * M * (l t 1) ^ 2 := by positivity
          have := mul_le_mul_of_nonneg_right hLε hyt.le
          nlinarith
  · -- trivial bound
    have h00 : (0 : ℝ) ∈ Icc 0 s := ⟨le_rfl, h1.s_nonneg⟩
    have hcmp : l 0 1 ≤ M * l t 1 := main_y_compare h1 h00 ht ht.1 (by linarith)
    rw [h1.y_zero] at hcmp
    have a1 := h.Th_bound t ht d e
    have a2 : |Th t 1 1| ≤ l t 1 := by
      refine (h.Th_bound t ht 1 1).trans ?_
      have := norm_nonneg (1 : C(K, ℝ))
      have : ‖(1 : C(K, ℝ))‖ * ‖(1 : C(K, ℝ))‖ ≤ 1 := by nlinarith
      nlinarith
    have a3 : |α * β * Th t 1 1| ≤ ‖d‖ * ‖e‖ * l t 1 := by
      rw [abs_mul, abs_mul]
      gcongr
    have a4 : |Th t d e - α * β * Th t 1 1| ≤ (‖d‖ * ‖e‖) * (2 * l t 1) := by
      refine (abs_sub _ _).trans ((add_le_add a1 a3).trans (le_of_eq ?_))
      ring
    refine a4.trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
    have a5 : 2 * l t 1 * 1 ≤ 2 * l t 1 * (M * l t 1) := by gcongr
    have a6 : 0 ≤ 2 * C * (M ^ 2 * L + M) * (l t 1) ^ 2 := by positivity
    have a7 : 0 ≤ ε * l t 1 := by positivity
    nlinarith

/-! ## Step 2: consequences for `x2`, `x3`, `q` -/

/-- Consequences of isotropisation for `x2 = Θ(w,1)`, `x3`, `q`. -/
theorem main_step2 (w : C(K, ℝ)) (w0 w1 C0 : ℝ) (h0 : 0 < w0) {ε : ℝ} (hε : 0 < ε) :
    ∃ A : ℝ, 0 ≤ A ∧
      ∀ (s : ℝ) (av : C(K, ℝ) → ℝ) (l kap : ℝ → C(K, ℝ) → ℝ)
        (Th : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ) (y3 x3 q : ℝ → ℝ),
      Sys2 w w0 w1 s C0 av l kap Th y3 x3 q → ∀ t ∈ Icc 0 s,
        |Th t w 1 - l t w * (1 / l t 1) * Th t 1 1| ≤ ε * l t 1 + A * (l t 1) ^ 2 ∧
        |x3 t - l t w * (1 / l t 1) * y3 t| ≤ ε * l t 1 + A * (l t 1) ^ 2 ∧
        |q t - (l t w * (1 / l t 1)) ^ 2 * (Th t 1 1 - y3 t)|
          ≤ ε * l t 1 + A * (l t 1) ^ 2 := by
  set N := ‖w‖ + |w1| + 1 with hN
  have hN1 : 1 ≤ N := by
    have := norm_nonneg w
    have := abs_nonneg w1
    linarith
  have hW : 0 ≤ |w1| := abs_nonneg w1
  set δ := min 1 (ε / (2 * |w1| + 1)) with hδ
  have hδ0 : 0 < δ := lt_min one_pos (by positivity)
  have hδ1 : δ ≤ 1 := min_le_left _ _
  have hδ2 : (2 * |w1| + 1) * δ ≤ ε := by
    have : δ ≤ ε / (2 * |w1| + 1) := min_le_right _ _
    rw [le_div_iff₀ (by positivity)] at this
    linarith
  have hδ3 : δ ≤ ε := by nlinarith
  have hδ4 : δ ^ 2 ≤ δ := by nlinarith
  obtain ⟨A', hA', hiso⟩ := main_iso (K := K) w w0 w1 C0 h0 (ε := (δ / N) ^ 2) (by positivity)
  set B := N ^ 2 * A' / (2 * δ) with hB
  have hB0 : 0 ≤ B := by positivity
  have hB2 : 2 * δ * B = N ^ 2 * A' := by rw [hB]; field_simp
  refine ⟨N ^ 2 * A' + (2 * |w1| + 1) * B, by positivity, ?_⟩
  intro s av l kap Th y3 x3 q h t ht
  have h1 := h.toSys1
  have hyt := h1.y_pos ht
  have hom1 := h1.om_ge ht
  have hom2 := h1.om_le ht
  have hxom : l t w = l t w * (1 / l t 1) * l t 1 := by field_simp
  set om := l t w * (1 / l t 1) with hom
  have hom0 : 0 < om := h0.trans_le hom1
  have homa : |om| ≤ |w1| := by
    rw [abs_of_pos hom0]; exact hom2.trans (le_abs_self _)
  have n1 : ‖(1 : C(K, ℝ))‖ ≤ 1 := by
    have := main_norm_const_le (K := K) 1
    simpa using this
  set u := w - ContinuousMap.const K om with hu
  have hun : ‖u‖ ≤ N := by
    refine (norm_sub_le _ _).trans ?_
    have := main_norm_const_le (K := K) om
    linarith
  have hu0 := norm_nonneg u
  have hwu : w = om • (1 : C(K, ℝ)) + u := by
    ext x; simp [hu]
  have hlu : l t u = 0 := by
    have := h1.l_add t ht (om • 1) u
    rw [← hwu, h1.l_smul t ht] at this
    linarith
  set G := (δ / N) ^ 2 * l t 1 + A' * (l t 1) ^ 2 with hG
  have hG0 : 0 ≤ G := by positivity
  have hD : |Th t u u| ≤ N ^ 2 * G := by
    have := hiso s av l kap Th y3 x3 q h t ht u u
    rw [hlu] at this
    simp only [zero_mul, sub_zero] at this
    refine this.trans ?_
    calc ‖u‖ * ‖u‖ * G ≤ N * N * G := by gcongr
      _ = N ^ 2 * G := by ring
  have hx2 : |Th t u 1| ≤ N * G := by
    have := hiso s av l kap Th y3 x3 q h t ht u 1
    rw [hlu] at this
    simp only [zero_mul, sub_zero] at this
    refine this.trans ?_
    calc ‖u‖ * ‖(1 : C(K, ℝ))‖ * G ≤ N * 1 * G := by gcongr
      _ = N * G := by ring
  have hNG : N ^ 2 * G = δ ^ 2 * l t 1 + N ^ 2 * A' * (l t 1) ^ 2 := by
    rw [hG]; field_simp
  have hyy : 0 ≤ (l t 1) ^ 2 := by positivity
  -- the square root bound
  set R := δ * l t 1 + B * (l t 1) ^ 2 with hR
  have hR0 : 0 ≤ R := by positivity
  have hsq : Th t u u * l t 1 ≤ R ^ 2 := by
    calc Th t u u * l t 1 ≤ (N ^ 2 * G) * l t 1 := by
          gcongr
          exact (le_abs_self _).trans hD
      _ = δ ^ 2 * (l t 1) ^ 2 + 2 * δ * B * (l t 1) ^ 3 := by rw [hNG, hB2]; ring
      _ ≤ δ ^ 2 * (l t 1) ^ 2 + 2 * δ * B * (l t 1) ^ 3 + B ^ 2 * (l t 1) ^ 4 := by
          have : 0 ≤ B ^ 2 * (l t 1) ^ 4 := by positivity
          linarith
      _ = R ^ 2 := by rw [hR]; ring
  have hRle : R ≤ ε * l t 1 + (N ^ 2 * A' + (2 * |w1| + 1) * B) * (l t 1) ^ 2 := by
    have e1 : δ * l t 1 ≤ ε * l t 1 := by gcongr
    have e2 : 0 ≤ N ^ 2 * A' * (l t 1) ^ 2 := by positivity
    have e3 : 0 ≤ 2 * |w1| * B * (l t 1) ^ 2 := by positivity
    rw [hR]
    linarith
  refine ⟨?_, ?_, ?_⟩
  · have e1 : Th t w 1 - om * Th t 1 1 = Th t u 1 := by
      have := h.Th_add_left t ht (om • 1) u 1
      rw [← hwu, h.Th_smul_left t ht] at this
      linarith
    rw [e1]
    refine hx2.trans ?_
    have e2 : N * G ≤ N ^ 2 * G := by
      have : N ≤ N ^ 2 := by rw [sq]; exact le_mul_of_one_le_left (by positivity) hN1
      gcongr
    refine e2.trans ?_
    rw [hNG]
    have e3 : δ ^ 2 ≤ ε := hδ4.trans hδ3
    have e4 : δ ^ 2 * l t 1 ≤ ε * l t 1 := by gcongr
    have e5 : 0 ≤ (2 * |w1| + 1) * B * (l t 1) ^ 2 := by positivity
    linarith
  · refine le_trans ?_ hRle
    exact abs_le_of_sq_le_sq ((h.x3_cs t ht om).trans hsq) hR0
  · refine (h.q_cs t ht om).trans ?_
    have e1 : √(l t 1 * Th t u u) ≤ R := by
      rw [Real.sqrt_le_iff]
      exact ⟨hR0, by rw [mul_comm]; exact hsq⟩
    have e2 : 2 * |om| * √(l t 1 * Th t u u) ≤ 2 * |w1| * R := by gcongr
    have e3 := (le_abs_self _).trans hD
    refine (add_le_add e2 e3).trans ?_
    rw [hNG, hR]
    have e5 : δ ^ 2 * l t 1 ≤ δ * l t 1 := by gcongr
    have e6 : (2 * |w1| + 1) * δ * l t 1 ≤ ε * l t 1 := by gcongr
    have e7 : 0 ≤ B * (l t 1) ^ 2 := by positivity
    linarith

/-! ## Step 3: scalar asymptotics -/

/-- `(θ^(n+1))' = (n+1) θ^n ω²`. -/
theorem main_th_pow_deriv (h : Sys1 w w0 w1 s av l kap) (n : ℕ) {t : ℝ} (ht : t ∈ Icc 0 s) :
    HasDerivWithinAt (fun r => (1 / l r 1) ^ (n + 1))
      ((n + 1) * (1 / l t 1) ^ n * (l t w * (1 / l t 1)) ^ 2) (Icc 0 s) t := by
  have h1 := (h.th_deriv ht).fun_pow (n + 1)
  convert h1 using 1
  push_cast
  simp

/-- Scalar ODE asymptotics: integration of `(θ^(m+3) z - a θ^(m+2))' = O(ε θ^(m+1) + A θ^m)`. -/
theorem main_ode_aux (h : Sys1 w w0 w1 s av l kap) {m : ℕ} {z F' : ℝ → ℝ} {a ε A : ℝ}
    (hε : 0 ≤ ε) (hA : 0 ≤ A) (hz0 : |z 0| ≤ 1)
    (hF : ∀ t ∈ Icc 0 s, HasDerivWithinAt
      (fun r => (1 / l r 1) ^ (m + 3) * z r - a * (1 / l r 1) ^ (m + 2)) (F' t) (Icc 0 s) t)
    (hF' : ∀ t ∈ Icc 0 s, |F' t| ≤ ε * (1 / l t 1) ^ (m + 1) + A * (1 / l t 1) ^ m)
    {t : ℝ} (ht : t ∈ Icc 0 s) :
    |z t - a * l t 1| ≤ ε / w0 ^ 2 * l t 1 + (A / w0 ^ 2 + |a| + 1) * (l t 1) ^ 2 := by
  have hw0 := h.w0_pos
  have hsub : Icc 0 t ⊆ Icc 0 s := Icc_subset_Icc_right ht.2
  have h1 := main_abs_sub_le
    (f := fun r => (1 / l r 1) ^ (m + 3) * z r - a * (1 / l r 1) ^ (m + 2))
    (g := fun r => ε / w0 ^ 2 * (1 / l r 1) ^ (m + 2) + A / w0 ^ 2 * (1 / l r 1) ^ (m + 1))
    (f' := F')
    (g' := fun t => ε / w0 ^ 2 * (((m + 1 : ℕ) + 1) * (1 / l t 1) ^ (m + 1)
        * (l t w * (1 / l t 1)) ^ 2)
      + A / w0 ^ 2 * ((m + 1) * (1 / l t 1) ^ m * (l t w * (1 / l t 1)) ^ 2))
    ht.1 (fun v hv => (hF v (hsub hv)).mono hsub)
    (fun v hv => (((main_th_pow_deriv h (m + 1) (hsub hv)).const_mul _).add
      ((main_th_pow_deriv h m (hsub hv)).const_mul _)).mono hsub)
    (fun v hv => by
      refine (hF' v (hsub hv)).trans ?_
      have a1 := h.om_ge (hsub hv)
      have a2 := h.th_pos (hsub hv)
      have a3 : w0 ^ 2 ≤ (l v w * (1 / l v 1)) ^ 2 := by gcongr
      set T := 1 / l v 1
      set O := (l v w * T) ^ 2
      have a4 : ε * T ^ (m + 1) ≤ ε / w0 ^ 2 * (((m + 1 : ℕ) + 1) * T ^ (m + 1) * O) := by
        calc ε * T ^ (m + 1) = ε / w0 ^ 2 * (1 * T ^ (m + 1) * w0 ^ 2) := by field_simp
          _ ≤ ε / w0 ^ 2 * (((m + 1 : ℕ) + 1) * T ^ (m + 1) * O) := by
            gcongr
            have : (0 : ℝ) ≤ ((m + 1 : ℕ) : ℝ) := by positivity
            linarith
      have a5 : A * T ^ m ≤ A / w0 ^ 2 * ((m + 1) * T ^ m * O) := by
        calc A * T ^ m = A / w0 ^ 2 * (1 * T ^ m * w0 ^ 2) := by field_simp
          _ ≤ A / w0 ^ 2 * ((m + 1) * T ^ m * O) := by
            gcongr
            have : (0 : ℝ) ≤ (m : ℝ) := by positivity
            linarith
      exact add_le_add a4 a5)
  simp only [h.y_zero, div_one, one_pow, one_mul, mul_one] at h1
  have hyt := h.y_pos ht
  have hyt1 := h.y_le_one ht
  have hq1 : 0 ≤ ε / w0 ^ 2 := by positivity
  have hq2 : 0 ≤ A / w0 ^ 2 := by positivity
  set y := l t 1 with hy
  have h2 : |(1 / y) ^ (m + 3) * z t - a * (1 / y) ^ (m + 2)| ≤
      ε / w0 ^ 2 * (1 / y) ^ (m + 2) + A / w0 ^ 2 * (1 / y) ^ (m + 1) + (|a| + 1) := by
    have h3 : |z 0 - a| ≤ |a| + 1 := by
      refine (abs_sub _ _).trans ?_
      linarith
    have h4 := abs_sub_abs_le_abs_sub ((1 / y) ^ (m + 3) * z t - a * (1 / y) ^ (m + 2)) (z 0 - a)
    linarith
  have h5 : z t - a * y = y ^ (m + 3) * ((1 / y) ^ (m + 3) * z t - a * (1 / y) ^ (m + 2)) := by
    simp only [one_div, inv_pow]
    field_simp
    ring
  rw [h5, abs_mul, abs_of_pos (pow_pos hyt _)]
  calc y ^ (m + 3) * |(1 / y) ^ (m + 3) * z t - a * (1 / y) ^ (m + 2)|
      ≤ y ^ (m + 3) * (ε / w0 ^ 2 * (1 / y) ^ (m + 2) + A / w0 ^ 2 * (1 / y) ^ (m + 1)
        + (|a| + 1)) := by gcongr
    _ = ε / w0 ^ 2 * y + A / w0 ^ 2 * y ^ 2 + (|a| + 1) * y ^ (m + 3) := by
        simp only [one_div, inv_pow]
        field_simp
        ring
    _ ≤ ε / w0 ^ 2 * y + A / w0 ^ 2 * y ^ 2 + (|a| + 1) * y ^ 2 := by
        have : y ^ (m + 3) ≤ y ^ 2 := pow_le_pow_of_le_one hyt.le hyt1 (by omega)
        gcongr
    _ = _ := by ring

/-- `y2 = Θ(1,1) = (2/3) y + o(y)`. -/
theorem main_y2 (w : C(K, ℝ)) (w0 w1 C0 : ℝ) (h0 : 0 < w0) {ε : ℝ} (hε : 0 < ε) :
    ∃ A : ℝ, 0 ≤ A ∧
      ∀ (s : ℝ) (av : C(K, ℝ) → ℝ) (l kap : ℝ → C(K, ℝ) → ℝ)
        (Th : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ) (y3 x3 q : ℝ → ℝ),
      Sys2 w w0 w1 s C0 av l kap Th y3 x3 q → ∀ t ∈ Icc 0 s,
        |Th t 1 1 - 2 / 3 * l t 1| ≤ ε * l t 1 + A * (l t 1) ^ 2 := by
  set W := |w1| + 1 with hW
  have hW0 : 0 < W := by have := abs_nonneg w1; linarith
  obtain ⟨A', hA', h2⟩ := main_step2 (K := K) w w0 w1 C0 h0
    (ε := ε * w0 ^ 2 / (4 * W)) (by positivity)
  set ε' := ε * w0 ^ 2 / (4 * W) with hε'
  have hε'0 : 0 < ε' := by positivity
  refine ⟨4 * W * A' / w0 ^ 2 + |(2 / 3 : ℝ)| + 1, by positivity, ?_⟩
  intro s av l kap Th y3 x3 q h t ht
  have h1 := h.toSys1
  have hfin := main_ode_aux h1 (m := 1) (z := fun t => Th t 1 1) (a := 2 / 3)
    (ε := 4 * W * ε') (A := 4 * W * A')
    (F' := fun t => -4 * (1 / l t 1) ^ 3 * (l t w * (1 / l t 1))
      * (Th t w 1 - l t w * (1 / l t 1) * Th t 1 1))
    (by positivity) (by positivity) ?_ ?_ ?_ ht
  · refine hfin.trans (le_of_eq ?_)
    have : 4 * W * ε' / w0 ^ 2 = ε := by rw [hε']; field_simp
    rw [this]
  · have h00 : (0 : ℝ) ∈ Icc 0 s := ⟨le_rfl, h1.s_nonneg⟩
    refine (h.Th_bound 0 h00 1 1).trans ?_
    rw [h1.y_zero]
    have n1 : ‖(1 : C(K, ℝ))‖ ≤ 1 := by
      have := main_norm_const_le (K := K) 1
      simpa using this
    have := norm_nonneg (1 : C(K, ℝ))
    nlinarith
  · intro v hv
    have hyv := h1.y_pos hv
    have d1 := ((main_th_pow_deriv h1 3 hv).mul (h.y2_deriv v hv)).sub
      ((main_th_pow_deriv h1 2 hv).const_mul (2 / 3))
    convert d1 using 1
    push_cast
    field_simp
    ring
  · intro v hv
    have hyv := h1.y_pos hv
    have hthv := h1.th_pos hv
    have a1 := (h2 s av l kap Th y3 x3 q h v hv).1
    have a2 := h1.om_ge hv
    have a3 := h1.om_le hv
    have a4 : |l v w * (1 / l v 1)| ≤ W := by
      rw [abs_of_pos (h0.trans_le a2)]
      have := le_abs_self w1
      linarith
    calc |-4 * (1 / l v 1) ^ 3 * (l v w * (1 / l v 1))
          * (Th v w 1 - l v w * (1 / l v 1) * Th v 1 1)|
        = 4 * (1 / l v 1) ^ 3 * |l v w * (1 / l v 1)|
          * |Th v w 1 - l v w * (1 / l v 1) * Th v 1 1| := by
          rw [abs_mul, abs_mul, abs_mul, abs_neg, abs_of_pos (four_pos : (0 : ℝ) < 4),
            abs_of_pos (pow_pos hthv 3)]
      _ ≤ 4 * (1 / l v 1) ^ 3 * W * (ε' * l v 1 + A' * l v 1 ^ 2) := by gcongr
      _ = _ := by
          rw [show (1 + 1 : ℕ) = 2 from rfl]
          field_simp

/-- `y3 = φ(T³) = (8/15) y + o(y)`. -/
theorem main_y3 (w : C(K, ℝ)) (w0 w1 C0 : ℝ) (h0 : 0 < w0) {ε : ℝ} (hε : 0 < ε) :
    ∃ A : ℝ, 0 ≤ A ∧
      ∀ (s : ℝ) (av : C(K, ℝ) → ℝ) (l kap : ℝ → C(K, ℝ) → ℝ)
        (Th : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ) (y3 x3 q : ℝ → ℝ),
      Sys2 w w0 w1 s C0 av l kap Th y3 x3 q → ∀ t ∈ Icc 0 s,
        |y3 t - 8 / 15 * l t 1| ≤ ε * l t 1 + A * (l t 1) ^ 2 := by
  set W := |w1| + 1 with hW
  have hW0 : 0 < W := by have := abs_nonneg w1; linarith
  have hnw := norm_nonneg w
  set Q := 6 * W + 2 * W * (1 + W) + 3 * (‖w‖ + W) * (1 + W) with hQ
  have hQ0 : 0 < Q := by positivity
  obtain ⟨A1, hA1, h2⟩ := main_step2 (K := K) w w0 w1 C0 h0
    (ε := ε * w0 ^ 2 / Q) (by positivity)
  obtain ⟨A2, hA2, h3⟩ := main_y2 (K := K) w w0 w1 C0 h0
    (ε := ε * w0 ^ 2 / Q) (by positivity)
  set ε' := ε * w0 ^ 2 / Q with hε'
  have hε'0 : 0 < ε' := by positivity
  set A' := A1 + A2 with hA'
  have hA'0 : 0 ≤ A' := by positivity
  refine ⟨Q * A' / w0 ^ 2 + |(8 / 15 : ℝ)| + 1, by positivity, ?_⟩
  intro s av l kap Th y3 x3 q h t ht
  have h1 := h.toSys1
  have hfin := main_ode_aux h1 (m := 3) (z := y3) (a := 8 / 15)
    (ε := Q * ε') (A := Q * A')
    (F' := fun t => -6 * (1 / l t 1) ^ 5 * (l t w * (1 / l t 1))
        * (x3 t - l t w * (1 / l t 1) * y3 t)
      + 2 * (1 / l t 1) ^ 5 * (l t w * (1 / l t 1))
        * (Th t w 1 - 2 / 3 * (l t w * (1 / l t 1)) * l t 1)
      - 3 * (1 / l t 1) ^ 6 * (Th t w 1 - 2 / 3 * (l t w * (1 / l t 1)) * l t 1) ^ 2)
    (by positivity) (by positivity) ?_ ?_ ?_ ht
  · refine hfin.trans (le_of_eq ?_)
    have : Q * ε' / w0 ^ 2 = ε := by rw [hε']; field_simp
    rw [this]
  · have h00 : (0 : ℝ) ∈ Icc 0 s := ⟨le_rfl, h1.s_nonneg⟩
    refine (h.y3_bound 0 h00).trans ?_
    rw [h1.y_zero]
  · intro v hv
    have hyv := h1.y_pos hv
    have d1 := ((main_th_pow_deriv h1 5 hv).mul (h.y3_deriv v hv)).sub
      ((main_th_pow_deriv h1 4 hv).const_mul (8 / 15))
    convert d1 using 1
    push_cast
    field_simp
    ring
  · intro v hv
    have hyv := h1.y_pos hv
    have hthv := h1.th_pos hv
    obtain ⟨a1, a1', -⟩ := h2 s av l kap Th y3 x3 q h v hv
    have a0 := h3 s av l kap Th y3 x3 q h v hv
    have a2 := h1.om_ge hv
    have a3 := h1.om_le hv
    have a4 : |l v w * (1 / l v 1)| ≤ W := by
      rw [abs_of_pos (h0.trans_le a2)]
      have := le_abs_self w1
      linarith
    have a5 : |Th v w 1| ≤ ‖w‖ * l v 1 := by
      refine (h.Th_bound v hv w 1).trans ?_
      have n1 : ‖(1 : C(K, ℝ))‖ ≤ 1 := by
        have := main_norm_const_le (K := K) 1
        simpa using this
      calc ‖w‖ * ‖(1 : C(K, ℝ))‖ * l v 1 ≤ ‖w‖ * 1 * l v 1 := by gcongr
        _ = _ := by ring
    set y := l v 1 with hy
    set om := l v w * (1 / y) with hom
    set e2 := Th v w 1 - 2 / 3 * om * y with he2
    set R := ε' * y + A' * y ^ 2 with hR
    have hR0 : 0 ≤ R := by positivity
    have b1 : |Th v w 1 - om * Th v 1 1| ≤ R := by
      refine a1.trans ?_
      have : 0 ≤ A2 * y ^ 2 := by positivity
      rw [hR, hA']; linarith
    have b2 : |x3 v - om * y3 v| ≤ R := by
      refine a1'.trans ?_
      have : 0 ≤ A2 * y ^ 2 := by positivity
      rw [hR, hA']; linarith
    have b3 : |Th v 1 1 - 2 / 3 * y| ≤ R := by
      refine a0.trans ?_
      have : 0 ≤ A1 * y ^ 2 := by positivity
      rw [hR, hA']; linarith
    have c1 : |e2| ≤ (1 + W) * R := by
      have : e2 = (Th v w 1 - om * Th v 1 1) + om * (Th v 1 1 - 2 / 3 * y) := by
        rw [he2]; ring
      rw [this]
      refine (abs_add_le _ _).trans ?_
      rw [abs_mul]
      calc |Th v w 1 - om * Th v 1 1| + |om| * |Th v 1 1 - 2 / 3 * y| ≤ R + W * R := by gcongr
        _ = _ := by ring
    have c2 : |e2| ≤ (‖w‖ + W) * y := by
      rw [he2]
      refine (abs_sub _ _).trans ?_
      rw [abs_mul, abs_mul, abs_of_pos hyv, abs_of_pos (by norm_num : (0 : ℝ) < 2 / 3)]
      have : 2 / 3 * |om| * y ≤ W * y := by
        have := abs_nonneg om
        gcongr
        linarith
      linarith
    have c3 : e2 ^ 2 ≤ ((‖w‖ + W) * y) * ((1 + W) * R) := by
      rw [← sq_abs, sq]
      gcongr
    have t1 : |-6 * (1 / y) ^ 5 * om * (x3 v - om * y3 v)| ≤ 6 * (1 / y) ^ 5 * W * R := by
      rw [abs_mul, abs_mul, abs_mul, abs_neg, abs_of_pos (by norm_num : (0 : ℝ) < 6),
        abs_of_pos (pow_pos hthv 5)]
      gcongr
    have t2 : |2 * (1 / y) ^ 5 * om * e2| ≤ 2 * (1 / y) ^ 5 * W * ((1 + W) * R) := by
      rw [abs_mul, abs_mul, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2),
        abs_of_pos (pow_pos hthv 5)]
      gcongr
    have t3 : |3 * (1 / y) ^ 6 * e2 ^ 2| ≤
        3 * (1 / y) ^ 6 * (((‖w‖ + W) * y) * ((1 + W) * R)) := by
      rw [abs_of_nonneg (by positivity)]
      gcongr
    refine (abs_sub _ _).trans ((add_le_add ((abs_add_le _ _).trans (add_le_add t1 t2)) t3).trans
      (le_of_eq ?_))
    rw [hR, hQ, show (3 + 1 : ℕ) = 4 from rfl]
    field_simp

/-- `q = (2/15) ω² y + o(y)`. -/
theorem main_q (w : C(K, ℝ)) (w0 w1 C0 : ℝ) (h0 : 0 < w0) {ε : ℝ} (hε : 0 < ε) :
    ∃ A : ℝ, 0 ≤ A ∧
      ∀ (s : ℝ) (av : C(K, ℝ) → ℝ) (l kap : ℝ → C(K, ℝ) → ℝ)
        (Th : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ) (y3 x3 q : ℝ → ℝ),
      Sys2 w w0 w1 s C0 av l kap Th y3 x3 q → ∀ t ∈ Icc 0 s,
        |q t - 2 / 15 * (l t w * (1 / l t 1)) ^ 2 * l t 1| ≤ ε * l t 1 + A * (l t 1) ^ 2 := by
  set W := |w1| + 1 with hW
  have hW0 : 0 < W := by have := abs_nonneg w1; linarith
  set Q := 1 + 2 * W ^ 2 with hQ
  have hQ0 : 0 < Q := by positivity
  have hε'0 : 0 < ε / Q := by positivity
  obtain ⟨A1, hA1, h2⟩ := main_step2 (K := K) w w0 w1 C0 h0 hε'0
  obtain ⟨A2, hA2, h3⟩ := main_y2 (K := K) w w0 w1 C0 h0 hε'0
  obtain ⟨A3, hA3, h4⟩ := main_y3 (K := K) w w0 w1 C0 h0 hε'0
  set ε' := ε / Q with hε'
  have hεQ : ε = ε' * Q := by rw [hε']; field_simp
  refine ⟨A1 + W ^ 2 * A2 + W ^ 2 * A3, by positivity, ?_⟩
  intro s av l kap Th y3 x3 q h t ht
  have h1 := h.toSys1
  have hyt := h1.y_pos ht
  have a1 := (h2 s av l kap Th y3 x3 q h t ht).2.2
  have a2 := h3 s av l kap Th y3 x3 q h t ht
  have a3 := h4 s av l kap Th y3 x3 q h t ht
  have b1 := h1.om_ge ht
  have b2 := h1.om_le ht
  set y := l t 1 with hy
  set om := l t w * (1 / y) with hom
  have hom0 : 0 ≤ om := h0.le.trans b1
  have b3 : om ≤ W := by
    have := le_abs_self w1
    linarith
  have b4 : om ^ 2 ≤ W ^ 2 := by gcongr
  have e : q t - 2 / 15 * om ^ 2 * y = (q t - om ^ 2 * (Th t 1 1 - y3 t))
      + om ^ 2 * (Th t 1 1 - 2 / 3 * y) - om ^ 2 * (y3 t - 8 / 15 * y) := by ring
  rw [e]
  refine (abs_sub _ _).trans ((add_le_add_left (abs_add_le _ _) _).trans ?_)
  rw [abs_mul, abs_mul, abs_of_nonneg (sq_nonneg om)]
  calc |q t - om ^ 2 * (Th t 1 1 - y3 t)| + om ^ 2 * |Th t 1 1 - 2 / 3 * y|
        + om ^ 2 * |y3 t - 8 / 15 * y|
      ≤ (ε' * y + A1 * y ^ 2) + W ^ 2 * (ε' * y + A2 * y ^ 2)
        + W ^ 2 * (ε' * y + A3 * y ^ 2) := by gcongr
    _ = ε * y + (A1 + W ^ 2 * A2 + W ^ 2 * A3) * y ^ 2 := by rw [hεQ, hQ]; ring

/-! ## Step 4: expansion of `γ(p,p,p,p)` -/

theorem main_abs_mul_le {a b B : ℝ} (ha0 : 0 ≤ a) (ha1 : a ≤ 1) (hb : |b| ≤ B) : |a * b| ≤ B := by
  rw [abs_mul, abs_of_nonneg ha0]
  exact (mul_le_of_le_one_left (abs_nonneg b) ha1).trans hb

/-- Expansion of `γ(p,p,p,p)` for `p = π + u` with `u` small. -/
theorem main_gam_expand (h : Sys3 w w0 w1 s C0 bt av l kap Th y3 x3 q gam c) {t : ℝ}
    (ht : t ∈ Icc 0 s) {a δ C : ℝ} {p : C(K, ℝ)} (ha0 : 0 ≤ a) (ha1 : a ≤ 1) (hC : 1 ≤ C)
    (hp : ‖p - ContinuousMap.const K a‖ ≤ δ) (hδ : δ ≤ C) :
    |gam t p p p p - a ^ 4 * (4 / bt * q t)| ≤ |C0| * (4 * δ * l t 1 + 11 * C ^ 2 * δ ^ 2) := by
  set u := p - ContinuousMap.const K a with hu
  have hpu : p = a • (1 : C(K, ℝ)) + u := by
    ext x; simp [hu]
  have hu0 := norm_nonneg u
  have hδ0 : 0 ≤ δ := hu0.trans hp
  have hyt := (h.toSys1.y_pos ht).le
  have hC00 := abs_nonneg C0
  have n1 : ‖(1 : C(K, ℝ))‖ ≤ 1 := by
    have := main_norm_const_le (K := K) 1
    simpa using this
  have n0 := norm_nonneg (1 : C(K, ℝ))
  have hexp : gam t p p p p = a ^ 4 * (4 / bt * q t)
      + (a ^ 3 * gam t u 1 1 1 + a ^ 3 * gam t 1 u 1 1 + a ^ 3 * gam t 1 1 u 1
        + a ^ 3 * gam t 1 1 1 u)
      + (a ^ 2 * gam t u u 1 1 + a ^ 2 * gam t u 1 u 1 + a ^ 2 * gam t u 1 1 u
        + a ^ 2 * gam t 1 u u 1 + a ^ 2 * gam t 1 u 1 u + a ^ 2 * gam t 1 1 u u)
      + (a * gam t u u u 1 + a * gam t u u 1 u + a * gam t u 1 u u + a * gam t 1 u u u)
      + 1 * gam t u u u u := by
    rw [← h.gam_ones t ht]
    conv_lhs => rw [hpu]
    simp only [h.gam_add1 t ht, h.gam_add2 t ht, h.gam_add3 t ht, h.gam_add4 t ht,
      h.gam_smul1 t ht, h.gam_smul2 t ht, h.gam_smul3 t ht, h.gam_smul4 t ht]
    ring
  have h2 : a ^ 2 ≤ 1 := pow_le_one₀ ha0 ha1
  have h3 : a ^ 3 ≤ 1 := pow_le_one₀ ha0 ha1
  have hy1 : 0 ≤ |C0| * δ * l t 1 := by positivity
  -- one factor `u`
  have R1 : ∀ b d : C(K, ℝ), ‖b‖ * ‖d‖ ≤ δ → |gam t b d 1 1| ≤ |C0| * δ * l t 1 := by
    intro b d hbd
    refine (h.gam_one_right t ht b d).trans ?_
    calc C0 * ‖b‖ * ‖d‖ * l t 1 ≤ |C0| * ‖b‖ * ‖d‖ * l t 1 := by
          gcongr; exact le_abs_self C0
      _ = |C0| * (‖b‖ * ‖d‖) * l t 1 := by ring
      _ ≤ |C0| * δ * l t 1 := by gcongr
  have L1 : ∀ b d : C(K, ℝ), ‖b‖ * ‖d‖ ≤ δ → |gam t 1 1 b d| ≤ |C0| * δ * l t 1 := by
    intro b d hbd
    refine (h.gam_one_left t ht b d).trans ?_
    calc C0 * ‖b‖ * ‖d‖ * l t 1 ≤ |C0| * ‖b‖ * ‖d‖ * l t 1 := by
          gcongr; exact le_abs_self C0
      _ = |C0| * (‖b‖ * ‖d‖) * l t 1 := by ring
      _ ≤ |C0| * δ * l t 1 := by gcongr
  have G1 : ∀ b d e f : C(K, ℝ), ‖b‖ * ‖d‖ * ‖e‖ * ‖f‖ ≤ C ^ 2 * δ ^ 2 →
      |gam t b d e f| ≤ |C0| * (C ^ 2 * δ ^ 2) := by
    intro b d e f hb
    refine (h.gam_bound t ht b d e f).trans ?_
    calc C0 * ‖b‖ * ‖d‖ * ‖e‖ * ‖f‖ ≤ |C0| * ‖b‖ * ‖d‖ * ‖e‖ * ‖f‖ := by
          gcongr; exact le_abs_self C0
      _ = |C0| * (‖b‖ * ‖d‖ * ‖e‖ * ‖f‖) := by ring
      _ ≤ _ := by gcongr
  have m1 : ‖u‖ * ‖(1 : C(K, ℝ))‖ ≤ δ := by
    calc _ ≤ δ * 1 := by gcongr
      _ = δ := mul_one _
  have m1' : ‖(1 : C(K, ℝ))‖ * ‖u‖ ≤ δ := by rw [mul_comm]; exact m1
  have p2 : δ ^ 2 ≤ C ^ 2 * δ ^ 2 := le_mul_of_one_le_left (by positivity) (one_le_pow₀ hC)
  have p3 : δ ^ 3 ≤ C ^ 2 * δ ^ 2 := by
    calc δ ^ 3 = δ * δ ^ 2 := by ring
      _ ≤ C * δ ^ 2 := by gcongr
      _ ≤ C ^ 2 * δ ^ 2 := by
          gcongr
          exact le_self_pow₀ hC (by norm_num)
  have p4 : δ ^ 4 ≤ C ^ 2 * δ ^ 2 := by
    calc δ ^ 4 = δ ^ 2 * δ ^ 2 := by ring
      _ ≤ C ^ 2 * δ ^ 2 := by gcongr
  have s1 := main_abs_mul_le (pow_nonneg ha0 3) h3 (R1 u 1 m1)
  have s2 := main_abs_mul_le (pow_nonneg ha0 3) h3 (R1 1 u m1')
  have s3 := main_abs_mul_le (pow_nonneg ha0 3) h3 (L1 u 1 m1)
  have s4 := main_abs_mul_le (pow_nonneg ha0 3) h3 (L1 1 u m1')
  have q1 := main_abs_mul_le (pow_nonneg ha0 2) h2 (G1 u u 1 1 (le_trans (by
    calc ‖u‖ * ‖u‖ * ‖(1 : C(K, ℝ))‖ * ‖(1 : C(K, ℝ))‖ ≤ δ * δ * 1 * 1 := by gcongr
      _ = δ ^ 2 := by ring) p2))
  have q2 := main_abs_mul_le (pow_nonneg ha0 2) h2 (G1 u 1 u 1 (le_trans (by
    calc ‖u‖ * ‖(1 : C(K, ℝ))‖ * ‖u‖ * ‖(1 : C(K, ℝ))‖ ≤ δ * 1 * δ * 1 := by gcongr
      _ = δ ^ 2 := by ring) p2))
  have q3 := main_abs_mul_le (pow_nonneg ha0 2) h2 (G1 u 1 1 u (le_trans (by
    calc ‖u‖ * ‖(1 : C(K, ℝ))‖ * ‖(1 : C(K, ℝ))‖ * ‖u‖ ≤ δ * 1 * 1 * δ := by gcongr
      _ = δ ^ 2 := by ring) p2))
  have q4 := main_abs_mul_le (pow_nonneg ha0 2) h2 (G1 1 u u 1 (le_trans (by
    calc ‖(1 : C(K, ℝ))‖ * ‖u‖ * ‖u‖ * ‖(1 : C(K, ℝ))‖ ≤ 1 * δ * δ * 1 := by gcongr
      _ = δ ^ 2 := by ring) p2))
  have q5 := main_abs_mul_le (pow_nonneg ha0 2) h2 (G1 1 u 1 u (le_trans (by
    calc ‖(1 : C(K, ℝ))‖ * ‖u‖ * ‖(1 : C(K, ℝ))‖ * ‖u‖ ≤ 1 * δ * 1 * δ := by gcongr
      _ = δ ^ 2 := by ring) p2))
  have q6 := main_abs_mul_le (pow_nonneg ha0 2) h2 (G1 1 1 u u (le_trans (by
    calc ‖(1 : C(K, ℝ))‖ * ‖(1 : C(K, ℝ))‖ * ‖u‖ * ‖u‖ ≤ 1 * 1 * δ * δ := by gcongr
      _ = δ ^ 2 := by ring) p2))
  have r1 := main_abs_mul_le ha0 ha1 (G1 u u u 1 (le_trans (by
    calc ‖u‖ * ‖u‖ * ‖u‖ * ‖(1 : C(K, ℝ))‖ ≤ δ * δ * δ * 1 := by gcongr
      _ = δ ^ 3 := by ring) p3))
  have r2 := main_abs_mul_le ha0 ha1 (G1 u u 1 u (le_trans (by
    calc ‖u‖ * ‖u‖ * ‖(1 : C(K, ℝ))‖ * ‖u‖ ≤ δ * δ * 1 * δ := by gcongr
      _ = δ ^ 3 := by ring) p3))
  have r3 := main_abs_mul_le ha0 ha1 (G1 u 1 u u (le_trans (by
    calc ‖u‖ * ‖(1 : C(K, ℝ))‖ * ‖u‖ * ‖u‖ ≤ δ * 1 * δ * δ := by gcongr
      _ = δ ^ 3 := by ring) p3))
  have r4 := main_abs_mul_le ha0 ha1 (G1 1 u u u (le_trans (by
    calc ‖(1 : C(K, ℝ))‖ * ‖u‖ * ‖u‖ * ‖u‖ ≤ 1 * δ * δ * δ := by gcongr
      _ = δ ^ 3 := by ring) p3))
  have v1 := main_abs_mul_le zero_le_one le_rfl (G1 u u u u (le_trans (by
    calc ‖u‖ * ‖u‖ * ‖u‖ * ‖u‖ ≤ δ * δ * δ * δ := by gcongr
      _ = δ ^ 4 := by ring) p4))
  rw [hexp, abs_le]
  rw [abs_le] at s1 s2 s3 s4 q1 q2 q3 q4 q5 q6 r1 r2 r3 r4 v1
  constructor <;> linarith [s1.1, s2.1, s3.1, s4.1, q1.1, q2.1, q3.1, q4.1, q5.1, q6.1, r1.1,
    r2.1, r3.1, r4.1, v1.1, s1.2, s2.2, s3.2, s4.2, q1.2, q2.2, q3.2, q4.2, q5.2, q6.2, r1.2,
    r2.2, r3.2, r4.2, v1.2]

/-! ## Step 4: final integration -/

/-- `s y_s ≤ 1 / w0²`. -/
theorem main_s_mul_y (h : Sys1 w w0 w1 s av l kap) : s * l s 1 ≤ 1 / w0 ^ 2 := by
  have hw0 := h.w0_pos
  have hs : s ∈ Icc 0 s := ⟨h.s_nonneg, le_rfl⟩
  have h1 := h.y_le hs
  have h2 := h.s_nonneg
  calc s * l s 1 ≤ s * (1 / (1 + w0 ^ 2 * s)) := by gcongr
    _ ≤ 1 / w0 ^ 2 := by
        rw [mul_one_div, div_le_div_iff₀ (by positivity) (by positivity)]
        linarith

/-- Integration step of the final estimate, with all error terms explicit. -/
theorem main_final_step (h : Sys3 w w0 w1 s C0 bt av l kap Th y3 x3 q gam c)
    {C ε' A η : ℝ} (hC : 1 ≤ C) (hε' : 0 < ε') (hA : 0 ≤ A) (hη : 0 < η)
    {p : ℝ → C(K, ℝ)} (hp : IsBackward w av kap s 1 p)
    (hpc : ∀ t ∈ Icc 0 s,
      ‖p t - ContinuousMap.const K ((1 / l t 1) / (1 / l s 1))‖ ≤ C / (1 / l s 1))
    (hq : ∀ t ∈ Icc 0 s,
      |q t - 2 / 15 * (l t w * (1 / l t 1)) ^ 2 * l t 1| ≤ ε' * l t 1 + A * (l t 1) ^ 2) :
    |c s 1 1 1 1 - 2 / (15 * bt)| ≤
      (4 * |C0| * C * η / w0 ^ 2 + 4 * ε' / (bt * w0 ^ 2))
      + (|C0| * C / (η * w0 ^ 2) + 11 * |C0| * C ^ 4 / w0 ^ 2 + 4 * A / (bt * w0 ^ 2)
          + 2 / (15 * bt)) * l s 1 := by
  have h1 := h.toSys1
  have hbt := h.bt_pos
  have hw0 := h1.w0_pos
  have hs : s ∈ Icc 0 s := ⟨h1.s_nonneg, le_rfl⟩
  have h00 : (0 : ℝ) ∈ Icc 0 s := ⟨le_rfl, h1.s_nonneg⟩
  have hys := h1.y_pos hs
  have hys1 := h1.y_le_one hs
  have hsy := main_s_mul_y h1
  have hC00 := abs_nonneg C0
  set Y := l s 1 with hY
  have hmain := main_abs_sub_le
    (f := fun t => c t (p t) (p t) (p t) (p t) - 2 / (15 * bt) * Y ^ 4 * (1 / l t 1) ^ 4)
    (g := fun t => |C0| * (4 * C * Y) * (η * t - 1 / (4 * η * w0 ^ 2) * l t 1)
      + 11 * |C0| * C ^ 4 * Y ^ 2 * t
      + 4 / bt * Y ^ 4 * (ε' / w0 ^ 2 * (1 / l t 1) ^ 4 + A / w0 ^ 2 * (1 / l t 1) ^ 3))
    (f' := fun t => gam t (p t) (p t) (p t) (p t)
      - 2 / (15 * bt) * Y ^ 4 * (((3 : ℕ) + 1) * (1 / l t 1) ^ 3 * (l t w * (1 / l t 1)) ^ 2))
    (g' := fun t => |C0| * (4 * C * Y) * (η * 1 - 1 / (4 * η * w0 ^ 2) * (-(l t w) ^ 2))
      + 11 * |C0| * C ^ 4 * Y ^ 2 * 1
      + 4 / bt * Y ^ 4 *
        (ε' / w0 ^ 2 * (((3 : ℕ) + 1) * (1 / l t 1) ^ 3 * (l t w * (1 / l t 1)) ^ 2)
          + A / w0 ^ 2 * (((2 : ℕ) + 1) * (1 / l t 1) ^ 2 * (l t w * (1 / l t 1)) ^ 2)))
    h1.s_nonneg
    (fun t ht => (main_c_deriv h hp ht).sub ((main_th_pow_deriv h1 3 ht).const_mul _))
    (fun t ht => ((((((hasDerivWithinAt_id t (Icc 0 s)).const_mul η).sub
        ((h1.y_deriv ht).const_mul _)).const_mul _).add
        ((hasDerivWithinAt_id t (Icc 0 s)).const_mul _)).add
        ((((main_th_pow_deriv h1 3 ht).const_mul _).add
          ((main_th_pow_deriv h1 2 ht).const_mul _)).const_mul _)))
    (fun t ht => ?_)
  · -- evaluate at the end points
    have e1 : c s (p s) (p s) (p s) (p s) = c s 1 1 1 1 := by rw [hp.1]
    have e2 : c 0 (p 0) (p 0) (p 0) (p 0) = 0 := h.c_zero _ _ _ _
    simp only [e1, e2, h1.y_zero, ← hY] at hmain
    have e3 : Y ^ 4 * (1 / Y) ^ 4 = 1 := by field_simp
    have e4 : Y ^ 4 * (1 / Y) ^ 3 = Y := by field_simp
    set c1 := c s 1 1 1 1
    have b1 : 0 ≤ 1 / (4 * η * w0 ^ 2) := by positivity
    have b2 : |c1 - 2 / (15 * bt)| ≤ 2 / (15 * bt) * Y
        + (|C0| * (4 * C * Y) * (η * s + 1 / (4 * η * w0 ^ 2))
        + 11 * |C0| * C ^ 4 * Y ^ 2 * s + 4 / bt * (ε' / w0 ^ 2 + A / w0 ^ 2 * Y)) := by
      have g1 : c1 - 2 / (15 * bt) * Y ^ 4 * (1 / Y) ^ 4 = c1 - 2 / (15 * bt) := by
        rw [mul_assoc, e3, mul_one]
      have g2 : 4 / bt * Y ^ 4 * (ε' / w0 ^ 2 * (1 / Y) ^ 4 + A / w0 ^ 2 * (1 / Y) ^ 3)
          = 4 / bt * (ε' / w0 ^ 2 + A / w0 ^ 2 * Y) := by
        calc _ = 4 / bt * (ε' / w0 ^ 2 * (Y ^ 4 * (1 / Y) ^ 4)
              + A / w0 ^ 2 * (Y ^ 4 * (1 / Y) ^ 3)) := by ring
          _ = _ := by rw [e3, e4, mul_one]
      rw [g1, g2] at hmain
      have g3 : 0 ≤ 4 / bt * Y ^ 4 * (ε' / w0 ^ 2 * (1 / 1) ^ 4 + A / w0 ^ 2 * (1 / 1) ^ 3) := by
        positivity
      have g4 : 0 ≤ |C0| * (4 * C * Y) * (1 / (4 * η * w0 ^ 2) * Y) := by positivity
      have g5 : 0 ≤ 2 / (15 * bt) * Y ^ 4 := by positivity
      have g6 : 2 / (15 * bt) * Y ^ 4 ≤ 2 / (15 * bt) * Y := by
        gcongr
        exact pow_le_of_le_one hys.le hys1 (by norm_num)
      have g7 := abs_sub_abs_le_abs_sub (c1 - 2 / (15 * bt))
        (0 - 2 / (15 * bt) * Y ^ 4 * (1 / 1) ^ 4)
      have g8 : |0 - 2 / (15 * bt) * Y ^ 4 * (1 / 1) ^ 4| = 2 / (15 * bt) * Y ^ 4 := by
        rw [zero_sub, abs_neg]
        simp only [div_one, one_pow, mul_one]
        exact abs_of_nonneg g5
      rw [g8] at g7
      linarith
    refine b2.trans ?_
    have b3 : |C0| * (4 * C * Y) * (η * s) ≤ 4 * |C0| * C * η / w0 ^ 2 := by
      calc |C0| * (4 * C * Y) * (η * s) = 4 * |C0| * C * η * (s * Y) := by ring
        _ ≤ 4 * |C0| * C * η * (1 / w0 ^ 2) := by gcongr
        _ = _ := by ring
    have b4 : 11 * |C0| * C ^ 4 * Y ^ 2 * s ≤ 11 * |C0| * C ^ 4 / w0 ^ 2 * Y := by
      calc 11 * |C0| * C ^ 4 * Y ^ 2 * s = 11 * |C0| * C ^ 4 * Y * (s * Y) := by ring
        _ ≤ 11 * |C0| * C ^ 4 * Y * (1 / w0 ^ 2) := by gcongr
        _ = _ := by ring
    have b5 : |C0| * (4 * C * Y) * (1 / (4 * η * w0 ^ 2)) = |C0| * C / (η * w0 ^ 2) * Y := by
      field_simp
    have b6 : 4 / bt * (ε' / w0 ^ 2 + A / w0 ^ 2 * Y)
        = 4 * ε' / (bt * w0 ^ 2) + 4 * A / (bt * w0 ^ 2) * Y := by
      field_simp
    rw [b6, mul_add, b5]
    linarith
  · -- the pointwise derivative estimate
    have hyt := h1.y_pos ht
    have hthv := h1.th_pos ht
    have hanti : Y ≤ l t 1 := main_y_anti h1 ht hs ht.2
    have o1 := h1.om_ge ht
    have hxom : l t w = l t w * (1 / l t 1) * l t 1 := by field_simp
    have hpt := hpc t ht
    have d1 : (1 / l t 1) / (1 / Y) = Y * (1 / l t 1) := by field_simp
    have d2 : C / (1 / Y) = C * Y := by field_simp
    rw [d1, d2] at hpt
    have ha0 : 0 ≤ Y * (1 / l t 1) := by positivity
    have ha1 : Y * (1 / l t 1) ≤ 1 := by
      rw [mul_one_div, div_le_one hyt]; exact hanti
    have hδC : C * Y ≤ C := mul_le_of_le_one_right (by linarith) hys1
    have E1 := main_gam_expand h ht ha0 ha1 hC hpt hδC
    have E2 := hq t ht
    set G := gam t (p t) (p t) (p t) (p t)
    set y := l t 1 with hy
    set x := l t w with hx
    set om := x * (1 / y) with hom
    set T := 1 / y with hT
    have hTy : T * y = 1 := by rw [hT]; field_simp
    have o2 : w0 ^ 2 ≤ om ^ 2 := by gcongr
    have F1 : (Y * T) ^ 4 * (4 / bt * q t)
        - 2 / (15 * bt) * Y ^ 4 * (((3 : ℕ) + 1) * T ^ 3 * om ^ 2)
        = 4 / bt * (Y ^ 4 * T ^ 4) * (q t - 2 / 15 * om ^ 2 * y) := by
      have : T ^ 3 = T ^ 4 * y := by
        calc T ^ 3 = T ^ 3 * (T * y) := by rw [hTy, mul_one]
          _ = _ := by ring
      rw [this]
      push_cast
      field_simp
      ring
    have F2 : |(Y * T) ^ 4 * (4 / bt * q t)
        - 2 / (15 * bt) * Y ^ 4 * (((3 : ℕ) + 1) * T ^ 3 * om ^ 2)|
        ≤ 4 / bt * Y ^ 4 * (ε' * T ^ 3 + A * T ^ 2) := by
      rw [F1, abs_mul, abs_of_nonneg (by positivity : 0 ≤ 4 / bt * (Y ^ 4 * T ^ 4))]
      calc 4 / bt * (Y ^ 4 * T ^ 4) * |q t - 2 / 15 * om ^ 2 * y|
          ≤ 4 / bt * (Y ^ 4 * T ^ 4) * (ε' * y + A * y ^ 2) := by gcongr
        _ = 4 / bt * Y ^ 4 * (ε' * (T ^ 3 * (T * y)) + A * (T ^ 2 * (T * y) ^ 2)) := by ring
        _ = _ := by rw [hTy]; ring
    have F3 : ε' * T ^ 3 + A * T ^ 2 ≤ ε' / w0 ^ 2 * (((3 : ℕ) + 1) * T ^ 3 * om ^ 2)
          + A / w0 ^ 2 * (((2 : ℕ) + 1) * T ^ 2 * om ^ 2) := by
      have f1 : ε' * T ^ 3 ≤ ε' / w0 ^ 2 * (((3 : ℕ) + 1) * T ^ 3 * om ^ 2) := by
        calc ε' * T ^ 3 = ε' / w0 ^ 2 * (1 * T ^ 3 * w0 ^ 2) := by field_simp
          _ ≤ _ := by gcongr; norm_num
      have f2 : A * T ^ 2 ≤ A / w0 ^ 2 * (((2 : ℕ) + 1) * T ^ 2 * om ^ 2) := by
        calc A * T ^ 2 = A / w0 ^ 2 * (1 * T ^ 2 * w0 ^ 2) := by field_simp
          _ ≤ _ := by gcongr; norm_num
      exact add_le_add f1 f2
    have F4 : y ≤ η * 1 - 1 / (4 * η * w0 ^ 2) * (-x ^ 2) := by
      have f1 : w0 ^ 2 * y ^ 2 ≤ x ^ 2 := by
        rw [hxom, mul_pow]
        gcongr
      have f2 : 1 / (4 * η) * y ^ 2 ≤ 1 / (4 * η * w0 ^ 2) * x ^ 2 := by
        calc 1 / (4 * η) * y ^ 2 = 1 / (4 * η * w0 ^ 2) * (w0 ^ 2 * y ^ 2) := by field_simp
          _ ≤ _ := by gcongr
      have f3 : y ≤ η + 1 / (4 * η) * y ^ 2 := by
        have : η + 1 / (4 * η) * y ^ 2 - y = 1 / (4 * η) * (2 * η - y) ^ 2 := by
          field_simp
          ring
        have h5 : 0 ≤ 1 / (4 * η) * (2 * η - y) ^ 2 := by positivity
        linarith
      linarith
    have F5 : G - 2 / (15 * bt) * Y ^ 4 * (((3 : ℕ) + 1) * T ^ 3 * om ^ 2)
        = (G - (Y * T) ^ 4 * (4 / bt * q t)) + ((Y * T) ^ 4 * (4 / bt * q t)
          - 2 / (15 * bt) * Y ^ 4 * (((3 : ℕ) + 1) * T ^ 3 * om ^ 2)) := by ring
    rw [F5]
    refine (abs_add_le _ _).trans ((add_le_add E1 F2).trans ?_)
    have F6 : |C0| * (4 * (C * Y) * y + 11 * C ^ 2 * (C * Y) ^ 2)
        ≤ |C0| * (4 * C * Y) * (η * 1 - 1 / (4 * η * w0 ^ 2) * (-x ^ 2))
          + 11 * |C0| * C ^ 4 * Y ^ 2 * 1 := by
      calc |C0| * (4 * (C * Y) * y + 11 * C ^ 2 * (C * Y) ^ 2)
          = |C0| * (4 * C * Y) * y + 11 * |C0| * C ^ 4 * Y ^ 2 * 1 := by ring
        _ ≤ _ := by gcongr
    have F7 : 4 / bt * Y ^ 4 * (ε' * T ^ 3 + A * T ^ 2) ≤ 4 / bt * Y ^ 4 *
        (ε' / w0 ^ 2 * (((3 : ℕ) + 1) * T ^ 3 * om ^ 2)
          + A / w0 ^ 2 * (((2 : ℕ) + 1) * T ^ 2 * om ^ 2)) := by gcongr
    exact add_le_add F6 F7

/-- **Main theorem**: universality of the limit of the covariance functional. -/
theorem main {K : Type*} [TopologicalSpace K] [CompactSpace K] [Nonempty K] (w : C(K, ℝ))
    (w0 w1 C0 bt : ℝ) (h0 : 0 < w0) (hb : 0 < bt) :
    ∀ ε > 0, ∃ S0 : ℝ, ∀ s ≥ S0, ∀ av l kap Th y3 x3 q gam c,
      Sys3 w w0 w1 s C0 bt av l kap Th y3 x3 q gam c →
        |c s 1 1 1 1 - 2 / (15 * bt)| ≤ ε := by
  intro ε hε
  obtain ⟨C, hC, hcon⟩ := contraction_one (K := K) w0 w1 h0
  have hC00 := abs_nonneg C0
  set η := ε * w0 ^ 2 / (16 * (|C0| + 1) * C) with hη
  have hη0 : 0 < η := by positivity
  set ε' := ε * bt * w0 ^ 2 / 16 with hε'
  have hε'0 : 0 < ε' := by positivity
  obtain ⟨A, hA, hqq⟩ := main_q (K := K) w w0 w1 C0 h0 hε'0
  set M := |C0| * C / (η * w0 ^ 2) + 11 * |C0| * C ^ 4 / w0 ^ 2 + 4 * A / (bt * w0 ^ 2)
          + 2 / (15 * bt) with hM
  have hM0 : 0 < M := by positivity
  refine ⟨2 * M / (ε * w0 ^ 2), ?_⟩
  intro s hs av l kap Th y3 x3 q gam c h
  have h1 := h.toSys1
  have hss : s ∈ Icc 0 s := ⟨h1.s_nonneg, le_rfl⟩
  obtain ⟨p, hp⟩ := h1.exists_backward hss 1
  have hfin := main_final_step h hC hε'0 hA hη0 hp (hcon w s av l kap h1 p hp)
    (hqq s av l kap Th y3 x3 q h.toSys2)
  refine hfin.trans ?_
  rw [← hM]
  have a1 : 4 * |C0| * C * η / w0 ^ 2 ≤ ε / 4 := by
    have : 4 * |C0| * C * η / w0 ^ 2 = ε / 4 * (|C0| / (|C0| + 1)) := by
      rw [hη]; field_simp; ring
    rw [this]
    refine mul_le_of_le_one_right (by positivity) ?_
    rw [div_le_one (by positivity)]
    linarith
  have a2 : 4 * ε' / (bt * w0 ^ 2) = ε / 4 := by
    rw [hε']; field_simp; ring
  have a3 : M * l s 1 ≤ ε / 2 := by
    have hs' : 2 * M ≤ s * (ε * w0 ^ 2) := by
      rw [ge_iff_le, div_le_iff₀ (by positivity)] at hs
      exact hs
    have b1 := main_s_mul_y h1
    have b2 := (h1.y_pos hss).le
    have b3 : 2 * M * l s 1 ≤ s * (ε * w0 ^ 2) * l s 1 := by gcongr
    have b4 : s * (ε * w0 ^ 2) * l s 1 ≤ ε := by
      calc s * (ε * w0 ^ 2) * l s 1 = ε * w0 ^ 2 * (s * l s 1) := by ring
        _ ≤ ε * w0 ^ 2 * (1 / w0 ^ 2) := by gcongr
        _ = ε := by field_simp
    linarith
  linarith

end Ana

end ModAnaMain

section ModCovSys

/-! The limit satisfies the analytic system, and the limiting covariance is unique. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {K : Type*} [TopologicalSpace K] [CompactSpace K]

theorem Sys2.mono {w : C(K, ℝ)} {w0 w1 s C0 C1 : ℝ} {av : C(K, ℝ) → ℝ} {l kap : ℝ → C(K, ℝ) → ℝ}
    {Th : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ} {y3 x3 q : ℝ → ℝ}
    (h : Ana.Sys2 w w0 w1 s C0 av l kap Th y3 x3 q) (hC : C0 ≤ C1) :
    Ana.Sys2 w w0 w1 s C1 av l kap Th y3 x3 q :=
  { h with
    Th_deriv := fun d e => by
      obtain ⟨rho, h1, h2⟩ := h.Th_deriv d e
      refine ⟨rho, fun t ht => (h1 t ht).trans ?_, h2⟩
      gcongr }

/-- Uniqueness of the covariance functional. -/
theorem Sys3.unique {w : C(K, ℝ)} {w0 w1 s C0 bt : ℝ} {av : C(K, ℝ) → ℝ}
    {l kap l' kap' : ℝ → C(K, ℝ) → ℝ} {Th Th' : ℝ → C(K, ℝ) → C(K, ℝ) → ℝ}
    {y3 x3 q y3' x3' q' : ℝ → ℝ}
    {gam c gam' c' : ℝ → C(K, ℝ) → C(K, ℝ) → C(K, ℝ) → C(K, ℝ) → ℝ}
    (h : Ana.Sys3 w w0 w1 s C0 bt av l kap Th y3 x3 q gam c)
    (h' : Ana.Sys3 w w0 w1 s C0 bt av l' kap' Th' y3' x3' q' gam' c')
    (hk : ∀ t ∈ Icc 0 s, kap t = kap' t) (hg : ∀ t ∈ Icc 0 s, gam t = gam' t) :
    ∀ t ∈ Icc 0 s, ∀ a b d e, ‖a‖ ≤ 1 → ‖b‖ ≤ 1 → ‖d‖ ≤ 1 → ‖e‖ ≤ 1 →
      c t a b d e = c' t a b d e := by
  obtain ⟨B, hB⟩ := h.c_bound
  obtain ⟨B', hB'⟩ := h'.c_bound
  let I := {x : C(K, ℝ) × C(K, ℝ) × C(K, ℝ) × C(K, ℝ) //
    ‖x.1‖ ≤ 1 ∧ ‖x.2.1‖ ≤ 1 ∧ ‖x.2.2.1‖ ≤ 1 ∧ ‖x.2.2.2‖ ≤ 1}
  let G : ℝ → C(K, ℝ) → C(K, ℝ) := fun t => Ana.Kop w (av w) (kap t)
  have hw1 : 0 ≤ 4 * w1 ^ 2 := by positivity
  have prod4 : ∀ {a b d e : C(K, ℝ)}, ‖a‖ ≤ 1 → ‖b‖ ≤ 1 → ‖d‖ ≤ 1 → ‖e‖ ≤ 1 →
      ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖ ≤ 1 := by
    intro a b d e ha hb hd he
    have mm : ∀ {x y : ℝ}, x ≤ 1 → 0 ≤ y → y ≤ 1 → x * y ≤ 1 := fun hx hy hy' =>
      (mul_le_mul hx hy' hy zero_le_one).trans (one_mul 1).le
    exact mm (mm (mm ha (norm_nonneg _) hb) (norm_nonneg _) hd) (norm_nonneg _) he
  have key := UL.family_gronwall_real (I := I) (s := s) (C := 4 * (4 * w1 ^ 2)) (B := |B| + |B'|)
    h.s_nonneg (by positivity)
    (δ := fun i t => c t i.1.1 i.1.2.1 i.1.2.2.1 i.1.2.2.2
      - c' t i.1.1 i.1.2.1 i.1.2.2.1 i.1.2.2.2)
    (D := fun i t => (c t (G t i.1.1) i.1.2.1 i.1.2.2.1 i.1.2.2.2
        - c' t (G t i.1.1) i.1.2.1 i.1.2.2.1 i.1.2.2.2)
      + (c t i.1.1 (G t i.1.2.1) i.1.2.2.1 i.1.2.2.2
        - c' t i.1.1 (G t i.1.2.1) i.1.2.2.1 i.1.2.2.2)
      + (c t i.1.1 i.1.2.1 (G t i.1.2.2.1) i.1.2.2.2
        - c' t i.1.1 i.1.2.1 (G t i.1.2.2.1) i.1.2.2.2)
      + (c t i.1.1 i.1.2.1 i.1.2.2.1 (G t i.1.2.2.2)
        - c' t i.1.1 i.1.2.1 i.1.2.2.1 (G t i.1.2.2.2)))
    (fun i => by rw [h.c_zero, h'.c_zero, sub_self]) ?_ ?_ ?_
  · intro t ht a b d e ha hb hd he
    exact sub_eq_zero.mp (key ⟨(a, b, d, e), ha, hb, hd, he⟩ t ht)
  · rintro ⟨⟨a, b, d, e⟩, ha, hb, hd, he⟩ t ht
    have p4 := prod4 ha hb hd he
    have n4 : 0 ≤ ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖ := by positivity
    have b1 : |c t a b d e| ≤ |B| := by
      refine (hB t ht a b d e).trans ?_
      calc B * ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖ = B * (‖a‖ * ‖b‖ * ‖d‖ * ‖e‖) := by ring
        _ ≤ |B| * 1 := mul_le_mul (le_abs_self B) p4 n4 (abs_nonneg B)
        _ = |B| := mul_one _
    have b2 : |c' t a b d e| ≤ |B'| := by
      refine (hB' t ht a b d e).trans ?_
      calc B' * ‖a‖ * ‖b‖ * ‖d‖ * ‖e‖ = B' * (‖a‖ * ‖b‖ * ‖d‖ * ‖e‖) := by ring
        _ ≤ |B'| * 1 := mul_le_mul (le_abs_self B') p4 n4 (abs_nonneg B')
        _ = |B'| := mul_one _
    exact (abs_sub _ _).trans (add_le_add b1 b2)
  · rintro ⟨⟨a, b, d, e⟩, ha, hb, hd, he⟩ t ht
    refine ((h.c_deriv t ht a b d e).sub (h'.c_deriv t ht a b d e)).congr_deriv ?_
    rw [← hk t ht, ← hg t ht]
    simp only [G]
    ring
  · rintro t ht b hb ⟨⟨a₁, a₂, a₃, a₄⟩, h1, h2, h3, h4⟩
    have hb0 : 0 ≤ b := (abs_nonneg _).trans (hb ⟨(a₁, a₂, a₃, a₄), h1, h2, h3, h4⟩)
    have ext : ∀ x₁ x₂ x₃ x₄ : C(K, ℝ), ‖x₁‖ ≤ 1 → ‖x₂‖ ≤ 1 → ‖x₃‖ ≤ 1 → ‖x₄‖ ≤ 1 →
        |c t x₁ x₂ x₃ x₄ - c' t x₁ x₂ x₃ x₄| ≤ b := fun x₁ x₂ x₃ x₄ n1 n2 n3 n4 =>
      hb ⟨(x₁, x₂, x₃, x₄), n1, n2, n3, n4⟩
    have nG : ∀ {x : C(K, ℝ)}, ‖x‖ ≤ 1 → ‖G t x‖ ≤ 4 * w1 ^ 2 := fun {x} hx =>
      (h.toSys1.norm_Kop_le ht x).trans (mul_le_of_le_one_right hw1 hx)
    have e1 : |c t (G t a₁) a₂ a₃ a₄ - c' t (G t a₁) a₂ a₃ a₄| ≤ 4 * w1 ^ 2 * b := by
      obtain ⟨y, hy, ey⟩ := unit_rep (G t a₁)
      rw [ey, h.c_smul1 t ht, h'.c_smul1 t ht, ← mul_sub, abs_mul, abs_norm]
      exact mul_le_mul (nG h1) (ext _ _ _ _ hy h2 h3 h4) (abs_nonneg _) hw1
    have e2 : |c t a₁ (G t a₂) a₃ a₄ - c' t a₁ (G t a₂) a₃ a₄| ≤ 4 * w1 ^ 2 * b := by
      obtain ⟨y, hy, ey⟩ := unit_rep (G t a₂)
      rw [ey, h.c_smul2 t ht, h'.c_smul2 t ht, ← mul_sub, abs_mul, abs_norm]
      exact mul_le_mul (nG h2) (ext _ _ _ _ h1 hy h3 h4) (abs_nonneg _) hw1
    have e3 : |c t a₁ a₂ (G t a₃) a₄ - c' t a₁ a₂ (G t a₃) a₄| ≤ 4 * w1 ^ 2 * b := by
      obtain ⟨y, hy, ey⟩ := unit_rep (G t a₃)
      rw [ey, h.c_smul3 t ht, h'.c_smul3 t ht, ← mul_sub, abs_mul, abs_norm]
      exact mul_le_mul (nG h3) (ext _ _ _ _ h1 h2 hy h4) (abs_nonneg _) hw1
    have e4 : |c t a₁ a₂ a₃ (G t a₄) - c' t a₁ a₂ a₃ (G t a₄)| ≤ 4 * w1 ^ 2 * b := by
      obtain ⟨y, hy, ey⟩ := unit_rep (G t a₄)
      rw [ey, h.c_smul4 t ht, h'.c_smul4 t ht, ← mul_sub, abs_mul, abs_norm]
      exact mul_le_mul (nG h4) (ext _ _ _ _ h1 h2 h3 hy) (abs_nonneg _) hw1
    refine (abs_add_le _ _).trans ?_
    refine (add_le_add ((abs_add_le _ _).trans (add_le_add (abs_add_le _ _) le_rfl)) le_rfl).trans ?_
    linarith

namespace Model
variable {r : ℝ} {w : C(K, ℝ)} {av : C(K, ℝ) → ℝ} {X : Ensemble} {p : (N : ℕ) → Fin N → K}
  {s : ℝ} {U : Ultrafilter (ℕ × ℕ)}

theorem Kop_smul {k : C(K, ℝ) → ℝ} (hk : ∀ (c : ℝ) d, k (c • d) = c * k d) (wb c : ℝ)
    (d : C(K, ℝ)) : Ana.Kop w wb k (c • d) = c • Ana.Kop w wb k d := by
  ext y; simp [Ana.Kop, hk]; ring

/-- The complete limit system. -/
theorem sys3 (M : Model r w av X p) (hav : Mean av) (hs : 0 < s) {w0 : ℝ} (hw0 : 0 < w0)
    (hw : ∀ x, w0 ≤ w x) (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) :
    Ana.Sys3 w w0 1 s 400 (2 / (1 + r)) av (lL (phiL U X p s)) (kapL w av (phiL U X p s))
      (ThL (phiL U X p s)) (y3L (phiL U X p s)) (x3L w (phiL U X p s)) (qL w (phiL U X p s))
      (gamL r w (phiL U X p s)) (fun t => covL U X p s t) := by
  have L := M.limState hs hU
  have S2 := Sys2.mono (L.sys2 hav hs.le hw0 hw M.le_one) (show (20 : ℝ) ≤ 400 by norm_num)
  have r01 : 0 ≤ r ∧ r ≤ 1 := by
    rcases (M.gen 1).r01 with h | h <;> rw [h] <;> norm_num
  have mem := fun t (ht : t ∈ Icc 0 s) => L.mem t ht
  have gsm : ∀ t ∈ Icc 0 s, ∀ (A B D E : ℝ) a b d e, gamL r w (phiL U X p s) t (A • a) (B • b)
      (D • d) (E • e) = A * B * D * E * gamL r w (phiL U X p s) t a b d e := by
    intro t ht A B D E a b d e
    unfold gamL
    rw [gam0_smul₁_lim (mem t ht), gam0_smul₂_lim (mem t ht), gam0_smul₃_lim (mem t ht),
      gam0_smul₄_lim (mem t ht), gam0_smul₁_lim (mem t ht), gam0_smul₂_lim (mem t ht),
      gam0_smul₃_lim (mem t ht), gam0_smul₄_lim (mem t ht), ← Complex.re_ofReal_mul]
    congr 1; push_cast; ring
  have gre : ∀ {x y : ℂ} {A : ℝ}, ‖x‖ ≤ A → ‖y‖ ≤ A → |(x + r * y).re| ≤ 2 * A := by
    intro x y A hx hy
    refine (Complex.abs_re_le_norm _).trans ((norm_add_le _ _).trans ?_)
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg r01.1]
    have : r * ‖y‖ ≤ 1 * ‖y‖ := mul_le_mul_of_nonneg_right r01.2 (norm_nonneg _)
    linarith
  exact
  { S2 with
    bt_pos := div_pos two_pos (by linarith [r01.1])
    gam_add1 := fun t ht a a' b d e => by
      unfold gamL
      rw [gam0_add₁_lim (mem t ht), gam0_add₁_lim (mem t ht), ← Complex.add_re]
      congr 1; ring
    gam_add2 := fun t ht a b b' d e => by
      unfold gamL
      rw [gam0_add₂_lim (mem t ht), gam0_add₂_lim (mem t ht), ← Complex.add_re]
      congr 1; ring
    gam_add3 := fun t ht a b d d' e => by
      unfold gamL
      rw [gam0_add₃_lim (mem t ht), gam0_add₄_lim (mem t ht), ← Complex.add_re]
      congr 1; ring
    gam_add4 := fun t ht a b d e e' => by
      unfold gamL
      rw [gam0_add₄_lim (mem t ht), gam0_add₃_lim (mem t ht), ← Complex.add_re]
      congr 1; ring
    gam_smul1 := fun t ht c a b d e => by simpa using gsm t ht c 1 1 1 a b d e
    gam_smul2 := fun t ht c a b d e => by simpa using gsm t ht 1 c 1 1 a b d e
    gam_smul3 := fun t ht c a b d e => by simpa using gsm t ht 1 1 c 1 a b d e
    gam_smul4 := fun t ht c a b d e => by simpa using gsm t ht 1 1 1 c a b d e
    gam_bound := fun t ht a b d e => by
      have h1 := gam0_norm_le_lim (mem t ht) M.nonneg M.le_one a b d e
      have h2 := gam0_norm_le_lim (mem t ht) M.nonneg M.le_one a b e d
      refine (gre h1 (h2.trans (le_of_eq ?_))).trans (le_of_eq ?_) <;> ring
    gam_one_right := fun t ht a b => by
      have h1 := gam0_one_right_le_lim (mem t ht) M.nonneg M.le_one a b
      refine (gre h1 h1).trans (le_of_eq ?_)
      unfold lL; ring
    gam_one_left := fun t ht d e => by
      have h1 := gam0_one_left_le_lim (mem t ht) M.nonneg M.le_one d e
      have h2 := gam0_one_left_le_lim (mem t ht) M.nonneg M.le_one e d
      refine (gre h1 (h2.trans (le_of_eq ?_))).trans (le_of_eq ?_)
      · ring
      · unfold lL; ring
    gam_ones := fun t ht => by
      have h1 : (1 + r) ≠ 0 := by linarith [r01.1]
      unfold gamL qL
      rw [gam0_one_one_lim (mem t ht)]
      have : (2 * fq (phiL U X p s t) (dnC w) (upC w)
          + (r : ℂ) * (2 * fq (phiL U X p s t) (dnC w) (upC w)))
          = ((2 * (1 + r) : ℝ) : ℂ) * fq (phiL U X p s t) (dnC w) (upC w) := by push_cast; ring
      rw [this, Complex.re_ofReal_mul]
      congr 1
      field_simp; ring
    c_add1 := fun t ht a a' b d e => M.covL_add1 hs hU ht a a' b d e
    c_add2 := fun t ht a b b' d e => M.covL_add2 hs hU ht a b b' d e
    c_add3 := fun t ht a b d d' e => by
      rw [covL_symm X p s t a b, M.covL_add1 hs hU ht, covL_symm X p s t d e, covL_symm X p s t d' e]
    c_add4 := fun t ht a b d e e' => by
      rw [covL_symm X p s t a b, M.covL_add2 hs hU ht, covL_symm X p s t d e, covL_symm X p s t d e']
    c_smul1 := fun t ht c a b d e => M.covL_smul1 hs hU ht c a b d e
    c_smul2 := fun t ht c a b d e => M.covL_smul2 hs hU ht c a b d e
    c_smul3 := fun t ht c a b d e => by
      rw [covL_symm X p s t a b, M.covL_smul1 hs hU ht, covL_symm X p s t d e]
    c_smul4 := fun t ht c a b d e => by
      rw [covL_symm X p s t a b, M.covL_smul2 hs hU ht, covL_symm X p s t d e]
    c_bound := M.covL_bound hs hU
    c_zero := fun a b d e => covL_zero X p s a b d e
    c_deriv := fun t ht a b d e => by
      obtain ⟨a₁, ha, ea⟩ := unit_rep a
      obtain ⟨b₁, hb, eb⟩ := unit_rep b
      obtain ⟨d₁, hd, ed⟩ := unit_rep d
      obtain ⟨e₁, he, ee⟩ := unit_rep e
      have h := (M.covL_deriv_unit hs hU ha hb hd he ht).const_mul (‖a‖ * ‖b‖ * ‖d‖ * ‖e‖)
      have hk : ∀ (c : ℝ) x, Ana.Kop w (av w) (kapL w av (phiL U X p s) t) (c • x)
          = c • Ana.Kop w (av w) (kapL w av (phiL U X p s) t) x :=
        fun c x => Kop_smul (fun c d => L.ls_kapL_smul hav ht c d) _ _ _
      have hsc := fun t (ht : t ∈ Icc 0 s) => M.covL_scale (U := U) hs hU ht ‖a‖ ‖b‖ ‖d‖ ‖e‖
      rw [ea, eb, ed, ee]
      obtain ⟨A, hA⟩ : ∃ A, A = ‖a‖ := ⟨_, rfl⟩
      obtain ⟨B, hB⟩ : ∃ B, B = ‖b‖ := ⟨_, rfl⟩
      obtain ⟨D, hD⟩ : ∃ D, D = ‖d‖ := ⟨_, rfl⟩
      obtain ⟨E, hE⟩ : ∃ E, E = ‖e‖ := ⟨_, rfl⟩
      rw [← hA, ← hB, ← hD, ← hE] at h hsc ⊢
      have h' := (h.congr (fun x hx => hsc x hx a₁ b₁ d₁ e₁) (hsc t ht a₁ b₁ d₁ e₁))
      refine h'.congr_deriv ?_
      rw [hk, hk, hk, hk, hsc t ht, hsc t ht, hsc t ht, hsc t ht, gsm t ht]
      ring }

end Model

end Wire

end ModCovSys

section ModRiemannAngle

/-! Transverse phases: the points `γ + 2πν/N` lie in the cells of the uniform partition of
`[0, 2π]`, so averages over the channels are Riemann sums. -/

open MeasureTheory Filter Topology UCF

namespace Wire

theorem angle_mem_cell {N : ℕ} {γ : ℝ} (h0 : 0 ≤ γ) (h1 : γ ≤ 2 * Real.pi / N) (ν : Fin N) :
    angle N γ ν ∈ Set.Icc (2 * Real.pi * (ν : ℝ) / N) (2 * Real.pi * ((ν : ℝ) + 1) / N) := by
  unfold angle
  refine ⟨by linarith, ?_⟩
  have : 2 * Real.pi * ((ν : ℝ) + 1) / N = 2 * Real.pi / N + 2 * Real.pi * (ν : ℝ) / N := by ring
  linarith

theorem angle_mem {N : ℕ} {γ : ℝ} (h0 : 0 ≤ γ) (h1 : γ ≤ 2 * Real.pi / N) (ν : Fin N) :
    angle N γ ν ∈ Set.Icc (0 : ℝ) (2 * Real.pi) := by
  have hN : (0 : ℝ) < N := by exact_mod_cast ν.pos
  have hν : (ν : ℝ) + 1 ≤ N := by exact_mod_cast ν.2
  have hπ := Real.pi_pos
  obtain ⟨h2, h3⟩ := angle_mem_cell h0 h1 ν
  refine ⟨le_trans (by positivity) h2, h3.trans ?_⟩
  rw [div_le_iff₀ hN]
  exact mul_le_mul_of_nonneg_left hν (by positivity)

/-- The offset of the zero-field strip is admissible. -/
theorem angle_offset_zero (N : ℕ) : (0 : ℝ) ≤ 0 ∧ (0 : ℝ) ≤ 2 * Real.pi / N :=
  ⟨le_rfl, by have := Real.pi_pos; positivity⟩

/-- The offset of the strip in a field is admissible. -/
theorem angle_offset_field (N : ℕ) :
    0 ≤ Real.pi / (2 * N) ∧ Real.pi / (2 * N) ≤ 2 * Real.pi / N := by
  have hπ := Real.pi_pos
  refine ⟨by positivity, ?_⟩
  rcases Nat.eq_zero_or_pos N with h | h
  · subst h; simp
  · have hN : (0 : ℝ) < N := by exact_mod_cast h
    rw [div_le_div_iff₀ (by positivity) hN]
    nlinarith [mul_pos hπ hN]

/-- Averages over the channels converge to the average over the circle. -/
theorem riemann_angle {f : ℝ → ℝ} (hf : Continuous f) {γ : ℕ → ℝ}
    (hγ : ∀ N : ℕ, 1 ≤ N → 0 ≤ γ N ∧ γ N ≤ 2 * Real.pi / N) :
    Tendsto (fun N : ℕ => (1 / (N : ℝ)) * ∑ ν : Fin N, f (angle N (γ N) ν)) atTop
      (𝓝 ((1 / (2 * Real.pi)) * ∫ θ in (0 : ℝ)..(2 * Real.pi), f θ)) := by
  have hπ := Real.pi_pos
  have h2π : (0 : ℝ) < 2 * Real.pi := by positivity
  rw [Metric.tendsto_atTop]
  intro ε hε
  have huc := (isCompact_Icc (a := (0 : ℝ)) (b := 2 * Real.pi)).uniformContinuousOn_of_continuous
    hf.continuousOn
  rw [Metric.uniformContinuousOn_iff] at huc
  obtain ⟨δ, hδ, hfδ⟩ := huc (ε / 2) (half_pos hε)
  obtain ⟨N₀, hN₀⟩ := exists_nat_gt (2 * Real.pi / δ)
  refine ⟨max N₀ 1, fun N hN => ?_⟩
  have hN1 : 1 ≤ N := (le_max_right _ _).trans hN
  have hNpos : (0 : ℝ) < N := by exact_mod_cast hN1
  have hNδ : 2 * Real.pi / N < δ := by
    have h1 : (N₀ : ℝ) ≤ N := by exact_mod_cast (le_max_left _ _).trans hN
    rw [div_lt_iff₀ hNpos]
    rw [div_lt_iff₀ hδ] at hN₀
    nlinarith
  obtain ⟨hγ0, hγ1⟩ := hγ N hN1
  set a : ℕ → ℝ := fun k => 2 * Real.pi * (k : ℝ) / N with ha
  have hint : ∀ x y : ℝ, IntervalIntegrable f volume x y := fun x y => hf.intervalIntegrable x y
  have hsum : ∫ θ in (0 : ℝ)..(2 * Real.pi), f θ =
      ∑ ν : Fin N, ∫ θ in (a ν)..(a (ν + 1)), f θ := by
    rw [← Finset.sum_range (fun k => ∫ θ in (a k)..(a (k + 1)), f θ),
      intervalIntegral.sum_integral_adjacent_intervals fun k _ => hint _ _]
    congr 1
    · simp [ha]
    · simp only [ha]; field_simp
  have hstep : ∀ ν : Fin N, a (ν + 1) - a ν = 2 * Real.pi / N := by
    intro ν; simp only [ha]; push_cast; ring
  have hcell : ∀ ν : Fin N,
      |2 * Real.pi / N * f (angle N (γ N) ν) - ∫ θ in (a ν)..(a (ν + 1)), f θ| ≤
        ε / 2 * (2 * Real.pi / N) := by
    intro ν
    have hle : a ν ≤ a (ν + 1) := by
      have := hstep ν
      have h3 : 0 < 2 * Real.pi / N := by positivity
      linarith
    have h1 : 2 * Real.pi / N * f (angle N (γ N) ν) - ∫ θ in (a ν)..(a (ν + 1)), f θ =
        ∫ θ in (a ν)..(a (ν + 1)), (f (angle N (γ N) ν) - f θ) := by
      rw [intervalIntegral.integral_sub intervalIntegrable_const (hint _ _),
        intervalIntegral.integral_const, hstep, smul_eq_mul]
    rw [h1, ← Real.norm_eq_abs]
    refine (intervalIntegral.norm_integral_le_of_norm_le_const (C := ε / 2) ?_).trans ?_
    · intro θ hθ
      rw [Set.uIoc_of_le hle] at hθ
      have hang := angle_mem hγ0 hγ1 ν
      have hang' := angle_mem_cell hγ0 hγ1 ν
      have e1 : a (ν + 1) = 2 * Real.pi * ((ν : ℝ) + 1) / N := by simp only [ha]; push_cast; ring
      have hν : (ν : ℝ) + 1 ≤ N := by exact_mod_cast ν.2
      have hθ' : θ ∈ Set.Icc (0 : ℝ) (2 * Real.pi) := by
        refine ⟨le_trans (by simp only [ha]; positivity) hθ.1.le, hθ.2.trans ?_⟩
        rw [e1, div_le_iff₀ hNpos]
        exact mul_le_mul_of_nonneg_left hν (by positivity)
      have hd : dist (angle N (γ N) ν) θ < δ := by
        rw [Real.dist_eq]
        refine lt_of_le_of_lt ?_ hNδ
        rw [← hstep ν, abs_le]
        rw [← e1] at hang'
        have h4 := hang'.1
        have h5 := hang'.2
        have h6 := hθ.1
        have h7 := hθ.2
        change a ν ≤ _ at h4
        constructor <;> linarith
      have := hfδ _ hang _ hθ' hd
      rw [Real.dist_eq] at this
      exact this.le
    · rw [hstep, abs_of_pos (by positivity)]
  rw [Real.dist_eq]
  have hkey : (1 / (N : ℝ)) * ∑ ν : Fin N, f (angle N (γ N) ν) -
      (1 / (2 * Real.pi)) * ∫ θ in (0 : ℝ)..(2 * Real.pi), f θ =
      (1 / (2 * Real.pi)) * ∑ ν : Fin N, (2 * Real.pi / N * f (angle N (γ N) ν) -
        ∫ θ in (a ν)..(a (ν + 1)), f θ) := by
    rw [hsum, Finset.sum_sub_distrib, ← Finset.mul_sum, mul_sub]
    congr 1
    field_simp
  rw [hkey, abs_mul, abs_of_pos (by positivity : (0 : ℝ) < 1 / (2 * Real.pi))]
  have hbound : |∑ ν : Fin N, (2 * Real.pi / N * f (angle N (γ N) ν) -
        ∫ θ in (a ν)..(a (ν + 1)), f θ)| ≤ ε / 2 * (2 * Real.pi) := by
    refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum fun ν _ => hcell ν).trans ?_)
    rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    apply le_of_eq
    field_simp
  calc 1 / (2 * Real.pi) * |∑ ν : Fin N, (2 * Real.pi / N * f (angle N (γ N) ν) -
        ∫ θ in (a ν)..(a (ν + 1)), f θ)| ≤ 1 / (2 * Real.pi) * (ε / 2 * (2 * Real.pi)) :=
        mul_le_mul_of_nonneg_left hbound (by positivity)
    _ = ε / 2 := by field_simp
    _ < ε := half_lt_self hε

end Wire

end ModRiemannAngle

section ModGenStrip

/-!
# The two strip ensembles

Bounds for the channel weights, and the proof that the generators of the strip at zero field and of
the strip in a field have the covariance, the linearity and the symmetries collected in `Gen`.

The entries of a generator are linear in the noise, so the sum over the coordinates in the
covariance identity is a dot product of coefficient vectors. The vectors `gsD`, `gsZ`, `gsS` belong
to the common mode, to the complex Gaussians `z ξ κ a b` and to their conjugates.
-/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF

namespace Wire

/-! ## Channel weights -/

/-- Explicit bounds for the squared velocity. -/
theorem speedSq_bounds {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) (θ : ℝ) :
    (2 - 2 * h₂) ^ 2 - (|E| + 2 * h₁) ^ 2 ≤ speedSq E h₁ h₂ θ ∧
      speedSq E h₁ h₂ θ ≤ (2 + 2 * h₂) ^ 2 := by
  obtain ⟨_, h1, h2, h3⟩ := h
  have hc := Real.neg_one_le_cos θ
  have hc' := Real.cos_le_one θ
  have hE := abs_nonneg E
  have a : |E - 2 * h₁ * Real.cos θ| ≤ |E| + 2 * h₁ := by
    refine (abs_sub _ _).trans ?_
    rw [abs_mul, abs_of_pos (by linarith : 0 < 2 * h₁)]
    nlinarith [Real.abs_cos_le_one θ]
  have b : (E - 2 * h₁ * Real.cos θ) ^ 2 ≤ (|E| + 2 * h₁) ^ 2 := by
    rw [← sq_abs (E - 2 * h₁ * Real.cos θ)]
    exact pow_le_pow_left₀ (abs_nonneg _) a 2
  unfold speedSq
  constructor
  · nlinarith
  · nlinarith [sq_nonneg (E - 2 * h₁ * Real.cos θ)]

theorem speedSq_lower_pos {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) :
    0 < (2 - 2 * h₂) ^ 2 - (|E| + 2 * h₁) ^ 2 := by
  obtain ⟨_, h1, h2, h3⟩ := h
  have hE := abs_nonneg E
  nlinarith

theorem gs_speedSq_pos {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) (θ : ℝ) :
    0 < speedSq E h₁ h₂ θ := (speedSq_lower_pos h).trans_le (speedSq_bounds h θ).1

theorem wt_pos {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) (θ : ℝ) : 0 < wt E h₁ h₂ θ :=
  one_div_pos.mpr (Real.sqrt_pos.mpr (gs_speedSq_pos h θ))

theorem wt_continuous {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) : Continuous (wt E h₁ h₂) := by
  have h1 : Continuous (speedSq E h₁ h₂) := by unfold speedSq; fun_prop
  exact continuous_const.div h1.sqrt fun θ => (Real.sqrt_pos.mpr (gs_speedSq_pos h θ)).ne'

theorem wt_bounds {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) :
    ∃ w0 w1 : ℝ, 0 < w0 ∧ ∀ θ, w0 ≤ wt E h₁ h₂ θ ∧ wt E h₁ h₂ θ ≤ w1 := by
  have h2 : 0 < h₂ := h.2.2.1
  refine ⟨1 / √((2 + 2 * h₂) ^ 2), 1 / √((2 - 2 * h₂) ^ 2 - (|E| + 2 * h₁) ^ 2),
    one_div_pos.mpr (Real.sqrt_pos.mpr (by positivity)), fun θ => ⟨?_, ?_⟩⟩
  · exact one_div_le_one_div_of_le (Real.sqrt_pos.mpr (gs_speedSq_pos h θ))
      (Real.sqrt_le_sqrt (speedSq_bounds h θ).2)
  · exact one_div_le_one_div_of_le (Real.sqrt_pos.mpr (speedSq_lower_pos h))
      (Real.sqrt_le_sqrt (speedSq_bounds h θ).1)

theorem wt_periodic (E h₁ h₂ : ℝ) : Function.Periodic (wt E h₁ h₂) (2 * Real.pi) := by
  intro θ
  simp [wt, speedSq]

/-! ## Covariance table of the elementary modes -/

variable {N : ℕ}

/-- Coefficients of the common mode in the coordinates of the noise. -/
noncomputable def gsD (N : ℕ) : NoiseIndex N → ℂ :=
  fun k => (((Pi.single k 1 : Noise N) none : ℝ) : ℂ)

/-- Coefficients of `z ξ κ a b` in the coordinates of the noise. -/
noncomputable def gsZ (κ : Fin 3) (a b : Fin N) : NoiseIndex N → ℂ :=
  fun k => z (Pi.single k 1) κ a b

/-- Coefficients of the complex conjugate of `z ξ κ a b` in the coordinates of the noise. -/
noncomputable def gsS (κ : Fin 3) (a b : Fin N) : NoiseIndex N → ℂ :=
  fun k => star (z (Pi.single k 1) κ a b)

theorem gs_sum_single (j : NoiseIndex N) (g : NoiseIndex N → ℂ) :
    ∑ k, (((Pi.single k 1 : Noise N) j : ℝ) : ℂ) * g k = g j := by
  rw [Finset.sum_eq_single j]
  · simp
  · intro k _ hk
    rw [Pi.single_eq_of_ne hk.symm]; simp
  · simp

theorem gsD_dot (g : NoiseIndex N → ℂ) : gsD N ⬝ᵥ g = g none := gs_sum_single none g

theorem gsZ_dot (κ : Fin 3) (a b : Fin N) (g : NoiseIndex N → ℂ) :
    gsZ κ a b ⬝ᵥ g = (g (some (κ, a, b, false)) + g (some (κ, a, b, true)) * Complex.I) /
      (√2 : ℝ) := by
  rw [← gs_sum_single (some (κ, a, b, false)) g, ← gs_sum_single (some (κ, a, b, true)) g,
    Finset.sum_mul, ← Finset.sum_add_distrib, Finset.sum_div]
  refine Finset.sum_congr rfl fun k _ => ?_
  simp only [gsZ, z, of_apply]
  ring

theorem gsS_dot (κ : Fin 3) (a b : Fin N) (g : NoiseIndex N → ℂ) :
    gsS κ a b ⬝ᵥ g = (g (some (κ, a, b, false)) - g (some (κ, a, b, true)) * Complex.I) /
      (√2 : ℝ) := by
  rw [← gs_sum_single (some (κ, a, b, false)) g, ← gs_sum_single (some (κ, a, b, true)) g,
    Finset.sum_mul, ← Finset.sum_sub_distrib, Finset.sum_div]
  refine Finset.sum_congr rfl fun k _ => ?_
  simp only [gsS, z, of_apply, star_div₀, star_add, star_mul', Complex.star_def,
    Complex.conj_ofReal, Complex.conj_I]
  ring

theorem gsZ_none (κ : Fin 3) (a b : Fin N) : gsZ κ a b none = 0 := by
  simp [gsZ, z]

theorem gsS_none (κ : Fin 3) (a b : Fin N) : gsS κ a b none = 0 := by
  simp [gsS, z]

theorem gsD_some (x) : gsD N (some x) = 0 := by
  simp [gsD]

theorem gsD_none : gsD N none = 1 := by
  simp [gsD]

theorem gsZ_false (κ κ' : Fin 3) (a b c d : Fin N) : gsZ κ a b (some (κ', c, d, false)) =
    if κ = κ' ∧ a = c ∧ b = d then 1 / ((√2 : ℝ) : ℂ) else 0 := by
  simp only [gsZ, z, of_apply, Pi.single_apply]
  by_cases h : κ = κ' ∧ a = c ∧ b = d
  · obtain ⟨rfl, rfl, rfl⟩ := h; simp
  · simp [h]

theorem gsZ_true (κ κ' : Fin 3) (a b c d : Fin N) : gsZ κ a b (some (κ', c, d, true)) =
    if κ = κ' ∧ a = c ∧ b = d then Complex.I / ((√2 : ℝ) : ℂ) else 0 := by
  simp only [gsZ, z, of_apply, Pi.single_apply]
  by_cases h : κ = κ' ∧ a = c ∧ b = d
  · obtain ⟨rfl, rfl, rfl⟩ := h; simp
  · simp [h]

theorem gsS_false (κ κ' : Fin 3) (a b c d : Fin N) : gsS κ a b (some (κ', c, d, false)) =
    if κ = κ' ∧ a = c ∧ b = d then 1 / ((√2 : ℝ) : ℂ) else 0 := by
  have h := congrArg star (gsZ_false κ κ' a b c d)
  rw [apply_ite star] at h
  simpa [gsS, gsZ] using h

theorem gsS_true (κ κ' : Fin 3) (a b c d : Fin N) : gsS κ a b (some (κ', c, d, true)) =
    if κ = κ' ∧ a = c ∧ b = d then -Complex.I / ((√2 : ℝ) : ℂ) else 0 := by
  have h := congrArg star (gsZ_true κ κ' a b c d)
  rw [apply_ite star] at h
  simpa [gsS, gsZ] using h

theorem gs_sqrt2 : ((√2 : ℝ) : ℂ) * ((√2 : ℝ) : ℂ) = 2 := by
  rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by norm_num)]; norm_num

theorem gsDD : gsD N ⬝ᵥ gsD N = 1 := by rw [gsD_dot, gsD_none]
theorem gsDZ (κ : Fin 3) (a b : Fin N) : gsD N ⬝ᵥ gsZ κ a b = 0 := by rw [gsD_dot, gsZ_none]
theorem gsDS (κ : Fin 3) (a b : Fin N) : gsD N ⬝ᵥ gsS κ a b = 0 := by rw [gsD_dot, gsS_none]
theorem gsZD (κ : Fin 3) (a b : Fin N) : gsZ κ a b ⬝ᵥ gsD N = 0 := by
  rw [dotProduct_comm, gsDZ]
theorem gsSD (κ : Fin 3) (a b : Fin N) : gsS κ a b ⬝ᵥ gsD N = 0 := by
  rw [dotProduct_comm, gsDS]

theorem gsZZ (κ κ' : Fin 3) (a b c d : Fin N) : gsZ κ a b ⬝ᵥ gsZ κ' c d = 0 := by
  rw [gsZ_dot, gsZ_false, gsZ_true]
  split_ifs
  · rw [div_mul_eq_mul_div, Complex.I_mul_I]; ring
  · simp

theorem gsSS (κ κ' : Fin 3) (a b c d : Fin N) : gsS κ a b ⬝ᵥ gsS κ' c d = 0 := by
  rw [gsS_dot, gsS_false, gsS_true]
  split_ifs
  · rw [div_mul_eq_mul_div, neg_mul, Complex.I_mul_I]; ring
  · simp

theorem gsZS (κ κ' : Fin 3) (a b c d : Fin N) : gsZ κ a b ⬝ᵥ gsS κ' c d =
    if κ' = κ ∧ c = a ∧ d = b then 1 else 0 := by
  rw [gsZ_dot, gsS_false, gsS_true]
  split_ifs
  · rw [div_mul_eq_mul_div, neg_mul, Complex.I_mul_I, neg_neg, ← add_div, div_div, gs_sqrt2]
    norm_num
  · simp

theorem gsSZ (κ κ' : Fin 3) (a b c d : Fin N) : gsS κ a b ⬝ᵥ gsZ κ' c d =
    if κ = κ' ∧ a = c ∧ b = d then 1 else 0 := by
  rw [dotProduct_comm, gsZS]

/-- Coefficients of an entry of `antiHerm (fun _ => s * ξ none) (z ξ κ)`. -/
noncomputable def gsA (κ : Fin 3) (s : ℝ) (m n : Fin N) : NoiseIndex N → ℂ :=
  if m < n then gsZ κ m n else if n < m then -gsS κ n m else ((s : ℂ) * Complex.I) • gsD N

/-- Coefficients of an entry of `symMat 1 (z ξ κ)`. -/
noncomputable def gsQ (κ : Fin 3) (m n : Fin N) : NoiseIndex N → ℂ :=
  if m < n then gsZ κ m n else if n < m then gsZ κ n m else gsZ κ m m

/-- Coefficients of the complex conjugate of an entry of `symMat 1 (z ξ κ)`. -/
noncomputable def gsR (κ : Fin 3) (m n : Fin N) : NoiseIndex N → ℂ :=
  if m < n then gsS κ m n else if n < m then gsS κ n m else gsS κ m m

theorem gsA_apply (κ : Fin 3) (s : ℝ) (m n : Fin N) (k : NoiseIndex N) :
    antiHerm (fun _ => s * (Pi.single k 1 : Noise N) none) (z (Pi.single k 1) κ) m n =
      gsA κ s m n k := by
  simp only [antiHerm, of_apply, gsA]
  split_ifs
  · rfl
  · rfl
  · simp only [Pi.smul_apply, gsD, smul_eq_mul, Complex.ofReal_mul]; ring

theorem gsA_star (κ : Fin 3) (s : ℝ) (m n : Fin N) (k : NoiseIndex N) :
    star (gsA κ s m n k) = -gsA κ s n m k := by
  unfold gsA
  rcases lt_trichotomy m n with h | h | h
  · simp [h, h.not_gt, gsZ, gsS]
  · subst h; simp [gsD]
  · simp [h, h.not_gt, gsZ, gsS]

theorem gsQ_apply (κ : Fin 3) (m n : Fin N) (k : NoiseIndex N) :
    symMat 1 (z (Pi.single k 1) κ) m n = gsQ κ m n k := by
  simp only [symMat, of_apply, gsQ]
  split_ifs
  · rfl
  · rfl
  · simp [gsZ]

theorem gsQ_star (κ : Fin 3) (m n : Fin N) (k : NoiseIndex N) :
    star (gsQ κ m n k) = gsR κ m n k := by
  unfold gsQ gsR
  split_ifs <;> rfl

theorem gs_tri (m n : Fin N) : (m < n ∧ ¬ n < m ∧ m ≠ n ∧ n ≠ m) ∨
    (n < m ∧ ¬ m < n ∧ m ≠ n ∧ n ≠ m) ∨ m = n := by
  rcases lt_trichotomy m n with h | h | h
  · exact Or.inl ⟨h, h.not_gt, h.ne, h.ne'⟩
  · exact Or.inr (Or.inr h)
  · exact Or.inr (Or.inl ⟨h, h.not_gt, h.ne', h.ne⟩)

theorem gsAA (κ κ' : Fin 3) (s s' : ℝ) (m n p q : Fin N) :
    gsA κ s m n ⬝ᵥ gsA κ' s' p q =
      -(if κ = κ' ∧ m = q ∧ n = p ∧ m ≠ n then 1 else 0)
        - (if m = n ∧ p = q then (s : ℂ) * s' else 0) := by
  have hI : ∀ x y : ℂ, x * Complex.I * (y * Complex.I) = -(x * y) := fun x y => by
    linear_combination x * y * Complex.I_mul_I
  unfold gsA
  rcases gs_tri m n with ⟨h1, h2, h3, h4⟩ | ⟨h1, h2, h3, h4⟩ | rfl <;>
  rcases gs_tri p q with ⟨h5, h6, h7, h8⟩ | ⟨h5, h6, h7, h8⟩ | rfl <;>
  simp [*, gsDD, gsDZ, gsDS, gsZD, gsSD, gsZZ, gsSS, gsZS, gsSZ] <;> grind

theorem gsAQ (κ κ' : Fin 3) (h : κ ≠ κ') (s : ℝ) (m n p q : Fin N) :
    gsA κ s m n ⬝ᵥ gsQ κ' p q = 0 := by
  unfold gsA gsQ
  split_ifs <;> simp [h, gsDZ, gsZZ, gsSZ]

theorem gsAR (κ κ' : Fin 3) (h : κ ≠ κ') (s : ℝ) (m n p q : Fin N) :
    gsA κ s m n ⬝ᵥ gsR κ' p q = 0 := by
  unfold gsA gsR
  split_ifs <;> simp [h.symm, gsDS, gsZS, gsSS]

theorem gsAZ (κ κ' : Fin 3) (h : κ ≠ κ') (s : ℝ) (m n p q : Fin N) :
    gsA κ s m n ⬝ᵥ gsZ κ' p q = 0 := by
  unfold gsA
  split_ifs <;> simp [h, gsDZ, gsZZ, gsSZ]

theorem gsAS (κ κ' : Fin 3) (h : κ ≠ κ') (s : ℝ) (m n p q : Fin N) :
    gsA κ s m n ⬝ᵥ gsS κ' p q = 0 := by
  unfold gsA
  split_ifs <;> simp [h.symm, gsDS, gsZS, gsSS]

theorem gsQQ (κ κ' : Fin 3) (m n p q : Fin N) : gsQ κ m n ⬝ᵥ gsQ κ' p q = 0 := by
  unfold gsQ
  split_ifs <;> simp [gsZZ]

theorem gsRR (κ κ' : Fin 3) (m n p q : Fin N) : gsR κ m n ⬝ᵥ gsR κ' p q = 0 := by
  unfold gsR
  split_ifs <;> simp [gsSS]

theorem gsQR (κ : Fin 3) (m n p q : Fin N) : gsQ κ m n ⬝ᵥ gsR κ p q =
    (if m = p ∧ n = q then 1 else 0) + (if m = q ∧ n = p ∧ m ≠ n then 1 else 0) := by
  unfold gsQ gsR
  rcases gs_tri m n with ⟨h1, h2, h3, h4⟩ | ⟨h1, h2, h3, h4⟩ | rfl <;>
  rcases gs_tri p q with ⟨h5, h6, h7, h8⟩ | ⟨h5, h6, h7, h8⟩ | rfl <;>
  simp [*, gsZS] <;> grind

/-- Coefficients of the entries of the orthogonal strip generator with unit weights. -/
noncomputable def gsYO : Chan N → Chan N → NoiseIndex N → ℂ
  | Sum.inl m, Sum.inl n => gsA 0 1 m n
  | Sum.inl m, Sum.inr n => gsQ 1 m n
  | Sum.inr m, Sum.inl n => gsR 1 n m
  | Sum.inr m, Sum.inr n => -gsA 0 1 n m

/-- Coefficients of the entries of the unitary strip generator with unit weights. -/
noncomputable def gsYU : Chan N → Chan N → NoiseIndex N → ℂ
  | Sum.inl m, Sum.inl n => gsA 0 1 m n
  | Sum.inl m, Sum.inr n => gsZ 1 m n
  | Sum.inr m, Sum.inl n => gsS 1 n m
  | Sum.inr m, Sum.inr n => gsA 2 (-1) m n

theorem gs_ww_one (i : Chan N) : ww (fun _ : Fin N => (1 : ℝ)) i = 1 := by
  rcases i with i | i <;> rfl

theorem gsYO_cov (i j p q : Chan N) :
    gsYO i j ⬝ᵥ gsYO p q = ((covF 1 (fun _ => 1) i j p q : ℝ) : ℂ) := by
  have h01 : (0 : Fin 3) ≠ 1 := by decide
  rcases i with m | m <;> rcases j with n | n <;> rcases p with p | p <;> rcases q with q | q <;>
  simp only [gsYO, covF, gs_ww_one, eps, Sum.elim_inl, Sum.elim_inr, Sum.inl.injEq, Sum.inr.injEq,
    Sum.swap_inl, Sum.swap_inr, reduceCtorEq, dotProduct_neg, neg_dotProduct, gsAA,
    gsAQ _ _ h01, gsAR _ _ h01, gsQQ, gsRR, gsQR, dotProduct_comm (gsQ _ _ _) (gsA _ _ _ _),
    dotProduct_comm (gsR _ _ _) (gsA _ _ _ _), dotProduct_comm (gsR _ _ _) (gsQ _ _ _)]
  all_goals simp only [and_false, false_and, true_and, ite_false, ne_eq, reduceCtorEq,
    not_false_eq_true, and_true, Sum.inl.injEq, Sum.inr.injEq]
  all_goals try split_ifs
  all_goals first | (norm_num; done) | (exfalso; grind)

theorem gsYU_cov (i j p q : Chan N) :
    gsYU i j ⬝ᵥ gsYU p q = ((covF 0 (fun _ => 1) i j p q : ℝ) : ℂ) := by
  have h01 : (0 : Fin 3) ≠ 1 := by decide
  have h21 : (2 : Fin 3) ≠ 1 := by decide
  rcases i with m | m <;> rcases j with n | n <;> rcases p with p | p <;> rcases q with q | q <;>
  simp only [gsYU, covF, gs_ww_one, eps, Sum.elim_inl, Sum.elim_inr, Sum.inl.injEq, Sum.inr.injEq,
    Sum.swap_inl, Sum.swap_inr, reduceCtorEq, gsAA, gsAZ _ _ h01, gsAS _ _ h01, gsAZ _ _ h21,
    gsAS _ _ h21, gsZZ, gsSS, gsZS, dotProduct_comm (gsZ _ _ _) (gsA _ _ _ _),
    dotProduct_comm (gsS _ _ _) (gsA _ _ _ _), dotProduct_comm (gsS _ _ _) (gsZ _ _ _)]
  all_goals simp only [and_false, false_and, true_and, ite_false, ne_eq, reduceCtorEq,
    not_false_eq_true, and_true, Sum.inl.injEq, Sum.inr.injEq]
  all_goals try split_ifs
  all_goals first | (norm_num; done) | (exfalso; grind)

/-! ## Restoring the weights -/

theorem gs_ww_swap (w : Fin N → ℝ) (i : Chan N) : ww w i.swap = ww w i := by
  rcases i with i | i <;> rfl

theorem gs_ww_nonneg {w : Fin N → ℝ} (hw : ∀ ν, 0 ≤ w ν) (i : Chan N) : 0 ≤ ww w i := by
  rcases i with i | i <;> exact hw i

/-- The weights factor out of the covariance. -/
theorem covF_scale (r : ℝ) {w : Fin N → ℝ} (hw : ∀ ν, 0 ≤ w ν) (i j p q : Chan N) :
    covF r w i j p q = √(ww w i) * √(ww w j) * (√(ww w p) * √(ww w q)) *
      covF r (fun _ => 1) i j p q := by
  have h := fun i : Chan N => Real.mul_self_sqrt (gs_ww_nonneg hw i)
  have e1 : (if i = q ∧ j = p ∧ i ≠ j then -(eps i * eps j * ww w i * ww w j) else 0) =
      √(ww w i) * √(ww w j) * (√(ww w p) * √(ww w q)) *
        (if i = q ∧ j = p ∧ i ≠ j then -(eps i * eps j * ww (fun _ : Fin N => (1 : ℝ)) i *
          ww (fun _ : Fin N => (1 : ℝ)) j) else 0) := by
    split_ifs with hc
    · obtain ⟨rfl, rfl, -⟩ := hc
      rw [gs_ww_one, gs_ww_one]
      linear_combination eps i * eps j * (√(ww w j) * √(ww w j)) * h i +
        eps i * eps j * ww w i * h j
    · rw [mul_zero]
  have e2 : (if i = j ∧ p = q then eps i * eps p * ww w i * ww w p else 0) =
      √(ww w i) * √(ww w j) * (√(ww w p) * √(ww w q)) *
        (if i = j ∧ p = q then eps i * eps p * ww (fun _ : Fin N => (1 : ℝ)) i *
          ww (fun _ : Fin N => (1 : ℝ)) p else 0) := by
    split_ifs with hc
    · obtain ⟨rfl, rfl⟩ := hc
      rw [gs_ww_one, gs_ww_one]
      linear_combination -eps i * eps p * (√(ww w p) * √(ww w p)) * h i -
        eps i * eps p * ww w i * h p
    · rw [mul_zero]
  have e3 : (if p = i.swap ∧ q = j.swap ∧ i ≠ j ∧ j ≠ i.swap then ww w i * ww w j else 0) =
      √(ww w i) * √(ww w j) * (√(ww w p) * √(ww w q)) *
        (if p = i.swap ∧ q = j.swap ∧ i ≠ j ∧ j ≠ i.swap then ww (fun _ : Fin N => (1 : ℝ)) i *
          ww (fun _ : Fin N => (1 : ℝ)) j else 0) := by
    split_ifs with hc
    · obtain ⟨rfl, rfl, -⟩ := hc
      rw [gs_ww_one, gs_ww_one, gs_ww_swap, gs_ww_swap]
      linear_combination -(√(ww w j) * √(ww w j)) * h i - ww w i * h j
    · rw [mul_zero]
  unfold covF
  rw [e1, e2, e3]
  ring

/-- Reduction of the covariance identity to unit weights. -/
theorem gs_cov_of_unit (r : ℝ) {w : Fin N → ℝ} (hw : ∀ ν, 0 ≤ w ν)
    {X : Noise N → TransferMatrix N} (Y : Chan N → Chan N → NoiseIndex N → ℂ)
    (hX : ∀ i j k, X (Pi.single k 1) i j =
      ((1 / √(N : ℝ) * (√(ww w i) * √(ww w j)) : ℝ) : ℂ) * Y i j k)
    (hY : ∀ i j p q, Y i j ⬝ᵥ Y p q = ((covF r (fun _ => 1) i j p q : ℝ) : ℂ)) (i j p q : Chan N) :
    ∑ k : NoiseIndex N, X (Pi.single k 1) i j * X (Pi.single k 1) p q
      = ((covF r w i j p q / N : ℝ) : ℂ) := by
  have h1 : ∑ k : NoiseIndex N, X (Pi.single k 1) i j * X (Pi.single k 1) p q =
      ((1 / √(N : ℝ) * (√(ww w i) * √(ww w j)) : ℝ) : ℂ) *
        ((1 / √(N : ℝ) * (√(ww w p) * √(ww w q)) : ℝ) : ℂ) * (Y i j ⬝ᵥ Y p q) := by
    rw [dotProduct, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [hX, hX]; ring
  have h2 : 1 / √(N : ℝ) * (1 / √(N : ℝ)) = 1 / N := by
    rw [div_mul_div_comm, one_mul, Real.mul_self_sqrt (Nat.cast_nonneg N)]
  rw [h1, hY, ← Complex.ofReal_mul, ← Complex.ofReal_mul, covF_scale r hw]
  congr 1
  calc _ = 1 / √(N : ℝ) * (1 / √(N : ℝ)) * (√(ww w i) * √(ww w j) * (√(ww w p) * √(ww w q)) *
        covF r (fun _ => 1) i j p q) := by ring
    _ = _ := by rw [h2]; ring

/-- The standard deviations factorise. -/
theorem stripDev_eq (E h₁ h₂ γ : ℝ) (N : ℕ) (μ ν : Fin N) :
    stripDev E h₁ h₂ γ N μ ν =
      1 / √(N : ℝ) * (√(wt E h₁ h₂ (angle N γ μ)) * √(wt E h₁ h₂ (angle N γ ν))) := by
  unfold stripDev wt
  rw [Real.sqrt_mul (by positivity), Real.sqrt_mul (by positivity), Real.sqrt_div zero_le_one,
    Real.sqrt_div zero_le_one, Real.sqrt_one, div_mul_div_comm, div_mul_div_comm, mul_assoc]
  simp

/-! ## Entries of the generators and linearity -/

theorem gsA_apply_one (κ : Fin 3) (m n : Fin N) (k : NoiseIndex N) :
    antiHerm (fun _ => (Pi.single k 1 : Noise N) none) (z (Pi.single k 1) κ) m n =
      gsA κ 1 m n k := by
  simpa only [one_mul] using gsA_apply κ 1 m n k

theorem gsA_apply_neg (κ : Fin 3) (m n : Fin N) (k : NoiseIndex N) :
    antiHerm (fun _ => -(Pi.single k 1 : Noise N) none) (z (Pi.single k 1) κ) m n =
      gsA κ (-1) m n k := by
  simpa only [neg_mul, one_mul] using gsA_apply κ (-1) m n k

theorem gs_orthogonal_entry (E h₁ h₂ : ℝ) (N : ℕ) (i j : Chan N) (k : NoiseIndex N) :
    stripOrthogonal E h₁ h₂ N (Pi.single k 1) i j =
      ((1 / √(N : ℝ) * (√(ww (fun ν => wt E h₁ h₂ (angle N 0 ν)) i) *
        √(ww (fun ν => wt E h₁ h₂ (angle N 0 ν)) j)) : ℝ) : ℂ) * gsYO i j k := by
  rcases i with m | m <;> rcases j with n | n
  · change ((stripDev E h₁ h₂ 0 N m n : ℝ) : ℂ) *
      antiHerm (fun _ => (Pi.single k 1 : Noise N) none) (z (Pi.single k 1) 0) m n = _
    rw [gsA_apply_one, stripDev_eq]; rfl
  · change ((stripDev E h₁ h₂ 0 N m n : ℝ) : ℂ) * symMat 1 (z (Pi.single k 1) 1) m n = _
    rw [gsQ_apply, stripDev_eq]; rfl
  · change star (((stripDev E h₁ h₂ 0 N n m : ℝ) : ℂ) * symMat 1 (z (Pi.single k 1) 1) n m) = _
    rw [gsQ_apply, stripDev_eq, star_mul', gsQ_star, Complex.star_def, Complex.conj_ofReal,
      mul_comm (√(wt E h₁ h₂ (angle N 0 n)))]
    rfl
  · change star (((stripDev E h₁ h₂ 0 N m n : ℝ) : ℂ) *
      antiHerm (fun _ => (Pi.single k 1 : Noise N) none) (z (Pi.single k 1) 0) m n) = _
    rw [gsA_apply_one, stripDev_eq, star_mul', gsA_star, Complex.star_def, Complex.conj_ofReal]
    rfl

theorem gs_unitary_entry (E h₁ h₂ : ℝ) (N : ℕ) (i j : Chan N) (k : NoiseIndex N) :
    stripUnitary E h₁ h₂ N (Pi.single k 1) i j =
      ((1 / √(N : ℝ) * (√(ww (fun ν => wt E h₁ h₂ (angle N (Real.pi / (2 * N)) ν)) i) *
        √(ww (fun ν => wt E h₁ h₂ (angle N (Real.pi / (2 * N)) ν)) j)) : ℝ) : ℂ) *
          gsYU i j k := by
  rcases i with m | m <;> rcases j with n | n
  · change ((stripDev E h₁ h₂ (Real.pi / (2 * N)) N m n : ℝ) : ℂ) *
      antiHerm (fun _ => (Pi.single k 1 : Noise N) none) (z (Pi.single k 1) 0) m n = _
    rw [gsA_apply_one, stripDev_eq]; rfl
  · change ((stripDev E h₁ h₂ (Real.pi / (2 * N)) N m n : ℝ) : ℂ) * z (Pi.single k 1) 1 m n = _
    rw [stripDev_eq]; rfl
  · change star (((stripDev E h₁ h₂ (Real.pi / (2 * N)) N n m : ℝ) : ℂ) *
      z (Pi.single k 1) 1 n m) = _
    rw [stripDev_eq, star_mul', Complex.star_def, Complex.conj_ofReal,
      mul_comm (√(wt E h₁ h₂ (angle N (Real.pi / (2 * N)) n)))]
    rfl
  · change ((stripDev E h₁ h₂ (Real.pi / (2 * N)) N m n : ℝ) : ℂ) *
      antiHerm (fun _ => -(Pi.single k 1 : Noise N) none) (z (Pi.single k 1) 2) m n = _
    rw [gsA_apply_neg, stripDev_eq]; rfl

/-! Linearity in the noise. -/

theorem gs_z_add (ξ η : Noise N) (κ : Fin 3) : z (ξ + η) κ = z ξ κ + z η κ := by
  ext i j
  simp only [z, of_apply, Pi.add_apply, Matrix.add_apply, Complex.ofReal_add]
  ring

theorem gs_z_smul (c : ℝ) (ξ : Noise N) (κ : Fin 3) : z (c • ξ) κ = c • z ξ κ := by
  ext i j
  simp only [z, of_apply, Pi.smul_apply, Matrix.smul_apply, smul_eq_mul, Complex.ofReal_mul,
    Complex.real_smul]
  ring

theorem gs_antiHerm_add (d d' : Fin N → ℝ) (u u' : Matrix (Fin N) (Fin N) ℂ) :
    antiHerm (d + d') (u + u') = antiHerm d u + antiHerm d' u' := by
  ext i j
  simp only [antiHerm, of_apply, Pi.add_apply, Matrix.add_apply, Complex.ofReal_add, star_add]
  split_ifs <;> ring

theorem gs_antiHerm_smul (c : ℝ) (d : Fin N → ℝ) (u : Matrix (Fin N) (Fin N) ℂ) :
    antiHerm (c • d) (c • u) = c • antiHerm d u := by
  ext i j
  simp only [antiHerm, of_apply, Pi.smul_apply, Matrix.smul_apply, smul_eq_mul, Complex.ofReal_mul,
    Complex.real_smul, star_mul', Complex.star_def, Complex.conj_ofReal]
  split_ifs <;> ring

theorem gs_symMat_add (c : ℝ) (u u' : Matrix (Fin N) (Fin N) ℂ) :
    symMat c (u + u') = symMat c u + symMat c u' := by
  ext i j
  simp only [symMat, of_apply, Matrix.add_apply]
  split_ifs <;> ring

theorem gs_symMat_smul (c : ℝ) (r : ℝ) (u : Matrix (Fin N) (Fin N) ℂ) :
    symMat c (r • u) = r • symMat c u := by
  ext i j
  simp only [symMat, of_apply, Matrix.smul_apply, Complex.real_smul]
  split_ifs <;> ring

theorem gs_weigh_add (σ : Fin N → Fin N → ℝ) (u u' : Matrix (Fin N) (Fin N) ℂ) :
    weigh σ (u + u') = weigh σ u + weigh σ u' := by
  ext i j
  simp only [weigh, of_apply, Matrix.add_apply]
  ring

theorem gs_weigh_smul (σ : Fin N → Fin N → ℝ) (r : ℝ) (u : Matrix (Fin N) (Fin N) ℂ) :
    weigh σ (r • u) = r • weigh σ u := by
  ext i j
  simp only [weigh, of_apply, Matrix.smul_apply, Complex.real_smul]
  ring

theorem gs_generator_add (a b c a' b' c' : Matrix (Fin N) (Fin N) ℂ) :
    generator (a + a') (b + b') (c + c') = generator a b c + generator a' b' c' := by
  simp only [generator, conjTranspose_add, fromBlocks_add]

theorem gs_generator_smul (r : ℝ) (a b c : Matrix (Fin N) (Fin N) ℂ) :
    generator (r • a) (r • b) (r • c) = r • generator a b c := by
  simp only [generator, conjTranspose_smul, star_trivial, fromBlocks_smul]

theorem gs_mapStar_add (a a' : Matrix (Fin N) (Fin N) ℂ) :
    (a + a').map (star : ℂ → ℂ) = a.map star + a'.map star := by
  ext i j; simp

theorem gs_mapStar_smul (r : ℝ) (a : Matrix (Fin N) (Fin N) ℂ) :
    (r • a).map (star : ℂ → ℂ) = r • a.map star := by
  ext i j; simp

theorem stripOrthogonal_isLinearMap (E h₁ h₂ : ℝ) (N : ℕ) :
    IsLinearMap ℝ (stripOrthogonal E h₁ h₂ N) where
  map_add ξ η := by
    have hd : (fun _ : Fin N => (ξ + η) none) = (fun _ => ξ none) + fun _ => η none := rfl
    simp only [stripOrthogonal]
    rw [hd, gs_z_add, gs_z_add, gs_antiHerm_add, gs_symMat_add, gs_weigh_add, gs_weigh_add,
      gs_mapStar_add, gs_generator_add]
  map_smul r ξ := by
    have hd : (fun _ : Fin N => (r • ξ) none) = r • fun _ => ξ none := rfl
    simp only [stripOrthogonal]
    rw [hd, gs_z_smul, gs_z_smul, gs_antiHerm_smul, gs_symMat_smul, gs_weigh_smul, gs_weigh_smul,
      gs_mapStar_smul, gs_generator_smul]

theorem stripUnitary_isLinearMap (E h₁ h₂ : ℝ) (N : ℕ) :
    IsLinearMap ℝ (stripUnitary E h₁ h₂ N) where
  map_add ξ η := by
    have hd : (fun _ : Fin N => (ξ + η) none) = (fun _ => ξ none) + fun _ => η none := rfl
    have hd' : (fun _ : Fin N => -(ξ + η) none) = (fun _ => -ξ none) + fun _ => -η none := by
      funext _; exact neg_add _ _
    simp only [stripUnitary]
    rw [hd, hd', gs_z_add, gs_z_add, gs_z_add, gs_antiHerm_add, gs_antiHerm_add, gs_weigh_add,
      gs_weigh_add, gs_weigh_add, gs_generator_add]
  map_smul r ξ := by
    have hd : (fun _ : Fin N => (r • ξ) none) = r • fun _ => ξ none := rfl
    have hd' : (fun _ : Fin N => -(r • ξ) none) = r • fun _ => -ξ none := by
      funext _; exact (mul_neg _ _).symm
    simp only [stripUnitary]
    rw [hd, hd', gs_z_smul, gs_z_smul, gs_z_smul, gs_antiHerm_smul, gs_antiHerm_smul, gs_weigh_smul,
      gs_weigh_smul, gs_weigh_smul, gs_generator_smul]

/-! ## Symmetries, and the two ensembles -/

/-! Conservation of flux. -/

theorem gs_generator_conserving {a b a' : Matrix (Fin N) (Fin N) ℂ} (ha : aᴴ = -a)
    (ha' : a'ᴴ = -a') : Conserving (generator a b a') := by
  unfold Conserving generator fluxForm
  rw [fromBlocks_conjTranspose, fromBlocks_multiply, fromBlocks_multiply, fromBlocks_add, ha, ha',
    ← fromBlocks_zero]
  congr 1 <;> simp

theorem gs_weigh_antiHerm (σ : Fin N → Fin N → ℝ) (hσ : ∀ i j, σ i j = σ j i)
    (d : Fin N → ℝ) (u : Matrix (Fin N) (Fin N) ℂ) :
    (weigh σ (antiHerm d u))ᴴ = -weigh σ (antiHerm d u) := by
  ext i j
  rcases lt_trichotomy i j with h | h | h
  · simp [weigh, antiHerm, conjTranspose_apply, h, h.not_gt, hσ j i]
  · subst h; simp [weigh, antiHerm, conjTranspose_apply]
  · simp [weigh, antiHerm, conjTranspose_apply, h, h.not_gt, hσ j i]

theorem gs_map_star_antiHerm {a : Matrix (Fin N) (Fin N) ℂ} (h : aᴴ = -a) :
    (a.map star)ᴴ = -(a.map star) := by
  ext i j
  have := congrArg star (congrFun (congrFun h i) j)
  simpa [conjTranspose_apply] using this

theorem gs_stripDev_symm (E h₁ h₂ γ : ℝ) (N : ℕ) (i j : Fin N) :
    stripDev E h₁ h₂ γ N i j = stripDev E h₁ h₂ γ N j i := by
  unfold stripDev; congr 2; ring

theorem gs_stripOrthogonal_conserving (E h₁ h₂ : ℝ) (N : ℕ) (ξ : Noise N) :
    Conserving (stripOrthogonal E h₁ h₂ N ξ) :=
  gs_generator_conserving (gs_weigh_antiHerm _ (gs_stripDev_symm _ _ _ _ _) _ _)
    (gs_map_star_antiHerm (gs_weigh_antiHerm _ (gs_stripDev_symm _ _ _ _ _) _ _))

theorem gs_stripUnitary_conserving (E h₁ h₂ : ℝ) (N : ℕ) (ξ : Noise N) :
    Conserving (stripUnitary E h₁ h₂ N ξ) :=
  gs_generator_conserving (gs_weigh_antiHerm _ (gs_stripDev_symm _ _ _ _ _) _ _)
    (gs_weigh_antiHerm _ (gs_stripDev_symm _ _ _ _ _) _ _)

/-! Flip of the backscattering block. -/

/-- The sign with which a coordinate of the noise enters the flipped noise. -/
def gsSign : NoiseIndex N → ℝ
  | none => 1
  | some (κ, _) => if κ = 1 then -1 else 1

/-- Reversal of the sign of the coordinates of the backscattering block. -/
def gsFlip (ξ : Noise N) : Noise N := fun k => gsSign k * ξ k

theorem gsSign_sq (k : NoiseIndex N) : gsSign k = 1 ∨ gsSign k = -1 := by
  rcases k with _ | ⟨κ, x⟩
  · exact Or.inl rfl
  · by_cases h : κ = 1 <;> simp [gsSign, h]

theorem gsFlip_measurePreserving (N : ℕ) :
    MeasurePreserving (gsFlip : Noise N → Noise N) (noiseLaw N) (noiseLaw N) := by
  refine measurePreserving_pi (fun _ : NoiseIndex N => gaussianReal 0 1)
    (fun _ : NoiseIndex N => gaussianReal 0 1) (f := fun k x => gsSign k * x) fun k => ?_
  refine ⟨by fun_prop, ?_⟩
  rcases gsSign_sq k with h | h
  · rw [h]; simp
  · rw [h]; simpa using gaussianReal_map_neg (μ := 0) (v := 1)

theorem gsFlip_none (ξ : Noise N) : gsFlip ξ none = ξ none := by simp [gsFlip, gsSign]

theorem gsFlip_z_zero (ξ : Noise N) : z (gsFlip ξ) 0 = z ξ 0 := by
  ext i j; simp [z, gsFlip, gsSign]

theorem gsFlip_z_two (ξ : Noise N) : z (gsFlip ξ) 2 = z ξ 2 := by
  ext i j; simp [z, gsFlip, gsSign]

theorem gsFlip_z_one (ξ : Noise N) : z (gsFlip ξ) 1 = -z ξ 1 := by
  ext i j
  simp only [z, gsFlip, gsSign, of_apply, Matrix.neg_apply, ite_true, neg_mul, one_mul,
    Complex.ofReal_neg]
  ring

theorem gs_symMat_neg (c : ℝ) (u : Matrix (Fin N) (Fin N) ℂ) : symMat c (-u) = -symMat c u := by
  simpa using gs_symMat_smul c (-1) u

theorem gs_weigh_neg (σ : Fin N → Fin N → ℝ) (u : Matrix (Fin N) (Fin N) ℂ) :
    weigh σ (-u) = -weigh σ u := by
  simpa using gs_weigh_smul σ (-1) u

theorem gs_generator_flux (a b a' : Matrix (Fin N) (Fin N) ℂ) :
    generator a (-b) a' = fluxForm N * generator a b a' * fluxForm N := by
  unfold generator fluxForm
  rw [fromBlocks_multiply, fromBlocks_multiply]
  simp

theorem gs_stripOrthogonal_flip (E h₁ h₂ : ℝ) (N : ℕ) (ξ : Noise N) :
    stripOrthogonal E h₁ h₂ N (gsFlip ξ) =
      fluxForm N * stripOrthogonal E h₁ h₂ N ξ * fluxForm N := by
  simp only [stripOrthogonal]
  rw [gsFlip_none, gsFlip_z_zero, gsFlip_z_one, gs_symMat_neg, gs_weigh_neg, gs_generator_flux]

theorem gs_stripUnitary_flip (E h₁ h₂ : ℝ) (N : ℕ) (ξ : Noise N) :
    stripUnitary E h₁ h₂ N (gsFlip ξ) =
      fluxForm N * stripUnitary E h₁ h₂ N ξ * fluxForm N := by
  simp only [stripUnitary]
  rw [gsFlip_none, gsFlip_z_zero, gsFlip_z_one, gsFlip_z_two, gs_weigh_neg, gs_generator_flux]

/-! Time reversal. -/

theorem gs_weigh_symMat_transpose (σ : Fin N → Fin N → ℝ) (hσ : ∀ i j, σ i j = σ j i) (c : ℝ)
    (u : Matrix (Fin N) (Fin N) ℂ) : (weigh σ (symMat c u))ᵀ = weigh σ (symMat c u) := by
  ext i j
  rcases lt_trichotomy i j with h | h | h
  · simp [weigh, symMat, transpose_apply, h, h.not_gt, hσ j i]
  · subst h; rfl
  · simp [weigh, symMat, transpose_apply, h, h.not_gt, hσ j i]

theorem gs_generator_swap (a b : Matrix (Fin N) (Fin N) ℂ) (hb : bᵀ = b) :
    swapM N * generator a b (a.map star) * swapM N = (generator a b (a.map star)).map star := by
  have h1 : bᴴ = b.map star := by rw [conjTranspose, hb]
  have h2 : ∀ c : Matrix (Fin N) (Fin N) ℂ, (c.map (star : ℂ → ℂ)).map (star : ℂ → ℂ) = c := by
    intro c; ext i j; simp
  unfold generator swapM
  rw [fromBlocks_multiply, fromBlocks_multiply, fromBlocks_map, h1, h2, h2]
  simp only [Matrix.zero_mul, Matrix.mul_zero, Matrix.one_mul, Matrix.mul_one, zero_add, add_zero]

theorem gs_stripOrthogonal_swap (E h₁ h₂ : ℝ) (N : ℕ) (ξ : Noise N) :
    swapM N * stripOrthogonal E h₁ h₂ N ξ * swapM N = (stripOrthogonal E h₁ h₂ N ξ).map star :=
  gs_generator_swap _ _ (gs_weigh_symMat_transpose _ (gs_stripDev_symm _ _ _ _ _) _ _)

/-! The two ensembles. -/

/-- The zero-field strip satisfies the hypotheses of the general theory with `r = 1`. No condition
on `N` is needed: for `N = 0` there are no channels. -/
theorem gen_stripOrthogonal {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) (N : ℕ) :
    Gen N 1 (fun ν => wt E h₁ h₂ (angle N 0 ν)) (stripOrthogonal E h₁ h₂ N) where
  lin := ⟨(stripOrthogonal_isLinearMap E h₁ h₂ N).mk' _, fun _ => rfl⟩
  cons := gs_stripOrthogonal_conserving E h₁ h₂ N
  cov := gs_cov_of_unit 1 (fun _ => (wt_pos h _).le) gsYO (gs_orthogonal_entry E h₁ h₂ N) gsYO_cov
  flip := ⟨gsFlip, gsFlip_measurePreserving N, gs_stripOrthogonal_flip E h₁ h₂ N⟩
  tr := fun _ => gs_stripOrthogonal_swap E h₁ h₂ N
  r01 := Or.inr rfl

/-- The strip in a field satisfies the hypotheses of the general theory with `r = 0`. No condition
on `N` is needed: for `N = 0` there are no channels. -/
theorem gen_stripUnitary {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) (N : ℕ) :
    Gen N 0 (fun ν => wt E h₁ h₂ (angle N (Real.pi / (2 * N)) ν)) (stripUnitary E h₁ h₂ N) where
  lin := ⟨(stripUnitary_isLinearMap E h₁ h₂ N).mk' _, fun _ => rfl⟩
  cons := gs_stripUnitary_conserving E h₁ h₂ N
  cov := gs_cov_of_unit 0 (fun _ => (wt_pos h _).le) gsYU (gs_unitary_entry E h₁ h₂ N) gsYU_cov
  flip := ⟨gsFlip, gsFlip_measurePreserving N, gs_stripUnitary_flip E h₁ h₂ N⟩
  tr := fun h => absurd rfl h
  r01 := Or.inl rfl

end Wire

end ModGenStrip

section ModScale

/-! Rescaling of the weights and the variance of the conductance in terms of words. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF
open scoped Matrix.Norms.L2Operator

namespace Wire

variable {N : ℕ}

theorem covF_smul (r c : ℝ) (w : Fin N → ℝ) (i j p q : Chan N) :
    covF r (fun i => c * w i) i j p q = c ^ 2 * covF r w i j p q := by
  have hw : ∀ k : Chan N, ww (fun i => c * w i) k = c * ww w k := by
    rintro (k | k) <;> rfl
  unfold covF
  simp only [hw]
  split_ifs <;> ring

theorem Gen.smul {r : ℝ} {w : Fin N → ℝ} {X : Noise N → TransferMatrix N} (h : Gen N r w X)
    (c : ℝ) : Gen N r (fun i => c * w i) (fun ξ => c • X ξ) where
  lin := by
    obtain ⟨L, hL⟩ := h.lin
    exact ⟨c • L, fun ξ => by simp [hL]⟩
  cons ξ := (h.cons ξ).smul c
  cov i j p q := by
    have := h.cov i j p q
    rw [covF_smul]
    simp only [Matrix.smul_apply, Complex.real_smul]
    calc ∑ k, (c : ℂ) * X (Pi.single k 1) i j * ((c : ℂ) * X (Pi.single k 1) p q)
        = (c : ℂ) ^ 2 * ∑ k, X (Pi.single k 1) i j * X (Pi.single k 1) p q := by
          rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun k _ => by ring
      _ = _ := by rw [this]; push_cast; ring
  flip := by
    obtain ⟨σ, hσ, hX⟩ := h.flip
    exact ⟨σ, hσ, fun ξ => by simp [hX]⟩
  tr hr ξ := by
    have := h.tr hr ξ
    rw [Matrix.mul_smul, Matrix.smul_mul, this]
    ext i j; simp
  r01 := h.r01

theorem wire_smul (X : Noise N → TransferMatrix N) (c τ : ℝ) :
    ∀ (n : ℕ) (ω : Fin n → Noise N), wire (fun ξ => c • X ξ) τ n ω = wire X (τ * c) n ω
  | 0, _ => rfl
  | n + 1, ω => by simp only [wire, wire_smul X c τ n, smul_smul]

/-- Word for `Tr Q²`. -/
def lQQ (N : ℕ) : List (Option (Chan N → ℂ)) := [none, none]

theorem Nz_lQQ (N : ℕ) : Nz (lQQ N) := (Nz.nil.cons_none).cons_none

theorem conductance_word {M : TransferMatrix N} (h : PseudoUnitary M) :
    conductance M = N - (1 / 2) * (tw (Qm M) (lQQ N)).re := by
  rw [conductance_eq h]; simp [tw, lQQ]

/-- Variance of a real observable of the wire. -/
theorem variance_EV {X : Noise N → TransferMatrix N} (hX : Slab X) {F : TransferMatrix N → ℝ}
    {c : ℝ} (hF : Bd F c) (τ : ℝ) (n : ℕ) :
    Var[fun ω => F (wire X τ n ω); wlaw N n]
      = EV X τ n (fun M => (F M - EV X τ n F) ^ 2) := by
  rw [variance_eq_integral (hF.integrable hX τ n).aemeasurable]
  rfl

/-- The variance of the conductance after rescaling of the weights by `c > 0`. -/
theorem condVar_eq {r : ℝ} {w : Fin N → ℝ} (E : Ensemble) (h : Gen N r w (E N)) {c : ℝ}
    (hc : 0 < c) {s : ℝ} (n : ℕ) :
    conductanceVariance E s N n = (1 / 4) * EV (fun ξ => c • E N ξ) √((s / c ^ 2) / n) n
      (fun M => ((tw (Qm M) (lQQ N)).re
        - EV (fun ξ => c • E N ξ) √((s / c ^ 2) / n) n (fun M => (tw (Qm M) (lQQ N)).re)) ^ 2) := by
  have hX := (h.smul c).slab
  have hb := (Bd_tw (Nz_lQQ N)).re
  have e1 : √(s / n) = √((s / c ^ 2) / n) * c := by
    have : s / n = ((s / c ^ 2) / n) * c ^ 2 := by field_simp
    rw [this, Real.sqrt_mul' _ (by positivity), Real.sqrt_sq hc.le]
  unfold conductanceVariance
  rw [← variance_EV hX hb]
  have e2 : (fun ω => conductance (wire (E N) √(s / n) n ω))
      = fun ω => (N : ℝ) + (-(1 / 2)) * (tw (Qm (wire (fun ξ => c • E N ξ) √((s / c ^ 2) / n) n ω))
        (lQQ N)).re := by
    funext ω
    rw [wire_smul, ← e1, conductance_word (h.slab.pu _ n ω)]; ring
  rw [e2]
  have hm : AEStronglyMeasurable (fun ω => (-(1 / 2)) * (tw (Qm (wire (fun ξ => c • E N ξ)
      √((s / c ^ 2) / n) n ω)) (lQQ N)).re) (wlaw N n) :=
    ((hb.integrable hX _ n).const_mul _).aestronglyMeasurable
  rw [variance_const_add hm, variance_const_mul]
  norm_num

/-- Bounded fluctuations for generators with the slab structure. -/
theorem bounded_of_gen (E : Ensemble) {r w1 : ℝ} (hw1 : 0 < w1) (w : (N : ℕ) → Fin N → ℝ)
    (h : ∀ N, Gen N r (w N) (E N)) (h0 : ∀ N i, 0 ≤ w N i) (h1 : ∀ N i, w N i ≤ w1) :
    BoundedFluctuations E := by
  intro s hs
  have hc : 0 < w1⁻¹ := inv_pos.mpr hw1
  obtain ⟨C, hC, H⟩ := FM 2 (s / w1⁻¹ ^ 2) (by positivity)
  refine ⟨1 + C, fun N => ?_⟩
  rcases Nat.eq_zero_or_pos N with hN | hN
  · subst hN
    refine Eventually.of_forall fun n => ?_
    have e : conductanceVariance E s 0 n = 0 := by
      unfold conductanceVariance
      have : (fun ω => conductance (wire (E 0) √(s / n) n ω)) = fun _ => 0 := by
        funext ω; simp [conductance, trace]
      rw [this]; exact variance_zero _
    rw [e]; linarith
  · have G := (h N).smul w1⁻¹
    have b0 : ∀ i, 0 ≤ w1⁻¹ * w N i := fun i => mul_nonneg hc.le (h0 N i)
    have b1 : ∀ i, w1⁻¹ * w N i ≤ 1 := fun i => by
      rw [inv_mul_le_iff₀ hw1]; linarith [h1 N i]
    filter_upwards [H N r _ _ (by omega) G b0 b1] with n hn
    rw [condVar_eq E (h N) hc n]
    have hX := G.slab
    have hv := (hn n le_rfl (lQQ N) (Nz_lQQ N) (by simp [lQQ])).v
    have hb := Bd_tw (Nz_lQQ N)
    set τ := √((s / w1⁻¹ ^ 2) / n)
    have : EV (fun ξ => w1⁻¹ • E N ξ) τ n (fun M => ((tw (Qm M) (lQQ N)).re
        - EV (fun ξ => w1⁻¹ • E N ξ) τ n (fun M => (tw (Qm M) (lQQ N)).re)) ^ 2)
        ≤ 1 + V4 (fun ξ => w1⁻¹ • E N ξ) τ n (fun M => tw (Qm M) (lQQ N)) := by
      have m := EV_mono ((hb.re.sub (Bd.const (EV (fun ξ => w1⁻¹ • E N ξ) τ n
        (fun M => (tw (Qm M) (lQQ N)).re)))).pow 2)
        ((Bd.const (1 : ℝ)).add ((hb.sub (Bd.const (EV (fun ξ => w1⁻¹ • E N ξ) τ n
          (fun M => tw (Qm M) (lQQ N))))).norm.pow 4)) hX (fun M _ => ?_) τ n
      · rwa [EV_add (Bd.const 1) ((hb.sub (Bd.const _)).norm.pow 4) hX, EV_const] at m
      · rw [EV_re hb hX, ← Complex.sub_re]
        set z := tw (Qm M) (lQQ N) - EV (fun ξ => w1⁻¹ • E N ξ) τ n (fun M => tw (Qm M) (lQQ N))
        have h1 : z.re ^ 2 ≤ ‖z‖ ^ 2 := by
          rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (Complex.abs_re_le_norm z) 2
        nlinarith [sq_nonneg (‖z‖ ^ 2 - 1)]
    linarith

theorem strip_bounded_aux : StripBounded := by
  intro E h₁ h₂ hA
  obtain ⟨w0, w1, hw0, hw⟩ := wt_bounds hA
  have hw1 : 0 < w1 := hw0.trans_le ((hw 0).1.trans (hw 0).2)
  exact bounded_of_gen _ hw1 _ (gen_stripOrthogonal hA) (fun N i => hw0.le.trans (hw _).1)
    fun N i => (hw _).2

end Wire

end ModScale

section ModFinal

/-! Assembly: the variance of the conductance of the strip. -/

open Matrix MeasureTheory ProbabilityTheory Filter Topology UCF Set
open scoped Matrix.Norms.L2Operator

namespace Wire

section fixedN
variable {N : ℕ} {X : Noise N → TransferMatrix N} {τ : ℝ} {j : ℕ}

theorem tw_QQ {Q : TransferMatrix N} (hQ : AdmQ Q) :
    tw Q (lQQ N) = 2 * trace (diagonal (dn (1 : Fin N → ℝ)) * Q * diagonal (up 1) * Q) := by
  have h1 : tw Q (lQQ N) = trace (Q * Q) := by simp [tw, lQQ]
  have a : trace (diagonal (dn (1 : Fin N → ℝ)) * Q * diagonal (up 1) * Q)
      = trace (diagonal (dn (1 : Fin N → ℝ)) * (Q * Q)) := by
    rw [Matrix.mul_assoc, sf_up_Q hQ, Matrix.mul_assoc, ← Matrix.mul_assoc Q Q, ← Matrix.mul_assoc,
      trace_mul_comm, ← Matrix.mul_assoc, sf_dn_mul_one]
  have b : trace (diagonal (up (1 : Fin N → ℝ)) * (Q * Q))
      = trace (diagonal (dn (1 : Fin N → ℝ)) * (Q * Q)) := by
    rw [← Matrix.mul_assoc, sf_up_Q hQ, Matrix.mul_assoc, trace_mul_comm, Matrix.mul_assoc]
  have c : Q * Q = diagonal (up 1) * (Q * Q) + diagonal (dn 1) * (Q * Q) := by
    rw [← Matrix.add_mul, ← sf_one_split, Matrix.one_mul]
  rw [h1, a]
  conv_lhs => rw [c]
  rw [trace_add, b]; ring

theorem QQ_FF {M : TransferMatrix N} (hM : PseudoUnitary M) :
    (tw (Qm M) (lQQ N)).re = 2 * (FF (1 : Fin N → ℝ) 1 M).re := by
  rw [tw_QQ (admQ_Qm hM), FF_eq]
  simp

/-- The variance of a real observable as a covariance. -/
theorem var_cv (hX : Slab X) {g : TransferMatrix N → ℂ} {c : ℝ} (hg : Bd g c)
    (him : ∀ M, PseudoUnitary M → (g M).im = 0) :
    EV X τ j (fun M => ((g M).re - EV X τ j (fun M => (g M).re)) ^ 2) = (cv X τ j g g).re := by
  obtain ⟨m, hm⟩ : ∃ m, m = EV X τ j (fun M => (g M).re) := ⟨_, rfl⟩
  have b1 := hg.re.pow 2
  have b2 := hg.re.const_mul (2 * m)
  have b3 := Bd.const (N := N) (m ^ 2)
  have e1 : (fun M => ((g M).re - m) ^ 2) = fun M => ((g M).re ^ 2 - 2 * m * (g M).re) + m ^ 2 := by
    funext M; ring
  have e2 : (EV X τ j g).re = m := by rw [hm, EV_re hg hX]
  have e3 : (EV X τ j (fun M => g M * g M)).re = EV X τ j (fun M => (g M).re ^ 2) := by
    rw [← EV_re (hg.mul hg) hX]
    exact EV_congr hX (fun M hM => by rw [Complex.mul_re, him M hM]; ring) τ j
  rw [← hm, e1, EV_add (b1.sub b2) b3 hX, EV_sub b1 b2 hX, EV_const_mul, EV_const, ← hm]
  unfold cv
  rw [Complex.sub_re, Complex.mul_re, e2, EV_im_zero hX hg him, e3]
  ring

theorem condVar_cv {r : ℝ} {w : Fin N → ℝ} (E : Ensemble) (h : Gen N r w (E N)) {c : ℝ}
    (hc : 0 < c) (s : ℝ) (n : ℕ) :
    conductanceVariance E s N n
      = (cv (fun ξ => c • E N ξ) √((s / c ^ 2) / n) n (FF (1 : Fin N → ℝ) 1) (FF 1 1)).re := by
  have hX := (h.smul c).slab
  obtain ⟨C, hC⟩ := Bd_FF' (1 : Fin N → ℝ) 1
  have hb := (Bd_tw (Nz_lQQ N)).re
  rw [condVar_eq E h hc n, ← var_cv hX hC fun M hM => FF_im _ _ hM, ← EV_const_mul]
  have e1 : EV (fun ξ => c • E N ξ) √((s / c ^ 2) / n) n (fun M => (tw (Qm M) (lQQ N)).re)
      = 2 * EV (fun ξ => c • E N ξ) √((s / c ^ 2) / n) n (fun M => (FF (1 : Fin N → ℝ) 1 M).re) := by
    rw [← EV_const_mul]
    exact EV_congr hX (fun M hM => QQ_FF hM) _ _
  rw [e1]
  refine EV_congr hX (fun M hM => ?_) _ _
  rw [QQ_FF hM]; ring

end fixedN

section model
variable {K : Type*} [TopologicalSpace K] [CompactSpace K]
  {r : ℝ} {w : C(K, ℝ)} {av : C(K, ℝ) → ℝ} {X : Ensemble} {p : (N : ℕ) → Fin N → K} {s : ℝ}

/-- The limit of the sample means is a mean value. -/
theorem Model.mean (M : Model r w av X p) : Mean av where
  add d e := by
    refine tendsto_nhds_unique (M.lim (d + e)) (((M.lim d).add (M.lim e)).congr fun N => ?_)
    rw [← mul_add, ← Finset.sum_add_distrib]; rfl
  smul c d := by
    refine tendsto_nhds_unique (M.lim (c • d)) (((M.lim d).const_mul c).congr fun N => ?_)
    rw [show (∑ i, (c • d) (p N i)) = c * ∑ i, d (p N i) by rw [Finset.mul_sum]; rfl]
    ring
  one := by
    refine tendsto_nhds_unique (M.lim 1) (tendsto_const_nhds.congr' ?_)
    filter_upwards [eventually_ne_atTop 0] with N hN
    have hN' : (N : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hN
    simp [hN']
  nonneg d hd := ge_of_tendsto' (M.lim d) fun N =>
    mul_nonneg (by positivity) (Finset.sum_nonneg fun i _ => hd _)

/-- The limiting covariance does not depend on the ultrafilter. -/
theorem Model.covL_indep (M : Model r w av X p) (hs : 0 < s) {w0 : ℝ} (hw0 : 0 < w0)
    (hw : ∀ x, w0 ≤ w x) {U V : Ultrafilter (ℕ × ℕ)}
    (hU : (U : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop)
    (hV : (V : Filter (ℕ × ℕ)) ≤ (atTop : Filter ℕ).curry atTop) {t : ℝ} (ht : t ∈ Icc 0 s)
    {a b d e : C(K, ℝ)} (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1) (hd : ‖d‖ ≤ 1) (he : ‖e‖ ≤ 1) :
    covL U X p s t a b d e = covL V X p s t a b d e := by
  refine Sys3.unique (M.sys3 M.mean hs hw0 hw hU) (M.sys3 M.mean hs hw0 hw hV) (fun t ht => ?_)
    (fun t ht => ?_) t ht a b d e ha hb hd he
  · funext d; unfold kapL; rw [M.phi_indep hs hU hV t ht]
  · funext a b d e; unfold gamL; rw [M.phi_indep hs hU hV t ht]

theorem norm_one_le_one : ‖(1 : C(K, ℝ))‖ ≤ 1 :=
  (ContinuousMap.norm_le _ zero_le_one).mpr fun x => by simp

/-- Variance profile and its limit, for a rescaled ensemble given by a model. -/
theorem Model.universal [Nonempty K] {E : Ensemble} {c : ℝ} (hc : 0 < c)
    (M : Model r w av (fun N ξ => c • E N ξ) p) {w' : (N : ℕ) → Fin N → ℝ}
    (hE : ∀ N, Gen N r (w' N) (E N)) {w0 : ℝ} (hw0 : 0 < w0) (hw : ∀ x, w0 ≤ w x) :
    UniversalFluctuations E ((1 + r) / 15) := by
  obtain ⟨V, hV⟩ := UL.exists_ultrafilter_le_curry
  have hc2 : 0 < c ^ 2 := pow_pos hc 2
  have r0 : 0 ≤ r := by
    rcases (M.gen 1).r01 with h | h <;> rw [h]
    exact zero_le_one
  refine ⟨fun s => covL V (fun N ξ => c • E N ξ) p (s / c ^ 2) (s / c ^ 2) 1 1 1 1, ?_, ?_⟩
  · intro s hs ε hε
    have hs' : 0 < s / c ^ 2 := div_pos hs hc2
    have hend : s / c ^ 2 ∈ Icc 0 (s / c ^ 2) := ⟨hs'.le, le_rfl⟩
    refine UL.iter_lim_of_ultrafilter (f := fun q => conductanceVariance E s q.1 q.2)
      (fun U hU => ?_) ε hε
    have h1 := (M.covA_bdd (U := U) hs' hU 1 1 1 1).tendsto_end_re hs'
    have h2 := M.covL_indep hs' hw0 hw hU hV hend norm_one_le_one norm_one_le_one norm_one_le_one
      norm_one_le_one
    show Tendsto _ _ (𝓝 (covL V (fun N ξ => c • E N ξ) p (s / c ^ 2) (s / c ^ 2) 1 1 1 1))
    rw [← h2]
    refine h1.congr fun q => ?_
    rw [condVar_cv E (hE q.1) hc s q.2]
    rfl
  · rw [Metric.tendsto_atTop]
    intro ε hε
    obtain ⟨S0, hS0⟩ := Ana.main w w0 1 400 (2 / (1 + r)) hw0 (div_pos two_pos (by linarith)) (ε / 2)
      (half_pos hε)
    refine ⟨max (S0 * c ^ 2) (c ^ 2), fun s hs => ?_⟩
    have h1 : S0 ≤ s / c ^ 2 := by
      rw [le_div_iff₀ hc2]; exact (le_max_left _ _).trans hs
    have h2 : 0 < s / c ^ 2 := div_pos (hc2.trans_le ((le_max_right _ _).trans hs)) hc2
    have h3 := hS0 (s / c ^ 2) h1 _ _ _ _ _ _ _ _ _ (M.sys3 M.mean h2 hw0 hw hV)
    have e : 2 / (15 * (2 / (1 + r))) = (1 + r) / 15 := by
      have : (1 + r) ≠ 0 := by linarith
      field_simp
    rw [e] at h3
    rw [Real.dist_eq]
    exact lt_of_le_of_lt h3 (half_lt_self hε)

end model

section strip

/-- Parameter space of the transverse phase. -/
abbrev KS := Icc (0 : ℝ) (2 * Real.pi)

theorem two_pi_nonneg : (0 : ℝ) ≤ 2 * Real.pi := by have := Real.pi_pos; positivity

instance : Nonempty KS := ⟨⟨0, le_rfl, two_pi_nonneg⟩⟩

/-- Average over the transverse phase. -/
noncomputable def avS (d : C(KS, ℝ)) : ℝ :=
  (1 / (2 * Real.pi)) * ∫ θ in (0 : ℝ)..(2 * Real.pi), Set.IccExtend two_pi_nonneg d θ

/-- The channel phases as points of the parameter space. -/
noncomputable def pS (γ : ℕ → ℝ) (hγ : ∀ N, 0 ≤ γ N ∧ γ N ≤ 2 * Real.pi / N) (N : ℕ)
    (i : Fin N) : KS := ⟨angle N (γ N) i, angle_mem (hγ N).1 (hγ N).2 i⟩

/-- The rescaled weight. -/
noncomputable def wS {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) (c : ℝ) : C(KS, ℝ) :=
  ⟨fun θ => c * wt E h₁ h₂ θ, continuous_const.mul ((wt_continuous h).comp continuous_subtype_val)⟩

theorem model_strip {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) {r : ℝ} {X : Ensemble} (γ : ℕ → ℝ)
    (hγ : ∀ N, 0 ≤ γ N ∧ γ N ≤ 2 * Real.pi / N)
    (hX : ∀ N, Gen N r (fun ν => wt E h₁ h₂ (angle N (γ N) ν)) (X N)) {w1 : ℝ} (hw1 : 0 < w1)
    (hw : ∀ θ, wt E h₁ h₂ θ ≤ w1) :
    Model r (wS h w1⁻¹) avS (fun N ξ => w1⁻¹ • X N ξ) (pS γ hγ) where
  gen N := (hX N).smul w1⁻¹
  nonneg x := mul_nonneg (inv_pos.mpr hw1).le (wt_pos h _).le
  le_one x := by
    show w1⁻¹ * wt E h₁ h₂ x ≤ 1
    rw [inv_mul_eq_div, div_le_one hw1]; exact hw _
  lim d := by
    have hc : Continuous (Set.IccExtend two_pi_nonneg d) := d.continuous.Icc_extend'
    refine (riemann_angle hc (γ := γ) fun N _ => hγ N).congr fun N => ?_
    congr 1
    refine Finset.sum_congr rfl fun i _ => ?_
    exact Set.IccExtend_of_mem _ _ (angle_mem (hγ N).1 (hγ N).2 i)

theorem universal_strip {E h₁ h₂ : ℝ} (h : Admissible E h₁ h₂) {r : ℝ} {X : Ensemble} (γ : ℕ → ℝ)
    (hγ : ∀ N, 0 ≤ γ N ∧ γ N ≤ 2 * Real.pi / N)
    (hX : ∀ N, Gen N r (fun ν => wt E h₁ h₂ (angle N (γ N) ν)) (X N)) :
    UniversalFluctuations X ((1 + r) / 15) := by
  obtain ⟨w0, w1, hw0, hw⟩ := wt_bounds h
  have hw1 : 0 < w1 := hw0.trans_le ((hw 0).1.trans (hw 0).2)
  refine (model_strip h γ hγ hX hw1 fun θ => (hw θ).2).universal (inv_pos.mpr hw1) hX
    (w0 := w1⁻¹ * w0) (mul_pos (inv_pos.mpr hw1) hw0) fun x => ?_
  exact mul_le_mul_of_nonneg_left (hw _).1 (inv_pos.mpr hw1).le

theorem strip_orthogonal_aux : StripOrthogonalLimit := by
  intro E h₁ h₂ h
  have := universal_strip h (fun _ => 0) angle_offset_zero (gen_stripOrthogonal h)
  convert this using 1
  norm_num

theorem strip_unitary_aux : StripUnitaryLimit := by
  intro E h₁ h₂ h
  have := universal_strip h (fun N => Real.pi / (2 * N)) angle_offset_field (gen_stripUnitary h)
  convert this using 1
  norm_num

theorem strip_profile_aux : StripProfile := fun E h₁ h₂ h =>
  let ⟨F, hF, _⟩ := strip_orthogonal_aux E h₁ h₂ h
  ⟨F, hF⟩

theorem strip_both_aux : StripLimits := ⟨strip_orthogonal_aux, strip_unitary_aux⟩

end strip

end Wire

end ModFinal

theorem ucf_strip_both : UCF.StripLimits := Wire.strip_both_aux
