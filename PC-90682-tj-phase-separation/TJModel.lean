import Mathlib.Algebra.Order.Star.Real
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.Symmetric
import Mathlib.Order.Filter.AtTopBot.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Topology.Instances.Real.Lemmas

/-!
Phase separation in the square-lattice t-J model.

All tori have side `4 * (m + 1)`. Energies are in units of the hopping `t = 1`, and the
exchange coupling is `J`. Matrices are real in the occupation basis.
-/

namespace TJModel

open Filter
open scoped BigOperators Finset Matrix Topology

/-- Annihilation of mode `i`, with the sign counting occupied modes of lower rank. -/
def annihilateEntry {ι : Type} [DecidableEq ι] (rank : ι → ℕ)
    (i : ι) (out input : Finset ι) : ℤ :=
  if i ∈ input ∧ out = input.erase i then
    (-1) ^ (input.filter (fun j => rank j < rank i)).card
  else 0

/-- Side of the torus with index `m`. -/
def side (m : ℕ) : ℕ := 4 * (m + 1)

/-- Sites of the periodic square lattice. -/
abbrev Site (m : ℕ) := Fin (side m) × Fin (side m)

/-- A site together with a spin: `0` is up, `1` is down. -/
abbrev Mode (m : ℕ) := Site m × Fin 2

/-- A set of occupied modes, that is a basis vector of the Fock space. -/
abbrev Occupation (m : ℕ) := Finset (Mode m)

/-- Number of sites. -/
def volume (m : ℕ) : ℕ := side m ^ 2

/-- Order of the modes used for the fermion signs. -/
def modeRank {m : ℕ} (i : Mode m) : ℕ :=
  (i.1.1.val * side m + i.1.2.val) * 2 + i.2.val

/-- Basis vectors with `N` electrons and no doubly occupied site, for every value of the
total spin and of its third component. -/
abbrev Config (m N : ℕ) :=
  {c : Occupation m // (∀ x : Site m, ¬ ((x, (0 : Fin 2)) ∈ c ∧ (x, (1 : Fin 2)) ∈ c)) ∧
    c.card = N}

/-- Cyclic nearest neighbours on a ring of `side m` points. -/
def ringStep {m : ℕ} (i j : Fin (side m)) : Prop :=
  j.val = (i.val + 1) % side m ∨ i.val = (j.val + 1) % side m

instance {m : ℕ} (i j : Fin (side m)) : Decidable (ringStep i j) := by
  unfold ringStep; infer_instance

/-- Nearest neighbours on the torus. -/
def adjacent {m : ℕ} (x y : Site m) : Prop :=
  (ringStep x.1 y.1 ∧ x.2 = y.2) ∨ (x.1 = y.1 ∧ ringStep x.2 y.2)

instance {m : ℕ} (x y : Site m) : Decidable (adjacent x y) := by
  unfold adjacent; infer_instance

noncomputable section

/-- The annihilation operator `c_i`. Its transpose is the creation operator. -/
def annihilate {m : ℕ} (i : Mode m) : Matrix (Occupation m) (Occupation m) ℝ :=
  fun out input => (annihilateEntry modeRank i out input : ℝ)

/-- `n_x = c†_{x↑} c_{x↑} + c†_{x↓} c_{x↓}`. -/
def charge {m : ℕ} (x : Site m) : Matrix (Occupation m) (Occupation m) ℝ :=
  (annihilate (x, 0))ᵀ * annihilate (x, 0) + (annihilate (x, 1))ᵀ * annihilate (x, 1)

/-- `S^z_x = (n_{x↑} - n_{x↓}) / 2`. -/
def spinZ {m : ℕ} (x : Site m) : Matrix (Occupation m) (Occupation m) ℝ :=
  (1 / 2 : ℝ) •
    ((annihilate (x, 0))ᵀ * annihilate (x, 0) - (annihilate (x, 1))ᵀ * annihilate (x, 1))

/-- `S^+_x = c†_{x↑} c_{x↓}`. Its transpose is `S^-_x`. -/
def spinRaise {m : ℕ} (x : Site m) : Matrix (Occupation m) (Occupation m) ℝ :=
  (annihilate (x, 0))ᵀ * annihilate (x, 1)

/-- `S_x · S_y = S^z_x S^z_y + (S^+_x S^-_y + S^-_x S^+_y) / 2`. -/
def spinDot {m : ℕ} (x y : Site m) : Matrix (Occupation m) (Occupation m) ℝ :=
  spinZ x * spinZ y +
    (1 / 2 : ℝ) • (spinRaise x * (spinRaise y)ᵀ + (spinRaise x)ᵀ * spinRaise y)

/-- `H = - ∑ (c†_{xσ} c_{yσ} + h.c.) + J ∑ (S_x · S_y - n_x n_y / 4)`, with one term for each
bond. The sum below runs over ordered pairs. A bond therefore contributes both directions of
the hopping and two halves of the exchange term. Doubly occupied sites are removed later by
restricting the matrix to `Config`, which is the projection in the t-J model. -/
def fockHamiltonian (m : ℕ) (J : ℝ) : Matrix (Occupation m) (Occupation m) ℝ :=
  ∑ x : Site m, ∑ y : Site m, if adjacent x y then
    (J / 2) • (spinDot x y - (1 / 4 : ℝ) • (charge x * charge y)) -
      ∑ σ : Fin 2, (annihilate (x, σ))ᵀ * annihilate (y, σ)
  else 0

/-- Expectation of an operator in a real vector supported on `Config m N`. -/
def expectation {m N : ℕ} (A : Matrix (Occupation m) (Occupation m) ℝ)
    (ψ : Config m N → ℝ) : ℝ :=
  ∑ a : Config m N, ∑ b : Config m N, ψ a * A a.val b.val * ψ b

/-- Lowest energy with `N` electrons, over all spin sectors. For `N ≤ volume m` the infimum
is a minimum. Larger `N` never occur below. -/
def groundEnergy (m N : ℕ) (J : ℝ) : ℝ :=
  sInf {E : ℝ | ∃ ψ : Config m N → ℝ, (∑ a, ψ a ^ 2) = 1 ∧
    E = expectation (fockHamiltonian m J) ψ}

/-- Number of holes at hole density `δ`, rounded down. -/
def holes (m : ℕ) (δ : ℝ) : ℕ := ⌊δ * (volume m : ℝ)⌋₊

/-- Ground-state energy per site at hole density `δ`. Its limit for `m → ∞` is `e₀(δ)`. -/
def energyDensity (m : ℕ) (J δ : ℝ) : ℝ :=
  groundEnergy m (volume m - holes m δ) J / (volume m : ℝ)

/-- The limiting energy density is affine on `[0, D]`:
`e₀(θ D) = (1 - θ) e₀(0) + θ e₀(D)` for every `θ` in `[0, 1]`. At hole densities in `(0, D)`
the undoped antiferromagnet then coexists with a phase of hole density at least `D`. -/
def SeparatesUpTo (J D : ℝ) : Prop :=
  0 < D ∧ D ≤ 1 ∧ ∀ θ : ℝ, 0 ≤ θ → θ ≤ 1 →
    Tendsto (fun m : ℕ => energyDensity m J (θ * D) -
      ((1 - θ) * energyDensity m J 0 + θ * energyDensity m J D)) atTop (𝓝 0)

/-- Phase separation at the coupling `J`: `δ_ps(J) > 0`. -/
def Separates (J : ℝ) : Prop := ∃ D : ℝ, SeparatesUpTo J D

/-- Phase separation at every coupling from `J₀` upwards. -/
def SeparatesFrom (J₀ : ℝ) : Prop := ∀ J : ℝ, J₀ ≤ J → Separates J

/-- At some coupling the antiferromagnet coexists with a phase that contains electrons:
`0 < δ_ps(J) < 1`. -/
def FluidCoexistence : Prop := ∃ J : ℝ, 0 < J ∧ Separates J ∧ ¬ SeparatesUpTo J 1

/-- Phase separation at all sufficiently small couplings. -/
def SeparatesNearZero : Prop :=
  ∃ J₀ : ℝ, 0 < J₀ ∧ ∀ J : ℝ, 0 < J → J < J₀ → Separates J

/-- Phase separation at every positive coupling. -/
def SeparatesEverywhere : Prop := ∀ J : ℝ, 0 < J → Separates J

/-- No separation from the undoped antiferromagnet at some positive coupling. -/
def SeparationFails : Prop := ∃ J : ℝ, 0 < J ∧ ¬ Separates J

end

/-- Finite check of the fermion sign convention. -/
def AnnihilationConvention : Prop :=
  annihilateEntry Fin.val (2 : Fin 4) ({0, 3} : Finset (Fin 4)) {0, 2, 3} = -1 ∧
  annihilateEntry Fin.val (2 : Fin 4) ({0, 3} : Finset (Fin 4)) {0, 3} = 0

end TJModel
