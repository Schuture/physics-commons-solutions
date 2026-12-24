import Mathlib.Algebra.Order.Antidiag.Pi
import Mathlib.Algebra.Order.Star.Real
import Mathlib.Analysis.Normed.Algebra.MatrixExponential
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Trace

/-!
Bose-Einstein condensation in the Bose-Hubbard model on the periodic cubic lattice.

Everything is finite: a sector with `N` bosons on `L ^ 3` sites has finitely many
occupation configurations, and there is no cutoff on the occupation of a site.
All matrices are real in the occupation basis.
-/

namespace BoseHubbard

open scoped BigOperators Matrix

/-- Sites of the periodic cubic lattice of side `L`. -/
abbrev Site (L : ℕ) := Fin 3 → ZMod L

/-- Occupation numbers with exactly `N` bosons in total. A site may hold any number. -/
abbrev Config (L N : ℕ) [NeZero L] := {n : Site L → ℕ // ∑ x, n x = N}

instance (L N : ℕ) [NeZero L] : Fintype (Config L N) :=
  Fintype.subtype (Finset.univ.piAntidiag N) (by simp)

/-- The nearest neighbour of `x` in the positive direction `i`. -/
def next {L : ℕ} (x : Site L) (i : Fin 3) : Site L := x + Pi.single i 1

noncomputable section

variable {L N : ℕ} [NeZero L]

/-- The matrix of `c_x† c_y` in the normalized occupation basis. The entry from `n` to `m`
is `√(m x) * √(n y)` when `m` arises from `n` by moving one boson from `y` to `x`.
For `x = y` this is the occupation number of `x`. -/
def hop (x y : Site L) : Matrix (Config L N) (Config L N) ℝ :=
  fun m n => if m.1 + Pi.single y 1 = n.1 + Pi.single x 1
    then √(m.1 x : ℝ) * √(n.1 y : ℝ) else 0

/-- `H = - t ∑_{bonds} (c_x† c_y + c_y† c_x) + (U / 2) ∑_x n_x (n_x - 1)`. Each site
contributes its three bonds in the positive directions, so for `L ≥ 3` every bond occurs once. -/
def hamiltonian (L N : ℕ) [NeZero L] (t U : ℝ) : Matrix (Config L N) (Config L N) ℝ :=
  -(t • ∑ x : Site L, ∑ i : Fin 3, (hop x (next x i) + hop (next x i) x)) +
  (U / 2) • Matrix.diagonal (fun n : Config L N => ∑ x, (n.1 x : ℝ) * ((n.1 x : ℝ) - 1))

/-- The condensate density operator `L⁻³ b₀† b₀ = L⁻⁶ ∑_{x,y} c_x† c_y`. -/
def condensate (L N : ℕ) [NeZero L] : Matrix (Config L N) (Config L N) ℝ :=
  ((L : ℝ) ^ 6)⁻¹ • ∑ x : Site L, ∑ y : Site L, hop x y

/-- Expectation of a matrix in a real vector. -/
def expectation (A : Matrix (Config L N) (Config L N) ℝ) (ψ : Config L N → ℝ) : ℝ :=
  ∑ m, ∑ n, ψ m * A m n * ψ n

/-- Normalized minimizers of the energy in the sector with `N` bosons. -/
def IsGroundState (t U : ℝ) (ψ : Config L N → ℝ) : Prop :=
  (∑ n, ψ n ^ 2) = 1 ∧ ∀ φ : Config L N → ℝ, (∑ n, φ n ^ 2) = 1 →
    expectation (hamiltonian L N t U) ψ ≤ expectation (hamiltonian L N t U) φ

/-- Canonical Gibbs expectation of `A` at inverse temperature `β`. -/
def thermal (β t U : ℝ) (A : Matrix (Config L N) (Config L N) ℝ) : ℝ :=
  (A * NormedSpace.exp (-(β • hamiltonian L N t U))).trace /
    (NormedSpace.exp (-(β • hamiltonian L N t U))).trace

/-- In all large boxes with exactly `ν` bosons per site, every ground state has condensate
density at least `c`. The threshold on `L` may depend on all parameters. -/
def GroundCondensateAtLeast (ν : ℕ) (t U c : ℝ) : Prop :=
  ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], L₀ ≤ L →
    ∀ ψ : Config L (ν * L ^ 3) → ℝ, IsGroundState t U ψ →
      c ≤ expectation (condensate L (ν * L ^ 3)) ψ

/-- The same bound for the canonical Gibbs state at a fixed inverse temperature `β`. -/
def ThermalCondensateAtLeast (ν : ℕ) (β t U c : ℝ) : Prop :=
  ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], L₀ ≤ L →
    c ≤ thermal β t U (condensate L (ν * L ^ 3))

/-- L1. Condensation at one integer filling, for one finite repulsion, either in the ground
state or at one positive temperature. -/
def CondensationSomewhere : Prop :=
  ∃ ν : ℕ, 1 ≤ ν ∧ ∃ t U c : ℝ, 0 < t ∧ 0 < U ∧ 0 < c ∧
    (GroundCondensateAtLeast ν t U c ∨ ∃ β : ℝ, 0 < β ∧ ThermalCondensateAtLeast ν β t U c)

/-- L2. Large integer filling at fixed `lam = U ν / t`: from some filling on, the ground state
carries a condensate fraction that is bounded below uniformly in the filling. -/
def LargeFillingCondensation : Prop :=
  ∀ lam : ℝ, 0 < lam → ∃ c : ℝ, 0 < c ∧ ∃ ν₀ : ℕ, ∀ ν : ℕ, 1 ≤ ν → ν₀ ≤ ν →
    GroundCondensateAtLeast ν 1 (lam / ν) (c * ν)

/-- L3. Unit filling and large `t / U`: the ground state is condensed. -/
def UnitFillingGround : Prop :=
  ∃ r₀ : ℝ, 0 < r₀ ∧ ∀ t U : ℝ, 0 < t → 0 < U → r₀ < t / U →
    ∃ c : ℝ, 0 < c ∧ GroundCondensateAtLeast 1 t U c

/-- L4. Unit filling and large `t / U`: the ground state is condensed, and so is the Gibbs
state at all sufficiently low positive temperatures, with one bound for all of them. -/
def UnitFillingCondensation : Prop :=
  ∃ r₀ : ℝ, 0 < r₀ ∧ ∀ t U : ℝ, 0 < t → 0 < U → r₀ < t / U →
    (∃ c : ℝ, 0 < c ∧ GroundCondensateAtLeast 1 t U c) ∧
    ∃ β₀ c : ℝ, 0 < β₀ ∧ 0 < c ∧ ∀ β : ℝ, β₀ ≤ β → ThermalCondensateAtLeast 1 β t U c

/-- L0. Conventions: `(c_x† c_y)ᵀ = c_y† c_x`, and the occupation numbers add up to `N`. -/
def HoppingConvention : Prop :=
  ∀ (L N : ℕ) [NeZero L],
    (∀ x y : Site L, (hop x y : Matrix (Config L N) (Config L N) ℝ)ᵀ = hop y x) ∧
    ∑ x : Site L, (hop x x : Matrix (Config L N) (Config L N) ℝ) = (N : ℝ) • 1

end

end BoseHubbard
