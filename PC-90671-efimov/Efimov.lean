import Mathlib

/-!
# Efimov levels of three identical bosons with resonant short-range pair potentials

Units: `hbar = 1` and particle mass `1`. After removal of the centre of mass the configuration is
`p = (x, y)` with `x = x₂ - x₃` and `y = (x₂ + x₃) / 2 - x₁`, both in `ℝ³`, and

  `H = -Δ_x - (3/4) Δ_y + V(x) + V(y - x/2) + V(y + x/2)`.

The two-body operator of each pair is `-Δ + V`. Operators enter through their quadratic forms on
smooth compactly supported functions, and energy levels through the min-max principle.
-/

open MeasureTheory Filter Topology
open scoped ContDiff

namespace Efimov

/-- One Jacobi coordinate: Euclidean three-space. -/
abbrev Space := EuclideanSpace ℝ (Fin 3)

/-- The internal configuration space of three particles, points `(x, y)`. -/
abbrev Config := Space × Space

/-- The quadratic form of the two-body operator `-Δ + V`, `∫ |∇f|² + V f²`. -/
noncomputable def pairForm (V : Space → ℝ) (f : Space → ℝ) : ℝ :=
  ∫ x, (‖fderiv ℝ f x‖ ^ 2 + V x * f x ^ 2)

/-- `V` is a radial attractive potential, smooth with compact support, at the critical coupling:
`-Δ + V` is nonnegative, and `-Δ + (1 + ε) V` is not, for every `ε > 0`. These are exactly the
potentials `λ₀ V₀` with `V₀ ≤ 0` radial, smooth, compactly supported, not identically zero, and
`λ₀ = sup {λ > 0 : -Δ + λ V₀ ≥ 0}`. The pair then has a zero-energy resonance and no bound state. -/
structure IsCritical (V : Space → ℝ) : Prop where
  smooth : ContDiff ℝ ∞ V
  compact : HasCompactSupport V
  radial : ∀ x y, ‖x‖ = ‖y‖ → V x = V y
  nonpos : ∀ x, V x ≤ 0
  stable : ∀ f : Space → ℝ, ContDiff ℝ ∞ f → HasCompactSupport f → 0 ≤ pairForm V f
  threshold : ∀ ε : ℝ, 0 < ε → ∃ f : Space → ℝ, ContDiff ℝ ∞ f ∧ HasCompactSupport f ∧
    pairForm (fun x => (1 + ε) * V x) f < 0

/-- The sum of the three pair potentials at `(x, y)`. -/
noncomputable def totalPotential (V : Space → ℝ) (p : Config) : ℝ :=
  V p.1 + V (p.2 - (1 / 2 : ℝ) • p.1) + V (p.2 + (1 / 2 : ℝ) • p.1)

/-- The quadratic form of the three-body operator,
`∫ |∇_x ψ|² + (3/4) |∇_y ψ|² + (V(x) + V(y - x/2) + V(y + x/2)) ψ²`. -/
noncomputable def energy (V : Space → ℝ) (ψ : Config → ℝ) : ℝ :=
  ∫ p : Config, (‖fderiv ℝ (fun x => ψ (x, p.2)) p.1‖ ^ 2
    + 3 / 4 * ‖fderiv ℝ (fun y => ψ (p.1, y)) p.2‖ ^ 2 + totalPotential V p * ψ p ^ 2)

/-- The squared `L²` norm. -/
noncomputable def normSq (ψ : Config → ℝ) : ℝ := ∫ p : Config, ψ p ^ 2

/-- The exchange of particles 1 and 3 in the coordinates `(x, y)`. -/
noncomputable def exchange (p : Config) : Config :=
  ((1 / 2 : ℝ) • p.1 + p.2, (3 / 4 : ℝ) • p.1 - (1 / 2 : ℝ) • p.2)

/-- All smooth compactly supported test functions, without any symmetry. -/
def testFunctions : Submodule ℝ (Config → ℝ) where
  carrier := {ψ | ContDiff ℝ ∞ ψ ∧ HasCompactSupport ψ}
  zero_mem' := ⟨contDiff_const, HasCompactSupport.zero⟩
  add_mem' := fun ha hb => ⟨ha.1.add hb.1, ha.2.add hb.2⟩
  smul_mem' := fun c _ ha => ⟨contDiff_const.mul ha.1, ha.2.mul_left (f := fun _ => c)⟩

/-- Test functions of the bosonic sector with total angular momentum zero: invariant under the
exchange of particles 2 and 3, under the exchange of particles 1 and 3, and under simultaneous
rotation of `x` and `y`. A function of two vectors in `ℝ³` that is invariant under rotations is
also invariant under reflections (reflect in a plane containing both), so linear isometries give
the same space as `SO(3)`. -/
def bosonicSector : Submodule ℝ (Config → ℝ) where
  carrier := {ψ | (ContDiff ℝ ∞ ψ ∧ HasCompactSupport ψ) ∧
    (∀ x y, ψ (-x, y) = ψ (x, y)) ∧ (∀ p, ψ (exchange p) = ψ p) ∧
    ∀ (R : Space ≃ₗᵢ[ℝ] Space) x y, ψ (R x, R y) = ψ (x, y)}
  zero_mem' := ⟨testFunctions.zero_mem, by simp, by simp, by simp⟩
  add_mem' := fun ha hb => ⟨testFunctions.add_mem ha.1 hb.1,
    fun x y => by simp [ha.2.1 x y, hb.2.1 x y], fun p => by simp [ha.2.2.1 p, hb.2.2.1 p],
    fun R x y => by simp [ha.2.2.2 R x y, hb.2.2.2 R x y]⟩
  smul_mem' := fun c _ ha => ⟨testFunctions.smul_mem c ha.1,
    fun x y => by simp [ha.2.1 x y], fun p => by simp [ha.2.2.1 p],
    fun R x y => by simp [ha.2.2.2 R x y]⟩

/-- The `n`-th min-max value (`n = 0, 1, 2, ...`) of the three-body form on a space `D` of test
functions: the infimum of all `E` such that `energy ≤ E * normSq` on some subspace of `D` of
dimension `n + 1`. When it lies below the essential spectrum it is the `(n+1)`-st eigenvalue in
increasing order, counted with multiplicity. -/
noncomputable def level (D : Submodule ℝ (Config → ℝ)) (V : Space → ℝ) (n : ℕ) : ℝ :=
  sInf {E : ℝ | ∃ S : Submodule ℝ (Config → ℝ), S ≤ D ∧ Module.finrank ℝ S = n + 1 ∧
    ∀ ψ ∈ S, energy V ψ ≤ E * normSq ψ}

/-- The levels of three bosons with total angular momentum zero. -/
noncomputable def bosonLevel (V : Space → ℝ) (n : ℕ) : ℝ := level bosonicSector V n

/-- `s` is the Efimov exponent `s₀ = 1.00623782510278...`: the positive root of
`s cosh(π s / 2) = (8 / √3) sinh(π s / 6)`. The root is unique. -/
def IsEfimovExponent (s : ℝ) : Prop :=
  0 < s ∧ s * Real.cosh (Real.pi * s / 2) = 8 / √3 * Real.sinh (Real.pi * s / 6)

/-- Every min-max value in the sector is negative. -/
def AllNegative (V : Space → ℝ) : Prop := ∀ n, bosonLevel V n < 0

/-- Ratios of consecutive levels stay eventually between two constants in `(0, 1)`. -/
def BoundedRatios (V : Space → ℝ) : Prop :=
  AllNegative V ∧ ∃ c C : ℝ, 0 < c ∧ C < 1 ∧
    ∀ᶠ n in atTop, c ≤ bosonLevel V (n + 1) / bosonLevel V n ∧
      bosonLevel V (n + 1) / bosonLevel V n ≤ C

/-- The geometric law `E_{n+1} / E_n → exp(-2π / s₀)`. -/
def GeometricLaw (V : Space → ℝ) : Prop :=
  AllNegative V ∧ ∃ s, IsEfimovExponent s ∧
    Tendsto (fun n => bosonLevel V (n + 1) / bosonLevel V n) atTop
      (𝓝 (Real.exp (-(2 * Real.pi / s))))

/-- L0. The exchange map is an involution that permutes the three pair separations up to sign. -/
def Convention : Prop :=
  ∀ p : Config, exchange (exchange p) = p ∧
    (exchange p).1 = p.2 + (1 / 2 : ℝ) • p.1 ∧
    (exchange p).2 + (1 / 2 : ℝ) • (exchange p).1 = p.1 ∧
    (exchange p).2 - (1 / 2 : ℝ) • (exchange p).1 = -(p.2 - (1 / 2 : ℝ) • p.1)

/-- For at least one critical potential every min-max value is negative. -/
def InfiniteForOne : Prop := ∃ V, IsCritical V ∧ AllNegative V

/-- For every critical potential every min-max value is negative. -/
def InfiniteForAll : Prop := ∀ V, IsCritical V → AllNegative V

/-- For every critical potential the levels are all negative and tend to zero, so the negative
spectrum in the sector consists of infinitely many eigenvalues accumulating only at zero. -/
def EfimovEffect : Prop :=
  ∀ V, IsCritical V → AllNegative V ∧ Tendsto (bosonLevel V) atTop (𝓝 0)

/-- For every critical potential `|E_n|` lies between two geometric sequences. -/
def ExponentialWindow : Prop :=
  ∀ V, IsCritical V → ∃ a q b Q : ℝ, 0 < a ∧ 0 < q ∧ 0 < b ∧ 0 < Q ∧ Q < 1 ∧
    ∀ n, -(b * Q ^ n) ≤ bosonLevel V n ∧ bosonLevel V n ≤ -(a * q ^ n)

/-- The sharp counting law in the sector: `log |E_n| / n → -2π / s₀` for every critical potential. -/
def SectorCounting : Prop :=
  ∀ V, IsCritical V → AllNegative V ∧ ∃ s, IsEfimovExponent s ∧
    Tendsto (fun n : ℕ => Real.log (-bosonLevel V n) / n) atTop (𝓝 (-(2 * Real.pi / s)))

/-- For every critical potential the levels contain an infinite subsequence whose consecutive
ratios tend to `exp(-2π / s₀)`. -/
def GeometricTower : Prop :=
  ∀ V, IsCritical V → AllNegative V ∧ ∃ s, IsEfimovExponent s ∧ ∃ k : ℕ → ℕ, StrictMono k ∧
    Tendsto (fun j => bosonLevel V (k (j + 1)) / bosonLevel V (k j)) atTop
      (𝓝 (Real.exp (-(2 * Real.pi / s))))

/-- Two-sided bounds on consecutive ratios for every critical potential. -/
def RatioBounds : Prop := ∀ V, IsCritical V → BoundedRatios V

/-- The geometric law for at least one critical potential. -/
def GeometricLawForOne : Prop := ∃ V, IsCritical V ∧ GeometricLaw V

/-- The full target: the geometric law for every critical potential. -/
def GeometricLawForAll : Prop := ∀ V, IsCritical V → GeometricLaw V

/-- H. Tamura, Nagoya Math. J. 130 (1993) 55-83, Theorem 1 with Remark 1 for identical masses,
restricted to critical potentials: on the full space, without symmetry, the number `N(E)` of
eigenvalues below `-E` satisfies `N(E) = (s₀ / 2π) |log E| (1 + o(1))` as `E → 0+`. In terms of the
ordered eigenvalues this says that all levels are negative and `log |E_n| / n → -2π / s₀`. -/
def Literature.TamuraCounting : Prop :=
  ∀ V, IsCritical V → (∀ n, level testFunctions V n < 0) ∧ ∃ s, IsEfimovExponent s ∧
    Tendsto (fun n : ℕ => Real.log (-level testFunctions V n) / n) atTop (𝓝 (-(2 * Real.pi / s)))

end Efimov
