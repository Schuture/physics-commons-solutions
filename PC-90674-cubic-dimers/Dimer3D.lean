import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-!
Uniformly random dimer covers of the cubic torus `(ℤ/L)³` with `L` even, and the
long-wavelength fluctuations of the divergence-free field attached to them.

Everything about the model is a finite sum. Limits are along even `L`.
-/

namespace Dimer3D

open scoped BigOperators ContDiff

/-! ### The model -/

/-- Sites of the cubic torus of side `L`. -/
abbrev Site (L : ℕ) := Fin 3 → ZMod L

/-- The edge `(x, i)` joins `x` and `x + eᵢ`. -/
abbrev Edge (L : ℕ) := Site L × Fin 3

/-- The lattice unit vector `eᵢ`. -/
def unit {L : ℕ} (i : Fin 3) : Site L := Pi.single i 1

/-- A set of edges is a dimer cover if exactly one of its edges touches each site `x`.
The six edges at `x` are `(x, i)` and `(x - eᵢ, i)`. -/
def IsCover {L : ℕ} (M : Finset (Edge L)) : Prop :=
  ∀ x : Site L,
    (Finset.univ.filter (fun i : Fin 3 => (x, i) ∈ M)).card +
      (Finset.univ.filter (fun i : Fin 3 => (x - unit i, i) ∈ M)).card = 1

noncomputable section

/-- The sublattice sign `(-1)^(x₁+x₂+x₃)`, with representatives `0 ≤ xᵢ < L`. -/
def sign {L : ℕ} (x : Site L) : ℝ := (-1) ^ (∑ i, (x i).val)

/-- `Bᵢ(x) = sign x * (nᵢ(x) - 1/6)`, where `nᵢ(x)` is `1` on dimers and `0` elsewhere. -/
def field {L : ℕ} (M : Finset (Edge L)) (x : Site L) (i : Fin 3) : ℝ :=
  sign x * ((if (x, i) ∈ M then 1 else 0) - 1 / 6)

/-- The flux of `B` through the plane `xᵢ = 0`. For a dimer cover and even `L` every other
plane perpendicular to `eᵢ` gives the same value. -/
def flux {L : ℕ} [NeZero L] (M : Finset (Edge L)) (i : Fin 3) : ℝ :=
  ∑ x : Site L, if x i = 0 then field M x i else 0

/-- The two probability measures: uniform on all dimer covers, or uniform on the covers
with zero flux in all three directions. -/
inductive Ensemble
  | uniform
  | zeroFlux

open Classical in
/-- The finite set of covers in the ensemble. -/
def covers (L : ℕ) [NeZero L] : Ensemble → Finset (Finset (Edge L))
  | .uniform => Finset.univ.filter IsCover
  | .zeroFlux => Finset.univ.filter (fun M => IsCover M ∧ ∀ i, flux M i = 0)

/-- Expectation of `F` under the uniform measure on `covers L e`. -/
def mean (L : ℕ) [NeZero L] (e : Ensemble) (F : Finset (Edge L) → ℝ) : ℝ :=
  (∑ M ∈ covers L e, F M) / ((covers L e).card : ℝ)

/-! ### Test fields on the unit torus -/

/-- Points of `ℝ³`. -/
abbrev Point := Fin 3 → ℝ

/-- The unit cell `[0,1]³`. -/
def cell : Set Point := Set.Icc 0 1

/-- Periodicity under the unit translations. -/
def Periodic {E : Type} (f : Point → E) : Prop :=
  ∀ (x : Point) (i : Fin 3), f (x + Pi.single i 1) = f x

/-- `∑ᵢ ∂ᵢ gᵢ`. -/
def divergence (g : Point → Point) (x : Point) : ℝ :=
  ∑ i, fderiv ℝ g x (Pi.single i 1) i

/-- `(∇φ)ᵢ = ∂ᵢ φ`. -/
def grad (φ : Point → ℝ) (x : Point) : Point :=
  fun i => fderiv ℝ φ x (Pi.single i 1)

/-- Smooth, periodic, divergence-free vector fields with zero spatial mean. -/
structure Transverse (g : Point → Point) : Prop where
  smooth : ContDiff ℝ ∞ g
  periodic : Periodic g
  divergence_free : ∀ x, divergence g x = 0
  mean_zero : ∀ i, ∫ x in cell, g x i = 0

/-- `‖g‖²` in `L²` of the unit torus. -/
def normSq (g : Point → Point) : ℝ := ∫ x in cell, ∑ i, g x i ^ 2

/-- The point `x / L` of the unit cell. -/
def position {L : ℕ} (x : Site L) : Point := fun i => ((x i).val : ℝ) / L

/-- `X_L(f) = L^(-3/2) ∑ₓ ∑ᵢ Bᵢ(x) fᵢ(x/L)`. -/
def smeared {L : ℕ} [NeZero L] (f : Point → Point) (M : Finset (Edge L)) : ℝ :=
  (∑ x : Site L, ∑ i, field M x i * f (position x) i) / Real.sqrt ((L : ℝ) ^ 3)

/-- The second moment `E[X_L(f)²]`. By the lattice symmetries `E[X_L(f)] = 0`, so this is the
variance. -/
def variance (L : ℕ) [NeZero L] (e : Ensemble) (f : Point → Point) : ℝ :=
  mean L e (fun M => smeared f M ^ 2)

/-! ### Statements -/

/-- The covering condition makes `B` divergence-free on the lattice. -/
def GaussLaw : Prop :=
  ∀ (L : ℕ) [NeZero L], Even L → ∀ M : Finset (Edge L), IsCover M → ∀ x : Site L,
    ∑ i, (field M x i - field M (x - unit i) i) = 0

/-- `Var X_L(g) ≤ C L^α ‖g‖²` with one constant for all transverse `g` and all even
`L ≥ L₀(g)`. -/
def VarianceGrowth (e : Ensemble) (α : ℝ) : Prop :=
  ∃ C : ℝ, 0 < C ∧ ∀ g, Transverse g → ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L₀ ≤ L →
    variance L e g ≤ C * (L : ℝ) ^ α * normSq g

/-- `Var X_L(g) ≥ c L^(-β) ‖g‖²` with one constant for all transverse `g` and all even
`L ≥ L₀(g)`. -/
def VarianceDecay (e : Ensemble) (β : ℝ) : Prop :=
  ∃ c : ℝ, 0 < c ∧ ∀ g, Transverse g → ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L₀ ≤ L →
    c * (L : ℝ) ^ (-β) * normSq g ≤ variance L e g

/-- The variance is bounded above uniformly in the volume. -/
def UpperBound (e : Ensemble) : Prop :=
  ∃ C : ℝ, 0 < C ∧ ∀ g, Transverse g → ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L₀ ≤ L →
    variance L e g ≤ C * normSq g

/-- The variance is bounded below uniformly in the volume. -/
def LowerBound (e : Ensemble) : Prop :=
  ∃ c : ℝ, 0 < c ∧ ∀ g, Transverse g → ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L₀ ≤ L →
    c * normSq g ≤ variance L e g

/-- Fluctuations of order one: both bounds. -/
def OrderOne (e : Ensemble) : Prop := UpperBound e ∧ LowerBound e

/-- The limiting variance times `K` for the test field `g + ∇φ + m` with `g` transverse and
`m` constant. The gradient part drops out. The constant part measures the flux, which
vanishes in the zero-flux ensemble. -/
def limitNormSq (e : Ensemble) (g : Point → Point) (m : Point) : ℝ :=
  match e with
  | .uniform => normSq g + ∑ i, m i ^ 2
  | .zeroFlux => normSq g

/-- The stiffness `K` exists: for every smooth periodic field, written as `g + ∇φ + m`, the
variance converges to `‖projection‖² / K` with the same `K` in `(0, ∞)`. The covariances
follow by polarization. -/
def Stiffness (e : Ensemble) : Prop :=
  ∃ K : ℝ, 0 < K ∧ ∀ (g : Point → Point) (φ : Point → ℝ) (m : Point),
    Transverse g → ContDiff ℝ ∞ φ → Periodic φ →
    ∀ ε : ℝ, 0 < ε → ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L₀ ≤ L →
      |variance L e (fun x => g x + grad φ x + m) - limitNormSq e g m / K| ≤ ε

/-- The Gaussian limit: for every smooth periodic field `f = g + ∇φ + m` the characteristic
function `E[exp(i X_L(f))]` converges to `exp(-‖projection‖² / (2K))`, with the same `K` in
`(0, ∞)`. Since `X_L` is linear in `f`, this is joint convergence in distribution for every
finite family of test fields. -/
def GaussianLimit (e : Ensemble) : Prop :=
  ∃ K : ℝ, 0 < K ∧ ∀ (g : Point → Point) (φ : Point → ℝ) (m : Point),
    Transverse g → ContDiff ℝ ∞ φ → Periodic φ →
    ∀ ε : ℝ, 0 < ε → ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L₀ ≤ L →
      |mean L e (fun M => Real.cos (smeared (fun x => g x + grad φ x + m) M)) -
          Real.exp (-(limitNormSq e g m / (2 * K)))| ≤ ε ∧
      |mean L e (fun M => Real.sin (smeared (fun x => g x + grad φ x + m) M))| ≤ ε

end

end Dimer3D
