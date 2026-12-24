import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-!
The random-field XY model on the cubic torus `(ℤ/L)³`.

Spins and field directions are unit vectors in the plane, written through their angles:
`S_x = (cos θ_x, sin θ_x)` and `n_x = (cos φ_x, sin φ_x)`, so `S_x · S_y = cos (θ_x - θ_y)`.
Every integral is over a finite product of circles and every integrand is bounded.
Infinite-volume statements are written as inequalities that hold for all large `L`.
-/

namespace RFXY

open MeasureTheory
open scoped BigOperators

/-! ### The model -/

/-- Sites of the cubic torus of side `L`. -/
abbrev Site (L : ℕ) := Fin 3 → ZMod L

/-- One angle for every site. Used for spins and for field directions. -/
abbrev Angles (L : ℕ) := Site L → ℝ

/-- The lattice unit vector `eᵢ`. -/
def unit {L : ℕ} (i : Fin 3) : Site L := Pi.single i 1

/-- The class in the torus of a point of `ℤ³`. -/
def toTorus (L : ℕ) (x : Fin 3 → ℤ) : Site L := fun i => (x i : ZMod L)

/-- The maximum norm of a point of `ℤ³`. -/
def supNorm (x : Fin 3 → ℤ) : ℕ := Finset.univ.sup fun i => (x i).natAbs

noncomputable section

/-- The uniform probability measure on angles in `(0, 2π]`. -/
def angleMeasure : Measure ℝ :=
  (ENNReal.ofReal (2 * Real.pi))⁻¹ • volume.restrict (Set.Ioc 0 (2 * Real.pi))

/-- Independent uniform angles at all sites. -/
def uniformAngles (L : ℕ) [NeZero L] : Measure (Angles L) :=
  Measure.pi fun _ => angleMeasure

/-- The energy `-∑ S_x · S_y - H ∑ n_x · S_x`, the first sum over the edges `{x, x + eᵢ}`.
For `L ≥ 3` every nearest-neighbour edge occurs exactly once. -/
def energy {L : ℕ} [NeZero L] (H : ℝ) (φ θ : Angles L) : ℝ :=
  -(∑ x : Site L, ∑ i, Real.cos (θ x - θ (x + unit i))) - H * ∑ x : Site L, Real.cos (φ x - θ x)

/-- The partition function in the field with directions `φ`. -/
def partition {L : ℕ} [NeZero L] (β H : ℝ) (φ : Angles L) : ℝ :=
  ∫ θ, Real.exp (-β * energy H φ θ) ∂uniformAngles L

/-- The Gibbs expectation of `F` in the field with directions `φ`. -/
def gibbs {L : ℕ} [NeZero L] (β H : ℝ) (φ : Angles L) (F : Angles L → ℝ) : ℝ :=
  (∫ θ, F θ * Real.exp (-β * energy H φ θ) ∂uniformAngles L) / partition β H φ

/-- The Gibbs expectation of `F` averaged over the field directions. -/
def quenched (L : ℕ) [NeZero L] (β H : ℝ) (F : Angles L → ℝ) : ℝ :=
  ∫ φ, gibbs β H φ F ∂uniformAngles L

/-- The two-point function `G_L(x) = E⟨S_0 · S_x⟩`. -/
def corr (L : ℕ) [NeZero L] (β H : ℝ) (x : Fin 3 → ℤ) : ℝ :=
  quenched L β H fun θ => Real.cos (θ 0 - θ (toTorus L x))

/-- The block `{0, …, ℓ-1}³`. -/
def block (ℓ : ℕ) : Finset (Fin 3 → ℤ) :=
  Fintype.piFinset fun _ => Finset.Ico (0 : ℤ) ℓ

/-- `E⟨|ℓ⁻³ ∑_{x ∈ block} S_x|²⟩`, the mean square magnetization of a block. -/
def blockMoment (L : ℕ) [NeZero L] (β H : ℝ) (ℓ : ℕ) : ℝ :=
  quenched L β H fun θ =>
    ((∑ x ∈ block ℓ, Real.cos (θ (toTorus L x))) ^ 2 +
      (∑ x ∈ block ℓ, Real.sin (θ (toTorus L x))) ^ 2) / (ℓ : ℝ) ^ 6

/-- `ℓ⁻³ ∑_{x ∈ block} G_L(x)²`, the mean square of the two-point function over a block. -/
def corrMeanSquare (L : ℕ) [NeZero L] (β H : ℝ) (ℓ : ℕ) : ℝ :=
  (∑ x ∈ block ℓ, corr L β H x ^ 2) / (ℓ : ℝ) ^ 3

/-! ### Statements -/

/-- Normalization: `G_L(0) = 1` and `|G_L| ≤ 1`. -/
def Convention : Prop :=
  ∀ (L : ℕ) [NeZero L] (β H : ℝ), corr L β H 0 = 1 ∧ ∀ x, |corr L β H x| ≤ 1

/-- The block magnetization decays: at every temperature and field strength its mean square is
at most `C ℓ^(-γ)`, uniformly in the volume. -/
def BlockDecay (γ : ℝ) : Prop :=
  ∀ β H : ℝ, 0 < β → 0 < H → ∃ C : ℝ, 0 < C ∧ ∀ ℓ : ℕ, 1 ≤ ℓ →
    ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], L₀ ≤ L → blockMoment L β H ℓ ≤ C * (ℓ : ℝ) ^ (-γ)

/-- The two-point function decays in mean square: at every temperature and field strength the
average of `G²` over a block of side `ℓ` is at most `C ℓ^(-γ)`. -/
def MeanSquareDecay (γ : ℝ) : Prop :=
  ∀ β H : ℝ, 0 < β → 0 < H → ∃ C : ℝ, 0 < C ∧ ∀ ℓ : ℕ, 1 ≤ ℓ →
    ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], L₀ ≤ L → corrMeanSquare L β H ℓ ≤ C * (ℓ : ℝ) ^ (-γ)

/-- Order below the length `c H^(-a)`: for weak field and low enough temperature, with a
threshold that may depend on the field, `G ≥ 1/2` at all distances up to `c H^(-a)`. -/
def Coherence (a : ℝ) : Prop :=
  ∃ c H₀ : ℝ, 0 < c ∧ 0 < H₀ ∧ ∀ H : ℝ, 0 < H → H < H₀ → ∃ β₀ : ℝ, 0 < β₀ ∧ ∀ β : ℝ, β₀ ≤ β →
    ∀ x : Fin 3 → ℤ, (supNorm x : ℝ) ≤ c * H ^ (-a) →
      ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], L₀ ≤ L → 1 / 2 ≤ corr L β H x

/-- At every temperature and field strength `G(x) → 0` as `|x| → ∞`, at every point and not
only on average. -/
def Vanishing : Prop :=
  ∀ β H : ℝ, 0 < β → 0 < H → ∀ ε : ℝ, 0 < ε → ∃ R : ℕ, ∀ x : Fin 3 → ℤ, R ≤ supNorm x →
    ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], L₀ ≤ L → |corr L β H x| ≤ ε

/-- At every temperature and field strength `|G(x)| ≤ C |x|^(-γ)` for some `γ > 0`. -/
def PowerUpper : Prop :=
  ∀ β H : ℝ, 0 < β → 0 < H → ∃ C γ : ℝ, 0 < C ∧ 0 < γ ∧ ∀ x : Fin 3 → ℤ, x ≠ 0 →
    ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], L₀ ≤ L → |corr L β H x| ≤ C * (supNorm x : ℝ) ^ (-γ)

/-- Exponential decay of the two-point function at one pair `(β, H)`. -/
def ExpDecayAt (β H : ℝ) : Prop :=
  ∃ C m : ℝ, 0 < C ∧ 0 < m ∧ ∀ x : Fin 3 → ℤ,
    ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], L₀ ≤ L → |corr L β H x| ≤ C * Real.exp (-m * supNorm x)

/-- Exponential decay at some points with arbitrarily weak field and arbitrarily low
temperature. -/
def WeakFieldSRO : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ β H : ℝ, 1 / ε < β ∧ 0 < H ∧ H < ε ∧ ExpDecayAt β H

/-- Short-range order: exponential decay at every temperature and every field strength. -/
def SRO : Prop := ∀ β H : ℝ, 0 < β → 0 < H → ExpDecayAt β H

/-- Quasi-long-range order: at some temperature and field strength the two-point function is
bounded below by a power of the distance. -/
def QLRO : Prop :=
  ∃ β H C c : ℝ, 0 < β ∧ 0 < H ∧ 0 < C ∧ 0 < c ∧ ∀ x : Fin 3 → ℤ, x ≠ 0 →
    ∃ L₀ : ℕ, ∀ (L : ℕ) [NeZero L], L₀ ≤ L → C * (supNorm x : ℝ) ^ (-c) ≤ corr L β H x

end

end RFXY
