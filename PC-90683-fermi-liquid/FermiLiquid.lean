import Mathlib.Analysis.Analytic.Basic
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.SpecialFunctions.Complex.Log
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Measure.Haar.InnerProductSpace
import Mathlib.Topology.UniformSpace.LocallyUniformConvergence

/-!
Weakly interacting spin-1/2 fermions in three space dimensions with a spherical Fermi
surface, at temperature `T`, in units `2m = μ = 1`.

The Grassmann integral with weight `exp (g ∫ ψ̄↑ψ↑ψ̄↓ψ↓ + δ ∫ (ψ̄↑ψ↑ + ψ̄↓ψ↓))` is written
out through its finite determinants, so no Grassmann algebra is needed.
-/

namespace FermiLiquid

open MeasureTheory Filter Topology Metric
open scoped BigOperators Nat

noncomputable section

/-- Spatial momenta, and also spatial positions. -/
abbrev Space := EuclideanSpace ℝ (Fin 3)

/-- A point `(t, x)` in imaginary time and space. -/
abbrev Point := ℝ × Space

/-- The fermionic Matsubara frequency `π T (2 n + 1)`. The two frequencies nearest to zero
are `n = 0` and `n = -1`. -/
def freq (T : ℝ) (n : ℤ) : ℝ := Real.pi * T * (2 * n + 1)

/-- The dispersion relation `e(k) = |k|² - 1`. The Fermi surface is the unit sphere. -/
def disp (k : Space) : ℝ := ‖k‖ ^ 2 - 1

/-- The free propagator in momentum space with a Gaussian ultraviolet cutoff,
`exp (-(k₀² + e(k)²)) / (i k₀ - e(k))`. -/
def freeHat (T : ℝ) (n : ℤ) (k : Space) : ℂ :=
  (Real.exp (-(freq T n ^ 2 + disp k ^ 2)) : ℂ) / (Complex.I * freq T n - disp k)

/-- The plane wave `exp (i (k · x - k₀ t))` at `z = (t, x)`. -/
def wave (T : ℝ) (n : ℤ) (k : Space) (z : Point) : ℂ :=
  Complex.exp (Complex.I * ((inner ℝ k z.2 - freq T n * z.1 : ℝ) : ℂ))

/-- `T ∑_{k₀} ∫ d³k / (2π)³ exp (i (k · x - k₀ t)) F(k₀, k)`. -/
def fromMomentum (T : ℝ) (F : ℤ → Space → ℂ) (z : Point) : ℂ :=
  (T : ℂ) * ∑' n : ℤ, ∫ k : Space, wave T n k z * F n k / (2 * Real.pi : ℂ) ^ 3

/-- The free propagator `⟨ψ(z) ψ̄(0)⟩` in position space. It is a smooth function of `z`,
because the cutoff also acts on the frequency. -/
def propagator (T : ℝ) (z : Point) : ℂ := fromMomentum T (freeHat T) z

/-- The space-time box `[0, 1/T) × [-L, L]³` to which the interaction is restricted. -/
def box (T L : ℝ) : Set Point := Set.Ico 0 (1 / T) ×ˢ {x : Space | ∀ i, |x i| ≤ L}

/-- The Gaussian expectation of `∏ᵢ ψ(xᵢ) ψ̄(yᵢ)` for one spin, by Wick's theorem. -/
def wick (T : ℝ) {ι : Type} [Fintype ι] [DecidableEq ι] (x y : ι → Point) : ℂ :=
  Matrix.det (Matrix.of fun i j => propagator T (x i - y j))

/-- External fields: `X i = (x, y)` stands for `ψ(x) ψ̄(y)`. -/
abbrev External (a : ℕ) := Fin a → Point × Point

variable {a b : ℕ}

/-- The contribution of `n` quartic vertices at the points `z`, of `p` spin-up quadratic
vertices at `u` and of `q` spin-down quadratic vertices at `v`, integrated over the box,
with spin-up external fields `X` and spin-down external fields `Y`. -/
def vertexIntegral (T L : ℝ) (X : External a) (Y : External b) (n p q : ℕ) : ℂ :=
  ∫ z in Set.univ.pi (fun _ : Fin n => box T L),
    ∫ u in Set.univ.pi (fun _ : Fin p => box T L),
      ∫ v in Set.univ.pi (fun _ : Fin q => box T L),
        wick T (Sum.elim (fun i => (X i).1) (Sum.elim z u))
          (Sum.elim (fun i => (X i).2) (Sum.elim z u)) *
        wick T (Sum.elim (fun i => (Y i).1) (Sum.elim z v))
          (Sum.elim (fun i => (Y i).2) (Sum.elim z v))

/-- The Grassmann integral of the external fields against the interacting weight. The
quartic vertex `ψ̄↑ψ↑ψ̄↓ψ↓ = (ψ↑ψ̄↑)(ψ↓ψ̄↓)` enters with `g` and the quadratic vertex
`ψ̄ψ = -ψψ̄` with `-δ`. -/
def unnormalized (T L : ℝ) (δ g : ℂ) (X : External a) (Y : External b) : ℂ :=
  ∑' m : ℕ × ℕ × ℕ, g ^ m.1 / (m.1 ! : ℂ) *
    ((-δ) ^ m.2.1 / (m.2.1 ! : ℂ)) * ((-δ) ^ m.2.2 / (m.2.2 ! : ℂ)) *
    vertexIntegral T L X Y m.1 m.2.1 m.2.2

/-- The partition function, normalized to one for the free theory. -/
def partition (T L : ℝ) (δ g : ℂ) : ℂ :=
  unnormalized T L δ g (Fin.elim0 : External 0) (Fin.elim0 : External 0)

/-- The normalized correlation function `⟨∏ᵢ ψ↑(xᵢ) ψ̄↑(yᵢ) ∏ⱼ ψ↓(x'ⱼ) ψ̄↓(y'ⱼ)⟩`. -/
def correlation (T L : ℝ) (δ g : ℂ) (X : External a) (Y : External b) : ℂ :=
  unnormalized T L δ g X Y / partition T L δ g

/-- The two-point function `⟨ψ↑(z) ψ̄↑(0)⟩`. -/
def twoPoint (T L : ℝ) (δ g : ℂ) (z : Point) : ℂ :=
  correlation T L δ g (fun _ : Fin 1 => (z, 0)) (Fin.elim0 : External 0)

/-- With the quadratic term `δ g`, all correlation functions have infinite-volume limits
that are analytic for `‖g‖ < r`. The convergence is locally uniform in `g`, and on every
compact set of couplings the partition function has no zero in large boxes. -/
def HasAnalyticLimit (T r : ℝ) (δ : ℂ → ℂ) : Prop :=
  (∀ s ⊆ ball (0 : ℂ) r, IsCompact s → ∀ᶠ L : ℝ in atTop, ∀ g ∈ s, partition T L (δ g) g ≠ 0) ∧
  ∀ (a b : ℕ) (X : External a) (Y : External b), ∃ S : ℂ → ℂ,
    AnalyticOnNhd ℂ S (ball 0 r) ∧
    TendstoLocallyUniformlyOn (fun (L : ℝ) g => correlation T L (δ g) g X Y) S atTop (ball 0 r)

/-- The full propagator with two-point vertex function `Γ`: `C / (1 - C Γ)`, that is
`1 / (C⁻¹ - Γ)`. -/
def dressed (T : ℝ) (Γ : ℤ → Space → ℂ) (n : ℤ) (k : Space) : ℂ :=
  freeHat T n k / (1 - freeHat T n k * Γ n k)

/-- The renormalized theory exists for `‖g‖ < r`. Here `δ g` is the counterterm and `Γ g` is
the two-point vertex function, so `Γ g - δ g` is the self-energy. The counterterm is fixed by
the condition that the mean of `Γ` over the two lowest frequencies vanishes on the Fermi
surface, and it is the branch with `δ 0 = 0`. -/
structure Renormalized (T r : ℝ) (δ : ℂ → ℂ) (Γ : ℂ → ℤ → Space → ℂ) : Prop where
  counterterm_analytic : AnalyticOnNhd ℂ δ (ball 0 r)
  counterterm_zero : δ 0 = 0
  limit : HasAnalyticLimit T r δ
  vertex_analytic : ∀ n k, AnalyticOnNhd ℂ (fun g => Γ g n k) (ball 0 r)
  vertex_continuous : ∀ g ∈ ball (0 : ℂ) r, ∀ n, Continuous (Γ g n)
  vertex_bounded : ∀ g ∈ ball (0 : ℂ) r, ∃ B : ℝ, ∀ n k, ‖Γ g n k‖ ≤ B
  no_pole : ∀ g ∈ ball (0 : ℂ) r, ∀ n k, 1 - freeHat T n k * Γ g n k ≠ 0
  two_point : ∀ g ∈ ball (0 : ℂ) r, ∀ z,
    Tendsto (fun L : ℝ => twoPoint T L (δ g) g z) atTop (𝓝 (fromMomentum T (dressed T (Γ g)) z))
  condition : ∀ g ∈ ball (0 : ℂ) r, ∀ k : Space, ‖k‖ = 1 → Γ g 0 k + Γ g (-1) k = 0

/-- The derivative in the frequency: the difference quotient over one Matsubara step. -/
def freqDiff (T : ℝ) (F : ℤ → Space → ℂ) (n : ℤ) (k : Space) : ℂ :=
  (F (n + 1) k - F n k) / (2 * Real.pi * T : ℂ)

/-- All second derivatives of `F` in frequency and momentum exist and are at most `K`. -/
def SecondDerivativesBounded (T K : ℝ) (F : ℤ → Space → ℂ) : Prop :=
  ∀ n, ContDiff ℝ 2 (F n) ∧ ∀ k,
    ‖iteratedFDeriv ℝ 2 (F n) k‖ ≤ K ∧
    ‖fderiv ℝ (freqDiff T F n) k‖ ≤ K ∧
    ‖freqDiff T (freqDiff T F) n k‖ ≤ K

/-- The momentum-dependent part of the self-energy at second order in `g`:
the Fourier transform of `-C(z)² C(-z)`. -/
def sunset (T : ℝ) (n : ℤ) (k : Space) : ℂ :=
  -∫ z in Set.Ico 0 (1 / T) ×ˢ (Set.univ : Set Space),
    (wave T n k z)⁻¹ * propagator T z ^ 2 * propagator T (-z)

/-- The second derivatives of the second-order self-energy are bounded uniformly in the
temperature. -/
def SecondOrderRegularity : Prop :=
  ∃ T₀ K : ℝ, 0 < T₀ ∧ 0 < K ∧ ∀ T ∈ Set.Ioc 0 T₀, SecondDerivativesBounded T K (sunset T)

/-- Without any counterterm the interacting theory is analytic for `‖g‖ < c T ^ p`. -/
def UnrenormalizedDomain (p : ℝ) : Prop :=
  ∃ T₀ c : ℝ, 0 < T₀ ∧ 0 < c ∧ ∀ T ∈ Set.Ioc 0 T₀, HasAnalyticLimit T (c * T ^ p) (fun _ => 0)

/-- The renormalized theory exists for `‖g‖ < c T ^ ε`, for every positive power `ε`. -/
def EveryPowerDomain : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ T₀ c : ℝ, 0 < T₀ ∧ 0 < c ∧ ∀ T ∈ Set.Ioc 0 T₀,
    ∃ δ Γ, Renormalized T (c * T ^ ε) δ Γ

/-- The renormalized theory exists for `‖g‖ |log T| < K`. -/
def LogDomain : Prop :=
  ∃ T₀ K : ℝ, 0 < T₀ ∧ T₀ < 1 ∧ 0 < K ∧ ∀ T ∈ Set.Ioc 0 T₀,
    ∃ δ Γ, Renormalized T (K / |Real.log T|) δ Γ

/-- Salmhofer's criterion in three dimensions: in the domain `‖g‖ |log T| < K` the
renormalized theory exists, and the self-energy `Γ g - δ g`, its first derivatives at the
Fermi surface and all its second derivatives have bounds that do not depend on `T` or `g`. -/
def FermiLiquidCriterion : Prop :=
  ∃ T₀ K K₀ K₁ K₂ : ℝ, 0 < T₀ ∧ T₀ < 1 ∧ 0 < K ∧ 0 < K₀ ∧ 0 < K₁ ∧ 0 < K₂ ∧
    ∀ T ∈ Set.Ioc 0 T₀, ∃ δ Γ, Renormalized T (K / |Real.log T|) δ Γ ∧
      ∀ g ∈ ball (0 : ℂ) (K / |Real.log T|),
        (∀ n k, ‖Γ g n k - δ g‖ ≤ K₀) ∧
        (∀ k : Space, ‖k‖ = 1 →
          ‖freqDiff T (Γ g) 0 k‖ ≤ K₁ ∧ ‖fderiv ℝ (Γ g 0) k‖ ≤ K₁) ∧
        SecondDerivativesBounded T K₂ (Γ g)

/-- Conventions: the propagator is antiperiodic in imaginary time with antiperiod `1/T`, the
free partition function is one, and the free two-point function is the propagator. -/
def FreeConvention : Prop :=
  ∀ T : ℝ, 0 < T →
    (∀ (t : ℝ) (x : Space), propagator T (t + 1 / T, x) = -propagator T (t, x)) ∧
    ∀ L : ℝ, partition T L 0 0 = 1 ∧ ∀ z : Point, twoPoint T L 0 0 z = propagator T z

end

end FermiLiquid
