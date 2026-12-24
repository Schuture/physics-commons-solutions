import Mathlib.Analysis.Normed.Algebra.MatrixExponential
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Probability.Distributions.Gaussian.Real
import Mathlib.Probability.Moments.Variance

/-!
# Conductance fluctuations of a disordered wire

A wire with `N` channels and length `s` is a product of `n` independent thin slabs. The transfer
matrix of one slab is `exp (√(s/n) X)`, where `X` is a centred Gaussian element of the Lie algebra
of the pseudo-unitary group `U(N,N)`. As `n → ∞` the product converges in law to the solution at
time `s` of the linear Itô equation `dM = dL M`, `M(0) = 1`, where `L` is the Brownian motion whose
unit-time increment is distributed as `X`. The covariances of `X` are those of

* the ideal orthogonal ensemble (Dyson index one, maximally isotropic increments);
* the weak-disorder limit of the Anderson model on a strip at fixed transverse hopping, for zero
  field (index one) and for a field that breaks time reversal (index two).

The conductance is the sum of the transmission eigenvalues, without spin factor.
-/

open Matrix MeasureTheory ProbabilityTheory Filter Topology

noncomputable section

namespace UCF

/-- The `2N` channels: `N` right-movers (left summand) and `N` left-movers (right summand). -/
abbrev Chan (N : ℕ) := Fin N ⊕ Fin N

/-- Complex matrices acting on the channels. -/
abbrev TransferMatrix (N : ℕ) := Matrix (Chan N) (Chan N) ℂ

/-- The flux form `diag(1, -1)`. A transfer matrix `M` conserves flux when
`Mᴴ * fluxForm * M = fluxForm`. -/
def fluxForm (N : ℕ) : TransferMatrix N := fromBlocks 1 0 0 (-1)

/-- Index set of the real Gaussian variables of one slab: one common variable (`none`), and for
each block `κ`, each pair `(i, j)` and each Boolean (real or imaginary part) one more variable.
Some of them are not used by some ensembles. -/
abbrev NoiseIndex (N : ℕ) := Option (Fin 3 × Fin N × Fin N × Bool)

/-- One sample of the real variables of a slab. -/
abbrev Noise (N : ℕ) := NoiseIndex N → ℝ

/-- The variables of a slab are independent standard real Gaussians. -/
def noiseLaw (N : ℕ) : Measure (Noise N) := Measure.pi fun _ => gaussianReal 0 1

/-- The standard complex Gaussian `(ξ + i η)/√2` in block `κ` at position `(i, j)`;
the expectation of its squared modulus is one. -/
def z {N : ℕ} (ξ : Noise N) (κ : Fin 3) : Matrix (Fin N) (Fin N) ℂ :=
  of fun i j => ((ξ (some (κ, i, j, false)) : ℂ) + ξ (some (κ, i, j, true)) * Complex.I) /
    (√2 : ℝ)

/-- Anti-Hermitian matrix with strict upper triangle taken from `u` and diagonal `i d`. -/
def antiHerm {N : ℕ} (d : Fin N → ℝ) (u : Matrix (Fin N) (Fin N) ℂ) : Matrix (Fin N) (Fin N) ℂ :=
  of fun i j => if i < j then u i j else if j < i then -star (u j i) else d i * Complex.I

/-- Symmetric matrix with strict upper triangle taken from `u` and diagonal `c * u i i`. -/
def symMat {N : ℕ} (c : ℝ) (u : Matrix (Fin N) (Fin N) ℂ) : Matrix (Fin N) (Fin N) ℂ :=
  of fun i j => if i < j then u i j else if j < i then u j i else c * u i i

/-- Entrywise multiplication by a real array of standard deviations. -/
def weigh {N : ℕ} (σ : Fin N → Fin N → ℝ) (u : Matrix (Fin N) (Fin N) ℂ) :
    Matrix (Fin N) (Fin N) ℂ :=
  of fun i j => σ i j * u i j

/-- Slab generator with forward block `a`, backward block `a'` and backscattering block `b`. -/
def generator {N : ℕ} (a b a' : Matrix (Fin N) (Fin N) ℂ) : TransferMatrix N :=
  fromBlocks a b bᴴ a'

/-- An ensemble: for every channel number, the slab generator as a function of the noise. -/
abbrev Ensemble := (N : ℕ) → Noise N → TransferMatrix N

/-- The ideal orthogonal ensemble. The entries of `a` have variance `1/N`, with independent
diagonal entries. The symmetric block `b` has variance `1/(N+1)` off the diagonal and `2/(N+1)`
on it. Time reversal fixes the lower blocks as complex conjugates of the upper ones. -/
def idealOrthogonal : Ensemble := fun N ξ =>
  let a := weigh (fun _ _ => 1 / √(N : ℝ))
    (antiHerm (fun i => ξ (some (0, i, i, false))) (z ξ 0))
  let b := weigh (fun _ _ => 1 / √((N : ℝ) + 1)) (symMat √2 (z ξ 1))
  generator a b (a.map star)

/-- Transverse phase `γ + 2πν/N` of channel `ν`. -/
def angle (N : ℕ) (γ : ℝ) (ν : Fin N) : ℝ := γ + 2 * Real.pi * (ν : ℝ) / N

/-- The dispersion relation of the clean strip at longitudinal wave number `k` and transverse
phase `θ`. -/
def dispersion (h₁ h₂ θ k : ℝ) : ℝ :=
  2 * Real.cos k + 2 * h₁ * Real.cos θ + 2 * h₂ * Real.cos (k - θ)

/-- Squared group velocity at energy `E` of either of the two waves with transverse phase `θ`. -/
def speedSq (E h₁ h₂ θ : ℝ) : ℝ :=
  4 * (1 + h₂ ^ 2 + 2 * h₂ * Real.cos θ) - (E - 2 * h₁ * Real.cos θ) ^ 2

/-- `speedSq` is the square of the derivative of the dispersion relation in `k`, on the energy
shell. -/
theorem speedSq_eq {E h₁ h₂ θ k : ℝ} (hE : dispersion h₁ h₂ θ k = E) :
    speedSq E h₁ h₂ θ = (-2 * Real.sin k - 2 * h₂ * Real.sin (k - θ)) ^ 2 := by
  subst hE
  have h : Real.cos θ = Real.cos k * Real.cos (k - θ) + Real.sin k * Real.sin (k - θ) := by
    rw [← Real.cos_sub]; congr 1; ring
  unfold speedSq dispersion
  linear_combination 8 * h₂ * h - 4 * Real.sin_sq_add_cos_sq k -
    4 * h₂ ^ 2 * Real.sin_sq_add_cos_sq (k - θ)

/-- Standard deviation `(N |v_μ| |v_ν|)^(-1/2)` of the entry that couples channels `μ` and `ν`
in the weak-disorder limit of the strip. -/
def stripDev (E h₁ h₂ γ : ℝ) (N : ℕ) (μ ν : Fin N) : ℝ :=
  1 / √((N : ℝ) * √(speedSq E h₁ h₂ (angle N γ μ)) * √(speedSq E h₁ h₂ (angle N γ ν)))

/-- The strip at zero field (Dyson index one). One common real Gaussian drives all diagonal
entries of the forward block, and all entries of the symmetric block `b`, diagonal included,
have squared modulus of mean `1/(N |v_μ| |v_ν|)`. -/
def stripOrthogonal (E h₁ h₂ : ℝ) : Ensemble := fun N ξ =>
  let σ := stripDev E h₁ h₂ 0 N
  let a := weigh σ (antiHerm (fun _ => ξ none) (z ξ 0))
  let b := weigh σ (symMat 1 (z ξ 1))
  generator a b (a.map star)

/-- The strip in the field `γ = π/(2N)` (Dyson index two). The blocks `a`, `a'`, `b` are
independent, except that one common real Gaussian drives the diagonals of `a` and `a'` with
opposite signs. -/
def stripUnitary (E h₁ h₂ : ℝ) : Ensemble := fun N ξ =>
  let σ := stripDev E h₁ h₂ (Real.pi / (2 * N)) N
  generator (weigh σ (antiHerm (fun _ => ξ none) (z ξ 0))) (weigh σ (z ξ 1))
    (weigh σ (antiHerm (fun _ => -ξ none) (z ξ 2)))

/-- Transfer matrix of `n` slabs in series, each of strength `τ`; later slabs multiply on the
left. -/
def wire {N : ℕ} (X : Noise N → TransferMatrix N) (τ : ℝ) :
    (n : ℕ) → (Fin n → Noise N) → TransferMatrix N
  | 0, _ => 1
  | n + 1, ω => NormedSpace.exp (τ • X (ω (Fin.last n))) * wire X τ n fun j => ω j.castSucc

/-- Conductance `Tr (t* t)` of a transfer matrix. The transmission eigenvalues are the
eigenvalues of `(M₊₊ M₊₊ᴴ)⁻¹`. -/
def conductance {N : ℕ} (M : TransferMatrix N) : ℝ :=
  ((M.toBlocks₁₁ * M.toBlocks₁₁ᴴ)⁻¹).trace.re

/-- Variance of the conductance of a wire of length `s` with `N` channels, made of `n`
independent slabs of length `s/n`. -/
def conductanceVariance (X : Ensemble) (s : ℝ) (N n : ℕ) : ℝ :=
  Var[fun ω => conductance (wire (X N) √(s / n) n ω); Measure.pi fun _ : Fin n => noiseLaw N]

/-- At each fixed length the variance is bounded uniformly in the channel number. -/
def BoundedFluctuations (X : Ensemble) : Prop :=
  ∀ s : ℝ, 0 < s → ∃ C : ℝ, ∀ N : ℕ, ∀ᶠ n in atTop, conductanceVariance X s N n ≤ C

/-- At each fixed length `s > 0` the variance tends to `F s`: first `n → ∞` (continuum limit),
then `N → ∞`. -/
def HasVarianceProfile (X : Ensemble) (F : ℝ → ℝ) : Prop :=
  ∀ s : ℝ, 0 < s → ∀ ε : ℝ, 0 < ε →
    ∀ᶠ N in atTop, ∀ᶠ n in atTop, |conductanceVariance X s N n - F s| ≤ ε

/-- The iterated limit of the variance is `c`: continuum limit, then `N → ∞` at fixed `s`, then
`s → ∞`. The existence of the limit over `N` at each `s` is part of the statement. -/
def UniversalFluctuations (X : Ensemble) (c : ℝ) : Prop :=
  ∃ F : ℝ → ℝ, HasVarianceProfile X F ∧ Tendsto F atTop (𝓝 c)

/-- The predicted variance at length `s` (in mean free paths) in the ideal orthogonal ensemble. -/
def idealProfile (s : ℝ) : ℝ := 2 / 15 * (1 - (1 + 6 * s) / (1 + s) ^ 6)

/-- Hopping parameters and energies for which all channels of the clean strip are open. -/
def Admissible (E h₁ h₂ : ℝ) : Prop := E ≠ 0 ∧ 0 < h₁ ∧ 0 < h₂ ∧ |E| + 2 * h₁ + 2 * h₂ < 2

/-- Bounded fluctuations in the ideal orthogonal ensemble. -/
def IdealBounded : Prop := BoundedFluctuations idealOrthogonal

/-- Bounded fluctuations in the zero-field strip, for all admissible parameters. -/
def StripBounded : Prop :=
  ∀ E h₁ h₂ : ℝ, Admissible E h₁ h₂ → BoundedFluctuations (stripOrthogonal E h₁ h₂)

/-- The universal value `2/15` in the ideal orthogonal ensemble. -/
def IdealLimit : Prop := UniversalFluctuations idealOrthogonal (2 / 15)

/-- The variance at every length in the ideal orthogonal ensemble. -/
def IdealFormula : Prop := HasVarianceProfile idealOrthogonal idealProfile

/-- In the zero-field strip the variance has a large-`N` limit at every length. -/
def StripProfile : Prop :=
  ∀ E h₁ h₂ : ℝ, Admissible E h₁ h₂ → ∃ F : ℝ → ℝ, HasVarianceProfile (stripOrthogonal E h₁ h₂) F

/-- The universal value `1/15` in the strip without time reversal. -/
def StripUnitaryLimit : Prop :=
  ∀ E h₁ h₂ : ℝ, Admissible E h₁ h₂ → UniversalFluctuations (stripUnitary E h₁ h₂) (1 / 15)

/-- The universal value `2/15` in the zero-field strip. -/
def StripOrthogonalLimit : Prop :=
  ∀ E h₁ h₂ : ℝ, Admissible E h₁ h₂ → UniversalFluctuations (stripOrthogonal E h₁ h₂) (2 / 15)

/-- The full target: the strip at fixed hopping in both symmetry classes. -/
def StripLimits : Prop := StripOrthogonalLimit ∧ StripUnitaryLimit

/-- Convention check: an empty wire transmits every channel, and the generators of the ideal
ensemble conserve flux. -/
def Convention : Prop :=
  (∀ N : ℕ, conductance (1 : TransferMatrix N) = N) ∧
    ∀ (N : ℕ) (ξ : Noise N),
      (idealOrthogonal N ξ)ᴴ * fluxForm N + fluxForm N * idealOrthogonal N ξ = 0

end UCF
