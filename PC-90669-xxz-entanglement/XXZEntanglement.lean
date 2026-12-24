import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.Normed.Algebra.MatrixExponential
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic

/-!
Entanglement growth after the Néel quench in the spin-1/2 XXZ chain.

The chain is finite and open, so all states and matrices are finite. The infinite chain is
reached by `∀ᶠ N in atTop`, at a fixed time and with the cuts in the middle of the chain.
The second half of the file defines the right-hand side of the Alba-Calabrese formula.
-/

namespace XXZ

open scoped BigOperators Matrix
open Filter

noncomputable section

/-! ### The chain -/

/-- Spin configurations of `n` sites. `true` is spin up. -/
abbrev Config (n : ℕ) := Fin n → Bool

/-- The eigenvalue `±1/2` of `S^z`. -/
def sz (b : Bool) : ℝ := if b then 1 / 2 else -1 / 2

/-- `(S⁺_i S⁻_j + S⁻_i S⁺_j) / 2 + Δ (S^z_i S^z_j - 1/4)` in the configuration basis. The
first term exchanges two opposite spins with amplitude `1/2`. -/
def bond {n : ℕ} (Δ : ℝ) (i j : Fin n) : Matrix (Config n) (Config n) ℝ := fun σ τ =>
  (if σ i ≠ σ j ∧ τ = σ ∘ Equiv.swap i j then 1 / 2 else 0) +
  (if σ = τ then Δ * (sz (σ i) * sz (σ j) - 1 / 4) else 0)

/-- The XXZ Hamiltonian of the open chain with `n` sites. Every bond occurs once. -/
def hamiltonian (n : ℕ) (Δ : ℝ) : Matrix (Config n) (Config n) ℝ :=
  ∑ i : Fin n, ∑ j : Fin n, if i.val + 1 = j.val then bond Δ i j else 0

/-- The Néel configuration, up on the sites `0, 2, 4, …`. -/
def neel (n : ℕ) : Config n := fun i => decide (i.val % 2 = 0)

/-- The state `exp (-i t H) |Néel⟩`. -/
def evolved (n : ℕ) (Δ t : ℝ) : Config n → ℂ :=
  NormedSpace.exp ((-(Complex.I * t)) • (hamiltonian n Δ).map (fun x : ℝ => (x : ℂ))) *ᵥ
    Pi.single (neel n) 1

/-! ### Reduced state and entropy -/

/-- The configuration equal to `a` on the sites in `A` and to `b` on the other sites. -/
def glue {n : ℕ} (A : Fin n → Prop) [DecidablePred A]
    (a : {i // A i} → Bool) (b : {i // ¬ A i} → Bool) : Config n :=
  fun i => if h : A i then a ⟨i, h⟩ else b ⟨i, h⟩

/-- The partial trace of `|ψ⟩⟨ψ|` over the sites outside `A`. -/
def reduced {n : ℕ} (A : Fin n → Prop) [DecidablePred A] (ψ : Config n → ℂ) :
    Matrix ({i // A i} → Bool) ({i // A i} → Bool) ℂ :=
  fun a a' => ∑ b : {i // ¬ A i} → Bool, ψ (glue A a b) * star (ψ (glue A a' b))

/-- A reduced state is Hermitian. -/
theorem reduced_isHermitian {n : ℕ} (A : Fin n → Prop) [DecidablePred A] (ψ : Config n → ℂ) :
    (reduced A ψ).IsHermitian := by
  ext a a'
  simp [reduced, Matrix.conjTranspose_apply, mul_comm]

/-- The von Neumann entropy `-Tr ρ ln ρ` of the reduced state on `A`, from its eigenvalues.
`Real.negMulLog x = -x ln x`, with value `0` at `x = 0`. -/
def entropy {n : ℕ} (A : Fin n → Prop) [DecidablePred A] (ψ : Config n → ℂ) : ℝ :=
  ∑ k, Real.negMulLog ((reduced_isHermitian A ψ).eigenvalues k)

/-- Entropy at time `t` of the left half of the open chain with `2 N` sites. There is one cut. -/
def halfEntropy (Δ : ℝ) (N : ℕ) (t : ℝ) : ℝ :=
  entropy (fun i : Fin (2 * N) => i.val < N) (evolved (2 * N) Δ t)

/-- Entropy at time `t` of `ℓ` consecutive sites with `N` further sites on each side. -/
def intervalEntropy (Δ : ℝ) (ℓ N : ℕ) (t : ℝ) : ℝ :=
  entropy (fun i : Fin (2 * N + ℓ) => N ≤ i.val ∧ i.val < N + ℓ) (evolved (2 * N + ℓ) Δ t)

/-! ### Root densities of the stationary state -/

/-- The number `η > 0` with `cosh η = Δ`, for `Δ > 1`. -/
def etaParam (Δ : ℝ) : ℝ := Real.log (Δ + √(Δ ^ 2 - 1))

/-- `a_n(x) = (1/π) sinh(n η) / (cosh(n η) - cos 2x)`. -/
def kernel (Δ : ℝ) (n : ℕ) (x : ℝ) : ℝ :=
  Real.sinh (n * etaParam Δ) / (Real.cosh (n * etaParam Δ) - Real.cos (2 * x)) / Real.pi

/-- `a_{nm} = (1 - δ_{nm}) a_{|n-m|} + 2 a_{|n-m|+2} + … + 2 a_{n+m-2} + a_{n+m}`, for
`n, m ≥ 1`. Here `max n m - min n m = |n - m|`. -/
def pairKernel (Δ : ℝ) (n m : ℕ) (x : ℝ) : ℝ :=
  (if n = m then 0 else kernel Δ (max n m - min n m) x) +
  2 * ∑ j ∈ Finset.range (min n m - 1), kernel Δ (max n m - min n m + 2 * (j + 1)) x +
  kernel Δ (n + m) x

/-- `T(z) = -(1/2) cot z (2 cos 2z - 1 - cosh 2η)`. -/
def auxT (Δ : ℝ) (z : ℂ) : ℂ :=
  -(1 / 2) * (Complex.cos z / Complex.sin z) *
    (2 * Complex.cos (2 * z) - 1 - Complex.cosh (2 * etaParam Δ))

/-- The ratio `η_n` of hole to particle density in the stationary state, continued to complex
rapidity: `η_0 = 0`, the explicit `η_1` of the Néel state, and
`η_{n+2}(z) = η_{n+1}(z + iη/2) η_{n+1}(z - iη/2) / (1 + η_n(z)) - 1`. -/
def holeRatio (Δ : ℝ) : ℕ → ℂ → ℂ
  | 0, _ => 0
  | 1, z => -1 + auxT Δ (z + Complex.I * etaParam Δ / 2) * auxT Δ (z - Complex.I * etaParam Δ / 2) /
      (1 / 4 * Complex.sin (2 * z + 2 * Complex.I * etaParam Δ) *
        Complex.sin (2 * z - 2 * Complex.I * etaParam Δ))
  | n + 2, z => holeRatio Δ (n + 1) (z + Complex.I * etaParam Δ / 2) *
      holeRatio Δ (n + 1) (z - Complex.I * etaParam Δ / 2) / (1 + holeRatio Δ n z) - 1

/-- The filling `1 / (1 + η_n(x))` at real rapidity. -/
def filling (Δ : ℝ) (n : ℕ) (x : ℝ) : ℝ := (1 + (holeRatio Δ n x).re)⁻¹

/-- `f` solves `f_n(x) + ∑_{m ≥ 1} ∫ a_{nm}(x - y) f_m(y) / (1 + η_m(y)) dy = g_n(x)` over
`[-π/2, π/2]` for all `n ≥ 1`. The two regularity conditions make the sum absolutely convergent
and the solution unique. The value `f 0` plays no role. -/
def IsDressing (Δ : ℝ) (g f : ℕ → ℝ → ℝ) : Prop :=
  (∀ n, 1 ≤ n → Continuous (f n)) ∧
  (Summable fun m : ℕ => (m : ℝ) * ∫ y in (-(Real.pi / 2))..(Real.pi / 2),
    |f m y| * filling Δ m y) ∧
  ∀ n, 1 ≤ n → ∀ x : ℝ,
    f n x + ∑' m : ℕ, (∫ y in (-(Real.pi / 2))..(Real.pi / 2),
      pairKernel Δ n (m + 1) (x - y) * f (m + 1) y * filling Δ (m + 1) y) = g n x

/-- `ε_n'(x)`, the derivative of the bare energy
`ε_n(x) = -sinh η sinh(n η) / (cosh(n η) - cos 2x)`. -/
def bareEnergyDeriv (Δ : ℝ) (n : ℕ) (x : ℝ) : ℝ :=
  Real.sinh (etaParam Δ) * Real.sinh (n * etaParam Δ) * (2 * Real.sin (2 * x)) /
    (Real.cosh (n * etaParam Δ) - Real.cos (2 * x)) ^ 2

/-- The Yang-Yang entropy density `ρᵗ ln ρᵗ - ρ ln ρ - ρʰ ln ρʰ`, where `ρ = ρᵗ / (1 + η_n)` is
the density of particles, `ρʰ = ρᵗ - ρ` that of holes, and `r = ρᵗ`. -/
def yangYang (Δ : ℝ) (r : ℕ → ℝ → ℝ) (n : ℕ) (x : ℝ) : ℝ :=
  Real.negMulLog (r n x * filling Δ n x) + Real.negMulLog (r n x * (1 - filling Δ n x)) -
    Real.negMulLog (r n x)

/-- The group velocity `v_n = e_n' / (2 π ρᵗ_n)`. -/
def velocity (r e : ℕ → ℝ → ℝ) (n : ℕ) (x : ℝ) : ℝ := e n x / (2 * Real.pi * r n x)

/-- The contribution of strings of length `n` to the entropy per site of an interval of length
`ℓ` at time `ζ ℓ`: the integral of `s_n(x) min(2 |v_n(x)| ζ, 1)`. -/
def stringEntropy (Δ : ℝ) (r e : ℕ → ℝ → ℝ) (ζ : ℝ) (n : ℕ) : ℝ :=
  ∫ x in (-(Real.pi / 2))..(Real.pi / 2),
    yangYang Δ r n x * min (2 * |velocity r e n x| * ζ) 1

/-! ### Milestones -/

/-- L0. Conventions: `H` is symmetric and the Néel state has energy `-Δ/2` per bond. -/
def Convention : Prop :=
  ∀ (n : ℕ) (Δ : ℝ), (hamiltonian (n + 1) Δ)ᵀ = hamiltonian (n + 1) Δ ∧
    hamiltonian (n + 1) Δ (neel (n + 1)) (neel (n + 1)) = -(Δ / 2) * n

/-- L1. Strong coupling, lower bound of the right order: `S(t) ≥ c t ln Δ / Δ²` for all large
`Δ` and all times up to some power of `Δ`. -/
def StrongCouplingLower : Prop :=
  ∃ κ c T₀ Δ₀ : ℝ, 0 < κ ∧ 0 < c ∧ 0 < T₀ ∧ 1 < Δ₀ ∧ ∀ Δ t : ℝ, Δ₀ ≤ Δ → T₀ ≤ t → t ≤ Δ ^ κ →
    ∀ᶠ N : ℕ in atTop, c * (t * Real.log Δ / Δ ^ 2) ≤ halfEntropy Δ N t

/-- The growth law `S(t) = (16 / (3π) + o(1)) t ln Δ / Δ²`, uniformly for `T₀ ≤ t ≤ Δ ^ κ` as
`Δ` and `T₀` tend to infinity. -/
def SharpUpTo (κ : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ T₀ Δ₀ : ℝ, 0 < T₀ ∧ 1 < Δ₀ ∧ ∀ Δ t : ℝ, Δ₀ ≤ Δ → T₀ ≤ t → t ≤ Δ ^ κ →
    ∀ᶠ N : ℕ in atTop,
      |halfEntropy Δ N t - 16 / (3 * Real.pi) * (t * Real.log Δ / Δ ^ 2)| ≤
        ε * (t * Real.log Δ / Δ ^ 2)

/-- L2. The sharp growth law up to some power of `Δ`. -/
def StrongCouplingSharp : Prop := ∃ κ : ℝ, 0 < κ ∧ SharpUpTo κ

/-- L3a. The sharp growth law up to every power of `Δ` below the square. -/
def StrongCouplingSharpLong : Prop := ∀ κ : ℝ, 0 < κ → κ < 2 → SharpUpTo κ

/-- L3b. For every `Δ > 1` the half-chain entropy is unbounded in time. -/
def UnboundedGrowth : Prop :=
  ∀ Δ : ℝ, 1 < Δ → ∀ M : ℝ, ∃ t : ℝ, 0 ≤ t ∧ ∀ᶠ N : ℕ in atTop, M ≤ halfEntropy Δ N t

/-- L3c. For every `Δ > 1` the half-chain entropy grows at least linearly for all large times. -/
def LinearGrowth : Prop :=
  ∀ Δ : ℝ, 1 < Δ → ∃ c T₀ : ℝ, 0 < c ∧ 0 < T₀ ∧ ∀ t : ℝ, T₀ ≤ t →
    ∀ᶠ N : ℕ in atTop, c * t ≤ halfEntropy Δ N t

/-- L4. The Alba-Calabrese formula for every `Δ > 1` and `ζ > 0`. The integral equations are
solvable, the entropy densities are summable, and `S_ℓ(ζ ℓ) / ℓ` tends to the predicted value,
where the chain becomes infinite before `ℓ` does. -/
def QuasiparticleFormula : Prop :=
  ∀ Δ : ℝ, 1 < Δ → ∃ r e : ℕ → ℝ → ℝ,
    IsDressing Δ (kernel Δ) r ∧ IsDressing Δ (bareEnergyDeriv Δ) e ∧
    ∀ ζ : ℝ, 0 < ζ → (Summable fun n : ℕ => stringEntropy Δ r e ζ (n + 1)) ∧
      ∀ ε : ℝ, 0 < ε → ∃ ℓ₀ : ℕ, ∀ ℓ : ℕ, ℓ₀ ≤ ℓ → ∀ᶠ N : ℕ in atTop,
        |intervalEntropy Δ ℓ N (ζ * ℓ) / ℓ - ∑' n : ℕ, stringEntropy Δ r e ζ (n + 1)| ≤ ε

end

end XXZ
