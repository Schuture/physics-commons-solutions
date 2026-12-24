import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Topology.Algebra.Support

/-!
# The Quantum Sun model

The bath has `b + 1` spins and the chain has `m` spins, so the system has `n = b + 1 + m` spins.
Chain spins are numbered `0, ..., m - 1`. Chain spin `i` couples with strength `α ^ (i + 1)`.
-/

open Matrix MeasureTheory Filter Topology
open scoped Kronecker BigOperators

namespace QuantumSun

/-- Spin configurations on `k` sites. `true` is the value `+1` of the Pauli matrix `Z`. -/
abbrev Spins (k : ℕ) := Fin k → Bool

/-- Configurations of the `b + 1` bath spins and the `m` chain spins. -/
abbrev Config (b m : ℕ) := Spins (b + 1) × Spins m

/-- The Pauli matrix `Z` at site `i`. -/
def pauliZ {k : ℕ} (i : Fin k) : Matrix (Spins k) (Spins k) ℂ :=
  Matrix.diagonal fun s => if s i then 1 else -1

/-- The Pauli matrix `X` at site `i`. It flips the spin at `i`. -/
def pauliX {k : ℕ} (i : Fin k) : Matrix (Spins k) (Spins k) ℂ :=
  Matrix.of fun s t => if t = Function.update s i (!s i) then 1 else 0

/-- The disorder `ω i = (h i, g i)`: the field and the coupling variable of chain spin `i`. -/
abbrev Disorder (m : ℕ) := Fin m → ℝ × ℝ

/-- The Hamiltonian
`H = H_B ⊗ 1 + ∑ i, (h i • 1 ⊗ Z i + α ^ (i + 1) * g i • X_0 ⊗ X i)`,
where `X_0` acts on the first bath spin. -/
noncomputable def hamiltonian {b m : ℕ} (α : ℝ) (HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ)
    (ω : Disorder m) : Matrix (Config b m) (Config b m) ℂ :=
  HB ⊗ₖ (1 : Matrix (Spins m) (Spins m) ℂ) +
    ∑ i : Fin m, (((ω i).1 : ℂ) • ((1 : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ) ⊗ₖ pauliZ i) +
      ((α ^ (i.val + 1) * (ω i).2 : ℝ) : ℂ) • (pauliX (0 : Fin (b + 1)) ⊗ₖ pauliX i))

theorem pauliZ_isHermitian {k : ℕ} (i : Fin k) : (pauliZ i).IsHermitian := by
  unfold pauliZ
  rw [Matrix.IsHermitian, Matrix.diagonal_conjTranspose]
  congr 1
  funext s
  by_cases h : s i <;> simp [h]

theorem pauliX_isHermitian {k : ℕ} (i : Fin k) : (pauliX i).IsHermitian := by
  have key : ∀ s t : Spins k, t = Function.update s i (!s i) → s = Function.update t i (!t i) := by
    intro s t h
    subst h
    simp
  ext s t
  by_cases h : t = Function.update s i (!s i)
  · simp [pauliX, Matrix.conjTranspose_apply, ← h, ← key s t h]
  · have h' : ¬ s = Function.update t i (!t i) := fun h2 => h (key t s h2)
    simp [pauliX, Matrix.conjTranspose_apply, h, h']

theorem kronecker_isHermitian {p q : Type*} {A : Matrix p p ℂ} {B : Matrix q q ℂ}
    (hA : A.IsHermitian) (hB : B.IsHermitian) : (A ⊗ₖ B).IsHermitian := by
  rw [Matrix.IsHermitian, Matrix.conjTranspose_kronecker, hA.eq, hB.eq]

theorem real_smul_isHermitian {p : Type*} {A : Matrix p p ℂ} (hA : A.IsHermitian) (r : ℝ) :
    ((r : ℂ) • A).IsHermitian := by
  rw [Matrix.IsHermitian, Matrix.conjTranspose_smul, hA.eq]
  simp

/-- The Hamiltonian is Hermitian when the bath Hamiltonian is. -/
theorem hamiltonian_isHermitian {b m : ℕ} (α : ℝ)
    {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (ω : Disorder m) :
    (hamiltonian α HB ω).IsHermitian := by
  unfold hamiltonian
  refine (kronecker_isHermitian hB Matrix.isHermitian_one).add ?_
  rw [Matrix.IsHermitian, Matrix.conjTranspose_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  exact ((real_smul_isHermitian
      (kronecker_isHermitian Matrix.isHermitian_one (pauliZ_isHermitian i)) _).add
    (real_smul_isHermitian
      (kronecker_isHermitian (pauliX_isHermitian 0) (pauliX_isHermitian i)) _)).eq

/-- The uniform probability measure on `[-1/2, 1/2]`. -/
noncomputable def uniform : Measure ℝ := volume.restrict (Set.Icc (-(1 / 2)) (1 / 2))

/-- The law of the disorder: all `h i` and `g i` are independent and uniform on `[-1/2, 1/2]`. -/
noncomputable def disorderLaw (m : ℕ) : Measure (Disorder m) :=
  Measure.pi fun _ => uniform.prod uniform

/-- Assumption 1 of De Roeck and Hannani on the bath: the eigenvalues are pairwise distinct, and
no two of them, equal or not, sum to zero. -/
def Admissible {b : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ}
    (hB : HB.IsHermitian) : Prop :=
  (∀ i j, i ≠ j → hB.eigenvalues i ≠ hB.eigenvalues j) ∧
    ∀ i j, hB.eigenvalues i + hB.eigenvalues j ≠ 0

/-- The mean level spacing at energy zero, `w_n = s 2^{-n} √(2πn)` with `s = 1/√12`. -/
noncomputable def levelSpacing (n : ℕ) : ℝ :=
  Real.sqrt (1 / 12) * (1 / 2) ^ n * Real.sqrt (2 * Real.pi * n)

/-- The eigenvalue process at energy zero, tested on `φ`: the sum of `φ (E_j / w_n)` over all
eigenvalues with multiplicity, with `n = b + 1 + m`. -/
noncomputable def eigenvalueProcess {b m : ℕ} (α : ℝ)
    {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (φ : ℝ → ℝ)
    (ω : Disorder m) : ℝ :=
  ∑ j, φ ((hamiltonian_isHermitian α hB ω).eigenvalues j / levelSpacing (b + 1 + m))

/-- **(P)** The eigenvalue process converges in law to the Poisson process of intensity one:
its Laplace functional converges for every continuous, compactly supported `φ ≥ 0`. -/
def PoissonStatistics (α : ℝ) {b : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ}
    (hB : HB.IsHermitian) : Prop :=
  ∀ φ : ℝ → ℝ, Continuous φ → HasCompactSupport φ → (∀ x, 0 ≤ φ x) →
    Tendsto (fun m : ℕ => ∫ ω, Real.exp (-eigenvalueProcess α hB φ ω) ∂disorderLaw m) atTop
      (𝓝 (Real.exp (-∫ x, (1 - Real.exp (-φ x)))))

/-- The weight of `ψ` on the configurations that agree with `τ` on all chain spins `i ≥ ℓ`. -/
noncomputable def tailWeight {b m : ℕ} (ℓ : ℕ) (τ : Spins m) (ψ : Config b m → ℂ) : ℝ :=
  open Classical in ∑ c, if ∀ i : Fin m, ℓ ≤ i.val → c.2 i = τ i then ‖ψ c‖ ^ 2 else 0

/-- Level `j` is `ε`-spread beyond `ℓ`: it has a unit eigenvector that puts weight less than
`1 - ε` on every configuration of the chain spins `i ≥ ℓ`. -/
def IsSpread {b m : ℕ} {H : Matrix (Config b m) (Config b m) ℂ} (hH : H.IsHermitian)
    (ℓ : ℕ) (ε : ℝ) (j : Config b m) : Prop :=
  ∃ ψ : Config b m → ℂ, H *ᵥ ψ = (hH.eigenvalues j : ℂ) • ψ ∧ ∑ c, ‖ψ c‖ ^ 2 = 1 ∧
    ∀ τ : Spins m, tailWeight ℓ τ ψ < 1 - ε

/-- The fraction of the `2 ^ (b + 1 + m)` levels that are `ε`-spread beyond `ℓ`. -/
noncomputable def spreadFraction {b m : ℕ} (α : ℝ)
    {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (ℓ : ℕ) (ε : ℝ)
    (ω : Disorder m) : ℝ :=
  open Classical in
  ((Finset.univ.filter (IsSpread (hamiltonian_isHermitian α hB ω) ℓ ε)).card : ℝ) /
    2 ^ (b + 1 + m)

/-- **(L)** Localization: the expected fraction of levels that are `ε`-spread beyond `ℓ` tends to
zero when first the chain length and then `ℓ` tends to infinity. -/
def Localized (α : ℝ) {b : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ}
    (hB : HB.IsHermitian) : Prop :=
  ∀ ε > 0, ∀ δ > 0, ∃ ℓ₀ : ℕ, ∀ ℓ ≥ ℓ₀, ∃ m₀ : ℕ, ∀ m ≥ m₀,
    ∫⁻ ω, ENNReal.ofReal (spreadFraction α hB ℓ ε ω) ∂disorderLaw m ≤ ENNReal.ofReal δ

/-- The outermost chain spin has a definite value in all but a vanishing fraction of the levels. -/
def OuterSpinLocalized (α : ℝ) {b : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ}
    (hB : HB.IsHermitian) : Prop :=
  ∀ ε > 0, Tendsto (fun m : ℕ =>
    ∫⁻ ω, ENNReal.ofReal (spreadFraction α hB (m - 1) ε ω) ∂disorderLaw m) atTop (𝓝 0)

/-! ## Statements to prove -/

/-- (P) without coupling, for every admissible bath. -/
def FreePoisson : Prop :=
  ∀ (b : ℕ) (HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ) (hB : HB.IsHermitian),
    Admissible hB → PoissonStatistics 0 hB

/-- The outermost spin is localized for every `α` in `(0, A)` and every admissible bath. -/
def OuterSpinBelow (A : ℝ) : Prop :=
  ∀ α : ℝ, 0 < α → α < A →
    ∀ (b : ℕ) (HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ) (hB : HB.IsHermitian),
      Admissible hB → OuterSpinLocalized α hB

/-- (L) for every `α` in `(0, A)` and every admissible bath. -/
def LocalizationBelow (A : ℝ) : Prop :=
  ∀ α : ℝ, 0 < α → α < A →
    ∀ (b : ℕ) (HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ) (hB : HB.IsHermitian),
      Admissible hB → Localized α hB

/-- (P) for every `α` in `(0, A)` and every admissible bath. -/
def PoissonBelow (A : ℝ) : Prop :=
  ∀ α : ℝ, 0 < α → α < A →
    ∀ (b : ℕ) (HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ) (hB : HB.IsHermitian),
      Admissible hB → PoissonStatistics α hB

/-- **Full target.** (P) for every `α < 1/√2` and every admissible bath. -/
def Target : Prop := PoissonBelow (1 / Real.sqrt 2)

/-- For some `α` in `(0, 1)` and some admissible bath, (P) fails or (L) fails. -/
def Breakdown : Prop :=
  ∃ α : ℝ, 0 < α ∧ α < 1 ∧
    ∃ (b : ℕ) (HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ) (hB : HB.IsHermitian),
      Admissible hB ∧ (¬ PoissonStatistics α hB ∨ ¬ Localized α hB)

/-- Convention check: `X` flips a spin, `true` is `Z = +1`, and the law of the
disorder is a probability measure. -/
def Convention : Prop :=
  pauliX (0 : Fin 1) (fun _ => true) (fun _ => false) = 1 ∧
    pauliZ (0 : Fin 1) (fun _ => true) (fun _ => true) = 1 ∧
    pauliZ (0 : Fin 1) (fun _ => false) (fun _ => false) = -1 ∧
    ∀ m, IsProbabilityMeasure (disorderLaw m)

end QuantumSun
