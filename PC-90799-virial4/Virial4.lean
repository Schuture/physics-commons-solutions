import Mathlib.Analysis.Fourier.LpSpace
import Mathlib.Analysis.Normed.Algebra.MatrixExponential
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.SpecialFunctions.Log.ERealExp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Defs

/-!
# Fourth cluster coefficients of the trapped unitary Fermi gas

Units: `ħ = 1`, `k_B T = 1`, mass of an up particle `1/2`, mass of a down particle `m/2`.
The mass ratio is `α = m_up / m_down = 1/m`, and `ω` is `ħω / k_B T`.

Part 1: the trapped contact Hamiltonians, as quadratic forms in momentum space, and their
partition functions through the min-max values of the form.
Part 2: the cluster coefficients.
Part 3: the operators `M(iS)` of Endo and Castin, their Fredholm determinants, and the
integral over `S`.
Part 4: the statements.
-/

noncomputable section

namespace Virial4

open MeasureTheory Filter Topology
open scoped ENNReal FourierTransform BigOperators

/-! ## Part 1. Trapped contact Hamiltonians -/

/-- Three-vectors. -/
abbrev Vec3 := EuclideanSpace ℝ (Fin 3)

/-- The momenta of a family of particles labelled by `ι`, as one Euclidean space. -/
abbrev Momenta (ι : Type) [Fintype ι] := EuclideanSpace ℝ (ι × Fin 3)

/-- The momentum of the particle `a`. -/
def mom {ι : Type} [Fintype ι] (q : Momenta ι) (a : ι) : Vec3 := WithLp.toLp 2 fun c => q (a, c)

/-- Labels of `n+1` up particles (`inl`) and `k+1` down particles (`inr`). -/
abbrev Particles (n k : ℕ) := Fin (n + 1) ⊕ Fin (k + 1)

/-- Labels left when one up and one down particle have formed a pair: the pair (`inl ()`),
the `n` other up particles and the `k` other down particles. -/
abbrev Remainder (n k : ℕ) := Unit ⊕ (Fin n ⊕ Fin k)

/-- Square-integrable momentum-space wave functions of `n+1` up and `k+1` down particles. -/
abbrev States (n k : ℕ) := Lp ℂ 2 (volume : Measure (Momenta (Particles n k)))

/-- Square-integrable functions of the pair momentum and the momenta of the other particles:
the contact amplitudes (called `ξ` by Moser and Seiringer). -/
abbrev Charges (n k : ℕ) := Lp ℂ 2 (volume : Measure (Momenta (Remainder n k)))

/-- Kinetic energy `Σ p_i² + (1/m) Σ k_j²`, with `1/m = α`. -/
def kinetic (α : ℝ) {n k : ℕ} (q : Momenta (Particles n k)) : ℝ :=
  ∑ i, ‖mom q (.inl i)‖ ^ 2 + α * ∑ j, ‖mom q (.inr j)‖ ^ 2

/-- Momenta after up particle `s.1` and down particle `s.2` are replaced by their pair,
with total momentum `p_i + k_j`. The other particles keep their order. -/
def contract {n k : ℕ} (s : Fin (n + 1) × Fin (k + 1)) (q : Momenta (Particles n k)) :
    Momenta (Remainder n k) :=
  WithLp.toLp 2 fun bc => match bc.1 with
    | .inl _ => q (.inl s.1, bc.2) + q (.inr s.2, bc.2)
    | .inr (.inl i) => q (.inl (s.1.succAbove i), bc.2)
    | .inr (.inr j) => q (.inr (s.2.succAbove j), bc.2)

/-- The term of the contact amplitude for the pair `s`, with the fermionic sign `(-1)^(i+j)`. -/
def pairTerm {n k : ℕ} (ξ : Charges n k) (s : Fin (n + 1) × Fin (k + 1))
    (q : Momenta (Particles n k)) : ℂ :=
  (-1) ^ (s.1.val + s.2.val) * ξ (contract s q)

/-- The singular part `G ξ` of the wave function, at the reference energy `-1`. -/
def singularPart (α : ℝ) {n k : ℕ} (ξ : Charges n k) (q : Momenta (Particles n k)) : ℂ :=
  (∑ s, pairTerm ξ s q) / (kinetic α q + 1 : ℝ)

/-- The diagonal weight of the contact form,
`2π² (m/(m+1))^(3/2) (P²/(1+m) + Σ p² + (1/m) Σ k² + 1)^(1/2)` with `m = 1/α`. -/
def contactWeight (α : ℝ) {n k : ℕ} (r : Momenta (Remainder n k)) : ℝ :=
  2 * Real.pi ^ 2 * (1 / (1 + α)) ^ (3 / 2 : ℝ) *
    Real.sqrt (α / (1 + α) * ‖mom r (.inl ())‖ ^ 2 + ∑ i, ‖mom r (.inr (.inl i))‖ ^ 2
      + α * ∑ j, ‖mom r (.inr (.inr j))‖ ^ 2 + 1)

/-- The weight `|x|²` of the trap. In the units above the potential of a particle of mass `μ` is
`μ ω² x² / 2`, that is `ω² x²/4` for up and `ω² x²/(4α)` for down particles. The position is
`x = 2π y`, where `y` is the variable of Mathlib's Fourier transform of the momentum-space
wave function. -/
def trapWeight (α ω : ℝ) {n k : ℕ} (y : Momenta (Particles n k)) : ℝ :=
  Real.pi ^ 2 * ω ^ 2 * (∑ i, ‖mom y (.inl i)‖ ^ 2 + α⁻¹ * ∑ j, ‖mom y (.inr j)‖ ^ 2)

/-- The form domain of the trapped Hamiltonian. An element is a wave function `v.1` together with
its contact amplitude `v.2`, which `v.1` determines. The conditions are Fermi antisymmetry of both,
finite kinetic energy of the regular part `v.1 - G v.2`, `v.2 ∈ H^(1/2)`, finite trap energy. -/
structure InDomain (α ω : ℝ) {n k : ℕ} (v : States n k × Charges n k) : Prop where
  antisymm : ∀ (σ : Equiv.Perm (Fin (n + 1))) (τ : Equiv.Perm (Fin (k + 1))),
    ∀ᵐ q ∂(volume : Measure (Momenta (Particles n k))),
      v.1 (WithLp.toLp 2 fun ac => q (Equiv.sumCongr σ τ ac.1, ac.2)) =
        ((Equiv.Perm.sign σ * Equiv.Perm.sign τ : ℤˣ) : ℤ) * v.1 q
  antisymm_charge : ∀ (σ : Equiv.Perm (Fin n)) (τ : Equiv.Perm (Fin k)),
    ∀ᵐ r ∂(volume : Measure (Momenta (Remainder n k))),
      v.2 (WithLp.toLp 2 fun ac =>
        r (Equiv.sumCongr (Equiv.refl Unit) (Equiv.sumCongr σ τ) ac.1, ac.2)) =
        ((Equiv.Perm.sign σ * Equiv.Perm.sign τ : ℤˣ) : ℤ) * v.2 r
  regular : Integrable fun q => (kinetic α q + 1) * ‖v.1 q - singularPart α v.2 q‖ ^ 2
  charge : Integrable fun r => contactWeight α r * ‖v.2 r‖ ^ 2
  trap : Integrable fun y => trapWeight α ω y * ‖(𝓕 v.1 : States n k) y‖ ^ 2

/-- The quadratic form of the trapped Hamiltonian at infinite scattering length: the form `F_0` of
Moser and Seiringer (with reference energy `-1`) plus the trap energy. The off-diagonal contact
terms are the products of `pairTerm`s for two different pairs. -/
def form (α ω : ℝ) {n k : ℕ} (v : States n k × Charges n k) : ℝ :=
  (∫ q, (kinetic α q + 1) * ‖v.1 q - singularPart α v.2 q‖ ^ 2) - ‖v.1‖ ^ 2
  + ((n + 1) * (k + 1) : ℝ) * (∫ r, contactWeight α r * ‖v.2 r‖ ^ 2)
  - ∑ s : Fin (n + 1) × Fin (k + 1), ∑ t ∈ Finset.univ.erase s,
      (∫ q, (star (pairTerm v.2 s q) * pairTerm v.2 t q).re / (kinetic α q + 1))
  + (∫ y, trapWeight α ω y * ‖(𝓕 v.1 : States n k) y‖ ^ 2)

/-- The `j`-th min-max value (`j = 0, 1, …`): the infimum over `j+1`-dimensional subspaces of the
form domain of the largest form value on normalised wave functions. For a closed form that is
bounded from below and has compact resolvent these are the eigenvalues in increasing order,
with multiplicity. -/
def level (α ω : ℝ) (n k j : ℕ) : EReal :=
  ⨅ (V : Submodule ℂ (States n k × Charges n k))
    (_ : (∀ v ∈ V, InDomain α ω v) ∧ Module.finrank ℂ V = j + 1),
    ⨆ (v : States n k × Charges n k) (_ : v ∈ V ∧ ‖v.1‖ = 1), (form α ω v : EReal)

/-- The canonical partition function `Tr exp(-H)` of `n+1` up and `k+1` down particles in the trap.
It is `∞` if the form is unbounded from below. -/
def partition (α ω : ℝ) (n k : ℕ) : ℝ≥0∞ := ∑' j, EReal.exp (-level α ω n k j)

/-! ## Part 2. Cluster coefficients -/

/-- One particle in the trap: `Z₁ = (2 sinh(ω/2))⁻³`. -/
def Zone (ω : ℝ) : ℝ := ((2 * Real.sinh (ω / 2)) ^ 3)⁻¹

/-- Two identical noninteracting fermions in the trap. -/
def Ztwo (ω : ℝ) : ℝ := (Zone ω ^ 2 - Zone (2 * ω)) / 2

/-- Three identical noninteracting fermions in the trap. -/
def Zthree (ω : ℝ) : ℝ :=
  (Zone ω ^ 3 - 3 * Zone ω * Zone (2 * ω) + 2 * Zone (3 * ω)) / 6

/-- The coefficient of `x² y` in `ln (Σ Z_{ab} x^a y^b)`, `Z₀₀ = 1`. -/
def log21 (z10 z20 z01 z11 z21 : ℝ) : ℝ :=
  z21 - z20 * z01 - z11 * z10 + z10 ^ 2 * z01

/-- The coefficient of `x³ y` in `ln (Σ Z_{ab} x^a y^b)`, `Z₀₀ = 1`. -/
def log31 (z10 z20 z30 z01 z11 z21 z31 : ℝ) : ℝ :=
  z31 - z30 * z01 - z21 * z10 - z20 * z11 + 2 * z20 * z10 * z01 + z11 * z10 ^ 2 - z10 ^ 3 * z01

/-- The coefficient of `x² y²` in `ln (Σ Z_{ab} x^a y^b)`, `Z₀₀ = 1`. -/
def log22 (z10 z20 z01 z02 z11 z21 z12 z22 : ℝ) : ℝ :=
  z22 - z20 * z02 - z21 * z01 - z12 * z10 - z11 ^ 2 / 2
    + z20 * z01 ^ 2 + z02 * z10 ^ 2 + 2 * z11 * z10 * z01 - 3 / 2 * z10 ^ 2 * z01 ^ 2

/-- The partition function as a real number. -/
def Z (α ω : ℝ) (n k : ℕ) : ℝ := (partition α ω n k).toReal

/-- The third cluster coefficient `B_{2,1}(ω)` of the trapped gas. -/
def B21 (α ω : ℝ) : ℝ :=
  log21 (Zone ω) (Ztwo ω) (Zone ω) (Z α ω 0 0) (Z α ω 1 0) / Zone ω

/-- The fourth cluster coefficient `B_{3,1}(ω)` of the trapped gas. -/
def B31 (α ω : ℝ) : ℝ :=
  log31 (Zone ω) (Ztwo ω) (Zthree ω) (Zone ω) (Z α ω 0 0) (Z α ω 1 0) (Z α ω 2 0) / Zone ω

/-- The fourth cluster coefficient `B_{2,2}(ω)` of the trapped gas. -/
def B22 (α ω : ℝ) : ℝ :=
  log22 (Zone ω) (Ztwo ω) (Zone ω) (Ztwo ω) (Z α ω 0 0) (Z α ω 1 0) (Z α ω 0 1) (Z α ω 1 1) / Zone ω

/-- All partition functions that enter `B_{2,1}` are finite. -/
def Finite21 (α ω : ℝ) : Prop := partition α ω 0 0 ≠ ∞ ∧ partition α ω 1 0 ≠ ∞

/-- All partition functions that enter `B_{3,1}` are finite. -/
def Finite31 (α ω : ℝ) : Prop := Finite21 α ω ∧ partition α ω 2 0 ≠ ∞

/-- All partition functions that enter `B_{2,2}` are finite. -/
def Finite22 (α ω : ℝ) : Prop := Finite21 α ω ∧ partition α ω 0 1 ≠ ∞ ∧ partition α ω 1 1 ≠ ∞

/-! ## Part 3. The operators `M(iS)` and the integral over `S` -/

/-- The magnetic quantum number `m_z = i - ℓ` of the index `i = 0, …, 2ℓ`. -/
def mz (ℓ : ℕ) (i : Fin (2 * ℓ + 1)) : ℝ := (i.val : ℝ) - ℓ

/-- The matrix of `L_x` in the basis `|ℓ, m_z⟩`, with the standard phases: the entry between
`m` and `m+1` is `(1/2) (ℓ(ℓ+1) - m(m+1))^(1/2)`. -/
def Lx (ℓ : ℕ) : Matrix (Fin (2 * ℓ + 1)) (Fin (2 * ℓ + 1)) ℂ := Matrix.of fun i j =>
  if i.val = j.val + 1 then ((Real.sqrt (ℓ * (ℓ + 1) - mz ℓ j * mz ℓ i) / 2 : ℝ) : ℂ)
  else if j.val = i.val + 1 then ((Real.sqrt (ℓ * (ℓ + 1) - mz ℓ i * mz ℓ j) / 2 : ℝ) : ℂ)
  else 0

/-- The rotation matrix `⟨ℓ, m| exp(iφ L_x) |ℓ, m'⟩`. -/
def rot (ℓ : ℕ) (φ : ℝ) : Matrix (Fin (2 * ℓ + 1)) (Fin (2 * ℓ + 1)) ℂ :=
  NormedSpace.exp ((Complex.I * φ) • Lx ℓ)

/-- `⟨ℓ, m | ℓ, m_x = 0⟩⟨ℓ, m_x = 0 | ℓ, m'⟩`: the projection on the kernel of `L_x`, written as
the average of all rotations about the `x` axis. -/
def projZero (ℓ : ℕ) (i j : Fin (2 * ℓ + 1)) : ℂ :=
  (1 / (2 * Real.pi) : ℝ) * ∫ φ in (0 : ℝ)..(2 * Real.pi), rot ℓ φ i j

/-- `exp(i t)` for real `t`. -/
def phase (t : ℝ) : ℂ := Complex.exp (Complex.I * t)

/-- `sin θ` for `cos θ = u`. -/
def sine (u : ℝ) : ℝ := Real.sqrt (1 - u ^ 2)

/-- The indices `i` whose `m_z` has parity `(-1)^{m_z} = ε`; `true` stands for `ε = +1`.
The channel `ℓ = 0`, `ε = -1` is empty and contributes nothing. -/
abbrev Channel (ℓ : ℕ) (ε : Bool) := {i : Fin (2 * ℓ + 1) // decide (Even (i.val + ℓ)) = ε}

/-- The Fredholm determinant `det(1 + A)` on `L²(Ω) ⊗ ℂ^ι`, as the Fredholm series
`Σ_N (1/N!) Σ_c ∫_{Ω^N} det[A(z_i, c_i; z_j, c_j)] dz`. -/
def fredholm {ι : Type} [Fintype ι] (Ω : Set (ℝ × ℝ)) (A : ℝ × ℝ → ι → ℝ × ℝ → ι → ℂ) : ℂ :=
  ∑' N : ℕ, ((N.factorial : ℂ))⁻¹ * ∑ c : Fin N → ι,
    ∫ z in Set.univ.pi fun _ : Fin N => Ω,
      Matrix.det (Matrix.of fun i j => A (z i) (c i) (z j) (c j))

/-- The diagonal part of `M_{3,1}`, Endo and Castin (2022), Eq. (15). -/
def D31 (α x u : ℝ) : ℝ := Real.sqrt (1 + 2 * α + α * u / Real.cosh x) / (1 + α)

/-- The primitive kernel of `M_{3,1}(iS)`, Eq. (16). Here `x` and `x'` take both signs, and the
magnetic numbers are passed as indices. -/
def primitive31 (α S : ℝ) (ℓ : ℕ) (x u : ℝ) (i : Fin (2 * ℓ + 1)) (x' u' : ℝ)
    (j : Fin (2 * ℓ + 1)) : ℂ :=
  let a := Real.exp x
  let b := Real.exp x'
  (((a * b) ^ (3 / 2 : ℝ) / ((1 + a ^ 2) * (1 + b ^ 2)) ^ (1 / 4 : ℝ) : ℝ) : ℂ)
    * phase (S / 2 * (Real.log (1 + a ^ 2) - Real.log (1 + b ^ 2)))
    * phase (mz ℓ j * Real.arccos u' / 2 - mz ℓ i * Real.arccos u / 2)
    * ∫ φ in (0 : ℝ)..(2 * Real.pi), rot ℓ φ i j / ((2 * Real.pi ^ 2 *
        (1 + a ^ 2 + b ^ 2 + 2 * α / (1 + α) *
          (a * u + b * u' + a * b * (u * u' + sine u * sine u' * Real.cos φ))) : ℝ) : ℂ)

/-- The kernel of `M_{3,1}(iS)`, Eq. (15): the sum over `η, η' = ±1` of
`(ηη')^(ℓ+1) K(ηx, u, ηm; η'x', u', η'm')`. The reversal of the index is `m ↦ -m`. -/
def kernel31 (α S : ℝ) (ℓ : ℕ) (z : ℝ × ℝ) (i : Fin (2 * ℓ + 1)) (z' : ℝ × ℝ)
    (j : Fin (2 * ℓ + 1)) : ℂ :=
  primitive31 α S ℓ z.1 z.2 i z'.1 z'.2 j
    + primitive31 α S ℓ (-z.1) z.2 i.rev (-z'.1) z'.2 j.rev
    + (-1) ^ (ℓ + 1) * (primitive31 α S ℓ (-z.1) z.2 i.rev z'.1 z'.2 j
      + primitive31 α S ℓ z.1 z.2 i (-z'.1) z'.2 j.rev)

/-- The region `0 < x ≤ X`, `-1 ≤ u ≤ 1`. -/
def region31 (X : ℝ) : Set (ℝ × ℝ) := Set.Ioc 0 X ×ˢ Set.Icc (-1) 1

/-- `det (D⁻¹ M_{3,1}(iS))` for the operator restricted to `x ≤ X` in the channel `(ℓ, ε)`. -/
def det31 (α : ℝ) (ℓ : ℕ) (ε : Bool) (X S : ℝ) : ℂ :=
  fredholm (ι := Channel ℓ ε) (region31 X) fun z i z' j =>
    kernel31 α S ℓ z i.1 z' j.1 / (D31 α z.1 z.2 : ℂ)

/-- The diagonal part of `M_{2,2}`, Eq. (35). -/
def D22 (α x u : ℝ) : ℝ :=
  Real.sqrt (α / (1 + α) ^ 2 * (1 + u / Real.cosh x)
    + (Real.exp (-x) + α * Real.exp x) / (2 * (α + 1) * Real.cosh x))

/-- The first term `K₁` of the kernel of `M_{2,2}(iS)`, Eq. (36), as a function of the coupling
`c = 1/(1+α)`. The second term is `K₁` with `c = α/(1+α)`, `x ↦ -x` and `m ↦ -m`. -/
def exchange22 (c S : ℝ) (ℓ : ℕ) (x u m : ℝ) (i : Fin (2 * ℓ + 1)) (x' u' m' : ℝ)
    (j : Fin (2 * ℓ + 1)) : ℂ :=
  phase (S / 2 * ((x - Real.log (Real.cosh x)) - (x' - Real.log (Real.cosh x'))))
    * (((Real.exp (x + x') / (4 * Real.cosh x * Real.cosh x')) ^ (1 / 4 : ℝ) : ℝ) : ℂ)
    * phase (m' * Real.arccos u' / 2 - m * Real.arccos u / 2)
    * ∫ φ in (0 : ℝ)..(2 * Real.pi), rot ℓ φ i j / (((2 * Real.pi) ^ 2 *
        (Real.cosh (x - x') + c * ((u + Real.exp (-x)) * (u' + Real.exp (-x'))
          + sine u * sine u' * Real.cos φ)) : ℝ) : ℂ)

/-- The angle `γ(x,u) = arctan (th(x/2) ((1-u)/(1+u))^(1/2))`. -/
def angle (x u : ℝ) : ℝ := Real.arctan (Real.tanh (x / 2) * Real.sqrt ((1 - u) / (1 + u)))

/-- The third term `K₃` of the kernel of `M_{2,2}(iS)`, Eq. (36): exchange of both particles
between two pairs. It is singular at `x = 0`, `u = -1`. -/
def pairExchange22 (α S : ℝ) (ℓ : ℕ) (x u : ℝ) (i : Fin (2 * ℓ + 1)) (x' u' : ℝ)
    (j : Fin (2 * ℓ + 1)) : ℂ :=
  let a := u + Real.cosh x
  let b := u' + Real.cosh x'
  (-1) ^ (ℓ + 1)
    * phase (S / 2 * (Real.log (b * Real.cosh x') - Real.log (a * Real.cosh x)))
    * phase (mz ℓ i * angle x u - mz ℓ j * angle x' u') * projZero ℓ i j
    / ((4 * Real.pi * (a * b * Real.cosh x * Real.cosh x') ^ (1 / 4 : ℝ)
        * ((Real.exp (-x') + α * Real.exp x') / (1 + α) * a
          + (Real.exp (-x) + α * Real.exp x) / (1 + α) * b) : ℝ) : ℂ)

/-- The kernel `K₁ + K₂ + K₃` of `M_{2,2}(iS)`, Eq. (36). -/
def kernel22 (α S : ℝ) (ℓ : ℕ) (z : ℝ × ℝ) (i : Fin (2 * ℓ + 1)) (z' : ℝ × ℝ)
    (j : Fin (2 * ℓ + 1)) : ℂ :=
  exchange22 (1 / (1 + α)) S ℓ z.1 z.2 (mz ℓ i) i z'.1 z'.2 (mz ℓ j) j
    + exchange22 (α / (1 + α)) S ℓ (-z.1) z.2 (-mz ℓ i) i (-z'.1) z'.2 (-mz ℓ j) j
    + pairExchange22 α S ℓ z.1 z.2 i z'.1 z'.2 j

/-- The region `|x| ≤ X`, `-1 ≤ u ≤ 1` without the neighbourhood `u + ch x < e^(-2X)` of the
singular point `(0, -1)` of `K₃`. The operator has continuous spectrum from `|x| → ∞` and also
from the singular point, so both ends need a cutoff. -/
def region22 (X : ℝ) : Set (ℝ × ℝ) :=
  {z | |z.1| ≤ X ∧ z.2 ∈ Set.Icc (-1 : ℝ) 1 ∧ Real.exp (-2 * X) ≤ z.2 + Real.cosh z.1}

/-- `det (D⁻¹ M_{2,2}(iS))` for the operator restricted to `region22 X` in the channel `(ℓ, ε)`. -/
def det22 (α : ℝ) (ℓ : ℕ) (ε : Bool) (X S : ℝ) : ℂ :=
  fredholm (ι := Channel ℓ ε) (region22 X) fun z i z' j =>
    kernel22 α S ℓ z i.1 z' j.1 / (D22 α z.1 z.2 : ℂ)

/-- `g S` is the logarithmic derivative of `det M(iS)`: for each cutoff `X > 0` the determinant is
positive and differentiable in `S`, and the logarithmic derivatives converge to `g S` as `X → ∞`.
For a fixed cutoff the logarithmic derivative is the trace of `M⁻¹ ∂_S M`. -/
def HasLogDeriv (d : ℝ → ℝ → ℂ) (g : ℝ → ℝ) : Prop :=
  (∀ X > 0, ∀ S, 0 < (d X S).re ∧ (d X S).im = 0 ∧ DifferentiableAt ℝ (d X) S) ∧
  ∀ S, Tendsto (fun X => deriv (fun t => Real.log (d X t).re) S) atTop (𝓝 (g S))

/-- `I` is the value of the Endo-Castin integral, Eq. (4),
`Σ_{ℓ,ε} (ℓ+1/2) ∫ dS/(2π) sin(ωS)/sh(ω) d/dS ln det M^{(ℓ,ε)}(iS)`:
all logarithmic derivatives exist, the integrals converge absolutely, and the sum over the
channels converges absolutely to `I`. -/
def HasTraceIntegral (d : ℕ → Bool → ℝ → ℝ → ℂ) (ω I : ℝ) : Prop :=
  ∃ g : ℕ → Bool → ℝ → ℝ, (∀ ℓ ε, HasLogDeriv (d ℓ ε) (g ℓ ε)) ∧
    (∀ ℓ ε, Integrable fun S => Real.sin (ω * S) * g ℓ ε S) ∧
    HasSum (fun c : ℕ × Bool => ((c.1 : ℝ) + 1 / 2) / (2 * Real.pi * Real.sinh ω) *
      ∫ S, Real.sin (ω * S) * g c.1 c.2 S) I

/-- The Legendre polynomial `P_ℓ(cos β)`, as the central rotation matrix element. -/
def legendre (ℓ : ℕ) (β : ℝ) : ℝ := (rot ℓ β ⟨ℓ, by omega⟩ ⟨ℓ, by omega⟩).re

/-- The three-body Efimov function `Λ_ℓ(iS)` for two up and one down particle:
the contact form of the `2+1` problem on `|q|^(-2+iS) Y_ℓ`, divided by its diagonal part. -/
def efimov21 (α : ℝ) (ℓ : ℕ) (S : ℝ) : ℝ :=
  1 + 1 / (2 * Real.pi * Real.sqrt (1 - (α / (1 + α)) ^ 2)) *
    ∫ β in (0 : ℝ)..Real.pi, Real.sin β * legendre ℓ β *
      ∫ x : ℝ, Real.cos (S * x) / (Real.cosh x + α / (1 + α) * Real.cos β)

/-- The analogue of `HasTraceIntegral` for `2+1` particles, Endo and Castin (2016), Eq. (93). -/
def HasTraceIntegral21 (α ω I : ℝ) : Prop :=
  (∀ ℓ S, 0 < efimov21 α ℓ S ∧ DifferentiableAt ℝ (efimov21 α ℓ) S) ∧
  (∀ ℓ, Integrable fun S => Real.sin (ω * S) * deriv (fun t => Real.log (efimov21 α ℓ t)) S) ∧
  HasSum (fun ℓ : ℕ => (2 * (ℓ : ℝ) + 1) / (4 * Real.pi * Real.sinh ω) *
    ∫ S, Real.sin (ω * S) * deriv (fun t => Real.log (efimov21 α ℓ t)) S) I

/-! ## Part 4. Statements -/

/-- The statistical correction for two decoupled pairs, `1/(32 ch ω ch³(ω/2))`. -/
def pairCorrection (ω : ℝ) : ℝ := 1 / (32 * Real.cosh ω * Real.cosh (ω / 2) ^ 3)

/-- Checks of conventions: the cluster combinations vanish for independent species, and `rot` is
the identity at angle zero. -/
def Convention : Prop :=
  (∀ a b c x y : ℝ, log21 a b x (a * x) (b * x) = 0 ∧
    log31 a b c x (a * x) (b * x) (c * x) = 0 ∧
    log22 a b x y (a * x) (b * x) (a * y) (b * y) = 0) ∧
  ∀ ℓ, rot ℓ 0 = 1

/-- The `3+1` integral is well defined at mass ratio `α`. -/
def TraceFormula31 (α : ℝ) : Prop := ∀ ω > 0, ∃ I, HasTraceIntegral (det31 α) ω I

/-- The `2+2` integral is well defined at mass ratio `α`. -/
def TraceFormula22 (α : ℝ) : Prop := ∀ ω > 0, ∃ I, HasTraceIntegral (det22 α) ω I

/-- The partition functions of up to `3+1` and `2+2` trapped particles are finite. -/
def PartitionFinite (α : ℝ) : Prop := ∀ ω > 0, Finite31 α ω ∧ Finite22 α ω

/-- The third-order formula for `B_{2,1}` at mass ratio `α`. -/
def ThirdCluster (α : ℝ) : Prop :=
  ∀ ω > 0, Finite21 α ω ∧ HasTraceIntegral21 α ω (B21 α ω)

/-- The Endo-Castin formula `B_{3,1} = I_{3,1}` at mass ratio `α`, for every trap frequency. -/
def FourthCluster31 (α : ℝ) : Prop :=
  ∀ ω > 0, Finite31 α ω ∧ HasTraceIntegral (det31 α) ω (B31 α ω)

/-- The Endo-Castin formula `B_{2,2} = I_{2,2} + 1/(32 ch ω ch³(ω/2))` at mass ratio `α`, for every
trap frequency. -/
def FourthCluster22 (α : ℝ) : Prop :=
  ∀ ω > 0, Finite22 α ω ∧ HasTraceIntegral (det22 α) ω (B22 α ω - pairCorrection ω)

/-- The full target: both formulas on their ranges of the mass ratio. The number `68/5 = 13.6` is
just below the three-body Efimov threshold `13.6069…`. -/
def EndoCastin : Prop :=
  (∀ α : ℝ, 0 < α → α ≤ 9 / 2 → FourthCluster31 α) ∧
  ∀ α : ℝ, 5 / 68 < α → α < 68 / 5 → FourthCluster22 α

end Virial4
