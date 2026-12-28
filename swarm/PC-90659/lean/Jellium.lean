import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.GroupTheory.Perm.Sign
import Mathlib.Data.EReal.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Log.Basic

open MeasureTheory Filter
open scoped BigOperators ContDiff Topology

namespace Jellium

/-- n particles of each of the two spin species. -/
abbrev Electron (n : ℕ) := Fin 2 × Fin n
abbrev Coord (n : ℕ) := Electron n × Fin 3
abbrev Config (n : ℕ) := Coord n → ℝ
abbrev Point := Fin 3 → ℝ

def cube : Set Point := {y | ∀ a, 0 < y a ∧ y a < 1}
def configCube (n : ℕ) : Set (Config n) := {x | ∀ k, 0 < x k ∧ x k < 1}

noncomputable def basis {n : ℕ} (k : Coord n) : Config n := Pi.single k 1
def position {n : ℕ} (x : Config n) (i : Electron n) : Point := fun a => x (i, a)

/-- Euclidean Coulomb distance, independent of the ambient function-space norm. -/
noncomputable def separation (x y : Point) : ℝ :=
  Real.sqrt (∑ a : Fin 3, (x a - y a)^2)

/-- The collision value is zero by real reciprocal convention; the diagonal is null. -/
noncomputable def coulomb (x y : Point) : ℝ := (separation x y)⁻¹

/-- Uniform unit density on the unit cube, with the physical Coulomb kernel. -/
noncomputable def backgroundAt (x : Point) : ℝ := ∫ y in cube, coulomb x y
noncomputable def backgroundSelf : ℝ := ∫ x in cube, backgroundAt x

def permute {n : ℕ} (s : Fin 2) (p : Equiv.Perm (Fin n)) (x : Config n) : Config n :=
  fun k => if k.1.1 = s then x ((k.1.1, p k.1.2), k.2) else x k

/-- Fixed Sz=0 sector: antisymmetry within each species is equivalent to the
usual two-spin fermionic space, without restricting the spatial correlations. -/
def Antisymmetric {n : ℕ} (ψ : Config n → ℂ) : Prop :=
  ∀ (s : Fin 2) (p : Equiv.Perm (Fin n)) (x : Config n),
    ψ (permute s p x) = ((Equiv.Perm.sign p : ℤ) : ℂ) * ψ x

noncomputable def mass {n : ℕ} (ψ : Config n → ℂ) : ℝ :=
  ∫ x, ‖ψ x‖^2

/-- The smooth compactly supported Dirichlet quadratic-form core. Taking its
infimum equals taking the full H¹₀ form-domain infimum by core density.
No Slater-determinant, finite-basis, or independent-particle restriction is used. -/
def Core {n : ℕ} (ψ : Config n → ℂ) : Prop :=
  ContDiff ℝ ∞ ψ ∧ HasCompactSupport ψ ∧
  tsupport ψ ⊆ configCube n ∧ Antisymmetric ψ ∧ mass ψ = 1

noncomputable def kinetic {n : ℕ} (ψ : Config n → ℂ) : ℝ :=
  (1 / 2 : ℝ) * ∑ k : Coord n, ∫ x, ‖fderiv ℝ ψ x (basis k)‖^2

/-- Half the ordered off-diagonal sum counts every electron pair exactly once. -/
noncomputable def pairEnergy {n : ℕ} (ψ : Config n → ℂ) : ℝ :=
  (1 / 2 : ℝ) * ∑ i : Electron n, ∑ j : Electron n,
    if i = j then 0 else ∫ x, ‖ψ x‖^2 * coulomb (position x i) (position x j)

noncomputable def electronBackground {n : ℕ} (ψ : Config n → ℂ) : ℝ :=
  ∑ i : Electron n, ∫ x, ‖ψ x‖^2 * backgroundAt (position x i)

def particles (n : ℕ) : ℝ := 2 * (n : ℝ)

/-- Neutrality: L³ = (2n) (4π/3) rs³. rs and L are in Bohr radii. -/
noncomputable def boxLength (n : ℕ) (rs : ℝ) : ℝ :=
  (particles n * (4 * Real.pi / 3)) ^ (1 / 3 : ℝ) * rs

/-- Hartree units: kinetic coefficient 1/2, ee charge 1, uniform positive
background of total charge 2n. Coordinates have been dilated to the unit cube;
the normalized wavefunction includes the unitary Jacobian factor. -/
noncomputable def formEnergy {n : ℕ} (rs : ℝ) (ψ : Config n → ℂ) : ℝ :=
  kinetic ψ / (boxLength n rs)^2 +
  (pairEnergy ψ - particles n * electronBackground ψ +
    (particles n)^2 / 2 * backgroundSelf) / boxLength n rs

/-- Extended-real infimum has no empty-set or unbounded-real-infimum default. -/
noncomputable def groundEnergy (n : ℕ) (rs : ℝ) : EReal :=
  sInf {e : EReal | ∃ ψ : Config n → ℂ, Core ψ ∧ e = (formEnergy rs ψ : EReal)}

/-- The sequence uses n=m+1, hence N=2(m+1)>0, at exactly fixed density. -/
noncomputable def energyPerParticle (rs : ℝ) (m : ℕ) : EReal :=
  groundEnergy (m + 1) rs / (particles (m + 1) : EReal)

noncomputable def fermiMomentum (rs : ℝ) : ℝ :=
  (9 * Real.pi / 4) ^ (1 / 3 : ℝ) / rs

/-- Homogeneous unpolarized Fermi-sea HF energy per particle, in Hartrees. -/
noncomputable def homogeneousHF (rs : ℝ) : ℝ :=
  (3 / 10 : ℝ) * (fermiMomentum rs)^2 - (3 / (4 * Real.pi)) * fermiMomentum rs

noncomputable def logCoefficient : ℝ := (1 - Real.log 2) / Real.pi^2

/-- Finite thermodynamic energy is established, not assumed; it is taken
before rs tends to zero. Both directions of the exact logarithm are required. -/
def PhysicalLogarithm : Prop :=
  ∃ e : ℝ → ℝ,
    (∀ rs : ℝ, 0 < rs →
      Tendsto (energyPerParticle rs) atTop (𝓝 (e rs : EReal))) ∧
    Tendsto (fun rs => (e rs - homogeneousHF rs) / Real.log rs)
      (𝓝[Set.Ioi 0] 0) (𝓝 logCoefficient)

/-- Known structural facts, scoring zero. -/
def Baseline : Prop :=
  (∀ n : ℕ, ∀ ψ : Config n → ℂ, 0 ≤ kinetic ψ ∧ 0 ≤ pairEnergy ψ) ∧
  (∀ n : ℕ, ∀ rs : ℝ, ∀ ψ : Config n → ℂ, Core ψ →
    groundEnergy n rs ≤ (formEnergy rs ψ : EReal))

end Jellium
