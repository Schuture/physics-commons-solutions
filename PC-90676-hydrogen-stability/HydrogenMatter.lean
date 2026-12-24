import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.GroupTheory.Perm.Sign
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Measure.Haar.InnerProductSpace

/-!
# Electrons and protons with Coulomb forces

`Ne` electrons and `Np` protons in all of three-dimensional space, in Hartree atomic units.
Both species are fermions of spin 1/2, and both kinds of particles move.
-/

open MeasureTheory
open scoped BigOperators ContDiff

namespace HydrogenMatter

noncomputable section

/-- Euclidean three-space. -/
abbrev E3 := EuclideanSpace ℝ (Fin 3)

/-- Particle labels: `Sum.inl i` is an electron and `Sum.inr k` is a proton. -/
abbrev Particle (Ne Np : ℕ) := Fin Ne ⊕ Fin Np

/-- Positions of all particles. The volume on this space is Lebesgue measure. -/
abbrev Config (Ne Np : ℕ) := Particle Ne Np → E3

/-- Values of the spin component `S_z` of all particles. -/
abbrev Spins (Ne Np : ℕ) := Particle Ne Np → Fin 2

/-- Wave functions of spins and positions. -/
abbrev Wave (Ne Np : ℕ) := Spins Ne Np → Config Ne Np → ℂ

/-- Proton mass in units of the electron mass. -/
def protonMass : ℝ := 183615 / 100

/-- Inverse mass of a particle: `1` for an electron and `1 / protonMass` for a proton. -/
def invMass {Ne Np : ℕ} : Particle Ne Np → ℝ :=
  Sum.elim (fun _ => 1) (fun _ => 1 / protonMass)

/-- Charge of a particle: `-1` for an electron and `1` for a proton. -/
def charge {Ne Np : ℕ} : Particle Ne Np → ℝ :=
  Sum.elim (fun _ => -1) (fun _ => 1)

/-- Fermi statistics. Exchanging electrons (positions and spins together) by `e` and protons by `p`
multiplies the wave function by `sign e * sign p`. -/
def Antisymmetric {Ne Np : ℕ} (ψ : Wave Ne Np) : Prop :=
  ∀ (e : Equiv.Perm (Fin Ne)) (p : Equiv.Perm (Fin Np)) (s : Spins Ne Np) (x : Config Ne Np),
    ψ (s ∘ Equiv.sumCongr e p) (x ∘ Equiv.sumCongr e p) =
      ((Equiv.Perm.sign e : ℤ) : ℂ) * ((Equiv.Perm.sign p : ℤ) : ℂ) * ψ s x

/-- Smooth compactly supported fermionic wave functions. They form a core of the quadratic form
of the Coulomb Hamiltonian, so a lower bound on them is a lower bound on the spectrum. -/
def Admissible {Ne Np : ℕ} (ψ : Wave Ne Np) : Prop :=
  (∀ s, ContDiff ℝ ∞ (ψ s) ∧ HasCompactSupport (ψ s)) ∧ Antisymmetric ψ

/-- Squared norm of the wave function. -/
def mass {Ne Np : ℕ} (ψ : Wave Ne Np) : ℝ :=
  ∑ s, ∫ x, ‖ψ s x‖ ^ 2

/-- Unit displacement of particle `i` along the coordinate axis `a`. -/
def direction {Ne Np : ℕ} (i : Particle Ne Np) (a : Fin 3) : Config Ne Np :=
  Pi.single i (EuclideanSpace.single a 1)

/-- Kinetic energy `∑ i, ‖∇ᵢ ψ‖² / (2 mᵢ)`. -/
def kinetic {Ne Np : ℕ} (ψ : Wave Ne Np) : ℝ :=
  ∑ i : Particle Ne Np, invMass i / 2 *
    ∑ a : Fin 3, ∑ s, ∫ x, ‖fderiv ℝ (ψ s) x (direction i a)‖ ^ 2

/-- Coulomb energy. Half of the sum over ordered pairs counts every pair once. The value `0` of the
kernel at a collision is irrelevant because collisions have measure zero. -/
def coulomb {Ne Np : ℕ} (ψ : Wave Ne Np) : ℝ :=
  (1 / 2 : ℝ) * ∑ i : Particle Ne Np, ∑ j : Particle Ne Np,
    if i = j then 0 else charge i * charge j * ∑ s, ∫ x, ‖ψ s x‖ ^ 2 / ‖x i - x j‖

/-- Quadratic form of the Hamiltonian. -/
def energy {Ne Np : ℕ} (ψ : Wave Ne Np) : ℝ := kinetic ψ + coulomb ψ

/-- `c` is a lower bound on the ground-state energy: `inf spec H ≥ c`. -/
def LowerBound (Ne Np : ℕ) (c : ℝ) : Prop :=
  ∀ ψ : Wave Ne Np, Admissible ψ → c * mass ψ ≤ energy ψ

/-- Binding energy `|E_a| = M / (2 (1 + M))` of the hydrogen atom. -/
def atomBinding : ℝ := protonMass / (2 * (1 + protonMass))

/-- Stability of matter with constant `b |E_a|` per particle, for all particle numbers. -/
def PerParticleBound (b : ℝ) : Prop :=
  ∀ Ne Np : ℕ, LowerBound Ne Np (-(b * atomBinding * ((Ne : ℝ) + Np)))

/-- The hypothesis of Fefferman in the form of Brydges and Martin, inequality (7.33): apart from the
vacuum and the atom, `H ≥ -B (Ne + Np - 1)` with one constant `B < |E_a|`. -/
def SharpStability : Prop :=
  ∃ B : ℝ, 0 < B ∧ B < atomBinding ∧ ∀ Ne Np : ℕ,
    (Ne, Np) ≠ (0, 0) → (Ne, Np) ≠ (1, 1) → LowerBound Ne Np (-(B * ((Ne : ℝ) + Np - 1)))

/-- The strict inequality `E > -(Ne + Np - 1) |E_a|` for all systems of three to `n` particles. -/
def SmallSystems (n : ℕ) : Prop :=
  ∀ Ne Np : ℕ, 3 ≤ Ne + Np → Ne + Np ≤ n →
    ∃ ε : ℝ, 0 < ε ∧ LowerBound Ne Np (-(atomBinding * ((Ne : ℝ) + Np - 1)) + ε)

/-- Sign convention: particles of one species only repel. -/
def Convention : Prop :=
  (∀ Ne : ℕ, LowerBound Ne 0 0) ∧ (∀ Np : ℕ, LowerBound 0 Np 0)

/-! ## Published theorems that a conditional proof may assume -/

namespace Literature

/-- Total electron density at `y` of a wave function of `n + 1` electrons. By antisymmetry the first
electron represents all of them. -/
def density {n : ℕ} (ψ : Wave (n + 1) 0) (y : E3) : ℝ :=
  ((n : ℝ) + 1) * ∑ s, ∫ z : Fin n → E3,
    ‖ψ s (Sum.elim (Fin.cons y z : Fin (n + 1) → E3) Fin.elim0)‖ ^ 2

/-- Coulomb energy `½ ∬ ρ(x) ρ(y) / |x - y|` of a charge density. -/
def directEnergy (ρ : E3 → ℝ) : ℝ :=
  (1 / 2 : ℝ) * ∫ p : E3 × E3, ρ p.1 * ρ p.2 / ‖p.1 - p.2‖

/-- Lieb-Thirring kinetic inequality for electrons of spin 1/2 with the constant of Frank,
Hundertmark, Jex and Nam, J. Eur. Math. Soc. 23 (2021) 2583, Theorem 1 with (6) and (7):
`T ≥ (3/10) (3π²)^(2/3) 1.456^(-2/3) ∫ ρ^(5/3)`. -/
def LiebThirring : Prop :=
  ∀ (n : ℕ) (ψ : Wave (n + 1) 0), Admissible ψ → mass ψ = 1 →
    (3 / 10 : ℝ) * (3 * Real.pi ^ 2) ^ (2 / 3 : ℝ) * (1456 / 1000 : ℝ) ^ (-(2 / 3) : ℝ) *
      ∫ y, density ψ y ^ (5 / 3 : ℝ) ≤ kinetic ψ

/-- Lieb-Oxford inequality with the constant of Lewin, Lieb and Seiringer,
Lett. Math. Phys. 112 (2022) 92, inequality (7):
`⟨∑ 1/|xᵢ - xⱼ|⟩ ≥ ½ ∬ ρ ρ / |x - y| - 1.58 ∫ ρ^(4/3)`. -/
def LiebOxford : Prop :=
  ∀ (n : ℕ) (ψ : Wave (n + 1) 0), Admissible ψ → mass ψ = 1 →
    directEnergy (density ψ) - (158 / 100 : ℝ) * ∫ y, density ψ y ^ (4 / 3 : ℝ) ≤ coulomb ψ

/-- No binding in Thomas-Fermi theory, for `K` nuclei of charge one (Teller; Lieb and Simon,
Adv. Math. 23 (1977) 22; Lieb, Rev. Mod. Phys. 53 (1981) 603). The energy of the neutral atom is
`-0.76874... (3/10)(3π²)^(2/3) / κ = -2.20725 / κ`, rounded here to `-2.2075 / κ`. -/
def ThomasFermiNoBinding : Prop :=
  ∀ (K : ℕ) (R : Fin K → E3) (κ : ℝ) (ρ : E3 → ℝ), Function.Injective R → 0 < κ →
    (∀ y, 0 ≤ ρ y) → Integrable ρ → Integrable (fun y => ρ y ^ (5 / 3 : ℝ)) →
    -(22075 / 10000 : ℝ) / κ * K ≤
      κ * (∫ y, ρ y ^ (5 / 3 : ℝ)) - (∑ k, ∫ y, ρ y / ‖y - R k‖) + directEnergy ρ +
        (1 / 2 : ℝ) * ∑ k, ∑ l, if k = l then 0 else 1 / ‖R k - R l‖

/-- The three published inequalities together. -/
def Inputs : Prop := LiebThirring ∧ LiebOxford ∧ ThomasFermiNoBinding

end Literature

end

end HydrogenMatter
