import JelliumGMB

open MeasureTheory Filter
open scoped Topology

namespace Jellium

/-- DuBois / Carr–Maradudin coefficient of r_s log r_s, in Hartrees per electron:
lambda_1 = alpha/(4 pi^3) * (7 pi^2/6 - 12 log 2 - 1) ≈ 0.00922921, alpha = (4/(9 pi))^(1/3). -/
noncomputable def nextCoefficient : ℝ :=
  gmbAlpha / (4 * Real.pi^3) * (7 * Real.pi^2 / 6 - 12 * Real.log 2 - 1)

/-- Correlation energy remainder after the Gell-Mann–Brueckner terms. -/
noncomputable def gmbRemainder (e : ℝ → ℝ) (rs : ℝ) : ℝ :=
  e rs - homogeneousHF rs - logCoefficient * Real.log rs - gmbConstant

/-- Finite thermodynamic energies at every positive density parameter (proved, not assumed). -/
def ThermoLimit (e : ℝ → ℝ) : Prop :=
  ∀ rs : ℝ, 0 < rs → Tendsto (energyPerParticle rs) atTop (𝓝 (e rs : EReal))

/-- Milestone 1: a power rate for the Gell-Mann–Brueckner formula. -/
def GMBRate : Prop :=
  ∃ e : ℝ → ℝ, ThermoLimit e ∧
    ∃ γ K r₀ : ℝ, 0 < γ ∧ 0 < r₀ ∧
      ∀ rs : ℝ, 0 < rs → rs < r₀ → |gmbRemainder e rs| ≤ K * rs ^ γ

/-- Milestone 2: no stronger logarithm, remainder O(r_s |log r_s|). -/
def NoSquareLog : Prop :=
  ∃ e : ℝ → ℝ, ThermoLimit e ∧
    ∃ K r₀ : ℝ, 0 < r₀ ∧
      ∀ rs : ℝ, 0 < rs → rs < r₀ → |gmbRemainder e rs| ≤ K * (rs * |Real.log rs|)

/-- Milestone 3 (success): the r_s log r_s coefficient, with an O(r_s) error. -/
def PhysicalNextOrder : Prop :=
  ∃ e : ℝ → ℝ, ThermoLimit e ∧
    ∃ K r₀ : ℝ, 0 < r₀ ∧
      ∀ rs : ℝ, 0 < rs → rs < r₀ →
        |gmbRemainder e rs - nextCoefficient * (rs * Real.log rs)| ≤ K * rs

end Jellium
