import Jellium
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan

open MeasureTheory Filter
open scoped Topology

namespace Jellium

/-- In Fermi units, k_F = (alpha * rs)⁻¹. -/
noncomputable def gmbAlpha : ℝ := (4 / (9 * Real.pi)) ^ (1 / 3 : ℝ)

/-- Long-wavelength Lindhard response on the imaginary axis for u > 0. -/
noncomputable def gmbRingKernel (u : ℝ) : ℝ := 1 - u * Real.arctan (1 / u)

/-- Constant from the long-wavelength ring sum, in Hartrees per electron. -/
noncomputable def gmbLongWavelength : ℝ :=
  logCoefficient * (Real.log (4 * gmbAlpha / Real.pi) - 1 / 2) +
    (3 / Real.pi^3) * ∫ u in Set.Ioi (0 : ℝ),
      (gmbRingKernel u)^2 * Real.log (gmbRingKernel u)

/-- Finite-momentum direct second-order correction in the same subtraction convention. -/
noncomputable def gmbDirectCorrection : ℝ :=
  1 / 4 + (-(11 / 6 : ℝ) - (8 / 3) * Real.log 2 + 2 * (Real.log 2)^2) / Real.pi^2

/-- ζ(3) as an absolutely convergent real series. -/
noncomputable def gmbZetaThree : ℝ :=
  ∑' n : ℕ, (1 : ℝ) / ((n : ℝ) + 1)^3

/-- Second-order exchange contribution in Hartrees per electron. -/
noncomputable def gmbSecondOrderExchange : ℝ :=
  Real.log 2 / 6 - 3 * gmbZetaThree / (4 * Real.pi^2)

noncomputable def gmbConstant : ℝ :=
  gmbLongWavelength + gmbDirectCorrection + gmbSecondOrderExchange

/-- First establish finite thermodynamic energies at fixed positive density
parameter. Then take the right-hand high-density limit through constant order. -/
def PhysicalGMB : Prop :=
  ∃ e : ℝ → ℝ,
    (∀ rs : ℝ, 0 < rs →
      Tendsto (energyPerParticle rs) atTop (𝓝 (e rs : EReal))) ∧
    Tendsto (fun rs => e rs - homogeneousHF rs - logCoefficient * Real.log rs)
      (𝓝[Set.Ioi 0] 0) (𝓝 gmbConstant)

end Jellium
