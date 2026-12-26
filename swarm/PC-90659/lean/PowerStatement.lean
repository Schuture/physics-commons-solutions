import JelliumGMB

open Filter
open scoped Topology
namespace Jellium

/-- Power-accurate Gell-Mann–Brueckner formula for the Hamiltonian of
    the supplied challenge, in Hartree units. The limit at fixed positive
    radius comes first. The constants need not be effective. -/
def PhysicalGMBPower : Prop :=
  ∃ e : ℝ → ℝ,
    (∀ rs : ℝ, 0 < rs →
      Tendsto (energyPerParticle rs) atTop (𝓝 (e rs : EReal))) ∧
    ∃ K r₀ : ℝ, 0 < K ∧ 0 < r₀ ∧
      ∀ rs : ℝ, 0 < rs → rs < r₀ →
        |e rs - homogeneousHF rs - logCoefficient * Real.log rs - gmbConstant|
          ≤ K * rs ^ (1/6653 : ℝ)

end Jellium

