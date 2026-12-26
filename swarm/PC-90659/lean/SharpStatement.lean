import JelliumGMB

open Filter
open scoped Topology
namespace Jellium

noncomputable def gmbDirectLambda : ℝ := gmbAlpha * (Real.pi^2-6) / (24*Real.pi^3)
noncomputable def gmbInsertionLambda : ℝ := gmbAlpha * (Real.pi^2-12*Real.log 2) / (4*Real.pi^3)
noncomputable def gmbLambda : ℝ :=
  gmbAlpha/(4*Real.pi^3) * (7*Real.pi^2/6 - 12*Real.log 2 - 1)

/-- The requested limit together with the error claimed in the written proof.
    The spin-balanced energy, the Fermi-sea subtraction and the constant are
    exactly those of the seed. The fixed-density limit is taken first. -/
def PhysicalGMBSharp : Prop :=
  ∃ e : ℝ → ℝ,
    (∀ rs : ℝ, 0 < rs →
      Tendsto (energyPerParticle rs) atTop (𝓝 (e rs : EReal))) ∧
    (∃ K r₀ : ℝ, 0 < K ∧ 0 < r₀ ∧
      ∀ rs : ℝ, 0 < rs → rs < r₀ →
        |e rs - homogeneousHF rs - logCoefficient * Real.log rs - gmbConstant
          - gmbLambda * rs * Real.log rs| ≤ K * rs) ∧
    Tendsto (fun rs => (e rs - homogeneousHF rs - logCoefficient * Real.log rs
      - gmbConstant)/(rs * Real.log rs)) (𝓝[Set.Ioi 0] 0) (𝓝 gmbLambda)

end Jellium

