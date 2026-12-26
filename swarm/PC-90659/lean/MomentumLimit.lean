import MomentumPair
import LogCoefficient
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium
open Insertion
noncomputable section
set_option maxHeartbeats 2000000

/-- With the real part inside the momentum integral, as in (F). -/
theorem momentum_real {u : ℝ} (hu : 0 < u) (q : ℝ) :
    momentumP (q,u) =
      (∫ v : pairSpace, (luneSign q v.1.1 v.2.1 * luneSign q v.1.2 v.2.2 /
        ((v.1.1-v.1.2)^2 + ‖v.2.1-v.2.2‖^2)) *
          (exchangeW u v.1.1 v.1.2).re ∂pairMeasure) / (16*Real.pi^2*q^2) := by
  have h := Complex.reCLM.integral_comp_comm (row_integrable hu q)
  simp only [Complex.reCLM_apply, exchangeRow, Complex.re_ofReal_mul] at h
  exact congrArg (fun r : ℝ => r / (16*Real.pi^2*q^2)) h.symm

theorem momentum_profile : Profile momentumP := by
  refine ⟨momentumP_meas, combined_profile.2.congr ?_⟩
  filter_upwards [quadrant_ae] with ⟨q,u⟩ h
  unfold diff
  rw [momentum_eq h.1 h.2]

theorem momentum_comparison_eq (rs : ℝ) :
    comparisonEnergy momentumP rs = fullComparison rs := by
  have hi : full momentumP (screeningParameter rs) =ᵐ[quadrant]
       full polarization (screeningParameter rs) := by
    filter_upwards [quadrant_ae] with ⟨q,u⟩ h
    unfold full
    rw [momentum_eq h.1 h.2]
  simp only [comparisonEnergy,fullComparison,insertion,integral_congr_ae hi]

theorem momentum_energy_bound :
    ∃ K r₀ : ℝ, 0<K ∧ 0<r₀ ∧ ∀ rs : ℝ, 0<rs → rs<r₀ →
      |comparisonEnergy momentumP rs-logCoefficient*Real.log rs-gmbConstant-
        gmbLambda*rs*Real.log rs| ≤ K*rs :=
  comparison_asymptotic momentum_profile

theorem momentum_energy_limit :
    Tendsto (fun rs => (comparisonEnergy momentumP rs-logCoefficient*Real.log rs-gmbConstant) /
      (rs*Real.log rs)) (𝓝[>] (0:ℝ)) (𝓝 gmbLambda) := by
  simp_rw [momentum_comparison_eq]
  exact combined_energy_limit

/-- The analytic polarization in this reduction uses the signed six-dimensional integral
    with the unintegrated Coulomb denominator and uncombined insertion coefficients. -/
theorem sharp_of_momentum_comparison (hc : PhysicalComparison momentumP) :
    PhysicalGMBSharp :=
  sharp_of_comparison momentum_profile hc

end
end Jellium
#print axioms Jellium.momentum_real
#print axioms Jellium.momentum_profile
#print axioms Jellium.momentum_energy_bound
#print axioms Jellium.momentum_energy_limit
#print axioms Jellium.sharp_of_momentum_comparison

