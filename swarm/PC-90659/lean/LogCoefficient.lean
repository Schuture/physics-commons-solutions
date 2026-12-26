import SliceProfile
/- The comparison functional with the specified polarization (K).
   No hypothesis about analytic behavior at q = 0 remains here. -/
open Filter MeasureTheory
open scoped Topology
namespace Jellium
open Insertion
noncomputable section

def fullComparison (rs : ℝ) := comparisonEnergy polarization rs

theorem combined_energy_bound :
    ∃ K r₀ : ℝ, 0<K ∧ 0<r₀ ∧ ∀ rs : ℝ, 0<rs → rs<r₀ →
      |fullComparison rs-logCoefficient*Real.log rs-gmbConstant-gmbLambda*rs*Real.log rs| ≤ K*rs :=
  comparison_asymptotic combined_profile

theorem combined_energy_limit :
    Tendsto (fun rs => (fullComparison rs-logCoefficient*Real.log rs-gmbConstant) /
      (rs*Real.log rs)) (𝓝[>] (0:ℝ)) (𝓝 gmbLambda) := by
  obtain ⟨K,δ,_,hδ,h⟩ := combined_energy_bound
  exact quotient_limit (F:=fun rs => fullComparison rs-logCoefficient*Real.log rs-gmbConstant)
    (c:=gmbLambda) (K:=K) hδ h

/-- Only the two-sided physical comparison, proved on paper, is assumed. -/
theorem sharp_of_physical_bound (hc : PhysicalComparison polarization) :
    PhysicalGMBSharp := sharp_of_comparison combined_profile hc

end
end Jellium

#print axioms Jellium.combined_energy_bound
#print axioms Jellium.combined_energy_limit
#print axioms Jellium.sharp_of_physical_bound
