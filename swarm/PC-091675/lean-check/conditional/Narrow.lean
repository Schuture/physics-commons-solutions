import Joined
import PressurePart
import ConicRows
import QS.Proofs.IndependentClockExclusion
import QS.Proofs.ParticularAlgebraicity
import QS.Proofs.ThirdSpeedExclusion

open QS
namespace Verification.Narrow

theorem geometry (finite : Diagnostic.transverseTests = true)
    (clock : ClockCases) (places : ParticularPlaces) : QS.Rigidity := by
  have a := Diagnostic.transverse finite
  letI : ParticularAlg.Fast.Branch.Signed.StarSeries.Compute.StarTest := ⟨a.1⟩
  letI : IndependentClock.Shell.CutTest.ShellTest := ⟨a.2⟩
  have rows := ConicRows.assemble ParticularAlgebraicity.with_tests places clock ThirdSpeedExclusion.proof
  exact Joined.geometry finite
    (PressurePart.pressure rows.1 rows.2.1 rows.2.2 IndependentClockExclusion.with_test)

theorem application (finite : Diagnostic.transverseTests = true)
    (clock : ClockCases) (places : ParticularPlaces)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (geometry finite clock places) h law mass moment charge many omni

#print ParticularAlgebraicity.with_tests
#print IndependentClockExclusion.with_test
#print axioms ThirdSpeedExclusion.proof
#print axioms ParticularAlgebraicity.with_tests
#print axioms IndependentClockExclusion.with_test
#print geometry
#print application
#print axioms geometry
#print axioms application
end Verification.Narrow
