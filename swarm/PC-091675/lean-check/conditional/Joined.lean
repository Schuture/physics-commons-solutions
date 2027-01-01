import RankChecks
import Calculations

/-! In the two-parameter rank experiment, connect the arithmetic tests
to the complete geometric assertion and the orbit formulation. -/
open QS
namespace Verification.Joined

theorem rank (h : Diagnostic.transverseTests = true) : TransverseKernelRigidity := by
  have a := Diagnostic.transverse h
  letI : ParticularAlg.Fast.Branch.Signed.StarSeries.Compute.StarTest := ⟨a.1⟩
  letI : IndependentClock.Shell.CutTest.ShellTest := ⟨a.2⟩
  exact TransverseKernelRigidity.with_tests

theorem geometry (h : Diagnostic.transverseTests = true) (fifth : PressureP5Rigidity) :
    QS.Rigidity :=
  from_rows (rank h) fifth

theorem application (finite : Diagnostic.transverseTests = true) (fifth : PressureP5Rigidity)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (geometry finite fifth) h law mass moment charge many omni

#print Diagnostic.transverseTests
#print rank
#print geometry
#print application
#print axioms rank
#print axioms geometry
#print axioms application
end Verification.Joined
