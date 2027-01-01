import Narrow
import QS.Proofs.ClockCurveExclusionLocalP5

/-! The profile Boolean is the same one as in the exact test equivalences.
The build script inserts the still-required finite instances from conics5. -/
open QS
namespace Verification.ClockJoin
#print QS.ClockCurve.Curve.Divergent.DivergentTest
variable [QS.ClockCurve.Curve.Divergent.DivergentTest]
#print QS.ClockCurve.Curve.OrdinaryPole.Series.Divergent.PoleTest
variable [QS.ClockCurve.Curve.OrdinaryPole.Series.Divergent.PoleTest]
#print QS.ClockCurve.Curve.ZeroPlace.Code.Slow.SlowTest
variable [QS.ClockCurve.Curve.ZeroPlace.Code.Slow.SlowTest]

theorem cases_of_profile (profile : Diagnostic.profileTests = true) : ClockCases := by
  have hp := Diagnostic.profiles profile
  letI : ClockProfile.Kind.ProfileTest := ⟨hp.1, hp.2⟩
  exact fun u inc => u.conics5 inc

theorem geometry (finite : Diagnostic.transverseTests = true)
    (profile : Diagnostic.profileTests = true) (places : ParticularPlaces) : QS.Rigidity :=
  Narrow.geometry finite (cases_of_profile profile) places

theorem application (finite : Diagnostic.transverseTests = true)
    (profile : Diagnostic.profileTests = true) (places : ParticularPlaces)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (geometry finite profile places) h law mass moment charge many omni

#check @ClockCurve.Curve.conics5
#print cases_of_profile
#print axioms ClockCurve.Curve.conics5
#print axioms cases_of_profile
#print geometry
#print application
#print axioms geometry
#print axioms application
end Verification.ClockJoin
