import ClockJoin
import QS.Proofs.ParticularPlaces
import PlaceProof

/-! The only additional premises are finite calculations. The build
script prints and inserts any still required instance arguments. -/
open QS
namespace Verification.FiniteConclusion
#print QS.ClockCurve.Curve.Divergent.DivergentTest
variable [QS.ClockCurve.Curve.Divergent.DivergentTest]
#print QS.ClockCurve.Curve.OrdinaryPole.Series.Divergent.PoleTest
variable [QS.ClockCurve.Curve.OrdinaryPole.Series.Divergent.PoleTest]
#print QS.ClockCurve.Curve.ZeroPlace.Code.Slow.SlowTest
variable [QS.ClockCurve.Curve.ZeroPlace.Code.Slow.SlowTest]
#print QS.PressurePlace.Pole.HalfSeries.Partner.HalfTest
variable [QS.PressurePlace.Pole.HalfSeries.Partner.HalfTest]
#print QS.PressurePlace.LiftJet.Spin.Pull.Branch.PullTest
variable [QS.PressurePlace.LiftJet.Spin.Pull.Branch.PullTest]
#print QS.PressurePlace.LiftJet.Line.Mix.Slope.LineTest
variable [QS.PressurePlace.LiftJet.Line.Mix.Slope.LineTest]
#print QS.PressurePlace.LiftJet.Spin.Drop.DropTest
variable [QS.PressurePlace.LiftJet.Spin.Drop.DropTest]

theorem geometry (finite : Diagnostic.transverseTests = true)
    (profile : Diagnostic.profileTests = true) : QS.Rigidity := by
  letI : PressurePlace.SignedZero.Quartic.PlaceTest :=
    PressurePlace.SignedZero.Quartic.testProof
  exact ClockJoin.geometry finite profile ParticularPlaces.with_test

theorem application (finite : Diagnostic.transverseTests = true)
    (profile : Diagnostic.profileTests = true)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (geometry finite profile) h law mass moment charge many omni

#check @ParticularPlaces.with_test
#print axioms PressurePlace.SignedZero.Quartic.testProof
#print axioms ParticularPlaces.with_test
#print Diagnostic.transverseTests
#print Diagnostic.profileTests
#print geometry
#print application
#print axioms geometry
#print axioms application
end Verification.FiniteConclusion
