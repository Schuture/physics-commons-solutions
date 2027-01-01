import RowReduction
import QS.Proofs.RankOneCircle

/-! In the separate conditional workspace, the upstream proof has a
different name and takes the printed propositions as parameters. -/
open QS
namespace Verification.RankChecks

#print QS.LargeTilt.Series.Data.TiltTest
variable [test0 : QS.LargeTilt.Series.Data.TiltTest]
#print QS.IndependentClock.Shell.CutTest.ShellTest
variable [test1 : QS.IndependentClock.Shell.CutTest.ShellTest]
#print QS.ParticularAlg.Fast.Branch.Signed.StarSeries.Compute.StarTest
variable [test2 : QS.ParticularAlg.Fast.Branch.Signed.StarSeries.Compute.StarTest]
#print QS.AngularHOne.System.AngularTest
variable [test3 : QS.AngularHOne.System.AngularTest]

theorem geometry (fifth : PressureP5Rigidity) : QS.Rigidity :=
  Replay.rigidityReduction RankOneCircle.with_tests
    (DefiniteCircle.of_companions ClosedFrenetCircle.proof DefiniteBoozerDisk.proof
      RadialTransport.proof PressureRows.proof fifth)

theorem application (fifth : PressureP5Rigidity)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (geometry fifth) h law mass moment charge many omni

#print QS.TransverseKernelRigidity.with_tests
#print QS.RankOneCircle.with_tests
#print geometry
#print application
#print axioms QS.TransverseKernelRigidity.with_tests
#print axioms QS.RankOneCircle.with_tests
#print axioms geometry
#print axioms application
end Verification.RankChecks
