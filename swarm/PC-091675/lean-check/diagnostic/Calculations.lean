import ClockTest
import ShellTest
import StarTest

/-! Input-side check. All conclusions here are conditional on explicitly
named Boolean values. There is no appeal to a compiled decision oracle. -/

open QS QS.ClockProfile
open QS.ParticularAlg.Fast.Branch.Signed.StarSeries
namespace Diagnostic

def transverseTests : Bool := Star.test && Shell.test
def profileTests : Bool :=
  (valid .fast && finalRows .fast) && (valid .linear && finalRows .linear)

theorem transverse (checked : transverseTests = true) :
    (Compute.check 23 && Compute.pole) = true ∧
    IndependentClock.Shell.CutTest.check = true := by
  simpa only [transverseTests, Bool.and_eq_true, Star.test_eq, Shell.test_eq] using checked

theorem profiles (checked : profileTests = true) :
    Kind.fast.Agrees ∧ Kind.linear.Agrees := by
  have eqs := Bool.and_eq_true_iff.mp checked
  exact ⟨agreed _ eqs.1, agreed _ eqs.2⟩

#print transverseTests
#print profileTests
#check transverse
#check profiles
#print axioms transverse
#print axioms profiles
end Diagnostic
