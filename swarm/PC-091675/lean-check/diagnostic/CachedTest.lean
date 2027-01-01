import ClockTest
import QS.Lib.ClockProfileReuse

/-! The remaining calculations on the already computed profile polynomials. -/
open QS.ClockProfile
namespace Diagnostic

def recombinations (s : Kind) : Bool :=
  @decide _ s.cachedTest

theorem profile_checked (s : Kind) (steps : valid s && finalRows s)
    (tests : recombinations s = true) : s.Checked :=
  (agreed s steps).checked (@of_decide_eq_true _ s.cachedTest tests)

#check profile_checked
#print axioms profile_checked
end Diagnostic
