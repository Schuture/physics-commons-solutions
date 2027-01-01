import QS.Data.ClockProfileSteps

/- Diagnostic only. No theorem, axiom or proof export. Compute the
original unsimplified predicate from the pinned source. -/
open QS.ClockProfile

def compareClock (s : Kind) : Bool := @decide s.Agrees s.agreesTest

#eval compareClock .fast
#eval compareClock .linear
