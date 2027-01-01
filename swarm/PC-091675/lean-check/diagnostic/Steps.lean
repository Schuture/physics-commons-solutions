import QS.Data.ClockProfileSteps
/- Diagnostic only. This file exports no proof. -/
open QS.ClockProfile
def checkStepList (s : Kind) :=
  let w := s.steps
  [decide (w.solve 2 = w.pair 2), decide (w.fromMix = w.current),
   decide (w.solve 3 = w.pair 3), decide (w.solve 4 = w.pair 4),
   decide (w.solve 5 = w.pair 5), decide (w.solve 6 = w.pair 6)]
#eval checkStepList .fast
#eval checkStepList .linear
