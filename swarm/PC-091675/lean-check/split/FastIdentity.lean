module

public import QS.Data.ClockProfileSteps

/- Reorder the two independent calculations from QS.Proofs.ClockProfileIdentity.
The Valid hypothesis is instantiated in the final assembly. -/
public section
namespace QS.ClockProfile.Kind

-- The nested reads of the packed terms exceed the default depth.
set_option maxRecDepth 1000000 in
-- Compute all eight residuals from the verified state and compare every term.
set_option maxHeartbeats 1000000000 in
theorem fast_from_valid (fast_steps : fast.steps.Valid) : fast.Agrees := by
  simp only [Agrees,pivotTest,rcTest,rows,project,lower,energy,solution,rest,
    pivotR,pivotRc,H4,fast_steps.quad,fast_steps.mixed,fast_steps.full]
  decide +kernel

end QS.ClockProfile.Kind
