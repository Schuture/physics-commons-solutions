module

public import QS.Data.ClockProfileSteps

/- Reorder the two independent calculations from QS.Proofs.ClockProfileIdentity.
The Valid hypothesis is instantiated in the final assembly. -/
public section
namespace QS.ClockProfile.Kind

-- The linear case has the same nested reads.
set_option maxRecDepth 1000000 in
-- Compute the residuals and projections in the second quadratic field.
set_option maxHeartbeats 1000000000 in
theorem linear_from_valid (linear_steps : linear.steps.Valid) : linear.Agrees := by
  simp only [Agrees,pivotTest,rcTest,rows,project,lower,energy,solution,rest,
    pivotR,pivotRc,H4,linear_steps.quad,linear_steps.mixed,linear_steps.full]
  decide +kernel

end QS.ClockProfile.Kind
