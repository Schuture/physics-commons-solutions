module

public import QS.Proofs.ClockProfileSteps
public import FastIdentity
public import LinearIdentity

/- The two computations from ClockProfileIdentity can run while the steps
are being checked. Apply them here to the original proofs of the steps. -/
public section
namespace QS.ClockProfile.Kind

theorem fast_agrees : fast.Agrees := fast_from_valid fast_steps

theorem linear_agrees : linear.Agrees := linear_from_valid linear_steps

#print axioms fast_agrees
#print axioms linear_agrees
end QS.ClockProfile.Kind
