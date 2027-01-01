module
public import QS.Proofs.PlaceMixtureLineCheck
public section
namespace QS.PressurePlace.LiftJet.Line.Mix.Slope
open HalfUnit

set_option maxRecDepth 100000 in
set_option maxHeartbeats 1000000000 in
theorem LineClaim_left_ok : left.test [LinearLeft.p0,LinearLeft.p1,LinearLeft.p2,LinearLeft.p3] = true := by decide +kernel

#print axioms LineClaim_left_ok
end QS.PressurePlace.LiftJet.Line.Mix.Slope
