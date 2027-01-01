module
public import QS.Proofs.PlaceMixtureLineCheck
public section
namespace QS.PressurePlace.LiftJet.Line.Mix.Slope
open HalfUnit

set_option maxRecDepth 100000 in
set_option maxHeartbeats 1000000000 in
theorem LineClaim_right_ok : right.test
    [guarded LinearRight.p0,guarded LinearRight.p1,guarded LinearRight.p2] = true := by decide +kernel

#print axioms LineClaim_right_ok
end QS.PressurePlace.LiftJet.Line.Mix.Slope
