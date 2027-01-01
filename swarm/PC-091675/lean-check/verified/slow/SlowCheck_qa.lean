module
public import QS.Lib.ClockZeroPlaceSlowCode
public section
namespace QS.ClockCurve.Curve.ZeroPlace.Code.Slow

open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula

set_option maxRecDepth 1000000 in
set_option maxHeartbeats 16000000 in
theorem split_qa : test middle pole (2,1,1) first start openQ = true := by decide +kernel
#print axioms split_qa
end QS.ClockCurve.Curve.ZeroPlace.Code.Slow
