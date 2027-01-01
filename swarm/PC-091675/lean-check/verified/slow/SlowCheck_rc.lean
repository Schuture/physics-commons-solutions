module
public import QS.Lib.ClockZeroPlaceSlowCode
public section
namespace QS.ClockCurve.Curve.ZeroPlace.Code.Slow

open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula

set_option maxRecDepth 1000000 in
set_option maxHeartbeats 16000000 in
theorem split_rc : test reg rangeS (0,3,0) second (normal (num 0)) r0 = true := by decide +kernel
#print axioms split_rc
end QS.ClockCurve.Curve.ZeroPlace.Code.Slow
