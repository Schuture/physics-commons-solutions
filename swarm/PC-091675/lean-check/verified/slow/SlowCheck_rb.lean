module
public import QS.Lib.ClockZeroPlaceSlowCode
public section
namespace QS.ClockCurve.Curve.ZeroPlace.Code.Slow

open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula

set_option maxRecDepth 1000000 in
set_option maxHeartbeats 16000000 in
theorem split_rb : test cap rangeS (0,5,0) second highR (mul (num (-375840)) J) = true := by decide +kernel
#print axioms split_rb
end QS.ClockCurve.Curve.ZeroPlace.Code.Slow
