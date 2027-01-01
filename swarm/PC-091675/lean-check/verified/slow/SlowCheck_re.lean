module
public import QS.Lib.ClockZeroPlaceSlowCode
public section
namespace QS.ClockCurve.Curve.ZeroPlace.Code.Slow

open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula

set_option maxRecDepth 1000000 in
set_option maxHeartbeats 16000000 in
theorem split_re : test endW rangeS (0,2,0) (cut second) (normal (num (-1))) r1 = true := by decide +kernel
#print axioms split_re
end QS.ClockCurve.Curve.ZeroPlace.Code.Slow
