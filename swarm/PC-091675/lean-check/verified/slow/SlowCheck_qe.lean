module
public import QS.Lib.ClockZeroPlaceSlowCode
public section
namespace QS.ClockCurve.Curve.ZeroPlace.Code.Slow

open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula

set_option maxRecDepth 1000000 in
set_option maxHeartbeats 16000000 in
theorem split_qe : test endW rangeS (2,0,0) (cut first) (normal (num (-1))) q1 = true := by decide +kernel
#print axioms split_qe
end QS.ClockCurve.Curve.ZeroPlace.Code.Slow
