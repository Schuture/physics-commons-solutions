module
public import QS.Lib.ClockZeroPlaceSlowCode
public section
namespace QS.ClockCurve.Curve.ZeroPlace.Code.Slow

open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula

set_option maxRecDepth 1000000 in
set_option maxHeartbeats 16000000 in
theorem split_ra : test middle pole (0,3,1) second lowR (mul (num (-19872)) n) = true := by decide +kernel
#print axioms split_ra
end QS.ClockCurve.Curve.ZeroPlace.Code.Slow
