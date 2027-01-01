module
public import QS.Lib.ClockZeroPlaceSlowCode
public section
namespace QS.ClockCurve.Curve.ZeroPlace.Code.Slow

open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula

set_option maxRecDepth 1000000 in
set_option maxHeartbeats 16000000 in
theorem split_e : Input.valid Input.E = true := by decide +kernel
#print axioms split_e
end QS.ClockCurve.Curve.ZeroPlace.Code.Slow
