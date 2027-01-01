module
public import QS.Lib.ClockZeroPlaceSlowCode
public section
namespace QS.ClockCurve.Curve.ZeroPlace.Code.Slow

open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula

set_option maxRecDepth 1000000 in
set_option maxHeartbeats 16000000 in
theorem split_qb : test cap rangeS (2,3,0) first edge edgeQ = true := by decide +kernel
#print axioms split_qb
end QS.ClockCurve.Curve.ZeroPlace.Code.Slow
