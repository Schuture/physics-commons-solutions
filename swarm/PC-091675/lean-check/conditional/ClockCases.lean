module
public import QS.Lib.ClockCurveExclusionCasesP5
public import QS.Statements.PressureRows

/-! The conclusion of ClockCurve.Curve.conics5, packaged as a proposition. -/
@[expose] public section
namespace Verification
open QS
def ClockCases : Prop :=
  ∀ u : ClockCurve.Curve, Pressure.HasIncrementsOn u.d u.J →
    (u.Half5 ∧ u.Conic (1/2)) ∨ (u.Matched5 ∧ u.Conic 0) ∨ (u.Calm5 ∧ u.Conic (1/4))
#print ClockCases
end Verification
