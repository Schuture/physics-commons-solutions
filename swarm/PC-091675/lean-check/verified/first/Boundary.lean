import FiniteConclusion

/-! This file is generated from the printed parameters of the conditional
application. Its one arithmetic antecedent is an explicit Boolean equality.
It contains no proof by native evaluation. -/
noncomputable section
set_option maxRecDepth 16384
set_option maxHeartbeats 1500000

namespace QS.ClockCurve.Curve.Divergent
def remainingBool : Bool :=
    (third.test) && (
    (second.test) && (
    (seven.test)))
theorem of_remaining (h : remainingBool = true) : DivergentTest := by
  unfold remainingBool at h
  obtain ⟨v0, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v1, h⟩ := Bool.and_eq_true_iff.mp h
  exact ⟨⟨v0, v1, h⟩⟩
#print remainingBool
#print axioms of_remaining
end QS.ClockCurve.Curve.Divergent

namespace QS.ClockCurve.Curve.OrdinaryPole.Series.Divergent
def remainingBool : Bool :=
    (fracTests) && (
    (checkAll))
theorem of_remaining (h : remainingBool = true) : PoleTest := by
  unfold remainingBool at h
  obtain ⟨v0, h⟩ := Bool.and_eq_true_iff.mp h
  exact ⟨v0, h⟩
#print remainingBool
#print axioms of_remaining
end QS.ClockCurve.Curve.OrdinaryPole.Series.Divergent

namespace QS.ClockCurve.Curve.ZeroPlace.Code.Slow
open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula
def remainingBool : Bool :=
    (Input.valid Input.Q₂) && (
    (Input.valid Input.R) && (
    (Input.valid Input.E) && (
    (test middle pole (2,1,1) first start openQ) && (
    (test cap rangeS (2,3,0) first edge edgeQ) && (
    (test middle pole (0,3,1) second lowR (mul (num (-19872)) n)) && (
    (test cap rangeS (0,5,0) second highR (mul (num (-375840)) J)) && (
    (test reg rangeS (2,1,0) first (normal (num 0)) q0) && (
    (test reg rangeS (0,3,0) second (normal (num 0)) r0) && (
    (test middle small (2,1,1) (cut first) start openQ) && (
    (test endW rangeS (2,0,0) (cut first) (normal (num (-1))) q1) && (
    (test endW rangeS (0,2,0) (cut second) (normal (num (-1))) r1) && (
    (test endW rangeS (2,3,0) (cut third) (normal (num (-1))) e1)))))))))))))
theorem of_remaining (h : remainingBool = true) : SlowTest := by
  unfold remainingBool at h
  obtain ⟨v0, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v1, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v2, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v3, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v4, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v5, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v6, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v7, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v8, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v9, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v10, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v11, h⟩ := Bool.and_eq_true_iff.mp h
  exact ⟨⟨v0, v1, v2, v3, v4, v5, v6, v7, v8, v9, v10, v11, h⟩⟩
#print remainingBool
#print axioms of_remaining
end QS.ClockCurve.Curve.ZeroPlace.Code.Slow

namespace QS.PressurePlace.Pole.HalfSeries.Partner
open HalfUnit
def remainingBool : Bool :=
    (fast.test [Fast.p0,Fast.p1,Fast.p2]) && (
    (left.test [Left.p0,Left.p1,Left.p2,Left.p3]) && (
    (right.test [Right.p0,Right.p1,Right.p2,Right.p3])))
theorem of_remaining (h : remainingBool = true) : HalfTest := by
  unfold remainingBool at h
  obtain ⟨v0, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v1, h⟩ := Bool.and_eq_true_iff.mp h
  exact ⟨v0, v1, h⟩
#print remainingBool
#print axioms of_remaining
end QS.PressurePlace.Pole.HalfSeries.Partner

namespace QS.PressurePlace.LiftJet.Spin.Pull.Branch
open SpinEnd Face
def remainingBool : Bool :=
    (slow.slowCheck rowQ (3528^10) (3*3528^9)
    Case2.p0 Case2.p1 Case2.p2 Case2.p3) && (
    (main.Qcheck rowQ true (784*3528^5) (392*3528^5)
    Case0.p0 Case0.p1 Case0.p2) && (
    (exceptional.Qcheck rowQ false (196*3528^5) (196*3528^5)
    Case1.p0 Case1.p1 Case1.p2) && (
    (main.detCheck rowC cleanM true (-196608*3528^26) 5 2 Case0.p3) && (
    (exceptional.detCheck rowC cleanM false (-393216*3528^26) 0 0 Case1.p3)))))
theorem of_remaining (h : remainingBool = true) : PullTest := by
  unfold remainingBool at h
  obtain ⟨v0, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v1, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v2, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v3, h⟩ := Bool.and_eq_true_iff.mp h
  exact ⟨v0, v1, v2, v3, h⟩
#print remainingBool
#print axioms of_remaining
end QS.PressurePlace.LiftJet.Spin.Pull.Branch

namespace QS.PressurePlace.LiftJet.Line.Mix.Slope
open HalfUnit
def remainingBool : Bool :=
    (left.test [LinearLeft.p0,LinearLeft.p1,LinearLeft.p2,LinearLeft.p3]) && (
    (right.test
    [guarded LinearRight.p0,guarded LinearRight.p1,guarded LinearRight.p2]))
theorem of_remaining (h : remainingBool = true) : LineTest := by
  unfold remainingBool at h
  obtain ⟨v0, h⟩ := Bool.and_eq_true_iff.mp h
  exact ⟨v0, h⟩
#print remainingBool
#print axioms of_remaining
end QS.PressurePlace.LiftJet.Line.Mix.Slope

namespace QS.PressurePlace.LiftJet.Spin.Drop
open Cert Face Rows
def remainingBool : Bool :=
    ((ready qs (trim rowQ) && ready cc (trim rowC) && ready ms (trim cleanM))) && (
    ((RowLift.suppOk (List.range 40 ++ [44,45,46,47]) 48 (orAll residual) &&
      good (weight 1 0 1) flat 2 0 residual)))
theorem of_remaining (h : remainingBool = true) : DropTest := by
  unfold remainingBool at h
  obtain ⟨v0, h⟩ := Bool.and_eq_true_iff.mp h
  exact ⟨v0, h⟩
#print remainingBool
#print axioms of_remaining
end QS.PressurePlace.LiftJet.Spin.Drop

open QS
namespace Verification.Boundary
def remaining : Bool :=
    (QS.ClockCurve.Curve.Divergent.remainingBool) && (
    (QS.ClockCurve.Curve.OrdinaryPole.Series.Divergent.remainingBool) && (
    (QS.ClockCurve.Curve.ZeroPlace.Code.Slow.remainingBool) && (
    (QS.PressurePlace.Pole.HalfSeries.Partner.remainingBool) && (
    (QS.PressurePlace.LiftJet.Spin.Pull.Branch.remainingBool) && (
    (QS.PressurePlace.LiftJet.Line.Mix.Slope.remainingBool) && (
    (QS.PressurePlace.LiftJet.Spin.Drop.remainingBool) && (
    (Diagnostic.transverseTests) && (
    (Diagnostic.profileTests)))))))))
theorem geometry (h : remaining = true) : QS.Rigidity := by
  unfold remaining at h
  obtain ⟨v0, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v1, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v2, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v3, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v4, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v5, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v6, h⟩ := Bool.and_eq_true_iff.mp h
  obtain ⟨v7, h⟩ := Bool.and_eq_true_iff.mp h
  letI : QS.ClockCurve.Curve.Divergent.DivergentTest := QS.ClockCurve.Curve.Divergent.of_remaining v0
  letI : QS.ClockCurve.Curve.OrdinaryPole.Series.Divergent.PoleTest := QS.ClockCurve.Curve.OrdinaryPole.Series.Divergent.of_remaining v1
  letI : QS.ClockCurve.Curve.ZeroPlace.Code.Slow.SlowTest := QS.ClockCurve.Curve.ZeroPlace.Code.Slow.of_remaining v2
  letI : QS.PressurePlace.Pole.HalfSeries.Partner.HalfTest := QS.PressurePlace.Pole.HalfSeries.Partner.of_remaining v3
  letI : QS.PressurePlace.LiftJet.Spin.Pull.Branch.PullTest := QS.PressurePlace.LiftJet.Spin.Pull.Branch.of_remaining v4
  letI : QS.PressurePlace.LiftJet.Line.Mix.Slope.LineTest := QS.PressurePlace.LiftJet.Line.Mix.Slope.of_remaining v5
  letI : QS.PressurePlace.LiftJet.Spin.Drop.DropTest := QS.PressurePlace.LiftJet.Spin.Drop.of_remaining v6
  exact FiniteConclusion.geometry v7 h
theorem application (ok : remaining = true)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=

  cite (geometry ok) h law mass moment charge many omni
#print remaining
#print geometry
#print application
#print axioms geometry
#print axioms application
end Verification.Boundary
