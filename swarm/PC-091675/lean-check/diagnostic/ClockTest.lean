import QS.Data.ClockProfileSteps

/-! Diagnostic decision procedure. It is proved that a true Boolean implies
the original conclusion. There is no proof here that the Boolean is true.
This file is never imported in the proof development. -/
open QS.ClockProfile
namespace Diagnostic
open P

def valid (s : Kind) : Bool :=
  let w := s.steps
  decide (w.solve 2 = w.pair 2) && decide (w.fromMix = w.current) &&
  decide (w.solve 3 = w.pair 3) && decide (w.solve 4 = w.pair 4) &&
  decide (w.solve 5 = w.pair 5) && decide (w.solve 6 = w.pair 6)

theorem validated (s : Kind) (h : valid s = true) : s.steps.Valid := by
  simp only [valid, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨h2, hm⟩, h3⟩, h4⟩, h5⟩, h6⟩ := h
  exact ⟨h2,hm,h3,h4,h5,h6⟩

def finalRows (s : Kind) : Bool :=
  let q := s.steps.quad
  let m := s.steps.mixed 3
  let v := s.steps.state 6
  let r := coeff { R := 1 } q + coeff { E := 1 } q * (⟨1/2,0⟩ : s.K)
  let rc := coeff { R := 1, c := 1 } m
  let b := plug s.E [] q
  let u := mul (neg b) (con (s.recip r))
  let e := add s.E (mul u (con (⟨1/2,0⟩ : s.K)))
  let p := plug e u
  let l := P.reduce m rc
  let h4 := sub (v.H 4) (mul (con s.top) (pow s.E 2))
  let result := [p m, p (l (s.steps.mixed 4)), p (l h4), p (l (s.steps.mixed 5)),
    p (l (v.H 5)), p (l (l (s.steps.mixed 6))), p (l (l (v.H 6)))]
  decide (sub (plug s.shear s.R q) (add b (mul (con r) s.R)) = [] ∧
    r * s.recip r = 1 ∧ rc * s.recip rc = 1) &&
  decide (quot m = con rc) && decide (result = s.cachedRows)

theorem agreed (s : Kind) (h : valid s && finalRows s) : s.Agrees := by
  simp only [Bool.and_eq_true] at h
  have hs := validated s h.1
  have hr := h.2
  simp only [finalRows, Bool.and_eq_true, decide_eq_true_eq] at hr
  simp only [Kind.Agrees,Kind.pivotTest,Kind.rcTest,Kind.rows,Kind.project,Kind.lower,
    Kind.energy,Kind.solution,Kind.rest,Kind.pivotR,Kind.pivotRc,Kind.H4,
    hs.quad,hs.mixed,hs.full]
  exact ⟨hr.1.1,hr.1.2,hr.2⟩

#print axioms agreed
end Diagnostic
