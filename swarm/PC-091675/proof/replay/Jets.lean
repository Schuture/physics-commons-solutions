import Torus
import SurfacePeriod

/-! Derivatives on the plane descend to continuous functions on the
torus. This includes time derivatives of every order in the peak test. -/
open Set Topology Function Directions
open scoped ContDiff
noncomputable section
namespace Angles

def slope (f : Plane → ℝ) (X x : Plane) := fderiv ℝ f x X

variable {f : Plane → ℝ} (cf : ContDiff ℝ ∞ f) (r : Repeats f)
include cf
theorem slope_smooth (X : Plane) : ContDiff ℝ ∞ (slope f X) :=
  (cf.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const

theorem slope_deriv (X x : Plane) (t : ℝ) :
    HasDerivAt (fun u => f (x + u • X)) (slope f X (x + t • X)) t := by
  have a : HasDerivAt (fun u : ℝ => x + u • X) X t := by
    simpa only [one_smul] using ((hasDerivAt_id' t).smul_const X).const_add x
  exact ((cf.differentiable (by simp) _).hasFDerivAt).comp_hasDerivAt t a

theorem slope_period {e : Plane} (p : Periodic f e) (X : Plane) :
    Periodic (slope f X) e := by
  intro x
  have eq : (fun u : ℝ => f (x + e + u • X)) = fun u : ℝ => f (x + u • X) := by
    funext u
    rw [add_right_comm,p]
  have at0 := (slope_deriv cf X (x+e) 0).deriv.symm.trans
    ((congrArg (fun g : ℝ → ℝ => deriv g 0) eq).trans (slope_deriv cf X x 0).deriv)
  simpa only [zero_smul,add_zero] using at0

include r
theorem slope_repeats (X : Plane) : Repeats (slope f X) :=
  ⟨slope_period cf r.p X, slope_period cf r.r X⟩

theorem torus_deriv (X : Plane) (z : Torus) (t : ℝ) :
    HasDerivAt (fun u => down f (z + q (u • X)))
      (down (slope f X) (z + q (t • X))) t := by
  obtain ⟨x,rfl⟩ := q_surj z
  simp only [←q_add,r.at_q,(slope_repeats cf r X).at_q]
  exact slope_deriv cf _ _ _

def jet (f : Plane → ℝ) (X : Plane) : ℕ → Plane → ℝ
| 0 => f
| n+1 => slope (jet f X n) X

theorem jet_regular (X : Plane) (n : ℕ) :
    ContDiff ℝ ∞ (jet f X n) ∧ Repeats (jet f X n) := by
  induction n with
  | zero => exact ⟨cf,r⟩
  | succ k h => exact ⟨slope_smooth h.1 X, slope_repeats h.1 h.2 X⟩

theorem jet_formula (X : Plane) (n : ℕ) (z : Torus) :
    iteratedDeriv n (fun t : ℝ => down f (z + q (t • X))) =
      fun t : ℝ => down (jet f X n) (z + q (t • X)) := by
  induction n with
  | zero => rw [iteratedDeriv_zero]; rfl
  | succ k h =>
    rw [iteratedDeriv_succ,h]
    funext t
    obtain ⟨s,p⟩ := jet_regular cf r X k
    exact (torus_deriv s p X z t).deriv

theorem continuous_jets (X : Plane) (F : ℝ) (n : ℕ) :
    Continuous (fun z : Torus => iteratedDeriv n (fun t : ℝ => F - down f (z + q (t • X))) 0) := by
  have s : ContDiff ℝ ∞ (fun x => F-f x) := contDiff_const.sub cf
  have p : Repeats (fun x => F-f x) := ⟨fun x => by rw [r.p],fun x => by rw [r.r]⟩
  have e (x : Torus) : F-down f x = down (fun z => F-f z) x := rfl
  simp_rw [e,jet_formula s p,zero_smul,q_zero,add_zero]
  obtain ⟨sm,rep⟩ := jet_regular s p X n
  exact rep.cont sm.continuous

#print axioms Angles.torus_deriv
#print axioms Angles.continuous_jets
#check Angles.continuous_jets
end Angles
end
