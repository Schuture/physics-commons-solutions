import FieldTime
import Ordinary
import QS.Proofs.JointBoozerLocal
import QS.Proofs.AnalyticRigidityCurrent

/-!
Use the published joint chart in radians, with an explicit rescaling
to turns for the orbit theorem. Nonclosure is tested in space.
-/
open QS QS.JointBoozer Directions Set Topology Function
open scoped ContDiff
noncomputable section
namespace Drift

def turn : ℝ := 2 * Real.pi
theorem turn_ne : turn ≠ 0 := (mul_pos two_pos Real.pi_pos).ne'
def point (A : Plane → E3) (z : Plane) : E3 := A (turn • z)
def strength (B : E3 → E3) (A : Plane → E3) (z : Plane) := ‖B (point A z)‖
def wind (B : E3 → E3) (s : E3 → ℝ) (A : Plane → E3) (v : Plane) :=
  turn⁻¹ • angleStep B s A v
def NoReturn (S : Set E3) (B : E3 → E3) :=
  ∀ x : ℝ → E3, (∀ u, x u ∈ S) → Follows B x → ∀ u : ℝ, 0 < u → x u ≠ x 0

variable {V : Set E3} {B : E3 → E3} {s : E3 → ℝ} {t : ℝ} {A : Plane → E3}
    (frame : FrameHyp V B s) (chart : IsJointChart (leaf V s t) B s A)
include chart

theorem mem_point (z : Plane) : point A z ∈ leaf V s t := chart_mem chart _

theorem lattice_shift (z : Plane) (a b : ℤ) : point A (z + ((a:ℝ),(b:ℝ))) = point A z := by
  unfold point
  rw [smul_add]
  apply (chart_step_eq_iff chart _ _).mpr
  exact ⟨⟨a, mul_comm _ _⟩,⟨b,mul_comm _ _⟩⟩

theorem periods : Angles.Repeats (strength B A) := by
  have h (a b : ℤ) (z : Plane) : strength B A (z + ((a:ℝ),(b:ℝ))) = strength B A z :=
    congrArg (fun p => ‖B p‖) (lattice_shift chart z a b)
  exact ⟨fun z => by simpa [e₁] using h 1 0 z, fun z => by simpa [e₂] using h 0 1 z⟩

include frame

theorem strength_smooth : ContDiff ℝ ∞ (strength B A) := by
  have sm : ContDiff ℝ ∞ (point A) :=
    (QS.Analytic.chart_contDiff frame chart).comp (show ContDiff ℝ ∞ (fun z : Plane => turn • z) by fun_prop)
  have mem (z : Plane) := (mem_point chart z).1
  exact (frame.field.comp_contDiff sm mem).norm ℝ fun z => frame.nonzero _ (mem z)

theorem independent :
    Angles.Independent (wind B s A e₁) (wind B s A e₂) := by
  have d := rowDet_ne_zero frame chart
  have n := turn_ne
  unfold Angles.Independent wind angleStep
  simp only [linAngles_apply,Prod.smul_fst,Prod.smul_snd,smul_eq_mul,e₁,e₂,
    mul_zero,mul_one,zero_add,add_zero]
  apply ne_of_eq_of_ne (b := (turn^2 * rowDet B s A)⁻¹) _ (inv_ne_zero (mul_ne_zero (pow_ne_zero _ n) d))
  field_simp
  unfold rowDet
  ring

theorem point_velocity (z v : Plane) (u : ℝ) :
    HasDerivAt (fun t : ℝ => point A (z + t • wind B s A v))
      (frameField B s v.1 v.2 (point A (z + u • wind B s A v))) u := by
  have ea (t : ℝ) : point A (z + t • wind B s A v) =
      A (turn • z + t • angleStep B s A v) := by
    unfold point wind
    rw [smul_add,smul_comm turn t,smul_inv_smul₀ turn_ne]
  simp_rw [ea]
  have a : HasDerivAt (fun t : ℝ => turn • z + t • angleStep B s A v)
      (angleStep B s A v) u := by
    simpa using ((hasDerivAt_id' u).smul_const (angleStep B s A v)).const_add (turn • z)
  have b := ((chart_differentiable chart) _).hasFDerivAt.comp_hasDerivAt u a
  rw [fderiv_angleStep frame chart] at b
  exact b

theorem follows (z : Plane) : Follows B (fun u => point A (z + u • wind B s A e₁)) := by
  intro u
  simpa only [e₁,frameField,zero_smul,one_smul,add_zero] using point_velocity frame chart z e₁ u

theorem irrational (nr : NoReturn (leaf V s t) B) : IrrationalWinding (wind B s A e₁) := by
  intro u pos a b hit
  apply nr _ (fun _ => mem_point chart _) (follows frame chart 0) u pos
  rw [hit,lattice_shift chart,zero_smul,add_zero]

#print axioms Drift.strength_smooth
#print axioms Drift.independent
#print axioms Drift.follows
#print axioms Drift.irrational
#check Drift.follows
end Drift
end
