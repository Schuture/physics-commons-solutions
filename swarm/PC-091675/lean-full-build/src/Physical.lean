import Lifted
import Radial

/-!
Spatial ordinary bounce integrals, with the common nonzero factors
of the two identical legs and the normalization of time removed.
The hypothesis uses neither angles nor a strength derivative in
the transverse coordinate.
-/
open QS QS.JointBoozer Directions Set Function
noncomputable section
namespace Drift

def Ordinary (S : Set E3) (B : E3 → E3) (s : E3 → ℝ) :=
  ∀ x : ℝ → E3, (∀ u, x u ∈ S) → Follows B x →
  ∀ h : ℝ, 0 < h → ∀ l r : ℝ, l < r →
    ‖B (x l)‖ = h → ‖B (x r)‖ = h →
    deriv (fun u => ‖B (x u)‖) l ≠ 0 → deriv (fun u => ‖B (x u)‖) r ≠ 0 →
    (∀ u ∈ Ioo l r, ‖B (x u)‖ < h) →
    (∫ u in Ioo l r, radial B s h (x u) / (‖B (x u)‖ * √(h - ‖B (x u)‖))) = 0

variable {V : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {t : ℝ} {A : Plane → E3}
    (frame : FrameHyp V B s) (chart : IsJointChart (leaf V s t) B s A)
include frame chart

theorem y_slope (z : Plane) :
    fderiv ℝ (strength B A) z (wind B s A e₂) = transverse B s (point A z) := by
  let g (u : ℝ) := point A (z + u • wind B s A e₂)
  have g0 : g 0 = point A z := by simp [g]
  have mem : g 0 ∈ V := (mem_point chart _).1
  have df : DifferentiableAt ℝ (fun p => ‖B p‖) (g 0) :=
    ((frame.contDiffAt_field mem).differentiableAt (by simp)).norm ℝ (frame.nonzero _ mem)
  have dv : HasDerivAt g ((‖B (g 0)‖ ^ 2)⁻¹ • cross (gradient s (g 0)) (B (g 0))) 0 := by
    simpa only [g,e₂,frameField,zero_smul,one_smul,zero_add] using point_velocity frame chart z e₂ 0
  have right := df.hasFDerivAt.comp_hasDerivAt 0 dv
  have left := Angles.slope_deriv (strength_smooth frame chart) (wind B s A e₂) z 0
  have eq : Angles.slope (strength B A) (wind B s A e₂) (z + (0:ℝ) • wind B s A e₂) =
      transverse B s (g 0) := left.unique right
  rwa [zero_smul,add_zero,g0] at eq

theorem identity (h : ℝ) (z : Plane) :
    radial B s h (point A z) / (strength B A z * √(h - strength B A z)) =
      (fderiv ℝ (strength B A) z (wind B s A e₂) / (strength B A z)^2) *
        ((2*h - strength B A z)/√(h - strength B A z)) := by
  have mem := mem_point chart z
  have pos : ‖B (point A z)‖ ≠ 0 := norm_ne_zero_iff.mpr (frame.nonzero _ mem.1)
  have d : DifferentiableAt ℝ B (point A z) :=
    (frame.contDiffAt_field mem.1).differentiableAt (by simp)
  rw [y_slope frame chart,radial_formula (frame.nonzero _ mem.1) d
    (frame.tangent _ mem.1) (QS.Analytic.current_tangent frame chart _ mem)]
  unfold strength
  rw [div_mul_eq_div_div]
  have eq (v : ℝ) (p : v ≠ 0) (w : ℝ) : (2*h/v-1)*w / v = w/v^2*(2*h-v) := by
    field_simp
  rw [eq _ pos,mul_div_assoc]

theorem tested (ord : Ordinary (leaf V s t) B s) (z : Plane) :
    Bounce.Tests (fun u => strength B A (z + u • wind B s A e₁))
      (fun u => fderiv ℝ (strength B A) (z + u • wind B s A e₁) (wind B s A e₂)) := by
  intro h hp l r lr low high a b inside
  have h0 := ord _ (fun u => mem_point chart _) (follows frame chart z)
    h hp l r lr low high a b inside
  change (∫ u in Ioo l r, radial B s h (point A (z + u • wind B s A e₁)) /
    (strength B A (z + u • wind B s A e₁) * √(h - strength B A (z + u • wind B s A e₁)))) = 0 at h0
  simp_rw [identity frame chart] at h0
  exact h0

theorem conditions (eq : IsEquilibrium V B p) (nr : NoReturn (leaf V s t) B)
    (ord : Ordinary (leaf V s t) B s) :
    Angles.Conditions (strength B A) (wind B s A e₁) (wind B s A e₂) := by
  have rep := periods chart
  exact ⟨strength_smooth frame chart,rep.p,rep.r,
    fun z => norm_pos_iff.mpr (frame.nonzero _ (mem_point chart z).1),
    independent frame chart,irrational frame chart nr,
    fun z => line_analytic eq (fun _ => (mem_point chart _).1) (follows frame chart z),
    tested frame chart ord⟩

#print Drift.Ordinary
#print axioms Drift.y_slope
#print axioms Drift.identity
#print axioms Drift.conditions
#check Drift.conditions
end Drift
end
