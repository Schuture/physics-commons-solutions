import QS.Lib.Vector3
import QS.Lib.FrenetCross
import QS.Proofs.JointBoozerFrame
import Mathlib.Analysis.Calculus.FDeriv.Mul
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
The radial projection of BMN (9), in units with μ/e factored out
and with m v_parallel²/μ = 2(h - |B|). No angles occur in the input.
-/
open QS ContinuousLinearMap
noncomputable section
namespace Drift

def unitB (B : E3 → E3) (x : E3) : E3 := ‖B x‖⁻¹ • B x
def perpCurl (B : E3 → E3) (x : E3) : E3 :=
  curl (unitB B) x - inner ℝ (curl (unitB B) x) (unitB B x) • unitB B x

def radial (B : E3 → E3) (s : E3 → ℝ) (h : ℝ) (x : E3) : ℝ :=
  (2 * (h - ‖B x‖) / ‖B x‖) * inner ℝ (perpCurl B x) (gradient s x) +
    (1 / ‖B x‖) * inner ℝ (cross (unitB B x) (gradient (fun y => ‖B y‖) x)) (gradient s x)

def transverse (B : E3 → E3) (s : E3 → ℝ) (x : E3) : ℝ :=
  fderiv ℝ (fun y => ‖B y‖) x ((‖B x‖^2)⁻¹ • cross (gradient s x) (B x))

theorem product_curl {f : E3 → ℝ} {V : E3 → E3} {x : E3}
    (df : DifferentiableAt ℝ f x) (dv : DifferentiableAt ℝ V x) :
    curl (fun z => f z • V z) x = f x • curl V x + cross (gradient f x) (V x) := by
  apply E3.ext3 <;>
    simp only [PiLp.add_apply,PiLp.smul_apply,curl_apply_zero,curl_apply_one,curl_apply_two,
      cross_apply_zero,cross_apply_one,cross_apply_two,partialDeriv,fderiv_fun_smul df dv,
      add_apply,smul_apply,smulRight_apply,smul_eq_mul,gradient_apply] <;> ring

variable {B : E3 → E3} {s : E3 → ℝ} {x : E3}

theorem grad_term (nz : B x ≠ 0) (s : E3 → ℝ) :
    inner ℝ (cross (unitB B x) (gradient (fun y => ‖B y‖) x)) (gradient s x)
      = ‖B x‖ * transverse B s x := by
  have pos := norm_ne_zero_iff.mpr nz
  rw [unitB,cross_smul_left,real_inner_smul_left,transverse,map_smul,smul_eq_mul,
    fderiv_eq_inner_gradient,real_inner_comm (gradient s x),← inner_cross_eq (gradient s x),
    real_inner_comm (gradient (fun y => ‖B y‖) x)]
  field_simp

theorem curl_term (nz : B x ≠ 0) (d : DifferentiableAt ℝ B x)
    (tangent : inner ℝ (B x) (gradient s x) = 0)
    (current : inner ℝ (curl B x) (gradient s x) = 0) :
    inner ℝ (perpCurl B x) (gradient s x) = transverse B s x := by
  let f (z : E3) := ‖B z‖
  have pos : f x ≠ 0 := norm_ne_zero_iff.mpr nz
  have df : DifferentiableAt ℝ f x := d.norm ℝ nz
  have dv : DifferentiableAt ℝ (unitB B) x := (df.inv pos).smul d
  have prodB : (fun z => f z • unitB B z) = B := by
    funext z
    by_cases bz : B z = 0
    · simp [unitB,bz]
    · exact smul_inv_smul₀ (norm_ne_zero_iff.mpr bz) _
  have vtan : inner ℝ (unitB B x) (gradient s x) = 0 := by
    rw [unitB,real_inner_smul_left,tangent,mul_zero]
  have cc := product_curl df dv
  rw [prodB,cross_swap] at cc
  rw [cc,inner_add_left,real_inner_smul_left,inner_neg_left] at current
  have g : inner ℝ (cross (unitB B x) (gradient f x)) (gradient s x) =
      f x * transverse B s x := grad_term nz s
  rw [g,←sub_eq_add_neg,←mul_sub] at current
  rw [perpCurl,inner_sub_left,real_inner_smul_left,vtan,mul_zero,sub_zero]
  exact sub_eq_zero.mp ((mul_eq_zero.mp current).resolve_left pos)

theorem radial_formula (nz : B x ≠ 0) (d : DifferentiableAt ℝ B x)
    (tangent : inner ℝ (B x) (gradient s x) = 0)
    (current : inner ℝ (curl B x) (gradient s x) = 0) (h : ℝ) :
    radial B s h x = (2*h/‖B x‖-1) * transverse B s x := by
  rw [radial,curl_term nz d tangent current,grad_term nz]
  have pos := norm_ne_zero_iff.mpr nz
  field_simp
  ring

#print axioms Drift.radial_formula
#check Drift.radial_formula
end Drift
end
