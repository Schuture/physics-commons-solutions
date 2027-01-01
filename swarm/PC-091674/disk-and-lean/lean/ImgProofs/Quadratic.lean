import ImgProofs.Taylor
import Mathlib.Analysis.SpecialFunctions.Exponential

noncomputable section
namespace Img.Proofs
open scoped ContDiff
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E]
  {δ a b : ℝ} {f g : ℝ → E}

theorem smooth_form (B : E →L[ℝ] E →L[ℝ] ℝ) (hf : ContDiff ℝ ∞ f) (hg : ContDiff ℝ ∞ g) :
    ContDiff ℝ ∞ (fun x => B (f x) (g x)) := (B.contDiff.comp hf).clm_apply hg

theorem form_step (B : E →L[ℝ] E →L[ℝ] ℝ) (hf : ContDiff ℝ ∞ f) (hg : ContDiff ℝ ∞ g) :
    deriv (fun x => B (f x) (g x)) =
      (fun x => B (f x) (deriv g x)) + (fun x => B (deriv f x) (g x)) := by
  funext x
  exact (ContinuousLinearMap.hasDerivAt_of_bilinear (B:=B)
    (fun _ => ((contDiff_infty_iff_deriv.mp hf).1 x).hasDerivAt)
    (fun _ => ((contDiff_infty_iff_deriv.mp hg).1 x).hasDerivAt)).deriv

theorem derivative_step (h : ∀ k x, ‖iteratedDeriv k f x‖ ≤ a*δ^k) :
    ∀ k x, ‖iteratedDeriv k (deriv f) x‖ ≤ (a*δ)*δ^k := by
  intro k x
  rw [← iteratedDeriv_succ',mul_assoc,← pow_succ']
  exact h _ _

theorem form_derivative (B : E →L[ℝ] E →L[ℝ] ℝ)
    (hB : ∀ v w, |B v w| ≤ ‖v‖ * ‖w‖)
    (hf : ContDiff ℝ ∞ f) (hg : ContDiff ℝ ∞ g)
    (hu : ∀ k x, ‖iteratedDeriv k f x‖ ≤ a*δ^k)
    (hv : ∀ k x, ‖iteratedDeriv k g x‖ ≤ b*δ^k) (m : ℕ) (x : ℝ) :
    |iteratedDeriv m (fun y => B (f y) (g y)) x| ≤ a*b*(2*δ)^m := by
  induction m generalizing f g a b with
  | zero =>
    simp only [iteratedDeriv_zero,pow_zero,mul_one]
    have h1 : ‖f x‖ ≤ a := by simpa using hu 0 x
    have h2 : ‖g x‖ ≤ b := by simpa using hv 0 x
    exact (hB _ _).trans (mul_le_mul h1 h2 (norm_nonneg _) ((norm_nonneg _).trans h1))
  | succ m ih =>
    have hf' := (contDiff_infty_iff_deriv.mp hf).2
    have hg' := (contDiff_infty_iff_deriv.mp hg).2
    rw [iteratedDeriv_succ',form_step B hf hg,
      iteratedDeriv_add ((smooth_form B hf hg').contDiffAt.of_le (by simp))
        ((smooth_form B hf' hg).contDiffAt.of_le (by simp))]
    apply (abs_add_le _ _).trans
    exact (add_le_add (ih hf hg' hu (derivative_step hv))
      (ih hf' hg (derivative_step hu) hv)).trans_eq (by ring)

variable {R : Type} [NormedRing R] [NormedAlgebra ℝ R] [CompleteSpace R]

theorem orbit_diff (v w : R) (t : ℝ) :
    HasDerivAt (fun x : ℝ => v * NormedSpace.exp (x • w)) (v * NormedSpace.exp (t • w) * w) t := by
  rw [mul_assoc]
  exact (hasDerivAt_exp_smul_const w t).const_mul v

theorem orbit_smooth (v w : R) :
    ContDiff ℝ ∞ (fun x : ℝ => v * NormedSpace.exp (x • w)) := by
  have h (x : ℝ) := orbit_diff v w x
  rw [contDiff_infty]
  intro n
  induction n with
  | zero => simpa using (show Continuous (fun x : ℝ => v * NormedSpace.exp (x • w)) from
      continuous_iff_continuousAt.mpr fun x => (h x).continuousAt)
  | succ n ih =>
    rw [Nat.cast_succ,contDiff_succ_iff_deriv,funext fun x => (h x).deriv]
    exact ⟨fun x => (h x).differentiableAt,by simp,ih.mul contDiff_const⟩

theorem orbit_iter (v w : R) (k : ℕ) :
    iteratedDeriv k (fun x : ℝ => v * NormedSpace.exp (x • w)) =
    fun x : ℝ => v * NormedSpace.exp (x • w) * w^k := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [iteratedDeriv_succ, ih]
    funext x
    rw [pow_succ', ← mul_assoc]
    exact ((orbit_diff v w x).mul_const _).deriv

end Img.Proofs
