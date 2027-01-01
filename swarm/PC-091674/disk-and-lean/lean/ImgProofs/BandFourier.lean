import ImgProofs.BandVariation
import Mathlib.Analysis.Real.Pi.Bounds

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m n : ℕ} {δ : ℝ} {f g : ℝ → ℝ}

theorem cos_parts (n : ℕ) (hg : Continuous g) (hd : ∀ z, HasDerivAt f (g z) z) :
    n*(∫ θ in (0:ℝ)..π, cos (n*θ)*f (cos θ)) =
      ∫ θ in (0:ℝ)..π, sin (n*θ)*(sin θ*g (cos θ)) := by
  have hf := continuous_iff_continuousAt.mpr fun z => (hd z).continuousAt
  have hu (θ : ℝ) : HasDerivAt (fun t => sin (n*t) * f (cos t))
      (n*(cos (n*θ)*f (cos θ)) - sin (n*θ)*(sin θ*g (cos θ))) θ := by
    have h := (((hasDerivAt_id' θ).const_mul (n:ℝ)).sin).mul
      ((hd _).comp θ (hasDerivAt_cos θ))
    convert h using 1
    · rfl
    simp only [Function.comp_apply]
    ring
  have h1 : Continuous (fun θ => n*(cos (n*θ)*f (cos θ))) := by fun_prop
  have h2 : Continuous (fun θ => sin (n*θ)*(sin θ*g (cos θ))) := by fun_prop
  have h : Continuous (fun θ => n*(cos (n*θ)*f (cos θ))-sin (n*θ)*(sin θ*g (cos θ))) :=
    h1.sub h2
  have he := intervalIntegral.integral_eq_sub_of_hasDerivAt (a:=0) (b:=π) (fun θ _ => hu θ)
    (h.intervalIntegrable _ _)
  rw [intervalIntegral.integral_sub (h1.intervalIntegrable _ _) (h2.intervalIntegrable _ _),
    intervalIntegral.integral_const_mul,sin_nat_mul_pi,mul_zero,sin_zero,zero_mul,zero_mul,
    sub_zero] at he
  exact sub_eq_zero.mp he

theorem angle_subst (g : ℝ → ℝ) (hg : Continuous g) :
    (∫ θ in (0:ℝ)..π, sin θ*g (cos θ)) = ∫ z in (-1:ℝ)..1, g z := by
  have he := intervalIntegral.integral_deriv_smul_comp (a:=0) (b:=π)
    (f:=cos) (f':=fun x => -sin x) (fun _ _ => hasDerivAt_cos _)
      continuous_sin.neg.continuousOn hg
  simp only [cos_zero,cos_pi,smul_eq_mul,neg_mul,Function.comp_apply,
    intervalIntegral.integral_neg] at he
  rw [intervalIntegral.integral_symm (a:=-1) (b:=1)] at he
  linarith

theorem angle_cos_bound (n : ℕ) (hg : Continuous g) (hd : ∀ z, HasDerivAt f (g z) z) :
    |n*(∫ θ in (0:ℝ)..π, cos (n*θ)*f (cos θ))| ≤ ∫ z in (-1:ℝ)..1, |g z| := by
  rw [cos_parts n hg hd,← angle_subst _ hg.abs]
  have h1 : Continuous (fun θ => |sin (n*θ)*(sin θ*g (cos θ))|) := by fun_prop
  have h2 : Continuous (fun θ => sin θ * |g (cos θ)|) := by fun_prop
  apply (intervalIntegral.abs_integral_le_integral_abs pi_pos.le).trans
  apply intervalIntegral.integral_mono_on pi_pos.le (h1.intervalIntegrable _ _)
    (h2.intervalIntegrable _ _)
  intro θ hθ
  have hs := sin_nonneg_of_nonneg_of_le_pi hθ.1 hθ.2
  rw [abs_mul,abs_mul,abs_of_nonneg hs]
  exact mul_le_of_le_one_left (by positivity) (abs_sin_le_one _)

theorem band_fourier (hd : 0 < δ) (x : Vec m) (hn : 0 < n) :
    |n*arcMean (fun z => shielding x z * chebC n z)| ≤ 6*aNorm δ x := by
  have hc : Continuous (shielding x) :=
    continuous_iff_continuousAt.mpr fun z => (shielding_has x z).continuousAt
  rw [arc_mean (show Continuous (fun z => shielding x z * chebC n z) from hc.mul (chebC_cont n))]
  have he : (∫ θ in (0:ℝ)..π, shielding x (cos θ) * chebC n (cos θ)) =
      √2 * ∫ θ in (0:ℝ)..π, cos (n*θ)*shielding x (cos θ) := by
    rw [← intervalIntegral.integral_const_mul]
    apply intervalIntegral.integral_congr
    intro θ hθ
    rw [Set.uIcc_of_le pi_pos.le] at hθ
    simp only [chebC,hn.ne',ite_false,cheb_angle n hθ]
    ring
  rw [he,show ∀ y : ℝ, n*(√2*y/π) = (√2/π)*(n*y) by intro y; ring,abs_mul]
  have hp : √2 ≤ π := (sqrt_le_iff.mpr (by norm_num : 0 ≤ (2:ℝ) ∧ 2 ≤ (2:ℝ)^2)).trans
    (by linarith [pi_gt_three])
  have hu : |√2/π| ≤ 1 := by
    rw [abs_of_nonneg (by positivity)]
    exact (div_le_one pi_pos).mpr hp
  exact (mul_le_of_le_one_left (abs_nonneg _) hu).trans
    ((angle_cos_bound n (shield_cont x) (shielding_has x)).trans (band_variation hd x))

end Img.Proofs
