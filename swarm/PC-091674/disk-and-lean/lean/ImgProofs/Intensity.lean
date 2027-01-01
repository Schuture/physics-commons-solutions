import ImgDefs.Intensity
import ImgProofs.Warp
import ImgProofs.Angles

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {δ z : ℝ}

theorem sin_sinc (x : ℝ) : sin x = x * sinc x := by
  by_cases h : x = 0
  · simp [h]
  rw [sinc_of_ne_zero h,mul_div_cancel₀ _ h]

theorem shifted_pair (hz : |z| ≤ 1/4) (x : ℝ) :
    25/18*z^2 ≤ sin (x-z)^2 + sin (x+z)^2 := by
  have hz2 : z^2 ≤ 1/16 := by
    have h := pow_le_pow_left₀ (abs_nonneg z) hz 2
    rw [sq_abs] at h
    linarith
  have h1 : 5/6 ≤ sinc z := by linarith [small_sinc hz]
  have h2 : (25:ℝ)/36*z^2 ≤ sin z^2 := by
    rw [sin_sinc z,mul_pow,mul_comm (z^2)]
    exact mul_le_mul_of_nonneg_right (by nlinarith) (sq_nonneg _)
  have h3 : (25:ℝ)/36*z^2 ≤ cos z^2 := by
    have h := pow_le_pow_left₀ (abs_nonneg _) (abs_sin_le_abs (x:=z)) 2
    rw [sq_abs,sq_abs] at h
    linarith [sin_sq_add_cos_sq z]
  rw [sin_sub,sin_add]
  nlinarith only [mul_le_mul_of_nonneg_left h2 (sq_nonneg (cos x)),
    mul_le_mul_of_nonneg_left h3 (sq_nonneg (sin x)),
    congrArg (fun t : ℝ => t*z^2) (sin_sq_add_cos_sq x)]

theorem psf_cont (δ x : ℝ) : Continuous (slitPSF δ x) := by
  have hs := continuous_sinc.comp (show Continuous (fun u => x-δ*u) by fun_prop)
  exact (hs.pow 2).div_const _

theorem shifted_intensity (hd : Width δ) (m : ℕ) (b : Bool) (x θ : ℝ) :
    sin (x-δ*cos θ)^2 ≤
    4*π^2*(1+x^2) * (tilt m b θ * slitPSF δ x (cos θ)) := by
  have hπ := pi_pos
  have hδ : |δ*cos θ| ≤ 1/4 := by
    rw [abs_mul,abs_of_pos hd.1]
    exact (mul_le_of_le_one_right hd.1.le (abs_cos_le_one θ)).trans hd.2
  have h1 : (x-δ*cos θ)^2 ≤ 2*(1+x^2) := by
    have h2 := pow_le_pow_left₀ (abs_nonneg _) hδ 2
    rw [sq_abs] at h2
    nlinarith [sq_nonneg (x+δ*cos θ)]
  have h3 : 1/2 ≤ π * tilt m b θ := by
    rw [tilt,mul_div_cancel₀ _ hπ.ne']
    split <;> linarith [abs_le.mp (abs_cos_le_one (m*θ))]
  have h4 : (x-δ*cos θ)^2 ≤ 4*(1+x^2)*(π * tilt m b θ) := by
    nlinarith only [h1,mul_le_mul_of_nonneg_left h3 (show 0 ≤ 1+x^2 by positivity)]
  rw [sin_sinc (x-δ*cos θ),mul_pow,slitPSF]
  exact (mul_le_mul_of_nonneg_right h4 (sq_nonneg _)).trans_eq (by field_simp)

theorem camera_floor (hd : Width δ) (m : ℕ) (b : Bool) (x : ℝ) :
    25*δ^2/(288*π*(1+x^2)) ≤ slitImage m b δ x := by
  let f (θ : ℝ) := tilt m b θ * slitPSF δ x (cos θ)
  let c := 4*π^2*(1+x^2)
  have hf : Continuous f := (tilt_cont m b).mul ((psf_cont δ x).comp continuous_cos)
  have hfr : Continuous (fun θ => f (π-θ)) := hf.comp (by fun_prop)
  have hp (θ : ℝ) : (25/18*δ^2)*cos θ^2 ≤ c*(f θ + f (π-θ)) := by
    have h1 := shifted_intensity hd m b x θ
    have h2 := shifted_intensity hd m b x (π-θ)
    have hδ : |δ*cos θ| ≤ 1/4 := by
      rw [abs_mul,abs_of_pos hd.1]
      exact (mul_le_of_le_one_right hd.1.le (abs_cos_le_one θ)).trans hd.2
    change _ ≤ c*f (π-θ) at h2
    rw [cos_pi_sub,mul_neg,sub_neg_eq_add] at h2
    rw [mul_add]
    exact (le_of_eq (by ring : _ = 25/18*(δ*cos θ)^2)).trans
      ((shifted_pair hδ x).trans (add_le_add h1 h2))
  have h1 : (∫ θ in (0:ℝ)..π, (25/18*δ^2)*cos θ^2) ≤
      ∫ θ in (0:ℝ)..π, c*(f θ+f (π-θ)) :=
    intervalIntegral.integral_mono_on pi_pos.le
      ((show Continuous (fun θ => (25/18*δ^2)*cos θ^2) by fun_prop).intervalIntegrable _ _)
      ((continuous_const.mul (hf.add hfr)).intervalIntegrable _ _) (fun θ _ => hp θ)
  rw [intervalIntegral.integral_const_mul, integral_cos_sq, sin_pi,sin_zero,
    intervalIntegral.integral_const_mul, intervalIntegral.integral_add
      (hf.intervalIntegrable _ _) (hfr.intervalIntegrable _ _),
    intervalIntegral.integral_comp_sub_left f π, sub_self,sub_zero,sub_zero] at h1
  change _ ≤ ∫ θ in (0:ℝ)..π, f θ
  have hπ := pi_pos
  rw [div_le_iff₀ (by positivity)]
  apply le_of_mul_le_mul_left _ hπ
  unfold c at h1
  nlinarith only [h1]

end Img.Proofs
