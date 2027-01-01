import ImgDefs.Frequency
import ImgProofs.PlaneIntegral
import ImgProofs.Intensity
import Mathlib.Analysis.Fourier.Convolution
import Mathlib.Analysis.Fourier.Inversion
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped FourierTransform Convolution

theorem tri_zero {t : ℝ} (ht : 2 ≤ |t|) : triangleBand t = 0 :=
  max_eq_right (by linarith)

theorem phaseWave_norm (t x : ℝ) : ‖phaseWave t x‖ = 1 :=
  Complex.norm_exp_ofReal_mul_I _

theorem fourier_angular (f : ℝ → ℂ) (y : ℝ) :
    𝓕 f y = angularFT f (2*π*y) := by
  rw [fourier_real_eq_integral_exp_smul,angularFT]
  apply integral_congr_ae
  filter_upwards with x
  rw [smul_eq_mul,phaseWave,show -(2*π*y)*x = -2*π*x*y by ring]

theorem fourier_box (y : ℝ) : 𝓕 slitBox y = (sinc y:ℂ) / π := by
  let r := 1/(2*π)
  have hr : 0 < r := by unfold r; positivity
  have he : (fun t => phaseWave (2*π*y) t * slitBox t) =
      (Set.Icc (-r) r).indicator (phaseWave (2*π*y)) := by
    ext t
    by_cases h : t ∈ Set.Icc (-r) r
    · unfold r at *; simp only [slitBox,Set.indicator_of_mem h,mul_one]
    · unfold r at *; simp only [slitBox,Set.indicator_of_notMem h,mul_zero]
  rw [fourier_angular,angularFT,he,integral_indicator measurableSet_Icc,integral_Icc_eq_integral_Ioc,
    ← intervalIntegral.integral_of_le (show -r ≤ r by linarith),wave_integral,
    show 2*π*y*r=y by unfold r; field_simp]
  unfold r
  push_cast
  field_simp

theorem box_product (x t : ℝ) :
    slitBox t * slitBox (x-t) =
      (Set.Icc (max (-(1/(2*π))) (x-1/(2*π))) (min (1/(2*π)) (x+1/(2*π)))).indicator
        (fun _ => (1:ℂ)) t := by
  simp only [slitBox,Set.indicator_apply,Set.mem_Icc,max_le_iff,le_min_iff]
  split_ifs <;> norm_num
  all_goals grind

theorem box_length (x : ℝ) :
    π * max (min (1/(2*π)) (x+1/(2*π)) - max (-(1/(2*π))) (x-1/(2*π))) 0 =
      triangleBand (2*π*x) := by
  let r := 1/(2*π)
  have hr : π*r=1/2 := by unfold r; field_simp
  change π * max (min r (x+r) - max (-r) (x-r)) 0 = _
  rw [triangleBand,mul_max_of_nonneg _ _ pi_pos.le,mul_zero,
    abs_mul,abs_of_pos (show 0 < 2*π by positivity)]
  rcases le_total 0 x with hx|hx
  · rw [min_eq_left (by linarith),max_eq_right (show -r ≤ x-r by linarith),abs_of_nonneg hx]
    congr 1
    linarith
  · rw [min_eq_right (by linarith),max_eq_left (show x-r ≤ -r by linarith),abs_of_nonpos hx]
    congr 1
    linarith

theorem triangle_conv : triangleCycles = fun x =>
    (π:ℂ) * (slitBox ⋆[ContinuousLinearMap.mul ℂ ℂ, volume] slitBox) x := by
  ext x
  simp only [convolution_def,ContinuousLinearMap.mul_apply',box_product]
  rw [integral_indicator measurableSet_Icc,setIntegral_const,volume_real_Icc,
    Complex.real_smul,mul_one,← Complex.ofReal_mul,box_length]
  rfl

theorem triangle_fourier : 𝓕 triangleCycles = fun x => (baseImage x:ℂ) := by
  have hi : Integrable slitBox := (integrable_indicator_iff measurableSet_Icc).mpr
    (integrableOn_const (by rw [volume_Icc]; exact ENNReal.ofReal_ne_top))
  ext x
  rw [triangle_conv]
  have hf (f : ℝ → ℂ) : 𝓕 (fun z => (π:ℂ)*f z) x = (π:ℂ)*𝓕 f x := by
    rw [fourier_angular,fourier_angular,angularFT,angularFT,← integral_const_mul]
    exact integral_congr_ae (ae_of_all _ fun _ => mul_left_comm _ _ _)
  rw [hf,fourier_mul_convolution_eq hi hi,fourier_box,baseImage]
  push_cast
  field_simp

theorem base_integrable : Integrable (fun x => (baseImage x:ℂ)) := by
  have hc : Continuous (fun x => (baseImage x:ℂ)) :=
    Complex.continuous_ofReal.comp ((continuous_sinc.pow 2).div_const _)
  refine (integrable_inv_one_add_sq.const_mul (2/π)).mono' hc.aestronglyMeasurable
    (ae_of_all _ fun x => ?_)
  have h1 := pow_le_pow_left₀ (abs_nonneg _) (abs_sinc_le_one x) 2
  have h2 := pow_le_pow_left₀ (abs_nonneg _) (abs_sin_le_one x) 2
  rw [sq_abs,one_pow] at h1
  rw [sq_abs,one_pow,sin_sinc,mul_pow] at h2
  rw [Complex.norm_real,norm_eq_abs,baseImage,abs_of_nonneg (by positivity),← div_eq_mul_inv,
    le_div_iff₀ (by positivity)]
  field_simp
  linarith

theorem base_transform (t : ℝ) :
    angularFT (fun x => ↑(baseImage x)) t = ↑(triangleBand t) := by
  have hc : Continuous triangleCycles := by unfold triangleCycles triangleBand; fun_prop
  have hs : HasCompactSupport triangleCycles := by
    apply HasCompactSupport.of_support_subset_isCompact (isCompact_Icc (a:=-(1/π)) (b:=1/π))
    intro x hx
    apply abs_le.mp
    by_contra! h
    have ht := (div_lt_iff₀ pi_pos).mp h
    apply hx
    rw [triangleCycles,triangleBand,abs_mul,abs_of_pos (show 0 < 2*π by positivity),
      max_eq_right (by linarith),Complex.ofReal_zero]
  have hi := hc.fourierInv_fourier_eq (hc.integrable_of_hasCompactSupport hs)
    (by rw [triangle_fourier]; exact base_integrable)
  have he := congrFun hi (-(t/(2*π)))
  rw [triangle_fourier,fourierInv_eq_fourier_neg,neg_neg,fourier_angular,
    mul_div_cancel₀ _ (by positivity : 2*π ≠ 0),triangleCycles,mul_neg,
    mul_div_cancel₀ _ (by positivity : 2*π ≠ 0),triangleBand,abs_neg] at he
  exact he

end Img.Proofs
