import ImgProofs.Weight
import ImgProofs.Plancherel

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped FourierTransform
variable {δ : ℝ}

theorem window_int (r c : ℝ) : Integrable ((Set.Icc (-r) r).indicator (fun _ => c)) :=
  (integrable_indicator_iff measurableSet_Icc).mpr (integrableOn_const
    (by rw [volume_Icc]; exact ENNReal.ofReal_ne_top))

theorem window_area {r : ℝ} (hr : 0 ≤ r) (c : ℝ) :
    (∫ x, (Set.Icc (-r) r).indicator (fun _ => c) x) = 2*r*c := by
  rw [integral_indicator measurableSet_Icc,setIntegral_const,smul_eq_mul,
    volume_real_Icc_of_le (by linarith)]
  ring

theorem band_point {f : ℝ → ℂ} (hf : Continuous f) (hi : Integrable f)
    (hs : ∀ t, 2 ≤ |t| → angularFT f t = 0) (x : ℝ) :
    ‖f x‖ ^ 2 ≤ ∫ u, ‖f u‖^2 := by
  let r : ℝ := 1/2
  have hc : Continuous (𝓕 f) :=
    VectorFourier.fourierIntegral_continuous (L:=innerₗ ℝ) continuous_fourierChar continuous_inner hi
  have hz (y : ℝ) (hy : y ∉ Set.Icc (-r) r) : 𝓕 f y = 0 := by
    have h : r < |y| := lt_of_not_ge (fun hl => hy (abs_le.mp hl))
    rw [fourier_angular]
    apply hs
    rw [abs_mul,abs_of_pos (by positivity : 0 < 2*π)]
    unfold r at h
    nlinarith [two_le_pi]
  have hsc : HasCompactSupport (𝓕 f) :=
    HasCompactSupport.of_support_subset_isCompact isCompact_Icc fun y h =>
      by_contra fun hy => h (hz y hy)
  have hsc' : HasCompactSupport (fun y => ‖𝓕 f y‖^2) :=
    HasCompactSupport.of_support_subset_isCompact (isCompact_Icc (a:=-r) (b:=r)) fun y h =>
      by_contra fun hy => h (by simp [hz y hy])
  have ht : Integrable (𝓕 f) := hc.integrable_of_hasCompactSupport hsc
  have h1 : ‖f x‖ ≤ ∫ y, ‖𝓕 f y‖ := by
    have h := norm_fourier_le_integral_norm (𝓕 f) (-x)
    rwa [← fourierInv_eq_fourier_neg,hf.fourierInv_fourier_eq hi ht] at h
  have h2 (y : ℝ) : (2*‖f x‖)*‖𝓕 f y‖ ≤
      ‖𝓕 f y‖^2 + (Set.Icc (-r) r).indicator (fun _ => ‖f x‖^2) y := by
    by_cases h : y ∈ Set.Icc (-r) r
    · rw [Set.indicator_of_mem h]
      nlinarith [sq_nonneg (‖f x‖ - ‖𝓕 f y‖)]
    simp [hz y h,Set.indicator_of_notMem h]
  have hsq : Integrable (fun y => ‖𝓕 f y‖^2) := (hc.norm.pow 2).integrable_of_hasCompactSupport hsc'
  have h3 := integral_mono (ht.norm.const_mul (2*‖f x‖)) (hsq.add (window_int r (‖f x‖^2))) h2
  simp only [Pi.add_apply] at h3
  rw [integral_const_mul,integral_add hsq (window_int r (‖f x‖^2)),
    window_area (by norm_num [r] : 0 ≤ r)] at h3
  rw [parseval_integral hf hi ht]
  unfold r at h3
  nlinarith only [h3, mul_le_mul_of_nonneg_left h1 (norm_nonneg (f x))]

theorem line_diff_point (δ : ℝ) (a b : Source) (x : ℝ) :
    (lineImage δ a x-lineImage δ b x)^2 ≤ ∫ u, (lineImage δ a u-lineImage δ b u)^2 := by
  let f (x : ℝ) := (↑(lineImage δ a x):ℂ) - ↑(lineImage δ b x)
  have hc : Continuous f := (Complex.continuous_ofReal.comp (image_cont δ a)).sub
    (Complex.continuous_ofReal.comp (image_cont δ b))
  have hi : Integrable f := (image_int δ a).ofReal.sub (image_int δ b).ofReal
  have hs (t : ℝ) (ht : 2 ≤ |t|) : angularFT f t = 0 := by
    have h : angularFT f t = angularFT (fun x => ↑(lineImage δ a x)) t -
        angularFT (fun x => ↑(lineImage δ b x)) t := by
      simp only [f,angularFT,mul_sub]
      exact integral_sub (wave_integrable (image_int δ a).ofReal _)
        (wave_integrable (image_int δ b).ofReal _)
    rw [h,image_transform,image_transform,tri_zero ht,Complex.ofReal_zero,zero_mul,zero_mul,sub_zero]
  simpa only [f,← Complex.ofReal_sub,Complex.norm_real,norm_eq_abs,sq_abs] using band_point hc hi hs x

theorem mass_weight (hd : Width δ) {p : ℝ → ℝ}
    (hp : Integrable (fun x => p x ^ 2)) (hw : Integrable (fun x => noiseWeight δ x * p x ^ 2))
    (hb : ∀ x, p x ^ 2 ≤ ∫ y, p y ^ 2) :
    (∫ x, (1+noiseWeight δ x)*p x^2) ≤ 65 * wEnergy δ p := by
  let I := ∫ y, p y^2
  let r : ℝ := 1/4
  have h (x : ℝ) : p x^2 ≤
      (Set.Icc (-r) r).indicator (fun _ => I) x + 32*(noiseWeight δ x * p x^2) := by
    by_cases hx : x ∈ Set.Icc (-r) r
    · rw [Set.indicator_of_mem hx]
      exact (hb x).trans (le_add_of_nonneg_right (mul_nonneg (by norm_num)
        (mul_nonneg (weight_nn _ _) (sq_nonneg _))))
    rw [Set.indicator_of_notMem hx,zero_add,← mul_assoc]
    have ha : r < |x| := lt_of_not_ge (fun hl => hx (abs_le.mp hl))
    have hg : 1 ≤ 32*noiseWeight δ x := by
      have h0 := hd.1
      rw [noiseWeight,← mul_div_assoc,le_div_iff₀ (by positivity)]
      have h1 := pow_le_pow_left₀ (abs_nonneg _) (abs_sin_le_one x) 2
      have h2 := pow_le_pow_left₀ (by norm_num [r] : 0 ≤ r) ha.le 2
      rw [sq_abs] at h1 h2
      unfold r at h2
      linarith [pow_le_pow_left₀ hd.1.le hd.2 2]
    exact le_mul_of_one_le_left (sq_nonneg _) hg
  have h1 := integral_mono hp ((window_int r I).add (hw.const_mul 32)) h
  simp only [Pi.add_apply] at h1
  rw [integral_add (window_int r I) (hw.const_mul 32), integral_const_mul,
    window_area (by norm_num [r] : 0 ≤ r)] at h1
  simp only [add_mul,one_mul]
  rw [integral_add hp hw]
  unfold I r at h1
  unfold wEnergy
  linarith

end Img.Proofs
