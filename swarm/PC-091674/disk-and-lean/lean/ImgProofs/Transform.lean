import ImgProofs.Triangle
import ImgProofs.LineSource

noncomputable section
namespace Img.Proofs
open MeasureTheory Real

theorem base_pos (x : ℝ) : 0 ≤ baseImage x := div_nonneg (sq_nonneg _) pi_pos.le

theorem psf_envelope (δ x : ℝ) (u : Point) :
    (1+x^2) * slitPSF δ x u.val ≤ (3+2*δ^2)/π := by
  have h1 := pow_le_pow_left₀ (abs_nonneg _) (abs_sinc_le_one (x-δ*u.val)) 2
  have h2 := pow_le_pow_left₀ (abs_nonneg _) (abs_sin_le_one (x-δ*u.val)) 2
  have h3 := pow_le_pow_left₀ (abs_nonneg _) (point_abs u) 2
  rw [sq_abs,one_pow] at h1 h3
  rw [sq_abs,one_pow,sin_sinc (x-δ*u.val),mul_pow] at h2
  rw [slitPSF, ← mul_div_assoc]
  apply div_le_div_of_nonneg_right _ pi_pos.le
  have h4 : x^2 ≤ 2*(x-δ*u.val)^2 + 2*δ^2 :=
    by nlinarith only [sq_nonneg (x-2*δ*u.val),mul_le_mul_of_nonneg_left h3 (sq_nonneg δ)]
  linarith only [h1,h2,mul_le_mul_of_nonneg_left h1 (sq_nonneg δ),
    mul_le_mul_of_nonneg_right h4 (sq_nonneg (sinc (x-δ*u.val)))]

theorem image_envelope (δ x : ℝ) (a : Source) :
    (1+x^2) * lineImage δ a x ≤ (3+2*δ^2)/π := by
  have := a.property
  change (1+x^2) * (∫ u, slitPSF δ x u.val ∂a.val) ≤ _
  rw [← integral_const_mul]
  have h : (∫ _u, (3+2*δ^2)/π ∂a.val) = (3+2*δ^2)/π := by simp
  exact (integral_mono_of_nonneg (ae_of_all _ (fun _ =>
    mul_nonneg (by positivity : 0 ≤ 1+x^2) (base_pos _)))
    (integrable_const _) (ae_of_all _ (psf_envelope δ x))).trans_eq h

theorem psf_cont_both (δ : ℝ) :
    Continuous (fun z : ℝ × Point => slitPSF δ z.1 z.2.val) := by
  exact ((continuous_sinc.comp (show Continuous (fun z : ℝ × Point => z.1-δ*z.2.val)
    by fun_prop)).pow 2).div_const _

theorem image_cont (δ : ℝ) (a : Source) : Continuous (lineImage δ a) := by
  have := a.property
  have h := continuous_parametric_integral_of_continuous (μ:=a.val)
    (f:=fun x (u : Point) => slitPSF δ x u.val) (psf_cont_both δ) isCompact_univ
  rw [Measure.restrict_univ] at h
  exact h

theorem wave_integrable {f : ℝ → ℂ} (hf : Integrable f) (t : ℝ) :
    Integrable (fun x => phaseWave t x * f x) :=
  hf.bdd_mul (show Continuous (phaseWave t) by unfold phaseWave; fun_prop).aestronglyMeasurable
    (ae_of_all _ fun x => (phaseWave_norm _ _).le)

theorem shifted_transform (c t : ℝ) :
    angularFT (fun x => ↑(baseImage (x-c))) t =
      ↑(triangleBand t) * phaseWave t c := by
  unfold angularFT
  rw [← integral_add_right_eq_self _ c]
  simp only [add_sub_cancel_right, wave_add, mul_right_comm (phaseWave t _) (phaseWave t c)]
  rw [integral_mul_const]
  exact congrArg (· * _) (base_transform t)

theorem image_transform (δ : ℝ) (a : Source) (t : ℝ) :
    angularFT (fun x => ↑(lineImage δ a x)) t =
      ↑(triangleBand t) * ∫ u, phaseWave t (δ*u.val) ∂a.val := by
  have := a.property
  let f (x : ℝ) (u : Point) := phaseWave t x * (↑(slitPSF δ x u.val) : ℂ)
  have hf : Continuous (Function.uncurry f) := by
    have h1 := psf_cont_both δ
    exact (show Continuous (fun z : ℝ × Point => phaseWave t z.1) by
      unfold phaseWave; fun_prop).mul (Complex.continuous_ofReal.comp h1)
  have hi : Integrable (Function.uncurry f) (volume.prod a.val) := by
    refine ((integrable_inv_one_add_sq.const_mul ((3+2*δ^2)/π)).comp_fst a.val).mono'
      hf.aestronglyMeasurable (ae_of_all _ fun z => ?_)
    simp only [Function.uncurry,f,norm_mul,phaseWave_norm,one_mul,Complex.norm_real,norm_eq_abs]
    have he : 0 ≤ slitPSF δ z.1 z.2.val := base_pos _
    rw [abs_of_nonneg he,← div_eq_mul_inv,le_div_iff₀ (by positivity),mul_comm]
    exact psf_envelope δ z.1 z.2
  calc
    _ = ∫ x, ∫ u, f x u ∂a.val := by
      simp only [f,integral_const_mul,integral_complex_ofReal]
      rfl
    _ = ∫ u, (∫ x, f x u) ∂a.val := integral_integral_swap hi
    _ = _ := by
      rw [← integral_const_mul]
      exact integral_congr_ae (ae_of_all _ fun u => shifted_transform (δ*u.val) t)

theorem image_int (δ : ℝ) (a : Source) : Integrable (lineImage δ a) := by
  refine (integrable_inv_one_add_sq.const_mul ((3+2*δ^2)/π)).mono'
    (image_cont δ a).aestronglyMeasurable (ae_of_all _ fun x => ?_)
  have hx : 0 ≤ lineImage δ a x := integral_nonneg (fun _ => base_pos _)
  rw [norm_eq_abs,abs_of_nonneg hx, ← div_eq_mul_inv,le_div_iff₀ (by positivity),mul_comm]
  exact image_envelope δ x a

theorem real_integral {T : Type} [MeasurableSpace T] {μ : Measure T} {f : T → ℂ}
    (hi : Integrable f μ) :
    (∫ x, f x ∂μ).re = ∫ x, (f x).re ∂μ := (integral_re hi).symm

theorem line_transfer (δ : ℝ) : LineTransfer δ := by
  intro a t ht z
  have := a.property
  have h1 := (wave_integrable ((image_int δ a).ofReal (𝕜:=ℂ)) t).const_mul z
  have h2 : Integrable (fun u : Point => z * phaseWave t (δ*u.val)) a.val :=
    integrableOn_univ.mp ((show Continuous (fun u : Point => z * phaseWave t (δ*u.val)) by
      unfold phaseWave; fun_prop).continuousOn.integrableOn_compact isCompact_univ)
  have hr := real_integral h1
  change (∫ x, z * (phaseWave t x * (↑(lineImage δ a x):ℂ))).re =
    ∫ x, (z * (phaseWave t x * (↑(lineImage δ a x):ℂ))).re at hr
  erw [integral_const_mul, show (∫ x, phaseWave t x * (↑(lineImage δ a x):ℂ)) = _
    from image_transform δ a t, mul_left_comm z,← integral_const_mul z] at hr
  have hmul (r : ℝ) (w : ℂ) : (↑r*w).re = r*w.re := by simp [Complex.mul_re]
  have hmul' (r : ℝ) (w : ℂ) : (w*↑r).re = r*w.re := by rw [mul_comm,hmul]
  simp only [hmul,real_integral h2,← mul_assoc z,hmul',triangleBand,
    max_eq_left (by linarith : 0 ≤ 1-|t|/2)] at hr
  exact hr.symm

end Img.Proofs
