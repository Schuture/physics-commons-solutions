import ImgProofs.Plancherel
import ImgProofs.Transform

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped FourierTransform
variable {f : ℝ → ℂ} {h L R M : ℝ}

/-- Parseval with angular bandwidth R and maximum Fourier modulus M. -/
theorem band_energy (hf : Continuous f) (hi : Integrable f) (hr : 0 < R)
    (hb : ∀ t, ‖angularFT f t‖ ≤ M) (hs : ∀ t, R ≤ |t| → angularFT f t = 0) :
    (∫ x, ‖f x‖^2) ≤ R/π*M^2 := by
  let r := R/(2*π)
  have hr' : 0 < r := by unfold r; positivity
  have hc : Continuous (𝓕 f) :=
    VectorFourier.fourierIntegral_continuous (L:=innerₗ ℝ) continuous_fourierChar continuous_inner hi
  have hz (x : ℝ) (hx : x ∉ Set.Icc (-r) r) : 𝓕 f x = 0 := by
    have h : r < |x| := lt_of_not_ge (fun hl => hx (abs_le.mp hl))
    rw [fourier_angular]
    apply hs
    rw [abs_mul,abs_of_pos (by positivity : 0 < 2*π),mul_comm]
    exact ((div_lt_iff₀ (by positivity : 0 < 2*π)).mp h).le
  have hsc : HasCompactSupport (𝓕 f) :=
    HasCompactSupport.of_support_subset_isCompact isCompact_Icc fun x h =>
      by_contra fun hx => h (hz x hx)
  have hsc' : HasCompactSupport (fun x => ‖𝓕 f x‖^2) :=
    HasCompactSupport.of_support_subset_isCompact (isCompact_Icc (a:=-r) (b:=r)) fun x h =>
      by_contra fun hx => h (by simp [hz x hx])
  rw [parseval_integral hf hi (hc.integrable_of_hasCompactSupport hsc)]
  have hI : Integrable ((Set.Icc (-r) r).indicator (fun _ => M^2)) :=
    (integrable_indicator_iff measurableSet_Icc).mpr (integrableOn_const
      (by rw [volume_Icc]; exact ENNReal.ofReal_ne_top))
  apply le_trans (integral_mono ((hc.norm.pow 2).integrable_of_hasCompactSupport hsc') hI ?_)
  · rw [integral_indicator measurableSet_Icc,setIntegral_const,smul_eq_mul,
      volume_real_Icc_of_le (by linarith)]
    unfold r
    exact le_of_eq (by ring)
  · intro x
    change ‖𝓕 f x‖ ^ 2 ≤ _
    by_cases hx : x ∈ Set.Icc (-r) r
    · rw [Set.indicator_of_mem hx,fourier_angular]
      exact pow_le_pow_left₀ (norm_nonneg _) (hb _) _
    rw [Set.indicator_of_notMem hx,hz _ hx,norm_zero]
    norm_num

theorem shift_identity (hh : 0 < h) (t x : ℝ) (z : ℂ) :
    phaseWave t x * (↑(x * sinc (h*x)) * z) =
      Complex.I / (2*↑h) * (phaseWave (t+h) x * z - phaseWave (t-h) x * z) := by
  have hw (t s x : ℝ) : phaseWave (t+s) x = phaseWave t x * phaseWave s x := by
    rw [phaseWave,phaseWave,phaseWave, ← Complex.exp_add]
    congr 1
    push_cast
    ring
  rw [hw,sub_eq_add_neg t h,hw, show x * sinc (h*x) = sin (h*x) / h by
    rw [sin_sinc (h*x)]; field_simp]
  rw [Complex.ofReal_div,Complex.ofReal_sin,Complex.sin]
  unfold phaseWave
  push_cast
  field_simp [Complex.ofReal_ne_zero.mpr hh.ne']

theorem shifted_pair_ft (hi : Integrable f) (hh : 0 < h) (t : ℝ) :
    angularFT (fun x => ↑(x*sinc (h*x)) * f x) t =
    Complex.I / (2*↑h) * (angularFT f (t+h) - angularFT f (t-h)) := by
  simp only [angularFT,shift_identity hh,integral_const_mul]
  rw [integral_sub (wave_integrable hi (t+h)) (wave_integrable hi (t-h))]

theorem shifted_band_energy (hf : Continuous f) (hi : Integrable f)
    (hs : ∀ t, 2 ≤ |t| → angularFT f t = 0) (hl : ∀ t s,
      ‖angularFT f t - angularFT f s‖ ≤ L*|t-s|) (hh : 0 < h) :
    (∫ x, (x*sinc (h*x))^2 * ‖f x‖^2) ≤ (2+h)/π * L^2 := by
  let g := fun x => ↑(x*sinc (h*x)) * f x
  have hc : Continuous (fun x => (↑(x*sinc (h*x)) : ℂ)) :=
    Complex.continuous_ofReal.comp (continuous_id.mul
      (continuous_sinc.comp (continuous_const.mul continuous_id)))
  have hg : Integrable g := hi.bdd_mul hc.aestronglyMeasurable
    (ae_of_all _ fun x => show ‖(↑(x*sinc (h*x)):ℂ)‖ ≤ 1/h by
      rw [Complex.norm_real,norm_eq_abs,le_div_iff₀ hh,mul_comm]
      calc
        _ = |h*x*sinc (h*x)| := by rw [mul_assoc,abs_mul h,abs_of_pos hh]
        _ ≤ _ := by rw [← sin_sinc]; exact abs_sin_le_one _)
  have h1 (t : ℝ) : ‖angularFT g t‖ ≤ L := by
    unfold g
    rw [shifted_pair_ft hi hh,norm_mul,norm_div,Complex.norm_I,norm_mul,
      Complex.norm_real,norm_eq_abs,abs_of_pos hh,show ‖(2:ℂ)‖ = 2 by norm_num]
    have h2 := hl (t+h) (t-h)
    rw [show t+h-(t-h)=2*h by ring,abs_of_pos (by positivity : 0 < 2*h)] at h2
    exact (mul_le_mul_of_nonneg_left h2 (by positivity : 0 ≤ 1/(2*h))).trans_eq (by field_simp)
  have h2 (t : ℝ) (ht : 2+h ≤ |t|) : angularFT g t = 0 := by
    unfold g
    have hp : 2 ≤ |t+h| := by
      rw [le_abs] at ht ⊢
      rcases ht with ht|ht
      · left; linarith
      · right; linarith
    have hn : 2 ≤ |t-h| := by
      rw [le_abs] at ht ⊢
      rcases ht with ht|ht
      · left; linarith
      · right; linarith
    rw [shifted_pair_ft hi hh,hs _ hp,hs _ hn,sub_zero,mul_zero]
  have h3 := band_energy (hc.mul hf) hg (by positivity : 0 < 2+h) h1 h2
  simpa only [Pi.mul_apply,norm_mul,mul_pow,Complex.norm_real,norm_eq_abs,sq_abs] using h3

end Img.Proofs
