import ImgProofs.Fringe
import ImgProofs.Shift
import Mathlib.MeasureTheory.Measure.Haar.NormedSpace

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace FourierTransform ComplexConjugate
variable {p : ℝ → ℝ} {d f g : ℝ → ℂ} {h : ℝ}

def modulate (a : ℝ) (f : ℝ → ℂ) (x : ℝ) := phaseWave a x * f x
def softened (p : ℝ → ℝ) (h : ℝ) (x : ℝ) := (↑(x*sinc (h*x)):ℂ)*(p x:ℂ)
def forward (p : ℝ → ℝ) (h : ℝ) := modulate h (softened p h)
def secantG (p : ℝ → ℝ) (h z : ℝ) := h⁻¹ • (cameraG p (z+h) - cameraG p z)
def freqPair (d : ℝ → ℂ) (a z : ℝ) := ⟪d z,d (z+a)⟫_ℂ
def timePair (p : ℝ → ℝ) (h a x : ℝ) := phaseWave (2*a) x * (↑((x*sinc (h*x)*p x)^2):ℂ)

theorem mod_ft (a t : ℝ) (f : ℝ → ℂ) :
    angularFT (modulate a f) t = angularFT f (t+a) := by
  have he (x : ℝ) : phaseWave (t+a) x = phaseWave t x * phaseWave a x := by
    rw [phaseWave,phaseWave,phaseWave,← Complex.exp_add]
    congr 1
    push_cast
    ring
  simp only [angularFT,modulate,he,mul_assoc]

theorem forward_cont (hc : Continuous p) (h : ℝ) : Continuous (forward p h) := by
  unfold forward modulate softened phaseWave
  have := continuous_sinc
  fun_prop

theorem soft_int (hi : Integrable p) (hh : 0 < h) : Integrable (softened p h) := by
  have hc : Continuous (fun x => (↑(x*sinc (h*x)) : ℂ)) :=
    Complex.continuous_ofReal.comp (continuous_id.mul
      (continuous_sinc.comp (continuous_const.mul continuous_id)))
  unfold softened
  refine hi.ofReal.bdd_mul hc.aestronglyMeasurable
    (ae_of_all _ fun x => show ‖(↑(x*sinc (h*x)):ℂ)‖ ≤ 1/h from ?_)
  rw [Complex.norm_real,norm_eq_abs,le_div_iff₀ hh,mul_comm]
  calc
    _ = |h*x*sinc (h*x)| := by rw [mul_assoc,abs_mul h,abs_of_pos hh]
    _ ≤ _ := by rw [← sin_sinc]; exact abs_sin_le_one _

theorem forward_ft (hi : Integrable p) (hh : 0 < h) (z : ℝ) :
    angularFT (forward p h) (2*z) = Complex.I/2 * secantG p h z := by
  unfold forward softened
  rw [mod_ft,shifted_pair_ft (f:=fun x => (p x:ℂ)) hi.ofReal hh,
    show 2*z+h+h = 2*(z+h) by ring,add_sub_cancel_right,secantG,cameraG,cameraG,
    Complex.real_smul,Complex.ofReal_inv]
  field_simp

theorem secant_out (S : Slopes p d) (hh : 0 < h) (hu : h ≤ 1)
    {z : ℝ} (hz : 2 ≤ |z|) : secantG p h z = 0 := by
  have hs : 1 ≤ |z+h| := by
    have ht := abs_sub (z+h) h
    rw [add_sub_cancel_right,abs_of_pos hh] at ht
    linarith
  rw [secantG,S.band _ hs,S.band _ (by linarith),sub_zero,smul_zero]

theorem forward_band (S : Slopes p d) (hi : Integrable p) (hh : 0 < h) (hu : h ≤ 1) (a : ℝ) :
    HasCompactSupport (𝓕 (modulate (2*a) (forward p h))) := by
  let R := 2+|a|
  apply HasCompactSupport.of_support_subset_isCompact
    (isCompact_Icc (a:=-R) (b:=R))
  intro x hx
  by_contra he
  have hR := lt_of_not_ge (fun h : |x| ≤ R => he (abs_le.mp h))
  have hz : 2 ≤ |π*x+a| := by
    have ht := abs_sub (π*x+a) a
    rw [add_sub_cancel_right,abs_mul,abs_of_pos pi_pos] at ht
    unfold R at hR
    nlinarith [mul_le_mul_of_nonneg_right two_le_pi (abs_nonneg x),abs_nonneg a]
  apply hx
  rw [fourier_angular,mod_ft,show 2*π*x+2*a=2*(π*x+a) by ring,forward_ft hi hh,
    secant_out S hh hu hz,mul_zero]

theorem parseval_pair (hi : Integrable f) (hc : Continuous g)
    (hj : Integrable g) (hs : HasCompactSupport (𝓕 g)) :
    (∫ x, ⟪f x,g x⟫_ℂ) = ∫ x, ⟪𝓕 f x,𝓕 g x⟫_ℂ := by
  have ht : Integrable (𝓕 g) :=
    (VectorFourier.fourierIntegral_continuous (L:=innerₗ ℝ)
      continuous_fourierChar continuous_inner hj).integrable_of_hasCompactSupport hs
  have he : (∫ ξ, ⟪𝓕 f ξ,𝓕 g ξ⟫_ℂ) = ∫ x, ⟪f x,𝓕⁻ (𝓕 g) x⟫_ℂ := by
    simpa only [flip_innerₗ] using! VectorFourier.integral_sesq_fourierIntegral_eq_neg_flip
      (innerSL ℂ) (L:=innerₗ ℝ) continuous_fourierChar continuous_inner hi ht
  rwa [hc.fourierInv_fourier_eq hj ht,eq_comm] at he

theorem time_inner (p : ℝ → ℝ) (h a x : ℝ) :
    ⟪forward p h x,modulate (2*a) (forward p h) x⟫_ℂ = timePair p h a x := by
  change ⟪forward p h x,phaseWave (2*a) x • forward p h x⟫_ℂ = _
  rw [inner_smul_right,inner_self_eq_norm_sq_to_K]
  simp only [forward,modulate,softened,timePair,norm_mul,phaseWave_norm,one_mul,
    Complex.norm_real,Real.norm_eq_abs]
  have he : (|x*sinc (h*x)| * |p x|)^2 = (x*sinc (h*x)*p x)^2 := by rw [← abs_mul,sq_abs]
  rw [← abs_mul]
  change _ * (↑(|x*sinc (h*x)| * |p x|):ℂ)^2 = _
  rw [← Complex.ofReal_pow,he]

theorem freq_inner (hi : Integrable p) (hh : 0 < h) (a x : ℝ) :
    ⟪𝓕 (forward p h) x,𝓕 (modulate (2*a) (forward p h)) x⟫_ℂ =
      (1/4:ℂ) * freqPair (secantG p h) a (π*x) := by
  rw [fourier_angular,fourier_angular,mod_ft,show 2*π*x+2*a=2*(π*x+a) by ring,
    mul_assoc,forward_ft hi hh,forward_ft hi hh,freqPair]
  simp only [RCLike.inner_apply,map_mul,map_div₀,Complex.conj_I,map_ofNat]
  linear_combination -(secantG p h (π*x+a)*conj (secantG p h (π*x)))/4*Complex.I_sq

theorem secant_parseval (hc : Continuous p) (hi : Integrable p) (S : Slopes p d)
    (hh : 0 < h) (hu : h ≤ 1) (a : ℝ) :
    (4*(π:ℂ))*(∫ x, timePair p h a x) = ∫ z, freqPair (secantG p h) a z := by
  have hf : Integrable (forward p h) := wave_integrable (soft_int hi hh) h
  have hg : Continuous (modulate (2*a) (forward p h)) :=
    (show Continuous (phaseWave (2*a)) by unfold phaseWave; fun_prop).mul (forward_cont hc h)
  have he := parseval_pair hf hg (wave_integrable hf _) (forward_band S hi hh hu a)
  simp only [time_inner,freq_inner hi hh] at he
  rw [integral_const_mul,Measure.integral_comp_mul_left (freqPair (secantG p h) a) π,
    abs_of_pos (inv_pos.mpr pi_pos),Complex.real_smul,Complex.ofReal_inv] at he
  rw [he]
  field_simp [Complex.ofReal_ne_zero.mpr pi_pos.ne']

end Img.Proofs
