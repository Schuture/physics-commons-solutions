import ImgProofs.Jet
import ImgProofs.DerivativeTest

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped ComplexConjugate ContDiff
variable {m : ℕ} {δ t : ℝ}

theorem tilt_int (hm : 0 < m) (δ : ℝ) (b : Bool) :
    Integrable (slitImage m b δ) := by
  obtain ⟨a,_,he,_⟩ := hard_sources hm
  rw [← he]
  exact image_int δ _

theorem tilt_continuous (hm : 0 < m) (δ : ℝ) (b : Bool) :
    Continuous (slitImage m b δ) := by
  obtain ⟨a,_,he,_⟩ := hard_sources hm
  rw [← he]
  exact image_cont δ _

theorem contrast_int (hm : 0 < m) (δ : ℝ) : Integrable (contrastImage m δ) :=
  (tilt_int hm δ true).sub (tilt_int hm δ false)

theorem contrast_cont (hm : 0 < m) (δ : ℝ) : Continuous (contrastImage m δ) :=
  (tilt_continuous hm δ true).sub (tilt_continuous hm δ false)

theorem tilt_transform (hm : 0 < m) (b : Bool) (δ t : ℝ) (z : ℂ) :
    (z * angularFT (fun x => ↑(slitImage m b δ x)) t).re = arc m b (bandTest δ t z) := by
  obtain ⟨a,ha,he,_⟩ := hard_sources hm
  have := (a b).property
  let f (u : Point) := z * (↑(triangleBand t) * phaseWave t (δ*u.val))
  have hi : Integrable f (a b).val :=
    integrableOn_univ.mp ((show Continuous f by unfold f phaseWave; fun_prop).continuousOn.integrableOn_compact
      isCompact_univ)
  rw [← he,image_transform,← integral_const_mul,← integral_const_mul]
  change (∫ u, f u ∂(a b).val).re = _
  rw [real_integral hi,ha]
  exact arc_integral m b (bandTest_contDiff δ t z).continuous

theorem contrast_pair (hm : 0 < m) (δ t : ℝ) (z : ℂ) :
    (z * bandContrast m δ t).re =
      arc m true (bandTest δ t z) - arc m false (bandTest δ t z) := by
  have hi (b) := wave_integrable ((tilt_int hm δ b).ofReal (𝕜:=ℂ)) t
  simp only [← tilt_transform hm,bandContrast,angularFT,contrastImage,
    Complex.ofReal_sub,mul_sub]
  erw [integral_sub (hi true) (hi false),mul_sub,Complex.sub_re]
  rfl

theorem bound_re (z : ℂ) {R : ℝ} (hr : 0 ≤ R)
    (h : ∀ w : ℂ, |(w*z).re| ≤ ‖w‖*R) : ‖z‖ ≤ R := by
  by_cases hz : z = 0
  · simpa [hz] using hr
  have hi := (le_abs_self _).trans (h (conj z))
  rw [mul_comm,Complex.mul_conj,Complex.ofReal_re,← Complex.sq_norm,sq,Complex.norm_conj] at hi
  exact le_of_mul_le_mul_left hi (norm_pos_iff.mpr hz)

theorem slit_band_size (hm : 0 < m) (hd : Width δ) (t : ℝ) :
    ‖bandContrast m δ t‖ ≤ triangleBand t * taylorE δ m := by
  have hδ := hd.1
  have ht := tri_pos t
  apply bound_re _ (by unfold taylorE; positivity)
  intro z
  rw [contrast_pair hm,taylorE,← mul_div_assoc,← mul_div_assoc]
  apply taylor_cancel hm (bandTest_contDiff δ t z)
  intro u
  rw [bandTest_iter]
  refine (Complex.abs_re_le_norm _).trans ?_
  rw [norm_mul,norm_mul,scale_norm _ hδ]
  exact (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (jet_size m δ t u)
    (by positivity : 0 ≤ (2*δ)^m)) (norm_nonneg z)).trans_eq (by ring)

theorem band_support (hm : 0 < m) (hd : Width δ) (ht : 2 ≤ |t|) :
    bandContrast m δ t = 0 := by
  have h := slit_band_size hm hd t
  rw [tri_zero ht,zero_mul] at h
  exact norm_le_zero_iff.mp h

theorem arc_sub {f g : ℝ → ℝ} (m : ℕ) (b : Bool) (hf : Continuous f) (hg : Continuous g) :
    arc m b (f-g) = arc m b f - arc m b g := by
  simp only [arc,Pi.sub_apply,mul_sub]
  exact intervalIntegral.integral_sub
    (((tilt_cont _ _).mul (hf.comp continuous_cos)).intervalIntegrable _ _)
    (((tilt_cont _ _).mul (hg.comp continuous_cos)).intervalIntegrable _ _)

theorem band_lipschitz (hm : 0 < m) (hd : Width δ) (t s : ℝ) :
    ‖bandContrast m δ t - bandContrast m δ s‖ ≤
      ((m+1:ℝ)/2 * taylorE δ m) * |t-s| := by
  have hδ := hd.1
  apply bound_re _ (by unfold taylorE; positivity)
  intro z
  have ht := bandTest_contDiff δ t z
  have hs := bandTest_contDiff δ s z
  have he := taylor_cancel_on (f:=bandTest δ t z - bandTest δ s z) hm (ht.sub hs)
    (c:=‖z‖*((2*δ)^m*((m+1:ℝ)*(|t-s|/2)))) (by
      intro u hu
      rw [iteratedDeriv_sub ((contDiff_infty.mp ht m).contDiffAt)
        ((contDiff_infty.mp hs m).contDiffAt),bandTest_iter,bandTest_iter,
        ← Complex.sub_re,← mul_sub,← mul_sub]
      apply (Complex.abs_re_le_norm _).trans
      rw [norm_mul,norm_mul,scale_norm _ hδ]
      exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (jet_diff hm hd hu t s)
        (by positivity)) (norm_nonneg _))
  rw [arc_sub _ _ ht.continuous hs.continuous,arc_sub _ _ ht.continuous hs.continuous] at he
  rw [mul_sub,Complex.sub_re,contrast_pair hm,contrast_pair hm,sub_sub_sub_comm]
  exact he.trans_eq (by unfold taylorE; ring)

end Img.Proofs
