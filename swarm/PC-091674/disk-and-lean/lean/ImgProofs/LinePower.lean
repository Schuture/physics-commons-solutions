import ImgProofs.Shift
import ImgProofs.Contrast

noncomputable section
namespace Img.Proofs
open MeasureTheory Real Filter Topology
variable {m : ℕ} {δ : ℝ}

/-- Lipschitz control of the transform is sufficient. The proof uses
symmetric shifts, including the two intervals next to the band edges. -/
theorem energy_weight {f : ℝ → ℂ} {L : ℝ} (hf : Continuous f) (hi : Integrable f)
    (hs : ∀ t, 2 ≤ |t| → angularFT f t = 0)
    (hl : ∀ t s, ‖angularFT f t - angularFT f s‖ ≤ L*|t-s|)
    (hw : Integrable (fun x => x^2 * ‖f x‖^2)) :
    (∫ x, x^2 * ‖f x‖^2) ≤ 2/π * L^2 := by
  let G (h x : ℝ) := (x*sinc (h*x))^2 * ‖f x‖^2
  have hc : Continuous (fun z : ℝ × ℝ => G z.1 z.2) := by
    have hc' : Continuous (fun z : ℝ × ℝ => sinc (z.1*z.2)) :=
      continuous_sinc.comp (by fun_prop)
    unfold G
    fun_prop
  have hg : Tendsto (fun h => ∫ x, G h x) (𝓝[>] 0) (𝓝 (∫ x, x^2 * ‖f x‖^2)) := by
    refine tendsto_integral_filter_of_dominated_convergence _ ?_ ?_ hw ?_
    · exact Eventually.of_forall fun h => (show Continuous (G h) from
        hc.comp (continuous_const.prodMk continuous_id)).aestronglyMeasurable
    · refine Eventually.of_forall fun h => ae_of_all _ fun x => ?_
      unfold G
      rw [norm_eq_abs,abs_of_nonneg (by positivity),mul_pow]
      apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
      have ht := pow_le_pow_left₀ (abs_nonneg _) (abs_sinc_le_one (h*x)) 2
      rw [sq_abs,one_pow] at ht
      exact mul_le_of_le_one_right (sq_nonneg _) ht
    · refine ae_of_all _ fun x => ?_
      have he : Continuous (fun h => G h x) := hc.comp (continuous_id.prodMk continuous_const)
      have hj : G 0 x = x^2 * ‖f x‖^2 := by simp [G]
      rw [← hj]
      exact he.continuousWithinAt
  have ht : Tendsto (fun h : ℝ => (2+h)/π*L^2) (𝓝[>] 0) (𝓝 (2/π*L^2)) := by
    simpa only [ContinuousWithinAt,add_zero] using
      (show Continuous (fun h : ℝ => (2+h)/π*L^2) by fun_prop).continuousWithinAt
        (x:=0) (s:=Set.Ioi 0)
  exact le_of_tendsto_of_tendsto hg ht (eventually_mem_nhdsWithin.mono fun h hh =>
    shifted_band_energy hf hi hs hl hh)

theorem gap_integrable (hm : 0 < m) (δ : ℝ) : Integrable (weightedGap m δ) := by
  let f := contrastImage m δ
  have hc : Continuous (weightedGap m δ) := by
    change Continuous (fun x => (1+x^2)* f x^2)
    exact (continuous_const.add (continuous_id.pow 2)).mul ((contrast_cont hm δ).pow 2)
  refine ((contrast_int hm δ).abs.const_mul (2*((3+2*δ^2)/π))).mono'
    hc.aestronglyMeasurable (ae_of_all _ fun x => ?_)
  have he (b) : (1+x^2) * |slitImage m b δ x| ≤ (3+2*δ^2)/π := by
    obtain ⟨a,_,ha,_⟩ := hard_sources hm
    rw [← ha,abs_of_nonneg ((line_density (line_transfer δ) _).nonneg _)]
    exact image_envelope _ _ _
  have h1 : (1+x^2)*|f x| ≤ 2*((3+2*δ^2)/π) := by
    apply (mul_le_mul_of_nonneg_left (abs_sub _ _) (by positivity : 0 ≤ 1+x^2)).trans
    rw [mul_add]
    linarith only [he true,he false]
  change ‖(1+x^2) * (f x)^2‖ ≤ 2*((3+2*δ^2)/π) * |f x|
  rw [norm_eq_abs,abs_of_nonneg (by positivity),← sq_abs (f x),sq |f x|,← mul_assoc]
  exact mul_le_mul_of_nonneg_right h1 (abs_nonneg _)

theorem line_power (hm : 0 < m) (hd : Width δ) : LinePower m δ := by
  let f := fun x => (↑(contrastImage m δ x):ℂ)
  have hf : Continuous f := Complex.continuous_ofReal.comp (contrast_cont hm δ)
  have hi : Integrable f := (contrast_int hm δ).ofReal
  have he : weightedGap m δ = fun x => ‖f x‖^2 + x^2 * ‖f x‖^2 := by
    funext x
    unfold f weightedGap contrastImage
    rw [Complex.norm_real,norm_eq_abs,sq_abs]
    ring
  have hw := gap_integrable hm δ
  have hg : Integrable (fun x => ‖f x‖^2) :=
    hw.mono' (hf.norm.pow 2).aestronglyMeasurable (ae_of_all _ fun x => by
      rw [he,norm_eq_abs,abs_of_nonneg (sq_nonneg _)]
      exact le_add_of_nonneg_right (by positivity))
  have hk : Integrable (fun x => x^2*‖f x‖^2) :=
    hw.mono' (show Continuous (fun x => x^2*‖f x‖^2) by fun_prop).aestronglyMeasurable
      (ae_of_all _ fun x => by
        rw [he,norm_eq_abs,abs_of_nonneg (by positivity)]
        exact le_add_of_nonneg_left (sq_nonneg _))
  have hs (t : ℝ) (ht : 2 ≤ |t|) : angularFT f t = 0 := band_support hm hd ht
  have hb (t : ℝ) : ‖angularFT f t‖ ≤ taylorE δ m :=
    (slit_band_size hm hd t).trans (mul_le_of_le_one_left
      (by have := hd.1; unfold taylorE; positivity) (tri_le _))
  have h1 := band_energy hf hi (by norm_num : (0:ℝ)<2) hb hs
  have h2 := energy_weight hf hi hs (band_lipschitz hm hd) hk
  refine ⟨hw,?_⟩
  rw [he, integral_add hg hk]
  exact (add_le_add h1 h2).trans_eq (by ring)

end Img.Proofs
