import ImgDefs.FullModel
import ImgProofs.ArcDensity
import ImgProofs.Objects
import ImgProofs.Effects

noncomputable section
namespace Img.Proofs
open MeasureTheory Set Filter
open scoped Topology
attribute [local instance] slit_probability

def noiseFrac (n : ℕ) : ℝ := 1/((n:ℝ)+1)

theorem frac_pos (n : ℕ) : 0 < noiseFrac n := by unfold noiseFrac; positivity
theorem frac_le (n : ℕ) : noiseFrac n ≤ 1 := by
  rw [noiseFrac,div_le_one (by positivity)]
  simp

def smoothMap (n : ℕ) (u : Point × Point) : Point :=
  ⟨(1-noiseFrac n)*u.1.val + noiseFrac n*u.2.val,by
    have a := point_abs u.1
    have b := point_abs u.2
    apply abs_le.mp
    apply (abs_add_le _ _).trans
    rw [abs_mul,abs_mul,abs_of_nonneg (sub_nonneg.mpr (frac_le n)),abs_of_pos (frac_pos n)]
    linarith only [mul_le_mul_of_nonneg_left a (sub_nonneg.mpr (frac_le n)),
      mul_le_mul_of_nonneg_left b (frac_pos n).le]⟩

theorem smooth_cont (n : ℕ) : Continuous (smoothMap n) := by unfold smoothMap; fun_prop

theorem smooth_ac (n : ℕ) (u : Point) :
    uniformSlit.map (fun v => smoothMap n (u,v)) ≪ uniformSlit := by
  apply Measure.AbsolutelyContinuous.mk
  intro s hs h
  have hm : Measurable clipPoint := continuous_projIcc.measurable
  have hc : Measurable (fun v => smoothMap n (u,v)) :=
    ((smooth_cont n).comp (continuous_const.prodMk continuous_id)).measurable
  rw [uniformSlit,Measure.map_apply hm hs,Measure.smul_apply,smul_eq_mul,
    mul_eq_zero,or_iff_right (by simp),Measure.restrict_apply' measurableSet_Ioc] at h
  rw [Measure.map_apply hc hs,uniformSlit,Measure.map_apply hm (hc hs),Measure.smul_apply,
    ← Measure.restrict_congr_set Ioo_ae_eq_Ioc,Measure.restrict_apply' measurableSet_Ioo]
  let t := (clipPoint ⁻¹' ((fun v => smoothMap n (u,v)) ⁻¹' s)) ∩ Ioo (-1:ℝ) 1
  let f (x : ℝ) := (1-noiseFrac n)*u.val + noiseFrac n*x
  have ht : MeasurableSet t := (hm (hc hs)).inter measurableSet_Ioo
  have hp := frac_pos n
  have hv : volume (f '' t) = 0 := by
    refine measure_mono_null ?_ h
    rintro _ ⟨x,hx,rfl⟩
    have he (a : ℝ) (ha : a ∈ Icc (-1:ℝ) 1) : (clipPoint a).val = a := by
      rw [clipPoint,projIcc_of_mem _ ha]
    have hi : -1 < f x := by
      unfold f
      linarith only [mul_le_mul_of_nonneg_left u.property.1 (sub_nonneg.mpr (frac_le n)),
        mul_lt_mul_of_pos_left hx.2.1 hp]
    have hj : f x ≤ 1 := by
      unfold f
      linarith only [mul_le_mul_of_nonneg_left u.property.2 (sub_nonneg.mpr (frac_le n)),
        mul_le_mul_of_nonneg_left hx.2.2.le hp.le]
    refine ⟨?_,hi,hj⟩
    have ha : clipPoint (f x) = smoothMap n (u,clipPoint x) := by
      apply Subtype.ext
      rw [he _ ⟨hi.le,hj⟩]
      simp only [smoothMap,he x (Ioo_subset_Icc_self hx.2)]; rfl
    rw [mem_preimage,ha]; exact hx.1
  have hd (x : ℝ) : HasDerivAt f (noiseFrac n) x := by
    simpa only [mul_one] using! ((hasDerivAt_id' x).const_mul (noiseFrac n)).const_add ((1-noiseFrac n)*u.val)
  have hi := lintegral_deriv_eq_volume_image_of_monotoneOn ht
    (fun x _ => (hd x).hasDerivWithinAt) (show MonotoneOn f t from
      fun x _ y _ hxy => add_le_add le_rfl (mul_le_mul_of_nonneg_left hxy hp.le))
  rw [hv,lintegral_const,Measure.restrict_apply MeasurableSet.univ,univ_inter] at hi
  have hz := (mul_eq_zero.mp hi).resolve_left (ENNReal.ofReal_pos.mpr hp).ne'
  exact (congrArg (fun z : ENNReal => (2:ENNReal)⁻¹*z) hz).trans (mul_zero _)

def smoothed (a : Source) (n : ℕ) : Source := by
  have := a.property
  exact ⟨(a.val.prod uniformSlit).map (smoothMap n),
    by rw [isProbabilityMeasure_iff,Measure.map_apply (smooth_cont n).measurable MeasurableSet.univ,preimage_univ,measure_univ]⟩

theorem smooth_density (a : Source) (n : ℕ) : smoothed a n ∈ densityClass := by
  have := a.property
  apply Measure.AbsolutelyContinuous.mk
  intro s hs h
  change (a.val.prod uniformSlit).map (smoothMap n) s = 0
  rw [Measure.map_apply (smooth_cont n).measurable hs,
    Measure.prod_apply ((smooth_cont n).measurable hs)]
  have he (u : Point) : uniformSlit (Prod.mk u ⁻¹' (smoothMap n ⁻¹' s)) = 0 := by
    have hc : Measurable (fun v => smoothMap n (u,v)) :=
      ((smooth_cont n).comp (continuous_const.prodMk continuous_id)).measurable
    rw [← preimage_comp]
    exact (Measure.map_apply hc hs).symm.trans (smooth_ac n u h)
  simp only [he,lintegral_zero]

end Img.Proofs
