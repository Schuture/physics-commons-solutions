import InsertionMoment
/- Radial integration for the long-wave profile. Momentum q is in units
   of k_F and denotes the full transfer. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium.Insertion
open RingSharp
noncomputable section
set_option maxHeartbeats 1600000

def kernel (k q v : ℝ) := q*v/(q^2+k*v)
def radial (k f : ℝ) := (f/2)*(Real.log (1+k*f) - Real.log (k*f))

theorem kernel_integral {k f : ℝ} (hk : 0<k) (hf : 0<f) :
    (∫ q in Ioc (0:ℝ) 1,kernel k q f) = radial k f := by
  let F (q : ℝ) := (f/2)*Real.log (q^2+k*f)
  have hd (q : ℝ) : HasDerivAt F (kernel k q f) q := by
    have he := (((hasDerivAt_pow 2 q).add_const (k*f)).log (by positivity)).const_mul (f/2)
    convert he using 1
    unfold kernel
    norm_num; ring
  have hc : Continuous (fun q => kernel k q f) := by unfold kernel; fun_prop (disch := intros; positivity)
  rw [← intervalIntegral.integral_of_le zero_le_one,
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun q _ => hd q) (hc.intervalIntegrable ..)]
  unfold F radial
  norm_num; ring

theorem radial_bound {k f : ℝ} (hk : 0<k) (hk' : k≤1) (hf : 0<f) (hf' : f≤1) :
    |radial k f + Real.log k/2*f| ≤ 1 := by
  have h₁ := Real.log_nonneg (le_add_of_nonneg_right (mul_pos hk hf).le)
  have h₂ := Real.log_nonpos hf.le hf'
  have h₃ : Real.log (1+k*f) ≤ 1 := by
    have hh := Real.log_le_sub_one_of_pos (show 0<1+k*f by positivity)
    linarith only [hh,mul_le_one₀ hk' hf.le hf']
  have h₄ : f*Real.log f ≥ -1 := by
    have hh := mul_le_mul_of_nonneg_left (Real.one_sub_inv_le_log_of_pos hf) hf.le
    rw [mul_sub,mul_inv_cancel₀ hf.ne'] at hh
    linarith only [hh,hf]
  unfold radial
  rw [Real.log_mul hk.ne' hf.ne']
  have h₅ := mul_le_of_le_one_right hf.le h₃
  have h₆ := mul_le_mul_of_nonneg_left (sub_nonneg.mpr (h₂.trans h₁)) hf.le
  exact abs_le.mpr ⟨by linarith only [h₆],by linarith only [h₅,h₄,hf']⟩

abbrev ray := (volume : Measure ℝ).restrict (Ioi 0)
abbrev quadrant := ray.prod ray
def unit (q : ℝ) := (Ioc (0:ℝ) 1).indicator (fun _ => (1:ℝ)) q
def flat (k : ℝ) (p : ℝ×ℝ) := unit p.1 * kernel k p.1 (gmbRingKernel p.2) * longS p.2
def sCost := ∫ u, |longS u| ∂ray

theorem unit_meas : Measurable unit :=
  measurable_const.indicator measurableSet_Ioc

theorem unit_int : Integrable unit ray := by
  have h : Integrable (fun _ : ℝ => (1:ℝ)) (volume.restrict (Ioc (0:ℝ) 1)) := integrable_const _
  exact (IntegrableOn.integrable_indicator h measurableSet_Ioc).integrableOn

theorem quadrant_ae :
    ∀ᵐ p : ℝ×ℝ ∂quadrant, 0<p.1 ∧ 0<p.2 := by
  unfold quadrant ray
  rw [Measure.prod_restrict]
  exact ae_restrict_of_forall_mem (measurableSet_Ioi.prod measurableSet_Ioi) (fun _ h => h)

theorem flat_meas (k : ℝ) : Measurable (flat k) := by
  have h := unit_meas
  have hs := measurableS
  have hf := gmbRingKernel_measurable
  unfold flat kernel
  fun_prop

theorem flat_int {k : ℝ} (hk : 0<k) : Integrable (flat k) quadrant := by
  refine ((unit_int.mul_prod intS.abs).const_mul k⁻¹).mono' (flat_meas k).aestronglyMeasurable ?_
  filter_upwards [quadrant_ae] with p hp
  obtain ⟨q,u⟩ := p
  obtain ⟨hq,hu⟩ := hp
  change 0<q at hq
  change 0<u at hu
  change |unit q*kernel k q (gmbRingKernel u)*longS u|≤k⁻¹*(unit q*|longS u|)
  by_cases h : q≤1
  · have ht : q∈Ioc (0:ℝ) 1 := ⟨hq,h⟩
    have hf := gmbRingKernel_pos hu
    have hb : 0≤kernel k q (gmbRingKernel u) := by unfold kernel; positivity
    rw [unit,indicator_of_mem ht,one_mul,one_mul,abs_mul,abs_of_nonneg hb]
    apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
    unfold kernel
    rw [← one_div,div_le_div_iff₀ (by positivity) hk]
    have h₁ := mul_le_of_le_one_left (mul_pos hk hf).le h
    nlinarith only [h₁,sq_nonneg q]
  have ht : q∉Ioc (0:ℝ) 1 := fun hh => h hh.2
  simp [unit,indicator_of_notMem ht]

theorem flat_row {k u : ℝ} (hk : 0<k) (hu : 0<u) :
    (∫ q,flat k (q,u) ∂ray) = radial k (gmbRingKernel u)*longS u := by
  unfold flat ray unit
  have he (q : ℝ) : (Ioc (0:ℝ) 1).indicator (fun _ => (1:ℝ)) q * kernel k q (gmbRingKernel u) =
      (Ioc (0:ℝ) 1).indicator (fun q => kernel k q (gmbRingKernel u)) q := by
    by_cases h : q∈Ioc (0:ℝ) 1
    · rw [indicator_of_mem h,indicator_of_mem h,one_mul]
    rw [indicator_of_notMem h,indicator_of_notMem h,zero_mul]
  simp only
  rw [integral_mul_const]
  simp_rw [he]
  rw [setIntegral_indicator measurableSet_Ioc,inter_eq_right.mpr Ioc_subset_Ioi_self,
    kernel_integral hk (gmbRingKernel_pos hu)]

theorem flat_bound {k : ℝ} (hk : 0<k) (hk' : k≤1) :
    |(∫ p, flat k p ∂quadrant) + Real.log k/2*momentI| ≤ sCost := by
  rw [integral_prod_symm _ (flat_int hk),← momentI_eq,← integral_const_mul,
    ← integral_add (flat_int hk).integral_prod_right (momentI_int.const_mul _),← Real.norm_eq_abs]
  apply norm_integral_le_of_norm_le intS.abs
  apply ae_restrict_of_forall_mem measurableSet_Ioi
  intro u hu
  rw [flat_row hk hu,Real.norm_eq_abs,← mul_assoc,← add_mul,abs_mul]
  exact mul_le_of_le_one_left (abs_nonneg _)
    (radial_bound hk hk' (gmbRingKernel_pos hu) (gmbRingKernel_le_one hu))

end
end Jellium.Insertion

