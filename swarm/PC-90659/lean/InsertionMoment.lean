import RingSharp
/- Moment of the small-transfer limit of the combined insertion. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium.Insertion
open RingSharp
noncomputable section
set_option maxHeartbeats 1600000

def longS (u : ℝ) := (1+gmbRingKernel u)/(1+u^2) - 3*gmbRingKernel u
def primI (u : ℝ) :=
   -tAngle u + u*(tAngle u)^2 + (tAngle u)^3/3 - u*(1-u*tAngle u)^2/2

theorem boundS {u : ℝ} (hu : 0<u) : |longS u|≤5*(1+u^2)⁻¹ := by
  have hf := gmbRingKernel_pos hu
  have he : 0≤(1+gmbRingKernel u)/(1+u^2) := by positivity
  have hl : (1+gmbRingKernel u)/(1+u^2)≤2*(1+u^2)⁻¹ := by
    rw [← div_eq_mul_inv]
    exact div_le_div_of_nonneg_right (by linarith [gmbRingKernel_le_one hu]) (by positivity)
  have hb := gmbRingKernel_majorant hu
  unfold longS
  exact abs_le.mpr ⟨by linarith,by linarith⟩

theorem measurableS : Measurable longS := by unfold longS gmbRingKernel; fun_prop

theorem intS : IntegrableOn longS (Ioi (0:ℝ)) :=
  (integrable_inv_one_add_sq.integrableOn.const_mul 5).mono' measurableS.aestronglyMeasurable
    (ae_restrict_of_forall_mem measurableSet_Ioi fun _ hu => boundS hu)

theorem momentI_int : IntegrableOn (fun u => gmbRingKernel u * longS u) (Ioi (0:ℝ)) := by
  refine intS.abs.mono' (gmbRingKernel_measurable.mul measurableS).aestronglyMeasurable ?_
  apply ae_restrict_of_forall_mem measurableSet_Ioi
  intro u hu
  rw [Real.norm_eq_abs,abs_mul,abs_of_pos (gmbRingKernel_pos hu)]
  exact mul_le_of_le_one_left (abs_nonneg _) (gmbRingKernel_le_one hu)

theorem derivI {u : ℝ} (hu : 0<u) :
    HasDerivAt primI (gmbRingKernel u*longS u + (3/2)*(gmbRingKernel u)^2) u := by
  have ht : HasDerivAt tAngle (-(1/(1+u^2))) u := (Real.hasDerivAt_arctan u).const_sub _
  have hx := hasDerivAt_id' u
  have he := (((ht.neg.add (hx.mul (ht.fun_pow 2))).add ((ht.fun_pow 3).div_const 3)).sub
    ((hx.mul (((hx.mul ht).const_sub 1).fun_pow 2)).div_const 2))
  convert he using 1
  · rfl
  unfold longS gmbRingKernel
  rw [tAngle_eq hu]
  norm_num
  field_simp
  <;> ring

theorem primI_limit : Tendsto primI atTop (𝓝 0) := by
  have ht : Tendsto tAngle atTop (𝓝 0) := by
    have h := Real.tendsto_arctan_atTop.mono_right nhdsWithin_le_nhds
    unfold tAngle
    simpa only [sub_self] using (h.const_sub (Real.pi/2))
  have ha : Tendsto (fun u => u*(tAngle u)^2) atTop (𝓝 0) := by
    refine squeeze_zero' ?_ ?_ ht
    · filter_upwards [eventually_gt_atTop (0:ℝ)] with u hu; positivity
    filter_upwards [eventually_gt_atTop (0:ℝ)] with u hu
    have hb : 0≤tAngle u := by rw [← tAngle_eq hu]; exact Real.arctan_nonneg.mpr (by positivity)
    rw [sq,← mul_assoc]
    exact mul_le_of_le_one_left hb (by
      have h := gmbRingKernel_pos hu
      rw [gmbRingKernel,tAngle_eq hu] at h
      linarith)
  have hf : Tendsto (fun u => u*(1-u*tAngle u)^2) atTop (𝓝 0) := by
    refine squeeze_zero' ?_ ?_ frac_zero
    · filter_upwards [eventually_gt_atTop (0:ℝ)] with u hu; positivity
    filter_upwards [eventually_gt_atTop (0:ℝ)] with u hu
    rw [← tAngle_eq hu,← gmbRingKernel,frac,div_eq_mul_inv]
    apply mul_le_mul_of_nonneg_left _ hu.le
    exact (pow_le_of_le_one (gmbRingKernel_pos hu).le (gmbRingKernel_le_one hu)
      (by decide : 2≠0)).trans (gmbRingKernel_majorant hu)
  have h := ((ht.neg.add ha).add ((ht.pow 3).div_const 3)).sub (hf.div_const 2)
  unfold primI
  simpa using h

def momentI := -Real.pi*(Real.pi^2-12*Real.log 2)/24

theorem momentI_eq :
    (∫ u in Ioi (0:ℝ),gmbRingKernel u*longS u) = momentI := by
  have hc : Continuous primI := by unfold primI tAngle; fun_prop
  have hi : IntegrableOn (fun u => gmbRingKernel u*longS u+(3/2)*(gmbRingKernel u)^2) (Ioi 0) :=
    momentI_int.add (gmbRingKernel_sq_integrable.const_mul _)
  have he := integral_Ioi_of_hasDerivAt_of_tendsto hc.continuousAt.continuousWithinAt
    (fun u hu => derivI hu) hi primI_limit
  rw [integral_add momentI_int (gmbRingKernel_sq_integrable.const_mul _),integral_const_mul,
    gmbRingKernel_square_moment,angularConstant,primI,tAngle,Real.arctan_zero] at he
  unfold momentI
  linarith only [he]

end
end Jellium.Insertion

