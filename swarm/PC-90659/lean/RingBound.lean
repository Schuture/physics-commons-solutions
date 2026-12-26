import Solution
/- A deliberately coarse, power-accurate direct ring estimate.  The sharper
   direct expansion is treated separately in the written argument. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium.RingBound
noncomputable section
set_option maxHeartbeats 750000

def row (k x : ℝ) := ∫ u in Ioi (0:ℝ),ringDifference k x u
def target (x : ℝ) := -(Real.pi/2)*radialDirectCorrection x
def error (k x : ℝ) := row k x-target x
def nearConst := (110+54*angularConstant)*(Real.pi/2)
def farConst := responseMomentBound+(Real.pi/2)*angularConstant

theorem target_bound {x : ℝ} (hx : 0<x) : |target x| ≤ ringDifferenceMajorant x := by
  apply le_of_tendsto (ringDifference_row_limit hx).abs
  filter_upwards [self_mem_nhdsWithin (a := (0:ℝ)) (s := Ioi 0)] with k hk
  exact ringDifference_row_majorant hk hx

theorem row_int {k : ℝ} (hk : 0<k) : IntegrableOn (row k) (Ioi (0:ℝ)) :=
  ringDifferenceMajorant_integrable.mono'
    (ringDifference_measurable k).stronglyMeasurable.integral_prod_right'.aestronglyMeasurable
    (ae_restrict_of_forall_mem measurableSet_Ioi fun _ hx => ringDifference_row_majorant hk hx)

theorem target_int : IntegrableOn target (Ioi (0:ℝ)) :=
  ringDifferenceMajorant_integrable.mono'
    (measurable_const.mul radialDirectCorrection_measurable).aestronglyMeasurable
    (ae_restrict_of_forall_mem measurableSet_Ioi fun _ hx => target_bound hx)

theorem near {k x : ℝ} (hk : 0<k) (hx : 0<x) (hb : x≤2) : |error k x|≤2*nearConst := by
  have h₁ : |row k x| ≤ ringDifferenceMajorant x := ringDifference_row_majorant hk hx
  have h₂ := target_bound hx
  rw [ringDifferenceMajorant,if_pos hb] at h₁ h₂
  exact (abs_sub _ _).trans ((add_le_add h₁ h₂).trans_eq (two_mul _).symm)

theorem ref_point {k x u : ℝ} (hk : 0<k) (hx : 0<x) (hu : 0<u) :
    let R := cutoffResponse x u
    0≤referenceRingIntegrand k x u+R^2/x ∧
      referenceRingIntegrand k x u+R^2/x≤k/(6*x^3)*R^2 := by
  let R := cutoffResponse x u
  have hr : 0≤R := cutoffResponse_nonneg hu x
  have hu' : R≤1 := by
    dsimp only [R,cutoffResponse]; split
    · exact gmbRingKernel_le_one hu
    · exact zero_le_one
  let v := k*R/(4*x^2)
  have hs : 0≤v := by unfold v; positivity
  have H := ringLoss_taylor hs
  have hF : 0≤8*x*(4*x^2/k^2) := by positivity
  have he : referenceRingIntegrand k x u+R^2/x=(8*x*(4*x^2/k^2))*(v^2/2-ringLoss v) := by
    rw [referenceRingIntegrand,normalizedRing_as_loss _ _ _ (by positivity)]
    dsimp only [v,R]; field_simp [hk.ne',hx.ne'] <;> ring
  change 0≤referenceRingIntegrand k x u+R^2/x ∧ referenceRingIntegrand k x u+R^2/x≤_
  rw [he]; refine ⟨mul_nonneg hF H.1,(mul_le_mul_of_nonneg_left H.2 hF).trans ?_⟩
  have hm : R^3≤R^2 := by rw [pow_succ]; exact mul_le_of_le_one_right (sq_nonneg _) hu'
  apply le_trans _ (mul_le_mul_of_nonneg_left hm (by positivity : 0≤k/(6*x^3)))
  dsimp only [v]; apply le_of_eq; field_simp [hk.ne',hx.ne'] <;> ring

def refErr (k x u : ℝ) := referenceRingIntegrand k x u+(cutoffResponse x u)^2/x

theorem ref_row {k x : ℝ} (hk : 0<k) (hx : 0<x) :
    0≤(∫ u in Ioi (0:ℝ),refErr k x u) ∧
    (∫ u in Ioi (0:ℝ),refErr k x u)≤k/(6*x^3)*((Real.pi/2)*angularConstant) := by
  have hp : ∀ᵐ u ∂volume.restrict (Ioi (0:ℝ)),0≤refErr k x u :=
    ae_restrict_of_forall_mem measurableSet_Ioi fun u hu => (ref_point hk hx hu).1
  refine ⟨integral_nonneg_of_ae hp,?_⟩
  have h := integral_mono_of_nonneg hp (gmbRingKernel_sq_integrable.const_mul (k/(6*x^3)))
    (ae_restrict_of_forall_mem measurableSet_Ioi fun u hu => by
      apply (ref_point hk hx hu).2.trans
      apply mul_le_mul_of_nonneg_left _ (by positivity)
      unfold cutoffResponse
      split
      · exact le_rfl
      · simpa using sq_nonneg (gmbRingKernel u))
  rwa [integral_const_mul,gmbRingKernel_square_moment] at h

theorem ref_int {k x : ℝ} (hk : 0<k) (hx : 0<x) :
    IntegrableOn (referenceRingIntegrand k x) (Ioi (0:ℝ)) :=
  (gmbRingKernel_integrable.const_mul ((Ioc (0:ℝ) (1/2)).indicator (fun _ => 4/k) x)).mono'
    ((referenceRingIntegrand_measurable k).comp (measurable_const.prodMk measurable_id)).aestronglyMeasurable
    (ae_restrict_of_forall_mem measurableSet_Ioi fun u hu => referenceRingIntegrand_bound hk hx hu)

theorem cancellation {k x : ℝ} (hk : 0<k) (hx : 0<x) :
    error k x=ringRow k x-secondOrderRow x-(∫ u in Ioi (0:ℝ),refErr k x u) := by
  let S := cutoffResponse x
  have hiS : IntegrableOn (fun u => S u^2) (Ioi 0) := by
    by_cases hs : x≤1/2
    · simpa only [S,cutoffResponse,if_pos hs] using gmbRingKernel_sq_integrable
    · simp only [S,cutoffResponse,if_neg hs,zero_pow (by decide : 2≠0)]
      exact integrable_zero _ _ _
  have hS : (∫ u in Ioi (0:ℝ), S u^2) = Real.pi/2 * (if x≤1/2 then angularConstant else 0) := by
    by_cases hs : x≤1/2
    · simp only [S,cutoffResponse,if_pos hs, gmbRingKernel_square_moment]
    · simp only [S,cutoffResponse,if_neg hs,zero_pow (by decide : 2≠0),integral_zero,mul_zero]
  have he : row k x=ringRow k x-(∫ u in Ioi (0:ℝ),referenceRingIntegrand k x u) := by
    unfold ringRow
    rw [← integral_sub (ringRowIntegrand_integrable hk hx) (ref_int hk hx)]
    exact integral_congr_ae (Eventually.of_forall fun u => mul_sub ..)
  unfold error refErr
  rw [he,integral_add (ref_int hk hx) (hiS.div_const x),integral_div,hS]
  unfold target radialDirectCorrection secondOrderRow
  ring

theorem far {k x : ℝ} (hk : 0<k) (hx : 0<x) : |error k x|≤(k*farConst/6)*(x^3)⁻¹ := by
  rw [cancellation hk hx]
  obtain ⟨h₁,h₂⟩ := ref_row hk hx
  obtain ⟨h₃,h₄⟩ := ringRow_perturbation hk hx
  apply (abs_sub _ _).trans
  rw [abs_of_nonneg h₃,abs_of_nonneg h₁]
  apply (add_le_add h₄ h₂).trans_eq
  unfold farConst; ring

theorem difference_bound {k a : ℝ} (hk : 0<k) (ha : 0<a) (ha' : a≤2) :
    |(∫ x in Ioi (0:ℝ),row k x) - -(Real.pi/2)*(∫ x in Ioi (0:ℝ),radialDirectCorrection x)|≤
      2*nearConst*a + k*farConst/(12*a^2) := by
  have hi : IntegrableOn (error k) (Ioi (0:ℝ)) := (row_int hk).sub target_int
  have hn := norm_integral_le_of_norm_le (f := error k) (μ := volume.restrict (Ioc 0 a))
    (integrable_const (2*nearConst))
    (ae_restrict_of_forall_mem measurableSet_Ioc fun x hx => near hk hx.1 (hx.2.trans ha'))
  rw [setIntegral_const,Real.volume_real_Ioc_of_le ha.le,smul_eq_mul,sub_zero,mul_comm] at hn
  have hf := norm_integral_le_of_norm_le (f := error k) ((inv_cube_tail ha).1.const_mul (k*farConst/6))
    (ae_restrict_of_forall_mem measurableSet_Ioi fun x hx => far hk (ha.trans hx))
  rw [integral_const_mul,(inv_cube_tail ha).2] at hf
  rw [← integral_const_mul]
  change |(∫ x in Ioi (0:ℝ),row k x) - (∫ x in Ioi (0:ℝ),target x)| ≤ _
  rw [← integral_sub (row_int hk) target_int]
  change |∫ x in Ioi (0:ℝ),error k x| ≤ _
  rw [← Ioc_union_Ioi_eq_Ioi ha.le,setIntegral_union Ioc_disjoint_Ioi_same measurableSet_Ioi
    (hi.mono_set Ioc_subset_Ioi_self) (hi.mono_set (Ioi_subset_Ioi ha.le)),← Real.norm_eq_abs]
  exact (norm_add_le _ _).trans ((add_le_add hn hf).trans_eq (by ring))

end
end Jellium.RingBound

