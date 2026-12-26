import Azimuth
import Mathlib.Tactic
open MeasureTheory Filter Set Metric
open scoped Topology ComplexConjugate
namespace Jellium.Insertion
noncomputable section
set_option maxHeartbeats 2500000
set_option maxRecDepth 5000

/- The signed transverse measure of a pair of shifted unit balls. -/
def diskCut (w : ℝ) (x : ℂ) : ℝ := if ‖x‖^2 ≤ w then 1 else 0
def avgAt (f : ℂ → ℝ) (y : ℝ) :=
  if 0 < y then Real.circleAverage f 0 (Real.sqrt y) else 0

lemma polar_avg (f : ℂ → ℝ) (r : ℝ) :
    (∫ θ in Ioo (-Real.pi) Real.pi, f (Complex.polarCoord.symm (r,θ))) =
      2*Real.pi * Real.circleAverage f 0 r := by
  have hc (θ : ℝ) : Complex.polarCoord.symm (r,θ) = circleMap 0 r θ := by
    simp [circleMap, Complex.exp_mul_I]
  have hp := ((periodic_circleMap 0 r).comp f).intervalIntegral_add_eq (-Real.pi) 0
  rw [show -Real.pi+2*Real.pi=Real.pi by ring,zero_add] at hp
  simp_rw [hc]
  rw [← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le (by linarith [Real.pi_pos]),
    Real.circleAverage_def, smul_eq_mul, ← mul_assoc, mul_inv_cancel₀ (by positivity), one_mul]
  exact hp

lemma square_pullback (f : ℂ → ℝ) {w : ℝ} (hw : 0 ≤ w) :
    (∫ y in (0:ℝ)..w, avgAt f y) =
      ∫ r in Ioc (0:ℝ) (Real.sqrt w), Real.circleAverage f 0 r * (2*r) := by
  have h := intervalIntegral.integral_comp_mul_deriv_of_deriv_nonneg
    (a := 0) (b := Real.sqrt w) (f := fun r : ℝ => r^2) (f' := fun r => 2*r)
    (g := avgAt f) (by fun_prop) (fun x _ => by
      simpa using hasDerivAt_pow 2 x) (by
        intro x hx
        rw [min_eq_left (Real.sqrt_nonneg _)] at hx
        exact mul_nonneg (by norm_num) hx.1.le)
  rw [zero_pow (by decide : 2 ≠ 0),Real.sq_sqrt hw,
    intervalIntegral.integral_of_le (Real.sqrt_nonneg _)] at h
  rw [← h]
  apply setIntegral_congr_fun measurableSet_Ioc
  intro r hr
  have hr0 := hr.1
  simp [avgAt,Real.sqrt_sq hr0.le,show 0<r^2 by positivity]

lemma avg_meas {f : ℂ → ℝ} (hf : Measurable f) : Measurable (avgAt f) := by
  unfold avgAt
  apply Measurable.ite (measurableSet_lt measurable_const measurable_id)
  · simp only [Real.circleAverage_def, smul_eq_mul,
      intervalIntegral.integral_of_le (show (0:ℝ)≤2*Real.pi by positivity)]
    apply Measurable.const_mul
    apply StronglyMeasurable.measurable
    apply StronglyMeasurable.integral_prod_right
    apply Measurable.stronglyMeasurable
    unfold Function.uncurry circleMap
    fun_prop
  exact measurable_const

lemma avg_bound {f : ℂ → ℝ} {C : ℝ} (hc : ∀ x, ‖f x‖ ≤ C) (y : ℝ) :
    ‖avgAt f y‖ ≤ C := by
  have h0 : 0 ≤ C := (norm_nonneg _).trans (hc 0)
  unfold avgAt
  split
  · rw [Real.circleAverage_def, smul_eq_mul, norm_mul, Real.norm_of_nonneg (by positivity),
      intervalIntegral.integral_of_le (show (0:ℝ) ≤ 2*Real.pi by positivity)]
    have h := norm_setIntegral_le_of_norm_le_const (f := fun θ =>
      f (circleMap 0 (Real.sqrt y) θ)) (μ := volume) (s := Ioc (0:ℝ) (2*Real.pi))
      (by rw [Real.volume_Ioc]; exact ENNReal.ofReal_lt_top) (fun _ _ => hc _)
    rw [Real.volume_real_Ioc,sub_zero,max_eq_left (by positivity)] at h
    rw [inv_mul_le_iff₀ (by positivity)]
    linarith
  simpa using h0

lemma avg_interval {f : ℂ → ℝ} {C : ℝ} (hf : Measurable f)
    (hc : ∀ x, ‖f x‖ ≤ C) (s t : ℝ) :
    IntervalIntegrable (avgAt f) volume s t := by
  constructor <;> exact (integrable_const C).mono' (avg_meas hf).aestronglyMeasurable
    (Eventually.of_forall (avg_bound hc))

lemma avg_neg (f : ℂ → ℝ) {w : ℝ} (hw : w ≤ 0) :
    (∫ y in (0:ℝ)..w, avgAt f y) = 0 := by
  rw [intervalIntegral.integral_symm, intervalIntegral.integral_of_le hw]
  have h : (∫ y in Ioc w (0:ℝ), avgAt f y) =
      (∫ _ in Ioc w (0:ℝ), (0:ℝ)) := by
    apply setIntegral_congr_fun measurableSet_Ioc
    intro y hy
    exact if_neg (not_lt.mpr hy.2)
  rw [h]
  simp


lemma disk_as_rect {w : ℝ} {f : ℂ → ℝ} {C : ℝ} (hf : Measurable f)
    (hc : ∀ x, ‖f x‖ ≤ C) :
    (∫ x : ℂ, diskCut w x * f x) =
    ∫ r in Ioc (0:ℝ) (Real.sqrt w), r * (2*Real.pi * Real.circleAverage f 0 r) := by
  let T := Ioi (0:ℝ) ×ˢ Ioo (-Real.pi) Real.pi
  let B := Ioc (0:ℝ) (Real.sqrt w) ×ˢ Ioo (-Real.pi) Real.pi
  let p (a : ℝ×ℝ) := a.1 * f (Complex.polarCoord.symm a)
  have hT : MeasurableSet T := measurableSet_Ioi.prod measurableSet_Ioo
  have hB : MeasurableSet B := measurableSet_Ioc.prod measurableSet_Ioo
  have h1 : B ⊆ T := fun _ ha => ⟨ha.1.1,ha.2⟩
  have h2 : IntegrableOn p B plane := by
    have hp : Measurable p := by
      unfold p
      simp only [Complex.polarCoord_symm_apply]
      fun_prop
    have h3 : IsFiniteMeasure (plane.restrict B) := by
      unfold B plane
      rw [← Measure.prod_restrict]
      infer_instance
    apply (integrable_const (Real.sqrt w*C)).mono' hp.aestronglyMeasurable
    filter_upwards [ae_restrict_mem (μ := plane) hB] with a ha
    simp only [p, norm_mul, Real.norm_of_nonneg ha.1.1.le]
    exact mul_le_mul ha.1.2 (hc _) (norm_nonneg _) (Real.sqrt_nonneg _)
  rw [← Complex.integral_comp_polarCoord_symm]
  calc
    _ = ∫ a in T, B.indicator p a ∂plane := by
      apply setIntegral_congr_fun hT
      intro a ha
      have he : ‖Complex.polarCoord.symm a‖^2 ≤ w ↔ a ∈ B := by
        rw [Complex.norm_polarCoord_symm,sq_abs]
        have h0 : 0 < a.1 := ha.1
        have ht : a ∈ B ↔ a.1 ≤ Real.sqrt w := ⟨fun h => h.1.2,fun h => ⟨⟨h0,h⟩,ha.2⟩⟩
        rw [ht]
        by_cases hw : 0 ≤ w
        · exact (Real.le_sqrt h0.le hw).symm
        rw [Real.sqrt_eq_zero_of_nonpos (le_of_not_ge hw)]
        exact iff_of_false (by nlinarith) (not_le.mpr h0)
      simp only [diskCut,he,smul_eq_mul]
      by_cases h : a ∈ B <;> simp [h,p]
    _ = ∫ a in B, p a ∂plane := by
      rw [setIntegral_indicator hB, inter_eq_self_of_subset_right h1]
    _ = _ := by
      rw [setIntegral_prod p h2]
      simp only [p, integral_const_mul, polar_avg]

theorem disk_integral {f : ℂ → ℝ} {C : ℝ} (hf : Measurable f)
    (hc : ∀ x, ‖f x‖ ≤ C) (w : ℝ) :
    (∫ x : ℂ, diskCut w x * f x) =
      Real.pi * ∫ y in (0:ℝ)..w, avgAt f y := by
  rw [disk_as_rect hf hc]
  rcases le_total 0 w with hw|hw
  · rw [square_pullback f hw, ← integral_const_mul]
    exact integral_congr_ae (Eventually.of_forall fun r => by ring)
  rw [avg_neg f hw,Real.sqrt_eq_zero_of_nonpos hw]
  simp


lemma disk_meas (w : ℝ) : Measurable (diskCut w) := by
  unfold diskCut
  exact Measurable.ite (measurableSet_le (by fun_prop) measurable_const)
    measurable_const measurable_const

lemma disk_bd (w : ℝ) (x : ℂ) : ‖diskCut w x‖ ≤ 1 := by
  unfold diskCut
  split <;> simp

lemma disk_int (w : ℝ) : Integrable (diskCut w) := by
  let s := closedBall (0:ℂ) (Real.sqrt w)
  have h1 : Integrable (s.indicator (fun _ : ℂ => (1:ℝ))) :=
    (integrableOn_const (isCompact_closedBall (0:ℂ) (Real.sqrt w)).measure_lt_top.ne).integrable_indicator
       measurableSet_closedBall
  apply h1.mono' (disk_meas w).aestronglyMeasurable
  refine Eventually.of_forall fun x => ?_
  by_cases h : ‖x‖^2 ≤ w
  · have hs : x ∈ s := by
      rw [show s = closedBall (0:ℂ) (Real.sqrt w) by rfl,mem_closedBall_zero_iff]
      exact (Real.le_sqrt (norm_nonneg _) ((sq_nonneg _).trans h)).mpr h
    rw [indicator_of_mem hs]
    exact disk_bd w x
  simp only [diskCut,if_neg h,norm_zero]
  exact indicator_nonneg (fun _ _ => zero_le_one) _

lemma disk_mul_int {f : ℂ → ℝ} {C : ℝ} (hf : Measurable f)
    (hc : ∀ x, ‖f x‖ ≤ C) (w : ℝ) :
    Integrable (fun x => diskCut w x * f x) := by
  apply ((disk_int w).norm.mul_const C).mono'
    ((disk_meas w).mul hf).aestronglyMeasurable
  refine Eventually.of_forall fun x => ?_
  rw [Pi.mul_apply, norm_mul]
  exact mul_le_mul_of_nonneg_left (hc x) (norm_nonneg _)

def luneSign (q s : ℝ) (x : ℂ) :=
  diskCut (1-(s-q/2)^2) x - diskCut (1-(s+q/2)^2) x

lemma lune_integrable (q s : ℝ) : Integrable (luneSign q s) :=
  (disk_int _).sub (disk_int _)

theorem signed_polar {f : ℂ → ℝ} {C : ℝ} (hf : Measurable f)
    (hc : ∀ x, ‖f x‖ ≤ C) (q s : ℝ) :
    (∫ x : ℂ, luneSign q s x * f x) =
      Real.pi * (q*s) * ∫ v in slab, avgAt f (transverse q s v) := by
  simp only [luneSign, sub_mul]
  rw [integral_sub (disk_mul_int hf hc _) (disk_mul_int hf hc _),
    disk_integral hf hc,disk_integral hf hc,← mul_sub]
  have h : ∀ a b : ℝ, (∫ y in (0:ℝ)..b, avgAt f y) - (∫ y in (0:ℝ)..a, avgAt f y) =
      ∫ y in a..b, avgAt f y := by
    intro a b
    linarith [intervalIntegral.integral_add_adjacent_intervals
      (avg_interval hf hc 0 a) (avg_interval hf hc a b)]
  rw [h]
  let c := 1-s^2-q^2/4
  rw [show 1-(s+q/2)^2 = c+(q*s)*(-1) by unfold c; ring,
    show 1-(s-q/2)^2 = c+(q*s)*1 by unfold c; ring]
  by_cases hn : q*s = 0
  · simp [hn]
  have he (v : ℝ) : transverse q s v = c + (q*s)*v := rfl
  simp_rw [he]
  rw [slab, ← intervalIntegral.integral_of_le (show (-1:ℝ)≤1 by norm_num),
    intervalIntegral.integral_comp_add_mul _ hn, smul_eq_mul, mul_assoc Real.pi,
    ← mul_assoc (q*s), mul_inv_cancel₀ hn,one_mul]

#print axioms Jellium.Insertion.signed_polar
end
end Jellium.Insertion

