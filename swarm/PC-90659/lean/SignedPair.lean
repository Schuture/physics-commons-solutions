import PolarSlice
import Mathlib.Tactic
open MeasureTheory Filter Set Metric
open scoped Topology ComplexConjugate
namespace Jellium.Insertion
noncomputable section
set_option maxHeartbeats 2500000
set_option maxRecDepth 5000

lemma az_meas (d : ℝ) (z : ℂ) : Measurable (az d z) := by
  unfold az; fun_prop

lemma az_bound (d : ℝ) (z x : ℂ) : ‖az d z x‖ ≤ 1 := by
  rw [az,Real.norm_of_nonneg (by positivity)]
  exact div_le_one_of_le₀ (le_add_of_nonneg_right (sq_nonneg _)) (by positivity)

lemma lune_meas (q s : ℝ) : Measurable (luneSign q s) :=
  (disk_meas _).sub (disk_meas _)

def innerShell (q t d : ℝ) (z : ℂ) :=
  ∫ x : ℂ, luneSign q t x * az d z x

lemma innerShell_meas (q t d : ℝ) : Measurable (innerShell q t d) := by
  apply StronglyMeasurable.measurable
  apply StronglyMeasurable.integral_prod_right
  apply Measurable.stronglyMeasurable
  unfold Function.uncurry az
  exact ((lune_meas q t).comp measurable_snd).mul (by fun_prop)

lemma innerShell_bound (q t d : ℝ) (z : ℂ) :
    ‖innerShell q t d z‖ ≤ ∫ x : ℂ, ‖luneSign q t x‖ := by
  apply norm_integral_le_of_norm_le (lune_integrable q t).norm
  refine Eventually.of_forall fun x => ?_
  rw [norm_mul]
  exact mul_le_of_le_one_right (norm_nonneg _) (az_bound d z x)

lemma innerShell_at (q t d : ℝ) (z : ℂ) :
    innerShell q t d z = Real.pi * (q*t) * ∫ w in slab,
      if 0 < transverse q t w then av d (transverse q t w) (‖z‖^2) else 0 := by
  rw [innerShell,signed_polar (az_meas d z) (az_bound d z)]
  congr 1
  apply setIntegral_congr_fun measurableSet_Ioc
  intro w _
  dsimp only
  rw [avgAt]
  split
  · rename_i hy
    rw [az_avg d z (Real.sqrt_pos.mpr hy),Real.sq_sqrt hy.le]
  rfl

lemma avg_shell (q t d y : ℝ) :
    avgAt (innerShell q t d) y =
    Real.pi * (q*t) * ∫ w in slab, weight d y (transverse q t w) := by
  rw [avgAt]
  by_cases hy : 0 < y
  · rw [if_pos hy]
    let h := Real.pi * (q*t) * ∫ w in slab, weight d y (transverse q t w)
    have he : Real.circleAverage (innerShell q t d) 0 (Real.sqrt y) =
        Real.circleAverage (fun _ => h) 0 (Real.sqrt y) := by
      apply Real.circleAverage_congr_sphere
      intro z hz
      have hr := mem_sphere_zero_iff_norm.mp hz
      rw [abs_of_nonneg (Real.sqrt_nonneg _)] at hr
      dsimp only [h]
      rw [innerShell_at,hr, Real.sq_sqrt hy.le]
      congr 1
      apply setIntegral_congr_fun measurableSet_Ioc
      intro w _
      simp only [weight,hy,true_and,av,angularD]
      split <;> congr 3 <;> ring
    rw [he,Real.circleAverage_const]
  simp [hy,weight]


abbrev crossPlane := (volume : Measure ℂ).prod (volume : Measure ℂ)
def crossWeight (q s t : ℝ) (p : ℂ × ℂ) :=
  luneSign q s p.1 * (luneSign q t p.2 * az (s-t) p.1 p.2)

lemma cross_integrable (q s t : ℝ) : Integrable (crossWeight q s t) crossPlane := by
  apply ((lune_integrable q s).norm.mul_prod (lune_integrable q t).norm).mono'
  · apply Measurable.aestronglyMeasurable
    unfold crossWeight az
    have hs : Measurable (fun p : ℂ × ℂ => luneSign q s p.1) := (lune_meas q s).comp measurable_fst
    have ht : Measurable (fun p : ℂ × ℂ => luneSign q t p.2) := (lune_meas q t).comp measurable_snd
    exact hs.mul (ht.mul (by fun_prop))
  refine Eventually.of_forall fun p => ?_
  rw [crossWeight,norm_mul,norm_mul]
  exact mul_le_mul_of_nonneg_left (mul_le_of_le_one_right (norm_nonneg _)
    (az_bound ..)) (norm_nonneg _)

lemma angle_pair (q s t : ℝ) :
    4 * angAvg q (s,t) =
      ∫ v in slab, ∫ w in slab, rawAngle q s t v w := by
  have ha : Integrable (fun x : ℝ×ℝ => rawAngle q s t x.1 x.2) slabLaw := by
    apply (integrable_const (μ := slabLaw) (1:ℝ)).mono'
    · exact (raw_meas measurable_const measurable_const measurable_const
        measurable_fst measurable_snd).aestronglyMeasurable
    exact Eventually.of_forall fun _ => raw_bound ..
  rw [angAvg, mul_div_cancel₀ _ (by norm_num : (4:ℝ)≠0)]
  exact setIntegral_prod _ ha

theorem cross_eq (q s t : ℝ) :
    (∫ p, crossWeight q s t p ∂crossPlane) =
      4 * Real.pi^2 * q^2 * s * t * angAvg q (s,t) := by
  rw [integral_prod _ (cross_integrable q s t)]
  have hi (z : ℂ) : (∫ x, crossWeight q s t (z,x)) =
      luneSign q s z * innerShell q t (s-t) z := by
    simp only [crossWeight,innerShell,integral_const_mul]
  simp_rw [hi]
  rw [signed_polar (innerShell_meas q t (s-t)) (innerShell_bound q t (s-t))]
  simp_rw [avg_shell]
  rw [integral_const_mul]
  have h := angle_pair q s t
  unfold rawAngle at h
  rw [← h]
  ring

#print axioms Jellium.Insertion.cross_eq
end
end Jellium.Insertion

