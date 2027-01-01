import ImgProofs.SecantLimit
import Mathlib.Analysis.Calculus.FDeriv.Measurable

noncomputable section
namespace Img.Proofs
open Real MeasureTheory Filter
open scoped Topology InnerProductSpace
variable {p : ℝ → ℝ} {d : ℝ → ℂ}

theorem slope_meas (S : Slopes p d) : AEStronglyMeasurable d volume := by
  apply (measurable_deriv (cameraG p)).aestronglyMeasurable.congr
  filter_upwards [S.slope] with z hz
  exact hz.deriv

theorem slope_square (S : Slopes p d) : Integrable (fun z => ‖d z‖^2) := by
  obtain ⟨L,hL,h⟩ := S.lip
  apply (window_int 1 (L^2)).mono' ((slope_meas S).norm.pow _)
  filter_upwards [S.slope] with z hz
  rw [Real.norm_eq_abs,abs_of_nonneg (sq_nonneg _)]
  by_cases he : z ∈ Set.Icc (-1:ℝ) 1
  · rw [Set.indicator_of_mem he]
    have hb : ‖d z‖ ≤ L := le_of_tendsto hz.tendsto_slope_zero_right.norm
      (by filter_upwards [self_mem_nhdsWithin] with t ht; exact secant_bound h ht z)
    exact pow_le_pow_left₀ (norm_nonneg _) hb _
  rw [Set.indicator_of_notMem he,Pi.pow_apply,S.zero z (by exact le_of_not_gt fun ht => he (abs_le.mp ht.le)),
    norm_zero,zero_pow (by decide)]

theorem freq_int (S : Slopes p d) (a : ℝ) :
    Integrable (freqPair d a) := by
  have hm := measurePreserving_add_right (volume : Measure ℝ) a
  have hi := slope_square S
  have hj := hm.integrable_comp_of_integrable hi
  have hc : AEStronglyMeasurable (freqPair d a) volume :=
    (slope_meas S).inner ((slope_meas S).comp_quasiMeasurePreserving hm.quasiMeasurePreserving)
  refine (hi.add hj).mono' hc (ae_of_all _ fun z => ?_)
  apply (norm_inner_le_norm _ _).trans
  change ‖d z‖ * ‖d (z+a)‖ ≤ ‖d z‖^2 + ‖d (z+a)‖^2
  nlinarith [sq_nonneg (‖d z‖-‖d (z+a)‖)]

theorem support_interval {a b : ℝ} {f : ℝ → ℝ} (hab : a ≤ b)
    (h : ∀ z, z ∉ Set.Ioc a b → f z = 0) :
    (∫ z, f z) = ∫ z in a..b, f z := by
  rw [intervalIntegral.integral_of_le hab,← integral_indicator measurableSet_Ioc]
  exact integral_congr_ae (ae_of_all _ fun z => by
    by_cases he : z ∈ Set.Ioc a b
    · rw [Set.indicator_of_mem he]
    rw [Set.indicator_of_notMem he,h z he])

theorem freq_zero (S : Slopes p d) : (∫ z, freqPair d 0 z).re = baseEnergy d := by
  rw [real_integral (freq_int S _)]
  have he (z : ℝ) : (freqPair d 0 z).re = ‖d z‖^2 := by
    rw [freqPair,add_zero,inner_self_eq_norm_sq_to_K]
    change ((↑‖d z‖:ℂ)^2).re = _
    rw [← Complex.ofReal_pow,Complex.ofReal_re]
  simp only [he]
  apply support_interval (by norm_num)
  intro z hz
  have h : 1 ≤ |z| := le_of_not_gt fun h => hz ⟨(abs_lt.mp h).1,(abs_lt.mp h).2.le⟩
  simp [S.zero z h]

theorem freq_far (S : Slopes p d) {a : ℝ} (ha : 2 ≤ a) : (∫ z, freqPair d a z) = 0 := by
  have he (z : ℝ) : freqPair d a z = 0 := by
    by_cases h : 1 ≤ |z|
    · rw [freqPair,S.zero z h,inner_zero_left]
    rw [freqPair,S.zero (z+a) (by linarith [le_abs_self (z+a),neg_le_abs z]),inner_zero_right]
  simp [he]

theorem freq_one (S : Slopes p d) :
    2*(∫ z, freqPair d 1 z).re = foldEnergy d-baseEnergy d := by
  let f (z : ℝ) := ‖d z‖^2
  have hi := slope_square S
  have hl : IntervalIntegrable f volume (-1) 0 := hi.intervalIntegrable
  have hr : IntervalIntegrable f volume 0 1 := hi.intervalIntegrable
  have hq : IntervalIntegrable (fun z => f (z+1)) volume (-1) 0 :=
    ((measurePreserving_add_right volume (1:ℝ)).integrable_comp_of_integrable hi).intervalIntegrable
  let g (z : ℝ) := (freqPair d 1 z).re
  have hg : IntervalIntegrable g volume (-1) 0 := (freq_int S 1).re.intervalIntegrable
  have he (z : ℝ) : ‖d (z+1)+d (z+1-1)‖^2 = f z + 2*g z + f (z+1) := by
    rw [add_sub_cancel_right,add_comm,norm_add_sq (𝕜:=ℂ)]
    rfl
  have hz : (∫ z, g z) = ∫ z in (-1:ℝ)..0, g z := by
    apply support_interval (by norm_num)
    intro z h
    by_cases ht : 1 ≤ |z|
    · simp [g,freqPair,S.zero z ht]
    have ht' : 0 < z := lt_of_not_ge fun hh => h ⟨by linarith [neg_le_abs z],hh⟩
    have ht'' : 1 ≤ |z+1| := by linarith [le_abs_self (z+1)]
    simp [g,freqPair,S.zero (z+1) ht'']
  have hf : foldEnergy d = ∫ z in (-1:ℝ)..0, (f z + 2*g z + f (z+1)) := by
    have h := intervalIntegral.integral_comp_add_right (fun z => ‖d z+d (z-1)‖^2)
      (a:=(-1:ℝ)) (b:=0) 1
    simpa only [he,neg_add_cancel,zero_add,foldEnergy] using h.symm
  rw [real_integral (freq_int S _),hf,intervalIntegral.integral_add
    (f:=fun z => f z+2*g z) (hl.add (hg.const_mul 2)) hq,intervalIntegral.integral_add hl
    (hg.const_mul 2),intervalIntegral.integral_const_mul,intervalIntegral.integral_comp_add_right,
    neg_add_cancel,zero_add,baseEnergy,← intervalIntegral.integral_add_adjacent_intervals hl hr]
  unfold g f at *
  linarith only [hz]

end Img.Proofs
