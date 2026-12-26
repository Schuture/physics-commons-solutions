import RingBound
/- The frequency moment that multiplies the first logarithm beyond constant
   order in the continuum ring functional. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium.RingSharp
noncomputable section
set_option maxHeartbeats 1200000

def momentFn (u : ℝ) := (gmbRingKernel u)^2 / (1+u^2)^2
def moment := Real.pi * (Real.pi^2-6) / 48

def tAngle (u : ℝ) := Real.pi/2 - Real.arctan u
def frac (u : ℝ) := u/(1+u^2)
def den (u : ℝ) := 1/(1+u^2)
def prim (u : ℝ) :=
  -(tAngle u ^ 3 / 6 + tAngle u ^ 2 * frac u / 2 + 5 * tAngle u / 4
      - 3 * tAngle u * den u / 2 - 5 * frac u / 4)

theorem tAngle_eq {u : ℝ} (hu : 0 < u) : Real.arctan (1/u) = tAngle u := by
  rw [one_div,Real.arctan_inv_of_pos hu]; rfl

theorem deriv_prim {u : ℝ} (hu : 0<u) : HasDerivAt prim (momentFn u) u := by
  have ht : HasDerivAt tAngle (-(1/(1+u^2))) u :=
    (Real.hasDerivAt_arctan u).const_sub _
  have h : 1+u^2 ≠ 0 := by positivity
  have hd := ((hasDerivAt_id' u).fun_pow 2).const_add (1:ℝ)
  have ha := (hasDerivAt_id' u).div hd h
  have hb := (hasDerivAt_const u (1:ℝ)).div hd h
  have hp := ((((((ht.fun_pow 3).div_const 6).add
    (((ht.fun_pow 2).mul ha).div_const 2)).add ((ht.const_mul 5).div_const 4)).sub
    (((ht.const_mul 3).mul hb).div_const 2)).sub ((ha.const_mul 5).div_const 4)).neg
  convert hp using 1
  · rfl
  unfold momentFn gmbRingKernel
  rw [tAngle_eq hu]
  norm_num
  field_simp [h]
  ring

theorem frac_zero : Tendsto frac atTop (𝓝 0) := by
  refine squeeze_zero' ?_ ?_ (tendsto_inv_atTop_zero (𝕜 := ℝ))
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with u hu
    unfold frac; positivity
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with u hu
    unfold frac
    rw [← one_div]
    exact (div_le_div_iff₀ (by positivity) hu).mpr (by nlinarith)

theorem den_zero : Tendsto den atTop (𝓝 0) := by
  refine squeeze_zero' ?_ ?_ frac_zero
  · filter_upwards with u; unfold den; positivity
  · filter_upwards [eventually_ge_atTop (1:ℝ)] with u hu
    exact div_le_div_of_nonneg_right hu (by positivity)

theorem prim_zero : Tendsto prim atTop (𝓝 0) := by
  have ht : Tendsto tAngle atTop (𝓝 0) := by
    have H := Real.tendsto_arctan_atTop.mono_right nhdsWithin_le_nhds
    unfold tAngle
    simpa only [sub_self] using (H.const_sub (Real.pi/2))
  have h := ((((((ht.pow 3).div_const 6).add
    (((ht.pow 2).mul frac_zero).div_const 2)).add ((ht.const_mul 5).div_const 4)).sub
    (((ht.const_mul 3).mul den_zero).div_const 2)).sub ((frac_zero.const_mul 5).div_const 4)).neg
  unfold prim
  simpa using h

theorem moment_eq : (∫ u in Ioi (0:ℝ), momentFn u) = moment := by
  have hc : Continuous prim := by unfold prim tAngle frac den; fun_prop (disch := intros; positivity)
  have hpos (x : ℝ) (hx : x ∈ Ioi (0:ℝ)) : 0≤momentFn x := by unfold momentFn; positivity
  rw [integral_Ioi_of_hasDerivAt_of_nonneg hc.continuousAt.continuousWithinAt
    (fun x hx => deriv_prim hx) hpos prim_zero]
  unfold moment prim frac tAngle den
  rw [Real.arctan_zero]
  ring

theorem moment_int : IntegrableOn momentFn (Ioi (0:ℝ)) := by
  refine gmbRingKernel_sq_integrable.mono'
    (show Measurable momentFn by unfold momentFn gmbRingKernel; fun_prop).aestronglyMeasurable ?_
  filter_upwards with u
  rw [Real.norm_eq_abs,abs_of_nonneg (show 0≤momentFn u by unfold momentFn; positivity)]
  exact div_le_self (sq_nonneg _) (one_le_pow₀ (le_add_of_nonneg_right (sq_nonneg _)))

end
end Jellium.RingSharp

