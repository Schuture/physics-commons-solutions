import SharpTransfer
import Mathlib.Tactic
open MeasureTheory Filter Set
open scoped Topology ComplexConjugate
namespace Jellium.Insertion
open RingSharp
noncomputable section
set_option maxHeartbeats 2500000
set_option maxRecDepth 4000

/- Exact frequency profile at q = 0. A real-variable primitive is used
   for the complex logarithm to avoid a choice of branch. -/
def center (u : ℝ) := (u : ℂ)*Complex.I
def gap (u s : ℝ) := center u - (s : ℂ)
def Fs (u s : ℝ) := (s : ℂ)/(gap u s)^2
def logW (u s : ℝ) : ℂ :=
  ↑((Real.log (s^2+u^2)-Real.log (1+u^2))/2) + (Real.arctan (s/u) : ℂ)*Complex.I

def Gs (u s : ℝ) := center u/gap u s + logW u s
def Js (u s : ℝ) := -(center u + gap u s)*logW u s + gap u s
def Ts (u s : ℝ) := (center u)^2/gap u s - center u*(logW u s)^2 -
    gap u s*((logW u s)^2 - 2*logW u s + 2)

theorem gap_ne {u : ℝ} (hu : 0<u) (s : ℝ) : gap u s ≠ 0 := by
  intro h
  have he := congrArg Complex.im h
  simp [center,gap] at he
  linarith

theorem gap_deriv (u s : ℝ) : HasDerivAt (gap u) (-1) s := by
  have h := (hasDerivAt_id' s).ofReal_comp.const_sub (center u)
  rw [Complex.ofReal_one] at h
  exact h

theorem logW_deriv {u : ℝ} (hu : 0<u) (s : ℝ) :
    HasDerivAt (logW u) (-1/gap u s) s := by
  have hw := gap_ne hu s
  have h1 := (((((hasDerivAt_pow 2 s).add_const (u^2)).log
    (by positivity)).sub_const (Real.log (1+u^2))).div_const 2).ofReal_comp
  have h2 := ((Real.hasDerivAt_arctan (s/u)).comp s
    ((hasDerivAt_id' s).div_const u)).ofReal_comp.mul_const Complex.I
  convert h1.add h2 using 1
  · rfl
  norm_num
  have h₁ : (u : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hu.ne'
  have h₂ : (s:ℂ)^2+(u:ℂ)^2 ≠ 0 := by
    exact_mod_cast (show s^2+u^2 ≠ 0 by positivity)
  have h₃ : (1:ℂ)+((s:ℂ)/u)^2 ≠ 0 := by
    exact_mod_cast (show 1+(s/u)^2 ≠ 0 by positivity)
  have h₄ : 1+((s:ℂ)/u)^2=((s:ℂ)^2+(u:ℂ)^2)/(u:ℂ)^2 := by field_simp; ring
  rw [h₄]
  field_simp
  unfold gap center
  ring_nf
  simp only [Complex.I_sq]
  <;> ring

theorem Gs_deriv {u : ℝ} (hu : 0<u) (s : ℝ) :
    HasDerivAt (Gs u) (Fs u s) s := by
  have hw := gap_ne hu s
  convert ((hasDerivAt_const s (center u)).div (gap_deriv u s) hw).add (logW_deriv hu s) using 1
  · rfl
  unfold Fs
  field_simp
  unfold gap
  ring

theorem Js_deriv {u : ℝ} (hu : 0<u) (s : ℝ) :
    HasDerivAt (Js u) (Gs u s) s := by
  have hw := gap_ne hu s
  have hd := gap_deriv u s
  convert (((hd.const_add (center u)).neg.mul (logW_deriv hu s)).add hd) using 1
  · rfl
  unfold Gs
  simp only [Pi.neg_apply]
  field_simp
  <;> ring

theorem Ts_deriv {u : ℝ} (hu : 0<u) (s : ℝ) :
    HasDerivAt (Ts u) ((Gs u s)^2) s := by
  have hw := gap_ne hu s
  have hd := gap_deriv u s
  have ha := logW_deriv hu s
  have h2 := ha.fun_pow 2
  convert ((((hasDerivAt_const s ((center u)^2)).div hd hw).sub (h2.const_mul (center u))).sub
    (hd.mul ((h2.sub (ha.const_mul 2)).add_const 2))) using 1
  · rfl
  unfold Gs
  norm_num
  field_simp
  <;> ring


def rampPrim (u s t : ℝ) := ((s : ℂ)-t)*Gs u t + Js u t
def innerVal (u s : ℝ) := (1-(s:ℂ))*Gs u 1 - (1+(s:ℂ))*Gs u (-1) -
  Js u 1 - Js u (-1) + 2*Js u s
def outerPrim (u s : ℝ) := Gs u s * innerVal u s +
  (Gs u 1+Gs u (-1))*Js u s - 2*Ts u s

theorem ramp_deriv {u : ℝ} (hu : 0<u) (s t : ℝ) : HasDerivAt
    (rampPrim u s) (((s : ℂ)-t)*Fs u t) t := by
  have h := (hasDerivAt_id' t).ofReal_comp.const_sub (s:ℂ)
  convert ((h.fun_mul (Gs_deriv hu t)).fun_add (Js_deriv hu t)) using 1
  · rfl
  norm_num
  <;> ring

theorem inner_deriv {u : ℝ} (hu : 0<u) (s : ℝ) : HasDerivAt
    (innerVal u) (-(Gs u 1+Gs u (-1))+2*Gs u s) s := by
  have h := (hasDerivAt_id' s).ofReal_comp
  have hl := ((h.const_sub 1).mul_const (Gs u 1)).fun_sub ((h.const_add 1).mul_const (Gs u (-1)))
  convert (((hl.sub_const (Js u 1)).sub_const (Js u (-1))).fun_add
    ((Js_deriv hu s).const_mul 2)) using 1
  · rfl
  norm_num
  <;> ring

theorem outer_deriv {u : ℝ} (hu : 0<u) (s : ℝ) : HasDerivAt
    (outerPrim u) (Fs u s * innerVal u s) s := by
  have h := (Gs_deriv hu s).fun_mul (inner_deriv hu s)
  convert ((h.fun_add ((Js_deriv hu s).const_mul (Gs u 1+Gs u (-1)))).fun_sub
    ((Ts_deriv hu s).const_mul 2)) using 1
  · rfl
  ring

theorem Fs_cont {u : ℝ} (hu : 0<u) : Continuous (Fs u) := by
  unfold Fs
  apply Continuous.div
  · fun_prop
  · unfold gap; fun_prop
  exact fun s => pow_ne_zero _ (gap_ne hu _)

theorem inner_eq {u s : ℝ} (hu : 0<u) (hs : s ∈ Icc (-1:ℝ) 1) :
    (∫ t in (-1:ℝ)..1, (↑|s-t| : ℂ) * Fs u t) = innerVal u s := by
  have hf := Fs_cont hu
  have hc : Continuous (fun t => (↑|s-t| : ℂ) * Fs u t) := by fun_prop
  have hr : Continuous (fun t => ((s:ℂ)-t) * Fs u t) := by fun_prop
  have hL : (∫ t in (-1:ℝ)..s, (↑|s-t| : ℂ) * Fs u t) =
      rampPrim u s s - rampPrim u s (-1) := by
    rw [← intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => ramp_deriv hu s t)
      (hr.intervalIntegrable ..)]
    apply intervalIntegral.integral_congr
    rw [uIcc_of_le hs.1]
    intro t ht
    dsimp only
    rw [abs_of_nonneg (sub_nonneg.mpr ht.2),Complex.ofReal_sub]
  have hR : (∫ t in s..(1:ℝ), (↑|s-t| : ℂ) * Fs u t) =
      -(rampPrim u s 1 - rampPrim u s s) := by
    rw [← intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => ramp_deriv hu s t)
      (hr.intervalIntegrable ..),← intervalIntegral.integral_neg]
    apply intervalIntegral.integral_congr
    rw [uIcc_of_le hs.2]
    intro t ht
    dsimp only
    rw [abs_of_nonpos (sub_nonpos.mpr ht.1),Complex.ofReal_neg,Complex.ofReal_sub,neg_mul]
  rw [← intervalIntegral.integral_add_adjacent_intervals
    (hc.intervalIntegrable (-1) s) (hc.intervalIntegrable s 1),hL,hR]
  unfold innerVal rampPrim
  norm_num
  <;> ring

theorem outer_eq {u : ℝ} (hu : 0<u) :
    (∫ s in (-1:ℝ)..1, Fs u s * innerVal u s) = outerPrim u 1 - outerPrim u (-1) := by
  have h : Continuous (innerVal u) := continuous_iff_continuousAt.mpr fun s =>
    (inner_deriv hu s).continuousAt
  exact intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s _ => outer_deriv hu s)
    (((Fs_cont hu).mul h).intervalIntegrable ..)


theorem endpoint_eq {u : ℝ} (hu : 0<u) :
    outerPrim u 1 - outerPrim u (-1) = 8*(longS u:ℂ) := by
  have hl1 : logW u 1 = (Real.arctan (1/u):ℂ)*Complex.I := by simp [logW]
  have hl2 : logW u (-1) = -(Real.arctan (1/u):ℂ)*Complex.I := by
    norm_num [logW,neg_div,Real.arctan_neg]
  have h0 : 1+(u:ℂ)^2 ≠ 0 := by exact_mod_cast (show 1+u^2 ≠ 0 by positivity)
  have h1 := gap_ne hu 1
  have h2 := gap_ne hu (-1)
  have h : outerPrim u 1 - outerPrim u (-1) =
      -4*Gs u 1*Gs u (-1)+2*(Gs u 1+Gs u (-1))*(Js u 1-Js u (-1))-2*(Ts u 1 - Ts u (-1)) := by
    simp only [outerPrim,innerVal,Complex.ofReal_one,Complex.ofReal_neg]
    ring
  rw [h]
  simp only [Gs,Js,Ts,hl1,hl2,longS,gmbRingKernel,Complex.ofReal_div,Complex.ofReal_mul,
    Complex.ofReal_add,Complex.ofReal_sub,Complex.ofReal_pow,Complex.ofReal_one,Complex.ofReal_ofNat]
  field_simp
  simp only [gap,center,Complex.ofReal_one,Complex.ofReal_neg]
  ring_nf
  simp only [Complex.I_sq,Complex.I_pow_four,Complex.I_pow_three]
  <;> ring


abbrev plane := (volume : Measure ℝ).prod (volume : Measure ℝ)
abbrev slab := Ioc (-1:ℝ) 1
def baseAngle (p : ℝ×ℝ) : ℝ :=
  (slab ×ˢ slab).indicator (fun p => |p.1-p.2|/2) p

def sliceExpr (u : ℝ) (K : ℝ×ℝ → ℝ) (p : ℝ×ℝ) : ℂ :=
  (K p:ℂ) * Fs u p.1 * Fs u p.2

def plainExpr (u : ℝ) (p : ℝ×ℝ) : ℂ :=
  (1/2:ℂ) * (Fs u p.1 * ((↑|p.1-p.2|:ℂ)*Fs u p.2))

theorem base_expr (u : ℝ) : sliceExpr u baseAngle = (slab ×ˢ slab).indicator (plainExpr u) := by
  funext p
  by_cases hp : p ∈ slab ×ˢ slab
  · simp only [sliceExpr,baseAngle,plainExpr,indicator_of_mem hp,Complex.ofReal_div,Complex.ofReal_ofNat]
    ring
  simp [hp,sliceExpr,baseAngle]

theorem plain_int {u : ℝ} (hu : 0<u) : IntegrableOn (plainExpr u) (slab ×ˢ slab) plane := by
  have hc : Continuous (plainExpr u) := by
    have h := Fs_cont hu
    unfold plainExpr
    fun_prop
  exact (hc.continuousOn.integrableOn_compact (μ:=plane)
    ((isCompact_Icc (a:=(-1:ℝ)) (b:=1)).prod (isCompact_Icc (a:=(-1:ℝ)) (b:=1)))).mono_set
      (prod_mono Ioc_subset_Icc_self Ioc_subset_Icc_self)

theorem base_int {u : ℝ} (hu : 0<u) : Integrable (sliceExpr u baseAngle) plane := by
  rw [base_expr,integrable_indicator_iff (measurableSet_Ioc.prod measurableSet_Ioc)]
  exact plain_int hu

theorem base_integral {u : ℝ} (hu : 0<u) :
    (∫ p, sliceExpr u baseAngle p ∂plane) = 4*(longS u:ℂ) := by
  have h : Integrable (plainExpr u) ((volume.restrict slab).prod (volume.restrict slab)) := by
    rw [Measure.prod_restrict]
    exact plain_int hu
  rw [base_expr,integral_indicator (measurableSet_Ioc.prod measurableSet_Ioc)]
  unfold plane
  rw [← Measure.prod_restrict,integral_prod _ h]
  have hb : (-1:ℝ) ≤ 1 := by norm_num
  have hr : (∫ s in slab, ∫ t in slab, plainExpr u (s,t)) =
      ∫ s in slab, (1/2:ℂ)*(Fs u s * innerVal u s) := by
    apply setIntegral_congr_fun measurableSet_Ioc
    intro s hs
    dsimp only [plainExpr]
    rw [integral_const_mul,integral_const_mul,
      ← intervalIntegral.integral_of_le hb,inner_eq hu (Ioc_subset_Icc_self hs)]
  rw [hr,integral_const_mul,← intervalIntegral.integral_of_le hb,outer_eq hu,endpoint_eq hu]
  ring

end
end Jellium.Insertion
#print axioms Jellium.Insertion.base_integral
