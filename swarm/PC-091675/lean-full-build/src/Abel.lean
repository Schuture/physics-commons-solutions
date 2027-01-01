import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FunProp

/-!
Exact inversion of the summed drift integral, §3 of NOTES.md.
Real.sqrt is zero on the negative half-line and division by zero in ℝ
in Lean gives zero. The kernels are thus extended by zero at and outside
the indicated endpoints. The factor 1/f² is included in the signed weight.
-/

open Set Real Filter MeasureTheory
open scoped Real

namespace Abel

noncomputable section

def kernel (r v h : ℝ) : ℝ := (2*h-v) / (√(h-v)*√(r-h))

def primitive (r v h : ℝ) : ℝ :=
  r * arcsin ((2*h-v-r)/(r-v)) - 2 * √((h-v)*(r-h))

theorem deriv_primitive {r v h : ℝ} (t : h ∈ Ioo v r) :
    HasDerivAt (primitive r v) (kernel r v h) h := by
  obtain ⟨lo, hi⟩ := t
  have d : 0 < r-v := sub_pos.mpr (lt_trans lo hi)
  have a : 0 < h-v := sub_pos.mpr lo
  have b : 0 < r-h := sub_pos.mpr hi
  have w : 0 < (h-v)*(r-h) := mul_pos a b
  have sw : 0 < √((h-v)*(r-h)) := Real.sqrt_pos.mpr w
  have l : -1 < (2*h-v-r)/(r-v) := (lt_div_iff₀ d).mpr (by linarith)
  have u : (2*h-v-r)/(r-v) < 1 := (div_lt_iff₀ d).mpr (by linarith)
  have sq : √(1 - ((2*h-v-r)/(r-v))^2) = 2*√((h-v)*(r-h))/(r-v) := by
    have eq : 1 - ((2*h-v-r)/(r-v))^2 = (2*√((h-v)*(r-h))/(r-v))^2 := by
      rw [div_pow, div_pow, mul_pow, Real.sq_sqrt w.le]
      field_simp
      ring
    rw [eq, Real.sqrt_sq (by positivity)]
  have idd : HasDerivAt (fun x : ℝ => x) 1 h := hasDerivAt_id' h
  have da : HasDerivAt (fun x : ℝ => (2*x-v-r)/(r-v)) (2/(r-v)) h := by
    simpa only [mul_one] using
      ((((idd.const_mul 2).sub_const v).sub_const r).div_const (r-v))
  have dc := (Real.hasDerivAt_arcsin l.ne' u.ne).comp h da
  have ds := ((idd.sub_const v).mul (idd.const_sub r)).sqrt w.ne'
  unfold primitive kernel
  convert (dc.const_mul r).sub (ds.const_mul 2) using 1
  · rfl
  simp only [Pi.mul_apply]
  rw [sq, ← Real.sqrt_mul a.le]
  field_simp
  ring

theorem kernel_left {r v h : ℝ} (hx : h ≤ v) : kernel r v h = 0 := by
  simp [kernel, Real.sqrt_eq_zero_of_nonpos (sub_nonpos.mpr hx)]

theorem kernel_right {r v h : ℝ} (hx : r ≤ h) : kernel r v h = 0 := by
  simp [kernel, Real.sqrt_eq_zero_of_nonpos (sub_nonpos.mpr hx)]

theorem kernel_nonneg {v : ℝ} (hv : 0 < v) (r h : ℝ) : 0 ≤ kernel r v h := by
  rcases le_or_gt h v with hl | hl
  · rw [kernel_left hl]
  · exact div_nonneg (by linarith) (by positivity)

theorem mass {v : ℝ} (hv : 0 < v) (r : ℝ) :
    Integrable (kernel r v) ∧
    (∫ h, kernel r v h) = if v < r then π*r else 0 := by
  by_cases hvr : v < r
  · have d : 0 < r-v := sub_pos.mpr hvr
    have hc : Continuous (primitive r v) := by
      unfold primitive
      fun_prop
    have hi : IntegrableOn (kernel r v) (Ioc v r) :=
      intervalIntegral.integrableOn_deriv_of_nonneg hc.continuousOn
        (fun _ t => deriv_primitive t) (fun h _ => kernel_nonneg hv r h)
    have hz : ∀ h, h ∉ Ioc v r → kernel r v h = 0 := by
      intro h hnot
      by_cases hl : v < h
      · exact kernel_right (le_of_not_ge fun z => hnot ⟨hl,z⟩)
      · exact kernel_left (le_of_not_gt hl)
    refine ⟨hi.integrable_of_forall_notMem_eq_zero hz, ?_⟩
    rw [ite_eq_left hvr, ← setIntegral_eq_integral_of_forall_compl_eq_zero hz,
      ← intervalIntegral.integral_of_le hvr.le,
      intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hvr.le hc.continuousOn
        (fun _ t => deriv_primitive t)
        ((intervalIntegrable_iff_integrableOn_Ioc_of_le hvr.le).mpr hi)]
    have e₁ : (2*r-v-r)/(r-v) = 1 := (div_eq_one_iff_eq d.ne').mpr (by ring)
    have e₂ : (2*v-v-r)/(r-v) = -1 := (div_eq_iff d.ne').mpr (by ring)
    simp only [primitive,e₁,e₂,arcsin_one,arcsin_neg_one,sub_self,zero_mul,mul_zero,sqrt_zero]
    ring
  · have he : kernel r v = fun _ => 0 := by
      funext h
      rcases le_total h v with hs | hs
      · exact kernel_left hs
      · exact kernel_right ((le_of_not_gt hvr).trans hs)
    simp [he,hvr]
variable {Z : Type*} [MeasurableSpace Z] {μ : Measure Z}

/-- The one-energy kernel before integration against 1 / √(r-h). -/
def drift (v h : ℝ) : ℝ := (2*h-v) / √(h-v)

theorem combined_integrable (r : ℝ) (f w : Z → ℝ)
    (pos : ∀ z, 0 < f z) (fm : Measurable f) (wm : Measurable w)
    (wi : Integrable w μ) :
    Integrable (Function.uncurry (fun z h => w z * kernel r (f z) h))
      (μ.prod volume) := by
  have m : Measurable (Function.uncurry (fun z h => w z * kernel r (f z) h)) := by
    unfold Function.uncurry kernel
    fun_prop
  apply (integrable_prod_iff m.aestronglyMeasurable).mpr
  refine ⟨Eventually.of_forall (fun z => (mass (pos z) r).1.const_mul (w z)), ?_⟩
  change Integrable (fun z => ∫ h, ‖w z * kernel r (f z) h‖) μ
  have norm_formula : (fun z => ∫ h, ‖w z * kernel r (f z) h‖) =
      {z | f z < r}.indicator (fun z => ‖w z‖ * (π*r)) := by
    funext z
    simp only [norm_mul, Real.norm_eq_abs, abs_of_nonneg (kernel_nonneg (pos z) r _)]
    rw [integral_const_mul, (mass (pos z) r).2]
    by_cases hz : f z < r <;> simp [hz]
  rw [norm_formula]
  exact (wi.norm.mul_const _).indicator (measurableSet_lt fm measurable_const)

variable [SFinite μ]

/-- Equation (6) from the summed form of (4). The integration space can be
any fixed segment with restricted Lebesgue measure. For the application
w = (Yf)/f². The zero integral may fail on a null set of heights. -/
theorem invert {r : ℝ} (hr : 0 < r) (f w : Z → ℝ)
    (pos : ∀ z, 0 < f z) (fm : Measurable f) (wm : Measurable w)
    (wi : Integrable w μ)
    (summed : ∀ᵐ h : ℝ, 0 < h → h < r → (∫ z, w z * drift (f z) h ∂μ) = 0) :
    (∫ z in {z | f z < r}, w z ∂μ) = 0 := by
  have swap := integral_integral_swap (combined_integrable r f w pos fm wm wi)
  have at_h : ∀ᵐ h : ℝ, (∫ z, w z * kernel r (f z) h ∂μ) = 0 := by
    filter_upwards [summed] with h hs
    by_cases h0 : 0 < h
    · by_cases h1 : h < r
      · have eq : (fun z => w z * kernel r (f z) h) =
            fun z => (w z * drift (f z) h) / √(r-h) := by
          funext z
          unfold kernel drift
          rw [div_mul_eq_div_div, mul_div_assoc]
        rw [eq, integral_div, hs h0 h1, zero_div]
      · simp [kernel_right (le_of_not_gt h1)]
    · have hz (z : Z) : kernel r (f z) h = 0 :=
        kernel_left ((le_of_not_gt h0).trans (pos z).le)
      simp [hz]
  have at_z : (fun z => ∫ h, w z * kernel r (f z) h) =
      {z | f z < r}.indicator (fun z => w z * (π*r)) := by
    funext z
    rw [integral_const_mul, (mass (pos z) r).2]
    by_cases hz : f z < r <;> simp [hz]
  rw [integral_congr_ae at_h, integral_zero] at swap
  rw [at_z, integral_indicator (measurableSet_lt fm measurable_const), integral_mul_const] at swap
  exact (mul_eq_zero.mp swap).resolve_right (mul_pos Real.pi_pos hr).ne'

#print axioms Abel.invert
#check Abel.invert

end
end Abel
