import OneSpin
/- The other limit in (S6), with both Fermi radii strictly positive all along the
   sequence. The formulas here are the radius-wise change of variables in (S1). -/
open MeasureTheory Filter Set
open scoped Topology
namespace Jellium.OneSpin
open Insertion RingSharp
noncomputable section
set_option maxHeartbeats 2200000

def angular (a b t : ℝ) :=
  (a*gmbRingKernel t + b*gmbRingKernel (a*t/b))/2

def dPart (a b : ℝ) :=
  ∫ t in Ioi (0:ℝ), angular a b t ^ 2 / (1+t^2)^2

def iPart (a b : ℝ) :=
  ∫ t in Ioi (0:ℝ), angular a b t * longS t

def twoCoeff (a b : ℝ) :=
  gmbAlpha/Real.pi^4 * (dPart a b + dPart b a) -
    (3*gmbAlpha/Real.pi^4)*(a*iPart a b+b*iPart b a)

lemma angular_bound {a b t : ℝ} (ha : 0<a) (ha' : a≤2) (hb : 0<b) (hb' : b≤2) (ht : 0<t) :
    |angular a b t| ≤ 2 := by
  have hv : 0 < a*t/b := by positivity
  have hft := gmbRingKernel_pos ht
  have hfv := gmbRingKernel_pos hv
  unfold angular
  rw [abs_of_pos (by positivity)]
  linarith [mul_le_mul_of_nonneg_left (gmbRingKernel_le_one ht) ha.le,
    mul_le_mul_of_nonneg_left (gmbRingKernel_le_one hv) hb.le]

def tiny (t : ℝ) := 1/(1+t^2)^2

lemma tiny_int : IntegrableOn tiny (Ioi 0) := by
  refine integrable_inv_one_add_sq.integrableOn.mono'
    (show Measurable tiny by unfold tiny; fun_prop).aestronglyMeasurable ?_
  filter_upwards with t
  unfold tiny
  rw [Real.norm_eq_abs,abs_of_nonneg (by positivity),← one_div]
  exact one_div_le_one_div_of_le (by positivity) (by nlinarith [sq_nonneg (t^2)])

lemma tiny_eq : (∫ t in Ioi (0:ℝ), tiny t) = Real.pi/4 := by
  let f (t : ℝ) := (Real.arctan t + frac t)/2
  have hf : Continuous f := by unfold f frac; fun_prop (disch := intros; positivity)
  have hd (t : ℝ) (_ : t ∈ Ioi 0) : HasDerivAt f (tiny t) t := by
    have hr := (hasDerivAt_id' t).div (((hasDerivAt_id' t).fun_pow 2).const_add 1) (by positivity)
    convert ((Real.hasDerivAt_arctan t).add hr).div_const 2 using 1
    · rfl
    unfold tiny
    norm_num
    field_simp
    ring
  have hl : Tendsto f atTop (𝓝 (Real.pi/4)) := by
    have hr := Real.tendsto_arctan_atTop.mono_right nhdsWithin_le_nhds
    convert (hr.add frac_zero).div_const 2 using 2
    <;> ring
  rw [integral_Ioi_of_hasDerivAt_of_tendsto hf.continuousAt.continuousWithinAt hd tiny_int hl]
  simp [f,frac]

variable {a b : ℕ → ℝ} {c : ℝ}

lemma angular_major (ha : ∀ i,0<a i) (hb : ∀ i,0<b i)
    (hal : Tendsto a atTop (𝓝 c)) (hbl : Tendsto b atTop (𝓝 0)) {t : ℝ} (ht : 0<t) :
    Tendsto (fun i => angular (a i) (b i) t) atTop (𝓝 (c/2 * gmbRingKernel t)) := by
  have h : Tendsto (fun i => b i * gmbRingKernel (a i*t/b i)) atTop (𝓝 0) := by
    refine squeeze_zero' ?_ ?_ hbl
    · exact Eventually.of_forall fun i =>
        mul_nonneg (hb i).le (gmbRingKernel_pos (div_pos (mul_pos (ha i) ht) (hb i))).le
    exact Eventually.of_forall fun i => mul_le_of_le_one_right (hb i).le
      (gmbRingKernel_le_one (div_pos (mul_pos (ha i) ht) (hb i)))
  unfold angular
  convert ((hal.mul_const (gmbRingKernel t)).add h).div_const 2 using 2 <;> ring

lemma angular_minor (ha : ∀ i,0<a i) (hb : ∀ i,0<b i)
    (hal : Tendsto a atTop (𝓝 c)) (hbl : Tendsto b atTop (𝓝 0)) {t : ℝ} (ht : 0<t) :
    Tendsto (fun i => angular (b i) (a i) t) atTop (𝓝 (c/2)) := by
  have h : Tendsto (fun i => a i * ((b i*t/a i)*Real.arctan (1/(b i*t/a i)))) atTop (𝓝 0) := by
    have h0 : Tendsto (fun i => b i*t*(Real.pi/2)) atTop (𝓝 0) := by
      simpa using ((hbl.mul_const t).mul_const (Real.pi/2))
    refine squeeze_zero' ?_ ?_ h0
    · apply Eventually.of_forall
      intro i
      have hx : 0 < b i*t/a i := div_pos (mul_pos (hb i) ht) (ha i)
      exact mul_nonneg (ha i).le (mul_nonneg hx.le (Real.arctan_nonneg.mpr (by positivity)))
    apply Eventually.of_forall
    intro i
    rw [←mul_assoc, mul_div_cancel₀ _ (ha i).ne']
    exact mul_le_mul_of_nonneg_left (Real.arctan_lt_pi_div_two _).le (mul_pos (hb i) ht).le
  have he (i : ℕ) : angular (b i) (a i) t = (b i*gmbRingKernel t +
      (a i - a i * ((b i*t/a i)*Real.arctan (1/(b i*t/a i)))))/2 := by
    unfold angular gmbRingKernel; ring
  simp_rw [he]
  simpa using (((hbl.mul_const (gmbRingKernel t)).add (hal.sub h)).div_const 2)


lemma limD (ha : ∀ i,0<a i) (ha' : ∀ i,a i ≤ 2) (hb : ∀ i,0<b i) (hb' : ∀ i,b i ≤ 2)
    (F : ℝ → ℝ)
    (hl : ∀ t,0<t → Tendsto (fun i => angular (a i) (b i) t) atTop (𝓝 (F t))) :
    Tendsto (fun i => dPart (a i) (b i)) atTop
        (𝓝 (∫ t in Ioi (0:ℝ), F t ^ 2 / (1+t^2)^2)) := by
  unfold dPart
  refine tendsto_integral_filter_of_dominated_convergence (fun t => 4*tiny t)
    (Eventually.of_forall fun i => (show Measurable
        (fun t => angular (a i) (b i) t ^ 2 / (1+t^2)^2) by
          unfold angular gmbRingKernel; fun_prop).aestronglyMeasurable)
    (Eventually.of_forall fun i => ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => ?_)
    (tiny_int.const_mul _) ?_
  · rw [Real.norm_eq_abs,abs_of_nonneg (by positivity)]
    unfold tiny
    rw [←mul_div_assoc,mul_one]
    apply div_le_div_of_nonneg_right _ (by positivity)
    have h := angular_bound (ha i) (ha' i) (hb i) (hb' i) ht
    nlinarith [sq_abs (angular (a i) (b i) t),abs_nonneg (angular (a i) (b i) t)]
  · exact ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => ((hl t ht).pow 2).div_const _

lemma limI (ha : ∀ i,0<a i) (ha' : ∀ i,a i ≤ 2) (hb : ∀ i,0<b i) (hb' : ∀ i,b i ≤ 2)
    (F : ℝ → ℝ)
    (hl : ∀ t,0<t → Tendsto (fun i => angular (a i) (b i) t) atTop (𝓝 (F t))) :
    Tendsto (fun i => iPart (a i) (b i)) atTop (𝓝 (∫ t in Ioi (0:ℝ), F t * longS t)) := by
  unfold iPart
  refine tendsto_integral_filter_of_dominated_convergence (fun t => 2*|longS t|)
    (Eventually.of_forall fun i => (show Measurable
        (fun t => angular (a i) (b i) t * longS t) by
          unfold angular longS gmbRingKernel; fun_prop).aestronglyMeasurable)
    (Eventually.of_forall fun i => ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => ?_)
    (intS.abs.const_mul _) ?_
  · rw [Real.norm_eq_abs,abs_mul]
    exact mul_le_mul_of_nonneg_right (angular_bound (ha i) (ha' i) (hb i) (hb' i) ht) (abs_nonneg _)
  · exact ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => (hl t ht).mul_const _

lemma c_sq (hc : 0<c) (hc3 : c^3=2) : (c/2)^2 = 1/(2*c) := by
  field_simp
  nlinarith only [hc3]


theorem minority_limit (ha : ∀ i,0<a i) (ha' : ∀ i,a i ≤ 2) (hb : ∀ i,0<b i) (hb' : ∀ i,b i ≤ 2)
    (hal : Tendsto a atTop (𝓝 c)) (hbl : Tendsto b atTop (𝓝 0)) (hc : 0<c) (hc3 : c^3=2) :
    Tendsto (fun i => dPart (b i) (a i)) atTop (𝓝 (Real.pi/(8*c))) := by
  have hd := limD hb hb' ha ha' (fun _ => c/2) (fun _ ht => angular_minor ha hb hal hbl ht)
  have he (t : ℝ) : (c/2)^2 / (1+t^2)^2 = (c/2)^2 * tiny t := by unfold tiny; ring
  simp_rw [he] at hd
  rw [integral_const_mul,tiny_eq,c_sq hc hc3] at hd
  convert hd using 2
  <;> ring

theorem direct_jump (ha : ∀ i,0<a i) (ha' : ∀ i,a i ≤ 2) (hb : ∀ i,0<b i) (hb' : ∀ i,b i ≤ 2)
    (hal : Tendsto a atTop (𝓝 c)) (hbl : Tendsto b atTop (𝓝 0)) (hc : 0<c) (hc3 : c^3=2) :
    Tendsto (fun i => gmbAlpha/Real.pi^4 * (dPart (a i) (b i) + dPart (b i) (a i))) atTop
        (𝓝 (enhancedDirect c)) := by
  have hd := limD ha ha' hb hb' (fun t => c/2 * gmbRingKernel t)
     (fun _ ht => angular_major ha hb hal hbl ht)
  have he (t : ℝ) : (c/2*gmbRingKernel t)^2 / (1+t^2)^2 = (c/2)^2 * momentFn t := by
    unfold momentFn; ring
  simp_rw [he] at hd
  rw [integral_const_mul,moment_eq,c_sq hc hc3] at hd
  have hd' := minority_limit ha ha' hb hb' hal hbl hc hc3
  convert (hd.add hd').const_mul (gmbAlpha/Real.pi^4) using 2
  unfold enhancedDirect moment
  field_simp [Real.pi_ne_zero]
  <;> ring

theorem coefficient_jump (ha : ∀ i,0<a i) (ha' : ∀ i,a i ≤ 2) (hb : ∀ i,0<b i) (hb' : ∀ i,b i ≤ 2)
    (hal : Tendsto a atTop (𝓝 c)) (hbl : Tendsto b atTop (𝓝 0)) (hc : 0<c) (hc3 : c^3=2) :
    Tendsto (fun i => twoCoeff (a i) (b i)) atTop (𝓝 (enhanced c)) := by
  have hd := limD ha ha' hb hb' (fun t => c/2 * gmbRingKernel t)
     (fun _ ht => angular_major ha hb hal hbl ht)
  have he (t : ℝ) : (c/2*gmbRingKernel t)^2 / (1+t^2)^2 = (c/2)^2 * momentFn t := by
    unfold momentFn; ring
  simp_rw [he] at hd
  rw [integral_const_mul,moment_eq,c_sq hc hc3] at hd
  have hd' := minority_limit ha ha' hb hb' hal hbl hc hc3
  have hi := limI ha ha' hb hb' (fun t => c/2 * gmbRingKernel t)
     (fun _ ht => angular_major ha hb hal hbl ht)
  simp_rw [mul_assoc (c/2)] at hi
  rw [integral_const_mul,momentI_eq] at hi
  have hi' := limI hb hb' ha ha' (fun _ => c/2) (fun _ ht => angular_minor ha hb hal hbl ht)
  have hh := (hal.mul hi).add (hbl.mul hi')
  rw [zero_mul,add_zero,← mul_assoc,show c*(c/2) = 1/c by field_simp; nlinarith only [hc3]] at hh
  unfold twoCoeff
  convert (((hd.add hd').const_mul (gmbAlpha/Real.pi^4)).sub
     (hh.const_mul (3*gmbAlpha/Real.pi^4))) using 2
  unfold enhanced moment momentI
  field_simp [Real.pi_ne_zero]
  <;> ring

theorem differs (ha : ∀ i,0<a i) (ha' : ∀ i,a i ≤ 2) (hb : ∀ i,0<b i) (hb' : ∀ i,b i ≤ 2)
    (hal : Tendsto a atTop (𝓝 c)) (hbl : Tendsto b atTop (𝓝 0)) (hc : 0<c) (hc3 : c^3=2) :
    Tendsto (fun i => twoCoeff (a i) (b i) - coeff c) atTop (𝓝 (gmbAlpha/(8*c*Real.pi^3))) := by
  rw [← (gap hc).1]
  exact (coefficient_jump ha ha' hb hb' hal hbl hc hc3).sub_const _

theorem cube_root : 0 < (2:ℝ)^(1/3:ℝ) ∧ ((2:ℝ)^(1/3:ℝ))^3=2 := by
  refine ⟨by positivity,?_⟩
  simpa [one_div] using Real.rpow_inv_natCast_pow (x:=2) (n:=3) (by positivity) (by decide)

end
end Jellium.OneSpin
#print axioms Jellium.OneSpin.minority_limit
#print axioms Jellium.OneSpin.direct_jump
#print axioms Jellium.OneSpin.coefficient_jump
#print axioms Jellium.OneSpin.differs
#print axioms Jellium.OneSpin.cube_root

