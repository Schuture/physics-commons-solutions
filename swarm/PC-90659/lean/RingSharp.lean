import RingPoint
import SharpStatement
/- Radial integration and conversion to the Hartree coefficient. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium.RingSharp
open RingBound
noncomputable section
set_option maxHeartbeats 1800000

def cost := 7725*Real.pi+farConst/3+|moment/6*Real.log (1/2)|

theorem error_int {k : ℝ} (hk : 0<k) : IntegrableOn (error k) (Ioi 0) :=
  (row_int hk).sub target_int

theorem integrate_low {k a : ℝ} (hk : 0<k) (ha : 0<a) (h : a≤1/2) (hs : a^2=k) :
    |∫ x in Ioc (0:ℝ) a, error k x|≤200*Real.pi*k := by
  have hi : IntegrableOn (fun x : ℝ => x) (Ioc (0:ℝ) a) :=
    continuous_id.integrableOn_Icc.mono_set Ioc_subset_Icc_self
  have he := norm_integral_le_of_norm_le (f := error k) (hi.const_mul (400*Real.pi))
    (ae_restrict_of_forall_mem measurableSet_Ioc fun x hx => near_row hk hx.1 (hx.2.trans h))
  rw [integral_const_mul,← intervalIntegral.integral_of_le (f := fun x : ℝ => x) ha.le,integral_id,hs,Real.norm_eq_abs] at he
  exact he.trans_eq (by ring)

theorem integrate_mid {k a : ℝ} (hk : 0<k) (ha : 0<a) (h : a≤1/2) (hs : a^2=k) :
    |(∫ x in Ioc a (1/2), error k x) + (k/6*moment)*Real.log ((1/2)/a)| ≤
         7525*Real.pi*k := by
  have h₁ : IntegrableOn (fun x : ℝ => x⁻¹) (Ioc a (1/2)) :=
    ((continuousOn_id.inv₀ (fun t (ht : t ∈ Icc a (1/2)) => (ha.trans_le ht.1).ne')).integrableOn_Icc).mono_set
      Ioc_subset_Icc_self
  have h₂ := (inv_cube_tail ha).1.mono_set (show Ioc a (1/2) ⊆ Ioi a from Ioc_subset_Ioi_self)
  have h₃ : IntegrableOn (fun x : ℝ => 15000*Real.pi*k+(50*Real.pi*k^2)*(x^3)⁻¹) (Ioc a (1/2)) :=
    (integrable_const _).add (h₂.const_mul _)
  have hi := (error_int hk).mono_set
    (show Ioc a (1/2) ⊆ Ioi 0 from fun _ hx => ha.trans hx.1)
  have he := norm_integral_le_of_norm_le (f := fun x => error k x + (k/6*moment)*x⁻¹) h₃
    (ae_restrict_of_forall_mem measurableSet_Ioc fun x hx => mid_row hk (ha.trans hx.1) hx.2)
  rw [integral_add hi (h₁.const_mul _),integral_const_mul,← intervalIntegral.integral_of_le (f := fun x : ℝ => x⁻¹) h,
    integral_inv_of_pos ha (ha.trans_le h),Real.norm_eq_abs,integral_add (integrable_const _) (h₂.const_mul _),
    setIntegral_const,Real.volume_real_Ioc_of_le h,smul_eq_mul,integral_const_mul] at he
  apply he.trans
  have h₄ : (∫ x in Ioc a (1/2), (x^3)⁻¹) ≤ 1/(2*k) := by
    rw [← hs,← (inv_cube_tail ha).2]
    exact setIntegral_mono_set (inv_cube_tail ha).1
      (ae_restrict_of_forall_mem measurableSet_Ioi fun x hx => inv_nonneg.mpr (pow_nonneg (ha.trans hx).le _))
      (Eventually.of_forall fun _ hx => hx.1)
  calc
    _ ≤ (1/2)*(15000*Real.pi*k) + (50*Real.pi*k^2)*(1/(2*k)) :=
      add_le_add (mul_le_mul_of_nonneg_right (sub_le_self _ ha.le) (by positivity))
        (mul_le_mul_of_nonneg_left h₄ (by positivity))
    _ = _ := by field_simp <;> ring

theorem integrate_far {k : ℝ} (hk : 0<k) :
    |∫ x in Ioi (1/2:ℝ),error k x| ≤ farConst/3*k := by
  have h := norm_integral_le_of_norm_le (f := error k)
    ((inv_cube_tail (by norm_num : (0:ℝ)<1/2)).1.const_mul (k*farConst/6))
    (ae_restrict_of_forall_mem measurableSet_Ioi fun x hx => far hk
      ((by norm_num : (0:ℝ)<1/2).trans hx))
  rw [integral_const_mul,(inv_cube_tail (by norm_num : (0:ℝ)<1/2)).2,Real.norm_eq_abs] at h
  exact h.trans_eq (by ring)

theorem radial {k : ℝ} (hk : 0<k) (hu : k≤1/4) :
    |(∫ x in Ioi (0:ℝ),error k x) - (moment/12)*k*Real.log k| ≤ cost*k := by
  let a := Real.sqrt k
  have ha : 0<a := Real.sqrt_pos.mpr hk
  have hs : a^2=k := Real.sq_sqrt hk.le
  have h : a≤1/2 := by nlinarith
  have hl := integrate_low hk ha h hs
  have hm := integrate_mid hk ha h hs
  have hf := integrate_far hk
  have he : Real.log ((1/2)/a)=Real.log (1/2)-Real.log k/2 := by
    rw [Real.log_div (by norm_num) ha.ne',Real.log_sqrt hk.le]
  rw [he] at hm
  have hi := error_int hk
  have hi' := hi.mono_set (Ioi_subset_Ioi ha.le)
  rw [← Ioc_union_Ioi_eq_Ioi ha.le,setIntegral_union Ioc_disjoint_Ioi_same measurableSet_Ioi
    (hi.mono_set Ioc_subset_Ioi_self) hi',← Ioc_union_Ioi_eq_Ioi h,
    setIntegral_union Ioc_disjoint_Ioi_same measurableSet_Ioi (hi'.mono_set Ioc_subset_Ioi_self)
      (hi'.mono_set (Ioi_subset_Ioi h))]
  have h₀ : |moment/6*Real.log (1/2)*k|≤|moment/6*Real.log (1/2)| * k := by
    rw [abs_mul,abs_of_pos hk]
  unfold cost
  obtain ⟨hl₁,hl₂⟩ := abs_le.mp hl
  obtain ⟨hm₁,hm₂⟩ := abs_le.mp hm
  obtain ⟨hf₁,hf₂⟩ := abs_le.mp hf
  obtain ⟨h₁,h₂⟩ := abs_le.mp h₀
  exact abs_le.mpr ⟨by linarith only [hl₁,hm₁,hf₁,h₂],by linarith only [hl₂,hm₂,hf₂,h₁]⟩


theorem error_integral_identity {k : ℝ} (hk : 0<k) :
    (6/Real.pi^3)*(∫ x in Ioi (0:ℝ),error k x) =
      (6/Real.pi^3)*(∫ x in Ioi (0:ℝ),row k x) - gmbDirectCorrection := by
  have he : (6/Real.pi^3)*(∫ x in Ioi (0:ℝ),target x) = gmbDirectCorrection := by
    unfold target
    rw [integral_const_mul,← Macke.direct_ring_constant]
    field_simp [Real.pi_ne_zero] <;> ring
  unfold error
  rw [integral_sub (row_int hk) target_int,mul_sub,he]

def rsCost := ((2/3)*logCoefficient+(6/Real.pi^3)*cost)*(4*gmbAlpha/Real.pi)
    + |gmbDirectLambda*Real.log (4*gmbAlpha/Real.pi)|

/-- Full continuum ring expansion through its part of the next logarithm. -/
theorem direct_estimate {rs : ℝ} (hr : 0<rs) (hu : screeningParameter rs≤1/4) :
    |continuumRingEnergy rs-logCoefficient*Real.log rs-(gmbLongWavelength+gmbDirectCorrection)
      -gmbDirectLambda*rs*Real.log rs| ≤ rsCost*rs := by
  let k := screeningParameter rs
  let b := 4*gmbAlpha/Real.pi
  have hb : 0<b := by unfold b gmbAlpha; positivity
  have hk : 0<k := screeningParameter_pos hr
  have ht : Real.log k = Real.log b + Real.log rs := Real.log_mul hb.ne' hr.ne'
  have hlam : 6/Real.pi^3*(moment/12)*b = gmbDirectLambda := by
    unfold moment b gmbDirectLambda
    field_simp [Real.pi_ne_zero] <;> ring
  have e₁ := longWavelength_ring_error hr
  have e₂ : |(6/Real.pi^3)*((∫ x in Ioi (0:ℝ),error k x) - (moment/12)*k*Real.log k)| ≤
      (6/Real.pi^3)*(cost*k) := by
    rw [abs_mul,abs_of_pos (by positivity : 0<6/Real.pi^3)]
    exact mul_le_mul_of_nonneg_left (radial hk hu) (by positivity)
  have e₃ : |gmbDirectLambda*Real.log b*rs| ≤ |gmbDirectLambda*Real.log b| * rs := by
    rw [abs_mul,abs_of_pos hr]
  have he : continuumRingEnergy rs-logCoefficient*Real.log rs-(gmbLongWavelength+gmbDirectCorrection)
        -gmbDirectLambda*rs*Real.log rs =
      (longWavelengthRingEnergy rs-logCoefficient*Real.log rs-gmbLongWavelength)
       + (6/Real.pi^3)*((∫ x in Ioi (0:ℝ),error k x) - (moment/12)*k*Real.log k)
       + gmbDirectLambda*Real.log b*rs := by
    rw [continuumRingEnergy_eq hr,directRingEnergy,mul_sub (6/Real.pi^3),error_integral_identity hk,ht]
    change _ = _ + (_ - (6/Real.pi^3)*(moment/12*(b*rs)*(Real.log b+Real.log rs))) + _
    rw [← hlam]
    unfold row k
    ring
  rw [he]
  apply (abs_add_le _ _).trans
  apply (add_le_add ((abs_add_le _ _).trans (add_le_add e₁ e₂)) e₃).trans_eq
  unfold rsCost k screeningParameter b
  ring

theorem direct_ring_sharp :
    ∃ K r₀ : ℝ, 0<K ∧ 0<r₀ ∧ ∀ rs : ℝ, 0<rs → rs<r₀ →
      |continuumRingEnergy rs-logCoefficient*Real.log rs-(gmbLongWavelength+gmbDirectCorrection)
        -gmbDirectLambda*rs*Real.log rs| ≤ K*rs := by
  have hb : 0<4*gmbAlpha/Real.pi := by unfold gmbAlpha; positivity
  refine ⟨|rsCost|+1,(1/4)/(4*gmbAlpha/Real.pi),by positivity,by positivity,?_⟩
  intro rs hr hr'
  have hu : screeningParameter rs≤1/4 := by
    unfold screeningParameter
    rw [mul_comm]
    exact ((lt_div_iff₀ hb).mp hr').le
  exact (direct_estimate hr hu).trans (mul_le_mul_of_nonneg_right
    ((le_abs_self _).trans (le_add_of_nonneg_right zero_le_one)) hr.le)

end
end Jellium.RingSharp

#print axioms Jellium.RingSharp.direct_ring_sharp

