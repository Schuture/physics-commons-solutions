import PowerStatement
import PhysicalRate
import RingBound
/- Last step of the power-rate theorem. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium
open Scaling Exchange RingBound
noncomputable section
set_option maxHeartbeats 1200000

def decay (a rs : ℝ) := factor a 0 (logDensity rs)

theorem decay_pos (a rs : ℝ) : 0<decay a rs := by
  simp only [decay,factor,zpow_zero,mul_one]; exact Real.exp_pos _

theorem decay_eq {rs : ℝ} (hrs : 0<rs) (a : ℝ) :
    decay a rs = gmbAlpha^a*rs^a := by
  rw [← Real.mul_rpow alpha_positive.le hrs.le, Real.rpow_def_of_pos (mul_pos alpha_positive hrs),
    decay,logDensity,inverseFermi_alpha,factor,zpow_zero,mul_one]
  congr 1; ring

theorem ring_at_scale {rs a : ℝ} (hrs : 0<rs) (ha : 0<a) (hu : a≤1)
    (he : screeningParameter rs=(4/Real.pi)*a^3) :
    |continuumRingEnergy rs-logCoefficient*Real.log rs-(gmbLongWavelength+gmbDirectCorrection)|≤
      (|(2/3)*(4/Real.pi)*logCoefficient|+
       (6/Real.pi^3)*(2*nearConst+(4/Real.pi)*farConst/12))*a := by
  let k := screeningParameter rs
  let T := -(Real.pi/2)*(∫ x in Ioi (0:ℝ),radialDirectCorrection x)
  have hc : (6/Real.pi^3)*T = gmbDirectCorrection := by
    rw [← Macke.direct_ring_constant]
    unfold T; field_simp [Real.pi_ne_zero] <;> ring
  have h₁ := longWavelength_ring_error hrs
  rw [he] at h₁
  have h₂ := difference_bound (screeningParameter_pos hrs) ha (by linarith)
  have h₃ : |longWavelengthRingEnergy rs-logCoefficient*Real.log rs-gmbLongWavelength|≤
      |(2/3)*(4/Real.pi)*logCoefficient| * a := by
    apply h₁.trans
    rw [show 2/3*(4/Real.pi*a^3)*logCoefficient=(2/3*(4/Real.pi)*logCoefficient)*a^3 by ring]
    exact mul_le_mul (le_abs_self _) (pow_le_of_le_one ha.le hu (by decide : 3≠0))
      (by positivity) (abs_nonneg _)
  have h₄ : |(6/Real.pi^3)*((∫ x in Ioi (0:ℝ),row k x)-T)|≤
      (6/Real.pi^3)*(2*nearConst+(4/Real.pi)*farConst/12)*a := by
    rw [abs_mul,abs_of_pos (show 0<6/Real.pi^3 by positivity)]
    apply (mul_le_mul_of_nonneg_left h₂ (by positivity : 0≤6/Real.pi^3)).trans_eq
    rw [he]; field_simp [ha.ne'] <;> ring
  rw [continuumRingEnergy_eq hrs,← hc,add_mul]
  apply le_trans _ (add_le_add h₃ h₄)
  convert (abs_add_le (longWavelengthRingEnergy rs-logCoefficient*Real.log rs-gmbLongWavelength)
    ((6/Real.pi^3)*((∫ x in Ioi (0:ℝ),row k x)-T))) using 1
  unfold directRingEnergy row k; congr 1; ring

theorem ring_power_rate :
    ∃ C : ℝ, 0<C ∧ ∀ᶠ rs in 𝓝[>] (0:ℝ),
      |continuumRingEnergy rs-logCoefficient*Real.log rs-(gmbLongWavelength+gmbDirectCorrection)| ≤
        C*decay (1/3) rs := by
  let C := |(2/3)*(4/Real.pi)*logCoefficient|+
       (6/Real.pi^3)*(2*nearConst+(4/Real.pi)*farConst/12)
  refine ⟨|C|+1,by positivity,?_⟩
  filter_upwards [self_mem_nhdsWithin (a := (0:ℝ)) (s := Ioi 0),
    density_infty.eventually (eventually_gt_atTop 0)] with rs hrs hz
  have h : 0<decay (1/3) rs := decay_pos _ _
  have hu : decay (1/3) rs≤1 := (factor_le hz (by norm_num : (0:ℝ)≤1/3)).trans_eq (factor_one _)
  have he : screeningParameter rs=(4/Real.pi)*(decay (1/3) rs)^3 := by
    rw [decay,factor_pow_zero,show (1/3:ℝ)*(3:ℕ)=1 by norm_num,screening_physical]
    have hh := inverse_at_radius (logDensity rs)
    rw [radius_inverse hrs] at hh
    rw [hh]; ring
  apply (ring_at_scale hrs h hu he).trans
  exact mul_le_mul_of_nonneg_right ((le_abs_self C).trans (le_add_of_nonneg_right zero_le_one)) h.le

def physicalRemainder (rs : ℝ) :=
  thermodynamicEnergy rs-homogeneousHF rs-logCoefficient*Real.log rs-gmbConstant

theorem two_rates :
    ∃ C : ℝ,0<C ∧ ∀ᶠ rs in 𝓝[>] (0:ℝ),
      -(C*factor (19/1000) 1 (logDensity rs)) ≤ physicalRemainder rs ∧
        physicalRemainder rs≤C*decay (1/6653) rs := by
  obtain ⟨L,hL,hl⟩ := Scaling.PowerLower.DensityGrid.physical_lower_rate
  obtain ⟨U,hU,hu⟩ := PowerUpper.Design.physical_upper_rate
  obtain ⟨R,hR,hr⟩ := ring_power_rate
  refine ⟨L+U+R,by positivity,?_⟩
  have h₁ := factor_dominance density_infty (a := 1/3) (i := 0) (b := 19/1000) (j := 1) (by norm_num)
  have h₂ := factor_dominance density_infty (a := 1/3) (i := 0) (b := 1/6653) (j := 0) (by norm_num)
  filter_upwards [hl,hu,hr,h₁,h₂] with rs H₁ H₂ H₃ h₁' h₂'
  rw [continuumExchange_value] at H₁ H₂
  change decay (1/3) rs ≤ factor (19/1000) 1 (logDensity rs) at h₁'
  change decay (1/3) rs ≤ decay (1/6653) rs at h₂'
  change _≤gmbSecondOrderExchange+U*decay (1/6653) rs at H₂
  obtain ⟨hm,hp⟩ := abs_le.mp H₃
  unfold physicalRemainder gmbConstant
  constructor
  · linarith only [H₁,hm,mul_le_mul_of_nonneg_left h₁' hR.le,
      mul_nonneg hU.le ((decay_pos _ _).le.trans h₁')]
  · linarith only [H₂,hp,mul_le_mul_of_nonneg_left h₂' hR.le,mul_nonneg hL.le (decay_pos (1/6653) rs).le]

theorem physical_power_remainder :
    ∃ K : ℝ,0<K ∧ ∀ᶠ rs in 𝓝[>] (0:ℝ),|physicalRemainder rs|≤K*rs^(1/6653:ℝ) := by
  obtain ⟨C,hC,h⟩ := two_rates
  refine ⟨C*gmbAlpha^(1/6653:ℝ),mul_pos hC (Real.rpow_pos_of_pos alpha_positive _),?_⟩
  have h₁ := factor_dominance density_infty (a := 19/1000) (i := 1) (b := 1/6653) (j := 0) (by norm_num)
  filter_upwards [h,h₁,self_mem_nhdsWithin (a := (0:ℝ)) (s := Ioi 0)] with rs hh hl hrs
  rw [mul_assoc,← decay_eq hrs,abs_le]
  exact ⟨(neg_le_neg (mul_le_mul_of_nonneg_left hl hC.le)).trans hh.1,hh.2⟩

end
end Jellium

theorem physical_jellium_gmb_power : Jellium.PhysicalGMBPower := by
  obtain ⟨K,hK,h⟩ := Jellium.physical_power_remainder
  obtain ⟨δ,hδ,hD⟩ := Metric.mem_nhdsWithin_iff.mp h
  refine ⟨Jellium.thermodynamicEnergy,Jellium.finite_thermodynamic_limit,K,δ,hK,hδ,?_⟩
  intro rs hrs hd
  exact hD (show rs∈Metric.ball (0:ℝ) δ∩Ioi 0 from
    ⟨by rwa [Metric.mem_ball,Real.dist_eq,sub_zero,abs_of_pos hrs],hrs⟩)

#print axioms physical_jellium_gmb_power
#print axioms Jellium.two_rates

