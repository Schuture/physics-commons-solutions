import Insertion
/- Formal reduction for the original Hamiltonian. The comparisons
   (U46) and (L13) and the Profile hypothesis are proved on paper.
   They are *hypotheses* here. The ring and insertion asymptotics from
   this point on are formal theorems. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium
open Insertion RingSharp
noncomputable section
set_option maxHeartbeats 2000000

def comparisonEnergy (P : ℝ×ℝ → ℝ) (rs : ℝ) :=
  continuumRingEnergy rs + gmbSecondOrderExchange + insertion P rs

def PhysicalComparison (P : ℝ×ℝ → ℝ) : Prop :=
  ∃ K r₀ : ℝ, 0<K ∧ 0<r₀ ∧ ∀ rs : ℝ, 0<rs → rs<r₀ →
   |thermodynamicEnergy rs-homogeneousHF rs-comparisonEnergy P rs| ≤ K*rs

theorem lambda_sum : gmbDirectLambda+gmbInsertionLambda=gmbLambda := by
  unfold gmbDirectLambda gmbInsertionLambda gmbLambda
  field_simp [Real.pi_ne_zero] <;> ring

theorem comparison_asymptotic {P : ℝ×ℝ → ℝ} (hp : Profile P) :
    ∃ K r₀ : ℝ, 0<K ∧ 0<r₀ ∧ ∀ rs : ℝ, 0<rs → rs<r₀ →
      |comparisonEnergy P rs-logCoefficient*Real.log rs-gmbConstant-gmbLambda*rs*Real.log rs| ≤ K*rs := by
  have hb : 0<4*gmbAlpha/Real.pi := by unfold gmbAlpha; positivity
  refine ⟨|rsCost|+|insCost P|+1,(1/4)/(4*gmbAlpha/Real.pi),by positivity,by positivity,?_⟩
  intro rs hr hr'
  have hu : screeningParameter rs≤1/4 := by
    unfold screeningParameter
    rw [mul_comm]
    exact ((lt_div_iff₀ hb).mp hr').le
  have h₁ := direct_estimate hr hu
  have h₂ := insertion_estimate hp hr (hu.trans (by norm_num))
  rw [comparisonEnergy,gmbConstant,← lambda_sum]
  apply le_trans _ (mul_le_mul_of_nonneg_right
    (show rsCost+insCost P≤|rsCost|+|insCost P|+1 by linarith only [le_abs_self rsCost,le_abs_self (insCost P)]) hr.le)
  rw [add_mul rsCost]
  apply le_trans _ (add_le_add h₁ h₂)
  convert abs_add_le
    (continuumRingEnergy rs-logCoefficient*Real.log rs-(gmbLongWavelength+gmbDirectCorrection)
      -gmbDirectLambda*rs*Real.log rs) (insertion P rs-gmbInsertionLambda*rs*Real.log rs) using 1
  congr 1; ring

theorem quotient_limit {F : ℝ → ℝ} {K r₀ c : ℝ} (hr₀ : 0<r₀)
    (h : ∀ r : ℝ, 0<r → r<r₀ → |F r-c*r*Real.log r| ≤ K*r) :
    Tendsto (fun r => F r/(r*Real.log r)) (𝓝[>] (0:ℝ)) (𝓝 c) := by
  have hl : Tendsto (fun r : ℝ => -Real.log r) (𝓝[>] 0) atTop :=
    tendsto_neg_atTop_iff.mpr Real.tendsto_log_nhdsGT_zero
  apply tendsto_iff_norm_sub_tendsto_zero.mpr
  refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ (hl.const_div_atTop K)
  filter_upwards [self_mem_nhdsWithin (a := (0:ℝ)) (s := Ioi 0),
    nhdsWithin_le_nhds (Iio_mem_nhds hr₀),hl.eventually (eventually_gt_atTop 0)] with r hr hu hn
  change 0<r at hr
  have hlog : Real.log r<0 := neg_pos.mp hn
  have ht : F r/(r*Real.log r)-c=(F r-c*r*Real.log r)/(r*Real.log r) := by
    field_simp [hr.ne',hlog.ne]
  rw [Real.norm_eq_abs,ht,abs_div,abs_mul,abs_of_pos hr,abs_of_neg hlog]
  exact (div_le_div_of_nonneg_right (h r hr hu)
    (by positivity : 0≤r * -Real.log r)).trans_eq (by field_simp [hr.ne',hlog.ne])

theorem sharp_of_comparison {P : ℝ×ℝ → ℝ} (hp : Profile P) (hc : PhysicalComparison P) :
    PhysicalGMBSharp := by
  obtain ⟨A,δ,hA,hδ,h₁⟩ := comparison_asymptotic hp
  obtain ⟨B,ε,hB,hε,h₂⟩ := hc
  let F := fun r => thermodynamicEnergy r-homogeneousHF r-logCoefficient*Real.log r-gmbConstant
  have h (r : ℝ) (hr : 0<r) (hu : r<min δ ε) :
      |F r-gmbLambda*r*Real.log r| ≤ (A+B)*r := by
    obtain ⟨ha,hb⟩ := lt_min_iff.mp hu
    have he : F r-gmbLambda*r*Real.log r =
        (comparisonEnergy P r-logCoefficient*Real.log r-gmbConstant-gmbLambda*r*Real.log r)
          +(thermodynamicEnergy r-homogeneousHF r-comparisonEnergy P r) := by unfold F; ring
    rw [he,add_mul A B]
    exact (abs_add_le _ _).trans (add_le_add (h₁ r hr ha) (h₂ r hr hb))
  have hm := lt_min hδ hε
  exact ⟨thermodynamicEnergy,finite_thermodynamic_limit,
    ⟨A+B,min δ ε,add_pos hA hB,hm,h⟩,quotient_limit hm h⟩

end
end Jellium

#print axioms Jellium.comparison_asymptotic
#print axioms Jellium.sharp_of_comparison

