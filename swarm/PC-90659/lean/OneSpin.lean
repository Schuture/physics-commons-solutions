import MomentumLimit
/- At exactly one occupied species, a^3 = 2. Direct comparison of the
   unexpanded integrals in (S3), including the signed insertion (F). -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium.OneSpin
open Insertion RingSharp
noncomputable section
set_option maxHeartbeats 2000000

def ringRow1 (a rs x u : ℝ) :=
  8*x*normalizedRing (screeningParameter rs) (4*x^2)
       (a/2 * finiteMomentumResponse (x/a) (u/a))

def ring1 (a rs : ℝ) := (6/Real.pi^3) *
   ∫ x in Ioi (0:ℝ), ∫ u in Ioi (0:ℝ), ringRow1 a rs x u

def insRow1 (a rs q u : ℝ) :=
  kernel (screeningParameter rs) q
    (a/2 * finiteMomentumResponse (q/a/2) (u/a)) * (momentumP (q/a,u/a)/2)

def ins1 (a rs : ℝ) := (12*gmbAlpha*rs/Real.pi^4) *
   ∫ q in Ioi (0:ℝ), ∫ u in Ioi (0:ℝ), insRow1 a rs q u

lemma scale_int {a : ℝ} (ha : 0<a) (F : ℝ → ℝ) :
    (∫ x in Ioi (0:ℝ), F x) = a * ∫ x in Ioi (0:ℝ), F (a*x) := by
  simpa using (integral_comp_mul_left_Ioi' F 0 ha).symm

lemma scale_two {a : ℝ} (ha : 0<a) (F G : ℝ → ℝ → ℝ) (c : ℝ)
    (h : ∀ x, 0<x → ∀ u, 0<u → F (a*x) (a*u)=c*G x u) :
    (∫ x in Ioi (0:ℝ), ∫ u in Ioi (0:ℝ), F x u) =
      a^2*c*(∫ x in Ioi (0:ℝ), ∫ u in Ioi (0:ℝ), G x u) := by
  rw [scale_int ha]
  have hi (x : ℝ) (hx : x ∈ Ioi 0) :
      (∫ u in Ioi (0:ℝ), F (a*x) u) = a*c*(∫ u in Ioi (0:ℝ),G x u) := by
    rw [scale_int ha (F (a*x)),setIntegral_congr_fun measurableSet_Ioi
      (fun u hu => h x hx u hu),integral_const_mul,mul_assoc]
  rw [setIntegral_congr_fun measurableSet_Ioi hi,integral_const_mul]
  ring

lemma k_scale (a rs : ℝ) :
    screeningParameter (rs/(2*a)) = screeningParameter rs/(2*a) := by
  unfold screeningParameter
  ring

lemma scale_ring_row {a rs x : ℝ} (ha : 0<a) (hr : 0<rs) (hx : 0<x) (u : ℝ) :
    ringRow1 a rs (a*x) (a*u) =
      (a/4)*(8*x*normalizedRing (screeningParameter (rs/(2*a))) (4*x^2)
         (finiteMomentumResponse x u)) := by
  have hk := screeningParameter_pos hr
  unfold ringRow1 normalizedRing ringRadialIntegrand
  rw [mul_div_cancel_left₀ _ ha.ne',mul_div_cancel_left₀ _ ha.ne',k_scale]
  have he (k v : ℝ) :
     k*(a/2*v)/(4*(a*x)^2)=k/(2*a)*v/(4*x^2) := by
    field_simp
    <;> ring
  rw [he]
  field_simp
  <;> ring

theorem ring_scale {a rs : ℝ} (ha : 0<a) (hc : a^3=2) (hr : 0<rs) :
    ring1 a rs = continuumRingEnergy (rs/(2*a))/2 := by
  let G := fun x u => 8*x*normalizedRing (screeningParameter (rs/(2*a))) (4*x^2)
         (finiteMomentumResponse x u)
  have h := scale_two ha (ringRow1 a rs) G (a/4)
     (fun x hx u _ => scale_ring_row ha hr hx u)
  unfold ring1
  rw [h,show a^2*(a/4)=1/2 by nlinarith only [hc]]
  unfold G continuumRingEnergy
  ring

lemma scale_ins_row {a rs q : ℝ} (ha : 0<a) (hr : 0<rs) (hq : 0<q) (u : ℝ) :
    insRow1 a rs (a*q) (a*u) = (1/4)*full momentumP (screeningParameter (rs/(2*a))) (q,u) := by
  have hk := screeningParameter_pos hr
  have hL := finiteMomentumResponse_nonneg (half_pos hq) u
  unfold insRow1 full kernel
  dsimp only
  rw [mul_div_cancel_left₀ _ ha.ne', mul_div_cancel_left₀ _ ha.ne',k_scale]
  have h1 : 0 < (a*q)^2 + screeningParameter rs*(a/2*finiteMomentumResponse (q/2) u) :=
    by positivity
  have h2 : 0 < q^2 + screeningParameter rs/(2*a)*finiteMomentumResponse (q/2) u :=
    by positivity
  field_simp
  <;> ring

theorem ins_scale {a rs : ℝ} (ha : 0<a) (hc : a^3=2) (hr : 0<rs) :
    ins1 a rs = insertion momentumP (rs/(2*a)) := by
  let G := fun q u => full momentumP (screeningParameter (rs/(2*a))) (q,u)
  have h := scale_two ha (insRow1 a rs) G (1/4)
     (fun q hq u _ => scale_ins_row ha hr hq u)
  have hi := full_int momentum_profile
    (screeningParameter_pos (show 0 < rs/(2*a) by positivity))
  unfold ins1 insertion
  rw [h,integral_prod _ hi, show a^2*(1/4)=1/(2*a) by field_simp; nlinarith only [hc]]
  unfold G ray
  ring


def combined (a rs : ℝ) := ring1 a rs + gmbSecondOrderExchange + ins1 a rs

def offset (a : ℝ) :=
  (gmbLongWavelength+gmbDirectCorrection-logCoefficient*Real.log (2*a))/2
    + gmbSecondOrderExchange

def coeff (a : ℝ) :=
  gmbAlpha/(8*a*Real.pi^3)*(13*Real.pi^2/12-12*Real.log 2-1/2)
def enhanced (a : ℝ) :=
  gmbAlpha/(8*a*Real.pi^3)*(13*Real.pi^2/12-12*Real.log 2+1/2)

lemma coeff_eq {a : ℝ} (ha : 0<a) :
    coeff a = (gmbDirectLambda/2+gmbInsertionLambda)/(2*a) := by
  unfold coeff gmbDirectLambda gmbInsertionLambda
  field_simp [Real.pi_ne_zero]
  <;> ring

theorem gap {a : ℝ} (ha : 0<a) :
    enhanced a - coeff a = gmbAlpha/(8*a*Real.pi^3) ∧ coeff a < enhanced a := by
  have h : enhanced a - coeff a = gmbAlpha/(8*a*Real.pi^3) := by
    unfold enhanced coeff
    ring
  refine ⟨h,sub_pos.mp ?_⟩
  rw [h]
  unfold gmbAlpha
  positivity

theorem endpoint_bound {a : ℝ} (ha : 0<a) (hc : a^3=2) :
    ∃ K δ : ℝ, 0<K ∧ 0<δ ∧ ∀ rs, 0<rs → rs<δ →
      |combined a rs-logCoefficient/2*Real.log rs-offset a-coeff a*rs*Real.log rs| ≤ K*rs := by
  let b := 4*gmbAlpha/Real.pi
  have hb : 0<b := by unfold b gmbAlpha; positivity
  let k := (rsCost/2 + insCost momentumP)/(2*a) + |coeff a*Real.log (2*a)|
  refine ⟨|k|+1, (1/4)*(2*a)/b, by positivity,by positivity,?_⟩
  intro rs hr h
  have hq : 0 < rs/(2*a) := by positivity
  have ht : screeningParameter (rs/(2*a)) ≤ 1/4 := by
    change b*(rs/(2*a)) ≤ 1/4
    rw [←mul_div_assoc,div_le_iff₀ (by positivity),mul_comm b]
    exact ((lt_div_iff₀ hb).mp h).le
  have h1 := direct_estimate hq ht
  have h2 := insertion_estimate momentum_profile hq (ht.trans (by norm_num))
  have he : combined a rs-logCoefficient/2*Real.log rs-offset a-coeff a*rs*Real.log rs =
     (continuumRingEnergy (rs/(2*a))-logCoefficient*Real.log (rs/(2*a))-
       (gmbLongWavelength+gmbDirectCorrection)-gmbDirectLambda*(rs/(2*a))*Real.log (rs/(2*a)))/2
       + (insertion momentumP (rs/(2*a))-gmbInsertionLambda*(rs/(2*a))*Real.log (rs/(2*a)))
       + -(coeff a*Real.log (2*a))*rs := by
    rw [combined,ring_scale ha hc hr,ins_scale ha hc hr,offset,Real.log_div hr.ne' (by positivity),
      coeff_eq ha]
    ring
  rw [he]
  refine le_trans ?_ (mul_le_mul_of_nonneg_right (show k≤|k|+1 by
    linarith only [le_abs_self k]) hr.le)
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul (-(coeff _*_)),abs_neg,abs_of_pos hr]
  refine (add_le_add ((abs_add_le _ _).trans
     (add_le_add (show |(_ : ℝ)/2| ≤ rsCost*(rs/(2*a))/2 by
        rw [abs_div,abs_of_pos (by norm_num : (0:ℝ)<2)]
        exact div_le_div_of_nonneg_right h1 (by norm_num)) h2)) le_rfl).trans_eq ?_
  unfold k
  ring

theorem endpoint_limit {a : ℝ} (ha : 0<a) (hc : a^3=2) :
    Tendsto (fun rs => (combined a rs-logCoefficient/2*Real.log rs-offset a) /
      (rs*Real.log rs)) (𝓝[>] (0:ℝ)) (𝓝 (coeff a)) := by
  obtain ⟨K,δ,_,hδ,h⟩ := endpoint_bound ha hc
  exact quotient_limit hδ h

def directRemainder (a rs : ℝ) :=
  ring1 a rs-logCoefficient/2*Real.log rs-(offset a-gmbSecondOrderExchange)

def exactDirect (a : ℝ) := gmbDirectLambda/(4*a)
def enhancedDirect (a : ℝ) := gmbAlpha*(Real.pi^2+6)/(96*a*Real.pi^3)

theorem direct_limit {a : ℝ} (ha : 0<a) (hc : a^3=2) :
    Tendsto (fun rs => directRemainder a rs/(rs*Real.log rs)) (𝓝[>] (0:ℝ))
      (𝓝 (exactDirect a)) := by
  let b := 4*gmbAlpha/Real.pi
  have hb : 0<b := by unfold b gmbAlpha; positivity
  refine quotient_limit (F:=directRemainder a) (K:=rsCost/(4*a) +
    |exactDirect a*Real.log (2*a)|) (r₀:=(1/4)*(2*a)/b) (by positivity) ?_
  intro rs hr h
  have hq : 0 < rs/(2*a) := by positivity
  have ht : screeningParameter (rs/(2*a)) ≤ 1/4 := by
    change b*(rs/(2*a)) ≤ 1/4
    rw [←mul_div_assoc,div_le_iff₀ (by positivity),mul_comm b]
    exact ((lt_div_iff₀ hb).mp h).le
  have he : directRemainder a rs-exactDirect a*rs*Real.log rs =
     (continuumRingEnergy (rs/(2*a))-logCoefficient*Real.log (rs/(2*a))-
       (gmbLongWavelength+gmbDirectCorrection)-gmbDirectLambda*(rs/(2*a))*Real.log (rs/(2*a)))/2
       + -(exactDirect a*Real.log (2*a))*rs := by
    rw [directRemainder,ring_scale ha hc hr,offset,Real.log_div hr.ne' (by positivity),exactDirect]
    ring
  rw [he]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul (-(exactDirect _*_)),abs_neg,abs_of_pos hr,abs_div,
    abs_of_pos (by norm_num : (0:ℝ)<2)]
  refine (add_le_add (div_le_div_of_nonneg_right (direct_estimate hq ht)
     (by norm_num : (0:ℝ)≤2)) le_rfl).trans_eq ?_
  ring

theorem direct_exclusion {a : ℝ} (ha : 0<a) (hc : a^3=2) :
    ¬ Tendsto (fun rs => directRemainder a rs/(rs*Real.log rs)) (𝓝[>] (0:ℝ))
      (𝓝 (enhancedDirect a)) := by
  intro h
  have he := tendsto_nhds_unique (direct_limit ha hc) h
  have hd : enhancedDirect a - exactDirect a = gmbAlpha/(8*a*Real.pi^3) := by
    unfold enhancedDirect exactDirect gmbDirectLambda
    field_simp [Real.pi_ne_zero]
    <;> ring
  rw [he,sub_self] at hd
  exact (ne_of_gt (show 0<gmbAlpha/(8*a*Real.pi^3) by unfold gmbAlpha; positivity)) hd.symm

theorem excludes_enhanced {a : ℝ} (ha : 0<a) (hc : a^3=2) :
    ¬ Tendsto (fun rs => (combined a rs-logCoefficient/2*Real.log rs-offset a) /
      (rs*Real.log rs)) (𝓝[>] (0:ℝ)) (𝓝 (enhanced a)) :=
  fun h => (gap ha).2.ne (tendsto_nhds_unique (endpoint_limit ha hc) h)

end
end Jellium.OneSpin
#print axioms Jellium.OneSpin.ring_scale
#print axioms Jellium.OneSpin.ins_scale
#print axioms Jellium.OneSpin.direct_limit
#print axioms Jellium.OneSpin.direct_exclusion
#print axioms Jellium.OneSpin.endpoint_bound
#print axioms Jellium.OneSpin.endpoint_limit
#print axioms Jellium.OneSpin.excludes_enhanced

