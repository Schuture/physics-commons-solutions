import RingEdge
import RingMoment
/- Uniform estimates after subtracting the finite-momentum constant. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium.RingSharp
noncomputable section
set_option maxHeartbeats 1200000

def remFn (k x v : ℝ) := 8*x*normalizedRing k (4*x^2) v + v^2/x
def remDer (k x v : ℝ) := (k/(2*x^3))*(v^2/(1+k*v/(4*x^2)))
def remDiff (k x u : ℝ) := remFn k x (finiteMomentumResponse x u)-remFn k x (gmbRingKernel u)

theorem hasDeriv_rem {k x v : ℝ} (hk : 0<k) (hx : 0<x) (hv : 0≤v) :
    HasDerivAt (remFn k x) (remDer k x v) v := by
  have hd := ((hasDerivAt_id' v).const_mul k).div_const (4*x^2)
  have h := (((ringLoss_derivative (show 0≤k*v/(4*x^2) by positivity)).comp v hd).const_mul
    (-(4*x^2/k^2))).const_mul (8*x)
  have he : remFn k x = (fun a => 8*x*(-(4*x^2/k^2)*ringLoss (k*a/(4*x^2)))+a^2/x) := by
    funext a
    rw [remFn,normalizedRing_as_loss _ _ _ (by positivity)]
  rw [he]
  convert h.add ((hasDerivAt_pow 2 v).div_const x) using 1
  · rfl
  unfold remDer
  norm_num
  field_simp
  <;> ring

theorem rem_slope {k x v w : ℝ} (hk : 0<k) (hx : 0<x)
    (hv : 0≤v) (hw : 0≤w) (hv' : v≤2) (hw' : w≤2) :
    ∃ c : ℝ, 0≤c ∧ c≤2 ∧ |c-w|≤|v-w| ∧
      remFn k x v-remFn k x w = remDer k x c*(v-w) := by
  have hs (a b : ℝ) (ha : 0≤a) (hab : a<b) :
      ∃ c∈Ioo a b, remFn k x b-remFn k x a=remDer k x c*(b-a) := by
    have hc : ContinuousOn (remFn k x) (Icc a b) :=
      fun t ht => (hasDeriv_rem hk hx (ha.trans ht.1)).continuousAt.continuousWithinAt
    obtain ⟨c,hc',hd⟩ := exists_hasDerivAt_eq_slope (remFn k x) (remDer k x) hab hc
      (fun t ht => hasDeriv_rem hk hx (ha.trans ht.1.le))
    exact ⟨c,hc',((eq_div_iff (sub_ne_zero.mpr hab.ne')).mp hd).symm⟩
  rcases lt_trichotomy w v with hh|hh|hh
  · obtain ⟨c,⟨h₁,h₂⟩,hc⟩ := hs w v hw hh
    exact ⟨c,hw.trans h₁.le,h₂.le.trans hv',by
      rw [abs_of_pos (sub_pos.mpr h₁),abs_of_pos (sub_pos.mpr hh)]
      linarith,hc⟩
  · subst v
    exact ⟨w,hw,hw',le_rfl,by ring⟩
  · obtain ⟨c,⟨h₁,h₂⟩,hc⟩ := hs v w hv hh
    exact ⟨c,hv.trans h₁.le,h₂.le.trans hw',by
      rw [abs_of_neg (sub_neg.mpr h₂),abs_of_neg (sub_neg.mpr hh)]
      linarith,by linarith only [hc]⟩

theorem der_approx {k x v w : ℝ} (hk : 0<k) (hx : 0<x)
    (hv : 0≤v) (hw : 0≤w) (hv' : v≤2) (hw' : w≤2) :
    |remDer k x v - k/(2*x^3)*w^2| ≤ k/(2*x^3)*(2*k/x^2+4*|v-w|) := by
  let a := k*v/(4*x^2)
  have ha : 0≤a := by unfold a; positivity
  have hpos : 0<1+a := by positivity
  have h₁ : |v^2/(1+a)-v^2|≤2*k/x^2 := by
    rw [abs_sub_comm,show v^2-v^2/(1+a)=v^2*a/(1+a) by field_simp; ring,
      abs_of_nonneg (by positivity : 0≤v^2*a/(1+a))]
    refine (div_le_self (by positivity) (le_add_of_nonneg_right ha)).trans ?_
    have hp := pow_le_pow_left₀ hv hv' 3
    unfold a
    field_simp
    nlinarith only [hp]
  have h₂ : |v^2-w^2|≤4*|v-w| := by
    rw [sq_sub_sq,abs_mul,abs_of_nonneg (add_nonneg hv hw)]
    exact mul_le_mul_of_nonneg_right (by linarith) (abs_nonneg _)
  rw [remDer,← mul_sub,abs_mul,abs_of_pos (show 0<k/(2*x^3) by positivity)]
  exact mul_le_mul_of_nonneg_left ((abs_sub_le _ (v^2) _).trans (add_le_add h₁ h₂)) (by positivity)

theorem near_point {k x u : ℝ} (hk : 0<k) (hx : 0<x) (hb : x≤1/2) (hu : 0<u) :
    |remDiff k x u| ≤ 800*x*(1+u^2)⁻¹ := by
  let R := finiteMomentumResponse x u
  let f := gmbRingKernel u
  have he : remDiff k x u=ringDifference k x u+(R^2-f^2)/x := by
    unfold remDiff remFn ringDifference R f cutoffResponse
    rw [if_pos hb]
    ring
  have h := ringDifference_bound hk hx hu
  rw [cutoffResponse,if_pos hb] at h
  have H : |R^2-f^2|/x ≤ 400*x*(1+u^2)⁻¹ := by
    rw [sq_sub_sq,abs_mul,abs_of_nonneg (add_nonneg (finiteMomentumResponse_nonneg hx u)
      (gmbRingKernel_pos hu).le)]
    apply (div_le_iff₀ hx).mpr
    have h' : R+f≤4 := by unfold R f; linarith [finiteMomentumResponse_le_two hx u,gmbRingKernel_le_one hu]
    exact (mul_le_mul h' (response_diff hx hb hu) (abs_nonneg _) (by norm_num : (0:ℝ)≤4)).trans_eq (by ring)
  rw [he]
  apply (abs_add_le _ _).trans
  rw [abs_div,abs_of_pos hx]
  exact (add_le_add (h.trans H) H).trans_eq (by ring)


theorem mid_point {k x u : ℝ} (hk : 0<k) (hx : 0<x) (hb : x≤1/2) (hu : 0<u) :
    |remDiff k x u + (k/6)*x⁻¹*momentFn u| ≤
       (30000*k+100*k^2*(x^3)⁻¹)*(1+u^2)⁻¹ := by
  let R := finiteMomentumResponse x u
  let f := gmbRingKernel u
  let z := (1+u^2)⁻¹
  have hz : 0≤z := by unfold z; positivity
  have hz₁ : z≤1 := inv_le_one_of_one_le₀ (le_add_of_nonneg_right (sq_nonneg _))
  have hR : 0≤R := finiteMomentumResponse_nonneg hx u
  have hf : 0≤f := (gmbRingKernel_pos hu).le
  have hf₁ : f≤1 := gmbRingKernel_le_one hu
  have hf₂ : f≤2 := by linarith
  have hf₃ : f^2≤1 := pow_le_one₀ hf hf₁
  obtain ⟨c,hc,hc₂,hd,he⟩ := rem_slope hk hx hR hf (finiteMomentumResponse_le_two hx u) hf₂
  have h₁ := response_diff hx hb hu
  have h₂ : |c-f|≤100*x^2 := hd.trans (h₁.trans (mul_le_of_le_one_right (by positivity) hz₁))
  let D := k/(2*x^3)
  have hD : 0<D := by unfold D; positivity
  have hd₁ : |remDer k x c-D*f^2| ≤ D*(2*k/x^2+400*x^2) :=
    (der_approx hk hx hc hf hc₂ hf₂).trans (mul_le_mul_of_nonneg_left
      (add_le_add_right (show 4*|c-f|≤400*x^2 by linarith only [h₂]) _) hD.le)
  have h₃ : |(remDer k x c-D*f^2)*(R-f)| ≤
      (20000*k+100*k^2*(x^3)⁻¹)*z := by
    rw [abs_mul]
    have h₄ := mul_le_mul hd₁ h₁ (abs_nonneg _) (by positivity)
    apply h₄.trans
    have hx₁ : x≤1 := by linarith
    calc
      _ = (20000*k*x+100*k^2*(x^3)⁻¹)*z := by
        unfold D z; field_simp; ring
      _ ≤ _ := mul_le_mul_of_nonneg_right
        (add_le_add_left (mul_le_of_le_one_right (by positivity) hx₁) _) hz
  have h₄ : |(D*f^2)*(R-f + x^2/(3*(1+u^2)^2))| ≤ (48*k)*z := by
    rw [abs_mul,abs_of_nonneg (by positivity : 0≤D*f^2)]
    apply (mul_le_mul (mul_le_of_le_one_right hD.le hf₃) (response_approx hx hb hu)
      (abs_nonneg _) hD.le).trans_eq
    unfold D z; field_simp <;> ring
  have hid : remDiff k x u + (k/6)*x⁻¹*momentFn u =
      (remDer k x c-D*f^2)*(R-f)+(D*f^2)*(R-f + x^2/(3*(1+u^2)^2)) := by
    change remFn k x R-remFn k x f+(k/6)*x⁻¹*(f^2/(1+u^2)^2) = _
    rw [he]
    unfold D; field_simp; ring
  rw [hid]
  apply (abs_add_le _ _).trans
  apply (add_le_add h₃ h₄).trans
  change _ ≤ _*z
  linarith only [mul_nonneg hk.le hz]

theorem remDiff_integral {k x : ℝ} (hk : 0<k) (hx : 0<x) (hb : x≤1/2) :
    RingBound.error k x = ∫ u in Ioi (0:ℝ), remDiff k x u := by
  have he (u : ℝ) : remDiff k x u = ringDifference k x u+
      ((finiteMomentumResponse x u)^2-(gmbRingKernel u)^2)/x := by
    unfold remDiff remFn ringDifference cutoffResponse
    rw [if_pos hb]
    ring
  simp_rw [he]
  have hq : IntegrableOn (fun u => ((finiteMomentumResponse x u)^2-(gmbRingKernel u)^2)/x) (Ioi 0) :=
    ((finiteMomentumResponse_sq_integrable hx).sub gmbRingKernel_sq_integrable).div_const x
  rw [integral_add (ringDifference_row_integrable hk hx) hq,
    integral_div,integral_sub (finiteMomentumResponse_sq_integrable hx) gmbRingKernel_sq_integrable,
    finiteMomentumResponse_square_moment hx,gmbRingKernel_square_moment]
  rw [RingBound.error,RingBound.target,radialDirectCorrection,if_pos hb,RingBound.row]
  ring

theorem near_row {k x : ℝ} (hk : 0<k) (hx : 0<x) (hb : x≤1/2) :
    |RingBound.error k x| ≤ (400*Real.pi)*x := by
  rw [remDiff_integral hk hx hb,← Real.norm_eq_abs]
  have h := norm_integral_le_of_norm_le (f := remDiff k x)
    (integrable_inv_one_add_sq.integrableOn.const_mul (800*x))
    (ae_restrict_of_forall_mem measurableSet_Ioi fun u hu => near_point hk hx hb hu)
  rw [integral_const_mul,integral_Ioi_inv_one_add_sq,Real.arctan_zero] at h
  exact h.trans_eq (by ring)

theorem mid_row {k x : ℝ} (hk : 0<k) (hx : 0<x) (hb : x≤1/2) :
    |RingBound.error k x + (k/6*moment)*x⁻¹| ≤
        (15000*Real.pi*k)+(50*Real.pi*k^2)*(x^3)⁻¹ := by
  have hi : IntegrableOn (remDiff k x) (Ioi (0:ℝ)) := by
    refine (integrable_inv_one_add_sq.integrableOn.const_mul (800*x)).mono' ?_
      (ae_restrict_of_forall_mem measurableSet_Ioi fun u hu => near_point hk hx hb hu)
    have hm : Measurable (finiteMomentumResponse x) :=
      finiteMomentumResponse_measurable.comp (measurable_const.prodMk measurable_id)
    have hm' := gmbRingKernel_measurable
    exact (show Measurable (remDiff k x) by
      unfold remDiff remFn normalizedRing ringRadialIntegrand; fun_prop).aestronglyMeasurable
  rw [remDiff_integral hk hx hb,show k/6*moment*x⁻¹=(k/6*x⁻¹)*moment by ring,
    ← moment_eq,← integral_const_mul,← integral_add hi (moment_int.const_mul (k/6*x⁻¹)),
    ← Real.norm_eq_abs]
  have h := norm_integral_le_of_norm_le (f := fun u => remDiff k x u+k/6*x⁻¹*momentFn u)
    (integrable_inv_one_add_sq.integrableOn.const_mul (30000*k+100*k^2*(x^3)⁻¹))
    (ae_restrict_of_forall_mem measurableSet_Ioi fun u hu => mid_point hk hx hb hu)
  rw [integral_const_mul,integral_Ioi_inv_one_add_sq,Real.arctan_zero] at h
  exact h.trans_eq (by ring)

end
end Jellium.RingSharp

