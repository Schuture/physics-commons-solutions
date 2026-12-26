import RingBound
/- Quantitative edge expansion of the finite-momentum response.
   Integrate the linear Taylor polynomial exactly on the two strips. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium.RingSharp
noncomputable section
set_option maxHeartbeats 1600000

def line (u t : ℝ) := 1/(1+u^2)+(t-1)*((u^2-1)/(1+u^2)^2)

theorem line_error {u t x : ℝ} (hu : 0<u) (hx : 0<x) (hx' : x≤1/2)
    (ht : t∈Ioc (1-x) (1+x)) :
    |t/(t^2+u^2)-line u t| ≤ (16*x^2)*(1+u^2)⁻¹ := by
  have ht1 : 1/2≤t := by linarith only [ht.1,hx']
  have ht2 : t≤3/2 := by linarith only [ht.2,hx']
  have hA : 0<t^2+u^2 := by positivity
  have hB : 0<1+u^2 := by positivity
  have he : t/(t^2+u^2)-line u t =
      (t-1)^2*(t-(t+2)*u^2)/((t^2+u^2)*(1+u^2)^2) := by
    unfold line
    field_simp [hA.ne',hB.ne']
    ring
  have h₁ : (t-1)^2 ≤ x^2 := by
    rw [← sq_abs (t-1)]
    exact pow_le_pow_left₀ (abs_nonneg _)
      (abs_le.mpr ⟨by linarith only [ht.1],by linarith only [ht.2]⟩) _
  have h₂ : |t-(t+2)*u^2| ≤ 4*(1+u^2) := by
    have hu₂ := sq_nonneg u
    have hl := mul_le_mul_of_nonneg_right ht1 hu₂
    have hr := mul_le_mul_of_nonneg_right ht2 hu₂
    exact abs_le.mpr ⟨by linarith,by linarith⟩
  rw [he,abs_div,abs_of_pos (mul_pos hA (pow_pos hB _)),abs_mul,abs_of_nonneg (sq_nonneg _)]
  apply (div_le_iff₀ (by positivity)).mpr
  refine (mul_le_mul h₁ h₂ (abs_nonneg _) (sq_nonneg x)).trans ?_
  have h₃ : 1 ≤ 4*(t^2+u^2) := by nlinarith [sq_nonneg (t-1/2),sq_nonneg u]
  apply (le_mul_of_one_le_right (by positivity : 0≤x^2*(4*(1+u^2))) h₃).trans_eq
  field_simp [hB.ne']
  <;> ring

def edge (x t : ℝ) := (Macke.edgePoly x).value t

def polyPrim (a b c d t : ℝ) := a*t + b*t^2/2 + c*t^3/3 + d*t^4/4

theorem polyInt (a b c d : ℝ) {l r : ℝ} (h : l≤r) :
    (∫ t in Ioc l r, a+b*t+c*t^2+d*t^3) = polyPrim a b c d r - polyPrim a b c d l := by
  have hd (t : ℝ) : HasDerivAt (polyPrim a b c d) (a+b*t+c*t^2+d*t^3) t := by
    have h₀ := hasDerivAt_id' t
    convert (((h₀.const_mul a).add (((h₀.fun_pow 2).const_mul b).div_const 2)).add
      (((h₀.fun_pow 3).const_mul c).div_const 3)).add
      (((h₀.fun_pow 4).const_mul d).div_const 4) using 1
    · rfl
    norm_num; ring
  rw [← intervalIntegral.integral_of_le h]
  exact intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => hd t)
    (Continuous.intervalIntegrable (by fun_prop) ..)

theorem strip_moments {x : ℝ} (hx : 0<x) (a b : ℝ) :
    (∫ t in Ioc (1-x) (1+x), edge x t*(a+b*t)) -
    (∫ t in Ioc (1-x) 1, t*(a+b*t)) = x^2*(b-(a+b))/6 := by
  have h₁ (t : ℝ) : edge x t*(a+b*t) =
      (1-x^2)/(4*x)*a+((1-x^2)/(4*x)*b+a/2)*t+
      (b/2-a/(4*x))*t^2+(-b/(4*x))*t^3 := by
    unfold edge Macke.edgePoly Macke.Quadratic.value
    dsimp only
    ring
  have h₂ (t : ℝ) : t*(a+b*t) = 0+a*t+b*t^2+0*t^3 := by ring
  simp_rw [h₁,h₂]
  rw [polyInt _ _ _ _ (by linarith),polyInt _ _ _ _ (by linarith)]
  unfold polyPrim
  field_simp [hx.ne']
  <;> ring

theorem strip_line {x : ℝ} (hx : 0<x) (u : ℝ) :
    (∫ t in Ioc (1-x) (1+x), edge x t*line u t) -
    (∫ t in Ioc (1-x) 1, t*line u t) = -x^2/(3*(1+u^2)^2) := by
  have h (t : ℝ) : line u t =
    (1/(1+u^2)-(u^2-1)/(1+u^2)^2)+((u^2-1)/(1+u^2)^2)*t := by unfold line; ring
  simp_rw [h]
  rw [strip_moments hx]
  field_simp
  <;> ring


theorem strip_estimate {u x r : ℝ} (hu : 0<u) (hx : 0<x) (hx' : x≤1/2)
    (hl : 1-x≤r) (hr : r≤1+x) {F w : ℝ → ℝ}
    (hf : IntegrableOn F (Ioc (1-x) r)) (hw : Continuous w)
    (he : ∀ t∈Ioc (1-x) r, F t=w t*(t/(t^2+u^2)) ∧ |w t|≤2) :
    |(∫ t in Ioc (1-x) r, F t) - (∫ t in Ioc (1-x) r, w t*line u t)| ≤
       32*x^2*(1+u^2)⁻¹*(r-(1-x)) := by
  have hi : IntegrableOn (fun t => w t * line u t) (Ioc (1-x) r) :=
    (show Continuous (fun t => w t * line u t) by unfold line; fun_prop).integrableOn_Icc.mono_set Ioc_subset_Icc_self
  rw [← integral_sub hf hi,← Real.norm_eq_abs]
  have h := norm_integral_le_of_norm_le
    (f := fun t => F t-w t*line u t) (μ := volume.restrict (Ioc (1-x) r))
    (integrable_const (32*x^2*(1+u^2)⁻¹))
    (ae_restrict_of_forall_mem measurableSet_Ioc fun t ht => by
      obtain ⟨heq,hb⟩ := he t ht
      rw [Real.norm_eq_abs,heq,← mul_sub,abs_mul]
      refine (mul_le_mul hb (line_error hu hx hx' ⟨ht.1,ht.2.trans hr⟩)
        (abs_nonneg _) (by norm_num : (0:ℝ)≤2)).trans_eq ?_
      ring)
  rw [setIntegral_const,Real.volume_real_Ioc_of_le hl,smul_eq_mul,mul_comm] at h
  exact h

theorem response_approx {x u : ℝ} (hx : 0<x) (hx' : x≤1/2) (hu : 0<u) :
    |finiteMomentumResponse x u-gmbRingKernel u + x^2/(3*(1+u^2)^2)| ≤
      96*x^3*(1+u^2)⁻¹ := by
  let w := luneVelocityWeight x
  let f (t : ℝ) := w t * velocityResponse t u
  let g (t : ℝ) := velocityResponse t u
  have hm : Measurable w := luneVelocityWeight_measurable x
  have hw {a b : ℝ} (ha : 0≤a) (t : ℝ) (ht : t∈Ioc a b) : 0≤w t ∧ w t≤1 :=
    luneVelocityWeight_bounds hx (ha.trans_lt ht.1)
  have hiF {a b : ℝ} (ha : 0≤a) : IntegrableOn f (Ioc a b) :=
    response_interval_integrable ha hm (hw ha) u
  have hiG {a b : ℝ} (ha : 0≤a) : IntegrableOn g (Ioc a b) := by
    simpa [g] using response_interval_integrable (b := b) ha measurable_const
      (w := fun _ => 1) (fun _ _ => ⟨zero_le_one, le_rfl⟩) u
  have ha : 0≤1-x := by linarith
  have hb : 1-x≤1+x := by linarith
  have h₁ : 1-x≤1 := sub_le_self _ hx.le
  have he : (∫ t in Ioc 0 (1-x), f t) = ∫ t in Ioc 0 (1-x), g t := by
    apply setIntegral_congr_fun measurableSet_Ioc
    intro t ht
    change luneSlice x t/t * velocityResponse t u = _
    rw [luneSlice_interior hx ht.1.le ht.2,div_self ht.1.ne',one_mul]
  have hS : finiteMomentumResponse x u=(∫ t in Ioc 0 (1-x), f t)+(∫ t in Ioc (1-x) (1+x), f t) := by
    change (∫ t in Ioc (max 0 (x-1)) (1+x), f t) = _
    rw [max_eq_left (by linarith), ← Ioc_union_Ioc_eq_Ioc ha hb,
      setIntegral_union (Ioc_disjoint_Ioc_of_le le_rfl) measurableSet_Ioc (hiF le_rfl) (hiF ha)]
  have hR : gmbRingKernel u=(∫ t in Ioc 0 (1-x), g t)+(∫ t in Ioc (1-x) 1, g t) := by
    rw [gmbRingKernel_integral hu]
    change (∫ t in Ioc 0 1, g t) = _
    rw [← Ioc_union_Ioc_eq_Ioc ha h₁,
      setIntegral_union (Ioc_disjoint_Ioc_of_le le_rfl) measurableSet_Ioc (hiG le_rfl) (hiG ha)]
  have hc : Continuous (edge x) := by unfold edge Macke.edgePoly Macke.Quadratic.value; fun_prop
  have hF := strip_estimate hu hx hx' hb le_rfl (hiF ha) hc (by
    intro t ht
    have ht₀ : 0<t := ha.trans_lt ht.1
    have hed : luneSlice x t=edge x t := Macke.luneSlice_edge hx
      (by linarith only [ha,ht₀]) ht.1.le ht.2
    rw [← hed]
    constructor
    · unfold f w luneVelocityWeight velocityResponse
      field_simp [ht₀.ne']
      <;> ring
    · obtain ⟨hp,hl,-⟩ := luneSlice_bounds hx ht₀.le
      rw [abs_of_nonneg hp]
      linarith only [hl,hx',ht.2])
  have hG := strip_estimate hu hx hx' h₁ (by linarith) (hiG ha) continuous_id (by
    intro t ht
    have ht₀ : 0<t := ha.trans_lt ht.1
    change velocityResponse t u = t*(t/(t^2+u^2)) ∧ |t|≤2
    rw [abs_of_pos ht₀]
    exact ⟨by unfold velocityResponse; ring,by linarith only [ht.2]⟩)
  change |(∫ t in Ioc (1-x) 1, g t)-(∫ t in Ioc (1-x) 1, t*line u t)|≤_ at hG
  rw [hS,hR,he,add_sub_add_left_eq_sub]
  have hL := strip_line hx u
  rw [neg_div] at hL
  obtain ⟨hm,hp⟩ := abs_le.mp hF
  obtain ⟨hn,hq⟩ := abs_le.mp hG
  exact abs_le.mpr ⟨by linarith only [hm,hq,hL],by linarith only [hp,hn,hL]⟩

theorem response_diff {x u : ℝ} (hx : 0<x) (hx' : x≤1/2) (hu : 0<u) :
    |finiteMomentumResponse x u-gmbRingKernel u| ≤ 100*x^2*(1+u^2)⁻¹ := by
  have h := response_approx hx hx' hu
  have hp : 0≤x^2/(3*(1+u^2)^2) := by positivity
  have hi : x^2/(3*(1+u^2)^2) ≤ x^2*(1+u^2)⁻¹ := by
    rw [← div_eq_mul_inv]
    exact div_le_div_of_nonneg_left (sq_nonneg _) (by positivity)
      (by nlinarith [sq_nonneg u,sq_nonneg (u^2)])
  have h₂ := mul_le_mul_of_nonneg_right hx' (by positivity : 0≤x^2*(1+u^2)⁻¹)
  exact abs_le.mpr ⟨by linarith only [(abs_le.mp h).1,hp,hi,h₂],
    by linarith only [(abs_le.mp h).2,hp,hi,h₂]⟩

end
end Jellium.RingSharp

