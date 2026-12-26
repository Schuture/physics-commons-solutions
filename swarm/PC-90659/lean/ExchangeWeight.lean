import Solution
set_option maxHeartbeats 600000

/- A fixed integrable majorant which prices *both* grazing edges, the origin
   and the ultraviolet tail. Uses the lune coordinates of S 29226–29472. -/
open MeasureTheory MeasureTheory.Measure Set Filter
open scoped Topology ENNReal
namespace Jellium.Exchange
open Grid
noncomputable section

def edgePrice (s : ℝ) := |s|^(20000/20001 : ℝ)
def anglePrice (s t : ℝ) := 1 + (edgePrice s)⁻¹ + (edgePrice t)⁻¹
theorem edgePrice_nonneg (s : ℝ) : 0≤edgePrice s := Real.rpow_nonneg (abs_nonneg s) _
def radialPrice (r : ℝ) := 1 + r⁻¹ + r^2

def planePrice (z : PhasePoint) :=
  anglePrice (transitionGap z.1 z.2.1/radialNorm z.1) (transitionGap z.1 z.2.2/radialNorm z.1)

def price (z : PhasePoint) := radialPrice (radialNorm z.1) * planePrice z
def moment (z : PhasePoint) := gapMajorant z * price z

theorem radial_meas : Measurable radialNorm :=
  (continuous_norm.comp (PiLp.continuous_toLp 2 _)).measurable

theorem planeU_cont : Continuous (fun z : PhasePoint => transitionGap z.1 z.2.1) := by
  unfold transitionGap momentumSq; fun_prop
theorem planeV_cont : Continuous (fun z : PhasePoint => transitionGap z.1 z.2.2) := by
  unfold transitionGap momentumSq; fun_prop
theorem price_measurable : Measurable price := by
  have h : Measurable (fun z : PhasePoint => radialNorm z.1) := radial_meas.comp measurable_fst
  have hu := planeU_cont.measurable
  have hv := planeV_cont.measurable
  have hm : Measurable (fun w : ℝ×ℝ => anglePrice w.1 w.2) := by unfold anglePrice edgePrice; fun_prop
  have hm' : Measurable radialPrice := by unfold radialPrice; fun_prop
  exact (hm'.comp h).mul (hm.comp ((hu.div h).prodMk (hv.div h)))

theorem moment_measurable : Measurable moment := gapMajorant_measurable.mul price_measurable

theorem anglePrice_ge (s t : ℝ) : 1 ≤ anglePrice s t := by
  unfold anglePrice; linarith only [inv_nonneg.mpr (edgePrice_nonneg s), inv_nonneg.mpr (edgePrice_nonneg t)]
theorem radialPrice_ge {r : ℝ} (hr : 0 ≤ r) : 1 ≤ radialPrice r := by
  unfold radialPrice; linarith only [inv_nonneg.mpr hr,sq_nonneg r]
theorem price_ge (z : PhasePoint) : 1 ≤ price z :=
  one_le_mul_of_one_le_of_one_le (radialPrice_ge (norm_nonneg _)) (anglePrice_ge _ _)
theorem moment_nonneg (z : PhasePoint) : 0 ≤ moment z :=
  mul_nonneg (gapMajorant_nonneg _) (zero_le_one.trans (price_ge _))

def edgeWindow := (Ioc (0:ℝ) 3).indicator (fun t => t^(-(40001/40002:ℝ)))
theorem edgeWindow_integrable : Integrable edgeWindow := by
  apply IntegrableOn.integrable_indicator _ measurableSet_Ioc
  exact (intervalIntegrable_iff_integrableOn_Ioc_of_le (by norm_num : (0:ℝ)≤3)).mp
    (intervalIntegral.intervalIntegrable_rpow' (by norm_num : (-1:ℝ)< -(40001/40002:ℝ)))
theorem edgeWindow_nonneg (t : ℝ) : 0≤edgeWindow t :=
  indicator_nonneg (fun y hy => Real.rpow_nonneg hy.1.le _) t

theorem weighted_slice {s t : ℝ} (hs : 0<s) (ht : 0<t) (h3 : s≤3) :
    s*t*anglePrice s t/(s+t)^3 ≤ 5 * (s^(-(40001/40002:ℝ))*t^(-(40001/40002:ℝ))) := by
  have h := add_pos hs ht
  have hx (x : ℝ) (hp : 0 < x) : x*(edgePrice x)⁻¹ = x^(1/20001:ℝ) := by
    unfold edgePrice
    rw [abs_of_pos hp, ← div_eq_mul_inv, div_eq_iff (Real.rpow_pos_of_pos hp _).ne',
      ← Real.rpow_add hp, show (1/20001:ℝ)+20000/20001=1 by norm_num, Real.rpow_one]
  have hsq : s≤3*s^(1/20001:ℝ) := by
    have hb : s^(20000/20001:ℝ) ≤ 3 :=
      (Real.rpow_le_rpow hs.le h3 (by norm_num)).trans
        ((Real.rpow_le_rpow_of_exponent_le (by norm_num : (1:ℝ)≤3)
          (by norm_num : (20000/20001:ℝ) ≤ 1)).trans_eq (Real.rpow_one _))
    apply (mul_le_mul_of_nonneg_right hb (show 0 ≤ s^(1/20001:ℝ) by positivity)).trans'
    rw [← Real.rpow_add hs, show (20000/20001:ℝ)+1/20001=1 by norm_num, Real.rpow_one]
  have e : s*t*anglePrice s t=s*t+s^(1/20001:ℝ)*t+s*t^(1/20001:ℝ) := by
    unfold anglePrice
    linear_combination t*hx s hs + s*hx t ht
  have a : s≤s+t := le_add_of_nonneg_right ht.le
  have b : t≤s+t := le_add_of_nonneg_left hs.le
  have hst : s*t*anglePrice s t ≤ 5*((s+t)^(1/20001:ℝ)*(s+t)) := by
    rw [e]
    have e1 := mul_le_mul (Real.rpow_le_rpow hs.le a (by norm_num : (0:ℝ)≤1/20001))
      b ht.le (by positivity)
    have e2 := mul_le_mul a (Real.rpow_le_rpow ht.le b (by norm_num : (0:ℝ)≤1/20001))
      (by positivity) h.le
    linarith only [e1,e2,mul_le_mul_of_nonneg_right hsq ht.le]
  have hw : s^(40001/40002:ℝ)*t^(40001/40002:ℝ) ≤ (s+t)^(40001/20001:ℝ) := by
    apply (mul_le_mul (Real.rpow_le_rpow hs.le a (by norm_num : (0:ℝ)≤40001/40002))
      (Real.rpow_le_rpow ht.le b (by norm_num : (0:ℝ)≤40001/40002)) (by positivity) (by positivity)).trans_eq
    rw [← Real.rpow_add h]
    norm_num
  rw [Real.rpow_neg hs.le,Real.rpow_neg ht.le,← mul_inv,← div_eq_mul_inv,
    div_le_div_iff₀ (by positivity) (by positivity)]
  apply (mul_le_mul hst hw (by positivity) (by positivity)).trans_eq
  rw [mul_assoc, mul_right_comm _ (s+t), ← Real.rpow_add h,
    show (1/20001:ℝ)+40001/20001 = 2 by norm_num, Real.rpow_two]
  ring

def edgeMass := ∫ p : ℝ×ℝ, edgeWindow p.1*edgeWindow p.2
theorem projected_weighted {r : ℝ} (hr : 0<r) (hR : r≤4) (z : ℝ×ℝ) :
    ‖Cylindrical.projectedWeight (r/2) z.1*Cylindrical.projectedWeight (r/2) z.2*
      (anglePrice z.1 z.2/(r*(z.1+z.2))^3)‖ ≤
       (20*Real.pi^2/r)*(edgeWindow z.1*edgeWindow z.2) := by
  have hn : 0≤(20*Real.pi^2/r)*(edgeWindow z.1*edgeWindow z.2) :=
    mul_nonneg (by positivity) (mul_nonneg (edgeWindow_nonneg _) (edgeWindow_nonneg _))
  by_cases hs : z.1∈Cylindrical.luneWindow (r/2)
  · by_cases ht : z.2∈Cylindrical.luneWindow (r/2)
    · have hs₀ : 0<z.1 := (le_max_left ..).trans_lt hs.1
      have ht₀ : 0<z.2 := (le_max_left ..).trans_lt ht.1
      have hs3 : z.1≤3 := by linarith only [hs.2,hR]
      have ht3 : z.2≤3 := by linarith only [ht.2,hR]
      have hst := add_pos hs₀ ht₀
      have hw := mul_le_mul (luneSlice_bounds (half_pos hr) hs₀.le).2.1
        (luneSlice_bounds (half_pos hr) ht₀.le).2.1 (luneSlice_bounds (half_pos hr) ht₀.le).1 hs₀.le
      have ha := zero_le_one.trans (anglePrice_ge z.1 z.2)
      have hpW := mul_nonneg (Cylindrical.projectedWeight_nonneg (half_pos hr) z.1) (Cylindrical.projectedWeight_nonneg (half_pos hr) z.2)
      rw [Real.norm_of_nonneg (mul_nonneg hpW (div_nonneg ha (by positivity))),
        Cylindrical.projectedWeight,indicator_of_mem hs,indicator_of_mem ht,edgeWindow,
        indicator_of_mem (show z.1∈Ioc (0:ℝ) 3 from ⟨hs₀,hs3⟩),
        indicator_of_mem (show z.2∈Ioc (0:ℝ) 3 from ⟨ht₀,ht3⟩)]
      have H := mul_le_mul_of_nonneg_left
        ((div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right hw ha)
          (by positivity : 0≤(z.1+z.2)^3)).trans (weighted_slice hs₀ ht₀ hs3))
        (show 0≤4*Real.pi^2/r by positivity)
      convert H using 1
      · field_simp [hr.ne',hst.ne']; ring
      · ring
    · simpa only [Cylindrical.projectedWeight,indicator_of_notMem ht,mul_zero,zero_mul,norm_zero] using hn
  · simpa only [Cylindrical.projectedWeight,indicator_of_notMem hs,zero_mul,norm_zero] using hn

theorem marked_fiber {q : Point} (hr : 0<radialNorm q) (hR : radialNorm q≤4) :
    Integrable (fun z : Point×Point => gapMajorant (q,z)*planePrice (q,z)) ∧
    (∫ z : Point×Point, gapMajorant (q,z)*planePrice (q,z))≤(20*Real.pi^2/radialNorm q)*edgeMass := by
  let r := radialNorm q
  let F (p : ℝ×ℝ) := anglePrice p.1 p.2/(r*(p.1+p.2))^3
  let P (z : Point×Point) := (transitionGap q z.1/r,transitionGap q z.2/r)
  let W (z : ℝ×ℝ) := Cylindrical.projectedWeight (r/2) z.1*Cylindrical.projectedWeight (r/2) z.2*F z
  let D := particleHoleLune q ×ˢ particleHoleLune q
  have hmD : MeasurableSet D := (particleHoleLune_measurable q).prod (particleHoleLune_measurable q)
  have he (z : Point×Point) : gapMajorant (q,z)*planePrice (q,z)=D.indicator (fun y => F (P y)) z := by
    by_cases hz : z∈D
    · rw [gapMajorant,indicator_of_mem (show (q,z)∈directRegion from hz),indicator_of_mem hz]
      dsimp only [F,P,totalGap,planePrice]; field_simp [show r≠0 from hr.ne'] <;> rfl
    · rw [gapMajorant,indicator_of_notMem (show (q,z)∉directRegion from hz),indicator_of_notMem hz,zero_mul]
  have hfm : Measurable F := by unfold F anglePrice edgePrice; fun_prop
  have hWm : Measurable W := (((Cylindrical.projectedWeight_measurable (r/2)).comp measurable_fst).mul
    ((Cylindrical.projectedWeight_measurable (r/2)).comp measurable_snd)).mul hfm
  have hi := edgeWindow_integrable
  have hG := (hi.mul_prod hi).const_mul (20*Real.pi^2/r)
  have hW := hG.mono' hWm.aestronglyMeasurable (Eventually.of_forall (projected_weighted hr hR))
  have hbound := norm_integral_le_of_norm_le hG (Eventually.of_forall (projected_weighted hr hR))
  simp_rw [he]
  refine ⟨(integrable_lune_pair hr F hW).integrable_indicator hmD,?_⟩
  rw [integral_indicator hmD,Cylindrical.lune_pair_change hr F hfm]
  rw [integral_const_mul] at hbound
  exact (le_abs_self _).trans hbound

theorem large_angle {q p : Point} (hq : 4≤radialNorm q) (hp : p∈particleHoleLune q) :
    (edgePrice (transitionGap q p / radialNorm q))⁻¹ ≤ 1 := by
  have h := totalGap_large hq hp hp
  simp only [totalGap] at h
  have hr : 0<radialNorm q := by linarith
  have h' : 1 ≤ transitionGap q p / radialNorm q := by
    apply (le_div_iff₀ hr).mpr
    nlinarith only [h,hq]
  exact inv_le_one_of_one_le₀ (Real.one_le_rpow ((le_abs_self _).trans' h') (by norm_num))

theorem tail_point {q : Point} (hq : 4≤radialNorm q) (z : Point×Point) :
    ‖moment (q,z)‖ ≤ (72/(radialNorm q)^4)*holePairMajorant z := by
  let r := radialNorm q
  have hr : 0<r := lt_of_lt_of_le (by norm_num) hq
  rw [Real.norm_of_nonneg (moment_nonneg _)]
  by_cases hz : (q,z)∈directRegion
  · have hl := totalGap_large hq hz.1 hz.2
    have hl' : 0<r^2/2 := by positivity
    have H := one_div_le_one_div_of_le (pow_pos hl' 3) (pow_le_pow_left₀ hl'.le hl 3)
    have ha : planePrice (q,z)≤3 := by
      unfold planePrice anglePrice; linarith only [large_angle hq hz.1,large_angle hq hz.2]
    have hb : radialPrice r≤3*r^2 := by
      have h₁ : 1≤r := by linarith only [hq]
      unfold radialPrice; linarith only [one_le_pow₀ h₁ (n := 2),inv_le_one_of_one_le₀ h₁]
    have hc : price (q,z)≤3*r^2*3 :=
      mul_le_mul hb ha (zero_le_one.trans (anglePrice_ge ..)) (by positivity)
    rw [moment,gapMajorant,indicator_of_mem hz,holePairMajorant,
      holeEnvelope_eq (p := z.1) (q := z.1) (by simp) hz.1.1,
      holeEnvelope_eq (p := z.2) (q := z.2) (by simp) hz.2.1,one_mul,mul_one]
    apply (mul_le_mul H hc (zero_le_one.trans (price_ge _)) (by positivity)).trans_eq
    change 1/(r^2/2)^3*(3*r^2*3)=72/r^4
    field_simp [hr.ne'] <;> ring
  · rw [moment,gapMajorant,indicator_of_notMem hz,zero_mul]
    exact mul_nonneg (div_nonneg (by norm_num) (pow_nonneg hr.le 4))
      (mul_nonneg (holeEnvelope_nonneg _) (holeEnvelope_nonneg _))

def markedBound (r : ℝ) := if r≤4 then radialPrice r*((20*Real.pi^2/r)*edgeMass)
  else (72/r^4)*∫ z,holePairMajorant z

theorem markedBound_integrable : Integrable (fun q : Point => markedBound (radialNorm q)) := by
  apply radialNorm_integrable
  rw [← Ioc_union_Ioi_eq_Ioi (by norm_num : (0:ℝ)≤4)]
  apply IntegrableOn.union
  · have hcont : Continuous (fun r : ℝ => (20*Real.pi^2*edgeMass)*(r+1+r^3)) := by fun_prop
    apply (hcont.continuousOn.integrableOn_Icc.mono_set Ioc_subset_Icc_self).congr
    exact ae_restrict_of_forall_mem measurableSet_Ioc fun r hr => by
      dsimp only
      rw [markedBound,if_pos hr.2,radialPrice]; field_simp [hr.1.ne'] <;> ring
  · have H := (inv_square_tail (by norm_num : (0:ℝ)<4)).1.const_mul (72*∫ z,holePairMajorant z)
    apply H.congr
    exact ae_restrict_of_forall_mem measurableSet_Ioi fun r hr => by
      have h : 4<r := hr
      dsimp only
      rw [markedBound,if_neg h.not_ge]
      field_simp [(lt_trans (by norm_num : (0:ℝ)<4) h).ne']

theorem marked_control {q : Point} (hr : 0<radialNorm q) :
    Integrable (fun z : Point×Point => moment (q,z)) ∧
    (∫ z : Point×Point, moment (q,z))≤markedBound (radialNorm q) := by
  by_cases hq : radialNorm q≤4
  · rw [markedBound,if_pos hq]
    have he (z : Point×Point) : moment (q,z) =
        radialPrice (radialNorm q)*(gapMajorant (q,z)*planePrice (q,z)) := by
      simp only [moment,price]; ring
    simp_rw [he,integral_const_mul]
    exact ⟨(marked_fiber hr hq).1.const_mul _,mul_le_mul_of_nonneg_left (marked_fiber hr hq).2
      (zero_le_one.trans (radialPrice_ge hr.le))⟩
  · rw [markedBound,if_neg hq,← integral_const_mul]
    have h := holePairMajorant_integrable.const_mul (72/(radialNorm q)^4)
    have hm : Measurable (fun z : Point×Point => moment (q,z)) :=
      moment_measurable.comp (measurable_const.prodMk measurable_id)
    have hb := ae_of_all (volume : Measure (Point×Point))
      (tail_point (le_of_not_ge hq))
    exact ⟨h.mono' hm.aestronglyMeasurable hb,(le_abs_self _).trans (norm_integral_le_of_norm_le (f := fun z : Point×Point => moment (q,z)) h hb)⟩

theorem moment_integrable : Integrable moment := by
  rw [Measure.volume_eq_prod]
  apply (integrable_prod_iff moment_measurable.aestronglyMeasurable).mpr
  have hr : ∀ᵐ q : Point, 0<radialNorm q := by
    filter_upwards [radialNorm_ne_zero] with q hq
    rw [momentumSq_euclidean] at hq
    change 0<‖WithLp.toLp 2 q‖
    exact lt_of_le_of_ne (norm_nonneg _) (fun h => hq (by rw [← h]; norm_num))
  refine ⟨hr.mono (fun q h => (marked_control h).1),?_⟩
  refine markedBound_integrable.mono' moment_measurable.stronglyMeasurable.norm.integral_prod_right'.aestronglyMeasurable ?_
  filter_upwards [hr] with q h
  simp_rw [Real.norm_of_nonneg (moment_nonneg _)]
  rw [Real.norm_of_nonneg (integral_nonneg (fun z => moment_nonneg (q,z)))]
  exact (marked_control h).2

def joint (z : PhasePoint) := moment z + moment (swapHoles z)
theorem joint_integrable : Integrable joint :=
  moment_integrable.add (swapHoles_preserving.integrable_comp_of_integrable moment_integrable)
theorem joint_nonneg (z : PhasePoint) : 0≤joint z :=
  add_nonneg (moment_nonneg _) (moment_nonneg _)

end
end Jellium.Exchange

