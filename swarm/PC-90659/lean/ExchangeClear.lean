import ExchangeWeight

/- Pointwise localisation with a fixed cost on the discarded region.
   It applies in the direct and interchanged variables simultaneously. -/
open MeasureTheory Set Filter
namespace Jellium.Exchange
open Grid
noncomputable section

def levelFloor (a : ℝ) := a^(20001/20000:ℝ)
lemma floor_nonneg (ha : 0<a) : 0 ≤ levelFloor a := Real.rpow_nonneg ha.le _
lemma levelFloor_sq (ha : 0<a) (he : a≤1/16) : a^2 ≤ levelFloor a := by
  rw [← Real.rpow_two]
  exact Real.rpow_le_rpow_of_exponent_ge ha (by linarith : a≤1) (by norm_num)

structure Clear (a : ℝ) (z : PhasePoint) : Prop where
  mem : z∈directRegion
  inner : a < radialNorm z.1
  outer : a*(radialNorm z.1)^2 ≤ 1
  first : levelFloor a*radialNorm z.1 ≤ transitionGap z.1 z.2.1
  second : levelFloor a*radialNorm z.1 ≤ transitionGap z.1 z.2.2

variable {a : ℝ} {z : PhasePoint}

theorem Clear.gap (h : Clear a z) (ha : 0<a) (he : a≤1/16) : a^3≤totalGap z := by
  calc
    a^3 = a^2*a := by ring
    _ ≤ a^2*radialNorm z.1 := mul_le_mul_of_nonneg_left h.inner.le (by positivity)
    _ ≤ levelFloor a*radialNorm z.1 := mul_le_mul_of_nonneg_right (levelFloor_sq ha he) (norm_nonneg _)
    _ ≤ totalGap z := h.first.trans (le_add_of_nonneg_right (transitionGap_pos h.mem.2).le)

theorem Clear.trunc (h : Clear a z) (ha : 0<a) (he : a≤1/16) :
    a*radialNorm z.1≤1/4 := by
  have H : (a*radialNorm z.1)^2 ≤ 1/16 := by
    rw [mul_pow,pow_two a,mul_assoc]
    exact (mul_le_of_le_one_right ha.le h.outer).trans he
  nlinarith only [H]

theorem clear_of_price (hz : z∈directRegion) (ha : 0<a) (h : a*price z<1) : Clear a z := by
  let r := radialNorm z.1
  let u := transitionGap z.1 z.2.1/r
  let v := transitionGap z.1 z.2.2/r
  have hr : 0<r := (transfer_norm_pos hz).1
  have hr' := radialPrice_ge hr.le
  have hw := anglePrice_ge u v
  have h₁ : a*radialPrice r<1 :=
    lt_of_le_of_lt (mul_le_mul_of_nonneg_left
      (le_mul_of_one_le_right (zero_le_one.trans hr') hw) ha.le) h
  have h₂ : a*anglePrice u v<1 :=
    lt_of_le_of_lt (mul_le_mul_of_nonneg_left
      (le_mul_of_one_le_left (zero_le_one.trans hw) hr') ha.le) h
  have h₃ : (edgePrice u)⁻¹ ≤ anglePrice u v := by
    unfold anglePrice; linarith only [inv_nonneg.mpr (edgePrice_nonneg v)]
  have h₄ : (edgePrice v)⁻¹ ≤ anglePrice u v := by
    unfold anglePrice; linarith only [inv_nonneg.mpr (edgePrice_nonneg u)]
  have hgap {d : ℝ} (hd : 0<d) (hb : (edgePrice (d/r))⁻¹ ≤ anglePrice u v) : levelFloor a*r≤d := by
    have hd' := div_pos hd hr
    have ht := (mul_le_mul_of_nonneg_left hb ha.le).trans_lt h₂
    rw [edgePrice, abs_of_pos hd', ← div_eq_mul_inv, div_lt_one (Real.rpow_pos_of_pos hd' _)] at ht
    apply (le_div_iff₀ hr).mp
    apply (Real.rpow_le_rpow ha.le ht.le (by norm_num : (0:ℝ)≤20001/20000)).trans_eq
    rw [← Real.rpow_mul hd'.le, show (20000/20001:ℝ)*(20001/20000)=1 by norm_num, Real.rpow_one]
  refine ⟨hz,?_,?_,hgap (transitionGap_pos hz.1) h₃,hgap (transitionGap_pos hz.2) h₄⟩
  · have hl : r⁻¹≤radialPrice r := by unfold radialPrice; linarith only [sq_nonneg r]
    have H := (mul_le_mul_of_nonneg_left hl ha.le).trans_lt h₁
    rwa [← div_eq_mul_inv,div_lt_one hr] at H
  · have hl : r^2≤radialPrice r := by unfold radialPrice; linarith only [inv_nonneg.mpr hr.le]
    exact (mul_le_mul_of_nonneg_left hl ha.le).trans h₁.le

theorem bare_swap (z : PhasePoint) : bareCrossedIntegrand (swapHoles z)=bareCrossedIntegrand z := by
  by_cases h : z∈directRegion
  · simp only [bareCrossedIntegrand,indicator_of_mem h,indicator_of_mem ((swapHoles_mem _).mpr h),
      swapHoles_involutive z,totalGap_swap,mul_comm (momentumSq z.1)]
  · simp only [bareCrossedIntegrand,indicator_of_notMem h,indicator_of_notMem (mt (swapHoles_mem _).mp h)]

theorem bare_price_le (z : PhasePoint) : bareCrossedIntegrand z*price z ≤ moment z :=
  mul_le_mul_of_nonneg_right (bareCrossedIntegrand_bounds _).2 (zero_le_one.trans (price_ge _))

theorem bare_le_joint (z : PhasePoint) : bareCrossedIntegrand z≤joint z :=
  ((le_mul_of_one_le_right (bareCrossedIntegrand_bounds _).1 (price_ge _)).trans
    (bare_price_le _)).trans (le_add_of_nonneg_right (moment_nonneg _))

theorem cheap_or_clear (ha : 0<a) (z : PhasePoint) :
    bareCrossedIntegrand z≤a*joint z ∨ (Clear a z ∧ Clear a (swapHoles z)) := by
  by_cases hb : bareCrossedIntegrand z≤a*joint z
  · exact Or.inl hb
  right
  have hh := lt_of_not_ge hb
  have hk := (mul_nonneg ha.le (joint_nonneg z)).trans_lt hh
  have hz : z∈directRegion := mem_of_indicator_ne_zero hk.ne'
  have H (w : PhasePoint) (hw : w∈directRegion) (hp : bareCrossedIntegrand w=bareCrossedIntegrand z)
      (hm : moment w≤joint z) : Clear a w := by
    apply clear_of_price hw ha
    apply lt_of_mul_lt_mul_left _ hk.le
    rw [mul_one,mul_left_comm]
    have H := bare_price_le w
    rw [hp] at H
    exact (mul_le_mul_of_nonneg_left (H.trans hm) ha.le).trans_lt hh
  exact ⟨H z hz rfl (le_add_of_nonneg_right (moment_nonneg _)),
    H _ ((swapHoles_mem z).mpr hz) (bare_swap z) (le_add_of_nonneg_left (moment_nonneg _))⟩

end
end Jellium.Exchange

