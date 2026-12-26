import SliceMajorant
open MeasureTheory Filter Set
open scoped Topology ComplexConjugate
namespace Jellium.Insertion
open RingSharp
noncomputable section
set_option maxHeartbeats 2500000
set_option maxRecDepth 4000

/-- P(q,u) after the transverse and angular reductions (K).
    Its value off the positive quadrant is irrelevant. -/
def polarization (p : ℝ×ℝ) :=
  (∫ x, sliceExpr p.2 (angAvg p.1) x ∂plane).re / 4

def differenceAt (q u : ℝ) (p : ℝ×ℝ) :=
  sliceExpr u (angAvg q) p - (unit q:ℂ)*sliceExpr u baseAngle p

def boundAt (q u : ℝ) :=
  320*shiftCap q*(freqCap u)^2

theorem boundAt_nn (q u : ℝ) : 0 ≤ boundAt q u :=
  mul_nonneg (mul_nonneg (by norm_num) (shiftCap_nn _)) (sq_nonneg _)

theorem delta_support {q s t : ℝ} (hq : 0<q) (hq' : q≤1)
    (he : angAvg q (s,t) ≠ baseAngle (s,t)) : |s|≤2 ∧ |t|≤2 := by
  by_cases h : angAvg q (s,t) = 0
  · have hp : (s,t)∈slab ×ˢ slab := by
      by_contra hn
      rw [baseAngle,indicator_of_notMem hn] at he
      exact he h
    exact ⟨(abs_le.mpr (Ioc_subset_Icc_self hp.1)).trans (by norm_num),
            (abs_le.mpr (Ioc_subset_Icc_self hp.2)).trans (by norm_num)⟩
  have ha := ang_support hq h
  exact ⟨by linarith [(abs_le.mp ha.1).2],by linarith [(abs_le.mp ha.2).2]⟩

theorem delta_bound {q u s t : ℝ} (hq : 0<q) (hu : 0<u) (hs : |s|≠1) (ht : |t|≠1) :
    ‖differenceAt q u (s,t)‖ ≤ boundAt q u * (envelope q s * envelope q t) := by
  have he : differenceAt q u (s,t) =
      ((angAvg q (s,t) - unit q*baseAngle (s,t):ℝ):ℂ) * Fs u s * Fs u t := by
    simp only [differenceAt,sliceExpr,Complex.ofReal_sub,Complex.ofReal_mul]
    ring
  have es := envelope_nn q s
  have et := envelope_nn q t
  have ef := freqCap_nn hu
  have hb := mul_nonneg (boundAt_nn q u) (mul_nonneg es et)
  rw [he,norm_mul,norm_mul,Complex.norm_real,Real.norm_eq_abs]
  rcases le_or_gt q 1 with h|h
  · have hq' : q∈Ioc (0:ℝ) 1 := ⟨hq,h⟩
    rw [unit,indicator_of_mem hq',one_mul]
    by_cases hz : angAvg q (s,t) = baseAngle (s,t)
    · rw [hz,sub_self,abs_zero,zero_mul,zero_mul]
      exact hb
    obtain ⟨hs1,ht1⟩ := delta_support hq h hz
    have hds := Fs_charge hu hs1 hs q
    have hdt := Fs_charge hu ht1 ht q
    have hst := mul_le_mul hds hdt (mul_nonneg (charge_nn t) (norm_nonneg _)) (by positivity)
    apply le_trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (ang_delta hq h hs1 ht1 hs ht) (norm_nonneg _)) (norm_nonneg _))
    rw [boundAt,shiftCap,if_pos h]
    linarith only [mul_le_mul_of_nonneg_left hst (Real.sqrt_nonneg q)]
  have hq' : q∉Ioc (0:ℝ) 1 := fun e => h.not_ge e.2
  rw [unit,indicator_of_notMem hq',zero_mul,sub_zero]
  by_cases hz : angAvg q (s,t) = 0
  · rw [hz,abs_zero,zero_mul,zero_mul]
    exact hb
  obtain ⟨hs1,ht1⟩ := ang_support hq hz
  have hds := Fs_shift hu hq hs1
  have hdt := Fs_shift hu hq ht1
  have hst := mul_le_mul hds hdt (by positivity) (by positivity)
  have hr : q^(1/4:ℝ)*q^(1/4:ℝ)=Real.sqrt q := by
    rw [← Real.rpow_add hq,Real.sqrt_eq_rpow]
    norm_num
  apply le_trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
    (ang_bound q s t) (norm_nonneg _)) (norm_nonneg _))
  have h2 : Real.sqrt q * (‖Fs u s‖ * ‖Fs u t‖) ≤
      16*(freqCap u)^2*(envelope q s*envelope q t) := by
    rw [← hr]
    linarith only [hst]
  have h3 := mul_le_mul_of_nonneg_left h2 (inv_nonneg.mpr (Real.sqrt_nonneg q))
  rw [← mul_assoc,inv_mul_cancel₀ (Real.sqrt_pos.mpr hq).ne',one_mul] at h3
  rw [boundAt,shiftCap,if_neg (not_le.mpr h)]
  linarith only [h3,show 0≤‖Fs u s‖ * ‖Fs u t‖ by positivity]

theorem abs_ae_ne_one : ∀ᵐ s : ℝ, |s|≠1 := by
  have h (a : ℝ) : ∀ᵐ s : ℝ, s ≠ a := by
    rw [ae_iff]
    simp
  filter_upwards [h 1,h (-1)] with s hp hn
  rcases le_total 0 s with hs|hs
  · rwa [abs_of_nonneg hs]
  rw [abs_of_nonpos hs]
  exact fun he => hn (neg_eq_iff_eq_neg.mp he)

theorem delta_ae {q u : ℝ} (hq : 0<q) (hu : 0<u) :
    ∀ᵐ p ∂plane, ‖differenceAt q u p‖ ≤ boundAt q u * (envelope q p.1 * envelope q p.2) := by
  filter_upwards [Measure.quasiMeasurePreserving_fst.ae abs_ae_ne_one,
    Measure.quasiMeasurePreserving_snd.ae abs_ae_ne_one] with p hs ht
  exact delta_bound hq hu hs ht


theorem expr_meas {α : Type*} [MeasurableSpace α] {u q : α → ℝ} {p : α → ℝ×ℝ}
    (hu : Measurable u) (hq : Measurable q) (hp : Measurable p) :
    Measurable (fun x => sliceExpr (u x) (angAvg (q x)) (p x)) := by
  have h := ang_meas hq hp
  unfold sliceExpr Fs gap center
  fun_prop

theorem polarization_meas : Measurable polarization := by
  unfold polarization
  apply Measurable.div_const
  apply Complex.measurable_re.comp
  apply StronglyMeasurable.measurable
  apply StronglyMeasurable.integral_prod_right
  apply Measurable.stronglyMeasurable
  unfold Function.uncurry
  apply expr_meas <;> fun_prop

theorem delta_int {q u : ℝ} (hq : 0<q) (hu : 0<u) :
    Integrable (differenceAt q u) plane := by
  have h0 : Measurable (sliceExpr u (angAvg q)) :=
    expr_meas measurable_const measurable_const measurable_id
  have h1 := (base_int hu).const_mul (unit q:ℂ)
  exact (((envelope_int q).mul_prod (envelope_int q)).const_mul (boundAt q u)).mono'
    (h0.aestronglyMeasurable.sub h1.aestronglyMeasurable) (delta_ae hq hu)

theorem slice_int {q u : ℝ} (hq : 0<q) (hu : 0<u) :
    Integrable (sliceExpr u (angAvg q)) plane :=
  ((delta_int hq hu).add ((base_int hu).const_mul (unit q:ℂ))).congr
    (Eventually.of_forall fun x => sub_add_cancel _ _)

theorem delta_price {q u : ℝ} (hq : 0<q) (hu : 0<u) :
    |polarization (q,u) - unit q*longS u| ≤ boundAt q u * envelopeCost^2 := by
  have h := norm_integral_le_of_norm_le
    (((envelope_int q).mul_prod (envelope_int q)).const_mul (boundAt q u)) (delta_ae hq hu)
  simp only [integral_const_mul,integral_prod_mul,envelope_mass,← sq] at h
  have hb := (Complex.abs_re_le_norm (∫ p, differenceAt q u p ∂plane)).trans h
  unfold differenceAt at hb
  rw [integral_sub (slice_int hq hu) ((base_int hu).const_mul (unit q:ℂ)),
    integral_const_mul,base_integral hu] at hb
  simp only [Complex.sub_re,Complex.mul_re,Complex.mul_im,Complex.ofReal_re,Complex.ofReal_im,
    show (4:ℂ).re=4 by norm_num,zero_mul,mul_zero,sub_zero] at hb
  unfold polarization
  dsimp only
  have h0 := mul_nonneg (boundAt_nn q u) (sq_nonneg envelopeCost)
  exact abs_le.mpr ⟨by linarith [(abs_le.mp hb).1],by linarith [(abs_le.mp hb).2]⟩


theorem combined_profile : Profile polarization := by
  refine ⟨polarization_meas,?_⟩
  have h := (tail_int.2.mul_prod tail_int.1).const_mul (320*envelopeCost^2)
  refine h.mono' ?_ ?_
  · apply Measurable.aestronglyMeasurable
    have h1 := polarization_meas
    have h2 := unit_meas
    have h3 := measurableS
    unfold diff
    fun_prop
  filter_upwards [quadrant_ae] with p hp
  obtain ⟨q,u⟩ := p
  obtain ⟨hq,hu⟩ := hp
  change 0<q at hq
  change 0<u at hu
  change |(polarization (q,u)-unit q*longS u)/q| ≤
    320*envelopeCost^2 * (shiftCap q/q*(freqCap u)^2)
  rw [abs_div,abs_of_pos hq]
  exact (div_le_div_of_nonneg_right (delta_price hq hu) hq.le).trans_eq
    (by unfold boundAt; ring)

end
end Jellium.Insertion
#print axioms Jellium.Insertion.combined_profile
