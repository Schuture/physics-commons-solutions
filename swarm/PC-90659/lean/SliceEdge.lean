import LongProfile
import Mathlib.Tactic
open MeasureTheory Filter Set
open scoped Topology ComplexConjugate
namespace Jellium.Insertion
open RingSharp
noncomputable section
set_option maxHeartbeats 2500000
set_option maxRecDepth 4000

/- Squared difference over the angular discriminant, before taking the
   means over two independent uniform [-1,1] variables. -/
def transverse (q s v : ℝ) := 1 - s^2 - q^2/4 + q*s*v
def angularD (d y w : ℝ) := (d^2)^2 + 2*d^2*(y+w)+(y-w)^2
def weight (d y w : ℝ) := if 0<y ∧ 0<w then d^2 / Real.sqrt (angularD d y w) else 0
def rawAngle (q s t v w : ℝ) :=
  weight (s-t) (transverse q s v) (transverse q t w)
def bdry (s : ℝ) := abs (|s| - 1)
def charge (s : ℝ) := 1+(Real.sqrt (bdry s))⁻¹

theorem bdry_pos {s : ℝ} (hs : |s|≠1) : 0 < bdry s := abs_pos.mpr (sub_ne_zero.mpr hs)
theorem charge_ge (s : ℝ) : 1 ≤ charge s := le_add_of_nonneg_right (by positivity)
theorem charge_nn (s : ℝ) : 0 ≤ charge s := zero_le_one.trans (charge_ge s)

theorem D_ge {d y w : ℝ} (hy : 0<y) (hw : 0<w) :
    (d^2)^2 ≤ angularD d y w := by
  unfold angularD
  exact le_trans (le_add_of_nonneg_right (by positivity)) (le_add_of_nonneg_right (sq_nonneg _))

theorem weight_mem (d y w : ℝ) : 0 ≤ weight d y w ∧ weight d y w ≤ 1 := by
  unfold weight
  split
  · rename_i h
    have hm : d^2 ≤ Real.sqrt (angularD d y w) := by
      exact (Real.le_sqrt (sq_nonneg _) ((sq_nonneg _).trans (D_ge h.1 h.2))).mpr (D_ge h.1 h.2)
    exact ⟨by positivity,div_le_one_of_le₀ hm (Real.sqrt_nonneg _)⟩
  exact ⟨le_rfl,zero_le_one⟩

theorem transverse_window {q s v : ℝ} (hq : 0<q) (hv : |v|≤1) (hy : 0<transverse q s v) :
    abs (|s|-q/2) ≤ 1 := by
  have hb : q*s*v ≤ q*|s| := by
    apply (le_abs_self _).trans
    rw [abs_mul,abs_mul,abs_of_pos hq]
    exact mul_le_of_le_one_right (by positivity) hv
  apply le_of_sq_le_sq _ zero_le_one
  rw [sq_abs]
  unfold transverse at hy
  nlinarith only [hy,hb,sq_abs s]

theorem transverse_error {q s v : ℝ} (hq : 0<q) (hq' : q≤1) (hs : |s|≤2) (hv : |v|≤1) :
    |transverse q s v-(1-s^2)|≤3*q := by
  have hb : |q*s*v| ≤ 2*q := by
    rw [abs_mul,abs_mul,abs_of_pos hq]
    exact (mul_le_of_le_one_right (by positivity) hv).trans (by nlinarith)
  obtain ⟨h1,h2⟩ := abs_le.mp hb
  unfold transverse
  exact abs_le.mpr ⟨by nlinarith,by nlinarith⟩

theorem stable_inside {q s v : ℝ} (hq : 0<q) (hq' : q≤1) (hs : |s|≤2) (hv : |v|≤1)
    (hsep : 4*q < bdry s) :
    (|s|≤1 → bdry s/4 ≤ transverse q s v) ∧ (1 < |s| → transverse q s v ≤ 0) := by
  obtain ⟨h1,h2⟩ := abs_le.mp (transverse_error hq hq' hs hv)
  unfold bdry at *
  constructor
  · intro he
    rw [abs_of_nonpos (sub_nonpos.mpr he)] at hsep ⊢
    nlinarith [sq_abs s,abs_nonneg s]
  intro he
  rw [abs_of_pos (sub_pos.mpr he)] at hsep
  nlinarith [sq_abs s]


theorem D_error {q s t y w : ℝ} (hq : 0<q) (hq' : q≤1) (hs : |s|≤2) (ht : |t|≤2)
    (hy : |y-(1-s^2)|≤3*q) (hw : |w-(1-t^2)|≤3*q) :
    |angularD (s-t) y w - 4*(s-t)^2| ≤ 300*q := by
  have hd : (s-t)^2 ≤ 16 := by
    have he : |s-t|≤4 := by linarith [abs_sub s t]
    nlinarith [sq_abs (s-t),abs_nonneg (s-t)]
  have h1 : |(y-(1-s^2))+(w-(1-t^2))|≤6*q :=
    (abs_add_le _ _).trans (by linarith)
  have h2 : |(y-(1-s^2))-(w-(1-t^2))|≤6*q :=
    (abs_sub _ _).trans (by linarith)
  have hs' : s^2 ≤ 4 := by nlinarith [sq_abs s,abs_nonneg s]
  have ht' : t^2 ≤ 4 := by nlinarith [sq_abs t,abs_nonneg t]
  have h3 : |(y-w)+(t^2-s^2)|≤18 := by
    obtain ⟨hb,hb'⟩ := abs_le.mp h2
    exact abs_le.mpr ⟨by linarith [sq_nonneg t],by linarith [sq_nonneg s]⟩
  have he : angularD (s-t) y w - 4*(s-t)^2 =
      2*(s-t)^2*((y-(1-s^2))+(w-(1-t^2))) +
      ((y-(1-s^2))-(w-(1-t^2)))*((y-w)+(t^2-s^2)) := by
    unfold angularD
    ring
  rw [he]
  apply (abs_add_le _ _).trans
  rw [abs_mul,abs_mul ((y-(1-s^2))-(w-(1-t^2))),abs_of_nonneg (show 0 ≤ 2*(s-t)^2 by positivity)]
  have hl := mul_le_mul (show 2*(s-t)^2≤32 by linarith) h1 (abs_nonneg _) (by norm_num)
  have hr := mul_le_mul h2 h3 (abs_nonneg _) (by positivity)
  linarith

theorem sqrt_error {d D q : ℝ} (hd : 0≤D) (hq : 0<q) (he : |D-4*d^2|≤300*q) :
    abs (Real.sqrt D-2*|d|) ≤ 18*Real.sqrt q := by
  apply le_of_sq_le_sq _ (by positivity)
  rw [sq_abs,mul_pow (18:ℝ),Real.sq_sqrt hq.le]
  have hz := Real.sq_sqrt hd
  obtain ⟨ha,hb⟩ := abs_le.mp he
  rcases le_total (Real.sqrt D) (2*|d|) with h|h
  · nlinarith only [ha,hq.le,hz,sq_abs d,
      mul_le_mul_of_nonneg_left h (Real.sqrt_nonneg D)]
  nlinarith only [hb,hq.le,hz,sq_abs d,mul_le_mul_of_nonneg_right h (abs_nonneg d)]

theorem weight_error {q d y w a : ℝ} (hq : 0<q) (ha : 0<a) (hy : a/4 ≤ y) (hw : 0<w)
    (hd : |angularD d y w - 4*d^2|≤300*q) :
    abs (weight d y w - |d|/2) ≤ 18*Real.sqrt q*(Real.sqrt a)⁻¹ := by
  have hy' : 0<y := by linarith
  unfold weight
  rw [if_pos ⟨hy',hw⟩]
  let D := angularD d y w
  have hD : (d^2)^2 ≤ D := D_ge hy' hw
  by_cases he : d=0
  · simp only [he,abs_zero,zero_pow (by decide : 2≠0),zero_div,sub_self]
    positivity
  have hp : 0<D := lt_of_lt_of_le (by positivity) hD
  have ht : |d| * Real.sqrt a ≤ 2*Real.sqrt D := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [mul_pow,mul_pow,sq_abs,Real.sq_sqrt ha.le,Real.sq_sqrt hp.le]
    unfold D angularD
    nlinarith only [sq_nonneg (d^2),sq_nonneg (y-w),mul_nonneg (sq_nonneg d) hw.le,
      mul_le_mul_of_nonneg_left hy (sq_nonneg d),mul_nonneg (sq_nonneg d) ha.le]
  have hsp := Real.sqrt_pos.mpr hp
  have hsa := Real.sqrt_pos.mpr ha
  have hr : |d|/(2*Real.sqrt D) ≤ (Real.sqrt a)⁻¹ := by
    rw [← one_div,div_le_div_iff₀ (by positivity) hsa,one_mul]
    exact ht
  have h1 : d^2 / Real.sqrt D - |d|/2 =
      -(Real.sqrt D-2*|d|) * (|d|/(2*Real.sqrt D)) := by
    field_simp
    nlinarith only [sq_abs d]
  rw [show angularD d y w=D from rfl,h1,abs_mul,abs_neg,
    abs_of_nonneg (by positivity : 0≤ |d|/(2*Real.sqrt D))]
  exact mul_le_mul (sqrt_error hp.le hq hd) hr (by positivity) (by positivity)


theorem near_end {s q : ℝ} (hs : |s|≠1) (hq : 0<q) (h : bdry s ≤ 4*q) :
    1 ≤ 2*Real.sqrt q*charge s := by
  have hb := Real.sqrt_pos.mpr (bdry_pos hs)
  have ht : Real.sqrt (bdry s) ≤ 2*Real.sqrt q := by
    rw [Real.sqrt_le_iff,mul_pow,Real.sq_sqrt hq.le]
    exact ⟨by positivity,by linarith⟩
  unfold charge
  rw [mul_add,mul_one]
  have ha : 1 ≤ 2*Real.sqrt q*(Real.sqrt (bdry s))⁻¹ := by
    rw [← div_eq_mul_inv,le_div_iff₀ hb,one_mul]
    exact ht
  linarith [Real.sqrt_nonneg q]

theorem raw_delta {q s t v w : ℝ} (hq : 0<q) (hq' : q≤1) (hs : |s|≤2) (ht : |t|≤2)
    (hs' : |s|≠1) (ht' : |t|≠1) (hv : |v|≤1) (hw : |w|≤1) :
    |rawAngle q s t v w - baseAngle (s,t)| ≤ 20*Real.sqrt q*(charge s*charge t) := by
  have h0 : 0≤20*Real.sqrt q*(charge s*charge t) :=
    mul_nonneg (by positivity) (mul_nonneg (charge_nn s) (charge_nn t))
  have hor : |rawAngle q s t v w - baseAngle (s,t)| ≤ 3 := by
    have h1 : 0≤baseAngle (s,t) ∧ baseAngle (s,t)≤2 := by
      unfold baseAngle
      by_cases hp : (s,t) ∈ slab ×ˢ slab
      · rw [indicator_of_mem hp]
        dsimp only
        exact ⟨by positivity,by linarith [abs_sub s t]⟩
      rw [indicator_of_notMem hp]
      norm_num
    unfold rawAngle
    have h2 := weight_mem (s-t) (transverse q s v) (transverse q t w)
    exact abs_le.mpr ⟨by linarith,by linarith⟩
  have hs1 := le_mul_of_one_le_right (charge_nn s) (charge_ge t)
  have ht1 := le_mul_of_one_le_left (charge_nn t) (charge_ge s)
  by_cases he : bdry s ≤ 4*q
  · apply hor.trans
    linarith only [near_end hs' hq he,mul_le_mul_of_nonneg_left hs1 (Real.sqrt_nonneg q)]
  by_cases he' : bdry t ≤ 4*q
  · apply hor.trans
    linarith only [near_end ht' hq he',mul_le_mul_of_nonneg_left ht1 (Real.sqrt_nonneg q)]
  have hS := stable_inside hq hq' hs hv (lt_of_not_ge he)
  have hT := stable_inside hq hq' ht hw (lt_of_not_ge he')
  rcases lt_or_gt_of_ne hs' with hsi|hso
  · rcases lt_or_gt_of_ne ht' with hti|hto
    · have hp : (s,t)∈slab ×ˢ slab := ⟨Ioo_subset_Ioc_self (abs_lt.mp hsi),
          Ioo_subset_Ioc_self (abs_lt.mp hti)⟩
      rw [rawAngle,baseAngle,indicator_of_mem hp]
      have hb := bdry_pos ht'
      refine (weight_error hq (bdry_pos hs') (hS.1 hsi.le)
        (lt_of_lt_of_le (by positivity) (hT.1 hti.le))
        (D_error hq hq' hs ht (transverse_error hq hq' hs hv) (transverse_error hq hq' ht hw))).trans ?_
      have h1 : (Real.sqrt (bdry s))⁻¹ ≤ charge s := le_add_of_nonneg_left zero_le_one
      exact mul_le_mul (by gcongr; norm_num) (h1.trans hs1) (by positivity) (by positivity)
    have hp : (s,t)∉slab ×ˢ slab := fun h => hto.not_ge (abs_le.mpr (Ioc_subset_Icc_self h.2))
    have hn := not_lt.mpr (hT.2 hto)
    simpa only [rawAngle,baseAngle,indicator_of_notMem hp,weight,hn,and_false,
      if_false,sub_zero,abs_zero] using h0
  have hp : (s,t)∉slab ×ˢ slab := fun h => hso.not_ge (abs_le.mpr (Ioc_subset_Icc_self h.1))
  have hn := not_lt.mpr (hS.2 hso)
  simpa only [rawAngle,baseAngle,indicator_of_notMem hp,weight,hn,false_and,
    if_false,sub_zero,abs_zero] using h0


abbrev slabLaw := plane.restrict (slab ×ˢ slab)
def angAvg (q : ℝ) (p : ℝ×ℝ) :=
  (∫ x, rawAngle q p.1 p.2 x.1 x.2 ∂slabLaw)/4

instance : IsFiniteMeasure slabLaw := by
  unfold slabLaw plane
  rw [← Measure.prod_restrict]
  unfold slab
  infer_instance

theorem slab_mass : slabLaw.real univ = 4 := by
  simp only [slabLaw,plane,slab,Measure.real,Measure.restrict_apply_univ,
    Measure.prod_prod,Real.volume_Ioc,ENNReal.toReal_mul]
  norm_num

theorem slab_meas : MeasurableSet (slab ×ˢ slab) := measurableSet_Ioc.prod measurableSet_Ioc

theorem slab_ae : ∀ᵐ x : ℝ×ℝ ∂slabLaw, |x.1|≤1 ∧ |x.2|≤1 := by
  exact ae_restrict_of_forall_mem slab_meas fun _ h =>
    ⟨abs_le.mpr (Ioc_subset_Icc_self h.1),abs_le.mpr (Ioc_subset_Icc_self h.2)⟩

theorem raw_meas {α : Type*} [MeasurableSpace α] {q s t v w : α → ℝ}
    (hq : Measurable q) (hs : Measurable s) (ht : Measurable t) (hv : Measurable v)
    (hw : Measurable w) :
    Measurable (fun x => rawAngle (q x) (s x) (t x) (v x) (w x)) := by
  unfold rawAngle weight
  apply Measurable.ite
  · have ht1 : Measurable (fun x => transverse (q x) (s x) (v x)) := by unfold transverse; fun_prop
    have ht2 : Measurable (fun x => transverse (q x) (t x) (w x)) := by unfold transverse; fun_prop
    exact (measurableSet_lt measurable_const ht1).inter (measurableSet_lt measurable_const ht2)
  · unfold angularD transverse
    fun_prop
  exact measurable_const

theorem ang_meas {α : Type*} [MeasurableSpace α] {q : α → ℝ} {p : α → ℝ×ℝ}
    (hq : Measurable q) (hp : Measurable p) : Measurable (fun x => angAvg (q x) (p x)) := by
  unfold angAvg
  apply Measurable.div_const
  apply StronglyMeasurable.measurable
  apply StronglyMeasurable.integral_prod_right
  apply Measurable.stronglyMeasurable
  unfold Function.uncurry
  apply raw_meas <;> fun_prop

theorem raw_bound (q s t v w : ℝ) : ‖rawAngle q s t v w‖ ≤ 1 := by
  have h := weight_mem (s-t) (transverse q s v) (transverse q t w)
  rw [Real.norm_eq_abs,rawAngle,abs_of_nonneg h.1]
  exact h.2

theorem ang_bound (q s t : ℝ) : |angAvg q (s,t)| ≤ 1 := by
  have h := norm_integral_le_of_norm_le_const (μ:=slabLaw)
    (f:=fun x => rawAngle q s t x.1 x.2)
    (Eventually.of_forall fun _ => raw_bound ..)
  rw [slab_mass,Real.norm_eq_abs] at h
  unfold angAvg
  rw [abs_div]
  norm_num
  linarith

theorem ang_support {q s t : ℝ} (hq : 0<q) (hne : angAvg q (s,t) ≠ 0) :
    abs (|s|-q/2) ≤ 1 ∧ abs (|t|-q/2) ≤ 1 := by
  by_contra h
  apply hne
  unfold angAvg
  rw [div_eq_zero_iff]
  left
  apply integral_eq_zero_of_ae
  filter_upwards [slab_ae] with x hx
  unfold rawAngle weight
  split
  · rename_i hy
    exact (h ⟨transverse_window hq hx.1 hy.1,transverse_window hq hx.2 hy.2⟩).elim
  rfl

theorem ang_delta {q s t : ℝ} (hq : 0<q) (hq' : q≤1) (hs : |s|≤2) (ht : |t|≤2)
    (hs' : |s|≠1) (ht' : |t|≠1) :
    |angAvg q (s,t) - baseAngle (s,t)| ≤ 20*Real.sqrt q*(charge s*charge t) := by
  let f (x : ℝ×ℝ) := rawAngle q s t x.1 x.2
  have hi : Integrable f slabLaw := by
    apply (integrable_const (μ:=slabLaw) (1:ℝ)).mono'
    · exact (raw_meas measurable_const measurable_const measurable_const
        measurable_fst measurable_snd).aestronglyMeasurable
    exact Eventually.of_forall fun _ => raw_bound ..
  have h := norm_integral_le_of_norm_le_const (μ:=slabLaw)
    (f:=fun x => f x-baseAngle (s,t)) (C:=20*Real.sqrt q*(charge s*charge t))
  have he := h (by
    filter_upwards [slab_ae] with x hx
    rw [Real.norm_eq_abs]
    exact raw_delta hq hq' hs ht hs' ht' hx.1 hx.2)
  rw [integral_sub hi (integrable_const _),integral_const,slab_mass,smul_eq_mul,
    Real.norm_eq_abs] at he
  change |(∫ x, f x ∂slabLaw)/4-baseAngle (s,t)| ≤ _
  exact abs_le.mpr ⟨by linarith [(abs_le.mp he).1],by linarith [(abs_le.mp he).2]⟩

end
end Jellium.Insertion
#print axioms Jellium.Insertion.ang_delta
