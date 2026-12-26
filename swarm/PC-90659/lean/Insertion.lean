import RadialInsertion
/- The full logarithmic coefficient of any insertion with the weighted L¹
   matching specified in Profile. The application of Profile to the
   physical first-order polarization is proved on paper, Section 7. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Jellium.Insertion
open RingSharp
noncomputable section
set_option maxHeartbeats 1300000

def diff (P : ℝ×ℝ → ℝ) (p : ℝ×ℝ) := (P p-unit p.1*longS p.2)/p.1

def Profile (P : ℝ×ℝ → ℝ) : Prop := Measurable P ∧ Integrable (diff P) quadrant

def full (P : ℝ×ℝ → ℝ) (k : ℝ) (p : ℝ×ℝ) :=
  kernel k p.1 (finiteMomentumResponse (p.1/2) p.2) * P p

def insertion (P : ℝ×ℝ → ℝ) (rs : ℝ) :=
  (12*gmbAlpha*rs/Real.pi^4) * ∫ p,full P (screeningParameter rs) p ∂quadrant

theorem kernel_upper {q k v : ℝ} (hq : 0<q) (hk : 0<k) (hv : 0≤v) (hv' : v≤2) :
    |kernel k q v| ≤ 2/q := by
  unfold kernel
  rw [abs_of_nonneg (by positivity),div_le_div_iff₀ (by positivity) hq]
  nlinarith only [mul_le_mul_of_nonneg_left hv' (sq_nonneg q),mul_nonneg hk.le hv]

theorem kernel_diff {q k v w : ℝ} (hq : 0<q) (hk : 0<k) (hv : 0≤v) (hw : 0≤w) :
    |kernel k q v-kernel k q w| ≤ |v-w|/q := by
  have h₁ : 0<q^2+k*v := by positivity
  have h₂ : 0<q^2+k*w := by positivity
  have he : kernel k q v-kernel k q w=q^3*(v-w)/((q^2+k*v)*(q^2+k*w)) := by
    unfold kernel
    field_simp
    <;> ring
  rw [he,abs_div,abs_mul,abs_of_pos (pow_pos hq 3),abs_of_pos (mul_pos h₁ h₂),
    div_le_div_iff₀ (mul_pos h₁ h₂) hq]
  have h : q^2*q^2 ≤ (q^2+k*v)*(q^2+k*w) := mul_le_mul
    (le_add_of_nonneg_right (by positivity)) (le_add_of_nonneg_right (by positivity))
    (sq_nonneg _) h₁.le
  exact le_trans (le_of_eq (by ring : q^3*|v-w| * q = |v-w| * (q^2*q^2)))
    (mul_le_mul_of_nonneg_left h (abs_nonneg _))

def fee (P : ℝ×ℝ → ℝ) (p : ℝ×ℝ) := 2*|diff P p|+25*(unit p.1*|longS p.2|)

theorem price {u q k : ℝ} (hu : 0<u) (hq : 0<q) (hk : 0<k) (P : ℝ×ℝ → ℝ) :
    |full P k (q,u)-flat k (q,u)| ≤ fee P (q,u) := by
  let L := finiteMomentumResponse (q/2) u
  let f := gmbRingKernel u
  have hL : 0≤L := finiteMomentumResponse_nonneg (half_pos hq) u
  have hf : 0≤f := (gmbRingKernel_pos hu).le
  have he : full P k (q,u)-flat k (q,u)=
      kernel k q L*(P (q,u)-unit q*longS u)+
        (kernel k q L-kernel k q f)*(unit q*longS u) := by
    unfold full flat L f; dsimp only; ring
  rw [he]
  apply (abs_add_le _ _).trans
  apply add_le_add
  · change _ ≤ 2*|(P (q,u)-unit q*longS u)/q|
    rw [abs_mul,abs_div,abs_of_pos hq]
    exact (mul_le_mul_of_nonneg_right
      (kernel_upper hq hk hL (finiteMomentumResponse_le_two (half_pos hq) u))
      (abs_nonneg _)).trans_eq (by ring)
  change _ ≤ 25*(unit q*|longS u|)
  by_cases hh : q≤1
  · have hq' : q∈Ioc (0:ℝ) 1 := ⟨hq,hh⟩
    rw [unit,indicator_of_mem hq',one_mul,one_mul,abs_mul]
    apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
    refine (kernel_diff hq hk hL hf).trans ((div_le_iff₀ hq).mpr ?_)
    have h := response_diff (half_pos hq) (by linarith) hu
    refine h.trans ((mul_le_of_le_one_right (by positivity)
      (inv_le_one_of_one_le₀ (le_add_of_nonneg_right (sq_nonneg _)))).trans ?_)
    nlinarith only [mul_le_of_le_one_right hq.le hh]
  have hq' : q∉Ioc (0:ℝ) 1 := fun h => hh h.2
  simp [unit,indicator_of_notMem hq']

theorem fee_int {P : ℝ×ℝ → ℝ} (hp : Profile P) : Integrable (fee P) quadrant :=
  (hp.2.abs.const_mul 2).add ((unit_int.mul_prod intS.abs).const_mul 25)

theorem err_int {P : ℝ×ℝ → ℝ} (hp : Profile P) {k : ℝ} (hk : 0<k) :
    Integrable (fun p => full P k p-flat k p) quadrant := by
  have h₁ := hp.1
  have h₂ : Measurable (fun p : ℝ×ℝ => finiteMomentumResponse (p.1/2) p.2) :=
    finiteMomentumResponse_measurable.comp (by exact (measurable_fst.div_const (2:ℝ)).prodMk measurable_snd)
  have hm : Measurable (full P k) := by unfold full kernel; fun_prop
  refine (fee_int hp).mono' (hm.sub (flat_meas k)).aestronglyMeasurable ?_
  filter_upwards [quadrant_ae] with p hh
  exact price hh.2 hh.1 hk P

theorem full_int {P : ℝ×ℝ → ℝ} (hp : Profile P) {k : ℝ} (hk : 0<k) :
    Integrable (full P k) quadrant :=
  ((err_int hp hk).add (flat_int hk)).congr (Eventually.of_forall fun p => sub_add_cancel _ _)

theorem full_bound {P : ℝ×ℝ → ℝ} (hp : Profile P) {k : ℝ} (hk : 0<k) (hk' : k≤1) :
    |(∫ p,full P k p ∂quadrant)+Real.log k/2*momentI| ≤
      (∫ p,fee P p ∂quadrant)+sCost := by
  have h : |(∫ p,full P k p ∂quadrant)-(∫ p,flat k p ∂quadrant)|≤(∫ p,fee P p ∂quadrant) := by
    rw [← integral_sub (full_int hp hk) (flat_int hk),← Real.norm_eq_abs]
    refine norm_integral_le_of_norm_le (fee_int hp) ?_
    filter_upwards [quadrant_ae] with p hh
    exact price hh.2 hh.1 hk P
  have H := flat_bound hk hk'
  obtain ⟨h₁,h₂⟩ := abs_le.mp h
  obtain ⟨h₃,h₄⟩ := abs_le.mp H
  exact abs_le.mpr ⟨by linarith only [h₁,h₃],by linarith only [h₂,h₄]⟩

def insCost (P : ℝ×ℝ → ℝ) :=
  (12*gmbAlpha/Real.pi^4)*((∫ p,fee P p ∂quadrant)+sCost)+
    |gmbInsertionLambda*Real.log (4*gmbAlpha/Real.pi)|

theorem insertion_estimate {P : ℝ×ℝ → ℝ} (hp : Profile P) {rs : ℝ} (hr : 0<rs)
    (hu : screeningParameter rs≤1) :
    |insertion P rs-gmbInsertionLambda*rs*Real.log rs|≤ insCost P*rs := by
  let b := 4*gmbAlpha/Real.pi
  let k := screeningParameter rs
  have hb : 0<b := by unfold b gmbAlpha; positivity
  have hk : 0<k := screeningParameter_pos hr
  have ht : Real.log k = Real.log b+Real.log rs := Real.log_mul hb.ne' hr.ne'
  have he : -(12*gmbAlpha/Real.pi^4)*(momentI/2)=gmbInsertionLambda := by
    unfold momentI gmbInsertionLambda
    field_simp
    <;> ring
  have E : insertion P rs-gmbInsertionLambda*rs*Real.log rs =
      ((12*gmbAlpha/Real.pi^4)*rs)*((∫ p,full P k p ∂quadrant)+Real.log k/2*momentI)+
        gmbInsertionLambda*Real.log b*rs := by
    rw [ht,← he]
    unfold insertion k
    ring
  rw [E]
  apply (abs_add_le _ _).trans
  rw [abs_mul,abs_of_pos (by unfold gmbAlpha; positivity : 0<12*gmbAlpha/Real.pi^4*rs),
      abs_mul (gmbInsertionLambda*_) rs,abs_of_pos hr]
  apply (add_le_add (mul_le_mul_of_nonneg_left (full_bound hp hk hu)
    (by unfold gmbAlpha; positivity : 0≤12*gmbAlpha/Real.pi^4*rs)) le_rfl).trans_eq
  unfold insCost b; ring

end
end Jellium.Insertion
#print axioms Jellium.Insertion.insertion_estimate

