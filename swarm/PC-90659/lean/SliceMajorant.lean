import SliceEdge
open MeasureTheory Filter Set
open scoped Topology ComplexConjugate
namespace Jellium.Insertion
open RingSharp
noncomputable section
set_option maxHeartbeats 2500000
set_option maxRecDepth 4000

/- A common longitudinal weight for both shifts of the balls.
   Each translate of wall has a finite integral independent of q. -/
def pulse : ℝ → ℝ := (Icc (0:ℝ) 2).indicator (fun s => 1+s^(-(3/4:ℝ)))
def wall (s : ℝ) := pulse s + pulse (-s)
def envelope (q s : ℝ) := wall s + wall (s-1) + wall (s-(-1)) +
  wall (s-q/2) + wall (s-(-(q/2)))
def envelopeCost := 5*(∫ s : ℝ, wall s)
def freqCap (u : ℝ) := if u≤1 then u^(-(1/4:ℝ)) else u^(-(3/4:ℝ))
def shiftCap (q : ℝ) := if q≤1 then Real.sqrt q else (Real.sqrt q)⁻¹

theorem pulse_nn (s : ℝ) : 0≤pulse s := by
  by_cases h : s∈Icc (0:ℝ) 2
  · rw [pulse,indicator_of_mem h]
    exact add_nonneg zero_le_one (Real.rpow_nonneg h.1 _)
  simp [pulse,h]

theorem wall_nn (s : ℝ) : 0≤wall s := add_nonneg (pulse_nn _) (pulse_nn _)
theorem wall_dom {s : ℝ} (hs : |s|≤2) : 1+|s| ^ (-(3/4:ℝ)) ≤ wall s := by
  unfold wall
  rcases le_total 0 s with h|h
  · have he : s∈Icc (0:ℝ) 2 := ⟨h,(abs_le.mp hs).2⟩
    apply le_trans _ (le_add_of_nonneg_right (pulse_nn _))
    rw [abs_of_nonneg h,pulse,indicator_of_mem he]
  have he : -s∈Icc (0:ℝ) 2 := ⟨neg_nonneg.mpr h,by linarith [(abs_le.mp hs).1]⟩
  apply le_trans _ (le_add_of_nonneg_left (pulse_nn _))
  rw [abs_of_nonpos h,pulse,indicator_of_mem he]

theorem wall_one {s : ℝ} (hs : |s|≤2) : 1 ≤ wall s :=
  le_trans (le_add_of_nonneg_right (by positivity)) (wall_dom hs)

theorem pulse_int : Integrable pulse := by
  rw [pulse,integrable_indicator_iff measurableSet_Icc]
  apply Integrable.add (integrable_const _)
  exact (integrableOn_Icc_iff_integrableOn_Ioo ..).mpr
    ((intervalIntegral.integrableOn_Ioo_rpow_iff (by norm_num : (0:ℝ)<2)).mpr (by norm_num))

theorem wall_int : Integrable wall := pulse_int.add pulse_int.comp_neg

theorem envelope_int (q : ℝ) : Integrable (envelope q) :=
  (((wall_int.add (wall_int.comp_sub_right 1)).add
    (wall_int.comp_sub_right (-1))).add (wall_int.comp_sub_right (q/2))).add
      (wall_int.comp_sub_right (-(q/2)))

theorem envelope_mass (q : ℝ) : (∫ s, envelope q s) = envelopeCost := by
  have a := wall_int.comp_sub_right 1
  have b := wall_int.comp_sub_right (-1)
  have c := wall_int.comp_sub_right (q/2)
  have d := wall_int.comp_sub_right (-(q/2))
  have h1 : Integrable (fun x => wall x + wall (x-1)) := wall_int.add a
  have h2 : Integrable (fun x => wall x + wall (x-1) + wall (x-(-1))) := h1.add b
  have h3 : Integrable (fun x => wall x + wall (x-1) + wall (x-(-1))+wall (x-q/2)) := h2.add c
  unfold envelope envelopeCost
  rw [integral_add h3 d,integral_add h2 c,integral_add h1 b,integral_add wall_int a]
  simp_rw [integral_sub_right_eq_self]
  ring

theorem envelope_nn (q s : ℝ) : 0≤envelope q s :=
  add_nonneg (add_nonneg (add_nonneg (add_nonneg (wall_nn _) (wall_nn _)) (wall_nn _))
    (wall_nn _)) (wall_nn _)

theorem envelope_wall (q s : ℝ) : wall s ≤ envelope q s := by
  unfold envelope
  linarith [wall_nn (s-1),wall_nn (s-(-1)),wall_nn (s-q/2),wall_nn (s-(-(q/2)))]

theorem envelope_support {s q : ℝ} (h : abs (|s|-q/2) ≤ 1) : 1≤envelope q s := by
  unfold envelope
  have h1 := wall_nn s
  have h2 := wall_nn (s-1)
  have h3 := wall_nn (s-(-1))
  rcases le_total 0 s with hs|hs
  · rw [abs_of_nonneg hs] at h
    linarith [wall_one (h.trans (by norm_num : (1:ℝ)≤2)),wall_nn (s-(-(q/2)))]
  rw [abs_of_nonpos hs,show -s-q/2=-(s-(-(q/2))) by ring,abs_neg] at h
  linarith [wall_one (h.trans (by norm_num : (1:ℝ)≤2)),wall_nn (s-q/2)]

theorem envelope_charge {s : ℝ} (hs : |s|≤2) (hs' : |s|≠1) (q : ℝ) :
    charge s ≤ envelope q s := by
  have hb : bdry s ≤ 1 := by
    unfold bdry
    exact abs_le.mpr ⟨by linarith [abs_nonneg s],by linarith⟩
  have ht : charge s ≤ 1+(bdry s)^(-(3/4:ℝ)) := by
    rw [charge,Real.sqrt_eq_rpow,← Real.rpow_neg (bdry_pos hs').le]
    exact add_le_add (by rfl) (Real.rpow_le_rpow_of_exponent_ge (bdry_pos hs') hb (by norm_num))
  apply ht.trans
  have h := wall_nn (s-q/2)
  have h' := wall_nn (s-(-(q/2)))
  unfold envelope bdry at *
  rcases le_total 0 s with h0|h0
  · rw [abs_of_nonneg h0] at hb ⊢
    linarith [wall_dom (hb.trans (by norm_num : (1:ℝ)≤2)),wall_nn s,wall_nn (s-(-1))]
  rw [abs_of_nonpos h0,show -s-1=-(s-(-1)) by ring,abs_neg] at hb ⊢
  linarith [wall_dom (hb.trans (by norm_num : (1:ℝ)≤2)),wall_nn s,wall_nn (s-1)]


theorem freqCap_nn {u : ℝ} (hu : 0<u) : 0≤freqCap u := by unfold freqCap; split <;> positivity
theorem shiftCap_nn (q : ℝ) : 0≤shiftCap q := by unfold shiftCap; split <;> positivity

theorem tail_int : Integrable (fun u => (freqCap u)^2) ray ∧
    Integrable (fun q => shiftCap q/q) ray := by
  let f : ℝ → ℝ := fun t => if t≤1 then t^(-(1/2:ℝ)) else t^(-(3/2:ℝ))
  have hf : Integrable f ray := by
    have h1 : IntegrableOn f (Ioc (0:ℝ) 1) := by
      refine ((intervalIntegrable_iff_integrableOn_Ioc_of_le zero_le_one).mp
        (intervalIntegral.intervalIntegrable_rpow' (by norm_num : (-1:ℝ) < -(1/2:ℝ)))).congr_fun ?_
        measurableSet_Ioc
      intro t ht
      exact (if_pos ht.2).symm
    have h2 : IntegrableOn f (Ioi (1:ℝ)) := by
      refine (integrableOn_Ioi_rpow_of_lt (by norm_num : -(3/2:ℝ) < -1)
        zero_lt_one).congr_fun ?_ measurableSet_Ioi
      intro t ht
      exact (if_neg (not_le.mpr ht)).symm
    exact (h1.union h2).mono_set (by
      intro x hx
      rcases le_or_gt x 1 with h|h
      · exact Or.inl ⟨hx,h⟩
      exact Or.inr h)
  constructor
  · refine hf.congr ?_
    apply ae_restrict_of_forall_mem measurableSet_Ioi
    intro u hu
    change 0<u at hu
    change f u = (freqCap u)^2
    unfold f freqCap
    split <;> rw [← Real.rpow_mul_natCast hu.le] <;> norm_num
  refine hf.congr ?_
  apply ae_restrict_of_forall_mem measurableSet_Ioi
  intro q hq
  change 0<q at hq
  change f q = shiftCap q/q
  unfold f shiftCap
  split
  · rw [Real.sqrt_eq_rpow,show -(1/2:ℝ)=(1/2:ℝ)-1 by norm_num,Real.rpow_sub hq,Real.rpow_one]
  rw [Real.sqrt_eq_rpow,← Real.rpow_neg hq.le,
    show -(3/2:ℝ)=-(1/2:ℝ)-1 by norm_num,Real.rpow_sub hq,Real.rpow_one]


theorem Fs_norm (u s : ℝ) : ‖Fs u s‖ = |s|/(s^2+u^2) := by
  rw [Fs,norm_div,norm_pow,Complex.sq_norm,Complex.norm_real,Real.norm_eq_abs]
  simp [gap,center,Complex.normSq_apply,sq]

theorem Fs_max {u : ℝ} (hu : 0<u) (s : ℝ) : ‖Fs u s‖ ≤ (max |s| u)⁻¹ := by
  have hp : 0<max |s| u := lt_of_lt_of_le hu (le_max_right _ _)
  rw [Fs_norm,← one_div,div_le_div_iff₀ (by positivity) hp,one_mul]
  have h := mul_le_mul_of_nonneg_right (le_max_left |s| u) hp.le
  apply h.trans
  rcases le_total |s| u with hs|hs
  · rw [max_eq_right hs]
    nlinarith [sq_nonneg s]
  rw [max_eq_left hs,← sq,sq_abs]
  nlinarith [sq_nonneg u]

theorem Fs_interp {u s a b : ℝ} (hu : 0<u) (hs : 0 < |s|)
    (ha : 0≤a) (hb : 0≤b) (hab : a+b=1) :
    ‖Fs u s‖ ≤ |s| ^ (-a) * u^(-b) := by
  refine (Fs_max hu s).trans ?_
  have h : 0<max |s| u := lt_of_lt_of_le hu (le_max_right _ _)
  have he : (max |s| u)⁻¹=(max |s| u)^(-a)*(max |s| u)^(-b) := by
    rw [← Real.rpow_add h,← neg_add,hab,Real.rpow_neg_one]
  rw [he]
  exact mul_le_mul (Real.rpow_le_rpow_of_nonpos hs (le_max_left _ _) (neg_nonpos.mpr ha))
    (Real.rpow_le_rpow_of_nonpos hu (le_max_right _ _) (neg_nonpos.mpr hb)) (by positivity)
    (by positivity)

theorem freqCap_large {u : ℝ} (h : 1<u) (s : ℝ) : ‖Fs u s‖ ≤ freqCap u := by
  have hu : 0<u := by linarith
  refine (Fs_max hu s).trans ?_
  rw [← one_div]
  apply (one_div_le_one_div_of_le hu (le_max_right |s| u)).trans
  rw [one_div,freqCap,if_neg (not_le.mpr h),← Real.rpow_neg_one]
  exact Real.rpow_le_rpow_of_exponent_le h.le (by norm_num)

theorem freqCap_small {u : ℝ} (hu : 0<u) (h : u≤1) : 1≤freqCap u := by
  rw [freqCap,if_pos h]
  exact Real.one_le_rpow_of_pos_of_le_one_of_nonpos hu h (by norm_num)

theorem Fs_wall {u s : ℝ} (hu : 0<u) (hs : |s|≤2) :
    ‖Fs u s‖ ≤ freqCap u * wall s := by
  rcases le_or_gt u 1 with h|h
  · by_cases he : 0 < |s|
    · rw [freqCap,if_pos h,mul_comm]
      apply (Fs_interp hu he (show (0:ℝ)≤3/4 by norm_num)
        (show (0:ℝ)≤1/4 by norm_num) (by norm_num)).trans
      apply mul_le_mul_of_nonneg_right _ (by positivity)
      linarith [wall_dom hs]
    have hs0 := abs_nonpos_iff.mp (not_lt.mp he)
    rw [hs0,Fs_norm,abs_zero,zero_div]
    exact mul_nonneg (freqCap_nn hu) (wall_nn _)
  exact (freqCap_large h s).trans (le_mul_of_one_le_right (freqCap_nn hu) (wall_one hs))

theorem Fs_charge {u s : ℝ} (hu : 0<u) (hs : |s|≤2) (hs' : |s|≠1) (q : ℝ) :
    charge s * ‖Fs u s‖ ≤ 4*freqCap u*envelope q s := by
  have h0 := freqCap_nn hu
  have h1 := envelope_nn q s
  rcases le_or_gt |s| (1/2) with he|he
  · have h : 1/2 ≤ Real.sqrt (bdry s) := by
      apply (Real.le_sqrt (by norm_num) (abs_nonneg _)).mpr
      linarith [neg_le_abs (|s|-1)]
    have hc : charge s ≤ 4 := by
      unfold charge
      linarith [one_div_le_one_div_of_le (by norm_num : (0:ℝ)<1/2) h,
        one_div (Real.sqrt (bdry s))]
    rw [mul_assoc]
    exact mul_le_mul hc ((Fs_wall hu hs).trans (mul_le_mul_of_nonneg_left (envelope_wall _ _) h0))
      (norm_nonneg _) (by norm_num)
  have hh : ‖Fs u s‖≤4*freqCap u := by
    rcases le_or_gt u 1 with h|h
    · refine (Fs_max hu s).trans ?_
      have ht := le_trans he.le (le_max_left |s| u)
      rw [← one_div]
      refine (one_div_le_one_div_of_le (by norm_num : (0:ℝ)<1/2) ht).trans ?_
      linarith [freqCap_small hu h]
    linarith [freqCap_large h s]
  rw [mul_comm (charge s)]
  exact mul_le_mul hh (envelope_charge hs hs' q) (charge_nn _) (by positivity)


theorem Fs_far {u s : ℝ} (hu : 0<u) (hs : 1 < |s|) :
    ‖Fs u s‖ ≤ |s| ^ (-(1/4:ℝ)) * freqCap u := by
  have hp : 0 < |s| := by linarith
  rcases le_or_gt u 1 with h|h
  · apply (Fs_max hu s).trans
    apply le_trans _ (le_mul_of_one_le_right (by positivity) (freqCap_small hu h))
    rw [← Real.rpow_neg_one]
    apply (Real.rpow_le_rpow_of_nonpos hp (le_max_left _ _) (by norm_num : (-1:ℝ)≤0)).trans
    exact Real.rpow_le_rpow_of_exponent_le hs.le (by norm_num)
  rw [freqCap,if_neg (not_le.mpr h)]
  exact Fs_interp hu hp (by norm_num) (by norm_num) (by norm_num)

theorem Fs_shift {u s q : ℝ} (hu : 0<u) (hq : 0<q) (hs : abs (|s|-q/2)≤1) :
    q^(1/4:ℝ)*‖Fs u s‖ ≤ 4*freqCap u*envelope q s := by
  have h4 : (4:ℝ)^(1/4:ℝ)≤4 :=
    Real.rpow_le_self_of_one_le (by norm_num) (by norm_num)
  have h0 := (abs_le.mp hs).1
  rcases le_or_gt |s| 1 with h|h
  · have hp : q^(1/4:ℝ)≤4 :=
      (Real.rpow_le_rpow hq.le (by linarith) (by norm_num : (0:ℝ)≤1/4)).trans h4
    rw [mul_assoc (4:ℝ)]
    have hb := Fs_wall hu (le_trans h (by norm_num : (1:ℝ)≤2))
    exact mul_le_mul hp (hb.trans (mul_le_mul_of_nonneg_left (envelope_wall _ _) (freqCap_nn hu)))
      (norm_nonneg _) (by norm_num)
  have h1 : 0 < |s| := by linarith
  have hp : q^(1/4:ℝ)≤4*|s| ^ (1/4:ℝ) := by
    apply (Real.rpow_le_rpow hq.le (by linarith : q≤4*|s|) (by norm_num : (0:ℝ)≤1/4)).trans
    rw [Real.mul_rpow (by norm_num) h1.le]
    exact mul_le_mul_of_nonneg_right h4 (by positivity)
  have hf := freqCap_nn hu
  apply (mul_le_mul hp (Fs_far hu h) (norm_nonneg _) (by positivity)).trans
  rw [Real.rpow_neg h1.le,← mul_assoc, mul_assoc (4:ℝ),mul_inv_cancel₀ (by positivity),mul_one]
  exact le_mul_of_one_le_right (by positivity) (envelope_support hs)

end
end Jellium.Insertion
#print axioms Jellium.Insertion.Fs_shift
#print axioms Jellium.Insertion.Fs_charge
#print axioms Jellium.Insertion.tail_int
