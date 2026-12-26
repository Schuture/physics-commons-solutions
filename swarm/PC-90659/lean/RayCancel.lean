import RayGeometry

open MeasureTheory Set Filter
open scoped RealInnerProductSpace

namespace Jellium.Ray
noncomputable section
set_option maxHeartbeats 1800000

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {n v k l : E} {x r t s T δ : ℝ}

def majorant (r T a b c : ℝ) (x : ℝ) :=
  (Ioc 0 r).indicator (fun _ => (2+8*T)*r) x +
    (strip r a).indicator (fun _ => (1:ℝ)) x +
    (strip r b).indicator (fun _ => (1:ℝ)) x +
    (strip r c).indicator (fun _ => (1:ℝ)) x

lemma strip_int (r a : ℝ) :
    Integrable ((strip r a).indicator (fun _ => (1:ℝ))) :=
  (integrable_indicator_iff measurableSet_Icc).mpr (integrableOn_const (by simp [Real.volume_Icc,Real.volume_Ioc]))

lemma strip_size (r a : ℝ) :
    (∫ x, (strip r a).indicator (fun _ => (1:ℝ)) x) = 10*r^2 := by
  unfold strip
  rw [integral_indicator_const _ measurableSet_Icc,Real.volume_real_Icc,smul_eq_mul,mul_one]
  rw [show a + 5*r^2 - (a-5*r^2) = 10*r^2 by ring,max_eq_left (by positivity)]

lemma majorant_int (r T a b c : ℝ) :
    Integrable (majorant r T a b c) := by
  have hi : Integrable ((Ioc 0 r).indicator (fun _ => (2+8*T)*r)) :=
    (integrable_indicator_iff measurableSet_Ioc).mpr (integrableOn_const (by simp [Real.volume_Icc,Real.volume_Ioc]))
  exact ((hi.add (strip_int r a)).add (strip_int r b)).add (strip_int r c)

lemma majorant_size (hr : 0≤r) (T a b c : ℝ) :
    (∫ x, majorant r T a b c x) = (32+8*T)*r^2 := by
  have hi : Integrable ((Ioc 0 r).indicator (fun _ => (2+8*T)*r)) :=
    (integrable_indicator_iff measurableSet_Ioc).mpr (integrableOn_const (by simp [Real.volume_Icc,Real.volume_Ioc]))
  have h1 := integral_add ((hi.add (strip_int r a)).add (strip_int r b)) (strip_int r c)
  have h2 := integral_add (hi.add (strip_int r a)) (strip_int r b)
  simp only [Pi.add_apply] at h1 h2
  unfold majorant
  rw [h1,h2,integral_add hi (strip_int r a),
    strip_size,strip_size,strip_size,integral_indicator_const _ measurableSet_Ioc,
    Real.volume_real_Ioc_of_le hr,smul_eq_mul]
  ring

def leftWeight (n v k l : E) (r t s δ : ℝ) :=
  (occ n v k l r).indicator (weight n v k l t s δ)

def flatWeight (n v k l : E) (t s δ : ℝ) :=
  (flat n v k l).indicator (fun _ => Real.exp (tangent n k l t s δ))

lemma left_int (n v k l : E) (r t s δ : ℝ) :
    Integrable (leftWeight n v k l r t s δ) := by
  apply (integrable_indicator_iff (meas_occ ..)).mpr
  have hw : Continuous (weight n v k l t s δ) := by unfold weight damp d; fun_prop
  exact (hw.integrableOn_Icc (a:=0) (b:=r)).mono_set (fun _ hx => Ioc_subset_Icc_self hx.1)

lemma flat_int (n v k l : E) (t s δ : ℝ) :
    Integrable (flatWeight n v k l t s δ) := by
  unfold flatWeight flat
  exact (integrable_indicator_iff measurableSet_Ioc).mpr (integrableOn_const (by simp [Real.volume_Icc,Real.volume_Ioc]))

lemma strip_pos (r a x : ℝ) : 0≤(strip r a).indicator (fun _ => (1:ℝ)) x :=
  indicator_nonneg (by intros; norm_num) x

lemma dominated (hn : ‖n‖ = 1) (hr : r≤1) (hv : ‖v‖ ≤ 2*r) (hw : ‖v+k‖ ≤ 2*r)
    (hk : ‖k‖ ≤ r) (hl : ‖l‖ ≤ r) (ht : 0≤t) (hs : 0≤s)
    (hk' : t*‖k‖≤T) (hl' : s*‖l‖≤T) (hδ : 0≤δ) (x : ℝ) :
    ‖leftWeight n v k l r t s δ x - flatWeight n v k l t s δ x‖ ≤
        majorant r T ⟪n,l⟫ ⟪n,v⟫ ⟪n,v+k⟫ x := by
  have hr0 := (norm_nonneg k).trans hk
  have hT := (mul_nonneg ht (norm_nonneg k)).trans hk'
  have h1 := strip_pos r ⟪n,l⟫ x
  have h2 := strip_pos r ⟪n,v⟫ x
  have h3 := strip_pos r ⟪n,v+k⟫ x
  have h0 : 0 ≤ (Ioc 0 r).indicator (fun _ => (2+8*T)*r) x :=
    indicator_nonneg (fun _ _ => by positivity) x
  have ha : leftWeight n v k l r t s δ x ∈ Icc (0:ℝ) 1 := by
    unfold leftWeight
    by_cases hh : x ∈ occ n v k l r
    · rw [indicator_of_mem hh]; exact weight_bound hn hr ht hs hδ hh
    rw [indicator_of_notMem hh]
    simp
  have hb : flatWeight n v k l t s δ x ∈ Icc (0:ℝ) 1 := by
    unfold flatWeight
    by_cases hh : x ∈ flat n v k l
    · rw [indicator_of_mem hh]
      exact ⟨(Real.exp_pos _).le,Real.exp_le_one_iff.mpr (tangent_nonpos ht hs hδ hh)⟩
    rw [indicator_of_notMem hh]
    simp
  have hbnd : |leftWeight n v k l r t s δ x - flatWeight n v k l t s δ x| ≤ 1 :=
    abs_le.mpr ⟨by linarith only [ha.1,hb.2],by linarith only [ha.2,hb.1]⟩
  rw [Real.norm_eq_abs]
  unfold majorant
  by_cases he1 : x ∈ strip r ⟪n,l⟫
  · rw [indicator_of_mem he1]; linarith only [h0,hbnd,h2,h3]
  by_cases he2 : x ∈ strip r ⟪n,v⟫
  · rw [indicator_of_mem he2]; linarith only [h0,hbnd,h1,h3]
  by_cases he3 : x ∈ strip r ⟪n,v+k⟫
  · rw [indicator_of_mem he3]; linarith only [h0,hbnd,h1,h2]
  have hiff : x ∈ occ n v k l r ↔ x ∈ flat n v k l := by
    by_cases h : x ∈ Ioc 0 r
    · exact agree hn h hl hv hw he1 he2 he3
    exact ⟨fun hx => (h hx.1).elim,fun hx => (h (flat_sub hn hl hx)).elim⟩
  unfold leftWeight flatWeight
  by_cases hx : x ∈ occ n v k l r
  · have hy := hiff.mp hx
    rw [indicator_of_mem hx,indicator_of_mem hy,indicator_of_mem hx.1]
    linarith only [weight_err hn hr hv hk hl ht hs hk' hl' hδ hx hy,h1,h2,h3]
  rw [indicator_of_notMem hx,indicator_of_notMem (mt hiff.mpr hx),sub_zero,abs_zero]
  linarith only [h0,h1,h2,h3]


lemma single (hn : ‖n‖ = 1) (hr : r≤1) (hv : ‖v‖ ≤ 2*r) (hw : ‖v+k‖ ≤ 2*r)
    (hk : ‖k‖ ≤ r) (hl : ‖l‖ ≤ r) (ht : 0≤t) (hs : 0≤s)
    (hk' : t*‖k‖≤T) (hl' : s*‖l‖≤T) (hδ : 0≤δ) :
    |(∫ x, leftWeight n v k l r t s δ x) - ∫ x, flatWeight n v k l t s δ x| ≤
       (32+8*T)*r^2 := by
  rw [← integral_sub (left_int ..) (flat_int ..),← Real.norm_eq_abs,
    ← majorant_size ((norm_nonneg k).trans hk) T ⟪n,l⟫ ⟪n,v⟫ ⟪n,v+k⟫]
  refine (norm_integral_le_integral_norm _).trans ?_
  exact integral_mono (((left_int ..).sub (flat_int ..)).norm)
     (majorant_int ..) (dominated hn hr hv hw hk hl ht hs hk' hl' hδ)

lemma flat_cancel (n k l : E) (t s δ : ℝ) :
    (∫ x, flatWeight n 0 k l t s δ x) = (∫ x, flatWeight n (l-k) k l t s δ x) := by
  unfold flatWeight flat
  rw [integral_indicator_const _ measurableSet_Ioc,integral_indicator_const _ measurableSet_Ioc,
    Real.volume_real_Ioc,Real.volume_real_Ioc,inner_zero_right,zero_add,sub_add_cancel,
    inner_sub_right,max_self,min_self,sub_zero]
  congr 2
  rcases le_total ⟪n,l⟫ ⟪n,k⟫ with h|h
  · rw [min_eq_left h,max_eq_left (sub_nonpos.mpr h),sub_zero]
  rw [min_eq_right h,max_eq_right (sub_nonneg.mpr h)]
  ring

/-- The weighted ray in U7.1, for arbitrary dimension. δ is the nonnegative
    gap floor. x is measured inward from the unit sphere. -/
theorem shift_cancellation (hn : ‖n‖ = 1) (hr : r≤1) (hk : ‖k‖ ≤ r) (hl : ‖l‖ ≤ r)
    (ht : 0≤t) (hs : 0≤s) (hk' : t*‖k‖≤T) (hl' : s*‖l‖≤T) (hδ : 0≤δ) :
    |∫ x, leftWeight n 0 k l r t s δ x - leftWeight n (l-k) k l r t s δ x| ≤
       64*(1+T)*r^2 := by
  have hr0 := (norm_nonneg k).trans hk
  have hT := (mul_nonneg ht (norm_nonneg k)).trans hk'
  have h1 := single hn hr (v:=0) (by simp; positivity) (by rw [zero_add];linarith)
    hk hl ht hs hk' hl' hδ
  have h2 := single hn hr (v:=l-k) ((norm_sub_le _ _).trans (by linarith))
     (by rw [sub_add_cancel]; linarith) hk hl ht hs hk' hl' hδ
  rw [←flat_cancel,abs_sub_comm] at h2
  rw [integral_sub (left_int ..) (left_int ..)]
  refine (abs_sub_le _ _ _).trans ((add_le_add h1 h2).trans ?_)
  linarith only [mul_nonneg hT (sq_nonneg r)]

end
end Jellium.Ray
#print axioms Jellium.Ray.flat_cancel
#print axioms Jellium.Ray.shift_cancellation

