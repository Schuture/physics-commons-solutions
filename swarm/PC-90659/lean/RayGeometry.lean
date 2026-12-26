import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Tactic
open MeasureTheory Set Filter
open scoped RealInnerProductSpace

namespace Jellium.Ray
noncomputable section
set_option maxHeartbeats 1800000

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {n v k l : E} {x r t s T δ : ℝ}

/-- Signed kinetic energy of position (1-x)n shifted by v. -/
def d (n v : E) (x : ℝ) := (‖(1-x) • n + v‖^2 - 1)/2

lemma proj_bound (hn : ‖n‖ = 1) (v : E) : |⟪n,v⟫| ≤ ‖v‖ := by
  simpa [hn, Real.norm_eq_abs] using norm_inner_le_norm (𝕜:=ℝ) n v

lemma d_eq (hn : ‖n‖ = 1) (v : E) (x : ℝ) :
    d n v x = ⟪n,v⟫ - x + ‖v - x • n‖^2/2 := by
  unfold d
  rw [norm_add_sq_real,norm_sub_sq_real,real_inner_smul_left,real_inner_smul_right,
    real_inner_comm v n,norm_smul,norm_smul,hn,Real.norm_eq_abs,Real.norm_eq_abs]
  simp only [mul_one,sq_abs]
  ring

def strip (r b : ℝ) := Icc (b-5*r^2) (b+5*r^2)

lemma away (hn : ‖n‖ = 1) (hx : x ∈ Ioc 0 r) (hv : ‖v‖ ≤ 2*r)
    (h : x ∉ strip r ⟪n,v⟫) :
    (0 < d n v x ↔ x ≤ ⟪n,v⟫) ∧ (d n v x ≤ 0 ↔ ⟪n,v⟫ < x) := by
  have hb : ‖v - x • n‖ ≤ 3*r := by
    refine (norm_sub_le _ _).trans ?_
    rw [norm_smul, hn,Real.norm_eq_abs,abs_of_pos hx.1]
    linarith [hx.2]
  have hc : ‖v - x • n‖^2 ≤ 9*r^2 := by nlinarith [norm_nonneg (v-x • n)]
  rw [d_eq hn]
  simp only [strip,mem_Icc,not_and_or,not_le] at h
  rcases h with h|h
  · have h1 : x < ⟪n,v⟫ := by nlinarith
    have h2 : 0 < ⟪n,v⟫ - x + ‖v - x • n‖^2/2 := by nlinarith [sq_nonneg ‖v - x • n‖]
    simp [h1.le,h1.not_gt,h2,h2.not_ge]
  · have h1 : ⟪n,v⟫ < x := by nlinarith
    have h2 : ⟪n,v⟫ - x + ‖v - x • n‖^2/2 < 0 := by nlinarith
    simp [h1,h1.not_ge,h2.le,h2.not_gt]

lemma step_bound (hx : x ∈ Ioc 0 r) (hn : ‖n‖ = 1) (hv : ‖v‖ ≤ 2*r)
    (hk : ‖k‖ ≤ r) :
    |d n (v+k) x - d n v x - ⟪n,k⟫| ≤ 4*r*‖k‖ := by
  have he : d n (v+k) x - d n v x - ⟪n,k⟫ =
      ⟪v - x • n,k⟫ + ‖k‖^2/2 := by
    rw [d_eq hn,d_eq hn,show v+k-x • n = v-x • n+k by abel,norm_add_sq_real,inner_add_right]
    ring
  have hb : ‖v - x • n‖ ≤ 3*r := by
    refine (norm_sub_le _ _).trans ?_
    rw [norm_smul,hn,Real.norm_eq_abs,abs_of_pos hx.1]
    linarith [hx.2]
  rw [he]
  refine (abs_add_le _ _).trans ?_
  rw [abs_of_nonneg (show 0≤ ‖k‖^2/2 by positivity),←Real.norm_eq_abs]
  refine (add_le_add (norm_inner_le_norm (𝕜:=ℝ) _ _) le_rfl).trans ?_
  nlinarith only [mul_le_mul_of_nonneg_right hb (norm_nonneg k),
    mul_le_mul_of_nonneg_right hk (norm_nonneg k),sq_nonneg ‖k‖]

def occ (n v k l : E) (r : ℝ) := Ioc 0 r ∩
   ({x | 0 < d n l x} ∩ {x | d n v x ≤ 0} ∩ {x | 0 < d n (v+k) x})

def flat (n v k l : E) := Ioc (max 0 ⟪n,v⟫) (min ⟪n,l⟫ ⟪n,v+k⟫)

lemma flat_sub (hn : ‖n‖ = 1) (hl : ‖l‖ ≤ r) :
    flat n v k l ⊆ Ioc 0 r := by
  apply Ioc_subset_Ioc (le_max_left ..)
  exact (min_le_left _ _).trans ((le_abs_self _).trans ((proj_bound hn l).trans hl))

lemma meas_occ (n v k l : E) (r : ℝ) : MeasurableSet (occ n v k l r) := by
  have hd (u : E) : Measurable (d n u) := by
    exact (show Continuous (d n u) by unfold d; fun_prop).measurable
  exact measurableSet_Ioc.inter (((measurableSet_lt measurable_const (hd _)).inter
    (measurableSet_le (hd _) measurable_const)).inter (measurableSet_lt measurable_const (hd _)))

lemma agree (hn : ‖n‖ = 1) (hx : x ∈ Ioc 0 r) (hl : ‖l‖ ≤ r) (hv : ‖v‖ ≤ 2*r)
    (hw : ‖v+k‖ ≤ 2*r)
    (h1 : x ∉ strip r ⟪n,l⟫) (h2 : x ∉ strip r ⟪n,v⟫) (h3 : x ∉ strip r ⟪n,v+k⟫) :
    x ∈ occ n v k l r ↔ x ∈ flat n v k l := by
  simp only [occ,mem_inter_iff,mem_setOf_eq, hx, true_and,flat,mem_Ioc,max_lt_iff,le_min_iff,
    (away hn hx (hl.trans (by linarith [hx.1,hx.2])) h1).1,(away hn hx hv h2).2,
    (away hn hx hw h3).1, hx.1]
  tauto


def damp (n v k l : E) (t s δ x : ℝ) :=
  -(t*(d n (v+k) x-d n v x+δ) + s*(d n l x-d n 0 x+δ))

def tangent (n k l : E) (t s δ : ℝ) :=
  -(t*(⟪n,k⟫+δ) + s*(⟪n,l⟫+δ))

def weight (n v k l : E) (t s δ x : ℝ) :=
  (1-x)^2 * Real.exp (damp n v k l t s δ x)

lemma damp_nonpos (hn : ‖n‖=1) (hr : r≤1) (ht : 0≤t) (hs : 0≤s) (hδ : 0≤δ)
    (hx : x ∈ occ n v k l r) : damp n v k l t s δ x ≤ 0 := by
  change x ∈ Ioc 0 r ∧ ((0<d n l x ∧ d n v x ≤ 0) ∧ 0<d n (v+k) x) at hx
  have h0 : d n 0 x ≤ 0 := by
    simp only [d,add_zero,norm_smul,hn,mul_one,Real.norm_eq_abs,sq_abs]
    nlinarith [hx.1.1,hx.1.2]
  unfold damp
  exact neg_nonpos.mpr (add_nonneg (mul_nonneg ht (by linarith [hx.2.1.2,hx.2.2]))
    (mul_nonneg hs (by linarith [hx.2.1.1])))

lemma tangent_nonpos (ht : 0≤t) (hs : 0≤s) (hδ : 0≤δ)
    (hx : x ∈ flat n v k l) : tangent n k l t s δ ≤ 0 := by
  simp only [flat,mem_Ioc,max_lt_iff,le_min_iff,inner_add_right] at hx
  unfold tangent
  exact neg_nonpos.mpr (add_nonneg (mul_nonneg ht (by linarith [hx.1.2,hx.2.2]))
    (mul_nonneg hs (by linarith [hx.1.1,hx.2.1])))

lemma damp_err (hn : ‖n‖ = 1) (hx : x ∈ Ioc 0 r) (hv : ‖v‖ ≤ 2*r) (hk : ‖k‖ ≤ r)
    (hl : ‖l‖ ≤ r) (ht : 0≤t) (hs : 0≤s) (hk' : t*‖k‖≤T) (hl' : s*‖l‖≤T) (δ : ℝ) :
    |damp n v k l t s δ x - tangent n k l t s δ| ≤ 8*r*T := by
  have hr : 0≤r := (norm_nonneg k).trans hk
  have hd := step_bound hx hn hv hk
  have h0 := step_bound hx hn (v:=0) (by simp; positivity) hl
  rw [zero_add] at h0
  rw [show damp n v k l t s δ x - tangent n k l t s δ =
      -(t*(d n (v+k) x-d n v x-⟪n,k⟫)+s*(d n l x-d n 0 x-⟪n,l⟫)) by unfold damp tangent; ring,
      abs_neg]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul,abs_mul s,abs_of_nonneg ht,abs_of_nonneg hs]
  refine (add_le_add (mul_le_mul_of_nonneg_left hd ht) (mul_le_mul_of_nonneg_left h0 hs)).trans ?_
  linarith only [mul_le_mul_of_nonneg_left hk' hr,mul_le_mul_of_nonneg_left hl' hr]

lemma exp_err {a b : ℝ} (ha : a≤0) (hb : b≤0) :
    |Real.exp a - Real.exp b| ≤ |a-b| := by
  have aux (x y : ℝ) (hx : x≤0) :
      Real.exp x - Real.exp y ≤ |x-y| := by
    have h := mul_le_mul_of_nonneg_right (Real.add_one_le_exp (y-x)) (Real.exp_pos x).le
    rw [← Real.exp_add, sub_add_cancel] at h
    have he := Real.exp_le_one_iff.mpr hx
    linarith only [h, mul_le_mul_of_nonneg_right (le_abs_self (x-y)) (Real.exp_pos x).le,
      mul_le_of_le_one_right (abs_nonneg (x-y)) he]
  exact abs_sub_le_iff.mpr ⟨aux a b ha, by rw [abs_sub_comm a b]; exact aux b a hb⟩

lemma weight_bound (hn : ‖n‖=1) (hr : r≤1) (ht : 0≤t) (hs : 0≤s) (hδ : 0≤δ)
    (hx : x ∈ occ n v k l r) : weight n v k l t s δ x ∈ Icc (0:ℝ) 1 := by
  have hd := Real.exp_le_one_iff.mpr (damp_nonpos hn hr ht hs hδ hx)
  unfold weight
  exact ⟨by positivity, mul_le_one₀ (by nlinarith [hx.1.1,hx.1.2]) (Real.exp_pos _).le hd⟩

lemma weight_err (hn : ‖n‖ = 1) (hr : r≤1) (hv : ‖v‖ ≤ 2*r) (hk : ‖k‖ ≤ r)
    (hl : ‖l‖ ≤ r) (ht : 0≤t) (hs : 0≤s) (hk' : t*‖k‖≤T) (hl' : s*‖l‖≤T) (hδ : 0≤δ)
    (hx : x ∈ occ n v k l r) (hy : x ∈ flat n v k l) :
    |weight n v k l t s δ x - Real.exp (tangent n k l t s δ)| ≤ (2+8*T)*r := by
  have h := damp_nonpos hn hr ht hs hδ hx
  have h0 := tangent_nonpos ht hs hδ hy
  have hd := (exp_err h h0).trans (damp_err hn hx.1 hv hk hl ht hs hk' hl' δ)
  have h1 : |weight n v k l t s δ x - Real.exp (damp n v k l t s δ x)| ≤ 2*r := by
    unfold weight
    rw [←sub_one_mul,abs_mul,abs_of_pos (Real.exp_pos _)]
    refine (mul_le_of_le_one_right (abs_nonneg _) (Real.exp_le_one_iff.mpr h)).trans ?_
    exact abs_le.mpr ⟨by nlinarith only [hx.1.2,sq_nonneg x],by nlinarith [hx.1.1,hx.1.2]⟩
  refine (abs_sub_le _ _ _).trans ((add_le_add h1 hd).trans_eq ?_)
  ring

end
end Jellium.Ray

