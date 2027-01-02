import Mathlib

/- Exact mathematics of the signed-vertex tiling test. Indices of boxes
   have separate types so repetitions count with their multiplicity. -/
noncomputable section
namespace W3
open scoped Classical

abbrev Point := ℝ × ℝ × ℝ

structure Box where
  l : Point
  h : Point
  hx : l.1 < h.1
  hy : l.2.1 < h.2.1
  hz : l.2.2 < h.2.2

def Box.half (b : Box) : Set Point :=
  (Set.Ico b.l.1 b.h.1) ×ˢ (Set.Ico b.l.2.1 b.h.2.1) ×ˢ (Set.Ico b.l.2.2 b.h.2.2)

def Box.closed (b : Box) : Set Point :=
  (Set.Icc b.l.1 b.h.1) ×ˢ (Set.Icc b.l.2.1 b.h.2.1) ×ˢ (Set.Icc b.l.2.2 b.h.2.2)

def unitAt (x y z : ℝ) : Point →₀ ℤ := Finsupp.single (x,y,z) 1

def charge (b : Box) : Point →₀ ℤ :=
  unitAt b.l.1 b.l.2.1 b.l.2.2 - unitAt b.h.1 b.l.2.1 b.l.2.2
  - unitAt b.l.1 b.h.2.1 b.l.2.2 - unitAt b.l.1 b.l.2.1 b.h.2.2
  + unitAt b.h.1 b.h.2.1 b.l.2.2 + unitAt b.h.1 b.l.2.1 b.h.2.2
  + unitAt b.l.1 b.h.2.1 b.h.2.2 - unitAt b.h.1 b.h.2.1 b.h.2.2

def prefixSum (p : Point) : (Point →₀ ℤ) →+ ℤ :=
  Finsupp.liftAddHom (fun u : Point => if u ≤ p then AddMonoidHom.id ℤ else 0)

def step (a x : ℝ) : ℤ := if a ≤ x then 1 else 0

theorem prefix_unit (p : Point) (a b c : ℝ) :
    prefixSum p (unitAt a b c) = step a p.1 * step b p.2.1 * step c p.2.2 := by
  simp only [prefixSum, unitAt, Finsupp.liftAddHom_apply_single, Prod.le_def, step]
  by_cases ha : a ≤ p.1 <;> by_cases hb : b ≤ p.2.1 <;> by_cases hc : c ≤ p.2.2 <;>
    simp [ha, hb, hc]

theorem step_diff {a b x : ℝ} (h : a < b) :
    step a x - step b x = if x ∈ Set.Ico a b then 1 else 0 := by
  by_cases hbx : b ≤ x
  · simp [step, hbx, h.le.trans hbx, not_lt.mpr hbx]
  · simp [step, hbx, lt_of_not_ge hbx]

theorem prefix_box (p : Point) (b : Box) :
    prefixSum p (charge b) = if p ∈ b.half then 1 else 0 := by
  calc
    _ = (step b.l.1 p.1 - step b.h.1 p.1) *
        (step b.l.2.1 p.2.1 - step b.h.2.1 p.2.1) *
        (step b.l.2.2 p.2.2 - step b.h.2.2 p.2.2) := by
      simp only [charge, map_add, map_sub, prefix_unit]
      ring
    _ = _ := by
      rw [step_diff b.hx, step_diff b.hy, step_diff b.hz]
      simp only [Box.half, Set.mem_prod]
      split_ifs <;> simp_all

variable {ι κ : Type} [Fintype ι] [Fintype κ]

def count (f : ι → Box) (p : Point) : ℕ :=
  (Finset.univ.filter (fun i => p ∈ (f i).half)).card

theorem count_charge (f : ι → Box) (p : Point) :
    prefixSum p (∑ i, charge (f i)) = (count f p : ℤ) := by
  rw [map_sum]
  simp only [prefix_box, count, Finset.sum_boole]

theorem counts_equal (f : ι → Box) (g : κ → Box)
    (h : ∑ i, charge (f i) = ∑ j, charge (g j)) (p : Point) :
    count f p = count g p := by
  have hx := congrArg (prefixSum p) h
  rw [count_charge, count_charge] at hx
  exact_mod_cast hx

theorem mem_by_count (f : ι → Box) (p : Point) :
    p ∈ (⋃ i, (f i).half) ↔ 0 < count f p := by
  simp [count, Finset.card_pos, Finset.Nonempty]

theorem closure_boxes (f : ι → Box) :
    closure (⋃ i, (f i).half) = ⋃ i, (f i).closed := by
  rw [closure_iUnion_of_finite]
  apply Set.iUnion_congr
  intro i
  simp only [Box.half, Box.closed, closure_prod_eq, closure_Ico (f i).hx.ne,
    closure_Ico (f i).hy.ne, closure_Ico (f i).hz.ne]

/-- Equality of integer vertex arrays implies exact coverage on closed boxes. -/
theorem tiling (f : ι → Box) (g : κ → Box)
    (h : ∑ i, charge (f i) = ∑ j, charge (g j)) :
    (⋃ i, (f i).closed) = ⋃ j, (g j).closed := by
  rw [← closure_boxes, ← closure_boxes]
  congr 1
  ext p
  rw [mem_by_count, mem_by_count, counts_equal f g h]

end W3
end


/- Supplement to W3. The function loss is used at positive k and with
   positive logarithm argument. The zero argument of the tilted trace is
   excluded in the optical proof. -/
noncomputable section
namespace W3

def loss (c k : ℝ) : ℝ := (k * c - Real.log (1 + k * c)) / k^2

/-- The tangent bound follows from one logarithm ratio. -/
theorem loss_tangent {c r k : ℝ} (hk : 0 < k) (hc : 0 < 1+k*c)
    (hr : 0 < 1+k*r) :
    loss r k + (r / (1+k*r)) * (c-r) ≤ loss c k := by
  have h := Real.log_le_sub_one_of_pos (div_pos hc hr)
  rw [Real.log_div hc.ne' hr.ne'] at h
  have k2 := sq_pos_of_pos hk
  unfold loss
  field_simp at h ⊢
  linarith

/-- Scalar inequality behind the quadratic reference bound. -/
theorem log_negative {x : ℝ} (hx : -1 < x) (hx0 : x ≤ 0) :
    Real.log (1+x) ≤ x - x^2/2 := by
  let f : ℝ → ℝ := fun y => Real.log (1+y) - (y - y^2/2)
  have df : ∀ y ∈ Set.Ioi (-1:ℝ),
      HasDerivAt f (1 / (1+y) - (1 - 2*y/2)) y := by
    intro y hy
    have hpos : 0 < 1+y := by simp at hy; linarith
    simpa [f, Pi.sub_def] using! ((((hasDerivAt_id' y).const_add 1).log hpos.ne').sub
      ((hasDerivAt_id' y).sub (((hasDerivAt_id' y).pow 2).div_const 2)))
  have hmono : MonotoneOn f (Set.Ioi (-1:ℝ)) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioi _) ?_ ?_ ?_
    · exact fun y hy => (df y hy).continuousAt.continuousWithinAt
    · exact fun y hy => (df y (interior_subset hy)).differentiableAt.differentiableWithinAt
    · intro y hy
      have hy' : -1 < y := interior_subset hy
      rw [(df y hy').deriv]
      have hpos : 0 < 1+y := by linarith
      field_simp
      nlinarith [sq_nonneg y]
  have h := hmono (show x ∈ Set.Ioi (-1:ℝ) from hx) (show (0:ℝ) ∈ Set.Ioi (-1:ℝ) by simp) hx0
  simpa [f,sub_nonpos] using h

theorem loss_ref {r k : ℝ} (hk : 0 < k) (hr : 0 < 1+k*r) (hr0 : r ≤ 0) :
    r^2/2 ≤ loss r k := by
  have h := log_negative (x:=k*r) (by linarith) (mul_nonpos_of_nonneg_of_nonpos hk.le hr0)
  rw [loss, le_div_iff₀ (sq_pos_of_pos hk)]
  linarith

/-- One-sided comparison to just the square at the reference. -/
theorem loss_comparison {d k c r : ℝ} (hd : 0 < d) (hd1 : d ≤ 1) (hk : 0 < k)
    (hc : 0 < 1+k*c) (hr : 5/8 ≤ 1+k*r) (hl : -3/2 ≤ r) (hr0 : r ≤ 0) :
    r^2/2 - 3*|c-r| - 2*(1-d) ≤ d*loss c k := by
  have hr' : 0 < 1+k*r := by linarith
  have hs : |r / (1+k*r)| ≤ 3 := by
    rw [abs_div, abs_of_pos hr', abs_of_nonpos hr0, div_le_iff₀ hr']
    linarith
  have hp := mul_le_mul_of_nonneg_right hs (abs_nonneg (c-r))
  rw [← abs_mul] at hp
  have neg := (abs_le.mp hp).1
  have tangent := loss_tangent hk hc hr'
  have quadratic := loss_ref hk hr' hr0
  have bound : r^2/2 - 3 * |c-r| ≤ loss c k := by linarith
  have small : r^2/2 - 3 * |c-r| ≤ 2 := by
    nlinarith [sq_nonneg (r+3/2),abs_nonneg (c-r),mul_nonpos_of_nonneg_of_nonpos
      (show 0 ≤ r+3/2 by linarith) hr0]
  have a := mul_le_mul_of_nonneg_left bound hd.le
  have b := mul_le_mul_of_nonneg_left small (sub_nonneg.mpr hd1)
  linarith

/-- From the perturbation bounds of W3 to the local integrated-row estimate. -/
theorem perturbation {d k c r θ s s₀ n : ℝ}
    (hd : 0 < d) (hd1 : d ≤ 1) (hk : 0 < k)
    (hc : 0 < 1+k*c) (hr : 5/8 ≤ 1+k*r) (hl : -3/2 ≤ r) (hr0 : r ≤ 0)
    (hθ : 0 ≤ θ) (hs : s - s₀ ≤ 100060*θ) (hchange : |c-r| ≤ 300000*θ)
    (hdecay : 1-d ≤ 3*θ) (hneg : s₀ - r^2/2 ≤ -(6/100)*n*(1-n)) :
    s - d*loss c k ≤ -(6/100)*n*(1-n) + 2000000*θ := by
  linarith [loss_comparison hd hd1 hk hc hr hl hr0]

def poly (b n : ℝ) := 2+2*b*n*(2*n-1)*(1-b*n)-b^3*n^3*(1-n)
def refSum (b n v : ℝ) := (1-n)*(b/v)^2*(2*(n*b-1)+(1-n)*(2-n*b)^2)
def refC (b n v : ℝ) := v*n*refSum b n v - 2*(1-n)*b/v

theorem poly_bounds {b n : ℝ} (hb : 0 ≤ b) (hb' : b ≤ 1/2)
    (hn : 0 ≤ n) (hn' : n ≤ 1) :
    2*(1-b*n) ≤ poly b n ∧ poly b n ≤ 3 := by
  have hu : 0 ≤ b*n := by positivity
  have hu' : b*n ≤ 1/2 := by nlinarith
  have hv : 0 ≤ 1-b*n := by linarith
  have hp : 0 ≤ 2-b*n*(1-n) := by nlinarith [mul_nonneg hu hn]
  have hl1 := mul_nonneg (mul_nonneg hu hn) hv
  have hl2 := mul_nonneg (sq_nonneg (b*n)) hp
  have hr1 := mul_le_mul_of_nonneg_left (show 2*n-1 ≤ 1 by linarith) (mul_nonneg hu hv)
  have hr2 := mul_nonneg (pow_nonneg hu 3) (sub_nonneg.mpr hn')
  unfold poly
  constructor
  · linarith only [hl1, hl2]
  · linarith only [hr1,hr2,hu',sq_nonneg (b*n)]

theorem bracket {b n : ℝ} (hb : 0 ≤ b) (hb' : b ≤ 1/2)
    (hn : 0 ≤ n) (hn' : n ≤ 1) :
    2 - poly b n - b*n*(1-n)*(poly b n)^2/2 ≤ -(2/5)*b*n^2 := by
  have hu : 0 ≤ b*n := by positivity
  have hbn : 1/2 ≤ 1-b*n := by nlinarith
  have hbc : 1/2 ≤ 1-b*(1-n) := by linarith
  have hp := mul_le_mul hbn hbc (by norm_num) (by linarith)
  have hsq : b^2*n*(1-n) ≤ 1/16 := by
    have hu' : b^2 ≤ 1/4 := by nlinarith
    have hw : n*(1-n) ≤ 1/4 := by nlinarith [sq_nonneg (n-1/2)]
    linarith only [mul_le_mul hu' hw (mul_nonneg hn (sub_nonneg.mpr hn')) (by norm_num)]
  have h0 : 2/5 ≤ 2*(1-b*n)*(1-b*(1-n))-b^2*n*(1-n) := by linarith
  have hs : (2*(1-b*n))^2 ≤ (poly b n)^2 := by
    have hc := (poly_bounds hb hb' hn hn').1
    nlinarith
  calc
    _ ≤ 2 - poly b n - b*n*(1-n)*(2*(1-b*n))^2/2 := by
      linarith only [mul_le_mul_of_nonneg_left hs (mul_nonneg hu (sub_nonneg.mpr hn'))]
    _ = -b*n^2*(2*(1-b*n)*(1-b*(1-n))-b^2*n*(1-n)) := by unfold poly; ring
    _ ≤ _ := by
      linarith only [mul_le_mul_of_nonneg_left h0 (mul_nonneg hb (sq_nonneg n))]

theorem ref_id (b n v : ℝ) (hv : 0 < v) :
    (n*v)^2 * refSum b n v = b*n*(1-n)*(2-poly b n) ∧
    n*v*refC b n v = -b*n*(1-n)*poly b n := by
  unfold refC refSum poly
  constructor <;> field_simp <;> ring

/-- The reference loss can be replaced by its quadratic lower bound. -/
theorem reference {b n v : ℝ} (hv : 0 < v) (hb : 2*v/5 ≤ b)
    (hb' : b ≤ 1/2) (hn : 0 < n) (hn' : n ≤ 1) :
    refSum b n v - (refC b n v)^2/2 ≤ -(6/100)*n*(1-n) := by
  have hb0 : 0 ≤ b := by linarith
  have hn0 : 0 ≤ 1-n := sub_nonneg.mpr hn'
  have hp : 0 ≤ b*n*(1-n) := by positivity
  have hs : (6/100)*v^2 ≤ (2/5)*b^2 := by nlinarith [sq_nonneg v]
  obtain ⟨h1,h2⟩ := ref_id b n v hv
  apply le_of_mul_le_mul_left _ (sq_pos_of_pos (mul_pos hn hv))
  calc
    _ = b*n*(1-n)*(2 - poly b n - b*n*(1-n)*(poly b n)^2/2) := by
      rw [mul_sub,h1,← mul_div_assoc,← mul_pow,h2]
      ring
    _ ≤ b*n*(1-n)*(-(2/5)*b*n^2) := mul_le_mul_of_nonneg_left (bracket hb0 hb' hn.le hn') hp
    _ ≤ _ := by linarith only [mul_le_mul_of_nonneg_left hs (mul_nonneg (pow_nonneg hn.le 3) hn0)]

theorem ref_range {b n v k : ℝ} (hv : 0 < v) (hb : 0 ≤ b) (hb' : b ≤ 1/2)
    (hbv : 2*b ≤ v) (hn : 0 < n) (hn' : n ≤ 1) (hk : k ≤ n*v) :
    -3/2 ≤ refC b n v ∧ refC b n v ≤ 0 ∧ 5/8 ≤ 1+k*refC b n v := by
  have hn0 : 0 ≤ 1-n := sub_nonneg.mpr hn'
  have hp : 0 ≤ b*n*(1-n) := by positivity
  obtain ⟨h₁,h₂⟩ := poly_bounds hb hb' hn.le hn'
  have h₃ : 0 ≤ poly b n := by nlinarith
  have hr := (ref_id b n v hv).2
  have upper : refC b n v ≤ 0 := by
    apply nonpos_of_mul_nonpos_right _ (mul_pos hn hv)
    linarith only [hr,mul_nonneg hp h₃]
  have low := mul_le_mul_of_nonneg_left h₂ hp
  have h₄ : b*n*(1-n) ≤ n*v/2 := by nlinarith [mul_nonneg hb (sq_nonneg n)]
  have h₅ : b*n*(1-n) ≤ 1/8 := by
    linarith only [mul_le_mul hb' (show n*(1-n) ≤ 1/4 by nlinarith [sq_nonneg (n-1/2)])
      (mul_nonneg hn.le hn0) (by norm_num)]
  refine ⟨?_,upper,?_⟩
  · apply le_of_mul_le_mul_left _ (mul_pos hn hv)
    linarith only [hr, low, h₄]
  · linarith only [mul_le_mul_of_nonpos_right hk upper, hr, low, h₅]
/-- The row estimate at b = sqrt(1+v)-1. Here n is m_0, d = D t^2 E,
    s = t_j + A_1 and c = C. The final three inputs are the changes
    bounded by hand, conditional on the optical geometry estimates. -/
theorem pointwise {d k c θ s n v : ℝ}
    (hv : 0 < v) (hv1 : v ≤ 1) (hn : 0 < n) (hn1 : n ≤ 1)
    (hd : 0 < d) (hd1 : d ≤ 1) (hk : 0 < k) (hk' : k ≤ n*v)
    (hc : 0 < 1+k*c) (hθ : 0 ≤ θ)
    (hs : s - refSum (Real.sqrt (1+v)-1) n v ≤ 100060*θ)
    (hchange : |c-refC (Real.sqrt (1+v)-1) n v| ≤ 300000*θ)
    (hdecay : 1-d ≤ 3*θ) :
    s - d*loss c k ≤ -(6/100)*n*(1-n) + 2000000*θ := by
  let b := Real.sqrt (1+v)-1
  have hroot : b+1 = Real.sqrt (1+v) := by simp [b]
  have hroot' := Real.sq_sqrt (show 0 ≤ 1+v by linarith)
  rw [← hroot] at hroot'
  have hb : 0 ≤ b := by nlinarith [Real.sqrt_nonneg (1+v)]
  have hb1 : b ≤ 1/2 := by nlinarith
  have hb2 : 2*b ≤ v := by nlinarith [sq_nonneg b]
  have hb3 : 2*v/5 ≤ b := by nlinarith
  obtain ⟨h₁,h₂,h₃⟩ := ref_range hv hb hb1 hb2 hn hn1 hk'
  exact perturbation hd hd1 hk hc h₃ h₁ h₂ hθ hs hchange hdecay (reference hv hb3 hb1 hn hn1)

/-- The strict sign after integrating, assuming the explicit bounds
    on H, delta = H L_H and delta^3 = H (H^2 L_H^3). -/
theorem final_error {q H δ : ℝ} (hq : 0 < q) (hH : 0 < H)
    (hH' : H ≤ 1/2^60) (hd : δ ≤ 4/10^17) (hc : δ^3 ≤ (1/10^30)*H) :
    -(5/100)*q - (3/1000)*H + 2*10^8*δ*(3*q+6*δ^2) + 24000*H*q < 0 := by
  have a := mul_le_mul_of_nonneg_right hH' hq.le
  have b := mul_le_mul_of_nonneg_right hd hq.le
  linarith only [hq, hH, hc, a, b]

/-- Value at K=v=0 after the removable factors have been canceled. -/
theorem corner_value (t : ℝ) (ht : 0 ≤ t) :
    let a := 1-t;
    let w := 1 - 2*t^2/(1+t);
    let u := t*(2*t-1)/(1+t)^2;
    let j := t^2/(2*(1+t)^2) - a/(1+t) - u;
    let row := 2*j + 1/(1+t)^2;
    -a*(2*t-1)/(1+t)^2 - 1 + 2*t/(1+t) + w/(1+t) + row = 0 := by
  dsimp
  field_simp
  ring
end W3
end

#print axioms W3.counts_equal
#print axioms W3.tiling
#print axioms W3.pointwise
#print axioms W3.final_error
#print axioms W3.corner_value
