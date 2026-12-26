import SchurTransfer
/-! P6. Explicit finite form of the determinant comparison along a hard
    displacement, retaining the trace of its free quadratic term.
    Frobenius norms throughout. -/
open Matrix Finset
open scoped Matrix Matrix.Norms.Frobenius
noncomputable section

namespace Pressure.Block
variable {n m : ℕ}

def charge (α r ε : ℝ) := 110*α*r^2+ε*(2+72*r+12*ε)

theorem remainder_bound {α r ε x y : ℝ}
    (ha : 0 ≤ α) (ha1 : α ≤ 1) (hr : 0 ≤ r) (he : 0 ≤ ε)
    (hy : 0 ≤ y) (hx : x ≤ 3*α*r+ε) (hy' : y ≤ r+2*α*r+ε) :
    2*α*r^2+2*ε+12*x*y ≤ charge α r ε := by
  have har := mul_le_mul_of_nonneg_right ha1 hr
  have hm := mul_le_mul hx (show y ≤ 3*r+ε by linarith) hy (by positivity)
  unfold charge
  linarith [mul_le_mul_of_nonneg_right har he]

theorem displacement (a t v w : Mat n) (f : LH n m) (j : LH m n) (h : Mat m)
    (α r ε : ℝ) (ha : 0 ≤ α) (ha1 : α ≤ 1) (hr : 0 ≤ r) (he : 0 ≤ ε)
    (ha0 : ‖a‖ ≤ r) (has : ‖a^2‖ ≤ α*r)
    (ht : ‖t-a‖ ≤ α*r) (hv : ‖v‖ ≤ α*r)
    (hw : ‖w‖ ≤ ε) (hw' : w.trace.re ≤ ε)
    (hv' : (v+f*j).trace.re ≤ α*r^2) :
    ‖(1+(t+v+w)).det‖^2 * Real.exp (((fromBlocks a f j h)^2).trace.re)
    ≤ Real.exp (2*t.trace.re + (h^2).trace.re + charge α r ε) := by
  let e := t-a+v+w
  have heq : a+e=t+v+w := by unfold e; abel
  have heb : ‖e‖ ≤ 2*α*r+ε := by
    refine (norm_add_le (t-a+v) w).trans ?_
    linarith [norm_add_le (t-a) v]
  have hd := det_upper a e
  rw [heq] at hd
  have hpos := Real.exp_pos (((fromBlocks a f j h)^2).trace.re)
  refine (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg _) hd 2) hpos.le).trans ?_
  rw [sq,← Real.exp_add,← Real.exp_add,Real.exp_le_exp,trace_sq]
  have hcharge := remainder_bound ha ha1 hr he
      (show 0 ≤ ‖a‖+‖e‖ by positivity)
      (show ‖a^2‖+‖e‖ ≤ 3*α*r+ε by linarith)
      (show ‖a‖+‖e‖ ≤ r+2*α*r+ε by linarith)
  simp only [trace_add,Complex.add_re, Complex.mul_re,Complex.re_ofNat,Complex.im_ofNat] at hv' ⊢
  linarith

theorem factor_displacement (s omega u q z : Mat n) (hi : s*omega=1) :
    ‖(s+u+q+z).det‖^2 =
      ‖s.det‖^2 * ‖(1+(omega*u+omega*q+omega*z)).det‖^2 := by
  have hf : s+u+q+z = s * (1+(omega*u+omega*q+omega*z)) := by
    simp only [Matrix.mul_add, ← Matrix.mul_assoc,hi,Matrix.one_mul,Matrix.mul_one]
    abel
  rw [hf,Matrix.det_mul,norm_mul,mul_pow]

#print axioms displacement
#print axioms factor_displacement
end Pressure.Block

namespace Pressure.Block
variable {n m : ℕ}

/-- The two Schur complements use the *same* low multipliers l,u.
    The original perturbation has blocks e,f,j,h.
    z is an independent additive cutoff error on the low Schur complement.
    There is no invertibility condition on the final low matrix. -/
theorem schur_displacement (l u a e : Mat n) (b f : LH n m) (c j : LH m n)
    (d k h q : Mat m) (omega z : Mat n) (α r ε : ℝ)
    (hdk : d*k=1) (hkd : k*d=1) (hdq : (d+h)*q=1) (hqd : q*(d+h)=1)
    (hi : comp l u a b c k * omega = 1)
    (ha : 0 ≤ α) (ha1 : α ≤ 1) (hr : 0 ≤ r) (he : 0 ≤ ε)
    (he0 : ‖e‖ ≤ r) (hes : ‖e^2‖ ≤ α*r) :
    let y := left l b k
    let x := right u c k
    let t := omega * da l u y x e f j h
    let v := omega * (-(db l y f h * q * dc u x j h))
    let w := omega * z
    ‖t-e‖ ≤ α*r → ‖v‖ ≤ α*r → ‖w‖ ≤ ε → w.trace.re ≤ ε →
    (v+f*j).trace.re ≤ α*r^2 →
    ‖(comp l u (a+e) (b+f) (c+j) q+z).det‖^2 * Real.exp (((fromBlocks e f j h)^2).trace.re)
    ≤ ‖(comp l u a b c k).det‖^2 * Real.exp (2*t.trace.re + (h^2).trace.re + charge α r ε) := by
  intro y x t v w ht hv hw hw' hv'
  have hd := displacement e t v w f j h α r ε ha ha1 hr he he0 hes ht hv hw hw' hv'
  rw [comp_update l u a e b f c j d k h q hdk hkd hdq hqd,sub_eq_add_neg,
    factor_displacement _ omega _ _ z hi,mul_assoc]
  exact mul_le_mul_of_nonneg_left hd (sq_nonneg _)

#print axioms schur_displacement
end Pressure.Block
