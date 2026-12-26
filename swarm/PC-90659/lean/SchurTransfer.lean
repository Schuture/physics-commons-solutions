import LogDet

/-! The finite block identities from (P14), (P18), (P24) and (P25).
    The matrices may be complex and the perturbation need not be small. -/
open Matrix Finset
open scoped Matrix
noncomputable section
namespace Pressure.Block
variable {n m : ℕ}
abbrev LH (n m : ℕ) := Matrix (Fin n) (Fin m) ℂ

theorem triangular (L Z U C : Mat n) :
    (1-L) * (1+(L+Z+U)+C) * (1-U)
      = 1 + Z + (-L^2-L*U-U^2-L*Z-Z*U) + (L^2*U+L*U^2+L*Z*U) +
          C + (-L*C-C*U) + L*C*U := by
  noncomm_ring

theorem unit_left (L : Mat n) (h : ∀ i j, j ≤ i → L i j = 0) :
    (1-L).det = 1 := by
  have H : (1-L).IsUpperTriangular := by
    intro i j hij
    change j < i at hij
    simp [Matrix.one_apply, ne_of_gt hij, h _ _ (le_of_lt hij)]
  rw [Matrix.det_of_isUpperTriangular H]
  simp [h]

theorem unit_right (U : Mat n) (h : ∀ i j, i ≤ j → U i j = 0) :
    (1-U).det = 1 := by
  rw [← Matrix.det_transpose, Matrix.transpose_sub, Matrix.transpose_one]
  exact unit_left Uᵀ fun i j hij => h j i hij

def comp (l u a : Mat n) (b : LH n m) (c : LH m n) (k : Mat m) :=
  l * (a - b * k * c) * u

def left (l : Mat n) (b : LH n m) (k : Mat m) := l * b * k
def right (u : Mat n) (c : LH m n) (k : Mat m) := k * c * u
def da (l u : Mat n) (y : LH n m) (x : LH m n)
    (e : Mat n) (f : LH n m) (j : LH m n) (h : Mat m) :=
  (l*e - y*j) * u - (l*f-y*h) * x
def db (l : Mat n) (y f : LH n m) (h : Mat m) := l*f-y*h
def dc (u : Mat n) (x j : LH m n) (h : Mat m) := j*u-h*x

theorem normalize (l u a : Mat n) (b : LH n m) (c : LH m n) (d k : Mat m)
    (hdk : d*k=1) (hkd : k*d=1) :
    fromBlocks l (-left l b k) 0 1 * fromBlocks a b c d *
       fromBlocks u 0 (-right u c k) 1 =
    fromBlocks (comp l u a b c k) 0 0 d := by
  have hb : l*b + (-left l b k)*d = 0 := by
    simp [left, Matrix.mul_assoc,hkd]
  have hc : c*u + d*(-right u c k) = 0 := by
    simp [right, ← Matrix.mul_assoc,hdk]
  rw [fromBlocks_multiply,fromBlocks_multiply,hb]
  simp only [Matrix.zero_mul,Matrix.one_mul,Matrix.mul_zero,zero_add,add_zero,Matrix.mul_one,hc]
  simp [comp,left,Matrix.mul_add,Matrix.add_mul,Matrix.mul_assoc,sub_eq_add_neg]

theorem insertion (l u e : Mat n) (y f : LH n m) (x j : LH m n) (h : Mat m) :
    fromBlocks l (-y) 0 1 * fromBlocks e f j h *
       fromBlocks u 0 (-x) 1 =
    fromBlocks (da l u y x e f j h) (db l y f h) (dc u x j h) h := by
  rw [fromBlocks_multiply,fromBlocks_multiply]
  simp [da,db,dc,sub_eq_add_neg]

theorem comp_det (l u a : Mat n) (b : LH n m) (c : LH m n) (d k : Mat m)
    (hl : l.det=1) (hu : u.det=1) (hdk : d*k=1) (hkd : k*d=1) :
    (fromBlocks a b c d).det = (comp l u a b c k).det * d.det := by
  have H := congrArg Matrix.det (normalize l u a b c d k hdk hkd)
  simpa only [Matrix.det_mul, Matrix.det_fromBlocks_zero₁₂,Matrix.det_fromBlocks_zero₂₁,
    Matrix.det_one,hl,hu,mul_one,one_mul] using H

theorem trace_blocks (a : Mat n) (b : LH n m) (c : LH m n) (d : Mat m) :
    (fromBlocks a b c d).trace = a.trace + d.trace := by
  simp [Matrix.trace,Fintype.sum_sum_type]

theorem trace_sq (a : Mat n) (b : LH n m) (c : LH m n) (d : Mat m) :
    ((fromBlocks a b c d)^2).trace =
      (a^2).trace + 2*(b*c).trace + (d^2).trace := by
  rw [sq,fromBlocks_multiply,trace_blocks,trace_add,trace_add,trace_mul_comm c b,sq,sq]
  ring



theorem varied (l u a e : Mat n) (b f : LH n m) (c j : LH m n) (d k h : Mat m)
    (hdk : d*k=1) (hkd : k*d=1) :
    let y := left l b k
    let x := right u c k
    fromBlocks l (-y) 0 1 * fromBlocks (a+e) (b+f) (c+j) (d+h) *
       fromBlocks u 0 (-x) 1 =
    fromBlocks (comp l u a b c k + da l u y x e f j h) (db l y f h) (dc u x j h) (d+h) := by
  dsimp only
  rw [← fromBlocks_add,Matrix.mul_add,Matrix.add_mul,normalize _ _ _ _ _ d k hdk hkd,
     insertion,fromBlocks_add,zero_add,zero_add]

theorem inv_resolvent (d k h q : Mat m) (hkd : k*d=1) (hdq : (d+h)*q=1) :
    q=k-k*h*q := by
  have E := congrArg (fun T => k*T) hdq
  simp only [Matrix.add_mul,Matrix.mul_add,← Matrix.mul_assoc,hkd,Matrix.one_mul,
    Matrix.mul_one] at E
  exact eq_sub_of_add_eq E

theorem left_update (l : Mat n) (b f : LH n m) (d k h q : Mat m)
    (hkd : k*d=1) (hdq : (d+h)*q=1) :
    left l (b+f) q = left l b k + db l (left l b k) f h * q := by
  unfold left db
  rw [Matrix.mul_add,Matrix.add_mul,Matrix.sub_mul]
  have E : l*b*q = l*b*k - l*b*k*h*q := by
    conv => lhs; rw [inv_resolvent d k h q hkd hdq]
    simp only [Matrix.mul_sub,Matrix.mul_assoc]
  rw [E]
  abel

theorem right_update (u : Mat n) (c j : LH m n) (d k h q : Mat m)
    (hdk : d*k=1) (hqd : q*(d+h)=1) :
    right u (c+j) q = right u c k + q * dc u (right u c k) j h := by
  unfold right dc
  rw [Matrix.mul_add,Matrix.add_mul,Matrix.mul_sub]
  have E : q*c*u = k*c*u-q*(h*(k*c*u)) := by
    have eq : q=k-q*h*k := by
      have eq := congrArg (fun T => T*k) hqd
      simp only [Matrix.mul_add, Matrix.add_mul,Matrix.mul_assoc,hdk,Matrix.one_mul,
        Matrix.mul_one] at eq
      exact eq_sub_of_add_eq (by simpa only [Matrix.mul_assoc] using eq)
    conv => lhs; rw [eq]
    simp only [Matrix.sub_mul,Matrix.mul_assoc]
  rw [E,Matrix.mul_assoc q j u]
  abel

theorem comp_rewrite (l u a : Mat n) (b : LH n m) (c : LH m n) (k : Mat m) :
    comp l u a b c k = l*a*u-left l b k*c*u := by
  simp only [comp,left,Matrix.mul_sub,Matrix.sub_mul,Matrix.mul_assoc]

theorem comp_update (l u a e : Mat n) (b f : LH n m) (c j : LH m n) (d k h q : Mat m)
    (hdk : d*k=1) (hkd : k*d=1) (hdq : (d+h)*q=1) (hqd : q*(d+h)=1) :
    let y := left l b k
    let x := right u c k
    comp l u (a+e) (b+f) (c+j) q = comp l u a b c k +
      da l u y x e f j h - db l y f h * q * dc u x j h := by
  dsimp only
  rw [comp_rewrite,comp_rewrite,left_update l b f d k h q hkd hdq]
  rw [Matrix.add_mul _ _ (c+j),Matrix.add_mul _ _ u]
  have E := right_update u c j d k h q hdk hqd
  have E' (v : LH n m) : v * q * (c+j) * u =
      v * right u c k + v*q*dc u (right u c k) j h := by
    have eq := congrArg (fun T => v*T) E
    simpa only [right, Matrix.mul_add,Matrix.add_mul,Matrix.mul_assoc] using eq
  rw [E']
  unfold da db
  simp only [Matrix.mul_add,Matrix.add_mul,Matrix.sub_mul]
  abel

#print axioms triangular
#print axioms comp_det
#print axioms trace_sq
#print axioms varied
#print axioms left_update
#print axioms right_update
#print axioms comp_update
end Pressure.Block
