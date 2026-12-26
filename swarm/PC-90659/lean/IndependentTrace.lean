import ShiftedTrace
import Mathlib.MeasureTheory.Integral.Pi
/- The independent time slices in L4. All matrices and time sets are finite;
   the measure on one time step can be any sigma-finite measure. -/
open Matrix Finset MeasureTheory
open scoped Matrix ComplexConjugate
namespace Pressure
noncomputable section
set_option maxHeartbeats 1500000
variable {n m : ℕ}

def paste (a : Fin n) (p : Fin m → Fin n) : Fin (m+1) → Fin n :=
  Fin.cons (α := fun _ => Fin n) a p

@[simp] theorem paste_z (a : Fin n) (p : Fin m → Fin n) : paste a p 0=a := by
  simp [paste]
@[simp] theorem paste_s (a : Fin n) (p : Fin m → Fin n) (i : Fin m) :
    paste a p i.succ=p i := by simp [paste]
theorem paste_two (a b : Fin n) (p : Fin m → Fin n) (i : Fin (m+1)) :
    paste a (paste b p) i.succ = paste b p i := by simp
theorem paste_last (a b : Fin n) (p : Fin m → Fin n) :
    paste a (paste b p) (Fin.last (m+1)) = paste b p (Fin.last m) := by
  exact paste_two a b p (Fin.last m)

def sequenceMat (A : Fin m → Mat n) : Mat n := (List.ofFn A).prod

theorem path_formula (A : Fin m → Mat n) (a b : Fin n) :
    sequenceMat A a b = ∑ p : Fin m → Fin n,
     (if paste a p (Fin.last m)=b then 1 else 0) *
       ∏ i, A i (paste a p i.castSucc) (p i) := by
  induction m generalizing a with
  | zero =>
    simp [sequenceMat,Fintype.sum_unique,Matrix.one_apply]
  | succ m ih =>
    rw [← (Fin.consEquiv (fun _ : Fin (m+1) => Fin n)).sum_comp,Fintype.sum_prod_type]
    have h : sequenceMat A=A 0*sequenceMat (fun i => A i.succ) := by
      simp only [sequenceMat,List.ofFn_succ,List.prod_cons]
    rw [h,Matrix.mul_apply]
    refine sum_congr rfl fun c _ => ?_
    rw [ih,Finset.mul_sum]
    refine sum_congr rfl fun p _ => ?_
    change _ = (if paste a (paste c p) (Fin.last (m+1)) = b then 1 else 0) *
      ∏ i : Fin (m+1), A i (paste a (paste c p) i.castSucc) (paste c p i)
    rw [paste_last,Fin.prod_univ_succ]
    simp only [Fin.castSucc_succ,paste_s,Fin.castSucc_zero,paste_z]
    ring

variable {E : Type*} [MeasurableSpace E]
def meanMat (μ : Measure E) (A : E → Mat n) : Mat n :=
  Matrix.of fun i j => ∫ x, A x i j ∂μ

theorem integral_path (μ : Measure E) [SigmaFinite μ] (A : Fin m → E → Mat n)
    (hA : ∀ i a b, Integrable (fun x => A i x a b) μ) (a b : Fin n) :
    (∫ x, sequenceMat (fun i => A i (x i)) a b ∂(Measure.pi fun _ : Fin m => μ)) =
      sequenceMat (fun i => meanMat μ (A i)) a b := by
  simp_rw [path_formula]
  rw [integral_finsetSum]
  · refine sum_congr rfl fun p _ => ?_
    rw [integral_const_mul,
        integral_fintype_prod_eq_prod (fun (i : Fin m) (x : E) => A i x (paste a p i.castSucc) (p i))]
    rfl
  · intro p _
    apply Integrable.const_mul
    exact Integrable.fintype_prod (fun i => hA i (paste a p i.castSucc) (p i))

theorem integrable_path (μ : Measure E) [SigmaFinite μ] (A : Fin m → E → Mat n)
    (hA : ∀ i a b, Integrable (fun x => A i x a b) μ) (a b : Fin n) :
    Integrable (fun x => sequenceMat (fun i => A i (x i)) a b) (Measure.pi fun _ : Fin m => μ) := by
  simp_rw [path_formula]
  refine integrable_finsetSum _ (fun p _ => ?_)
  apply Integrable.const_mul
  exact Integrable.fintype_prod (fun i => hA i (paste a p i.castSucc) (p i))

theorem avg_trace (μ : Measure E) [SigmaFinite μ] (A : Fin m → E → Mat n)
    (hA : ∀ i a b, Integrable (fun x => A i x a b) μ) :
    (∫ x, (sequenceMat (fun i => A i (x i))).trace ∂(Measure.pi fun _ : Fin m => μ)) =
      (sequenceMat (fun i => meanMat μ (A i))).trace := by
  simp only [Matrix.trace,diag_apply]
  rw [integral_finsetSum]
  · exact sum_congr rfl fun i _ => integral_path μ A hA i i
  exact fun i _ => integrable_path μ A hA i i


theorem sc_sequence (A : Fin m → Mat n) (t : Fin m → ℂ) :
    sequenceMat (fun i => t i • A i) = (∏ i,t i) • sequenceMat A := by
  induction m with
  | zero => simp [sequenceMat]
  | succ m ih =>
    have h (B : Fin (m+1) → Mat n) :
        sequenceMat B=B 0 * sequenceMat (fun i => B i.succ) := by
      simp [sequenceMat,List.ofFn_succ]
    rw [h,h A,Fin.prod_univ_succ,ih (fun i => A i.succ) (fun i => t i.succ),
      smul_mul_assoc,mul_smul_comm,smul_smul]

theorem uniform_sequence (D : Mat n) (m : ℕ) :
    sequenceMat (fun _ : Fin m => D) = D^m := by
  induction m with
  | zero => simp [sequenceMat]
  | succ m ih =>
    have h : sequenceMat (fun _ : Fin (m+1) => D) = D*sequenceMat (fun _ : Fin m => D) := by
      simp [sequenceMat,List.ofFn_succ]
    rw [h,ih,pow_succ']

theorem bounded_sequence (D : Mat n) (hD : Dᴴ=D) (F : Fin m → Mat n) (t : Fin m → ℝ)
    (h : ∀ i,stepBound (F i) (t i)) (hm : Even m) :
    ‖(sequenceMat (fun i => D*F i*D)).trace‖ ≤
      Real.exp (∑ i,t i) * ‖((D*D)^m).trace‖ := by
  obtain ⟨k,hk⟩ := hm
  rw [← two_mul] at hk
  let w := List.ofFn fun i => (F i,t i)
  have hw : w.length=2*k := by simpa [w] using hk
  have hc : ∀ u∈w,stepBound u.1 u.2 := by
    intro u hu
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hu
    exact h _
  have a := shifted_trace D hD w hc hw
  rw [← hk] at a
  simpa [sandwich,w,List.map_ofFn,Function.comp_def,List.sum_ofFn,sequenceMat] using a

end
end Pressure
#print axioms Pressure.avg_trace
#print axioms Pressure.bounded_sequence

