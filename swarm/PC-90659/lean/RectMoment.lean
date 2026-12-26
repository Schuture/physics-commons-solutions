import GaussianMoment

/- (U12) for the two covariance matrices of an arbitrary rectangular complex
   matrix with real Gaussian coefficients. -/
open Matrix MeasureTheory Finset
open scoped Matrix
namespace MatrixMoment
noncomputable section
set_option maxHeartbeats 2000000
variable {m n d : ℕ}

abbrev Rect (m n : ℕ) := Matrix (Fin m) (Fin n) ℂ
abbrev Both (m n : ℕ) := Matrix (Fin m ⊕ Fin n) (Fin m ⊕ Fin n) ℂ

def liftBlock : Both m n ≃ₐ[ℝ] Mat (m+n) :=
  Matrix.reindexAlgEquiv ℝ ℂ finSumFinEquiv
def herm (X : Rect m n) : Mat (m+n) :=
  liftBlock (fromBlocks 0 X Xᴴ 0)
def block (A : Mat m) (B : Mat n) : Mat (m+n) :=
  liftBlock (fromBlocks A 0 0 B)
def rs (X : Fin d → Rect m n) (x : Space d) : Rect m n := ∑ i, x i • X i

lemma lift_trace (X : Both m n) : (liftBlock X).trace = X.trace := by
  exact finSumFinEquiv.symm.sum_comp (fun i => X i i)

lemma herm_ok (X : Rect m n) : (herm X).IsHermitian := by
  simp [herm,liftBlock,IsHermitian,reindexAlgEquiv_apply,conjTranspose_reindex,
    Matrix.fromBlocks_conjTranspose]

lemma herm_sq (X : Rect m n) : herm X ^ 2 = block (X*Xᴴ) (Xᴴ*X) := by
  rw [herm,sq,←map_mul,fromBlocks_multiply,block]
  simp

lemma block_trace (A : Mat m) (B : Mat n) (k : ℕ) :
    (block A B ^ k).trace = (A^k).trace + (B^k).trace := by
  rw [block,←map_pow,fromBlocks_diagonal_pow,lift_trace]
  simp [Matrix.trace,Fintype.sum_sum_type]

lemma herm_series (X : Fin d → Rect m n) (x : Space d) :
    series (fun i => herm (X i)) x = herm (rs X x) := by
  simp only [series, herm, rs,← map_smul, ← map_sum]
  congr 1
  ext i j
  cases i <;> cases j <;>
    simp [Matrix.sum_apply, Matrix.fromBlocks_smul, Matrix.conjTranspose_sum]

lemma herm_cov (X : Fin d → Rect m n) :
    cov (fun i => herm (X i)) = block (∑ i, X i*(X i)ᴴ) (∑ i, (X i)ᴴ*X i) := by
  simp only [cov,herm_sq,block,←map_sum]
  congr 1
  ext i j
  cases i <;> cases j <;> simp [Matrix.sum_apply]

lemma comm_trace (X : Rect m n) (k : ℕ) :
    ((X*Xᴴ)^(k+1)).trace = ((Xᴴ*X)^(k+1)).trace := by
  have hh (k : ℕ) : (X*Xᴴ)^k * X = X * (Xᴴ*X)^k := by
    induction k with
    | zero => simp
    | succ k ih =>
      rw [pow_succ', Matrix.mul_assoc, ih, pow_succ']
      simp only [Matrix.mul_assoc]
  rw [pow_succ,←Matrix.mul_assoc,hh,trace_mul_comm,←Matrix.mul_assoc,pow_succ' (Xᴴ*X)]

lemma herm_moment (X : Rect m n) (k : ℕ) :
    (herm X ^ (2*(k+1))).trace.re = 2*((Xᴴ*X)^(k+1)).trace.re := by
  rw [pow_mul,herm_sq,block_trace,comm_trace,Complex.add_re,two_mul]

theorem rectangular (X : Fin d → Rect m n) (s : ℕ) :
    2 * (∫ x, wt x * (((rs X x)ᴴ * rs X x)^(s+1)).trace.re) ≤
      ((2:ℝ)*s+1)^(s+1)*
        (((∑ i, X i*(X i)ᴴ)^(s+1)).trace.re + ((∑ i, (X i)ᴴ*X i)^(s+1)).trace.re) *
        (∫ x : Space d, wt x) := by
  have h := gaussian_moment (fun i => herm (X i)) (fun i => herm_ok (X i)) s
  simp only [herm_series,herm_moment,herm_cov,block_trace,Complex.add_re] at h
  rw [←integral_const_mul]
  simpa only [mul_left_comm (2:ℝ)] using h

end
end MatrixMoment
#print axioms MatrixMoment.rectangular

