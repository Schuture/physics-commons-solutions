import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.Analysis.Matrix.Normed
import Mathlib.LinearAlgebra.Eigenspace.Triangularizable
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.SpecialFunctions.Complex.LogBounds
import Mathlib.Tactic
/- Unitary triangularization for the log-determinant estimate (P31). -/
open Matrix Finset Module
open scoped Matrix ComplexConjugate

namespace Pressure
noncomputable section
set_option maxHeartbeats 1400000
abbrev Mat (n : ℕ) := Matrix (Fin n) (Fin n) ℂ
variable {n : ℕ}

theorem norm_form (x : Fin n → ℂ) :
    star x ⬝ᵥ x = ((∑ i, ‖x i‖^2 : ℝ) : ℂ) := by
  unfold dotProduct
  rw [Complex.ofReal_sum]
  apply sum_congr rfl
  intro i _
  simp only [Pi.star_apply, Complex.star_def, Complex.conj_mul', Complex.ofReal_pow]

theorem choose_eigen (A : Mat (n+1)) :
    ∃ (a : ℂ) (v : Fin (n+1) → ℂ),
      A *ᵥ v=a • v ∧ star v ⬝ᵥ v=1 ∧ v 0 ≠ 1 := by
  obtain ⟨a,ha⟩ := Module.End.exists_eigenvalue (Matrix.toLin' A)
  obtain ⟨x,hx⟩ := ha.exists_hasEigenvector
  have he : A *ᵥ x=a • x := hx.apply_eq_smul
  have hne : x≠0 := hx.2
  let b := ∑ i, ‖x i‖^2
  have hb : 0<b := by
    obtain ⟨i,hi⟩ := Function.ne_iff.mp hne
    change x i ≠ 0 at hi
    exact sum_pos' (fun _ _ => sq_nonneg _) ⟨i,mem_univ _,sq_pos_of_ne_zero (norm_ne_zero_iff.mpr hi)⟩
  let c : ℂ := ↑(Real.sqrt b)
  have hc : c≠0 := Complex.ofReal_ne_zero.mpr (Real.sqrt_pos.mpr hb).ne'
  let v := c⁻¹ • x
  have hv : A *ᵥ v=a • v := by
    unfold v
    rw [Matrix.mulVec_smul,he,smul_comm]
  have hv' : star v ⬝ᵥ v =1 := by
    have h₁ : star x ⬝ᵥ x = c^2 := by
      rw [norm_form]
      unfold c
      rw [← Complex.ofReal_pow,Real.sq_sqrt hb.le]
    have h₂ : star (c⁻¹)=c⁻¹ := by simp [c]
    unfold v
    rw [star_smul,smul_dotProduct,dotProduct_smul,h₁,h₂,smul_eq_mul,smul_eq_mul]
    field_simp
  by_cases h : v 0=1
  · refine ⟨a,-v,by rw [Matrix.mulVec_neg,hv,smul_neg],by simp [hv'],by norm_num [h]⟩
  exact ⟨a,v,hv,hv',h⟩

/-- Map the first coordinate vector to a prescribed unit vector. -/
theorem first_col {v : Fin (n+1) → ℂ} (hv : star v ⬝ᵥ v=1) (hv0 : v 0 ≠ 1) :
    ∃ U : Mat (n+1), Uᴴ * U = 1 ∧ U *ᵥ Pi.single 0 1 = v := by
  let e : Fin (n+1) → ℂ := Pi.single 0 1
  let d := e-v
  let w := star (d 0)
  have hw : w ≠ 0 := by
    apply star_ne_zero.mpr
    change e 0 - v 0 ≠ 0
    simpa [e] using sub_ne_zero.mpr hv0.symm
  have hw' : star w ≠ 0 := star_ne_zero.mpr hw
  have hd : star d ⬝ᵥ d = w+star w := by
    unfold w
    rw [star_star]
    unfold d e
    rw [star_sub,Pi.star_single,star_one,sub_dotProduct,dotProduct_sub,dotProduct_sub,
      hv,single_dotProduct,single_dotProduct,dotProduct_single]
    simp
    <;> ring
  let P := vecMulVec d (star d)
  have hp : Pᴴ=P := by rw [conjTranspose_vecMulVec,star_star]
  have hp' : P*P = (w+star w) • P := by
    unfold P
    rw [vecMulVec_mul_vecMulVec,hd,vecMulVec_smul]
  refine ⟨1-w⁻¹ • P,?_,?_⟩
  · rw [conjTranspose_sub,conjTranspose_one,conjTranspose_smul,hp,star_inv₀]
    rw [sub_mul,one_mul,mul_sub,mul_one,smul_mul_assoc,mul_smul_comm,hp']
    ext i j
    simp only [Matrix.sub_apply,Matrix.smul_apply,smul_eq_mul]
    field_simp
    <;> ring
  rw [sub_mulVec,one_mulVec,Matrix.smul_mulVec]
  have he : P *ᵥ Pi.single 0 1 = w • d := by
    rw [mulVec_single_one]
    ext i
    rw [col_apply]
    change d i * w = w * d i
    exact mul_comm _ _
  rw [he,inv_smul_smul₀ hw]
  exact sub_sub_cancel e v

theorem first_eigen (A : Mat (n+1)) :
    ∃ U : Mat (n+1), Uᴴ*U=1 ∧ ∀ i : Fin n,(Uᴴ*A*U) i.succ 0=0 := by
  obtain ⟨a,v,he,hv,hv'⟩ := choose_eigen A
  obtain ⟨U,hU,h₀⟩ := first_col hv hv'
  have he₁ : Uᴴ *ᵥ v = Pi.single 0 1 := by rw [← h₀,mulVec_mulVec,hU,one_mulVec]
  have he₂ : (Uᴴ*A*U).col 0 = a • Pi.single 0 1 := by
    rw [← mulVec_single_one,← mulVec_mulVec,h₀,← mulVec_mulVec,he,mulVec_smul,he₁]
  refine ⟨U,hU,fun i => ?_⟩
  have h := congrFun he₂ i.succ
  simpa using h


def extend (W : Mat n) : Mat (n+1) :=
  Matrix.of fun i j => Fin.cases (Fin.cases 1 (fun _ => 0) j)
      (fun i₀ => Fin.cases 0 (fun j₀ => W i₀ j₀) j) i

@[simp] theorem extend_z_z (W : Mat n) : extend W 0 0 = 1 := rfl
@[simp] theorem extend_s_z (W : Mat n) (i : Fin n) : extend W i.succ 0 = 0 := rfl
@[simp] theorem extend_z_s (W : Mat n) (j : Fin n) : extend W 0 j.succ = 0 := rfl
@[simp] theorem extend_s_s (W : Mat n) (i j : Fin n) :
    extend W i.succ j.succ = W i j := rfl

theorem extend_unitary (W : Mat n) (hW : Wᴴ*W=1) :
    (extend W)ᴴ*extend W=1 := by
  ext i j
  cases i using Fin.cases <;> cases j using Fin.cases
  · simp [Matrix.mul_apply,Fin.sum_univ_succ,Matrix.one_apply]
  · rename_i j
    simp [Matrix.mul_apply,Fin.sum_univ_succ,Matrix.one_apply,(Fin.succ_ne_zero j).symm]
  · simp [Matrix.mul_apply,Fin.sum_univ_succ,Matrix.one_apply]
  rename_i i j
  have h := congrArg (fun M : Mat n => M i j) hW
  simpa [Matrix.mul_apply,Fin.sum_univ_succ,Matrix.one_apply] using h

theorem extend_conj (W : Mat n) (T : Mat (n+1))
    (ht : ∀ i : Fin n, T i.succ 0=0)
    (h : (Wᴴ*(T.submatrix Fin.succ Fin.succ)*W).IsUpperTriangular) :
    ((extend W)ᴴ*T*extend W).IsUpperTriangular := by
  intro i j hlt
  change j < i at hlt
  cases i using Fin.cases with
  | zero => simp [Fin.lt_def] at hlt
  | succ i =>
    cases j using Fin.cases with
    | zero => simp [Matrix.mul_apply,Fin.sum_univ_succ,ht]
    | succ j =>
      have h' := @h i j (show j < i from Nat.lt_of_succ_lt_succ hlt)
      simpa [Matrix.mul_apply,Fin.sum_univ_succ] using h'

theorem schur_unitary (A : Mat n) :
    ∃ U : Mat n, Uᴴ*U=1 ∧ (Uᴴ*A*U).IsUpperTriangular := by
  induction n with
  | zero =>
    refine ⟨1,by simp,?_⟩
    intro i
    exact Fin.elim0 i
  | succ n ih =>
    obtain ⟨U,hU,ht⟩ := first_eigen A
    obtain ⟨W,hW,h⟩ := ih ((Uᴴ*A*U).submatrix Fin.succ Fin.succ)
    refine ⟨U*extend W,?_,?_⟩
    · rw [conjTranspose_mul,mul_assoc,← mul_assoc Uᴴ U,hU,one_mul,extend_unitary W hW]
    rw [conjTranspose_mul]
    simpa only [mul_assoc] using extend_conj W (Uᴴ*A*U) ht h
end
end Pressure

#print axioms Pressure.schur_unitary
