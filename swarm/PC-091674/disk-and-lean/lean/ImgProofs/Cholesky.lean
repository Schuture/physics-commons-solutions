import ImgProofs.MatrixNorm

noncomputable section
namespace Img.Proofs
open Matrix Real
variable {m : ℕ} {C : ℝ} {X : Mat m}

def schurStep (A : Mat (m+1)) : Mat m := Matrix.of fun i j =>
  A i.succ j.succ - A i.succ 0 / A 0 0 * A 0 j.succ

def prependRoot (A : Mat (m+1)) (R : Mat m) : Mat (m+1) := Matrix.of fun i =>
  Fin.cons (α:=fun _ => Fin (m+1) → ℝ)
    (Fin.cons (α:=fun _ => ℝ) (√(A 0 0)) (fun _ => 0))
    (fun i => Fin.cons (α:=fun _ => ℝ) (A i.succ 0 / √(A 0 0)) (R i)) i

theorem strict_diag (hs : ∀ v ≠ (0 : Vec m), 0 < formVal X v) (i : Fin m) :
    0 < X i i := by
  have he := hs (Pi.single i 1) (by intro h; simpa using congrFun h i)
  simpa [formVal,dotProduct_mulVec,single_vecMul,dotProduct,Pi.single_apply] using he

theorem schur_strict (A : Mat (m+1)) (hs : ∀ v ≠ (0 : Vec (m+1)), 0 < formVal A v)
    (v : Vec m) (hv : v ≠ 0) : 0 < formVal (schurStep A) v := by
  let z := ∑ j, A 0 j.succ * v j
  let w : Vec (m+1) := Fin.cons (-z / A 0 0) v
  have hn : w ≠ 0 := fun he => hv (funext fun i => by simpa [w] using congrFun he i.succ)
  have hx : (A *ᵥ w) 0 = 0 := by
    rw [mulVec,dotProduct,Fin.sum_univ_succ]
    change A 0 0 * (-z / A 0 0) + z = 0
    rw [mul_div_cancel₀ _ (strict_diag hs 0).ne',neg_add_cancel]
  have hy (i : Fin m) : (A *ᵥ w) i.succ = (schurStep A *ᵥ v) i := by
    simp only [mulVec,dotProduct,Fin.sum_univ_succ,w,Fin.cons_zero,Fin.cons_succ,
      schurStep,Matrix.of_apply,sub_mul,Finset.sum_sub_distrib,mul_assoc (A _ _ / A 0 0),
      ← Finset.mul_sum]
    unfold z
    ring
  have hp := hs w hn
  rw [formVal,dotProduct,Fin.sum_univ_succ,hx,mul_zero,zero_add] at hp
  simp only [hy,w,Fin.cons_succ] at hp
  exact hp

theorem prepend_positive (A : Mat (m+1)) (ha : 0 < A 0 0) (h : PositiveLower X) :
    PositiveLower (prependRoot A X) := by
  constructor
  · intro i j hij
    change i < j at hij
    cases j using Fin.cases with
    | zero => exact (not_lt_of_ge (Fin.zero_le _) hij).elim
    | succ j =>
      cases i using Fin.cases with
      | zero => simp [prependRoot]
      | succ i =>
        simpa [prependRoot] using h.triangle (i:=i) (j:=j) (Fin.succ_lt_succ_iff.mp hij)
  · intro i
    cases i using Fin.cases with
    | zero => simpa [prependRoot] using sqrt_pos.mpr ha
    | succ i => simpa [prependRoot] using h.positive i

theorem prepend_factor (A : Mat (m+1)) (ha : 0 < A 0 0) (hs : ∀ i j, A i j = A j i)
    (he : X*Xᵀ = schurStep A) : prependRoot A X * (prependRoot A X)ᵀ = A := by
  have hp := sqrt_pos.mpr ha
  ext i j
  rw [Matrix.mul_apply,Fin.sum_univ_succ]
  cases i using Fin.cases <;> cases j using Fin.cases <;>
    simp only [transpose_apply,prependRoot,Matrix.of_apply,Fin.cons_zero,Fin.cons_succ,
      mul_zero,zero_mul,Finset.sum_const_zero,add_zero]
  · exact mul_self_sqrt ha.le
  · rw [mul_div_cancel₀ _ hp.ne',hs]
  · rw [div_mul_cancel₀ _ hp.ne']
  · rename_i i j
    change _ + (X*Xᵀ) i j = _
    rw [he,schurStep,Matrix.of_apply,hs j.succ 0,div_mul_div_comm,
      mul_self_sqrt ha.le]
    ring

theorem factor_exists (A : Mat m) (hs : ∀ i j, A i j = A j i)
    (hp : ∀ v ≠ (0 : Vec m), 0 < formVal A v) :
    ∃ X : Mat m, PositiveLower X ∧ X*Xᵀ = A := by
  induction m with
  | zero =>
    exact ⟨0,⟨fun i => Fin.elim0 i,fun i => Fin.elim0 i⟩,by ext i; exact Fin.elim0 i⟩
  | succ m ih =>
    have he (i j : Fin m) : schurStep A i j = schurStep A j i := by
      simp only [schurStep,Matrix.of_apply]
      rw [hs i.succ j.succ, hs i.succ 0,hs j.succ 0]
      ring
    obtain ⟨R,hr,hR⟩ := ih (schurStep A) he (schur_strict A hp)
    exact ⟨prependRoot A R,prepend_positive A (strict_diag hp 0) hr,
      prepend_factor A (strict_diag hp 0) hs hR⟩

end Img.Proofs
