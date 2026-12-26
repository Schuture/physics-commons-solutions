import ReflectTrace
/- Quantitative trace domination for the shifts in L4, including the
   cancellation of the first-order anti-Hermitian term. -/
open Matrix Finset
open scoped Matrix ComplexConjugate Matrix.Norms.Frobenius
namespace Pressure
noncomputable section
set_option maxHeartbeats 1400000
variable {n : ℕ}

def stepBound (C : Mat n) (r : ℝ) :=
  (∀ X : Mat n, ‖X*C‖ ≤ Real.exp r*‖X‖) ∧
  (∀ X : Mat n, ‖X*Cᴴ‖ ≤ Real.exp r*‖X‖)

def normalizeStep (u : Mat n × ℝ) : Mat n := (Real.exp (-u.2) : ℂ) • u.1

theorem normalize_contract (u : Mat n × ℝ) (h : stepBound u.1 u.2) :
    contraction (normalizeStep u) := by
  have aux (C : Mat n) (hC : ∀ X, ‖X*C‖ ≤ Real.exp u.2*‖X‖)
      (X : Mat n) : ‖X*((Real.exp (-u.2) : ℂ) • C)‖ ≤ ‖X‖ := by
    rw [mul_smul_comm,norm_smul,Complex.norm_real,Real.norm_eq_abs,
      abs_of_pos (Real.exp_pos _),Real.exp_neg]
    exact (inv_mul_le_iff₀ (Real.exp_pos _)).mpr (hC X)
  refine ⟨aux _ h.1,?_⟩
  unfold normalizeStep
  rw [conjTranspose_smul,Complex.star_def,Complex.conj_ofReal]
  exact aux _ h.2

theorem chain_scale (B : Mat n) (w : List (Mat n × ℝ)) :
    chain B (w.map normalizeStep) =
      (Real.exp (-(w.map Prod.snd).sum) : ℂ) • chain B (w.map Prod.fst) := by
  induction w with
  | nil => simp
  | cons u w ih =>
    simp only [List.map_cons,List.sum_cons,chain_cons,normalizeStep,
      neg_add,Real.exp_add,Complex.ofReal_mul] at *
    rw [ih,mul_smul_comm,mul_smul_comm,smul_mul_assoc,smul_smul]
    congr 1
    exact mul_comm _ _

def sandwich (D : Mat n) (w : List (Mat n)) : Mat n :=
  (w.map (fun C => D*C*D)).prod

theorem move_left (D : Mat n) (w : List (Mat n)) :
    D*sandwich D w=chain (D*D) w*D := by
  induction w with
  | nil => simp [sandwich]
  | cons C w ih =>
    have h : sandwich D (C::w)=D*C*D*sandwich D w := by simp [sandwich]
    rw [h,chain_cons]
    simp only [mul_assoc] at *
    rw [ih]

theorem cyclic_sandwich (D : Mat n) (w : List (Mat n)) :
    (sandwich D w).trace=(chain (D*D) w).trace := by
  cases w with
  | nil => simp [sandwich]
  | cons C w =>
    have h : sandwich D (C::w)=D*C*D*sandwich D w := by simp [sandwich]
    rw [h,mul_assoc,move_left,← mul_assoc,trace_mul_comm,chain_cons]
    simp only [mul_assoc]

theorem shifted_trace (D : Mat n) (hD : Dᴴ=D) (w : List (Mat n × ℝ))
    (hc : ∀ u∈w,stepBound u.1 u.2) {m : ℕ} (hl : w.length=2*m) :
    ‖(sandwich D (w.map Prod.fst)).trace‖ ≤
      Real.exp ((w.map Prod.snd).sum) * ‖((D*D)^(2*m)).trace‖ := by
  have h := cyclic_contractions (D*D) (by simp [hD]) (w.map normalizeStep)
    (by
      intro C h
      obtain ⟨u,hu,rfl⟩ := List.mem_map.mp h
      exact normalize_contract u (hc u hu))
    (by simpa using hl : (w.map normalizeStep).length=2*m)
  rw [chain_scale,trace_smul,norm_smul,Complex.norm_real,Real.norm_eq_abs,
    abs_of_pos (Real.exp_pos _),Real.exp_neg,inv_mul_le_iff₀ (Real.exp_pos _)] at h
  rw [cyclic_sandwich]
  exact h

theorem anti_cancel (X K : Mat n) (hk : Kᴴ= -K) :
    ‖X*(1+K)‖^2=‖X‖^2+‖X*K‖^2 := by
  apply Complex.ofReal_injective
  rw [Complex.ofReal_add,← frob_trace,← frob_trace,← frob_trace,
    mul_add,mul_one,conjTranspose_add,add_mul,mul_add,mul_add]
  simp only [trace_add]
  have h : ((X*K)ᴴ*X).trace= - (Xᴴ*(X*K)).trace := by
    rw [conjTranspose_mul,hk,neg_mul,neg_mul,trace_neg,mul_assoc,
      trace_mul_comm K,mul_assoc]
  rw [h]
  ring

theorem near_one_right (C K E : Mat n) (r s : ℝ) (hs : 0≤s) (h : C=1+K+E)
    (hk : Kᴴ= -K) (hk' : ∀ X, ‖X*K‖ ≤ r*‖X‖) (he : ∀ X, ‖X*E‖ ≤ s*‖X‖)
    (X : Mat n) :
    ‖X*C‖ ≤ Real.exp (r^2/2+s)*‖X‖ := by
  have h₁ : ‖X*(1+K)‖ ≤ (1+r^2/2)*‖X‖ := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [anti_cancel _ _ hk,mul_pow]
    have hh := pow_le_pow_left₀ (norm_nonneg _) (hk' X) 2
    rw [mul_pow] at hh
    nlinarith [mul_nonneg (sq_nonneg (r^2/2)) (sq_nonneg ‖X‖)]
  rw [h,mul_add]
  apply (norm_add_le _ _).trans
  apply (add_le_add h₁ (he X)).trans
  rw [← add_mul]
  apply mul_le_mul_of_nonneg_right _ (norm_nonneg _)
  linarith [Real.add_one_le_exp (r^2/2+s)]


theorem skew_step (C K E : Mat n) (r s t : ℝ) (hs : 0≤s) (ht : r^2/2+s≤t)
    (h : C=1+K+E) (hk : Kᴴ= -K)
    (hk' : ∀ X, ‖X*K‖ ≤ r*‖X‖)
    (he : ∀ X, ‖X*E‖ ≤ s*‖X‖)
    (he' : ∀ X, ‖X*Eᴴ‖ ≤ s*‖X‖) :
    stepBound C t := by
  have hb (X : Mat n) := mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr ht) (norm_nonneg X)
  constructor
  · exact fun X => (near_one_right C K E r s hs h hk hk' he X).trans (hb X)
  · intro X
    have h0 : Cᴴ=1+ -K + Eᴴ := by rw [h,conjTranspose_add,conjTranspose_add,conjTranspose_one,hk]
    exact (near_one_right Cᴴ (-K) Eᴴ r s hs h0 (by simp [hk]) (by simpa using hk') he' X).trans (hb X)
end
end Pressure

#print axioms Pressure.shifted_trace
#print axioms Pressure.skew_step

