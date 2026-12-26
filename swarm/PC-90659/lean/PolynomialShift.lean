import GaussianTransfer
/- Each homogeneous term in the shifted, normalized transfer has a
   polynomial coefficient bound. Only the first has to be skew adjoint. -/
open Matrix Finset MeasureTheory
open scoped InnerProductSpace Matrix Real ComplexConjugate Matrix.Norms.Frobenius
namespace Pressure
noncomputable section
set_option maxHeartbeats 1400000

variable {n : ℕ}

def polyCost (m : ℕ) (x : ℝ) := 2*((m:ℝ)+1)*x^2

theorem shift_scalar (m : ℕ) {x : ℝ} (hx : 0≤x) :
    Real.exp (polyCost m x)+2*x^(m+2) ≤ Real.exp (polyCost (m+1) x) := by
  have h : x ≤ Real.exp (2*x^2) := by
    nlinarith [Real.add_one_le_exp (2*x^2),sq_nonneg (x-1),sq_nonneg x]
  have hh := pow_le_pow_left₀ hx h m
  rw [← Real.exp_nat_mul] at hh
  have hp : x^m ≤ Real.exp (polyCost m x) := by
    apply hh.trans (Real.exp_le_exp.mpr _)
    unfold polyCost
    nlinarith [sq_nonneg x]
  have he : polyCost (m+1) x=polyCost m x+2*x^2 := by
    simp [polyCost]
    ring
  rw [he,Real.exp_add,pow_add]
  apply le_trans _ (mul_le_mul_of_nonneg_left (Real.add_one_le_exp _) (Real.exp_pos _).le)
  nlinarith [mul_le_mul_of_nonneg_right hp (sq_nonneg x)]

theorem extend_step (C E : Mat n) (x : ℝ) (hx : 0≤x) (m : ℕ)
    (hc : stepBound C (polyCost m x))
    (he : ∀ X, ‖X*E‖ ≤ (2*x^(m+2))*‖X‖)
    (ha : ∀ X, ‖X*Eᴴ‖ ≤ (2*x^(m+2))*‖X‖) :
    stepBound (C+E) (polyCost (m+1) x) := by
  have h (C D : Mat n)
      (hC : ∀ X, ‖X*C‖ ≤ Real.exp (polyCost m x)*‖X‖)
      (hD : ∀ X, ‖X*D‖ ≤ (2*x^(m+2))*‖X‖)
      (X : Mat n) : ‖X*(C+D)‖ ≤ Real.exp (polyCost (m+1) x)*‖X‖ := by
    rw [mul_add]
    apply (norm_add_le _ _).trans
    apply (add_le_add (hC X) (hD X)).trans
    rw [← add_mul]
    exact mul_le_mul_of_nonneg_right (shift_scalar m hx) (norm_nonneg _)
  exact ⟨h _ _ hc.1 he, by rw [conjTranspose_add]; exact h _ _ hc.2 ha⟩

theorem polynomial_step (K : Mat n) (P : ℕ → Mat n) (x : ℝ) (hx : 0≤x) (m : ℕ)
    (hk : Kᴴ= -K) (h₁ : ∀ X, ‖X*K‖ ≤ (2*x)*‖X‖)
    (h₂ : ∀ i<m, ∀ X, ‖X*P i‖ ≤ (2*x^(i+2))*‖X‖)
    (h₃ : ∀ i<m, ∀ X, ‖X*(P i)ᴴ‖ ≤ (2*x^(i+2))*‖X‖) :
    stepBound (1+K+∑ i∈range m,P i) (polyCost m x) := by
  induction m with
  | zero =>
    rw [sum_range_zero]
    exact skew_step _ K 0 (2*x) 0 _ (by simp) (by simp [polyCost]; linarith) rfl hk h₁
      (by simp) (by simp)
  | succ m ih =>
    rw [sum_range_succ,← add_assoc]
    exact extend_step _ _ x hx m
      (ih (fun i hi => h₂ i (by omega)) (fun i hi => h₃ i (by omega)))
      (h₂ m (by omega)) (h₃ m (by omega))

structure ShiftPrice (C : Mat n) (t : ℝ) where
  count : ℕ
  x : ℝ
  small : 0 ≤ x
  cost : polyCost count x ≤ t
  K : Mat n
  P : ℕ → Mat n
  expansion : C = 1+K+∑ i∈range count,P i
  skew : Kᴴ = -K
  linear : ∀ X, ‖X*K‖ ≤ (2*x)*‖X‖
  bound : ∀ i<count, ∀ X, ‖X*P i‖ ≤ (2*x^(i+2))*‖X‖
  adj : ∀ i<count, ∀ X, ‖X*(P i)ᴴ‖ ≤ (2*x^(i+2))*‖X‖

theorem ShiftPrice.bound_step {C : Mat n} {t : ℝ} (s : ShiftPrice C t) :
    stepBound C t := by
  have h := polynomial_step s.K s.P s.x s.small s.count s.skew s.linear s.bound s.adj
  rw [← s.expansion] at h
  have k (X : Mat n) := mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr s.cost) (norm_nonneg X)
  exact ⟨fun X => (h.1 X).trans (k X),fun X => (h.2 X).trans (k X)⟩

variable {m : ℕ} {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [MeasurableSpace E] [MeasurableAdd E] (μ : Measure E) [SigmaFinite μ]
    [μ.IsAddRightInvariant]

theorem subgaussian_of_polynomial (T : E → Mat n) (l : Fin m → E) (hm : Even m)
    (hT : ∀ i a b, Integrable (fun x => weightStep T (l i) x a b) μ)
    (h0 : ∀ a b, Integrable (fun x => weightStep T 0 x a b) μ)
    (D : Mat n) (hD : Dᴴ=D) (hB : gaussianStep μ T 0=D*D)
    (C : Fin m → Mat n) (hC : ∀ i,gaussianStep μ T (l i)=D*C i*D)
    (p : ∀ i,ShiftPrice (C i) (‖l i‖^2/2)) :
    ‖fieldTrace μ T l‖ ≤ Real.exp (∑ i, ‖l i‖^2) * ‖fieldTrace μ T (0:Fin m → E)‖ :=
  tilted_subgaussian μ T l hm hT h0 D hD hB C hC (fun i => (p i).bound_step)

end
end Pressure
#print axioms Pressure.polynomial_step
#print axioms Pressure.subgaussian_of_polynomial
