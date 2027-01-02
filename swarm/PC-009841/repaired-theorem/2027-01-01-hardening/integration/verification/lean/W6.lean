import Mathlib

/- Independent finite parts of the optical sampling checks.
   All L1 expressions here are twice TV for probability distributions.
   There is no formalization of the infinite oscillator in this file. -/

namespace W6
open Finset

variable {ι κ : Type*}

private theorem scaled_cost (s : Finset ι) (p q : ℝ) (hp : 0 ≤ p)
    (u v : ι → ℝ) (hv : ∀ i ∈ s, 0 ≤ v i) (sv : ∑ i ∈ s, v i = 1) :
    p * ∑ i ∈ s, |u i - v i| ≤ (∑ i ∈ s, |p * u i - q * v i|) + |q-p| := by
  rw [mul_sum]
  calc
    _ ≤ ∑ i ∈ s, (|p * u i - q * v i| + |q-p| * v i) := by
      apply sum_le_sum
      intro i hi
      rw [← abs_of_nonneg hp, ← abs_mul, abs_of_nonneg hp]
      convert abs_add_le (p * u i - q * v i) ((q-p)*v i) using 1
      · congr 1
        ring
      · rw [abs_mul, abs_of_nonneg (hv i hi)]
    _ = _ := by rw [sum_add_distrib, ← mul_sum, sv, mul_one]

/-- Conditional L1 cost with arbitrary fallback when an event mass is zero.
The vectors a and b contain the masses outside the event. -/
theorem conditional_max (s : Finset ι) (t : Finset κ) (p q : ℝ)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (u v : ι → ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hv : ∀ i ∈ s, 0 ≤ v i)
    (su : ∑ i ∈ s, u i = 1) (sv : ∑ i ∈ s, v i = 1)
    (a b : κ → ℝ) (ha : ∑ j ∈ t, a j = 1-p) (hb : ∑ j ∈ t, b j = 1-q) :
    max p q * ∑ i ∈ s, |u i - v i| ≤
      (∑ i ∈ s, |p * u i - q * v i|) + ∑ j ∈ t, |a j - b j| := by
  have h : |q-p| ≤ ∑ j ∈ t, |a j - b j| := by
    rw [show q-p = ∑ j ∈ t, (a j - b j) by rw [sum_sub_distrib, ha, hb]; ring]
    exact abs_sum_le_sum_abs _ _
  rcases le_total q p with hq'|hp'
  · rw [max_eq_left hq']
    exact (scaled_cost _ _ _ hp u v hv sv).trans (add_le_add_right h _)
  · rw [max_eq_right hp']
    have z := scaled_cost s q p hq v u hu su
    simp_rw [abs_sub_comm (v _) (u _), abs_sub_comm (q * v _) (p * u _),
      abs_sub_comm p q] at z
    exact z.trans (add_le_add_right h _)

/-- Exact finite recursion for first success, with any probability law at zero
attempts. q is the probability of a hit in the approximating generator. -/
theorem cap (s : Finset ι) (p q : ℝ) (hp : 0 ≤ p) (hp1 : p ≤ 1)
    (u v : ι → ℝ) (r : ℕ → ι → ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (su : ∑ i ∈ s, u i = 1)
    (hr : ∀ n, ∀ i ∈ s, 0 ≤ r n i) (sr : ∀ n, ∑ i ∈ s, r n i = 1)
    (hstep : ∀ n, ∀ i ∈ s, r (n+1) i = q * v i + (1-q)*r n i)
    (D : ℝ) (hD : (∑ i ∈ s, |p * u i - q * v i|) + |q-p| ≤ D) (n : ℕ) :
    p * ∑ i ∈ s, |u i - r n i| ≤ 2*p*(1-p)^n + D*(1-(1-p)^n) := by
  have h0 : 0 ≤ 1-p := sub_nonneg.mpr hp1
  induction n with
  | zero =>
    have h : (∑ i ∈ s, |u i - r 0 i|) ≤ 2 := by
      calc
        _ ≤ ∑ i ∈ s, (u i + r 0 i) := by
          apply sum_le_sum
          intro i hi
          simpa only [abs_of_nonneg (hu i hi), abs_of_nonneg (hr 0 i hi)]
            using abs_sub (u i) (r 0 i)
        _ = _ := by rw [sum_add_distrib, su, sr]; norm_num
    simp only [pow_zero, mul_one, sub_self, mul_zero, add_zero]
    rw [mul_comm 2 p]
    exact mul_le_mul_of_nonneg_left h hp
  | succ n ih =>
    have h : (∑ i ∈ s, |u i - r (n+1) i|) ≤
        D + (1-p) * ∑ i ∈ s, |u i - r n i| := by
      calc
        _ ≤ ∑ i ∈ s, (|p*u i - q*v i| + |q-p| * r n i +
            (1-p) * |u i - r n i|) := by
          apply sum_le_sum
          intro i hi
          have split : u i - r (n+1) i =
              (p*u i - q*v i + (q-p)*r n i) + (1-p)*(u i-r n i) := by
            rw [hstep n i hi]
            ring
          rw [split]
          apply (abs_add_le _ _).trans
          rw [abs_mul (1-p), abs_of_nonneg h0]
          apply add_le_add_left
          apply (abs_add_le _ _).trans
          rw [abs_mul, abs_of_nonneg (hr n i hi)]
        _ ≤ _ := by
          rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← mul_sum, sr, mul_one]
          exact add_le_add_left hD _
    calc
      _ ≤ p * (D + (1-p) * ∑ i ∈ s, |u i - r n i|) :=
        mul_le_mul_of_nonneg_left h hp
      _ = p*D + (1-p) * (p * ∑ i ∈ s, |u i - r n i|) := by ring
      _ ≤ p*D + (1-p) * (2*p*(1-p)^n + D*(1-(1-p)^n)) :=
        add_le_add_right (mul_le_mul_of_nonneg_left ih h0) _
      _ = _ := by rw [pow_succ]; ring

/-- Conditional variance identity on any fiber, including a zero column.
The condition on g says it is a posterior mean when the mass is positive. -/
theorem fiber (s : Finset ι) (w f : ι → ℝ) (g x : ℝ)
    (hg : (∑ i ∈ s, w i * f i) = (∑ i ∈ s, w i) * g) :
    (∑ i ∈ s, w i * (f i-x)^2) =
      ((∑ i ∈ s, w i * (f i)^2) - (∑ i ∈ s, w i) * g^2) +
      (∑ i ∈ s, w i) * (x-g)^2 := by
  calc
    _ = ∑ i ∈ s, (w i * (f i)^2 - (w i*f i)*(2*x) + w i*x^2) := by
      apply sum_congr rfl
      intro i hi
      ring
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, hg]
      ring

/-- Gram form of draw/redraw with row weights w and posterior mean g. -/
theorem positive_redraw (s : Finset ι) (t : Finset κ) (w : ι → κ → ℝ)
    (hw : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ w i j)
    (f : ι → ℝ) (g : κ → ℝ)
    (hg : ∀ j ∈ t, (∑ i ∈ s, w i j*f i) = (∑ i ∈ s, w i j) * g j) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ t, w i j * f i * g j := by
  rw [sum_comm]
  apply sum_nonneg
  intro j hj
  rw [← sum_mul, hg j hj, mul_assoc, ← sq]
  exact mul_nonneg (sum_nonneg (fun i hi => hw i hi j hj)) (sq_nonneg _)

/-- Hilbert space contraction used twice in the transformed blocks.
x and y denote Wv and R D* v (or W D v and Rv) after an interchange. -/
theorem block {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    (x y : V) (a b : ℝ) (hx : ‖x‖^2 ≤ a)
    (hy : ‖y‖^2 ≤ b) (hxy : inner ℝ x y = b) :
    ‖x-y‖^2 ≤ a-b := by
  rw [norm_sub_sq_real, hxy]
  linarith

/-- Weighted hit inequality. q is the selection law, w a deterministic
majorant (e.g. expected multiplicities), ℓ the likelihood ratio and h the
indicator of the large-likelihood set. The finite circuit sum plays the
role of the Haar expectation. -/
theorem list_hit (s : Finset ι) (t : Finset κ) (μ : κ → ℝ)
    (hμ : ∀ j ∈ t, 0 ≤ μ j) (w : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (q h ℓ : κ → ι → ℝ) (T : ℝ)
    (hℓ : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ ℓ j i)
    (hq : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ q j i ∧ q j i ≤ w i)
    (hh : ∀ i ∈ s, ∀ j ∈ t, T * h j i ≤ ℓ j i)
    (hmean : ∀ i ∈ s, ∑ j ∈ t, μ j * ℓ j i ≤ 1) :
    T * (∑ j ∈ t, μ j * ∑ i ∈ s, q j i * h j i) ≤ ∑ i ∈ s, w i := by
  simp_rw [mul_sum]
  rw [sum_comm]
  apply sum_le_sum
  intro i hi
  calc
    _ ≤ ∑ j ∈ t, (μ j * ℓ j i)*w i := by
      apply sum_le_sum
      intro j hj
      have hprod := (mul_le_mul_of_nonneg_right (hh i hi j hj) (hq i hi j hj).1).trans
        (mul_le_mul_of_nonneg_left (hq i hi j hj).2 (hℓ i hi j hj))
      convert mul_le_mul_of_nonneg_left hprod (hμ j hj) using 1 <;> ring
    _ ≤ w i := by
      rw [← sum_mul]
      exact mul_le_of_le_one_left (hw i hi) (hmean i hi)

open MeasureTheory
open scoped Interval

/-- One site of the embedding at *physical* occupation n+1.
Powers of sqrt x avoid any convention at x=0 for 0^0 beyond Nat powers. -/
noncomputable def J (n : ℕ) (x : ℝ) :=
  Real.sqrt ((n : ℝ) + 1) * (Real.sqrt x)^n

private theorem mono (n : ℕ) :
    (∫ x : ℝ in (0:ℝ)..1, x^n) = 1/((n:ℝ)+1) := by
  rw [integral_pow]
  simp

/-- One-coordinate norm identity in eq:click-isometry. -/
theorem norm_J (n : ℕ) :
    (∫ x : ℝ in (0:ℝ)..1, J n x ^ 2) = 1 := by
  calc
    _ = ∫ x : ℝ in (0:ℝ)..1, ((n:ℝ)+1) * x^n := by
      apply intervalIntegral.integral_congr
      intro x hx
      rw [Set.uIcc_of_le zero_le_one] at hx
      unfold J
      dsimp only
      rw [mul_pow, Real.sq_sqrt (by positivity), ← pow_mul, Nat.mul_comm n 2,
        pow_mul, Real.sq_sqrt hx.1]
    _ = _ := by
      rw [intervalIntegral.integral_const_mul, mono]
      field_simp

/-- Compare the actual lowering matrix element at occupation n+2 to
the compression J* sqrt(x) a J. The difference is exactly 1/sqrt(n+2). -/
theorem lowering_J (n : ℕ) :
    Real.sqrt ((n:ℝ)+2) -
      (∫ x : ℝ in (0:ℝ)..1, J n x * Real.sqrt x * Real.sqrt ((n:ℝ)+1) * J (n+1) x)
    = 1 / Real.sqrt ((n:ℝ)+2) := by
  have calcOne : (∫ x : ℝ in (0:ℝ)..1,
      J n x * Real.sqrt x * Real.sqrt ((n:ℝ)+1) * J (n+1) x) =
      ((n:ℝ)+1) * Real.sqrt ((n:ℝ)+2) / ((n:ℝ)+2) := by
    calc
      _ = ∫ x : ℝ in (0:ℝ)..1,
           (((n:ℝ)+1) * Real.sqrt ((n:ℝ)+2)) * x^(n+1) := by
        apply intervalIntegral.integral_congr
        intro x hx
        rw [Set.uIcc_of_le zero_le_one] at hx
        unfold J
        rw [Nat.cast_add, Nat.cast_one, show (n:ℝ)+1+1 = (n:ℝ)+2 by ring]
        have sq := Real.sq_sqrt (show 0 ≤ (n:ℝ)+1 by positivity)
        have px : ((Real.sqrt x) ^ (n+1))^2 = x^(n+1) := by
          rw [← pow_mul, Nat.mul_comm (n+1) 2, pow_mul, Real.sq_sqrt hx.1]
        calc
          _ = (Real.sqrt ((n:ℝ)+1))^2 * Real.sqrt ((n:ℝ)+2) *
             ((Real.sqrt x)^(n+1))^2 := by rw [pow_succ]; ring
          _ = _ := by rw [sq,px]
      _ = _ := by
        rw [intervalIntegral.integral_const_mul,mono,Nat.cast_add,Nat.cast_one]
        ring
  rw [calcOne]
  have h : 0 < Real.sqrt ((n:ℝ)+2) := by positivity
  have h' : 0 < (n:ℝ)+2 := by positivity
  field_simp
  nlinarith [Real.sq_sqrt h'.le]

end W6

#print axioms W6.conditional_max
#print axioms W6.cap
#print axioms W6.fiber
#print axioms W6.positive_redraw
#print axioms W6.block

#print axioms W6.list_hit

#print axioms W6.norm_J
#print axioms W6.lowering_J
