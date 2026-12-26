import Mathlib.Tactic
open Finset
/- The two active-transfer reindexings in (U38), including an arbitrary
   window u on the direct transfer. Take the indicator in the application. -/
namespace Trial
noncomputable section
set_option maxHeartbeats 1800000
variable {ι : Type*} [Fintype ι]

theorem swap_exchange (e : Equiv.Perm ι) (he : ∀ i, e (e i)=i)
    (w u b : ι → ℝ) (hw : ∀ i, w (e i)=w i) :
    (∑ i, u i*w i*(1-b i))/2 -
    (∑ i, u i*w i*(1-b i)*u (e i)*b (e i))/2 =
    (∑ i, u i*w i)/2 -
    (∑ i, u i*w i*b i) +
    (∑ i, u i*w i*b i*(1-u (e i)))/2 +
    (∑ i, u i*w i*b i*u (e i)*b (e i))/2 := by
  have h := Equiv.sum_comp e (fun i => u i*w i*b i*u (e i))
  simp only [he, hw] at h
  simp only [Finset.sum_div, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  have h' : (∑ i, (u i*w i*b i*u (e i)/2 - u (e i)*w i*b (e i)*u i/2)) = 0 := by
    rw [sum_sub_distrib, ← Finset.sum_div, ← Finset.sum_div, h, sub_self]
  rw [← sub_eq_zero, ← h', ← sum_sub_distrib]
  exact sum_congr rfl fun i _ => by ring

theorem crossing_bound (e : Equiv.Perm ι) (he : ∀ i, e (e i)=i)
    (w u b : ι → ℝ) (hw : ∀ i, w (e i)=w i) (hw0 : ∀ i, 0 ≤ w i)
    (hu0 : ∀ i, 0 ≤ u i) (hu : ∀ i, u i ≤ 1) :
    (∑ i, u i*w i*b i*u (e i)*b (e i))/2 ≤ (∑ i, u i*w i*b i^2)/2 := by
  have h := Equiv.sum_comp e (fun i => u i*w i*(b i)^2*u (e i))
  simp only [he, hw] at h
  have hc : 2 * ∑ i, u i*w i*b i*u (e i)*b (e i) ≤
      (∑ i, u i*w i*(b i)^2*u (e i)) + (∑ i, u (e i)*w i*(b (e i))^2*u i) := by
    rw [← sum_add_distrib, Finset.mul_sum]
    apply sum_le_sum
    intro i _
    have p := mul_nonneg (mul_nonneg (mul_nonneg (hu0 i) (hw0 i)) (hu0 (e i)))
      (sq_nonneg (b i-b (e i)))
    linarith
  rw [h] at hc
  have hu' : (∑ i, u i*w i*(b i)^2*u (e i)) ≤ ∑ i, u i*w i*b i^2 := by
    exact sum_le_sum fun i _ => mul_le_of_le_one_right
      (mul_nonneg (mul_nonneg (hu0 i) (hw0 i)) (sq_nonneg _)) (hu _)
  linarith

#print axioms Trial.swap_exchange
#print axioms Trial.crossing_bound
end
end Trial

