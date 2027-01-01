import ImgProofs.Angles
import ImgDefs.Explicit
import Mathlib.Analysis.Calculus.Taylor
import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
open scoped ContDiff
variable {m : ℕ} {f : ℝ → ℝ} {c x : ℝ}

theorem taylor_cancel_on (hm : 0 < m) (hf : ContDiff ℝ ∞ f)
    (hc : ∀ x, |x| ≤ 1 → |iteratedDeriv m f x| ≤ c) :
    |arc m true f - arc m false f| ≤ c / (Nat.factorial m : ℝ) := by
  obtain _|n := m
  · omega
  let b (i : ℕ) := (Nat.factorial i : ℝ)⁻¹ * iteratedDeriv i f 0
  let p (x : ℝ) := ∑ i ∈ Finset.range (n+1), b i * x^i
  have hc' : 0 ≤ c := (abs_nonneg _).trans (hc 0 (by norm_num))
  have he (x : ℝ) (hx : |x| ≤ 1) : |f x - p x| ≤ c / (Nat.factorial (n+1):ℝ) := by
    have hu : taylorWithinEval f n (Set.uIcc 0 x) 0 x = p x := by
      by_cases hz : (0:ℝ) = x
      · subst x
        rw [taylor_within_apply]
        unfold p
        refine Finset.sum_congr rfl fun i _ => ?_
        cases i <;> simp [b]
      rw [taylor_within_apply]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [iteratedDerivWithin_eq_iteratedDeriv (uniqueDiffOn_uIcc hz)
        (hf.contDiffAt.of_le (by simp)) Set.left_mem_uIcc, smul_eq_mul,sub_zero]
      unfold b
      ring
    rw [← hu]
    by_cases hz : (0:ℝ) = x
    · subst x
      simp only [taylorWithinEval_self,sub_self,abs_zero]
      positivity
    obtain ⟨y,hy',hy⟩ := taylor_mean_remainder_lagrange_iteratedDeriv (n:=n) hz
      (hf.contDiffOn.of_le (by norm_cast; simp))
    have hyu : |y| ≤ 1 := by
      have h1 := abs_le.mp hx
      change min 0 x < y ∧ y < max 0 x at hy'
      rw [abs_le]
      exact ⟨(le_min (by norm_num) h1.1).trans hy'.1.le,
        hy'.2.le.trans (max_le (by norm_num) h1.2)⟩
    rw [hy, abs_div,abs_mul,abs_pow,sub_zero,abs_of_pos (by positivity : (0:ℝ) < (n+1).factorial)]
    exact div_le_div_of_nonneg_right
      ((mul_le_of_le_one_right (abs_nonneg _) (pow_le_one₀ (abs_nonneg _) hx)).trans (hc y hyu))
      (by positivity)
  have hp : cosineMoment (n+1) (fun θ => p (cos θ)) = 0 := by
    simp only [cosineMoment,p,Finset.mul_sum]
    have hi (i : ℕ) : Continuous (fun θ => cos ((↑(n+1):ℝ)*θ)*(b i * cos θ^i)) := by fun_prop
    rw [intervalIntegral.integral_finsetSum (fun i _ => (hi i).intervalIntegrable _ _),
      Finset.sum_div]
    refine Finset.sum_eq_zero fun i h => ?_
    change cosineMoment (n+1) (fun θ => b i * cos θ^i) = 0
    rw [cosine_const (n+1) (b i) (fun θ => cos θ^i),
      monomial_zero (Finset.mem_range.mp h),mul_zero]
  have hp' : Continuous p := by unfold p; fun_prop
  have hf' := hf.continuous
  rw [arc_contrast _ hf', ← sub_zero (cosineMoment _ _), ← hp]
  unfold cosineMoment
  erw [← sub_div,← intervalIntegral.integral_sub
    (cos_ii _ (hf'.comp continuous_cos)) (cos_ii _ (hp'.comp continuous_cos)),
    abs_div,abs_of_pos pi_pos,div_le_iff₀ pi_pos, ← norm_eq_abs]
  have hπ := pi_pos
  simpa only [Function.comp_apply,sub_zero,abs_of_pos hπ] using
    (intervalIntegral.norm_integral_le_of_norm_le_const (a:=0) (b:=π)
      (f:=fun θ => cos ((↑(n+1):ℝ)*θ)*f (cos θ) - cos ((↑(n+1):ℝ)*θ)*p (cos θ))
      (C:=c / (Nat.factorial (n+1):ℝ)) (fun θ _ => by
        rw [← mul_sub,norm_eq_abs,abs_mul]
        exact (mul_le_of_le_one_left (abs_nonneg _) (abs_cos_le_one _)).trans
          (he _ (abs_cos_le_one _))))

theorem taylor_cancel (hm : 0 < m) (hf : ContDiff ℝ ∞ f)
    (hc : ∀ x, |iteratedDeriv m f x| ≤ c) :
    |arc m true f - arc m false f| ≤ c / (Nat.factorial m : ℝ) := by
  exact taylor_cancel_on hm hf fun x _ => hc x

end Img.Proofs
