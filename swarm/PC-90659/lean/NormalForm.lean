import Mathlib
/- The standard Gaussian as a density on finite-dimensional real Euclidean space.
   It suffices to keep the common normalization on both sides of every inequality. -/
open MeasureTheory Finset
open scoped RealInnerProductSpace
namespace MatrixMoment
noncomputable section
set_option maxHeartbeats 2000000
abbrev Space (d : ℕ) := EuclideanSpace ℝ (Fin d)
variable {d : ℕ}
def wt (x : Space d) : ℝ := Real.exp (-(‖x‖^2)/2)

theorem weighted {f : Space d → ℝ} (hf : Function.HasTemperateGrowth f) :
    Integrable (fun x => wt x * f x) := by
  obtain ⟨k,C,hC,hb⟩ := hf.norm_iteratedFDeriv_le_uniform 0
  have hh : Integrable (fun x : Space d => Real.exp (-(‖x‖^2)/4)) := by
    have h := GaussianFourier.integrable_cexp_neg_mul_sq_norm_add
      (show 0 < ((1/4:ℝ):ℂ).re by simp) 0 (0 : Space d)
    convert h.norm using 1
    ext x
    simp only [Complex.norm_exp,zero_mul,add_zero,Complex.neg_re,neg_mul,←Complex.ofReal_pow,
      ←Complex.ofReal_mul,Complex.ofReal_re]
    ring_nf
  refine (hh.const_mul (C*Real.exp ((k:ℝ)^2))).mono'
    ((show Continuous (fun x => wt x * f x) from ?_).aestronglyMeasurable) ?_
  · exact Continuous.mul (by unfold wt; fun_prop) hf.1.continuous
  filter_upwards with x
  have hfx : ‖f x‖ ≤ C*(1+‖x‖)^k := by simpa using hb 0 (le_refl _) x
  rw [norm_mul, Real.norm_of_nonneg (show 0 ≤ wt x from (Real.exp_pos _).le)]
  have hx : (1 + ‖x‖)^k ≤ Real.exp (k*‖x‖) := by
    rw [Real.exp_nat_mul]
    exact pow_le_pow_left₀ (by positivity) (by simpa [add_comm] using Real.add_one_le_exp ‖x‖) k
  have h := (Real.exp_pos (-(‖x‖^2)/2)).le
  unfold wt
  refine (mul_le_mul_of_nonneg_left
    (hfx.trans (mul_le_mul_of_nonneg_left hx hC)) h).trans ?_
  rw [mul_left_comm,←Real.exp_add,mul_assoc,←Real.exp_add]
  apply mul_le_mul_of_nonneg_left _ hC
  apply Real.exp_le_exp.mpr
  nlinarith [sq_nonneg ((k:ℝ)-‖x‖/2)]


theorem weighted_one (d : ℕ) : Integrable (wt (d:=d)) := by
  simpa using weighted (d:=d) (Function.HasTemperateGrowth.const (1:ℝ))

theorem projected (i : Fin d) : Function.HasTemperateGrowth (fun x : Space d => x i) :=
  (EuclideanSpace.proj (𝕜:=ℝ) i).hasTemperateGrowth

def basis (i : Fin d) : Space d := EuclideanSpace.single i 1

theorem wt_line (i : Fin d) (x : Space d) :
    HasLineDerivAt ℝ wt (-(wt x * x i)) x (basis i) := by
  have h : HasDerivAt (fun t : ℝ => x + t • basis i) (basis i) 0 := by
    simpa using (((hasDerivAt_id' (0 : ℝ)).smul_const (basis i)).const_add x)
  have h' := (h.norm_sq.neg.div_const 2).exp
  unfold HasLineDerivAt wt
  convert h' using 1
  simp [basis,EuclideanSpace.inner_single_right]
  <;> ring

theorem ibp (i : Fin d) (f f' : Space d → ℝ) (hf : Function.HasTemperateGrowth f)
    (hg : Function.HasTemperateGrowth f')
    (hd : ∀ x, HasLineDerivAt ℝ f (f' x) x (basis i)) :
    (∫ x, wt x * (x i * f x)) = ∫ x, wt x * f' x := by
  have hn : Integrable (fun x => -(wt x * x i) * f x) := by
    simp only [neg_mul,mul_assoc]
    exact (weighted ((projected i).mul hf)).neg
  have he := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable
    (f:=wt) (f':=fun x => -(wt x * x i)) (g:=f) (g':=f') (v:=basis i)
    (B:=ContinuousLinearMap.mul ℝ ℝ) (μ:=volume)
    hn (weighted hg) (weighted hf) (fun x _ => wt_line i x) (fun x _ => hd x)
  change (∫ x, wt x * f' x) = - ∫ x, -(wt x * x i) * f x at he
  simpa only [neg_mul,mul_assoc,integral_neg,neg_neg] using he.symm
end
end MatrixMoment
#print axioms MatrixMoment.weighted
#print axioms MatrixMoment.ibp

