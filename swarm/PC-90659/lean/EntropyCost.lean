import Mathlib
/-! P1. Entropy absorption after the conditional change of variables.
    Hypotheses include the change-of-density formula and the
    integration-by-parts identity in the reference coordinates. -/

open MeasureTheory Finset Filter
noncomputable section

namespace Pressure.Cost

variable {ι : Type*} [Fintype ι]

def transport (x y j : ι → ℝ) : ℝ :=
  ∑ i, ((y i ^ 2 - x i ^ 2)/2 - Real.log (j i))

def correction (x y j : ι → ℝ) : ℝ :=
  ∑ i, (x i * (y i - x i) - j i + 1)

theorem displacement (x y j : ι → ℝ) (hj : ∀ i, 0 < j i) :
    (∑ i, (y i - x i)^2) / 2 + correction x y j ≤ transport x y j := by
  unfold transport correction
  rw [Finset.sum_div,← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun i _ => ?_
  linarith [Real.log_le_sub_one_of_pos (hj i)]

theorem local_bound (x y j : ι → ℝ) (hj : ∀ i, 0 < j i) (r f b E R H Z : ℝ)
    (hr : r^2 = ∑ i, (y i - x i)^2)
    (hZ : R - Z = H + transport x y j)
    (hb : R ≤ f + b*r + r^2/8 + E) :
    Z + 1/4*r^2 + H + correction x y j ≤ f + 2*b^2 + E := by
  have hd := displacement x y j hj
  rw [← hr] at hd
  linarith [sq_nonneg (r-4*b)]

variable {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]

/-- Here Z is log normalizing mass, H is log density ratio for the marginal.
    The rare set correction can be included in E. -/
theorem pressure_bound (X Y J : Ω → ι → ℝ) (r F b E R H : Ω → ℝ) (Z : ℝ)
    (hj : ∀ᵐ t ∂μ, ∀ i, 0 < J t i)
    (hr : ∀ᵐ t ∂μ, r t ^ 2 = ∑ i, (Y t i - X t i)^2)
    (hZ : ∀ᵐ t ∂μ, R t - Z = H t + transport (X t) (Y t) (J t))
    (hb : ∀ᵐ t ∂μ, R t ≤ F t + b t*r t + r t ^ 2/8 + E t)
    (hc : Integrable (fun t => correction (X t) (Y t) (J t)) μ)
    (hI : ∫ t, correction (X t) (Y t) (J t) ∂μ = 0)
    (hH : Integrable H μ) (hH0 : 0 ≤ ∫ t, H t ∂μ)
    (hr' : Integrable (fun t => r t^2) μ)
    (hF : Integrable F μ) (hb' : Integrable (fun t => b t^2) μ)
    (hE : Integrable E μ) :
    Z + (∫ t, r t^2 ∂μ)/4 ≤ (∫ t, F t ∂μ) + 2*(∫ t, b t^2 ∂μ) + ∫ t, E t ∂μ := by
  have hZ' : Integrable (fun _ : Ω => Z) μ := integrable_const Z
  have hl := ((hZ'.add (hr'.const_mul (1/4))).add hH).add hc
  have hu := (hF.add (hb'.const_mul 2)).add hE
  have h : (∫ t, Z + 1/4*r t^2 + H t + correction (X t) (Y t) (J t) ∂μ) ≤
      ∫ t, F t + 2*b t^2 + E t ∂μ := by
    refine integral_mono_ae hl hu ?_
    filter_upwards [hj,hr,hZ,hb] with t h1 h2 h3 h4
    exact local_bound _ _ _ h1 _ _ _ _ _ _ _ h2 h3 h4
  erw [integral_add ((hZ'.add (hr'.const_mul (1/4))).add hH) hc, hI,
      integral_add (hZ'.add (hr'.const_mul (1/4))) hH,
      integral_add hZ' (hr'.const_mul (1/4)),integral_const_mul,
      integral_add (hF.add (hb'.const_mul 2)) hE,integral_add hF (hb'.const_mul 2),
      integral_const_mul,integral_const] at h
  simp only [probReal_univ,one_smul] at h
  linarith

#print axioms pressure_bound
end Pressure.Cost
