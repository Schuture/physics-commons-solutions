import QuantumSun
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Complex.BorelCaratheodory
import Mathlib.Analysis.Complex.AbsMax
import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
import Mathlib.LinearAlgebra.Matrix.Charpoly.Basic
import Mathlib.Tactic
import Mathlib.MeasureTheory.Integral.Marginal
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Sinc
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.MeasureTheory.Integral.Pi
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Probability.Independence.Integration
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.LinearAlgebra.Lagrange
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Normed.Algebra.Exponential
import Mathlib.Analysis.SpecialFunctions.Exponential
import Mathlib.Data.Nat.Choose.Bounds
import Mathlib.Analysis.SpecialFunctions.Complex.LogBounds
import Mathlib.Probability.Distributions.Gaussian.Real
import Mathlib.Topology.UniformSpace.HeineCantor

/-! ### Part Prob -/
section
open MeasureTheory
namespace QS
open QuantumSun

instance uniform_prob : IsProbabilityMeasure uniform := ⟨by simp [uniform]; norm_num⟩

/-- The law of `K` independent uniform variables. -/
noncomputable abbrev piU (K : ℕ) : Measure (Fin K → ℝ) := Measure.pi fun _ => uniform

lemma lintegral_pi_le_single {K : ℕ} (s : Fin K) {F : (Fin K → ℝ) → ENNReal} (hF : Measurable F)
    {C : ENNReal} (h : ∀ x, ∫⁻ a, F (Function.update x s a) ∂uniform ≤ C) :
    ∫⁻ x, F x ∂piU K ≤ C := by
  have h1 : ∫⁻ x, F x ∂piU K ≤ ∫⁻ _, C ∂piU K := by
    refine lintegral_le_of_lmarginal_le {s} hF measurable_const fun x => ?_
    rw [lmarginal_singleton, lmarginal_singleton]
    simpa using h x
  simpa using h1

lemma lintegral_pi_le_pair {K : ℕ} {s t : Fin K} (hst : s ≠ t) {F : (Fin K → ℝ) → ENNReal}
    (hF : Measurable F) {C : ENNReal}
    (h : ∀ x, ∫⁻ a, ∫⁻ b, F (Function.update (Function.update x s a) t b) ∂uniform ∂uniform ≤ C) :
    ∫⁻ x, F x ∂piU K ≤ C := by
  have h1 : ∫⁻ x, F x ∂piU K ≤ ∫⁻ _, C ∂piU K := by
    refine lintegral_le_of_lmarginal_le {s, t} hF measurable_const fun x => ?_
    rw [lmarginal_insert _ hF (by simpa using hst), lmarginal_insert _ measurable_const (by simpa using hst)]
    simp only [lmarginal_singleton]
    simpa using h x
  simpa using h1

/-- The truncated kernel `1 / max |y| η`. -/
noncomputable def gk (η y : ℝ) : ENNReal := ENNReal.ofReal (1 / max |y| η)

lemma measurable_gk (η : ℝ) : Measurable (gk η) := by unfold gk; fun_prop

lemma lintegral_inv_piece {η : ℝ} (h0 : 0 < η) (h1 : η ≤ 1) :
    ∫⁻ y, (Set.Ioc η 1).indicator (fun y : ℝ => ENNReal.ofReal y⁻¹) y = ENNReal.ofReal (Real.log (1 / η)) := by
  have hint : IntegrableOn (fun y : ℝ => y⁻¹) (Set.Ioc η 1) :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le h1).1
      (intervalIntegral.intervalIntegrable_inv (fun x hx => by
        rw [Set.uIcc_of_le h1] at hx; exact (h0.trans_le hx.1).ne') continuousOn_id)
  rw [lintegral_indicator measurableSet_Ioc, ← ofReal_integral_eq_lintegral_ofReal hint
    ((ae_restrict_iff' measurableSet_Ioc).2 (Filter.Eventually.of_forall fun y hy =>
      inv_nonneg.2 (h0.trans hy.1).le)), ← intervalIntegral.integral_of_le h1,
    integral_inv_of_pos h0 one_pos]

lemma gk_le {η : ℝ} (h0 : 0 < η) (y : ℝ) : gk η y ≤ 1 +
    ((Set.Icc (-η) η).indicator (fun _ => ENNReal.ofReal (1 / η)) y +
      ((Set.Ioc η 1).indicator (fun y : ℝ => ENNReal.ofReal y⁻¹) y +
        (Set.Ioc η 1).indicator (fun y : ℝ => ENNReal.ofReal y⁻¹) (-y))) := by
  unfold gk
  by_cases h1 : |y| ≤ η
  · rw [max_eq_right h1, Set.indicator_of_mem (show y ∈ Set.Icc (-η) η from abs_le.1 h1)]
    exact le_add_left (le_add_right le_rfl)
  have h1' := not_le.1 h1
  rw [max_eq_left h1'.le]
  by_cases h2 : 1 < |y|
  · refine le_add_right ?_
    rw [← ENNReal.ofReal_one]
    exact ENNReal.ofReal_le_ofReal ((div_le_one (by linarith)).2 h2.le)
  have h2' := not_lt.1 h2
  refine le_add_left (le_add_left ?_)
  rcases le_total 0 y with hy | hy
  · rw [abs_of_nonneg hy] at *
    rw [Set.indicator_of_mem (show y ∈ Set.Ioc η 1 from ⟨h1', h2'⟩), one_div]
    exact le_add_right le_rfl
  · rw [abs_of_nonpos hy] at *
    rw [Set.indicator_of_mem (show -y ∈ Set.Ioc η 1 from ⟨h1', h2'⟩), one_div]
    exact le_add_left le_rfl

/-- The constant in the logarithmic bounds. -/
noncomputable def Lc (η : ℝ) : ℝ := 3 + 2 * Real.log (1 / η)

lemma Lc_pos {η : ℝ} (h0 : 0 < η) (h1 : η ≤ 1) : 3 ≤ Lc η := by
  have : 0 ≤ Real.log (1 / η) := Real.log_nonneg (by rw [le_div_iff₀ h0]; linarith)
  unfold Lc; linarith

lemma lintegral_comp_affine {f : ℝ → ENNReal} (hf : Measurable f) {c : ℝ} (hc : c ≠ 0) (x : ℝ) :
    ∫⁻ t, f (x + c * t) = ENNReal.ofReal |c⁻¹| * ∫⁻ y, f y := by
  have h1 : ∫⁻ t, f (x + c * t) = ∫⁻ u, f (x + u) ∂(Measure.map (c * ·) volume) :=
    (lintegral_map (hf.comp (measurable_const_add x)) (measurable_const_mul c)).symm
  rw [h1, Real.map_volume_mul_left hc, lintegral_smul_measure, lintegral_add_left_eq_self, smul_eq_mul]

theorem lintegral_gk_le {η : ℝ} (h0 : 0 < η) (h1 : η ≤ 1) {c : ℝ} (hc : 1 ≤ |c|) (x : ℝ) :
    ∫⁻ t, gk η (x + c * t) ∂uniform ≤ ENNReal.ofReal (Lc η) := by
  have hc0 : c ≠ 0 := by rintro rfl; norm_num at hc
  have hl : 0 ≤ Real.log (1 / η) := Real.log_nonneg (by rw [le_div_iff₀ h0]; linarith)
  set B : ℝ → ENNReal := (Set.Ioc η 1).indicator fun y : ℝ => ENNReal.ofReal y⁻¹ with hB
  have hBm : Measurable B := (by fun_prop : Measurable fun y : ℝ => ENNReal.ofReal y⁻¹).indicator measurableSet_Ioc
  set A : ℝ → ENNReal := (Set.Icc (-η) η).indicator fun _ => ENNReal.ofReal (1 / η) with hA
  have hAm : Measurable A := measurable_const.indicator measurableSet_Icc
  set k : ℝ → ENNReal := fun y => A y + (B y + B (-y)) with hk
  have hkm : Measurable k := hAm.add (hBm.add (hBm.comp measurable_neg))
  have hkint : ∫⁻ y, k y = ENNReal.ofReal (2 + 2 * Real.log (1 / η)) := by
    rw [hk, lintegral_add_left hAm, lintegral_add_left hBm]
    have e1 : ∫⁻ y, B (-y) = ∫⁻ y, B y := (Measure.measurePreserving_neg volume).lintegral_comp hBm
    rw [e1, hB, lintegral_inv_piece h0 h1, hA, lintegral_indicator measurableSet_Icc, lintegral_const,
      Measure.restrict_apply_univ, Real.volume_Icc, ← ENNReal.ofReal_mul (by positivity),
      ← ENNReal.ofReal_add hl hl,
      ← ENNReal.ofReal_add (mul_nonneg (by positivity) (by linarith)) (by linarith)]
    congr 1; field_simp; ring
  calc ∫⁻ t, gk η (x + c * t) ∂uniform ≤ ∫⁻ t, (1 + k (x + c * t)) ∂uniform :=
        lintegral_mono fun t => gk_le h0 _
    _ = 1 + ∫⁻ t, k (x + c * t) ∂uniform := by rw [lintegral_add_left measurable_const]; simp
    _ ≤ 1 + ∫⁻ t, k (x + c * t) := by gcongr; exact Measure.restrict_le_self
    _ ≤ 1 + 1 * ∫⁻ y, k y := by
        rw [lintegral_comp_affine hkm hc0]
        gcongr
        rw [← ENNReal.ofReal_one]
        refine ENNReal.ofReal_le_ofReal ?_
        rw [abs_inv]; exact inv_le_one_of_one_le₀ hc
    _ = ENNReal.ofReal (Lc η) := by
        rw [one_mul, hkint, ← ENNReal.ofReal_one, ← ENNReal.ofReal_add zero_le_one (by linarith)]
        congr 1; unfold Lc; ring

lemma lintegral_uniform_neg {f : ℝ → ENNReal} (hf : Measurable f) :
    ∫⁻ t, f (-t) ∂uniform = ∫⁻ t, f t ∂uniform := by
  unfold uniform
  rw [← lintegral_indicator measurableSet_Icc, ← lintegral_indicator measurableSet_Icc,
    ← (Measure.measurePreserving_neg (volume : Measure ℝ)).lintegral_comp (hf.indicator measurableSet_Icc)]
  refine lintegral_congr fun t => ?_
  have : t ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2) ↔ -t ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2) := by
    simp only [Set.mem_Icc]; constructor <;> rintro ⟨a, b⟩ <;> constructor <;> linarith
  by_cases h : t ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2)
  · rw [Set.indicator_of_mem h, Set.indicator_of_mem (this.1 h)]
  · rw [Set.indicator_of_notMem h, Set.indicator_of_notMem fun h' => h (this.2 h')]
end QS
end

/-! ### Part Sinc -/
section
open MeasureTheory intervalIntegral
namespace QS
open QuantumSun

/-- The basic decay function. -/
noncomputable def mt (t : ℝ) : ℝ := min (t ^ 2) 4

lemma mt_nonneg (t : ℝ) : 0 ≤ mt t := le_min (sq_nonneg t) (by norm_num)

lemma sinc_two_mul (x : ℝ) : Real.sinc (2 * x) = Real.sinc x * Real.cos x := by
  by_cases hx : x = 0
  · simp [hx]
  rw [Real.sinc_of_ne_zero hx, Real.sinc_of_ne_zero (by simpa using hx), Real.sin_two_mul]
  field_simp

lemma abs_sinc_le_inv {t : ℝ} (ht : t ≠ 0) : |Real.sinc t| ≤ 1 / |t| := by
  rw [Real.sinc_of_ne_zero ht, abs_div]
  exact div_le_div_of_nonneg_right (Real.abs_sin_le_one t) (abs_nonneg t)

/-- Quadratic decay of `sinc`. -/
lemma abs_sinc_le (t : ℝ) : |Real.sinc t| ≤ 1 - mt t / 10 := by
  by_cases h : |t| ≤ 2
  · have hx : |t / 2| ≤ 1 := by rw [abs_div, abs_two]; linarith
    have e : t = 2 * (t / 2) := by ring
    have hc := Real.cos_bound hx
    have hc0 : 0 ≤ Real.cos (t / 2) := Real.cos_nonneg_of_neg_pi_div_two_le_of_le
      (by have := (abs_le.1 hx).1; have := Real.two_le_pi; linarith)
      (by have := (abs_le.1 hx).2; have := Real.two_le_pi; linarith)
    have hc1 : Real.cos (t / 2) ≤ 1 - mt t / 10 := by
      have h1 := (abs_le.1 hc).2
      have h2 : |t / 2| ^ 4 ≤ (t / 2) ^ 2 := by
        have h3 : |t / 2| ^ 2 ≤ 1 := pow_le_one₀ (abs_nonneg _) hx
        have h4 : |t / 2| ^ 4 = |t / 2| ^ 2 * |t / 2| ^ 2 := by ring
        rw [h4, ← sq_abs (t / 2)]
        exact mul_le_of_le_one_left (by positivity) h3
      have h5 : mt t ≤ t ^ 2 := min_le_left _ _
      nlinarith [sq_nonneg t]
    rw [e, sinc_two_mul, abs_mul, abs_of_nonneg hc0]
    refine (mul_le_of_le_one_left hc0 ?_).trans (by rw [← e]; exact hc1)
    exact abs_le.2 ⟨Real.neg_one_le_sinc _, Real.sinc_le_one _⟩
  · have h' := not_le.1 h
    have ht : t ≠ 0 := by rintro rfl; norm_num at h'
    have h1 : 1 / |t| ≤ 1 / 2 := one_div_le_one_div_of_le (by norm_num) h'.le
    have h2 : mt t ≤ 4 := min_le_right _ _
    have := abs_sinc_le_inv ht
    linarith

lemma sinc_le (t : ℝ) : Real.sinc t ≤ 1 - mt t / 10 := (le_abs_self _).trans (abs_sinc_le t)

lemma integral_uniform (f : ℝ → ℝ) : ∫ x, f x ∂uniform = ∫ x in (-(1 / 2) : ℝ)..(1 / 2), f x := by
  unfold uniform
  rw [integral_of_le (by norm_num), integral_Icc_eq_integral_Ioc]

lemma integral_cos_uniform (t : ℝ) : ∫ x, Real.cos (t * x) ∂uniform = Real.sinc (t / 2) := by
  rw [integral_uniform]
  by_cases ht : t = 0
  · subst ht; simp; norm_num
  rw [intervalIntegral.integral_comp_mul_left (fun x => Real.cos x) ht, integral_cos,
    Real.sinc_of_ne_zero (by simpa using ht)]
  have : t * (-(1 / 2)) = -(t / 2) := by ring
  rw [this, Real.sin_neg, smul_eq_mul]
  have : t * (1 / 2) = t / 2 := by ring
  rw [this]; field_simp; ring

lemma integrable_uniform_of_continuous {f : ℝ → ℝ} (hf : Continuous f) : Integrable f uniform := by
  unfold uniform
  exact hf.continuousOn.integrableOn_Icc

lemma integral_cos_sq_uniform (t : ℝ) : ∫ x, Real.cos (t * x) ^ 2 ∂uniform = (1 + Real.sinc t) / 2 := by
  have h1 : ∀ x : ℝ, Real.cos (t * x) ^ 2 = 1 / 2 + (1 / 2) * Real.cos ((2 * t) * x) := fun x => by
    rw [Real.cos_sq, show 2 * (t * x) = 2 * t * x by ring]; ring
  simp only [h1]
  rw [integral_add (integrable_const _) ((integrable_uniform_of_continuous (by fun_prop)).const_mul _),
    MeasureTheory.integral_const_mul, integral_cos_uniform]
  simp only [MeasureTheory.integral_const, probReal_univ, one_smul]
  rw [show 2 * t / 2 = t by ring]; ring

lemma integral_abs_cos_uniform (t : ℝ) : ∫ x, |Real.cos (t * x)| ∂uniform ≤ Real.exp (-(mt t / 40)) := by
  have h1 : ∫ x, |Real.cos (t * x)| ∂uniform ≤ ∫ x, (1 / 2 + (1 / 2) * Real.cos (t * x) ^ 2) ∂uniform := by
    refine integral_mono (integrable_uniform_of_continuous (by fun_prop))
      (integrable_uniform_of_continuous (by fun_prop)) fun x => ?_
    show |Real.cos (t * x)| ≤ 1 / 2 + 1 / 2 * Real.cos (t * x) ^ 2
    nlinarith [sq_nonneg (|Real.cos (t * x)| - 1), sq_abs (Real.cos (t * x))]
  rw [integral_add (integrable_const _) ((integrable_uniform_of_continuous (by fun_prop)).const_mul _),
    MeasureTheory.integral_const_mul, integral_cos_sq_uniform] at h1
  simp only [MeasureTheory.integral_const, probReal_univ, one_smul] at h1
  have h2 := sinc_le t
  have h3 := Real.add_one_le_exp (-(mt t / 40))
  linarith
end QS
end

/-! ### Part Fourier -/
section
open MeasureTheory Complex
namespace QS
open QuantumSun

/-- Fourier representation of a centred Gaussian. -/
lemma gauss_fourier {δ : ℝ} (hδ : 0 < δ) (x : ℝ) :
    ∫ t : ℝ, cexp (I * x * t) * cexp (-((δ ^ 2 / 2 : ℝ) : ℂ) * t ^ 2) =
      ((Real.sqrt (2 * Real.pi) / δ * Real.exp (-x ^ 2 / (2 * δ ^ 2)) : ℝ) : ℂ) := by
  have hb : 0 < (((δ ^ 2 / 2 : ℝ) : ℂ)).re := by rw [Complex.ofReal_re]; positivity
  rw [fourierIntegral_gaussian hb (x : ℂ)]
  have h1 : ((Real.pi : ℂ) / ((δ ^ 2 / 2 : ℝ) : ℂ)) ^ (1 / 2 : ℂ) = ((Real.sqrt (2 * Real.pi) / δ : ℝ) : ℂ) := by
    have h2 : Real.sqrt (2 * Real.pi) / δ = (Real.pi / (δ ^ 2 / 2)) ^ (1 / 2 : ℝ) := by
      rw [← Real.sqrt_eq_rpow, show Real.pi / (δ ^ 2 / 2) = 2 * Real.pi / δ ^ 2 by field_simp,
        Real.sqrt_div (by positivity), Real.sqrt_sq hδ.le]
    rw [h2, Complex.ofReal_cpow (by positivity)]
    push_cast; rfl
  rw [h1, Complex.ofReal_mul]
  congr 1
  rw [Complex.ofReal_exp]
  congr 1
  push_cast
  field_simp
  ring

lemma integral_sin_uniform (t : ℝ) : ∫ x, Real.sin (t * x) ∂uniform = 0 := by
  rw [integral_uniform]
  have h := intervalIntegral.integral_comp_neg (a := -(1 / 2 : ℝ)) (b := 1 / 2) fun x => Real.sin (t * x)
  simp only [neg_neg, mul_neg, Real.sin_neg, intervalIntegral.integral_neg] at h
  linarith

lemma integral_cexp_uniform (t : ℝ) : ∫ x : ℝ, cexp (I * (t * x : ℝ)) ∂uniform = (Real.sinc (t / 2) : ℂ) := by
  have h1 : ∀ x : ℝ, cexp (I * (t * x : ℝ)) = (Real.cos (t * x) : ℂ) + (Real.sin (t * x) : ℂ) * I := fun x => by
    rw [mul_comm, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
  simp only [h1]
  have c1 : Integrable (fun x : ℝ => Real.cos (t * x)) uniform := integrable_uniform_of_continuous (by fun_prop)
  have c2 : Integrable (fun x : ℝ => Real.sin (t * x)) uniform := integrable_uniform_of_continuous (by fun_prop)
  have i1 : Integrable (fun x : ℝ => (Real.cos (t * x) : ℂ)) uniform := c1.ofReal
  have i2 : Integrable (fun x : ℝ => (Real.sin (t * x) : ℂ) * I) uniform := c2.ofReal.mul_const _
  have e1 : ∫ x : ℝ, (Real.cos (t * x) : ℂ) ∂uniform = ((∫ x : ℝ, Real.cos (t * x) ∂uniform : ℝ) : ℂ) := integral_ofReal
  have e2 : ∫ x : ℝ, (Real.sin (t * x) : ℂ) ∂uniform = ((∫ x : ℝ, Real.sin (t * x) ∂uniform : ℝ) : ℂ) := integral_ofReal
  rw [integral_add i1 i2, integral_mul_const, e1, e2, integral_cos_uniform, integral_sin_uniform]
  simp

variable {A : Type*} [Fintype A] [DecidableEq A]

noncomputable abbrev piA (A : Type*) [Fintype A] : Measure (A → ℝ) := Measure.pi fun _ : A => uniform

/-- Characteristic function of a signed sum of uniform variables. -/
lemma charfun_sum (U : Finset A) (c : A → ℝ) (t : ℝ) :
    ∫ y : A → ℝ, cexp (I * (t * ∑ s ∈ U, c s * y s : ℝ)) ∂piA A = ∏ s ∈ U, (Real.sinc (t * c s / 2) : ℂ) := by
  have h1 : ∀ y : A → ℝ, cexp (I * (t * ∑ s ∈ U, c s * y s : ℝ)) =
      ∏ s, (if s ∈ U then cexp (I * ((t * c s) * y s : ℝ)) else 1) := fun y => by
    rw [Finset.prod_ite_mem, Finset.univ_inter, ← Complex.exp_sum]
    congr 1
    rw [Finset.mul_sum]; push_cast; rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun s _ => by ring
  simp only [h1]
  rw [integral_fintype_prod_eq_prod (fun s (y : ℝ) => if s ∈ U then cexp (I * ((t * c s) * y : ℝ)) else 1)]
  have h2 : ∏ s ∈ U, (Real.sinc (t * c s / 2) : ℂ) = ∏ s, if s ∈ U then (Real.sinc (t * c s / 2) : ℂ) else 1 := by
    rw [Finset.prod_ite_mem, Finset.univ_inter]
  rw [h2]
  refine Finset.prod_congr rfl fun s _ => ?_
  by_cases h : s ∈ U
  · simp only [h, ite_true]; exact integral_cexp_uniform (t * c s)
  · simp [h]

lemma norm_charfun_le (U : Finset A) {c : A → ℝ} (hc : ∀ s ∈ U, |c s| = 1) (t : ℝ) :
    ‖∏ s ∈ U, (Real.sinc (t * c s / 2) : ℂ)‖ ≤ Real.exp (-(U.card * (mt (t / 2) / 10))) := by
  rw [norm_prod]
  calc _ ≤ ∏ _s ∈ U, Real.exp (-(mt (t / 2) / 10)) := by
        refine Finset.prod_le_prod₀ (fun s _ => norm_nonneg _) fun s hs => ?_
        rw [Complex.norm_real, Real.norm_eq_abs]
        have h1 : mt (t * c s / 2) = mt (t / 2) := by
          unfold mt
          have : (t * c s / 2) ^ 2 = (t / 2) ^ 2 * (|c s|) ^ 2 := by rw [sq_abs]; ring
          rw [this, hc s hs]; ring_nf
        have h2 := abs_sinc_le (t * c s / 2)
        rw [h1] at h2
        have h3 := Real.add_one_le_exp (-(mt (t / 2) / 10))
        linarith
    _ = _ := by rw [Finset.prod_const, ← Real.exp_nat_mul]; congr 1; ring

/-- The dominating function of the characteristic function. -/
lemma decay_split (M : ℝ) (t : ℝ) :
    Real.exp (-(M * (mt (t / 2) / 10))) ≤ Real.exp (-(M / 40) * t ^ 2) + Real.exp (-(2 * M / 5)) := by
  unfold mt
  rcases le_total ((t / 2) ^ 2) 4 with h | h
  · rw [min_eq_left h]
    refine le_add_of_le_of_nonneg (le_of_eq ?_) (Real.exp_pos _).le
    congr 1; ring
  · rw [min_eq_right h]
    refine le_add_of_nonneg_of_le (Real.exp_pos _).le (le_of_eq ?_)
    congr 1; ring
end QS
end

/-! ### Part Anti -/
section
open MeasureTheory Complex
namespace QS
open QuantumSun
variable {A : Type*} [Fintype A] [DecidableEq A]

/-- The constant in the anticoncentration bound at unit scale. -/
noncomputable def Cu : ℝ := Real.exp 2 * (Real.sqrt (40 * Real.pi) + 3 * Real.sqrt (2 * Real.pi))

lemma Cu_pos : 0 < Cu := by unfold Cu; positivity

lemma continuous_linsum (U : Finset A) (c : A → ℝ) : Continuous fun y : A → ℝ => ∑ s ∈ U, c s * y s := by fun_prop

lemma integrable_gauss_sq {b : ℝ} (hb : 0 < b) : Integrable fun t : ℝ => Real.exp (-b * t ^ 2) := integrable_exp_neg_mul_sq hb

/-- Mean of a Gaussian of a signed sum. -/
lemma gauss_mean_le (U : Finset A) (hU : U.Nonempty) {c : A → ℝ} (hc : ∀ s ∈ U, |c s| = 1) (x : ℝ) :
    ∫ y : A → ℝ, Real.exp (-(x + ∑ s ∈ U, c s * y s) ^ 2 / 2) ∂piA A ≤
      (Real.sqrt (40 * Real.pi) + 3 * Real.sqrt (2 * Real.pi)) / Real.sqrt U.card := by
  set M : ℝ := (U.card : ℝ) with hM
  have hM1 : 1 ≤ M := by rw [hM]; exact_mod_cast hU.card_pos
  have hM0 : 0 < M := by linarith
  set T : (A → ℝ) → ℝ := fun y => ∑ s ∈ U, c s * y s with hT
  have hTc : Continuous T := continuous_linsum U c
  have hs2 : 0 < Real.sqrt (2 * Real.pi) := Real.sqrt_pos.2 (by positivity)
  have hs21 : 1 ≤ Real.sqrt (2 * Real.pi) := Real.one_le_sqrt.2 (by linarith [Real.two_le_pi])
  -- Fourier representation
  have hrep : ∀ y, ((Real.sqrt (2 * Real.pi) * Real.exp (-(x + T y) ^ 2 / 2) : ℝ) : ℂ) =
      ∫ t : ℝ, cexp (I * ((x + T y : ℝ) : ℂ) * t) * cexp (-((1 ^ 2 / 2 : ℝ) : ℂ) * t ^ 2) := fun y => by
    rw [gauss_fourier one_pos (x + T y)]; norm_num
  have hF : Integrable (Function.uncurry fun (y : A → ℝ) (t : ℝ) =>
      cexp (I * ((x + T y : ℝ) : ℂ) * t) * cexp (-((1 ^ 2 / 2 : ℝ) : ℂ) * t ^ 2)) ((piA A).prod volume) := by
    have h1 : Integrable (fun p : (A → ℝ) × ℝ => Real.exp (-(1 / 2) * p.2 ^ 2)) ((piA A).prod volume) :=
      (integrable_gauss_sq (by norm_num : (0:ℝ) < 1 / 2)).comp_snd (piA A)
    refine h1.mono' (Continuous.aestronglyMeasurable (by fun_prop)) (Filter.Eventually.of_forall fun p => ?_)
    rw [Function.uncurry, norm_mul]
    have e1 : ‖cexp (I * ((x + T p.1 : ℝ) : ℂ) * p.2)‖ = 1 := by
      rw [show I * ((x + T p.1 : ℝ) : ℂ) * p.2 = (((x + T p.1) * p.2 : ℝ) : ℂ) * I by push_cast; ring]
      exact Complex.norm_exp_ofReal_mul_I _
    have e2 : ‖cexp (-((1 ^ 2 / 2 : ℝ) : ℂ) * p.2 ^ 2)‖ = Real.exp (-(1 / 2) * p.2 ^ 2) := by
      rw [show -((1 ^ 2 / 2 : ℝ) : ℂ) * p.2 ^ 2 = ((-(1 / 2) * p.2 ^ 2 : ℝ) : ℂ) by push_cast; ring, Complex.norm_exp_ofReal]
    rw [e1, e2, one_mul]
  have hswap : ((∫ y, Real.sqrt (2 * Real.pi) * Real.exp (-(x + T y) ^ 2 / 2) ∂piA A : ℝ) : ℂ) =
      ∫ t : ℝ, cexp (I * (x * t : ℝ)) * cexp (-((1 ^ 2 / 2 : ℝ) : ℂ) * t ^ 2) * ∏ s ∈ U, (Real.sinc (t * c s / 2) : ℂ) := by
    have e0 : ((∫ y, Real.sqrt (2 * Real.pi) * Real.exp (-(x + T y) ^ 2 / 2) ∂piA A : ℝ) : ℂ) =
        ∫ y, ((Real.sqrt (2 * Real.pi) * Real.exp (-(x + T y) ^ 2 / 2) : ℝ) : ℂ) ∂piA A := integral_ofReal.symm
    rw [e0]
    simp only [hrep]
    rw [integral_integral_swap hF]
    refine integral_congr_ae (Filter.Eventually.of_forall fun t => ?_)
    simp only
    rw [← charfun_sum U c t, ← integral_const_mul]
    refine integral_congr_ae (Filter.Eventually.of_forall fun y => ?_)
    simp only
    have hE : cexp (I * ((x + T y : ℝ) : ℂ) * t) = cexp (I * (x * t : ℝ)) * cexp (I * (t * ∑ s ∈ U, c s * y s : ℝ)) := by
      rw [← Complex.exp_add]; congr 1; simp only [hT]; push_cast; ring
    rw [hE]; ring
  have hbound : ∫ y, Real.sqrt (2 * Real.pi) * Real.exp (-(x + T y) ^ 2 / 2) ∂piA A ≤
      ∫ t : ℝ, (Real.exp (-(M / 40) * t ^ 2) + Real.exp (-(2 * M / 5)) * Real.exp (-(1 / 2) * t ^ 2)) := by
    have i1 : Integrable fun t : ℝ => Real.exp (-(M / 40) * t ^ 2) + Real.exp (-(2 * M / 5)) * Real.exp (-(1 / 2) * t ^ 2) :=
      (integrable_gauss_sq (by positivity)).add ((integrable_gauss_sq (by norm_num)).const_mul _)
    have h0 : 0 ≤ ∫ y, Real.sqrt (2 * Real.pi) * Real.exp (-(x + T y) ^ 2 / 2) ∂piA A :=
      integral_nonneg fun y => by positivity
    rw [← abs_of_nonneg h0, ← Real.norm_eq_abs, ← Complex.norm_real, hswap]
    refine norm_integral_le_of_norm_le i1 (Filter.Eventually.of_forall fun t => ?_)
    rw [norm_mul, norm_mul]
    have e1 : ‖cexp (I * (x * t : ℝ))‖ = 1 := by rw [mul_comm]; exact Complex.norm_exp_ofReal_mul_I _
    have e2 : ‖cexp (-((1 ^ 2 / 2 : ℝ) : ℂ) * t ^ 2)‖ = Real.exp (-(1 / 2) * t ^ 2) := by
      rw [show -((1 ^ 2 / 2 : ℝ) : ℂ) * t ^ 2 = ((-(1 / 2) * t ^ 2 : ℝ) : ℂ) by push_cast; ring, Complex.norm_exp_ofReal]
    rw [e1, e2, one_mul]
    have h2 := (norm_charfun_le U hc t).trans (decay_split M t)
    have h3 : Real.exp (-(1 / 2) * t ^ 2) ≤ 1 := Real.exp_le_one_iff.2 (by nlinarith [sq_nonneg t])
    calc _ ≤ Real.exp (-(1 / 2) * t ^ 2) * (Real.exp (-(M / 40) * t ^ 2) + Real.exp (-(2 * M / 5))) := by gcongr
      _ = Real.exp (-(1 / 2) * t ^ 2) * Real.exp (-(M / 40) * t ^ 2) +
          Real.exp (-(2 * M / 5)) * Real.exp (-(1 / 2) * t ^ 2) := by ring
      _ ≤ _ := by gcongr; exact mul_le_of_le_one_left (Real.exp_pos _).le h3
  have hval : ∫ t : ℝ, (Real.exp (-(M / 40) * t ^ 2) + Real.exp (-(2 * M / 5)) * Real.exp (-(1 / 2) * t ^ 2)) =
      Real.sqrt (40 * Real.pi) / Real.sqrt M + Real.exp (-(2 * M / 5)) * Real.sqrt (2 * Real.pi) := by
    rw [integral_add (integrable_gauss_sq (by positivity)) ((integrable_gauss_sq (by norm_num)).const_mul _),
      integral_const_mul, integral_gaussian, integral_gaussian, ← Real.sqrt_div (by positivity),
      show Real.pi / (M / 40) = 40 * Real.pi / M by field_simp, show Real.pi / (1 / 2) = 2 * Real.pi by ring]
  rw [integral_const_mul] at hbound
  have hsM : 0 < Real.sqrt M := Real.sqrt_pos.2 hM0
  have hexp : Real.exp (-(2 * M / 5)) ≤ 3 / Real.sqrt M := by
    rw [Real.exp_neg, inv_le_comm₀ (Real.exp_pos _) (by positivity), inv_div]
    have h4 := Real.add_one_le_exp (2 * M / 5)
    have h5 : Real.sqrt M ≤ M := Real.sqrt_le_self_iff.2 (Or.inr hM1)
    linarith
  have hfin : ∫ y, Real.exp (-(x + T y) ^ 2 / 2) ∂piA A ≤
      Real.sqrt (2 * Real.pi) * ∫ y, Real.exp (-(x + T y) ^ 2 / 2) ∂piA A :=
    le_mul_of_one_le_left (integral_nonneg fun y => (Real.exp_pos _).le) hs21
  refine hfin.trans (hbound.trans ?_)
  rw [hval, add_div]
  have : Real.exp (-(2 * M / 5)) * Real.sqrt (2 * Real.pi) ≤ 3 / Real.sqrt M * Real.sqrt (2 * Real.pi) := by gcongr
  calc _ ≤ Real.sqrt (40 * Real.pi) / Real.sqrt M + 3 / Real.sqrt M * Real.sqrt (2 * Real.pi) := by gcongr
    _ = _ := by ring
end QS
end

/-! ### Part Prob2 -/
section
open MeasureTheory
namespace QS
open QuantumSun

lemma lintegral_gk_box {η : ℝ} (h0 : 0 < η) (h1 : η ≤ 1) (x : ℝ) :
    ∫⁻ u, (Set.Icc (-1:ℝ) 1).indicator (fun u => gk η (x + u)) u ≤ 2 * ENNReal.ofReal (Lc η) := by
  have hm : Measurable ((Set.Icc (-1:ℝ) 1).indicator fun u => gk η (x + u)) :=
    ((measurable_gk η).comp (measurable_const_add x)).indicator measurableSet_Icc
  have h2 := lintegral_comp_affine hm (two_ne_zero) 0
  have h3 : ∫⁻ t : ℝ, (Set.Icc (-1:ℝ) 1).indicator (fun u => gk η (x + u)) (0 + 2 * t) =
      ∫⁻ t, gk η (x + 2 * t) ∂uniform := by
    unfold uniform
    rw [← lintegral_indicator measurableSet_Icc]
    refine lintegral_congr fun t => ?_
    by_cases h : t ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2)
    · have h' : 0 + 2 * t ∈ Set.Icc (-1:ℝ) 1 := ⟨by linarith [h.1], by linarith [h.2]⟩
      rw [Set.indicator_of_mem h, Set.indicator_of_mem h', zero_add]
    · have h' : 0 + 2 * t ∉ Set.Icc (-1:ℝ) 1 := fun h' => h ⟨by linarith [h'.1], by linarith [h'.2]⟩
      rw [Set.indicator_of_notMem h, Set.indicator_of_notMem h']
  have h4 : ∫⁻ u, (Set.Icc (-1:ℝ) 1).indicator (fun u => gk η (x + u)) u =
      2 * ∫⁻ t, gk η (x + 2 * t) ∂uniform := by
    rw [← h3, h2, ← mul_assoc, abs_of_pos (by norm_num : (0:ℝ) < 2⁻¹), ← ENNReal.ofReal_ofNat 2,
      ← ENNReal.ofReal_mul (by norm_num)]
    norm_num
  rw [h4]
  exact mul_le_mul_right (lintegral_gk_le h0 h1 (by norm_num) x) _

theorem two_var {η : ℝ} (h0 : 0 < η) (h1 : η ≤ 1) {c d : ℝ} (hc : |c| = 1) (hd : |d| = 1) (x y : ℝ) :
    ∫⁻ a, ∫⁻ b, gk η (x + c * a + d * b) * gk η (y - c * a + d * b) ∂uniform ∂uniform ≤
      ENNReal.ofReal (2 * Lc η ^ 2) := by
  have hL := Lc_pos h0 h1
  have hd0 : d ≠ 0 := by rintro rfl; norm_num at hd
  let G : ℝ → ℝ → ENNReal := fun a u =>
    (Set.Icc (-1:ℝ) 1).indicator (fun u => gk η (x + u)) u * gk η ((y + u) + (-2 * c) * a)
  have hm1 : Measurable ((Set.Icc (-1:ℝ) 1).indicator fun u => gk η (x + u)) :=
    ((measurable_gk η).comp (measurable_const_add x)).indicator measurableSet_Icc
  have hGm : Measurable (Function.uncurry G) :=
    (hm1.comp measurable_snd).mul ((measurable_gk η).comp (by fun_prop))
  have step : ∀ a ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2),
      ∫⁻ b, gk η (x + c * a + d * b) * gk η (y - c * a + d * b) ∂uniform ≤ ∫⁻ u, G a u := fun a ha => by
    have hGa : Measurable (G a) := hGm.comp (measurable_const.prodMk measurable_id)
    have e1 := lintegral_comp_affine hGa hd0 (c * a)
    rw [abs_inv, hd, inv_one, ENNReal.ofReal_one, one_mul] at e1
    rw [← e1]
    unfold uniform
    rw [← lintegral_indicator measurableSet_Icc]
    refine lintegral_mono fun b => ?_
    by_cases hb : b ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2)
    · have hu : c * a + d * b ∈ Set.Icc (-1:ℝ) 1 := by
        have ha' : |c * a| ≤ 1 / 2 := by rw [abs_mul, hc, one_mul]; exact abs_le.2 ⟨by linarith [ha.1], ha.2⟩
        have hb' : |d * b| ≤ 1 / 2 := by rw [abs_mul, hd, one_mul]; exact abs_le.2 ⟨by linarith [hb.1], hb.2⟩
        have := abs_le.1 ha'; have := abs_le.1 hb'
        constructor <;> linarith
      rw [Set.indicator_of_mem hb]
      simp only [G]
      rw [Set.indicator_of_mem hu]
      refine le_of_eq ?_
      congr 2 <;> ring
    · rw [Set.indicator_of_notMem hb]; exact bot_le
  calc _ ≤ ∫⁻ a, (∫⁻ u, G a u) ∂uniform := by
        unfold uniform
        exact setLIntegral_mono' measurableSet_Icc fun a ha => step a ha
    _ = ∫⁻ u, (∫⁻ a, G a u ∂uniform) := lintegral_lintegral_swap hGm.aemeasurable
    _ ≤ ∫⁻ u, (Set.Icc (-1:ℝ) 1).indicator (fun u => gk η (x + u)) u * ENNReal.ofReal (Lc η) := by
        refine lintegral_mono fun u => ?_
        simp only [G]
        have hmg : Measurable fun a : ℝ => gk η (y + u + -2 * c * a) :=
          (measurable_gk η).comp (by fun_prop)
        rw [lintegral_const_mul _ hmg]
        exact mul_le_mul_right (lintegral_gk_le h0 h1 (by rw [abs_mul, hc]; norm_num) _) _
    _ ≤ 2 * ENNReal.ofReal (Lc η) * ENNReal.ofReal (Lc η) := by
        rw [lintegral_mul_const _ hm1]
        exact mul_le_mul_left (lintegral_gk_box h0 h1 x) _
    _ = _ := by
        rw [← ENNReal.ofReal_ofNat 2, ← ENNReal.ofReal_mul (by norm_num), ← ENNReal.ofReal_mul (by linarith)]
        congr 1; ring
end QS
end

/-! ### Part Inertia -/
section
open Matrix
namespace QS
variable {n : Type*} [Fintype n] [DecidableEq n]

lemma quad_eigen {H : Matrix n n ℂ} (hH : H.IsHermitian) (v : n → ℂ) :
    (star v ⬝ᵥ H *ᵥ v).re = ∑ t, hH.eigenvalues t *
      ‖((star (hH.eigenvectorUnitary : Matrix n n ℂ)) *ᵥ v) t‖ ^ 2 := by
  set U : Matrix n n ℂ := (hH.eigenvectorUnitary : Matrix n n ℂ) with hU
  have hsp : H = U * diagonal (fun t => (hH.eigenvalues t : ℂ)) * star U := by
    have h := hH.spectral_theorem
    rw [Unitary.conjStarAlgAut_apply] at h
    exact h
  have h1 : star v ⬝ᵥ H *ᵥ v =
      star (star U *ᵥ v) ⬝ᵥ (diagonal (fun t => (hH.eigenvalues t : ℂ)) *ᵥ (star U *ᵥ v)) := by
    conv_lhs => rw [hsp]
    rw [← mulVec_mulVec, ← mulVec_mulVec, dotProduct_mulVec, star_mulVec, star_eq_conjTranspose,
      conjTranspose_conjTranspose]
  rw [h1, dotProduct, Complex.re_sum]
  refine Finset.sum_congr rfl fun t _ => ?_
  rw [mulVec_diagonal, Pi.star_apply, Complex.sq_norm, Complex.normSq_apply]
  simp only [RCLike.star_def, Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.ofReal_re,
    Complex.ofReal_im, Complex.mul_im]
  ring

lemma card_add_card_le (U : Matrix n n ℂ) (P T : n → Prop) [DecidablePred P] [DecidablePred T]
    (h : ∀ v : n → ℂ, (∀ i, ¬P i → v i = 0) → (∀ t, ¬T t → (U *ᵥ v) t = 0) → v = 0) :
    Fintype.card {i // P i} + Fintype.card {t // T t} ≤ Fintype.card n := by
  let Ψ : (n → ℂ) →ₗ[ℂ] ({i // ¬P i} → ℂ) × ({t // ¬T t} → ℂ) :=
    (LinearMap.funLeft ℂ ℂ Subtype.val).prod
      ((LinearMap.funLeft ℂ ℂ Subtype.val).comp (Matrix.mulVecLin U))
  have hinj : Function.Injective Ψ := by
    rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    intro v hv
    refine h v (fun i hi => ?_) fun t ht => ?_
    · exact congrFun (congrArg Prod.fst hv) ⟨i, hi⟩
    · exact congrFun (congrArg Prod.snd hv) ⟨t, ht⟩
  have h1 := LinearMap.finrank_le_finrank_of_injective hinj
  rw [Module.finrank_prod, Module.finrank_fintype_fun_eq_card, Module.finrank_fintype_fun_eq_card,
    Module.finrank_fintype_fun_eq_card, Fintype.card_subtype_compl, Fintype.card_subtype_compl] at h1
  have h2 := Fintype.card_subtype_le P
  have h3 := Fintype.card_subtype_le T
  omega

lemma pert_lt (E : n → ℝ) (hE : ∀ i, E i ≠ 0) (M : Matrix n n ℂ)
    (hS : ∑ i, ∑ j, ‖M i j‖ ^ 2 / (|E i| * |E j|) < 1) (v : n → ℂ) (hv : v ≠ 0) :
    ‖star v ⬝ᵥ M *ᵥ v‖ < ∑ i, |E i| * ‖v i‖ ^ 2 := by
  have hEp : ∀ i, 0 < |E i| := fun i => abs_pos.2 (hE i)
  set Q := ∑ i, |E i| * ‖v i‖ ^ 2 with hQ
  have hQpos : 0 < Q := by
    obtain ⟨i, hi⟩ := Function.ne_iff.1 hv
    refine Finset.sum_pos' (fun i _ => by positivity) ⟨i, Finset.mem_univ i, ?_⟩
    have : 0 < ‖v i‖ := norm_pos_iff.2 hi
    have := hEp i
    positivity
  have h1 : ‖star v ⬝ᵥ M *ᵥ v‖ ≤ ∑ p : n × n, (‖M p.1 p.2‖ / Real.sqrt (|E p.1| * |E p.2|)) *
      (Real.sqrt (|E p.1| * |E p.2|) * (‖v p.1‖ * ‖v p.2‖)) := by
    rw [Fintype.sum_prod_type]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    rw [norm_mul, mulVec, dotProduct]
    refine (mul_le_mul_of_nonneg_left (norm_sum_le _ _) (norm_nonneg _)).trans ?_
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => le_of_eq ?_
    have hs : Real.sqrt (|E i| * |E j|) ≠ 0 := (Real.sqrt_pos.2 (mul_pos (hEp i) (hEp j))).ne'
    simp only [Pi.star_apply, norm_star, norm_mul]
    field_simp
  have h2 := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (n × n))
    (fun p => ‖M p.1 p.2‖ / Real.sqrt (|E p.1| * |E p.2|))
    (fun p => Real.sqrt (|E p.1| * |E p.2|) * (‖v p.1‖ * ‖v p.2‖))
  have h3 : ∑ p : n × n, (‖M p.1 p.2‖ / Real.sqrt (|E p.1| * |E p.2|)) ^ 2 =
      ∑ i, ∑ j, ‖M i j‖ ^ 2 / (|E i| * |E j|) := by
    rw [Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [div_pow, Real.sq_sqrt (mul_pos (hEp i) (hEp j)).le]
  have h4 : ∑ p : n × n, (Real.sqrt (|E p.1| * |E p.2|) * (‖v p.1‖ * ‖v p.2‖)) ^ 2 = Q ^ 2 := by
    rw [Fintype.sum_prod_type, sq Q, hQ, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [mul_pow, Real.sq_sqrt (mul_pos (hEp i) (hEp j)).le]; ring
  rw [h3, h4] at h2
  refine h1.trans_lt (lt_of_pow_lt_pow_left₀ 2 hQpos.le (h2.trans_lt ?_))
  have : 0 < Q ^ 2 := by positivity
  nlinarith

theorem card_neg_eigenvalues_eq (E : n → ℝ) (hE : ∀ i, E i ≠ 0) (M : Matrix n n ℂ)
    (hS : ∑ i, ∑ j, ‖M i j‖ ^ 2 / (|E i| * |E j|) < 1)
    (hH : (diagonal (fun i => (E i : ℂ)) + M).IsHermitian) :
    Fintype.card {t // hH.eigenvalues t < 0} = Fintype.card {i // E i < 0} := by
  set U : Matrix n n ℂ := star (hH.eigenvectorUnitary : Matrix n n ℂ) with hU
  have hform : ∀ v : n → ℂ, (∑ i, E i * ‖v i‖ ^ 2) + (star v ⬝ᵥ M *ᵥ v).re =
      ∑ t, hH.eigenvalues t * ‖(U *ᵥ v) t‖ ^ 2 := fun v => by
    rw [← quad_eigen hH v, add_mulVec, dotProduct_add, Complex.add_re]
    congr 1
    rw [dotProduct, Complex.re_sum]
    refine Finset.sum_congr rfl fun t _ => ?_
    rw [mulVec_diagonal, Pi.star_apply, Complex.sq_norm, Complex.normSq_apply]
    simp only [RCLike.star_def, Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.ofReal_re,
      Complex.ofReal_im, Complex.mul_im]
    ring
  have hneg := card_add_card_le U (fun i => E i < 0) (fun t => ¬hH.eigenvalues t < 0) fun v h1 h2 => by
    by_contra hv
    have hp := pert_lt E hE M hS v hv
    have ha := (abs_le.1 (Complex.abs_re_le_norm (star v ⬝ᵥ M *ᵥ v))).2
    have hs : ∑ i, E i * ‖v i‖ ^ 2 = -∑ i, |E i| * ‖v i‖ ^ 2 := by
      rw [← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      by_cases hi : E i < 0
      · rw [abs_of_neg hi]; ring
      · simp [h1 i hi]
    have hn : 0 ≤ ∑ t, hH.eigenvalues t * ‖(U *ᵥ v) t‖ ^ 2 := Finset.sum_nonneg fun t _ => by
      by_cases ht : hH.eigenvalues t < 0
      · simp [h2 t (not_not.2 ht)]
      · exact mul_nonneg (not_lt.1 ht) (by positivity)
    have := hform v
    linarith
  have hpos := card_add_card_le U (fun i => ¬E i < 0) (fun t => hH.eigenvalues t < 0) fun v h1 h2 => by
    by_contra hv
    have hp := pert_lt E hE M hS v hv
    have ha := (abs_le.1 (Complex.abs_re_le_norm (star v ⬝ᵥ M *ᵥ v))).1
    have hs : ∑ i, E i * ‖v i‖ ^ 2 = ∑ i, |E i| * ‖v i‖ ^ 2 := by
      refine Finset.sum_congr rfl fun i _ => ?_
      by_cases hi : E i < 0
      · simp [h1 i (not_not.2 hi)]
      · rw [abs_of_nonneg (not_lt.1 hi)]
    have hn : ∑ t, hH.eigenvalues t * ‖(U *ᵥ v) t‖ ^ 2 ≤ 0 := Finset.sum_nonpos fun t _ => by
      by_cases ht : hH.eigenvalues t < 0
      · exact mul_nonpos_of_nonpos_of_nonneg ht.le (by positivity)
      · simp [h2 t ht]
    have := hform v
    linarith
  rw [Fintype.card_subtype_compl] at hneg hpos
  have h2 := Fintype.card_subtype_le (fun i => E i < 0)
  have h3 := Fintype.card_subtype_le (fun t => hH.eigenvalues t < 0)
  omega
end QS
end

/-! ### Part Inertia2 -/
section
open Matrix
namespace QS
variable {n : Type*} [Fintype n] [DecidableEq n]

lemma norm_sq_unitary {H : Matrix n n ℂ} (hH : H.IsHermitian) (v : n → ℂ) :
    ∑ t, ‖((star (hH.eigenvectorUnitary : Matrix n n ℂ)) *ᵥ v) t‖ ^ 2 = ∑ i, ‖v i‖ ^ 2 := by
  set U : Matrix n n ℂ := (hH.eigenvectorUnitary : Matrix n n ℂ) with hU
  have hUU : U * star U = 1 := Unitary.coe_mul_star_self hH.eigenvectorUnitary
  have key : ∀ w : n → ℂ, ((∑ i, ‖w i‖ ^ 2 : ℝ) : ℂ) = star w ⬝ᵥ w := fun w => by
    rw [dotProduct]; push_cast
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Pi.star_apply, RCLike.star_def, ← Complex.normSq_eq_conj_mul_self, Complex.normSq_eq_norm_sq]
    push_cast; rfl
  apply Complex.ofReal_injective
  rw [key, key, star_mulVec, star_eq_conjTranspose, conjTranspose_conjTranspose, ← dotProduct_mulVec,
    mulVec_mulVec, ← star_eq_conjTranspose, hUU, one_mulVec]

/-- Levels below `e` are counted by the diagonal part when the perturbation is non-resonant at `e`. -/
theorem card_eigenvalues_lt_eq (D : n → ℝ) (e : ℝ) (hD : ∀ i, D i ≠ e) (M : Matrix n n ℂ)
    (hS : ∑ i, ∑ j, ‖M i j‖ ^ 2 / (|D i - e| * |D j - e|) < 1)
    (hH : (diagonal (fun i => (D i : ℂ)) + M).IsHermitian) :
    Fintype.card {t // hH.eigenvalues t < e} = Fintype.card {i // D i < e} := by
  have hE : ∀ i, D i - e ≠ 0 := fun i => sub_ne_zero.2 (hD i)
  set U : Matrix n n ℂ := star (hH.eigenvectorUnitary : Matrix n n ℂ) with hU
  have hform : ∀ v : n → ℂ, (∑ i, (D i - e) * ‖v i‖ ^ 2) + (star v ⬝ᵥ M *ᵥ v).re =
      ∑ t, (hH.eigenvalues t - e) * ‖(U *ᵥ v) t‖ ^ 2 := fun v => by
    have h1 : (∑ i, D i * ‖v i‖ ^ 2) + (star v ⬝ᵥ M *ᵥ v).re =
        ∑ t, hH.eigenvalues t * ‖(U *ᵥ v) t‖ ^ 2 := by
      rw [← quad_eigen hH v, add_mulVec, dotProduct_add, Complex.add_re]
      congr 1
      rw [dotProduct, Complex.re_sum]
      refine Finset.sum_congr rfl fun t _ => ?_
      rw [mulVec_diagonal, Pi.star_apply, Complex.sq_norm, Complex.normSq_apply]
      simp only [RCLike.star_def, Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.ofReal_re,
        Complex.ofReal_im, Complex.mul_im]
      ring
    have h2 := norm_sq_unitary hH v
    simp only [sub_mul, Finset.sum_sub_distrib, ← Finset.mul_sum]
    rw [← h1, ← h2]; ring
  have hneg := card_add_card_le U (fun i => D i < e) (fun t => ¬hH.eigenvalues t < e) fun v h1 h2 => by
    by_contra hv
    have hp := pert_lt _ hE M hS v hv
    have ha := (abs_le.1 (Complex.abs_re_le_norm (star v ⬝ᵥ M *ᵥ v))).2
    have hs : ∑ i, (D i - e) * ‖v i‖ ^ 2 = -∑ i, |D i - e| * ‖v i‖ ^ 2 := by
      rw [← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      by_cases hi : D i < e
      · rw [abs_of_neg (sub_neg.2 hi)]; ring
      · simp [h1 i hi]
    have hn : 0 ≤ ∑ t, (hH.eigenvalues t - e) * ‖(U *ᵥ v) t‖ ^ 2 := Finset.sum_nonneg fun t _ => by
      by_cases ht : hH.eigenvalues t < e
      · simp [h2 t (not_not.2 ht)]
      · exact mul_nonneg (sub_nonneg.2 (not_lt.1 ht)) (by positivity)
    have := hform v
    linarith
  have hpos := card_add_card_le U (fun i => ¬D i < e) (fun t => hH.eigenvalues t < e) fun v h1 h2 => by
    by_contra hv
    have hp := pert_lt _ hE M hS v hv
    have ha := (abs_le.1 (Complex.abs_re_le_norm (star v ⬝ᵥ M *ᵥ v))).1
    have hs : ∑ i, (D i - e) * ‖v i‖ ^ 2 = ∑ i, |D i - e| * ‖v i‖ ^ 2 := by
      refine Finset.sum_congr rfl fun i _ => ?_
      by_cases hi : D i < e
      · simp [h1 i (not_not.2 hi)]
      · rw [abs_of_nonneg (sub_nonneg.2 (not_lt.1 hi))]
    have hn : ∑ t, (hH.eigenvalues t - e) * ‖(U *ᵥ v) t‖ ^ 2 ≤ 0 := Finset.sum_nonpos fun t _ => by
      by_cases ht : hH.eigenvalues t < e
      · exact mul_nonpos_of_nonpos_of_nonneg (sub_neg.2 ht).le (by positivity)
      · simp [h2 t ht]
    have := hform v
    linarith
  rw [Fintype.card_subtype_compl] at hneg hpos
  have h2 := Fintype.card_subtype_le (fun i => D i < e)
  have h3 := Fintype.card_subtype_le (fun t => hH.eigenvalues t < e)
  omega
end QS
end

/-! ### Part Split -/
section
open Matrix
open scoped Kronecker
namespace QS
open QuantumSun

lemma append_eq_iff {r K : ℕ} {t t' : Spins r} {u u' : Spins K} :
    Fin.append t u = Fin.append t' u' ↔ t = t' ∧ u = u' := by
  constructor
  · intro h
    refine ⟨funext fun i => ?_, funext fun j => ?_⟩
    · simpa using congrFun h (Fin.castAdd K i)
    · simpa using congrFun h (Fin.natAdd r j)
  · rintro ⟨rfl, rfl⟩; rfl

lemma update_append_castAdd {r K : ℕ} (t : Spins r) (u : Spins K) (i : Fin r) (x : Bool) :
    Function.update (Fin.append t u) (Fin.castAdd K i) x = Fin.append (Function.update t i x) u := by
  funext k
  refine Fin.addCases (fun a => ?_) (fun a => ?_) k
  · by_cases h : a = i
    · subst h; simp
    · have h2 : Fin.castAdd K a ≠ Fin.castAdd K i := fun h3 => h (Fin.castAdd_injective r K h3)
      simp [Function.update_of_ne h, Function.update_of_ne h2]
  · have h2 : Fin.natAdd r a ≠ Fin.castAdd K i := by
      intro h3; have := congrArg Fin.val h3; simp at this; omega
    simp [Function.update_of_ne h2]

lemma update_append_natAdd {r K : ℕ} (t : Spins r) (u : Spins K) (j : Fin K) (x : Bool) :
    Function.update (Fin.append t u) (Fin.natAdd r j) x = Fin.append t (Function.update u j x) := by
  funext k
  refine Fin.addCases (fun a => ?_) (fun a => ?_) k
  · have h2 : Fin.castAdd K a ≠ Fin.natAdd r j := by
      intro h3; have := congrArg Fin.val h3; simp at this; omega
    simp [Function.update_of_ne h2]
  · by_cases h : a = j
    · subst h; simp
    · have h2 : Fin.natAdd r a ≠ Fin.natAdd r j := fun h3 => h (Fin.natAdd_injective K r h3)
      simp [Function.update_of_ne h, Function.update_of_ne h2]

lemma one_append {r K : ℕ} (t t' : Spins r) (u u' : Spins K) :
    (1 : Matrix (Spins (r + K)) (Spins (r + K)) ℂ) (Fin.append t u) (Fin.append t' u') =
      (1 : Matrix _ _ ℂ) t t' * (1 : Matrix _ _ ℂ) u u' := by
  by_cases h1 : t = t' <;> by_cases h2 : u = u' <;> simp [Matrix.one_apply, append_eq_iff, h1, h2]

lemma pauliZ_castAdd {r K : ℕ} (t t' : Spins r) (u u' : Spins K) (i : Fin r) :
    pauliZ (Fin.castAdd K i) (Fin.append t u) (Fin.append t' u') =
      pauliZ i t t' * (1 : Matrix _ _ ℂ) u u' := by
  by_cases h1 : t = t' <;> by_cases h2 : u = u' <;>
    simp [pauliZ, Matrix.diagonal_apply, Matrix.one_apply, append_eq_iff, h1, h2]

lemma pauliZ_natAdd {r K : ℕ} (t t' : Spins r) (u u' : Spins K) (j : Fin K) :
    pauliZ (Fin.natAdd r j) (Fin.append t u) (Fin.append t' u') =
      (1 : Matrix _ _ ℂ) t t' * pauliZ j u u' := by
  by_cases h1 : t = t' <;> by_cases h2 : u = u' <;>
    simp [pauliZ, Matrix.diagonal_apply, Matrix.one_apply, append_eq_iff, h1, h2]

lemma pauliX_castAdd {r K : ℕ} (t t' : Spins r) (u u' : Spins K) (i : Fin r) :
    pauliX (Fin.castAdd K i) (Fin.append t u) (Fin.append t' u') =
      pauliX i t t' * (1 : Matrix _ _ ℂ) u u' := by
  simp only [pauliX, Matrix.of_apply, Fin.append_left, update_append_castAdd, append_eq_iff,
    Matrix.one_apply]
  by_cases h1 : t' = Function.update t i (!t i) <;> by_cases h2 : u = u'
  · simp [h1, h2]
  · have h3 : ¬u' = u := fun h => h2 h.symm
    simp [h1, h2, h3]
  · simp [h1, h2]
  · simp [h1, h2]

lemma pauliX_natAdd {r K : ℕ} (t t' : Spins r) (u u' : Spins K) (j : Fin K) :
    pauliX (Fin.natAdd r j) (Fin.append t u) (Fin.append t' u') =
      (1 : Matrix _ _ ℂ) t t' * pauliX j u u' := by
  simp only [pauliX, Matrix.of_apply, Fin.append_right, update_append_natAdd, append_eq_iff,
    Matrix.one_apply]
  by_cases h1 : t = t' <;> by_cases h2 : u' = Function.update u j (!u j)
  · simp [h1, h2]
  · simp [h1, h2]
  · have h3 : ¬t' = t := fun h => h1 h.symm
    simp [h1, h2, h3]
  · simp [h1, h2]

/-- Splitting a configuration into the first `r` chain spins (with the bath) and the last `K`. -/
def splitEquiv (b r K : ℕ) : Config b (r + K) ≃ Config b r × Spins K where
  toFun c := ((c.1, fun i => c.2 (Fin.castAdd K i)), fun j => c.2 (Fin.natAdd r j))
  invFun p := (p.1.1, Fin.append p.1.2 p.2)
  left_inv c := by
    refine Prod.ext rfl (funext fun k => ?_)
    refine Fin.addCases (fun a => ?_) (fun a => ?_) k <;> simp
  right_inv p := by simp

/-- A system `A` coupled through `X` to `K` further spins. -/
noncomputable def blockH {ι : Type*} [DecidableEq ι] {K : ℕ} (A X : Matrix ι ι ℂ)
    (h v : Fin K → ℝ) : Matrix (ι × Spins K) (ι × Spins K) ℂ :=
  A ⊗ₖ (1 : Matrix (Spins K) (Spins K) ℂ) +
    ∑ s, ((h s : ℂ) • ((1 : Matrix ι ι ℂ) ⊗ₖ pauliZ s) + (v s : ℂ) • (X ⊗ₖ pauliX s))

lemma hamiltonian_apply {b m : ℕ} (α : ℝ) (HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ)
    (ω : Disorder m) (s s' : Spins (b + 1)) (t t' : Spins m) :
    hamiltonian α HB ω (s, t) (s', t') = HB s s' * (1 : Matrix (Spins m) (Spins m) ℂ) t t' +
      ∑ i : Fin m, (((ω i).1 : ℂ) * ((1 : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ) s s' * pauliZ i t t') +
        ((α ^ (i.val + 1) * (ω i).2 : ℝ) : ℂ) * (pauliX (0 : Fin (b + 1)) s s' * pauliX i t t')) := by
  unfold hamiltonian
  rw [Matrix.add_apply, Matrix.sum_apply]
  rfl

lemma blockH_apply {ι : Type*} [DecidableEq ι] {K : ℕ} (A X : Matrix ι ι ℂ) (h v : Fin K → ℝ)
    (a a' : ι) (u u' : Spins K) : blockH A X h v (a, u) (a', u') =
      A a a' * (1 : Matrix (Spins K) (Spins K) ℂ) u u' +
      ∑ s, ((h s : ℂ) * ((1 : Matrix ι ι ℂ) a a' * pauliZ s u u') + (v s : ℂ) * (X a a' * pauliX s u u')) := by
  unfold blockH
  rw [Matrix.add_apply, Matrix.sum_apply]
  rfl

theorem hamiltonian_split {b r K : ℕ} (α : ℝ) (HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ)
    (ω₁ : Disorder r) (ω₂ : Disorder K) :
    (hamiltonian α HB (Fin.append ω₁ ω₂)).submatrix (splitEquiv b r K).symm (splitEquiv b r K).symm =
      blockH (hamiltonian α HB ω₁) (pauliX (0 : Fin (b + 1)) ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ))
        (fun s => (ω₂ s).1) (fun s => α ^ (r + s.val + 1) * (ω₂ s).2) := by
  ext ⟨⟨s, t⟩, u⟩ ⟨⟨s', t'⟩, u'⟩
  have h1 : (1 : Matrix (Config b r) (Config b r) ℂ) (s, t) (s', t') =
      (1 : Matrix _ _ ℂ) s s' * (1 : Matrix _ _ ℂ) t t' := by
    by_cases h1 : s = s' <;> by_cases h2 : t = t' <;> simp [Matrix.one_apply, h1, h2]
  have h2 : (pauliX (0 : Fin (b + 1)) ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ)) (s, t) (s', t') =
      pauliX (0 : Fin (b + 1)) s s' * (1 : Matrix _ _ ℂ) t t' := rfl
  rw [blockH_apply, hamiltonian_apply, h1, h2]
  change hamiltonian α HB (Fin.append ω₁ ω₂) (s, Fin.append t u) (s', Fin.append t' u') = _
  rw [hamiltonian_apply, Fin.sum_univ_add]
  simp only [one_append, pauliZ_castAdd, pauliZ_natAdd, pauliX_castAdd, pauliX_natAdd,
    Fin.append_left, Fin.append_right, Fin.val_castAdd, Fin.val_natAdd]
  rw [add_mul, Finset.sum_mul, add_assoc]
  refine congrArg₂ (· + ·) (by ring) (congrArg₂ (· + ·) (Finset.sum_congr rfl fun i _ => by ring)
    (Finset.sum_congr rfl fun i _ => by ring))
end QS
end

/-! ### Part Diag -/
section
open Matrix
open scoped Kronecker
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K : ℕ}

/-- Flip the spin at `s`. -/
def flipAt (s : Fin K) (σ : Spins K) : Spins K := Function.update σ s (!σ s)

/-- `∑ s, σ_s h_s` with `σ_s = ±1`. -/
noncomputable def spinSum (σ : Spins K) (h : Fin K → ℝ) : ℝ := ∑ s, if σ s then h s else -h s

/-- The coupling part in the eigenbasis of the inner system. -/
noncomputable def offV (X : Matrix ι ι ℂ) (v : Fin K → ℝ) : Matrix (ι × Spins K) (ι × Spins K) ℂ :=
  Matrix.of fun p q => X p.1 q.1 * ∑ s, if q.2 = flipAt s p.2 then (v s : ℂ) else 0

omit [Fintype ι] in
theorem blockH_diagonal (E : ι → ℝ) (X : Matrix ι ι ℂ) (h v : Fin K → ℝ) :
    blockH (diagonal fun a => (E a : ℂ)) X h v =
      diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) + offV X v := by
  ext ⟨a, σ⟩ ⟨b, τ⟩
  simp only [blockH, offV, Matrix.add_apply, Matrix.sum_apply, Matrix.smul_apply,
    Matrix.kroneckerMap_apply, smul_eq_mul, Matrix.of_apply, Finset.sum_add_distrib]
  rw [← add_assoc]
  congr 1
  · by_cases hab : a = b
    · subst hab
      by_cases hst : σ = τ
      · subst hst
        simp only [Matrix.diagonal_apply_eq, Matrix.one_apply_eq, pauliZ, mul_one, one_mul, spinSum]
        push_cast
        congr 1
        refine Finset.sum_congr rfl fun s _ => ?_
        by_cases hs : σ s <;> simp [hs]
      · have : (a, σ) ≠ (a, τ) := fun h => hst (Prod.ext_iff.1 h).2
        simp [pauliZ, hst]
    · have : (a, σ) ≠ (b, τ) := fun h => hab (Prod.ext_iff.1 h).1
      simp [Matrix.one_apply, hab]
  · rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun s _ => ?_
    simp only [pauliX, Matrix.of_apply]
    by_cases h : τ = flipAt s σ
    · rw [ite_eq_left h, ite_eq_left (show τ = Function.update σ s (!σ s) from h)]; ring
    · rw [ite_eq_right h, ite_eq_right (show ¬τ = Function.update σ s (!σ s) from h)]; ring

theorem blockH_conj (U A X : Matrix ι ι ℂ) (hU : star U * U = 1) (h v : Fin K → ℝ) :
    (star U ⊗ₖ (1 : Matrix (Spins K) (Spins K) ℂ)) * blockH A X h v *
      (U ⊗ₖ (1 : Matrix (Spins K) (Spins K) ℂ)) = blockH (star U * A * U) (star U * X * U) h v := by
  simp only [blockH, Matrix.mul_add, Matrix.add_mul, Finset.mul_sum, Finset.sum_mul,
    Matrix.mul_smul, Matrix.smul_mul, ← Matrix.mul_kronecker_mul, Matrix.one_mul, Matrix.mul_one, hU]

theorem charpoly_blockH_conj (U A X : Matrix ι ι ℂ) (hU : star U * U = 1) (h v : Fin K → ℝ) :
    (blockH A X h v).charpoly = (blockH (star U * A * U) (star U * X * U) h v).charpoly := by
  rw [← blockH_conj U A X hU h v, Matrix.mul_assoc, Matrix.charpoly_mul_comm, Matrix.mul_assoc,
    ← Matrix.mul_kronecker_mul, Matrix.one_mul, mul_eq_one_comm.1 hU, Matrix.one_kronecker_one,
    Matrix.mul_one]
end QS
end

/-! ### Part Decouple -/
section
open Matrix MeasureTheory
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K : ℕ}

noncomputable def sg (σ : Spins K) (s : Fin K) : ℝ := if σ s then 1 else -1

lemma abs_sg (σ : Spins K) (s : Fin K) : |sg σ s| = 1 := by unfold sg; split_ifs <;> simp

lemma spinSum_eq (σ : Spins K) (h : Fin K → ℝ) : spinSum σ h = ∑ s, sg σ s * h s := by
  unfold spinSum sg
  refine Finset.sum_congr rfl fun s _ => ?_
  split_ifs <;> ring

lemma measurable_spinSum (σ : Spins K) : Measurable (spinSum σ) := by
  have : spinSum σ = fun h => ∑ s, sg σ s * h s := funext (spinSum_eq σ)
  rw [this]; fun_prop

lemma spinSum_update (σ : Spins K) (h : Fin K → ℝ) (s : Fin K) (a : ℝ) :
    spinSum σ (Function.update h s a) = spinSum σ (Function.update h s 0) + sg σ s * a := by
  have h1 : ∀ i, sg σ i * Function.update h s a i =
      sg σ i * Function.update h s 0 i + if i = s then sg σ s * a else 0 := fun i => by
    by_cases hi : i = s
    · subst hi; simp
    · simp [hi]
  rw [spinSum_eq, spinSum_eq, Finset.sum_congr rfl fun i _ => h1 i, Finset.sum_add_distrib]
  simp

lemma flipAt_same (s : Fin K) (σ : Spins K) : flipAt s σ s = !σ s := by simp [flipAt]
lemma flipAt_ne {s t : Fin K} (h : t ≠ s) (σ : Spins K) : flipAt s σ t = σ t := by simp [flipAt, h]

lemma flipAt_inj {s t : Fin K} {σ : Spins K} (h : flipAt s σ = flipAt t σ) : s = t := by
  by_contra hst
  have h1 := congrFun h s
  rw [flipAt_same, flipAt_ne hst] at h1
  cases hs : σ s <;> simp [hs] at h1

lemma sg_flipAt_same (s : Fin K) (σ : Spins K) : sg (flipAt s σ) s = -sg σ s := by
  unfold sg; rw [flipAt_same]; cases σ s <;> simp
lemma sg_flipAt_ne {s t : Fin K} (h : t ≠ s) (σ : Spins K) : sg (flipAt s σ) t = sg σ t := by
  unfold sg; rw [flipAt_ne h]

lemma spinSum_flip_update (σ : Spins K) (h : Fin K → ℝ) (s : Fin K) :
    spinSum (flipAt s σ) (Function.update h s 0) = spinSum σ (Function.update h s 0) := by
  rw [spinSum_eq, spinSum_eq]
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases hi : i = s
  · subst hi; simp
  · rw [sg_flipAt_ne hi]

lemma pair_bound (hK : 2 ≤ K) {η : ℝ} (h0 : 0 < η) (h1 : η ≤ 1) (x y : ℝ) (σ : Spins K) (s : Fin K) :
    ∫⁻ h, gk η (x + spinSum σ h) * gk η (y + spinSum (flipAt s σ) h) ∂piU K ≤
      ENNReal.ofReal (2 * Lc η ^ 2) := by
  haveI : Nontrivial (Fin K) := Fin.nontrivial_iff_two_le.2 hK
  obtain ⟨t, ht⟩ := exists_ne s
  refine lintegral_pi_le_pair (s := s) (t := t) ht.symm
    (((measurable_gk η).comp ((measurable_spinSum σ).const_add x)).mul
      ((measurable_gk η).comp ((measurable_spinSum (flipAt s σ)).const_add y))) fun z => ?_
  set R := spinSum σ (Function.update (Function.update z t 0) s 0) with hR
  have e1 : ∀ a b, spinSum σ (Function.update (Function.update z s a) t b) =
      R + sg σ s * a + sg σ t * b := fun a b => by
    rw [spinSum_update, Function.update_comm ht.symm, spinSum_update]
  have e2 : ∀ a b, spinSum (flipAt s σ) (Function.update (Function.update z s a) t b) =
      R - sg σ s * a + sg σ t * b := fun a b => by
    rw [spinSum_update, Function.update_comm ht.symm, spinSum_update, spinSum_flip_update,
      sg_flipAt_same, sg_flipAt_ne ht]; ring
  change ∫⁻ a, ∫⁻ b, gk η (x + spinSum σ (Function.update (Function.update z s a) t b)) *
    gk η (y + spinSum (flipAt s σ) (Function.update (Function.update z s a) t b)) ∂uniform ∂uniform ≤ _
  simp only [e1, e2]
  refine le_trans (le_of_eq ?_) (two_var h0 h1 (abs_sg σ s) (abs_sg σ t) (x + R) (y + R))
  refine lintegral_congr fun a => lintegral_congr fun b => ?_
  congr 2 <;> ring

lemma single_bound (hK : 1 ≤ K) {η : ℝ} (h0 : 0 < η) (x : ℝ) (σ : Spins K) :
    piU K {h | |x + spinSum σ h| < η} ≤ ENNReal.ofReal (2 * η) := by
  have hm : MeasurableSet {h : Fin K → ℝ | |x + spinSum σ h| < η} :=
    measurableSet_lt (continuous_abs.measurable.comp ((measurable_spinSum σ).const_add x)) measurable_const
  rw [← lintegral_indicator_one hm]
  refine lintegral_pi_le_single ⟨0, hK⟩ (measurable_one.indicator hm) fun z => ?_
  set s : Fin K := ⟨0, hK⟩
  set R := spinSum σ (Function.update z s 0)
  set c := sg σ s with hc
  have hcc : c * c = 1 := by rw [hc]; unfold sg; split_ifs <;> norm_num
  have hS : MeasurableSet {a : ℝ | |x + (R + c * a)| < η} := measurableSet_lt (by fun_prop) measurable_const
  calc _ = ∫⁻ a, ({a : ℝ | |x + (R + c * a)| < η}).indicator 1 a ∂uniform := by
        refine lintegral_congr fun a => ?_
        simp only [Set.indicator, Set.mem_setOf_eq]
        rw [spinSum_update]
        rfl
    _ = uniform {a : ℝ | |x + (R + c * a)| < η} := lintegral_indicator_one hS
    _ ≤ volume {a : ℝ | |x + (R + c * a)| < η} := Measure.restrict_le_self _
    _ ≤ volume (Set.Icc (-c * (x + R) - η) (-c * (x + R) + η)) := by
        refine measure_mono fun a ha => ?_
        have h2 : |c * (x + (R + c * a))| < η := by
          rw [abs_mul, show |c| = 1 from abs_sg σ s, one_mul]; exact ha
        have h3 : c * (x + (R + c * a)) = c * (x + R) + a := by linear_combination a * hcc
        rw [h3] at h2
        obtain ⟨h4, h5⟩ := abs_lt.1 h2
        constructor <;> linarith
    _ = _ := by rw [Real.volume_Icc]; congr 1; ring

omit [Fintype ι] [DecidableEq ι] in
lemma offV_sq_le (X : Matrix ι ι ℂ) {v : Fin K → ℝ} {δ : ℝ} (hv : ∀ s, |v s| ≤ δ) (p q : ι × Spins K) :
    ‖offV X v p q‖ ^ 2 ≤ ‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0 := by
  simp only [offV, Matrix.of_apply, norm_mul, mul_pow]
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  by_cases h : ∃ s₀, q.2 = flipAt s₀ p.2
  · obtain ⟨s₀, hs⟩ := h
    have h1 : ∀ s, q.2 = flipAt s p.2 ↔ s = s₀ := fun s =>
      ⟨fun h => flipAt_inj (h.symm.trans hs), fun h => h ▸ hs⟩
    simp only [h1, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    rw [Complex.norm_real, Real.norm_eq_abs]
    exact pow_le_pow_left₀ (abs_nonneg _) (hv s₀) 2
  · push_neg at h
    simp [h]

/-- **Part I.** At a fixed energy the last `K` spins decouple. -/
theorem decouple (hK : 2 ≤ K) (E : ι → ℝ) (X : Matrix ι ι ℂ) (hrow : ∀ a, ∑ b, ‖X a b‖ ^ 2 = 1)
    {v : Fin K → ℝ} {δ : ℝ} (hv : ∀ s, |v s| ≤ δ) (e : ℝ) {η : ℝ} (h0 : 0 < η) (h1 : η ≤ 1)
    (hH : ∀ h, (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) + offV X v).IsHermitian) :
    piU K {h | Fintype.card {t // (hH h).eigenvalues t < e} ≠
        Fintype.card {p : ι × Spins K // E p.1 + spinSum p.2 h < e}} ≤
      ENNReal.ofReal (Fintype.card (ι × Spins K) * (2 * η + K * δ ^ 2 * (2 * Lc η ^ 2))) := by
  have hL := Lc_pos h0 h1
  set D : ι × Spins K → (Fin K → ℝ) → ℝ := fun p h => (E p.1 - e) + spinSum p.2 h with hD
  have hDm : ∀ p, Measurable (D p) := fun p => (measurable_spinSum p.2).const_add _
  set Φ : (Fin K → ℝ) → ENNReal := fun h => ∑ p, ∑ q,
    ENNReal.ofReal (‖offV X v p q‖ ^ 2) * (gk η (D p h) * gk η (D q h)) with hΦ
  have hgm : ∀ p, Measurable fun h => gk η (D p h) := fun p => (measurable_gk η).comp (hDm p)
  have hterm : ∀ p q : ι × Spins K, Measurable fun h =>
      ENNReal.ofReal (‖offV X v p q‖ ^ 2) * (gk η (D p h) * gk η (D q h)) := fun p q =>
    ((hgm p).mul (hgm q)).const_mul _
  have hΦm : Measurable Φ := Finset.measurable_sum _ fun p _ => Finset.measurable_sum _ fun q _ => hterm p q
  have hsub : {h | Fintype.card {t // (hH h).eigenvalues t < e} ≠
      Fintype.card {p : ι × Spins K // E p.1 + spinSum p.2 h < e}} ⊆
      (⋃ p, {h | |D p h| < η}) ∪ {h | 1 ≤ Φ h} := by
    intro h hh
    by_contra hcon
    simp only [Set.mem_union, Set.mem_iUnion, Set.mem_setOf_eq, not_or, not_exists, not_lt, not_le] at hcon
    obtain ⟨hbig, hsmall⟩ := hcon
    have hDe : ∀ p : ι × Spins K, D p h = E p.1 + spinSum p.2 h - e := fun p => by simp only [hD]; ring
    refine hh (card_eigenvalues_lt_eq _ e (fun p hp => ?_) (offV X v) ?_ (hH h))
    · have := hbig p
      rw [hDe, hp, sub_self, abs_zero] at this; linarith
    · have h2 : Φ h = ENNReal.ofReal (∑ p, ∑ q, ‖offV X v p q‖ ^ 2 /
          (|E p.1 + spinSum p.2 h - e| * |E q.1 + spinSum q.2 h - e|)) := by
        rw [ENNReal.ofReal_sum_of_nonneg fun p _ => Finset.sum_nonneg fun q _ => by positivity]
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [ENNReal.ofReal_sum_of_nonneg fun q _ => by positivity]
        refine Finset.sum_congr rfl fun q _ => ?_
        rw [gk, gk, max_eq_left (hbig p), max_eq_left (hbig q), ← ENNReal.ofReal_mul (by positivity),
          ← ENNReal.ofReal_mul (by positivity), hDe, hDe]
        congr 1; rw [div_mul_div_comm, one_mul, mul_one_div]
      rw [h2, ← ENNReal.ofReal_one] at hsmall
      exact (ENNReal.ofReal_lt_ofReal_iff one_pos).1 hsmall
  have hΦint : ∫⁻ h, Φ h ∂piU K ≤
      ENNReal.ofReal (Fintype.card (ι × Spins K) * (K * δ ^ 2 * (2 * Lc η ^ 2))) := by
    set C := ENNReal.ofReal (2 * Lc η ^ 2)
    have hpq : ∀ p q : ι × Spins K, ∫⁻ h, ENNReal.ofReal (‖offV X v p q‖ ^ 2) * (gk η (D p h) * gk η (D q h)) ∂piU K ≤
        ENNReal.ofReal (‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0) * C := fun p q => by
      rw [lintegral_const_mul _ (show Measurable fun h => gk η (D p h) * gk η (D q h) from (hgm p).mul (hgm q))]
      by_cases h : ∃ s, q.2 = flipAt s p.2
      · obtain ⟨s, hs⟩ := h
        refine mul_le_mul' (ENNReal.ofReal_le_ofReal (offV_sq_le X hv p q)) ?_
        simp only [hD, hs]
        exact pair_bound hK h0 h1 _ _ p.2 s
      · push_neg at h
        have : offV X v p q = 0 := by simp [offV, h]
        simp [this]
    have hrow' : ∀ p : ι × Spins K, ∑ q : ι × Spins K, ‖X p.1 q.1‖ ^ 2 *
        ∑ s, (if q.2 = flipAt s p.2 then δ ^ 2 else 0) = K * δ ^ 2 := fun p => by
      have h5 : ∑ τ : Spins K, ∑ s, (if τ = flipAt s p.2 then δ ^ 2 else 0) = K * δ ^ 2 := by
        rw [Finset.sum_comm]; simp
      rw [Fintype.sum_prod_type]
      calc _ = ∑ a, ‖X p.1 a‖ ^ 2 * (K * δ ^ 2) :=
            Finset.sum_congr rfl fun a _ => by rw [← h5, Finset.mul_sum]
        _ = _ := by rw [← Finset.sum_mul, hrow, one_mul]
    calc _ = ∑ p, ∑ q, ∫⁻ h, ENNReal.ofReal (‖offV X v p q‖ ^ 2) * (gk η (D p h) * gk η (D q h)) ∂piU K := by
          rw [hΦ, lintegral_finsetSum _ fun p _ => Finset.measurable_sum _ fun q _ => hterm p q]
          exact Finset.sum_congr rfl fun p _ => lintegral_finsetSum _ fun q _ => hterm p q
      _ ≤ ∑ p : ι × Spins K, ∑ q : ι × Spins K,
          ENNReal.ofReal (‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0) * C :=
          Finset.sum_le_sum fun p _ => Finset.sum_le_sum fun q _ => hpq p q
      _ = _ := by
          have hnn : ∀ p q : ι × Spins K, 0 ≤ ‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0 :=
            fun p q => mul_nonneg (by positivity) (Finset.sum_nonneg fun s _ => by split_ifs <;> positivity)
          simp only [← Finset.sum_mul]
          rw [Finset.sum_congr rfl fun p _ => (ENNReal.ofReal_sum_of_nonneg fun q _ => hnn p q).symm]
          simp only [hrow']
          rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, ← ENNReal.ofReal_natCast,
            ← ENNReal.ofReal_mul (Nat.cast_nonneg _), ← ENNReal.ofReal_mul (by positivity)]
          congr 1; ring
  calc _ ≤ piU K ((⋃ p, {h | |D p h| < η}) ∪ {h | 1 ≤ Φ h}) := measure_mono hsub
    _ ≤ piU K (⋃ p, {h | |D p h| < η}) + piU K {h | 1 ≤ Φ h} := measure_union_le _ _
    _ ≤ ∑ _p : ι × Spins K, ENNReal.ofReal (2 * η) + ∫⁻ h, Φ h ∂piU K := by
        refine add_le_add ((measure_iUnion_fintype_le _ _).trans (Finset.sum_le_sum fun p _ =>
          single_bound (by omega) h0 _ p.2)) ?_
        simpa using mul_meas_ge_le_lintegral hΦm (1 : ENNReal)
    _ ≤ _ := by
        rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, ← ENNReal.ofReal_natCast,
          ← ENNReal.ofReal_mul (Nat.cast_nonneg _)]
        refine (add_le_add le_rfl hΦint).trans (le_of_eq ?_)
        rw [← ENNReal.ofReal_add (by positivity) (by positivity)]
        congr 1; ring
end QS
end

/-! ### Part Anti2 -/
section
open MeasureTheory
namespace QS
open QuantumSun
section
variable {A : Type*} [Fintype A] [DecidableEq A]

lemma measurable_linsum (U : Finset A) (c : A → ℝ) : Measurable fun y : A → ℝ => ∑ s ∈ U, c s * y s :=
  (continuous_linsum U c).measurable

lemma measurableSet_strip (U : Finset A) (c : A → ℝ) (x d : ℝ) :
    MeasurableSet {y : A → ℝ | |x + ∑ s ∈ U, c s * y s| ≤ d} :=
  measurableSet_le (continuous_abs.measurable.comp ((measurable_linsum U c).const_add x)) measurable_const

lemma anti_unit (U : Finset A) (hU : U.Nonempty) {c : A → ℝ} (hc : ∀ s ∈ U, |c s| = 1) (x : ℝ) :
    piA A {y | |x + ∑ s ∈ U, c s * y s| ≤ 2} ≤ ENNReal.ofReal (Cu / Real.sqrt U.card) := by
  have hint : Integrable (fun y : A → ℝ => Real.exp (-(x + ∑ s ∈ U, c s * y s) ^ 2 / 2)) (piA A) := by
    refine (integrable_const (1:ℝ)).mono' (Continuous.aestronglyMeasurable (by fun_prop)) (Filter.Eventually.of_forall fun y => ?_)
    rw [Real.norm_eq_abs, abs_of_pos (Real.exp_pos _)]
    exact Real.exp_le_one_iff.2 (by nlinarith [sq_nonneg (x + ∑ s ∈ U, c s * y s)])
  rw [← lintegral_indicator_one (measurableSet_strip U c x 2)]
  calc _ ≤ ∫⁻ y, ENNReal.ofReal (Real.exp 2 * Real.exp (-(x + ∑ s ∈ U, c s * y s) ^ 2 / 2)) ∂piA A := by
        refine lintegral_mono fun y => ?_
        by_cases h : |x + ∑ s ∈ U, c s * y s| ≤ 2
        · rw [Set.indicator_of_mem (show y ∈ {y : A → ℝ | |x + ∑ s ∈ U, c s * y s| ≤ 2} from h), Pi.one_apply,
            ← Real.exp_add, ← ENNReal.ofReal_one]
          refine ENNReal.ofReal_le_ofReal (Real.one_le_exp ?_)
          have := sq_le_sq' (by linarith [abs_nonneg (x + ∑ s ∈ U, c s * y s)]) h
          rw [sq_abs] at this; linarith
        · rw [Set.indicator_of_notMem (show y ∉ {y : A → ℝ | |x + ∑ s ∈ U, c s * y s| ≤ 2} from h)]; exact bot_le
    _ = ENNReal.ofReal (∫ y, Real.exp 2 * Real.exp (-(x + ∑ s ∈ U, c s * y s) ^ 2 / 2) ∂piA A) :=
        (ofReal_integral_eq_lintegral_ofReal (hint.const_mul _)
          (Filter.Eventually.of_forall fun y => by positivity)).symm
    _ ≤ _ := by
        refine ENNReal.ofReal_le_ofReal ?_
        rw [integral_const_mul]
        unfold Cu
        rw [mul_div_assoc]
        exact mul_le_mul_of_nonneg_left (gauss_mean_le U hU hc x) (Real.exp_pos _).le

/-- The constant in the anticoncentration bounds. -/
noncomputable def Ca : ℝ := 4 * Cu + 2
lemma Ca_pos : 0 < Ca := by have := Cu_pos; unfold Ca; linarith

lemma strip_uniform {c d : ℝ} (hc : |c| = 1) (z : ℝ) :
    uniform {a : ℝ | |z + c * a| ≤ d} ≤ ENNReal.ofReal (2 * d) := by
  have hcc : c * c = 1 := by rw [← abs_mul_abs_self, hc]; norm_num
  calc _ ≤ volume {a : ℝ | |z + c * a| ≤ d} := Measure.restrict_le_self _
    _ ≤ volume (Set.Icc (-c * z - d) (-c * z + d)) := by
        refine measure_mono fun a ha => ?_
        have h2 : |c * (z + c * a)| ≤ d := by rw [abs_mul, hc, one_mul]; exact ha
        have h3 : c * (z + c * a) = c * z + a := by linear_combination a * hcc
        rw [h3] at h2
        obtain ⟨h4, h5⟩ := abs_le.1 h2
        constructor <;> linarith
    _ = _ := by rw [Real.volume_Icc]; congr 1; ring

lemma ae_uniform : ∀ᵐ a ∂uniform, |a| ≤ 1 / 2 := by
  unfold uniform
  filter_upwards [ae_restrict_mem measurableSet_Icc] with a ha
  exact abs_le.2 ⟨by linarith [ha.1], ha.2⟩

/-- Anticoncentration at every scale `d ≤ 1`. -/
theorem anticonc (U : Finset A) (hU : U.Nonempty) {c : A → ℝ} (hc : ∀ s ∈ U, |c s| = 1) (x : ℝ) {d : ℝ}
    (hd0 : 0 < d) (hd1 : d ≤ 1) :
    piA A {y | |x + ∑ s ∈ U, c s * y s| ≤ d} ≤ ENNReal.ofReal (Ca * d / Real.sqrt U.card) := by
  obtain ⟨s₀, hs₀⟩ := hU
  set V := U.erase s₀ with hV
  have hsum : ∀ y : A → ℝ, ∑ s ∈ U, c s * y s = c s₀ * y s₀ + ∑ s ∈ V, c s * y s := fun y =>
    (Finset.add_sum_erase U (fun s => c s * y s) hs₀).symm
  have hupd : ∀ (y : A → ℝ) (a : ℝ), ∑ s ∈ V, c s * Function.update y s₀ a s = ∑ s ∈ V, c s * y s := fun y a =>
    Finset.sum_congr rfl fun s hs => by rw [Function.update_of_ne (Finset.ne_of_mem_erase hs)]
  have hcU : (1:ℝ) ≤ U.card := by exact_mod_cast Finset.card_pos.2 ⟨s₀, hs₀⟩
  have hsU : 0 < Real.sqrt U.card := Real.sqrt_pos.2 (by linarith)
  have hCu := Cu_pos
  -- reduction to unit scale
  have red : piA A {y | |x + ∑ s ∈ U, c s * y s| ≤ d} ≤
      ENNReal.ofReal (2 * d) * piA A {y | |x + ∑ s ∈ V, c s * y s| ≤ 2} := by
    rw [← lintegral_indicator_one (measurableSet_strip U c x d), ← lintegral_indicator_one (measurableSet_strip V c x 2),
      ← lintegral_const_mul _ (measurable_one.indicator (measurableSet_strip V c x 2))]
    refine lintegral_le_of_lmarginal_le {s₀} (measurable_one.indicator (measurableSet_strip U c x d))
      ((measurable_one.indicator (measurableSet_strip V c x 2)).const_mul _) fun y => ?_
    rw [lmarginal_singleton, lmarginal_singleton]
    have hr : ∀ a, ({y : A → ℝ | |x + ∑ s ∈ V, c s * y s| ≤ 2}.indicator (1 : (A → ℝ) → ENNReal)) (Function.update y s₀ a) =
        {y : A → ℝ | |x + ∑ s ∈ V, c s * y s| ≤ 2}.indicator (1 : (A → ℝ) → ENNReal) y := fun a => by
      simp only [Set.indicator, Set.mem_setOf_eq, hupd]; rfl
    simp only [hr]
    rw [lintegral_const, measure_univ, mul_one]
    set z := x + ∑ s ∈ V, c s * y s with hz
    have hl : ∀ a, ({y : A → ℝ | |x + ∑ s ∈ U, c s * y s| ≤ d}.indicator (1 : (A → ℝ) → ENNReal)) (Function.update y s₀ a) =
        {a : ℝ | |z + c s₀ * a| ≤ d}.indicator (1 : ℝ → ENNReal) a := fun a => by
      simp only [Set.indicator, Set.mem_setOf_eq, hsum, hupd, Function.update_self]
      rw [show x + (c s₀ * a + ∑ s ∈ V, c s * y s) = z + c s₀ * a by rw [hz]; ring]; rfl
    simp only [hl]
    by_cases hz2 : |z| ≤ 2
    · rw [Set.indicator_of_mem (show y ∈ {y : A → ℝ | |x + ∑ s ∈ V, c s * y s| ≤ 2} from hz2), Pi.one_apply, mul_one,
        lintegral_indicator_one (measurableSet_le (by fun_prop) measurable_const)]
      exact strip_uniform (hc s₀ hs₀) z
    · have hms : MeasurableSet {a : ℝ | |z + c s₀ * a| ≤ d} := measurableSet_le (by fun_prop) measurable_const
      have h0 : ∫⁻ a, {a : ℝ | |z + c s₀ * a| ≤ d}.indicator (1 : ℝ → ENNReal) a ∂uniform = 0 := ?_
      · rw [h0]; exact bot_le
      rw [lintegral_eq_zero_iff (measurable_one.indicator hms)]
      filter_upwards [ae_uniform] with a ha
      refine Set.indicator_of_notMem ?_ _
      intro h
      apply hz2
      have h1 : |c s₀ * a| ≤ 1 / 2 := by rw [abs_mul, hc s₀ hs₀, one_mul]; exact ha
      have h2 : z = (z + c s₀ * a) - c s₀ * a := by ring
      have h3 : |z + c s₀ * a| ≤ d := h
      rw [h2]
      exact (abs_sub _ _).trans (by linarith)
  refine red.trans ?_
  have hcardV : V.card = U.card - 1 := Finset.card_erase_of_mem hs₀
  by_cases hVe : V.Nonempty
  · refine (mul_le_mul_right (anti_unit V hVe (fun s hs => hc s (Finset.mem_of_mem_erase hs)) x) _).trans ?_
    rw [← ENNReal.ofReal_mul (by positivity)]
    refine ENNReal.ofReal_le_ofReal ?_
    have hV1 : 1 ≤ V.card := Finset.card_pos.2 hVe
    have hle : (U.card : ℝ) ≤ 4 * V.card := by
      have : U.card ≤ 4 * V.card := by omega
      exact_mod_cast this
    have hsV : 0 < Real.sqrt V.card := Real.sqrt_pos.2 (by exact_mod_cast hV1)
    have h4 : Real.sqrt U.card ≤ 2 * Real.sqrt V.card := by
      calc _ ≤ Real.sqrt (4 * V.card) := Real.sqrt_le_sqrt hle
        _ = _ := by rw [Real.sqrt_mul (by norm_num), show (4:ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    calc 2 * d * (Cu / Real.sqrt V.card) = 4 * Cu * d / (2 * Real.sqrt V.card) := by field_simp; ring
      _ ≤ 4 * Cu * d / Real.sqrt U.card := by gcongr
      _ ≤ _ := by unfold Ca; gcongr; linarith
  · have hV0 : V.card = 0 := by rw [Finset.not_nonempty_iff_eq_empty.1 hVe]; rfl
    have hU1 : U.card = 1 := by
      have := Finset.card_pos.2 ⟨s₀, hs₀⟩; omega
    calc _ ≤ ENNReal.ofReal (2 * d) * 1 := by gcongr; exact prob_le_one
      _ ≤ _ := by
          rw [mul_one, hU1]
          refine ENNReal.ofReal_le_ofReal ?_
          simp only [Nat.cast_one, Real.sqrt_one, div_one]
          unfold Ca; nlinarith
end
end QS
end

/-! ### Part PairAnti -/
section
open MeasureTheory
namespace QS
open QuantumSun
variable {K : ℕ}

lemma piA_fin (K : ℕ) : piA (Fin K) = piU K := rfl

/-- One level: `P(|x + S_σ| ≤ d) ≤ C d / √K`. -/
theorem single_anti (hK : 1 ≤ K) (σ : Spins K) (x : ℝ) {d : ℝ} (hd0 : 0 < d) (hd1 : d ≤ 1) :
    piU K {h | |x + spinSum σ h| ≤ d} ≤ ENNReal.ofReal (Ca * d / Real.sqrt K) := by
  have h := anticonc (A := Fin K) Finset.univ ⟨⟨0, hK⟩, Finset.mem_univ _⟩ (c := sg σ) (fun s _ => abs_sg σ s) x hd0 hd1
  simp only [Finset.card_univ, Fintype.card_fin, ← spinSum_eq] at h
  exact h

/-- The set where two configurations differ. -/
def dif (σ τ : Spins K) : Finset (Fin K) := Finset.univ.filter fun s => σ s ≠ τ s
def agr (σ τ : Spins K) : Finset (Fin K) := Finset.univ.filter fun s => σ s = τ s

lemma sum_dif_agr (σ τ : Spins K) (f : Fin K → ℝ) : ∑ s, f s = ∑ s ∈ dif σ τ, f s + ∑ s ∈ agr σ τ, f s := by
  rw [add_comm]; exact (Finset.sum_filter_add_sum_filter_not Finset.univ (fun s => σ s = τ s) f).symm

/-- Two levels: the two signed sums are independent enough. -/
theorem pair_anti (σ τ : Spins K) (hD : (dif σ τ).Nonempty) (hA : (agr σ τ).Nonempty) (x y : ℝ) {d : ℝ}
    (hd0 : 0 < d) (hd1 : d ≤ 1) :
    piU K {h | |x + spinSum σ h| ≤ d ∧ |y + spinSum τ h| ≤ d} ≤
      ENNReal.ofReal (Ca * d / Real.sqrt (dif σ τ).card) * ENNReal.ofReal (Ca * d / Real.sqrt (agr σ τ).card) := by
  set D := dif σ τ with hDd
  set V := agr σ τ with hV
  set E1 : Set (Fin K → ℝ) := {h | |(x - y) / 2 + ∑ s ∈ D, sg σ s * h s| ≤ d} with hE1
  set E2 : Set (Fin K → ℝ) := {h | |x + ∑ s ∈ D, sg σ s * h s + ∑ s ∈ V, sg σ s * h s| ≤ d} with hE2
  have hm1 : MeasurableSet E1 := measurableSet_strip D (sg σ) _ d
  have hm2 : MeasurableSet E2 := measurableSet_le (continuous_abs.measurable.comp
    (((measurable_linsum D (sg σ)).const_add x).add (measurable_linsum V (sg σ)))) measurable_const
  have hsub : {h | |x + spinSum σ h| ≤ d ∧ |y + spinSum τ h| ≤ d} ⊆ E1 ∩ E2 := by
    rintro h ⟨h1, h2⟩
    have e1 : spinSum σ h = ∑ s ∈ D, sg σ s * h s + ∑ s ∈ V, sg σ s * h s := by
      rw [spinSum_eq]; exact sum_dif_agr σ τ _
    have e2 : spinSum τ h = -∑ s ∈ D, sg σ s * h s + ∑ s ∈ V, sg σ s * h s := by
      rw [spinSum_eq, sum_dif_agr σ τ, ← Finset.sum_neg_distrib]
      congr 1
      · refine Finset.sum_congr rfl fun s hs => ?_
        have h3 : σ s ≠ τ s := (Finset.mem_filter.1 hs).2
        have : sg τ s = -sg σ s := by unfold sg; cases h4 : σ s <;> cases h5 : τ s <;> simp_all
        rw [this]; ring
      · refine Finset.sum_congr rfl fun s hs => ?_
        have h3 : σ s = τ s := (Finset.mem_filter.1 hs).2
        unfold sg; rw [h3]
    rw [e1] at h1; rw [e2] at h2
    refine ⟨?_, ?_⟩
    · show |(x - y) / 2 + ∑ s ∈ D, sg σ s * h s| ≤ d
      generalize ∑ s ∈ D, sg σ s * h s = p at *
      generalize ∑ s ∈ V, sg σ s * h s = q at *
      have : (x - y) / 2 + p = ((x + (p + q)) - (y + (-p + q))) / 2 := by ring
      rw [this, abs_div, abs_two]
      have := abs_sub (x + (p + q)) (y + (-p + q))
      linarith
    · show |x + ∑ s ∈ D, sg σ s * h s + ∑ s ∈ V, sg σ s * h s| ≤ d
      rw [add_assoc]; exact h1
  refine (measure_mono hsub).trans ?_
  set C2 := ENNReal.ofReal (Ca * d / Real.sqrt V.card) with hC2
  have hinv : ∀ (h : Fin K → ℝ) (z : (i : V) → ℝ), ∑ s ∈ D, sg σ s * Function.updateFinset h V z s = ∑ s ∈ D, sg σ s * h s :=
    fun h z => Finset.sum_congr rfl fun s hs => by
      have : s ∉ V := fun hs' => (Finset.mem_filter.1 hs).2 (Finset.mem_filter.1 hs').2
      rw [Function.updateFinset, dite_eq_right this]
  have key : piU K (E1 ∩ E2) ≤ C2 * piU K E1 := by
    rw [← lintegral_indicator_one (hm1.inter hm2), ← lintegral_indicator_one hm1,
      ← lintegral_const_mul _ (measurable_one.indicator hm1)]
    refine lintegral_le_of_lmarginal_le V (measurable_one.indicator (hm1.inter hm2))
      ((measurable_one.indicator hm1).const_mul _) fun h => ?_
    simp only [lmarginal]
    have hr : ∀ z : (i : V) → ℝ, E1.indicator (1 : (Fin K → ℝ) → ENNReal) (Function.updateFinset h V z) =
        E1.indicator (1 : (Fin K → ℝ) → ENNReal) h := fun z => by
      simp only [Set.indicator, hE1, Set.mem_setOf_eq, hinv]; rfl
    simp only [hr]
    rw [lintegral_const, measure_univ, mul_one]
    by_cases h1 : h ∈ E1
    · rw [Set.indicator_of_mem h1, Pi.one_apply, mul_one]
      have hVs : ∀ z : (i : V) → ℝ, ∑ s ∈ V, sg σ s * Function.updateFinset h V z s = ∑ s : V, sg σ s * z s := fun z => by
        rw [← Finset.sum_coe_sort V]
        refine Finset.sum_congr rfl fun s _ => ?_
        rw [Function.updateFinset, dite_eq_left s.2]
      have h2 := anticonc (A := V) Finset.univ (by
          obtain ⟨s, hs⟩ := hA; exact ⟨⟨s, hs⟩, Finset.mem_univ _⟩) (c := fun s : V => sg σ s)
        (fun s _ => abs_sg σ s) (x + ∑ s ∈ D, sg σ s * h s) hd0 hd1
      rw [Finset.card_univ, Fintype.card_coe] at h2
      refine le_trans ?_ h2
      rw [← lintegral_indicator_one (measurableSet_strip (A := V) Finset.univ (fun s : V => sg σ s) _ d)]
      refine lintegral_mono fun z => ?_
      by_cases h3 : Function.updateFinset h V z ∈ E1 ∩ E2
      · have h4 : |x + ∑ s ∈ D, sg σ s * h s + ∑ s : V, sg σ s * z s| ≤ d := by
          have h5 : |x + ∑ s ∈ D, sg σ s * Function.updateFinset h V z s +
            ∑ s ∈ V, sg σ s * Function.updateFinset h V z s| ≤ d := h3.2
          rwa [hinv, hVs] at h5
        rw [Set.indicator_of_mem h3, Set.indicator_of_mem (show z ∈ _ from h4)]
        exact le_rfl
      · rw [Set.indicator_of_notMem h3]; exact bot_le
    · have h0 : ∀ z : (i : V) → ℝ, (E1 ∩ E2).indicator (1 : (Fin K → ℝ) → ENNReal) (Function.updateFinset h V z) = 0 := fun z => by
        refine Set.indicator_of_notMem (fun h3 => h1 ?_) _
        have h5 : |(x - y) / 2 + ∑ s ∈ D, sg σ s * Function.updateFinset h V z s| ≤ d := h3.1
        rwa [hinv] at h5
      simp only [h0]
      rw [lintegral_zero]; exact bot_le
  refine key.trans ?_
  rw [mul_comm]
  gcongr
  exact anticonc (A := Fin K) D hD (fun s _ => abs_sg σ s) _ hd0 hd1
end QS
end

/-! ### Part PairSum -/
section
open MeasureTheory
namespace QS
open QuantumSun

/-- Weight of a pair of configurations with `M` differing sites. -/
noncomputable def gp (K₁ M : ℕ) : ℝ := if M = 0 then 0 else 1 / Real.sqrt (M * (K₁ - M + 1))

lemma gp_nonneg (K₁ M : ℕ) : 0 ≤ gp K₁ M := by unfold gp; split_ifs <;> positivity

lemma choose_gp (K₁ M : ℕ) (hM : M ≤ K₁) :
    (K₁.choose M : ℝ) * gp K₁ M ≤ ((K₁ + 1).choose (M + 1) + (K₁ + 1).choose M / 2 : ℝ) / (K₁ + 1) := by
  unfold gp
  by_cases h0 : M = 0
  · rw [ite_eq_left h0, mul_zero]; positivity
  rw [ite_eq_right h0]
  have hM1 : (1:ℝ) ≤ M := by exact_mod_cast Nat.one_le_iff_ne_zero.2 h0
  have hMK : (M:ℝ) ≤ K₁ := by exact_mod_cast hM
  set A : ℝ := K₁ - M + 1 with hA
  have hA1 : 1 ≤ A := by rw [hA]; linarith
  have h1 : 1 / Real.sqrt (M * A) ≤ (1 / M + 1 / A) / 2 := by
    have hq : 0 < Real.sqrt (M * A) := Real.sqrt_pos.2 (by positivity)
    have h4 : Real.sqrt (M * A) ≤ (M + A) / 2 := by
      rw [Real.sqrt_le_left (by positivity)]; nlinarith [sq_nonneg ((M:ℝ) - A)]
    have h2 : 1 ≤ (1 / M + 1 / A) / 2 * Real.sqrt (M * A) := by
      have h3 : (1 / M + 1 / A) / 2 * Real.sqrt (M * A) = Real.sqrt (M * A) * ((M + A) / 2) / (M * A) := by
        have hM0 : (M:ℝ) ≠ 0 := by positivity
        have hA0 : A ≠ 0 := by positivity
        generalize Real.sqrt (M * A) = q
        field_simp; ring
      rw [h3, le_div_iff₀ (by positivity), one_mul]
      calc (M:ℝ) * A = Real.sqrt (M * A) * Real.sqrt (M * A) := (Real.mul_self_sqrt (by positivity)).symm
        _ ≤ _ := mul_le_mul_of_nonneg_left h4 hq.le
    rwa [div_le_iff₀ hq]
  have h7 : 1 / (M:ℝ) ≤ 2 / (M + 1) := by
    rw [div_le_div_iff₀ (by linarith) (by linarith)]; linarith
  have c1 : (K₁.choose M : ℝ) * (K₁ + 1) = (K₁ + 1).choose (M + 1) * (M + 1) := by
    have := Nat.add_one_mul_choose_eq K₁ M
    have h8 : ((K₁ + 1 : ℕ) : ℝ) * (K₁.choose M : ℝ) = ((K₁ + 1).choose (M + 1) : ℝ) * ((M + 1 : ℕ) : ℝ) := by
      exact_mod_cast this
    push_cast at h8; linarith
  have c2 : (K₁.choose M : ℝ) * (K₁ + 1) = (K₁ + 1).choose M * A := by
    have := Nat.choose_mul_succ_eq K₁ M
    have h8 : (K₁.choose M : ℝ) * ((K₁ + 1 : ℕ) : ℝ) = ((K₁ + 1).choose M : ℝ) * ((K₁ + 1 - M : ℕ) : ℝ) := by
      exact_mod_cast this
    rw [Nat.cast_sub (by omega)] at h8
    push_cast at h8; rw [h8, hA]; ring
  have hK : (0:ℝ) < K₁ + 1 := by positivity
  have hc : (0:ℝ) ≤ K₁.choose M := Nat.cast_nonneg _
  calc (K₁.choose M : ℝ) * (1 / Real.sqrt (M * A)) ≤ K₁.choose M * ((1 / M + 1 / A) / 2) := by gcongr
    _ ≤ K₁.choose M * ((2 / (M + 1) + 1 / A) / 2) := by gcongr
    _ = ((K₁.choose M : ℝ) * (K₁ + 1) / (M + 1) + (K₁.choose M : ℝ) * (K₁ + 1) / A / 2) / (K₁ + 1) := by
        field_simp
    _ = _ := by
        rw [c1]
        nth_rewrite 2 [← c1]
        rw [c2]; field_simp

lemma sum_choose_gp (K₁ : ℕ) :
    ∑ M ∈ Finset.range (K₁ + 1), (K₁.choose M : ℝ) * gp K₁ M ≤ 3 * 2 ^ K₁ / (K₁ + 1) := by
  have h1 : ∑ M ∈ Finset.range (K₁ + 1), ((K₁ + 1).choose (M + 1) : ℝ) ≤ 2 ^ (K₁ + 1) := by
    have h2 := Nat.sum_range_choose (K₁ + 1)
    rw [Finset.sum_range_succ'] at h2
    have h3 : ∑ M ∈ Finset.range (K₁ + 1), (K₁ + 1).choose (M + 1) ≤ 2 ^ (K₁ + 1) := by omega
    exact_mod_cast h3
  have h4 : ∑ M ∈ Finset.range (K₁ + 1), ((K₁ + 1).choose M : ℝ) ≤ 2 ^ (K₁ + 1) := by
    have h2 := Nat.sum_range_choose (K₁ + 1)
    rw [Finset.sum_range_succ] at h2
    have h3 : ∑ M ∈ Finset.range (K₁ + 1), (K₁ + 1).choose M ≤ 2 ^ (K₁ + 1) := by omega
    exact_mod_cast h3
  calc _ ≤ ∑ M ∈ Finset.range (K₁ + 1), ((K₁ + 1).choose (M + 1) + (K₁ + 1).choose M / 2 : ℝ) / (K₁ + 1) :=
        Finset.sum_le_sum fun M hM => choose_gp K₁ M (Nat.lt_succ_iff.1 (Finset.mem_range.1 hM))
    _ = (∑ M ∈ Finset.range (K₁ + 1), ((K₁ + 1).choose (M + 1) : ℝ) +
          (∑ M ∈ Finset.range (K₁ + 1), ((K₁ + 1).choose M : ℝ)) / 2) / (K₁ + 1) := by
        rw [← Finset.sum_div, Finset.sum_add_distrib, Finset.sum_div _ _ (2:ℝ)]
    _ ≤ (2 ^ (K₁ + 1) + 2 ^ (K₁ + 1) / 2) / (K₁ + 1) := by gcongr
    _ = _ := by rw [pow_succ]; ring

/-- Sum of the pair weights over all partners of a configuration. -/
lemma sum_gp_dif {K₁ : ℕ} (ρ : Spins K₁) : ∑ ρ' : Spins K₁, gp K₁ (dif ρ ρ').card ≤ 3 * 2 ^ K₁ / (K₁ + 1) := by
  classical
  have h1 : ∑ ρ' : Spins K₁, gp K₁ (dif ρ ρ').card = ∑ D ∈ (Finset.univ : Finset (Fin K₁)).powerset, gp K₁ D.card := by
    refine Finset.sum_bij' (fun ρ' _ => dif ρ ρ') (fun D _ => fun s => if s ∈ D then !ρ s else ρ s) ?_ ?_ ?_ ?_ ?_
    · intro ρ' _; simp
    · intro D _; simp
    · intro ρ' _; funext s; simp only [dif, Finset.mem_filter, Finset.mem_univ, true_and]
      cases ρ s <;> cases ρ' s <;> simp
    · intro D _; ext s; simp only [dif, Finset.mem_filter, Finset.mem_univ, true_and]
      by_cases h : s ∈ D <;> simp [h]
    · intro ρ' _; rfl
  rw [h1, Finset.sum_powerset_apply_card (fun M => gp K₁ M), Finset.card_univ, Fintype.card_fin]
  simp only [nsmul_eq_mul]
  exact sum_choose_gp K₁
end QS
end

/-! ### Part Comb1 -/
section
namespace QS
open QuantumSun
variable {j : ℕ}

/-- Every sign pattern on `T` occurs as a column. -/
def Gen (T : Finset (Spins j)) : Prop := ∀ x : Spins j → Bool, ∃ s : Fin j, ∀ σ ∈ T, σ s = x σ

/-- The configurations that depend on a site only through its column on `R`. -/
noncomputable def Fn (R : Finset (Spins j)) : Finset (Spins j) := by
  classical exact Finset.univ.filter fun τ => ∀ s s', (∀ σ ∈ R, σ s = σ s') → τ s = τ s'

lemma mem_Fn {R : Finset (Spins j)} {τ : Spins j} : τ ∈ Fn R ↔ ∀ s s', (∀ σ ∈ R, σ s = σ s') → τ s = τ s' := by
  unfold Fn; simp

lemma card_Fn (R : Finset (Spins j)) : (Fn R).card ≤ 2 ^ 2 ^ R.card := by
  classical
  set f : Spins j → ((R → Bool) → Bool) := fun τ x =>
    if h : ∃ s : Fin j, ∀ σ : R, σ.1 s = x σ then τ h.choose else false with hf
  have hinj : Set.InjOn f (Fn R : Set (Spins j)) := by
    intro τ hτ τ' hτ' he
    funext s
    have h1 : ∃ s' : Fin j, ∀ σ : R, σ.1 s' = (fun σ : R => σ.1 s) σ := ⟨s, fun _ => rfl⟩
    have h2 := congrFun he (fun σ : R => σ.1 s)
    simp only [hf] at h2
    rw [dite_eq_left h1, dite_eq_left h1] at h2
    have h3 := h1.choose_spec
    have h4 := (mem_Fn.1 hτ) h1.choose s fun σ hσ => h3 ⟨σ, hσ⟩
    have h5 := (mem_Fn.1 hτ') h1.choose s fun σ hσ => h3 ⟨σ, hσ⟩
    rw [← h4, ← h5, h2]
  have h := Finset.card_le_card_of_injOn f (fun τ _ => Finset.mem_univ (f τ)) hinj
  refine h.trans (le_of_eq ?_)
  simp

/-- Few sets miss a column pattern. -/
lemma card_nongen (r : ℕ) (A : Finset (Finset (Spins j))) (hA : ∀ R ∈ A, R.card = r ∧ ¬ Gen R) :
    A.card ≤ 2 ^ r * (2 ^ r - 1) ^ j := by
  classical
  set B : Finset (Fin j → Fin r → Bool) := (Finset.univ : Finset (Fin r → Bool)).biUnion fun x =>
    Fintype.piFinset fun _ : Fin j => Finset.univ.erase x with hB
  set f : (Fin j → Fin r → Bool) → Finset (Spins j) := fun M => Finset.univ.image fun l s => M s l with hf
  have h1 : A ⊆ B.image f := by
    intro R hR
    obtain ⟨hc, hg⟩ := hA R hR
    set e : R ≃ Fin r := Finset.equivFinOfCardEq hc with he
    unfold Gen at hg
    push Not at hg
    obtain ⟨x, hx⟩ := hg
    refine Finset.mem_image.2 ⟨fun s l => (e.symm l).1 s, ?_, ?_⟩
    · refine Finset.mem_biUnion.2 ⟨fun l => x (e.symm l).1, Finset.mem_univ _, Fintype.mem_piFinset.2 fun s => ?_⟩
      refine Finset.mem_erase.2 ⟨fun h => ?_, Finset.mem_univ _⟩
      obtain ⟨σ, hσ, hne⟩ := hx s
      have h2 := congrFun h (e ⟨σ, hσ⟩)
      simp only [Equiv.symm_apply_apply] at h2
      exact hne h2
    · simp only [hf]
      ext σ
      simp only [Finset.mem_image, Finset.mem_univ, true_and]
      constructor
      · rintro ⟨l, rfl⟩; exact (e.symm l).2
      · intro hσ; exact ⟨e ⟨σ, hσ⟩, by simp⟩
  calc A.card ≤ (B.image f).card := Finset.card_le_card h1
    _ ≤ B.card := Finset.card_image_le
    _ ≤ ∑ x : Fin r → Bool, (Fintype.piFinset fun _ : Fin j => Finset.univ.erase x).card := Finset.card_biUnion_le
    _ = 2 ^ r * (2 ^ r - 1) ^ j := by
        simp [Fintype.card_piFinset, Finset.card_erase_of_mem]
end QS
end

/-! ### Part Comb2 -/
section
namespace QS
open QuantumSun
variable {j : ℕ}

/-- Linear independence of sign vectors, in elementary form. -/
def Ind (T : Finset (Spins j)) : Prop :=
  ∀ c : Spins j → ℝ, (∀ s, ∑ σ ∈ T, c σ * sg σ s = 0) → ∀ σ ∈ T, c σ = 0

lemma sg_eq_iff (σ τ : Spins j) (s s' : Fin j) : sg σ s = sg τ s' ↔ σ s = τ s' := by
  unfold sg; cases σ s <;> cases τ s' <;> norm_num

lemma ind_of_gen {T : Finset (Spins j)} (h : Gen T) : Ind T := by
  classical
  intro c hc σ₀ h0
  obtain ⟨s, hs⟩ := h fun _ => true
  obtain ⟨s', hs'⟩ := h fun σ => if σ = σ₀ then false else true
  have h1 := hc s
  have h2 := hc s'
  rw [← Finset.add_sum_erase T _ h0] at h1 h2
  have h3 : ∑ σ ∈ T.erase σ₀, c σ * sg σ s = ∑ σ ∈ T.erase σ₀, c σ * sg σ s' := by
    refine Finset.sum_congr rfl fun σ hσ => ?_
    have h4 := hs σ (Finset.mem_of_mem_erase hσ)
    have h5 := hs' σ (Finset.mem_of_mem_erase hσ)
    simp only [Finset.ne_of_mem_erase hσ, if_false] at h5
    unfold sg; rw [h4, h5]
  have h6 : sg σ₀ s = 1 := by unfold sg; rw [hs σ₀ h0]; simp
  have h7 : sg σ₀ s' = -1 := by unfold sg; rw [hs' σ₀ h0]; simp
  rw [h6, h3] at h1
  rw [h7] at h2
  linarith

/-- Dual vectors of an independent set. -/
lemma exists_dual {T : Finset (Spins j)} (h : Ind T) :
    ∃ θ : Spins j → Fin j → ℝ, ∀ σ ∈ T, ∀ τ ∈ T, ∑ s, θ σ s * sg τ s = if σ = τ then 1 else 0 := by
  classical
  set f : (T → ℝ) →ₗ[ℝ] (Fin j → ℝ) := Fintype.linearCombination ℝ (fun σ : T => sg σ.1) with hf
  have hfa : ∀ c s, f c s = ∑ σ : T, c σ * sg σ.1 s := fun c s => by
    rw [hf, Fintype.linearCombination_apply, Finset.sum_apply]; rfl
  have hker : LinearMap.ker f = ⊥ := by
    rw [LinearMap.ker_eq_bot']
    intro c hc
    funext σ
    have h1 := h (fun σ => if h : σ ∈ T then c ⟨σ, h⟩ else 0) (fun s => by
      have h2 := congrFun hc s
      rw [hfa] at h2
      rw [← Finset.sum_coe_sort]
      simpa using h2) σ.1 σ.2
    simpa using h1
  obtain ⟨g, hg⟩ := LinearMap.exists_leftInverse_of_injective f hker
  refine ⟨fun σ s => if h : σ ∈ T then g (Pi.single s 1) ⟨σ, h⟩ else 0, fun σ hσ τ hτ => ?_⟩
  simp only [hσ, dite_true]
  have h3 : f (Pi.single ⟨τ, hτ⟩ 1) = sg τ := by
    funext s
    rw [hfa, Finset.sum_eq_single ⟨τ, hτ⟩]
    · simp
    · intro ρ _ hρ; simp [hρ]
    · intro h; exact absurd (Finset.mem_univ _) h
  have h4 := congrFun (LinearMap.congr_fun hg (Pi.single ⟨τ, hτ⟩ 1)) ⟨σ, hσ⟩
  simp only [LinearMap.comp_apply, LinearMap.id_apply] at h4
  rw [h3, LinearMap.pi_apply_eq_sum_univ g (sg τ), Finset.sum_apply] at h4
  have h5 : ∀ s, g (Pi.single s 1) ⟨σ, hσ⟩ * sg τ s = (sg τ s • g fun i => if s = i then 1 else 0) ⟨σ, hσ⟩ := fun s => by
    have : (Pi.single s (1:ℝ) : Fin j → ℝ) = fun i => if s = i then 1 else 0 := by
      funext i; simp [Pi.single_apply, eq_comm]
    rw [this, Pi.smul_apply, smul_eq_mul, mul_comm]
  rw [Finset.sum_congr rfl fun s _ => h5 s, h4, Pi.single_apply]
  simp [Subtype.ext_iff]

lemma spinSum_shift {T : Finset (Spins j)} {θ : Spins j → Fin j → ℝ}
    (hθ : ∀ σ ∈ T, ∀ τ ∈ T, ∑ s, θ σ s * sg τ s = if σ = τ then 1 else 0) (x : Spins j → ℝ) (h : Fin j → ℝ)
    {τ : Spins j} (hτ : τ ∈ T) :
    spinSum τ (h + fun s => ∑ σ ∈ T, x σ * θ σ s) = spinSum τ h + x τ := by
  classical
  rw [spinSum_eq, spinSum_eq]
  simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib]
  congr 1
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  have h1 : ∀ σ ∈ T, ∑ s, sg τ s * (x σ * θ σ s) = x σ * if σ = τ then 1 else 0 := fun σ hσ => by
    rw [← hθ σ hσ τ hτ, Finset.mul_sum]
    exact Finset.sum_congr rfl fun s _ => by ring
  rw [Finset.sum_congr rfl h1]
  simp [hτ]
end QS
end

/-! ### Part Comb3 -/
section
namespace QS
open QuantumSun
variable {j : ℕ}

lemma sub_Fn (T : Finset (Spins j)) : T ⊆ Fn T := fun τ hτ => mem_Fn.2 fun _ _ h => h τ hτ

lemma sg_pm (σ : Spins j) (s : Fin j) : sg σ s = 1 ∨ sg σ s = -1 := by
  unfold sg; cases σ s <;> simp

/-- A sign vector in the span of a generic set belongs to the set, up to sign. -/
lemma gen_span {R : Finset (Spins j)} (hg : Gen R) {τ : Spins j} {c : Spins j → ℝ}
    (hc : ∀ s, sg τ s = ∑ σ ∈ R, c σ * sg σ s) {s0 : Fin j} (h0 : ∀ σ ∈ R, σ s0 = true) (hτ : τ s0 = true) : τ ∈ R := by
  classical
  have key : ∀ x : Spins j → Bool, (∑ σ ∈ R, c σ * (if x σ then 1 else -1)) = 1 ∨
      (∑ σ ∈ R, c σ * (if x σ then 1 else -1)) = -1 := fun x => by
    obtain ⟨s, hs⟩ := hg x
    have h1 : ∑ σ ∈ R, c σ * (if x σ then (1:ℝ) else -1) = sg τ s := by
      rw [hc s]
      refine Finset.sum_congr rfl fun σ hσ => ?_
      unfold sg; rw [hs σ hσ]
    rw [h1]; exact sg_pm τ s
  have habs : ∀ σ, c σ * (if decide (0 ≤ c σ) then (1:ℝ) else -1) = |c σ| := fun σ => by
    by_cases h : 0 ≤ c σ
    · simp [h, abs_of_nonneg h]
    · simp [h, abs_of_neg (not_le.1 h)]
  have h1 : ∑ σ ∈ R, |c σ| = 1 := by
    have h2 := key fun σ => decide (0 ≤ c σ)
    simp only [habs] at h2
    rcases h2 with h2 | h2
    · exact h2
    · have : 0 ≤ ∑ σ ∈ R, |c σ| := Finset.sum_nonneg fun _ _ => abs_nonneg _
      linarith
  obtain ⟨σ₀, hσ₀, hne⟩ : ∃ σ₀ ∈ R, c σ₀ ≠ 0 := by
    by_contra h
    push Not at h
    rw [Finset.sum_eq_zero fun σ hσ => by rw [h σ hσ, abs_zero]] at h1
    exact zero_ne_one h1
  have h3 := key fun σ => if σ = σ₀ then !decide (0 ≤ c σ) else decide (0 ≤ c σ)
  rw [← Finset.add_sum_erase R _ hσ₀] at h3 h1
  have h4 : ∑ σ ∈ R.erase σ₀, c σ * (if (if σ = σ₀ then !decide (0 ≤ c σ) else decide (0 ≤ c σ)) then (1:ℝ) else -1) =
      ∑ σ ∈ R.erase σ₀, |c σ| := by
    refine Finset.sum_congr rfl fun σ hσ => ?_
    simp only [Finset.ne_of_mem_erase hσ, if_false]
    exact habs σ
  have h5 : c σ₀ * (if (if σ₀ = σ₀ then !decide (0 ≤ c σ₀) else decide (0 ≤ c σ₀)) then (1:ℝ) else -1) = -|c σ₀| := by
    by_cases h : 0 ≤ c σ₀
    · simp [h, abs_of_nonneg h]
    · simp [h, abs_of_neg (not_le.1 h)]
  rw [h4, h5] at h3
  have hpos : 0 < |c σ₀| := abs_pos.2 hne
  have hS : 0 ≤ ∑ σ ∈ R.erase σ₀, |c σ| := Finset.sum_nonneg fun _ _ => abs_nonneg _
  have h6 : ∑ σ ∈ R.erase σ₀, |c σ| = 0 := by rcases h3 with h3 | h3 <;> linarith
  have h7 : ∀ σ ∈ R.erase σ₀, c σ = 0 := fun σ hσ =>
    abs_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun _ _ => abs_nonneg _).1 h6 σ hσ)
  have h8 : ∀ s, sg τ s = c σ₀ * sg σ₀ s := fun s => by
    rw [hc s, ← Finset.add_sum_erase R _ hσ₀, Finset.sum_eq_zero fun σ hσ => by rw [h7 σ hσ, zero_mul], add_zero]
  have h9 : c σ₀ = 1 := by
    have h10 := h8 s0
    have a1 : sg τ s0 = 1 := by unfold sg; rw [hτ]; simp
    have a2 : sg σ₀ s0 = 1 := by unfold sg; rw [h0 σ₀ hσ₀]; simp
    rw [a1, a2] at h10; linarith
  have h11 : τ = σ₀ := by
    funext s
    have := h8 s
    rw [h9, one_mul, sg_eq_iff] at this
    exact this
  rw [h11]; exact hσ₀

/-- Every nongeneric set is determined, up to finitely many choices, by an independent nongeneric subset. -/
lemma exists_core {T : Finset (Spins j)} (hT : ¬ Gen T) {s0 : Fin j} (h0 : ∀ σ ∈ T, σ s0 = true) :
    ∃ R ⊆ T, Ind R ∧ ¬ Gen R ∧ T ⊆ Fn R := by
  classical
  have hne : (T.powerset.filter Ind).Nonempty :=
    ⟨∅, Finset.mem_filter.2 ⟨Finset.empty_mem_powerset _, fun c _ σ hσ => absurd hσ (Finset.notMem_empty _)⟩⟩
  obtain ⟨R, hR, hmax⟩ := Finset.exists_max_image _ Finset.card hne
  obtain ⟨hRT, hRi⟩ := Finset.mem_filter.1 hR
  rw [Finset.mem_powerset] at hRT
  have hrep : ∀ τ ∈ T, τ ∉ R → ∃ c : Spins j → ℝ, ∀ s, sg τ s = ∑ σ ∈ R, c σ * sg σ s := by
    intro τ hτ hτR
    have h1 : ¬ Ind (insert τ R) := fun h => by
      have h2 := hmax _ (Finset.mem_filter.2 ⟨Finset.mem_powerset.2 (Finset.insert_subset hτ hRT), h⟩)
      rw [Finset.card_insert_of_notMem hτR] at h2; omega
    unfold Ind at h1
    push Not at h1
    obtain ⟨c, hc, σ₁, hσ₁, hne1⟩ := h1
    simp only [Finset.sum_insert hτR] at hc
    have h3 : c τ ≠ 0 := fun h4 => by
      simp only [h4, zero_mul, zero_add] at hc
      rcases Finset.mem_insert.1 hσ₁ with rfl | h5
      · exact hne1 h4
      · exact hne1 (hRi c hc σ₁ h5)
    refine ⟨fun σ => -c σ / c τ, fun s => ?_⟩
    have h6 : ∑ σ ∈ R, -c σ / c τ * sg σ s = -(∑ σ ∈ R, c σ * sg σ s) / c τ := by
      rw [← Finset.sum_neg_distrib, Finset.sum_div]
      exact Finset.sum_congr rfl fun σ _ => by ring
    rw [h6, eq_div_iff h3]
    linarith [hc s]
  refine ⟨R, hRT, hRi, fun hg => ?_, fun τ hτ => ?_⟩
  · by_cases hEq : T ⊆ R
    · exact hT (Finset.Subset.antisymm hRT hEq ▸ hg)
    · obtain ⟨τ, hτ, hτR⟩ := Finset.not_subset.1 hEq
      obtain ⟨c, hc⟩ := hrep τ hτ hτR
      exact hτR (gen_span hg hc (fun σ hσ => h0 σ (hRT hσ)) (h0 τ hτ))
  · by_cases hτR : τ ∈ R
    · exact sub_Fn R hτR
    · obtain ⟨c, hc⟩ := hrep τ hτ hτR
      refine mem_Fn.2 fun s s' h => ?_
      rw [← sg_eq_iff, hc s, hc s']
      refine Finset.sum_congr rfl fun σ hσ => ?_
      rw [(sg_eq_iff σ σ s s').2 (h σ hσ)]
end QS
end

/-! ### Part FarZeros -/
section
open Metric
namespace QS

lemma one_sub_div_mem_slitPlane {z ζ : ℂ} {R : ℝ} (hz : ‖z‖ < R) (hζ : R ≤ ‖ζ‖) :
    1 - z / ζ ∈ Complex.slitPlane := by
  have hpos : 0 < ‖ζ‖ := (norm_nonneg z).trans_lt (hz.trans_le hζ)
  have h1 : ‖z / ζ‖ < 1 := by rw [norm_div, div_lt_one hpos]; exact hz.trans_le hζ
  left
  have := (Complex.abs_re_le_norm (z / ζ)).trans_lt h1
  have := (abs_lt.1 this).2
  simp only [Complex.sub_re, Complex.one_re]; linarith

lemma differentiableOn_sum_log (R : ℝ) (F : Multiset ℂ) (hF : ∀ ζ ∈ F, R ≤ ‖ζ‖) :
    DifferentiableOn ℂ (fun z => (F.map fun ζ => Complex.log (1 - z / ζ)).sum) (ball 0 R) := by
  induction F using Multiset.induction_on with
  | empty => simp
  | cons a F ih =>
    simp only [Multiset.map_cons, Multiset.sum_cons]
    refine DifferentiableOn.add ?_ (ih fun ζ h => hF ζ (Multiset.mem_cons_of_mem h))
    refine DifferentiableOn.clog (by fun_prop) fun z hz => ?_
    exact one_sub_div_mem_slitPlane (mem_ball_zero_iff.1 hz) (hF a (Multiset.mem_cons_self a F))

lemma exp_sum_log (R : ℝ) (F : Multiset ℂ) (hF : ∀ ζ ∈ F, R ≤ ‖ζ‖) {z : ℂ} (hz : ‖z‖ < R) :
    Complex.exp (F.map fun ζ => Complex.log (1 - z / ζ)).sum = (F.map fun ζ => 1 - z / ζ).prod := by
  induction F using Multiset.induction_on with
  | empty => simp
  | cons a F ih =>
    simp only [Multiset.map_cons, Multiset.sum_cons, Multiset.prod_cons]
    rw [Complex.exp_add, ih fun ζ h => hF ζ (Multiset.mem_cons_of_mem h), Complex.exp_log
      (Complex.slitPlane_ne_zero (one_sub_div_mem_slitPlane hz (hF a (Multiset.mem_cons_self a F))))]

theorem far_lower (F : Multiset ℂ) (R Γ : ℝ) (hR : 2 < R) (hΓ : 0 < Γ) (hF : ∀ ζ ∈ F, R ≤ ‖ζ‖)
    (hb : ∀ z : ℂ, ‖z‖ < R → ‖(F.map fun ζ => 1 - z / ζ).prod‖ ≤ Real.exp Γ) (s : ℂ)
    (hs : ‖s‖ ≤ 2) :
    Real.exp (-(4 * Γ / (R - 2))) ≤ ‖(F.map fun ζ => 1 - s / ζ).prod‖ := by
  have hsR : ‖s‖ < R := hs.trans_lt hR
  have hre : ∀ z : ℂ, ‖z‖ < R → ‖(F.map fun ζ => 1 - z / ζ).prod‖ =
      Real.exp ((F.map fun ζ => Complex.log (1 - z / ζ)).sum).re := fun z hz => by
    rw [← exp_sum_log R F hF hz, Complex.norm_exp]
  have key := Complex.borelCaratheodory_zero (f := fun z => (F.map fun ζ => Complex.log (1 - z / ζ)).sum)
    (M := Γ) (R := R) (z := s) hΓ (differentiableOn_sum_log R F hF)
    (fun z hz => by
      have h := hb z (mem_ball_zero_iff.1 hz)
      rw [hre z (mem_ball_zero_iff.1 hz)] at h
      exact Real.exp_le_exp.1 h) (by linarith) (mem_ball_zero_iff.2 hsR) (by simp)
  rw [hre s hsR]
  refine Real.exp_le_exp.2 ?_
  have h1 : 2 * Γ * ‖s‖ / (R - ‖s‖) ≤ 4 * Γ / (R - 2) :=
    div_le_div₀ (by positivity) (by nlinarith) (by linarith) (by linarith)
  have h2 := (abs_le.1 ((Complex.abs_re_le_norm _).trans key)).1
  linarith
end QS
end

/-! ### Part NearCount -/
section
open Metric
namespace QS

lemma pow_card_le_prod (A : Multiset ℂ) {ρ R : ℝ} (hρ : 0 < ρ) (hc : 1 ≤ ρ / R - 1)
    (hA : ∀ ζ ∈ A, ζ ≠ 0 ∧ ‖ζ‖ ≤ R) {z : ℂ} (hz : ‖z‖ = ρ) :
    (ρ / R - 1) ^ Multiset.card A ≤ ‖(A.map fun ζ => 1 - z / ζ).prod‖ := by
  induction A using Multiset.induction_on with
  | empty => simp
  | cons a A ih =>
    obtain ⟨h0, h1⟩ := hA a (Multiset.mem_cons_self a A)
    rw [Multiset.card_cons, Multiset.map_cons, Multiset.prod_cons, norm_mul, pow_succ, mul_comm]
    have h2 : ρ / R - 1 ≤ ‖1 - z / a‖ := by
      have h3 : ρ / R ≤ ‖z / a‖ := by
        rw [norm_div, hz]; exact div_le_div_of_nonneg_left hρ.le (norm_pos_iff.2 h0) h1
      have h4 := norm_sub_norm_le (z / a) 1
      rw [norm_one, norm_sub_rev] at h4
      linarith
    exact mul_le_mul h2 (ih fun ζ h => hA ζ (Multiset.mem_cons_of_mem h)) (by positivity)
      (norm_nonneg _)

theorem near_far (A F : Multiset ℂ) {ρ R Γ : ℝ} (hρ : 0 < ρ) (hc : 1 ≤ ρ / R - 1)
    (hA : ∀ ζ ∈ A, ζ ≠ 0 ∧ ‖ζ‖ ≤ R)
    (hb : ∀ z : ℂ, ‖z‖ ≤ ρ →
      ‖(A.map fun ζ => 1 - z / ζ).prod‖ * ‖(F.map fun ζ => 1 - z / ζ).prod‖ ≤ Real.exp Γ) :
    (∀ z : ℂ, ‖z‖ ≤ ρ → ‖(F.map fun ζ => 1 - z / ζ).prod‖ ≤ Real.exp Γ) ∧
      Multiset.card A * Real.log (ρ / R - 1) ≤ Γ := by
  set c := ρ / R - 1 with hcdef
  have hcp : 0 < c := by linarith
  have hdiff : Differentiable ℂ fun z : ℂ => (F.map fun ζ => 1 - z / ζ).prod := by
    clear hb
    induction F using Multiset.induction_on with
    | empty => simp
    | cons a F ih => simp only [Multiset.map_cons, Multiset.prod_cons]; exact (by fun_prop : Differentiable ℂ fun z : ℂ => 1 - z / a).mul ih
  have hsph : ∀ z ∈ frontier (ball (0:ℂ) ρ),
      ‖(F.map fun ζ => 1 - z / ζ).prod‖ ≤ Real.exp Γ / c ^ Multiset.card A := fun z hz => by
    rw [frontier_ball (0:ℂ) hρ.ne', mem_sphere_zero_iff_norm] at hz
    rw [le_div_iff₀ (by positivity), mul_comm]
    exact (mul_le_mul_of_nonneg_right (pow_card_le_prod A hρ hc hA hz) (norm_nonneg _)).trans
      (hb z hz.le)
  have hall : ∀ z : ℂ, ‖z‖ ≤ ρ →
      ‖(F.map fun ζ => 1 - z / ζ).prod‖ ≤ Real.exp Γ / c ^ Multiset.card A := fun z hz =>
    Complex.norm_le_of_forall_mem_frontier_norm_le isBounded_ball hdiff.diffContOnCl hsph
      (by rw [closure_ball (0:ℂ) hρ.ne', mem_closedBall_zero_iff]; exact hz)
  refine ⟨fun z hz => (hall z hz).trans (div_le_self (Real.exp_pos Γ).le (one_le_pow₀ hc)), ?_⟩
  have h0 := hall 0 (by simpa using hρ.le)
  simp only [zero_div, sub_zero, Multiset.map_const', Multiset.prod_replicate, one_pow, norm_one] at h0
  rw [le_div_iff₀ (by positivity), one_mul] at h0
  have := Real.log_le_log (by positivity) h0
  rwa [Real.log_pow, Real.log_exp] at this
end QS
end

/-! ### Part LemmaJ -/
section
open Metric MeasureTheory
namespace QS

/-- `(log (1/x))_+`, with value `∞` at `x = 0`. -/
noncomputable def elog (x : ℝ) : ENNReal := if x = 0 then ⊤ else ENNReal.ofReal (-Real.log x)

lemma elog_mul_le (x y : ℝ) : elog (x * y) ≤ elog x + elog y := by
  unfold elog
  by_cases hx : x = 0
  · simp [hx]
  by_cases hy : y = 0
  · simp [hy]
  rw [ite_eq_right hx, ite_eq_right hy, ite_eq_right (mul_ne_zero hx hy), Real.log_mul hx hy, neg_add]
  exact ENNReal.ofReal_add_le

lemma elog_anti {x y : ℝ} (hx : 0 ≤ x) (hxy : x ≤ y) : elog y ≤ elog x := by
  unfold elog
  by_cases h : x = 0
  · simp [h]
  have hx' : 0 < x := lt_of_le_of_ne hx (Ne.symm h)
  rw [ite_eq_right h, ite_eq_right (hx'.trans_le hxy).ne']
  exact ENNReal.ofReal_le_ofReal (neg_le_neg (Real.log_le_log hx' hxy))

lemma measurable_elog : Measurable elog := by
  unfold elog
  exact Measurable.ite (measurableSet_singleton 0) measurable_const
    (Real.measurable_log.neg.ennreal_ofReal)

lemma elog_multiset (F : Multiset ℂ) (z : ℂ) :
    elog ‖(F.map fun ζ => 1 - z / ζ).prod‖ ≤ (F.map fun ζ => elog ‖1 - z / ζ‖).sum := by
  induction F using Multiset.induction_on with
  | empty => simp [elog]
  | cons a F ih =>
    simp only [Multiset.map_cons, Multiset.prod_cons, Multiset.sum_cons, norm_mul]
    exact (elog_mul_le _ _).trans (by gcongr)

lemma lintegral_neg_log : ∫⁻ u : ℝ, ENNReal.ofReal (-Real.log u) = 2 := by
  have h1 : ∫⁻ u : ℝ, ENNReal.ofReal (-Real.log u) =
      ∫⁻ u in Set.Ioc (-1:ℝ) 1, ENNReal.ofReal (-Real.log u) := by
    rw [← lintegral_indicator measurableSet_Ioc]
    refine lintegral_congr_ae ?_
    filter_upwards [compl_mem_ae_iff.2 (measure_singleton (-1:ℝ))] with u hu
    by_cases h : u ∈ Set.Ioc (-1:ℝ) 1
    · simp [h]
    · rw [Set.indicator_of_notMem h, ENNReal.ofReal_eq_zero, neg_nonpos, ← Real.log_abs]
      refine Real.log_nonneg ?_
      by_contra h2
      have h3 := abs_lt.1 (not_le.1 h2)
      exact h ⟨h3.1, h3.2.le⟩
  have hint : IntegrableOn (fun u : ℝ => -Real.log u) (Set.Ioc (-1:ℝ) 1) :=
    ((intervalIntegrable_iff_integrableOn_Ioc_of_le (by norm_num)).1
      intervalIntegral.intervalIntegrable_log').neg
  have hnn : 0 ≤ᵐ[volume.restrict (Set.Ioc (-1:ℝ) 1)] fun u : ℝ => -Real.log u := by
    refine (ae_restrict_iff' measurableSet_Ioc).2 (Filter.Eventually.of_forall fun u hu => ?_)
    have : |u| ≤ 1 := abs_le.2 ⟨hu.1.le, hu.2⟩
    simp only [Pi.zero_apply, neg_nonneg]
    rw [← Real.log_abs]; exact Real.log_nonpos (abs_nonneg u) this
  rw [h1, ← ofReal_integral_eq_lintegral_ofReal hint hnn, integral_neg,
    ← intervalIntegral.integral_of_le (by norm_num : (-1:ℝ) ≤ 1), integral_log]
  norm_num

lemma lintegral_neg_log_scaled (K : ℝ) (hK : 0 < K) (x : ℝ) :
    ∫⁻ s : ℝ, ENNReal.ofReal (-Real.log (K * (s - x))) = ENNReal.ofReal (2 / K) := by
  have h1 := lintegral_sub_right_eq_self (μ := (volume : Measure ℝ))
    (fun s => ENNReal.ofReal (-Real.log (K * s))) x
  rw [h1]
  have hm : Measurable fun u : ℝ => ENNReal.ofReal (-Real.log u) :=
    Real.measurable_log.neg.ennreal_ofReal
  have h2 : ∫⁻ s : ℝ, ENNReal.ofReal (-Real.log (K * s)) =
      ∫⁻ u, ENNReal.ofReal (-Real.log u) ∂(Measure.map (K * ·) volume) :=
    (lintegral_map hm (measurable_const_mul K)).symm
  rw [h2, Real.map_volume_mul_left hK.ne', lintegral_smul_measure, lintegral_neg_log,
    abs_of_pos (inv_pos.2 hK), smul_eq_mul, ← ENNReal.ofReal_ofNat 2,
    ← ENNReal.ofReal_mul (inv_pos.2 hK).le]
  congr 1; field_simp

lemma elog_factor_le (K : ℕ) (hK : 1 ≤ K) {ζ : ℂ} (hζ : ζ ≠ 0) {s : ℝ} (hs : s ∈ Set.Icc (1:ℝ) (1 + 1 / K))
    (hne : s ≠ ζ.re) : elog ‖1 - (s:ℂ) / ζ‖ ≤
      ENNReal.ofReal (Real.log 4 + Real.log K) + ENNReal.ofReal (-Real.log (K * (s - ζ.re))) := by
  have hK' : (1:ℝ) ≤ K := by exact_mod_cast hK
  have hlK : 0 ≤ Real.log K := Real.log_nonneg hK'
  have hz : 0 < ‖ζ‖ := norm_pos_iff.2 hζ
  have hs2 : s ≤ 2 := hs.2.trans (by have := (div_le_one (by linarith : (0:ℝ) < K)).2 hK'; linarith)
  have hsn : ‖(s:ℂ)‖ = s := by rw [Complex.norm_real, Real.norm_of_nonneg (by linarith [hs.1])]
  by_cases h4 : 4 ≤ ‖ζ‖
  · have h1 : (1:ℝ) / 4 ≤ ‖1 - (s:ℂ) / ζ‖ := by
      have h2 := norm_sub_norm_le (1:ℂ) ((s:ℂ) / ζ)
      rw [norm_one, norm_div, hsn] at h2
      have h3 : s / ‖ζ‖ ≤ 1 / 2 := by rw [div_le_iff₀ hz]; linarith
      linarith
    refine (elog_anti (by norm_num) h1).trans (le_add_right ?_)
    rw [elog, ite_eq_right (by norm_num)]
    refine ENNReal.ofReal_le_ofReal ?_
    rw [one_div, Real.log_inv]; linarith
  · have hd : 0 < |s - ζ.re| := abs_pos.2 (sub_ne_zero.2 hne)
    have h1 : |s - ζ.re| / 4 ≤ ‖1 - (s:ℂ) / ζ‖ := by
      have h2 : (1:ℂ) - (s:ℂ) / ζ = (ζ - s) / ζ := by field_simp
      rw [h2, norm_div]
      have h3 : |s - ζ.re| ≤ ‖ζ - s‖ := by
        have := Complex.abs_re_le_norm (ζ - s)
        rwa [Complex.sub_re, Complex.ofReal_re, abs_sub_comm] at this
      exact div_le_div₀ (norm_nonneg _) h3 hz (by linarith)
    refine (elog_anti (by positivity) h1).trans ?_
    rw [elog, ite_eq_right (by positivity)]
    refine le_trans (ENNReal.ofReal_le_ofReal (le_of_eq ?_)) ENNReal.ofReal_add_le
    rw [Real.log_div hd.ne' (by norm_num), Real.log_abs,
      Real.log_mul (by positivity) (sub_ne_zero.2 hne)]
    ring

lemma avg_factor (K : ℕ) (hK : 1 ≤ K) {ζ : ℂ} (hζ : ζ ≠ 0) :
    (K : ENNReal) * ∫⁻ s in Set.Icc (1:ℝ) (1 + 1 / K), elog ‖1 - (s:ℂ) / ζ‖ ≤
      ENNReal.ofReal (Real.log 4 + Real.log K + 2) := by
  have hK' : (0:ℝ) < K := by exact_mod_cast hK
  have hlK : 0 ≤ Real.log K := Real.log_nonneg (by exact_mod_cast hK)
  have hl4 : 0 ≤ Real.log 4 := Real.log_nonneg (by norm_num)
  have h1 : ∫⁻ s in Set.Icc (1:ℝ) (1 + 1 / K), elog ‖1 - (s:ℂ) / ζ‖ ≤
      ENNReal.ofReal (Real.log 4 + Real.log K) * ENNReal.ofReal (1 / K) + ENNReal.ofReal (2 / K) := by
    calc _ ≤ ∫⁻ s in Set.Icc (1:ℝ) (1 + 1 / K), (ENNReal.ofReal (Real.log 4 + Real.log K) +
          ENNReal.ofReal (-Real.log (K * (s - ζ.re)))) := by
          refine lintegral_mono_ae ?_
          filter_upwards [ae_restrict_mem measurableSet_Icc,
            ae_restrict_of_ae (compl_mem_ae_iff.2 (measure_singleton ζ.re))] with s hs hne
          exact elog_factor_le K hK hζ hs hne
      _ ≤ _ := by
          rw [lintegral_add_left measurable_const, lintegral_const, Measure.restrict_apply_univ,
            Real.volume_Icc, show (1:ℝ) + 1 / K - 1 = 1 / K by ring]
          gcongr
          exact (setLIntegral_le_lintegral _ _).trans (lintegral_neg_log_scaled K hK' ζ.re).le
  refine (mul_le_mul_right h1 _).trans (le_of_eq ?_)
  rw [← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul (by positivity),
    ← ENNReal.ofReal_add (by positivity) (by positivity), ← ENNReal.ofReal_mul hK'.le]
  congr 1; field_simp
end QS
end

/-! ### Part Cube -/
section
open MeasureTheory
namespace QS
open QuantumSun

lemma piU_eq (K : ℕ) : piU K = volume.restrict (Set.univ.pi fun _ : Fin K => Set.Icc (-(1 / 2) : ℝ) (1 / 2)) := by
  rw [volume_pi, Measure.restrict_pi_pi]; rfl

lemma measurableSet_cube (K : ℕ) :
    MeasurableSet (Set.univ.pi fun _ : Fin K => Set.Icc (-(1 / 2) : ℝ) (1 / 2)) :=
  MeasurableSet.univ_pi fun _ => measurableSet_Icc

lemma ae_cube (K : ℕ) : ∀ᵐ g ∂piU K, ∀ s, |g s| ≤ 1 / 2 := by
  rw [piU_eq]
  filter_upwards [ae_restrict_mem (measurableSet_cube K)] with g hg s
  have := hg s (Set.mem_univ s)
  exact abs_le.2 ⟨by linarith [this.1], this.2⟩

lemma cube_scale {K : ℕ} {φ : (Fin K → ℝ) → ENNReal} (hφ : Measurable φ) {s : ℝ} (hs : 1 ≤ s) :
    ∫⁻ g, φ g ∂piU K ≤ ENNReal.ofReal (s ^ K) * ∫⁻ g, φ (s • g) ∂piU K := by
  have hs0 : 0 < s := by linarith
  set Q := Set.univ.pi fun _ : Fin K => Set.Icc (-(1 / 2) : ℝ) (1 / 2) with hQ
  have hQm : MeasurableSet Q := measurableSet_cube K
  have hF : Measurable (Q.indicator φ) := hφ.indicator hQm
  have h1 : ∫⁻ g, Q.indicator φ (s • g) = ENNReal.ofReal |(s ^ K)⁻¹| * ∫⁻ g, Q.indicator φ g := by
    rw [← lintegral_map hF (measurable_const_smul s), Measure.map_addHaar_smul _ hs0.ne',
      lintegral_smul_measure]
    simp
  have h2 : ∫⁻ g, Q.indicator φ (s • g) ≤ ∫⁻ g, Q.indicator (fun g => φ (s • g)) g := by
    refine lintegral_mono fun g => ?_
    by_cases h : s • g ∈ Q
    · have h' : g ∈ Q := by
        intro i hi
        have h3 := h i hi
        simp only [Pi.smul_apply, smul_eq_mul, Set.mem_Icc] at h3 ⊢
        constructor
        · by_contra h4
          have h5 := not_le.1 h4
          nlinarith [h3.1]
        · by_contra h4
          have h5 := not_le.1 h4
          nlinarith [h3.2]
      rw [Set.indicator_of_mem h, Set.indicator_of_mem h']
    · rw [Set.indicator_of_notMem h]; exact bot_le
  rw [h1] at h2
  rw [piU_eq, ← lintegral_indicator hQm, ← lintegral_indicator hQm]
  have hp : 0 < s ^ K := pow_pos hs0 K
  calc ∫⁻ g, Q.indicator φ g = ENNReal.ofReal (s ^ K) * (ENNReal.ofReal |(s ^ K)⁻¹| * ∫⁻ g, Q.indicator φ g) := by
        rw [← mul_assoc, ← ENNReal.ofReal_mul hp.le, abs_of_pos (inv_pos.2 hp), mul_inv_cancel₀ hp.ne',
          ENNReal.ofReal_one, one_mul]
    _ ≤ _ := by gcongr

/-- Averaging over a ray costs at most a factor `e`. -/
theorem cube_avg {K : ℕ} (hK : 1 ≤ K) {φ : (Fin K → ℝ) → ENNReal} (hφ : Measurable φ) :
    ∫⁻ g, φ g ∂piU K ≤ ENNReal.ofReal (Real.exp 1) *
      ∫⁻ g, ((K : ENNReal) * ∫⁻ s in Set.Icc (1:ℝ) (1 + 1 / K), φ (s • g)) ∂piU K := by
  have hK0 : (0:ℝ) < K := by exact_mod_cast hK
  have hm : Measurable (Function.uncurry fun (g : Fin K → ℝ) (s : ℝ) => φ (s • g)) :=
    hφ.comp (by fun_prop)
  have hvol : (K : ENNReal) * volume (Set.Icc (1:ℝ) (1 + 1 / K)) = 1 := by
    rw [Real.volume_Icc, ← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul hK0.le]
    have : (K:ℝ) * (1 + 1 / K - 1) = 1 := by field_simp; ring
    rw [this, ENNReal.ofReal_one]
  rw [lintegral_const_mul _ hm.lintegral_prod_right, lintegral_lintegral_swap hm.aemeasurable]
  calc ∫⁻ g, φ g ∂piU K = (K : ENNReal) * ∫⁻ _ in Set.Icc (1:ℝ) (1 + 1 / K), ∫⁻ g, φ g ∂piU K := by
        rw [lintegral_const, Measure.restrict_apply_univ, mul_left_comm, hvol, mul_one]
    _ ≤ (K : ENNReal) * ∫⁻ s in Set.Icc (1:ℝ) (1 + 1 / K),
          ENNReal.ofReal (Real.exp 1) * ∫⁻ g, φ (s • g) ∂piU K := by
        refine mul_le_mul_right (setLIntegral_mono' measurableSet_Icc fun s hs => ?_) _
        refine (cube_scale hφ hs.1).trans ?_
        gcongr
        calc s ^ K ≤ (Real.exp (1 / K)) ^ K := by
              refine pow_le_pow_left₀ (by linarith [hs.1]) (hs.2.trans ?_) K
              linarith [Real.add_one_le_exp (1 / (K:ℝ))]
          _ = Real.exp 1 := by rw [← Real.exp_nat_mul]; congr 1; field_simp
    _ = _ := by
        rw [lintegral_const_mul _ (hm.lintegral_prod_left)]
        ring
end QS
end

/-! ### Part Shift -/
section
open MeasureTheory
namespace QS
open QuantumSun

lemma vol_shift_one (a : ℝ) : volume {x : ℝ | x + a ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2)} ≤ 1 := by
  have h : {x : ℝ | x + a ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2)} ⊆ Set.Icc (-(1 / 2) - a) (1 / 2 - a) := fun x hx => by
    simp only [Set.mem_ofPred_eq, Set.mem_Icc] at hx ⊢
    exact ⟨by linarith [hx.1], by linarith [hx.2]⟩
  refine (measure_mono h).trans ?_
  rw [Real.volume_Icc, ← ENNReal.ofReal_one]
  exact ENNReal.ofReal_le_ofReal (by linarith)

lemma vol_shift_two (a : ℝ) :
    volume {x : ℝ | x + a ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2) ∧ x ∉ Set.Icc (-(1 / 2) : ℝ) (1 / 2)} ≤ ENNReal.ofReal |a| := by
  rcases le_total 0 a with ha | ha
  · have h : {x : ℝ | x + a ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2) ∧ x ∉ Set.Icc (-(1 / 2) : ℝ) (1 / 2)} ⊆
        Set.Icc (-(1 / 2) - a) (-(1 / 2)) := fun x hx => by
      simp only [Set.mem_ofPred_eq, Set.mem_Icc, not_and, not_le] at hx ⊢
      refine ⟨by linarith [hx.1.1], ?_⟩
      by_contra h1
      have := hx.2 (not_le.1 h1).le
      linarith [hx.1.2]
    refine (measure_mono h).trans ?_
    rw [Real.volume_Icc, abs_of_nonneg ha]
    exact ENNReal.ofReal_le_ofReal (by linarith)
  · have h : {x : ℝ | x + a ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2) ∧ x ∉ Set.Icc (-(1 / 2) : ℝ) (1 / 2)} ⊆
        Set.Icc (1 / 2) (1 / 2 - a) := fun x hx => by
      simp only [Set.mem_ofPred_eq, Set.mem_Icc, not_and, not_le] at hx ⊢
      exact ⟨(hx.2 (by linarith [hx.1.1])).le, by linarith [hx.1.2]⟩
    refine (measure_mono h).trans ?_
    rw [Real.volume_Icc, abs_of_nonpos ha]
    exact ENNReal.ofReal_le_ofReal (by linarith)

/-- Shifting the argument of a function with values in `[0,1]` on the cube. -/
theorem cube_shift {K : ℕ} {F : (Fin K → ℝ) → ENNReal} (hF : Measurable F) (h1 : ∀ h, F h ≤ 1) (v : Fin K → ℝ) :
    ∫⁻ h, F h ∂piU K ≤ ∫⁻ h, F (h + v) ∂piU K + ENNReal.ofReal (∑ s, |v s|) := by
  classical
  set Q := Set.univ.pi fun _ : Fin K => Set.Icc (-(1 / 2) : ℝ) (1 / 2) with hQ
  have hQm : MeasurableSet Q := measurableSet_cube K
  set W : Fin K → Set (Fin K → ℝ) := fun s => Set.univ.pi fun t => if t = s then
    {x : ℝ | x + v t ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2) ∧ x ∉ Set.Icc (-(1 / 2) : ℝ) (1 / 2)} else
    {x : ℝ | x + v t ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2)} with hW
  have mI : ∀ a : ℝ, MeasurableSet {x : ℝ | x + a ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2)} := fun a =>
    (measurable_add_const a) measurableSet_Icc
  have hWm : ∀ s, MeasurableSet (W s) := fun s => MeasurableSet.univ_pi fun t => by
    by_cases hts : t = s
    · simp only [hts, if_true]
      exact (mI (v s)).inter measurableSet_Icc.compl
    · simp only [hts, if_false]
      exact mI (v t)
  have hWv : ∀ s, volume (W s) ≤ ENNReal.ofReal |v s| := fun s => by
    rw [hW]; simp only
    rw [volume_pi_pi, ← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ s)]
    have h2 : ∏ t ∈ Finset.univ.erase s, volume (if t = s then
        {x : ℝ | x + v t ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2) ∧ x ∉ Set.Icc (-(1 / 2) : ℝ) (1 / 2)} else
        {x : ℝ | x + v t ∈ Set.Icc (-(1 / 2) : ℝ) (1 / 2)}) ≤ 1 := by
      refine Finset.prod_le_one' fun t ht => ?_
      rw [ite_eq_right (Finset.ne_of_mem_erase ht)]
      exact vol_shift_one _
    calc _ ≤ ENNReal.ofReal |v s| * 1 := by
          gcongr
          simp only [if_true]
          exact vol_shift_two _
      _ = _ := mul_one _
  rw [piU_eq, ← lintegral_indicator hQm, ← lintegral_indicator hQm,
    ← lintegral_add_right_eq_self (μ := (volume : Measure (Fin K → ℝ))) (Q.indicator F) v]
  calc ∫⁻ h, Q.indicator F (h + v) ≤ ∫⁻ h, (Q.indicator (fun h => F (h + v)) h + ∑ s, (W s).indicator 1 h) := by
        refine lintegral_mono fun h => ?_
        by_cases h2 : h + v ∈ Q
        · rw [Set.indicator_of_mem h2]
          by_cases h3 : h ∈ Q
          · rw [Set.indicator_of_mem h3]; exact le_self_add
          · have h4 : ∃ s, h s ∉ Set.Icc (-(1 / 2) : ℝ) (1 / 2) := by
              by_contra h5
              push Not at h5
              exact h3 fun s _ => h5 s
            obtain ⟨s, hs⟩ := h4
            have h6 : h ∈ W s := fun t _ => by
              by_cases hts : t = s
              · subst hts; simp only [if_true]; exact ⟨h2 t (Set.mem_univ t), hs⟩
              · simp only [hts, if_false]; exact h2 t (Set.mem_univ t)
            calc F (h + v) ≤ 1 := h1 _
              _ = (W s).indicator 1 h := by rw [Set.indicator_of_mem h6]; rfl
              _ ≤ ∑ s, (W s).indicator 1 h := Finset.single_le_sum (f := fun s => (W s).indicator (1 : (Fin K → ℝ) → ENNReal) h)
                  (fun _ _ => bot_le) (Finset.mem_univ s)
              _ ≤ _ := le_add_self
        · rw [Set.indicator_of_notMem h2]; exact bot_le
    _ = (∫⁻ h, Q.indicator (fun h => F (h + v)) h) + ∑ s, volume (W s) := by
        have hm : Measurable fun h : Fin K → ℝ => F (h + v) := hF.comp (measurable_add_const v)
        rw [lintegral_add_left (hm.indicator hQm), lintegral_finset_sum _ fun s _ => measurable_one.indicator (hWm s)]
        congr 1
        exact Finset.sum_congr rfl fun s _ => lintegral_indicator_one (hWm s)
    _ ≤ _ := by
        gcongr
        rw [ENNReal.ofReal_sum_of_nonneg fun s _ => abs_nonneg _]
        exact Finset.sum_le_sum fun s _ => hWv s
end QS
end

/-! ### Part Smooth -/
section
open MeasureTheory
namespace QS
open QuantumSun
variable {j : ℕ}

/-- The product of independent smoothings. -/
lemma lintegral_prod_smooth (T : Finset (Spins j)) (γ : Measure ℝ) [IsProbabilityMeasure γ] {G : Spins j → ℝ → ENNReal}
    (hG : ∀ σ, Measurable (G σ)) :
    ∫⁻ x : Spins j → ℝ, ∏ σ ∈ T, G σ (x σ) ∂(Measure.pi fun _ => γ) = ∏ σ ∈ T, ∫⁻ y, G σ y ∂γ := by
  have h := ProbabilityTheory.lintegral_prod_eq_prod_lintegral_of_indepFun T (fun σ (x : Spins j → ℝ) => G σ (x σ))
    (ProbabilityTheory.iIndepFun_pi (μ := fun _ : Spins j => γ) fun σ => (hG σ).aemeasurable)
    fun σ => (hG σ).comp (measurable_pi_apply σ)
  rw [h]
  refine Finset.prod_congr rfl fun σ _ => ?_
  exact (measurePreserving_eval (fun _ : Spins j => γ) σ).lintegral_comp (hG σ)
end QS
end

/-! ### Part Smooth2 -/
section
open MeasureTheory
namespace QS
open QuantumSun
variable {j : ℕ}

/-- The smoothing of `B`. -/
noncomputable def sm (γ : Measure ℝ) (B : ℝ → ENNReal) (y : ℝ) : ENNReal := ∫⁻ x, B (y + x) ∂γ

lemma smooth_bound {T : Finset (Spins j)} (θ : Spins j → Fin j → ℝ) (γ : Measure ℝ) [IsProbabilityMeasure γ] :
    ∫⁻ x : Spins j → ℝ, ENNReal.ofReal (∑ s, |∑ σ ∈ T, x σ * θ σ s|) ∂(Measure.pi fun _ => γ) ≤
      ENNReal.ofReal (∑ σ ∈ T, ∑ s, |θ σ s|) * ∫⁻ x, ENNReal.ofReal |x| ∂γ := by
  have hm : ∀ σ : Spins j, Measurable fun x : Spins j → ℝ => ENNReal.ofReal |x σ| := fun σ =>
    ((continuous_abs.comp (continuous_apply σ)).measurable : Measurable fun x : Spins j → ℝ => |x σ|).ennreal_ofReal
  calc _ ≤ ∫⁻ x : Spins j → ℝ, ∑ σ ∈ T, ENNReal.ofReal (∑ s, |θ σ s|) * ENNReal.ofReal |x σ| ∂(Measure.pi fun _ => γ) := by
        refine lintegral_mono fun x => ?_
        have h1 : ∑ s, |∑ σ ∈ T, x σ * θ σ s| ≤ ∑ σ ∈ T, (∑ s, |θ σ s|) * |x σ| := by
          calc _ ≤ ∑ s, ∑ σ ∈ T, |θ σ s| * |x σ| := by
                refine Finset.sum_le_sum fun s _ => (Finset.abs_sum_le_sum_abs _ _).trans (le_of_eq ?_)
                exact Finset.sum_congr rfl fun σ _ => by rw [abs_mul, mul_comm]
            _ = _ := by
                rw [Finset.sum_comm]
                exact Finset.sum_congr rfl fun σ _ => (Finset.sum_mul _ _ _).symm
        refine (ENNReal.ofReal_le_ofReal h1).trans (le_of_eq ?_)
        rw [ENNReal.ofReal_sum_of_nonneg fun σ _ => by positivity]
        exact Finset.sum_congr rfl fun σ _ => ENNReal.ofReal_mul (by positivity)
    _ = ∑ σ ∈ T, ENNReal.ofReal (∑ s, |θ σ s|) * ∫⁻ x, ENNReal.ofReal |x| ∂γ := by
        rw [lintegral_finset_sum _ fun σ _ => (hm σ).const_mul _]
        refine Finset.sum_congr rfl fun σ _ => ?_
        rw [lintegral_const_mul _ (hm σ)]
        congr 1
        exact (measurePreserving_eval (fun _ : Spins j => γ) σ).lintegral_comp
          (f := fun y => ENNReal.ofReal |y|) continuous_abs.measurable.ennreal_ofReal
    _ = _ := by
        rw [← Finset.sum_mul, ENNReal.ofReal_sum_of_nonneg fun σ _ => by positivity]

/-- Comparison of a product of values with the product of smoothed values. -/
theorem smooth_compare {T : Finset (Spins j)} (hT : Ind T) :
    ∃ D : ℝ, 0 ≤ D ∧ ∀ (γ : Measure ℝ) [IsProbabilityMeasure γ] (B : ℝ → ENNReal), Measurable B → (∀ x, B x ≤ 1) →
      (∫⁻ h, ∏ σ ∈ T, B (spinSum σ h) ∂piU j ≤
        ∫⁻ h, ∏ σ ∈ T, sm γ B (spinSum σ h) ∂piU j + ENNReal.ofReal D * ∫⁻ x, ENNReal.ofReal |x| ∂γ) ∧
      (∫⁻ h, ∏ σ ∈ T, sm γ B (spinSum σ h) ∂piU j ≤
        ∫⁻ h, ∏ σ ∈ T, B (spinSum σ h) ∂piU j + ENNReal.ofReal D * ∫⁻ x, ENNReal.ofReal |x| ∂γ) := by
  obtain ⟨θ, hθ⟩ := exists_dual hT
  refine ⟨∑ σ ∈ T, ∑ s, |θ σ s|, by positivity, fun γ _ B hB hB1 => ?_⟩
  set v : (Spins j → ℝ) → Fin j → ℝ := fun x s => ∑ σ ∈ T, x σ * θ σ s with hv
  set F : (Fin j → ℝ) → ENNReal := fun h => ∏ σ ∈ T, B (spinSum σ h) with hF
  have hFm : Measurable F := Finset.measurable_fun_prod T fun σ _ => hB.comp (measurable_spinSum σ)
  have hF1 : ∀ h, F h ≤ 1 := fun h => Finset.prod_le_one' fun σ _ => hB1 _
  have hFv : ∀ x h, F (h + v x) = ∏ σ ∈ T, B (spinSum σ h + x σ) := fun x h => by
    simp only [hF]
    exact Finset.prod_congr rfl fun σ hσ => by rw [hv]; simp only; rw [spinSum_shift hθ x h hσ]
  have hjm : Measurable fun p : (Spins j → ℝ) × (Fin j → ℝ) => ∏ σ ∈ T, B (spinSum σ p.2 + p.1 σ) :=
    Finset.measurable_fun_prod T fun σ _ => hB.comp
      (((measurable_spinSum σ).comp measurable_snd).add ((measurable_pi_apply σ).comp measurable_fst))
  have hsw : ∫⁻ x : Spins j → ℝ, (∫⁻ h, F (h + v x) ∂piU j) ∂(Measure.pi fun _ => γ) =
      ∫⁻ h, ∏ σ ∈ T, sm γ B (spinSum σ h) ∂piU j := by
    simp only [hFv]
    rw [lintegral_lintegral_swap hjm.aemeasurable]
    refine lintegral_congr fun h => ?_
    exact lintegral_prod_smooth T γ (G := fun σ y => B (spinSum σ h + y)) fun σ => hB.comp (measurable_const_add _)
  have hvm : Measurable fun x : Spins j → ℝ => ENNReal.ofReal (∑ s, |v x s|) := by
    have h1 : ∀ s, Measurable fun x : Spins j → ℝ => v x s := fun s =>
      Finset.measurable_fun_sum _ fun σ _ => (measurable_pi_apply σ).mul_const _
    exact Measurable.ennreal_ofReal (Finset.measurable_fun_sum _ fun s _ => continuous_abs.measurable.comp (h1 s))
  have hconst : ∫⁻ _ : Spins j → ℝ, (∫⁻ h, F h ∂piU j) ∂(Measure.pi fun _ => γ) = ∫⁻ h, F h ∂piU j := by simp
  constructor
  · calc ∫⁻ h, F h ∂piU j = ∫⁻ _ : Spins j → ℝ, (∫⁻ h, F h ∂piU j) ∂(Measure.pi fun _ => γ) := hconst.symm
      _ ≤ ∫⁻ x : Spins j → ℝ, (∫⁻ h, F (h + v x) ∂piU j + ENNReal.ofReal (∑ s, |v x s|)) ∂(Measure.pi fun _ => γ) :=
          lintegral_mono fun x => cube_shift hFm hF1 (v x)
      _ = ∫⁻ x : Spins j → ℝ, (∫⁻ h, F (h + v x) ∂piU j) ∂(Measure.pi fun _ => γ) +
            ∫⁻ x : Spins j → ℝ, ENNReal.ofReal (∑ s, |v x s|) ∂(Measure.pi fun _ => γ) := lintegral_add_right _ hvm
      _ ≤ _ := by rw [hsw]; exact add_le_add le_rfl (smooth_bound θ γ)
  · calc _ = ∫⁻ x : Spins j → ℝ, (∫⁻ h, F (h + v x) ∂piU j) ∂(Measure.pi fun _ => γ) := hsw.symm
      _ ≤ ∫⁻ x : Spins j → ℝ, (∫⁻ h, F h ∂piU j + ENNReal.ofReal (∑ s, |v x s|)) ∂(Measure.pi fun _ => γ) := by
          refine lintegral_mono fun x => ?_
          have h1 := cube_shift (F := fun h => F (h + v x)) (hFm.comp (measurable_add_const _)) (fun h => hF1 _) (-v x)
          simpa only [neg_add_cancel_right, Pi.neg_apply, abs_neg] using h1
      _ = ∫⁻ x : Spins j → ℝ, (∫⁻ h, F h ∂piU j) ∂(Measure.pi fun _ => γ) +
            ∫⁻ x : Spins j → ℝ, ENNReal.ofReal (∑ s, |v x s|) ∂(Measure.pi fun _ => γ) := lintegral_add_right _ hvm
      _ ≤ _ := by rw [hconst]; exact add_le_add le_rfl (smooth_bound θ γ)

variable {A : Type*}
lemma prod_le_pow_add (T : Finset A) {b : A → ENNReal} {μ : ENNReal} (hb : ∀ i, b i ≤ 1) (hμ : μ ≤ 1) :
    ∏ i ∈ T, b i ≤ μ ^ T.card + ∑ i ∈ T, (b i - μ) := by
  classical
  induction T using Finset.induction_on with
  | empty => simp
  | insert a T ha ih =>
    rw [Finset.prod_insert ha, Finset.card_insert_of_notMem ha, Finset.sum_insert ha]
    calc b a * ∏ i ∈ T, b i ≤ b a * (μ ^ T.card + ∑ i ∈ T, (b i - μ)) := by gcongr
      _ = b a * μ ^ T.card + b a * ∑ i ∈ T, (b i - μ) := mul_add _ _ _
      _ ≤ (μ + (b a - μ)) * μ ^ T.card + 1 * ∑ i ∈ T, (b i - μ) := by
          gcongr
          · exact le_add_tsub
          · exact hb a
      _ = μ ^ (T.card + 1) + (b a - μ) * μ ^ T.card + ∑ i ∈ T, (b i - μ) := by rw [add_mul, pow_succ']; ring
      _ ≤ μ ^ (T.card + 1) + (b a - μ) * 1 + ∑ i ∈ T, (b i - μ) := by
          gcongr
          exact pow_le_one₀ bot_le hμ
      _ = _ := by rw [mul_one, add_assoc]

lemma pow_le_prod_add (T : Finset A) {b : A → ENNReal} {μ : ENNReal} :
    μ ^ T.card ≤ ∏ i ∈ T, b i + μ ^ (T.card - 1) * ∑ i ∈ T, (μ - b i) := by
  classical
  induction T using Finset.induction_on with
  | empty => simp
  | insert a T ha ih =>
    rw [Finset.prod_insert ha, Finset.card_insert_of_notMem ha, Finset.sum_insert ha, Nat.add_sub_cancel]
    have h1 : μ ≤ min (b a) μ + (μ - b a) := by
      rcases le_total (b a) μ with h | h
      · rw [min_eq_left h]; exact le_add_tsub
      · rw [min_eq_right h]; exact le_self_add
    have h2 : μ * (μ ^ (T.card - 1) * ∑ i ∈ T, (μ - b i)) = μ ^ T.card * ∑ i ∈ T, (μ - b i) := by
      rcases Nat.eq_zero_or_pos T.card with h | h
      · rw [Finset.card_eq_zero.1 h]; simp
      · rw [← mul_assoc, ← pow_succ', Nat.sub_add_cancel h]
    calc μ ^ (T.card + 1) = μ * μ ^ T.card := pow_succ' _ _
      _ ≤ (min (b a) μ + (μ - b a)) * μ ^ T.card := by gcongr
      _ = min (b a) μ * μ ^ T.card + (μ - b a) * μ ^ T.card := add_mul _ _ _
      _ ≤ min (b a) μ * (∏ i ∈ T, b i + μ ^ (T.card - 1) * ∑ i ∈ T, (μ - b i)) + (μ - b a) * μ ^ T.card := by gcongr
      _ = min (b a) μ * ∏ i ∈ T, b i + min (b a) μ * (μ ^ (T.card - 1) * ∑ i ∈ T, (μ - b i)) + (μ - b a) * μ ^ T.card := by
          rw [mul_add]
      _ ≤ b a * ∏ i ∈ T, b i + μ * (μ ^ (T.card - 1) * ∑ i ∈ T, (μ - b i)) + (μ - b a) * μ ^ T.card := by
          gcongr
          · exact min_le_left _ _
          · exact min_le_right _ _
      _ = _ := by rw [h2]; ring
end QS
end

/-! ### Part AP1 -/
section
open MeasureTheory
namespace QS
open QuantumSun

section
variable {j : ℕ}
/-- One constant for all independent sets. -/
lemma exists_Dj (j : ℕ) : ∃ D : ℝ, 0 ≤ D ∧ ∀ T : Finset (Spins j), Ind T → ∀ (γ : Measure ℝ) [IsProbabilityMeasure γ]
    (B : ℝ → ENNReal), Measurable B → (∀ x, B x ≤ 1) →
      (∫⁻ h, ∏ σ ∈ T, B (spinSum σ h) ∂piU j ≤
        ∫⁻ h, ∏ σ ∈ T, sm γ B (spinSum σ h) ∂piU j + ENNReal.ofReal D * ∫⁻ x, ENNReal.ofReal |x| ∂γ) ∧
      (∫⁻ h, ∏ σ ∈ T, sm γ B (spinSum σ h) ∂piU j ≤
        ∫⁻ h, ∏ σ ∈ T, B (spinSum σ h) ∂piU j + ENNReal.ofReal D * ∫⁻ x, ENNReal.ofReal |x| ∂γ) := by
  classical
  set DT : Finset (Spins j) → ℝ := fun T => if h : Ind T then (smooth_compare h).choose else 0 with hDT
  have h0 : ∀ T, 0 ≤ DT T := fun T => by
    simp only [hDT]
    by_cases h : Ind T
    · rw [dite_eq_left h]; exact (smooth_compare h).choose_spec.1
    · rw [dite_eq_right h]
  refine ⟨∑ T, DT T, Finset.sum_nonneg fun T _ => h0 T, fun T hT γ _ B hB hB1 => ?_⟩
  have h1 := (smooth_compare hT).choose_spec.2 γ B hB hB1
  have h2 : (smooth_compare hT).choose ≤ ∑ T, DT T := by
    have h3 : DT T = (smooth_compare hT).choose := by simp only [hDT]; rw [dite_eq_left hT]
    rw [← h3]; exact Finset.single_le_sum (fun T _ => h0 T) (Finset.mem_univ T)
  have h4 := ENNReal.ofReal_le_ofReal h2
  exact ⟨h1.1.trans (add_le_add le_rfl (mul_le_mul_left h4 _)), h1.2.trans (add_le_add le_rfl (mul_le_mul_left h4 _))⟩

/-- First absolute moment. -/
noncomputable def mom (γ : Measure ℝ) : ENNReal := ∫⁻ x, ENNReal.ofReal |x| ∂γ

variable {Ω : Type*} [MeasurableSpace Ω] (P : Measure Ω) [IsProbabilityMeasure P] (B : Ω → ℝ → ENNReal)

/-- Correlations of the occupation variables. -/
noncomputable def aT (T : Finset (Spins j)) : ENNReal := ∫⁻ ω, ∫⁻ h, ∏ σ ∈ T, B ω (spinSum σ h) ∂piU j ∂P

variable {P B}

lemma aT_mono (hB1 : ∀ ω x, B ω x ≤ 1) {R T : Finset (Spins j)} (h : R ⊆ T) : aT P B T ≤ aT P B R := by
  refine lintegral_mono fun ω => lintegral_mono fun h' => ?_
  exact Finset.prod_le_prod_of_subset_of_le_one' h fun σ _ _ => hB1 _ _

lemma measurable_sm (hB : Measurable (Function.uncurry B)) (γ : Measure ℝ) [IsProbabilityMeasure γ] (σ : Spins j) :
    Measurable fun p : Ω × (Fin j → ℝ) => sm γ (B p.1) (spinSum σ p.2) := by
  have h1 : Measurable fun q : (Ω × (Fin j → ℝ)) × ℝ => B q.1.1 (spinSum σ q.1.2 + q.2) :=
    hB.comp ((measurable_fst.comp measurable_fst).prodMk
      (((measurable_spinSum σ).comp (measurable_snd.comp measurable_fst)).add measurable_snd))
  exact h1.lintegral_prod_right'

lemma aT_upper (hB : Measurable (Function.uncurry B)) (hB1 : ∀ ω x, B ω x ≤ 1) {D : ℝ} (γ : Measure ℝ)
    [IsProbabilityMeasure γ] {μ ε : ENNReal} (hμ : μ ≤ 1) {T : Finset (Spins j)}
    (hD : ∀ (B : ℝ → ENNReal), Measurable B → (∀ x, B x ≤ 1) → ∫⁻ h, ∏ σ ∈ T, B (spinSum σ h) ∂piU j ≤
        ∫⁻ h, ∏ σ ∈ T, sm γ B (spinSum σ h) ∂piU j + ENNReal.ofReal D * ∫⁻ x, ENNReal.ofReal |x| ∂γ)
    (hU : ∀ σ : Spins j, ∫⁻ ω, ∫⁻ h, (sm γ (B ω) (spinSum σ h) - μ) ∂piU j ∂P ≤ ε) :
    aT P B T ≤ μ ^ T.card + T.card * ε + ENNReal.ofReal D * mom γ := by
  have hBω : ∀ ω, Measurable (B ω) := fun ω => hB.comp measurable_prodMk_left
  have hs1 : ∀ ω y, sm γ (B ω) y ≤ 1 := fun ω y => by
    calc sm γ (B ω) y ≤ ∫⁻ _, 1 ∂γ := lintegral_mono fun x => hB1 _ _
      _ = 1 := by simp
  have hm : ∀ σ : Spins j, Measurable fun p : Ω × (Fin j → ℝ) => sm γ (B p.1) (spinSum σ p.2) - μ := fun σ =>
    (measurable_sm hB γ σ).sub measurable_const
  have hmω : ∀ (σ : Spins j) ω, Measurable fun h : Fin j → ℝ => sm γ (B ω) (spinSum σ h) - μ := fun σ ω =>
    (hm σ).comp measurable_prodMk_left
  calc aT P B T ≤ ∫⁻ ω, (∫⁻ h, ∏ σ ∈ T, sm γ (B ω) (spinSum σ h) ∂piU j + ENNReal.ofReal D * mom γ) ∂P :=
        lintegral_mono fun ω => hD (B ω) (hBω ω) (hB1 ω)
    _ = ∫⁻ ω, ∫⁻ h, ∏ σ ∈ T, sm γ (B ω) (spinSum σ h) ∂piU j ∂P + ENNReal.ofReal D * mom γ := by
        rw [lintegral_add_right _ measurable_const]; simp
    _ ≤ ∫⁻ ω, ∫⁻ h, (μ ^ T.card + ∑ σ ∈ T, (sm γ (B ω) (spinSum σ h) - μ)) ∂piU j ∂P + ENNReal.ofReal D * mom γ := by
        gcongr with ω h
        exact prod_le_pow_add T (fun σ => hs1 _ _) hμ
    _ = μ ^ T.card + ∑ σ ∈ T, ∫⁻ ω, ∫⁻ h, (sm γ (B ω) (spinSum σ h) - μ) ∂piU j ∂P + ENNReal.ofReal D * mom γ := by
        congr 1
        have h1 : ∀ ω, ∫⁻ h, (μ ^ T.card + ∑ σ ∈ T, (sm γ (B ω) (spinSum σ h) - μ)) ∂piU j =
            μ ^ T.card + ∑ σ ∈ T, ∫⁻ h, (sm γ (B ω) (spinSum σ h) - μ) ∂piU j := fun ω => by
          rw [lintegral_add_left measurable_const, lintegral_finset_sum _ fun σ _ => hmω σ ω]; simp
        simp only [h1]
        rw [lintegral_add_left measurable_const, lintegral_finset_sum _ fun σ _ => (hm σ).lintegral_prod_right']; simp
    _ ≤ μ ^ T.card + ∑ σ ∈ T, ε + ENNReal.ofReal D * mom γ := by
        gcongr with σ hσ
        exact hU σ
    _ = _ := by rw [Finset.sum_const, nsmul_eq_mul]

lemma aT_lower (hB : Measurable (Function.uncurry B)) (hB1 : ∀ ω x, B ω x ≤ 1) {D : ℝ} (γ : Measure ℝ)
    [IsProbabilityMeasure γ] {μ ε : ENNReal} {T : Finset (Spins j)}
    (hD : ∀ (B : ℝ → ENNReal), Measurable B → (∀ x, B x ≤ 1) → ∫⁻ h, ∏ σ ∈ T, sm γ B (spinSum σ h) ∂piU j ≤
        ∫⁻ h, ∏ σ ∈ T, B (spinSum σ h) ∂piU j + ENNReal.ofReal D * ∫⁻ x, ENNReal.ofReal |x| ∂γ)
    (hL : ∀ σ : Spins j, ∫⁻ ω, ∫⁻ h, (μ - sm γ (B ω) (spinSum σ h)) ∂piU j ∂P ≤ ε) :
    μ ^ T.card ≤ aT P B T + (μ ^ (T.card - 1) * (T.card * ε) + ENNReal.ofReal D * mom γ) := by
  have hBω : ∀ ω, Measurable (B ω) := fun ω => hB.comp measurable_prodMk_left
  have hm : ∀ σ : Spins j, Measurable fun p : Ω × (Fin j → ℝ) => μ - sm γ (B p.1) (spinSum σ p.2) := fun σ =>
    measurable_const.sub (measurable_sm hB γ σ)
  have hmω : ∀ (σ : Spins j) ω, Measurable fun h : Fin j → ℝ => μ - sm γ (B ω) (spinSum σ h) := fun σ ω =>
    (hm σ).comp measurable_prodMk_left
  have hsm : ∀ ω, Measurable fun h : Fin j → ℝ => ∑ σ ∈ T, (μ - sm γ (B ω) (spinSum σ h)) := fun ω =>
    Finset.measurable_fun_sum _ fun σ _ => hmω σ ω
  have hsm2 : Measurable fun ω => ∑ σ ∈ T, ∫⁻ h, (μ - sm γ (B ω) (spinSum σ h)) ∂piU j :=
    Finset.measurable_fun_sum _ fun σ _ => (hm σ).lintegral_prod_right'
  calc μ ^ T.card = ∫⁻ _, ∫⁻ _ : Fin j → ℝ, μ ^ T.card ∂piU j ∂P := by simp
    _ ≤ ∫⁻ ω, ∫⁻ h, (∏ σ ∈ T, sm γ (B ω) (spinSum σ h) +
          μ ^ (T.card - 1) * ∑ σ ∈ T, (μ - sm γ (B ω) (spinSum σ h))) ∂piU j ∂P :=
        lintegral_mono fun ω => lintegral_mono fun h => pow_le_prod_add T
    _ = ∫⁻ ω, (∫⁻ h, ∏ σ ∈ T, sm γ (B ω) (spinSum σ h) ∂piU j +
          μ ^ (T.card - 1) * ∑ σ ∈ T, ∫⁻ h, (μ - sm γ (B ω) (spinSum σ h)) ∂piU j) ∂P := by
        refine lintegral_congr fun ω => ?_
        rw [lintegral_add_right _ ((hsm ω).const_mul _), lintegral_const_mul _ (hsm ω),
          lintegral_finset_sum _ fun σ _ => hmω σ ω]
    _ ≤ ∫⁻ ω, ((∫⁻ h, ∏ σ ∈ T, B ω (spinSum σ h) ∂piU j + ENNReal.ofReal D * mom γ) +
          μ ^ (T.card - 1) * ∑ σ ∈ T, ∫⁻ h, (μ - sm γ (B ω) (spinSum σ h)) ∂piU j) ∂P := by
        gcongr with ω
        exact hD (B ω) (hBω ω) (hB1 ω)
    _ = (aT P B T + ENNReal.ofReal D * mom γ) +
          μ ^ (T.card - 1) * ∑ σ ∈ T, ∫⁻ ω, ∫⁻ h, (μ - sm γ (B ω) (spinSum σ h)) ∂piU j ∂P := by
        rw [lintegral_add_right _ (hsm2.const_mul _), lintegral_const_mul _ hsm2, lintegral_add_right _ measurable_const,
          lintegral_finset_sum _ fun σ _ => (hm σ).lintegral_prod_right']
        simp [aT]
    _ ≤ (aT P B T + ENNReal.ofReal D * mom γ) + μ ^ (T.card - 1) * ∑ σ ∈ T, ε := by
        gcongr with σ hσ
        exact hL σ
    _ = _ := by rw [Finset.sum_const, nsmul_eq_mul]; ring
end
end QS
end

/-! ### Part AP2 -/
section
open MeasureTheory
namespace QS
open QuantumSun

/-- One configuration from every pair `{σ, -σ}`. -/
def Sp (j : ℕ) : Finset (Spins (j + 1)) := Finset.univ.filter fun σ => σ 0 = true

lemma card_Sp (j : ℕ) : (Sp j).card = 2 ^ j := by
  classical
  have h : (Finset.univ : Finset (Spins j)).card = (Sp j).card := by
    refine Finset.card_bij (fun σ _ => Fin.cons (α := fun _ => Bool) true σ) ?_ ?_ ?_
    · intro σ _; simp [Sp]
    · intro σ _ τ _ h
      exact (Fin.cons_injective2 h).2
    · intro τ hτ
      refine ⟨Fin.tail τ, Finset.mem_univ _, ?_⟩
      have h0 : τ 0 = true := (Finset.mem_filter.1 hτ).2
      rw [← h0]; exact Fin.cons_self_tail τ
  rw [← h]; simp

variable {j : ℕ} {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsProbabilityMeasure P] {B : Ω → ℝ → ENNReal}

/-- Sum of the correlations of order `k`. -/
noncomputable def SU (P : Measure Ω) (B : Ω → ℝ → ENNReal) (j k : ℕ) : ENNReal := ∑ T ∈ (Sp j).powersetCard k, aT P B T

/-- Weight of the nongeneric sets. -/
noncomputable def ngw (j r : ℕ) : ℕ := 2 ^ 2 ^ 2 ^ r * (2 ^ r * (2 ^ r - 1) ^ (j + 1))

lemma SU_upper (hB1 : ∀ ω x, B ω x ≤ 1) {μ ε X : ENNReal} (k : ℕ)
    (hA : ∀ T : Finset (Spins (j + 1)), Ind T → aT P B T ≤ μ ^ T.card + T.card * ε + X) :
    SU P B j k ≤ ((2 ^ j).choose k : ℕ) * (μ ^ k + k * ε + X) +
      ∑ r ∈ Finset.range (k + 1), (ngw j r : ENNReal) * (μ ^ r + r * ε + X) := by
  classical
  set f : ℕ → ENNReal := fun r => μ ^ r + r * ε + X with hf
  set RR : Finset (Finset (Spins (j + 1))) := Finset.univ.filter fun R => R.card ≤ k ∧ Ind R ∧ ¬ Gen R with hRR
  have h1 : ∀ T ∈ (Sp j).powersetCard k, aT P B T ≤ f k + ∑ R ∈ RR, if T ⊆ Fn R then f R.card else 0 := by
    intro T hT
    obtain ⟨hTS, hTk⟩ := Finset.mem_powersetCard.1 hT
    by_cases hg : Gen T
    · have := hA T (ind_of_gen hg)
      rw [hTk] at this
      exact this.trans le_self_add
    · obtain ⟨R, hRT, hRi, hRg, hTF⟩ := exists_core hg (s0 := 0) fun σ hσ => (Finset.mem_filter.1 (hTS hσ)).2
      have hR : R ∈ RR := Finset.mem_filter.2 ⟨Finset.mem_univ _, by rw [← hTk]; exact Finset.card_le_card hRT, hRi, hRg⟩
      calc aT P B T ≤ aT P B R := aT_mono hB1 hRT
        _ ≤ f R.card := hA R hRi
        _ = if T ⊆ Fn R then f R.card else 0 := by rw [ite_eq_left hTF]
        _ ≤ ∑ R ∈ RR, if T ⊆ Fn R then f R.card else 0 :=
            Finset.single_le_sum (f := fun R => if T ⊆ Fn R then f R.card else 0) (fun _ _ => bot_le) hR
        _ ≤ _ := le_add_self
  have h2 : ∀ R ∈ RR, ∑ T ∈ (Sp j).powersetCard k, (if T ⊆ Fn R then f R.card else 0) ≤
      ((2 ^ 2 ^ 2 ^ R.card : ℕ) : ENNReal) * f R.card := by
    intro R _
    rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul]
    gcongr
    calc ((((Sp j).powersetCard k).filter fun T => T ⊆ Fn R).card) ≤ (Fn R).powerset.card :=
          Finset.card_le_card fun T hT => Finset.mem_powerset.2 (Finset.mem_filter.1 hT).2
      _ = 2 ^ (Fn R).card := Finset.card_powerset _
      _ ≤ _ := Nat.pow_le_pow_right (by norm_num) (card_Fn R)
  have h3 : ∑ R ∈ RR, ((2 ^ 2 ^ 2 ^ R.card : ℕ) : ENNReal) * f R.card ≤
      ∑ r ∈ Finset.range (k + 1), (ngw j r : ENNReal) * f r := by
    rw [← Finset.sum_fiberwise_of_maps_to (s := RR) (t := Finset.range (k + 1)) (g := Finset.card)
      fun R hR => Finset.mem_range.2 (Nat.lt_succ_of_le (Finset.mem_filter.1 hR).2.1)]
    refine Finset.sum_le_sum fun r _ => ?_
    calc _ = ∑ R ∈ RR.filter fun R => R.card = r, ((2 ^ 2 ^ 2 ^ r : ℕ) : ENNReal) * f r :=
          Finset.sum_congr rfl fun R hR => by rw [(Finset.mem_filter.1 hR).2]
      _ = ((RR.filter fun R => R.card = r).card : ENNReal) * (((2 ^ 2 ^ 2 ^ r : ℕ) : ENNReal) * f r) := by
          rw [Finset.sum_const, nsmul_eq_mul]
      _ ≤ ((2 ^ r * (2 ^ r - 1) ^ (j + 1) : ℕ) : ENNReal) * (((2 ^ 2 ^ 2 ^ r : ℕ) : ENNReal) * f r) := by
          gcongr
          refine card_nongen r _ fun R hR => ?_
          obtain ⟨h4, h5⟩ := Finset.mem_filter.1 hR
          exact ⟨h5, (Finset.mem_filter.1 h4).2.2.2⟩
      _ = _ := by rw [← mul_assoc, ← Nat.cast_mul, mul_comm (2 ^ r * _)]; rfl
  have h4 : SU P B j k ≤ ∑ T ∈ (Sp j).powersetCard k, (f k + ∑ R ∈ RR, if T ⊆ Fn R then f R.card else 0) :=
    Finset.sum_le_sum h1
  have h5 : ∑ T ∈ (Sp j).powersetCard k, (f k + ∑ R ∈ RR, if T ⊆ Fn R then f R.card else 0) =
      ((2 ^ j).choose k : ℕ) * f k + ∑ R ∈ RR, ∑ T ∈ (Sp j).powersetCard k, (if T ⊆ Fn R then f R.card else 0) := by
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_powersetCard, card_Sp, nsmul_eq_mul, Finset.sum_comm]
  rw [h5] at h4
  exact h4.trans (add_le_add le_rfl ((Finset.sum_le_sum h2).trans h3))

lemma SU_lower {μ X : ENNReal} (k : ℕ)
    (hA : ∀ T : Finset (Spins (j + 1)), Ind T → T.card = k → μ ^ k ≤ aT P B T + X) :
    ((2 ^ j).choose k : ℕ) * μ ^ k ≤ SU P B j k + ((2 ^ k * (2 ^ k - 1) ^ (j + 1) : ℕ) : ENNReal) * μ ^ k +
      ((2 ^ j).choose k : ℕ) * X := by
  classical
  have h1 : ∀ T ∈ (Sp j).powersetCard k, μ ^ k ≤ aT P B T + (if ¬ Gen T then μ ^ k else 0) + X := by
    intro T hT
    obtain ⟨hTS, hTk⟩ := Finset.mem_powersetCard.1 hT
    by_cases hg : Gen T
    · have := hA T (ind_of_gen hg) hTk
      simpa [hg] using this
    · simp only [hg, not_false_eq_true, if_true]
      calc μ ^ k ≤ aT P B T + μ ^ k := le_add_self
        _ ≤ _ := le_self_add
  calc ((2 ^ j).choose k : ℕ) * μ ^ k = ∑ _T ∈ (Sp j).powersetCard k, μ ^ k := by
        rw [Finset.sum_const, Finset.card_powersetCard, card_Sp, nsmul_eq_mul]
    _ ≤ ∑ T ∈ (Sp j).powersetCard k, (aT P B T + (if ¬ Gen T then μ ^ k else 0) + X) := Finset.sum_le_sum h1
    _ = SU P B j k + ((((Sp j).powersetCard k).filter fun T => ¬ Gen T).card : ENNReal) * μ ^ k +
          ((2 ^ j).choose k : ℕ) * X := by
        rw [Finset.sum_add_distrib, Finset.sum_add_distrib, Finset.sum_const, Finset.card_powersetCard, card_Sp,
          nsmul_eq_mul, ← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul]; rfl
    _ ≤ _ := by
        gcongr
        refine card_nongen k _ fun R hR => ?_
        obtain ⟨h4, h5⟩ := Finset.mem_filter.1 hR
        exact ⟨(Finset.mem_powersetCard.1 h4).2, h5⟩
end QS
end

/-! ### Part DetBound -/
section
open Matrix
open scoped ComplexOrder
namespace QS
variable {n : Type*} [Fintype n] [DecidableEq n]

lemma norm_det_sq_le (Y : Matrix n n ℂ) :
    ‖Y.det‖ ^ 2 ≤ Real.exp (∑ i, ∑ j, ‖Y i j‖ ^ 2 - Fintype.card n) := by
  have hP : (Y * Yᴴ).PosSemidef := Matrix.posSemidef_self_mul_conjTranspose Y
  have hdet : (Y * Yᴴ).det = ((‖Y.det‖ ^ 2 : ℝ) : ℂ) := by
    rw [Matrix.det_mul, Matrix.det_conjTranspose]
    have := Complex.mul_conj Y.det
    rw [Complex.normSq_eq_norm_sq] at this
    exact this
  have htr : (Y * Yᴴ).trace = ((∑ i, ∑ j, ‖Y i j‖ ^ 2 : ℝ) : ℂ) := by
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply]
    push_cast
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    have := Complex.mul_conj (Y i j)
    rw [Complex.normSq_eq_norm_sq] at this
    simpa using this
  have h1 : ‖Y.det‖ ^ 2 = ∏ i, hP.isHermitian.eigenvalues i := by
    have := hP.isHermitian.det_eq_prod_eigenvalues
    rw [hdet] at this
    exact Complex.ofReal_injective (this.trans (by push_cast; rfl))
  have h2 : ∑ i, ∑ j, ‖Y i j‖ ^ 2 = ∑ i, hP.isHermitian.eigenvalues i := by
    have := hP.isHermitian.trace_eq_sum_eigenvalues
    rw [htr] at this
    exact Complex.ofReal_injective (this.trans (by push_cast; rfl))
  rw [h1, h2]
  calc ∏ i, hP.isHermitian.eigenvalues i
      ≤ ∏ i, Real.exp (hP.isHermitian.eigenvalues i - 1) :=
        Finset.prod_le_prod₀ (fun i _ => hP.eigenvalues_nonneg i) fun i _ => by
          have := Real.add_one_le_exp (hP.isHermitian.eigenvalues i - 1); linarith
    _ = _ := by rw [← Real.exp_sum]; simp [Finset.sum_sub_distrib]

theorem norm_det_diagonal_add_le (D : n → ℂ) (M : Matrix n n ℂ) (hM : ∀ i, M i i = 0)
    (d : n → ℝ) (hd : ∀ i, 0 < d i) :
    ‖(diagonal D + M).det‖ ≤ (∏ i, d i) *
      Real.exp ((∑ i, (‖D i‖ ^ 2 / d i ^ 2 - 1)) / 2 + (∑ i, ∑ j, ‖M i j‖ ^ 2 / (d i * d j)) / 2) := by
  set r : n → ℂ := fun i => ((Real.sqrt (d i))⁻¹ : ℝ) with hr
  have hs : ∀ i, 0 < Real.sqrt (d i) := fun i => Real.sqrt_pos.2 (hd i)
  have hrn : ∀ i, ‖r i‖ ^ 2 = (d i)⁻¹ := fun i => by
    simp only [hr, Complex.norm_real, Real.norm_eq_abs, sq_abs, inv_pow, Real.sq_sqrt (hd i).le]
  set Y := diagonal r * (diagonal D + M) * diagonal r with hY
  have hprod : (∏ i, d i) * ‖Y.det‖ = ‖(diagonal D + M).det‖ := by
    have h : ‖∏ i, r i‖ ^ 2 = (∏ i, d i)⁻¹ := by
      rw [norm_prod, ← Finset.prod_pow]; simp [hrn]
    have hpos : (0:ℝ) < ∏ i, d i := Finset.prod_pos fun i _ => hd i
    rw [hY, det_mul, det_mul, det_diagonal, norm_mul, norm_mul]
    calc _ = (∏ i, d i) * (‖∏ i, r i‖ ^ 2) * ‖(diagonal D + M).det‖ := by ring
      _ = _ := by rw [h, mul_inv_cancel₀ hpos.ne', one_mul]
  have hent : ∀ i j, ‖Y i j‖ ^ 2 =
      (if i = j then ‖D i‖ ^ 2 / d i ^ 2 else 0) + ‖M i j‖ ^ 2 / (d i * d j) := fun i j => by
    have : Y i j = r i * (diagonal D + M) i j * r j := by
      simp [hY, Matrix.mul_diagonal, Matrix.diagonal_mul]
    rw [this, norm_mul, norm_mul, mul_pow, mul_pow, hrn, hrn]
    by_cases h : i = j
    · subst h; simp [hM]; field_simp
    · simp [h]; field_simp
  have key := norm_det_sq_le Y
  have hsum : ∑ i, ∑ j, ‖Y i j‖ ^ 2 - Fintype.card n =
      ∑ i, (‖D i‖ ^ 2 / d i ^ 2 - 1) + ∑ i, ∑ j, ‖M i j‖ ^ 2 / (d i * d j) := by
    simp_rw [hent, Finset.sum_add_distrib]
    simp [Finset.sum_sub_distrib]; ring
  rw [← hprod]
  refine mul_le_mul_of_nonneg_left ?_ (Finset.prod_nonneg fun i _ => (hd i).le)
  rw [hsum] at key
  refine le_of_sq_le_sq ?_ (Real.exp_pos _).le |> fun h => h
  rw [← Real.exp_nat_mul]
  refine key.trans (Real.exp_le_exp.2 (le_of_eq ?_))
  push_cast; ring
end QS
end

/-! ### Part QPoly -/
section
open Matrix Polynomial
namespace QS
variable {n : Type*} [Fintype n] [DecidableEq n]

/-- The `N`-th coefficient in `w` of `det (w + A + z W)` is a polynomial in `z`. -/
theorem exists_coeff_poly (A W : Matrix n n ℂ) (N : ℕ) :
    ∃ q : ℂ[X], ∀ z : ℂ, q.eval z = (-(A + z • W)).charpoly.coeff N := by
  refine ⟨((-(A.map C + (X : ℂ[X]) • W.map C) : Matrix n n ℂ[X]).charpoly).coeff N, fun z => ?_⟩
  have h1 : (-(A + z • W)) = (-(A.map C + (X : ℂ[X]) • W.map C) : Matrix n n ℂ[X]).map (evalRingHom z) := by
    ext i j; simp; ring
  rw [h1, Matrix.charpoly_map, Polynomial.coeff_map, coe_evalRingHom]

/-- Cauchy's estimate for a coefficient of a polynomial. -/
theorem norm_coeff_le (p : ℂ[X]) (N : ℕ) {κ C : ℝ} (hκ : 0 < κ)
    (hC : ∀ w : ℂ, ‖w‖ = κ → ‖p.eval w‖ ≤ C) : ‖p.coeff N‖ ≤ C / κ ^ N := by
  have h1 := Complex.norm_iteratedDeriv_le_of_forall_mem_sphere_norm_le (c := (0:ℂ)) (R := κ) (C := C)
    N hκ (f := fun w => p.eval w) p.differentiable.diffContOnCl fun w hw =>
      hC w (by simpa using hw)
  have h2 : iteratedDeriv N (fun w => p.eval w) 0 = (N.factorial : ℂ) * p.coeff N := by
    have h3 : ∀ m : ℕ, iteratedDeriv m (fun w => p.eval w) = fun w => ((derivative^[m]) p).eval w := by
      intro m
      induction m with
      | zero => simp
      | succ m ih =>
        rw [iteratedDeriv_succ, ih]; funext w
        rw [Polynomial.deriv, Function.iterate_succ_apply']
    rw [h3 N]
    show ((derivative^[N]) p).eval 0 = _
    rw [← Polynomial.coeff_zero_eq_eval_zero, Polynomial.coeff_iterate_derivative]
    simp [Nat.descFactorial_self]
  rw [h2, norm_mul, Complex.norm_natCast, mul_div_assoc] at h1
  exact le_of_mul_le_mul_left h1 (by positivity)
end QS
end

/-! ### Part Growth -/
section
open Matrix Polynomial
namespace QS
variable {J : Type*} [Fintype J] [DecidableEq J]

noncomputable def dk (κ x : ℝ) : ℝ := Real.sqrt (x ^ 2 + κ ^ 2)

lemma dk_pos {κ : ℝ} (hκ : 0 < κ) (x : ℝ) : 0 < dk κ x := Real.sqrt_pos.2 (by positivity)
lemma dk_sq (κ x : ℝ) : dk κ x ^ 2 = x ^ 2 + κ ^ 2 := Real.sq_sqrt (by positivity)

/-- The second-order sum controlling the growth of the determinant. -/
noncomputable def Sk (κ : ℝ) (L : J → ℝ) (W : Matrix J J ℂ) : ℝ :=
  ∑ i, ∑ j, ‖W i j‖ ^ 2 / (dk κ (L i) * dk κ (L j))

lemma Sk_nonneg {κ : ℝ} (hκ : 0 < κ) (L : J → ℝ) (W : Matrix J J ℂ) : 0 ≤ Sk κ L W :=
  Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ =>
    div_nonneg (by positivity) (mul_nonneg (dk_pos hκ _).le (dk_pos hκ _).le)

theorem det_growth {κ : ℝ} (hκ : 0 < κ) (L : J → ℝ) (W : Matrix J J ℂ) (hW : ∀ i, W i i = 0) (w z : ℂ)
    (hw : ∑ i, (‖w + L i‖ ^ 2 / dk κ (L i) ^ 2 - 1) ≤ 0) :
    ‖(diagonal (fun i => w + L i) + z • W).det‖ ≤ (∏ i, dk κ (L i)) * Real.exp (‖z‖ ^ 2 * Sk κ L W / 2) := by
  refine (norm_det_diagonal_add_le _ _ (fun i => by simp [hW]) _ fun i => dk_pos hκ (L i)).trans ?_
  refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) (Finset.prod_nonneg fun i _ => (dk_pos hκ _).le)
  have h1 : ∑ i, ∑ j, ‖(z • W) i j‖ ^ 2 / (dk κ (L i) * dk κ (L j)) = ‖z‖ ^ 2 * Sk κ L W := by
    simp only [Sk, Finset.mul_sum, Matrix.smul_apply, smul_eq_mul, norm_mul, mul_pow, mul_div_assoc]
  rw [h1]; linarith

lemma eval_charpoly_neg (B : Matrix J J ℂ) (w : ℂ) : (-B).charpoly.eval w = (scalar J w + B).det := by
  rw [Matrix.eval_charpoly, sub_neg_eq_add]

lemma scalar_add_diagonal (L : J → ℝ) (W : Matrix J J ℂ) (w z : ℂ) :
    scalar J w + (diagonal (fun i => (L i : ℂ)) + z • W) = diagonal (fun i => w + L i) + z • W := by
  rw [← add_assoc, Matrix.scalar_apply, Matrix.diagonal_add]

/-- On the circle `‖w‖ = κ` the first sum cancels when `L` is odd under an involution. -/
lemma circle_sum {κ : ℝ} (hκ : 0 < κ) (L : J → ℝ) (τ : J ≃ J) (hτ : ∀ i, L (τ i) = -L i) {w : ℂ}
    (hw : ‖w‖ = κ) : ∑ i, (‖w + L i‖ ^ 2 / dk κ (L i) ^ 2 - 1) = 0 := by
  have h1 : ∀ i, ‖w + L i‖ ^ 2 / dk κ (L i) ^ 2 - 1 = 2 * w.re * (L i / dk κ (L i) ^ 2) := fun i => by
    have h2 : ‖w + L i‖ ^ 2 = dk κ (L i) ^ 2 + 2 * w.re * L i := by
      rw [dk_sq, ← hw, Complex.sq_norm, Complex.sq_norm, Complex.normSq_apply, Complex.normSq_apply]
      simp only [Complex.add_re, Complex.add_im, Complex.ofReal_re, Complex.ofReal_im]; ring
    have h3 := (pow_pos (dk_pos hκ (L i)) 2).ne'
    rw [h2, add_div, div_self h3]; ring
  rw [Finset.sum_congr rfl fun i _ => h1 i, ← Finset.mul_sum]
  have h4 : ∑ i, L i / dk κ (L i) ^ 2 = -∑ i, L i / dk κ (L i) ^ 2 := by
    conv_lhs => rw [← Equiv.sum_comp τ]
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [hτ, dk_sq, dk_sq]; ring
  have : ∑ i, L i / dk κ (L i) ^ 2 = 0 := by linarith
  rw [this, mul_zero]

/-- Growth of the `N`-th coefficient (difference version). -/
theorem coeff_growth {κ : ℝ} (hκ : 0 < κ) (L : J → ℝ) (τ : J ≃ J) (hτ : ∀ i, L (τ i) = -L i)
    (W : Matrix J J ℂ) (hW : ∀ i, W i i = 0) (N : ℕ) (z : ℂ) :
    ‖(-(diagonal (fun i => (L i : ℂ)) + z • W)).charpoly.coeff N‖ ≤
      (∏ i, dk κ (L i)) * Real.exp (‖z‖ ^ 2 * Sk κ L W / 2) / κ ^ N :=
  norm_coeff_le _ N hκ fun w hw => by
    rw [eval_charpoly_neg, scalar_add_diagonal]
    exact det_growth hκ L W hW w z (circle_sum hκ L τ hτ hw).le

/-- Growth of the constant coefficient (sum version). -/
theorem coeff_zero_growth {κ : ℝ} (hκ : 0 < κ) (L : J → ℝ) (W : Matrix J J ℂ) (hW : ∀ i, W i i = 0)
    (z : ℂ) : ‖(-(diagonal (fun i => (L i : ℂ)) + z • W)).charpoly.coeff 0‖ ≤
      (∏ i, dk κ (L i)) * Real.exp (‖z‖ ^ 2 * Sk κ L W / 2) := by
  rw [Polynomial.coeff_zero_eq_eval_zero, eval_charpoly_neg, scalar_add_diagonal]
  refine det_growth hκ L W hW 0 z (Finset.sum_nonpos fun i _ => ?_)
  rw [zero_add, Complex.norm_real, Real.norm_eq_abs, sq_abs, dk_sq, sub_nonpos]
  exact div_le_one_of_le₀ (by nlinarith) (by positivity)
end QS
end

/-! ### Part LemmaJ2 -/
section
open Metric MeasureTheory
namespace QS

lemma eval_eq_eval_zero_mul (q : Polynomial ℂ) (h0 : q.eval 0 ≠ 0) (z : ℂ) :
    q.eval z = q.eval 0 * (q.roots.map fun ζ => 1 - z / ζ).prod := by
  have hw : ∀ w : ℂ, q.eval w = q.leadingCoeff * (q.roots.map fun ζ => w - ζ).prod := fun w => by
    conv_lhs => rw [(IsAlgClosed.splits q).eq_prod_roots]
    simp [Polynomial.eval_multiset_prod, Multiset.map_map]
  rw [hw z, hw 0, mul_assoc, ← Multiset.prod_map_mul]
  congr 2
  refine Multiset.map_congr rfl fun ζ hζ => ?_
  have hne : ζ ≠ 0 := by
    rintro rfl; exact h0 (Polynomial.isRoot_of_mem_roots hζ)
  field_simp; ring

lemma measurable_elog_factor (ζ : ℂ) : Measurable fun s : ℝ => elog ‖1 - (s:ℂ) / ζ‖ :=
  measurable_elog.comp (by fun_prop)

lemma near_avg (K : ℕ) (hK : 1 ≤ K) (A : Multiset ℂ) (hA : ∀ ζ ∈ A, ζ ≠ 0) :
    (K : ENNReal) * ∫⁻ s in Set.Icc (1:ℝ) (1 + 1 / K), (A.map fun ζ => elog ‖1 - (s:ℂ) / ζ‖).sum ≤
      Multiset.card A * ENNReal.ofReal (Real.log 4 + Real.log K + 2) := by
  induction A using Multiset.induction_on with
  | empty => simp
  | cons a A ih =>
    simp only [Multiset.map_cons, Multiset.sum_cons, Multiset.card_cons]
    rw [lintegral_add_left (measurable_elog_factor a), mul_add, Nat.cast_add, Nat.cast_one, add_mul,
      one_mul, add_comm]
    exact add_le_add (ih fun ζ h => hA ζ (Multiset.mem_cons_of_mem h))
      (avg_factor K hK (hA a (Multiset.mem_cons_self a A)))

theorem lemmaJ (q : Polynomial ℂ) (h0 : q.eval 0 ≠ 0) {ρ Γ : ℝ} (hρ : 16 ≤ ρ) (hΓ : 0 < Γ)
    (hb : ∀ z : ℂ, ‖z‖ ≤ ρ → ‖q.eval z‖ ≤ Real.exp Γ * ‖q.eval 0‖) (K : ℕ) (hK : 1 ≤ K) :
    (K : ENNReal) * ∫⁻ s in Set.Icc (1:ℝ) (1 + 1 / K), elog (‖q.eval (s:ℂ)‖ / ‖q.eval 0‖) ≤
      ENNReal.ofReal (32 * (1 + Real.log K) * Γ / Real.log ρ) := by
  classical
  have hK' : (0:ℝ) < K := by exact_mod_cast hK
  have hK1 : (1:ℝ) ≤ K := by exact_mod_cast hK
  have hlK : 0 ≤ Real.log K := Real.log_nonneg hK1
  have hn0 : 0 < ‖q.eval 0‖ := norm_pos_iff.2 h0
  set R := Real.sqrt ρ with hR
  have hR4 : 4 ≤ R := Real.le_sqrt_of_sq_le (by linarith)
  have hRR : R * R = ρ := Real.mul_self_sqrt (by linarith)
  have hc : ρ / R - 1 = R - 1 := by rw [← hRR]; field_simp
  set A := q.roots.filter fun ζ => ‖ζ‖ ≤ R
  set F := q.roots.filter fun ζ => ¬‖ζ‖ ≤ R
  have hroot : ∀ ζ ∈ q.roots, ζ ≠ 0 := fun ζ hζ => by
    rintro rfl; exact h0 (Polynomial.isRoot_of_mem_roots hζ)
  have hA : ∀ ζ ∈ A, ζ ≠ 0 ∧ ‖ζ‖ ≤ R := fun ζ hζ =>
    ⟨hroot ζ (Multiset.mem_filter.1 hζ).1, (Multiset.mem_filter.1 hζ).2⟩
  have hF : ∀ ζ ∈ F, R ≤ ‖ζ‖ := fun ζ hζ => (not_le.1 (Multiset.mem_filter.1 hζ).2).le
  have hsplit : ∀ z : ℂ, ‖q.eval z‖ / ‖q.eval 0‖ =
      ‖(A.map fun ζ => 1 - z / ζ).prod‖ * ‖(F.map fun ζ => 1 - z / ζ).prod‖ := fun z => by
    rw [eval_eq_eval_zero_mul q h0 z, norm_mul, mul_div_cancel_left₀ _ hn0.ne', ← norm_mul,
      ← Multiset.prod_add, ← Multiset.map_add, Multiset.filter_add_not]
  obtain ⟨hfar, hcard⟩ := near_far A F (ρ := ρ) (R := R) (Γ := Γ) (by linarith) (by rw [hc]; linarith) hA
    fun z hz => by rw [← hsplit, div_le_iff₀ hn0]; exact hb z hz
  rw [hc] at hcard
  have hlρ : 0 < Real.log ρ := Real.log_pos (by linarith)
  have hlR : Real.log ρ = 2 * Real.log R := by
    rw [← hRR, Real.log_mul (by linarith) (by linarith)]; ring
  have hquarter : Real.log ρ / 4 ≤ Real.log (R - 1) := by
    have h1 : Real.log R ≤ 2 * Real.log (R - 1) := by
      have h2 : R ≤ (R - 1) ^ 2 := by nlinarith
      have h3 := Real.log_le_log (by linarith) h2
      rwa [Real.log_pow, Nat.cast_ofNat] at h3
    rw [hlR]; linarith
  have hcard' : (Multiset.card A : ℝ) ≤ 4 * Γ / Real.log ρ := by
    rw [le_div_iff₀ hlρ]
    have := mul_le_mul_of_nonneg_left hquarter (Nat.cast_nonneg (α := ℝ) (Multiset.card A))
    linarith
  have hfs : ∀ s ∈ Set.Icc (1:ℝ) (1 + 1 / K),
      elog ‖(F.map fun ζ => 1 - (s:ℂ) / ζ).prod‖ ≤ ENNReal.ofReal (4 * Γ / (R - 2)) := fun s hs => by
    have hs2 : ‖(s:ℂ)‖ ≤ 2 := by
      rw [Complex.norm_real, Real.norm_of_nonneg (by linarith [hs.1])]
      refine hs.2.trans ?_
      have := (div_le_one hK').2 hK1
      linarith
    have h1 := far_lower F R Γ (by linarith) hΓ hF
      (fun z hz => hfar z (hz.le.trans (by nlinarith))) s hs2
    refine (elog_anti (Real.exp_pos _).le h1).trans (le_of_eq ?_)
    rw [elog, ite_eq_right (Real.exp_pos _).ne', Real.log_exp, neg_neg]
  have hl4 : Real.log 4 ≤ 2 := by
    have h1 : Real.log 4 = 2 * Real.log 2 := by
      rw [show (4:ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
    have := Real.log_le_sub_one_of_pos (by norm_num : (0:ℝ) < 2); linarith
  have hl4' : 0 ≤ Real.log 4 := Real.log_nonneg (by norm_num)
  have hmain : (K : ENNReal) * ∫⁻ s in Set.Icc (1:ℝ) (1 + 1 / K), elog (‖q.eval (s:ℂ)‖ / ‖q.eval 0‖) ≤
      Multiset.card A * ENNReal.ofReal (Real.log 4 + Real.log K + 2) + ENNReal.ofReal (4 * Γ / (R - 2)) := by
    have hm : Measurable fun s : ℝ => (A.map fun ζ => elog ‖1 - (s:ℂ) / ζ‖).sum := by
      clear hcard hcard' hsplit
      induction A using Multiset.induction_on with
      | empty => simp
      | cons a A ih => simp only [Multiset.map_cons, Multiset.sum_cons]; exact (measurable_elog_factor a).add ih
    calc _ ≤ (K : ENNReal) * ∫⁻ s in Set.Icc (1:ℝ) (1 + 1 / K),
          ((A.map fun ζ => elog ‖1 - (s:ℂ) / ζ‖).sum + ENNReal.ofReal (4 * Γ / (R - 2))) := by
          refine mul_le_mul_right ?_ _
          refine setLIntegral_mono' measurableSet_Icc fun s hs => ?_
          rw [hsplit]
          exact (elog_mul_le _ _).trans (add_le_add (elog_multiset A s) (hfs s hs))
      _ ≤ _ := by
          rw [lintegral_add_left hm, mul_add, lintegral_const, Measure.restrict_apply_univ,
            Real.volume_Icc, show (1:ℝ) + 1 / K - 1 = 1 / K by ring]
          refine add_le_add (near_avg K hK A fun ζ h => (hA ζ h).1) (le_of_eq ?_)
          rw [mul_left_comm, ← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul hK'.le,
            mul_one_div_cancel hK'.ne', ENNReal.ofReal_one, mul_one]
  refine hmain.trans ?_
  rw [← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul (Nat.cast_nonneg _),
    ← ENNReal.ofReal_add (by positivity) (div_nonneg (by linarith) (by linarith))]
  refine ENNReal.ofReal_le_ofReal ?_
  have h1 : (Multiset.card A : ℝ) * (Real.log 4 + Real.log K + 2) ≤
      4 * Γ / Real.log ρ * (4 + Real.log K) :=
    mul_le_mul hcard' (by linarith) (by positivity) (by positivity)
  have h2 : 4 * Γ / (R - 2) ≤ 16 * Γ / Real.log ρ := by
    rw [div_le_div_iff₀ (by linarith) hlρ]
    have h3 : Real.log R ≤ R - 1 := Real.log_le_sub_one_of_pos (by linarith)
    have h4 : Real.log ρ ≤ 4 * (R - 2) := by rw [hlR]; linarith
    nlinarith
  have h3 : 4 * Γ / Real.log ρ * (4 + Real.log K) + 16 * Γ / Real.log ρ ≤
      32 * (1 + Real.log K) * Γ / Real.log ρ := by
    have h5 : 0 ≤ Γ / Real.log ρ := by positivity
    have e1 : 4 * Γ / Real.log ρ * (4 + Real.log K) + 16 * Γ / Real.log ρ =
        (Γ / Real.log ρ) * (32 + 4 * Real.log K) := by ring
    have e2 : 32 * (1 + Real.log K) * Γ / Real.log ρ = (Γ / Real.log ρ) * (32 + 32 * Real.log K) := by ring
    rw [e1, e2]
    exact mul_le_mul_of_nonneg_left (by linarith) h5
  linarith
end QS
end

/-! ### Part Disc -/
section
open Matrix Polynomial MeasureTheory
open scoped Kronecker
namespace QS
variable {P : Type*} [Fintype P] [DecidableEq P]

lemma elog_one : elog 1 = 0 := by simp [elog]

lemma elog_mul {x y : ℝ} (hx : 0 ≤ x) (hx1 : x ≤ 1) (hy : 0 ≤ y) (hy1 : y ≤ 1) :
    elog (x * y) = elog x + elog y := by
  unfold elog
  by_cases h : x = 0
  · simp [h]
  by_cases h' : y = 0
  · simp [h']
  rw [ite_eq_right h, ite_eq_right h', ite_eq_right (mul_ne_zero h h'), Real.log_mul h h', neg_add,
    ENNReal.ofReal_add (neg_nonneg.2 (Real.log_nonpos hx hx1)) (neg_nonneg.2 (Real.log_nonpos hy hy1))]

lemma elog_prod {ι : Type*} (s : Finset ι) (x : ι → ℝ) (h0 : ∀ i ∈ s, 0 ≤ x i) (h1 : ∀ i ∈ s, x i ≤ 1) :
    elog (∏ i ∈ s, x i) = ∑ i ∈ s, elog (x i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [elog]
  | insert a s ha ih =>
    have h0' : ∀ i ∈ s, 0 ≤ x i := fun i hi => h0 i (Finset.mem_insert_of_mem hi)
    have h1' : ∀ i ∈ s, x i ≤ 1 := fun i hi => h1 i (Finset.mem_insert_of_mem hi)
    rw [Finset.prod_insert ha, Finset.sum_insert ha, elog_mul (h0 a (Finset.mem_insert_self _ _))
      (h1 a (Finset.mem_insert_self _ _)) (Finset.prod_nonneg h0') (Finset.prod_le_one₀ h0' h1'), ih h0' h1']

/-- Commutator with `M` as a matrix. -/
noncomputable def adM (M : Matrix P P ℂ) : Matrix (P × P) (P × P) ℂ :=
  M ⊗ₖ (1 : Matrix P P ℂ) - (1 : Matrix P P ℂ) ⊗ₖ M

omit [Fintype P] in
lemma adM_add_smul (A W : Matrix P P ℂ) (z : ℂ) : adM (A + z • W) = adM A + z • adM W := by
  simp only [adM, Matrix.add_kronecker, Matrix.kronecker_add, Matrix.smul_kronecker,
    Matrix.kronecker_smul, smul_sub]; abel

omit [Fintype P] in
lemma adM_diagonal (L : P → ℝ) : adM (diagonal fun j => (L j : ℂ)) =
    diagonal fun J : P × P => ((L J.1 - L J.2 : ℝ) : ℂ) := by
  ext ⟨j, k⟩ ⟨j', k'⟩
  simp only [adM, Matrix.sub_apply, Matrix.kroneckerMap_apply, diagonal_apply, one_apply, Prod.mk.injEq]
  by_cases h1 : j = j' <;> by_cases h2 : k = k' <;> simp [h1, h2]

omit [Fintype P] in
lemma adM_diag_zero {W : Matrix P P ℂ} (hW : ∀ j, W j j = 0) (J : P × P) : adM W J J = 0 := by
  simp [adM, hW]

lemma charpoly_adM_conj (U M : Matrix P P ℂ) (hU : star U * U = 1) :
    (-(adM (star U * M * U))).charpoly = (-(adM M)).charpoly := by
  have h1 : -(adM (star U * M * U)) = (star U ⊗ₖ star U) * (-(adM M)) * (U ⊗ₖ U) := by
    simp only [adM, Matrix.mul_neg, Matrix.neg_mul, Matrix.mul_sub, Matrix.sub_mul,
      ← Matrix.mul_kronecker_mul, Matrix.mul_one, hU]
  rw [h1, Matrix.mul_assoc, Matrix.charpoly_mul_comm, Matrix.mul_assoc, ← Matrix.mul_kronecker_mul,
    mul_eq_one_comm.1 hU, Matrix.one_kronecker_one, Matrix.mul_one]

lemma diag_conj {M : Matrix P P ℂ} (hM : M.IsHermitian) :
    star (hM.eigenvectorUnitary : Matrix P P ℂ) * M * (hM.eigenvectorUnitary : Matrix P P ℂ) =
      diagonal fun j => (hM.eigenvalues j : ℂ) := by
  have h := hM.conjStarAlgAut_star_eigenvectorUnitary
  rw [Unitary.conjStarAlgAut_star_apply] at h
  exact h

lemma charpoly_adM_hermitian {M : Matrix P P ℂ} (hM : M.IsHermitian) :
    (-(adM M)).charpoly = (-(adM (diagonal fun j => (hM.eigenvalues j : ℂ)))).charpoly := by
  rw [← diag_conj hM, charpoly_adM_conj _ _ (Unitary.coe_star_mul_self hM.eigenvectorUnitary)]

lemma charpoly_adM_diagonal (L : P → ℝ) : (-(adM (diagonal fun j => (L j : ℂ)))).charpoly =
    ∏ J : P × P, (X + C ((L J.1 - L J.2 : ℝ) : ℂ)) := by
  rw [adM_diagonal, Matrix.diagonal_neg, charpoly_diagonal]
  refine Finset.prod_congr rfl fun J _ => ?_
  simp only [Pi.neg_apply, map_neg, sub_neg_eq_add]

lemma prod_pairs {R : Type*} [CommMonoid R] (f : P × P → R) :
    ∏ J, f J = (∏ j, f (j, j)) * ∏ J ∈ (Finset.univ : Finset P).offDiag, f J := by
  rw [← Finset.prod_diag, ← Finset.prod_union (Finset.disjoint_diag_offDiag _), Finset.diag_union_offDiag,
    Finset.univ_product_univ]

lemma coeff_adM_diagonal (L : P → ℝ) :
    (-(adM (diagonal fun j => (L j : ℂ)))).charpoly.coeff (Fintype.card P) =
      ∏ J ∈ (Finset.univ : Finset P).offDiag, ((L J.1 - L J.2 : ℝ) : ℂ) := by
  rw [charpoly_adM_diagonal, prod_pairs]
  simp only [sub_self, Complex.ofReal_zero, map_zero, add_zero, Finset.prod_const, Finset.card_univ]
  have := Polynomial.coeff_X_pow_mul (∏ J ∈ (Finset.univ : Finset P).offDiag,
    (X + C ((L J.1 - L J.2 : ℝ) : ℂ))) (Fintype.card P) 0
  rw [zero_add] at this
  rw [this, Polynomial.coeff_zero_prod]
  simp

lemma norm_I_mul_add (κ x : ℝ) : ‖Complex.I * κ + (x : ℂ)‖ = dk κ x := by
  rw [Complex.norm_eq_sqrt_sq_add_sq, dk]; simp

lemma dk_zero {κ : ℝ} (hκ : 0 < κ) : dk κ 0 = κ := by simp [dk, Real.sqrt_sq hκ.le]

lemma abs_le_dk (κ x : ℝ) : |x| ≤ dk κ x := Real.abs_le_sqrt (by nlinarith [sq_nonneg κ])

lemma norm_eval_adM_diagonal (κ : ℝ) (L : P → ℝ) :
    ‖(-(adM (diagonal fun j => (L j : ℂ)))).charpoly.eval (Complex.I * κ)‖ =
      ∏ J : P × P, dk κ (L J.1 - L J.2) := by
  rw [charpoly_adM_diagonal, Polynomial.eval_prod, norm_prod]
  refine Finset.prod_congr rfl fun J _ => ?_
  rw [eval_add, eval_X, eval_C, norm_I_mul_add]

/-- The logarithmic deficit of the level differences of `M` at scale `κ`. -/
noncomputable def Dd (κ : ℝ) (M : Matrix P P ℂ) : ENNReal :=
  elog (‖(-(adM M)).charpoly.coeff (Fintype.card P)‖ * κ ^ Fintype.card P /
    ‖(-(adM M)).charpoly.eval (Complex.I * κ)‖)

lemma Dd_hermitian (κ : ℝ) {M : Matrix P P ℂ} (hM : M.IsHermitian) :
    Dd κ M = Dd κ (diagonal fun j => (hM.eigenvalues j : ℂ)) := by
  unfold Dd; rw [charpoly_adM_hermitian hM]

lemma Dd_conj (κ : ℝ) (U M : Matrix P P ℂ) (hU : star U * U = 1) : Dd κ (star U * M * U) = Dd κ M := by
  unfold Dd; rw [charpoly_adM_conj U M hU]

theorem Dd_diagonal {κ : ℝ} (hκ : 0 < κ) (L : P → ℝ) : Dd κ (diagonal fun j => (L j : ℂ)) =
    ∑ J ∈ (Finset.univ : Finset P).offDiag, elog (|L J.1 - L J.2| / dk κ (L J.1 - L J.2)) := by
  unfold Dd
  rw [norm_eval_adM_diagonal, coeff_adM_diagonal, norm_prod, prod_pairs (fun J => dk κ (L J.1 - L J.2))]
  simp only [sub_self, dk_zero hκ, Finset.prod_const, Finset.card_univ]
  rw [mul_comm, mul_div_mul_left _ _ (pow_ne_zero _ hκ.ne'), ← Finset.prod_div_distrib, elog_prod]
  · simp only [Complex.norm_real, Real.norm_eq_abs]
  · exact fun J _ => div_nonneg (norm_nonneg _) (dk_pos hκ _).le
  · exact fun J _ => by
      rw [Complex.norm_real, Real.norm_eq_abs]
      exact div_le_one_of_le₀ (abs_le_dk _ _) (dk_pos hκ _).le
end QS
end

/-! ### Part EhDd -/
section
open Matrix MeasureTheory
namespace QS
open QuantumSun

lemma lintegral_tail {κ : ℝ} (hκ : 0 < κ) :
    ∫⁻ y, (Set.Ioi κ).indicator (fun y : ℝ => ENNReal.ofReal (κ ^ 2 / 2 * y ^ (-2 : ℝ))) y =
      ENNReal.ofReal (κ / 2) := by
  have hint : IntegrableOn (fun y : ℝ => κ ^ 2 / 2 * y ^ (-2 : ℝ)) (Set.Ioi κ) :=
    (integrableOn_Ioi_rpow_of_lt (by norm_num) hκ).const_mul _
  rw [lintegral_indicator measurableSet_Ioi, ← ofReal_integral_eq_lintegral_ofReal hint
    ((ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun y hy =>
      mul_nonneg (by positivity) (Real.rpow_nonneg (hκ.trans hy).le _))),
    integral_const_mul, integral_Ioi_rpow_of_lt (by norm_num) hκ]
  congr 1
  norm_num
  rw [Real.rpow_neg_one]; field_simp

noncomputable def rk (κ y : ℝ) : ENNReal := elog (|y| / dk κ y)

lemma measurable_dk (κ : ℝ) : Measurable (dk κ) := by unfold dk; fun_prop
lemma measurable_rk (κ : ℝ) : Measurable (rk κ) :=
  measurable_elog.comp (continuous_abs.measurable.div (measurable_dk κ))

lemma rk_le {κ : ℝ} (hκ : 0 < κ) {y : ℝ} (hy : y ≠ 0) : rk κ y ≤
    ((Set.Icc (-κ) κ).indicator (fun _ => ENNReal.ofReal (1 / 2)) y + ENNReal.ofReal (-Real.log (κ⁻¹ * (y - 0)))) +
      ((Set.Ioi κ).indicator (fun y : ℝ => ENNReal.ofReal (κ ^ 2 / 2 * y ^ (-2 : ℝ))) y +
        (Set.Ioi κ).indicator (fun y : ℝ => ENNReal.ofReal (κ ^ 2 / 2 * y ^ (-2 : ℝ))) (-y)) := by
  have hay : 0 < |y| := abs_pos.2 hy
  have hd := dk_pos hκ y
  have hval : rk κ y = ENNReal.ofReal (Real.log (dk κ y) - Real.log |y|) := by
    unfold rk elog
    rw [ite_eq_right (div_pos hay hd).ne', Real.log_div hay.ne' hd.ne']; congr 1; ring
  have hlog : 2 * Real.log (dk κ y) = Real.log (y ^ 2 + κ ^ 2) := by rw [← dk_sq, Real.log_pow]; norm_num
  have hy2 : 2 * Real.log |y| = Real.log (y ^ 2) := by rw [← sq_abs, Real.log_pow]; norm_num
  rw [hval]
  by_cases h1 : |y| ≤ κ
  · refine le_add_right ?_
    rw [Set.indicator_of_mem (show y ∈ Set.Icc (-κ) κ from abs_le.1 h1), sub_zero, ← Real.log_abs (κ⁻¹ * y),
      abs_mul, abs_of_pos (inv_pos.2 hκ), Real.log_mul (inv_pos.2 hκ).ne' hay.ne', Real.log_inv]
    have hle : Real.log |y| ≤ Real.log κ := Real.log_le_log hay h1
    rw [← ENNReal.ofReal_add (by norm_num) (by linarith)]
    refine ENNReal.ofReal_le_ofReal ?_
    have h2 : Real.log (y ^ 2 + κ ^ 2) ≤ Real.log (2 * κ ^ 2) := by
      refine Real.log_le_log (by positivity) ?_
      have := sq_le_sq' (by linarith [abs_nonneg y]) h1
      rw [sq_abs] at this; linarith
    rw [Real.log_mul (by norm_num) (by positivity), Real.log_pow] at h2
    have h3 := Real.log_le_sub_one_of_pos (show (0:ℝ) < 2 by norm_num)
    push_cast at h2
    linarith
  · have h1' := not_le.1 h1
    refine le_add_left ?_
    have key : ENNReal.ofReal (Real.log (dk κ y) - Real.log |y|) ≤ ENNReal.ofReal (κ ^ 2 / 2 * |y| ^ (-2 : ℝ)) := by
      refine ENNReal.ofReal_le_ofReal ?_
      have hp : (0:ℝ) < y ^ 2 := by positivity
      have h2 : Real.log (y ^ 2 + κ ^ 2) - Real.log (y ^ 2) ≤ κ ^ 2 / y ^ 2 := by
        rw [← Real.log_div (by positivity) hp.ne']
        have h3 := Real.log_le_sub_one_of_pos (show 0 < (y ^ 2 + κ ^ 2) / y ^ 2 by positivity)
        have h4 : (y ^ 2 + κ ^ 2) / y ^ 2 - 1 = κ ^ 2 / y ^ 2 := by field_simp; ring
        linarith
      have h5 : |y| ^ (-2 : ℝ) = 1 / y ^ 2 := by
        rw [Real.rpow_neg hay.le, one_div]; norm_num
      rw [h5]
      have h6 : κ ^ 2 / 2 * (1 / y ^ 2) = κ ^ 2 / y ^ 2 / 2 := by ring
      linarith
    refine key.trans ?_
    rcases le_total 0 y with h | h
    · rw [abs_of_nonneg h] at *
      rw [Set.indicator_of_mem (show y ∈ Set.Ioi κ from h1')]
      exact le_add_right le_rfl
    · rw [abs_of_nonpos h] at *
      rw [Set.indicator_of_mem (show -y ∈ Set.Ioi κ from h1')]
      exact le_add_left le_rfl

theorem lintegral_rk {κ : ℝ} (hκ : 0 < κ) : ∫⁻ y, rk κ y ≤ ENNReal.ofReal (4 * κ) := by
  set B : ℝ → ENNReal := (Set.Ioi κ).indicator fun y : ℝ => ENNReal.ofReal (κ ^ 2 / 2 * y ^ (-2 : ℝ)) with hB
  have hBm : Measurable B := (by fun_prop : Measurable fun y : ℝ => ENNReal.ofReal (κ ^ 2 / 2 * y ^ (-2 : ℝ))).indicator measurableSet_Ioi
  set A : ℝ → ENNReal := (Set.Icc (-κ) κ).indicator fun _ => ENNReal.ofReal (1 / 2) with hA
  have hAm : Measurable A := measurable_const.indicator measurableSet_Icc
  have hLm : Measurable fun y : ℝ => ENNReal.ofReal (-Real.log (κ⁻¹ * (y - 0))) := by fun_prop
  calc ∫⁻ y, rk κ y ≤ ∫⁻ y, ((A y + ENNReal.ofReal (-Real.log (κ⁻¹ * (y - 0)))) + (B y + B (-y))) := by
        refine lintegral_mono_ae ?_
        filter_upwards [compl_mem_ae_iff.2 (measure_singleton (0:ℝ))] with y hy
        exact rk_le hκ hy
    _ = ENNReal.ofReal (4 * κ) := by
        have e1 : ∫⁻ y, B (-y) = ∫⁻ y, B y := (Measure.measurePreserving_neg volume).lintegral_comp hBm
        rw [lintegral_add_left (show Measurable fun y => A y + ENNReal.ofReal (-Real.log (κ⁻¹ * (y - 0))) from
          hAm.add hLm), lintegral_add_left hAm, lintegral_add_left hBm, e1, hB,
          lintegral_tail hκ, lintegral_neg_log_scaled _ (inv_pos.2 hκ), hA, lintegral_indicator measurableSet_Icc,
          lintegral_const, Measure.restrict_apply_univ, Real.volume_Icc, ← ENNReal.ofReal_mul (by norm_num),
          show (1 / 2 : ℝ) * (κ - -κ) = κ by ring, ← ENNReal.ofReal_add hκ.le (by positivity),
          ← ENNReal.ofReal_add (by positivity) (by positivity),
          ← ENNReal.ofReal_add (by positivity) (by positivity)]
        congr 1; field_simp; ring

lemma lintegral_rk_affine {κ : ℝ} (hκ : 0 < κ) {c : ℝ} (hc : 2 ≤ |c|) (x : ℝ) :
    ∫⁻ t, rk κ (x + c * t) ∂uniform ≤ ENNReal.ofReal (2 * κ) := by
  have hc0 : c ≠ 0 := by rintro rfl; norm_num at hc
  calc _ ≤ ∫⁻ t, rk κ (x + c * t) := lintegral_mono' Measure.restrict_le_self le_rfl
    _ = ENNReal.ofReal |c⁻¹| * ∫⁻ y, rk κ y := lintegral_comp_affine (measurable_rk κ) hc0 x
    _ ≤ ENNReal.ofReal (1 / 2) * ENNReal.ofReal (4 * κ) := by
        gcongr
        · rw [abs_inv, one_div]; exact inv_anti₀ (by norm_num) hc
        · exact lintegral_rk hκ
    _ = _ := by rw [← ENNReal.ofReal_mul (by norm_num)]; congr 1; ring

variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K : ℕ}

lemma sg_sub_abs {σ τ : Spins K} {s : Fin K} (h : σ s ≠ τ s) : |sg σ s - sg τ s| = 2 := by
  unfold sg; cases h1 : σ s <;> cases h2 : τ s <;> simp_all <;> norm_num

lemma lintegral_rk_spin {κ : ℝ} (hκ : 0 < κ) (x : ℝ) {σ τ : Spins K} (h : σ ≠ τ) :
    ∫⁻ h, rk κ (x + (spinSum σ h - spinSum τ h)) ∂piU K ≤ ENNReal.ofReal (2 * κ) := by
  obtain ⟨s, hs⟩ := Function.ne_iff.1 h
  refine lintegral_pi_le_single s ((measurable_rk κ).comp
    (((measurable_spinSum σ).sub (measurable_spinSum τ)).const_add x)) fun z => ?_
  refine le_trans (le_of_eq ?_) (lintegral_rk_affine hκ (sg_sub_abs hs).ge
    (x + (spinSum σ (Function.update z s 0) - spinSum τ (Function.update z s 0))))
  refine lintegral_congr fun a => ?_
  change rk κ (x + (spinSum σ (Function.update z s a) - spinSum τ (Function.update z s a))) = _
  rw [spinSum_update σ z s a, spinSum_update τ z s a]
  congr 1; ring

/-- Mean deficit after adding `K` random fields. -/
theorem lintegral_Dd_free {κ : ℝ} (hκ : 0 < κ) (E : ι → ℝ) :
    ∫⁻ h, Dd κ (diagonal fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) ∂piU K ≤
      2 ^ K * Dd κ (diagonal fun a => (E a : ℂ)) +
        ENNReal.ofReal (2 * κ * (Fintype.card (ι × Spins K)) ^ 2) := by
  have h1 : ∀ h : Fin K → ℝ, Dd κ (diagonal fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) =
      ∑ J ∈ (Finset.univ : Finset (ι × Spins K)).offDiag,
        rk κ ((E J.1.1 - E J.2.1) + (spinSum J.1.2 h - spinSum J.2.2 h)) := fun h => by
    rw [Dd_diagonal hκ fun p : ι × Spins K => E p.1 + spinSum p.2 h]
    refine Finset.sum_congr rfl fun J _ => ?_
    unfold rk
    have : E J.1.1 + spinSum J.1.2 h - (E J.2.1 + spinSum J.2.2 h) =
      (E J.1.1 - E J.2.1) + (spinSum J.1.2 h - spinSum J.2.2 h) := by ring
    rw [this]
  have hm : ∀ J : (ι × Spins K) × (ι × Spins K), Measurable fun h : Fin K → ℝ =>
      rk κ ((E J.1.1 - E J.2.1) + (spinSum J.1.2 h - spinSum J.2.2 h)) := fun J =>
    (measurable_rk κ).comp (((measurable_spinSum _).sub (measurable_spinSum _)).const_add _)
  simp only [h1]
  rw [lintegral_finsetSum _ fun J _ => hm J]
  calc _ ≤ ∑ J ∈ (Finset.univ : Finset (ι × Spins K)).offDiag,
        ((if J.1.2 = J.2.2 then (if J.1.1 = J.2.1 then 0 else rk κ (E J.1.1 - E J.2.1)) else 0) +
          ENNReal.ofReal (2 * κ)) := by
        refine Finset.sum_le_sum fun J hJ => ?_
        by_cases hs : J.1.2 = J.2.2
        · have hne : J.1.1 ≠ J.2.1 := fun h => (Finset.mem_offDiag.1 hJ).2.2 (Prod.ext h hs)
          simp [hs, hne]
        · rw [ite_eq_right hs, zero_add]
          exact lintegral_rk_spin hκ _ hs
    _ ≤ ∑ J : (ι × Spins K) × (ι × Spins K),
        ((if J.1.2 = J.2.2 then (if J.1.1 = J.2.1 then 0 else rk κ (E J.1.1 - E J.2.1)) else 0) +
          ENNReal.ofReal (2 * κ)) := Finset.sum_le_sum_of_subset (Finset.subset_univ _)
    _ = _ := by
        rw [Finset.sum_add_distrib]
        congr 1
        · have h2 : Dd κ (diagonal fun a => (E a : ℂ)) =
              ∑ a, ∑ b, if a = b then 0 else rk κ (E a - E b) := by
            rw [Dd_diagonal hκ E, ← Fintype.sum_prod_type (fun J : ι × ι => if J.1 = J.2 then 0 else rk κ (E J.1 - E J.2))]
            rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun J : ι × ι => J.1 = J.2)]
            rw [Finset.sum_eq_zero (s := Finset.univ.filter fun J : ι × ι => J.1 = J.2), zero_add]
            · refine Finset.sum_congr ?_ fun J hJ => ?_
              · ext J; simp
              · rw [ite_eq_right (Finset.mem_filter.1 hJ).2]; rfl
            · intro J hJ; rw [ite_eq_left (Finset.mem_filter.1 hJ).2]
          rw [h2, Fintype.sum_prod_type]
          simp only [Fintype.sum_prod_type]
          simp only [Finset.sum_ite_eq, Finset.mem_univ, ite_true]
          simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
          rw [← Finset.mul_sum]
          simp
        · rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, Fintype.card_prod (ι × Spins K),
            ← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul (Nat.cast_nonneg _)]
          congr 1; push_cast; ring
end QS
end

/-! ### Part Step1 -/
section
open Matrix Polynomial MeasureTheory
open scoped Kronecker
namespace QS
variable {P : Type*} [Fintype P] [DecidableEq P]

/-- Second-order sum for the level differences. -/
noncomputable abbrev Sd (κ : ℝ) (L : P → ℝ) (W : Matrix P P ℂ) : ℝ :=
  Sk κ (fun J : P × P => L J.1 - L J.2) (adM W)

/-- The numerator: the product of all level differences. -/
noncomputable abbrev qd (M : Matrix P P ℂ) : ℝ := ‖(-(adM M)).charpoly.coeff (Fintype.card P)‖

noncomputable abbrev Pd (κ : ℝ) (L : P → ℝ) : ℝ := ∏ J : P × P, dk κ (L J.1 - L J.2)

lemma Pd_pos {κ : ℝ} (hκ : 0 < κ) (L : P → ℝ) : 0 < Pd κ L := Finset.prod_pos fun _ _ => dk_pos hκ _

lemma qd_growth {κ : ℝ} (hκ : 0 < κ) (L : P → ℝ) (W : Matrix P P ℂ) (hW : ∀ j, W j j = 0) (z : ℂ) :
    ‖(-(adM (diagonal (fun j => (L j : ℂ)) + z • W))).charpoly.coeff (Fintype.card P)‖ ≤
      Pd κ L * Real.exp (‖z‖ ^ 2 * Sd κ L W / 2) / κ ^ Fintype.card P := by
  rw [adM_add_smul, adM_diagonal]
  exact coeff_growth hκ (fun J : P × P => L J.1 - L J.2) (Equiv.prodComm P P)
    (fun J => by simp) (adM W) (adM_diag_zero hW) _ z

lemma dz_growth {κ : ℝ} (hκ : 0 < κ) (L : P → ℝ) (W : Matrix P P ℂ) (hW : ∀ j, W j j = 0) :
    ‖(-(adM (diagonal (fun j => (L j : ℂ)) + W))).charpoly.eval (Complex.I * κ)‖ ≤
      Pd κ L * Real.exp (Sd κ L W / 2) := by
  have h1 := adM_add_smul (diagonal fun j => (L j : ℂ)) W 1
  rw [one_smul] at h1
  rw [h1, adM_diagonal, eval_charpoly_neg, scalar_add_diagonal]
  have := det_growth hκ (fun J : P × P => L J.1 - L J.2) (adM W) (adM_diag_zero hW) (Complex.I * κ) 1
    (circle_sum hκ _ (Equiv.prodComm P P) (fun J => by simp) (by simp [abs_of_pos hκ])).le
  simpa using this

lemma eval_hermitian_ne {κ : ℝ} (hκ : 0 < κ) {M : Matrix P P ℂ} (hM : M.IsHermitian) :
    0 < ‖(-(adM M)).charpoly.eval (Complex.I * κ)‖ := by
  rw [charpoly_adM_hermitian hM, norm_eval_adM_diagonal]
  exact Pd_pos hκ _

/-- Comparison of the deficits before and after switching on the coupling. -/
theorem step_pointwise {κ : ℝ} (hκ : 0 < κ) (L : P → ℝ) (W : Matrix P P ℂ) (hW : ∀ j, W j j = 0)
    (hH : (diagonal (fun j => (L j : ℂ)) + W).IsHermitian) :
    Dd κ (diagonal (fun j => (L j : ℂ)) + W) ≤
      elog (qd (diagonal (fun j => (L j : ℂ)) + W) / qd (diagonal fun j => (L j : ℂ))) +
        Dd κ (diagonal fun j => (L j : ℂ)) + ENNReal.ofReal (Sd κ L W / 2) := by
  have hN : 0 < κ ^ Fintype.card P := pow_pos hκ _
  have hP := Pd_pos hκ L
  have hd := eval_hermitian_ne hκ hH
  have h1 := dz_growth hκ L W hW
  by_cases h0 : qd (diagonal fun j => (L j : ℂ)) = 0
  · have : Dd κ (diagonal fun j => (L j : ℂ)) = ⊤ := by
      unfold Dd; rw [show ‖(-(adM (diagonal fun j => (L j : ℂ)))).charpoly.coeff (Fintype.card P)‖ = 0 from h0]
      simp [elog]
    rw [this]; simp
  have e1 : ‖(-(adM (diagonal fun j => (L j : ℂ)))).charpoly.eval (Complex.I * κ)‖ = Pd κ L :=
    norm_eval_adM_diagonal κ L
  have h2 : elog (Pd κ L / ‖(-(adM (diagonal (fun j => (L j : ℂ)) + W))).charpoly.eval (Complex.I * κ)‖) ≤
      ENNReal.ofReal (Sd κ L W / 2) := by
    unfold elog
    rw [ite_eq_right (div_pos hP hd).ne']
    refine ENNReal.ofReal_le_ofReal ?_
    rw [Real.log_div hP.ne' hd.ne']
    have h3 := Real.log_le_log hd h1
    rw [Real.log_mul hP.ne' (Real.exp_pos _).ne', Real.log_exp] at h3
    linarith
  calc Dd κ (diagonal (fun j => (L j : ℂ)) + W) = elog ((qd (diagonal (fun j => (L j : ℂ)) + W) /
        qd (diagonal fun j => (L j : ℂ))) * (qd (diagonal fun j => (L j : ℂ)) * κ ^ Fintype.card P / Pd κ L) *
        (Pd κ L / ‖(-(adM (diagonal (fun j => (L j : ℂ)) + W))).charpoly.eval (Complex.I * κ)‖)) := by
        unfold Dd; congr 1; field_simp
    _ ≤ _ := by
        refine (elog_mul_le _ _).trans (add_le_add ((elog_mul_le _ _).trans (add_le_add le_rfl (le_of_eq ?_))) h2)
        unfold Dd; rw [e1]

/-- The averaged loss along a ray in the coupling. -/
theorem step_avg {κ : ℝ} (hκ : 0 < κ) (L : P → ℝ) (W : Matrix P P ℂ) (hW : ∀ j, W j j = 0)
    {ρ : ℝ} (hρ : 16 ≤ ρ) (K : ℕ) (hK : 1 ≤ K) :
    (K : ENNReal) * ∫⁻ s in Set.Icc (1:ℝ) (1 + 1 / K),
        elog (qd (diagonal (fun j => (L j : ℂ)) + (s : ℂ) • W) / qd (diagonal fun j => (L j : ℂ))) ≤
      ENNReal.ofReal (32 * (1 + Real.log K) / Real.log ρ) *
        (Dd κ (diagonal fun j => (L j : ℂ)) + ENNReal.ofReal (ρ ^ 2 * Sd κ L W / 2) + 1) := by
  have hN : 0 < κ ^ Fintype.card P := pow_pos hκ _
  have hP := Pd_pos hκ L
  have hK1 : (1:ℝ) ≤ K := by exact_mod_cast hK
  have hlK : 0 ≤ Real.log K := Real.log_nonneg hK1
  have hlρ : 0 < Real.log ρ := Real.log_pos (by linarith)
  have hS : 0 ≤ Sd κ L W := Sk_nonneg hκ _ _
  have e1 : ‖(-(adM (diagonal fun j => (L j : ℂ)))).charpoly.eval (Complex.I * κ)‖ = Pd κ L :=
    norm_eval_adM_diagonal κ L
  by_cases h0 : qd (diagonal fun j => (L j : ℂ)) = 0
  · have : Dd κ (diagonal fun j => (L j : ℂ)) = ⊤ := by
      unfold Dd; rw [show ‖(-(adM (diagonal fun j => (L j : ℂ)))).charpoly.coeff (Fintype.card P)‖ = 0 from h0]
      simp [elog]
    rw [this, top_add, top_add, ENNReal.mul_top (ENNReal.ofReal_pos.2 (by positivity)).ne']
    exact le_top
  have hb : 0 < qd (diagonal fun j => (L j : ℂ)) := lt_of_le_of_ne (norm_nonneg _) (Ne.symm h0)
  set x := qd (diagonal fun j => (L j : ℂ)) * κ ^ Fintype.card P / Pd κ L with hx
  have hx0 : 0 < x := by positivity
  have hx1 : x ≤ 1 := by
    have := qd_growth hκ L W hW 0
    simp only [zero_smul, add_zero, norm_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow,
      zero_mul, zero_div, Real.exp_zero, mul_one] at this
    rw [hx, div_le_one hP]
    rwa [le_div_iff₀ hN] at this
  have hD : Dd κ (diagonal fun j => (L j : ℂ)) = ENNReal.ofReal (-Real.log x) := by
    unfold Dd; rw [e1]; unfold elog; rw [ite_eq_right hx0.ne']
  have hl0 : 0 ≤ -Real.log x := neg_nonneg.2 (Real.log_nonpos hx0.le hx1)
  obtain ⟨q, hq⟩ := exists_coeff_poly (adM (diagonal fun j => (L j : ℂ))) (adM W) (Fintype.card P)
  have hq' : ∀ z : ℂ, ‖q.eval z‖ = qd (diagonal (fun j => (L j : ℂ)) + z • W) := fun z => by
    rw [hq, ← adM_add_smul]
  have hq0 : ‖q.eval 0‖ = qd (diagonal fun j => (L j : ℂ)) := by rw [hq']; simp
  set Γ := -Real.log x + ρ ^ 2 * Sd κ L W / 2 + 1 with hΓ
  have hΓ0 : 0 < Γ := by positivity
  have hbound : ∀ z : ℂ, ‖z‖ ≤ ρ → ‖q.eval z‖ ≤ Real.exp Γ * ‖q.eval 0‖ := fun z hz => by
    rw [hq', hq0]
    refine (qd_growth hκ L W hW z).trans ?_
    have h2 : Pd κ L / κ ^ Fintype.card P = Real.exp (-Real.log x) * qd (diagonal fun j => (L j : ℂ)) := by
      rw [Real.exp_neg, Real.exp_log hx0, hx]; field_simp
    rw [mul_div_right_comm, h2, mul_right_comm, ← Real.exp_add]
    refine mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 ?_) hb.le
    have h3 : ‖z‖ ^ 2 ≤ ρ ^ 2 := pow_le_pow_left₀ (norm_nonneg _) hz 2
    have h4 := mul_le_mul_of_nonneg_right h3 hS
    rw [hΓ]; linarith
  have hJ := lemmaJ q (norm_pos_iff.1 (by rw [hq0]; exact hb)) hρ hΓ0 hbound K hK
  simp only [hq'] at hJ
  rw [zero_smul, add_zero] at hJ
  refine hJ.trans (le_of_eq ?_)
  rw [hD, ← ENNReal.ofReal_one, ← ENNReal.ofReal_add hl0 (by positivity), ← ENNReal.ofReal_add (by positivity) zero_le_one,
    ← ENNReal.ofReal_mul (by positivity)]
  congr 1; rw [hΓ]; ring
end QS
end

/-! ### Part EhS -/
section
open Matrix MeasureTheory
open scoped Kronecker
namespace QS
open QuantumSun

lemma ofReal_dk_le {κ : ℝ} (hκ : 0 < κ) (x y : ℝ) :
    ENNReal.ofReal (1 / (dk κ x * dk κ y)) ≤ gk κ x * gk κ y := by
  have h : ∀ x, 0 < max |x| κ := fun x => lt_max_of_lt_right hκ
  have h2 : ∀ x, max |x| κ ≤ dk κ x := fun x => max_le (abs_le_dk κ x)
    (Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg x]))
  unfold gk
  rw [← ENNReal.ofReal_mul (one_div_nonneg.2 (h x).le), div_mul_div_comm, one_mul]
  exact ENNReal.ofReal_le_ofReal (one_div_le_one_div_of_le (mul_pos (h x) (h y))
    (mul_le_mul (h2 x) (h2 y) (h y).le (dk_pos hκ x).le))

lemma gk_neg (κ x : ℝ) : gk κ (-x) = gk κ x := by unfold gk; rw [abs_neg]

section
variable {P : Type*} [Fintype P] [DecidableEq P]

lemma Sd_le {κ : ℝ} (hκ : 0 < κ) (L : P → ℝ) (W : Matrix P P ℂ) (hW : ∀ j, W j j = 0) :
    ENNReal.ofReal (Sd κ L W) ≤ 2 * ∑ j, ∑ j', ENNReal.ofReal (‖W j j'‖ ^ 2) *
      ∑ k, gk κ (L j - L k) * gk κ (L j' - L k) := by
  have h1 : ∀ J J' : P × P, ENNReal.ofReal (‖adM W J J'‖ ^ 2 / (dk κ (L J.1 - L J.2) * dk κ (L J'.1 - L J'.2))) ≤
      (if J.2 = J'.2 then ENNReal.ofReal (‖W J.1 J'.1‖ ^ 2) * (gk κ (L J.1 - L J.2) * gk κ (L J'.1 - L J'.2)) else 0) +
      (if J.1 = J'.1 then ENNReal.ofReal (‖W J.2 J'.2‖ ^ 2) * (gk κ (L J.1 - L J.2) * gk κ (L J'.1 - L J'.2)) else 0) := by
    rintro ⟨j, k⟩ ⟨j', k'⟩
    have h2 := ofReal_dk_le hκ (L j - L k) (L j' - L k')
    have h3 : ∀ c : ℝ, 0 ≤ c → ENNReal.ofReal (c / (dk κ (L j - L k) * dk κ (L j' - L k'))) ≤
        ENNReal.ofReal c * (gk κ (L j - L k) * gk κ (L j' - L k')) := fun c hc => by
      rw [div_eq_mul_one_div, ENNReal.ofReal_mul hc]; gcongr
    simp only [adM, Matrix.sub_apply, Matrix.kroneckerMap_apply, Matrix.one_apply]
    by_cases hj : j = j' <;> by_cases hk : k = k'
    · subst hj; subst hk; simp [hW]
    · subst hj; simp only [hk, ite_false, mul_zero, zero_sub, ite_true, one_mul, norm_neg, zero_add]
      exact h3 _ (by positivity)
    · subst hk; simp only [hj, ite_false, zero_mul, sub_zero, ite_true, mul_one, add_zero]
      exact h3 _ (by positivity)
    · simp [hj, hk]
  unfold Sd Sk
  rw [ENNReal.ofReal_sum_of_nonneg fun J _ => Finset.sum_nonneg fun J' _ =>
    div_nonneg (by positivity) (mul_nonneg (dk_pos hκ _).le (dk_pos hκ _).le)]
  calc _ ≤ ∑ J : P × P, ∑ J' : P × P,
      ((if J.2 = J'.2 then ENNReal.ofReal (‖W J.1 J'.1‖ ^ 2) * (gk κ (L J.1 - L J.2) * gk κ (L J'.1 - L J'.2)) else 0) +
      (if J.1 = J'.1 then ENNReal.ofReal (‖W J.2 J'.2‖ ^ 2) * (gk κ (L J.1 - L J.2) * gk κ (L J'.1 - L J'.2)) else 0)) := by
        refine Finset.sum_le_sum fun J _ => ?_
        rw [ENNReal.ofReal_sum_of_nonneg fun J' _ =>
          div_nonneg (by positivity) (mul_nonneg (dk_pos hκ _).le (dk_pos hκ _).le)]
        exact Finset.sum_le_sum fun J' _ => h1 J J'
    _ = _ := by
        simp only [Finset.sum_add_distrib, Fintype.sum_prod_type]
        rw [two_mul]
        congr 1
        · simp only [Finset.sum_ite_eq, Finset.mem_univ, ite_true, Finset.mul_sum]
          refine Finset.sum_congr rfl fun j _ => ?_
          rw [Finset.sum_comm]
        · have h4 : ∀ j k : P, (∑ j' : P, ∑ k' : P, if j = j' then ENNReal.ofReal (‖W k k'‖ ^ 2) *
              (gk κ (L j - L k) * gk κ (L j' - L k')) else 0) =
              ∑ k', ENNReal.ofReal (‖W k k'‖ ^ 2) * (gk κ (L k - L j) * gk κ (L k' - L j)) := fun j k => by
            rw [Finset.sum_comm]
            simp only [Finset.sum_ite_eq, Finset.mem_univ, ite_true]
            refine Finset.sum_congr rfl fun k' _ => ?_
            rw [← gk_neg κ (L k - L j), ← gk_neg κ (L k' - L j), neg_sub, neg_sub]
          simp only [h4, Finset.mul_sum]
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [Finset.sum_comm]
end

variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K : ℕ}

/-- Bound for the mean of the triple products. -/
lemma triple_bound {κ : ℝ} (h0 : 0 < κ) (h1 : κ ≤ 1) (x y : ℝ) (σ τ : Spins K) (s : Fin K) :
    ∫⁻ h, gk κ (x + (spinSum σ h - spinSum τ h)) * gk κ (y + (spinSum (flipAt s σ) h - spinSum τ h)) ∂piU K ≤
      ENNReal.ofReal (Lc κ) ^ 2 + ((if τ = σ then gk κ x * ENNReal.ofReal (Lc κ) else 0) +
        (if τ = flipAt s σ then gk κ y * ENNReal.ofReal (Lc κ) else 0)) := by
  have hm1 : Measurable fun h : Fin K → ℝ => gk κ (x + (spinSum σ h - spinSum τ h)) :=
    (measurable_gk κ).comp (((measurable_spinSum _).sub (measurable_spinSum _)).const_add _)
  have hm2 : Measurable fun h : Fin K → ℝ => gk κ (y + (spinSum (flipAt s σ) h - spinSum τ h)) :=
    (measurable_gk κ).comp (((measurable_spinSum _).sub (measurable_spinSum _)).const_add _)
  -- one-variable bound
  have one : ∀ (z : ℝ) (σ' : Spins K) (t : Fin K), σ' t ≠ τ t → ∀ g : Fin K → ℝ,
      ∫⁻ a, gk κ (z + (spinSum σ' (Function.update g t a) - spinSum τ (Function.update g t a))) ∂uniform ≤
        ENNReal.ofReal (Lc κ) := fun z σ' t ht g => by
    refine le_trans (le_of_eq ?_) (lintegral_gk_le h0 h1 (c := sg σ' t - sg τ t) ?_
      (z + (spinSum σ' (Function.update g t 0) - spinSum τ (Function.update g t 0))))
    · refine lintegral_congr fun a => ?_
      rw [spinSum_update σ' g t a, spinSum_update τ g t a]
      congr 1; ring
    · unfold sg; cases h1 : σ' t <;> cases h2 : τ t <;> simp_all <;> norm_num
  by_cases hσ : τ = σ
  · subst hσ
    refine le_add_left (le_add_right ?_)
    rw [ite_eq_left rfl]
    simp only [sub_self, add_zero]
    rw [lintegral_const_mul _ hm2]
    refine mul_le_mul_right (lintegral_pi_le_single s hm2 fun g => one y _ s ?_ g) _
    rw [flipAt_same]; cases τ s <;> simp
  by_cases hσ' : τ = flipAt s σ
  · subst hσ'
    refine le_add_left (le_add_left ?_)
    rw [ite_eq_left rfl]
    simp only [sub_self, add_zero]
    rw [lintegral_mul_const _ hm1, mul_comm]
    refine mul_le_mul_right (lintegral_pi_le_single s hm1 fun g => one x _ s ?_ g) _
    rw [flipAt_same]; cases σ s <;> simp
  refine le_add_right ?_
  -- there is a further coordinate where `σ` and `τ` differ
  obtain ⟨t, hts, ht⟩ : ∃ t, t ≠ s ∧ σ t ≠ τ t := by
    by_contra hcon
    push_neg at hcon
    by_cases hs : σ s = τ s
    · exact hσ (funext fun t => by
        by_cases h : t = s
        · rw [h, hs]
        · rw [hcon t h])
    · refine hσ' (funext fun t => ?_)
      by_cases h : t = s
      · subst h; rw [flipAt_same]; cases h1 : σ t <;> cases h2 : τ t <;> simp_all
      · rw [flipAt_ne h, hcon t h]
  have ht' : flipAt s σ t ≠ τ t := by rw [flipAt_ne hts]; exact ht
  -- one of the two arguments does not depend on `h s`
  have indep : ∀ (σ' : Spins K), σ' s = τ s → ∀ (g : Fin K → ℝ) (a : ℝ),
      spinSum σ' (Function.update g s a) - spinSum τ (Function.update g s a) =
        spinSum σ' (Function.update g s 0) - spinSum τ (Function.update g s 0) := fun σ' h g a => by
    rw [spinSum_update σ' g s a, spinSum_update τ g s a]
    unfold sg; rw [h]; ring
  refine lintegral_pi_le_pair (s := t) (t := s) hts (hm1.mul hm2) fun z => ?_
  change ∫⁻ a, ∫⁻ b, gk κ (x + (spinSum σ (Function.update (Function.update z t a) s b) -
      spinSum τ (Function.update (Function.update z t a) s b))) *
    gk κ (y + (spinSum (flipAt s σ) (Function.update (Function.update z t a) s b) -
      spinSum τ (Function.update (Function.update z t a) s b))) ∂uniform ∂uniform ≤ _
  have mk1 : ∀ (w : ℝ) (σ' : Spins K) (g : Fin K → ℝ), Measurable fun b =>
      gk κ (w + (spinSum σ' (Function.update g s b) - spinSum τ (Function.update g s b))) := fun w σ' g =>
    (measurable_gk κ).comp ((((measurable_spinSum _).comp (measurable_update g)).sub
      ((measurable_spinSum _).comp (measurable_update g))).const_add _)
  have mk2 : ∀ (w : ℝ) (σ' : Spins K), Measurable fun a =>
      gk κ (w + (spinSum σ' (Function.update (Function.update z t a) s 0) -
        spinSum τ (Function.update (Function.update z t a) s 0))) := fun w σ' => by
    have h3 : ∀ a, Function.update (Function.update z t a) s 0 = Function.update (Function.update z s 0) t a :=
      fun a => Function.update_comm hts _ _ _
    simp only [h3]
    exact (measurable_gk κ).comp ((((measurable_spinSum _).comp (measurable_update _)).sub
      ((measurable_spinSum _).comp (measurable_update _))).const_add _)
  have outer : ∀ (w : ℝ) (σ' : Spins K), σ' t ≠ τ t → ∫⁻ a,
      gk κ (w + (spinSum σ' (Function.update (Function.update z t a) s 0) -
        spinSum τ (Function.update (Function.update z t a) s 0))) ∂uniform ≤ ENNReal.ofReal (Lc κ) := fun w σ' h => by
    have h3 : ∀ a, Function.update (Function.update z t a) s 0 = Function.update (Function.update z s 0) t a :=
      fun a => Function.update_comm hts _ _ _
    simp only [h3]
    exact one w σ' t h _
  by_cases hs : σ s = τ s
  · have hs' : flipAt s σ s ≠ τ s := by rw [flipAt_same, hs]; cases τ s <;> simp
    calc _ ≤ ∫⁻ a, gk κ (x + (spinSum σ (Function.update (Function.update z t a) s 0) -
            spinSum τ (Function.update (Function.update z t a) s 0))) * ENNReal.ofReal (Lc κ) ∂uniform := by
          refine lintegral_mono fun a => ?_
          simp only [indep σ hs (Function.update z t a)]
          rw [lintegral_const_mul _ (mk1 y _ _)]
          exact mul_le_mul_right (one y _ s hs' _) _
      _ ≤ _ := by
          rw [lintegral_mul_const _ (mk2 x σ), sq]
          exact mul_le_mul_left (outer x σ ht) _
  · have hs' : flipAt s σ s = τ s := by rw [flipAt_same]; cases h1 : σ s <;> cases h2 : τ s <;> simp_all
    calc _ ≤ ∫⁻ a, ENNReal.ofReal (Lc κ) * gk κ (y + (spinSum (flipAt s σ) (Function.update (Function.update z t a) s 0) -
            spinSum τ (Function.update (Function.update z t a) s 0))) ∂uniform := by
          refine lintegral_mono fun a => ?_
          simp only [indep (flipAt s σ) hs' (Function.update z t a)]
          rw [lintegral_mul_const _ (mk1 x _ _)]
          exact mul_le_mul_left (one x _ s hs _) _
      _ ≤ _ := by
          rw [lintegral_const_mul _ (mk2 y _), sq]
          exact mul_le_mul_right (outer y _ ht') _
end QS
end

/-! ### Part EhS2 -/
section
open Matrix MeasureTheory
open scoped Kronecker
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K : ℕ}

omit [Fintype ι] [DecidableEq ι] in
lemma offV_diag (X : Matrix ι ι ℂ) (v : Fin K → ℝ) (p : ι × Spins K) : offV X v p p = 0 := by
  simp only [offV, Matrix.of_apply]
  rw [Finset.sum_eq_zero, mul_zero]
  intro s _
  refine ite_eq_right ?_
  intro h
  have := congrFun h s
  rw [flipAt_same] at this
  cases h1 : p.2 s <;> simp [h1] at this

/-- Row sums of the resolvent kernel of the inner levels. -/
noncomputable def Gs (κ : ℝ) (E : ι → ℝ) (a : ι) : ENNReal := ∑ c, gk κ (E a - E c)

/-- Uniform (in the coupling) version of the second-order sum. -/
noncomputable def Sbar (κ δ : ℝ) (E : ι → ℝ) (X : Matrix ι ι ℂ) (h : Fin K → ℝ) : ENNReal :=
  2 * ∑ p : ι × Spins K, ∑ q : ι × Spins K,
    ENNReal.ofReal (‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0) *
      ∑ k : ι × Spins K, gk κ ((E p.1 + spinSum p.2 h) - (E k.1 + spinSum k.2 h)) *
        gk κ ((E q.1 + spinSum q.2 h) - (E k.1 + spinSum k.2 h))

lemma Sd_le_Sbar {κ δ : ℝ} (hκ : 0 < κ) (E : ι → ℝ) (X : Matrix ι ι ℂ) (h : Fin K → ℝ) {v : Fin K → ℝ}
    (hv : ∀ s, |v s| ≤ δ) :
    ENNReal.ofReal (Sd κ (fun p : ι × Spins K => E p.1 + spinSum p.2 h) (offV X v)) ≤ Sbar κ δ E X h := by
  refine (Sd_le hκ _ _ (offV_diag X v)).trans ?_
  unfold Sbar
  gcongr with p _ q _
  exact offV_sq_le X hv p q

lemma measurable_Sbar (κ δ : ℝ) (E : ι → ℝ) (X : Matrix ι ι ℂ) :
    Measurable (Sbar (K := K) κ δ E X) := by
  unfold Sbar
  refine Measurable.const_mul (Finset.measurable_sum _ fun p _ => Finset.measurable_sum _ fun q _ =>
    Measurable.const_mul (Finset.measurable_sum _ fun k _ => ?_) _) _
  exact ((measurable_gk κ).comp (((measurable_spinSum _).const_add _).sub ((measurable_spinSum _).const_add _))).mul
    ((measurable_gk κ).comp (((measurable_spinSum _).const_add _).sub ((measurable_spinSum _).const_add _)))

theorem lintegral_Sbar {κ δ : ℝ} (h0 : 0 < κ) (h1 : κ ≤ 1) (E : ι → ℝ) (X : Matrix ι ι ℂ)
    (hrow : ∀ a, ∑ b, ‖X a b‖ ^ 2 = 1) (hcol : ∀ b, ∑ a, ‖X a b‖ ^ 2 = 1) :
    ∫⁻ h, Sbar (K := K) κ δ E X h ∂piU K ≤ ENNReal.ofReal (2 * K * δ ^ 2) *
      ((Fintype.card (ι × Spins K) : ENNReal) ^ 2 * ENNReal.ofReal (Lc κ) ^ 2 +
        2 * 2 ^ K * ENNReal.ofReal (Lc κ) * ∑ a, Gs κ E a) := by
  set C := ENNReal.ofReal (Lc κ)
  set N' : ENNReal := (Fintype.card (ι × Spins K) : ENNReal)
  have hm : ∀ p q k : ι × Spins K, Measurable fun h : Fin K → ℝ =>
      gk κ ((E p.1 + spinSum p.2 h) - (E k.1 + spinSum k.2 h)) *
        gk κ ((E q.1 + spinSum q.2 h) - (E k.1 + spinSum k.2 h)) := fun p q k =>
    ((measurable_gk κ).comp (((measurable_spinSum _).const_add _).sub ((measurable_spinSum _).const_add _))).mul
    ((measurable_gk κ).comp (((measurable_spinSum _).const_add _).sub ((measurable_spinSum _).const_add _)))
  -- the inner sum
  have inner : ∀ (a b : ι) (σ : Spins K) (s : Fin K), ∑ k : ι × Spins K,
      ∫⁻ h, gk κ ((E a + spinSum σ h) - (E k.1 + spinSum k.2 h)) *
        gk κ ((E b + spinSum (flipAt s σ) h) - (E k.1 + spinSum k.2 h)) ∂piU K ≤
      N' * C ^ 2 + (Gs κ E a + Gs κ E b) * C := fun a b σ s => by
    calc _ ≤ ∑ k : ι × Spins K, (C ^ 2 + ((if k.2 = σ then gk κ (E a - E k.1) * C else 0) +
          (if k.2 = flipAt s σ then gk κ (E b - E k.1) * C else 0))) := by
          refine Finset.sum_le_sum fun k _ => ?_
          refine le_trans (le_of_eq ?_) (triple_bound h0 h1 (E a - E k.1) (E b - E k.1) σ k.2 s)
          refine lintegral_congr fun h => ?_
          congr 2 <;> ring
      _ = _ := by
          rw [Finset.sum_add_distrib, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
          simp only [Fintype.sum_prod_type, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
          rw [← Finset.sum_mul, ← Finset.sum_mul, ← add_mul]; rfl
  have pq : ∀ p q : ι × Spins K,
      ENNReal.ofReal (‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0) *
        ∑ k : ι × Spins K, ∫⁻ h, gk κ ((E p.1 + spinSum p.2 h) - (E k.1 + spinSum k.2 h)) *
          gk κ ((E q.1 + spinSum q.2 h) - (E k.1 + spinSum k.2 h)) ∂piU K ≤
      ENNReal.ofReal (‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0) *
        (N' * C ^ 2 + (Gs κ E p.1 + Gs κ E q.1) * C) := fun p q => by
    by_cases hs : ∃ s, q.2 = flipAt s p.2
    · obtain ⟨s, hs⟩ := hs
      rw [hs]; gcongr; exact inner p.1 q.1 p.2 s
    · push_neg at hs; simp [hs]
  have hflip : ∑ σ : Spins K, ∑ σ' : Spins K, ENNReal.ofReal (∑ s, if σ' = flipAt s σ then δ ^ 2 else 0) =
      2 ^ K * ENNReal.ofReal (K * δ ^ 2) := by
    have h5 : ∀ σ : Spins K, ∑ σ' : Spins K, ENNReal.ofReal (∑ s, if σ' = flipAt s σ then δ ^ 2 else 0) =
        ENNReal.ofReal (K * δ ^ 2) := fun σ => by
      rw [← ENNReal.ofReal_sum_of_nonneg fun σ' _ => Finset.sum_nonneg fun s _ => by split_ifs <;> positivity,
        Finset.sum_comm]
      simp
    simp only [h5]
    rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]; simp
  have hrow' : ∀ a, ∑ b, ENNReal.ofReal (‖X a b‖ ^ 2) = 1 := fun a => by
    rw [← ENNReal.ofReal_sum_of_nonneg fun _ _ => by positivity, hrow, ENNReal.ofReal_one]
  have hcol' : ∀ b, ∑ a, ENNReal.ofReal (‖X a b‖ ^ 2) = 1 := fun a => by
    rw [← ENNReal.ofReal_sum_of_nonneg fun _ _ => by positivity, hcol, ENNReal.ofReal_one]
  have hsplit : ∀ F : ι → ι → ENNReal, ∑ p : ι × Spins K, ∑ q : ι × Spins K,
      ENNReal.ofReal (‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0) * F p.1 q.1 =
      2 ^ K * ENNReal.ofReal (K * δ ^ 2) * ∑ a, ∑ b, ENNReal.ofReal (‖X a b‖ ^ 2) * F a b := fun F => by
    rw [← hflip]
    simp only [Fintype.sum_prod_type]
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun σ _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun σ' _ => ?_
    rw [ENNReal.ofReal_mul (by positivity)]; ring
  have h2K : N' = (Fintype.card ι : ENNReal) * 2 ^ K := by
    simp [N', Fintype.card_prod]
  unfold Sbar
  rw [lintegral_const_mul _ (Finset.measurable_sum _ fun p _ => Finset.measurable_sum _ fun q _ =>
    Measurable.const_mul (Finset.measurable_sum _ fun k _ => hm p q k) _)]
  rw [lintegral_finsetSum _ fun p _ => Finset.measurable_sum _ fun q _ =>
    Measurable.const_mul (Finset.measurable_sum _ fun k _ => hm p q k) _]
  have e1 : ∀ p : ι × Spins K, ∫⁻ h, ∑ q : ι × Spins K,
      ENNReal.ofReal (‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0) *
        ∑ k : ι × Spins K, gk κ ((E p.1 + spinSum p.2 h) - (E k.1 + spinSum k.2 h)) *
          gk κ ((E q.1 + spinSum q.2 h) - (E k.1 + spinSum k.2 h)) ∂piU K =
      ∑ q : ι × Spins K, ENNReal.ofReal (‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0) *
        ∑ k : ι × Spins K, ∫⁻ h, gk κ ((E p.1 + spinSum p.2 h) - (E k.1 + spinSum k.2 h)) *
          gk κ ((E q.1 + spinSum q.2 h) - (E k.1 + spinSum k.2 h)) ∂piU K := fun p => by
    rw [lintegral_finsetSum _ fun q _ => Measurable.const_mul (Finset.measurable_sum _ fun k _ => hm p q k) _]
    refine Finset.sum_congr rfl fun q _ => ?_
    rw [lintegral_const_mul _ (Finset.measurable_sum _ fun k _ => hm p q k),
      lintegral_finsetSum _ fun k _ => hm p q k]
  simp only [e1]
  calc _ ≤ 2 * ∑ p : ι × Spins K, ∑ q : ι × Spins K,
      ENNReal.ofReal (‖X p.1 q.1‖ ^ 2 * ∑ s, if q.2 = flipAt s p.2 then δ ^ 2 else 0) *
        (N' * C ^ 2 + (Gs κ E p.1 + Gs κ E q.1) * C) := by
        exact mul_le_mul_right (Finset.sum_le_sum fun p _ => Finset.sum_le_sum fun q _ => pq p q) _
    _ = 2 * (2 ^ K * ENNReal.ofReal (K * δ ^ 2) * ∑ a, ∑ b, ENNReal.ofReal (‖X a b‖ ^ 2) *
        (N' * C ^ 2 + (Gs κ E a + Gs κ E b) * C)) := by
        rw [hsplit fun a b => N' * C ^ 2 + (Gs κ E a + Gs κ E b) * C]
    _ = 2 * (2 ^ K * ENNReal.ofReal (K * δ ^ 2) * ((Fintype.card ι : ENNReal) * (N' * C ^ 2) + 2 * C * ∑ a, Gs κ E a)) := by
        congr 2
        have h6 : ∀ a b, ENNReal.ofReal (‖X a b‖ ^ 2) * (N' * C ^ 2 + (Gs κ E a + Gs κ E b) * C) =
            ENNReal.ofReal (‖X a b‖ ^ 2) * (N' * C ^ 2 + Gs κ E a * C) +
              ENNReal.ofReal (‖X a b‖ ^ 2) * (Gs κ E b * C) := fun a b => by ring
        simp only [h6, Finset.sum_add_distrib]
        rw [Finset.sum_comm (f := fun a b => ENNReal.ofReal (‖X a b‖ ^ 2) * (Gs κ E b * C))]
        simp only [← Finset.sum_mul, hrow', hcol', one_mul, Finset.sum_add_distrib]
        rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]; ring
    _ = _ := by
        have h7 : ENNReal.ofReal (2 * K * δ ^ 2) = 2 * ENNReal.ofReal (K * δ ^ 2) := by
          rw [show (2 * K * δ ^ 2 : ℝ) = 2 * (K * δ ^ 2) by ring, ENNReal.ofReal_mul (by norm_num), ENNReal.ofReal_ofNat]
        rw [h2K, h7]
        ring
end QS
end

/-! ### Part MeasD -/
section
open Matrix Polynomial MeasureTheory
open scoped Kronecker
namespace QS
variable {n : Type*} [Fintype n] [DecidableEq n]

lemma continuous_charpoly_eval (w : ℂ) : Continuous fun M : Matrix n n ℂ => M.charpoly.eval w := by
  simp only [Matrix.eval_charpoly]
  exact (continuous_const.sub continuous_id).matrix_det

lemma continuous_charpoly_coeff (N : ℕ) : Continuous fun M : Matrix n n ℂ => M.charpoly.coeff N := by
  set s := Finset.range (Fintype.card n + 1)
  have hinj : Set.InjOn (fun i : ℕ => (i : ℂ)) s := fun a _ b _ h => Nat.cast_injective h
  have h1 : ∀ M : Matrix n n ℂ, M.charpoly.coeff N =
      ∑ i ∈ s, M.charpoly.eval (i : ℂ) * (Lagrange.basis s (fun i : ℕ => (i : ℂ)) i).coeff N := fun M => by
    have hdeg : M.charpoly.degree < s.card := by
      rw [Matrix.charpoly_degree_eq_dim, Finset.card_range]
      exact_mod_cast Nat.lt_succ_self _
    conv_lhs => rw [Lagrange.eq_interpolate hinj hdeg, Lagrange.interpolate_apply, Polynomial.finset_sum_coeff]
    simp only [Polynomial.coeff_C_mul]
  simp only [h1]
  exact continuous_finset_sum _ fun i _ => (continuous_charpoly_eval _).mul continuous_const

lemma continuous_adM : Continuous fun M : Matrix n n ℂ => -(adM M) := by
  unfold adM
  refine (Continuous.sub ?_ ?_).neg
  · exact continuous_pi fun i => continuous_pi fun j =>
      (((continuous_apply j.1).comp (continuous_apply i.1))).mul continuous_const
  · exact continuous_pi fun i => continuous_pi fun j =>
      continuous_const.mul (((continuous_apply j.2).comp (continuous_apply i.2)))

lemma continuous_qd : Continuous fun M : Matrix n n ℂ => qd M :=
  ((continuous_charpoly_coeff _).comp continuous_adM).norm

lemma measurable_Dd_comp (κ : ℝ) {Ω : Type*} [MeasurableSpace Ω] [TopologicalSpace Ω] [OpensMeasurableSpace Ω]
    {M : Ω → Matrix n n ℂ} (hM : Continuous M) : Measurable fun ω => Dd κ (M ω) := by
  unfold Dd
  refine measurable_elog.comp (Measurable.div ?_ ?_)
  · exact ((continuous_qd.comp hM).mul continuous_const).measurable
  · exact (((continuous_charpoly_eval _).comp continuous_adM).norm.comp hM).measurable
end QS
end

/-! ### Part Step4 -/
section
open Matrix MeasureTheory
open scoped Kronecker
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K : ℕ}

omit [Fintype ι] [DecidableEq ι] in
lemma offV_smul (X : Matrix ι ι ℂ) (c g : Fin K → ℝ) (s : ℝ) :
    offV X (fun i => c i * (s • g) i) = (s : ℂ) • offV X (fun i => c i * g i) := by
  ext p q
  simp only [offV, Matrix.of_apply, Matrix.smul_apply, smul_eq_mul, Pi.smul_apply]
  have h1 : ∀ i, (if q.2 = flipAt i p.2 then ((c i * (s * g i) : ℝ) : ℂ) else 0) =
      (s : ℂ) * (if q.2 = flipAt i p.2 then ((c i * g i : ℝ) : ℂ) else 0) := fun i => by
    split_ifs
    · push_cast; ring
    · simp
  rw [Finset.sum_congr rfl fun i _ => h1 i, ← Finset.mul_sum]; ring

omit [Fintype ι] [DecidableEq ι] in
lemma continuous_offV (X : Matrix ι ι ℂ) (c : Fin K → ℝ) :
    Continuous fun g : Fin K → ℝ => offV X (fun i => c i * g i) := by
  refine continuous_pi fun p => continuous_pi fun q => ?_
  simp only [offV, Matrix.of_apply]
  refine continuous_const.mul (continuous_finset_sum _ fun s _ => ?_)
  split_ifs
  · fun_prop
  · exact continuous_const

/-- The loss factor of one step. -/
noncomputable def epsK (K : ℕ) (ρ : ℝ) : ℝ := Real.exp 1 * (32 * (1 + Real.log K) / Real.log ρ)

lemma epsK_nonneg (hK : 1 ≤ K) {ρ : ℝ} (hρ : 16 ≤ ρ) : 0 ≤ epsK K ρ := by
  have h1 : 0 ≤ Real.log K := Real.log_nonneg (by exact_mod_cast hK)
  have h2 : 0 < Real.log ρ := Real.log_pos (by linarith)
  unfold epsK; positivity

/-- One step at fixed fields. -/
theorem step_g {κ δ ρ : ℝ} (h0 : 0 < κ) (hδ : 0 ≤ δ) (hρ : 16 ≤ ρ) (hK : 1 ≤ K) (E : ι → ℝ) (X : Matrix ι ι ℂ)
    (c : Fin K → ℝ) (hc : ∀ s, |c s| ≤ δ) (h : Fin K → ℝ)
    (hherm : ∀ v : Fin K → ℝ,
      (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) + offV X v).IsHermitian) :
    ∫⁻ g, Dd κ (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) +
        offV X (fun s => c s * g s)) ∂piU K ≤
      ENNReal.ofReal (1 + epsK K ρ) * Dd κ (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ))) +
        ENNReal.ofReal (1 + epsK K ρ * ρ ^ 2) * Sbar κ δ E X h + ENNReal.ofReal (epsK K ρ) := by
  set L : ι × Spins K → ℝ := fun p => E p.1 + spinSum p.2 h with hL
  set W : (Fin K → ℝ) → Matrix (ι × Spins K) (ι × Spins K) ℂ := fun g => offV X (fun s => c s * g s) with hW
  have hWc : Continuous W := continuous_offV X c
  have hW0 : ∀ g j, W g j j = 0 := fun g j => offV_diag X _ j
  have he := epsK_nonneg hK hρ
  set DD := Dd κ (diagonal fun p => (L p : ℂ)) with hDD
  set S := Sbar κ δ E X h with hS
  have hSd : ∀ᵐ g ∂piU K, ENNReal.ofReal (Sd κ L (W g)) ≤ S := by
    filter_upwards [ae_cube K] with g hg
    refine Sd_le_Sbar h0 E X h fun s => ?_
    rw [abs_mul]
    calc |c s| * |g s| ≤ δ * 1 := mul_le_mul (hc s) ((hg s).trans (by norm_num)) (abs_nonneg _) hδ
      _ = δ := mul_one _
  have hSd2 : ∀ (g : Fin K → ℝ) (t : ℝ), 0 ≤ t → ENNReal.ofReal (Sd κ L (W g)) ≤ S →
      ENNReal.ofReal (t * Sd κ L (W g) / 2) ≤ ENNReal.ofReal t * S := fun g t ht hg => by
    calc _ ≤ ENNReal.ofReal (t * Sd κ L (W g)) := ENNReal.ofReal_le_ofReal (by
            have := mul_nonneg ht (Sk_nonneg h0 (fun J : (ι × Spins K) × (ι × Spins K) => L J.1 - L J.2) (adM (W g)))
            linarith)
      _ ≤ _ := by rw [ENNReal.ofReal_mul ht]; gcongr
  set φ : (Fin K → ℝ) → ENNReal := fun g =>
    elog (qd (diagonal (fun p => (L p : ℂ)) + W g) / qd (diagonal fun p => (L p : ℂ))) with hφ
  have hφm : Measurable φ := measurable_elog.comp
    ((continuous_qd.comp (continuous_const.add hWc)).div_const _).measurable
  have hφint : ∫⁻ g, φ g ∂piU K ≤ ENNReal.ofReal (epsK K ρ) * (DD + ENNReal.ofReal (ρ ^ 2) * S + 1) := by
    refine (cube_avg hK hφm).trans ?_
    unfold epsK
    rw [ENNReal.ofReal_mul (Real.exp_pos _).le, mul_assoc]
    refine mul_le_mul_right ?_ _
    calc _ ≤ ∫⁻ _, ENNReal.ofReal (32 * (1 + Real.log K) / Real.log ρ) *
          (DD + ENNReal.ofReal (ρ ^ 2) * S + 1) ∂piU K := by
          refine lintegral_mono_ae ?_
          filter_upwards [hSd] with g hg
          have h1 := step_avg h0 L (W g) (hW0 g) hρ K hK
          simp only [hφ, hW, offV_smul]
          refine h1.trans ?_
          gcongr
          exact hSd2 g (ρ ^ 2) (by positivity) hg
      _ = _ := by simp
  have hherm' : ∀ g, (diagonal (fun p => (L p : ℂ)) + W g).IsHermitian := fun g => hherm _
  calc _ ≤ ∫⁻ g, (φ g + (DD + S)) ∂piU K := by
        refine lintegral_mono_ae ?_
        filter_upwards [hSd] with g hg
        refine (step_pointwise h0 L (W g) (hW0 g) (hherm' g)).trans ?_
        rw [add_assoc]
        gcongr
        have := hSd2 g 1 zero_le_one hg
        simpa using this
    _ = ∫⁻ g, φ g ∂piU K + (DD + S) := by rw [lintegral_add_left hφm]; simp
    _ ≤ ENNReal.ofReal (epsK K ρ) * (DD + ENNReal.ofReal (ρ ^ 2) * S + 1) + (DD + S) := by gcongr
    _ = _ := by
        rw [ENNReal.ofReal_add zero_le_one he, ENNReal.ofReal_add zero_le_one (by positivity),
          ENNReal.ofReal_mul he, ENNReal.ofReal_one]
        ring

/-- One full step: mean over the fields and the couplings of the `K` added spins. -/
theorem step_hg {κ δ ρ : ℝ} (h0 : 0 < κ) (h1 : κ ≤ 1) (hδ : 0 ≤ δ) (hρ : 16 ≤ ρ) (hK : 1 ≤ K) (E : ι → ℝ)
    (X : Matrix ι ι ℂ) (hrow : ∀ a, ∑ b, ‖X a b‖ ^ 2 = 1) (hcol : ∀ b, ∑ a, ‖X a b‖ ^ 2 = 1)
    (c : Fin K → ℝ) (hc : ∀ s, |c s| ≤ δ)
    (hherm : ∀ h v : Fin K → ℝ,
      (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) + offV X v).IsHermitian) :
    ∫⁻ h, ∫⁻ g, Dd κ (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) +
        offV X (fun s => c s * g s)) ∂piU K ∂piU K ≤
      ENNReal.ofReal (1 + epsK K ρ) * (2 ^ K * Dd κ (diagonal fun a => (E a : ℂ)) +
          ENNReal.ofReal (2 * κ * (Fintype.card (ι × Spins K)) ^ 2)) +
        ENNReal.ofReal (1 + epsK K ρ * ρ ^ 2) * (ENNReal.ofReal (2 * K * δ ^ 2) *
          ((Fintype.card (ι × Spins K) : ENNReal) ^ 2 * ENNReal.ofReal (Lc κ) ^ 2 +
            2 * 2 ^ K * ENNReal.ofReal (Lc κ) * ∑ a, Gs κ E a)) + ENNReal.ofReal (epsK K ρ) := by
  have hDc : Continuous fun h : Fin K → ℝ => (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ))) := by
    refine Continuous.matrix_diagonal (continuous_pi fun p => ?_)
    have : (fun h : Fin K → ℝ => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) =
        fun h => ((E p.1 + ∑ s, sg p.2 s * h s : ℝ) : ℂ) := by funext h; rw [spinSum_eq]
    rw [this]; fun_prop
  have hDm : Measurable fun h : Fin K → ℝ =>
      Dd κ (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ))) := measurable_Dd_comp κ hDc
  have hSm := measurable_Sbar (K := K) κ δ E X
  calc _ ≤ ∫⁻ h, (ENNReal.ofReal (1 + epsK K ρ) *
        Dd κ (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ))) +
        ENNReal.ofReal (1 + epsK K ρ * ρ ^ 2) * Sbar κ δ E X h + ENNReal.ofReal (epsK K ρ)) ∂piU K :=
        lintegral_mono fun h => step_g h0 hδ hρ hK E X c hc h (hherm h)
    _ = ENNReal.ofReal (1 + epsK K ρ) *
        ∫⁻ h, Dd κ (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ))) ∂piU K +
        ENNReal.ofReal (1 + epsK K ρ * ρ ^ 2) * ∫⁻ h, Sbar κ δ E X h ∂piU K + ENNReal.ofReal (epsK K ρ) := by
        rw [lintegral_add_right _ measurable_const, lintegral_add_left (hDm.const_mul _),
          lintegral_const_mul _ hDm, lintegral_const_mul _ hSm]
        simp
    _ ≤ _ := by
        gcongr
        · exact lintegral_Dd_free h0 E
        · exact lintegral_Sbar h0 h1 E X hrow hcol
end QS
end

/-! ### Part Gsum -/
section
open Matrix MeasureTheory
open scoped Kronecker
namespace QS
open QuantumSun

/-- `1/2 ≤ log 2` without numerics. -/
lemma half_le_log_two : (1:ℝ) / 2 ≤ Real.log 2 := by
  have := Real.one_sub_inv_le_log_of_pos (show (0:ℝ) < 2 by norm_num)
  norm_num at this ⊢; linarith

lemma rk_ge {κ : ℝ} (hκ : 0 < κ) {x : ℝ} (h : |x| ≤ κ) : ENNReal.ofReal (1 / 4) ≤ rk κ x := by
  by_cases hx : x = 0
  · subst hx; simp [rk, elog]
  have hay : 0 < |x| := abs_pos.2 hx
  have hd := dk_pos hκ x
  unfold rk elog
  rw [ite_eq_right (div_pos hay hd).ne', Real.log_div hay.ne' hd.ne']
  refine ENNReal.ofReal_le_ofReal ?_
  have hlog : 2 * Real.log (dk κ x) = Real.log (x ^ 2 + κ ^ 2) := by rw [← dk_sq, Real.log_pow]; norm_num
  have hy2 : 2 * Real.log |x| = Real.log (x ^ 2) := by rw [← sq_abs, Real.log_pow]; norm_num
  have h2 : Real.log (2 * x ^ 2) ≤ Real.log (x ^ 2 + κ ^ 2) := by
    refine Real.log_le_log (by positivity) ?_
    have := pow_le_pow_left₀ (abs_nonneg x) h 2
    rw [sq_abs] at this; linarith
  rw [Real.log_mul (by norm_num) (by positivity)] at h2
  have := half_le_log_two
  linarith

/-- Dyadic bound of the kernel by deficits at larger scales. -/
lemma gk_dyadic (I : ℕ) (x : ℝ) : gk ((1 / 2) ^ I) x ≤
    1 + ∑ i ∈ Finset.range I, 8 * 2 ^ i * rk ((1 / 2) ^ i) x := by
  induction I with
  | zero =>
    simp only [pow_zero, Finset.range_zero, Finset.sum_empty, add_zero]
    unfold gk
    rw [← ENNReal.ofReal_one]
    exact ENNReal.ofReal_le_ofReal (div_le_one_of_le₀ (le_max_right _ _) (by positivity))
  | succ I ih =>
    have hp : (0:ℝ) < (1 / 2) ^ I := by positivity
    by_cases h : |x| ≤ (1 / 2) ^ I
    · rw [Finset.sum_range_succ]
      refine le_add_left (le_add_left ?_)
      have h1 : gk ((1 / 2) ^ (I + 1)) x ≤ ENNReal.ofReal (2 ^ (I + 1)) := by
        unfold gk
        refine ENNReal.ofReal_le_ofReal ?_
        calc 1 / max |x| ((1 / 2) ^ (I + 1)) ≤ 1 / ((1 / 2) ^ (I + 1)) :=
              one_div_le_one_div_of_le (by positivity) (le_max_right _ _)
          _ = 2 ^ (I + 1) := by rw [_root_.one_div_pow, one_div_one_div]
      refine h1.trans ?_
      calc ENNReal.ofReal (2 ^ (I + 1)) = 8 * 2 ^ I * ENNReal.ofReal (1 / 4) := by
            have : (8 * 2 ^ I : ENNReal) = ENNReal.ofReal (8 * 2 ^ I) := by
              rw [ENNReal.ofReal_mul (by norm_num), ENNReal.ofReal_pow (by norm_num)]; simp
            rw [this, ← ENNReal.ofReal_mul (by positivity)]
            congr 1; ring
        _ ≤ _ := by gcongr; exact rk_ge hp h
    · have h' := not_le.1 h
      have h2 : ((1:ℝ) / 2) ^ (I + 1) ≤ (1 / 2) ^ I := by rw [pow_succ]; linarith
      have : gk ((1 / 2) ^ (I + 1)) x = gk ((1 / 2) ^ I) x := by
        unfold gk; rw [max_eq_left h'.le, max_eq_left (h2.trans h'.le)]
      rw [this, Finset.sum_range_succ]
      exact ih.trans (by gcongr; exact le_add_right le_rfl)

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

lemma sum_offDiag_eq (f : ι → ι → ENNReal) :
    ∑ J ∈ (Finset.univ : Finset ι).offDiag, f J.1 J.2 = ∑ a, ∑ b, if a = b then 0 else f a b := by
  rw [← Fintype.sum_prod_type (fun J : ι × ι => if J.1 = J.2 then 0 else f J.1 J.2),
    ← Finset.sum_filter_add_sum_filter_not Finset.univ (fun J : ι × ι => J.1 = J.2),
    Finset.sum_eq_zero (s := Finset.univ.filter fun J : ι × ι => J.1 = J.2), zero_add]
  · refine Finset.sum_congr ?_ fun J hJ => ?_
    · ext J; simp
    · rw [ite_eq_right (Finset.mem_filter.1 hJ).2]
  · intro J hJ; rw [ite_eq_left (Finset.mem_filter.1 hJ).2]

/-- The resolvent sum of the inner system in terms of its deficits. -/
theorem sum_Gs_le (I : ℕ) (E : ι → ℝ) : ∑ a, Gs ((1 / 2) ^ I) E a ≤
    (Fintype.card ι : ENNReal) * 2 ^ I + (Fintype.card ι : ENNReal) ^ 2 +
      ∑ i ∈ Finset.range I, 8 * 2 ^ i * Dd ((1 / 2) ^ i) (diagonal fun a => (E a : ℂ)) := by
  have h1 : ∀ a c, gk ((1 / 2) ^ I) (E a - E c) ≤ (if a = c then 2 ^ I else 0) +
      (1 + ∑ i ∈ Finset.range I, 8 * 2 ^ i * (if a = c then 0 else rk ((1 / 2) ^ i) (E a - E c))) := fun a c => by
    by_cases h : a = c
    · subst h
      simp only [sub_self, ite_true]
      refine le_add_right ?_
      unfold gk
      rw [abs_zero, max_eq_right (by positivity), _root_.one_div_pow, one_div_one_div, ENNReal.ofReal_pow (by norm_num)]
      simp
    · simp only [h, ite_false, zero_add]; exact gk_dyadic I _
  have h2 : ∀ i, Dd ((1 / 2) ^ i) (diagonal fun a => (E a : ℂ)) =
      ∑ a, ∑ c, if a = c then 0 else rk ((1 / 2) ^ i) (E a - E c) := fun i => by
    rw [Dd_diagonal (by positivity) E]
    exact sum_offDiag_eq fun a c => rk ((1 / 2) ^ i) (E a - E c)
  unfold Gs
  calc _ ≤ ∑ a, ∑ c, ((if a = c then 2 ^ I else 0) +
      (1 + ∑ i ∈ Finset.range I, 8 * 2 ^ i * (if a = c then 0 else rk ((1 / 2) ^ i) (E a - E c)))) :=
        Finset.sum_le_sum fun a _ => Finset.sum_le_sum fun c _ => h1 a c
    _ = _ := by
        simp only [Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ite_true, Finset.sum_const,
          Finset.card_univ, nsmul_eq_mul, mul_one, h2, Finset.mul_sum]
        rw [← add_assoc, sq]
        congr 1
        conv_rhs => rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun a _ => ?_
        conv_rhs => rw [Finset.sum_comm]
end QS
end

/-! ### Part Chain -/
section
open Matrix MeasureTheory
open scoped Kronecker
namespace QS
open QuantumSun

/-- `m` further spins on top of a system `A` that is coupled through `X`. -/
noncomputable def chainH {ι : Type*} [DecidableEq ι] (A X : Matrix ι ι ℂ) (α : ℝ) {m : ℕ} (ω : Disorder m) :
    Matrix (ι × Spins m) (ι × Spins m) ℂ :=
  blockH A X (fun s => (ω s).1) (fun s => α ^ (s.val + 1) * (ω s).2)

lemma hamiltonian_eq_chainH {b m : ℕ} (α : ℝ) (HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ) (ω : Disorder m) :
    hamiltonian α HB ω = chainH HB (pauliX 0) α ω := rfl

variable {ι : Type*} [DecidableEq ι]

def splitE (ι : Type*) (r K : ℕ) : ι × Spins (r + K) ≃ (ι × Spins r) × Spins K where
  toFun c := ((c.1, fun i => c.2 (Fin.castAdd K i)), fun j => c.2 (Fin.natAdd r j))
  invFun p := (p.1.1, Fin.append p.1.2 p.2)
  left_inv c := by
    refine Prod.ext rfl (funext fun k => ?_)
    refine Fin.addCases (fun a => ?_) (fun a => ?_) k <;> simp
  right_inv p := by simp

theorem chainH_split {r K : ℕ} (A X : Matrix ι ι ℂ) (α : ℝ) (ω₁ : Disorder r) (ω₂ : Disorder K) :
    (chainH A X α (Fin.append ω₁ ω₂)).submatrix (splitE ι r K).symm (splitE ι r K).symm =
      blockH (chainH A X α ω₁) (X ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ))
        (fun s => (ω₂ s).1) (fun s => α ^ (r + s.val + 1) * (ω₂ s).2) := by
  ext ⟨⟨s, t⟩, u⟩ ⟨⟨s', t'⟩, u'⟩
  have h1 : (1 : Matrix (ι × Spins r) (ι × Spins r) ℂ) (s, t) (s', t') =
      (1 : Matrix _ _ ℂ) s s' * (1 : Matrix _ _ ℂ) t t' := by
    by_cases h1 : s = s' <;> by_cases h2 : t = t' <;> simp [Matrix.one_apply, h1, h2]
  have h2 : (X ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ)) (s, t) (s', t') = X s s' * (1 : Matrix _ _ ℂ) t t' := rfl
  rw [blockH_apply, h1, h2]
  change blockH A X _ _ (s, Fin.append t u) (s', Fin.append t' u') = _
  unfold chainH
  rw [blockH_apply, blockH_apply, Fin.sum_univ_add]
  simp only [one_append, pauliZ_castAdd, pauliZ_natAdd, pauliX_castAdd, pauliX_natAdd,
    Fin.append_left, Fin.append_right, Fin.val_castAdd, Fin.val_natAdd]
  rw [add_mul, Finset.sum_mul, add_assoc]
  refine congrArg₂ (· + ·) (by ring) (congrArg₂ (· + ·) (Finset.sum_congr rfl fun i _ => by ring)
    (Finset.sum_congr rfl fun i _ => by ring))

instance disorder_prob (m : ℕ) : IsProbabilityMeasure (disorderLaw m) := by unfold disorderLaw; infer_instance

lemma map_append (r K : ℕ) : ((disorderLaw r).prod (disorderLaw K)).map
    (fun p : Disorder r × Disorder K => (Fin.append p.1 p.2 : Disorder (r + K))) = disorderLaw (r + K) := by
  have hm : Measurable fun p : Disorder r × Disorder K => (Fin.append p.1 p.2 : Disorder (r + K)) := by
    refine measurable_pi_iff.2 fun i => ?_
    refine Fin.addCases (fun a => ?_) (fun a => ?_) i
    · simp only [Fin.append_left]; fun_prop
    · simp only [Fin.append_right]; fun_prop
  refine (Measure.pi_eq fun s hs => ?_).symm
  rw [Measure.map_apply hm (MeasurableSet.univ_pi hs)]
  have : (fun p : Disorder r × Disorder K => (Fin.append p.1 p.2 : Disorder (r + K))) ⁻¹' Set.univ.pi s =
      (Set.univ.pi fun i => s (Fin.castAdd K i)) ×ˢ (Set.univ.pi fun j => s (Fin.natAdd r j)) := by
    ext p
    simp only [Set.mem_preimage, Set.mem_pi, Set.mem_univ, true_implies, Set.mem_prod]
    constructor
    · intro h
      exact ⟨fun i => by simpa using h (Fin.castAdd K i), fun j => by simpa using h (Fin.natAdd r j)⟩
    · rintro ⟨h1, h2⟩ i
      refine Fin.addCases (fun a => ?_) (fun a => ?_) i
      · simpa using h1 a
      · simpa using h2 a
  rw [this, Measure.prod_prod, disorderLaw, disorderLaw, Measure.pi_pi, Measure.pi_pi, Fin.prod_univ_add]

lemma measurable_append (r K : ℕ) :
    Measurable fun p : Disorder r × Disorder K => (Fin.append p.1 p.2 : Disorder (r + K)) := by
  refine measurable_pi_iff.2 fun i => ?_
  refine Fin.addCases (fun a => ?_) (fun a => ?_) i
  · simp only [Fin.append_left]; fun_prop
  · simp only [Fin.append_right]; fun_prop

lemma lintegral_append (r K : ℕ) {F : Disorder (r + K) → ENNReal} (hF : Measurable F) :
    ∫⁻ ω, F ω ∂disorderLaw (r + K) = ∫⁻ ω₁, ∫⁻ ω₂, F (Fin.append ω₁ ω₂) ∂disorderLaw K ∂disorderLaw r := by
  rw [← map_append, lintegral_map hF (measurable_append r K)]
  exact lintegral_prod _ (hF.comp (measurable_append r K)).aemeasurable

/-- Combine fields and couplings. -/
def mkD {K : ℕ} (h g : Fin K → ℝ) : Disorder K := fun s => (h s, g s)

lemma measurable_mkD (K : ℕ) : Measurable fun p : (Fin K → ℝ) × (Fin K → ℝ) => mkD p.1 p.2 :=
  measurable_pi_iff.2 fun s => by unfold mkD; fun_prop

lemma map_mkD (K : ℕ) : ((piU K).prod (piU K)).map (fun p => mkD p.1 p.2) = disorderLaw K :=
  ((measurePreserving_arrowProdEquivProdArrow ℝ ℝ (Fin K) (fun _ => uniform) (fun _ => uniform)).symm _).map_eq

lemma lintegral_mkD (K : ℕ) {F : Disorder K → ENNReal} (hF : Measurable F) :
    ∫⁻ ω, F ω ∂disorderLaw K = ∫⁻ h, ∫⁻ g, F (mkD h g) ∂piU K ∂piU K := by
  rw [← map_mkD, lintegral_map hF (measurable_mkD K)]
  exact lintegral_prod _ (hF.comp (measurable_mkD K)).aemeasurable
end QS
end

/-! ### Part Levels -/
section
open MeasureTheory
namespace QS
open QuantumSun

lemma measurable_append_pi (r K : ℕ) :
    Measurable fun p : (Fin r → ℝ) × (Fin K → ℝ) => (Fin.append p.1 p.2 : Fin (r + K) → ℝ) := by
  refine measurable_pi_iff.2 fun i => ?_
  refine Fin.addCases (fun a => ?_) (fun a => ?_) i
  · simp only [Fin.append_left]; fun_prop
  · simp only [Fin.append_right]; fun_prop

lemma map_append_pi (r K : ℕ) : ((piU r).prod (piU K)).map
    (fun p : (Fin r → ℝ) × (Fin K → ℝ) => (Fin.append p.1 p.2 : Fin (r + K) → ℝ)) = piU (r + K) := by
  symm
  refine Measure.pi_eq fun s hs => ?_
  rw [Measure.map_apply (measurable_append_pi r K) (MeasurableSet.univ_pi hs)]
  have h1 : (fun p : (Fin r → ℝ) × (Fin K → ℝ) => (Fin.append p.1 p.2 : Fin (r + K) → ℝ)) ⁻¹' (Set.univ.pi s) =
      (Set.univ.pi fun i : Fin r => s (Fin.castAdd K i)) ×ˢ (Set.univ.pi fun i : Fin K => s (Fin.natAdd r i)) := by
    ext p
    simp only [Set.mem_preimage, Set.mem_pi, Set.mem_univ, true_implies, Set.mem_prod]
    constructor
    · intro h
      exact ⟨fun i => by simpa using h (Fin.castAdd K i), fun i => by simpa using h (Fin.natAdd r i)⟩
    · rintro ⟨h2, h3⟩ i
      refine Fin.addCases (fun a => ?_) (fun a => ?_) i
      · simpa using h2 a
      · simpa using h3 a
  rw [h1, Measure.prod_prod, Measure.pi_pi, Measure.pi_pi, Fin.prod_univ_add]

lemma spinSum_append {r K : ℕ} (σ : Spins r) (τ : Spins K) (h : Fin r → ℝ) (g : Fin K → ℝ) :
    spinSum (Fin.append σ τ) (Fin.append h g) = spinSum σ h + spinSum τ g := by
  unfold spinSum
  rw [Fin.sum_univ_add]
  simp only [Fin.append_left, Fin.append_right]

lemma spinSum_neg {K : ℕ} (σ : Spins K) (h : Fin K → ℝ) : spinSum (fun s => !σ s) h = -spinSum σ h := by
  unfold spinSum
  rw [← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun s _ => by cases h1 : σ s <;> simp [h1]

/-- Sum over all configurations as a sum over pairs `{σ, -σ}`. -/
lemma sum_spins_pairs (j : ℕ) (G : ℝ → ℝ) (h : Fin (j + 1) → ℝ) :
    ∑ σ : Spins (j + 1), G (spinSum σ h) = ∑ σ ∈ Sp j, (G (spinSum σ h) + G (-spinSum σ h)) := by
  classical
  rw [Finset.sum_add_distrib, ← Finset.sum_filter_add_sum_filter_not Finset.univ (fun σ : Spins (j + 1) => σ 0 = true)]
  congr 1
  refine Finset.sum_bij' (fun σ _ => fun s => !σ s) (fun σ _ => fun s => !σ s) ?_ ?_ ?_ ?_ ?_
  · intro σ hσ
    have := (Finset.mem_filter.1 hσ).2
    simp [Sp, this]
  · intro σ hσ
    have := (Finset.mem_filter.1 hσ).2
    simp [this]
  · intro σ _; funext s; simp
  · intro σ _; funext s; simp
  · intro σ _; rw [spinSum_neg, neg_neg]

lemma abs_spinSum_le {K : ℕ} (σ : Spins K) {h : Fin K → ℝ} (hh : ∀ s, |h s| ≤ 1 / 2) : |spinSum σ h| ≤ K := by
  unfold spinSum
  calc _ ≤ ∑ s, |if σ s then h s else -h s| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _s : Fin K, (1:ℝ) := by
        refine Finset.sum_le_sum fun s _ => ?_
        have := hh s
        cases σ s <;> simp <;> linarith
    _ = K := by simp
end QS
end

/-! ### Part StepB -/
section
open Matrix MeasureTheory
open scoped Kronecker
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K : ℕ}

omit [Fintype ι] in
lemma blockH_isHermitian {A X : Matrix ι ι ℂ} (hA : A.IsHermitian) (hX : X.IsHermitian) (h v : Fin K → ℝ) :
    (blockH A X h v).IsHermitian := by
  unfold blockH
  refine (kronecker_isHermitian hA Matrix.isHermitian_one).add ?_
  rw [Matrix.IsHermitian, Matrix.conjTranspose_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  exact ((real_smul_isHermitian
      (kronecker_isHermitian Matrix.isHermitian_one (pauliZ_isHermitian i)) _).add
    (real_smul_isHermitian (kronecker_isHermitian hX (pauliX_isHermitian i)) _)).eq

omit [Fintype ι] in
lemma chainH_isHermitian {A X : Matrix ι ι ℂ} (hA : A.IsHermitian) (hX : X.IsHermitian) (α : ℝ) {m : ℕ}
    (ω : Disorder m) : (chainH A X α ω).IsHermitian := blockH_isHermitian hA hX _ _

omit [Fintype ι] in
lemma continuous_blockH {Ω : Type*} [TopologicalSpace Ω] {A : Ω → Matrix ι ι ℂ} (hA : Continuous A) (X : Matrix ι ι ℂ)
    {h v : Ω → Fin K → ℝ} (hh : Continuous h) (hv : Continuous v) :
    Continuous fun ω => blockH (A ω) X (h ω) (v ω) := by
  refine continuous_pi fun p => continuous_pi fun q => ?_
  obtain ⟨a, u⟩ := p
  obtain ⟨a', u'⟩ := q
  simp only [blockH_apply]
  have h1 : Continuous fun ω => A ω a a' := (continuous_apply a').comp ((continuous_apply a).comp hA)
  have h2 : ∀ s, Continuous fun ω => h ω s := fun s => (continuous_apply s).comp hh
  have h3 : ∀ s, Continuous fun ω => v ω s := fun s => (continuous_apply s).comp hv
  refine (h1.mul continuous_const).add (continuous_finset_sum _ fun s _ => ?_)
  exact ((Complex.continuous_ofReal.comp (h2 s)).mul continuous_const).add
    ((Complex.continuous_ofReal.comp (h3 s)).mul continuous_const)

omit [Fintype ι] in
lemma continuous_chainH (A X : Matrix ι ι ℂ) (α : ℝ) (m : ℕ) :
    Continuous fun ω : Disorder m => chainH A X α ω :=
  continuous_blockH continuous_const X (by fun_prop) (by fun_prop)

lemma row_sum_sq {X : Matrix ι ι ℂ} (hX : X.IsHermitian) (hX2 : X * X = 1) (a : ι) : ∑ b, ‖X a b‖ ^ 2 = 1 := by
  have h1 : (X * X) a a = 1 := by rw [hX2, Matrix.one_apply_eq]
  rw [Matrix.mul_apply] at h1
  have h2 : ∀ b, X a b * X b a = ((‖X a b‖ ^ 2 : ℝ) : ℂ) := fun b => by
    have : X b a = star (X a b) := (hX.apply b a).symm
    rw [this, RCLike.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq]
  simp only [h2] at h1
  exact_mod_cast h1

lemma col_sum_sq {X : Matrix ι ι ℂ} (hX : X.IsHermitian) (hX2 : X * X = 1) (b : ι) : ∑ a, ‖X a b‖ ^ 2 = 1 := by
  rw [← row_sum_sq hX hX2 b]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [← hX.apply a b, norm_star]

/-- The one-step bound for a general inner system at the dyadic scale `2^{-I}`. -/
theorem step_block (I : ℕ) {δ ρ : ℝ} (hδ : 0 ≤ δ) (hρ : 16 ≤ ρ) (hK : 1 ≤ K) {A X : Matrix ι ι ℂ}
    (hA : A.IsHermitian) (hX : X.IsHermitian) (hX2 : X * X = 1) (c : Fin K → ℝ) (hc : ∀ s, |c s| ≤ δ) :
    ∫⁻ h, ∫⁻ g, Dd ((1 / 2) ^ I) (blockH A X h (fun s => c s * g s)) ∂piU K ∂piU K ≤
      ENNReal.ofReal (1 + epsK K ρ) * (2 ^ K * Dd ((1 / 2) ^ I) A +
          ENNReal.ofReal (2 * (1 / 2) ^ I * (Fintype.card (ι × Spins K)) ^ 2)) +
        ENNReal.ofReal (1 + epsK K ρ * ρ ^ 2) * (ENNReal.ofReal (2 * K * δ ^ 2) *
          ((Fintype.card (ι × Spins K) : ENNReal) ^ 2 * ENNReal.ofReal (Lc ((1 / 2) ^ I)) ^ 2 +
            2 * 2 ^ K * ENNReal.ofReal (Lc ((1 / 2) ^ I)) *
              ((Fintype.card ι : ENNReal) * 2 ^ I + (Fintype.card ι : ENNReal) ^ 2 +
      ∑ i ∈ Finset.range I, 8 * 2 ^ i * Dd ((1 / 2) ^ i) A))) + ENNReal.ofReal (epsK K ρ) := by
  set U : Matrix ι ι ℂ := (hA.eigenvectorUnitary : Matrix ι ι ℂ) with hU
  have hUU : star U * U = 1 := Unitary.coe_star_mul_self hA.eigenvectorUnitary
  have hUU' : U * star U = 1 := Unitary.coe_mul_star_self hA.eigenvectorUnitary
  set E := hA.eigenvalues with hE
  have hd : star U * A * U = diagonal fun j => (E j : ℂ) := diag_conj hA
  set X' := star U * X * U with hX'
  have hX'h : X'.IsHermitian := by
    rw [hX', Matrix.IsHermitian, conjTranspose_mul, conjTranspose_mul, hX.eq, star_eq_conjTranspose,
      conjTranspose_conjTranspose, Matrix.mul_assoc]
  have hX'2 : X' * X' = 1 := by
    calc X' * X' = star U * X * (U * star U) * X * U := by simp only [hX', Matrix.mul_assoc]
      _ = 1 := by rw [hUU', Matrix.mul_one, Matrix.mul_assoc (star U) X X, hX2, Matrix.mul_one, hUU]
  have hDA : ∀ κ, Dd κ A = Dd κ (diagonal fun j => (E j : ℂ)) := fun κ => Dd_hermitian κ hA
  have hconj : ∀ κ (h v : Fin K → ℝ), Dd κ (blockH A X h v) =
      Dd κ (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) + offV X' v) := fun κ h v => by
    have h1 := blockH_conj U A X hUU h v
    rw [hd, blockH_diagonal] at h1
    have h2 : star (U ⊗ₖ (1 : Matrix (Spins K) (Spins K) ℂ)) = star U ⊗ₖ (1 : Matrix (Spins K) (Spins K) ℂ) := by
      simp only [star_eq_conjTranspose, conjTranspose_kronecker, conjTranspose_one]
    rw [← h1, ← h2, Dd_conj κ (U ⊗ₖ (1 : Matrix (Spins K) (Spins K) ℂ))]
    rw [h2, ← Matrix.mul_kronecker_mul, hUU, Matrix.one_mul, Matrix.one_kronecker_one]
  have hherm : ∀ h v : Fin K → ℝ,
      (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) + offV X' v).IsHermitian := fun h v => by
    rw [← blockH_diagonal]
    refine blockH_isHermitian ?_ hX'h h v
    rw [← hd, Matrix.IsHermitian, conjTranspose_mul, conjTranspose_mul, hA.eq, star_eq_conjTranspose,
      conjTranspose_conjTranspose, Matrix.mul_assoc]
  simp only [hconj, hDA]
  refine (step_hg (by positivity) (pow_le_one₀ (by norm_num) (by norm_num)) hδ hρ hK E X' (row_sum_sq hX'h hX'2)
    (col_sum_sq hX'h hX'2) c hc hherm).trans ?_
  gcongr
  exact sum_Gs_le I E

lemma rk_mono {κ κ' : ℝ} (h0 : 0 < κ) (h : κ ≤ κ') (x : ℝ) : rk κ x ≤ rk κ' x := by
  unfold rk
  refine elog_anti (div_nonneg (abs_nonneg _) (dk_pos (h0.trans_le h) x).le) ?_
  refine div_le_div_of_nonneg_left (abs_nonneg _) (dk_pos h0 x) (Real.sqrt_le_sqrt ?_)
  have := pow_le_pow_left₀ h0.le h 2
  linarith

lemma Dd_mono {κ κ' : ℝ} (h0 : 0 < κ) (h : κ ≤ κ') {A : Matrix ι ι ℂ} (hA : A.IsHermitian) : Dd κ A ≤ Dd κ' A := by
  rw [Dd_hermitian κ hA, Dd_hermitian κ' hA, Dd_diagonal h0, Dd_diagonal (h0.trans_le h)]
  exact Finset.sum_le_sum fun J _ => rk_mono h0 h _

omit [DecidableEq ι] in
lemma Dd_submatrix {ι' : Type*} [Fintype ι'] [DecidableEq ι'] [DecidableEq ι] (κ : ℝ) (e : ι' ≃ ι) (M : Matrix ι ι ℂ) :
    Dd κ (M.submatrix e e) = Dd κ M := by
  have h1 : -(adM (M.submatrix e e)) = Matrix.reindex (e.prodCongr e).symm (e.prodCongr e).symm (-(adM M)) := by
    ext ⟨a, b⟩ ⟨a', b'⟩
    simp [adM, Matrix.one_apply]
  unfold Dd
  rw [h1, Matrix.charpoly_reindex, Fintype.card_congr e]

/-- The mean deficit of the chain with `r` spins at scale `2^{-i}`. -/
noncomputable def aD (A X : Matrix ι ι ℂ) (α : ℝ) (r i : ℕ) : ENNReal :=
  ∫⁻ ω, Dd ((1 / 2) ^ i) (chainH A X α ω) ∂disorderLaw r

lemma aD_mono {A X : Matrix ι ι ℂ} (hA : A.IsHermitian) (hX : X.IsHermitian) (α : ℝ) (r : ℕ) {i j : ℕ} (h : i ≤ j) :
    aD A X α r j ≤ aD A X α r i :=
  lintegral_mono fun ω => Dd_mono (by positivity) (pow_le_pow_of_le_one (by norm_num) (by norm_num) h)
    (chainH_isHermitian hA hX α ω)

theorem chain_step (r I : ℕ) {α ρ : ℝ} (h0 : 0 ≤ α) (h1 : α ≤ 1) (hρ : 16 ≤ ρ) (hK : 1 ≤ K) {A X : Matrix ι ι ℂ}
    (hA : A.IsHermitian) (hX : X.IsHermitian) (hX2 : X * X = 1) :
    aD A X α (r + K) I ≤
      ENNReal.ofReal (1 + epsK K ρ) * (2 ^ K * aD A X α r I +
          ENNReal.ofReal (2 * (1 / 2) ^ I * (Fintype.card (ι × Spins (r + K))) ^ 2)) +
        ENNReal.ofReal (1 + epsK K ρ * ρ ^ 2) * (ENNReal.ofReal (2 * K * (α ^ r) ^ 2) *
          ((Fintype.card (ι × Spins (r + K)) : ENNReal) ^ 2 * ENNReal.ofReal (Lc ((1 / 2) ^ I)) ^ 2 +
            2 * 2 ^ K * ENNReal.ofReal (Lc ((1 / 2) ^ I)) *
              ((Fintype.card (ι × Spins r) : ENNReal) * 2 ^ I + (Fintype.card (ι × Spins r) : ENNReal) ^ 2 +
      ∑ i ∈ Finset.range I, 8 * 2 ^ i * aD A X α r i))) + ENNReal.ofReal (epsK K ρ) := by
  have hcard : Fintype.card ((ι × Spins r) × Spins K) = Fintype.card (ι × Spins (r + K)) :=
    (Fintype.card_congr (splitE ι r K)).symm
  have hm : ∀ (m i : ℕ), Measurable fun ω : Disorder m => Dd ((1 / 2) ^ i) (chainH A X α ω) := fun m i =>
    measurable_Dd_comp _ (continuous_chainH A X α m)
  have hX' : (X ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ)).IsHermitian := kronecker_isHermitian hX Matrix.isHermitian_one
  have hX'2 : (X ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ)) * (X ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ)) = 1 := by
    rw [← Matrix.mul_kronecker_mul, hX2, Matrix.one_mul, Matrix.one_kronecker_one]
  have hc : ∀ s : Fin K, |α ^ (r + s.val + 1)| ≤ α ^ r := fun s => by
    rw [abs_of_nonneg (pow_nonneg h0 _)]
    exact pow_le_pow_of_le_one h0 h1 (by omega)
  have hpt : ∀ ω₁ : Disorder r, ∫⁻ ω₂, Dd ((1 / 2) ^ I) (chainH A X α (Fin.append ω₁ ω₂)) ∂disorderLaw K =
      ∫⁻ h, ∫⁻ g, Dd ((1 / 2) ^ I) (blockH (chainH A X α ω₁) (X ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ)) h
        (fun s => α ^ (r + s.val + 1) * g s)) ∂piU K ∂piU K := fun ω₁ => by
    have hm2 : Measurable fun ω₂ : Disorder K => Dd ((1 / 2) ^ I) (chainH A X α (Fin.append ω₁ ω₂)) :=
      (hm (r + K) I).comp ((measurable_append r K).comp (measurable_const.prodMk measurable_id))
    rw [lintegral_mkD K hm2]
    refine lintegral_congr fun h => lintegral_congr fun g => ?_
    rw [← Dd_submatrix _ (splitE ι r K).symm, chainH_split]
    rfl
  unfold aD
  rw [lintegral_append r K (hm (r + K) I)]
  simp only [hpt]
  refine (lintegral_mono fun ω₁ => step_block I (pow_nonneg h0 r) hρ hK (chainH_isHermitian hA hX α ω₁) hX' hX'2
    (fun s => α ^ (r + s.val + 1)) hc).trans (le_of_eq ?_)
  rw [hcard]
  have hsum : Measurable fun ω : Disorder r => ∑ i ∈ Finset.range I, 8 * 2 ^ i * Dd ((1 / 2) ^ i) (chainH A X α ω) :=
    Finset.measurable_sum _ fun i _ => (hm r i).const_mul _
  rw [lintegral_add_right _ measurable_const, lintegral_add_left (((hm r I).const_mul _).add_const _ |>.const_mul _),
    lintegral_const_mul _ (((hm r I).const_mul _).add_const _), lintegral_add_right _ measurable_const,
    lintegral_const_mul _ (hm r I),
    lintegral_const_mul _ (((hsum.const_add _).const_mul _).const_add _ |>.const_mul _),
    lintegral_const_mul _ (((hsum.const_add _).const_mul _).const_add _), lintegral_add_left measurable_const,
    lintegral_const_mul _ (hsum.const_add _), lintegral_add_left measurable_const,
    lintegral_finsetSum _ fun i _ => (hm r i).const_mul _]
  simp only [lintegral_const_mul _ (hm r _)]
  simp only [lintegral_const, measure_univ, mul_one]
end QS
end

/-! ### Part RecArith -/
section
namespace QS

lemma arith1 {x N y Q ε : ℝ} (hx : 16 ≤ x) (hN : 1 ≤ N) (hy : 0 < y) (hε : 0 ≤ ε) (hε1 : ε ≤ 1 / 2) :
    (1 + ε) * (x * (N * (Q + 4 * N * y)) + 2 * y * (x * N) ^ 2) ≤
      (x * N) * ((1 + ε) * Q + 4 * (x * N) * y) := by
  have hx0 : 0 < x := by linarith
  set u := x * N ^ 2 * y with hu
  have hu0 : 0 ≤ u := by positivity
  have h0 : (x * N) ^ 2 * y = x * u := by rw [hu]; ring
  have h1 : 16 * u ≤ x * u := mul_le_mul_of_nonneg_right hx hu0
  have h3 : (1 + ε) * (x * (N * (Q + 4 * N * y)) + 2 * y * (x * N) ^ 2) =
      (x * N) * ((1 + ε) * Q) + (1 + ε) * (4 * u + 2 * (x * u)) := by rw [hu]; ring
  have h4 : (x * N) * ((1 + ε) * Q + 4 * (x * N) * y) = (x * N) * ((1 + ε) * Q) + 4 * (x * u) := by rw [hu]; ring
  rw [h3, h4]
  have h5 : (1 + ε) * (4 * u + 2 * (x * u)) ≤ (3 / 2) * ((9 / 4) * (x * u)) :=
    mul_le_mul (by linarith) (by linarith) (by positivity) (by norm_num)
  have : 0 ≤ x * u := by positivity
  linarith

lemma arith2 {x N Mx P Q L i z : ℝ} (hP : 0 ≤ P) (hx : 16 ≤ x) (hN : 1 ≤ N) (hQ : 0 ≤ Q) (hi : 0 ≤ i) (hiz : 1 + i ≤ z)
    (hL0 : 0 ≤ L) (hL : L ≤ 3 + 2 * i) (hm1 : x * N ≤ Mx) (hm2 : N ≤ Mx) (hm3 : P ≤ Mx) :
    (x * N) ^ 2 * L ^ 2 + 2 * x * L * (N * P + N ^ 2 + 8 * N * (Q * P + 4 * N * i)) ≤
      (x * N) * (Mx * ((1 + Q) * (245 * z ^ 2))) := by
  have hx0 : 0 < x := by linarith
  have hN0 : 0 < N := by linarith
  have hMx0 : 0 < Mx := by linarith
  have h1 : N * P + N ^ 2 + 8 * N * (Q * P + 4 * N * i) ≤ N * (Mx * ((1 + Q) * (10 + 32 * i))) := by
    have e1 : N * P + N ^ 2 + 8 * N * (Q * P + 4 * N * i) = N * (P * (1 + 8 * Q) + N * (1 + 32 * i)) := by ring
    rw [e1]
    refine mul_le_mul_of_nonneg_left ?_ hN0.le
    calc P * (1 + 8 * Q) + N * (1 + 32 * i) ≤ Mx * (1 + 8 * Q) + Mx * (1 + 32 * i) := by gcongr
      _ = Mx * (2 + 8 * Q + 32 * i) := by ring
      _ ≤ _ := by
          refine mul_le_mul_of_nonneg_left ?_ hMx0.le
          have e2 : (1 + Q) * (10 + 32 * i) = 10 + 32 * i + 10 * Q + 32 * (Q * i) := by ring
          have := mul_nonneg hQ hi
          rw [e2]; linarith
  have h2 : (x * N) ^ 2 * L ^ 2 ≤ (x * N) * (Mx * ((1 + Q) * (3 + 2 * i) ^ 2)) := by
    calc (x * N) ^ 2 * L ^ 2 = (x * N) * ((x * N) * L ^ 2) := by ring
      _ ≤ (x * N) * (Mx * (3 + 2 * i) ^ 2) := by gcongr
      _ ≤ _ := by
        refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left ?_ hMx0.le) (by positivity)
        exact le_mul_of_one_le_left (by positivity) (by linarith)
  have hz : (1 + i) ^ 2 ≤ z ^ 2 := pow_le_pow_left₀ (by linarith) hiz 2
  have h3 : 132 * i ^ 2 + 244 * i + 69 ≤ 245 * z ^ 2 := by
    have e3 : (1 + i) ^ 2 = 1 + 2 * i + i ^ 2 := by ring
    have : 0 ≤ i ^ 2 := by positivity
    linarith
  calc _ ≤ (x * N) * (Mx * ((1 + Q) * (3 + 2 * i) ^ 2)) +
        2 * x * (3 + 2 * i) * (N * (Mx * ((1 + Q) * (10 + 32 * i)))) := by gcongr
    _ = (x * N) * (Mx * ((1 + Q) * (132 * i ^ 2 + 244 * i + 69))) := by ring
    _ ≤ _ := by gcongr

/-- Arithmetic of one step, in real numbers. -/
lemma step_arith {c₀ α Q ε : ℝ} (hc : 1 ≤ c₀) (hQ : 0 ≤ Q) (hε : 0 ≤ ε) (hε1 : ε ≤ 1 / 2)
    (r K I : ℕ) (hK : 4 ≤ K) (hI : I ≤ r + 2 * K) :
    (1 + ε) * (2 ^ K * ((c₀ * 2 ^ r) * (Q + 4 * (c₀ * 2 ^ r) * (1 / 2) ^ I)) +
        2 * (1 / 2) ^ I * (c₀ * 2 ^ (r + K)) ^ 2) +
      (1 + ε * ((2:ℝ) ^ K) ^ 2) * (2 * K * (α ^ r) ^ 2 * ((c₀ * 2 ^ (r + K)) ^ 2 * (Lc ((1 / 2) ^ I)) ^ 2 +
        2 * 2 ^ K * Lc ((1 / 2) ^ I) * ((c₀ * 2 ^ r) * 2 ^ I + (c₀ * 2 ^ r) ^ 2 +
          8 * (c₀ * 2 ^ r) * (Q * 2 ^ I + 4 * (c₀ * 2 ^ r) * I)))) + ε ≤
    (c₀ * 2 ^ (r + K)) * ((1 + Q) * (1 + (ε + 980 * c₀ * K * (1 + r + 2 * K) ^ 2 * (2 * α ^ 2) ^ r * 16 ^ K)) - 1 +
      4 * (c₀ * 2 ^ (r + K)) * (1 / 2) ^ I) := by
  have hpK : (16:ℝ) ≤ 2 ^ K := by
    calc (16:ℝ) = 2 ^ 4 := by norm_num
      _ ≤ 2 ^ K := pow_le_pow_right₀ (by norm_num) hK
  have e16 : (16:ℝ) ^ K = 2 ^ K * 2 ^ K * (2 ^ K * 2 ^ K) := by
    rw [← mul_pow, ← mul_pow]; norm_num
  have eα : (2 * α ^ 2) ^ r = 2 ^ r * (α ^ r) ^ 2 := by rw [mul_pow, ← pow_mul, ← pow_mul, mul_comm 2 r]
  have hm3' : (2:ℝ) ^ I ≤ 2 ^ r * (2 ^ K * 2 ^ K) := by
    calc (2:ℝ) ^ I ≤ 2 ^ (r + 2 * K) := pow_le_pow_right₀ (by norm_num) hI
      _ = _ := by rw [pow_add, two_mul, pow_add]
  have h2r : (1:ℝ) ≤ 2 ^ r := one_le_pow₀ (by norm_num)
  have hlog : Real.log 2 ≤ 1 := by
    have := Real.log_le_sub_one_of_pos (show (0:ℝ) < 2 by norm_num); linarith
  have hI0 : (0:ℝ) ≤ I := Nat.cast_nonneg I
  have hy0 : (0:ℝ) < (1 / 2) ^ I := by positivity
  have hL : Lc ((1 / 2) ^ I) ≤ 3 + 2 * I := by
    unfold Lc
    rw [_root_.one_div_pow, one_div_one_div, Real.log_pow]
    have := mul_le_mul_of_nonneg_left hlog hI0
    linarith
  have hL0 : 0 ≤ Lc ((1 / 2) ^ I) := by
    have := Lc_pos hy0 (pow_le_one₀ (by norm_num) (by norm_num)); linarith
  have hIr : 1 + (I:ℝ) ≤ 1 + r + 2 * K := by
    have : (I:ℝ) ≤ r + 2 * K := by exact_mod_cast hI
    linarith
  have hαr : 0 ≤ (α ^ r) ^ 2 := by positivity
  have hP0 : (0:ℝ) < 2 ^ I := by positivity
  have hK0 : (0:ℝ) ≤ K := Nat.cast_nonneg K
  rw [e16, eα, pow_add 2 r K]
  generalize (2:ℝ) ^ K = x at *
  generalize ((1:ℝ) / 2) ^ I = y at *
  generalize (2:ℝ) ^ I = P at *
  generalize (α ^ r) ^ 2 = a at *
  generalize (2:ℝ) ^ r = p at *
  generalize Lc y = L at *
  generalize (1 + (r:ℝ) + 2 * K) = z at *
  have hx0 : 0 < x := by linarith
  have hN0 : 1 ≤ c₀ * p := one_le_mul_of_one_le_of_one_le hc h2r
  have hm0 : c₀ * p ≤ x * (c₀ * p) := le_mul_of_one_le_left (by linarith) (by linarith)
  have hm1 : x * (c₀ * p) ≤ c₀ * p * (x * x) := by
    have e : c₀ * p * (x * x) = x * (x * (c₀ * p)) := by ring
    rw [e]; exact mul_le_mul_of_nonneg_left hm0 hx0.le
  have hm3 : P ≤ c₀ * p * (x * x) := by
    refine hm3'.trans ?_
    rw [mul_assoc]; exact le_mul_of_one_le_left (by positivity) hc
  have t1 := arith1 (Q := Q) hpK hN0 hy0 hε hε1
  have t2 := arith2 hP0.le hpK hN0 hQ hI0 hIr hL0 hL hm1 (hm0.trans hm1) hm3
  have hx2 : 1 ≤ x ^ 2 := one_le_pow₀ (by linarith)
  have t3 : 1 + ε * x ^ 2 ≤ 2 * x ^ 2 := by
    have := mul_le_mul_of_nonneg_right hε1 (sq_nonneg x)
    linarith
  set N := c₀ * p with hN
  have hz0 : 0 ≤ z := by linarith
  have t4 : (1 + ε * x ^ 2) * (2 * K * a * ((x * N) ^ 2 * L ^ 2 +
        2 * x * L * (N * P + N ^ 2 + 8 * N * (Q * P + 4 * N * I)))) ≤
      (x * N) * ((1 + Q) * (980 * c₀ * K * z ^ 2 * (p * a) * (x * x * (x * x)))) := by
    calc _ ≤ (2 * x ^ 2) * (2 * K * a * ((x * N) * (N * (x * x) * ((1 + Q) * (245 * z ^ 2))))) := by gcongr
      _ = _ := by rw [hN]; ring
  have t5 : ε ≤ (x * N) * ε := le_mul_of_one_le_left hε (by linarith)
  have eN : c₀ * (p * x) = x * N := by rw [hN]; ring
  rw [eN]
  calc _ ≤ (x * N) * ((1 + ε) * Q + 4 * (x * N) * y) +
        (x * N) * ((1 + Q) * (980 * c₀ * K * z ^ 2 * (p * a) * (x * x * (x * x)))) + (x * N) * ε :=
        add_le_add (add_le_add t1 t4) t5
    _ = _ := by ring
end QS
end

/-! ### Part Recur -/
section
open Matrix MeasureTheory
open scoped Kronecker
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The inductive claim: deficits of the `r`-chain are bounded per level, uniformly in the scale. -/
def Pcl (A X : Matrix ι ι ℂ) (α : ℝ) (r : ℕ) (Q : ℝ) : Prop :=
  ∀ i : ℕ, aD A X α r i ≤ ENNReal.ofReal
    ((Fintype.card ι * 2 ^ r) * (Q + 4 * (Fintype.card ι * 2 ^ r) * (1 / 2) ^ i))

lemma Pcl_mono {A X : Matrix ι ι ℂ} {α : ℝ} {r : ℕ} {Q Q' : ℝ} (h : Pcl A X α r Q) (hQ : Q ≤ Q') : Pcl A X α r Q' :=
  fun i => (h i).trans (ENNReal.ofReal_le_ofReal (by gcongr))

/-- The error of one step. -/
noncomputable def thK (c₀ α : ℝ) (r K : ℕ) : ℝ :=
  epsK K (2 ^ K) + 980 * c₀ * K * (1 + r + 2 * K) ^ 2 * (2 * α ^ 2) ^ r * 16 ^ K + 4 * c₀ * (1 / 2) ^ K

theorem Pcl_step [Nonempty ι] {A X : Matrix ι ι ℂ} (hA : A.IsHermitian) (hX : X.IsHermitian) (hX2 : X * X = 1)
    {α : ℝ} (h0 : 0 ≤ α) (h1 : α ≤ 1) {r K : ℕ} (hK : 4 ≤ K) (hε : epsK K (2 ^ K) ≤ 1 / 2) {Q : ℝ} (hQ : 0 ≤ Q)
    (hP : Pcl A X α r Q) : Pcl A X α (r + K) ((1 + Q) * (1 + thK (Fintype.card ι : ℝ) α r K) - 1) := by
  set c₀ : ℝ := (Fintype.card ι : ℝ) with hc₀
  have hc : 1 ≤ c₀ := by rw [hc₀]; exact_mod_cast Fintype.card_pos
  have hρ : (16:ℝ) ≤ 2 ^ K := by
    calc (16:ℝ) = 2 ^ 4 := by norm_num
      _ ≤ 2 ^ K := pow_le_pow_right₀ (by norm_num) hK
  have hε0 := epsK_nonneg (K := K) (by omega) hρ
  set ε := epsK K (2 ^ K) with hεd
  have hcardr : ∀ m : ℕ, (Fintype.card (ι × Spins m) : ℝ) = c₀ * 2 ^ m := fun m => by
    simp [Fintype.card_prod, hc₀]
  have hcardr' : ∀ m : ℕ, (Fintype.card (ι × Spins m) : ENNReal) = ENNReal.ofReal (c₀ * 2 ^ m) := fun m => by
    rw [← hcardr, ENNReal.ofReal_natCast]
  -- the step at scales `I ≤ r + 2 K`
  have main : ∀ I ≤ r + 2 * K, aD A X α (r + K) I ≤ ENNReal.ofReal
      ((c₀ * 2 ^ (r + K)) * ((1 + Q) * (1 + (ε + 980 * c₀ * K * (1 + r + 2 * K) ^ 2 * (2 * α ^ 2) ^ r * 16 ^ K)) - 1 +
      4 * (c₀ * 2 ^ (r + K)) * (1 / 2) ^ I)) := fun I hI => by
    refine (chain_step r I h0 h1 hρ (by omega) hA hX hX2).trans ?_
    have hL0 : 0 ≤ Lc ((1 / 2) ^ I) := by
      have := Lc_pos (η := (1 / 2) ^ I) (by positivity) (pow_le_one₀ (by norm_num) (by norm_num)); linarith
    have hsum : ∑ i ∈ Finset.range I, 8 * 2 ^ i * aD A X α r i ≤
        ENNReal.ofReal (8 * (c₀ * 2 ^ r) * (Q * 2 ^ I + 4 * (c₀ * 2 ^ r) * I)) := by
      calc _ ≤ ∑ i ∈ Finset.range I, ENNReal.ofReal (8 * (c₀ * 2 ^ r) * (Q * 2 ^ i + 4 * (c₀ * 2 ^ r))) := by
            refine Finset.sum_le_sum fun i _ => ?_
            have e1 : (8 * 2 ^ i : ENNReal) = ENNReal.ofReal (8 * 2 ^ i) := by
              rw [ENNReal.ofReal_mul (by norm_num), ENNReal.ofReal_pow (by norm_num)]; simp
            rw [e1]
            calc _ ≤ ENNReal.ofReal (8 * 2 ^ i) * ENNReal.ofReal ((c₀ * 2 ^ r) * (Q + 4 * (c₀ * 2 ^ r) * (1 / 2) ^ i)) :=
                  mul_le_mul_right (hP i) _
              _ = _ := by
                  rw [← ENNReal.ofReal_mul (by positivity)]
                  congr 1
                  have : (2:ℝ) ^ i * (1 / 2) ^ i = 1 := by rw [← mul_pow]; norm_num
                  linear_combination 32 * (c₀ * 2 ^ r) ^ 2 * this
        _ = ENNReal.ofReal (∑ i ∈ Finset.range I, 8 * (c₀ * 2 ^ r) * (Q * 2 ^ i + 4 * (c₀ * 2 ^ r))) :=
            (ENNReal.ofReal_sum_of_nonneg fun i _ => by positivity).symm
        _ ≤ _ := by
            refine ENNReal.ofReal_le_ofReal ?_
            rw [← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const, Finset.card_range,
              nsmul_eq_mul]
            have hg : ∑ i ∈ Finset.range I, (2:ℝ) ^ i ≤ 2 ^ I := by
              rw [geom_sum_eq (by norm_num)]; norm_num
            have : Q * ∑ i ∈ Finset.range I, (2:ℝ) ^ i ≤ Q * 2 ^ I := mul_le_mul_of_nonneg_left hg hQ
            refine mul_le_mul_of_nonneg_left ?_ (by positivity)
            linarith
    have h2K : (2 ^ K : ENNReal) = ENNReal.ofReal (2 ^ K) := by rw [ENNReal.ofReal_pow (by norm_num)]; simp
    have h2I : (2 ^ I : ENNReal) = ENNReal.ofReal (2 ^ I) := by rw [ENNReal.ofReal_pow (by norm_num)]; simp
    have h2 : (2 : ENNReal) = ENNReal.ofReal 2 := by simp
    rw [hcardr, hcardr', hcardr']
    refine le_trans ?_ (ENNReal.ofReal_le_ofReal (step_arith hc hQ hε0 hε r K I hK hI))
    calc _ ≤ ENNReal.ofReal (1 + ε) * (ENNReal.ofReal (2 ^ K) *
            ENNReal.ofReal ((c₀ * 2 ^ r) * (Q + 4 * (c₀ * 2 ^ r) * (1 / 2) ^ I)) +
          ENNReal.ofReal (2 * (1 / 2) ^ I * (c₀ * 2 ^ (r + K)) ^ 2)) +
        ENNReal.ofReal (1 + ε * ((2:ℝ) ^ K) ^ 2) * (ENNReal.ofReal (2 * K * (α ^ r) ^ 2) *
          (ENNReal.ofReal (c₀ * 2 ^ (r + K)) ^ 2 * ENNReal.ofReal (Lc ((1 / 2) ^ I)) ^ 2 +
            ENNReal.ofReal 2 * ENNReal.ofReal (2 ^ K) * ENNReal.ofReal (Lc ((1 / 2) ^ I)) *
              (ENNReal.ofReal (c₀ * 2 ^ r) * ENNReal.ofReal (2 ^ I) + ENNReal.ofReal (c₀ * 2 ^ r) ^ 2 +
                ENNReal.ofReal (8 * (c₀ * 2 ^ r) * (Q * 2 ^ I + 4 * (c₀ * 2 ^ r) * I))))) + ENNReal.ofReal ε := by
          rw [← h2K, ← h2I, ← h2]
          gcongr
          exact hP I
      _ = _ := by
          rw [← ENNReal.ofReal_pow (by positivity), ← ENNReal.ofReal_pow hL0, ← ENNReal.ofReal_pow (by positivity),
            ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_add (by positivity) (by positivity),
            ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_mul (by positivity),
            ← ENNReal.ofReal_mul (by norm_num), ← ENNReal.ofReal_mul (by positivity),
            ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_add (by positivity) (by positivity),
            ← ENNReal.ofReal_add (by positivity) (by positivity), ← ENNReal.ofReal_mul (by positivity),
            ← ENNReal.ofReal_add (by positivity) (by positivity), ← ENNReal.ofReal_mul (by positivity),
            ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_add (by positivity) (by positivity),
            ← ENNReal.ofReal_add (by positivity) hε0]
  -- all scales
  have hη : 0 ≤ 980 * c₀ * K * (1 + r + 2 * K) ^ 2 * (2 * α ^ 2) ^ r * 16 ^ K := by positivity
  have hthK : thK c₀ α r K = ε + 980 * c₀ * K * (1 + r + 2 * K) ^ 2 * (2 * α ^ 2) ^ r * 16 ^ K + 4 * c₀ * (1 / 2) ^ K := rfl
  have hle : (1 + Q) * (1 + (ε + 980 * c₀ * K * (1 + r + 2 * K) ^ 2 * (2 * α ^ 2) ^ r * 16 ^ K)) - 1 + 4 * c₀ * (1 / 2) ^ K ≤
      (1 + Q) * (1 + thK c₀ α r K) - 1 := by
    rw [hthK]
    have : 0 ≤ 4 * c₀ * (1 / 2) ^ K := by positivity
    nlinarith
  intro i
  rcases le_total i (r + 2 * K) with hi | hi
  · refine (main i hi).trans (ENNReal.ofReal_le_ofReal ?_)
    have : 0 ≤ 4 * c₀ * (1 / 2) ^ K := by positivity
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    linarith
  · refine (aD_mono hA hX α (r + K) hi).trans ((main _ le_rfl).trans (ENNReal.ofReal_le_ofReal ?_))
    have e1 : 4 * (c₀ * 2 ^ (r + K)) * (1 / 2) ^ (r + 2 * K) = 4 * c₀ * (1 / 2) ^ K := by
      rw [show r + 2 * K = (r + K) + K by ring, pow_add (1 / 2 : ℝ) (r + K) K]
      have : (2:ℝ) ^ (r + K) * (1 / 2) ^ (r + K) = 1 := by rw [← mul_pow]; norm_num
      linear_combination 4 * c₀ * (1 / 2) ^ K * this
    rw [e1]
    have : 0 ≤ 4 * (c₀ * 2 ^ (r + K)) * (1 / 2) ^ i := by positivity
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    linarith
end QS
end

/-! ### Part Theta -/
section
open Filter Topology
namespace QS

lemma tendsto_log_sqrt : Tendsto (fun K : ℕ => (1 + Real.log K) / Real.sqrt K) atTop (𝓝 0) := by
  have h1 : Tendsto (fun K : ℕ => Real.sqrt K) atTop atTop :=
    Real.tendsto_sqrt_atTop.comp tendsto_natCast_atTop_atTop
  have h2 := (Real.tendsto_pow_log_div_mul_add_atTop 1 0 1 one_ne_zero).comp h1
  have h3 := (tendsto_inv_atTop_zero.comp h1).add (h2.const_mul 2)
  simp only [mul_zero, add_zero] at h3
  refine h3.congr fun K => ?_
  simp only [Function.comp, pow_one, one_mul, add_zero]
  rw [Real.log_sqrt (Nat.cast_nonneg K)]
  ring

/-- The one-step errors along the scales are eventually at most `1/√R`. -/
theorem theta_small {c₀ α : ℝ} (hc : 1 ≤ c₀) (hα : 2 * α ^ 2 < 1) : ∃ q : ℕ, 1 ≤ q ∧ ∃ R₁ : ℕ, ∀ R ≥ R₁,
    4 ≤ R / (q + 1) ∧ epsK (R / (q + 1)) (2 ^ (R / (q + 1))) ≤ 1 / 2 ∧
      thK c₀ α (R - R / (q + 1)) (R / (q + 1)) ≤ 1 / Real.sqrt R := by
  have hβ0 : 0 ≤ 2 * α ^ 2 := by positivity
  set β := 2 * α ^ 2 with hβ
  obtain ⟨q, hq1, hq⟩ : ∃ q : ℕ, 1 ≤ q ∧ β ^ q < 1 / 32 := by
    obtain ⟨q, hq⟩ := exists_pow_lt_of_lt_one (show (0:ℝ) < 1 / 32 by norm_num) hα
    exact ⟨q + 1, by omega, (pow_le_pow_of_le_one hβ0 hα.le (Nat.le_succ q)).trans_lt hq⟩
  refine ⟨q, hq1, ?_⟩
  set s : ℝ := Real.sqrt (q + 1) with hs
  have hs1 : 1 ≤ s := Real.one_le_sqrt.2 (by linarith [(Nat.cast_nonneg q : (0:ℝ) ≤ q)])
  -- the two decaying sequences
  set C₁ : ℝ := Real.exp 1 * 32 / Real.log 2 * (2 * s) with hC₁
  set C₂ : ℝ := (980 * c₀ * (q + 2) ^ 2 + 4 * c₀) * (2 * s) with hC₂
  have hlog2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have T1 : Tendsto (fun K : ℕ => C₁ * ((1 + Real.log K) / Real.sqrt K)) atTop (𝓝 0) := by
    simpa using tendsto_log_sqrt.const_mul C₁
  have T2 : Tendsto (fun K : ℕ => C₂ * (((K + 1 : ℕ) : ℝ) ^ 4 * (1 / 2) ^ (K + 1))) atTop (𝓝 0) := by
    have h := (tendsto_pow_const_mul_const_pow_of_abs_lt_one 4 (r := (1/2 : ℝ))
      (by rw [abs_of_pos] <;> norm_num)).comp (tendsto_add_atTop_nat 1)
    simpa using h.const_mul C₂
  have T := T1.add T2
  rw [add_zero] at T
  have ev : ∀ᶠ K : ℕ in atTop, 4 ≤ K ∧ C₁ * ((1 + Real.log K) / Real.sqrt K) ≤ 1 / 2 ∧
      C₁ * ((1 + Real.log K) / Real.sqrt K) + C₂ * (((K + 1 : ℕ) : ℝ) ^ 4 * (1 / 2) ^ (K + 1)) ≤ 1 := by
    filter_upwards [eventually_ge_atTop 4, T1.eventually_le_const (show (0:ℝ) < 1 / 2 by norm_num),
      T.eventually_le_const (show (0:ℝ) < 1 by norm_num)] with K h1 h2 h3
    exact ⟨h1, h2, h3⟩
  have hdiv : Tendsto (fun R : ℕ => R / (q + 1)) atTop atTop := Nat.tendsto_div_const_atTop (by omega)
  obtain ⟨R₁, hR₁⟩ := eventually_atTop.1 (hdiv.eventually ev)
  refine ⟨R₁, fun R hR => ?_⟩
  obtain ⟨h4, hA, hB⟩ := hR₁ R hR
  set K := R / (q + 1) with hK
  have hK1 : (1:ℝ) ≤ K := by exact_mod_cast (by omega : 1 ≤ K)
  have hK0 : (0:ℝ) < K := by linarith
  have hlK : 0 ≤ Real.log K := Real.log_nonneg hK1
  have hsK : 0 < Real.sqrt K := Real.sqrt_pos.2 hK0
  -- `epsK` against `1/√K`
  have heps : epsK K (2 ^ K) * (2 * s * Real.sqrt K) = C₁ * ((1 + Real.log K) / Real.sqrt K) := by
    have hKK : (K:ℝ) = Real.sqrt K * Real.sqrt K := (Real.mul_self_sqrt hK0.le).symm
    unfold epsK
    rw [Real.log_pow, hC₁]
    generalize Real.log (K:ℝ) = l at *
    generalize Real.sqrt (K:ℝ) = t at *
    rw [hKK]
    field_simp
  have heps0 : 0 ≤ epsK K (2 ^ K) := epsK_nonneg (by omega) (by
    calc (16:ℝ) = 2 ^ 4 := by norm_num
      _ ≤ 2 ^ K := pow_le_pow_right₀ (by norm_num) h4)
  have hsK1 : 1 ≤ Real.sqrt K := Real.one_le_sqrt.2 hK1
  refine ⟨h4, ?_, ?_⟩
  · refine le_trans ?_ hA
    rw [← heps]
    exact le_mul_of_one_le_right heps0 (by nlinarith)
  -- size of `R`
  have hRlt : R < (q + 1) * (K + 1) := by
    have := Nat.lt_div_mul_add (a := R) (b := q + 1) (by omega)
    rw [← hK] at this
    linarith [this]
  have hRge : (q + 1) * K ≤ R := Nat.mul_div_le R (q + 1)
  have hR0 : (0:ℝ) < R := by
    have : 0 < R := by nlinarith
    exact_mod_cast this
  have hRle : (R:ℝ) ≤ (q + 1) * (K + 1) := by exact_mod_cast hRlt.le
  have hsqrtR : Real.sqrt R ≤ s * (2 * Real.sqrt K) := by
    calc Real.sqrt R ≤ Real.sqrt ((q + 1) * (4 * K)) := Real.sqrt_le_sqrt (hRle.trans (by gcongr; linarith))
      _ = s * (2 * Real.sqrt K) := by
          rw [Real.sqrt_mul (by positivity), Real.sqrt_mul (by norm_num)]
          rw [show (4:ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have hr : q * K ≤ R - K := by
    have : (q + 1) * K = q * K + K := by ring
    omega
  have hrR : ((R - K : ℕ) : ℝ) ≤ R := by exact_mod_cast Nat.sub_le R K
  -- the exponentially small terms
  have hpow : β ^ (R - K) * 16 ^ K ≤ (1 / 2) ^ K := by
    calc β ^ (R - K) * 16 ^ K ≤ β ^ (q * K) * 16 ^ K := by
          gcongr ?_ * _
          exact pow_le_pow_of_le_one hβ0 hα.le hr
      _ = (β ^ q * 16) ^ K := by rw [pow_mul, ← mul_pow]
      _ ≤ (1 / 2) ^ K := pow_le_pow_left₀ (by positivity) (by linarith) K
  have hc0 : 0 ≤ c₀ := by linarith
  have hz : 1 + ((R - K : ℕ) : ℝ) + 2 * K ≤ (q + 2) * (K + 1) := by
    have hKle : K ≤ R := le_trans (Nat.le_mul_of_pos_left K (by omega)) hRge
    rw [Nat.cast_sub hKle]
    have : ((q:ℝ) + 2) * (K + 1) = (q + 1) * (K + 1) + (K + 1) := by ring
    linarith
  have hz0 : 0 ≤ 1 + ((R - K : ℕ) : ℝ) + 2 * K := by positivity
  have hrest : 980 * c₀ * K * (1 + ((R - K : ℕ) : ℝ) + 2 * K) ^ 2 * (2 * α ^ 2) ^ (R - K) * 16 ^ K +
      4 * c₀ * (1 / 2) ^ K ≤ (980 * c₀ * (q + 2) ^ 2 + 4 * c₀) * ((K + 1) ^ 3 * (1 / 2) ^ K) := by
    have h5 : 980 * c₀ * K * (1 + ((R - K : ℕ) : ℝ) + 2 * K) ^ 2 * (2 * α ^ 2) ^ (R - K) * 16 ^ K ≤
        980 * c₀ * (K + 1) * ((q + 2) * (K + 1)) ^ 2 * (1 / 2) ^ K := by
      rw [mul_assoc _ ((2 * α ^ 2) ^ (R - K))]
      gcongr
      linarith
    have h6 : (1:ℝ) ≤ (K + 1) ^ 3 := one_le_pow₀ (by linarith)
    have h7 : 4 * c₀ * (1 / 2) ^ K ≤ 4 * c₀ * ((K + 1) ^ 3 * (1 / 2) ^ K) := by
      gcongr; exact le_mul_of_one_le_left (by positivity) h6
    calc _ ≤ _ := add_le_add h5 h7
      _ = _ := by ring
  rw [le_div_iff₀ (Real.sqrt_pos.2 hR0)]
  have hth : thK c₀ α (R - K) K = epsK K (2 ^ K) + (980 * c₀ * K * (1 + ((R - K : ℕ) : ℝ) + 2 * K) ^ 2 *
      (2 * α ^ 2) ^ (R - K) * 16 ^ K + 4 * c₀ * (1 / 2) ^ K) := by unfold thK; ring
  have hrest0 : 0 ≤ (980 * c₀ * (q + 2) ^ 2 + 4 * c₀) * ((K + 1) ^ 3 * (1 / 2 : ℝ) ^ K) := by positivity
  have hsK2 : Real.sqrt K ≤ (K + 1) / 2 := by
    nlinarith [Real.sq_sqrt hK0.le, sq_nonneg (Real.sqrt K - 1)]
  calc thK c₀ α (R - K) K * Real.sqrt R ≤
        (epsK K (2 ^ K) + (980 * c₀ * (q + 2) ^ 2 + 4 * c₀) * ((K + 1) ^ 3 * (1 / 2) ^ K)) * (s * (2 * Real.sqrt K)) := by
        rw [hth]; gcongr
    _ = epsK K (2 ^ K) * (2 * s * Real.sqrt K) +
        (980 * c₀ * (q + 2) ^ 2 + 4 * c₀) * ((K + 1) ^ 3 * (1 / 2) ^ K) * (2 * s) * Real.sqrt K := by ring
    _ ≤ C₁ * ((1 + Real.log K) / Real.sqrt K) +
        (980 * c₀ * (q + 2) ^ 2 + 4 * c₀) * ((K + 1) ^ 3 * (1 / 2) ^ K) * (2 * s) * ((K + 1) / 2) := by
        rw [heps]; gcongr
    _ = C₁ * ((1 + Real.log K) / Real.sqrt K) + C₂ * (((K + 1 : ℕ) : ℝ) ^ 4 * (1 / 2) ^ (K + 1)) := by
        rw [hC₂]; push_cast; ring
    _ ≤ 1 := hB
end QS
end

/-! ### Part Bound -/
section
open Matrix MeasureTheory
open scoped Kronecker
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

lemma rk_ne_top {κ x : ℝ} (hx : x ≠ 0) (hκ : 0 < κ) : rk κ x ≠ ⊤ := by
  unfold rk elog
  rw [ite_eq_right (div_pos (abs_pos.2 hx) (dk_pos hκ x)).ne']
  exact ENNReal.ofReal_ne_top

lemma Dd_ne_top {κ : ℝ} (hκ : 0 < κ) {A : Matrix ι ι ℂ} (hA : A.IsHermitian)
    (hd : ∀ i j, i ≠ j → hA.eigenvalues i ≠ hA.eigenvalues j) : Dd κ A ≠ ⊤ := by
  rw [Dd_hermitian κ hA, Dd_diagonal hκ]
  refine ENNReal.sum_ne_top.2 fun J hJ => ?_
  exact rk_ne_top (sub_ne_zero.2 (hd _ _ (Finset.mem_offDiag.1 hJ).2.2)) hκ

lemma aD_zero {A X : Matrix ι ι ℂ} (α : ℝ) (i : ℕ) : aD A X α 0 i = Dd ((1 / 2) ^ i) A := by
  have h1 : ∀ ω : Disorder 0, Dd ((1 / 2) ^ i) (chainH A X α ω) = Dd ((1 / 2) ^ i) A := fun ω => by
    rw [← Dd_submatrix _ (Equiv.prodUnique ι (Spins 0)).symm]
    congr 1
    ext a b
    simp [chainH, blockH]
  unfold aD
  simp only [h1]
  simp

/-- The mean deficit is finite for every chain length. -/
theorem aD_ne_top [Nonempty ι] {A X : Matrix ι ι ℂ} (hA : A.IsHermitian) (hX : X.IsHermitian) (hX2 : X * X = 1)
    (hd : Dd 1 A ≠ ⊤) {α : ℝ} (h0 : 0 ≤ α) (h1 : α ≤ 1) (r : ℕ) :
    aD A X α r 0 ≠ ⊤ := by
  have hz : aD A X α 0 0 ≠ ⊤ := by rw [aD_zero, pow_zero]; exact hd
  rcases Nat.eq_zero_or_pos r with rfl | hr
  · exact hz
  have h := chain_step (K := r) 0 0 h0 h1 (le_refl (16:ℝ)) hr hA hX hX2
  rw [Nat.zero_add] at h
  refine ne_top_of_le_ne_top ?_ h
  simp only [Finset.range_zero, Finset.sum_empty, add_zero]
  refine ENNReal.add_ne_top.2 ⟨ENNReal.add_ne_top.2 ⟨?_, ?_⟩, ENNReal.ofReal_ne_top⟩
  · refine ENNReal.mul_ne_top ENNReal.ofReal_ne_top (ENNReal.add_ne_top.2 ⟨ENNReal.mul_ne_top ?_ hz, ENNReal.ofReal_ne_top⟩)
    exact ENNReal.pow_ne_top (by simp)
  · have hn : ∀ n : ℕ, (n : ENNReal) ≠ ⊤ := fun n => ENNReal.natCast_ne_top n
    refine ENNReal.mul_ne_top ENNReal.ofReal_ne_top (ENNReal.mul_ne_top ENNReal.ofReal_ne_top
      (ENNReal.add_ne_top.2 ⟨ENNReal.mul_ne_top (ENNReal.pow_ne_top (hn _)) (ENNReal.pow_ne_top ENNReal.ofReal_ne_top),
        ENNReal.mul_ne_top (ENNReal.mul_ne_top (ENNReal.mul_ne_top (by simp) (ENNReal.pow_ne_top (by simp)))
          ENNReal.ofReal_ne_top) (ENNReal.add_ne_top.2 ⟨ENNReal.mul_ne_top (hn _) (by simp), ENNReal.pow_ne_top (hn _)⟩)⟩))

lemma Pcl_exists [Nonempty ι] {A X : Matrix ι ι ℂ} (hA : A.IsHermitian) (hX : X.IsHermitian) (hX2 : X * X = 1)
    (hd : Dd 1 A ≠ ⊤) {α : ℝ} (h0 : 0 ≤ α) (h1 : α ≤ 1) (r : ℕ) :
    ∃ Q : ℝ, 0 ≤ Q ∧ Pcl A X α r Q := by
  have hf := aD_ne_top hA hX hX2 hd h0 h1 r
  refine ⟨(aD A X α r 0).toReal, ENNReal.toReal_nonneg, fun i => ?_⟩
  refine (aD_mono hA hX α r (Nat.zero_le i)).trans ?_
  rw [← ENNReal.ofReal_toReal hf]
  refine ENNReal.ofReal_le_ofReal ?_
  rw [ENNReal.toReal_ofReal ENNReal.toReal_nonneg]
  have hc : (1:ℝ) ≤ Fintype.card ι := by exact_mod_cast Fintype.card_pos
  have h2 : (1:ℝ) ≤ Fintype.card ι * 2 ^ r := one_le_mul_of_one_le_of_one_le hc (one_le_pow₀ (by norm_num))
  have h3 : (0:ℝ) ≤ (aD A X α r 0).toReal := ENNReal.toReal_nonneg
  have h4 : 0 ≤ 4 * (Fintype.card ι * 2 ^ r : ℝ) * (1 / 2) ^ i := by positivity
  calc (aD A X α r 0).toReal ≤ (aD A X α r 0).toReal + 4 * (Fintype.card ι * 2 ^ r : ℝ) * (1 / 2) ^ i := by linarith
    _ ≤ _ := le_mul_of_one_le_left (by positivity) h2

/-- **Part II.** Uniform bound of the deficits per level, for all chain lengths and scales. -/
theorem deficit_bound [Nonempty ι] {A X : Matrix ι ι ℂ} (hA : A.IsHermitian) (hX : X.IsHermitian) (hX2 : X * X = 1)
    (hd : Dd 1 A ≠ ⊤) {α : ℝ} (h0 : 0 ≤ α) (h1 : 2 * α ^ 2 < 1) :
    ∃ Q : ℝ, 0 ≤ Q ∧ ∀ r, Pcl A X α r Q := by
  have hα1 : α ≤ 1 := by nlinarith
  have hc : (1:ℝ) ≤ Fintype.card ι := by exact_mod_cast Fintype.card_pos
  obtain ⟨q, hq1, R₁, hq⟩ := theta_small hc h1
  choose Q₀ hQ₀ hPQ using fun r => Pcl_exists hA hX hX2 hd h0 hα1 r
  set B : ℝ := 8 * (q + 1) with hB
  have hB0 : 0 < B := by positivity
  set M : ℝ := (1 + ∑ r ∈ Finset.range R₁, Q₀ r) * Real.exp B with hM
  have hsum0 : 0 ≤ ∑ r ∈ Finset.range R₁, Q₀ r := Finset.sum_nonneg fun r _ => hQ₀ r
  have hM1 : Real.exp B ≤ M := le_mul_of_one_le_left (Real.exp_pos _).le (by linarith)
  have hM0 : 0 < M := (Real.exp_pos _).trans_le hM1
  have hφ1 : ∀ R : ℕ, 1 ≤ M * Real.exp (-B / Real.sqrt R) := fun R => by
    have h2 : -B ≤ -B / Real.sqrt R := by
      rcases Nat.eq_zero_or_pos R with rfl | hR
      · simp [hB0.le]
      · have : 1 ≤ Real.sqrt R := Real.one_le_sqrt.2 (by exact_mod_cast hR)
        rw [neg_div, neg_le_neg_iff]
        exact div_le_self hB0.le this
    calc (1:ℝ) = Real.exp B * Real.exp (-B) := by rw [← Real.exp_add]; simp
      _ ≤ _ := mul_le_mul hM1 (Real.exp_le_exp.2 h2) (Real.exp_pos _).le hM0.le
  have claim : ∀ R, Pcl A X α R (M * Real.exp (-B / Real.sqrt R) - 1) := by
    intro R
    induction R using Nat.strong_induction_on with
    | _ R ih =>
      by_cases hR : R < R₁
      · refine Pcl_mono (hPQ R) ?_
        have h2 : -B ≤ -B / Real.sqrt R := by
          rcases Nat.eq_zero_or_pos R with rfl | hR
          · simp [hB0.le]
          · have : 1 ≤ Real.sqrt R := Real.one_le_sqrt.2 (by exact_mod_cast hR)
            rw [neg_div, neg_le_neg_iff]
            exact div_le_self hB0.le this
        have h3 : Q₀ R ≤ ∑ r ∈ Finset.range R₁, Q₀ r :=
          Finset.single_le_sum (fun r _ => hQ₀ r) (Finset.mem_range.2 hR)
        have h4 : 1 + ∑ r ∈ Finset.range R₁, Q₀ r ≤ M * Real.exp (-B / Real.sqrt R) := by
          calc 1 + ∑ r ∈ Finset.range R₁, Q₀ r = M * Real.exp (-B) := by
                rw [hM, mul_assoc, ← Real.exp_add]; simp
            _ ≤ _ := mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 h2) hM0.le
        linarith
      · obtain ⟨h4, hε, hθ⟩ := hq R (not_lt.1 hR)
        set K := R / (q + 1) with hK
        have hKR : (q + 1) * K ≤ R := Nat.mul_div_le R (q + 1)
        have hRK : R < (q + 1) * (K + 1) := by
          have := Nat.lt_div_mul_add (a := R) (b := q + 1) (by omega)
          rw [← hK] at this
          linarith [this]
        have hKle : K ≤ R := le_trans (Nat.le_mul_of_pos_left K (by omega)) hKR
        have hlt : R - K < R := by omega
        have hstep := Pcl_step hA hX hX2 h0 hα1 h4 hε (by linarith [hφ1 (R - K)]) (ih (R - K) hlt)
        rw [Nat.sub_add_cancel hKle] at hstep
        refine Pcl_mono hstep ?_
        have hR0 : (0:ℝ) < R := by exact_mod_cast (by omega : 0 < R)
        have hsR : 0 < Real.sqrt R := Real.sqrt_pos.2 hR0
        have hsr0 : 0 ≤ Real.sqrt ((R - K : ℕ) : ℝ) := Real.sqrt_nonneg _
        -- comparison of the square roots
        have hrat : ((R - K : ℕ) : ℝ) ≤ R * (1 - 1 / (2 * (q + 1))) := by
          rw [Nat.cast_sub hKle]
          have h5 : (R:ℝ) ≤ (q + 1) * (2 * K) := by
            have : R ≤ (q + 1) * (2 * K) := hRK.le.trans (Nat.mul_le_mul_left _ (by omega))
            exact_mod_cast this
          have h6 : (R:ℝ) * (1 / (2 * (q + 1))) ≤ K := by
            rw [mul_one_div, div_le_iff₀ (by positivity)]; linarith
          linarith
        have h2K : 2 * K ≤ (q + 1) * K := Nat.mul_le_mul_right K (by omega)
        have hrp : (0:ℝ) < ((R - K : ℕ) : ℝ) := by exact_mod_cast (by omega : 0 < R - K)
        have hsr : 0 < Real.sqrt ((R - K : ℕ) : ℝ) := Real.sqrt_pos.2 hrp
        set x : ℝ := 1 / (2 * (q + 1)) with hx
        have hx0 : 0 < x := by positivity
        have hx1 : x ≤ 1 := by
          rw [hx, div_le_one (by positivity)]
          have : (0:ℝ) ≤ q := Nat.cast_nonneg q
          linarith
        have hBx : B * x = 4 := by rw [hB, hx]; field_simp; norm_num
        have hsq : Real.sqrt ((R - K : ℕ) : ℝ) ≤ Real.sqrt R * (1 - x / 2) := by
          rw [Real.sqrt_le_left (mul_nonneg hsR.le (by linarith)), mul_pow, Real.sq_sqrt hR0.le]
          refine hrat.trans (mul_le_mul_of_nonneg_left ?_ hR0.le)
          nlinarith [sq_nonneg x]
        have hexp : 1 / Real.sqrt R + -B / Real.sqrt ((R - K : ℕ) : ℝ) ≤ -B / Real.sqrt R := by
          have h6 : (1 + B) / Real.sqrt R ≤ B / Real.sqrt ((R - K : ℕ) : ℝ) := by
            rw [div_le_div_iff₀ hsR hsr]
            calc (1 + B) * Real.sqrt ((R - K : ℕ) : ℝ) ≤ (1 + B) * (Real.sqrt R * (1 - x / 2)) := by gcongr
              _ = (1 + B - x / 2 - (B * x) / 2) * Real.sqrt R := by ring
              _ ≤ B * Real.sqrt R := by
                  refine mul_le_mul_of_nonneg_right ?_ hsR.le
                  rw [hBx]; linarith
          rw [add_div] at h6
          rw [neg_div, neg_div]; linarith
        set θ := thK (Fintype.card ι : ℝ) α (R - K) K with hθd
        have h7 : 1 + θ ≤ Real.exp (1 / Real.sqrt R) := by
          have := Real.add_one_le_exp (1 / Real.sqrt (R:ℝ)); linarith
        have h8 : M * Real.exp (-B / Real.sqrt ((R - K : ℕ) : ℝ)) * (1 + θ) ≤ M * Real.exp (-B / Real.sqrt R) := by
          calc _ ≤ M * Real.exp (-B / Real.sqrt ((R - K : ℕ) : ℝ)) * Real.exp (1 / Real.sqrt R) := by gcongr
            _ = M * Real.exp (1 / Real.sqrt R + -B / Real.sqrt ((R - K : ℕ) : ℝ)) := by
                rw [mul_assoc, ← Real.exp_add, add_comm]
            _ ≤ _ := by gcongr
        linarith
  refine ⟨M, hM0.le, fun r => Pcl_mono (claim r) ?_⟩
  have h5 : Real.exp (-B / Real.sqrt r) ≤ 1 := Real.exp_le_one_iff.2 (by
    rw [neg_div]; exact neg_nonpos.2 (div_nonneg hB0.le (Real.sqrt_nonneg _)))
  nlinarith
end QS
end

/-! ### Part Double -/
section
open Matrix MeasureTheory
open scoped Kronecker
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The sign of a Boolean. -/
def eb (b : Bool) : ℝ := if b then 1 else -1

lemma eb_sq (b : Bool) : eb b * eb b = 1 := by cases b <;> simp [eb]

def Zb : Matrix Bool Bool ℂ := diagonal fun b => (eb b : ℂ)

/-- `M ⊕ (-M)`. -/
noncomputable def dbl (M : Matrix ι ι ℂ) : Matrix (ι × Bool) (ι × Bool) ℂ := M ⊗ₖ Zb

omit [Fintype ι] [DecidableEq ι] in
lemma dbl_isHermitian {M : Matrix ι ι ℂ} (hM : M.IsHermitian) : (dbl M).IsHermitian := by
  refine kronecker_isHermitian hM ?_
  unfold Zb
  rw [Matrix.IsHermitian, Matrix.diagonal_conjTranspose]
  congr 1; funext b; simp

lemma dbl_sq {X : Matrix ι ι ℂ} (hX : X * X = 1) : dbl X * dbl X = 1 := by
  unfold dbl
  rw [← Matrix.mul_kronecker_mul, hX]
  have : Zb * Zb = 1 := by
    unfold Zb
    rw [diagonal_mul_diagonal, ← diagonal_one]
    congr 1; funext b
    rw [← Complex.ofReal_mul, eb_sq, Complex.ofReal_one]
  rw [this, Matrix.one_kronecker_one]

lemma Dd_dbl (κ : ℝ) {M : Matrix ι ι ℂ} (hM : M.IsHermitian) :
    Dd κ (dbl M) = Dd κ (diagonal fun p : ι × Bool => ((eb p.2 * hM.eigenvalues p.1 : ℝ) : ℂ)) := by
  set U : Matrix ι ι ℂ := (hM.eigenvectorUnitary : Matrix ι ι ℂ) with hU
  have hUU : star U * U = 1 := Unitary.coe_star_mul_self hM.eigenvectorUnitary
  have hd : star U * M * U = diagonal fun j => (hM.eigenvalues j : ℂ) := diag_conj hM
  have h2 : star (U ⊗ₖ (1 : Matrix Bool Bool ℂ)) = star U ⊗ₖ (1 : Matrix Bool Bool ℂ) := by
    simp only [star_eq_conjTranspose, conjTranspose_kronecker, conjTranspose_one]
  have hV : star (U ⊗ₖ (1 : Matrix Bool Bool ℂ)) * (U ⊗ₖ (1 : Matrix Bool Bool ℂ)) = 1 := by
    rw [h2, ← Matrix.mul_kronecker_mul, hUU, Matrix.one_mul, Matrix.one_kronecker_one]
  rw [← Dd_conj κ (U ⊗ₖ (1 : Matrix Bool Bool ℂ)) (dbl M) hV, h2]
  unfold dbl
  rw [← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul, hd, Matrix.one_mul, Matrix.mul_one]
  congr 1
  ext ⟨a, b⟩ ⟨a', b'⟩
  unfold Zb
  by_cases h1 : a = a' <;> by_cases h3 : b = b' <;>
    simp [Matrix.kroneckerMap_apply, Matrix.diagonal_apply, h1, h3, mul_comm]

/-- Reindexing that flips all chain spins on the second copy. -/
def dblE (ι : Type*) (r : ℕ) : (ι × Bool) × Spins r ≃ (ι × Spins r) × Bool where
  toFun p := ((p.1.1, fun i => if p.1.2 then p.2 i else !p.2 i), p.1.2)
  invFun p := ((p.1.1, p.2), fun i => if p.2 then p.1.2 i else !p.1.2 i)
  left_inv p := by
    obtain ⟨⟨a, b⟩, σ⟩ := p
    cases b <;> simp
  right_inv p := by
    obtain ⟨⟨a, σ⟩, b⟩ := p
    cases b <;> simp

lemma one_not {r : ℕ} (σ τ : Spins r) : (1 : Matrix (Spins r) (Spins r) ℂ) (fun i => !σ i) (fun i => !τ i) =
    (1 : Matrix (Spins r) (Spins r) ℂ) σ τ := by
  have : (fun i => !σ i) = (fun i => !τ i) ↔ σ = τ := by
    constructor
    · intro h; funext i; have := congrFun h i; simpa using this
    · rintro rfl; rfl
  simp only [Matrix.one_apply, this]

lemma pauliZ_not {r : ℕ} (i : Fin r) (σ τ : Spins r) : pauliZ i (fun i => !σ i) (fun i => !τ i) = -pauliZ i σ τ := by
  have : (fun i => !σ i) = (fun i => !τ i) ↔ σ = τ := by
    constructor
    · intro h; funext i; have := congrFun h i; simpa using this
    · rintro rfl; rfl
  simp only [pauliZ, Matrix.diagonal_apply, this]
  by_cases h : σ = τ
  · subst h
    rw [ite_eq_left rfl, ite_eq_left rfl]
    by_cases h2 : σ i = true
    · simp [h2]
    · simp [h2]
  · simp [h]

lemma pauliX_not {r : ℕ} (i : Fin r) (σ τ : Spins r) : pauliX i (fun i => !σ i) (fun i => !τ i) = pauliX i σ τ := by
  have : ((fun j => !τ j) = Function.update (fun j => !σ j) i (!!σ i)) ↔ τ = Function.update σ i (!σ i) := by
    constructor
    · intro h; funext j
      have := congrFun h j
      by_cases hj : j = i
      · subst hj; simp at this ⊢; exact this
      · simp [Function.update_of_ne hj] at this ⊢; exact this
    · rintro rfl; funext j
      by_cases hj : j = i
      · subst hj; simp
      · simp [Function.update_of_ne hj]
  simp only [pauliX, Matrix.of_apply]
  by_cases h : τ = Function.update σ i (!σ i)
  · rw [ite_eq_left h, ite_eq_left (this.2 h)]
  · rw [ite_eq_right h, ite_eq_right fun h' => h (this.1 h')]

omit [Fintype ι] in
lemma chainH_dbl {r : ℕ} (A X : Matrix ι ι ℂ) (α : ℝ) (ω : Disorder r) :
    chainH (dbl A) (dbl X) α ω = (dbl (chainH A X α ω)).submatrix (dblE ι r) (dblE ι r) := by
  ext ⟨⟨a, b⟩, σ⟩ ⟨⟨a', b'⟩, τ⟩
  have h1 : (1 : Matrix (ι × Bool) (ι × Bool) ℂ) (a, b) (a', b') = (1 : Matrix _ _ ℂ) a a' * (1 : Matrix _ _ ℂ) b b' := by
    by_cases h1 : a = a' <;> by_cases h2 : b = b' <;> simp [Matrix.one_apply, h1, h2]
  have hff : Zb false false = -1 := by simp [Zb, eb]
  have htt : Zb true true = 1 := by simp [Zb, eb]
  have hft : Zb false true = 0 := by simp [Zb]
  have htf : Zb true false = 0 := by simp [Zb]
  have hX : ∀ c c', dbl X (a, c) (a', c') = X a a' * Zb c c' := fun _ _ => rfl
  have hA : ∀ c c', dbl A (a, c) (a', c') = A a a' * Zb c c' := fun _ _ => rfl
  cases b <;> cases b'
  · have e : (dbl (chainH A X α ω)).submatrix (dblE ι r) (dblE ι r) ((a, false), σ) ((a', false), τ) =
        chainH A X α ω (a, fun i => !σ i) (a', fun i => !τ i) * Zb false false := rfl
    rw [e]
    unfold chainH
    rw [blockH_apply, blockH_apply, h1, hX, hA]
    simp only [one_not, pauliZ_not, pauliX_not, hff]
    rw [add_mul, Finset.sum_mul]
    refine congrArg₂ (· + ·) (by ring) (Finset.sum_congr rfl fun s _ => ?_)
    rw [Matrix.one_apply_eq]; ring
  · have e : (dbl (chainH A X α ω)).submatrix (dblE ι r) (dblE ι r) ((a, false), σ) ((a', true), τ) =
        chainH A X α ω (a, fun i => !σ i) (a', τ) * Zb false true := rfl
    rw [e]
    unfold chainH
    rw [blockH_apply, h1, hX, hA, hft]
    simp
  · have e : (dbl (chainH A X α ω)).submatrix (dblE ι r) (dblE ι r) ((a, true), σ) ((a', false), τ) =
        chainH A X α ω (a, σ) (a', fun i => !τ i) * Zb true false := rfl
    rw [e]
    unfold chainH
    rw [blockH_apply, h1, hX, hA, htf]
    simp
  · have e : (dbl (chainH A X α ω)).submatrix (dblE ι r) (dblE ι r) ((a, true), σ) ((a', true), τ) =
        chainH A X α ω (a, σ) (a', τ) * Zb true true := rfl
    rw [e]
    unfold chainH
    rw [blockH_apply, blockH_apply, h1, hX, hA]
    simp only [htt, Matrix.one_apply_eq, mul_one]

/-- The number of near-degenerate pairs among the levels `± E_a`. -/
noncomputable def nearPairs (E : ι → ℝ) (d : ℝ) : ℕ :=
  ((Finset.univ : Finset (ι × Bool)).offDiag.filter
    fun J => |eb J.1.2 * E J.1.1 - eb J.2.2 * E J.2.1| ≤ d).card

lemma nearPairs_le (E : ι → ℝ) (i j : ℕ) : (nearPairs E ((1 / 2) ^ (i + j)) : ENNReal) * ENNReal.ofReal (j / 2) ≤
    Dd ((1 / 2) ^ i) (diagonal fun p : ι × Bool => ((eb p.2 * E p.1 : ℝ) : ℂ)) := by
  rw [Dd_diagonal (by positivity) fun p : ι × Bool => eb p.2 * E p.1]
  calc _ = ∑ _J ∈ (Finset.univ : Finset (ι × Bool)).offDiag.filter
        fun J => |eb J.1.2 * E J.1.1 - eb J.2.2 * E J.2.1| ≤ (1 / 2) ^ (i + j), ENNReal.ofReal (j / 2) := by
        rw [Finset.sum_const, nsmul_eq_mul]; rfl
    _ ≤ ∑ J ∈ (Finset.univ : Finset (ι × Bool)).offDiag.filter
        fun J => |eb J.1.2 * E J.1.1 - eb J.2.2 * E J.2.1| ≤ (1 / 2) ^ (i + j),
        elog (|eb J.1.2 * E J.1.1 - eb J.2.2 * E J.2.1| / dk ((1 / 2) ^ i) (eb J.1.2 * E J.1.1 - eb J.2.2 * E J.2.1)) := by
        refine Finset.sum_le_sum fun J hJ => ?_
        have h := (Finset.mem_filter.1 hJ).2
        generalize eb J.1.2 * E J.1.1 - eb J.2.2 * E J.2.1 = x at h ⊢
        have hp : (0:ℝ) < (1 / 2) ^ i := by positivity
        have hx : |x| / dk ((1 / 2) ^ i) x ≤ (1 / 2) ^ j := by
          rw [div_le_iff₀ (dk_pos hp x)]
          refine h.trans ?_
          rw [pow_add, mul_comm]
          gcongr
          exact Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg x])
        refine le_trans ?_ (elog_anti (div_nonneg (abs_nonneg _) (dk_pos hp x).le) hx)
        unfold elog
        rw [ite_eq_right (by positivity)]
        refine ENNReal.ofReal_le_ofReal ?_
        rw [Real.log_pow, one_div, Real.log_inv]
        have := half_le_log_two
        have hj : (0:ℝ) ≤ j := Nat.cast_nonneg j
        nlinarith
    _ ≤ _ := Finset.sum_le_sum_of_subset (Finset.filter_subset _ _)
end QS
end

/-! ### Part PairE -/
section
open MeasureTheory
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K₁ j : ℕ}

lemma card_dif_append (ρ ρ' : Spins K₁) (σ : Spins (j + 1)) :
    (dif (Fin.append ρ σ : Spins (K₁ + (j + 1))) (Fin.append ρ' σ)).card = (dif ρ ρ').card := by
  unfold dif
  rw [Finset.card_filter, Finset.card_filter, Fin.sum_univ_add]
  simp only [Fin.append_left, Fin.append_right, ne_eq, not_true_eq_false, if_false, Finset.sum_const_zero, add_zero]

lemma card_agr {K : ℕ} (σ τ : Spins K) : (dif σ τ).card + (agr σ τ).card = K := by
  unfold dif agr
  have := Finset.card_filter_add_card_filter_not (s := (Finset.univ : Finset (Fin K))) (fun s => σ s = τ s)
  rw [Finset.card_univ, Fintype.card_fin] at this
  simp only [ne_eq]
  omega

/-- A level of the doubled system. -/
noncomputable def lev (E : ι → ℝ) (t : ℝ) (σ : Spins (j + 1)) (p : (ι × Bool) × Spins K₁) (H : Fin (K₁ + (j + 1)) → ℝ) : ℝ :=
  eb p.1.2 * E p.1.1 + t + spinSum (Fin.append p.2 σ : Spins (K₁ + (j + 1))) H

omit [Fintype ι] [DecidableEq ι] in
lemma measurable_lev (E : ι → ℝ) (t : ℝ) (σ : Spins (j + 1)) (p : (ι × Bool) × Spins K₁) : Measurable (lev E t σ p) :=
  measurable_const.add (measurable_spinSum _)

omit [Fintype ι] in
lemma pair_meas (E : ι → ℝ) (t : ℝ) (σ : Spins (j + 1)) {p q : (ι × Bool) × Spins K₁} {d : ℝ} (hd0 : 0 < d)
    (hd1 : d ≤ 1) :
    piU (K₁ + (j + 1)) {H | |lev E t σ p H| ≤ d ∧ |lev E t σ q H| ≤ d} ≤
      (if p.2 = q.2 ∧ |eb p.1.2 * E p.1.1 - eb q.1.2 * E q.1.1| ≤ 2 * d then
        ENNReal.ofReal (Ca * d / Real.sqrt (K₁ + (j + 1) : ℕ)) else 0) +
      ENNReal.ofReal ((Ca * d) ^ 2 * gp K₁ (dif p.2 q.2).card) := by
  have hCa := Ca_pos
  by_cases h : p.2 = q.2
  · by_cases h2 : |eb p.1.2 * E p.1.1 - eb q.1.2 * E q.1.1| ≤ 2 * d
    · rw [ite_eq_left ⟨h, h2⟩]
      refine le_trans ?_ le_self_add
      refine (measure_mono fun H hH => ?_).trans (single_anti (by omega) (Fin.append p.2 σ) (eb p.1.2 * E p.1.1 + t) hd0 hd1)
      exact hH.1
    · have h3 : {H | |lev E t σ p H| ≤ d ∧ |lev E t σ q H| ≤ d} = ∅ := by
        ext H
        simp only [Set.mem_ofPred_eq, Set.mem_empty_iff_false, iff_false]
        rintro ⟨h4, h5⟩
        refine h2 ?_
        have h6 : eb p.1.2 * E p.1.1 - eb q.1.2 * E q.1.1 = lev E t σ p H - lev E t σ q H := by
          unfold lev; rw [h]; ring
        rw [h6]
        exact (abs_sub _ _).trans (by linarith)
      rw [h3, measure_empty]; exact bot_le
  · have hD : (dif p.2 q.2).Nonempty := by
      by_contra h1
      rw [Finset.not_nonempty_iff_eq_empty] at h1
      refine h (funext fun s => ?_)
      by_contra h2
      have : s ∈ dif p.2 q.2 := Finset.mem_filter.2 ⟨Finset.mem_univ _, h2⟩
      rw [h1] at this; exact absurd this (Finset.notMem_empty _)
    have hM0 : (dif p.2 q.2).card ≠ 0 := (Finset.card_pos.2 hD).ne'
    have hc := card_dif_append (j := j) p.2 q.2 σ
    have hs := card_agr (Fin.append p.2 σ : Spins (K₁ + (j + 1))) (Fin.append q.2 σ)
    have hs' := card_agr p.2 q.2
    rw [hc] at hs
    set M := (dif p.2 q.2).card with hM
    set A := (agr (Fin.append p.2 σ : Spins (K₁ + (j + 1))) (Fin.append q.2 σ)).card with hA
    have hA1 : K₁ - M + 1 ≤ A := by omega
    have hMK : M ≤ K₁ := by omega
    refine le_trans ?_ le_add_self
    refine (pair_anti (Fin.append p.2 σ : Spins (K₁ + (j + 1))) (Fin.append q.2 σ)
      (Finset.card_pos.1 (by rw [hc]; omega)) (Finset.card_pos.1 (by rw [← hA]; omega))
      (eb p.1.2 * E p.1.1 + t) (eb q.1.2 * E q.1.1 + t) hd0 hd1).trans ?_
    rw [← ENNReal.ofReal_mul (by positivity), hc]
    refine ENNReal.ofReal_le_ofReal ?_
    unfold gp
    rw [ite_eq_right hM0]
    have hMR : (0:ℝ) < M := by exact_mod_cast Nat.pos_of_ne_zero hM0
    have hAR : (K₁:ℝ) - M + 1 ≤ A := by
      have : ((K₁ - M + 1 : ℕ) : ℝ) ≤ A := by exact_mod_cast hA1
      rw [Nat.cast_add, Nat.cast_sub hMK] at this
      simpa using this
    have hKM : (0:ℝ) < (K₁:ℝ) - M + 1 := by
      have : (M:ℝ) ≤ K₁ := by exact_mod_cast hMK
      linarith
    have h1 : Ca * d / Real.sqrt M * (Ca * d / Real.sqrt A) = (Ca * d) ^ 2 * (1 / Real.sqrt (M * A)) := by
      rw [Real.sqrt_mul hMR.le]; field_simp
    rw [h1]
    have h2 : Real.sqrt (M * ((K₁:ℝ) - M + 1)) ≤ Real.sqrt (M * A) := Real.sqrt_le_sqrt (by gcongr)
    have h3 : 0 < Real.sqrt (M * ((K₁:ℝ) - M + 1)) := Real.sqrt_pos.2 (by positivity)
    exact mul_le_mul_of_nonneg_left (one_div_le_one_div_of_le h3 h2) (by positivity)

/-- Expected number of pairs of doubled levels in a window. -/
theorem pair_total (E : ι → ℝ) (t : ℝ) (σ : Spins (j + 1)) {d : ℝ} (hd0 : 0 < d) (hd1 : d ≤ 1) :
    ∑ p : (ι × Bool) × Spins K₁, ∑ q : (ι × Bool) × Spins K₁, (if p = q then 0 else
        piU (K₁ + (j + 1)) {H | |lev E t σ p H| ≤ d ∧ |lev E t σ q H| ≤ d}) ≤
      2 ^ K₁ * (nearPairs E (2 * d) * ENNReal.ofReal (Ca * d / Real.sqrt (K₁ + (j + 1) : ℕ))) +
      ((2 * Fintype.card ι) ^ 2 * 2 ^ K₁ : ℕ) * ENNReal.ofReal ((Ca * d) ^ 2 * (3 * 2 ^ K₁ / (K₁ + 1))) := by
  set c₁ := ENNReal.ofReal (Ca * d / Real.sqrt (K₁ + (j + 1) : ℕ)) with hc₁
  set v : ι × Bool → ℝ := fun p => eb p.2 * E p.1 with hv
  have h1 : ∀ p q : (ι × Bool) × Spins K₁, (if p = q then 0 else
        piU (K₁ + (j + 1)) {H | |lev E t σ p H| ≤ d ∧ |lev E t σ q H| ≤ d}) ≤
      (if p.2 = q.2 then (if p.1 ≠ q.1 ∧ |v p.1 - v q.1| ≤ 2 * d then c₁ else 0) else 0) +
      ENNReal.ofReal ((Ca * d) ^ 2 * gp K₁ (dif p.2 q.2).card) := fun p q => by
    by_cases h : p = q
    · rw [ite_eq_left h]; exact bot_le
    · rw [ite_eq_right h]
      refine (pair_meas E t σ hd0 hd1).trans (add_le_add ?_ le_rfl)
      by_cases h2 : p.2 = q.2
      · have h3 : p.1 ≠ q.1 := fun h4 => h (Prod.ext h4 h2)
        simp only [h2, true_and, if_true, h3, ne_eq, not_false_eq_true]
        exact le_rfl
      · simp [h2]
  refine (Finset.sum_le_sum fun p _ => Finset.sum_le_sum fun q _ => h1 p q).trans ?_
  simp only [Finset.sum_add_distrib]
  refine add_le_add ?_ ?_
  · have h2 : ∑ p : (ι × Bool) × Spins K₁, ∑ q : (ι × Bool) × Spins K₁,
        (if p.2 = q.2 then (if p.1 ≠ q.1 ∧ |v p.1 - v q.1| ≤ 2 * d then c₁ else 0) else 0) =
        ∑ p₁ : ι × Bool, ∑ _ρ : Spins K₁, ∑ q₁ : ι × Bool, (if p₁ ≠ q₁ ∧ |v p₁ - v q₁| ≤ 2 * d then c₁ else 0) := by
      rw [Fintype.sum_prod_type]
      refine Finset.sum_congr rfl fun p₁ _ => Finset.sum_congr rfl fun ρ _ => ?_
      rw [Fintype.sum_prod_type]
      refine Finset.sum_congr rfl fun q₁ _ => ?_
      simp
    rw [h2]
    have h3 : ∑ p₁ : ι × Bool, ∑ q₁ : ι × Bool, (if p₁ ≠ q₁ ∧ |v p₁ - v q₁| ≤ 2 * d then c₁ else 0) =
        nearPairs E (2 * d) * c₁ := by
      rw [← Finset.sum_product', ← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul]
      congr 2
      unfold nearPairs
      congr 1
      ext J
      simp [Finset.mem_offDiag, hv]
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fun, Fintype.card_bool, Fintype.card_fin, nsmul_eq_mul]
    rw [← Finset.mul_sum, h3]
    push_cast; exact le_rfl
  · have h4 : ∀ (p : (ι × Bool) × Spins K₁) (q₁ : ι × Bool), ∑ ρ' : Spins K₁,
        ENNReal.ofReal ((Ca * d) ^ 2 * gp K₁ (dif p.2 ρ').card) ≤ ENNReal.ofReal ((Ca * d) ^ 2 * (3 * 2 ^ K₁ / (K₁ + 1))) :=
      fun p q₁ => by
        rw [← ENNReal.ofReal_sum_of_nonneg fun ρ' _ => mul_nonneg (by positivity) (gp_nonneg _ _), ← Finset.mul_sum]
        exact ENNReal.ofReal_le_ofReal (mul_le_mul_of_nonneg_left (sum_gp_dif p.2) (by positivity))
    calc ∑ p : (ι × Bool) × Spins K₁, ∑ q : (ι × Bool) × Spins K₁, ENNReal.ofReal ((Ca * d) ^ 2 * gp K₁ (dif p.2 q.2).card)
        ≤ ∑ _p : (ι × Bool) × Spins K₁, ∑ _q₁ : ι × Bool, ENNReal.ofReal ((Ca * d) ^ 2 * (3 * 2 ^ K₁ / (K₁ + 1))) := by
          refine Finset.sum_le_sum fun p _ => ?_
          rw [Fintype.sum_prod_type]
          exact Finset.sum_le_sum fun q₁ _ => h4 p q₁
      _ = _ := by
          simp only [Finset.sum_const, Finset.card_univ, Fintype.card_prod, Fintype.card_fun, Fintype.card_bool,
            Fintype.card_fin, nsmul_eq_mul]
          rw [← mul_assoc]; congr 1; push_cast; ring
end QS
end

/-! ### Part Bonf -/
section
namespace QS
variable {A : Type*} [DecidableEq A]

/-- Elementary symmetric sums. -/
noncomputable def esy (S : Finset A) (x : A → ℝ) (k : ℕ) : ℝ := ∑ T ∈ S.powersetCard k, ∏ i ∈ T, x i

omit [DecidableEq A] in
lemma esy_zero (S : Finset A) (x : A → ℝ) : esy S x 0 = 1 := by simp [esy]

lemma esy_insert {S : Finset A} {a : A} (h : a ∉ S) (x : A → ℝ) (k : ℕ) :
    esy (insert a S) x (k + 1) = esy S x (k + 1) + x a * esy S x k := by
  unfold esy
  rw [Finset.powersetCard_succ_insert h, Finset.sum_union, Finset.sum_image, Finset.mul_sum]
  · congr 1
    refine Finset.sum_congr rfl fun T hT => ?_
    have : a ∉ T := fun h' => h ((Finset.mem_powersetCard.1 hT).1 h')
    rw [Finset.prod_insert this]
  · intro T hT T' hT' he
    have h1 : a ∉ T := fun h' => h ((Finset.mem_powersetCard.1 hT).1 h')
    have h2 : a ∉ T' := fun h' => h ((Finset.mem_powersetCard.1 hT').1 h')
    have h3 := congrArg (fun U : Finset A => U.erase a) he
    simpa [Finset.erase_insert h1, Finset.erase_insert h2] using h3
  · rw [Finset.disjoint_left]
    intro T hT hT'
    obtain ⟨T', _, rfl⟩ := Finset.mem_image.1 hT'
    exact h ((Finset.mem_powersetCard.1 hT).1 (Finset.mem_insert_self _ _))

/-- Bonferroni inequalities for a product. -/
theorem bonferroni (S : Finset A) (x : A → ℝ) (hx : ∀ i, 0 ≤ x i ∧ x i ≤ 1) : ∀ p : ℕ,
    0 ≤ (-1 : ℝ) ^ p * (∏ i ∈ S, (1 - x i) - ∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * esy S x k) ∧
      (-1 : ℝ) ^ p * (∏ i ∈ S, (1 - x i) - ∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * esy S x k) ≤ esy S x p := by
  induction S using Finset.induction_on with
  | empty =>
    intro p
    cases p with
    | zero => simp [esy]
    | succ p =>
      have h0 : ∀ k, esy (∅ : Finset A) x (k + 1) = 0 := fun k => by
        unfold esy; rw [Finset.powersetCard_eq_empty.2 (by simp)]; rfl
      rw [Finset.sum_range_succ', h0]
      simp [h0, esy_zero]
  | insert a S ha ih =>
    intro p
    cases p with
    | zero =>
      simp only [pow_zero, Finset.range_zero, Finset.sum_empty, sub_zero, one_mul, esy_zero]
      exact ⟨Finset.prod_nonneg fun i _ => by linarith [(hx i).2],
        Finset.prod_le_one₀ (fun i _ => by linarith [(hx i).2]) fun i _ => by linarith [(hx i).1]⟩
    | succ p =>
      have h1 := ih (p + 1)
      have h2 := ih p
      set P := ∏ i ∈ S, (1 - x i) with hP
      have e : (-1 : ℝ) ^ (p + 1) * (∏ i ∈ insert a S, (1 - x i) -
          ∑ k ∈ Finset.range (p + 1), (-1 : ℝ) ^ k * esy (insert a S) x k) =
          (-1 : ℝ) ^ (p + 1) * (P - ∑ k ∈ Finset.range (p + 1), (-1 : ℝ) ^ k * esy S x k) +
          x a * ((-1 : ℝ) ^ p * (P - ∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * esy S x k)) := by
        rw [Finset.prod_insert ha, Finset.sum_range_succ' _ p, Finset.sum_range_succ' _ p]
        simp only [esy_insert ha, esy_zero]
        have e1 : ∑ k ∈ Finset.range p, (-1 : ℝ) ^ (k + 1) * (esy S x (k + 1) + x a * esy S x k) =
            ∑ k ∈ Finset.range p, (-1 : ℝ) ^ (k + 1) * esy S x (k + 1) -
              x a * ∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * esy S x k := by
          rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
          refine Finset.sum_congr rfl fun k _ => ?_
          ring
        rw [e1, ← hP]; ring
      rw [e, esy_insert ha]
      have h3 := mul_nonneg (hx a).1 h2.1
      have h4 := mul_le_mul_of_nonneg_left h2.2 (hx a).1
      exact ⟨by linarith [h1.1], by linarith [h1.2]⟩

lemma esy_nonneg (S : Finset A) (x : A → ℝ) (hx : ∀ i, 0 ≤ x i) (k : ℕ) : 0 ≤ esy S x k :=
  Finset.sum_nonneg fun _ _ => Finset.prod_nonneg fun i _ => hx i

lemma bonferroni_abs (S : Finset A) (x : A → ℝ) (hx : ∀ i, 0 ≤ x i ∧ x i ≤ 1) (p : ℕ) :
    |∏ i ∈ S, (1 - x i) - ∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * esy S x k| ≤ esy S x p := by
  have h := bonferroni S x hx p
  rcases neg_one_pow_eq_or ℝ p with h1 | h1
  · rw [h1, one_mul] at h
    rw [abs_of_nonneg h.1]; exact h.2
  · rw [h1] at h
    rw [abs_of_nonpos (by linarith [h.1])]; linarith [h.2]
end QS
end

/-! ### Part AP3 -/
section
open MeasureTheory
namespace QS
open QuantumSun
variable {j : ℕ} {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsProbabilityMeasure P] {B : Ω → ℝ → ENNReal}

/-- Occupation variables as real numbers. -/
noncomputable def xR (B : Ω → ℝ → ENNReal) (q : Ω × (Fin (j + 1) → ℝ)) (σ : Spins (j + 1)) : ℝ :=
  (B q.1 (spinSum σ q.2)).toReal

omit [MeasurableSpace Ω] in
lemma xR_mem (hB1 : ∀ ω x, B ω x ≤ 1) (q : Ω × (Fin (j + 1) → ℝ)) (σ : Spins (j + 1)) : 0 ≤ xR B q σ ∧ xR B q σ ≤ 1 :=
  ⟨ENNReal.toReal_nonneg, by
    have := ENNReal.toReal_mono ENNReal.one_ne_top (hB1 q.1 (spinSum σ q.2))
    simpa [xR] using this⟩

lemma measurable_Bs (hB : Measurable (Function.uncurry B)) (σ : Spins (j + 1)) :
    Measurable fun q : Ω × (Fin (j + 1) → ℝ) => B q.1 (spinSum σ q.2) :=
  hB.comp (measurable_fst.prodMk ((measurable_spinSum σ).comp measurable_snd))

lemma measurable_xR (hB : Measurable (Function.uncurry B)) (σ : Spins (j + 1)) :
    Measurable fun q : Ω × (Fin (j + 1) → ℝ) => xR B q σ := (measurable_Bs hB σ).ennreal_toReal

lemma aT_le_one (hB1 : ∀ ω x, B ω x ≤ 1) (T : Finset (Spins (j + 1))) : aT P B T ≤ 1 := by
  calc aT P B T ≤ ∫⁻ _, ∫⁻ _ : Fin (j + 1) → ℝ, 1 ∂piU (j + 1) ∂P :=
        lintegral_mono fun ω => lintegral_mono fun h => Finset.prod_le_one' fun σ _ => hB1 _ _
    _ = 1 := by simp

lemma integral_prod_xR (hB : Measurable (Function.uncurry B)) (hB1 : ∀ ω x, B ω x ≤ 1) (T : Finset (Spins (j + 1))) :
    ∫ q, ∏ σ ∈ T, xR B q σ ∂(P.prod (piU (j + 1))) = (aT P B T).toReal := by
  have hm : Measurable fun q : Ω × (Fin (j + 1) → ℝ) => ∏ σ ∈ T, B q.1 (spinSum σ q.2) :=
    Finset.measurable_fun_prod T fun σ _ => measurable_Bs hB σ
  have h1 : ∀ q, ∏ σ ∈ T, xR B q σ = (∏ σ ∈ T, B q.1 (spinSum σ q.2)).toReal := fun q => by
    rw [ENNReal.toReal_prod]; rfl
  simp only [h1]
  rw [integral_toReal hm.aemeasurable (Filter.Eventually.of_forall fun q =>
    lt_of_le_of_lt (Finset.prod_le_one' fun σ _ => hB1 _ _) ENNReal.one_lt_top), lintegral_prod _ hm.aemeasurable]
  rfl

lemma integrable_prod_xR (hB : Measurable (Function.uncurry B)) (hB1 : ∀ ω x, B ω x ≤ 1) (T : Finset (Spins (j + 1))) :
    Integrable (fun q => ∏ σ ∈ T, xR B q σ) (P.prod (piU (j + 1))) := by
  refine (integrable_const (1:ℝ)).mono' (Finset.measurable_fun_prod T fun σ _ => measurable_xR hB σ).aestronglyMeasurable
    (Filter.Eventually.of_forall fun q => ?_)
  rw [Real.norm_of_nonneg (Finset.prod_nonneg fun σ _ => (xR_mem hB1 q σ).1)]
  exact Finset.prod_le_one₀ (fun σ _ => (xR_mem hB1 q σ).1) fun σ _ => (xR_mem hB1 q σ).2

lemma integrable_esy (hB : Measurable (Function.uncurry B)) (hB1 : ∀ ω x, B ω x ≤ 1) (k : ℕ) :
    Integrable (fun q => esy (Sp j) (xR B q) k) (P.prod (piU (j + 1))) :=
  integrable_finset_sum _ fun T _ => integrable_prod_xR hB hB1 T

lemma integral_esy (hB : Measurable (Function.uncurry B)) (hB1 : ∀ ω x, B ω x ≤ 1) (k : ℕ) :
    ∫ q, esy (Sp j) (xR B q) k ∂(P.prod (piU (j + 1))) = (SU P B j k).toReal := by
  unfold esy SU
  rw [integral_finset_sum _ fun T _ => integrable_prod_xR hB hB1 T,
    ENNReal.toReal_sum fun T _ => ne_top_of_le_ne_top ENNReal.one_ne_top (aT_le_one hB1 T)]
  exact Finset.sum_congr rfl fun T _ => integral_prod_xR hB hB1 T

/-- Bonferroni, integrated. -/
theorem bonf_int (hB : Measurable (Function.uncurry B)) (hB1 : ∀ ω x, B ω x ≤ 1) (p : ℕ) :
    |∫ q, ∏ σ ∈ Sp j, (1 - xR B q σ) ∂(P.prod (piU (j + 1))) -
      ∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * (SU P B j k).toReal| ≤ (SU P B j p).toReal := by
  have i1 : Integrable (fun q => ∏ σ ∈ Sp j, (1 - xR B q σ)) (P.prod (piU (j + 1))) := by
    refine (integrable_const (1:ℝ)).mono' (Finset.measurable_fun_prod _ fun σ _ =>
      measurable_const.sub (measurable_xR hB σ)).aestronglyMeasurable (Filter.Eventually.of_forall fun q => ?_)
    have h0 : ∀ σ ∈ Sp j, 0 ≤ 1 - xR B q σ := fun σ _ => by linarith [(xR_mem hB1 q σ).2]
    rw [Real.norm_of_nonneg (Finset.prod_nonneg h0)]
    exact Finset.prod_le_one₀ h0 fun σ _ => by linarith [(xR_mem hB1 q σ).1]
  have i2 : ∀ k ∈ Finset.range p, Integrable (fun q => (-1 : ℝ) ^ k * esy (Sp j) (xR B q) k) (P.prod (piU (j + 1))) :=
    fun k _ => (integrable_esy hB hB1 k).const_mul _
  have h1 : ∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * (SU P B j k).toReal =
      ∫ q, ∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * esy (Sp j) (xR B q) k ∂(P.prod (piU (j + 1))) := by
    rw [integral_finset_sum _ i2]
    exact Finset.sum_congr rfl fun k _ => by rw [integral_const_mul, integral_esy hB hB1]
  rw [h1, ← integral_sub i1 (integrable_finset_sum _ i2), ← integral_esy hB hB1]
  refine (abs_integral_le_integral_abs).trans (integral_mono (i1.sub (integrable_finset_sum _ i2)).abs
    (integrable_esy hB hB1 p) fun q => ?_)
  exact bonferroni_abs (Sp j) (xR B q) (fun σ => xR_mem hB1 q σ) p

/-- The two bounds on the sums of correlations, for real numbers. -/
theorem SU_real (hB : Measurable (Function.uncurry B)) (hB1 : ∀ ω x, B ω x ≤ 1) (γ : Measure ℝ) [IsProbabilityMeasure γ]
    {D : ℝ} (hD : ∀ T : Finset (Spins (j + 1)), Ind T → ∀ (γ : Measure ℝ) [IsProbabilityMeasure γ]
    (B : ℝ → ENNReal), Measurable B → (∀ x, B x ≤ 1) →
      (∫⁻ h, ∏ σ ∈ T, B (spinSum σ h) ∂piU (j + 1) ≤
        ∫⁻ h, ∏ σ ∈ T, sm γ B (spinSum σ h) ∂piU (j + 1) + ENNReal.ofReal D * ∫⁻ x, ENNReal.ofReal |x| ∂γ) ∧
      (∫⁻ h, ∏ σ ∈ T, sm γ B (spinSum σ h) ∂piU (j + 1) ≤
        ∫⁻ h, ∏ σ ∈ T, B (spinSum σ h) ∂piU (j + 1) + ENNReal.ofReal D * ∫⁻ x, ENNReal.ofReal |x| ∂γ))
    {μ e ε₃ : ℝ} (hμ0 : 0 ≤ μ) (hμ1 : μ ≤ 1) (he : 0 ≤ e) (h3 : 0 ≤ ε₃)
    (hX : ENNReal.ofReal D * mom γ ≤ ENNReal.ofReal e)
    (hU : ∀ σ : Spins (j + 1), ∫⁻ ω, ∫⁻ h, (sm γ (B ω) (spinSum σ h) - ENNReal.ofReal μ) ∂piU (j + 1) ∂P ≤ ENNReal.ofReal e)
    (hL : ∀ σ : Spins (j + 1), ∫⁻ ω, ∫⁻ h, (ENNReal.ofReal μ - sm γ (B ω) (spinSum σ h)) ∂piU (j + 1) ∂P ≤ ENNReal.ofReal ε₃)
    (k : ℕ) :
    (SU P B j k).toReal ≤ ((2 ^ j).choose k : ℕ) * (μ ^ k + k * e + e) +
      ∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (μ ^ r + r * e + e) ∧
    ((2 ^ j).choose k : ℕ) * μ ^ k ≤ (SU P B j k).toReal + ((2 ^ k * (2 ^ k - 1) ^ (j + 1) : ℕ) : ℝ) * μ ^ k +
      ((2 ^ j).choose k : ℕ) * (μ ^ (k - 1) * (k * ε₃) + e) := by
  have hμ' : ENNReal.ofReal μ ≤ 1 := by rw [← ENNReal.ofReal_one]; exact ENNReal.ofReal_le_ofReal hμ1
  have hfin : SU P B j k ≠ ⊤ := by
    unfold SU
    exact (ENNReal.sum_lt_top.2 fun T _ => lt_of_le_of_lt (aT_le_one hB1 T) ENNReal.one_lt_top).ne
  have conv : ∀ r : ℕ, ENNReal.ofReal μ ^ r + r * ENNReal.ofReal e + ENNReal.ofReal e = ENNReal.ofReal (μ ^ r + r * e + e) :=
    fun r => by
      rw [ENNReal.ofReal_add (by positivity) he, ENNReal.ofReal_add (by positivity) (by positivity),
        ENNReal.ofReal_pow hμ0, ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_natCast]
  constructor
  · have h1 := SU_upper (j := j) (P := P) (μ := ENNReal.ofReal μ) (ε := ENNReal.ofReal e) (X := ENNReal.ofReal e) hB1 k
      fun T hT => (aT_upper hB hB1 γ hμ' (fun B hB hB1 => (hD T hT γ B hB hB1).1) hU).trans (add_le_add le_rfl hX)
    simp only [conv] at h1
    have h2 : ((2 ^ j).choose k : ENNReal) * ENNReal.ofReal (μ ^ k + k * e + e) +
        ∑ r ∈ Finset.range (k + 1), (ngw j r : ENNReal) * ENNReal.ofReal (μ ^ r + r * e + e) =
        ENNReal.ofReal (((2 ^ j).choose k : ℕ) * (μ ^ k + k * e + e) +
          ∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (μ ^ r + r * e + e)) := by
      have t1 : ENNReal.ofReal (((2 ^ j).choose k : ℕ) * (μ ^ k + k * e + e)) =
          ((2 ^ j).choose k : ENNReal) * ENNReal.ofReal (μ ^ k + k * e + e) := by
        rw [ENNReal.ofReal_mul (Nat.cast_nonneg _), ENNReal.ofReal_natCast]
      have t2 : ENNReal.ofReal (∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (μ ^ r + r * e + e)) =
          ∑ r ∈ Finset.range (k + 1), (ngw j r : ENNReal) * ENNReal.ofReal (μ ^ r + r * e + e) := by
        rw [ENNReal.ofReal_sum_of_nonneg fun r _ => by positivity]
        exact Finset.sum_congr rfl fun r _ => by rw [ENNReal.ofReal_mul (Nat.cast_nonneg _), ENNReal.ofReal_natCast]
      rw [← t1, ← t2, ← ENNReal.ofReal_add (by positivity) (by positivity)]
    rw [h2] at h1
    exact ENNReal.toReal_le_of_le_ofReal (by positivity) h1
  · have h1 := SU_lower (j := j) (P := P) (B := B) (μ := ENNReal.ofReal μ)
      (X := ENNReal.ofReal (μ ^ (k - 1) * (k * ε₃) + e)) k fun T hT hTk => by
        have h2 := aT_lower hB hB1 γ (fun B hB hB1 => (hD T hT γ B hB hB1).2) hL
        rw [hTk] at h2
        refine h2.trans (add_le_add le_rfl ?_)
        rw [ENNReal.ofReal_add (by positivity) he, ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_mul (by positivity),
          ENNReal.ofReal_pow hμ0, ENNReal.ofReal_natCast]
        exact add_le_add le_rfl hX
    have h2 : SU P B j k + ((2 ^ k * (2 ^ k - 1) ^ (j + 1) : ℕ) : ENNReal) * ENNReal.ofReal μ ^ k +
        ((2 ^ j).choose k : ℕ) * ENNReal.ofReal (μ ^ (k - 1) * (k * ε₃) + e) =
        ENNReal.ofReal ((SU P B j k).toReal + ((2 ^ k * (2 ^ k - 1) ^ (j + 1) : ℕ) : ℝ) * μ ^ k +
          ((2 ^ j).choose k : ℕ) * (μ ^ (k - 1) * (k * ε₃) + e)) := by
      have t0 : SU P B j k = ENNReal.ofReal (SU P B j k).toReal := (ENNReal.ofReal_toReal hfin).symm
      have t1 : ((2 ^ k * (2 ^ k - 1) ^ (j + 1) : ℕ) : ENNReal) * ENNReal.ofReal μ ^ k =
          ENNReal.ofReal (((2 ^ k * (2 ^ k - 1) ^ (j + 1) : ℕ) : ℝ) * μ ^ k) := by
        rw [ENNReal.ofReal_mul (Nat.cast_nonneg _), ENNReal.ofReal_natCast, ENNReal.ofReal_pow hμ0]
      have t2 : (((2 ^ j).choose k : ℕ) : ENNReal) * ENNReal.ofReal (μ ^ (k - 1) * (k * ε₃) + e) =
          ENNReal.ofReal (((2 ^ j).choose k : ℕ) * (μ ^ (k - 1) * (k * ε₃) + e)) := by
        rw [ENNReal.ofReal_mul (Nat.cast_nonneg _), ENNReal.ofReal_natCast]
      have h0 : 0 ≤ (SU P B j k).toReal := ENNReal.toReal_nonneg
      rw [t1, t2, ENNReal.ofReal_add (by positivity) (by positivity), ENNReal.ofReal_add h0 (by positivity), ← t0]
    have h3' : (((2 ^ j).choose k : ℕ) : ENNReal) * ENNReal.ofReal μ ^ k = ENNReal.ofReal (((2 ^ j).choose k : ℕ) * μ ^ k) := by
      rw [ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_natCast, ENNReal.ofReal_pow hμ0]
    rw [h2, h3'] at h1
    have h4 : 0 ≤ (SU P B j k).toReal := ENNReal.toReal_nonneg
    exact (ENNReal.ofReal_le_ofReal_iff (by positivity)).1 h1
end QS
end

/-! ### Part AP4 -/
section
open Filter Topology
namespace QS

lemma tendsto_two_pow : Tendsto (fun j : ℕ => ((2 ^ j : ℕ) : ℝ)) atTop atTop := by
  have : Tendsto (fun j : ℕ => (2:ℝ) ^ j) atTop atTop := tendsto_pow_atTop_atTop_of_one_lt (by norm_num)
  exact this.congr fun j => by push_cast; rfl

/-- `C(N,k) (L/N)^k → L^k/k!`. -/
lemma tendsto_choose (L : ℝ) (k : ℕ) :
    Tendsto (fun j : ℕ => (((2 ^ j).choose k : ℕ) : ℝ) * (L / 2 ^ j) ^ k) atTop (𝓝 (L ^ k / (k.factorial : ℝ))) := by
  have h1 : Tendsto (fun N : ℕ => ((N.choose k : ℕ) : ℝ) / (N : ℝ) ^ k) atTop (𝓝 (1 / (k.factorial : ℝ))) := by
    have hfac : (0:ℝ) < k.factorial := by exact_mod_cast Nat.factorial_pos k
    have low : Tendsto (fun N : ℕ => (((N : ℝ) + 1 - k) / N) ^ k / (k.factorial : ℝ)) atTop (𝓝 (1 / (k.factorial : ℝ))) := by
      have h2 : Tendsto (fun N : ℕ => ((N : ℝ) + 1 - k) / N) atTop (𝓝 1) := by
        have h3 : Tendsto (fun N : ℕ => 1 + (1 - (k:ℝ)) * (N : ℝ)⁻¹) atTop (𝓝 (1 + (1 - (k:ℝ)) * 0)) :=
          tendsto_const_nhds.add (tendsto_inv_atTop_nhds_zero_nat.const_mul _)
        rw [mul_zero, add_zero] at h3
        refine h3.congr' ?_
        filter_upwards [eventually_gt_atTop 0] with N hN
        have : (N:ℝ) ≠ 0 := by exact_mod_cast hN.ne'
        field_simp; ring
      have h4 := (h2.pow k).div_const (k.factorial : ℝ)
      rwa [one_pow] at h4
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' low tendsto_const_nhds ?_ ?_
    · filter_upwards [eventually_ge_atTop (k + 1)] with N hN
      have hN0 : (0:ℝ) < N := by exact_mod_cast (by omega : 0 < N)
      have h5 := Nat.pow_le_choose (α := ℝ) k N
      have h6 : ((N + 1 - k : ℕ) : ℝ) = (N : ℝ) + 1 - k := by
        rw [Nat.cast_sub (by omega)]; push_cast; ring
      rw [h6] at h5
      rw [div_pow, div_div, mul_comm, ← div_div]
      exact div_le_div_of_nonneg_right h5 (by positivity)
    · filter_upwards [eventually_gt_atTop 0] with N hN
      have hN0 : (0:ℝ) < N := by exact_mod_cast hN
      have h5 := Nat.choose_le_pow_div (α := ℝ) k N
      rw [div_le_iff₀ (by positivity)]
      refine h5.trans (le_of_eq ?_); ring
  have h7 : Tendsto (fun j : ℕ => 2 ^ j) atTop (atTop : Filter ℕ) := tendsto_pow_atTop_atTop_of_one_lt (by norm_num)
  have h8 := (h1.comp h7).mul_const (L ^ k)
  have e : 1 / (k.factorial : ℝ) * L ^ k = L ^ k / (k.factorial : ℝ) := by ring
  rw [e] at h8
  refine h8.congr fun j => ?_
  simp only [Function.comp_apply]
  push_cast
  rw [div_pow]; ring

/-- The weight of the nongeneric sets vanishes. -/
lemma tendsto_nongen (L : ℝ) (r : ℕ) :
    Tendsto (fun j : ℕ => ((2 ^ r * (2 ^ r - 1) ^ (j + 1) : ℕ) : ℝ) * (L / 2 ^ j) ^ r) atTop (𝓝 0) := by
  have h1 : ((2 ^ r - 1 : ℕ) : ℝ) = 2 ^ r - 1 := by
    rw [Nat.cast_sub Nat.one_le_two_pow]; push_cast; ring
  have hp : (0:ℝ) < 2 ^ r := by positivity
  have h2 : Tendsto (fun j : ℕ => (((2:ℝ) ^ r - 1) / 2 ^ r) ^ j) atTop (𝓝 0) := by
    refine tendsto_pow_atTop_nhds_zero_of_lt_one ?_ ?_
    · have : (1:ℝ) ≤ 2 ^ r := one_le_pow₀ (by norm_num)
      exact div_nonneg (by linarith) hp.le
    · rw [div_lt_one hp]; linarith
  have h3 := h2.const_mul ((2:ℝ) ^ r * ((2:ℝ) ^ r - 1) * L ^ r)
  rw [mul_zero] at h3
  refine h3.congr fun j => ?_
  push_cast [h1]
  rw [div_pow, div_pow, pow_succ, ← pow_mul, ← pow_mul, mul_comm r j]
  field_simp

lemma tendsto_ngw (L : ℝ) (k : ℕ) :
    Tendsto (fun j : ℕ => ∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (L / 2 ^ j) ^ r) atTop (𝓝 0) := by
  have h : Tendsto (fun j : ℕ => ∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (L / 2 ^ j) ^ r) atTop
      (𝓝 (∑ r ∈ Finset.range (k + 1), (0:ℝ))) := by
    refine tendsto_finset_sum _ fun r _ => ?_
    have h1 := (tendsto_nongen L r).const_mul ((2 ^ 2 ^ 2 ^ r : ℕ) : ℝ)
    rw [mul_zero] at h1
    refine h1.congr fun j => ?_
    unfold ngw; push_cast; ring
  simpa using h

/-- The error from pairs vanishes. -/
lemma tendsto_pairerr (L C : ℝ) (hL : 0 ≤ L) (hC : 0 ≤ C) (k : ℕ) :
    Tendsto (fun j : ℕ => (((2 ^ j).choose k : ℕ) : ℝ) * ((L / 2 ^ j) ^ (k - 1) * (k * (C / 4 ^ j)))) atTop (𝓝 0) := by
  have h1 : Tendsto (fun j : ℕ => L ^ (k - 1) * k * C * (1 / 2 : ℝ) ^ j) atTop (𝓝 0) := by
    simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num : (0:ℝ) ≤ 1 / 2) (by norm_num)).const_mul
      (L ^ (k - 1) * k * C)
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds h1 (fun j => by positivity) fun j => ?_
  simp only
  rcases Nat.eq_zero_or_pos k with rfl | hk
  · simp
  have h2 : (((2 ^ j).choose k : ℕ) : ℝ) ≤ (2 ^ j) ^ k := by
    have := Nat.choose_le_pow (2 ^ j) k
    exact_mod_cast this
  calc _ ≤ ((2:ℝ) ^ j) ^ k * ((L / 2 ^ j) ^ (k - 1) * (k * (C / 4 ^ j))) := by gcongr
    _ = _ := by
        obtain ⟨l, rfl⟩ : ∃ l, k = l + 1 := ⟨k - 1, by omega⟩
        rw [Nat.add_sub_cancel, div_pow, pow_succ, show (4:ℝ) = 2 * 2 by norm_num, mul_pow, one_div, inv_pow]
        field_simp

/-- Truncation of the exponential series. -/
lemma exists_trunc (L : ℝ) {η : ℝ} (hη : 0 < η) : ∃ p : ℕ,
    |∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * (L ^ k / (k.factorial : ℝ)) - Real.exp (-L)| ≤ η ∧ L ^ p / (p.factorial : ℝ) ≤ η := by
  have h1 : Tendsto (fun p => ∑ k ∈ Finset.range p, (-L) ^ k / (k.factorial : ℝ)) atTop (𝓝 (Real.exp (-L))) := by
    have := (NormedSpace.expSeries_div_hasSum_exp (-L)).tendsto_sum_nat
    rwa [← Real.exp_eq_exp_ℝ] at this
  have h2 : Tendsto (fun p => L ^ p / (p.factorial : ℝ)) atTop (𝓝 0) := FloorSemiring.tendsto_pow_div_factorial_atTop L
  have h3 := (Metric.tendsto_nhds.1 h1 η hη).and (h2.eventually (gt_mem_nhds hη))
  obtain ⟨p, hp1, hp2⟩ := h3.exists
  refine ⟨p, ?_, hp2.le⟩
  rw [Real.dist_eq] at hp1
  have e : ∀ k, (-1 : ℝ) ^ k * (L ^ k / (k.factorial : ℝ)) = (-L) ^ k / (k.factorial : ℝ) := fun k => by
    rw [neg_pow L k]; ring
  simp only [e]
  exact hp1.le
end QS
end

/-! ### Part AP5 -/
section
open MeasureTheory Filter Topology
namespace QS
open QuantumSun

/-- Data of the abstract Poisson theorem: a random function `B` whose smoothing is close to `μ`. -/
structure PData (j : ℕ) (μ e ε₃ : ℝ) {Ω : Type} [MeasurableSpace Ω] (P : Measure Ω) (γ : Measure ℝ) (B : Ω → ℝ → ENNReal) :
    Prop where
  hB : Measurable (Function.uncurry B)
  hB1 : ∀ ω x, B ω x ≤ 1
  hm : mom γ ≤ ENNReal.ofReal e
  hU : ∀ σ : Spins (j + 1), ∫⁻ ω, ∫⁻ h, (sm γ (B ω) (spinSum σ h) - ENNReal.ofReal μ) ∂piU (j + 1) ∂P ≤ ENNReal.ofReal e
  hL : ∀ σ : Spins (j + 1), ∫⁻ ω, ∫⁻ h, (ENNReal.ofReal μ - sm γ (B ω) (spinSum σ h)) ∂piU (j + 1) ∂P ≤ ENNReal.ofReal ε₃

/-- For one order `k`: the sum of correlations is close to `L^k/k!`. -/
lemma SU_close (L C : ℝ) (hL : 0 ≤ L) (hC : 0 ≤ C) (k : ℕ) {η : ℝ} (hη : 0 < η) :
    ∀ᶠ j : ℕ in atTop, ∃ e₀ : ℝ, 0 < e₀ ∧ ∀ e : ℝ, 0 ≤ e → e ≤ e₀ →
      ∀ {Ω : Type} [MeasurableSpace Ω] (P : Measure Ω) [IsProbabilityMeasure P] (γ : Measure ℝ) [IsProbabilityMeasure γ]
        (B : Ω → ℝ → ENNReal), PData j (L / 2 ^ j) e (C / 4 ^ j) P γ B →
        |(SU P B j k).toReal - L ^ k / (k.factorial : ℝ)| ≤ η := by
  have hη4 : 0 < η / 4 := by linarith
  have hb : ∀ᶠ j : ℕ in atTop, L ≤ 2 ^ j :=
    (tendsto_pow_atTop_atTop_of_one_lt (by norm_num : (1:ℝ) < 2)).eventually_ge_atTop L
  filter_upwards [(Metric.tendsto_nhds.1 (tendsto_choose L k)) _ hη4, (tendsto_nongen L k).eventually (gt_mem_nhds hη4),
    (tendsto_ngw L k).eventually (gt_mem_nhds hη4), (tendsto_pairerr L C hL hC k).eventually (gt_mem_nhds hη4), hb]
    with j h1 h2 h3 h4 h5
  obtain ⟨D, hD0, hD⟩ := exists_Dj (j + 1)
  set μ := L / 2 ^ j with hμ
  have hμ0 : 0 ≤ μ := by positivity
  have hμ1 : μ ≤ 1 := by rw [hμ, div_le_one (by positivity)]; exact h5
  set c : ℝ := (((2 ^ j).choose k : ℕ) : ℝ) with hc
  have hc0 : 0 ≤ c := Nat.cast_nonneg _
  set A : ℝ := (c * (k + 1) + ∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (r + 1)) * (D + 1) with hA
  have hS0 : 0 ≤ ∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (r + 1) := by positivity
  have hA0 : 0 ≤ A := by positivity
  refine ⟨η / 4 / (A + 1), by positivity, fun e he0 he Ω _ P _ γ _ B hd => ?_⟩
  have he' : A * e ≤ η / 4 := by
    calc A * e ≤ (A + 1) * (η / 4 / (A + 1)) := by gcongr; linarith
      _ = η / 4 := by field_simp
  set e' := (D + 1) * e with he'def
  have he'0 : 0 ≤ e' := by positivity
  have hee : e ≤ e' := by rw [he'def]; nlinarith
  have hX : ENNReal.ofReal D * mom γ ≤ ENNReal.ofReal e' := by
    calc ENNReal.ofReal D * mom γ ≤ ENNReal.ofReal D * ENNReal.ofReal e := by gcongr; exact hd.hm
      _ = ENNReal.ofReal (D * e) := (ENNReal.ofReal_mul hD0).symm
      _ ≤ _ := ENNReal.ofReal_le_ofReal (by rw [he'def]; nlinarith)
  obtain ⟨u1, u2⟩ := SU_real hd.hB hd.hB1 γ hD hμ0 hμ1 he'0 (by positivity : 0 ≤ C / 4 ^ j) hX
    (fun σ => (hd.hU σ).trans (ENNReal.ofReal_le_ofReal hee)) hd.hL k
  rw [Real.dist_eq] at h1
  have h1' := abs_lt.1 h1
  have hsplit : ∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (μ ^ r + r * e' + e') =
      ∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * μ ^ r + (∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (r + 1)) * e' := by
    rw [Finset.sum_mul, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun r _ => by ring
  rw [hsplit] at u1
  have hAe : (c * (k + 1) + ∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (r + 1)) * e' = A * e := by rw [hA, he'def]; ring
  have hce : c * e' ≤ A * e := by
    rw [← hAe]
    have h6 : c ≤ c * (k + 1) := le_mul_of_one_le_right hc0 (by have : (0:ℝ) ≤ k := Nat.cast_nonneg k; linarith)
    exact mul_le_mul_of_nonneg_right (by linarith) he'0
  rw [abs_le]
  constructor
  · have h7 : c * (μ ^ (k - 1) * (k * (C / 4 ^ j)) + e') = c * (μ ^ (k - 1) * (k * (C / 4 ^ j))) + c * e' := mul_add _ _ _
    rw [h7] at u2
    linarith [h1'.1]
  · have h8 : c * (μ ^ k + k * e' + e') + (∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (r + 1)) * e' =
        c * μ ^ k + (c * (k + 1) + ∑ r ∈ Finset.range (k + 1), (ngw j r : ℝ) * (r + 1)) * e' := by ring
    linarith [h1'.2]

/-- **Abstract Poisson theorem.** -/
theorem poisson_abs (L C : ℝ) (hL : 0 ≤ L) (hC : 0 ≤ C) {η : ℝ} (hη : 0 < η) :
    ∃ j : ℕ, ∃ e₀ : ℝ, 0 < e₀ ∧ ∀ e : ℝ, 0 ≤ e → e ≤ e₀ →
      ∀ {Ω : Type} [MeasurableSpace Ω] (P : Measure Ω) [IsProbabilityMeasure P] (γ : Measure ℝ) [IsProbabilityMeasure γ]
        (B : Ω → ℝ → ENNReal), PData j (L / 2 ^ j) e (C / 4 ^ j) P γ B →
        |∫ q, ∏ σ ∈ Sp j, (1 - xR B q σ) ∂(P.prod (piU (j + 1))) - Real.exp (-L)| ≤ η := by
  obtain ⟨p, hp1, hp2⟩ := exists_trunc L (show 0 < η / 4 by linarith)
  set η' := η / (2 * (p + 1)) with hη'
  have hη'0 : 0 < η' := by positivity
  have hall : ∀ᶠ j : ℕ in atTop, ∀ k ∈ Finset.range (p + 1), ∃ e₀ : ℝ, 0 < e₀ ∧ ∀ e : ℝ, 0 ≤ e → e ≤ e₀ →
      ∀ {Ω : Type} [MeasurableSpace Ω] (P : Measure Ω) [IsProbabilityMeasure P] (γ : Measure ℝ) [IsProbabilityMeasure γ]
        (B : Ω → ℝ → ENNReal), PData j (L / 2 ^ j) e (C / 4 ^ j) P γ B →
        |(SU P B j k).toReal - L ^ k / (k.factorial : ℝ)| ≤ η' :=
    (Finset.eventually_all _).2 fun k _ => SU_close L C hL hC k hη'0
  obtain ⟨j, hj⟩ := hall.exists
  choose! e₀ he₀ hclose using hj
  have hne : (Finset.range (p + 1)).Nonempty := ⟨0, by simp⟩
  refine ⟨j, (Finset.range (p + 1)).inf' hne e₀, (Finset.lt_inf'_iff hne).2 fun k hk => he₀ k hk,
    fun e he0 he Ω _ P _ γ _ B hd => ?_⟩
  have hk : ∀ k ∈ Finset.range (p + 1), |(SU P B j k).toReal - L ^ k / (k.factorial : ℝ)| ≤ η' := fun k hk =>
    hclose k hk e he0 (he.trans (Finset.inf'_le _ hk)) P γ B hd
  have h1 := bonf_int hd.hB hd.hB1 (P := P) (j := j) p
  have h2 : |∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * (SU P B j k).toReal -
      ∑ k ∈ Finset.range p, (-1 : ℝ) ^ k * (L ^ k / (k.factorial : ℝ))| ≤ p * η' := by
    rw [← Finset.sum_sub_distrib]
    calc _ ≤ ∑ k ∈ Finset.range p, |(-1 : ℝ) ^ k * (SU P B j k).toReal - (-1 : ℝ) ^ k * (L ^ k / (k.factorial : ℝ))| :=
          Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ k ∈ Finset.range p, η' := by
          refine Finset.sum_le_sum fun k hk' => ?_
          rw [← mul_sub, abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul]
          exact hk k (Finset.mem_range.2 (by have := Finset.mem_range.1 hk'; omega))
      _ = p * η' := by rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
  have h3 := (abs_le.1 (hk p (by simp))).2
  have h4 : (p + 1 : ℝ) * η' = η / 2 := by rw [hη']; field_simp
  have h1' := abs_le.1 h1
  have h2' := abs_le.1 h2
  have hp1' := abs_le.1 hp1
  rw [abs_le]
  constructor <;> nlinarith [h1'.1, h1'.2, h2'.1, h2'.2, hp1'.1, hp1'.2]
end QS
end

/-! ### Part Weyl -/
section
open Matrix Polynomial
open scoped Kronecker
namespace QS
variable {n : Type*} [Fintype n] [DecidableEq n]

/-- Monotonicity of sorted eigenvalues under form bounds. -/
theorem weyl_le {H H' : Matrix n n ℂ} (hH : H.IsHermitian) (hH' : H'.IsHermitian) {ε : ℝ}
    (h : ∀ w : n → ℂ, (star w ⬝ᵥ H' *ᵥ w).re ≤ (star w ⬝ᵥ H *ᵥ w).re + ε * ∑ i, ‖w i‖ ^ 2) (k : n) :
    hH'.eigenvalues k ≤ hH.eigenvalues k + ε := by
  by_contra hcon
  have hcon' := not_le.1 hcon
  set e : Fin (Fintype.card n) ≃ n := Fintype.equivOfCardEq (Fintype.card_fin _) with he
  have e1 : ∀ t, hH.eigenvalues t = hH.eigenvalues₀ (e.symm t) := fun _ => rfl
  have e2 : ∀ t, hH'.eigenvalues t = hH'.eigenvalues₀ (e.symm t) := fun _ => rfl
  set V : Matrix n n ℂ := (hH.eigenvectorUnitary : Matrix n n ℂ) with hV
  set V' : Matrix n n ℂ := (hH'.eigenvectorUnitary : Matrix n n ℂ) with hV'
  have hVV : star V * V = 1 := Unitary.coe_star_mul_self hH.eigenvectorUnitary
  have hVV2 : V * star V = 1 := Unitary.coe_mul_star_self hH.eigenvectorUnitary
  classical
  have hcard := card_add_card_le (star V' * V) (fun t => hH.eigenvalues t ≤ hH.eigenvalues k)
    (fun t => hH'.eigenvalues k ≤ hH'.eigenvalues t) (fun v hP hT => by
      by_contra hv
      set w := V *ᵥ v with hw
      have hw1 : star V *ᵥ w = v := by rw [hw, mulVec_mulVec, hVV, one_mulVec]
      have hw2 : star V' *ᵥ w = (star V' * V) *ᵥ v := by rw [hw, mulVec_mulVec]
      have q1 := quad_eigen hH w
      have q2 := quad_eigen hH' w
      have n1 := norm_sq_unitary hH w
      have n2 := norm_sq_unitary hH' w
      rw [← hV] at q1 n1
      rw [← hV'] at q2 n2
      rw [hw1] at q1 n1
      rw [hw2] at q2 n2
      have b1 : ∑ t, hH.eigenvalues t * ‖v t‖ ^ 2 ≤ hH.eigenvalues k * ∑ i, ‖w i‖ ^ 2 := by
        rw [← n1, Finset.mul_sum]
        refine Finset.sum_le_sum fun t _ => ?_
        by_cases ht : hH.eigenvalues t ≤ hH.eigenvalues k
        · exact mul_le_mul_of_nonneg_right ht (by positivity)
        · rw [hP t ht]; simp
      have b2 : hH'.eigenvalues k * ∑ i, ‖w i‖ ^ 2 ≤ ∑ t, hH'.eigenvalues t * ‖((star V' * V) *ᵥ v) t‖ ^ 2 := by
        rw [← n2, Finset.mul_sum]
        refine Finset.sum_le_sum fun t _ => ?_
        by_cases ht : hH'.eigenvalues k ≤ hH'.eigenvalues t
        · exact mul_le_mul_of_nonneg_right ht (by positivity)
        · rw [hT t ht]; simp
      have hpos : 0 < ∑ i, ‖w i‖ ^ 2 := by
        rw [← n1]
        obtain ⟨i, hi⟩ := Function.ne_iff.1 hv
        refine Finset.sum_pos' (fun i _ => by positivity) ⟨i, Finset.mem_univ i, ?_⟩
        have : 0 < ‖v i‖ := norm_pos_iff.2 hi
        positivity
      have := h w
      rw [q1, q2] at this
      nlinarith)
  have c1 : Fintype.card n - (e.symm k : ℕ) ≤ Fintype.card {t // hH.eigenvalues t ≤ hH.eigenvalues k} := by
    rw [← Fin.card_Ici (e.symm k), ← Fintype.card_coe]
    refine Fintype.card_le_of_injective (fun j => ⟨e j.1, ?_⟩) fun a b hab => ?_
    · rw [e1, e1, Equiv.symm_apply_apply]
      exact hH.eigenvalues₀_antitone (Finset.mem_Ici.1 j.2)
    · exact Subtype.ext (e.injective (congrArg Subtype.val hab))
  have c2 : (e.symm k : ℕ) + 1 ≤ Fintype.card {t // hH'.eigenvalues k ≤ hH'.eigenvalues t} := by
    rw [← Fin.card_Iic (e.symm k), ← Fintype.card_coe]
    refine Fintype.card_le_of_injective (fun j => ⟨e j.1, ?_⟩) fun a b hab => ?_
    · rw [e2, e2, Equiv.symm_apply_apply]
      exact hH'.eigenvalues₀_antitone (Finset.mem_Iic.1 j.2)
    · exact Subtype.ext (e.injective (congrArg Subtype.val hab))
  have := (e.symm k).2
  omega

/-- Quadratic form bound. -/
def QB (M : Matrix n n ℂ) (C : ℝ) : Prop := ∀ w : n → ℂ, |(star w ⬝ᵥ M *ᵥ w).re| ≤ C * ∑ i, ‖w i‖ ^ 2

omit [DecidableEq n] in
lemma QB.add {M M' : Matrix n n ℂ} {C C' : ℝ} (h : QB M C) (h' : QB M' C') : QB (M + M') (C + C') := fun w => by
  rw [add_mulVec, dotProduct_add, Complex.add_re, add_mul]
  exact (abs_add_le _ _).trans (add_le_add (h w) (h' w))

omit [DecidableEq n] in
lemma QB.smul {M : Matrix n n ℂ} {C : ℝ} (h : QB M C) (r : ℝ) : QB ((r : ℂ) • M) (|r| * C) := fun w => by
  rw [smul_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul, abs_mul, mul_assoc]
  exact mul_le_mul_of_nonneg_left (h w) (abs_nonneg r)

omit [DecidableEq n] in
lemma QB.sum {κ : Type*} (s : Finset κ) {M : κ → Matrix n n ℂ} {C : κ → ℝ} (h : ∀ i ∈ s, QB (M i) (C i)) :
    QB (∑ i ∈ s, M i) (∑ i ∈ s, C i) := by
  classical
  induction s using Finset.induction_on with
  | empty => intro w; simp
  | insert a s ha ih =>
    rw [Finset.sum_insert ha, Finset.sum_insert ha]
    exact (h a (Finset.mem_insert_self _ _)).add (ih fun i hi => h i (Finset.mem_insert_of_mem hi))

omit [DecidableEq n] in
lemma QB_entries (M : Matrix n n ℂ) : QB M (∑ i, ∑ j, ‖M i j‖) := fun w => by
  refine (Complex.abs_re_le_norm _).trans ?_
  rw [dotProduct]
  refine (norm_sum_le _ _).trans ?_
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [norm_mul, mulVec, dotProduct, Finset.sum_mul]
  have hw : ∀ i, ‖w i‖ ^ 2 ≤ ∑ i, ‖w i‖ ^ 2 := fun i =>
    Finset.single_le_sum (f := fun i => ‖w i‖ ^ 2) (fun _ _ => by positivity) (Finset.mem_univ i)
  calc _ ≤ ‖w i‖ * ∑ j, ‖M i j‖ * ‖w j‖ := by
        rw [Pi.star_apply, norm_star]
        exact mul_le_mul_of_nonneg_left ((norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => (norm_mul _ _).le)) (norm_nonneg _)
    _ = ∑ j, ‖M i j‖ * (‖w i‖ * ‖w j‖) := by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
    _ ≤ _ := by
        refine Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
        nlinarith [hw i, hw j, sq_nonneg (‖w i‖ - ‖w j‖)]

lemma QB_involution {M : Matrix n n ℂ} (hM : M.IsHermitian) (h2 : M * M = 1) : QB M 1 := fun w => by
  -- `2 |w* M w| ≤ |w|² + |M w|²`
  have hn : ∀ u : n → ℂ, (star u ⬝ᵥ u).re = ∑ i, ‖u i‖ ^ 2 := fun u => by
    rw [dotProduct, Complex.re_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Pi.star_apply, RCLike.star_def, ← Complex.normSq_eq_conj_mul_self, Complex.ofReal_re, Complex.normSq_eq_norm_sq]
  have h3 : ∑ i, ‖(M *ᵥ w) i‖ ^ 2 = ∑ i, ‖w i‖ ^ 2 := by
    rw [← hn, ← hn, star_mulVec, ← dotProduct_mulVec, mulVec_mulVec, hM.eq, h2, one_mulVec]
  have h4 : |(star w ⬝ᵥ M *ᵥ w).re| ≤ ∑ i, ‖w i‖ * ‖(M *ᵥ w) i‖ := by
    refine (Complex.abs_re_le_norm _).trans ?_
    rw [dotProduct]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    rw [norm_mul, Pi.star_apply, norm_star]
  have h5 : ∑ i, ‖w i‖ * ‖(M *ᵥ w) i‖ ≤ ∑ i, (‖w i‖ ^ 2 + ‖(M *ᵥ w) i‖ ^ 2) / 2 :=
    Finset.sum_le_sum fun i _ => by nlinarith [sq_nonneg (‖w i‖ - ‖(M *ᵥ w) i‖)]
  rw [← Finset.sum_div, Finset.sum_add_distrib, h3] at h5
  linarith

theorem weyl {H H' : Matrix n n ℂ} (hH : H.IsHermitian) (hH' : H'.IsHermitian) {ε : ℝ} (h : QB (H' - H) ε) (k : n) :
    |hH'.eigenvalues k - hH.eigenvalues k| ≤ ε := by
  have h1 : ∀ w : n → ℂ, (star w ⬝ᵥ (H' - H) *ᵥ w).re = (star w ⬝ᵥ H' *ᵥ w).re - (star w ⬝ᵥ H *ᵥ w).re := fun w => by
    rw [sub_mulVec, dotProduct_sub, Complex.sub_re]
  refine abs_le.2 ⟨?_, ?_⟩
  · have := weyl_le hH' hH (ε := ε) (fun w => by have := (abs_le.1 (h w)).1; rw [h1] at this; linarith) k
    linarith
  · have := weyl_le hH hH' (ε := ε) (fun w => by have := (abs_le.1 (h w)).2; rw [h1] at this; linarith) k
    linarith

/-- Sorted eigenvalues depend continuously on the matrix. -/
theorem continuous_eigenvalues {Ω : Type*} [TopologicalSpace Ω] {M : Ω → Matrix n n ℂ} (hM : Continuous M)
    (hh : ∀ ω, (M ω).IsHermitian) (k : n) : Continuous fun ω => (hh ω).eigenvalues k := by
  refine continuous_iff_continuousAt.2 fun ω₀ => ?_
  have h1 : Filter.Tendsto (fun ω => ∑ i, ∑ j, ‖(M ω - M ω₀) i j‖) (nhds ω₀) (nhds 0) := by
    have h2 : Continuous fun ω => ∑ i, ∑ j, ‖(M ω - M ω₀) i j‖ :=
      continuous_finset_sum _ fun i _ => continuous_finset_sum _ fun j _ =>
        (((continuous_apply j).comp ((continuous_apply i).comp hM)).sub continuous_const).norm
    have := h2.tendsto ω₀
    simpa using this
  refine tendsto_iff_dist_tendsto_zero.2 (squeeze_zero (fun _ => dist_nonneg) (fun ω => ?_) h1)
  rw [Real.dist_eq]
  exact weyl (hh ω₀) (hh ω) (QB_entries _) k

/-- Sums over the eigenvalues when the characteristic polynomial splits explicitly. -/
theorem sum_eigenvalues_of_charpoly {H : Matrix n n ℂ} (hH : H.IsHermitian) {m : Type*} [Fintype m] (D : m → ℝ)
    (h : H.charpoly = ∏ i, (X - C (D i : ℂ))) {β : Type*} [AddCommMonoid β] (F : ℝ → β) :
    ∑ k, F (hH.eigenvalues k) = ∑ i, F (D i) := by
  have h1 := hH.roots_charpoly_eq_eigenvalues
  rw [h, Polynomial.roots_prod _ _ (Finset.prod_ne_zero_iff.2 fun i _ => X_sub_C_ne_zero _)] at h1
  simp only [Polynomial.roots_X_sub_C, Multiset.bind_singleton] at h1
  have h2 : Multiset.map (fun x : ℝ => (x : ℂ)) (Multiset.map D Finset.univ.val) =
      Multiset.map (fun x : ℝ => (x : ℂ)) (Multiset.map hH.eigenvalues Finset.univ.val) := by
    rw [Multiset.map_map, Multiset.map_map]; exact h1
  have h3 := Multiset.map_injective Complex.ofReal_injective h2
  have h4 := congrArg (fun s => (Multiset.map F s).sum) h3
  simp only [Multiset.map_map] at h4
  exact h4.symm

theorem sum_eigenvalues_diagonal (D : n → ℝ) (hH : (diagonal fun i => (D i : ℂ)).IsHermitian) {β : Type*}
    [AddCommMonoid β] (F : ℝ → β) : ∑ k, F (hH.eigenvalues k) = ∑ i, F (D i) :=
  sum_eigenvalues_of_charpoly hH D (charpoly_diagonal _) F
end QS
end

/-! ### Part CharE -/
section
open Matrix MeasureTheory
open scoped Kronecker
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Normalised characteristic function of a family of levels. -/
noncomputable def chE (E : ι → ℝ) (t : ℝ) : ℂ := (∑ a, Complex.exp (Complex.I * (t * E a : ℝ))) / (Fintype.card ι : ℂ)

lemma norm_cexp_I (x : ℝ) : ‖Complex.exp (Complex.I * (x : ℝ))‖ = 1 := by
  rw [mul_comm]; exact Complex.norm_exp_ofReal_mul_I x

omit [DecidableEq ι] in
lemma norm_chE_le (E : ι → ℝ) (t : ℝ) : ‖chE E t‖ ≤ 1 := by
  unfold chE
  rw [norm_div, Complex.norm_natCast]
  refine div_le_one_of_le₀ ((norm_sum_le _ _).trans ?_) (Nat.cast_nonneg _)
  simp only [norm_cexp_I]; simp

lemma norm_cexp_sub_le (x y : ℝ) : ‖Complex.exp (Complex.I * (x : ℝ)) - Complex.exp (Complex.I * (y : ℝ))‖ ≤ |x - y| := by
  have h1 : Complex.exp (Complex.I * (x : ℝ)) - Complex.exp (Complex.I * (y : ℝ)) =
      Complex.exp (Complex.I * (y : ℝ)) * (Complex.exp (Complex.I * ((x - y : ℝ) : ℂ)) - 1) := by
    rw [mul_sub, ← Complex.exp_add, mul_one]; congr 2; push_cast; ring
  rw [h1, norm_mul, norm_cexp_I, one_mul]
  exact Real.norm_exp_I_mul_ofReal_sub_one_le

/-- `∑_σ exp(i t S_σ(h)) = ∏ 2 cos(t h_s)`. -/
lemma sum_spins_cexp {r : ℕ} (h : Fin r → ℝ) (t : ℝ) :
    ∑ σ : Spins r, Complex.exp (Complex.I * (t * spinSum σ h : ℝ)) = 2 ^ r * ((∏ s, Real.cos (t * h s) : ℝ) : ℂ) := by
  have h1 : ∀ σ : Spins r, Complex.exp (Complex.I * (t * spinSum σ h : ℝ)) =
      ∏ s, Complex.exp (Complex.I * (t * (if σ s then h s else -h s) : ℝ)) := fun σ => by
    rw [← Complex.exp_sum]; congr 1
    unfold spinSum; push_cast; rw [Finset.mul_sum, Finset.mul_sum]
  simp only [h1]
  have h2 := Finset.prod_univ_sum (t := fun _ : Fin r => (Finset.univ : Finset Bool))
    (f := fun s b => Complex.exp (Complex.I * (t * (if b then h s else -h s) : ℝ)))
  rw [Fintype.piFinset_univ] at h2
  rw [← h2]
  have h3 : ∀ s, ∑ b : Bool, Complex.exp (Complex.I * (t * (if b then h s else -h s) : ℝ)) = 2 * (Real.cos (t * h s) : ℂ) := fun s => by
    rw [Fintype.sum_bool]
    simp only [ite_true, Bool.false_eq_true, ite_false]
    rw [Complex.ofReal_cos, Complex.cos]
    push_cast; ring_nf
  simp only [h3]
  rw [Finset.prod_mul_distrib]; simp

omit [DecidableEq ι] in
lemma QB_kron_one {κ : Type*} [Fintype κ] [DecidableEq κ] {M : Matrix ι ι ℂ} {C : ℝ} (h : QB M C) :
    QB (M ⊗ₖ (1 : Matrix κ κ ℂ)) C := fun w => by
  have h1 : star w ⬝ᵥ (M ⊗ₖ (1 : Matrix κ κ ℂ)) *ᵥ w =
      ∑ σ, (star (fun a => w (a, σ)) ⬝ᵥ M *ᵥ (fun a => w (a, σ))) := by
    simp only [dotProduct, mulVec, Fintype.sum_prod_type]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun σ _ => Finset.sum_congr rfl fun a _ => ?_
    simp only [Pi.star_apply, Matrix.kroneckerMap_apply, Matrix.one_apply]
    congr 1
    refine Finset.sum_congr rfl fun b _ => ?_
    simp
  rw [h1, Complex.re_sum]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  refine (Finset.sum_le_sum fun σ _ => h fun a => w (a, σ)).trans (le_of_eq ?_)
  rw [← Finset.mul_sum, Fintype.sum_prod_type, Finset.sum_comm]

/-- Constant for the comparison with the uncoupled chain. -/
noncomputable def C0 (A : Matrix ι ι ℂ) (α : ℝ) : ℝ := (∑ i, ∑ j, ‖A i j‖) + 1 / (1 - α)

theorem chE_chain [Nonempty ι] {A X : Matrix ι ι ℂ} (hA : A.IsHermitian) (hX : X.IsHermitian) (hX2 : X * X = 1) {α : ℝ}
    (h0 : 0 ≤ α) (h1 : α < 1) {r : ℕ} (ω : Disorder r) (hg : ∀ s, |(ω s).2| ≤ 1) (t : ℝ) :
    ‖chE (chainH_isHermitian hA hX α ω).eigenvalues t - ((∏ s, Real.cos (t * (ω s).1) : ℝ) : ℂ)‖ ≤ C0 A α * |t| := by
  set D : ι × Spins r → ℝ := fun p => spinSum p.2 (fun s => (ω s).1) with hD
  have hH0 : (diagonal fun p => (D p : ℂ)).IsHermitian := by
    rw [Matrix.IsHermitian, Matrix.diagonal_conjTranspose]; congr 1; funext p; simp
  have hdiff : chainH A X α ω - diagonal (fun p => (D p : ℂ)) =
      A ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ) + ∑ s : Fin r, ((α ^ (s.val + 1) * (ω s).2 : ℝ) : ℂ) • (X ⊗ₖ pauliX s) := by
    have h2 := blockH_diagonal (K := r) (fun _ : ι => (0:ℝ)) X (fun s => (ω s).1) (fun _ => 0)
    have h3 : offV X (fun _ : Fin r => (0:ℝ)) = 0 := by
      ext p q; simp [offV]
    rw [h3, add_zero] at h2
    have h4 : (diagonal fun p : ι × Spins r => ((0 + spinSum p.2 (fun s => (ω s).1) : ℝ) : ℂ)) = diagonal fun p => (D p : ℂ) := by
      congr 1; funext p; rw [zero_add]
    rw [h4] at h2
    rw [← h2]
    unfold chainH blockH
    have h5 : (diagonal fun _ : ι => ((0:ℝ) : ℂ)) = 0 := by simp
    rw [h5, Matrix.zero_kronecker, zero_add, Finset.sum_add_distrib, Finset.sum_add_distrib]
    simp only [Complex.ofReal_zero, zero_smul, Finset.sum_const_zero, add_zero]
    abel
  have hq : QB (chainH A X α ω - diagonal (fun p => (D p : ℂ))) (C0 A α) := by
    rw [hdiff]
    have h2 : QB (∑ s : Fin r, ((α ^ (s.val + 1) * (ω s).2 : ℝ) : ℂ) • (X ⊗ₖ pauliX s))
        (∑ s : Fin r, |α ^ (s.val + 1) * (ω s).2| * 1) := by
      refine QB.sum _ fun s _ => QB.smul (QB_involution (kronecker_isHermitian hX (pauliX_isHermitian s)) ?_) _
      rw [← Matrix.mul_kronecker_mul, hX2]
      have : pauliX s * pauliX s = 1 := by
        ext σ τ
        simp only [pauliX, Matrix.mul_apply, Matrix.of_apply, Matrix.one_apply]
        rw [Finset.sum_eq_single (Function.update σ s (!σ s))]
        · by_cases h : σ = τ
          · subst h; simp
          · have : ¬ τ = σ := fun h' => h h'.symm
            simp [h, this]
        · intro b _ hb; simp [hb]
        · simp
      rw [this, Matrix.one_kronecker_one]
    have h3 : ∑ s : Fin r, |α ^ (s.val + 1) * (ω s).2| * 1 ≤ 1 / (1 - α) := by
      calc _ ≤ ∑ s : Fin r, α ^ s.val := by
            refine Finset.sum_le_sum fun s _ => ?_
            rw [mul_one, abs_mul, abs_of_nonneg (pow_nonneg h0 _)]
            calc α ^ (s.val + 1) * |(ω s).2| ≤ α ^ s.val * 1 :=
                  mul_le_mul (pow_le_pow_of_le_one h0 h1.le (Nat.le_succ _)) (hg s) (abs_nonneg _) (by positivity)
              _ = _ := mul_one _
        _ = ∑ i ∈ Finset.range r, α ^ i := Fin.sum_univ_eq_sum_range (fun i => α ^ i) r
        _ ≤ _ := by
            have h4 : 0 < 1 - α := by linarith
            rw [le_div_iff₀ h4]
            have h5 := geom_sum_mul_neg α r
            have h6 : 0 ≤ α ^ r := by positivity
            rw [h5]; linarith
    intro w
    refine ((QB_kron_one (QB_entries A)).add h2 w).trans ?_
    refine mul_le_mul_of_nonneg_right ?_ (Finset.sum_nonneg fun _ _ => by positivity)
    unfold C0; linarith
  have hw := weyl hH0 (chainH_isHermitian hA hX α ω) hq
  have hN : 0 < (Fintype.card (ι × Spins r) : ℝ) := by exact_mod_cast Fintype.card_pos
  have hsum0 : ∑ k, Complex.exp (Complex.I * (t * hH0.eigenvalues k : ℝ)) =
      (Fintype.card (ι × Spins r) : ℂ) * ((∏ s, Real.cos (t * (ω s).1) : ℝ) : ℂ) := by
    rw [sum_eigenvalues_diagonal D hH0 (fun x => Complex.exp (Complex.I * (t * x : ℝ))), Fintype.sum_prod_type]
    simp only [hD, sum_spins_cexp, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    simp [Fintype.card_prod]; ring
  have hN' : (Fintype.card (ι × Spins r) : ℂ) ≠ 0 := by exact_mod_cast hN.ne'
  have e1 : chE (chainH_isHermitian hA hX α ω).eigenvalues t - ((∏ s, Real.cos (t * (ω s).1) : ℝ) : ℂ) =
      (∑ k, (Complex.exp (Complex.I * (t * (chainH_isHermitian hA hX α ω).eigenvalues k : ℝ)) -
        Complex.exp (Complex.I * (t * hH0.eigenvalues k : ℝ)))) / (Fintype.card (ι × Spins r) : ℂ) := by
    rw [Finset.sum_sub_distrib, hsum0, sub_div, mul_div_cancel_left₀ _ hN']; rfl
  rw [e1, norm_div, Complex.norm_natCast, div_le_iff₀ hN]
  calc _ ≤ ∑ _k : ι × Spins r, C0 A α * |t| := by
        refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => (norm_cexp_sub_le _ _).trans ?_)
        rw [← mul_sub, abs_mul, mul_comm]
        exact mul_le_mul_of_nonneg_right (hw k) (abs_nonneg t)
    _ = _ := by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]; ring
end QS
end

/-! ### Part Dos1 -/
section
open MeasureTheory
namespace QS
open QuantumSun

noncomputable def Pc {r : ℕ} (t : ℝ) (h : Fin r → ℝ) : ℝ := ∏ s, Real.cos (t * h s)

lemma continuous_Pc {r : ℕ} (t : ℝ) : Continuous (Pc (r := r) t) := by unfold Pc; fun_prop

lemma abs_Pc_le {r : ℕ} (t : ℝ) (h : Fin r → ℝ) : |Pc t h| ≤ 1 := by
  unfold Pc; rw [Finset.abs_prod]
  exact Finset.prod_le_one₀ (fun _ _ => abs_nonneg _) fun _ _ => Real.abs_cos_le_one _

lemma integral_Pc {r : ℕ} (t : ℝ) : ∫ h, Pc (r := r) t h ∂piU r = Real.sinc (t / 2) ^ r := by
  unfold Pc
  rw [integral_fintype_prod_eq_prod (fun (_ : Fin r) x => Real.cos (t * x))]
  simp [integral_cos_uniform]

lemma integral_Pc_sq {r : ℕ} (t : ℝ) : ∫ h, Pc (r := r) t h ^ 2 ∂piU r = ((1 + Real.sinc t) / 2) ^ r := by
  unfold Pc
  simp only [← Finset.prod_pow]
  rw [integral_fintype_prod_eq_prod (fun (_ : Fin r) x => Real.cos (t * x) ^ 2)]
  simp only [integral_cos_sq_uniform, Finset.prod_const, Finset.card_univ, Fintype.card_fin]

lemma integral_abs_Pc {r : ℕ} (t : ℝ) : ∫ h, |Pc (r := r) t h| ∂piU r ≤ Real.exp (-(r * (mt t / 40))) := by
  unfold Pc
  simp only [Finset.abs_prod]
  rw [integral_fintype_prod_eq_prod (fun (_ : Fin r) x => |Real.cos (t * x)|)]
  rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin]
  calc _ ≤ Real.exp (-(mt t / 40)) ^ r :=
        pow_le_pow_left₀ (integral_nonneg fun _ => abs_nonneg _) (integral_abs_cos_uniform t) r
    _ = _ := by rw [← Real.exp_nat_mul]; congr 1; ring

/-- `E|X| ≤ √(E X²)` on a probability space. -/
lemma integral_abs_le_sqrt {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {X : Ω → ℝ}
    (hX : Integrable X μ) (hX2 : Integrable (fun ω => X ω ^ 2) μ) :
    ∫ ω, |X ω| ∂μ ≤ Real.sqrt (∫ ω, X ω ^ 2 ∂μ) := by
  set m := ∫ ω, |X ω| ∂μ with hm
  refine Real.le_sqrt_of_sq_le ?_
  have h1 : 0 ≤ ∫ ω, (|X ω| - m) ^ 2 ∂μ := integral_nonneg fun ω => sq_nonneg _
  have h2 : ∀ ω, (|X ω| - m) ^ 2 = X ω ^ 2 - 2 * m * |X ω| + m ^ 2 := fun ω => by
    rw [sub_sq, sq_abs]; ring
  simp only [h2] at h1
  have i1 : Integrable (fun ω => 2 * m * |X ω|) μ := hX.abs.const_mul _
  have i3 : Integrable (fun ω => X ω ^ 2 - 2 * m * |X ω|) μ := hX2.sub i1
  rw [integral_add i3 (integrable_const _), integral_sub hX2 i1, integral_const_mul, ← hm] at h1
  simp at h1
  nlinarith

/-- The two bounds of the integrand of the smoothed density of states. -/
noncomputable def bA (n : ℝ) (R C₀ δ : ℝ) (m : ℕ) (t : ℝ) : ℝ :=
  δ ^ 2 / 2 * t ^ 2 + R * |t| + C₀ * |t| +
    Real.sqrt (((1 + Real.sinc t) / 2) ^ m - 2 * Real.exp (-(n * t ^ 2 / 24)) * Real.sinc (t / 2) ^ m +
      Real.exp (-(n * t ^ 2 / 24)) ^ 2)
noncomputable def bB (n : ℝ) (δ : ℝ) (K₁ : ℕ) (t : ℝ) : ℝ :=
  Real.exp (-(K₁ * (mt t / 40))) * Real.exp (-(δ ^ 2 / 2 * t ^ 2)) + Real.exp (-(n * t ^ 2 / 24))

variable {ι : Type*} [Fintype ι]

/-- The integrand. -/
noncomputable def Wt (n δ z : ℝ) {K₁ : ℕ} (E : ι → ℝ) (h : Fin K₁ → ℝ) (t : ℝ) : ℂ :=
  (Real.exp (-(δ ^ 2 / 2 * t ^ 2)) : ℂ) * Complex.exp (Complex.I * (t * z : ℝ)) * chE E t * (Pc t h : ℂ) -
    (Real.exp (-(n * t ^ 2 / 24)) : ℂ)

lemma norm_Wt_le_B (n δ z : ℝ) {K₁ : ℕ} (E : ι → ℝ) (h : Fin K₁ → ℝ) (t : ℝ) :
    ‖Wt n δ z E h t‖ ≤ Real.exp (-(δ ^ 2 / 2 * t ^ 2)) * |Pc t h| + Real.exp (-(n * t ^ 2 / 24)) := by
  unfold Wt
  refine (norm_sub_le _ _).trans ?_
  rw [norm_mul, norm_mul, norm_mul, Complex.norm_real, Complex.norm_real, Complex.norm_real, norm_cexp_I, mul_one,
    Real.norm_of_nonneg (Real.exp_pos _).le, Real.norm_of_nonneg (Real.exp_pos _).le, Real.norm_eq_abs]
  gcongr
  exact mul_le_of_le_one_right (Real.exp_pos _).le (norm_chE_le E t)

lemma norm_Wt_le_A (n δ : ℝ) {z R C₀ : ℝ} (hz : |z| ≤ R) {K₁ : ℕ} (E : ι → ℝ) (h : Fin K₁ → ℝ) (t q : ℝ)
    (hE : ‖chE E t - (q : ℂ)‖ ≤ C₀ * |t|) :
    ‖Wt n δ z E h t‖ ≤ δ ^ 2 / 2 * t ^ 2 + R * |t| + C₀ * |t| + |q * Pc t h - Real.exp (-(n * t ^ 2 / 24))| := by
  set a := Real.exp (-(δ ^ 2 / 2 * t ^ 2)) with ha
  set c := Real.exp (-(n * t ^ 2 / 24)) with hc
  have h1 : Wt n δ z E h t = ((a : ℂ) * Complex.exp (Complex.I * (t * z : ℝ)) - 1) * (chE E t * (Pc t h : ℂ)) +
      (chE E t - (q : ℂ)) * (Pc t h : ℂ) + ((q * Pc t h - c : ℝ) : ℂ) := by
    have h0 : Wt n δ z E h t = (a : ℂ) * Complex.exp (Complex.I * (t * z : ℝ)) * chE E t * (Pc t h : ℂ) - (c : ℂ) := rfl
    rw [h0, Complex.ofReal_sub, Complex.ofReal_mul q (Pc t h)]; ring
  have hP : ‖(Pc t h : ℂ)‖ ≤ 1 := by rw [Complex.norm_real]; exact abs_Pc_le t h
  have hR : 0 ≤ R := (abs_nonneg z).trans hz
  have h2 : ‖(a : ℂ) * Complex.exp (Complex.I * (t * z : ℝ)) - 1‖ ≤ δ ^ 2 / 2 * t ^ 2 + R * |t| := by
    have h3 : (a : ℂ) * Complex.exp (Complex.I * (t * z : ℝ)) - 1 =
        ((a - 1 : ℝ) : ℂ) * Complex.exp (Complex.I * (t * z : ℝ)) + (Complex.exp (Complex.I * (t * z : ℝ)) - 1) := by
      push_cast; ring
    rw [h3]
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · rw [norm_mul, norm_cexp_I, mul_one, Complex.norm_real, Real.norm_eq_abs, abs_of_nonpos]
      · have := Real.add_one_le_exp (-(δ ^ 2 / 2 * t ^ 2)); linarith
      · have : a ≤ 1 := Real.exp_le_one_iff.2 (by have := sq_nonneg (δ * t); nlinarith)
        linarith
    · refine Real.norm_exp_I_mul_ofReal_sub_one_le.trans ?_
      rw [Real.norm_eq_abs, abs_mul, mul_comm]
      exact mul_le_mul_of_nonneg_right hz (abs_nonneg t)
  rw [h1]
  refine (norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add ?_ ?_)) ?_)
  · rw [norm_mul, norm_mul]
    calc _ ≤ (δ ^ 2 / 2 * t ^ 2 + R * |t|) * (1 * 1) := by
          gcongr
          exact norm_chE_le E t
      _ = _ := by ring
  · rw [norm_mul]
    calc _ ≤ (C₀ * |t|) * 1 := mul_le_mul hE hP (norm_nonneg _) ((norm_nonneg _).trans hE)
      _ = _ := mul_one _
  · rw [Complex.norm_real, Real.norm_eq_abs]
end QS
end

/-! ### Part Dos2 -/
section
open MeasureTheory
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ]

lemma integrable_bdd {α : Type*} [TopologicalSpace α] [MeasurableSpace α] [OpensMeasurableSpace α]
    {ν : Measure α} [IsFiniteMeasure ν] {f : α → ℝ} (hf : Continuous f) (C : ℝ) (hC : ∀ x, |f x| ≤ C) : Integrable f ν :=
  (integrable_const C).mono' hf.measurable.aestronglyMeasurable (Filter.Eventually.of_forall hC)

/-- Mean square deviation of the product of cosines. -/
lemma mean_dev (r K₁ : ℕ) (t c : ℝ) (hc0 : 0 ≤ c) (hc1 : c ≤ 1) :
    ∫ p : (Fin r → ℝ) × (Fin K₁ → ℝ), |Pc t p.1 * Pc t p.2 - c| ∂((piU r).prod (piU K₁)) ≤
      Real.sqrt (((1 + Real.sinc t) / 2) ^ (r + K₁) - 2 * c * Real.sinc (t / 2) ^ (r + K₁) + c ^ 2) := by
  have hcont : Continuous fun p : (Fin r → ℝ) × (Fin K₁ → ℝ) => Pc t p.1 * Pc t p.2 :=
    ((continuous_Pc t).comp continuous_fst).mul ((continuous_Pc t).comp continuous_snd)
  have hb : ∀ p : (Fin r → ℝ) × (Fin K₁ → ℝ), |Pc t p.1 * Pc t p.2| ≤ 1 := fun p => by
    rw [abs_mul]; exact mul_le_one₀ (abs_Pc_le _ _) (abs_nonneg _) (abs_Pc_le _ _)
  have i1 : Integrable (fun p : (Fin r → ℝ) × (Fin K₁ → ℝ) => Pc t p.1 * Pc t p.2) ((piU r).prod (piU K₁)) :=
    integrable_bdd hcont 1 hb
  have i2 : Integrable (fun p : (Fin r → ℝ) × (Fin K₁ → ℝ) => (Pc t p.1 * Pc t p.2) ^ 2) ((piU r).prod (piU K₁)) :=
    integrable_bdd (hcont.pow 2) 1 fun p => by
      rw [abs_pow]; exact pow_le_one₀ (abs_nonneg _) (hb p)
  have i3 : Integrable (fun p : (Fin r → ℝ) × (Fin K₁ → ℝ) => Pc t p.1 * Pc t p.2 - c) ((piU r).prod (piU K₁)) :=
    i1.sub (integrable_const c)
  have i4 : Integrable (fun p : (Fin r → ℝ) × (Fin K₁ → ℝ) => (Pc t p.1 * Pc t p.2 - c) ^ 2) ((piU r).prod (piU K₁)) :=
    integrable_bdd ((hcont.sub continuous_const).pow 2) 4 fun p => by
      rw [abs_pow]
      have h1 : |Pc t p.1 * Pc t p.2 - c| ≤ 2 := (abs_sub _ _).trans (by
        rw [abs_of_nonneg hc0]; linarith [hb p])
      calc |Pc t p.1 * Pc t p.2 - c| ^ 2 ≤ 2 ^ 2 := pow_le_pow_left₀ (abs_nonneg _) h1 2
        _ = 4 := by norm_num
  refine (integral_abs_le_sqrt i3 i4).trans (Real.sqrt_le_sqrt (le_of_eq ?_))
  have h2 : ∀ p : (Fin r → ℝ) × (Fin K₁ → ℝ), (Pc t p.1 * Pc t p.2 - c) ^ 2 =
      (Pc t p.1 * Pc t p.2) ^ 2 - 2 * c * (Pc t p.1 * Pc t p.2) + c ^ 2 := fun p => by ring
  simp only [h2]
  have i5 : Integrable (fun p : (Fin r → ℝ) × (Fin K₁ → ℝ) => 2 * c * (Pc t p.1 * Pc t p.2)) ((piU r).prod (piU K₁)) :=
    i1.const_mul _
  have i6 : Integrable (fun p : (Fin r → ℝ) × (Fin K₁ → ℝ) => (Pc t p.1 * Pc t p.2) ^ 2 - 2 * c * (Pc t p.1 * Pc t p.2))
    ((piU r).prod (piU K₁)) := i2.sub i5
  rw [integral_add i6 (integrable_const _), integral_sub i2 i5, integral_const_mul]
  simp only [mul_pow]
  rw [integral_prod_mul (fun u : Fin r → ℝ => Pc t u ^ 2) (fun h : Fin K₁ → ℝ => Pc t h ^ 2),
    integral_prod_mul (fun u : Fin r → ℝ => Pc t u) (fun h : Fin K₁ → ℝ => Pc t h),
    integral_Pc, integral_Pc, integral_Pc_sq, integral_Pc_sq, ← pow_add, ← pow_add]
  simp

/-- Mean of the integrand of the smoothed density of states. -/
theorem mean_Wt {r K₁ : ℕ} {E : Ω → ι → ℝ} {Hf : Ω → Fin r → ℝ} (hHf : Measurable Hf) (hlaw : μ.map Hf = piU r)
    {C₀ : ℝ} (hC : 0 ≤ C₀) {n δ z R : ℝ} (hn : 0 ≤ n) (hz : |z| ≤ R) (t : ℝ)
    (hE : ∀ᵐ ω ∂μ, ‖chE (E ω) t - (Pc t (Hf ω) : ℂ)‖ ≤ C₀ * |t|) :
    ∫⁻ ω, ∫⁻ h : Fin K₁ → ℝ, ‖Wt n δ z (E ω) h t‖ₑ ∂piU K₁ ∂μ ≤
      ENNReal.ofReal (min (bA n R C₀ δ (r + K₁) t) (bB n δ K₁ t)) := by
  set c := Real.exp (-(n * t ^ 2 / 24)) with hc
  have hc0 : 0 ≤ c := (Real.exp_pos _).le
  have hc1 : c ≤ 1 := Real.exp_le_one_iff.2 (by have := mul_nonneg hn (sq_nonneg t); linarith)
  have hR : 0 ≤ R := (abs_nonneg z).trans hz
  rw [ENNReal.ofReal_min]
  refine le_min ?_ ?_
  · set s := δ ^ 2 / 2 * t ^ 2 + R * |t| + C₀ * |t| with hs
    have hs0 : 0 ≤ s := by positivity
    have hcont : Continuous fun p : (Fin r → ℝ) × (Fin K₁ → ℝ) => s + |Pc t p.1 * Pc t p.2 - c| :=
      continuous_const.add ((((continuous_Pc t).comp continuous_fst).mul ((continuous_Pc t).comp continuous_snd)).sub
        continuous_const).abs
    have hm : Measurable fun p : (Fin r → ℝ) × (Fin K₁ → ℝ) => ENNReal.ofReal (s + |Pc t p.1 * Pc t p.2 - c|) :=
      hcont.measurable.ennreal_ofReal
    have hint : Integrable (fun p : (Fin r → ℝ) × (Fin K₁ → ℝ) => |Pc t p.1 * Pc t p.2 - c|) ((piU r).prod (piU K₁)) :=
      integrable_bdd ((((continuous_Pc t).comp continuous_fst).mul ((continuous_Pc t).comp continuous_snd)).sub
        continuous_const).abs 2 fun p => by
        rw [abs_abs]
        refine (abs_sub _ _).trans ?_
        rw [abs_mul, abs_of_nonneg hc0]
        have := mul_le_one₀ (abs_Pc_le t p.1) (abs_nonneg _) (abs_Pc_le t p.2)
        linarith
    calc _ ≤ ∫⁻ ω, (fun u : Fin r → ℝ => ∫⁻ h : Fin K₁ → ℝ, ENNReal.ofReal (s + |Pc t u * Pc t h - c|) ∂piU K₁) (Hf ω) ∂μ := by
          refine lintegral_mono_ae ?_
          filter_upwards [hE] with ω hω
          refine lintegral_mono fun h => ?_
          rw [← ofReal_norm_eq_enorm]
          exact ENNReal.ofReal_le_ofReal (norm_Wt_le_A n δ hz (E ω) h t _ hω)
      _ = ∫⁻ u, ∫⁻ h : Fin K₁ → ℝ, ENNReal.ofReal (s + |Pc t u * Pc t h - c|) ∂piU K₁ ∂piU r := by
          rw [← hlaw, lintegral_map hm.lintegral_prod_right' hHf]
      _ = ∫⁻ p : (Fin r → ℝ) × (Fin K₁ → ℝ), ENNReal.ofReal (s + |Pc t p.1 * Pc t p.2 - c|) ∂((piU r).prod (piU K₁)) :=
          (lintegral_prod _ hm.aemeasurable).symm
      _ = ENNReal.ofReal (∫ p : (Fin r → ℝ) × (Fin K₁ → ℝ), (s + |Pc t p.1 * Pc t p.2 - c|) ∂((piU r).prod (piU K₁))) :=
          (ofReal_integral_eq_lintegral_ofReal ((integrable_const s).add hint)
            (Filter.Eventually.of_forall fun p => add_nonneg hs0 (abs_nonneg _))).symm
      _ ≤ _ := by
          refine ENNReal.ofReal_le_ofReal ?_
          rw [integral_add (integrable_const s) hint]
          simp only [integral_const, probReal_univ, one_smul]
          unfold bA
          exact add_le_add le_rfl (mean_dev r K₁ t c hc0 hc1)
  · have hint : Integrable (fun h : Fin K₁ → ℝ => |Pc t h|) (piU K₁) :=
      integrable_bdd (continuous_Pc t).abs 1 fun h => by rw [abs_abs]; exact abs_Pc_le t h
    set a := Real.exp (-(δ ^ 2 / 2 * t ^ 2)) with ha
    have ha0 : 0 ≤ a := (Real.exp_pos _).le
    calc _ ≤ ∫⁻ _, ENNReal.ofReal (bB n δ K₁ t) ∂μ := by
          refine lintegral_mono fun ω => ?_
          calc _ ≤ ∫⁻ h : Fin K₁ → ℝ, ENNReal.ofReal (a * |Pc t h| + c) ∂piU K₁ := by
                refine lintegral_mono fun h => ?_
                rw [← ofReal_norm_eq_enorm]
                exact ENNReal.ofReal_le_ofReal (norm_Wt_le_B n δ z (E ω) h t)
            _ = ENNReal.ofReal (∫ h : Fin K₁ → ℝ, (a * |Pc t h| + c) ∂piU K₁) :=
                (ofReal_integral_eq_lintegral_ofReal ((hint.const_mul a).add (integrable_const c))
                  (Filter.Eventually.of_forall fun h => add_nonneg (mul_nonneg ha0 (abs_nonneg _)) hc0)).symm
            _ ≤ _ := by
                refine ENNReal.ofReal_le_ofReal ?_
                rw [integral_add (hint.const_mul a) (integrable_const c), integral_const_mul]
                simp only [integral_const, probReal_univ, one_smul]
                unfold bB
                rw [mul_comm]
                gcongr
                exact integral_abs_Pc t
      _ = _ := by simp
end QS
end

/-! ### Part Dos3 -/
section
open MeasureTheory Filter Topology
namespace QS
open QuantumSun

/-- The dominating function. -/
noncomputable def domF (c δ τ : ℝ) : ℝ :=
  Real.exp (-(c / 40) * τ ^ 2) + (1 + (Real.sqrt (c * δ ^ 2 / 10) * τ) ^ 2)⁻¹ + Real.exp (-(1 / 24) * τ ^ 2)

lemma domF_nonneg (c δ τ : ℝ) : 0 ≤ domF c δ τ := by unfold domF; positivity

lemma continuous_domF (c δ : ℝ) : Continuous (domF c δ) := by
  unfold domF
  have h : ∀ τ : ℝ, 1 + (Real.sqrt (c * δ ^ 2 / 10) * τ) ^ 2 ≠ 0 := fun τ => by positivity
  fun_prop (disch := exact h _)

lemma integrable_domF {c δ : ℝ} (hc : 0 < c) (hδ : 0 < δ) : Integrable (domF c δ) := by
  unfold domF
  have hq : Real.sqrt (c * δ ^ 2 / 10) ≠ 0 := (Real.sqrt_pos.2 (by positivity)).ne'
  have h2 : Integrable fun τ : ℝ => (1 + (Real.sqrt (c * δ ^ 2 / 10) * τ) ^ 2)⁻¹ :=
    integrable_inv_one_add_sq.comp_mul_left' hq
  exact ((integrable_exp_neg_mul_sq (by positivity)).add h2).add (integrable_exp_neg_mul_sq (by norm_num))

lemma bB_le {n c δ : ℝ} {K₁ : ℕ} (hn : 0 < n) (hc : 0 < c) (hK : c * n ≤ K₁) (τ : ℝ) :
    bB n δ K₁ (τ * (Real.sqrt n)⁻¹) ≤ domF c δ τ := by
  have hs : (τ * (Real.sqrt n)⁻¹) ^ 2 = τ ^ 2 / n := by
    rw [mul_pow, inv_pow, Real.sq_sqrt hn.le]; rfl
  unfold bB domF
  refine add_le_add ?_ (le_of_eq ?_)
  · rw [← Real.exp_add, hs]
    unfold mt
    rw [hs]
    by_cases h : τ ^ 2 / n ≤ 4
    · rw [min_eq_left h]
      have h1 : -(K₁ * (τ ^ 2 / n / 40)) + -(δ ^ 2 / 2 * (τ ^ 2 / n)) ≤ -(c / 40) * τ ^ 2 := by
        have h2 : c * n * (τ ^ 2 / n / 40) ≤ K₁ * (τ ^ 2 / n / 40) := mul_le_mul_of_nonneg_right hK (by positivity)
        have h3 : c * n * (τ ^ 2 / n / 40) = c / 40 * τ ^ 2 := by field_simp
        have h4 : 0 ≤ δ ^ 2 / 2 * (τ ^ 2 / n) := by positivity
        linarith
      have h5 := Real.exp_le_exp.2 h1
      have h6 : 0 ≤ (1 + (Real.sqrt (c * δ ^ 2 / 10) * τ) ^ 2)⁻¹ := by positivity
      linarith
    · rw [min_eq_right (not_le.1 h).le]
      set y := K₁ * (4 / 40 : ℝ) + δ ^ 2 / 2 * (τ ^ 2 / n) with hy
      have hy1 : c * n / 10 + δ ^ 2 / 2 * (τ ^ 2 / n) ≤ y := by rw [hy]; linarith
      have hy0 : 0 ≤ y := le_trans (by positivity) hy1
      have h7 : c * δ ^ 2 / 10 * τ ^ 2 ≤ y ^ 2 / 2 := by
        have h8 : (c * n / 10 + δ ^ 2 / 2 * (τ ^ 2 / n)) ^ 2 ≤ y ^ 2 := pow_le_pow_left₀ (by positivity) hy1 2
        have h9 : 4 * (c * n / 10) * (δ ^ 2 / 2 * (τ ^ 2 / n)) = c * δ ^ 2 / 5 * τ ^ 2 := by field_simp; ring
        have h10 := four_mul_le_sq_add (c * n / 10) (δ ^ 2 / 2 * (τ ^ 2 / n))
        linarith
      have h11 : 1 + (Real.sqrt (c * δ ^ 2 / 10) * τ) ^ 2 ≤ Real.exp y := by
        rw [mul_pow, Real.sq_sqrt (by positivity)]
        have := Real.quadratic_le_exp_of_nonneg hy0
        linarith
      have h12 : Real.exp (-(K₁ * (4 / 40 : ℝ)) + -(δ ^ 2 / 2 * (τ ^ 2 / n))) = (Real.exp y)⁻¹ := by
        rw [← Real.exp_neg]; congr 1; rw [hy]; ring
      rw [h12]
      have h13 : (Real.exp y)⁻¹ ≤ (1 + (Real.sqrt (c * δ ^ 2 / 10) * τ) ^ 2)⁻¹ :=
        inv_anti₀ (by positivity) h11
      have h14 := (Real.exp_pos (-(c / 40) * τ ^ 2)).le
      linarith
  · rw [hs]; congr 1; field_simp

/-- Second order expansion of `sinc`. -/
lemma sinc_taylor {x : ℝ} (hx : |x| ≤ 1) : |Real.sinc x - 1 + x ^ 2 / 6| ≤ |x| ^ 3 := by
  by_cases h0 : x = 0
  · subst h0; simp
  have h1 := Real.sin_bound hx
  have h2 : Real.sinc x - 1 + x ^ 2 / 6 = (Real.sin x - (x - x ^ 3 / 6)) / x := by
    rw [Real.sinc_of_ne_zero h0]; field_simp; ring
  have hp : 0 < |x| := abs_pos.2 h0
  rw [h2, abs_div, div_le_iff₀ hp]
  refine h1.trans ?_
  have h3 : |x| ^ 5 ≤ |x| ^ 4 := pow_le_pow_of_le_one hp.le hx (by norm_num)
  have h4 : |x| ^ 3 * |x| = |x| ^ 4 := by ring
  rw [h4]
  have := pow_pos hp 5
  linarith

lemma tendsto_inv_sqrt_nat : Tendsto (fun n : ℕ => (Real.sqrt n)⁻¹) atTop (𝓝 0) :=
  tendsto_inv_atTop_zero.comp (Real.tendsto_sqrt_atTop.comp tendsto_natCast_atTop_atTop)

lemma tendsto_sinc_quad (s : ℝ) :
    Tendsto (fun n : ℕ => (n : ℝ) * (Real.sinc (s * (Real.sqrt n)⁻¹) - 1)) atTop (𝓝 (-(s ^ 2 / 6))) := by
  have h1 : Tendsto (fun n : ℕ => |s| ^ 3 * (Real.sqrt n)⁻¹) atTop (𝓝 0) := by
    simpa using tendsto_inv_sqrt_nat.const_mul (|s| ^ 3)
  have h0 : Tendsto (fun n : ℕ => |s| * (Real.sqrt n)⁻¹) atTop (𝓝 0) := by
    simpa using tendsto_inv_sqrt_nat.const_mul |s|
  have h2 : Tendsto (fun n : ℕ => (n : ℝ) * (Real.sinc (s * (Real.sqrt n)⁻¹) - 1) - -(s ^ 2 / 6)) atTop (𝓝 0) := by
    refine squeeze_zero_norm' ?_ h1
    filter_upwards [h0.eventually (gt_mem_nhds one_pos), eventually_gt_atTop 0] with n hn hn0
    have hnR : (0:ℝ) < n := by exact_mod_cast hn0
    have hsq : 0 < Real.sqrt n := Real.sqrt_pos.2 hnR
    have hx : |s * (Real.sqrt n)⁻¹| = |s| * (Real.sqrt n)⁻¹ := by
      rw [abs_mul, abs_of_pos (inv_pos.2 hsq)]
    have h3 := sinc_taylor (x := s * (Real.sqrt n)⁻¹) (by rw [hx]; exact hn.le)
    have h4 : (n : ℝ) * (Real.sinc (s * (Real.sqrt n)⁻¹) - 1) - -(s ^ 2 / 6) =
        n * (Real.sinc (s * (Real.sqrt n)⁻¹) - 1 + (s * (Real.sqrt n)⁻¹) ^ 2 / 6) := by
      rw [mul_pow, inv_pow, Real.sq_sqrt hnR.le]; field_simp; ring
    rw [h4, Real.norm_eq_abs, abs_mul, abs_of_pos hnR]
    refine (mul_le_mul_of_nonneg_left h3 hnR.le).trans (le_of_eq ?_)
    rw [hx, mul_pow, inv_pow]
    have h5 : (n : ℝ) = Real.sqrt n ^ 2 := (Real.sq_sqrt hnR.le).symm
    have h6 : (n : ℝ) * (|s| ^ 3 * (Real.sqrt n ^ 3)⁻¹) = |s| ^ 3 * (Real.sqrt n ^ 2 * (Real.sqrt n ^ 3)⁻¹) := by
      rw [← h5]; ring
    rw [h6]; congr 1; field_simp
  have h7 := h2.add_const (-(s ^ 2 / 6))
  simpa using h7

lemma tendsto_sinc_pow (s κ : ℝ) (a : ℕ) :
    Tendsto (fun n : ℕ => (1 + κ * (Real.sinc (s * (Real.sqrt n)⁻¹) - 1)) ^ (n - a)) atTop
      (𝓝 (Real.exp (-(κ * (s ^ 2 / 6))))) := by
  set g : ℕ → ℝ := fun n => κ * (Real.sinc (s * (Real.sqrt n)⁻¹) - 1) with hg
  have h1 : Tendsto (fun n : ℕ => (n : ℝ) * g n) atTop (𝓝 (-(κ * (s ^ 2 / 6)))) := by
    have h := (tendsto_sinc_quad s).const_mul κ
    have e : κ * -(s ^ 2 / 6) = -(κ * (s ^ 2 / 6)) := by ring
    rw [e] at h
    refine h.congr fun n => ?_
    simp only [hg]; ring
  have h2 := Real.tendsto_one_add_pow_exp_of_tendsto h1
  have h3 : Tendsto (fun n => 1 + g n) atTop (𝓝 1) := by
    have h4 : Tendsto (fun n : ℕ => s * (Real.sqrt n)⁻¹) atTop (𝓝 0) := by
      simpa using tendsto_inv_sqrt_nat.const_mul s
    have h5 := (Real.continuous_sinc.tendsto 0).comp h4
    rw [Real.sinc_zero] at h5
    have h6 := ((h5.sub_const 1).const_mul κ).const_add 1
    simpa using h6
  have h7 : Tendsto (fun n => (1 + g n) ^ n / (1 + g n) ^ a) atTop (𝓝 (Real.exp (-(κ * (s ^ 2 / 6))) / 1 ^ a)) :=
    h2.div (h3.pow a) (by simp)
  rw [one_pow, div_one] at h7
  refine h7.congr' ?_
  filter_upwards [h3.eventually (lt_mem_nhds zero_lt_one), eventually_ge_atTop a] with n hn hna
  have h8 : (1 + g n) ^ n = (1 + g n) ^ (n - a) * (1 + g n) ^ a := by rw [← pow_add, Nat.sub_add_cancel hna]
  rw [h8, mul_div_assoc, div_self (pow_pos hn a).ne', mul_one]

lemma tendsto_bA (a : ℕ) (R C₀ δ τ : ℝ) :
    Tendsto (fun n : ℕ => bA n R C₀ δ (n - a) (τ * (Real.sqrt n)⁻¹)) atTop (𝓝 0) := by
  have h0 : Tendsto (fun n : ℕ => τ * (Real.sqrt n)⁻¹) atTop (𝓝 0) := by
    simpa using tendsto_inv_sqrt_nat.const_mul τ
  have h1 := tendsto_sinc_pow τ (1 / 2) a
  have h2 := tendsto_sinc_pow (τ / 2) 1 a
  have h3 : Tendsto (fun n : ℕ => δ ^ 2 / 2 * (τ * (Real.sqrt n)⁻¹) ^ 2 + R * |τ * (Real.sqrt n)⁻¹| +
      C₀ * |τ * (Real.sqrt n)⁻¹|) atTop (𝓝 0) := by
    have := (((h0.pow 2).const_mul (δ ^ 2 / 2)).add (h0.abs.const_mul R)).add (h0.abs.const_mul C₀)
    simpa using this
  set A := Real.exp (-(1 / 2 * (τ ^ 2 / 6))) with hA
  set D := Real.exp (-(1 * ((τ / 2) ^ 2 / 6))) with hD
  have hDA : D ^ 2 = A := by rw [hA, hD, ← Real.exp_nat_mul]; congr 1; push_cast; ring
  have h4 : Tendsto (fun n : ℕ => Real.sqrt ((1 + 1 / 2 * (Real.sinc (τ * (Real.sqrt n)⁻¹) - 1)) ^ (n - a) -
      2 * D * (1 + 1 * (Real.sinc (τ / 2 * (Real.sqrt n)⁻¹) - 1)) ^ (n - a) + D ^ 2)) atTop (𝓝 0) := by
    have h5 := ((h1.sub (h2.const_mul (2 * D))).add_const (D ^ 2)).sqrt
    have h6 : A - 2 * D * D + D ^ 2 = 0 := by rw [← hDA]; ring
    rw [h6, Real.sqrt_zero] at h5
    exact h5
  have h7 := h3.add h4
  rw [add_zero] at h7
  refine h7.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with n hn
  have hnR : (0:ℝ) < n := by exact_mod_cast hn
  unfold bA
  have e1 : Real.exp (-(n * (τ * (Real.sqrt n)⁻¹) ^ 2 / 24)) = D := by
    rw [hD, mul_pow, inv_pow, Real.sq_sqrt hnR.le]; congr 1; field_simp; ring
  have e2 : τ * (Real.sqrt n)⁻¹ / 2 = τ / 2 * (Real.sqrt n)⁻¹ := by ring
  have e3 : (1 + Real.sinc (τ * (Real.sqrt n)⁻¹)) / 2 = 1 + 1 / 2 * (Real.sinc (τ * (Real.sqrt n)⁻¹) - 1) := by ring
  have e4 : Real.sinc (τ / 2 * (Real.sqrt n)⁻¹) = 1 + 1 * (Real.sinc (τ / 2 * (Real.sqrt n)⁻¹) - 1) := by ring
  rw [e1, e2, e3, ← e4]

lemma continuous_bA (n R C₀ δ : ℝ) (m : ℕ) : Continuous (bA n R C₀ δ m) := by
  unfold bA
  have := Real.continuous_sinc
  fun_prop

/-- The integral which controls the density of states tends to zero. -/
theorem tendsto_dos (a : ℕ) (R C₀ : ℝ) {c δ : ℝ} (hc : 0 < c) (hδ : 0 < δ) :
    Tendsto (fun n : ℕ => ∫⁻ τ : ℝ, ENNReal.ofReal (min (bA n R C₀ δ (n - a) (τ * (Real.sqrt n)⁻¹)) (domF c δ τ)))
      atTop (𝓝 0) := by
  have h := tendsto_lintegral_of_dominated_convergence (μ := (volume : Measure ℝ))
    (F := fun (n : ℕ) τ => ENNReal.ofReal (min (bA n R C₀ δ (n - a) (τ * (Real.sqrt n)⁻¹)) (domF c δ τ)))
    (f := fun _ => 0) (fun τ => ENNReal.ofReal (domF c δ τ))
    (fun n => (((continuous_bA _ _ _ _ _).comp (continuous_id.mul continuous_const)).min
      (continuous_domF c δ)).measurable.ennreal_ofReal)
    (fun n => Eventually.of_forall fun τ => ENNReal.ofReal_le_ofReal (min_le_right _ _))
    (by
      have := (integrable_domF hc hδ).lintegral_lt_top
      exact this.ne)
    (Eventually.of_forall fun τ => by
      have h1 := (tendsto_bA a R C₀ δ τ).min (tendsto_const_nhds (x := domF c δ τ))
      rw [min_eq_left (domF_nonneg c δ τ)] at h1
      have h2 := ENNReal.tendsto_ofReal h1
      simpa using h2)
  simpa using h
end QS
end

/-! ### Part Dos4 -/
section
open MeasureTheory ProbabilityTheory
namespace QS
open QuantumSun
variable {ι : Type*} [Fintype ι] {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ]

/-- The Gaussian density of width `δ`. -/
noncomputable def gG (δ x : ℝ) : ℝ := gaussianPDFReal 0 (Real.toNNReal (δ ^ 2)) x

lemma gG_eq {δ : ℝ} (hδ : 0 < δ) (x : ℝ) :
    gG δ x = 1 / (2 * Real.pi) * (Real.sqrt (2 * Real.pi) / δ * Real.exp (-x ^ 2 / (2 * δ ^ 2))) := by
  unfold gG gaussianPDFReal
  have h1 : ((Real.toNNReal (δ ^ 2) : NNReal) : ℝ) = δ ^ 2 := Real.coe_toNNReal _ (sq_nonneg δ)
  rw [h1, sub_zero, Real.sqrt_mul (by positivity) (δ ^ 2), Real.sqrt_sq hδ.le]
  have hp : 0 < Real.sqrt (2 * Real.pi) := Real.sqrt_pos.2 (by positivity)
  have h2 : Real.sqrt (2 * Real.pi) ^ 2 = 2 * Real.pi := Real.sq_sqrt (by positivity)
  rw [← mul_assoc]; congr 1
  rw [show 1 / (2 * Real.pi) = 1 / Real.sqrt (2 * Real.pi) ^ 2 by rw [h2]]; field_simp

lemma gG_pos {δ : ℝ} (hδ : 0 < δ) (x : ℝ) : 0 < gG δ x := by
  rw [gG_eq hδ]
  have := Real.pi_pos
  positivity

/-- The smoothed density of the levels `E a + S_σ(h)`. -/
noncomputable def dens (δ : ℝ) {K₁ : ℕ} (E : ι → ℝ) (h : Fin K₁ → ℝ) (z : ℝ) : ℝ :=
  ∑ p : ι × Spins K₁, gG δ (E p.1 + spinSum p.2 h + z)

lemma dens_pos [Nonempty ι] {δ : ℝ} (hδ : 0 < δ) {K₁ : ℕ} (E : ι → ℝ) (h : Fin K₁ → ℝ) (z : ℝ) : 0 < dens δ E h z :=
  Finset.sum_pos (fun _ _ => gG_pos hδ _) Finset.univ_nonempty

lemma dens_formula [Nonempty ι] {δ : ℝ} (hδ : 0 < δ) {K₁ : ℕ} (E : ι → ℝ) (h : Fin K₁ → ℝ) (z : ℝ) :
    ((dens δ E h z : ℝ) : ℂ) = ((Fintype.card ι * 2 ^ K₁ / (2 * Real.pi) : ℝ) : ℂ) *
      ∫ t : ℝ, (Real.exp (-(δ ^ 2 / 2 * t ^ 2)) : ℂ) * Complex.exp (Complex.I * (t * z : ℝ)) * chE E t * (Pc t h : ℂ) := by
  have hpi := Real.pi_pos
  set x : ι × Spins K₁ → ℝ := fun p => E p.1 + spinSum p.2 h + z with hx
  set F : ι × Spins K₁ → ℝ → ℂ := fun p t =>
    Complex.exp (Complex.I * x p * t) * Complex.exp (-((δ ^ 2 / 2 : ℝ) : ℂ) * t ^ 2) with hF
  have h1 : ∀ p, ((gG δ (x p) : ℝ) : ℂ) = ((1 / (2 * Real.pi) : ℝ) : ℂ) * ∫ t : ℝ, F p t := fun p => by
    rw [hF]; simp only
    rw [gauss_fourier hδ (x p), ← Complex.ofReal_mul, gG_eq hδ]
  have hint : ∀ p, Integrable (F p) := fun p => by
    refine Integrable.of_integral_ne_zero ?_
    rw [hF]; simp only
    rw [gauss_fourier hδ (x p), Complex.ofReal_ne_zero]
    positivity
  have hcard : (Fintype.card ι : ℂ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have h2 : ∀ t : ℝ, ∑ p, F p t = ((Fintype.card ι * 2 ^ K₁ : ℝ) : ℂ) *
      ((Real.exp (-(δ ^ 2 / 2 * t ^ 2)) : ℂ) * Complex.exp (Complex.I * (t * z : ℝ)) * chE E t * (Pc t h : ℂ)) := fun t => by
    have h3 : ∀ p, F p t = (Real.exp (-(δ ^ 2 / 2 * t ^ 2)) : ℂ) * Complex.exp (Complex.I * (t * z : ℝ)) *
        (Complex.exp (Complex.I * (t * E p.1 : ℝ)) * Complex.exp (Complex.I * (t * spinSum p.2 h : ℝ))) := fun p => by
      rw [hF]; simp only
      rw [Complex.ofReal_exp, ← Complex.exp_add, ← Complex.exp_add, ← Complex.exp_add, ← Complex.exp_add]
      congr 1; rw [hx]; push_cast; ring
    simp only [h3]
    have h4 : ∑ p : ι × Spins K₁, Complex.exp (Complex.I * (t * E p.1 : ℝ)) * Complex.exp (Complex.I * (t * spinSum p.2 h : ℝ)) =
        (∑ a, Complex.exp (Complex.I * (t * E a : ℝ))) * ∑ σ : Spins K₁, Complex.exp (Complex.I * (t * spinSum σ h : ℝ)) := by
      rw [Finset.sum_mul_sum, Fintype.sum_prod_type]
    rw [← Finset.mul_sum, h4, sum_spins_cexp]
    unfold chE Pc
    push_cast
    field_simp
  unfold dens
  rw [Complex.ofReal_sum]
  calc _ = ∑ p, ((1 / (2 * Real.pi) : ℝ) : ℂ) * ∫ t : ℝ, F p t := Finset.sum_congr rfl fun p _ => h1 p
    _ = ((1 / (2 * Real.pi) : ℝ) : ℂ) * ∫ t : ℝ, ∑ p, F p t := by
        rw [← Finset.mul_sum, integral_finset_sum _ fun p _ => hint p]
    _ = _ := by
        simp only [h2]
        rw [MeasureTheory.integral_const_mul, ← mul_assoc, ← Complex.ofReal_mul]
        congr 2; ring

lemma gauss_norm {n : ℝ} (hn : 0 < n) :
    Real.sqrt (2 * Real.pi * n / 12) / (2 * Real.pi) * ∫ t : ℝ, Real.exp (-(n * t ^ 2 / 24)) = 1 := by
  have hpi := Real.pi_pos
  have h1 : ∀ t : ℝ, Real.exp (-(n * t ^ 2 / 24)) = Real.exp (-(n / 24) * t ^ 2) := fun t => by congr 1; ring
  simp only [h1]
  rw [integral_gaussian, div_mul_eq_mul_div, ← Real.sqrt_mul (by positivity)]
  have h2 : 2 * Real.pi * n / 12 * (Real.pi / (n / 24)) = (2 * Real.pi) ^ 2 := by field_simp; ring
  rw [h2, Real.sqrt_sq (by positivity), div_self (by positivity)]

/-- Pointwise estimate of the deviation of the smoothed density of states. -/
lemma dens_dev [Nonempty ι] {δ n : ℝ} (hδ : 0 < δ) (hn : 0 < n) {K₁ : ℕ} (E : ι → ℝ) (h : Fin K₁ → ℝ) (z : ℝ) :
    ENNReal.ofReal |Real.sqrt (2 * Real.pi * n / 12) / (Fintype.card ι * 2 ^ K₁) * dens δ E h z - 1| ≤
      ENNReal.ofReal (Real.sqrt (2 * Real.pi * n / 12) / (2 * Real.pi)) * ∫⁻ t : ℝ, ‖Wt n δ z E h t‖ₑ := by
  have hpi := Real.pi_pos
  have hcard : (0:ℝ) < Fintype.card ι := by exact_mod_cast Fintype.card_pos
  set s := Real.sqrt (2 * Real.pi * n / 12) with hs
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  set G : ℝ → ℂ := fun t => (Real.exp (-(δ ^ 2 / 2 * t ^ 2)) : ℂ) * Complex.exp (Complex.I * (t * z : ℝ)) * chE E t *
    (Pc t h : ℂ) with hG
  have hf := dens_formula hδ E h z
  have hG0 : ∫ t, G t ≠ 0 := fun h0 => by
    rw [h0, mul_zero, Complex.ofReal_eq_zero] at hf
    exact (dens_pos hδ E h z).ne' hf
  have iG : Integrable G := Integrable.of_integral_ne_zero hG0
  have iR : Integrable fun t : ℝ => Real.exp (-(n * t ^ 2 / 24)) := by
    have := integrable_exp_neg_mul_sq (show 0 < n / 24 by positivity)
    refine this.congr (Filter.Eventually.of_forall fun t => ?_)
    simp only; congr 1; ring
  have iC : Integrable fun t : ℝ => (Real.exp (-(n * t ^ 2 / 24)) : ℂ) := iR.ofReal
  have e1 : ∫ t : ℝ, (Real.exp (-(n * t ^ 2 / 24)) : ℂ) = ((∫ t : ℝ, Real.exp (-(n * t ^ 2 / 24)) : ℝ) : ℂ) := integral_ofReal
  have h1 : ((s / (Fintype.card ι * 2 ^ K₁) * dens δ E h z - 1 : ℝ) : ℂ) = ((s / (2 * Real.pi) : ℝ) : ℂ) * ∫ t, Wt n δ z E h t := by
    have h2 : ∫ t, Wt n δ z E h t = (∫ t, G t) - ∫ t : ℝ, (Real.exp (-(n * t ^ 2 / 24)) : ℂ) := integral_sub iG iC
    rw [h2, mul_sub, e1, ← Complex.ofReal_mul, gauss_norm hn, Complex.ofReal_sub, Complex.ofReal_mul, hf, ← mul_assoc,
      ← Complex.ofReal_mul]
    congr 3; field_simp
  have h3 : |s / (Fintype.card ι * 2 ^ K₁) * dens δ E h z - 1| = ‖((s / (2 * Real.pi) : ℝ) : ℂ) * ∫ t, Wt n δ z E h t‖ := by
    rw [← h1, Complex.norm_real, Real.norm_eq_abs]
  rw [h3, ofReal_norm_eq_enorm, enorm_mul]
  gcongr
  · rw [← ofReal_norm_eq_enorm, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
  · exact enorm_integral_le_lintegral_enorm _

lemma measurable_Wt {E : Ω → ι → ℝ} (hE : Measurable E) (n δ z : ℝ) (K₁ : ℕ) :
    Measurable fun p : (Ω × (Fin K₁ → ℝ)) × ℝ => ‖Wt n δ z (E p.1.1) p.1.2 p.2‖ₑ := by
  have hEa : ∀ a, Measurable fun p : (Ω × (Fin K₁ → ℝ)) × ℝ => E p.1.1 a := fun a =>
    (measurable_pi_apply a).comp (hE.comp (measurable_fst.comp measurable_fst))
  have hh : ∀ s, Measurable fun p : (Ω × (Fin K₁ → ℝ)) × ℝ => p.1.2 s := fun s =>
    (measurable_pi_apply s).comp (measurable_snd.comp measurable_fst)
  unfold Wt chE Pc
  refine Measurable.enorm ?_
  fun_prop

lemma measurable_bB (n δ : ℝ) (K₁ : ℕ) : Measurable (bB n δ K₁) := by
  unfold bB mt; fun_prop

lemma swap_bound {X : Type*} [MeasurableSpace X] {ν : Measure X} [IsProbabilityMeasure ν] {V : (Ω × X) → ℝ → ENNReal}
    (hm : Measurable (Function.uncurry V)) {H : ℝ → ENNReal} (hb : ∀ t, ∫⁻ ω, ∫⁻ h, V (ω, h) t ∂ν ∂μ ≤ H t) (q : ENNReal) :
    ∫⁻ ω, ∫⁻ h, (q * ∫⁻ t : ℝ, V (ω, h) t) ∂ν ∂μ ≤ q * ∫⁻ t : ℝ, H t := by
  have m1 : Measurable fun p : Ω × X => ∫⁻ t : ℝ, V p t := hm.lintegral_prod_right'
  have hsw : ∫⁻ p, (∫⁻ t : ℝ, V p t) ∂(μ.prod ν) = ∫⁻ t : ℝ, (∫⁻ p, V p t ∂(μ.prod ν)) :=
    lintegral_lintegral_swap hm.aemeasurable
  calc _ = q * ∫⁻ p, (∫⁻ t : ℝ, V p t) ∂(μ.prod ν) := by
        rw [← lintegral_const_mul _ m1, lintegral_prod _ (m1.const_mul _).aemeasurable]
    _ ≤ _ := by
        rw [hsw]
        refine mul_le_mul_right (lintegral_mono fun t => ?_) _
        have m2 : Measurable fun p : Ω × X => V p t := hm.comp measurable_prodMk_right
        rw [lintegral_prod _ m2.aemeasurable]
        exact hb t

lemma mean_dens1 [Nonempty ι] {r K₁ : ℕ} {E : Ω → ι → ℝ} (hE : Measurable E) {Hf : Ω → Fin r → ℝ} (hHf : Measurable Hf)
    (hlaw : μ.map Hf = piU r) {C₀ : ℝ} (hC : 0 ≤ C₀)
    (hchar : ∀ᵐ ω ∂μ, ∀ t, ‖chE (E ω) t - (Pc t (Hf ω) : ℂ)‖ ≤ C₀ * |t|)
    {n δ z R : ℝ} (hn : 0 < n) (hδ : 0 < δ) (hz : |z| ≤ R) :
    ∫⁻ ω, ∫⁻ h : Fin K₁ → ℝ, ENNReal.ofReal |Real.sqrt (2 * Real.pi * n / 12) / (Fintype.card ι * 2 ^ K₁) *
        dens δ (E ω) h z - 1| ∂piU K₁ ∂μ ≤
      ENNReal.ofReal (Real.sqrt (2 * Real.pi * n / 12) / (2 * Real.pi)) *
        ∫⁻ t : ℝ, ENNReal.ofReal (min (bA n R C₀ δ (r + K₁) t) (bB n δ K₁ t)) :=
  (lintegral_mono fun ω => lintegral_mono fun h => dens_dev hδ hn (E ω) h z).trans
    (swap_bound (V := fun p t => ‖Wt n δ z (E p.1) p.2 t‖ₑ) (measurable_Wt hE n δ z K₁)
      (fun t => mean_Wt (K₁ := K₁) (E := E) (δ := δ) hHf hlaw hC hn.le hz t (hchar.mono fun ω h => h t)) _)

lemma mean_dens2 {n δ R C₀ c : ℝ} {m K₁ : ℕ} (hn : 0 < n) (hc : 0 < c) (hK : c * n ≤ K₁) :
    ENNReal.ofReal (Real.sqrt (2 * Real.pi * n / 12) / (2 * Real.pi)) *
        ∫⁻ t : ℝ, ENNReal.ofReal (min (bA n R C₀ δ m t) (bB n δ K₁ t)) ≤
      ENNReal.ofReal (Real.sqrt (2 * Real.pi / 12) / (2 * Real.pi)) *
        ∫⁻ τ : ℝ, ENNReal.ofReal (min (bA n R C₀ δ m (τ * (Real.sqrt n)⁻¹)) (domF c δ τ)) := by
  have hpi := Real.pi_pos
  have hsn : 0 < Real.sqrt n := Real.sqrt_pos.2 hn
  set H : ℝ → ENNReal := fun t => ENNReal.ofReal (min (bA n R C₀ δ m t) (bB n δ K₁ t)) with hH
  have hHm : Measurable H := ((continuous_bA _ _ _ _ _).measurable.min (measurable_bB _ _ _)).ennreal_ofReal
  have h1 := lintegral_comp_affine hHm (inv_ne_zero hsn.ne') 0
  have h2 : ∀ τ : ℝ, H (0 + (Real.sqrt n)⁻¹ * τ) = H (τ * (Real.sqrt n)⁻¹) := fun τ => by rw [zero_add, mul_comm]
  simp only [h2] at h1
  have h3 : ENNReal.ofReal (Real.sqrt (2 * Real.pi * n / 12) / (2 * Real.pi)) * ∫⁻ t : ℝ, H t =
      ENNReal.ofReal (Real.sqrt (2 * Real.pi / 12) / (2 * Real.pi)) * ∫⁻ τ : ℝ, H (τ * (Real.sqrt n)⁻¹) := by
    rw [h1, inv_inv, abs_of_pos hsn, ← mul_assoc, ← ENNReal.ofReal_mul (by positivity)]
    congr 2
    rw [show 2 * Real.pi * n / 12 = 2 * Real.pi / 12 * n by ring, Real.sqrt_mul (by positivity)]
    ring
  rw [h3]
  refine mul_le_mul_right (lintegral_mono fun τ => ?_) _
  have h4 : bB n δ K₁ (τ * (Real.sqrt n)⁻¹) ≤ domF c δ τ := bB_le hn hc hK τ
  exact ENNReal.ofReal_le_ofReal (min_le_min_left _ h4)

/-- Mean deviation of the smoothed density of states. -/
theorem mean_dens [Nonempty ι] {r K₁ : ℕ} {E : Ω → ι → ℝ} (hE : Measurable E) {Hf : Ω → Fin r → ℝ} (hHf : Measurable Hf)
    (hlaw : μ.map Hf = piU r) {C₀ : ℝ} (hC : 0 ≤ C₀)
    (hchar : ∀ᵐ ω ∂μ, ∀ t, ‖chE (E ω) t - (Pc t (Hf ω) : ℂ)‖ ≤ C₀ * |t|)
    {n δ z R c : ℝ} (hn : 0 < n) (hδ : 0 < δ) (hc : 0 < c) (hz : |z| ≤ R) (hK : c * n ≤ K₁) :
    ∫⁻ ω, ∫⁻ h : Fin K₁ → ℝ, ENNReal.ofReal |Real.sqrt (2 * Real.pi * n / 12) / (Fintype.card ι * 2 ^ K₁) *
        dens δ (E ω) h z - 1| ∂piU K₁ ∂μ ≤
      ENNReal.ofReal (Real.sqrt (2 * Real.pi / 12) / (2 * Real.pi)) *
        ∫⁻ τ : ℝ, ENNReal.ofReal (min (bA n R C₀ δ (r + K₁) (τ * (Real.sqrt n)⁻¹)) (domF c δ τ)) :=
  (mean_dens1 hE hHf hlaw hC hchar hn hδ hz).trans (mean_dens2 hn hc hK)
end QS
end

/-! ### Part PL1 -/
section
open MeasureTheory ProbabilityTheory
namespace QS
open QuantumSun

section fin
variable {A : Type*} [DecidableEq A]
lemma one_sub_prod_le (S : Finset A) (u : A → ℝ) (hu : ∀ p, 0 ≤ u p ∧ u p ≤ 1) :
    1 - ∏ p ∈ S, (1 - u p) ≤ ∑ p ∈ S, u p := by
  induction S using Finset.induction_on with
  | empty => simp
  | insert a S ha ih =>
    rw [Finset.prod_insert ha, Finset.sum_insert ha]
    have h1 : ∏ p ∈ S, (1 - u p) ≤ 1 := Finset.prod_le_one₀ (fun p _ => by linarith [(hu p).2]) fun p _ => by linarith [(hu p).1]
    have h2 := mul_le_mul_of_nonneg_left h1 (hu a).1
    nlinarith

lemma sum_le_one_sub_prod (S : Finset A) (u : A → ℝ) (hu : ∀ p, 0 ≤ u p ∧ u p ≤ 1) :
    ∑ p ∈ S, u p ≤ 1 - ∏ p ∈ S, (1 - u p) + ∑ p ∈ S, ∑ q ∈ S, (if p = q then 0 else u p * u q) := by
  induction S using Finset.induction_on with
  | empty => simp
  | insert a S ha ih =>
    have h1 := one_sub_prod_le S u hu
    have h0 : 0 ≤ ∑ p ∈ S, u p := Finset.sum_nonneg fun p _ => (hu p).1
    have h2 := mul_le_mul_of_nonneg_left h1 (hu a).1
    have h3 : ∑ p ∈ insert a S, ∑ q ∈ insert a S, (if p = q then 0 else u p * u q) =
        ∑ p ∈ S, ∑ q ∈ S, (if p = q then 0 else u p * u q) + 2 * (u a * ∑ p ∈ S, u p) := by
      rw [Finset.sum_insert ha, Finset.sum_insert ha]
      have e1 : ∑ q ∈ S, (if a = q then 0 else u a * u q) = u a * ∑ p ∈ S, u p := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun q hq => ?_
        rw [ite_eq_right fun h : a = q => ha (h ▸ hq)]
      have e2 : ∑ p ∈ S, ∑ q ∈ insert a S, (if p = q then 0 else u p * u q) =
          u a * ∑ p ∈ S, u p + ∑ p ∈ S, ∑ q ∈ S, (if p = q then 0 else u p * u q) := by
        rw [Finset.mul_sum, ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun p hp => ?_
        rw [Finset.sum_insert ha, ite_eq_right fun h : p = a => ha (h ▸ hp), mul_comm]
      rw [e1, e2]; simp; ring
    rw [h3, Finset.prod_insert ha, Finset.sum_insert ha]
    have h4 : 0 ≤ u a * ∑ p ∈ S, u p := mul_nonneg (hu a).1 h0
    nlinarith
end fin

variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K₁ j : ℕ}

/-- The levels seen by one pair `{σ, -σ}` of outer configurations. -/
noncomputable def ep (E : ι → ℝ) (h' : Fin K₁ → ℝ) (x : ℝ) (p : (ι × Spins K₁) × Bool) : ℝ :=
  E p.1.1 + spinSum p.1.2 h' + eb p.2 * x

/-- Probability-like occupation function. -/
noncomputable def Bf (u : ℝ → ℝ) (E : ι → ℝ) (h' : Fin K₁ → ℝ) (x : ℝ) : ENNReal :=
  ENNReal.ofReal (1 - ∏ p, (1 - u (ep E h' x p)))
/-- Number of levels, smoothed by `u`. -/
noncomputable def Ff (u : ℝ → ℝ) (E : ι → ℝ) (h' : Fin K₁ → ℝ) (x : ℝ) : ENNReal := ∑ p, ENNReal.ofReal (u (ep E h' x p))
/-- Number of pairs of levels. -/
noncomputable def Pf (u : ℝ → ℝ) (E : ι → ℝ) (h' : Fin K₁ → ℝ) (x : ℝ) : ENNReal :=
  ∑ p, ∑ q, (if p = q then 0 else ENNReal.ofReal (u (ep E h' x p) * u (ep E h' x q)))

variable {u : ℝ → ℝ}

lemma Bf_le_Ff (hu : ∀ y, 0 ≤ u y ∧ u y ≤ 1) (E : ι → ℝ) (h' : Fin K₁ → ℝ) (x : ℝ) : Bf u E h' x ≤ Ff u E h' x := by
  unfold Bf Ff
  rw [← ENNReal.ofReal_sum_of_nonneg fun p _ => (hu _).1]
  exact ENNReal.ofReal_le_ofReal (one_sub_prod_le _ _ fun p => hu _)

lemma Ff_le (hu : ∀ y, 0 ≤ u y ∧ u y ≤ 1) (E : ι → ℝ) (h' : Fin K₁ → ℝ) (x : ℝ) : Ff u E h' x ≤ Bf u E h' x + Pf u E h' x := by
  unfold Bf Ff Pf
  have h0 : ∀ p q : (ι × Spins K₁) × Bool, 0 ≤ (if p = q then 0 else u (ep E h' x p) * u (ep E h' x q)) := fun p q => by
    split_ifs
    · exact le_rfl
    · exact mul_nonneg (hu _).1 (hu _).1
  have h1 : ∏ p, (1 - u (ep E h' x p)) ≤ 1 :=
    Finset.prod_le_one₀ (fun p _ => by linarith [(hu (ep E h' x p)).2]) fun p _ => by linarith [(hu (ep E h' x p)).1]
  have h2 : ∑ p, ∑ q, (if p = q then 0 else ENNReal.ofReal (u (ep E h' x p) * u (ep E h' x q))) =
      ENNReal.ofReal (∑ p, ∑ q, (if p = q then 0 else u (ep E h' x p) * u (ep E h' x q))) := by
    rw [ENNReal.ofReal_sum_of_nonneg fun p _ => Finset.sum_nonneg fun q _ => h0 p q]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [ENNReal.ofReal_sum_of_nonneg fun q _ => h0 p q]
    refine Finset.sum_congr rfl fun q _ => ?_
    split_ifs <;> simp
  rw [h2, ← ENNReal.ofReal_sum_of_nonneg fun p _ => (hu _).1,
    ← ENNReal.ofReal_add (by linarith) (Finset.sum_nonneg fun p _ => Finset.sum_nonneg fun q _ => h0 p q)]
  exact ENNReal.ofReal_le_ofReal (sum_le_one_sub_prod _ _ fun p => hu _)

lemma Bf_le_one (hu : ∀ y, 0 ≤ u y ∧ u y ≤ 1) (E : ι → ℝ) (h' : Fin K₁ → ℝ) (x : ℝ) : Bf u E h' x ≤ 1 := by
  unfold Bf
  rw [← ENNReal.ofReal_one]
  refine ENNReal.ofReal_le_ofReal ?_
  have : 0 ≤ ∏ p, (1 - u (ep E h' x p)) := Finset.prod_nonneg fun p _ => by linarith [(hu (ep E h' x p)).2]
  linarith

variable {Ω : Type*} [MeasurableSpace Ω]

omit [Fintype ι] [DecidableEq ι] in
lemma measurable_ep {E : Ω → ι → ℝ} (hE : Measurable E) (p : (ι × Spins K₁) × Bool) :
    Measurable fun q : (Ω × (Fin K₁ → ℝ)) × ℝ => ep (E q.1.1) q.1.2 q.2 p := by
  unfold ep
  have h1 : Measurable fun q : (Ω × (Fin K₁ → ℝ)) × ℝ => E q.1.1 p.1.1 :=
    (measurable_pi_apply p.1.1).comp (hE.comp (measurable_fst.comp measurable_fst))
  have h2 : Measurable fun q : (Ω × (Fin K₁ → ℝ)) × ℝ => spinSum p.1.2 q.1.2 :=
    (measurable_spinSum p.1.2).comp (measurable_snd.comp measurable_fst)
  exact (h1.add h2).add (measurable_snd.const_mul _)

lemma measurable_Bf (hum : Measurable u) {E : Ω → ι → ℝ} (hE : Measurable E) :
    Measurable fun q : (Ω × (Fin K₁ → ℝ)) × ℝ => Bf u (E q.1.1) q.1.2 q.2 := by
  unfold Bf
  refine Measurable.ennreal_ofReal (measurable_const.sub (Finset.measurable_fun_prod _ fun p _ => ?_))
  exact measurable_const.sub (hum.comp (measurable_ep hE p))

lemma measurable_Ff (hum : Measurable u) {E : Ω → ι → ℝ} (hE : Measurable E) :
    Measurable fun q : (Ω × (Fin K₁ → ℝ)) × ℝ => Ff u (E q.1.1) q.1.2 q.2 := by
  unfold Ff
  exact Finset.measurable_fun_sum _ fun p _ => (hum.comp (measurable_ep hE p)).ennreal_ofReal

lemma measurable_Pf (hum : Measurable u) {E : Ω → ι → ℝ} (hE : Measurable E) :
    Measurable fun q : (Ω × (Fin K₁ → ℝ)) × ℝ => Pf u (E q.1.1) q.1.2 q.2 := by
  unfold Pf
  refine Finset.measurable_fun_sum _ fun p _ => Finset.measurable_fun_sum _ fun q _ => ?_
  by_cases h : p = q
  · simp only [h, if_true]; exact measurable_const
  · simp only [h, if_false]
    exact ((hum.comp (measurable_ep hE p)).mul (hum.comp (measurable_ep hE q))).ennreal_ofReal

/-- The product over outer configurations is the exponential of the sum over all levels. -/
lemma prod_Bf {φ : ℝ → ℝ} {w : ℝ} (E : ι → ℝ) (h' : Fin K₁ → ℝ) (h : Fin (j + 1) → ℝ)
    (hu : ∀ y, 0 ≤ 1 - Real.exp (-φ (y / w)) ∧ 1 - Real.exp (-φ (y / w)) ≤ 1) :
    ∏ σ ∈ Sp j, (1 - (Bf (fun y => 1 - Real.exp (-φ (y / w))) E h' (spinSum σ h)).toReal) =
      Real.exp (-∑ c : ι × Spins (K₁ + (j + 1)), φ ((E c.1 + spinSum c.2 (Fin.append h' h)) / w)) := by
  have h1 : ∀ x, 1 - (Bf (fun y => 1 - Real.exp (-φ (y / w))) E h' x).toReal =
      Real.exp (-∑ i : ι × Spins K₁, (φ ((E i.1 + spinSum i.2 h' + x) / w) + φ ((E i.1 + spinSum i.2 h' + -x) / w))) := fun x => by
    unfold Bf
    have h0 : ∏ p, (1 - (1 - Real.exp (-φ (ep E h' x p / w)))) ≤ 1 :=
      Finset.prod_le_one₀ (fun p _ => by linarith [(hu (ep E h' x p)).2]) fun p _ => by linarith [(hu (ep E h' x p)).1]
    rw [ENNReal.toReal_ofReal (by linarith), sub_sub_cancel]
    simp only [sub_sub_cancel]
    rw [← Real.exp_sum, Finset.sum_neg_distrib, Fintype.sum_prod_type]
    congr 2
    refine Finset.sum_congr rfl fun i _ => ?_
    simp [ep, eb]
  simp only [h1]
  rw [← Real.exp_sum, Finset.sum_neg_distrib, Finset.sum_comm]
  congr 2
  have h2 : ∑ c : ι × Spins (K₁ + (j + 1)), φ ((E c.1 + spinSum c.2 (Fin.append h' h)) / w) =
      ∑ i : ι × Spins K₁, ∑ σ : Spins (j + 1), φ ((E i.1 + spinSum i.2 h' + spinSum σ h) / w) := by
    rw [← Fintype.sum_prod_type (f := fun q : (ι × Spins K₁) × Spins (j + 1) =>
      φ ((E q.1.1 + spinSum q.1.2 h' + spinSum q.2 h) / w))]
    refine Fintype.sum_equiv (splitE ι K₁ (j + 1)) _ _ fun c => ?_
    have h3 : c = (splitE ι K₁ (j + 1)).symm (splitE ι K₁ (j + 1) c) := by simp
    nth_rewrite 1 2 [h3]
    generalize splitE ι K₁ (j + 1) c = q
    simp only [splitE, Equiv.coe_fn_symm_mk, spinSum_append]
    congr 2; ring
  rw [h2]
  refine Finset.sum_congr rfl fun i _ => ?_
  exact (sum_spins_pairs j (fun x => φ ((E i.1 + spinSum i.2 h' + x) / w)) h).symm
end QS
end

/-! ### Part PL2 -/
section
open MeasureTheory ProbabilityTheory
namespace QS
open QuantumSun

/-- The Gaussian smoothing measure. -/
noncomputable def gm (δ : ℝ) : Measure ℝ := gaussianReal 0 (Real.toNNReal (δ ^ 2))
instance gm_prob (δ : ℝ) : IsProbabilityMeasure (gm δ) := by unfold gm; infer_instance

lemma mom_gm {δ : ℝ} (hδ : 0 ≤ δ) : mom (gm δ) ≤ ENNReal.ofReal δ := by
  have h2 : MemLp (id : ℝ → ℝ) 2 (gm δ) := memLp_id_gaussianReal' 2 (by simp)
  have i1 : Integrable (id : ℝ → ℝ) (gm δ) := h2.integrable (by norm_num)
  have i2 : Integrable (fun x : ℝ => id x ^ 2) (gm δ) := h2.integrable_sq
  have h3 : ∫ x : ℝ, id x ^ 2 ∂(gm δ) = δ ^ 2 := by
    have h4 : Var[id; gm δ] = (Real.toNNReal (δ ^ 2) : ℝ) := variance_id_gaussianReal
    rw [variance_of_integral_eq_zero measurable_id.aemeasurable (by
      have : ∫ x, x ∂(gm δ) = 0 := integral_id_gaussianReal
      exact this), Real.coe_toNNReal _ (sq_nonneg δ)] at h4
    exact h4
  have h5 := integral_abs_le_sqrt i1 i2
  rw [h3, Real.sqrt_sq hδ] at h5
  unfold mom
  have h6 : ∫⁻ x, ENNReal.ofReal |x| ∂(gm δ) = ENNReal.ofReal (∫ x, |x| ∂(gm δ)) :=
    (ofReal_integral_eq_lintegral_ofReal i1.abs (Filter.Eventually.of_forall fun x => abs_nonneg _)).symm
  rw [h6]
  exact ENNReal.ofReal_le_ofReal h5

lemma measurable_gG (δ : ℝ) : Measurable (gG δ) := measurable_gaussianPDFReal _ _

lemma gG_neg (δ x : ℝ) : gG δ (-x) = gG δ x := by
  unfold gG gaussianPDFReal; simp

lemma lintegral_gm {δ : ℝ} (hδ : 0 < δ) {F : ℝ → ENNReal} (hF : Measurable F) :
    ∫⁻ x, F x ∂gm δ = ∫⁻ x, ENNReal.ofReal (gG δ x) * F x := by
  have hv : Real.toNNReal (δ ^ 2) ≠ 0 := by
    rw [ne_eq, Real.toNNReal_eq_zero, not_le]; positivity
  unfold gm
  rw [gaussianReal_of_var_ne_zero _ hv, lintegral_withDensity_eq_lintegral_mul _ (measurable_gaussianPDF _ _) hF]
  rfl

/-- One level. -/
lemma smooth_single {δ w : ℝ} (hδ : 0 < δ) (hw : 0 < w) {f : ℝ → ℝ} (hf : Measurable f) (e y : ℝ) (b : Bool) :
    ∫⁻ x, ENNReal.ofReal (f ((e + eb b * (y + x)) / w)) ∂gm δ =
      ∫⁻ s, ENNReal.ofReal (f s) * ENNReal.ofReal (w * gG δ (e + (eb b * y - w * s))) := by
  have hb : eb b * eb b = 1 := eb_sq b
  have hb0 : eb b ≠ 0 := fun h => by rw [h] at hb; simp at hb
  have hbabs : |eb b| = 1 := by cases b <;> simp [eb]
  have hm1 : Measurable fun x : ℝ => ENNReal.ofReal (f ((e + eb b * (y + x)) / w)) := by
    refine (hf.comp ?_).ennreal_ofReal; fun_prop
  rw [lintegral_gm hδ hm1]
  set F : ℝ → ENNReal := fun x => ENNReal.ofReal (gG δ x) * ENNReal.ofReal (f ((e + eb b * (y + x)) / w)) with hF
  have hFm : Measurable F := (measurable_gG δ).ennreal_ofReal.mul hm1
  have hc : eb b * w ≠ 0 := mul_ne_zero hb0 hw.ne'
  have h1 := lintegral_comp_affine hFm hc (-(eb b * e) - y)
  have h2 : |(eb b * w)⁻¹| = w⁻¹ := by rw [abs_inv, abs_mul, hbabs, one_mul, abs_of_pos hw]
  rw [h2] at h1
  have h3 : ∫⁻ x, F x = ENNReal.ofReal w * ∫⁻ s, F (-(eb b * e) - y + eb b * w * s) := by
    rw [h1, ← mul_assoc, ← ENNReal.ofReal_mul hw.le, mul_inv_cancel₀ hw.ne', ENNReal.ofReal_one, one_mul]
  have hm2 : Measurable fun s : ℝ => F (-(eb b * e) - y + eb b * w * s) := hFm.comp (by fun_prop)
  rw [h3, ← lintegral_const_mul _ hm2]
  refine lintegral_congr fun s => ?_
  simp only [hF]
  have h4 : (e + eb b * (y + (-(eb b * e) - y + eb b * w * s))) / w = s := by
    have : e + eb b * (y + (-(eb b * e) - y + eb b * w * s)) = e - eb b * eb b * e + eb b * eb b * (w * s) := by ring
    rw [this, hb]; field_simp; ring
  have h5 : gG δ (-(eb b * e) - y + eb b * w * s) = gG δ (e + (eb b * y - w * s)) := by
    cases b
    · congr 1; simp [eb]; ring
    · rw [← gG_neg]; congr 1; simp [eb]; ring
  rw [h4, h5, ← mul_assoc, ← ENNReal.ofReal_mul hw.le, mul_comm]

variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K₁ j : ℕ}

/-- Smoothed number of levels in terms of the smoothed density of states. -/
lemma smooth_Ff {δ w : ℝ} (hδ : 0 < δ) (hw : 0 < w) {f : ℝ → ℝ} (hf : Measurable f) (E : ι → ℝ) (h' : Fin K₁ → ℝ) (y : ℝ) :
    sm (gm δ) (Ff (fun y => f (y / w)) E h') y = ∫⁻ s, ENNReal.ofReal (f s) *
      (ENNReal.ofReal (w * dens δ E h' (y - w * s)) + ENNReal.ofReal (w * dens δ E h' (-y - w * s))) := by
  unfold sm Ff
  have hm : ∀ p : (ι × Spins K₁) × Bool, Measurable fun x : ℝ => ENNReal.ofReal (f (ep E h' (y + x) p / w)) := fun p => by
    unfold ep; refine (hf.comp ?_).ennreal_ofReal; fun_prop
  have hd : ∀ z, ENNReal.ofReal (w * dens δ E h' z) = ∑ i : ι × Spins K₁, ENNReal.ofReal (w * gG δ (E i.1 + spinSum i.2 h' + z)) :=
    fun z => by
      unfold dens
      rw [Finset.mul_sum, ENNReal.ofReal_sum_of_nonneg fun i _ => mul_nonneg hw.le (gG_pos hδ _).le]
  have hm2 : ∀ (i : ι × Spins K₁) (b : Bool), Measurable fun s : ℝ =>
      ENNReal.ofReal (f s) * ENNReal.ofReal (w * gG δ (E i.1 + spinSum i.2 h' + (eb b * y - w * s))) := fun i b => by
    refine hf.ennreal_ofReal.mul (Measurable.ennreal_ofReal (((measurable_gG δ).comp ?_).const_mul _)); fun_prop
  calc _ = ∑ p : (ι × Spins K₁) × Bool, ∫⁻ x, ENNReal.ofReal (f (ep E h' (y + x) p / w)) ∂gm δ :=
        lintegral_finset_sum _ fun p _ => hm p
    _ = ∑ p : (ι × Spins K₁) × Bool, ∫⁻ s, ENNReal.ofReal (f s) *
          ENNReal.ofReal (w * gG δ (E p.1.1 + spinSum p.1.2 h' + (eb p.2 * y - w * s))) :=
        Finset.sum_congr rfl fun p _ => smooth_single hδ hw hf _ y p.2
    _ = ∫⁻ s, ∑ p : (ι × Spins K₁) × Bool, ENNReal.ofReal (f s) *
          ENNReal.ofReal (w * gG δ (E p.1.1 + spinSum p.1.2 h' + (eb p.2 * y - w * s))) :=
        (lintegral_finset_sum _ fun p _ => hm2 p.1 p.2).symm
    _ = _ := by
        refine lintegral_congr fun s => ?_
        rw [hd, hd, ← Finset.mul_sum, Fintype.sum_prod_type, ← Finset.sum_add_distrib]
        congr 1
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [Fintype.sum_bool]; simp [eb]

/-- Comparison of the smoothed number of levels with its mean. -/
lemma smooth_Ff_close {δ w κ q : ℝ} (hδ : 0 < δ) (hw : 0 < w) (hκ : 0 ≤ κ) {f : ℝ → ℝ} (hf : Measurable f)
    (E : ι → ℝ) (h' : Fin K₁ → ℝ) (hq : ∀ z, w * dens δ E h' z = κ * (q * dens δ E h' z)) (y : ℝ) :
    let Δ := ∫⁻ s, ENNReal.ofReal (f s) * (ENNReal.ofReal κ * ENNReal.ofReal |q * dens δ E h' (y - w * s) - 1| +
      ENNReal.ofReal κ * ENNReal.ofReal |q * dens δ E h' (-y - w * s) - 1|)
    let M := ∫⁻ s, ENNReal.ofReal (f s) * (ENNReal.ofReal κ + ENNReal.ofReal κ)
    sm (gm δ) (Ff (fun y => f (y / w)) E h') y ≤ M + Δ ∧ M ≤ sm (gm δ) (Ff (fun y => f (y / w)) E h') y + Δ := by
  intro Δ M
  rw [smooth_Ff hδ hw hf]
  have m1 : Measurable fun s => ENNReal.ofReal (f s) * (ENNReal.ofReal κ + ENNReal.ofReal κ) := hf.ennreal_ofReal.mul_const _
  have hdm : ∀ z : ℝ, Measurable fun s : ℝ => dens δ E h' (z - w * s) := fun z => by
    unfold dens
    refine Finset.measurable_fun_sum _ fun i _ => (measurable_gG δ).comp ?_; fun_prop
  have m2 : Measurable fun s => ENNReal.ofReal (f s) *
      (ENNReal.ofReal (w * dens δ E h' (y - w * s)) + ENNReal.ofReal (w * dens δ E h' (-y - w * s))) :=
    hf.ennreal_ofReal.mul ((((hdm y).const_mul _).ennreal_ofReal).add (((hdm (-y)).const_mul _).ennreal_ofReal))
  have k1 : ∀ z, ENNReal.ofReal (w * dens δ E h' z) ≤ ENNReal.ofReal κ + ENNReal.ofReal κ * ENNReal.ofReal |q * dens δ E h' z - 1| :=
    fun z => by
      rw [← ENNReal.ofReal_mul hκ, ← ENNReal.ofReal_add hκ (by positivity), hq z]
      refine ENNReal.ofReal_le_ofReal ?_
      have := mul_le_mul_of_nonneg_left (le_abs_self (q * dens δ E h' z - 1)) hκ
      linarith
  have k2 : ∀ z, ENNReal.ofReal κ ≤ ENNReal.ofReal (w * dens δ E h' z) + ENNReal.ofReal κ * ENNReal.ofReal |q * dens δ E h' z - 1| :=
    fun z => by
      have hd0 : 0 ≤ w * dens δ E h' z := mul_nonneg hw.le (Finset.sum_nonneg fun _ _ => (gG_pos hδ _).le)
      rw [← ENNReal.ofReal_mul hκ, ← ENNReal.ofReal_add hd0 (by positivity), hq z]
      refine ENNReal.ofReal_le_ofReal ?_
      have := mul_le_mul_of_nonneg_left (neg_abs_le (q * dens δ E h' z - 1)) hκ
      linarith
  constructor
  · rw [← lintegral_add_left m1]
    refine lintegral_mono fun s => ?_
    rw [← mul_add]
    refine mul_le_mul_right ((add_le_add (k1 (y - w * s)) (k1 (-y - w * s))).trans (le_of_eq ?_)) _
    ring
  · rw [← lintegral_add_left m2]
    refine lintegral_mono fun s => ?_
    rw [← mul_add]
    refine mul_le_mul_right ((add_le_add (k2 (y - w * s)) (k2 (-y - w * s))).trans (le_of_eq ?_)) _
    ring
end QS
end

/-! ### Part PL3 -/
section
open MeasureTheory ProbabilityTheory
namespace QS
open QuantumSun

lemma mean_Delta {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsProbabilityMeasure P] {Dv : Ω → ℝ → ENNReal}
    (hDv : Measurable (Function.uncurry Dv)) {ε κ : ENNReal} {w R y : ℝ} (hw : 0 ≤ w) {f : ℝ → ℝ} (hf : Measurable f)
    (hf0 : ∀ s, R < |s| → f s = 0) (hb : ∀ z, |z| ≤ |y| + w * R → ∫⁻ ω, Dv ω z ∂P ≤ ε) :
    ∫⁻ ω, (∫⁻ s, ENNReal.ofReal (f s) * (κ * Dv ω (y - w * s) + κ * Dv ω (-y - w * s))) ∂P ≤
      ∫⁻ s, ENNReal.ofReal (f s) * (κ * ε + κ * ε) := by
  have hm1 : ∀ z : ℝ, Measurable fun p : Ω × ℝ => Dv p.1 (z - w * p.2) := fun z =>
    hDv.comp (measurable_fst.prodMk ((measurable_const : Measurable fun _ : Ω × ℝ => z).sub (measurable_snd.const_mul w)))
  have hm : Measurable fun p : Ω × ℝ => ENNReal.ofReal (f p.2) * (κ * Dv p.1 (y - w * p.2) + κ * Dv p.1 (-y - w * p.2)) :=
    (hf.comp measurable_snd).ennreal_ofReal.mul (((hm1 y).const_mul _).add ((hm1 (-y)).const_mul _))
  have hz : ∀ z : ℝ, Measurable fun ω => Dv ω z := fun z => hDv.comp measurable_prodMk_right
  rw [lintegral_lintegral_swap hm.aemeasurable]
  refine lintegral_mono fun s => ?_
  by_cases hs : R < |s|
  · simp [hf0 s hs]
  · have hs' := not_lt.1 hs
    have hws : |w * s| ≤ w * R := by rw [abs_mul, abs_of_nonneg hw]; exact mul_le_mul_of_nonneg_left hs' hw
    have m1 : Measurable fun ω => κ * Dv ω (y - w * s) := (hz _).const_mul _
    have m2 : Measurable fun ω => κ * Dv ω (-y - w * s) := (hz _).const_mul _
    have m3 : Measurable fun ω => κ * Dv ω (y - w * s) + κ * Dv ω (-y - w * s) := m1.add m2
    rw [lintegral_const_mul _ m3, lintegral_add_left m1, lintegral_const_mul _ (hz _), lintegral_const_mul _ (hz _)]
    refine mul_le_mul_right (add_le_add (mul_le_mul_right (hb _ ?_) _) (mul_le_mul_right (hb _ ?_) _)) _
    · exact (abs_sub _ _).trans (by linarith)
    · exact (abs_sub _ _).trans (by rw [abs_neg]; linarith)

variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K₁ j : ℕ}

omit [Fintype ι] [DecidableEq ι] in
lemma abs_ep (E : ι → ℝ) (h' : Fin K₁ → ℝ) (h : Fin (j + 1) → ℝ) (σ : Spins (j + 1)) (x : ℝ) (p : (ι × Bool) × Spins K₁) :
    |ep E h' (spinSum σ h + x) (dblE ι K₁ p)| = |lev E x σ p (Fin.append h' h)| := by
  obtain ⟨⟨a, b⟩, ρ⟩ := p
  unfold ep lev
  simp only [dblE, Equiv.coe_fn_mk, spinSum_append]
  cases b
  · rw [← abs_neg]
    congr 1
    simp only [Bool.false_eq_true, if_false, spinSum_neg, eb]
    ring
  · congr 1
    simp only [if_true, eb]
    ring

/-- Mean number of pairs, in terms of the full set of outer fields. -/
lemma Pf_le {u : ℝ → ℝ} (hu : ∀ y, 0 ≤ u y ∧ u y ≤ 1) {d : ℝ} (hu0 : ∀ y, d < |y| → u y = 0) (E : ι → ℝ)
    (σ : Spins (j + 1)) (x : ℝ) :
    ∫⁻ h' : Fin K₁ → ℝ, ∫⁻ h : Fin (j + 1) → ℝ, Pf u E h' (spinSum σ h + x) ∂piU (j + 1) ∂piU K₁ ≤
      ∑ p : (ι × Bool) × Spins K₁, ∑ q : (ι × Bool) × Spins K₁, (if p = q then 0 else
        piU (K₁ + (j + 1)) {H | |lev E x σ p H| ≤ d ∧ |lev E x σ q H| ≤ d}) := by
  set W : (ι × Bool) × Spins K₁ → (ι × Bool) × Spins K₁ → Set (Fin (K₁ + (j + 1)) → ℝ) := fun p q =>
    {H | |lev E x σ p H| ≤ d ∧ |lev E x σ q H| ≤ d} with hW
  have hWm : ∀ p q, MeasurableSet (W p q) := fun p q =>
    (measurableSet_le (measurable_lev E x σ p).norm measurable_const).inter
      (measurableSet_le (measurable_lev E x σ q).norm measurable_const)
  set G : (Fin (K₁ + (j + 1)) → ℝ) → ENNReal := fun H =>
    ∑ p, ∑ q, (if p = q then 0 else (W p q).indicator 1 H) with hG
  have hGi : ∀ p q, Measurable fun H => (if p = q then 0 else (W p q).indicator 1 H : ENNReal) := fun p q => by
    by_cases h : p = q
    · simp only [h, if_true]; exact measurable_const
    · simp only [h, if_false]; exact measurable_one.indicator (hWm p q)
  have hGm : Measurable G := Finset.measurable_fun_sum _ fun p _ => Finset.measurable_fun_sum _ fun q _ => hGi p q
  have h1 : ∀ h' h, Pf u E h' (spinSum σ h + x) ≤ G (Fin.append h' h) := fun h' h => by
    unfold Pf
    rw [← Equiv.sum_comp (dblE ι K₁)]
    refine Finset.sum_le_sum fun p _ => ?_
    rw [← Equiv.sum_comp (dblE ι K₁)]
    refine Finset.sum_le_sum fun q _ => ?_
    by_cases hpq : p = q
    · simp [hpq]
    · have hne : dblE ι K₁ p ≠ dblE ι K₁ q := fun h => hpq ((dblE ι K₁).injective h)
      rw [ite_eq_right hne, ite_eq_right hpq]
      by_cases hin : Fin.append h' h ∈ W p q
      · rw [Set.indicator_of_mem hin]
        refine le_trans (ENNReal.ofReal_le_ofReal (mul_le_one₀ (hu _).2 (hu _).1 (hu _).2)) (le_of_eq ?_)
        simp
      · rw [Set.indicator_of_notMem hin]
        have h3 : ¬ (|lev E x σ p (Fin.append h' h)| ≤ d ∧ |lev E x σ q (Fin.append h' h)| ≤ d) := hin
        rw [not_and_or, not_le, not_le, ← abs_ep, ← abs_ep] at h3
        rcases h3 with h3 | h3
        · rw [hu0 _ h3]; simp
        · rw [hu0 _ h3]; simp
  calc _ ≤ ∫⁻ h' : Fin K₁ → ℝ, ∫⁻ h : Fin (j + 1) → ℝ, G (Fin.append h' h) ∂piU (j + 1) ∂piU K₁ :=
        lintegral_mono fun h' => lintegral_mono fun h => h1 h' h
    _ = ∫⁻ H, G H ∂piU (K₁ + (j + 1)) := by
        have hGa : Measurable fun q : (Fin K₁ → ℝ) × (Fin (j + 1) → ℝ) => G (Fin.append q.1 q.2) :=
          hGm.comp (measurable_append_pi _ _)
        rw [← map_append_pi K₁ (j + 1), lintegral_map hGm (measurable_append_pi _ _), lintegral_prod _ hGa.aemeasurable]
    _ = _ := by
        rw [lintegral_finset_sum _ fun p _ => Finset.measurable_fun_sum _ fun q _ => hGi p q]
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [lintegral_finset_sum _ fun q _ => hGi p q]
        refine Finset.sum_congr rfl fun q _ => ?_
        by_cases h : p = q
        · simp [h]
        · simp only [h, if_false]
          exact lintegral_indicator_one (hWm p q)
end QS
end

/-! ### Part PL4 -/
section
open MeasureTheory ProbabilityTheory Filter Topology
namespace QS
open QuantumSun

lemma ls_pos {n : ℕ} (hn : 0 < n) : 0 < levelSpacing n := by
  have hpi := Real.pi_pos
  have : (0:ℝ) < n := by exact_mod_cast hn
  unfold levelSpacing; positivity

lemma tendsto_ls : Tendsto levelSpacing atTop (𝓝 0) := by
  have hpi := Real.pi_pos
  have h1 : Tendsto (fun n : ℕ => (n:ℝ) * (1 / 2 : ℝ) ^ n) atTop (𝓝 0) := by
    simpa using tendsto_pow_const_mul_const_pow_of_abs_lt_one 1 (r := (1 / 2 : ℝ)) (by rw [abs_of_pos] <;> norm_num)
  have h2 : Tendsto (fun n : ℕ => (1 / 2 : ℝ) ^ n) atTop (𝓝 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)
  have h3 : Tendsto (fun n : ℕ => Real.sqrt (1 / 12) * ((1 / 2 : ℝ) ^ n + 2 * Real.pi * ((n:ℝ) * (1 / 2 : ℝ) ^ n))) atTop (𝓝 0) := by
    simpa using (h2.add (h1.const_mul (2 * Real.pi))).const_mul (Real.sqrt (1 / 12))
  refine squeeze_zero (fun n => by unfold levelSpacing; positivity) (fun n => ?_) h3
  unfold levelSpacing
  have h4 : Real.sqrt (2 * Real.pi * n) ≤ 1 + 2 * Real.pi * n := by
    rw [Real.sqrt_le_left (by positivity)]
    nlinarith [show (0:ℝ) ≤ 2 * Real.pi * n by positivity]
  calc _ ≤ Real.sqrt (1 / 12) * (1 / 2) ^ n * (1 + 2 * Real.pi * n) := by gcongr
    _ = _ := by ring

lemma ls_eq (A K₁ j : ℕ) {n : ℕ} (hn : n = A + (K₁ + (j + 1))) :
    levelSpacing n = 1 / 2 ^ (j + 1) * (Real.sqrt (2 * Real.pi * n / 12) / (2 ^ A * 2 ^ K₁)) := by
  unfold levelSpacing
  have h1 : 2 * Real.pi * n / 12 = 1 / 12 * (2 * Real.pi * n) := by ring
  rw [h1, Real.sqrt_mul (by norm_num : (0:ℝ) ≤ 1 / 12) (2 * Real.pi * n)]
  have h2 : ((1:ℝ) / 2) ^ n = 1 / (2 ^ (j + 1) * (2 ^ A * 2 ^ K₁)) := by
    rw [hn, pow_add, pow_add]; simp only [div_pow, one_pow]; field_simp
  rw [h2]; ring

/-- Numerical bound for the pair term. -/
lemma pair_numbers {R c ε₀ : ℝ} (hR : 0 < R) (hc : 0 < c) (A K₁ j n : ℕ) (hn0 : 0 < n) (hn : n = A + (K₁ + (j + 1)))
    (hK : c / 2 * n ≤ K₁) (hε : ε₀ = Real.sqrt (c / 2) / (Ca * R * 4 ^ j)) :
    2 ^ K₁ * (ε₀ * 2 ^ A * (Ca * (R * levelSpacing n) / Real.sqrt (K₁ + (j + 1) : ℕ))) ≤ 1 / 4 ^ j ∧
    ((2 * 2 ^ A) ^ 2 * 2 ^ K₁ : ℝ) * ((Ca * (R * levelSpacing n)) ^ 2 * (3 * 2 ^ K₁ / (K₁ + 1))) ≤
      (4 * Real.pi * Ca ^ 2 * R ^ 2 / c) / 4 ^ j := by
  have hpi := Real.pi_pos
  have hCa := Ca_pos
  have hnR : (0:ℝ) < n := by exact_mod_cast hn0
  set s := Real.sqrt (2 * Real.pi * n / 12) with hs
  have hs0 : 0 < s := Real.sqrt_pos.2 (by positivity)
  have hs2 : s ^ 2 = 2 * Real.pi * n / 12 := Real.sq_sqrt (by positivity)
  have hls : levelSpacing n = 1 / 2 ^ (j + 1) * (s / (2 ^ A * 2 ^ K₁)) := ls_eq A K₁ j hn
  have h2j : (1:ℝ) ≤ 2 ^ (j + 1) := one_le_pow₀ (by norm_num)
  have hK' : c / 2 * n ≤ ((K₁ + (j + 1) : ℕ) : ℝ) := by push_cast; linarith [show (0:ℝ) ≤ j by positivity]
  constructor
  · set k := Real.sqrt (K₁ + (j + 1) : ℕ) with hk
    have hk0 : 0 < k := Real.sqrt_pos.2 (lt_of_lt_of_le (by positivity) hK')
    have hsk : Real.sqrt (c / 2) * s ≤ k := by
      rw [hs, ← Real.sqrt_mul (by positivity)]
      refine Real.sqrt_le_sqrt (le_trans ?_ hK')
      have : Real.pi ≤ 4 := Real.pi_le_four
      have h1 : 2 * Real.pi * n / 12 ≤ n := by rw [div_le_iff₀ (by norm_num)]; nlinarith
      exact mul_le_mul_of_nonneg_left h1 (by positivity)
    have h3 : 2 ^ K₁ * (ε₀ * 2 ^ A * (Ca * (R * levelSpacing n) / k)) = (Real.sqrt (c / 2) * s / k) / 2 ^ (j + 1) * (1 / 4 ^ j) := by
      rw [hls, hε]; field_simp
    rw [h3]
    refine mul_le_of_le_one_left (by positivity) ?_
    rw [div_le_one (by positivity), div_le_iff₀ hk0]
    calc Real.sqrt (c / 2) * s ≤ 1 * k := by rw [one_mul]; exact hsk
      _ ≤ 2 ^ (j + 1) * k := by gcongr
  · have h4 : ((2 * 2 ^ A) ^ 2 * 2 ^ K₁ : ℝ) * ((Ca * (R * levelSpacing n)) ^ 2 * (3 * 2 ^ K₁ / (K₁ + 1))) =
        12 * Ca ^ 2 * R ^ 2 * s ^ 2 / (K₁ + 1) / (2 ^ (j + 1)) ^ 2 := by
      rw [hls]; field_simp; ring
    have h5 : ((2:ℝ) ^ (j + 1)) ^ 2 = 4 * 4 ^ j := by
      rw [← pow_mul, mul_comm (j + 1) 2, pow_mul]; norm_num [pow_succ]; ring
    rw [h4, h5, hs2]
    have h6 : (n:ℝ) / (K₁ + 1) ≤ 2 / c := by
      rw [div_le_div_iff₀ (by positivity) hc]; nlinarith
    have h7 : 12 * Ca ^ 2 * R ^ 2 * (2 * Real.pi * n / 12) / (K₁ + 1) / (4 * 4 ^ j) =
        (2 * Real.pi * Ca ^ 2 * R ^ 2 / 4) * (n / (K₁ + 1)) / 4 ^ j := by field_simp
    rw [h7]
    refine div_le_div_of_nonneg_right ?_ (by positivity)
    calc _ ≤ (2 * Real.pi * Ca ^ 2 * R ^ 2 / 4) * (2 / c) := by gcongr
      _ = (Real.pi * Ca ^ 2 * R ^ 2) / c := by field_simp; ring
      _ ≤ _ := by
          refine div_le_div_of_nonneg_right ?_ hc.le
          have : 0 ≤ Real.pi * Ca ^ 2 * R ^ 2 := by positivity
          linarith
end QS
end

/-! ### Part PL5 -/
section
open MeasureTheory ProbabilityTheory Filter Topology
namespace QS
open QuantumSun

section
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K₁ j : ℕ} {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
  [IsProbabilityMeasure μ]

/-- Smoothing is monotone and additive. -/
lemma sm_Bf_le {u : ℝ → ℝ} (hu : ∀ y, 0 ≤ u y ∧ u y ≤ 1) (γ : Measure ℝ) (E : ι → ℝ) (h' : Fin K₁ → ℝ) (y : ℝ) :
    sm γ (Bf u E h') y ≤ sm γ (Ff u E h') y := lintegral_mono fun x => Bf_le_Ff hu E h' _

lemma measurable_dev {δ q : ℝ} {E : Ω → ι → ℝ} (hE : Measurable E) :
    Measurable (Function.uncurry fun (ω : Ω × (Fin K₁ → ℝ)) (z : ℝ) => ENNReal.ofReal |q * dens δ (E ω.1) ω.2 z - 1|) := by
  have h1 : Measurable fun p : (Ω × (Fin K₁ → ℝ)) × ℝ => dens δ (E p.1.1) p.1.2 p.2 := by
    unfold dens
    refine Finset.measurable_fun_sum _ fun i _ => (measurable_gG δ).comp ?_
    have a1 : Measurable fun q : (Ω × (Fin K₁ → ℝ)) × ℝ => E q.1.1 i.1 :=
      (measurable_pi_apply i.1).comp (hE.comp (measurable_fst.comp measurable_fst))
    have a2 : Measurable fun q : (Ω × (Fin K₁ → ℝ)) × ℝ => spinSum i.2 q.1.2 :=
      (measurable_spinSum i.2).comp (measurable_snd.comp measurable_fst)
    exact (a1.add a2).add measurable_snd
  have h2 : Measurable fun p : (Ω × (Fin K₁ → ℝ)) × ℝ => |q * dens δ (E p.1.1) p.1.2 p.2 - 1| :=
    continuous_abs.measurable.comp ((h1.const_mul q).sub_const 1)
  exact h2.ennreal_ofReal

/-- Mean deviation of the smoothed number of levels, seen by one outer configuration. -/
lemma mean_dev_abs {Ω' : Type*} [MeasurableSpace Ω'] {P : Measure Ω'} [IsProbabilityMeasure P] {Dv : Ω' → ℝ → ENNReal}
    (hD : Measurable (Function.uncurry Dv)) {w R : ℝ} {κ ε : ENNReal} (hw : 0 < w) (hwR : w * R ≤ 1) {f : ℝ → ℝ}
    (hf : Measurable f) (hf0 : ∀ s, R < |s| → f s = 0)
    (hb : ∀ z : ℝ, |z| ≤ ((j + 1 : ℕ) : ℝ) + 1 → ∫⁻ ω, Dv ω z ∂P ≤ ε) (σ : Spins (j + 1)) :
    ∫⁻ ω, ∫⁻ h : Fin (j + 1) → ℝ, (∫⁻ s, ENNReal.ofReal (f s) *
        (κ * Dv ω (spinSum σ h - w * s) + κ * Dv ω (-spinSum σ h - w * s))) ∂piU (j + 1) ∂P ≤
      ∫⁻ s, ENNReal.ofReal (f s) * (κ * ε + κ * ε) := by
  have m1 : ∀ (b : ℝ), Measurable fun p : (Ω' × (Fin (j + 1) → ℝ)) × ℝ => Dv p.1.1 (b * spinSum σ p.1.2 - w * p.2) := fun b =>
    hD.comp ((measurable_fst.comp measurable_fst).prodMk
      ((((measurable_spinSum σ).comp (measurable_snd.comp measurable_fst)).const_mul b).sub (measurable_snd.const_mul w)))
  have a1 := m1 1
  have a2 := m1 (-1)
  simp only [one_mul, neg_one_mul] at a1 a2
  have m2 : Measurable fun p : (Ω' × (Fin (j + 1) → ℝ)) × ℝ =>
      ENNReal.ofReal (f p.2) * (κ * Dv p.1.1 (spinSum σ p.1.2 - w * p.2) + κ * Dv p.1.1 (-spinSum σ p.1.2 - w * p.2)) :=
    (hf.comp measurable_snd).ennreal_ofReal.mul ((a1.const_mul _).add (a2.const_mul _))
  have m3 : Measurable fun p : Ω' × (Fin (j + 1) → ℝ) =>
      ∫⁻ s, ENNReal.ofReal (f s) * (κ * Dv p.1 (spinSum σ p.2 - w * s) + κ * Dv p.1 (-spinSum σ p.2 - w * s)) :=
    m2.lintegral_prod_right'
  rw [lintegral_lintegral_swap m3.aemeasurable]
  calc _ ≤ ∫⁻ _h : Fin (j + 1) → ℝ, (∫⁻ s, ENNReal.ofReal (f s) * (κ * ε + κ * ε)) ∂piU (j + 1) := by
        refine lintegral_mono_ae ?_
        filter_upwards [ae_cube (j + 1)] with h hh
        refine mean_Delta (P := P) (Dv := Dv) hD hw.le hf hf0 fun z hz => hb z (hz.trans ?_)
        exact add_le_add (abs_spinSum_le σ hh) hwR
    _ = _ := by simp

lemma swap_outer {Ω' : Type*} [MeasurableSpace Ω'] {P : Measure Ω'} [IsProbabilityMeasure P] {G : Ω' → ℝ → ENNReal}
    (hG : Measurable (Function.uncurry G)) (γ : Measure ℝ) [IsProbabilityMeasure γ] (σ : Spins (j + 1)) {C : ENNReal}
    (hx : ∀ x : ℝ, ∫⁻ ω, ∫⁻ h : Fin (j + 1) → ℝ, G ω (spinSum σ h + x) ∂piU (j + 1) ∂P ≤ C) :
    ∫⁻ ω, ∫⁻ h : Fin (j + 1) → ℝ, sm γ (G ω) (spinSum σ h) ∂piU (j + 1) ∂P ≤ C := by
  have m1 : Measurable fun p : (Ω' × (Fin (j + 1) → ℝ)) × ℝ => G p.1.1 (spinSum σ p.1.2 + p.2) :=
    hG.comp ((measurable_fst.comp measurable_fst).prodMk
      (((measurable_spinSum σ).comp (measurable_snd.comp measurable_fst)).add measurable_snd))
  have m2 : ∀ x, Measurable fun p : Ω' × (Fin (j + 1) → ℝ) => G p.1 (spinSum σ p.2 + x) := fun x =>
    m1.comp measurable_prodMk_right
  have m3 : Measurable fun p : Ω' × (Fin (j + 1) → ℝ) => ∫⁻ x, G p.1 (spinSum σ p.2 + x) ∂γ := m1.lintegral_prod_right'
  calc _ = ∫⁻ p, (∫⁻ x, G p.1 (spinSum σ p.2 + x) ∂γ) ∂(P.prod (piU (j + 1))) := (lintegral_prod _ m3.aemeasurable).symm
    _ = ∫⁻ x, (∫⁻ p, G p.1 (spinSum σ p.2 + x) ∂(P.prod (piU (j + 1)))) ∂γ := lintegral_lintegral_swap m1.aemeasurable
    _ ≤ ∫⁻ _, C ∂γ := by
        refine lintegral_mono fun x => ?_
        rw [lintegral_prod _ (m2 x).aemeasurable]
        exact hx x
    _ = C := by simp

omit [DecidableEq ι] [Fintype ι] in
lemma prod_mean_le {X Y : Type*} [MeasurableSpace X] [MeasurableSpace Y] {ν : Measure X} {ν' : Measure Y}
    [IsProbabilityMeasure ν] [IsProbabilityMeasure ν'] {G : (Ω × X) × Y → ENNReal} (hG : Measurable G) {F : Ω → ENNReal}
    (h : ∀ ω, ∫⁻ x, ∫⁻ y, G ((ω, x), y) ∂ν' ∂ν ≤ F ω) :
    ∫⁻ p : Ω × X, ∫⁻ y, G (p, y) ∂ν' ∂(μ.prod ν) ≤ ∫⁻ ω, F ω ∂μ := by
  have m3 : Measurable fun p : Ω × X => ∫⁻ y, G (p, y) ∂ν' := hG.lintegral_prod_right'
  rw [lintegral_prod _ m3.aemeasurable]
  exact lintegral_mono h

omit [IsProbabilityMeasure μ] in
lemma affine_mean [IsProbabilityMeasure μ] (nP : Ω → ENNReal) {a c₁ : ENNReal} (C₃ : ENNReal) (ha : a ≠ ⊤) (hc : c₁ ≠ ⊤) :
    ∫⁻ ω, (a * (nP ω * c₁) + C₃) ∂μ = a * ((∫⁻ ω, nP ω ∂μ) * c₁) + C₃ := by
  rw [lintegral_add_right _ measurable_const, lintegral_const_mul' _ _ ha, lintegral_mul_const' _ _ hc, lintegral_const,
    measure_univ, mul_one]

lemma meas_shift {Ω' : Type*} [MeasurableSpace Ω'] {G : Ω' → ℝ → ENNReal} (hG : Measurable (Function.uncurry G))
    (σ : Spins (j + 1)) (x : ℝ) : Measurable fun p : Ω' × (Fin (j + 1) → ℝ) => G p.1 (spinSum σ p.2 + x) :=
  hG.comp (measurable_fst.prodMk (((measurable_spinSum σ).comp measurable_snd).add_const x))

/-- Mean number of pairs for a fixed shift. -/
lemma mean_pairs_shift {u : ℝ → ℝ} (hum : Measurable u) (hu : ∀ y, 0 ≤ u y ∧ u y ≤ 1) {d : ℝ} (hd0 : 0 < d) (hd1 : d ≤ 1)
    (hu0 : ∀ y, d < |y| → u y = 0) {E : Ω → ι → ℝ} (hE : Measurable E) (σ : Spins (j + 1)) (x : ℝ) :
    ∫⁻ ω : Ω × (Fin K₁ → ℝ), ∫⁻ h : Fin (j + 1) → ℝ, Pf u (E ω.1) ω.2 (spinSum σ h + x) ∂piU (j + 1) ∂(μ.prod (piU K₁)) ≤
      2 ^ K₁ * ((∫⁻ ω, (nearPairs (E ω) (2 * d) : ENNReal) ∂μ) * ENNReal.ofReal (Ca * d / Real.sqrt (K₁ + (j + 1) : ℕ))) +
      ((2 * Fintype.card ι) ^ 2 * 2 ^ K₁ : ℕ) * ENNReal.ofReal ((Ca * d) ^ 2 * (3 * 2 ^ K₁ / (K₁ + 1))) := by
  have m2 := meas_shift (G := fun ω : Ω × (Fin K₁ → ℝ) => Pf u (E ω.1) ω.2) (measurable_Pf (K₁ := K₁) hum hE) σ x
  rw [← affine_mean (μ := μ) (fun ω => (nearPairs (E ω) (2 * d) : ENNReal)) _ (ENNReal.pow_ne_top ENNReal.ofNat_ne_top) ENNReal.ofReal_ne_top]
  exact prod_mean_le (μ := μ) m2 fun ω => (Pf_le hu hu0 (E ω) σ x).trans (pair_total (E ω) x σ hd0 hd1)
end
end QS
end

/-! ### Part PL6 -/
section
open MeasureTheory ProbabilityTheory Filter Topology
namespace QS
open QuantumSun

lemma sm_add_le {γ : Measure ℝ} {F G H : ℝ → ENNReal} (hG : Measurable G) (h : ∀ x, F x ≤ G x + H x) (y : ℝ) :
    sm γ F y ≤ sm γ G y + sm γ H y := by
  unfold sm
  have hm : Measurable fun x => G (y + x) := hG.comp (measurable_const_add y)
  rw [← lintegral_add_left hm]
  exact lintegral_mono fun x => h _

/-- Abstract form of the verification. -/
lemma pdata_abs {j : ℕ} {Ω' : Type} [MeasurableSpace Ω'] {P : Measure Ω'} [IsProbabilityMeasure P] {γ : Measure ℝ}
    [IsProbabilityMeasure γ] {B Fn Pn Δ : Ω' → ℝ → ENNReal} (hB : Measurable (Function.uncurry B))
    (hP : Measurable (Function.uncurry Pn)) (hB1 : ∀ ω x, B ω x ≤ 1) (h1 : ∀ ω x, B ω x ≤ Fn ω x)
    (h2 : ∀ ω x, Fn ω x ≤ B ω x + Pn ω x) {ν e PB ε₃ : ℝ} (he0 : 0 ≤ e) (hPB0 : 0 ≤ PB) (h3 : e + PB ≤ ε₃)
    (hcl : ∀ ω y, sm γ (Fn ω) y ≤ ENNReal.ofReal ν + Δ ω y ∧ ENNReal.ofReal ν ≤ sm γ (Fn ω) y + Δ ω y)
    (hm : mom γ ≤ ENNReal.ofReal e)
    (hΔ : ∀ σ : Spins (j + 1), ∫⁻ ω, ∫⁻ h : Fin (j + 1) → ℝ, Δ ω (spinSum σ h) ∂piU (j + 1) ∂P ≤ ENNReal.ofReal e)
    (hPs : ∀ σ : Spins (j + 1), ∫⁻ ω, ∫⁻ h : Fin (j + 1) → ℝ, sm γ (Pn ω) (spinSum σ h) ∂piU (j + 1) ∂P ≤ ENNReal.ofReal PB) :
    PData j ν e ε₃ P γ B := by
  refine ⟨hB, hB1, hm, fun σ => ?_, fun σ => ?_⟩
  · refine le_trans (lintegral_mono fun ω => lintegral_mono fun h => ?_) (hΔ σ)
    rw [tsub_le_iff_left]
    exact (show sm γ (B ω) _ ≤ sm γ (Fn ω) _ from lintegral_mono fun x => h1 ω _).trans (hcl ω _).1
  · have hsm : Measurable fun p : Ω' × (Fin (j + 1) → ℝ) => sm γ (Pn p.1) (spinSum σ p.2) := measurable_sm hP γ σ
    have hsmω : ∀ ω, Measurable fun h : Fin (j + 1) → ℝ => sm γ (Pn ω) (spinSum σ h) := fun ω => hsm.comp measurable_prodMk_left
    calc _ ≤ ∫⁻ ω, ∫⁻ h : Fin (j + 1) → ℝ, (Δ ω (spinSum σ h) + sm γ (Pn ω) (spinSum σ h)) ∂piU (j + 1) ∂P := by
          refine lintegral_mono fun ω => lintegral_mono fun h => ?_
          rw [tsub_le_iff_left]
          have hBω : Measurable (B ω) := hB.comp measurable_prodMk_left
          calc _ ≤ sm γ (Fn ω) (spinSum σ h) + Δ ω (spinSum σ h) := (hcl ω _).2
            _ ≤ (sm γ (B ω) (spinSum σ h) + sm γ (Pn ω) (spinSum σ h)) + Δ ω (spinSum σ h) := by
                gcongr
                exact sm_add_le hBω (h2 ω) _
            _ = _ := by ring
      _ = ∫⁻ ω, ∫⁻ h : Fin (j + 1) → ℝ, Δ ω (spinSum σ h) ∂piU (j + 1) ∂P +
          ∫⁻ ω, ∫⁻ h : Fin (j + 1) → ℝ, sm γ (Pn ω) (spinSum σ h) ∂piU (j + 1) ∂P := by
          rw [← lintegral_add_right _ hsm.lintegral_prod_right']
          refine lintegral_congr fun ω => ?_
          rw [lintegral_add_right _ (hsmω ω)]
      _ ≤ ENNReal.ofReal e + ENNReal.ofReal PB := add_le_add (hΔ σ) (hPs σ)
      _ = ENNReal.ofReal (e + PB) := (ENNReal.ofReal_add he0 hPB0).symm
      _ ≤ _ := ENNReal.ofReal_le_ofReal h3

variable {ι : Type} [Fintype ι] [DecidableEq ι] {K₁ j : ℕ} {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω}
  [IsProbabilityMeasure μ]

/-- The decoupled levels satisfy the hypotheses of the abstract Poisson theorem. -/
theorem pdata {f : ℝ → ℝ} (hf : Measurable f) (hf01 : ∀ y, 0 ≤ f y ∧ f y ≤ 1) {R lam : ℝ} (hR : 0 < R)
    (hf0 : ∀ s, R < |s| → f s = 0) (hlam0 : 0 ≤ lam) (hlam : ∫⁻ s, ENNReal.ofReal (f s) = ENNReal.ofReal lam) {A n : ℕ} (hn0 : 0 < n)
    (hn : n = A + (K₁ + (j + 1))) (hcard : Fintype.card ι = 2 ^ A) (hwR : levelSpacing n * R ≤ 1) {E : Ω → ι → ℝ}
    (hE : Measurable E) {δ e ε₁ PB ε₃ : ℝ} (hδ : 0 < δ) (he0 : 0 ≤ e) (hδe : δ ≤ e) (hε₁ : 0 ≤ ε₁) (he : lam / 2 ^ j * ε₁ ≤ e)
    (hb : ∀ z : ℝ, |z| ≤ ((j + 1 : ℕ) : ℝ) + 1 → ∫⁻ ω : Ω × (Fin K₁ → ℝ), ENNReal.ofReal |Real.sqrt (2 * Real.pi * n / 12) /
      (Fintype.card ι * 2 ^ K₁) * dens δ (E ω.1) ω.2 z - 1| ∂(μ.prod (piU K₁)) ≤ ENNReal.ofReal ε₁) (hPB0 : 0 ≤ PB)
    (hPB : 2 ^ K₁ * ((∫⁻ ω, (nearPairs (E ω) (2 * (R * levelSpacing n)) : ENNReal) ∂μ) *
        ENNReal.ofReal (Ca * (R * levelSpacing n) / Real.sqrt (K₁ + (j + 1) : ℕ))) +
      ((2 * Fintype.card ι) ^ 2 * 2 ^ K₁ : ℕ) * ENNReal.ofReal ((Ca * (R * levelSpacing n)) ^ 2 * (3 * 2 ^ K₁ / (K₁ + 1))) ≤
        ENNReal.ofReal PB) (h3 : e + PB ≤ ε₃) :
    PData j (lam / 2 ^ j) e ε₃ (μ.prod (piU K₁)) (gm δ) (fun ω => Bf (fun y => f (y / levelSpacing n)) (E ω.1) ω.2) := by
  have hw : 0 < levelSpacing n := ls_pos hn0
  set w := levelSpacing n with hwdef
  set u : ℝ → ℝ := fun y => f (y / w) with hu
  have hum : Measurable u := hf.comp (measurable_id.div_const w)
  have hu01 : ∀ y, 0 ≤ u y ∧ u y ≤ 1 := fun y => hf01 _
  have hu0 : ∀ y, R * w < |y| → u y = 0 := fun y hy => hf0 _ (by rw [abs_div, abs_of_pos hw, lt_div_iff₀ hw]; exact hy)
  set q := Real.sqrt (2 * Real.pi * n / 12) / (Fintype.card ι * 2 ^ K₁) with hq
  set κ : ℝ := 1 / 2 ^ (j + 1) with hκ
  have hκ0 : 0 ≤ κ := by positivity
  have hwq : w = κ * q := by
    rw [hwdef, ls_eq A K₁ j hn, hq, hcard]; push_cast; rfl
  have hqz : ∀ (E' : ι → ℝ) (h' : Fin K₁ → ℝ) z, w * dens δ E' h' z = κ * (q * dens δ E' h' z) := fun E' h' z => by
    rw [hwq]; ring
  -- the mean
  have hM : ∀ ε : ENNReal, ∫⁻ s, ENNReal.ofReal (f s) * (ENNReal.ofReal κ * ε + ENNReal.ofReal κ * ε) =
      ENNReal.ofReal (lam / 2 ^ j) * ε := fun ε => by
    rw [lintegral_mul_const _ hf.ennreal_ofReal, hlam]
    have h1 : lam / 2 ^ j = lam * (κ + κ) := by rw [hκ, pow_succ]; field_simp; ring
    rw [h1, ENNReal.ofReal_mul hlam0, ENNReal.ofReal_add hκ0 hκ0]; ring
  have hM1 : ∫⁻ s, ENNReal.ofReal (f s) * (ENNReal.ofReal κ + ENNReal.ofReal κ) = ENNReal.ofReal (lam / 2 ^ j) := by
    have := hM 1
    simpa using this
  set Δ : (Ω × (Fin K₁ → ℝ)) → ℝ → ENNReal := fun ω y => ∫⁻ s, ENNReal.ofReal (f s) *
      (ENNReal.ofReal κ * ENNReal.ofReal |q * dens δ (E ω.1) ω.2 (y - w * s) - 1| +
      ENNReal.ofReal κ * ENNReal.ofReal |q * dens δ (E ω.1) ω.2 (-y - w * s) - 1|) with hΔ
  have hclose : ∀ (ω : Ω × (Fin K₁ → ℝ)) y, sm (gm δ) (Ff u (E ω.1) ω.2) y ≤ ENNReal.ofReal (lam / 2 ^ j) + Δ ω y ∧
      ENNReal.ofReal (lam / 2 ^ j) ≤ sm (gm δ) (Ff u (E ω.1) ω.2) y + Δ ω y := fun ω y => by
    have h1 := smooth_Ff_close hδ hw hκ0 hf (E ω.1) ω.2 (hqz (E ω.1) ω.2) y
    simp only [hM1] at h1
    exact h1
  have hΔm : ∀ σ : Spins (j + 1), ∫⁻ ω, ∫⁻ h : Fin (j + 1) → ℝ, Δ ω (spinSum σ h) ∂piU (j + 1) ∂(μ.prod (piU K₁)) ≤ ENNReal.ofReal e :=
    fun σ => by
      have h1 := mean_dev_abs (P := μ.prod (piU K₁)) (measurable_dev (δ := δ) (q := q) (K₁ := K₁) hE) (κ := ENNReal.ofReal κ)
        (ε := ENNReal.ofReal ε₁) hw hwR hf hf0 hb σ
      rw [hM, ← ENNReal.ofReal_mul (by positivity)] at h1
      exact h1.trans (ENNReal.ofReal_le_ofReal he)
  have hPm := measurable_Pf (K₁ := K₁) hum hE
  have hBm := measurable_Bf (K₁ := K₁) hum hE
  have hPs : ∀ σ : Spins (j + 1), ∫⁻ ω : Ω × (Fin K₁ → ℝ), ∫⁻ h : Fin (j + 1) → ℝ, sm (gm δ) (Pf u (E ω.1) ω.2) (spinSum σ h)
      ∂piU (j + 1) ∂(μ.prod (piU K₁)) ≤ ENNReal.ofReal PB := fun σ => by
    refine swap_outer (P := μ.prod (piU K₁)) (G := fun ω => Pf u (E ω.1) ω.2) hPm (gm δ) σ fun x => ?_
    exact (mean_pairs_shift hum hu01 (by positivity) (by rw [mul_comm]; exact hwR) hu0 hE σ x).trans hPB
  exact pdata_abs (P := μ.prod (piU K₁)) (B := fun ω => Bf u (E ω.1) ω.2) (Fn := fun ω => Ff u (E ω.1) ω.2) (Pn := fun ω => Pf u (E ω.1) ω.2) (Δ := Δ) hBm hPm
    (fun ω x => Bf_le_one hu01 _ _ _) (fun ω x => Bf_le_Ff hu01 _ _ _) (fun ω x => Ff_le hu01 _ _ _) he0 hPB0 h3 hclose
    ((mom_gm hδ.le).trans (ENNReal.ofReal_le_ofReal hδe)) hΔm hPs
end QS
end

/-! ### Part PL7 -/
section
open MeasureTheory ProbabilityTheory Filter Topology
namespace QS
open QuantumSun

/-- Regrouping the disorder. -/
lemma mp_regroup {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ] (K₁ j : ℕ) :
    MeasurePreserving (fun q : (Ω × (Fin K₁ → ℝ)) × (Fin (j + 1) → ℝ) => (q.1.1, (Fin.append q.1.2 q.2 : Fin (K₁ + (j + 1)) → ℝ)))
      ((μ.prod (piU K₁)).prod (piU (j + 1))) (μ.prod (piU (K₁ + (j + 1)))) := by
  have h1 := measurePreserving_prodAssoc μ (piU K₁) (piU (j + 1))
  have h2 : MeasurePreserving (fun p : (Fin K₁ → ℝ) × (Fin (j + 1) → ℝ) => (Fin.append p.1 p.2 : Fin (K₁ + (j + 1)) → ℝ))
      ((piU K₁).prod (piU (j + 1))) (piU (K₁ + (j + 1))) := ⟨measurable_append_pi _ _, map_append_pi _ _⟩
  have h3 := (MeasurePreserving.id μ).prod h2
  exact h3.comp h1

/-- Properties of the test function `1 - e^{-φ}`. -/
lemma test_fun {φ : ℝ → ℝ} (hφc : Continuous φ) (hφs : HasCompactSupport φ) (hφ0 : ∀ x, 0 ≤ φ x) :
    ∃ R : ℝ, 0 < R ∧ (∀ s, R < |s| → φ s = 0) ∧ Continuous (fun x => 1 - Real.exp (-φ x)) ∧
      (∀ y, 0 ≤ 1 - Real.exp (-φ y) ∧ 1 - Real.exp (-φ y) ≤ 1) ∧ 0 ≤ ∫ x, (1 - Real.exp (-φ x)) ∧
      ∫⁻ s, ENNReal.ofReal (1 - Real.exp (-φ s)) = ENNReal.ofReal (∫ x, (1 - Real.exp (-φ x))) := by
  obtain ⟨R, hR⟩ := hφs.isCompact.isBounded.subset_closedBall 0
  have hc : Continuous (fun x => 1 - Real.exp (-φ x)) := by fun_prop
  have h01 : ∀ y, 0 ≤ 1 - Real.exp (-φ y) ∧ 1 - Real.exp (-φ y) ≤ 1 := fun y =>
    ⟨by have := Real.exp_le_one_iff.2 (neg_nonpos.2 (hφ0 y)); linarith, by have := Real.exp_pos (-φ y); linarith⟩
  have hs : HasCompactSupport (fun x => 1 - Real.exp (-φ x)) :=
    hφs.comp_left (g := fun y => 1 - Real.exp (-y)) (by simp)
  have hi : Integrable (fun x => 1 - Real.exp (-φ x)) := hc.integrable_of_hasCompactSupport hs
  refine ⟨max R 1, lt_of_lt_of_le one_pos (le_max_right _ _), fun s hs' => ?_, hc, h01, integral_nonneg fun x => (h01 x).1, ?_⟩
  · by_contra h
    have h1 : s ∈ tsupport φ := subset_tsupport φ h
    have h2 := hR h1
    rw [Metric.mem_closedBall, Real.dist_eq, sub_zero] at h2
    exact absurd (lt_of_le_of_lt (le_max_left R 1) hs') (not_lt.2 h2)
  · exact (ofReal_integral_eq_lintegral_ofReal hi (Eventually.of_forall fun x => (h01 x).1)).symm

lemma meas_at {Ω' : Type*} [MeasurableSpace Ω'] {G : Ω' → ℝ → ENNReal} (hG : Measurable (Function.uncurry G)) (z : ℝ) :
    Measurable fun ω => G ω z := hG.comp measurable_prodMk_right

section
variable {ι : Type} [Fintype ι] [DecidableEq ι] {K₁ j : ℕ} {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω}
  [IsProbabilityMeasure μ]

lemma dens_prod {E : Ω → ι → ℝ} (hE : Measurable E) (δ q z : ℝ) :
    ∫⁻ ω : Ω × (Fin K₁ → ℝ), ENNReal.ofReal |q * dens δ (E ω.1) ω.2 z - 1| ∂(μ.prod (piU K₁)) =
      ∫⁻ ω, ∫⁻ h : Fin K₁ → ℝ, ENNReal.ofReal |q * dens δ (E ω) h z - 1| ∂piU K₁ ∂μ :=
  lintegral_prod _ (meas_at (G := fun (ω : Ω × (Fin K₁ → ℝ)) z => ENNReal.ofReal |q * dens δ (E ω.1) ω.2 z - 1|)
    (measurable_dev (δ := δ) (q := q) (K₁ := K₁) hE) z).aemeasurable

lemma pl_pair {R c ε₀ C₃ : ℝ} (hR : 0 < R) (hc : 0 < c) {A n : ℕ} (hn0 : 0 < n) (hn : n = A + (K₁ + (j + 1)))
    (hK : c / 2 * n ≤ K₁) (hε : ε₀ = Real.sqrt (c / 2) / (Ca * R * 4 ^ j)) (hC₃ : C₃ = 4 * Real.pi * Ca ^ 2 * R ^ 2 / c)
    (hcard : Fintype.card ι = 2 ^ A) {nP : ENNReal} (hnear : nP ≤ ENNReal.ofReal (ε₀ * 2 ^ A)) :
    2 ^ K₁ * (nP * ENNReal.ofReal (Ca * (R * levelSpacing n) / Real.sqrt (K₁ + (j + 1) : ℕ))) +
      ((2 * Fintype.card ι) ^ 2 * 2 ^ K₁ : ℕ) * ENNReal.ofReal ((Ca * (R * levelSpacing n)) ^ 2 * (3 * 2 ^ K₁ / (K₁ + 1))) ≤
      ENNReal.ofReal (1 / 4 ^ j + C₃ / 4 ^ j) := by
  have hpi := Real.pi_pos
  have hCa := Ca_pos
  have hw := ls_pos hn0
  have hε0 : 0 ≤ ε₀ := by rw [hε]; positivity
  have hC₃0 : 0 ≤ C₃ := by rw [hC₃]; positivity
  obtain ⟨p1, p2⟩ := pair_numbers hR hc A K₁ j n hn0 hn hK hε
  rw [← hC₃] at p2
  have q1 : 2 ^ K₁ * (nP * ENNReal.ofReal (Ca * (R * levelSpacing n) / Real.sqrt (K₁ + (j + 1) : ℕ))) ≤
      ENNReal.ofReal (1 / 4 ^ j) := by
    calc _ ≤ 2 ^ K₁ * (ENNReal.ofReal (ε₀ * 2 ^ A) *
          ENNReal.ofReal (Ca * (R * levelSpacing n) / Real.sqrt (K₁ + (j + 1) : ℕ))) := by gcongr
      _ = ENNReal.ofReal (2 ^ K₁ * (ε₀ * 2 ^ A * (Ca * (R * levelSpacing n) / Real.sqrt (K₁ + (j + 1) : ℕ)))) := by
          rw [ENNReal.ofReal_mul (by positivity : (0:ℝ) ≤ 2 ^ K₁), ENNReal.ofReal_mul (by positivity : (0:ℝ) ≤ ε₀ * 2 ^ A),
            ENNReal.ofReal_pow (by norm_num)]
          norm_num
      _ ≤ _ := ENNReal.ofReal_le_ofReal p1
  have q2 : ((2 * Fintype.card ι) ^ 2 * 2 ^ K₁ : ℕ) * ENNReal.ofReal ((Ca * (R * levelSpacing n)) ^ 2 * (3 * 2 ^ K₁ / (K₁ + 1))) ≤
      ENNReal.ofReal (C₃ / 4 ^ j) := by
    rw [← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul (Nat.cast_nonneg _), hcard]
    refine ENNReal.ofReal_le_ofReal (le_trans (le_of_eq ?_) p2)
    push_cast; rfl
  rw [ENNReal.ofReal_add (by positivity) (by positivity)]
  exact add_le_add q1 q2

lemma pl_regroup {φ : ℝ → ℝ} (hφc : Continuous φ) (hφ0 : ∀ x, 0 ≤ φ x) (w : ℝ) {E : Ω → ι → ℝ} (hE : Measurable E) :
    ∫ p, Real.exp (-∑ c : ι × Spins (K₁ + (j + 1)), φ ((E p.1 c.1 + spinSum c.2 p.2) / w)) ∂(μ.prod (piU (K₁ + (j + 1)))) =
      ∫ q, ∏ σ ∈ Sp j, (1 - xR (fun ω : Ω × (Fin K₁ → ℝ) => Bf (fun y => 1 - Real.exp (-φ (y / w))) (E ω.1) ω.2) q σ)
        ∂((μ.prod (piU K₁)).prod (piU (j + 1))) := by
  have hGm : Measurable fun p : Ω × (Fin (K₁ + (j + 1)) → ℝ) =>
      Real.exp (-∑ c : ι × Spins (K₁ + (j + 1)), φ ((E p.1 c.1 + spinSum c.2 p.2) / w)) := by
    have h1 : Measurable fun p : Ω × (Fin (K₁ + (j + 1)) → ℝ) =>
        ∑ c : ι × Spins (K₁ + (j + 1)), φ ((E p.1 c.1 + spinSum c.2 p.2) / w) := by
      refine Finset.measurable_fun_sum _ fun c _ => hφc.measurable.comp (Measurable.div_const ?_ _)
      exact ((measurable_pi_apply c.1).comp (hE.comp measurable_fst)).add ((measurable_spinSum c.2).comp measurable_snd)
    exact Real.measurable_exp.comp h1.neg
  have hw0 : ∀ y, 0 ≤ 1 - Real.exp (-φ (y / w)) ∧ 1 - Real.exp (-φ (y / w)) ≤ 1 := fun y =>
    ⟨by have := Real.exp_le_one_iff.2 (neg_nonpos.2 (hφ0 (y / w))); linarith, by have := Real.exp_pos (-φ (y / w)); linarith⟩
  have mp := mp_regroup μ K₁ j
  rw [← mp.map_eq, integral_map mp.measurable.aemeasurable hGm.aestronglyMeasurable]
  refine integral_congr_ae (Eventually.of_forall fun q => ?_)
  exact (prod_Bf (E q.1.1) q.1.2 q.2 hw0).symm
end

/-- **Poisson statistics of decoupled levels.** -/
theorem PL {φ : ℝ → ℝ} (hφc : Continuous φ) (hφs : HasCompactSupport φ) (hφ0 : ∀ x, 0 ≤ φ x) (b₀ : ℕ) {C₀ c η : ℝ}
    (hC₀ : 0 ≤ C₀) (hc : 0 < c) (hη : 0 < η) :
    ∃ n₀ : ℕ, ∃ ρ ε₀ : ℝ, 0 < ρ ∧ 0 < ε₀ ∧ ∀ r K n : ℕ, n₀ ≤ n → n = b₀ + r + K → c * n ≤ K →
      ∀ {ι : Type} [Fintype ι] [DecidableEq ι], Fintype.card ι = 2 ^ (b₀ + r) →
      ∀ {Ω : Type} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ] (E : Ω → ι → ℝ) (Hf : Ω → Fin r → ℝ),
        Measurable E → Measurable Hf → μ.map Hf = piU r →
        (∀ᵐ ω ∂μ, ∀ t, ‖chE (E ω) t - (Pc t (Hf ω) : ℂ)‖ ≤ C₀ * |t|) →
        ∫⁻ ω, (nearPairs (E ω) (ρ * levelSpacing n) : ENNReal) ∂μ ≤ ENNReal.ofReal (ε₀ * 2 ^ (b₀ + r)) →
        |∫ p, Real.exp (-∑ c : ι × Spins K, φ ((E p.1 c.1 + spinSum c.2 p.2) / levelSpacing n)) ∂(μ.prod (piU K)) -
          Real.exp (-∫ x, (1 - Real.exp (-φ x)))| ≤ η := by
  have hpi := Real.pi_pos
  have hCa := Ca_pos
  obtain ⟨R, hR, hφR, hfc, hf01, hlam0, hlam⟩ := test_fun hφc hφs hφ0
  set f : ℝ → ℝ := fun x => 1 - Real.exp (-φ x) with hf
  set lam := ∫ x, (1 - Real.exp (-φ x)) with hlamdef
  have hf0 : ∀ s, R < |s| → f s = 0 := fun s hs => by simp [hf, hφR s hs]
  set C₃ := 4 * Real.pi * Ca ^ 2 * R ^ 2 / c with hC₃
  have hC₃0 : 0 ≤ C₃ := by positivity
  obtain ⟨j, e₀, he₀, hP⟩ := poisson_abs lam (2 + C₃) hlam0 (by positivity) hη
  set e := min e₀ (1 / 4 ^ j) with he
  have he0 : 0 < e := lt_min he₀ (by positivity)
  have hee : e ≤ 1 / 4 ^ j := min_le_right _ _
  set ε₁ := e / (lam + 1) with hε₁
  have hε₁0 : 0 < ε₁ := by positivity
  have hc2 : 0 < c / 2 := by positivity
  -- the density of states
  have hdos : ∀ᶠ n : ℕ in atTop, ENNReal.ofReal (Real.sqrt (2 * Real.pi / 12) / (2 * Real.pi)) *
      ∫⁻ τ : ℝ, ENNReal.ofReal (min (bA n (((j + 1 : ℕ) : ℝ) + 1) C₀ e (n - (b₀ + (j + 1))) (τ * (Real.sqrt n)⁻¹)) (domF (c / 2) e τ)) <
        ENNReal.ofReal ε₁ := by
    have h1 := ENNReal.Tendsto.const_mul (a := ENNReal.ofReal (Real.sqrt (2 * Real.pi / 12) / (2 * Real.pi)))
      (tendsto_dos (b₀ + (j + 1)) (((j + 1 : ℕ) : ℝ) + 1) C₀ hc2 he0) (Or.inr ENNReal.ofReal_ne_top)
    rw [mul_zero] at h1
    exact h1.eventually (gt_mem_nhds (ENNReal.ofReal_pos.2 hε₁0))
  have hls : ∀ᶠ n : ℕ in atTop, levelSpacing n * R < 1 := by
    have h1 := tendsto_ls.mul_const R
    rw [zero_mul] at h1
    exact h1.eventually (gt_mem_nhds one_pos)
  have hbig : ∀ᶠ n : ℕ in atTop, 2 * ((j:ℝ) + 1) / c ≤ n := tendsto_natCast_atTop_atTop.eventually_ge_atTop _
  obtain ⟨n₀, hn₀⟩ := eventually_atTop.1 (hdos.and (hls.and (hbig.and (eventually_gt_atTop 0))))
  refine ⟨n₀, 2 * R, Real.sqrt (c / 2) / (Ca * R * 4 ^ j), by positivity, by positivity, ?_⟩
  intro r K n hn hnK hcK ι _ _ hcard Ω _ μ _ E Hf hE hHf hlaw hchar hnear
  obtain ⟨h1, h2, h3, h4⟩ := hn₀ n hn
  have hnR : (0:ℝ) < n := by exact_mod_cast h4
  have h5 : 2 * ((j:ℝ) + 1) ≤ c * n := by rw [div_le_iff₀ hc] at h3; linarith
  have h6 : j + 1 ≤ K := by
    have : ((j + 1 : ℕ) : ℝ) ≤ K := by push_cast; linarith [show (0:ℝ) ≤ j by positivity]
    exact_mod_cast this
  obtain ⟨K₁, rfl⟩ : ∃ K₁, K = K₁ + (j + 1) := ⟨K - (j + 1), by omega⟩
  have hK₁ : c / 2 * n ≤ K₁ := by push_cast at hcK; linarith
  have hne : Nonempty ι := Fintype.card_pos_iff.1 (by rw [hcard]; positivity)
  have hnA : n = (b₀ + r) + (K₁ + (j + 1)) := hnK
  have hw := ls_pos h4
  have hdata : PData j (lam / 2 ^ j) e ((2 + C₃) / 4 ^ j) (μ.prod (piU K₁)) (gm e)
      (fun ω => Bf (fun y => f (y / levelSpacing n)) (E ω.1) ω.2) := by
    refine pdata hfc.measurable hf01 hR hf0 hlam0 hlam h4 hnA hcard h2.le hE he0 he0.le le_rfl hε₁0.le ?_ ?_
      (PB := 1 / 4 ^ j + C₃ / 4 ^ j) (by positivity) ?_ ?_
    · have h7 : lam / 2 ^ j ≤ lam + 1 := by
        have h8 : lam / 2 ^ j ≤ lam := div_le_self hlam0 (one_le_pow₀ (by norm_num))
        linarith
      calc lam / 2 ^ j * ε₁ ≤ (lam + 1) * ε₁ := by gcongr
        _ = e := by rw [hε₁]; field_simp
    · intro z hz
      have hd := mean_dens (μ := μ) (K₁ := K₁) hE hHf hlaw hC₀ hchar hnR he0 hc2 hz hK₁
      have h9 : r + K₁ = n - (b₀ + (j + 1)) := by omega
      rw [h9] at hd
      rw [dens_prod hE]
      exact hd.trans h1.le
    · rw [mul_assoc 2 R] at hnear
      exact pl_pair hR hc h4 hnA hK₁ rfl rfl hcard hnear
    · have : (2 + C₃) / 4 ^ j = 1 / 4 ^ j + (1 / 4 ^ j + C₃ / 4 ^ j) := by ring
      rw [this]; exact add_le_add hee le_rfl
  have hfin := hP e he0.le (min_le_left _ _) (μ.prod (piU K₁)) (gm e) _ hdata
  rw [pl_regroup hφc hφ0 (levelSpacing n) hE]
  exact hfin
end QS
end

/-! ### Part NearChain -/
section
open Matrix MeasureTheory Filter Topology
namespace QS
open QuantumSun

lemma pauliX_sq {k : ℕ} (i : Fin k) : pauliX i * pauliX i = 1 := by
  ext s t
  rw [Matrix.mul_apply, Finset.sum_eq_single (Function.update s i (!s i))]
  · simp only [pauliX, Matrix.of_apply, if_true, one_mul, Function.update_self, Bool.not_not, Function.update_idem,
      Function.update_eq_self, Matrix.one_apply, eq_comm]
  · intro u _ hu
    simp only [pauliX, Matrix.of_apply, hu, if_false, zero_mul]
  · intro h; exact absurd (Finset.mem_univ _) h

lemma nearPairs_mono {ι : Type*} [Fintype ι] [DecidableEq ι] (E : ι → ℝ) {d d' : ℝ} (h : d ≤ d') : nearPairs E d ≤ nearPairs E d' := by
  unfold nearPairs
  exact Finset.card_le_card (Finset.monotone_filter_right _ fun J _ hJ => le_trans hJ h)

/-- Mean number of near pairs of the doubled inner chain. -/
theorem near_chain {b : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (hadm : Admissible hB)
    {α : ℝ} (h0 : 0 ≤ α) (h1 : 2 * α ^ 2 < 1) :
    ∃ Q : ℝ, 0 ≤ Q ∧ ∀ r i j : ℕ,
      (∫⁻ ω : Disorder r, (nearPairs (chainH_isHermitian hB (pauliX_isHermitian 0) α ω).eigenvalues ((1 / 2) ^ (i + j)) : ENNReal)
        ∂disorderLaw r) * ENNReal.ofReal (j / 2) ≤
      ENNReal.ofReal (2 ^ (b + 2 + r) * (Q + 4 * 2 ^ (b + 2 + r) * (1 / 2) ^ i)) := by
  have hX := pauliX_isHermitian (0 : Fin (b + 1))
  have hX2 := pauliX_sq (0 : Fin (b + 1))
  have hd : Dd 1 (dbl HB) ≠ ⊤ := by
    rw [Dd_dbl 1 hB, Dd_diagonal one_pos fun p : Spins (b + 1) × Bool => eb p.2 * hB.eigenvalues p.1]
    refine ENNReal.sum_ne_top.2 fun J hJ => ?_
    obtain ⟨_, _, hne⟩ := Finset.mem_offDiag.1 hJ
    refine rk_ne_top (fun h2 => ?_) one_pos
    obtain ⟨⟨a, x⟩, ⟨a', x'⟩⟩ := J
    simp only [ne_eq, Prod.mk.injEq, not_and] at hne
    simp only at h2
    cases x <;> cases x' <;> simp only [eb, if_true, Bool.false_eq_true, if_false] at h2
    · exact hadm.1 a a' (fun h3 => hne h3 rfl) (by linarith)
    · exact hadm.2 a a' (by linarith)
    · exact hadm.2 a a' (by linarith)
    · exact hadm.1 a a' (fun h3 => hne h3 rfl) (by linarith)
  obtain ⟨Q, hQ, hP⟩ := deficit_bound (dbl_isHermitian hB) (dbl_isHermitian hX) (dbl_sq hX2) hd h0 h1
  refine ⟨Q, hQ, fun r i j => ?_⟩
  have h2 := hP r i
  have hcard : ((Fintype.card (Spins (b + 1) × Bool) : ℝ) * 2 ^ r) = 2 ^ (b + 2 + r) := by
    simp only [Fintype.card_prod, Fintype.card_fun, Fintype.card_bool, Fintype.card_fin]
    push_cast; ring
  rw [hcard] at h2
  refine le_trans ?_ h2
  rw [← lintegral_mul_const' _ _ ENNReal.ofReal_ne_top]
  refine lintegral_mono fun ω => ?_
  refine (nearPairs_le _ i j).trans (le_of_eq ?_)
  rw [← Dd_dbl _ (chainH_isHermitian hB hX α ω), ← Dd_submatrix _ (dblE (Spins (b + 1)) r), ← chainH_dbl]

/-- Near pairs of the inner chain are negligible at the scale of the level spacing. -/
theorem near_small {b : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (hadm : Admissible hB)
    {α : ℝ} (h0 : 0 ≤ α) (h1 : 2 * α ^ 2 < 1) {c ρ ε₀ : ℝ} (hc : 0 < c) (hρ : 0 < ρ) (hε₀ : 0 < ε₀) :
    ∃ n₀ : ℕ, ∀ r K n : ℕ, n₀ ≤ n → n = b + 1 + r + K → c * n ≤ K →
      ∫⁻ ω : Disorder r, (nearPairs (chainH_isHermitian hB (pauliX_isHermitian 0) α ω).eigenvalues (ρ * levelSpacing n) : ENNReal)
        ∂disorderLaw r ≤ ENNReal.ofReal (ε₀ * 2 ^ (b + 1 + r)) := by
  have hpi := Real.pi_pos
  obtain ⟨Q, hQ, hP⟩ := near_chain hB hadm h0 h1
  obtain ⟨j, hj⟩ := exists_nat_ge (4 * (Q + 4) / ε₀)
  have hj0 : (0:ℝ) < j := lt_of_lt_of_le (by positivity) hj
  -- smallness of the spacing
  have hlim : Tendsto (fun K : ℕ => ρ * ((1 / 2 : ℝ) ^ K + 2 * Real.pi / c * ((K:ℝ) * (1 / 2 : ℝ) ^ K))) atTop (𝓝 0) := by
    have t1 : Tendsto (fun n : ℕ => (n:ℝ) * (1 / 2 : ℝ) ^ n) atTop (𝓝 0) := by
      simpa using tendsto_pow_const_mul_const_pow_of_abs_lt_one 1 (r := (1 / 2 : ℝ)) (by rw [abs_of_pos] <;> norm_num)
    have t2 : Tendsto (fun n : ℕ => (1 / 2 : ℝ) ^ n) atTop (𝓝 0) :=
      tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)
    simpa using (t2.add (t1.const_mul (2 * Real.pi / c))).const_mul ρ
  obtain ⟨K₀, hK₀⟩ := eventually_atTop.1 (hlim.eventually (gt_mem_nhds (show (0:ℝ) < (1 / 2) ^ (1 + j) by positivity)))
  obtain ⟨n₀, hn₀⟩ := exists_nat_ge ((K₀:ℝ) / c)
  refine ⟨n₀, fun r K n hn hnK hcK => ?_⟩
  have hKK : K₀ ≤ K := by
    have h2 : (K₀:ℝ) ≤ c * n := by
      have h3 : (K₀:ℝ) / c ≤ n := hn₀.trans (by exact_mod_cast hn)
      rw [div_le_iff₀ hc] at h3; linarith
    exact_mod_cast h2.trans hcK
  have hw : ρ * levelSpacing n ≤ (1 / 2) ^ (b + 2 + r + j) := by
    have h2 := (hK₀ K hKK).le
    have h3 : Real.sqrt (2 * Real.pi * n) ≤ 1 + 2 * Real.pi / c * K := by
      have h4 : (n:ℝ) ≤ K / c := by rw [le_div_iff₀ hc]; linarith
      have h5 : 2 * Real.pi * n ≤ 2 * Real.pi / c * K := by
        calc 2 * Real.pi * n ≤ 2 * Real.pi * (K / c) := by gcongr
          _ = _ := by ring
      rw [Real.sqrt_le_left (by positivity)]
      nlinarith [show (0:ℝ) ≤ 2 * Real.pi / c * K by positivity]
    have h6 : Real.sqrt (1 / 12) ≤ 1 := by rw [Real.sqrt_le_left (by norm_num)]; norm_num
    have h7 : ((1:ℝ) / 2) ^ n = (1 / 2) ^ (b + 1 + r) * (1 / 2) ^ K := by rw [hnK, pow_add]
    calc ρ * levelSpacing n = Real.sqrt (1 / 12) * ((1 / 2) ^ (b + 1 + r) * (ρ * ((1 / 2) ^ K * Real.sqrt (2 * Real.pi * n)))) := by
          unfold levelSpacing; rw [h7]; ring
      _ ≤ 1 * ((1 / 2) ^ (b + 1 + r) * (ρ * ((1 / 2) ^ K * (1 + 2 * Real.pi / c * K)))) := by gcongr
      _ = (1 / 2) ^ (b + 1 + r) * (ρ * ((1 / 2 : ℝ) ^ K + 2 * Real.pi / c * ((K:ℝ) * (1 / 2 : ℝ) ^ K))) := by ring
      _ ≤ (1 / 2) ^ (b + 1 + r) * (1 / 2) ^ (1 + j) := by gcongr
      _ = _ := by rw [← pow_add]; congr 1; ring
  have h8 := hP r (b + 2 + r) j
  have h9 : (2:ℝ) ^ (b + 2 + r) * (Q + 4 * 2 ^ (b + 2 + r) * (1 / 2) ^ (b + 2 + r)) = 2 ^ (b + 2 + r) * (Q + 4) := by
    have : (2:ℝ) ^ (b + 2 + r) * (1 / 2) ^ (b + 2 + r) = 1 := by rw [← mul_pow]; norm_num
    rw [mul_assoc 4, this, mul_one]
  rw [h9] at h8
  calc _ ≤ ∫⁻ ω : Disorder r, (nearPairs (chainH_isHermitian hB (pauliX_isHermitian 0) α ω).eigenvalues
          ((1 / 2) ^ (b + 2 + r + j)) : ENNReal) ∂disorderLaw r := by
        refine lintegral_mono fun ω => ?_
        exact Nat.cast_le.2 (nearPairs_mono _ hw)
    _ ≤ ENNReal.ofReal (2 ^ (b + 2 + r) * (Q + 4)) / ENNReal.ofReal (j / 2) := by
        rw [ENNReal.le_div_iff_mul_le (Or.inl (ENNReal.ofReal_pos.2 (by positivity)).ne') (Or.inl ENNReal.ofReal_ne_top)]
        exact h8
    _ = ENNReal.ofReal (2 ^ (b + 2 + r) * (Q + 4) / (j / 2)) := (ENNReal.ofReal_div_of_pos (by positivity)).symm
    _ ≤ _ := by
        refine ENNReal.ofReal_le_ofReal ?_
        rw [div_le_iff₀ (by positivity)]
        rw [div_le_iff₀ hε₀] at hj
        have h10 : (2:ℝ) ^ (b + 2 + r) = 2 * 2 ^ (b + 1 + r) := by ring
        rw [h10]
        have h11 : (0:ℝ) < 2 ^ (b + 1 + r) := by positivity
        nlinarith
end QS
end

/-! ### Part Grid -/
section
open Filter Topology
namespace QS

/-- Step approximation of a function on a grid. -/
lemma step_approx {φ : ℝ → ℝ} {x : ℕ → ℝ} {ε : ℝ} (hx : StrictMono x) (y : ℝ)
    (hosc : ∀ i, x i ≤ y → y < x (i + 1) → |φ y - φ (x i)| ≤ ε) : ∀ M : ℕ,
    let S := ∑ i ∈ Finset.range M, φ (x i) * ((if y < x (i + 1) then 1 else 0) - (if y < x i then 1 else 0))
    (y < x 0 → S = 0) ∧ (x M ≤ y → S = 0) ∧ (x 0 ≤ y → y < x M → |φ y - S| ≤ ε) := by
  intro M
  induction M with
  | zero => simp only [Finset.range_zero, Finset.sum_empty]; exact ⟨fun _ => trivial, fun _ => trivial, fun h1 h2 => absurd h2 (not_lt.2 h1)⟩
  | succ M ih =>
    simp only at ih ⊢
    obtain ⟨h1, h2, h3⟩ := ih
    rw [Finset.sum_range_succ]
    have hM : x M < x (M + 1) := hx (Nat.lt_succ_self M)
    have h0M : x 0 ≤ x M := hx.monotone (Nat.zero_le M)
    refine ⟨fun h => ?_, fun h => ?_, fun h h' => ?_⟩
    · have a1 : y < x M := lt_of_lt_of_le h h0M
      rw [h1 h]; simp [a1, a1.trans hM]
    · have a1 : ¬ y < x M := not_lt.2 (hM.le.trans h)
      rw [h2 (hM.le.trans h)]; simp [a1, not_lt.2 h]
    · by_cases a1 : y < x M
      · have := h3 h a1
        simpa [a1, a1.trans hM] using this
      · have a2 := not_lt.1 a1
        rw [h2 a2]
        simpa [a1, h'] using hosc M a2 h'

/-- The step function. -/
noncomputable def stepS (φ : ℝ → ℝ) (x : ℕ → ℝ) (M : ℕ) (y : ℝ) : ℝ :=
  ∑ i ∈ Finset.range M, φ (x i) * ((if y < x (i + 1) then 1 else 0) - (if y < x i then 1 else 0))

lemma stepS_close {φ : ℝ → ℝ} {x : ℕ → ℝ} {ε : ℝ} (hx : StrictMono x) (M : ℕ)
    (hosc : ∀ y i, x i ≤ y → y < x (i + 1) → |φ y - φ (x i)| ≤ ε) (hφ : ∀ y, y < x 0 ∨ x M ≤ y → φ y = 0) (y : ℝ) :
    |φ y - stepS φ x M y| ≤ ε * ((if y < x M then 1 else 0) - (if y < x 0 then 1 else 0)) := by
  have h0M : x 0 ≤ x M := hx.monotone (Nat.zero_le M)
  obtain ⟨h1, h2, h3⟩ := step_approx hx y (hosc y) M
  by_cases a1 : y < x 0
  · have a2 : y < x M := lt_of_lt_of_le a1 h0M
    have e1 : stepS φ x M y = 0 := h1 a1
    rw [hφ y (Or.inl a1), e1]; simp [a1, a2]
  · by_cases a2 : y < x M
    · have h4 : |φ y - stepS φ x M y| ≤ ε := h3 (not_lt.1 a1) a2
      simpa [a1, a2] using h4
    · have e1 : stepS φ x M y = 0 := h2 (not_lt.1 a2)
      rw [hφ y (Or.inr (not_lt.1 a2)), e1]; simp [a1, a2]

lemma stepS_sum (φ : ℝ → ℝ) (x : ℕ → ℝ) (M : ℕ) {A : Type*} [Fintype A] (u : A → ℝ) :
    ∑ a, stepS φ x M (u a) = ∑ i ∈ Finset.range M,
      φ (x i) * ((∑ a, if u a < x (i + 1) then (1:ℝ) else 0) - ∑ a, if u a < x i then (1:ℝ) else 0) := by
  unfold stepS
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Finset.mul_sum, Finset.sum_sub_distrib]

lemma stepS_family {φ : ℝ → ℝ} {x : ℕ → ℝ} {ε : ℝ} (hx : StrictMono x) (M : ℕ)
    (hosc : ∀ y i, x i ≤ y → y < x (i + 1) → |φ y - φ (x i)| ≤ ε) (hφ : ∀ y, y < x 0 ∨ x M ≤ y → φ y = 0)
    {A : Type*} [Fintype A] (u : A → ℝ) : |∑ a, φ (u a) - ∑ a, stepS φ x M (u a)| ≤
      ε * ((∑ a, if u a < x M then (1:ℝ) else 0) - ∑ a, if u a < x 0 then (1:ℝ) else 0) := by
  rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, Finset.mul_sum]
  exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun a _ => stepS_close hx M hosc hφ (u a))

/-- If two families of points have the same counting function on a grid, the linear statistics are close. -/
lemma grid_sum {φ : ℝ → ℝ} {x : ℕ → ℝ} {ε : ℝ} (hx : StrictMono x) (M : ℕ)
    (hosc : ∀ y i, x i ≤ y → y < x (i + 1) → |φ y - φ (x i)| ≤ ε) (hφ : ∀ y, y < x 0 ∨ x M ≤ y → φ y = 0)
    {T T' : Type*} [Fintype T] [Fintype T'] (e : T → ℝ) (l : T' → ℝ)
    (hc : ∀ i ≤ M, (∑ t, if e t < x i then (1:ℝ) else 0) = ∑ p, if l p < x i then (1:ℝ) else 0) :
    |∑ t, φ (e t) - ∑ p, φ (l p)| ≤ 2 * ε * ((∑ p, if l p < x M then (1:ℝ) else 0) - ∑ p, if l p < x 0 then (1:ℝ) else 0) := by
  have hEq : ∑ t, stepS φ x M (e t) = ∑ p, stepS φ x M (l p) := by
    rw [stepS_sum, stepS_sum]
    refine Finset.sum_congr rfl fun i hi => ?_
    have hi' := Finset.mem_range.1 hi
    rw [hc i (by omega), hc (i + 1) (by omega)]
  have h1 := stepS_family hx M hosc hφ e
  have h2 := stepS_family hx M hosc hφ l
  rw [hc M le_rfl, hc 0 (Nat.zero_le M), hEq] at h1
  have h3 : ∑ t, φ (e t) - ∑ p, φ (l p) =
      (∑ t, φ (e t) - ∑ p, stepS φ x M (l p)) - (∑ p, φ (l p) - ∑ p, stepS φ x M (l p)) := by ring
  rw [h3]
  refine (abs_sub _ _).trans ?_
  linarith

/-- The grid for a test function; its range does not depend on the mesh. -/
theorem exists_grid {φ : ℝ → ℝ} (hφc : Continuous φ) (hφs : HasCompactSupport φ) :
    ∃ R : ℝ, 0 < R ∧ ∀ ε : ℝ, 0 < ε → ∃ (M : ℕ) (x : ℕ → ℝ), StrictMono x ∧
      (∀ y i, x i ≤ y → y < x (i + 1) → |φ y - φ (x i)| ≤ ε) ∧
      (∀ y, y < x 0 ∨ x M ≤ y → φ y = 0) ∧ -R ≤ x 0 ∧ x M ≤ R := by
  obtain ⟨R₀, hR₀⟩ := hφs.isCompact.isBounded.subset_closedBall 0
  have hzero : ∀ y, R₀ < |y| → φ y = 0 := fun y hy => by
    by_contra h
    have h2 := hR₀ (subset_tsupport φ h)
    rw [Metric.mem_closedBall, Real.dist_eq, sub_zero] at h2
    exact absurd hy (not_lt.2 h2)
  set R₁ := max R₀ 0 + 1 with hR₁
  have hR₁0 : 0 < R₁ := by have := le_max_right R₀ 0; linarith
  have hR₁1 : R₀ < R₁ := by have := le_max_left R₀ 0; linarith
  refine ⟨R₁ + 1, by linarith, fun ε hε => ?_⟩
  have huc : UniformContinuous φ := hφs.uniformContinuous_of_continuous hφc
  obtain ⟨d₀, hd₀, hdist⟩ := Metric.uniformContinuous_iff.1 huc ε hε
  set d := min d₀ 1 with hd'
  have hd : 0 < d := lt_min hd₀ one_pos
  have hd1 : d ≤ 1 := min_le_right _ _
  have hdd : d ≤ d₀ := min_le_left _ _
  set M := ⌈2 * R₁ / d⌉₊ with hM
  have hMd : 2 * R₁ ≤ M * d := by
    have := Nat.le_ceil (2 * R₁ / d); rwa [div_le_iff₀ hd] at this
  have hMd' : M * d ≤ 2 * R₁ + d := by
    have h1 : (M:ℝ) < 2 * R₁ / d + 1 := Nat.ceil_lt_add_one (by positivity)
    have h2 := mul_le_mul_of_nonneg_right h1.le hd.le
    rwa [add_mul, div_mul_cancel₀ _ hd.ne', one_mul] at h2
  refine ⟨M, fun i => -R₁ + i * d, fun i j hij => ?_, fun y i h1 h2 => ?_, fun y hy => ?_, ?_, ?_⟩
  · have : (i:ℝ) < j := by exact_mod_cast hij
    simp only; nlinarith
  · simp only at h1 h2 ⊢
    push_cast at h2
    have := hdist (a := y) (b := -R₁ + i * d) (by rw [Real.dist_eq, abs_of_nonneg (by linarith)]; linarith)
    rw [Real.dist_eq] at this; exact this.le
  · refine hzero y (lt_of_lt_of_le hR₁1 ?_)
    simp only [Nat.cast_zero, zero_mul, add_zero] at hy
    rcases hy with hy | hy
    · rw [abs_of_neg (by linarith)]; linarith
    · rw [abs_of_nonneg (by linarith)]; linarith
  · simp only [Nat.cast_zero, zero_mul, add_zero]; linarith
  · simp only; linarith
end QS
end

/-! ### Part Compare -/
section
open Matrix MeasureTheory Filter Topology
namespace QS
open QuantumSun

lemma abs_exp_neg_sub_le {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) : |Real.exp (-a) - Real.exp (-b)| ≤ |a - b| := by
  wlog h : a ≤ b generalizing a b with H
  · rw [abs_sub_comm, abs_sub_comm a b]; exact H hb ha (not_le.1 h).le
  have h1 : Real.exp (-b) ≤ Real.exp (-a) := Real.exp_le_exp.2 (by linarith)
  rw [abs_of_nonneg (by linarith), abs_of_nonpos (by linarith)]
  have h2 : Real.exp (-b) = Real.exp (-a) * Real.exp (-(b - a)) := by rw [← Real.exp_add]; congr 1; ring
  have h3 : 1 - (b - a) ≤ Real.exp (-(b - a)) := by have := Real.add_one_le_exp (-(b - a)); linarith
  have h4 : Real.exp (-a) ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
  have h5 : 0 ≤ Real.exp (-a) := (Real.exp_pos _).le
  rw [h2]
  nlinarith

lemma abs_exp_neg_sub_le_one {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) : |Real.exp (-a) - Real.exp (-b)| ≤ 1 := by
  have h1 : Real.exp (-a) ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
  have h2 : Real.exp (-b) ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
  have h3 := Real.exp_pos (-a)
  have h4 := Real.exp_pos (-b)
  rw [abs_le]; constructor <;> linarith

lemma sum_ite_card {T : Type*} [Fintype T] (u : T → ℝ) {w : ℝ} (hw : 0 < w) (y : ℝ) :
    (∑ t, if u t / w < y then (1:ℝ) else 0) = Fintype.card {t // u t < y * w} := by
  classical
  rw [Finset.sum_boole, Fintype.card_subtype]
  congr 2
  ext t
  simp [div_lt_iff₀ hw]

variable {ι : Type*} [Fintype ι] [DecidableEq ι] {K : ℕ}

/-- Coupled and decoupled linear statistics are close, for fixed inner disorder and fixed couplings. -/
theorem compare_fixed {φ : ℝ → ℝ} (hφ0 : ∀ y, 0 ≤ φ y) {M : ℕ} {x : ℕ → ℝ} {R ε : ℝ} (hR : 0 < R) (hε : 0 ≤ ε)
    (hx : StrictMono x) (hosc : ∀ y i, x i ≤ y → y < x (i + 1) → |φ y - φ (x i)| ≤ ε)
    (hφx : ∀ y, y < x 0 ∨ x M ≤ y → φ y = 0) (hx0 : -R ≤ x 0) (hxM : x M ≤ R)
    (hK : 2 ≤ K) (E : ι → ℝ) (X : Matrix ι ι ℂ) (hrow : ∀ a, ∑ b, ‖X a b‖ ^ 2 = 1) {v : Fin K → ℝ} {δ : ℝ}
    (hv : ∀ s, |v s| ≤ δ) {η : ℝ} (h0 : 0 < η) (h1 : η ≤ 1)
    (hH : ∀ h, (diagonal (fun p : ι × Spins K => ((E p.1 + spinSum p.2 h : ℝ) : ℂ)) + offV X v).IsHermitian)
    {w : ℝ} (hw : 0 < w) (hRw : R * w ≤ 1) :
    ∫⁻ h, ENNReal.ofReal |Real.exp (-∑ t, φ ((hH h).eigenvalues t / w)) -
        Real.exp (-∑ p : ι × Spins K, φ ((E p.1 + spinSum p.2 h) / w))| ∂piU K ≤
      (M + 1 : ℕ) * ENNReal.ofReal (Fintype.card (ι × Spins K) * (2 * η + K * δ ^ 2 * (2 * Lc η ^ 2))) +
        ENNReal.ofReal (2 * ε) * (Fintype.card (ι × Spins K) * ENNReal.ofReal (Ca * (R * w) / Real.sqrt K)) := by
  set lev : ι × Spins K → (Fin K → ℝ) → ℝ := fun p h => E p.1 + spinSum p.2 h with hlev
  set Bad : ℕ → Set (Fin K → ℝ) := fun i =>
    {h | Fintype.card {t // (hH h).eigenvalues t < x i * w} ≠ Fintype.card {p : ι × Spins K // E p.1 + spinSum p.2 h < x i * w}} with hBad
  set BB : Set (Fin K → ℝ) := ⋃ i ∈ Finset.range (M + 1), Bad i with hBB
  set W := toMeasurable (piU K) BB with hW
  have hWm : MeasurableSet W := measurableSet_toMeasurable _ _
  have hWle : piU K W ≤ (M + 1 : ℕ) * ENNReal.ofReal (Fintype.card (ι × Spins K) * (2 * η + K * δ ^ 2 * (2 * Lc η ^ 2))) := by
    rw [hW, measure_toMeasurable]
    calc piU K BB ≤ ∑ i ∈ Finset.range (M + 1), piU K (Bad i) := measure_biUnion_finset_le _ _
      _ ≤ ∑ _i ∈ Finset.range (M + 1), ENNReal.ofReal (Fintype.card (ι × Spins K) * (2 * η + K * δ ^ 2 * (2 * Lc η ^ 2))) :=
          Finset.sum_le_sum fun i _ => decouple hK E X hrow hv (x i * w) h0 h1 hH
      _ = _ := by rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
  set V : ι × Spins K → Set (Fin K → ℝ) := fun p => {h | |lev p h| ≤ R * w} with hV
  have hlm : ∀ p, Measurable (lev p) := fun p => measurable_const.add (measurable_spinSum p.2)
  have hVm : ∀ p, MeasurableSet (V p) := fun p =>
    measurableSet_le (continuous_abs.measurable.comp (hlm p)) measurable_const
  have hpt : ∀ h, ENNReal.ofReal |Real.exp (-∑ t, φ ((hH h).eigenvalues t / w)) - Real.exp (-∑ p, φ (lev p h / w))| ≤
      W.indicator 1 h + ENNReal.ofReal (2 * ε) * ∑ p, (V p).indicator 1 h := fun h => by
    have s1 : 0 ≤ ∑ t, φ ((hH h).eigenvalues t / w) := Finset.sum_nonneg fun t _ => hφ0 _
    have s2 : 0 ≤ ∑ p, φ (lev p h / w) := Finset.sum_nonneg fun t _ => hφ0 _
    by_cases hin : h ∈ W
    · rw [Set.indicator_of_mem hin]
      refine le_trans ?_ le_self_add
      rw [Pi.one_apply, ← ENNReal.ofReal_one]
      exact ENNReal.ofReal_le_ofReal (abs_exp_neg_sub_le_one s1 s2)
    · have hnB : h ∉ BB := fun hb => hin (subset_toMeasurable _ _ hb)
      have hc : ∀ i ≤ M, (∑ t, if (hH h).eigenvalues t / w < x i then (1:ℝ) else 0) = ∑ p, if lev p h / w < x i then (1:ℝ) else 0 := by
        intro i hi
        rw [sum_ite_card _ hw, sum_ite_card _ hw]
        by_contra hne
        refine hnB (Set.mem_iUnion₂.2 ⟨i, Finset.mem_range.2 (by omega), fun heq => hne ?_⟩)
        exact_mod_cast heq
      have h2 := grid_sum hx M hosc hφx (fun t => (hH h).eigenvalues t / w) (fun p => lev p h / w) hc
      have h3 : (∑ p, if lev p h / w < x M then (1:ℝ) else 0) - (∑ p, if lev p h / w < x 0 then (1:ℝ) else 0) ≤
          ∑ p, if |lev p h| ≤ R * w then (1:ℝ) else 0 := by
        rw [← Finset.sum_sub_distrib]
        refine Finset.sum_le_sum fun p _ => ?_
        by_cases a1 : lev p h / w < x M
        · by_cases a2 : lev p h / w < x 0
          · simp only [a1, a2, if_true, sub_self]; split_ifs <;> norm_num
          · have a3 : |lev p h| ≤ R * w := by
              rw [div_lt_iff₀ hw] at a1 a2
              have b1 := mul_le_mul_of_nonneg_right hxM hw.le
              have b2 := mul_le_mul_of_nonneg_right hx0 hw.le
              rw [abs_le]; constructor <;> linarith
            simp [a1, a2, a3]
        · simp only [a1, if_false, zero_sub]
          have b1 : (0:ℝ) ≤ if lev p h / w < x 0 then 1 else 0 := by split_ifs <;> norm_num
          have b2 : (0:ℝ) ≤ if |lev p h| ≤ R * w then 1 else 0 := by split_ifs <;> norm_num
          linarith
      refine le_trans ?_ le_add_self
      have h4 : ∑ p, (V p).indicator (1 : (Fin K → ℝ) → ENNReal) h = ENNReal.ofReal (∑ p, if |lev p h| ≤ R * w then (1:ℝ) else 0) := by
        rw [ENNReal.ofReal_sum_of_nonneg fun p _ => by split_ifs <;> norm_num]
        refine Finset.sum_congr rfl fun p _ => ?_
        by_cases a : |lev p h| ≤ R * w
        · rw [Set.indicator_of_mem (show h ∈ V p from a)]; simp [a]
        · rw [Set.indicator_of_notMem (show h ∉ V p from a)]; simp [a]
      rw [h4, ← ENNReal.ofReal_mul (by positivity)]
      refine ENNReal.ofReal_le_ofReal ((abs_exp_neg_sub_le s1 s2).trans (h2.trans ?_))
      exact mul_le_mul_of_nonneg_left h3 (by positivity)
  have hsm : Measurable fun h => ∑ p, (V p).indicator (1 : (Fin K → ℝ) → ENNReal) h :=
    Finset.measurable_fun_sum _ fun p _ => measurable_one.indicator (hVm p)
  calc _ ≤ ∫⁻ h, (W.indicator 1 h + ENNReal.ofReal (2 * ε) * ∑ p, (V p).indicator 1 h) ∂piU K := lintegral_mono hpt
    _ = piU K W + ENNReal.ofReal (2 * ε) * ∑ p, piU K (V p) := by
        rw [lintegral_add_right _ (hsm.const_mul _), lintegral_const_mul _ hsm,
          lintegral_finset_sum _ fun p _ => measurable_one.indicator (hVm p), lintegral_indicator_one hWm]
        congr 2
        exact Finset.sum_congr rfl fun p _ => lintegral_indicator_one (hVm p)
    _ ≤ _ := by
        refine add_le_add hWle (mul_le_mul_right ?_ _)
        calc ∑ p, piU K (V p) ≤ ∑ _p : ι × Spins K, ENNReal.ofReal (Ca * (R * w) / Real.sqrt K) :=
              Finset.sum_le_sum fun p _ => single_anti (by omega) p.2 (E p.1) (by positivity) hRw
          _ = _ := by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
end QS
end

/-! ### Part Final1 -/
section
open Filter Topology
namespace QS
open QuantumSun

lemma Lc_quarter (n : ℕ) : 0 ≤ Lc ((1 / 4) ^ n) ∧ Lc ((1 / 4) ^ n) ≤ 3 + 6 * n := by
  have h4 : 0 ≤ Real.log 4 := Real.log_nonneg (by norm_num)
  have h5 : Real.log 4 ≤ 3 := by have := Real.log_le_sub_one_of_pos (show (0:ℝ) < 4 by norm_num); linarith
  have h1 : Lc ((1 / 4) ^ n) = 3 + 2 * (n * Real.log 4) := by
    unfold Lc
    have : (1:ℝ) / (1 / 4) ^ n = 4 ^ n := by rw [_root_.one_div_pow, one_div_one_div]
    rw [this, Real.log_pow]
  have hn : (0:ℝ) ≤ n := Nat.cast_nonneg n
  rw [h1]
  constructor
  · positivity
  · nlinarith

/-- The choice of the number of outer spins. -/
lemma exists_q {θ : ℝ} (h0 : 0 ≤ θ) (h1 : θ < 1) : ∃ q : ℕ, 2 ≤ q ∧ 2 * θ ^ (q - 1) < 1 := by
  have h2 := (tendsto_pow_atTop_nhds_zero_of_lt_one h0 h1).eventually (gt_mem_nhds (show (0:ℝ) < 1 / 2 by norm_num))
  obtain ⟨N, hN⟩ := eventually_atTop.1 h2
  refine ⟨N + 2, by omega, ?_⟩
  have := hN (N + 2 - 1) (by omega)
  linarith

/-- The probability that the coupling changes a counting function tends to zero. -/
lemma bad_small {α : ℝ} (h0 : 0 ≤ α) (h1 : 2 * α ^ 2 < 1) (b M : ℕ) {q : ℕ} (hq : 2 ≤ q) (hq1 : 2 * (2 * α ^ 2) ^ (q - 1) < 1)
    {η : ℝ} (hη : 0 < η) : ∀ᶠ m : ℕ in atTop,
    ((M + 1 : ℕ) : ℝ) * (2 ^ (b + 1 + m) * (2 * (1 / 4) ^ (b + 1 + m) +
      ((m / q : ℕ) : ℝ) * (α ^ (m - m / q)) ^ 2 * (2 * Lc ((1 / 4) ^ (b + 1 + m)) ^ 2))) ≤ η := by
  set β := 2 * (2 * α ^ 2) ^ (q - 1) with hβ
  have hβ0 : 0 ≤ β := by positivity
  -- polynomial times exponential
  have t0 : ∀ k : ℕ, Tendsto (fun K : ℕ => (K:ℝ) ^ k * β ^ K) atTop (𝓝 0) := fun k =>
    tendsto_pow_const_mul_const_pow_of_abs_lt_one k (by rw [abs_of_nonneg hβ0]; exact hq1)
  set P : ℝ := (b + 1 + q) with hP
  have t1 : Tendsto (fun K : ℕ => (P + q * K) * (3 + 6 * (P + q * K)) ^ 2 * β ^ K) atTop (𝓝 0) := by
    have e : ∀ K : ℕ, (P + q * K) * (3 + 6 * (P + q * K)) ^ 2 * β ^ K =
        (P * (3 + 6 * P) ^ 2) * ((K:ℝ) ^ 0 * β ^ K) + (q * (3 + 6 * P) ^ 2 + 12 * P * q * (3 + 6 * P)) * ((K:ℝ) ^ 1 * β ^ K) +
        (12 * q ^ 2 * (3 + 6 * P) + 36 * P * q ^ 2) * ((K:ℝ) ^ 2 * β ^ K) + (36 * q ^ 3) * ((K:ℝ) ^ 3 * β ^ K) := fun K => by ring
    simp only [e]
    have := ((((t0 0).const_mul (P * (3 + 6 * P) ^ 2)).add ((t0 1).const_mul (q * (3 + 6 * P) ^ 2 + 12 * P * q * (3 + 6 * P)))).add
      ((t0 2).const_mul (12 * q ^ 2 * (3 + 6 * P) + 36 * P * q ^ 2))).add ((t0 3).const_mul (36 * (q:ℝ) ^ 3))
    simpa using this
  have t2 : Tendsto (fun m : ℕ => (P + q * ((m / q : ℕ) : ℝ)) * (3 + 6 * (P + q * ((m / q : ℕ) : ℝ))) ^ 2 * β ^ (m / q)) atTop (𝓝 0) :=
    t1.comp (Nat.tendsto_div_const_atTop (by omega))
  have t3 : Tendsto (fun m : ℕ => (1 / 2 : ℝ) ^ m) atTop (𝓝 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)
  have t4 : Tendsto (fun m : ℕ => ((M + 1 : ℕ) : ℝ) * (2 * (1 / 2 : ℝ) ^ m + 2 ^ (b + 1) * 2 *
      ((P + q * ((m / q : ℕ) : ℝ)) * (3 + 6 * (P + q * ((m / q : ℕ) : ℝ))) ^ 2 * β ^ (m / q)))) atTop (𝓝 0) := by
    have := ((t3.const_mul 2).add (t2.const_mul (2 ^ (b + 1) * 2))).const_mul ((M + 1 : ℕ) : ℝ)
    simpa using this
  filter_upwards [t4.eventually (gt_mem_nhds hη)] with m hm
  refine le_trans ?_ hm.le
  refine mul_le_mul_of_nonneg_left ?_ (Nat.cast_nonneg _)
  set K := m / q with hK
  set r := m - K with hr
  have hKm : K ≤ m := Nat.div_le_self _ _
  have hmq : m < q * (K + 1) := by
    have := Nat.lt_mul_div_succ m (show 0 < q by omega); exact this
  have hqK : q * K ≤ m := Nat.mul_div_le m q
  have hrK : (q - 1) * K ≤ r := by
    rw [Nat.sub_mul, one_mul]; omega
  obtain ⟨hL0, hL1⟩ := Lc_quarter (b + 1 + m)
  set n := b + 1 + m with hn
  have hnP : (n:ℝ) ≤ P + q * K := by
    have h2 : n ≤ b + 1 + q + q * K := by rw [hn]; nlinarith
    have h3 : (n:ℝ) ≤ ((b + 1 + q + q * K : ℕ) : ℝ) := by exact_mod_cast h2
    push_cast at h3; rw [hP]; linarith
  have hKn : (K:ℝ) ≤ n := by exact_mod_cast (show K ≤ n by omega)
  have a1 : (2:ℝ) ^ n * (2 * (1 / 4) ^ n) ≤ 2 * (1 / 2) ^ m := by
    have e1 : (2:ℝ) ^ n * (2 * (1 / 4) ^ n) = 2 * (1 / 2) ^ n := by
      have : (2:ℝ) ^ n * (1 / 4) ^ n = (1 / 2) ^ n := by rw [← mul_pow]; norm_num
      calc _ = 2 * ((2:ℝ) ^ n * (1 / 4) ^ n) := by ring
        _ = _ := by rw [this]
    rw [e1]
    have := pow_le_pow_of_le_one (show (0:ℝ) ≤ 1 / 2 by norm_num) (by norm_num) (show m ≤ n by omega)
    linarith
  have a2 : (2:ℝ) ^ n * (α ^ r) ^ 2 ≤ 2 ^ (b + 1) * β ^ K := by
    have e1 : (2:ℝ) ^ n * (α ^ r) ^ 2 = 2 ^ (b + 1) * (2 ^ K * (2 * α ^ 2) ^ r) := by
      have e2 : n = b + 1 + (K + r) := by omega
      rw [e2, pow_add, pow_add, mul_pow]; ring
    rw [e1]
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    calc (2:ℝ) ^ K * (2 * α ^ 2) ^ r ≤ 2 ^ K * (2 * α ^ 2) ^ ((q - 1) * K) := by
          refine mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one (by positivity) h1.le hrK) (by positivity)
      _ = β ^ K := by rw [pow_mul (2 * α ^ 2) (q - 1) K, ← mul_pow]
  have a3 : (K:ℝ) * Lc ((1 / 4) ^ n) ^ 2 ≤ (P + q * K) * (3 + 6 * (P + q * K)) ^ 2 := by
    have hn0 : (0:ℝ) ≤ n := Nat.cast_nonneg n
    have b1 : Lc ((1 / 4) ^ n) ≤ 3 + 6 * (P + q * K) := by linarith
    have b2 := pow_le_pow_left₀ hL0 b1 2
    exact mul_le_mul (hKn.trans hnP) b2 (by positivity) (hn0.trans hnP)
  calc (2:ℝ) ^ n * (2 * (1 / 4) ^ n + K * (α ^ r) ^ 2 * (2 * Lc ((1 / 4) ^ n) ^ 2)) =
        2 ^ n * (2 * (1 / 4) ^ n) + 2 * (2 ^ n * (α ^ r) ^ 2) * (K * Lc ((1 / 4) ^ n) ^ 2) := by ring
    _ ≤ 2 * (1 / 2) ^ m + 2 * (2 ^ (b + 1) * β ^ K) * ((P + q * K) * (3 + 6 * (P + q * K)) ^ 2) := by gcongr
    _ = _ := by ring

/-- Mean number of levels in a window. -/
lemma window_numbers {R c : ℝ} (hR : 0 < R) (hc : 0 < c) {n K : ℕ} (hn : 0 < n) (hK : c * n ≤ K) :
    (2:ℝ) ^ n * (Ca * (R * levelSpacing n) / Real.sqrt K) ≤ Ca * R / Real.sqrt c := by
  have hpi := Real.pi_pos
  have hCa := Ca_pos
  have hnR : (0:ℝ) < n := by exact_mod_cast hn
  have hK0 : (0:ℝ) < K := lt_of_lt_of_le (by positivity) hK
  have hsK : 0 < Real.sqrt K := Real.sqrt_pos.2 hK0
  have hsc : 0 < Real.sqrt c := Real.sqrt_pos.2 hc
  have h1 : (2:ℝ) ^ n * levelSpacing n = Real.sqrt (2 * Real.pi * n / 12) := by
    unfold levelSpacing
    have h2 : 2 * Real.pi * n / 12 = 1 / 12 * (2 * Real.pi * n) := by ring
    rw [h2, Real.sqrt_mul (by norm_num : (0:ℝ) ≤ 1 / 12) (2 * Real.pi * n)]
    have h3 : (2:ℝ) ^ n * (1 / 2) ^ n = 1 := by rw [← mul_pow]; norm_num
    calc _ = ((2:ℝ) ^ n * (1 / 2) ^ n) * (Real.sqrt (1 / 12) * Real.sqrt (2 * Real.pi * n)) := by ring
      _ = _ := by rw [h3, one_mul]
  have h4 : Real.sqrt (2 * Real.pi * n / 12) * Real.sqrt c ≤ Real.sqrt K := by
    rw [← Real.sqrt_mul (by positivity)]
    refine Real.sqrt_le_sqrt (le_trans ?_ hK)
    have h5 : 2 * Real.pi * n / 12 ≤ n := by
      rw [div_le_iff₀ (by norm_num)]; nlinarith [Real.pi_le_four]
    nlinarith
  have h6 : (2:ℝ) ^ n * (Ca * (R * levelSpacing n) / Real.sqrt K) = Ca * R * (Real.sqrt (2 * Real.pi * n / 12) / Real.sqrt K) := by
    rw [← h1]; ring
  rw [h6, show Ca * R / Real.sqrt c = Ca * R * (1 / Real.sqrt c) by ring]
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  rw [div_le_div_iff₀ hsK hsc]; linarith
end QS
end

/-! ### Part Final2 -/
section
open Matrix MeasureTheory Filter Topology
open scoped Kronecker
namespace QS
open QuantumSun
variable {b r K : ℕ}

/-- The transformed flip operator. -/
noncomputable def Xt {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (α : ℝ) (ω₁ : Disorder r) :
    Matrix (Spins (b + 1) × Spins r) (Spins (b + 1) × Spins r) ℂ :=
  star ((chainH_isHermitian hB (pauliX_isHermitian 0) α ω₁).eigenvectorUnitary : Matrix (Spins (b + 1) × Spins r) (Spins (b + 1) × Spins r) ℂ) *
    (pauliX 0 ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ)) *
    ((chainH_isHermitian hB (pauliX_isHermitian 0) α ω₁).eigenvectorUnitary : Matrix (Spins (b + 1) × Spins r) (Spins (b + 1) × Spins r) ℂ)

lemma flip_sq : ((pauliX (0 : Fin (b + 1))) ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ)) *
    ((pauliX (0 : Fin (b + 1))) ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ)) = 1 := by
  rw [← Matrix.mul_kronecker_mul, pauliX_sq, Matrix.one_mul, Matrix.one_kronecker_one]

lemma Xt_isHermitian {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (α : ℝ) (ω₁ : Disorder r) :
    (Xt hB α ω₁).IsHermitian := by
  unfold Xt
  have h := kronecker_isHermitian (pauliX_isHermitian (0 : Fin (b + 1))) (Matrix.isHermitian_one (n := Spins r) (α := ℂ))
  exact Matrix.isHermitian_conjTranspose_mul_mul _ h

lemma Xt_sq {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (α : ℝ) (ω₁ : Disorder r) :
    Xt hB α ω₁ * Xt hB α ω₁ = 1 := by
  unfold Xt
  set U := ((chainH_isHermitian hB (pauliX_isHermitian 0) α ω₁).eigenvectorUnitary :
    Matrix (Spins (b + 1) × Spins r) (Spins (b + 1) × Spins r) ℂ) with hU
  have h1 : star U * U = 1 := Unitary.coe_star_mul_self _
  have h2 : U * star U = 1 := Unitary.coe_mul_star_self _
  set Y := pauliX (0 : Fin (b + 1)) ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ) with hY
  have h3 : Y * Y = 1 := flip_sq
  calc star U * Y * U * (star U * Y * U) = star U * Y * (U * star U) * Y * U := by simp only [Matrix.mul_assoc]
    _ = star U * (Y * Y) * U := by rw [h2, Matrix.mul_one]; simp only [Matrix.mul_assoc]
    _ = 1 := by rw [h3, Matrix.mul_one, h1]

/-- The Hamiltonian in the eigenbasis of the inner chain. -/
lemma Ht_isHermitian {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (α : ℝ) (ω₁ : Disorder r)
    (v h : Fin K → ℝ) : (diagonal (fun p : (Spins (b + 1) × Spins r) × Spins K =>
      (((chainH_isHermitian hB (pauliX_isHermitian 0) α ω₁).eigenvalues p.1 + spinSum p.2 h : ℝ) : ℂ)) + offV (Xt hB α ω₁) v).IsHermitian := by
  rw [← blockH_diagonal]
  refine blockH_isHermitian ?_ (Xt_isHermitian hB α ω₁) h v
  rw [Matrix.IsHermitian, Matrix.diagonal_conjTranspose]
  congr 1; funext a; simp

/-- Linear statistics of the full Hamiltonian in terms of the transformed one. -/
theorem eig_transfer {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (α : ℝ) (ω₁ : Disorder r)
    (h g : Fin K → ℝ) (F : ℝ → ℝ) :
    ∑ k, F ((hamiltonian_isHermitian α hB (Fin.append ω₁ (mkD h g) : Disorder (r + K))).eigenvalues k) =
      ∑ t, F ((Ht_isHermitian hB α ω₁ (fun s => α ^ (r + s.val + 1) * g s) h).eigenvalues t) := by
  set hA := chainH_isHermitian hB (pauliX_isHermitian (0 : Fin (b + 1))) α ω₁ with hAdef
  set U := (hA.eigenvectorUnitary : Matrix (Spins (b + 1) × Spins r) (Spins (b + 1) × Spins r) ℂ) with hU
  have hUU : star U * U = 1 := Unitary.coe_star_mul_self _
  have hd : star U * chainH HB (pauliX 0) α ω₁ * U = diagonal fun j => (hA.eigenvalues j : ℂ) := diag_conj hA
  refine sum_eigenvalues_of_charpoly _ (fun t => (Ht_isHermitian hB α ω₁ (fun s => α ^ (r + s.val + 1) * g s) h).eigenvalues t) ?_ F
  have h1 : (hamiltonian α HB (Fin.append ω₁ (mkD h g) : Disorder (r + K))).charpoly =
      (diagonal (fun p : (Spins (b + 1) × Spins r) × Spins K => ((hA.eigenvalues p.1 + spinSum p.2 h : ℝ) : ℂ)) +
        offV (Xt hB α ω₁) (fun s : Fin K => α ^ (r + s.val + 1) * g s)).charpoly := by
    rw [hamiltonian_eq_chainH, ← Matrix.charpoly_reindex (splitE (Spins (b + 1)) r K)]
    have h2 : Matrix.reindex (splitE (Spins (b + 1)) r K) (splitE (Spins (b + 1)) r K)
        (chainH HB (pauliX 0) α (Fin.append ω₁ (mkD h g) : Disorder (r + K))) =
        blockH (chainH HB (pauliX 0) α ω₁) (pauliX 0 ⊗ₖ (1 : Matrix (Spins r) (Spins r) ℂ)) h
          (fun s : Fin K => α ^ (r + s.val + 1) * g s) := chainH_split HB (pauliX 0) α ω₁ (mkD h g)
    rw [h2, charpoly_blockH_conj U _ _ hUU, hd, blockH_diagonal]; rfl
  rw [h1]
  exact (Ht_isHermitian hB α ω₁ (fun s => α ^ (r + s.val + 1) * g s) h).charpoly_eq
end QS
end

/-! ### Part Final3 -/
section
open Matrix MeasureTheory Filter Topology
namespace QS
open QuantumSun

/-- Comparison of the means of two bounded functions. -/
lemma integral_diff_le {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {F G : Ω → ℝ}
    (hF : Measurable F) (hG : Measurable G) (hF1 : ∀ ω, |F ω| ≤ 1) (hG1 : ∀ ω, |G ω| ≤ 1) {B : ℝ} (hB : 0 ≤ B)
    (h : ∫⁻ ω, ENNReal.ofReal |F ω - G ω| ∂μ ≤ ENNReal.ofReal B) : |(∫ ω, F ω ∂μ) - ∫ ω, G ω ∂μ| ≤ B := by
  have iF : Integrable F μ := Integrable.of_bound hF.aestronglyMeasurable 1 (Eventually.of_forall hF1)
  have iG : Integrable G μ := Integrable.of_bound hG.aestronglyMeasurable 1 (Eventually.of_forall hG1)
  have iFG : Integrable (fun ω => F ω - G ω) μ := iF.sub iG
  rw [← integral_sub iF iG]
  refine abs_integral_le_integral_abs.trans ?_
  rw [integral_eq_lintegral_of_nonneg_ae (Eventually.of_forall fun _ => abs_nonneg _) iFG.abs.aestronglyMeasurable]
  exact ENNReal.toReal_le_of_le_ofReal hB h

/-- Law of the rearranged disorder. -/
lemma mp_theta (r K : ℕ) : MeasurePreserving
    (fun p : Disorder r × ((Fin K → ℝ) × (Fin K → ℝ)) => (Fin.append p.1 (mkD p.2.2 p.2.1) : Disorder (r + K)))
    ((disorderLaw r).prod ((piU K).prod (piU K))) (disorderLaw (r + K)) := by
  have h1 : MeasurePreserving (fun p : (Fin K → ℝ) × (Fin K → ℝ) => mkD p.1 p.2) ((piU K).prod (piU K)) (disorderLaw K) :=
    ⟨measurable_mkD K, map_mkD K⟩
  have h2 : MeasurePreserving (Prod.swap : (Fin K → ℝ) × (Fin K → ℝ) → (Fin K → ℝ) × (Fin K → ℝ))
      ((piU K).prod (piU K)) ((piU K).prod (piU K)) := Measure.measurePreserving_swap
  have h3 : MeasurePreserving (fun p : Disorder r × Disorder K => (Fin.append p.1 p.2 : Disorder (r + K)))
      ((disorderLaw r).prod (disorderLaw K)) (disorderLaw (r + K)) := ⟨measurable_append r K, map_append r K⟩
  exact h3.comp ((MeasurePreserving.id (disorderLaw r)).prod (h1.comp h2))

lemma ennreal_arith (M N : ℕ) {a ε t : ℝ} (ha : 0 ≤ a) (hε : 0 ≤ ε) (ht : 0 ≤ t) :
    (M : ENNReal) * ENNReal.ofReal (N * a) + ENNReal.ofReal (2 * ε) * (N * ENNReal.ofReal t) =
      ENNReal.ofReal (M * (N * a) + 2 * ε * (N * t)) := by
  have hM : (0:ℝ) ≤ M := Nat.cast_nonneg M
  have hN : (0:ℝ) ≤ N := Nat.cast_nonneg N
  rw [ENNReal.ofReal_add (by positivity) (by positivity), ENNReal.ofReal_mul (p := (M:ℝ)) hM, ENNReal.ofReal_natCast,
    ENNReal.ofReal_mul (p := 2 * ε) (by positivity), ENNReal.ofReal_mul (p := (N:ℝ)) (q := t) hN, ENNReal.ofReal_natCast]

/-- Comparison of two means after rearranging the disorder. -/
lemma laplace_core {r K : ℕ} {F₀ : Disorder (r + K) → ℝ} {G₀ : Disorder r × (Fin K → ℝ) → ℝ} (hF₀m : Measurable F₀)
    (hG₀m : Measurable G₀) (hF1 : ∀ ω, |F₀ ω| ≤ 1) (hG1 : ∀ p, |G₀ p| ≤ 1) {B : ℝ} (hB0 : 0 ≤ B)
    (h : ∀ ω₁ : Disorder r, ∀ g : Fin K → ℝ, (∀ s, |g s| ≤ 1 / 2) →
      ∫⁻ h, ENNReal.ofReal |F₀ (Fin.append ω₁ (mkD h g)) - G₀ (ω₁, h)| ∂piU K ≤ ENNReal.ofReal B) :
    |(∫ ω, F₀ ω ∂disorderLaw (r + K)) - ∫ p, G₀ p ∂((disorderLaw r).prod (piU K))| ≤ B := by
  set ν := (disorderLaw r).prod ((piU K).prod (piU K)) with hν
  have hθ := mp_theta r K
  have hπ : MeasurePreserving (fun p : Disorder r × ((Fin K → ℝ) × (Fin K → ℝ)) => (p.1, p.2.2)) ν
      ((disorderLaw r).prod (piU K)) := (MeasurePreserving.id (disorderLaw r)).prod measurePreserving_snd
  have i1 : ∫ ω, F₀ ω ∂disorderLaw (r + K) = ∫ p, F₀ (Fin.append p.1 (mkD p.2.2 p.2.1)) ∂ν := by
    rw [← hθ.map_eq, integral_map hθ.measurable.aemeasurable hF₀m.aestronglyMeasurable]
  have i2 : ∫ p, G₀ p ∂((disorderLaw r).prod (piU K)) = ∫ p, G₀ (p.1, p.2.2) ∂ν := by
    rw [← hπ.map_eq, integral_map hπ.measurable.aemeasurable hG₀m.aestronglyMeasurable]
  rw [i1, i2]
  refine integral_diff_le (μ := ν) (F := fun p : Disorder r × ((Fin K → ℝ) × (Fin K → ℝ)) => F₀ (Fin.append p.1 (mkD p.2.2 p.2.1)))
    (G := fun p : Disorder r × ((Fin K → ℝ) × (Fin K → ℝ)) => G₀ (p.1, p.2.2))
    (hF₀m.comp hθ.measurable) (hG₀m.comp hπ.measurable) (fun p => hF1 _) (fun p => hG1 _) hB0 ?_
  have hm : Measurable fun p : Disorder r × ((Fin K → ℝ) × (Fin K → ℝ)) =>
      ENNReal.ofReal |F₀ (Fin.append p.1 (mkD p.2.2 p.2.1)) - G₀ (p.1, p.2.2)| :=
    ENNReal.measurable_ofReal.comp (continuous_abs.measurable.comp ((hF₀m.comp hθ.measurable).sub (hG₀m.comp hπ.measurable)))
  rw [hν, lintegral_prod _ hm.aemeasurable]
  have hpt : ∀ ω₁ : Disorder r, ∫⁻ y : (Fin K → ℝ) × (Fin K → ℝ),
      ENNReal.ofReal |F₀ (Fin.append ω₁ (mkD y.2 y.1)) - G₀ (ω₁, y.2)| ∂((piU K).prod (piU K)) ≤ ENNReal.ofReal B := by
    intro ω₁
    have hm1 : Measurable fun y : (Fin K → ℝ) × (Fin K → ℝ) =>
        ENNReal.ofReal |F₀ (Fin.append ω₁ (mkD y.2 y.1)) - G₀ (ω₁, y.2)| := hm.comp measurable_prodMk_left
    rw [lintegral_prod _ hm1.aemeasurable]
    have hg : ∀ᵐ g ∂piU K, ∫⁻ h, ENNReal.ofReal |F₀ (Fin.append ω₁ (mkD h g)) - G₀ (ω₁, h)| ∂piU K ≤ ENNReal.ofReal B := by
      filter_upwards [ae_cube K] with g hg using h ω₁ g hg
    calc _ ≤ ∫⁻ _g, ENNReal.ofReal B ∂piU K := lintegral_mono_ae hg
      _ = ENNReal.ofReal B := by simp
  calc _ ≤ ∫⁻ _ω, ENNReal.ofReal B ∂disorderLaw r := lintegral_mono hpt
    _ = _ := by simp

/-- Laplace density of the coupled system. -/
noncomputable def Fc {b m : ℕ} (α : ℝ) {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (φ : ℝ → ℝ)
    (w : ℝ) (ω : Disorder m) : ℝ := Real.exp (-∑ k, φ ((hamiltonian_isHermitian α hB ω).eigenvalues k / w))

/-- Laplace density of the decoupled system. -/
noncomputable def Gd {b r K : ℕ} (α : ℝ) {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (φ : ℝ → ℝ)
    (w : ℝ) (p : Disorder r × (Fin K → ℝ)) : ℝ := Real.exp (-∑ c : (Spins (b + 1) × Spins r) × Spins K,
        φ (((chainH_isHermitian hB (pauliX_isHermitian (0 : Fin (b + 1))) α p.1).eigenvalues c.1 + spinSum c.2 p.2) / w))

lemma abs_exp_neg_le_one {s : ℝ} (h : 0 ≤ s) : |Real.exp (-s)| ≤ 1 := by
  rw [abs_of_pos (Real.exp_pos _)]; exact Real.exp_le_one_iff.2 (by linarith)

lemma measurable_Fc {b m : ℕ} (α : ℝ) {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) {φ : ℝ → ℝ}
    (hφc : Continuous φ) (w : ℝ) : Measurable (Fc (m := m) α hB φ w) := by
  have h1 : ∀ k, Measurable fun ω : Disorder m => (hamiltonian_isHermitian α hB ω).eigenvalues k := fun k =>
    (continuous_eigenvalues (continuous_chainH HB (pauliX 0) α m) (fun ω => hamiltonian_isHermitian α hB ω) k).measurable
  have h2 : Measurable fun ω : Disorder m => ∑ k, φ ((hamiltonian_isHermitian α hB ω).eigenvalues k / w) :=
    Finset.measurable_fun_sum _ fun k _ => hφc.measurable.comp ((h1 k).div_const _)
  exact Real.measurable_exp.comp h2.neg

lemma measurable_Gd {b r K : ℕ} (α : ℝ) {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) {φ : ℝ → ℝ}
    (hφc : Continuous φ) (w : ℝ) : Measurable (Gd (r := r) (K := K) α hB φ w) := by
  have h1 : ∀ k, Measurable fun ω : Disorder r =>
      (chainH_isHermitian hB (pauliX_isHermitian (0 : Fin (b + 1))) α ω).eigenvalues k := fun k =>
    (continuous_eigenvalues (continuous_chainH HB (pauliX 0) α r)
      (fun ω => chainH_isHermitian hB (pauliX_isHermitian (0 : Fin (b + 1))) α ω) k).measurable
  have h2 : Measurable fun p : Disorder r × (Fin K → ℝ) => ∑ c : (Spins (b + 1) × Spins r) × Spins K,
      φ (((chainH_isHermitian hB (pauliX_isHermitian (0 : Fin (b + 1))) α p.1).eigenvalues c.1 + spinSum c.2 p.2) / w) :=
    Finset.measurable_fun_sum _ fun c _ => hφc.measurable.comp ((((h1 c.1).comp measurable_fst).add
      ((measurable_spinSum c.2).comp measurable_snd)).div_const _)
  exact Real.measurable_exp.comp h2.neg

/-- The bound for the comparison. -/
noncomputable def cmpB (M N K : ℕ) (δ η ε R w : ℝ) : ℝ :=
  ((M + 1 : ℕ) : ℝ) * ((N : ℝ) * (2 * η + K * δ ^ 2 * (2 * Lc η ^ 2))) +
    2 * ε * ((N : ℝ) * (Ca * (R * w) / Real.sqrt K))

lemma compare_inner {b : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) {α : ℝ}
    (h0 : 0 ≤ α) (h1 : α ≤ 1) {φ : ℝ → ℝ} (hφ0 : ∀ y, 0 ≤ φ y) {M : ℕ} {x : ℕ → ℝ} {R ε : ℝ}
    (hR : 0 < R) (hε : 0 ≤ ε) (hx : StrictMono x) (hosc : ∀ y i, x i ≤ y → y < x (i + 1) → |φ y - φ (x i)| ≤ ε)
    (hφx : ∀ y, y < x 0 ∨ x M ≤ y → φ y = 0) (hx0 : -R ≤ x 0) (hxM : x M ≤ R) {r K : ℕ} (hK : 2 ≤ K)
    {η : ℝ} (hη : 0 < η) (hη1 : η ≤ 1) {w : ℝ} (hw : 0 < w) (hRw : R * w ≤ 1) (ω₁ : Disorder r) (g : Fin K → ℝ)
    (hg : ∀ s, |g s| ≤ 1 / 2) :
    ∫⁻ h, ENNReal.ofReal |Fc α hB φ w (Fin.append ω₁ (mkD h g) : Disorder (r + K)) - Gd α hB φ w (ω₁, h)| ∂piU K ≤
      ENNReal.ofReal (cmpB M (Fintype.card ((Spins (b + 1) × Spins r) × Spins K)) K (α ^ r) η ε R w) := by
  have hCa := Ca_pos
  have hv : ∀ s : Fin K, |α ^ (r + s.val + 1) * g s| ≤ α ^ r := fun s => by
    rw [abs_mul, abs_of_nonneg (pow_nonneg h0 _)]
    have e1 : α ^ (r + s.val + 1) ≤ α ^ r := pow_le_pow_of_le_one h0 h1 (by omega)
    have e2 : |g s| ≤ 1 := (hg s).trans (by norm_num)
    calc α ^ (r + s.val + 1) * |g s| ≤ α ^ r * 1 := mul_le_mul e1 e2 (abs_nonneg _) (pow_nonneg h0 _)
      _ = _ := mul_one _
  have h3 := compare_fixed hφ0 hR hε hx hosc hφx hx0 hxM hK
    (chainH_isHermitian hB (pauliX_isHermitian (0 : Fin (b + 1))) α ω₁).eigenvalues (Xt hB α ω₁)
    (row_sum_sq (Xt_isHermitian hB α ω₁) (Xt_sq hB α ω₁)) hv hη hη1
    (Ht_isHermitian hB α ω₁ (fun s : Fin K => α ^ (r + s.val + 1) * g s)) hw hRw
  refine le_trans (le_of_eq ?_) (h3.trans (le_of_eq ?_))
  · refine lintegral_congr fun h => ?_
    unfold Fc Gd
    rw [eig_transfer hB α ω₁ h g (fun x => φ (x / w))]
  · unfold cmpB
    exact ennreal_arith (M + 1) _ (by positivity) hε (by positivity)

/-- The coupled and the decoupled Laplace functionals agree up to a small error. -/
theorem compare_laplace {b : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) {α : ℝ}
    (h0 : 0 ≤ α) (h1 : α ≤ 1) {φ : ℝ → ℝ} (hφc : Continuous φ) (hφ0 : ∀ y, 0 ≤ φ y) {M : ℕ} {x : ℕ → ℝ} {R ε : ℝ}
    (hR : 0 < R) (hε : 0 ≤ ε) (hx : StrictMono x) (hosc : ∀ y i, x i ≤ y → y < x (i + 1) → |φ y - φ (x i)| ≤ ε)
    (hφx : ∀ y, y < x 0 ∨ x M ≤ y → φ y = 0) (hx0 : -R ≤ x 0) (hxM : x M ≤ R) {r K : ℕ} (hK : 2 ≤ K)
    {η : ℝ} (hη : 0 < η) (hη1 : η ≤ 1) {w : ℝ} (hw : 0 < w) (hRw : R * w ≤ 1) :
    |(∫ ω, Fc α hB φ w ω ∂disorderLaw (r + K)) - ∫ p, Gd α hB φ w p ∂((disorderLaw r).prod (piU K))| ≤
      cmpB M (Fintype.card ((Spins (b + 1) × Spins r) × Spins K)) K (α ^ r) η ε R w := by
  have hCa := Ca_pos
  refine laplace_core (measurable_Fc α hB hφc w) (measurable_Gd α hB hφc w)
    (fun ω => abs_exp_neg_le_one (Finset.sum_nonneg fun _ _ => hφ0 _))
    (fun p => abs_exp_neg_le_one (Finset.sum_nonneg fun _ _ => hφ0 _)) (by unfold cmpB; positivity) fun ω₁ g hg => ?_
  exact compare_inner hB h0 h1 hφ0 hR hε hx hosc hφx hx0 hxM hK hη hη1 hw hRw ω₁ g hg
end QS
end

/-! ### Part Final4 -/
section
open Matrix MeasureTheory Filter Topology
namespace QS
open QuantumSun

lemma C0_nonneg {ι : Type*} [Fintype ι] (A : Matrix ι ι ℂ) {α : ℝ} (h1 : α < 1) : 0 ≤ C0 A α := by
  unfold C0
  have : 0 < 1 - α := by linarith
  positivity

lemma hf_law (r : ℕ) : (disorderLaw r).map (fun ω : Disorder r => fun s => (ω s).1) = piU r := by
  have h2 : Measurable fun ω : Disorder r => fun s => (ω s).1 := measurable_pi_iff.2 fun s => by fun_prop
  rw [← map_mkD, Measure.map_map h2 (measurable_mkD r)]
  exact (measurePreserving_fst (μ := piU r) (ν := piU r)).map_eq

lemma hf_bound (r : ℕ) : ∀ᵐ ω ∂disorderLaw r, ∀ s, |(ω s).2| ≤ 1 := by
  rw [← map_mkD]
  have hms : MeasurableSet {ω : Disorder r | ∀ s, |(ω s).2| ≤ 1} := by
    have : {ω : Disorder r | ∀ s, |(ω s).2| ≤ 1} = ⋂ s, {ω : Disorder r | |(ω s).2| ≤ 1} := by ext; simp
    rw [this]
    exact MeasurableSet.iInter fun s => measurableSet_le (by fun_prop) measurable_const
  rw [ae_map_iff (measurable_mkD r).aemeasurable hms]
  have h1 : ∀ᵐ p ∂((piU r).prod (piU r)), ∀ s, |p.2 s| ≤ 1 / 2 :=
    (measurePreserving_snd (μ := piU r) (ν := piU r)).quasiMeasurePreserving.ae (ae_cube r)
  filter_upwards [h1] with p hp s
  exact (hp s).trans (by norm_num)

lemma measurable_eigs {b r : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian) (α : ℝ) :
    Measurable fun ω : Disorder r => (chainH_isHermitian hB (pauliX_isHermitian (0 : Fin (b + 1))) α ω).eigenvalues :=
  measurable_pi_iff.2 fun k => (continuous_eigenvalues (continuous_chainH HB (pauliX 0) α r)
    (fun ω => chainH_isHermitian hB (pauliX_isHermitian (0 : Fin (b + 1))) α ω) k).measurable

lemma card_cfg (b r K : ℕ) : Fintype.card ((Spins (b + 1) × Spins r) × Spins K) = 2 ^ (b + 1 + (r + K)) := by
  simp only [Fintype.card_prod, Fintype.card_fun, Fintype.card_bool, Fintype.card_fin]
  rw [← pow_add, ← pow_add, add_assoc]

/-- Poisson statistics of the decoupled levels. -/
theorem decoupled_poisson {b : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian)
    (hadm : Admissible hB) {α : ℝ} (h0 : 0 ≤ α) (h1 : 2 * α ^ 2 < 1) {φ : ℝ → ℝ} (hφc : Continuous φ)
    (hφs : HasCompactSupport φ) (hφ0 : ∀ x, 0 ≤ φ x) {c η : ℝ} (hc : 0 < c) (hη : 0 < η) :
    ∃ n₀ : ℕ, ∀ r K : ℕ, n₀ ≤ b + 1 + r + K → c * (b + 1 + r + K : ℕ) ≤ K →
      |(∫ p, Gd α hB φ (levelSpacing (b + 1 + r + K)) p ∂((disorderLaw r).prod (piU K))) -
        Real.exp (-∫ x, (1 - Real.exp (-φ x)))| ≤ η := by
  have hα1 : α < 1 := by nlinarith
  obtain ⟨n₀, ρ, ε₀, hρ, hε₀, hPL⟩ := PL hφc hφs hφ0 (b + 1) (C₀ := C0 HB α) (c := c) (η := η) (C0_nonneg HB hα1) hc hη
  obtain ⟨n₁, hnear⟩ := near_small hB hadm h0 h1 hc hρ hε₀
  refine ⟨max n₀ n₁, fun r K hn hcK => ?_⟩
  refine hPL r K (b + 1 + r + K) ((le_max_left _ _).trans hn) rfl hcK (ι := Spins (b + 1) × Spins r)
    (by simp [pow_add]) (disorderLaw r)
    (fun ω => (chainH_isHermitian hB (pauliX_isHermitian (0 : Fin (b + 1))) α ω).eigenvalues) (fun ω s => (ω s).1)
    (measurable_eigs hB α) (measurable_pi_iff.2 fun s => by fun_prop) (hf_law r) ?_
    (hnear r K (b + 1 + r + K) ((le_max_right _ _).trans hn) rfl hcK)
  filter_upwards [hf_bound r] with ω hω t
  exact chE_chain hB (pauliX_isHermitian 0) (pauliX_sq 0) h0 hα1 ω hω t
end QS
end

/-! ### Part Final5 -/
section
open Matrix MeasureTheory Filter Topology
namespace QS
open QuantumSun

/-- Poisson statistics for every coupling with `2 α ^ 2 < 1`. -/
theorem poisson_of_lt {b : ℕ} {HB : Matrix (Spins (b + 1)) (Spins (b + 1)) ℂ} (hB : HB.IsHermitian)
    (hadm : Admissible hB) {α : ℝ} (h0 : 0 ≤ α) (h1 : 2 * α ^ 2 < 1) : PoissonStatistics α hB := by
  intro φ hφc hφs hφ0
  have hCa := Ca_pos
  rw [Metric.tendsto_atTop]
  intro η hη
  have hα1 : α < 1 := by nlinarith
  obtain ⟨q, hq, hq1⟩ := exists_q (θ := 2 * α ^ 2) (by positivity) h1
  have hq0 : (0:ℝ) < q := by exact_mod_cast (show 0 < q by omega)
  set c : ℝ := 1 / (2 * q) with hc
  have hc0 : 0 < c := by positivity
  obtain ⟨n₀, hdec⟩ := decoupled_poisson hB hadm h0 h1 hφc hφs hφ0 hc0 (show 0 < η / 4 by positivity)
  obtain ⟨R, hR, hgrid⟩ := exists_grid hφc hφs
  have hsc : 0 < Real.sqrt c := Real.sqrt_pos.2 hc0
  set V := Ca * R / Real.sqrt c with hV
  have hV0 : 0 < V := by positivity
  set ε := η / (8 * V) with hε
  have hε0 : 0 < ε := by positivity
  have hεV : 2 * ε * V = η / 4 := by rw [hε]; field_simp; ring
  obtain ⟨M, x, hx, hosc, hφx, hx0, hxM⟩ := hgrid ε hε0
  have hbad := bad_small h0 h1 b M hq hq1 (show 0 < η / 4 by positivity)
  have hw : ∀ᶠ m : ℕ in atTop, R * levelSpacing (b + 1 + m) ≤ 1 := by
    have h2 := tendsto_ls.const_mul R
    rw [mul_zero] at h2
    have h3 := h2.eventually (gt_mem_nhds (show (0:ℝ) < 1 by norm_num))
    have h4 : Tendsto (fun m : ℕ => b + 1 + m) atTop atTop := tendsto_atTop_mono (fun m => by simp) tendsto_id
    filter_upwards [h4.eventually h3] with m hm using hm.le
  obtain ⟨m₁, hm₁⟩ := eventually_atTop.1 (hbad.and hw)
  -- the estimate for a split of the chain
  have key : ∀ r K : ℕ, n₀ ≤ b + 1 + r + K → m₁ ≤ r + K → K = (r + K) / q → 2 * q + b + 1 ≤ r + K →
      |(∫ ω, Fc α hB φ (levelSpacing (b + 1 + (r + K))) ω ∂disorderLaw (r + K)) -
        Real.exp (-∫ x, (1 - Real.exp (-φ x)))| ≤ 3 * η / 4 := by
    intro r K hn0 hm1 hKq hm2
    have hK2 : 2 ≤ K := by
      rw [hKq]; exact (Nat.le_div_iff_mul_le (by omega)).2 (by omega)
    have hcK : c * ((b + 1 + r + K : ℕ) : ℝ) ≤ K := by
      have h2 : r + K < q * (K + 1) := by
        have := Nat.lt_mul_div_succ (r + K) (show 0 < q by omega)
        rw [← hKq] at this; exact this
      have h3 : b + 1 + r + K ≤ 2 * q * K := by nlinarith
      have h4 : ((b + 1 + r + K : ℕ) : ℝ) ≤ 2 * q * K := by exact_mod_cast h3
      rw [hc, div_mul_eq_mul_div, one_mul, div_le_iff₀ (by positivity)]
      linarith
    obtain ⟨hb1, hw1⟩ := hm₁ (r + K) hm1
    have hwpos : 0 < levelSpacing (b + 1 + (r + K)) := ls_pos (by omega)
    have e1 := hdec r K hn0 hcK
    rw [show b + 1 + r + K = b + 1 + (r + K) by ring] at e1 hcK
    have e2 := compare_laplace hB h0 hα1.le hφc hφ0 hR hε0.le hx hosc hφx hx0 hxM (r := r) hK2
      (η := (1 / 4) ^ (b + 1 + (r + K))) (by positivity) (pow_le_one₀ (by norm_num) (by norm_num)) hwpos hw1
    have e3 : cmpB M (Fintype.card ((Spins (b + 1) × Spins r) × Spins K)) K (α ^ r) ((1 / 4) ^ (b + 1 + (r + K))) ε R
        (levelSpacing (b + 1 + (r + K))) ≤ η / 4 + η / 4 := by
      unfold cmpB
      rw [card_cfg]
      rw [← hKq, Nat.add_sub_cancel] at hb1
      have e4 := window_numbers hR hc0 (show 0 < b + 1 + (r + K) by omega) hcK
      refine add_le_add ?_ ?_
      · push_cast at hb1 ⊢; exact hb1
      · calc 2 * ε * (((2 ^ (b + 1 + (r + K)) : ℕ) : ℝ) * (Ca * (R * levelSpacing (b + 1 + (r + K))) / Real.sqrt K)) =
              2 * ε * ((2:ℝ) ^ (b + 1 + (r + K)) * (Ca * (R * levelSpacing (b + 1 + (r + K))) / Real.sqrt K)) := by push_cast; ring
          _ ≤ 2 * ε * V := mul_le_mul_of_nonneg_left e4 (by positivity)
          _ = _ := hεV
    have e5 := abs_sub_le (∫ ω, Fc α hB φ (levelSpacing (b + 1 + (r + K))) ω ∂disorderLaw (r + K))
      (∫ p, Gd α hB φ (levelSpacing (b + 1 + (r + K))) p ∂((disorderLaw r).prod (piU K)))
      (Real.exp (-∫ x, (1 - Real.exp (-φ x))))
    linarith
  refine ⟨max (max n₀ m₁) (2 * q + b + 1), fun m hm => ?_⟩
  have a1 : n₀ ≤ m := (le_max_left _ _).trans ((le_max_left _ _).trans hm)
  have a2 : m₁ ≤ m := (le_max_right _ _).trans ((le_max_left _ _).trans hm)
  have a3 : 2 * q + b + 1 ≤ m := (le_max_right _ _).trans hm
  have hs : m - m / q + m / q = m := Nat.sub_add_cancel (Nat.div_le_self _ _)
  have hfin := key (m - m / q) (m / q) (by omega) (by omega) (by rw [hs]) (by omega)
  rw [hs] at hfin
  rw [Real.dist_eq]
  refine lt_of_le_of_lt hfin ?_
  linarith

/-- The full target. -/
theorem target : Target := by
  intro α h0 h1 b HB hB hadm
  refine poisson_of_lt hB hadm h0.le ?_
  have h2 : 0 < Real.sqrt 2 := by positivity
  have h3 : α * Real.sqrt 2 < 1 := by rwa [lt_div_iff₀ h2] at h1
  have h4 : (α * Real.sqrt 2) ^ 2 < 1 := by
    have : 0 ≤ α * Real.sqrt 2 := by positivity
    nlinarith
  rw [mul_pow, Real.sq_sqrt (by norm_num)] at h4
  linarith
end QS
end


theorem quantum_sun_target : QuantumSun.Target := QS.target
