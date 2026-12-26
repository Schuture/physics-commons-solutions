import Mathlib.Analysis.Fourier.Inversion
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.Tactic
open MeasureTheory Finset Set
open scoped FourierTransform Real RealInnerProductSpace
noncomputable section
namespace SpinCut

/- A Fourier multiplier for a scalar truncation in the signed spin pressure.
   Our frequency convention uses 2π. -/
def damp (x : ℝ) : ℂ := Real.exp (-|x|)
def ink (y : ℝ) : ℝ := 2*(1+(2*π*y)^2)⁻¹
def cis (x : ℝ) : ℂ := Complex.exp (x*Complex.I)

lemma norm_cis (x : ℝ) : ‖cis x‖ = 1 := Complex.norm_exp_ofReal_mul_I _
lemma cis_add (x y : ℝ) : cis (x+y) = cis x * cis y := by
  unfold cis
  rw [Complex.ofReal_add,add_mul,Complex.exp_add]
lemma damp_norm (x : ℝ) : ‖damp x‖ ≤ 1 := by
  rw [damp,Complex.norm_real,Real.norm_eq_abs,abs_of_pos (Real.exp_pos _),
      Real.exp_le_one_iff]
  exact neg_nonpos.mpr (abs_nonneg _)

lemma damp_int : Integrable damp := by
  rw [← integrableOn_univ,← Set.Iic_union_Ioi (a:= (0 : ℝ)),integrableOn_union]
  constructor
  · refine (Integrable.ofReal (𝕜:=ℂ) (integrableOn_exp_Iic 0)).congr ?_
    filter_upwards [ae_restrict_mem measurableSet_Iic] with x hx
    simp [damp,abs_of_nonpos (show x ≤ 0 from hx)]
  · refine (Integrable.ofReal (𝕜:=ℂ) (integrableOn_exp_neg_Ioi 0)).congr ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    simp [damp,abs_of_pos (show 0 < x from hx)]

lemma ink_int : Integrable ink :=
  (integrable_inv_one_add_mul_sq (b:=2*π) (by positivity)).const_mul 2

lemma ink_pos (y : ℝ) : 0 < ink y := by unfold ink; positivity

lemma rational_pair (u : ℝ) :
    1 / (1 - (u:ℂ)*Complex.I) + -1 / (-1 - (u:ℂ)*Complex.I) = ↑(2*(1+u^2)⁻¹ : ℝ) := by
  have h₁ : 1 - (u:ℂ)*Complex.I ≠ 0 := by
    intro h
    simpa using congrArg Complex.re h
  have h₂ : -1 - (u:ℂ)*Complex.I ≠ 0 := by
    intro h
    simpa using congrArg Complex.re h
  have h₃ : (1+(u:ℂ)^2) ≠ 0 := by
    exact_mod_cast (show (1+u^2) ≠ 0 by positivity)
  push_cast
  field_simp
  ring_nf
  simp [Complex.I_sq]
  <;> ring

lemma ip (x y : ℝ) : ⟪x,y⟫ = y*x := by simp

theorem damp_fourier (y : ℝ) : 𝓕 damp y = (ink y : ℂ) := by
  let a : ℂ := 1 - ↑(2*π*y)*Complex.I
  let b : ℂ := -1 - ↑(2*π*y)*Complex.I
  have ha : 0 < a.re := by simp [a]
  have hb : b.re < 0 := by simp [b]
  let f (x : ℝ) := Complex.exp ((↑(-2*π*⟪x,y⟫) : ℂ) * Complex.I) * damp x
  have hi : Integrable f := by
    apply damp_int.norm.mono' (show Continuous f by unfold f damp; fun_prop).aestronglyMeasurable
    exact Filter.Eventually.of_forall fun x => by
      simp only [f,norm_mul,Complex.norm_exp_ofReal_mul_I,one_mul,le_refl]
  rw [Real.fourier_eq']
  change ∫ x, f x = _
  rw [← integral_add_compl (s:=Set.Iic (0:ℝ)) measurableSet_Iic hi, Set.compl_Iic]
  calc
    _ = (∫ x : ℝ in Set.Iic 0, Complex.exp (a*x)) +
        (∫ x : ℝ in Set.Ioi 0, Complex.exp (b*x)) := by
      congr 1
      · apply setIntegral_congr_fun measurableSet_Iic
        intro x hx
        simp only [f,damp,Complex.ofReal_exp,← Complex.exp_add,ip,
          abs_of_nonpos (show x ≤ 0 from hx),a]
        congr 1
        push_cast
        ring
      · apply setIntegral_congr_fun measurableSet_Ioi
        intro x hx
        simp only [f,damp,Complex.ofReal_exp,← Complex.exp_add,ip,
          abs_of_pos (show 0 < x from hx),b]
        congr 1
        push_cast
        ring
    _ = _ := by
      rw [integral_exp_mul_complex_Iic ha,integral_exp_mul_complex_Ioi hb]
      simp only [Complex.ofReal_zero,mul_zero,Complex.exp_zero]
      exact rational_pair _

theorem cauchy_average (x : ℝ) :
    (∫ y : ℝ, cis (2*π*y*x) * (ink y:ℂ)) = damp x := by
  have hdf : Integrable (𝓕 damp) := by
    simp_rw [show 𝓕 damp = fun y => (ink y : ℂ) from funext damp_fourier]
    exact ink_int.ofReal
  have hd : Continuous damp := by unfold damp; fun_prop
  have h := congrFun (hd.fourierInv_fourier_eq damp_int hdf) x
  rw [Real.fourierInv_eq'] at h
  refine Eq.trans ?_ h
  apply integral_congr_ae
  filter_upwards with y
  simp only [cis,smul_eq_mul,damp_fourier,ip]
  congr 4
  ring

theorem ink_mass : ∫ y, ink y = 1 := by
  apply Complex.ofReal_injective
  simpa [cis,damp,integral_complex_ofReal] using cauchy_average 0

end SpinCut
end
#print axioms SpinCut.cauchy_average
#print axioms SpinCut.ink_mass
