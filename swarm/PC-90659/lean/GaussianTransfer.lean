import IndependentTrace
import Mathlib.MeasureTheory.Group.Integral
/- Gaussian completion of squares and the product trace imply (L16)
   on whitening each independent time slice. The weighted integrals below
   allow an arbitrary overall normalization of Lebesgue measure. -/
open Matrix Finset MeasureTheory
open scoped InnerProductSpace Matrix Real ComplexConjugate
namespace Pressure
noncomputable section
set_option maxHeartbeats 1400000

variable {n m : ℕ} {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [MeasurableSpace E] [MeasurableAdd E] (μ : Measure E) [SigmaFinite μ]
    [μ.IsAddRightInvariant]

def weightStep (T : E → Mat n) (l x : E) : Mat n :=
  (Real.exp (-‖x‖^2/2+⟪x,l⟫_ℝ) : ℂ) • T x

def gaussianStep (T : E → Mat n) (f : E) : Mat n :=
  meanMat μ fun x => (Real.exp (-‖x‖^2/2) : ℂ) • T (x+f)

theorem translate_mean (T : E → Mat n) (l : E) :
    meanMat μ (weightStep T l) =
      (Real.exp (‖l‖^2/2) : ℂ) • gaussianStep μ T l := by
  ext a b
  change (∫ x, weightStep T l x a b ∂μ) =
    (Real.exp (‖l‖^2/2) : ℂ) * ∫ x, ((Real.exp (-‖x‖^2/2) : ℂ) • T (x+l)) a b ∂μ
  rw [← integral_add_right_eq_self (fun x => weightStep T l x a b) l,← integral_const_mul]
  refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
  have ht : -‖x+l‖^2/2+⟪x+l,l⟫_ℝ= ‖l‖^2/2+ -‖x‖^2/2 := by
    rw [norm_add_sq_real,inner_add_left,real_inner_self_eq_norm_sq]
    ring
  simp only [weightStep,ht,Real.exp_add,Complex.ofReal_mul,Matrix.smul_apply,smul_eq_mul,mul_assoc]

def fieldTrace (T : E → Mat n) (l : Fin m → E) : ℂ :=
  ∫ x, (Real.exp (∑ i, (-‖x i‖^2/2+⟪x i,l i⟫_ℝ)) : ℂ) *
    (sequenceMat (fun i => T (x i))).trace ∂(Measure.pi (fun _ : Fin m => μ))

theorem field_trace_eq (T : E → Mat n) (l : Fin m → E)
    (hT : ∀ i a b, Integrable (fun x => weightStep T (l i) x a b) μ) :
    fieldTrace μ T l =
    (Real.exp (∑ i, ‖l i‖^2/2) : ℂ) *
       (sequenceMat (fun i => gaussianStep μ T (l i))).trace := by
  have h := avg_trace μ (fun i => weightStep T (l i)) hT
  simp_rw [translate_mean] at h
  rw [sc_sequence,trace_smul,smul_eq_mul,← Complex.ofReal_prod,← Real.exp_sum] at h
  refine Eq.trans ?_ h
  unfold fieldTrace
  refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
  simp only [weightStep]
  rw [sc_sequence,trace_smul,smul_eq_mul,← Complex.ofReal_prod,← Real.exp_sum]

theorem tilted_subgaussian (T : E → Mat n) (l : Fin m → E) (hm : Even m)
    (hT : ∀ i a b, Integrable (fun x => weightStep T (l i) x a b) μ)
    (h0 : ∀ a b, Integrable (fun x => weightStep T 0 x a b) μ)
    (D : Mat n) (hD : Dᴴ=D) (hB : gaussianStep μ T 0=D*D)
    (C : Fin m → Mat n) (hC : ∀ i,gaussianStep μ T (l i)=D*C i*D)
    (hc : ∀ i,stepBound (C i) (‖l i‖^2/2)) :
    ‖fieldTrace μ T l‖ ≤ Real.exp (∑ i, ‖l i‖^2) * ‖fieldTrace μ T (0:Fin m → E)‖ := by
  rw [field_trace_eq μ T l hT,field_trace_eq μ T (0:Fin m → E) (fun _ => h0)]
  simp only [hC,Pi.zero_apply,hB,norm_zero,ne_eq,OfNat.ofNat_ne_zero,not_false_eq_true,
    zero_pow,zero_div,Finset.sum_const_zero,Real.exp_zero,Complex.ofReal_one,one_mul,uniform_sequence]
  rw [norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos (Real.exp_pos _)]
  have ht := bounded_sequence D hD C (fun i => ‖l i‖^2/2) hc hm
  apply (mul_le_mul_of_nonneg_left ht (Real.exp_pos _).le).trans
  rw [← mul_assoc,← Real.exp_add,← Finset.sum_add_distrib]
  simp only [add_halves]
  exact le_rfl

end
end Pressure
#print axioms Pressure.translate_mean
#print axioms Pressure.tilted_subgaussian
