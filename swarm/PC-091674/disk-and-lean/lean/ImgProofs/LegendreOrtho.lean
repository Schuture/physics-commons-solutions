import ImgProofs.LegendreIntegral
import ImgProofs.LegendreState
import ImgDefs.Scales
import ImgDefs.Labels

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m i j : ℕ}

theorem leg_inner_le (h : i ≤ j) :
    legInner i j = if i = j then 2 / (2*i+1:ℝ) else 0 := by
  induction i using Nat.strong_induction_on generalizing j with
  | h i ih =>
    cases i with
    | zero =>
      cases j with
      | zero => norm_num [legInner,legendre]
      | succ j =>
        simp only [legInner,legendre,one_mul,Nat.zero_ne_add_one,ite_false]
        exact leg_integral_zero (by omega)
    | succ i =>
      have e := leg_swap i j
      have h0 : legInner (i-1) j = 0 := by
        rw [ih (i-1) (by omega) (by omega),ite_eq_right (by omega)]
      have h1 : legInner i (j+1) = 0 := by
        rw [ih i (by omega) (by omega),ite_eq_right (by omega)]
      rw [h0,h1,ih i (by omega) (show i ≤ j-1 by omega)] at e
      by_cases hij : i+1 = j
      · subst j
        rw [ite_eq_left (by omega : i = i+1-1)] at e
        rw [ite_eq_left rfl]
        push_cast at e ⊢
        rw [mul_zero,add_zero,mul_zero,zero_add,mul_left_comm (2*i+1:ℝ),
          mul_div_cancel₀ _ (by positivity : (2*i+1:ℝ) ≠ 0)] at e
        apply mul_left_cancel₀ (by positivity : (i+1:ℝ) ≠ 0)
        rw [← mul_div_assoc,eq_div_iff (by positivity)]
        linarith
      · rw [ite_eq_right hij]
        rw [ite_eq_right (by omega : i ≠ j-1)] at e
        simpa [show (2*j+1:ℝ) ≠ 0 by positivity,show (i+1:ℝ) ≠ 0 by positivity] using e

theorem leg_ortho (i j : ℕ) :
    legInner i j = if i=j then 2 / (2*i+1:ℝ) else 0 := by
  rcases le_or_gt i j with h|h
  · exact leg_inner_le h
  have hs : legInner i j = legInner j i := by
    unfold legInner
    simp_rw [mul_comm (legendre i _) (legendre j _)]
  rw [hs,leg_inner_le h.le,ite_eq_right h.ne,ite_eq_right h.ne']

theorem legCoord_cont (i : ℕ) : Continuous (legCoord i) := continuous_const.mul (leg_cont i)

theorem uniform_pair (i j : ℕ) :
    (∫ u, legCoord i u.val * legCoord j u.val ∂uniformSlit) = if i=j then 1 else 0 := by
  have hc := ((legCoord_cont i).mul (legCoord_cont j)).comp
    (show Continuous (fun u : Point => u.val) from continuous_subtype_val)
  rw [slit_uniform_integral (f:=fun u => legCoord i u.val * legCoord j u.val) hc]
  have he : (∫ t in (-1:ℝ)..1, legCoord i (clipPoint t).val * legCoord j (clipPoint t).val) =
      (√(2*i+1:ℝ)*√(2*j+1:ℝ)) * legInner i j := by
    rw [legInner,← intervalIntegral.integral_const_mul]
    apply intervalIntegral.integral_congr
    intro x hx
    rw [Set.uIcc_of_le (by norm_num : (-1:ℝ) ≤ 1)] at hx
    simp only [legCoord,clipPoint,Set.projIcc_of_mem _ hx]
    ring
  rw [he,leg_ortho]
  split
  · next h =>
    subst j
    rw [← sq,sq_sqrt (by positivity)]
    field_simp
  · ring

def legIndex : Option (Fin m) → ℕ
  | none => 0
  | some i => degree i

theorem legIndex_inj : Function.Injective (legIndex (m:=m)) := by
  rintro (_|i) (_|j) <;> simp [legIndex,degree,Fin.ext_iff]

def slitFrame (m : ℕ) : Frame uniformSlit m where
  a j u := legCoord (legIndex j) u.val
  constant := by funext u; norm_num [legIndex,legCoord,legendre]
  meas j := ((legCoord_cont _).comp continuous_subtype_val).measurable
  bound j := by
    refine ⟨√(2*legIndex j+1:ℝ),fun u => ?_⟩
    rw [legCoord,abs_mul,abs_of_nonneg (sqrt_nonneg _)]
    exact mul_le_of_le_one_right (sqrt_nonneg _) (legendre_abs (abs_le.mpr u.property) _)
  orth i j := by simp only [uniform_pair,legIndex_inj.eq_iff]

end Img.Proofs
