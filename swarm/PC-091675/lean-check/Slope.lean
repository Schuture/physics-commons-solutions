import Exact
import Mathlib.NumberTheory.Real.Irrational

/-! Convert the winding quantifier to the usual real irrationality predicate.
The ratio is poloidal turns per toroidal turn when using that marking. -/
open QS QS.JointBoozer Directions Drift Set
namespace Verification

private theorem nonzero_time {X : Plane} (h : IrrationalWinding X)
    (u : ℝ) (hu : u ≠ 0) (a b : ℤ) : u • X ≠ ((a : ℝ),(b : ℝ)) := by
  rcases lt_or_gt_of_ne hu with lo | hi
  · intro H
    apply h (-u) (neg_pos.mpr lo) (-a) (-b)
    simp [neg_smul, H]
  · exact h u hi a b

theorem slope_iff (X : Plane) :
    IrrationalWinding X ↔ X.2 ≠ 0 ∧ Irrational (X.1 / X.2) := by
  rw [irrational_iff_ne_rational]
  constructor
  · intro h
    have hy : X.2 ≠ 0 := by
      intro zero
      by_cases hx : X.1 = 0
      · apply h 1 one_pos 0 0
        exact Prod.ext (by simp [hx]) (by simp [zero])
      · apply nonzero_time h X.1⁻¹ (inv_ne_zero hx) 1 0
        exact Prod.ext (by simp [hx]) (by simp [zero])
    refine ⟨hy,?_⟩
    intro a b hb hr
    have hb' : (b:ℝ) ≠ 0 := by exact_mod_cast hb
    apply nonzero_time h ((b:ℝ) / X.2) (div_ne_zero hb' hy) a b
    apply Prod.ext
    · change (b:ℝ) / X.2 * X.1 = a
      rw [div_mul_eq_mul_div, div_eq_iff hy, mul_comm]
      exact (div_eq_div_iff hy hb').mp hr
    · exact div_mul_cancel₀ _ hy
  · rintro ⟨hy,irr⟩ u pos a b ret
    have hx' : u * X.1 = a := congrArg Prod.fst ret
    have hy' : u * X.2 = b := congrArg Prod.snd ret
    have hb' : (b:ℝ) ≠ 0 := hy' ▸ mul_ne_zero pos.ne' hy
    have hb : b ≠ 0 := by exact_mod_cast hb'
    apply irr a b hb
    apply (div_eq_div_iff hy hb').mpr
    rw [← hy',← hx']
    ring

theorem irrational_transform {V : Set E3} {B : E3 → E3} {s : E3 → ℝ}
    {t : ℝ} {A : Plane → E3} (frame : FrameHyp V B s)
    (chart : IsJointChart (leaf V s t) B s A) :
    NoReturn (leaf V s t) B ↔
      let X := wind B s A e₁
      X.2 ≠ 0 ∧ Irrational (X.1 / X.2) :=
  (noReturn_iff frame chart).trans (slope_iff _)

#check irrational_transform
#print axioms slope_iff
#print axioms irrational_transform
end Verification
