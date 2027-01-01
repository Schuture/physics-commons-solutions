import ImgDefs.Objects
import Mathlib.MeasureTheory.Function.LocallyIntegrable

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {Θ : Type} (L : Mixtures Θ) (a : Θ)

theorem point_abs (u : Point) : |u.val| ≤ 1 := abs_le.mpr u.property

theorem on_points {μ : Measure Point} [IsProbabilityMeasure μ] {f : Point → ℝ}
    (h : Continuous f) : Integrable f μ :=
  integrableOn_univ.mp (h.continuousOn.integrableOn_compact isCompact_univ)

theorem object_sum {I : Type} (s : Finset I) (f : I → ℝ → ℝ)
    (h : ∀ i, Continuous (f i)) :
    L.integral a (fun u => ∑ i ∈ s, f i u) = ∑ i ∈ s, L.integral a (f i) := by
  let _ := L.prob a
  exact integral_finsetSum s (f := fun i (u : Point) => f i u.val)
    (fun i _ => on_points (f:=fun u => f i u.val) (by fun_prop))

theorem object_mul (c : ℝ) (f : ℝ → ℝ) :
    L.integral a (fun u => c*f u) = c*L.integral a f := integral_const_mul _ _

theorem object_diff {f g : ℝ → ℝ} {c : ℝ} (hf : Continuous f) (hg : Continuous g)
    (h : ∀ u, |u| ≤ 1 → |f u - g u| ≤ c) :
    |L.integral a f - L.integral a g| ≤ c := by
  let _ := L.prob a
  rw [Mixtures.integral,Mixtures.integral,← integral_sub
    (on_points (f:=fun u => f u.val) (by fun_prop)) (on_points (f:=fun u => g u.val) (by fun_prop))]
  have h1 (u : Point) : ‖f u.val - g u.val‖ ≤ c := by
    rw [Real.norm_eq_abs]
    exact h _ (point_abs u)
  simpa [Real.norm_eq_abs] using norm_integral_le_of_norm_le_const (ae_of_all (L.μ a) h1)

end Img.Proofs
