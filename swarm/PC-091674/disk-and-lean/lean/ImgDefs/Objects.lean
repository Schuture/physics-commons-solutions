import Mathlib.MeasureTheory.Integral.Bochner.Basic

noncomputable section
namespace Img
open MeasureTheory

abbrev Point := Set.Icc (-1:ℝ) 1

/-- Object coordinates use probability measures on the whole closed interval. -/
structure Mixtures (Θ : Type) where
  μ : Θ → Measure Point
  prob : ∀ a, IsProbabilityMeasure (μ a)

def Mixtures.integral {Θ : Type} (L : Mixtures Θ) (a : Θ) (f : ℝ → ℝ) :=
  ∫ u, f u.val ∂L.μ a

end Img
