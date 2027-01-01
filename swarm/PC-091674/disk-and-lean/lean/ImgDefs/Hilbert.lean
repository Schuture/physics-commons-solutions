import ImgDefs.FullModel
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.MeasureTheory.Function.ContinuousMapDense

/-! Joint measurements directly on the complex Hilbert space of the
product pupil. Countable additivity is encoded by one finite measure
for each vector. A bounded Hermitian operator gives each event. -/
noncomputable section
namespace Img
open MeasureTheory
open scoped InnerProductSpace

abbrev PupilSpace (n : ℕ) := Lp ℂ 2 (copies uniformSlit n)
abbrev PupilOp (n : ℕ) := PupilSpace n →L[ℂ] PupilSpace n

open Classical in
def pupilVector {n : ℕ} (v : Beam (ArrayPoint n)) : PupilSpace n :=
  if _h : IsFiniteMeasure (copies uniformSlit n) then
    ContinuousMap.toLp 2 (copies uniformSlit n) ℂ v
  else 0

structure HilbertEstimate (m n : ℕ) (δ : ℝ) where
  weight : PupilSpace n → Measure (Vec m)
  finite : ∀ x, IsFiniteMeasure (weight x)
  total : ∀ x, (weight x).real Set.univ = ‖x‖^2
  operator : ∀ s, MeasurableSet s → ∃ L : PupilOp n, L.toLinearMap.IsSymmetric ∧
    ∀ x, (weight x).real s = (⟪L x,x⟫_ℂ).re
  law : Source → Measure (Vec m)
  prob : ∀ a, IsProbabilityMeasure (law a)
  born : ∀ a s, MeasurableSet s → (law a).real s =
    ∫ u, (weight (pupilVector (tensorPlane δ u))).real s ∂copies a.val n

def hilbertSuccess (A : Set Source) (m : ℕ) (δ τ : ℝ) (n : ℕ) :=
  ∃ E : HilbertEstimate m n δ, ∀ a ∈ A,
    Integrable (fun z => sqDist z (slitBeta m a)) (E.law a) ∧
    (∫ z, sqDist z (slitBeta m a) ∂E.law a) ≤ τ^2

def hilbertCount (A : Set Source) (m : ℕ) (δ τ : ℝ) :=
  sInf {n | hilbertSuccess A m δ τ n}

def hilbertQ (A : Set Source) (τ : ℝ) : Cost := fun m δ => hilbertCount A m δ τ

end Img
