import ImgDefs.Hilbert
import Mathlib.MeasureTheory.Measure.GiryMonad

/-! Positive operator-valued measures on arbitrary measurable outcome
spaces. The mixture of the vector laws defines the observation law. -/
noncomputable section
namespace Img
open MeasureTheory
open scoped InnerProductSpace

structure OperatorMeasurement (n : ℕ) (X : Type) [MeasurableSpace X] where
  weight : PupilSpace n → Measure X
  finite : ∀ x, IsFiniteMeasure (weight x)
  total : ∀ x, (weight x).real Set.univ = ‖x‖^2
  operator : ∀ s, MeasurableSet s → ∃ L : PupilOp n, L.toLinearMap.IsSymmetric ∧
    ∀ x, (weight x).real s = (⟪L x,x⟫_ℂ).re

def observation {n : ℕ} {X : Type} [MeasurableSpace X] (R : OperatorMeasurement n X)
    (δ : ℝ) (a : Source) : Measure X :=
  (copies a.val n).bind (fun u => R.weight (pupilVector (tensorPlane δ u)))

def quantumSuccess (A : Set Source) (m : ℕ) (δ τ : ℝ) (n : ℕ) :=
  ∃ (X : Type) (_ : MeasurableSpace X) (R : OperatorMeasurement n X) (g : X → Vec m),
    Measurable g ∧ ∀ a ∈ A,
      Integrable (fun x => sqDist (g x) (slitBeta m a)) (observation R δ a) ∧
      (∫ x, sqDist (g x) (slitBeta m a) ∂observation R δ a) ≤ τ^2

def quantumCount (A : Set Source) (m : ℕ) (δ τ : ℝ) :=
  sInf {n | quantumSuccess A m δ τ n}

def quantumQ (A : Set Source) (τ : ℝ) : Cost := fun m δ => quantumCount A m δ τ

end Img
