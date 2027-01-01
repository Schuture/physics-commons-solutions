import ImgDefs.Optical

/-! Measurable joint estimates on an arbitrary class of slit sources. -/
noncomputable section
namespace Img
open MeasureTheory

def densityClass : Set Source := {a | a.val ≪ uniformSlit}

/-- A positive operator valued measure on the final estimates. On each field
the diagonal is a countably additive finite measure. Every event and its
complement are given by a pair of positive forms summing to the identity. -/
structure JointEstimate (m n : ℕ) (δ : ℝ) where
  effect : Beam (ArrayPoint n) → Measure (Vec m)
  finite : ∀ v, IsFiniteMeasure (effect v)
  binary : ∀ s, MeasurableSet s → ∃ B : Effects (ArrayPoint n) Bool,
    POVM (copies uniformSlit n) B ∧ ∀ v,
      (effect v).real s = B true v v ∧ (effect v).real sᶜ = B false v v
  law : Source → Measure (Vec m)
  prob : ∀ a, IsProbabilityMeasure (law a)
  born : ∀ a s, MeasurableSet s → (law a).real s =
    ∫ u, (effect (tensorPlane δ u)).real s ∂copies a.val n

def fullRisk {m n : ℕ} {δ : ℝ} (E : JointEstimate m n δ) (a : Source) :=
  ∫ z, sqDist z (slitBeta m a) ∂E.law a

/-- Either direct measurement of the estimate, or finite readout with
postprocessing, including the explicitly specified independent repetitions. -/
def fullSuccess (A : Set Source) (m : ℕ) (δ τ : ℝ) (n : ℕ) :=
  (∃ E : JointEstimate m n δ, ∀ a ∈ A,
    Integrable (fun z => sqDist z (slitBeta m a)) (E.law a) ∧ fullRisk E a ≤ τ^2) ∨
  (∃ E ∈ slitJoint δ n, E.Valid ∧ ∃ g : E.X → Vec m,
    ∀ a ∈ A, risk (E.p a) g (slitBeta m a) ≤ τ^2)

def fullCount (A : Set Source) (m : ℕ) (δ τ : ℝ) :=
  sInf {n | fullSuccess A m δ τ n}

def classCount (A : Set Source) (m : ℕ) (δ τ : ℝ) :=
  densityPhotons (fun a : A => slitBeta m a.val) (fun a => lineImage δ a.val) τ

def fullQ (A : Set Source) (τ : ℝ) : Cost := fun m δ => fullCount A m δ τ
def classD (A : Set Source) (τ : ℝ) : Cost := fun m δ => classCount A m δ τ
def classRatio (A : Set Source) (τ : ℝ) : Cost := fun m δ => classD A τ m δ / fullQ A τ m δ

end Img
