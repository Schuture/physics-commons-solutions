import ImgDefs.Line
import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas
import Mathlib.Analysis.SpecialFunctions.Exponential
import Mathlib.Analysis.CStarAlgebra.ContinuousMap

/-! Quadratic forms of effects on continuous pupil fields. Each form is the
real part of a Hermitian form, invariant on the diagonal under multiplication
by i. Their sum is the squared L² norm for the uniform pupil. -/
noncomputable section
namespace Img
open MeasureTheory
variable {T Y : Type} [TopologicalSpace T] [CompactSpace T] [Fintype Y] {n : ℕ}

abbrev Beam (T : Type) [TopologicalSpace T] := C(T,ℂ)

def clipPoint : ℝ → Point := Set.projIcc (-1:ℝ) 1 (by norm_num)

def uniformSlit : Measure Point :=
  (((2⁻¹ : ENNReal)) • volume.restrict (Set.Ioc (-1:ℝ) 1)).map clipPoint

abbrev Effects (T : Type) [TopologicalSpace T] (Y : Type) :=
  Y → Beam T → Beam T → ℝ

structure POVM [MeasurableSpace T] (ν : Measure T) (B : Effects T Y) : Prop where
  symm : ∀ y v w, B y v w = B y w v
  add : ∀ y v w z, B y (v + w) z = B y v z + B y w z
  scale : ∀ y (c : ℝ) v w, B y (c • v) w = c * B y v w
  phase : ∀ y v, B y (Complex.I • v) (Complex.I • v) = B y v v
  pos : ∀ y v, 0 ≤ B y v v
  total : ∀ v, ∑ y, B y v v = ∫ t, ‖v t‖^2 ∂ν

def plane (δ u : ℝ) : Beam Point :=
  ⟨fun t => phaseWave (δ*t.val) u, by unfold phaseWave; fun_prop⟩

abbrev ArrayPoint (n : ℕ) := Fin n → Point

def tensorPlane (δ : ℝ) (u : ArrayPoint n) : Beam (ArrayPoint n) :=
  ⟨fun t => ∏ i, phaseWave (δ*(t i).val) (u i).val, by unfold phaseWave; fun_prop⟩

def copies (μ : Measure Point) (n : ℕ) := Measure.pi (fun _ : Fin n => μ)

def BornSingle (δ : ℝ) (E : Experiment Source) :=
  ∃ B : Effects Point E.X, POVM uniformSlit B ∧
    ∀ a y, E.p a y = allObjects.integral a (fun u => B y (plane δ u) (plane δ u))

def BornJoint (δ : ℝ) (n : ℕ) (E : Experiment Source) :=
  ∃ B : Effects (ArrayPoint n) E.X, POVM (copies uniformSlit n) B ∧
    ∀ a y, E.p a y = ∫ u, B y (tensorPlane δ u) (tensorPlane δ u) ∂copies a.val n

/-- Include both a joint readout and, explicitly, independent uses of a
single-photon instrument. No ancillary randomization of the estimator is needed. -/
def slitJoint (δ : ℝ) : Model Source := fun n =>
  {E | BornJoint δ n E ∨ ∃ F : Experiment Source, BornSingle δ F ∧ E = repeatExp F n}

def jointCount (m : ℕ) (δ τ : ℝ) := photons (slitBeta m) (slitJoint δ) τ

end Img
