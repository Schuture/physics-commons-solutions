import ImgDefs.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

/-! Lower bound on labels. Here the object distribution really is an
integrable density on an arbitrary probability space. -/
noncomputable section
namespace Img
open MeasureTheory
variable {U X : Type} [MeasurableSpace U] {m : ℕ} {μ : Measure U}

structure Density (μ : Measure U) where
  f : U → ℝ
  nonneg : ∀ u, 0 ≤ f u
  integrable : Integrable f μ
  mass : ∫ u, f u ∂μ = 1

/-- The constant and m nonconstant bounded real orthonormal functions. -/
structure Frame (μ : Measure U) (m : ℕ) where
  a : Option (Fin m) → U → ℝ
  constant : a none = fun _ => 1
  meas : ∀ j, Measurable (a j)
  bound : ∀ j, ∃ B : ℝ, ∀ u, |a j u| ≤ B
  orth : ∀ i j, ∫ u, a i u * a j u ∂μ = if i = j then 1 else 0

def Frame.expand (A : Frame μ m) (c : Option (Fin m) → ℝ) (u : U) :=
  ∑ j, c j * A.a j u

def Frame.target (A : Frame μ m) (b : Density μ) : Vec m :=
  fun j => ∫ u, b.f u * A.a (some j) u ∂μ

structure Labels (U X : Type) [MeasurableSpace U] [Fintype X] where
  p : X → U → ℝ
  meas : ∀ x, Measurable (p x)
  valid : ∀ u, IsLaw (fun x => p x u)

variable [Fintype X]

abbrev Labels.channel (L : Labels U X) (μ : Measure U) : Experiment (Density μ) where
  X := X
  p b x := ∫ u, b.f u * L.p x u ∂μ

def Labels.matrix (L : Labels U X) (A : Frame μ m) : X → Option (Fin m) → ℝ :=
  fun x j => ∫ u, A.a j u * L.p x u ∂μ

end Img
