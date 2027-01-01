import ImgDefs.Basic
import Mathlib.MeasureTheory.Integral.Pi

/-! Independent camera readout with respect to volume. -/
noncomputable section
namespace Img
open MeasureTheory
variable {X : Type} [MeasureSpace X] {m : ℕ}

structure IsPDF (p : X → ℝ) : Prop where
  nonneg : ∀ x, 0 ≤ p x
  int : Integrable p
  mass : ∫ x, p x = 1

def expectation (p f : X → ℝ) := ∫ x, p x * f x

def chiInt (p q : X → ℝ) := ∫ x, (p x - q x)^2 / q x

def densityTV (p q : X → ℝ) := (∫ x, |p x - q x|) / 2

def densityRisk (p : X → ℝ) (g : X → Vec m) (b : Vec m) :=
  expectation p (fun x => sqDist (g x) b)

def densityMean (p : X → ℝ) (g : X → Vec m) : Vec m :=
  fun j => expectation p (fun x => g x j)

/-- Include integrability, since Lean assigns a value even to divergent integrals. -/
structure Expect (p f : X → ℝ) (c : ℝ) : Prop where
  int : Integrable (fun x => p x * f x)
  val : expectation p f = c

variable {Θ : Type}

/-- Success for a measurable estimator under all objects, including
integrability of the loss at every object. -/
def densitySuccess (β : Θ → Vec m) (p : Θ → X → ℝ) (τ : ℝ) (n : ℕ) : Prop :=
  ∃ g : (Fin n → X) → Vec m, Measurable g ∧ ∀ a,
    Integrable (fun x => tensor (p a) n x * sqDist (g x) (β a)) ∧
    densityRisk (tensor (p a) n) g (β a) ≤ τ^2

def densityPhotons (β : Θ → Vec m) (p : Θ → X → ℝ) (τ : ℝ) : ℕ :=
  sInf {n | densitySuccess β p τ n}

end Img
