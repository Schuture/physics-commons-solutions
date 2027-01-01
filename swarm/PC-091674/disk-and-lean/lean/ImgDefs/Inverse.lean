import ImgDefs.Sharp
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

noncomputable section
namespace Img
variable {m : ℕ}

/-- Finite calibration matrix in the scaled coordinates. -/
def act (G : Square m) (x : Vec m) : Vec m := fun i => dot (G i) x

def nearId (G : Square m) (ρ : ℝ) : Prop :=
  ∀ i, ∑ j, |G i j - (if i=j then 1 else 0)| ≤ ρ

def rowBound (G : Square m) (ρ : ℝ) : Prop := ∀ i, ∑ j, |G i j| ≤ ρ

def inversePair (G A : Square m) : Prop :=
  (∀ x, act A (act G x) = x) ∧ (∀ x, act G (act A x) = x)

def IsParity (G : Square m) : Prop :=
  ∀ i j, i.val % 2 ≠ j.val % 2 → G i j = 0

end Img
