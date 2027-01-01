import ImgDefs.Sharp
import Mathlib.LinearAlgebra.Matrix.Block

/-! Real finite sections of the photon-state factors. -/
noncomputable section
namespace Img
open Matrix
variable {m : ℕ}

abbrev Mat (m : ℕ) := Matrix (Fin m) (Fin m) ℝ

def hsSq (X : Mat m) := ∑ i, lenSq (X i)

def sqOpBound (X : Mat m) (C : ℝ) :=
  ∀ v : Vec m, lenSq (v ᵥ* X) ≤ C * lenSq v

def sqOpFloor (X : Mat m) (C : ℝ) :=
  ∀ v : Vec m, lenSq v ≤ C * lenSq (v ᵥ* X)

def formVal (M : Mat m) (v : Vec m) := v ⬝ᵥ M *ᵥ v

structure PositiveLower (R : Mat m) : Prop where
  triangle : R.IsLowerTriangular
  positive : ∀ i, 0 < R i i

def conditioned (M : Mat m) (C : ℝ) :=
  ∀ v, lenSq v ≤ C * formVal M v ∧ formVal M v ≤ C * lenSq v

def firstBlock (N : ℕ) (hN : N ≤ m) (R : Mat m) : Mat N :=
  R.submatrix (Fin.castLE hN) (Fin.castLE hN)

end Img
