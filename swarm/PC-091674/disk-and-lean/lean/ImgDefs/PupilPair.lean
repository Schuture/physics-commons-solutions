import ImgDefs.SlitLU

noncomputable section
namespace Img
open Matrix

def purCost (C : ℝ) := 4*C^2*((2*C)^3 * (42336*C^2)^2 + 8*C)

def pupilState (n m : ℕ) (δ : ℝ) (b : Bool) : Mat n :=
  pupilB n δ * tiltGram n m b * (pupilB n δ)ᵀ

structure PupilPair (n m : ℕ) (δ e : ℝ) where
  V : Bool → Mat n
  gram : ∀ b, V b * (V b)ᵀ = pupilState n m δ b
  distance : hsSq (V true - V false) ≤ e

def matPair {n : ℕ} (X Y : Mat n) := ∑ i, ∑ j, X i j * Y i j

def PupilModeInputs :=
  ∃ C : ℝ, 30 ≤ C ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ → Nonempty (ModeSeries m δ C)

end Img
