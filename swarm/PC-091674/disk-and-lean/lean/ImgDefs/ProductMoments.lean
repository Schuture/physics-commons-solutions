import ImgDefs.Rotation

/-! Exact calibration of the ideal normalized products in the receiver.
The missing odd-order square is handled as an additional error. -/
noncomputable section
namespace Img
open MeasureTheory Real
variable {m : ℕ}

def productMoment (δ : ℝ) (ell : ℕ → ℝ) (h : Point → ℕ → ℝ) (i : Fin m) (n : ℕ) :=
  ∫ u, chebC n u.val * idealPort δ ell (h u) i ∂arcsine

def productMatrix (m : ℕ) (δ : ℝ) (ell : ℕ → ℝ) (h : Point → ℕ → ℝ) : Square m :=
  fun i j => (√2 / scale δ (mode j)) * productMoment δ ell h i (degree j)

def productOffset (m : ℕ) (δ : ℝ) (ell : ℕ → ℝ) (h : Point → ℕ → ℝ) : Vec m :=
  fun i => productMoment δ ell h i 0

end Img
end

noncomputable section
namespace Img

def calibratedScore (m : ℕ) (δ : ℝ) (ell : ℕ → ℝ) (A : Square m) (x : Port m) : Vec m :=
  let t := yPort δ ell x - productOffset m δ ell (rotatedResponse m δ)
  combine (fun i j => thetaT m j i) (thetaOffset m) (fun j => act A t j / scale δ (mode j))

end Img
