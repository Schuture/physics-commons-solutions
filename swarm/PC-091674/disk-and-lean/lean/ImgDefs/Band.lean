import ImgDefs.Frequency

noncomputable section
namespace Img

/-- The m-th derivative in u after factoring out (-2iΔ)^m. -/
def bandJet (m : ℕ) (δ t u : ℝ) :=
  ↑(triangleBand t * (t/2)^m) * phaseWave t (δ*u)

def bandTest (δ t : ℝ) (z : ℂ) (u : ℝ) :=
  (z * (↑(triangleBand t) * phaseWave t (δ*u))).re

def derivativeScale (m : ℕ) (δ : ℝ) := ((↑(-2*δ) : ℂ)*Complex.I)^m

end Img
