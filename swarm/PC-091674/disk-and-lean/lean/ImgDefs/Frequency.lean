import ImgDefs.Line
import Mathlib.Analysis.Fourier.FourierTransform

noncomputable section
namespace Img
open MeasureTheory Real
open scoped FourierTransform

/-- Angular-frequency transform. Mathlib's Fourier transform uses cycles. -/
def angularFT (f : ℝ → ℂ) (t : ℝ) := ∫ x, phaseWave t x * f x

def triangleBand (t : ℝ) := max (1 - |t|/2) 0

def slitBox (y : ℝ) : ℂ :=
  (Set.Icc (-(1/(2*π))) (1/(2*π))).indicator (fun _ => 1) y

def triangleCycles (y : ℝ) : ℂ := ↑(triangleBand (2*π*y))

def baseImage (x : ℝ) := sinc x ^ 2 / π

def contrastImage (m : ℕ) (δ x : ℝ) := slitImage m true δ x - slitImage m false δ x

def bandContrast (m : ℕ) (δ t : ℝ) :=
  angularFT (fun x => ↑(contrastImage m δ x)) t

end Img
