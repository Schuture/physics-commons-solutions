import ImgDefs.Passband
import ImgDefs.Frequency

noncomputable section
namespace Img
open MeasureTheory Real

def cameraG (p : ℝ → ℝ) (z : ℝ) := angularFT (fun x => (p x:ℂ)) (2*z)

/-- The derivative can be chosen to be zero at the endpoints. Its value at
the finitely many breakpoints is irrelevant to the integral. -/
structure Slopes (p : ℝ → ℝ) (d : ℝ → ℂ) : Prop where
  band : ∀ z : ℝ, 1 ≤ |z| → cameraG p z = 0
  lip : ∃ L : ℝ, 0 ≤ L ∧ ∀ t s, ‖cameraG p t-cameraG p s‖ ≤ L*|t-s|
  slope : ∀ᵐ t ∂volume, HasDerivAt (cameraG p) (d t) t
  zero : ∀ z : ℝ, 1 ≤ |z| → d z = 0

def baseEnergy (d : ℝ → ℂ) := ∫ z in (-1:ℝ)..1, ‖d z‖^2
def foldEnergy (d : ℝ → ℂ) := ∫ z in (0:ℝ)..1, ‖d z+d (z-1)‖^2

def fringe (δ : ℝ) := (√(1+δ^2)-δ)^2
def harmonicCost (p : ℝ → ℝ) (n : ℕ) :=
  ∫ x, (x*p x)^2 * cos (2*n*x)
def fringeCost (δ : ℝ) (p : ℝ → ℝ) (n : ℕ) :=
  ∫ x, noiseWeight δ x * p x^2 * cos (2*n*x)

end Img
