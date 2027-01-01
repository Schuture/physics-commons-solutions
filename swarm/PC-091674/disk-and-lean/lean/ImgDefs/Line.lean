import ImgDefs.Intensity
import ImgDefs.Density
import ImgDefs.Pupil
import Mathlib.MeasureTheory.Measure.WithDensity

/-! The actual object space, Legendre coordinates and ideal position readout. -/
noncomputable section
namespace Img
open Real MeasureTheory

abbrev Source := {μ : Measure Point // IsProbabilityMeasure μ}

def allObjects : Mixtures Source := ⟨Subtype.val, fun a => a.property⟩

def cosinePoint (θ : ℝ) : Point := ⟨cos θ,abs_le.mp (abs_cos_le_one θ)⟩

def arcMeasure (m : ℕ) (b : Bool) : Measure Point :=
  ((volume.restrict (Set.Ioc (0:ℝ) π)).withDensity
    (fun θ => ENNReal.ofReal (tilt m b θ))).map cosinePoint

def slitBeta (m : ℕ) (a : Source) : Vec m :=
  fun j => allObjects.integral a (legCoord (j.val+1))

def lineImage (δ : ℝ) (a : Source) (x : ℝ) := allObjects.integral a (slitPSF δ x)

def lineCount (m : ℕ) (δ τ : ℝ) := densityPhotons (slitBeta m) (lineImage δ) τ

def phaseWave (t x : ℝ) := Complex.exp (↑(-t*x) * Complex.I)

/-- Fourier rule on the passband, in its weak form against any complex scalar. -/
def LineTransfer (δ : ℝ) := ∀ a : Source, ∀ t : ℝ, |t| ≤ 2 → ∀ z : ℂ,
  expectation (lineImage δ a) (fun x => (z * phaseWave t x).re) =
  (1-|t|/2) * allObjects.integral a (fun u => (z * phaseWave t (δ*u)).re)

def weightedGap (m : ℕ) (δ x : ℝ) :=
  (1 + x^2) * (slitImage m true δ x - slitImage m false δ x)^2

/-- Weighted Plancherel estimate immediately after (S:floor). -/
structure LinePower (m : ℕ) (δ : ℝ) : Prop where
  int : Integrable (weightedGap m δ)
  bound : (∫ x, weightedGap m δ x) ≤ (2/π)*(1+(m+1:ℝ)^2/4) * taylorE δ m^2

end Img
