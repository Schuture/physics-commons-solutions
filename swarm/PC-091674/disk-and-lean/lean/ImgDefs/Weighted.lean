import ImgDefs.PhysicalPorts

/-! Continuous signed image columns and the weighted camera inner product. -/
noncomputable section
namespace Img
open MeasureTheory Real
variable {m : ℕ}

def arcsine : Measure Point :=
  (((ENNReal.ofReal π)⁻¹) • volume.restrict (Set.Ioc (0:ℝ) π)).map cosinePoint

def arcMean (f : ℝ → ℝ) := ∫ u, f u.val ∂arcsine

def angularTilt (h : ℝ → ℝ) (b : Bool) (u : ℝ) := 1 + (if b then 1 else -1) * h u / 2

def tiltedArc (h : ℝ → ℝ) (b : Bool) : Measure Point :=
  arcsine.withDensity (fun u => ENNReal.ofReal (angularTilt h b u.val))

def packetC (v : Vec m) (u : ℝ) := ∑ j, v j * chebC (degree j) u

def baseLine (δ x : ℝ) := arcMean (slitPSF δ x)

def signColumn (δ : ℝ) (j : ℕ) (x : ℝ) :=
  arcMean (fun u => chebC j u * slitPSF δ x u)

def synthesis (δ : ℝ) (v : Vec m) (x : ℝ) := ∑ i, v i * signColumn δ (degree i) x

def noiseWeight (δ x : ℝ) := x^2 / (sin x^2 + δ^2)

def wPair (δ : ℝ) (f g : ℝ → ℝ) := ∫ x, noiseWeight δ x * f x * g x

def wEnergy (δ : ℝ) (f : ℝ → ℝ) := ∫ x, noiseWeight δ x * f x ^ 2

def wGram (m : ℕ) (δ : ℝ) : Square m :=
  fun i j => wPair δ (signColumn δ (degree i)) (signColumn δ (degree j))

def wScore (δ : ℝ) (v : Vec m) (x : ℝ) := noiseWeight δ x * synthesis δ v x

def wReadout (δ : ℝ) (A : Square m) (x : ℝ) : Vec m := fun j =>
  thetaOffset m j + (wScore δ (A j) x - expectation (baseLine δ) (wScore δ (A j)))

def remainder (δ : ℝ) (a : Source) (v : Vec m) (x : ℝ) :=
  lineImage δ a x - baseLine δ x - synthesis δ (cMoment m a + v) x

end Img
