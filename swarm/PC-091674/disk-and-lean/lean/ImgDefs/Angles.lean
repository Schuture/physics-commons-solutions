import ImgDefs.Basic
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Data.Nat.Choose.Central

/-! Tilted arcsine objects in the angle variable θ, u = cos θ. -/
noncomputable section
namespace Img
open Real

/-- Legendre polynomial evaluated by Bonnet's recurrence (P_j(1)=1). -/
def legendre : ℕ → ℝ → ℝ
  | 0 => fun _ => 1
  | 1 => fun x => x
  | n+2 => fun x => ((2*(n:ℝ)+3) * (x * legendre (n+1) x) -
      ((n:ℝ)+1) * legendre n x) / ((n:ℝ)+2)

def radialLeg (j : ℕ) (θ : ℝ) := legendre j (cos θ)
def legCoord (j : ℕ) (u : ℝ) := Real.sqrt (2*j+1) * legendre j u

def tilt (m : ℕ) (b : Bool) (θ : ℝ) :=
  (1 + (if b then 1 else -1) * cos (m*θ) / 2) / π

/-- Expectation under the tilted object. -/
def arc (m : ℕ) (b : Bool) (f : ℝ → ℝ) :=
  ∫ θ in (0:ℝ)..π, tilt m b θ * f (cos θ)

/-- Cosine coefficient with the arcsine probability normalization. -/
def cosineMoment (m : ℕ) (f : ℝ → ℝ) :=
  (∫ θ in (0:ℝ)..π, cos (m*θ) * f θ) / π

def sep (m : ℕ) : ℝ := Real.sqrt (2*m+1) * Nat.centralBinom m / 4^m

end Img
