import ImgDefs.Angles
import ImgDefs.Scales
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse

/-! Coefficients for conversion from ordinary (not normalized) T_j moments.
The matrix for C_j moments has its nonconstant columns divided by √2. -/
noncomputable section
namespace Img
open Real

def chebT (n : ℕ) (u : ℝ) := cos (n*arccos u)
def chebC (n : ℕ) (u : ℝ) := if n = 0 then 1 else sqrt 2 * chebT n u

def centralH (n : ℕ) := (Nat.centralBinom n : ℝ) / 4^n
def seriesCoeff (n i : ℕ) := centralH i * centralH (n-i)
def seriesWave (n i : ℕ) (θ : ℝ) := cos (((n:ℝ)-2*i)*θ)
def legSeries (n : ℕ) (θ : ℝ) :=
  ∑ i ∈ Finset.range (n+1), seriesCoeff n i * seriesWave n i θ

def harmonic (n i : ℕ) := if i+i ≤ n then n-i-i else i+i-n

def chebCoeff (n j : ℕ) := ∑ i ∈ Finset.range (n+1),
  if harmonic n i = j then Real.sqrt (2*n+1)*seriesCoeff n i else 0

def thetaT (m : ℕ) : Square m := fun j i => chebCoeff (degree j) (degree i)
def thetaOffset (m : ℕ) : Vec m := fun j => chebCoeff (degree j) 0
def thetaC (m : ℕ) : Square m := fun j i => thetaT m j i / sqrt 2

end Img
