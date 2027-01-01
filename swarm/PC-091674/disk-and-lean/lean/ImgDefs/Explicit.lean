import ImgDefs.Objects
import ImgDefs.Angles
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Sinc

/-! The two explicit finite budgets and the inputs to their independent proof. -/
noncomputable section
namespace Img
open Complex (I)
variable {m : ℕ} {Θ X : Type}

def taylorE (δ : ℝ) (m : ℕ) : ℝ := (2*δ)^m / (Nat.factorial m : ℝ)

def stepH (τ : ℝ) (m : ℕ) : ℝ := Real.sqrt τ / m

def angle (δ τ : ℝ) (m : ℕ) := stepH τ m * δ

def varianceFactor (m : ℕ) : ℝ := (m+1:ℝ)*m*(m+2)*16^m

def budgetB (τ : ℝ) (m : ℕ) := 16 * varianceFactor m / (15*τ^2)

def qLower (δ : ℝ) (m : ℕ) := (Nat.factorial m : ℝ) / (2*δ)^m

def dLower (δ : ℝ) (m : ℕ) :=
  25 * Real.log 2 / (576 * (1 + (m+1:ℝ)^2 / 4)) *
  (δ^2 * (Nat.factorial m : ℝ)^2 / (2*δ)^(2*m))

def qUpper (δ τ : ℝ) (m : ℕ) : ℕ :=
  ⌈2 * budgetB τ m / stepH τ m * (Real.sin (angle δ τ m))⁻¹ ^ (2 * halfUp m)⌉₊

def dUpper (δ τ : ℝ) (m : ℕ) : ℕ :=
  ⌈4 * budgetB τ m * (Real.sin (angle δ τ m))⁻¹ ^ (2*m)⌉₊

/-- Frequency (2r-a), with real casts before subtraction. -/
def freq (a r : ℕ) : ℝ := 2*(r:ℝ) - a

def phase (a r : ℕ) (t : ℝ) : ℂ := Complex.exp (↑(-freq a r * t) * I)

def coeff (q : ℝ) (a r : ℕ) : ℂ :=
  (-I / (2 * ↑(Real.sin q))) ^ a * ((-1) ^ r * (Nat.choose a r : ℂ))

def warp (q u : ℝ) := Real.sin (q*u) / Real.sin q

def aperture (q u : ℝ) := Real.sinc (q*u/2)^2

def transfer (h : ℝ) (a r : ℕ) := 1 - |freq a r| * h / 2

def camValue (h q : ℝ) (a : ℕ) (x : ℝ) : ℝ :=
  ∑ r ∈ Finset.range (a+1), (coeff q a r * phase a r (h*x)).re / transfer h a r

abbrev Coeffs (m : ℕ) := Fin m → Fin (m+1) → ℝ

def poly (A : Coeffs m) (j : Fin m) (u : ℝ) := ∑ i, A j i * u ^ (i:ℕ)

def multiplicity (j : Fin m) : ℝ := 2 * ((j:ℕ) + 1 : ℝ) + 1

/-- Polynomial and angular-derivative inputs in the common approximation.
The first bound is the coefficient 1-norm, the second is pointwise. -/
structure Approximation (L : Mixtures Θ) (β : Θ → Vec m) (A : Coeffs m)
    (q : ℝ) (w : ℝ → ℝ) : Prop where
  weight : Continuous w
  target : ∀ a j, β a j = L.integral a (poly A j)
  coeffBound : ∀ j, ∑ i, |A j i| ≤ Real.sqrt (multiplicity j) * 4^((j:ℕ)+1)
  angular : ∀ u, |u| ≤ 1 → ∀ j, |w u * poly A j (warp q u) - poly A j u| ≤
    Real.sqrt (multiplicity j) * ((m+1:ℝ)*q^2)

/-- The one-photon experiment obtained by choosing a setting uniformly. -/
abbrev randomized {d : ℕ} [Fintype X] (p : Θ → Fin d → X → ℝ) : Experiment Θ where
  X := Fin d × X
  p a z := (d:ℝ)⁻¹ * p a z.1 z.2

def randomValue (A : Coeffs m) (Y : Fin (m+1) → X → ℝ) (z : Fin (m+1) × X) : Vec m :=
  fun j => (m+1:ℝ) * (A j z.1 * Y z.1 z.2)

def cameraValue (A : Coeffs m) (h q : ℝ) (loc : X → ℝ) (x : X) : Vec m :=
  fun j => ∑ i, A j i * camValue h q i (loc x)

/-- The Fourier transfer identity only at frequencies used in the estimator. -/
structure FourierData (C : Experiment Θ) (L : Mixtures Θ) (h q : ℝ)
    (m : ℕ) (loc : C.X → ℝ) : Prop where
  valid : C.Valid
  fourier : ∀ a (i : Fin (m+1)) r, r ≤ i.val → ∀ z : ℂ,
    ev (C.p a) (fun x => (z * phase i r (h * loc x)).re) =
    transfer h i r * L.integral a (fun u => (z * phase i r (q*u)).re)

/-- Spectral readout of (S:O). N j is the squared norm of v_j.
The second-moment input uses the parallelogram inequality and responses ≤ 1. -/
structure SpectralData (M : Model Θ) (L : Mixtures Θ) (h q : ℝ) (m : ℕ) where
  X : Type
  [fin : Fintype X]
  p : Θ → Fin (m+1) → X → ℝ
  valid : ∀ a i, IsLaw (p a i)
  access : Accessible M (randomized p)
  Y : Fin (m+1) → X → ℝ
  N : ℕ → ℝ
  intervals : ∀ j, j ≤ halfUp m → N j ≤
    (2/h) * ∑ r ∈ Finset.range (j+1), ‖coeff q j r‖^2
  first : ∀ a i, ev (p a i) (Y i) =
    L.integral a (fun u => aperture q u * (warp q u ^ (i.val/2) * warp q u ^ halfUp i))
  second : ∀ a i, ev (p a i) (fun x => Y i x ^ 2) ≤ (N (i.val/2) + N (halfUp i)) / 2

attribute [instance] SpectralData.fin

/-- Two-object inputs of the short proof. The camera uses a positive
quadrature weight W in the roles of 1+x² and the integration measure. -/
structure HardPair (D : Slit m) (δ : ℝ) where
  plus : D.Obj
  minus : D.Obj
  last : Fin m
  top : last.val + 1 = m
  coordsPlus : ∀ i, D.beta plus i = arc m true (legCoord (i.val+1))
  coordsMinus : ∀ i, D.beta minus i = arc m false (legCoord (i.val+1))
  trace : ℕ → ℝ
  initial : trace 0 = 0
  telescope : ∀ n, trace (n+1) ≤ trace n + taylorE δ m
  helstrom : ∀ n E, E ∈ D.joint n → E.Valid → 2 * tv (E.p plus) (E.p minus) ≤ trace n
  W : D.camera.X → ℝ
  weight : ∀ x, 0 < W x
  floor : ∀ x, 25*δ^2/(288*Real.pi) ≤ W x * D.camera.p minus x
  plancherel : (∑ x, W x * (D.camera.p plus x - D.camera.p minus x)^2) ≤
    (2/Real.pi) * (1 + (m+1:ℝ)^2 / 4) * taylorE δ m ^ 2

end Img
