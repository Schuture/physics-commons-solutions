import ImgDefs.Basic

noncomputable section
namespace Img
variable {m : ℕ}

/-- Degree, distance below the top degree, and half-degree of a slot. -/
def degree (i : Fin m) := i.val+1
def gap (i : Fin m) := m - degree i
def mode (i : Fin m) := halfUp (degree i)

def qScale (δ : ℝ) (m : ℕ) := scale δ (halfUp m)
def bigS (δ : ℝ) (m : ℕ) := scale (2*δ) m

def qRate (δ : ℝ) (m : ℕ) := 1 / qScale δ m ^ 2
def dRate (δ r : ℝ) (m : ℕ) := 1 / (r * bigS δ m) ^ 2

/-- Analytic Gram matrix represented in coordinates b₁,...,bₘ.
The quadratic form uses real coefficients as in (S:rm). -/
abbrev Square (m : ℕ) := Fin m → Fin m → ℝ

def quad (G : Square m) (x : Vec m) := ∑ i, x i * ∑ j, G i j * x j

def energies (G : Square m) (t : Fin m) : Set ℝ :=
  {y | ∃ x : Vec m, x t = 1 ∧ y = quad G x}

def radius (G : Square m) (t : Fin m) := Real.sqrt (sInf (energies G t))

/-- Only the two end estimates of (S:last) are required. -/
structure GramData (m : ℕ) (δ C : ℝ) where
  G : Square m
  t : Fin m
  top : degree t = m
  leading : ∀ x, ((m:ℝ) * x t)^2 ≤ C^2 * quad G x
  direct : G t t ≤ (C * m)^2 / δ

def GramData.r {δ C : ℝ} (g : GramData m δ C) := radius g.G g.t

/-- Non-asymptotic statement of rate comparability. -/
def Between (c C n T : ℝ) : Prop := c*T ≤ n ∧ n ≤ C*T

/-- A uniform big-Theta statement, with absolute dependence on any
parameters (such as τ) held fixed outside this predicate. -/
def UniformOrder (N T : ℕ → ℝ → ℝ) : Prop :=
  ∃ c C : ℝ, 0 < c ∧ 0 < C ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ → Between c C (N m δ) (T m δ)

end Img
