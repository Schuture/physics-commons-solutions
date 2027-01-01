import ImgDefs.Sharp

/-! Uniform logarithmic limits and the inverse order problem. -/
noncomputable section
namespace Img

abbrev Cost := ℕ → ℝ → ℝ
abbrev Family := (m : ℕ) → ℝ → Slit m

def quantumCost (D : Family) (τ : ℝ) : Cost := fun m δ => nQ (D m δ) τ
def cameraCost (D : Family) (τ : ℝ) : Cost := fun m δ => nD (D m δ) τ
def costRatio (D : Family) (τ : ℝ) : Cost :=
  fun m δ => (nD (D m δ) τ:ℝ) / nQ (D m δ) τ

def logScale (x δ : ℝ) := Real.log (x/δ)
def growth (m : ℕ) (δ : ℝ) := m * logScale m δ
def leading (x δ : ℝ) := x * (logScale x δ + Real.log 2 - 1)

/-- Uniform logarithmic expansion with error O(log(m/δ)). -/
def PreciseLog (N : Cost) (a : ℝ) :=
  ∃ K : ℝ, 1 ≤ K ∧ ∃ M : ℕ, ∀ m ≥ M, ∀ δ, Width δ →
    0 < N m δ ∧ |Real.log (N m δ) - a * leading m δ| ≤ K * logScale m δ

/-- Uniform equivalence of log N to a times m log(m/δ). -/
def LogLaw (N : Cost) (a : ℝ) :=
  ∀ ε : ℝ, 0 < ε → ∃ M : ℕ, ∀ m ≥ M, ∀ δ, Width δ →
    0 < N m δ ∧ 0 < growth m δ ∧ |Real.log (N m δ) / (a * growth m δ) - 1| < ε

def LogLaws (D : Family) (τ : ℝ) :=
  LogLaw (quantumCost D τ) 1 ∧ LogLaw (cameraCost D τ) 2 ∧ LogLaw (costRatio D τ) 1

/-- Largest positive order whose threshold is within the exposure budget. -/
def OrderAt (N : Cost) (δ : ℝ) (n m : ℕ) :=
  IsGreatest {j | 0 < j ∧ N j δ ≤ (n:ℝ)} m

open Classical in
/-- Nonnegative real Lambert W. Only used for positive arguments.
Existence and uniqueness on the nonnegative axis are proved. -/
def lambert (z : ℝ) : ℝ :=
  if h : ∃ u : ℝ, 0 ≤ u ∧ u * Real.exp u = z then h.choose else 0

def inverseOrder (a δ : ℝ) (n : ℕ) :=
  Real.log n / (a * lambert (2 * Real.log n / (a * Real.exp 1 * δ)))

def InverseLaw (N : Cost) (a : ℝ) :=
  ∃ K : ℝ, 0 < K ∧ ∃ M : ℕ, ∀ δ, Width δ → ∀ n m, OrderAt N δ n m → M ≤ m →
    1 < n ∧ |(m:ℝ) - inverseOrder a δ n| ≤ K

def ExposureRatio (Q D : Cost) (c : ℝ) :=
  ∀ ε : ℝ, 0 < ε → ∃ M : ℕ, ∀ δ, Width δ → ∀ n q d,
    OrderAt Q δ n q → OrderAt D δ n d → M ≤ max q d → |(q:ℝ)/d - c| < ε

def HasOrders (N : Cost) :=
  ∀ δ, Width δ → ∀ M : ℕ, ∃ n₀ : ℕ, ∀ n ≥ n₀, ∃ m ≥ M, OrderAt N δ n m

end Img
