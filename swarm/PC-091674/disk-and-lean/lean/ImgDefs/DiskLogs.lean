import ImgDefs.Disk

noncomputable section
namespace Img
open Real

/-- The refined disk expansion keeps the width correction on the
lower side of the camera bound. -/
def DiskPrecision (Q D : Cost) :=
  ∃ K : ℝ, 1 ≤ K ∧ ∃ M : ℕ, ∀ m ≥ M, ∀ δ, Width δ →
    0 < Q m δ ∧ 0 < D m δ ∧
    |log (Q m δ) - leading (2*halfUp m) δ - 2*log m| ≤ K ∧
    log δ - K ≤ log (D m δ) - 2*leading m δ + log m/2 ∧
    log (D m δ) - 2*leading m δ + log m/2 ≤ K

def DiskCoarse (Q D : Cost) :=
  ∃ K : ℝ, 0 < K ∧ ∃ M : ℕ, ∀ m ≥ M, ∀ δ, Width δ →
    Between (exp (-K*m)) (exp (K*m)) (Q m δ) ((m/δ)^(2*halfUp m)) ∧
    Between (exp (-K*m)*δ) (exp (K*m)) (D m δ) ((m/δ)^(2*m))

def CoordinateRatio (Q D : Cost) :=
  ∀ ε : ℝ, 0 < ε → ∃ M : ℕ, ∀ δ, Width δ → ∀ n q d,
    OrderAt Q δ n q → OrderAt D δ n d → M ≤ max q d →
      |(diskDim q:ℝ)/diskDim d - 4| < ε

end Img
