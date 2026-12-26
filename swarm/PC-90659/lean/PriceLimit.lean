import Mathlib.Tactic
/- Natural logarithms of the necessary inequalities of B2 in PRICES.md.
   H is a common nonnegative additive allowance after taking logs. -/
namespace Trial
structure PriceBounds (G L Z R A S W M X J Q n H : ℝ) : Prop where
  slack : 0 ≤ H
  radius : L ≤ R + H
  inner : L ≤ 2*A + H
  margin : 2*L + 8*Z + 2*S ≤ W + H
  side : W + L + R + Z ≤ M + H
  mesh : A + M + S + L + 2*R + Z ≤ X + H
  mean : 3*X + A + 2*S + 2*Z ≤ J + H
  form : 2*L + 18*J + 4*S + 3*X + 2*Z ≤ Q + H
  sparse : n + A + R + L + 2*(2*L+Z) + 2*Z ≤ G + 3*X + H
  kinetic : L + 3*J + 10*Q + 6*X + 8*(2*L+Z) + 8*Z ≤ n + H
variable {G L Z R A S W M X J Q n H : ℝ}

theorem price_obstruction (h : PriceBounds G L Z R A S W M X J Q n H)
    (hs : L + R + Z ≤ 2*S + H) : 6652*L + 7302*Z ≤ G + 100000*H := by
  rcases h with ⟨h0,h1,h2,h3,h4,h5,h6,h7,h8,h9⟩
  linarith

theorem tied_obstruction (h : PriceBounds G L Z R A S W M X J Q n H)
    (hs : L + R + Z ≤ S + H) : 8804*L + 8378*Z ≤ G + 100000*H := by
  rcases h with ⟨h0,h1,h2,h3,h4,h5,h6,h7,h8,h9⟩
  linarith

/-- Both bounding systems are attained with the stated exponents. -/
theorem limit_equalities (L Z : ℝ) :
    PriceBounds (6652*L+7302*Z) L Z L (L/2) (L+Z/2) (4*L+9*Z) (6*L+10*Z)
      ((21*L+23*Z)/2) (34*L+75*Z/2) ((1299*L+1427*Z)/2)
      (6677*L+14665*Z/2) 0 ∧
    PriceBounds (8804*L+8378*Z) L Z L (L/2) (2*L+Z) (6*L+10*Z) (8*L+11*Z)
      ((27*L+26*Z)/2) (45*L+43*Z) (1721*L/2+819*Z)
      (8838*L+8413*Z) 0 := by
  constructor <;> constructor <;> linarith

#print axioms Trial.price_obstruction
#print axioms Trial.tied_obstruction
#print axioms Trial.limit_equalities
end Trial

