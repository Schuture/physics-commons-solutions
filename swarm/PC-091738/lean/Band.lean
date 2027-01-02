/- The graph equations and norm estimates of Lemma 6 after division by g.
   This argument handles a noncommutative normed ring, in particular the
   corners of a finite operator algebra in a common matrix representation.
   It assumes a graph with the indicated norm bounds has been constructed. -/
import Mathlib.Analysis.Normed.Ring.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace Band

variable {R : Type*} [NormedRing R]

theorem prodBound (u v : R) {a b : ℝ} (h : ‖u‖ ≤ a) (k : ‖v‖ ≤ b) :
    ‖u*v‖ ≤ a*b :=
  le_trans (norm_mul_le u v) (mul_le_mul h k (norm_nonneg _) (le_trans (norm_nonneg _) h))

/-- Y is the graph, Z the reduced inverse, B and D are the off-diagonal
    blocks, M and M' are the metric correction and its inverse. -/
theorem secondOrder
    (A B C D Y Z M M' F : R) (t b : ℝ)
    (small : t ≤ 1/10) (bt : b ≤ t)
    (a : ‖A‖ ≤ t) (bb : ‖B‖ ≤ b) (c : ‖C‖ ≤ t) (d : ‖D‖ ≤ b)
    (y : ‖Y‖ ≤ 2*b) (z : ‖Z‖ ≤ 1)
    (m : ‖M-1‖ ≤ 2*b^2) (m' : ‖M'-1‖ ≤ 2*b^2) (m₀ : ‖M'‖ ≤ 1)
    (graph : Y + Z*B = Z*(-C*Y + Y*(A+D*Y)))
    (metric : F = M*(A+D*Y)*M') :
    ‖F-A‖ ≤ 4*b^2 ∧ ‖F-A+D*Z*B‖ ≤ 12*t*b^2 := by
  have b₀ := le_trans (norm_nonneg _) bb
  have t₀ := le_trans b₀ bt
  have hb : b^2 ≤ t/10 := by
    nlinarith [mul_le_mul bt (le_trans bt small) b₀ t₀]
  have h₁ := prodBound _ _ d y
  have mass : ‖A+D*Y‖ ≤ (6/5)*t := by
    apply le_trans (norm_add_le _ _)
    linarith
  have gy : ‖Y+Z*B‖ ≤ 5*t*b := by
    rw [graph]
    have left : ‖-C*Y‖ ≤ t*(2*b) :=
      prodBound _ _ (by rw [norm_neg]; exact c) y
    have right := prodBound _ _ y mass
    have pair := le_trans (norm_add_le _ _) (add_le_add left right)
    apply le_trans (prodBound _ _ z pair)
    nlinarith [mul_nonneg t₀ b₀]
  have metricError : ‖F-(A+D*Y)‖ ≤ 5*t*b^2 := by
    have hM : F-(A+D*Y) =
        (M-1)*(A+D*Y)*M' + (A+D*Y)*(M'-1) := by
      rw [metric, sub_mul, one_mul, sub_mul, mul_sub, mul_one]
      abel
    rw [hM]
    have a₁ := prodBound _ _ (prodBound _ _ m mass) m₀
    have a₂ := prodBound _ _ mass m'
    apply le_trans (norm_add_le _ _)
    linarith [mul_nonneg t₀ (sq_nonneg b)]
  constructor
  · rw [show F-A = F-(A+D*Y) + D*Y by abel]
    apply le_trans (norm_add_le _ _)
    linarith [mul_le_mul_of_nonneg_right small (sq_nonneg b), sq_nonneg b]
  · have ident : F-A+D*Z*B = F-(A+D*Y)+D*(Y+Z*B) := by
      rw [mul_add, ← mul_assoc D]
      abel
    rw [ident]
    apply le_trans (norm_add_le _ _)
    linarith [prodBound _ _ d gy, mul_nonneg t₀ (sq_nonneg b)]

#print axioms secondOrder
end Band
