import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Lean.Elab.Tactic.Omega

/-!
The five-marker reduction in W2. We model an arbitrary finite list of
surviving Gaussian pairings, with repetition permitted by indexing.
The slot balances are hypotheses. They express the four source counts
and the equality of the two internal factorial counts. The conclusions
apply to arbitrary real, complex or formal additive weights.
-/

namespace W2

structure Exponents where
  i₁ : ℕ
  j₁ : ℕ
  i₂ : ℕ
  j₂ : ℕ
  p₁ : ℕ
  p₂ : ℕ
  t₁ : ℕ
  t₂ : ℕ

def balanced (e : Exponents) : Prop :=
  ∃ a b : ℕ, e.i₁ = e.p₁ + a ∧ e.i₂ = e.p₂ + a ∧
             e.j₁ = e.p₁ + b ∧ e.j₂ = e.p₂ + b ∧
             e.i₂ + 2*e.t₁ = e.j₂ + 2*e.t₂

/-- R and S here count pairs, so the unpaired count relation is
i + 2 S = j + 2 R. -/
def fullTarget (e : Exponents) (i j l R S : ℕ) : Prop :=
  e.i₁ = i ∧ e.i₂ = i ∧ e.j₁ = j ∧ e.j₂ = j ∧
  e.p₁ = l ∧ e.p₂ = l ∧ e.t₁ = S ∧ e.t₂ = R

def mergedTarget (e : Exponents) (i j l R S : ℕ) : Prop :=
  e.i₁ + e.i₂ = 2*i ∧ e.j₁ + e.j₂ = 2*j ∧
  e.p₁ = l ∧ e.p₂ = l ∧ e.t₁ + e.t₂ = S + R

theorem target_iff (e : Exponents) (i j l R S : ℕ)
    (count : i + 2*S = j + 2*R) (bal : balanced e) :
    fullTarget e i j l R S ↔ mergedTarget e i j l R S := by
  rcases bal with ⟨a,b,h1,h2,h3,h4,h5⟩
  unfold fullTarget mergedTarget
  omega

open Finset

theorem same_coefficient {ι A : Type*} [AddCommMonoid A]
    (terms : Finset ι) (index : ι → Exponents) (weight : ι → A)
    (i j l R S : ℕ) (count : i + 2*S = j + 2*R)
    (bal : ∀ x ∈ terms, balanced (index x)) :
    letI := Classical.propDecidable
    (∑ x ∈ terms, if fullTarget (index x) i j l R S then weight x else 0) =
    (∑ x ∈ terms, if mergedTarget (index x) i j l R S then weight x else 0) := by
  classical
  apply sum_congr rfl
  intro x hx
  simp only [target_iff (index x) i j l R S count (bal x hx)]

#print axioms same_coefficient

end W2
