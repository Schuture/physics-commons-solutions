import Concrete

/-!
Main standalone theorems in angles measured in turns.
For functions of two real variables, assume unit periods, positivity,
smoothness and the individual ordinary bounce integrals (4) for two
independent vectors X,Y with X irrational. Analyticity is required only
for the restriction to lines parallel to X.
-/
open Directions Set Topology Function
open scoped ContDiff
noncomputable section
namespace Angles

/-- The single-surface theorem, including the constant case. -/
theorem one_phase {f : Plane → ℝ} {X Y : Plane}
    (smooth : ContDiff ℝ ∞ f) (p : Periodic f e₁) (r : Periodic f e₂)
    (pos : ∀ x, 0 < f x) (ind : X.1*Y.2 - X.2*Y.1 ≠ 0)
    (irr : ∀ t : ℝ, 0 < t → ∀ a b : ℤ, t • X ≠ ((a:ℝ),(b:ℝ)))
    (along : ∀ x, AnalyticOnNhd ℝ (fun t : ℝ => f (x + t • X)) univ)
    (tests : ∀ x, Bounce.Tests (fun t => f (x + t • X))
      (fun t => fderiv ℝ f (x + t • X) Y)) :
    ∃ (m n : ℤ) (b : ℝ → ℝ), IsCoprime m n ∧ AnalyticOnNhd ℝ b univ ∧
      Periodic b 1 ∧ ∀ x : Plane, f x = b (m*x.1 + n*x.2) := by
  by_cases c : ∀ x, f x = f 0
  · exact ⟨1,0,fun _ => f 0,isCoprime_one_left,analyticOnNhd_const,fun _ => rfl,c⟩
  have h : Conditions f X Y := ⟨smooth,p,r,pos,ind,irr,along,tests⟩
  obtain ⟨S,L,ct,eq⟩ := h.model c
  rw [eq]
  exact S.one_phase ct L

/-- Across labels, continuous dependence suffices for one phase on
every surface. No uniformity in winding, order or analytic radius. -/
theorem family {D : Type*} [TopologicalSpace D] {G : D → Plane → ℝ} {A : Set D}
    (dense : Dense A) (ct : Continuous (uncurry G))
    (smooth : ∀ y, ContDiff ℝ ∞ (G y)) (p : ∀ y, Periodic (G y) e₁)
    (r : ∀ y, Periodic (G y) e₂) (tests : ∀ y ∈ A, ∃ X Y, Conditions (G y) X Y) :
    ∀ y, ∃ (m n : ℤ) (b : ℝ → ℝ), IsCoprime m n ∧ ContDiff ℝ ∞ b ∧
      Periodic b 1 ∧ ∀ x : Plane, G y x = b (m*x.1 + n*x.2) := by
  apply Orbit.family (Z := Torus) dense ct smooth p r
  intro y hy
  obtain ⟨X,Y,h⟩ := tests y hy
  by_cases c : ∀ x, G y x = G y 0
  · exact Or.inl c
  · exact Or.inr (h.model c)

#print Bounce.kernel
#print Bounce.Tests
#print axioms Angles.one_phase
#print axioms Angles.family
#check Angles.one_phase
#check Angles.family

end Angles
end
