import SurfacePeriod
import Angular

/-!
The single-surface and family conclusions in angles measured in turns.
A lift pi : Plane → Z sends straight lines to the given flow. The input
on a dense set is a constant strength or an irrational flow carrying
ordinary bounce data. No test is imposed on the remaining labels.
-/
open Set Topology Function Directions
open scoped ContDiff
noncomputable section

namespace Orbit
variable {Z : Type*} [TopologicalSpace Z] [CompactSpace Z]

structure Lift (S : Surface Z) where
  pi : Plane → Z
  ct : Continuous pi
  p : Periodic pi e₁
  q : Periodic pi e₂
  X : Plane
  irr : IrrationalWinding X
  line : ∀ z t, pi (z + t • X) = S.T t (pi z)

namespace Surface
variable (S : Surface Z) (ct : S.TaylorContinuous) (L : Lift S)
include ct

theorem unit : UnitPeriod (S.f ∘ L.pi) := by
  obtain ⟨t, ht, per⟩ := S.period ct
  apply Directions.of_period (S.cont.comp L.ct) L.irr (L.p.comp S.f) (L.q.comp S.f) ht
  intro x
  simp only [comp_apply, L.line, per]

/-- Every nonconstant tested irrational surface has a real-analytic
profile of a single primitive phase. -/
theorem one_phase :
    ∃ (m n : ℤ) (b : ℝ → ℝ), IsCoprime m n ∧ AnalyticOnNhd ℝ b univ ∧
      Periodic b 1 ∧ ∀ x, S.f (L.pi x) = b (phase m n x) := by
  obtain ⟨m,n,v,pr,per,eq⟩ := restriction (S.cont.comp L.ct)
    (L.p.comp S.f) (L.q.comp S.f) (S.unit ct L)
  let b (s : ℝ) := S.f (L.pi (s • v))
  refine ⟨m,n,b,pr,?_,per,eq⟩
  let c := phase m n L.X
  have res (t : ℝ) : S.f (S.T t (L.pi 0)) = b (t*c) := by
    rw [← L.line, zero_add]
    have ht : phase m n (t • L.X) = t*c := by
      simp only [c,phase,Prod.smul_fst,Prod.smul_snd,smul_eq_mul]
      ring
    rw [← ht]
    exact eq _
  have nc : c ≠ 0 := by
    intro zero
    obtain ⟨s,t,ne⟩ := (S.along (L.pi 0)).varies
    apply ne
    simp only [res,zero,mul_zero]
  have same : b = (fun t => S.f (S.T t (L.pi 0))) ∘ (fun t : ℝ => t*c⁻¹) := by
    funext s
    simp only [comp_apply,res,mul_assoc,inv_mul_cancel₀ nc,mul_one]
  rw [same]
  intro t _
  have mul : AnalyticAt ℝ (fun s : ℝ => s*c⁻¹) t := analyticAt_id.mul analyticAt_const
  exact ((S.along _).analytic _ (mem_univ _)).comp mul

end Surface

/-- At each tested label we can choose a fresh flow model with the same
compact carrier Z. The choice may vary without any continuity. -/
def Tested (Z : Type*) [TopologicalSpace Z] [CompactSpace Z] (g : Plane → ℝ) : Prop :=
  (∀ z, g z = g 0) ∨ ∃ (S : Surface Z) (L : Lift S), S.TaylorContinuous ∧ g = S.f ∘ L.pi

theorem unit_of_tested {g : Plane → ℝ} (h : Tested Z g) : UnitPeriod g := by
  rcases h with k | ⟨S,L,ct,rfl⟩
  · refine ⟨e₁, ?_, fun _ z => (k _).trans (k z).symm⟩
    simp [e₁, Prod.norm_def]
  · exact S.unit ct L

variable {Y : Type*} [TopologicalSpace Y]

/-- All labels, including rational limits. -/
theorem family {G : Y → Plane → ℝ} {A : Set Y} (dense : Dense A)
    (ct : Continuous (uncurry G)) (smooth : ∀ y, ContDiff ℝ ∞ (G y))
    (p : ∀ y, Periodic (G y) e₁) (q : ∀ y, Periodic (G y) e₂)
    (tests : ∀ y ∈ A, Tested Z (G y)) :
    ∀ y, ∃ (m n : ℤ) (b : ℝ → ℝ), IsCoprime m n ∧ ContDiff ℝ ∞ b ∧
      Periodic b 1 ∧ ∀ x, G y x = b (phase m n x) := by
  have sub : A ⊆ {y | UnitPeriod (G y)} := fun y hy => unit_of_tested (tests y hy)
  exact fun y => Directions.smooth (smooth y) (p y) (q y)
    (closure_minimal sub (limit_set ct) (dense y))

#print axioms Orbit.Surface.one_phase
#print axioms Orbit.family
#check Orbit.Surface.one_phase
#check Orbit.family

end Orbit
end
