import Exact
import QS.Proofs.Rigidity

open QS Set
namespace Verification
variable {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}

/-- The geometric proof is the pinned theorem, with no geometry premise. -/
theorem complete (h : IsNestedEquilibrium U Γ B p s)
    (law : Drift.PressureOn (U \ Γ) p s) (av : Drift.DenseMeans (U \ Γ) B s) :
    Conclusion U Γ B p s :=
  apply_rigidity QS.Rigidity.proof h law av

/-- Identical hypothesis in torus coordinates, with the winding in turns. -/
theorem angular (h : IsNestedEquilibrium U Γ B p s)
    (law : Drift.PressureOn (U \ Γ) p s) (av : DenseAngularTests (U \ Γ) B s) :
    Conclusion U Γ B p s :=
  complete h law ((dense_iff h law).mpr av)

/-- In particular, it suffices to assume every ordinary bounce has zero mean. -/
theorem all_bounces (h : IsNestedEquilibrium U Γ B p s)
    (law : Drift.PressureOn (U \ Γ) p s)
    (many : s '' (U \ Γ) ⊆ closure {t ∈ s '' (U \ Γ) | Drift.NoReturn (leaf (U \ Γ) s t) B})
    (all : ∀ t ∈ s '' (U \ Γ), Drift.ZeroMeans (leaf (U \ Γ) s t) B s) :
    Conclusion U Γ B p s :=
  complete h law (dense_of_all many all)

/-- Time averages over closed zeroth-order motions, with physical constants. -/
theorem physical (h : IsNestedEquilibrium U Γ B p s)
    (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (av : TimeHypotheses (U \ Γ) B s m μ e) : Conclusion U Γ B p s :=
  complete h law (dense_time h law mass moment charge av)

/-- Exact omnigenity on all complete time trajectories, with dense irrational winding. -/
theorem axisymmetry (h : IsNestedEquilibrium U Γ B p s)
    (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  complete h law (test_reduction h law mass moment charge many omni)

#print Verification.axisymmetry
#print axioms Verification.axisymmetry
#print Verification.physical
#print axioms Verification.physical
#print QS.Rigidity.proof
#print Verification.complete
#print Verification.all_bounces
#print Verification.angular
#print axioms QS.Rigidity.proof
#print axioms Verification.complete
#print axioms Verification.all_bounces
#print axioms Verification.angular
end Verification
