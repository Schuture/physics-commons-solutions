import QS.Proofs.MagneticTimeAnalytic
import QS.Proofs.RigidityAssembly
import QS.Proofs.AngularAssembly
import QS.Proofs.FillingBand
import QS.Proofs.InnerFilling
import QS.Proofs.InnerVariation
import QS.Proofs.RegularAngularAction
import QS.Proofs.CoreActionExtension
import QS.Proofs.QuasisymmetricMarking
import QS.Proofs.IsodynamicContinuation
import QS.Proofs.PrimitiveRanks
import QS.Proofs.ZeroHessianCircle
import QS.Proofs.CircleRotation
import QS.Proofs.PropagateRotation

/-!
A reduced check of the cited geometric theorem against the public declarations
in Finn Rudolph's quasisymmetry-lean revision 0cf8fd578b51f12e71214f2035cbcd991de359fc.
The two most expensive axis results are explicit hypotheses in the last theorem.
This file does not formalize the new orbit argument.
-/

namespace Replay
open QS

/-- Results used in the alternative reduction through Zhang's Theorem A. -/
theorem auxiliary :
    FillingBand ∧ InnerVariation ∧ InnerFilling ∧ RegularAngularAction ∧
    CoreActionExtension ∧ IsodynamicContinuation :=
  ⟨FillingBand.proof, InnerVariation.proof, InnerFilling.proof,
    RegularAngularAction.proof, CoreActionExtension.proof, IsodynamicContinuation.proof⟩

/-- Dichotomy for the second route in geometry.md. In the second case
the primitive has nonvanishing differential and is strictly monotone in
the given label on a small inner punctured solid. The use of dense
irrational winding and Zhang's Theorem A is outside the formal check. -/
theorem regularOrCircle {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {I : Set ℝ}
    (fill : IsAngularFilling U Γ B p s I) :
    (∃ (o e : E3) (r : ℝ), IsAxisCircle Γ o e r) ∨
    ∃ (Φ : ℝ → E3 → E3) (K : E3 → E3) (Ψ : E3 → ℝ) (A a : ℝ → ℝ) (F₀ A₀ Ψ₀ σ : ℝ),
      HasCoreData U Γ B p s I Φ K Ψ A a F₀ A₀ Ψ₀ ∧
      HasCoreProducts U Γ B Φ K Ψ ∧
      (σ = 1 ∨ σ = -1) ∧ HasSignedLabel U Γ B p s I K Ψ a Ψ₀ σ := by
  obtain ⟨Φ, K, Ψ, A, a, act, -⟩ :=
    RegularAngularAction.proof _ _ _ _ _ fill.isRegularBand fill.angular
  obtain ⟨ε, F, J, P, f₀, a₀, p₀, -, -, -, -, core, prod⟩ :=
    CoreActionExtension.proof _ _ _ _ _ _ fill Φ K Ψ A a act
  obtain ⟨-, -, d, σ, sig, -, pos⟩ :=
    PrimitiveRanks.proof _ _ _ _ _ _ fill _ _ _ _ _ _ _ _ core
  by_cases hd : d = 0
  · subst d
    obtain ⟨-, o, e, κ, -, -, circle, -⟩ :=
      ZeroHessianCircle.proof _ _ _ _ _ _ fill _ _ _ _ _ _ _ _ _ core sig
    exact Or.inl ⟨o, e, κ⁻¹, circle⟩
  · exact Or.inr ⟨F, J, P, _, _, f₀, a₀, p₀, σ, core, prod, sig.sign, pos hd⟩

/-- On the punctured part one only needs a primitive phase per level.
If the axis is a circle already, those data together with the hypotheses of
an angular filling imply an actual rotation symmetry on the whole filling. -/
theorem fromCircle {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {I : Set ℝ}
    (fill : IsAngularFilling U Γ B p s I) {o e : E3} {r : ℝ}
    (circle : IsAxisCircle Γ o e r) :
    ∃ n : E3, IsAxisCircle Γ o n r ∧ IsRotationSymmetry U Γ B s I o n := by
  obtain ⟨_, _, _, _, _, _, _, _, data⟩ :=
    AngularAssembly.coreData RegularAngularAction.proof CoreActionExtension.proof fill
  obtain ⟨n, _, geom, _, _, rotations, _⟩ :=
    AngularAssembly.rotation CircleRotation.proof PropagateRotation.proof fill data circle
  exact ⟨n, geom, rotations⟩

/-- A partial replay of the original assembly, with the two axis theorems
involving the large algebraic computations left as hypotheses. -/
theorem rigidityReduction (rankOne : RankOneCircle) (definite : DefiniteCircle) : Rigidity :=
  Rigidity_of (angularRigidity_of_parts RegularAngularAction.proof CoreActionExtension.proof
    PrimitiveRanks.proof ZeroHessianCircle.proof rankOne definite CircleRotation.proof
    PropagateRotation.proof) FillingBand.proof InnerVariation.proof InnerFilling.proof
    IsodynamicContinuation.proof QuasisymmetricMarking.proof

#print axioms QS.MagneticTimeAnalytic.proof
#print axioms Replay.auxiliary
#print axioms Replay.regularOrCircle
#check Replay.regularOrCircle
#print axioms Replay.fromCircle
#print axioms Replay.rigidityReduction
#check Replay.rigidityReduction
end Replay
