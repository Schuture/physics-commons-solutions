import ImgDefs.PhysicalPorts
import ImgDefs.Optical

noncomputable section
namespace Img

def finiteAffinity {X : Type} [Fintype X] (p q : X → ℝ) :=
  ∑ x, Real.sqrt (p x) * Real.sqrt (q x)

/-- d h denotes the squared norm of row h of the difference of Cholesky
factors. overlap is the absolute overlap of the normalized purifications. -/
structure CholeskyControl (m : ℕ) (δ C : ℝ) where
  d : ℕ → ℝ
  early : ∀ h < halfUp m, scale δ h ^ 2 * d h ≤
    C * qScale δ m ^ 2 * (((halfUp m - h : ℕ):ℝ)+1) * (1/4:ℝ)^(halfUp m-h)
  late : ∀ h ≥ halfUp m, d h ≤ C
  total : ℝ
  series : HasSum (fun h => scale δ h ^ 2 * d h) total
  overlap : ℝ
  range : 0 ≤ overlap ∧ overlap ≤ 1
  energy : 1-overlap^2 ≤ C * total
  measurement : ∀ (a : Bool → Source), (∀ b, (a b).val = arcMeasure m b) →
    ∀ n E, E ∈ slitJoint δ n → overlap^n ≤ finiteAffinity (E.p (a true)) (E.p (a false))

def NetworkInputs :=
  ∃ C : ℝ, 3 ≤ C ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
    Nonempty (SlitNetwork m δ C) ∧ Nonempty (CholeskyControl m δ C)

def NetworkLaw (τ : ℝ) :=
  ∃ C K : ℝ, 3 ≤ C ∧ 0 < K ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
    ∃ H : SlitNetwork m δ C, Fintype.card (Port m) = m+1 ∧ BornSingle δ H.channel ∧
      (∃ n, succeeds (slitBeta m) (repeated H.channel) τ n) ∧
      jointCount m δ τ ≤ photons (slitBeta m) (repeated H.channel) τ ∧
      (photons (slitBeta m) (repeated H.channel) τ:ℝ) ≤ K * slitQ τ m δ

end Img
