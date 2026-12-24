import Mathlib

/-!
# Second Rényi entropy of a Haar random brickwork circuit

An open chain of `n + n` sites, each with local dimension `q`, starts in the product state
`|0…0⟩`.  Then `t` layers of independent Haar random gates from `U(q²)` act in a brickwork
pattern whose last layer contains the bond across the middle cut.  The observable is
`S₂ = -log Tr ρ²` of the right half, in natural units.  All targets use `n = t`.  This is the
smallest chain on which no gate that can influence the middle cut is cut off.
-/

open MeasureTheory Filter Topology
open scoped BigOperators ENNReal

noncomputable section

namespace CircuitKPZ

/-! ## Gates and their Haar measure -/

/-- Two-site gates: unitary matrices on `ℂ^q ⊗ ℂ^q`.  The basis is indexed by pairs
`(left site, right site)`. -/
abbrev Gate (q : ℕ) := Matrix.unitaryGroup (Fin q × Fin q) ℂ

/-- The Borel sets of the unitary group. -/
instance (q : ℕ) : MeasurableSpace (Gate q) := borel _

instance (q : ℕ) : BorelSpace (Gate q) := ⟨rfl⟩

/-- The unitary group is compact. -/
instance (q : ℕ) : CompactSpace (Gate q) := by
  refine isCompact_iff_compactSpace.mp ?_
  have hK : IsCompact (Set.univ.pi fun _ : Fin q × Fin q =>
      Set.univ.pi fun _ : Fin q × Fin q => Metric.closedBall (0 : ℂ) 1) :=
    isCompact_univ_pi fun _ => isCompact_univ_pi fun _ => isCompact_closedBall _ _
  refine hK.of_isClosed_subset ?_ ?_
  · have h : IsClosed {M : Matrix (Fin q × Fin q) (Fin q × Fin q) ℂ | star M * M = 1 ∧ M * star M = 1} :=
      (isClosed_eq (by fun_prop) continuous_const).inter (isClosed_eq (by fun_prop) continuous_const)
    exact h
  · intro M hM i _ j _
    simpa using entry_norm_bound_of_unitary hM i j

instance (q : ℕ) : SecondCountableTopology (Matrix (Fin q × Fin q) (Fin q × Fin q) ℂ) :=
  inferInstanceAs (SecondCountableTopology (Fin q × Fin q → Fin q × Fin q → ℂ))

instance (q : ℕ) : SecondCountableTopology (Gate q) :=
  TopologicalSpace.Subtype.secondCountableTopology _

/-- Haar measure on the gate group, normalized to total mass one. -/
def gateHaar (q : ℕ) : Measure (Gate q) := Measure.haarMeasure ⊤

instance (q : ℕ) : IsProbabilityMeasure (gateHaar q) :=
  ⟨by simpa [gateHaar] using Measure.haarMeasure_self (K₀ := (⊤ : TopologicalSpace.PositiveCompacts (Gate q)))⟩

/-- One gate for every layer `s < t` and every site `i < n + n`.  The gate `U s i` belongs to the
bond `(i, i + 1)`.  Gates on bonds that are not active in layer `s` are never used. -/
abbrev Circuit (q n t : ℕ) := Fin t → Fin (n + n) → Gate q

/-- All gates are independent and Haar distributed. -/
def circuitMeasure (q n t : ℕ) : Measure (Circuit q n t) :=
  Measure.pi fun _ => Measure.pi fun _ => gateHaar q

instance (q n t : ℕ) : IsProbabilityMeasure (circuitMeasure q n t) := by
  unfold circuitMeasure; infer_instance

/-! ## Time evolution -/

/-- Amplitudes of a pure state of `N` sites in the product basis. -/
abbrev State (q N : ℕ) := (Fin N → Fin q) → ℂ

/-- The product state `|0…0⟩`. -/
def zeroState (q N : ℕ) : State q N := fun σ => if ∀ i, (σ i : ℕ) = 0 then 1 else 0

/-- The configuration `σ` with the entries at `i` and `j` replaced by `a.1` and `a.2`. -/
def setPair {q N : ℕ} (σ : Fin N → Fin q) (i j : Fin N) (a : Fin q × Fin q) : Fin N → Fin q :=
  Function.update (Function.update σ i a.1) j a.2

/-- The gate `u` acts on the sites `i` and `j`:
`(u ψ)(σ) = ∑ₐ u_{(σ i, σ j), a} ψ(σ with (σ i, σ j) replaced by a)`. -/
def applyGate {q N : ℕ} (u : Gate q) (i j : Fin N) (ψ : State q N) : State q N :=
  fun σ => ∑ a : Fin q × Fin q, (u : Matrix (Fin q × Fin q) (Fin q × Fin q) ℂ) (σ i, σ j) a *
    ψ (setPair σ i j a)

/-- The bond `(i, i + 1)` is active in layer `s` of `t`.  Active bonds alternate between layers.
In the last layer `s = t - 1` they include the middle bond `i = n - 1`. -/
def IsActive (n t s i : ℕ) : Prop := i + 1 < n + n ∧ (i + s) % 2 = (n + t) % 2

instance (n t s i : ℕ) : Decidable (IsActive n t s i) := by unfold IsActive; infer_instance

/-- One layer: the gates on all active bonds.  They act on disjoint pairs of sites. -/
def applyLayer {q n : ℕ} (t s : ℕ) (u : Fin (n + n) → Gate q) (ψ : State q (n + n)) :
    State q (n + n) :=
  (List.finRange (n + n)).foldl
    (fun (φ : State q (n + n)) (i : Fin (n + n)) => if h : IsActive n t s i then applyGate (u i) i ⟨i + 1, h.1⟩ φ else φ) ψ

/-- The state after the layers `0, 1, …, t - 1`, in this order, starting from `|0…0⟩`. -/
def finalState {q n t : ℕ} (U : Circuit q n t) : State q (n + n) :=
  (List.finRange t).foldl (fun (φ : State q (n + n)) (s : Fin t) => applyLayer t s (U s) φ) (zeroState q (n + n))

/-! ## The observable -/

/-- Reduced density matrix of the right half: the left half `b` is traced out. -/
def reducedDensity {q n : ℕ} (ψ : State q (n + n)) :
    Matrix (Fin n → Fin q) (Fin n → Fin q) ℂ :=
  Matrix.of fun a a' => ∑ b : Fin n → Fin q, ψ (Fin.append b a) * star (ψ (Fin.append b a'))

/-- The purity `Tr ρ²` of the right half. -/
def purity {q n t : ℕ} (U : Circuit q n t) : ℝ :=
  (reducedDensity (finalState U) * reducedDensity (finalState U)).trace.re

/-- The second Rényi entropy `S₂ = -log Tr ρ²`, natural logarithm. -/
def renyi2 {q n t : ℕ} (U : Circuit q n t) : ℝ := -Real.log (purity U)

/-- Mean entropy after `t` layers. -/
def meanEntropy (q t : ℕ) : ℝ := ∫ U : Circuit q t t, renyi2 U ∂circuitMeasure q t t

/-- Variance of the entropy after `t` layers, over the random gates. -/
def varEntropy (q t : ℕ) : ℝ :=
  ProbabilityTheory.variance (fun U : Circuit q t t => renyi2 U) (circuitMeasure q t t)

/-! ## The GOE Tracy–Widom distribution -/

/-- The Airy function, as an absolutely convergent integral over the line `Im z = 1`:
`Ai(x) = (2π)⁻¹ ∫ exp(i (z³/3 + x z)) dz`. -/
def airy (x : ℝ) : ℝ :=
  (2 * Real.pi)⁻¹ * (∫ s : ℝ, Complex.exp (Complex.I *
    (((s : ℂ) + Complex.I) ^ 3 / 3 + (x : ℂ) * ((s : ℂ) + Complex.I)))).re

/-- The GOE Tracy–Widom distribution function `F₁(s) = det(1 - B_s)` on `L²(0,∞)` with
`B_s(x,y) = Ai(x + y + s)` (Ferrari and Spohn 2005), written as its Fredholm series.
Its mean is `-1.20653…` and its standard deviation is `1.26798…`. -/
def goeTracyWidom (s : ℝ) : ℝ :=
  ∑' k : ℕ, (-1 : ℝ) ^ k / (k.factorial : ℝ) *
    ∫ x : Fin k → ℝ in {x | ∀ i, 0 < x i}, (Matrix.of fun i j => airy (x i + x j + s)).det

/-! ## Statements at fixed local dimension -/

/-- The mean purity after `t` layers is `(2q/(q²+1))^t`. -/
def AnnealedPurity (q : ℕ) : Prop :=
  ∀ t : ℕ, ∫ U : Circuit q t t, purity U ∂circuitMeasure q t t =
    (2 * (q : ℝ) / ((q : ℝ) ^ 2 + 1)) ^ t

/-- The variance of `S₂` is `o(t²)`.  Hence `S₂/t` concentrates at its mean. -/
def SelfAveraging (q : ℕ) : Prop :=
  Tendsto (fun t : ℕ => varEntropy q t / (t : ℝ) ^ 2) atTop (𝓝 0)

/-- The variance of `S₂` grows at most linearly. -/
def LinearVariance (q : ℕ) : Prop :=
  ∃ C : ℝ, ∀ t : ℕ, 1 ≤ t → varEntropy q t ≤ C * t

/-- The mean of `S₂` grows strictly faster than `-log` of the mean purity, by a positive amount
per layer: `liminf E[S₂]/t > log((q²+1)/(2q))`. -/
def QuenchedGap (q : ℕ) : Prop :=
  ∃ δ : ℝ, 0 < δ ∧ ∃ T : ℕ, ∀ t : ℕ, T ≤ t →
    (Real.log (((q : ℝ) ^ 2 + 1) / (2 * q)) + δ) * t ≤ meanEntropy q t

/-- The growth rate `lim E[S₂]/t` exists. -/
def QuenchedRate (q : ℕ) : Prop :=
  ∃ v : ℝ, Tendsto (fun t : ℕ => meanEntropy q t / t) atTop (𝓝 v)

/-- The variance of `S₂` is not bounded in time. -/
def UnboundedVariance (q : ℕ) : Prop :=
  ∀ M : ℝ, ∃ t : ℕ, M < varEntropy q t

/-- The variance of `S₂` is of the exact order `t^(2/3)`. -/
def VarianceOrder (q : ℕ) : Prop :=
  ∃ c₁ c₂ : ℝ, 0 < c₁ ∧ ∀ᶠ t : ℕ in atTop,
    c₁ * (t : ℝ) ^ (2 / 3 : ℝ) ≤ varEntropy q t ∧ varEntropy q t ≤ c₂ * (t : ℝ) ^ (2 / 3 : ℝ)

/-- The limit law.  For constants `v` and `β < 0`, the variable `(S₂ - v t)/(β t^(1/3))`
converges in distribution to the GOE Tracy–Widom law.  Here `v` is the growth rate in nats per
layer.  Since `β < 0`, the heavier tail of `S₂` points to low entropy. -/
def TracyWidomLaw (q : ℕ) : Prop :=
  ∃ v β : ℝ, β < 0 ∧ ∀ s : ℝ,
    Tendsto (fun t : ℕ => (circuitMeasure q t t).real
      {U | (renyi2 U - v * t) / (β * (t : ℝ) ^ (1 / 3 : ℝ)) ≤ s}) atTop (𝓝 (goeTracyWidom s))

/-! ## Range of the local dimension -/

/-- The statement holds for at least one `q ≥ 2`. -/
def SomeQ (P : ℕ → Prop) : Prop := ∃ q : ℕ, 2 ≤ q ∧ P q

/-- The statement holds for all sufficiently large `q`. -/
def LargeQ (P : ℕ → Prop) : Prop := ∃ q₀ : ℕ, ∀ q : ℕ, q₀ ≤ q → P q

/-- The statement holds for every `q ≥ 2`. -/
def AllQ (P : ℕ → Prop) : Prop := ∀ q : ℕ, 2 ≤ q → P q

/-- Convention check.  For three layers on six sites the active bonds are `0, 2, 4`, then `1, 3`,
then `0, 2, 4`, and the middle bond is `2`. -/
def BrickworkConvention : Prop :=
  ∀ s < 3, ∀ i < 6, (IsActive 3 3 s i ↔ (s, i) ∈
    [(0, 0), (0, 2), (0, 4), (1, 1), (1, 3), (2, 0), (2, 2), (2, 4)])

end CircuitKPZ
