import Mathlib.Analysis.Calculus.ContDiff.Defs
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Measure.Dirac.Basic
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Topology.Algebra.InfiniteSum.Basic
import Mathlib.Tactic.NormNum

/-!
Mass spectrum of the planar Ising model at the critical temperature in a magnetic field.

The first coordinate of a site is the (Euclidean) time direction, the second is space.
Everything is defined from finite sums over spin configurations in square boxes.
The continuum enters only through one limit of numbers, `IsMassMeasure`.
-/

namespace IsingE8

open MeasureTheory Set Filter Topology

/-- Sites of the square lattice `ℤ²`; the first coordinate is time, the second is space. -/
abbrev Site := ℤ × ℤ

/-- The square box `[-L, L]²`. -/
def box (L : ℕ) : Finset Site := Finset.Icc (-(L : ℤ)) L ×ˢ Finset.Icc (-(L : ℤ)) L

/-- Spin configurations in the box; `true` is spin `+1`. -/
abbrev Config (L : ℕ) := {x : Site // x ∈ box L} → Bool

/-- The spin at `x`: `±1` inside the box and `0` outside, which gives free boundary conditions. -/
def spin {L : ℕ} (σ : Config L) (x : Site) : ℤ :=
  if h : x ∈ box L then (if σ ⟨x, h⟩ then 1 else -1) else 0

/-- `∑ σ_x σ_y` over nearest-neighbour pairs in the box, each pair counted once. -/
def bondSum {L : ℕ} (σ : Config L) : ℤ :=
  ∑ x ∈ box L, spin σ x * (spin σ (x.1 + 1, x.2) + spin σ (x.1, x.2 + 1))

/-- `∑ σ_x` over the box. -/
def spinSum {L : ℕ} (σ : Config L) : ℤ := ∑ x ∈ box L, spin σ x

noncomputable section

/-- The critical inverse temperature `β_c = log (1 + √2) / 2`. -/
def criticalBeta : ℝ := Real.log (1 + √2) / 2

/-- Boltzmann weight at `β_c` in the uniform field `H`. The field is not multiplied by `β_c`. -/
def weight {L : ℕ} (H : ℝ) (σ : Config L) : ℝ :=
  Real.exp (criticalBeta * (bondSum σ : ℝ) + H * (spinSum σ : ℝ))

/-- Expectation in the box `[-L, L]²` with free boundary conditions. -/
def boxMean (L : ℕ) (H : ℝ) (f : Config L → ℝ) : ℝ :=
  (∑ σ, f σ * weight H σ) / ∑ σ : Config L, weight H σ

/-- `⟨σ_0⟩` in infinite volume. For `H ≥ 0` the box values increase with `L` (Griffiths), so the
supremum is the limit. For `H > 0` the infinite-volume measure is unique. -/
def magnetization (H : ℝ) : ℝ := ⨆ L : ℕ, boxMean L H fun σ => (spin σ (0, 0) : ℝ)

/-- `⟨σ_0 σ_x⟩` in infinite volume. For `H ≥ 0` the supremum is again the limit. -/
def twoPoint (H : ℝ) (x : Site) : ℝ :=
  ⨆ L : ℕ, boxMean L H fun σ => (spin σ (0, 0) : ℝ) * (spin σ x : ℝ)

/-- The truncated correlation `⟨σ_0 ; σ_x⟩ = ⟨σ_0 σ_x⟩ - ⟨σ_0⟩²` in infinite volume. -/
def truncated (H : ℝ) (x : Site) : ℝ := twoPoint H x - magnetization H ^ 2

/-- `S_H(n) = ∑_j ⟨σ_(0,0) ; σ_(n,j)⟩`, the truncated correlation of a spin with a whole row at
time distance `n`. For `H > 0` the sum converges, because truncated correlations decay
exponentially. Summing over the row selects zero spatial momentum. -/
def rowSum (H : ℝ) (n : ℕ) : ℝ := ∑' j : ℤ, truncated H ((n : ℤ), j)

/-! ### The lattice spectrum at a fixed field -/

/-- `ν` is the spectral measure of `S_H` for the row-to-row transfer matrix, normalised by its
largest eigenvalue: `S_H(n) = ∫ l^n dν(l)` with `ν` finite on `[0, 1]`. It is unique
(Hausdorff moment problem). A lattice mass `M` corresponds to `l = e^{-M}`. -/
structure IsLatticeSpectrum (H : ℝ) (ν : Measure ℝ) : Prop where
  finite : IsFiniteMeasure ν
  support : ν (Icc 0 1)ᶜ = 0
  moment : ∀ n : ℕ, rowSum H n = ∫ l, l ^ n ∂ν

/-- `l` is the supremum of the support of `ν`. -/
def IsTop (ν : Measure ℝ) (l : ℝ) : Prop :=
  ν (Ioi l) = 0 ∧ ∀ ε : ℝ, 0 < ε → 0 < ν (Ioi (l - ε))

/-- Lattice form of a second particle at the field `H`: with `l = e^{-M₁}` the top of the spectrum,
there is spectral weight strictly between `M₁` and `2 M₁`, that is for `l²` to `l`. -/
def LatticeSecondParticle (H : ℝ) : Prop :=
  ∀ ν : Measure ℝ, IsLatticeSpectrum H ν →
    ∃ l : ℝ, 0 < l ∧ l < 1 ∧ IsTop ν l ∧ 0 < ν (Ioo (l ^ 2) l)

/-! ### The scaling limit -/

/-- `ρ` is the mass spectral measure `ρ_h` of the near-critical scaling limit in the field `h`.

With mesh `a` and lattice field `a^{15/8} h`, the magnetization field `a^{15/8} ∑ σ_x δ_x` has the
covariance integrated over space `K_a(s) = a^{3/4} S(⌊s/a⌋)`, and `ρ` is the finite measure on
`[0, ∞)` with `lim_{a → 0} K_a(s) = K_h(s) = ∫ e^{-m s} dρ(m)` for every `s > 0`. The limit `a → 0`
is taken at fixed `s`, before any large-distance limit. -/
structure IsMassMeasure (h : ℝ) (ρ : Measure ℝ) : Prop where
  finite : IsFiniteMeasure ρ
  support : ρ (Iio 0) = 0
  laplace : ∀ s : ℝ, 0 < s →
    Tendsto (fun a : ℝ => a ^ (3 / 4 : ℝ) * rowSum (a ^ (15 / 8 : ℝ) * h) ⌊s / a⌋₊)
      (𝓝[>] 0) (𝓝 (∫ m, Real.exp (-(m * s)) ∂ρ))

/-- `m₁` is the infimum of the support of `ρ`. -/
def IsBottom (ρ : Measure ℝ) (m₁ : ℝ) : Prop :=
  ρ (Iio m₁) = 0 ∧ ∀ ε : ℝ, 0 < ε → 0 < ρ (Iio (m₁ + ε))

/-- No spectral weight strictly between `m₁` and `r m₁`. -/
def GapAbove (r : ℝ) (ρ : Measure ℝ) : Prop :=
  ∃ m₁ : ℝ, 0 < m₁ ∧ IsBottom ρ m₁ ∧ ρ (Ioo m₁ (r * m₁)) = 0

/-- Some spectral weight strictly between `m₁` and `c m₁`. -/
def WeightBelow (c : ℝ) (ρ : Measure ℝ) : Prop :=
  ∃ m₁ : ℝ, 0 < m₁ ∧ IsBottom ρ m₁ ∧ 0 < ρ (Ioo m₁ (c * m₁))

/-- The second lowest point of the spectrum exists and lies in `[p m₁, q m₁]`. -/
def SecondMassIn (p q : ℝ) (ρ : Measure ℝ) : Prop :=
  ∃ m₁ : ℝ, 0 < m₁ ∧ IsBottom ρ m₁ ∧ ρ (Ioo m₁ (p * m₁)) = 0 ∧ 0 < ρ (Icc (p * m₁) (q * m₁))

/-- The second lowest point of the spectrum is `m₂ = r m₁`. -/
def SecondMassEq (r : ℝ) (ρ : Measure ℝ) : Prop :=
  ∃ m₁ : ℝ, 0 < m₁ ∧ IsBottom ρ m₁ ∧ ρ (Ioo m₁ (r * m₁)) = 0 ∧
    ∀ ε : ℝ, 0 < ε → 0 < ρ (Ico (r * m₁) (r * m₁ + ε))

/-- Below `2 m₁` the measure consists of exactly three atoms, at `m₁`, `2 cos(π/5) m₁` and
`2 cos(π/30) m₁`, each with positive weight. -/
def E8Below (ρ : Measure ℝ) : Prop :=
  ∃ m₁ B₁ B₂ B₃ : ℝ, 0 < m₁ ∧ 0 < B₁ ∧ 0 < B₂ ∧ 0 < B₃ ∧
    ρ.restrict (Iio (2 * m₁)) =
      ENNReal.ofReal B₁ • Measure.dirac m₁ +
      ENNReal.ofReal B₂ • Measure.dirac (2 * Real.cos (Real.pi / 5) * m₁) +
      ENNReal.ofReal B₃ • Measure.dirac (2 * Real.cos (Real.pi / 30) * m₁)

/-- The property `P` holds for the mass spectral measure at every field `h > 0`. -/
def ForMassMeasures (P : Measure ℝ → Prop) : Prop :=
  ∀ h : ℝ, 0 < h → ∀ ρ : Measure ℝ, IsMassMeasure h ρ → P ρ

/-- An explicit gap above the lowest mass: nothing between `m₁` and `r m₁`. -/
def ExplicitGap (r : ℝ) : Prop := ForMassMeasures (GapAbove r)

/-- The lowest mass is isolated: some gap above `m₁` exists, with the same ratio for all `h`. -/
def IsolatedMass : Prop := ∃ r : ℝ, 1 < r ∧ ExplicitGap r

/-- Spectral weight between `m₁` and `c m₁`. For `c = 2` this is the existence of spectrum
strictly between the lowest mass and the two-particle threshold. -/
def ExcitedWeight (c : ℝ) : Prop := ForMassMeasures (WeightBelow c)

/-- The enclosure `p ≤ m₂ / m₁ ≤ q`. -/
def SecondMassEnclosure (p q : ℝ) : Prop := ForMassMeasures (SecondMassIn p q)

/-- The golden ratio: `m₂ / m₁ = (1 + √5) / 2`. -/
def GoldenRatio : Prop := ForMassMeasures (SecondMassEq ((1 + √5) / 2))

/-- The full target: exactly three particles below `2 m₁`, with Zamolodchikov's mass ratios. -/
def E8Spectrum : Prop := ForMassMeasures E8Below

/-! ### Published theorems that the conditional modes may assume -/

/-- Euclidean length of a lattice vector. -/
def length (x : Site) : ℝ := √((x.1 : ℝ) ^ 2 + (x.2 : ℝ) ^ 2)

namespace Literature

/-- Exponential decay with the near-critical rate. Camia, Jiang, Newman, Comm. Pure Appl. Math. 73
(2020) 1371, Theorem 1, Eq. (3) (arXiv:1707.02668): there are `B₀, C₀ ∈ (0, ∞)` such that for
`H ∈ (0, 1]`, `0 ≤ ⟨σ_x ; σ_y⟩ ≤ C₀ |x-y|^{-1/4} exp(-B₀ H^{8/15} |x-y|)`. -/
def ExponentialDecay : Prop :=
  ∃ B₀ C₀ : ℝ, 0 < B₀ ∧ 0 < C₀ ∧ ∀ H : ℝ, 0 < H → H ≤ 1 → ∀ x : Site, x ≠ (0, 0) →
    0 ≤ truncated H x ∧
    truncated H x ≤ C₀ * length x ^ (-(1 / 4) : ℝ) *
      Real.exp (-(B₀ * H ^ (8 / 15 : ℝ) * length x))

/-- The scaling limit of the covariance. The magnetization field converges in law (Camia, Garban,
Newman, Ann. Inst. H. Poincaré Probab. Stat. 52 (2016) 146, Theorem 1.4, arXiv:1307.3926). Its
covariance is a function `G` of the distance, continuous away from `0` (Camia, Jiang, Newman,
J. Stat. Phys. 179 (2020) 885, Section 2.2 and Eq. (37), arXiv:1910.12742), with the bound of
Camia, Jiang, Newman (2020), Theorem 2 and Remark 2, arXiv:1707.02668. Stated for the covariance
tested against smooth functions of compact support. -/
def ScalingLimit : Prop :=
  ∀ h : ℝ, 0 < h → ∃ G : ℝ → ℝ, ContinuousOn G (Ioi 0) ∧
    (∃ B C : ℝ, 0 < B ∧ 0 < C ∧
      ∀ r : ℝ, 0 < r → 0 ≤ G r ∧ G r ≤ C * r ^ (-(1 / 4) : ℝ) * Real.exp (-(B * r))) ∧
    ∀ f g : ℝ × ℝ → ℝ, ContDiff ℝ (⊤ : ℕ∞) f → HasCompactSupport f →
      ContDiff ℝ (⊤ : ℕ∞) g → HasCompactSupport g →
      Tendsto (fun a : ℝ => a ^ (15 / 4 : ℝ) * ∑' x : Site, ∑' y : Site,
          f (a * x.1, a * x.2) * g (a * y.1, a * y.2) *
            truncated (a ^ (15 / 8 : ℝ) * h) (y - x))
        (𝓝[>] 0)
        (𝓝 (∫ p : ℝ × ℝ, ∫ q : ℝ × ℝ,
          f p * g q * G √((q.1 - p.1) ^ 2 + (q.2 - p.2) ^ 2)))

end Literature

/-! ### Convention check -/

/-- A small check of the conventions: the critical point satisfies `sinh (2 β_c) = 1`, one free spin
has mean `tanh H`, and the 3 by 3 box has 12 bonds and 9 sites. -/
def Convention : Prop :=
  Real.sinh (2 * criticalBeta) = 1 ∧
  (∀ H : ℝ, boxMean 0 H (fun σ => (spin σ (0, 0) : ℝ)) = Real.tanh H) ∧
  bondSum (L := 1) (fun _ => true) = 12 ∧ spinSum (L := 1) (fun _ => true) = 9

end

end IsingE8
