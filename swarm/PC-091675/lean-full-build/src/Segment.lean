import Abel
import Window
import Mathlib.Analysis.Calculus.Deriv.Inv

/-!
The summed drift law implies equality of all sublevel lengths for a fixed
segment with both endpoint values above H, as long as no height carries
positive mass. In the application each line profile is nonconstant analytic,
the measure μ is Lebesgue measure restricted to the segment, g is Yf and the
summed hypothesis follows by adding the ordinary bounces at regular heights.
-/

open MeasureTheory Set Filter
open scoped NNReal Real Topology

namespace Segment

noncomputable section

variable {Z : Type*} [MeasurableSpace Z] {μ : Measure Z} [IsFiniteMeasure μ]

/-- Global bounds come from smoothness and strict positivity on the torus.
No bound on the multiplicity of the wells occurs here. -/
structure Data (f g : ℝ → Z → ℝ) : Prop where
  meas : ∀ y, Measurable (f y)
  trans : ∀ y, Measurable (g y)
  pos : ∀ y z, 0 < f y z
  diff : ∀ y z, HasDerivAt (fun t => f t z) (g y z) y
  bounds : ∃ C : ℝ≥0, ∀ y z, ‖(f y z)⁻¹‖ ≤ (C : ℝ) ∧
      ‖g y z / (f y z)^2‖ ≤ (C : ℝ)

def q (f : ℝ → Z → ℝ) (y : ℝ) (z : Z) := (f y z)⁻¹
def w (f g : ℝ → Z → ℝ) (y : ℝ) (z : Z) := g y z / (f y z)^2

variable {f g : ℝ → Z → ℝ}

theorem wi (reg : Data f g) (y : ℝ) : Integrable (w f g y) μ := by
  obtain ⟨C, bound⟩ := reg.bounds
  exact (integrable_const (C : ℝ)).mono'
    ((reg.trans y).div ((reg.meas y).pow_const 2)).aestronglyMeasurable
    (Eventually.of_forall fun z => (bound y z).2)

theorem regular (reg : Data f g) : Window.Regular μ (q f) (w f g) := by
  obtain ⟨C, bound⟩ := reg.bounds
  have der (y : ℝ) (z : Z) : HasDerivAt (fun t => q f t z) (-(w f g y z)) y := by
    simpa only [q, w, neg_div] using! (reg.diff y z).inv (reg.pos y z).ne'
  refine ⟨fun y => (reg.meas y).inv,
    fun y => (reg.trans y).div ((reg.meas y).pow_const 2), ?_, der, ?_, ?_⟩
  · intro y
    exact (integrable_const (C : ℝ)).mono' (reg.meas y).inv.aestronglyMeasurable
      (Eventually.of_forall fun z => (bound y z).1)
  · intro r
    refine ⟨‖r‖₊ * C, fun z => ?_⟩
    have hd (x : ℝ) := ((der x z).const_mul r).sub_const 1
    apply lipschitzWith_of_nnNorm_deriv_le fun y => (hd y).differentiableAt
    intro y
    rw [(hd y).deriv]
    apply NNReal.coe_le_coe.mp
    change ‖r * -w f g y z‖ ≤ ‖r‖ * (C : ℝ)
    rw [norm_mul, norm_neg]
    exact mul_le_mul_of_nonneg_left (bound y z).2 (norm_nonneg _)
  · intro y
    refine ⟨C, fun z => ?_⟩
    have hd (r : ℝ) := ((hasDerivAt_id' r).mul_const (q f y z)).sub_const 1
    apply lipschitzWith_of_nnNorm_deriv_le fun r => (hd r).differentiableAt
    intro r
    rw [(hd r).deriv, one_mul]
    exact NNReal.coe_le_coe.mp (bound y z).1

theorem sublevel (reg : Data f g) (y r : ℝ) :
    {z | 0 < r * q f y z - 1} = {z | f y z < r} := by
  ext z
  change 0 < r * (f y z)⁻¹ - 1 ↔ f y z < r
  rw [sub_pos, ← div_eq_mul_inv, lt_div_iff₀ (reg.pos y z), one_mul]

/-- The substantive conclusion of the segment lemma, from the summed
hypothesis, without assuming any correspondence of lower subintervals. -/
theorem distribution (reg : Data f g) {Y : Set ℝ} {H : ℝ}
    (yo : IsOpen Y) (yc : IsPreconnected Y)
    (noatoms : ∀ y ∈ Y, ∀ r ∈ Ioo 0 H, ∀ᵐ z ∂μ, f y z ≠ r)
    (sum : ∀ y ∈ Y, ∀ᵐ h : ℝ, 0 < h → h < H →
      (∫ z, (g y z / (f y z)^2) * ((2*h - f y z) / √(h - f y z)) ∂μ) = 0)
    {a b r : ℝ} (ha : a ∈ Y) (hb : b ∈ Y) (hr : r ∈ Ioo 0 H) :
    μ.real {z | f a z < r} = μ.real {z | f b z < r} := by
  rw [← sublevel reg a r, ← sublevel reg b r]
  apply Window.segment (regular reg) yo yc isOpen_Ioo _ _ ha hb hr
  · intro y hy t ht
    filter_upwards [noatoms y hy t ht] with z hz
    change t * (f y z)⁻¹ - 1 ≠ 0
    rw [sub_ne_zero, ← div_eq_mul_inv]
    exact fun he => hz ((div_eq_one_iff_eq (reg.pos y z).ne').mp he).symm
  · intro y hy t ht
    rw [sublevel reg]
    apply Abel.invert ht.1 (f y) (w f g y) (reg.pos y) (reg.meas y)
      ((regular (μ := μ) reg).weight y) (wi reg y)
    filter_upwards [sum y hy] with h hs
    exact fun h0 h1 => hs h0 (lt_trans h1 ht.2)

#print axioms Segment.distribution
#check Segment.distribution

end
end Segment
