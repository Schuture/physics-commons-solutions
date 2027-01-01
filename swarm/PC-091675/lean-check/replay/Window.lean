import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FunProp

/-!
The segment lemma after (6). The window has a finite measure μ.
At a label y write q y z = 1/f(T_z(P+yY)). The integrated positive
part of r*q - 1 has zero label derivative by (6). Differentiating it
in r recovers the mass of the sublevel set. The hypotheses on
regularity used here hold on the compact line segment.
-/

open Filter Set MeasureTheory
open scoped Topology NNReal

namespace Window

noncomputable section

variable {Z : Type*} [MeasurableSpace Z] {μ : Measure Z} [IsFiniteMeasure μ]

theorem pos_deriv {F : ℝ → ℝ} {x d : ℝ} (hf : HasDerivAt F d x)
    (hn : F x ≠ 0) :
    HasDerivAt (fun t => max (F t) 0) (if 0 < F x then d else 0) x := by
  rcases lt_or_gt_of_ne hn with neg | pos
  · rw [ite_eq_right (not_lt.mpr neg.le)]
    apply (hasDerivAt_const x (0 : ℝ)).congr_of_eventuallyEq
    filter_upwards [hf.continuousAt.eventually (gt_mem_nhds neg)] with t ht
    exact max_eq_right ht.le
  · rw [ite_eq_left pos]
    apply hf.congr_of_eventuallyEq
    filter_upwards [hf.continuousAt.eventually (lt_mem_nhds pos)] with t ht
    exact max_eq_left ht.le

theorem int_pos_deriv (F : ℝ → Z → ℝ) (D : Z → ℝ) (x : ℝ)
    (xM : Measurable (F x)) (DM : Measurable D)
    (fi : ∀ t, Integrable (F t) μ)
    (fl : ∃ C : ℝ≥0, ∀ z, LipschitzWith C (fun t => F t z))
    (diff : ∀ z, HasDerivAt (fun t => F t z) (D z) x)
    (nz : ∀ᵐ z ∂μ, F x z ≠ 0) :
    HasDerivAt (fun t => ∫ z, max (F t z) 0 ∂μ) (∫ z in {z | 0 < F x z}, D z ∂μ) x := by
  obtain ⟨C, lip⟩ := fl
  have ms : MeasurableSet {z | 0 < F x z} := measurableSet_lt measurable_const xM
  have hi (t) : Integrable (fun z => max (F t z) 0) μ :=
    (fi t).sup (integrable_const (0 : ℝ))
  rw [← integral_indicator ms]
  refine (hasDerivAt_integral_of_dominated_loc_of_lip (μ := μ)
    (F := fun t z => max (F t z) 0) (s := Set.univ) (bound := fun _ => (C : ℝ))
    univ_mem (Eventually.of_forall fun t => (hi t).aestronglyMeasurable)
    (hi x) (DM.indicator ms).aestronglyMeasurable ?_ (integrable_const _) ?_).2
  · apply Eventually.of_forall
    intro z
    simpa using ((lip z).max_const 0).lipschitzOnWith (s := Set.univ)
  · filter_upwards [nz] with z hm
    simpa only [Set.indicator, Set.mem_ofPred_eq] using pos_deriv (diff z) hm

def ramp (μ : Measure Z) (q : ℝ → Z → ℝ) (y r : ℝ) :=
  ∫ z, max (r * q y z - 1) 0 ∂μ

/-- Smooth profiles on a compact torus have bounded reciprocal strength
and bounded derivative with respect to the straight transverse coordinate. -/
structure Regular (μ : Measure Z) (q : ℝ → Z → ℝ) (w : ℝ → Z → ℝ) : Prop where
  meas : ∀ y, Measurable (q y)
  weight : ∀ y, Measurable (w y)
  integrable : ∀ y, Integrable (q y) μ
  der : ∀ y z, HasDerivAt (fun t => q t z) (-w y z) y
  along : ∀ r : ℝ, ∃ C : ℝ≥0, ∀ z, LipschitzWith C (fun y => r * q y z - 1)
  height : ∀ y : ℝ, ∃ C : ℝ≥0, ∀ z, LipschitzWith C (fun r => r * q y z - 1)

variable {q w : ℝ → Z → ℝ}

theorem dy (reg : Regular μ q w) (y r : ℝ)
    (nz : ∀ᵐ z ∂μ, r * q y z - 1 ≠ 0)
    (cut : (∫ z in {z | 0 < r * q y z - 1}, w y z ∂μ) = 0) :
    HasDerivAt (fun t => ramp μ q t r) 0 y := by
  have h := int_pos_deriv (μ := μ) (fun t z => r * q t z - 1)
    (fun z => r * (-w y z)) y
    ((measurable_const.mul (reg.meas y)).sub measurable_const)
    (measurable_const.mul (reg.weight y).neg)
    (fun t => ((reg.integrable t).const_mul r).sub (integrable_const 1))
    (reg.along r) (fun z => ((reg.der y z).const_mul r).sub_const 1) nz
  rw [integral_const_mul, integral_neg, cut, neg_zero, mul_zero] at h
  exact h

theorem dr (reg : Regular μ q w) (y r : ℝ)
    (nz : ∀ᵐ z ∂μ, r * q y z - 1 ≠ 0) :
    HasDerivAt (ramp μ q y) (∫ z in {z | 0 < r * q y z - 1}, q y z ∂μ) r := by
  apply int_pos_deriv (fun t z => t * q y z - 1) (q y) r
    ((measurable_const.mul (reg.meas y)).sub measurable_const) (reg.meas y)
    (fun t => ((reg.integrable y).const_mul t).sub (integrable_const 1))
    (reg.height y) _ nz
  intro z
  simpa only [one_mul] using ((hasDerivAt_id' r).mul_const (q y z)).sub_const 1

/-- The height derivative and the function itself recover the sublevel mass. -/
theorem mass_eq (reg : Regular μ q w) (y r : ℝ)
    (nz : ∀ᵐ z ∂μ, r * q y z - 1 ≠ 0) :
    μ.real {z | 0 < r * q y z - 1} =
      r * deriv (ramp μ q y) r - ramp μ q y r := by
  rw [(dr reg y r nz).deriv]
  let S := {z | 0 < r * q y z - 1}
  have i : ramp μ q y r = ∫ z in S, (r * q y z - 1) ∂μ := by
    have ms : MeasurableSet S :=
      measurableSet_lt measurable_const ((measurable_const.mul (reg.meas y)).sub measurable_const)
    rw [← integral_indicator ms]
    apply integral_congr_ae
    apply Eventually.of_forall
    intro z
    by_cases hz : 0 < r * q y z - 1
    · exact (max_eq_left hz.le).trans (Set.indicator_of_mem (show z ∈ S from hz) (fun z => r * q y z - 1)).symm
    · exact (max_eq_right (not_lt.mp hz)).trans
        (Set.indicator_of_notMem (show z ∉ S from hz) (fun z => r * q y z - 1)).symm
  rw [i, integral_sub ((reg.integrable y).const_mul r).integrableOn
      (integrable_const (1 : ℝ)), integral_const_mul, setIntegral_const, smul_eq_mul, mul_one]
  exact (sub_sub_cancel _ _).symm

/-- For any interval of labels and of heights, (6) implies that the
whole restricted distribution is constant in the label. -/
theorem segment (reg : Regular μ q w) {Y H : Set ℝ}
    (yo : IsOpen Y) (yc : IsPreconnected Y) (ho : IsOpen H)
    (nz : ∀ y ∈ Y, ∀ r ∈ H, ∀ᵐ z ∂μ, r * q y z - 1 ≠ 0)
    (cut : ∀ y ∈ Y, ∀ r ∈ H, (∫ z in {z | 0 < r * q y z - 1}, w y z ∂μ) = 0)
    {a b r : ℝ} (ha : a ∈ Y) (hb : b ∈ Y) (hr : r ∈ H) :
    μ.real {z | 0 < r * q a z - 1} = μ.real {z | 0 < r * q b z - 1} := by
  have eq (t : ℝ) (ht : t ∈ H) : ramp μ q a t = ramp μ q b t := by
    have h (y) (hy : y ∈ Y) : HasDerivAt (fun u => ramp μ q u t) 0 y :=
      dy reg y t (nz y hy t ht) (cut y hy t ht)
    exact yo.is_const_of_deriv_eq_zero (f := fun u => ramp μ q u t) yc
      (fun y hy => (h y hy).differentiableAt.differentiableWithinAt)
      (fun y hy => (h y hy).deriv) ha hb
  have germ : ramp μ q a =ᶠ[𝓝 r] ramp μ q b :=
    by filter_upwards [ho.mem_nhds hr] with t ht using eq t ht
  rw [mass_eq reg a r (nz a ha r hr), mass_eq reg b r (nz b hb r hr),
      germ.deriv_eq, eq r hr]

#print axioms Window.segment
#check Window.segment

end
end Window
