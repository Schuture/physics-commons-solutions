import Jets
import Winding
import OnePhase

/-!
Concrete hypotheses in lifted angular coordinates. All the elementary
compactness, uniform bounds and flow regularity hypotheses of Surface
are discharged here. The only integrals assumed zero are precisely (4).
-/

open Set Topology Function Directions
open scoped ContDiff NNReal
noncomputable section
namespace Angles

structure Conditions (f : Plane → ℝ) (X Y : Plane) : Prop where
  smooth : ContDiff ℝ ∞ f
  p : Periodic f e₁
  r : Periodic f e₂
  pos : ∀ x, 0 < f x
  ind : Independent X Y
  irr : IrrationalWinding X
  analytic : ∀ x, AnalyticOnNhd ℝ (fun t : ℝ => f (x + t • X)) univ
  tests : ∀ x, Bounce.Tests (fun t => f (x + t • X))
    (fun t => fderiv ℝ f (x + t • X) Y)

namespace Conditions
variable {f : Plane → ℝ} {X Y : Plane} (h : Conditions f X Y)
include h

theorem repeats : Repeats f := ⟨h.p,h.r⟩

theorem cont : Continuous (down f) := h.repeats.cont h.smooth.continuous

theorem positive (z : Torus) : 0 < down f z := h.pos _

theorem sc (V : Plane) : Continuous (down (slope f V)) :=
  (slope_repeats h.smooth h.repeats V).cont (slope_smooth h.smooth V).continuous

theorem bounded : ∃ C : ℝ≥0, ∀ z : Torus, ‖(down f z)⁻¹‖ ≤ (C : ℝ) ∧
    ‖down (slope f Y) z / (down f z)^2‖ ≤ (C : ℝ) := by
  let m (z : Torus) := ‖(down f z)⁻¹‖ + ‖down (slope f Y) z / (down f z)^2‖
  have c : Continuous m :=
    (h.cont.inv₀ (fun z => (h.positive z).ne')).norm.add
      ((h.sc Y).div (h.cont.pow 2) (fun z => pow_ne_zero _ (h.positive z).ne')).norm
  obtain ⟨a,_,mx⟩ := isCompact_univ.exists_isMaxOn univ_nonempty c.continuousOn
  refine ⟨⟨m a,add_nonneg (norm_nonneg _) (norm_nonneg _)⟩, fun z => ?_⟩
  have hh : m z ≤ m a := mx (mem_univ z)
  exact ⟨(le_add_of_nonneg_right (norm_nonneg _)).trans hh,
    (le_add_of_nonneg_left (norm_nonneg _)).trans hh⟩

theorem data (z : Torus) : Segment.Data
    (fun y u : ℝ => down f (z + q (y • Y) + q (u • X)))
    (fun y u : ℝ => down (slope f Y) (z + q (y • Y) + q (u • X))) := by
  obtain ⟨C,b⟩ := h.bounded
  have c (y : ℝ) : Continuous (fun u : ℝ => z + q (y • Y) + q (u • X)) :=
    continuous_const.add (cq.comp (continuous_id.smul continuous_const))
  refine ⟨fun y => (h.cont.comp (c y)).measurable, fun y => ((h.sc Y).comp (c y)).measurable,
    fun _ _ => h.positive _, ?_, C, fun _ _ => b _⟩
  intro y u
  simp only [add_right_comm z _ (q (u • X))]
  exact torus_deriv h.smooth h.repeats Y _ y

theorem profiles (nc : ¬ ∀ x, f x = f 0) (z : Torus) :
    Bounce.Profile (fun t : ℝ => down f (z + q (t • X))) := by
  constructor
  · obtain ⟨x,rfl⟩ := q_surj z
    simp only [←q_add,h.repeats.at_q]
    exact h.analytic x
  · by_contra! eq
    have same (w : Torus) : down f w = down f z := by
      by_contra ne
      have near : {v | down f v ≠ down f z} ∈ 𝓝 w :=
        h.cont.continuousAt.eventually (compl_singleton_mem_nhds ne)
      obtain ⟨t,_,away⟩ := reach h.irr z w _ near 0
      apply away
      simpa only [zero_smul,q_zero,add_zero] using eq t 0
    exact nc (fun x => (h.repeats.at_q x).symm.trans
      ((same _).trans ((same _).symm.trans (h.repeats.at_q 0))))

theorem integrals (z : Torus) :
    Bounce.Tests (fun t : ℝ => down f (z + q (t • X)))
      (fun t : ℝ => down (slope f Y) (z + q (t • X))) := by
  obtain ⟨x,rfl⟩ := q_surj z
  simp only [←q_add,h.repeats.at_q,(slope_repeats h.smooth h.repeats Y).at_q]
  exact h.tests x

theorem model (nc : ¬ ∀ x, f x = f 0) :
    ∃ (S : Orbit.Surface Torus) (L : Orbit.Lift S), S.TaylorContinuous ∧ f = S.f ∘ L.pi := by
  obtain ⟨a,_,max⟩ := isCompact_univ.exists_isMaxOn univ_nonempty h.cont.continuousOn
  let S : Orbit.Surface Torus := {
    T := fun t z => z + q (t • X)
    C := fun z y => z + q (y • Y)
    f := down f
    F := down f a
    D := down (slope f X)
    G := fun z y u => down (slope f Y) (z + q (y • Y) + q (u • X))
    zero := fun z => by simp
    add := fun u v z => by rw [add_smul,q_add,add_assoc,add_comm (q (v • X))]
    origin := fun z => by simp
    flow := continuous_snd.add (cq.comp (continuous_fst.smul continuous_const))
    cross := fun z => continuous_const.add (cq.comp (continuous_id.smul continuous_const))
    box := box h.ind
    many := fun z U w _ uw => reach h.irr z w U uw
    past := fun z U w _ uw => before h.irr z w U uw
    cont := h.cont
    upper := fun z => max (mem_univ z)
    peak := ⟨a,rfl⟩
    along := h.profiles nc
    diff := torus_deriv h.smooth h.repeats X
    slope := h.sc X
    reg := h.data
    tests := fun z y => h.integrals (z + q (y • Y))
  }
  let L : Orbit.Lift S := ⟨q,cq,q1,q2,X,h.irr,fun z t => q_add z (t • X)⟩
  refine ⟨S,L,?_,funext fun x => (h.repeats.at_q x).symm⟩
  exact fun n => (continuous_jets h.smooth h.repeats X (down f a) n).comp continuous_subtype_val

#print axioms Angles.Conditions.model
#check Angles.Conditions.model
end Conditions
end Angles
end
