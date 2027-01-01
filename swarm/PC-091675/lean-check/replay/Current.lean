import Radial
import QS.Defs.RegularBand
import QS.Lib.LevelDeriv
import Mathlib.Analysis.Calculus.Deriv.Comp

/-!
Pressure is constant on each leaf. Its derivative is a multiple of ds
by an elementary composition with a local section, even without a given
pressure profile. This proves tangency of the current before any choice
of angles.
-/
open QS Filter Set Topology Function
noncomputable section
namespace Drift

variable {V : Set E3} {B : E3 → E3} {s p : E3 → ℝ} {I : Set ℝ}

theorem dp (h : IsRegularBand V B p s I) {x : E3} (hx : x ∈ V) :
    ∃ c : ℝ, fderiv ℝ p x = c • fderiv ℝ s x := by
  obtain ⟨a,initial,near,da⟩ := exists_level_curve h.label.isOpen h.label.smooth hx
    (h.label.regular x hx)
  have ds := (h.label.smooth.contDiffAt
    (h.label.isOpen.mem_nhds hx)).differentiableAt (by simp)
  have d : DifferentiableAt ℝ p (a (s x)) := by
    rw [initial]
    exact (h.equilibrium.pressure_smooth.contDiffAt
      (h.label.isOpen.mem_nhds hx)).differentiableAt (by simp)
  have same : p =ᶠ[𝓝 x] (p ∘ a) ∘ s := by
    filter_upwards [h.label.isOpen.mem_nhds hx,ds.continuousAt.eventually near] with z hz level
    have mem : s z ∈ I := h.label.image_eq ▸ mem_image_of_mem s hz
    exact h.label.pressure (s z) mem z ⟨hz,rfl⟩ (a (s z)) level
  have hh := (d.hasFDerivAt.comp_hasDerivAt (s x) da).comp_hasFDerivAt x ds.hasFDerivAt
  exact ⟨_,same.fderiv_eq.trans hh.fderiv⟩

theorem current (h : IsRegularBand V B p s I) (x : E3) (hx : x ∈ V) :
    inner ℝ (curl B x) (gradient s x) = 0 := by
  obtain ⟨c,e⟩ := dp h hx
  have z : fderiv ℝ p x (cross (B x) (gradient s x)) = 0 := by
    rw [e,smul_apply,fderiv_eq_inner_gradient,real_inner_comm,
      inner_cross_self_right,smul_zero]
  rw [fderiv_eq_inner_gradient,←h.equilibrium.balance x hx,←inner_cross_eq,
    cross_cross_eq_left,inner_sub_left,real_inner_smul_left,real_inner_smul_left,
    h.label.tangent x hx,mul_zero,zero_sub,neg_eq_zero,real_inner_self_eq_norm_sq] at z
  exact (mul_eq_zero.mp z).resolve_left
    (pow_ne_zero _ (norm_ne_zero_iff.mpr (h.equilibrium.nonzero _ hx)))

#print axioms Drift.current
#check Drift.current
end Drift
end
