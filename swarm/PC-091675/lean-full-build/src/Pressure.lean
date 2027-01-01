import QS.Defs.Rotation
import QS.Lib.FrenetCross
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Topology.Order.LeftRightNhds

/-! Check the pressure conclusion of the stated application, including on the axis. -/
open QS Set Filter Topology
namespace Verification

set_option maxHeartbeats 600000 in
theorem pressure {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {o e : E3} {r : ℝ}
    (op : IsOpen U) (cp : ContinuousOn p U)
    (law : ∀ x ∈ U \ Γ, ∀ y ∈ U \ Γ, s x = s y → p x = p y)
    (circle : IsAxisCircle Γ o e r)
    (rot : IsRotationSymmetry U Γ B s (s '' (U \ Γ)) o e) :
    ∀ v : ℝ, ∀ x ∈ U, p (rotatePoint o e v x) = p x := by
  intro v x hx
  have reg (y : E3) (hy : y ∈ U \ Γ) : p (rotatePoint o e v y) = p y := by
    have h : rotatePoint o e v y ∈ leaf (U \ Γ) s (s y) := by
      rw [← (rot v).2.2 _ (mem_image_of_mem s hy)]
      exact ⟨y, ⟨hy, rfl⟩, rfl⟩
    exact law _ h.1 y hy h.2
  by_cases hxΓ : x ∈ Γ
  · have hr : rotatePoint o e v x ∈ U := by
      rw [← (rot v).1]
      exact ⟨x, hx, rfl⟩
    let a (t : ℝ) := x + t • e
    have ha : Continuous a := continuous_const.add (continuous_id.smul continuous_const)
    have ha0 : a 0 = x := by simp [a]
    have hrot : Continuous fun t => rotatePoint o e v (a t) := by
      have hb := ha.sub (continuous_const (y := o))
      have hc := continuous_cross (continuous_const (y := e)) hb
      have h₁ := (continuous_const (y := Real.cos v)).smul hb
      have h₂ := (continuous_const (y := Real.sin v)).smul hc
      have h₃ := ((continuous_const (y := 1 - Real.cos v)).mul
        (hb.inner (𝕜 := ℝ) (continuous_const (y := e)))).smul (continuous_const (y := e))
      exact (continuous_const (y := o)).add ((h₁.add h₂).add h₃)
    have ta : Tendsto a (𝓝[>] 0) (𝓝 x) := by
      simpa only [ha0] using
        (ha.continuousAt (x := 0)).tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi 0))
    have tr : Tendsto (fun t => rotatePoint o e v (a t)) (𝓝[>] 0)
        (𝓝 (rotatePoint o e v x)) := by
      simpa only [ha0] using
        (hrot.continuousAt (x := 0)).tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi 0))
    apply tendsto_nhds_unique_of_eventuallyEq
      ((cp.continuousAt (op.mem_nhds hr)).tendsto.comp tr)
      ((cp.continuousAt (op.mem_nhds hx)).tendsto.comp ta)
    filter_upwards [ta (op.mem_nhds hx), self_mem_nhdsWithin] with t ht hpos
    apply reg _ ⟨ht, ?_⟩
    intro bad
    rw [circle.2.2] at bad hxΓ
    have h0 : inner ℝ (x - o) e = 0 := hxΓ.1
    have h : inner ℝ (x + t • e - o) e = 0 := bad.1
    rw [add_sub_right_comm, inner_add_left, h0, real_inner_smul_left,
      real_inner_self_eq_norm_sq, circle.1] at h
    exact (show 0 < t from hpos).ne' (by simpa using h)
  · exact reg _ ⟨hx, hxΓ⟩

#print axioms Verification.pressure
end Verification
