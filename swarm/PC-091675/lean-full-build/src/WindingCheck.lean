import Means
import QS.Proofs.JointBoozerFlow

/-! Verification of the winding convention in the spatial hypothesis.
Existence uses the lifted chart. Uniqueness for its smooth frame identifies
every solution in the spatial quantifier with this chart line. -/
open QS QS.JointBoozer Directions Drift Set
namespace Verification
variable {V U Γ : Set E3} {B : E3 → E3} {s p : E3 → ℝ} {t : ℝ} {A : Plane → E3}

private theorem line_unique (frame : FrameHyp V B s) (u : ℝ)
    {x y : ℝ → E3} (vx : Follows B x) (vy : Follows B y)
    (mx : ∀ v, x v ∈ V) (my : ∀ v, y v ∈ V) (init : x 0 = y 0) :
    x u = y u := by
  let W := fun z => u • frameField B s 1 0 z
  have sm (z : E3) (hz : z ∈ V) : ContDiffAt ℝ 1 W z :=
    (show ContDiffAt ℝ 1 (fun _ : E3 => u) z from contDiffAt_const).smul (frame.contDiffAt_frameField hz 1 0)
  let α := fun a : ℝ => u * a
  have rescale {z : ℝ → E3} (vel : Follows B z) (mem : ∀ v, z v ∈ V) (a : ℝ)
      (_ : a ∈ Icc (0 : ℝ) 1) :
      HasDerivAt (z ∘ α) (W ((z ∘ α) a)) a ∧ (z ∘ α) a ∈ V := by
    have da : HasDerivAt α u a := by
      simpa only [mul_one] using (hasDerivAt_id' a).const_mul u
    exact ⟨by simpa only [W, frameField, one_smul, zero_smul, add_zero,
      Function.comp_apply] using (vel (α a)).scomp a da, mem _⟩
  have eq : (x ∘ α) 0 = (y ∘ α) 0 := by simpa [α] using init
  simpa only [Function.comp_apply, α, mul_one] using
    eq_of_ode sm (rescale vx mx) (rescale vy my) eq

theorem noReturn_iff (frame : FrameHyp V B s) (chart : IsJointChart (leaf V s t) B s A) :
    NoReturn (leaf V s t) B ↔ IrrationalWinding (wind B s A e₁) := by
  refine ⟨Drift.irrational frame chart, ?_⟩
  intro irr x mx vel u pos closed
  have ini : x 0 ∈ Set.range A := chart.range_eq.symm ▸ mx 0
  obtain ⟨a, ha⟩ := ini
  let z := turn⁻¹ • a
  have start : point A z = x 0 := by simp only [point, z, smul_inv_smul₀ turn_ne, ha]
  have hit : point A (z + u • wind B s A e₁) = point A z := by
    have eq := line_unique frame u (Drift.follows frame chart z) vel
      (fun v => (mem_point chart _).1) (fun v => (mx v).1)
      (by simpa only [zero_smul, add_zero] using start)
    exact eq.trans (closed.trans start.symm)
  rw [point, point, smul_add] at hit
  obtain ⟨⟨m, hm⟩, ⟨n, hn⟩⟩ := (chart_step_eq_iff chart _ _).mp hit
  apply irr u pos m n
  exact Prod.ext (mul_left_cancel₀ turn_ne (hm.trans (mul_comm _ _)))
    (mul_left_cancel₀ turn_ne (hn.trans (mul_comm _ _)))

/-- Coordinate version of the dense hypothesis, in turns. -/
def DenseAngularTests (V : Set E3) (B : E3 → E3) (s : E3 → ℝ) : Prop :=
  s '' V ⊆ closure {t ∈ s '' V |
    (∃ A, IsJointChart (leaf V s t) B s A ∧ IrrationalWinding (wind B s A e₁)) ∧
    ZeroMeans (leaf V s t) B s}

theorem dense_iff (h : IsNestedEquilibrium U Γ B p s) (law : PressureOn (U \ Γ) p s) :
    DenseMeans (U \ Γ) B s ↔ DenseAngularTests (U \ Γ) B s := by
  have band := regular h law
  have frame := frameHyp_of_band band
  constructor
  · intro av
    apply av.trans
    apply closure_mono
    rintro y ⟨hy, nr, tests⟩
    obtain ⟨X, chart⟩ := charts band y hy
    exact ⟨hy, ⟨X, chart, (noReturn_iff frame chart).mp nr⟩, tests⟩
  · intro av
    apply av.trans
    apply closure_mono
    rintro y ⟨hy, ⟨X, chart, irr⟩, tests⟩
    exact ⟨hy, (noReturn_iff frame chart).mpr irr, tests⟩

#print Directions.IrrationalWinding
#print angleStep
#print rowDet
#print Drift.wind
#print DenseAngularTests
#check rowDet_ne_zero
#check noReturn_iff
#check dense_iff
#print axioms rowDet_ne_zero
#print axioms noReturn_iff
#print axioms dense_iff
end Verification
