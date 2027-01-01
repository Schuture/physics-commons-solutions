import Paper
import QS.Proofs.ZeroJoinTorus
import QS.Proofs.PropagateFlow
import QS.Lib.FrenetCross

/-! Check that the projected conclusion is a nontrivial Euclidean action
with pointwise invariance of each scalar. -/
open QS Set
namespace Verification.Paper
variable {U Γ : Set E3} {B : E3 → E3} {s p : E3 → ℝ} {o e : E3} {r : ℝ}

theorem fixes_line (he : ‖e‖ = 1) (o : E3) (v a : ℝ) :
    rotatePoint o e v (o + a • e) = o + a • e := by
  rw [rotatePoint,add_sub_cancel_left,rotateVector,cross_smul_right,cross_self_eq_zero,
    real_inner_smul_left,real_inner_self_eq_norm_sq,he,one_pow,mul_one,smul_zero,
    smul_zero,add_zero,smul_smul,← add_smul]
  ring_nf

theorem opposite (circle : IsAxisCircle Γ o e r) (x : E3) (hx : x ∈ Γ) :
    rotatePoint o e Real.pi x ≠ x := by
  rw [circle.2.2] at hx
  obtain ⟨orth,len⟩ := hx
  have nz : x - o ≠ 0 := norm_ne_zero_iff.mp (len ▸ circle.2.1.ne')
  intro eq
  have neg : -(x-o) = x-o := by
    have h := congrArg (fun z => z - o) eq
    simpa only [rotatePoint, add_sub_cancel_left,rotateVector,Real.cos_pi,Real.sin_pi,
      neg_one_smul,zero_smul,add_zero,orth,mul_zero] using h
  have zero : (2:ℝ) • (x-o) = 0 := by
    rw [two_smul]
    exact (congrArg (fun y => y + (x-o)) neg).symm.trans (neg_add_cancel _)
  exact (smul_ne_zero (by norm_num : (2:ℝ) ≠ 0) nz) zero

theorem motion (result : Conclusion U Γ B p s) :
    ∃ o e : E3, ∃ r : ℝ, IsAxisCircle Γ o e r ∧
      (∀ v w x, rotatePoint o e (v+w) x = rotatePoint o e v (rotatePoint o e w x)) ∧
      (∀ v x, rotatePoint o e (v+2*Real.pi) x = rotatePoint o e v x) ∧
      (∀ v, Isometry (rotatePoint o e v) ∧ Function.Surjective (rotatePoint o e v)) ∧
      (∀ v a : ℝ, rotatePoint o e v (o + a • e) = o + a • e) ∧
      (∀ x ∈ Γ, rotatePoint o e Real.pi x ≠ x) ∧
      ∀ v, rotatePoint o e v '' U = U ∧
        (∀ x ∈ U, B (rotatePoint o e v x) = rotateVector e v (B x) ∧
          p (rotatePoint o e v x) = p x) ∧
        ∀ x ∈ U \ Γ, rotatePoint o e v x ∈ U \ Γ ∧ s (rotatePoint o e v x) = s x := by
  obtain ⟨o,e,r,circle,rot,pressure⟩ := result
  have he := circle.1
  refine ⟨o,e,r,circle,rotatePoint_add he o,rotatePoint_add_two_pi o e,
    fun v => ⟨Isometry.of_dist_eq (dist_rotatePoint he o v),?_⟩,fixes_line he o,
    opposite circle,?_⟩
  · intro x
    exact ⟨rotatePoint o e (-v) x, by rw [← rotatePoint_add he,add_neg_cancel,rotatePoint_zero]⟩
  · intro v
    refine ⟨(rot v).1,fun x hx => ⟨(rot v).2.1 x hx, pressure v x hx⟩,?_⟩
    intro x hx
    have leafEq := (rot v).2.2 (s x) ⟨x,hx,rfl⟩
    have mem : rotatePoint o e v x ∈ leaf (U \ Γ) s (s x) := by
      rw [← leafEq]
      exact ⟨x,⟨hx,rfl⟩,rfl⟩
    exact mem

#check motion
#print axioms motion
end Verification.Paper
