import ImgProofs.Born
import ImgProofs.Hybrid

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {m n : ℕ} {δ τ : ℝ} {E : Experiment Source} {a : Bool → Source}

theorem joint_tv (hm : 0 < m) (hd : 0 < δ) (H : BornJoint δ n E)
    (ha : ∀ b, (a b).val = arcMeasure m b) :
    2 * tv (E.p (a true)) (E.p (a false)) ≤ n*taylorE δ m := by
  obtain ⟨B,hB,he⟩ := H
  have := copies_probability n slit_probability
  obtain ⟨g,hg,hg'⟩ := sign_test (E.p (a true)) (E.p (a false))
  obtain ⟨A,hA,hA'⟩ := signed_effect hB g hg
  have h (b : Bool) : ev (E.p (a b)) g =
      ∫ u, A (tensorPlane δ u) (tensorPlane δ u) ∂copies (a b).val n := by
    have := copies_probability n (a b).property
    rw [funext (he _)]
    exact response_ev hB (tensorPlane_continuous δ n) g A hA
  rw [hg',h,h]
  cases n with
  | zero =>
    have h0 : (fun _ : Fin 0 => (a true).val) = (fun _ : Fin 0 => (a false).val) :=
      funext fun i => Fin.elim0 i
    simp only [copies,h0,sub_self,Nat.cast_zero,zero_mul,le_refl]
  | succ n =>
    have := (a true).property
    have := (a false).property
    have hc := tensorPlane_continuous δ (n+1)
    apply (le_abs_self _).trans (hybrid (by fun_prop) ?_)
    intro i u
    obtain ⟨f,hf,he',ht⟩ := tensorPlane_contrast hm hd A hA' i u
    simp only [← he',ha,arc_integral _ _ hf]
    exact ht

theorem slit_valid (H : E ∈ slitJoint δ n) : E.Valid := by
  rcases H with h | ⟨F,h,rfl⟩
  · exact joint_valid h
  · exact valid_repeat (single_valid h) n

theorem slit_tv (hm : 0 < m) (hd : 0 < δ) (H : E ∈ slitJoint δ n)
    (ha : ∀ b, (a b).val = arcMeasure m b) :
    2 * tv (E.p (a true)) (E.p (a false)) ≤ n*taylorE δ m := by
  rcases H with h | ⟨F,h,rfl⟩
  · exact joint_tv hm hd h ha
  · have hv := single_valid h
    calc
      _ ≤ 2 * (n * tv (F.p (a true)) (F.p (a false))) :=
        mul_le_mul_of_nonneg_left (tv_tensor (hv _) (hv _) n) (by norm_num)
      _ = n * (2 * tv (F.p (a true)) (F.p (a false))) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left (single_tv hm hd h ha) (Nat.cast_nonneg _)

theorem joint_necessary (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (hs : succeeds (slitBeta m) (slitJoint δ) τ n) : qLower δ m < n := by
  obtain ⟨a,ha,_,j,_,hj⟩ := hard_sources hm
  obtain ⟨E,hE,hv,g,hg⟩ := hs
  have htv := distinguish (a:=a true) (b:=a false) (sep_sufficient ht hj) hv hg
  have hδ := hd.1
  have h : 1 < n * taylorE δ m := by linarith [slit_tv hm hδ hE ha]
  rw [taylorE, ← mul_div_assoc, lt_div_iff₀ (by positivity),one_mul] at h
  exact (div_lt_iff₀ (by positivity : 0 < (2*δ)^m)).mpr h

end Img.Proofs
