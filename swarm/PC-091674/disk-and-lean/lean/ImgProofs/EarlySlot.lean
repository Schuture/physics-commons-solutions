import ImgProofs.LastSlot
import ImgProofs.GapProduct

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ}

theorem early_slot (hm : 0 < m) (hd : Width δ) (z : ℝ) (i : Fin m) (hi : degree i < m) :
    Nonempty (NoiseSlot δ z i) := by
  obtain ⟨S⟩ := balanced_signals hd m
  let N := harmonic_network S.N hd (by norm_num)
  obtain ⟨A,hA,hR⟩ := stable_inverse N.net.rows
  have hr : rowBound A 4 := fun i => (hR i).trans (by norm_num)
  have hp := inverse_parity N.net.parity hA
  have hs := scale_pos hd.1 (mode i)
  have ht := slitT_pos hm hd z
  let c := 1/scale δ (mode i)
  let b := act A N.net.baseline i / scale δ (mode i)
  refine ⟨⟨assembly S A i c,assembly_symm _ _ _ _,?_,?_,b,?_⟩⟩
  · apply (assembly_shot S hr i (by unfold c; positivity)).trans
    apply (mul_le_mul_of_nonneg_right (inv_scale_ratio hd i)
      (by norm_num : (0:ℝ) ≤ 8*90^3)).trans
    have h : 1/qScale δ m ≤ balanceCost*slitT m δ z := (program_sandwich hm hd z).1
    have g : (4/qScale δ m)*(8*90^3) ≤ 10^32 * slitT m δ z := by
      unfold balanceCost at h
      simp only [div_eq_mul_inv] at h ⊢
      linarith only [ht,h]
    rw [mul_right_comm]
    exact mul_le_mul_of_nonneg_right g (by positivity)
  · apply (mul_le_mul_of_nonneg_left (early_op S hd hr hp i hi) (sqrt_nonneg z)).trans
    rw [← mul_assoc]
    apply mul_le_mul_of_nonneg_right _ (by positivity)
    have h := slitT_camera hm hd z
    simp only [div_eq_mul_inv] at h ⊢
    linarith only [h,ht]
  intro u
  have he := solved_error hA hr hp hd (show (0:ℝ) ≤ 90 by norm_num) (N.truncation u) i
  rw [assembly_signal]
  simp only [S.mean]
  have hr' : c * act A (idealPort δ S.N.ell (S.N.h u)) i - b =
      act A (idealPort δ N.ell (N.h u) - N.net.baseline) i / scale δ (mode i) := by
    rw [act_sub,Pi.sub_apply,sub_div]
    unfold c b
    change 1/scale δ (mode i) * act A (idealPort δ N.ell (N.h u)) i - _ = _
    ring
  rw [hr']
  apply he.trans
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  rw [← mul_div_assoc]
  exact div_le_div_of_nonneg_right (by linarith [hd.2]) (Nat.cast_nonneg _)

theorem noise_slots (hm : 0 < m) (hd : Width δ) (z : ℝ) :
    Nonempty (∀ i : Fin m, NoiseSlot δ z i) := by
  refine ⟨fun i => Classical.choice ?_⟩
  rcases (show degree i ≤ m from i.isLt).eq_or_lt with he|he
  · exact last_slot hm hd z _ he
  exact early_slot hm hd z _ he

end Img.Proofs
