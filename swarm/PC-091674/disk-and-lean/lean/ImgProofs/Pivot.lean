import ImgDefs.PhysicalCost
import ImgProofs.SectionSum

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ C : ℝ}

theorem last_ratio (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C)
    {x : Vec m} (hx : x S.t = 1) (hr : aNorm δ x = slitRadius m δ)
    (hm : sectionThreshold C ≤ √m) :
    1 ≤ 2*C * (bigS δ m * |act S.H x S.t|) := by
  have h₀ := top_idx S
  have hp := (slit_r_range S hd hC).1
  let z := ∑ j ∈ Finset.univ.erase S.t, S.H S.t j * x j
  have hz : bigS δ m * |z| ≤ C * (32480*C^2/√m) := by
    have h := section_sum_entry S hd hC x S.t (Finset.univ.erase S.t)
    rw [df_top hd _ S.top,mul_one] at h
    have hh := section_off S hd hC x
    rw [hr,div_self hp.ne',mul_one] at hh
    exact h.trans (mul_le_mul_of_nonneg_left hh hC.le)
  have he : act S.H x S.t = z + S.H S.t S.t := by
    rw [act,dot,← Finset.sum_erase_add _ _ (Finset.mem_univ S.t),hx,mul_one]
  have ha : |S.H S.t S.t| ≤ |act S.H x S.t| + |z| := by
    have ha := abs_sub (act S.H x S.t) z
    rw [he,add_sub_cancel_left] at ha
    rw [he]
    exact ha
  have ht : C * (C * (32480*C^2/√m)) ≤ 1/2 := by
    rw [← mul_div_assoc,← mul_div_assoc,div_le_iff₀ (by positivity)]
    unfold sectionThreshold at hm
    nlinarith only [hm,sq_nonneg C,pow_nonneg hC.le 4]
  have ht' := (mul_le_mul_of_nonneg_left hz hC.le).trans ht
  have hi := S.pivot.trans (mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_left ha (S_pos hd m).le) hC.le)
  linarith

theorem section_small (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C)
    {x : Vec m} (hr : aNorm δ x = slitRadius m δ)
    (hp : 1 ≤ 2*C * (bigS δ m * |act S.H x S.t|)) (i : Fin m) :
    |unitLast (act S.H x) S.t i| ≤ 2*C^2*(32480*C^2+1)*dFrac δ i := by
  have hs := S_pos hd m
  have hn := (slit_r_range S hd hC).1
  have hi := df_pos hd i
  have ht : 0 < |act S.H x S.t| :=
    pos_of_mul_pos_right (pos_of_mul_pos_right (lt_of_lt_of_le zero_lt_one hp)
      (by positivity)) hs.le
  rw [unitLast,abs_div,div_le_iff₀ ht]
  have he := section_vector S hd hC x i
  rw [hr] at he
  apply he.trans
  have hh : 1/bigS δ m ≤ 2*C * |act S.H x S.t| := by
    rw [div_le_iff₀ hs,mul_assoc,mul_comm |act S.H x S.t|]
    exact hp
  exact le_trans (le_of_eq (show _ = C*(32480*C^2+1)*dFrac δ i*(1/bigS δ m) by field_simp))
    ((mul_le_mul_of_nonneg_left hh (by positivity :
      0 ≤ C*(32480*C^2+1)*dFrac δ i)).trans_eq (by ring))

theorem section_fracs (hd : Width δ) (t : Fin m) (ht : degree t = m) :
    ∑ i ∈ Finset.univ.erase t, dFrac δ i ≤ 4/√m := by
  have hm := Nat.zero_lt_of_lt t.isLt
  have hδ := hd.1
  have h (i) (hi : i ∈ Finset.univ.erase t) :
      dFrac δ i ≤ (2/√m)*(1/2:ℝ)^gap i := by
    have hne : i.val ≠ t.val := fun e => (Finset.mem_erase.mp hi).1 (Fin.ext e)
    apply (df_strict hd i (by unfold degree at *; omega)).trans
    rw [sqrt_div hd.1.le,← mul_div_assoc]
    have hl : √δ ≤ 1 := sqrt_le_iff.mpr ⟨by norm_num, by linarith [hd.2]⟩
    exact mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right
      (by linarith) (by positivity)) (by positivity)
  apply (Finset.sum_le_sum h).trans
  apply (Finset.sum_le_sum_of_subset_of_nonneg
    (Finset.erase_subset t Finset.univ) (fun _ _ _ => by positivity)).trans
  rw [← Finset.mul_sum]
  exact (mul_le_mul_of_nonneg_left (geom_sum_half m) (by positivity :
    0 ≤ 2/√m)).trans_eq (by ring)

theorem unit_last_tail (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C)
    {x : Vec m} (hr : aNorm δ x = slitRadius m δ)
    (hp : 1 ≤ 2*C * (bigS δ m * |act S.H x S.t|))
    (hm : sectionThreshold C ≤ √m) :
    ∑ i ∈ Finset.univ.erase S.t, |unitLast (act S.H x) S.t i| ≤ 1/20 := by
  apply (Finset.sum_le_sum (fun i _ => section_small S hd hC hr hp i)).trans
  rw [← Finset.mul_sum]
  apply (mul_le_mul_of_nonneg_left (section_fracs hd S.t S.top) (by positivity :
    0 ≤ 2*C^2*(32480*C^2+1))).trans
  have h := top_idx S
  rw [← mul_div_assoc,div_le_iff₀ (by positivity)]
  unfold sectionThreshold at hm
  linarith

theorem last_packet {v : Vec m} (t : Fin m) (ht : v t = 1)
    (he : ∑ i ∈ Finset.univ.erase t, |v i| ≤ 1/20) :
    (∑ i, |v i|) ≤ 11/10 ∧ 9/10 ≤ dot (thetaC m t) v := by
  have h : |∑ i ∈ Finset.univ.erase t, thetaC m t i * v i| ≤ 1/10 := by
    apply (Finset.abs_sum_le_sum_abs _ _).trans
    apply le_trans _ (show 2*(1/20:ℝ) ≤ 1/10 by norm_num)
    apply le_trans _ (mul_le_mul_of_nonneg_left he (by norm_num : (0:ℝ) ≤ 2))
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun i _ => by
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_right (thetaC_size i t) (abs_nonneg _)
  constructor
  · rw [← Finset.sum_erase_add _ _ (Finset.mem_univ t),ht,abs_one]
    linarith
  rw [dot,← Finset.sum_erase_add _ _ (Finset.mem_univ t),ht,mul_one]
  linarith [thetaC_diag t,abs_le.mp h]

end Img.Proofs
