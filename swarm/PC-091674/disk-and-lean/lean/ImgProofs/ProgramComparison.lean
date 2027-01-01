import ImgProofs.ProgramSandwich
import ImgProofs.MomentBias

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ}

abbrev slitT (m : ℕ) (δ z : ℝ) := optimum (slitProgram m δ) z

theorem slitT_pos (hm : 0 < m) (hd : Width δ) (z : ℝ) : 0 < slitT m δ z :=
  pos_of_mul_pos_right ((one_div_pos.mpr (q_pos hd m)).trans_le
    (program_sandwich hm hd z).1) balance_pos.le

theorem near_program (hm : 0 < m) (hd : Width δ) (z : ℝ) :
    ∃ K, feasible m δ K ∧ shotNorm K δ ≤ 2*slitT m δ z ∧
      √z * opNorm K ≤ 2*slitT m δ z := by
  by_contra! h
  have hn : (Set.range (objective (slitProgram m δ) z)).Nonempty := by
    obtain ⟨K,hK,_⟩ := balanced_feasible hm hd
    exact ⟨_,⟨K,hK⟩,rfl⟩
  have hl : 2*slitT m δ z ≤ slitT m δ z := by
    refine le_csInf hn ?_
    rintro _ ⟨a,rfl⟩
    by_cases ha : shotNorm a.val δ ≤ 2*slitT m δ z
    · exact ((h _ a.property ha).le.trans (le_max_right _ _))
    exact (le_of_not_ge ha).trans (le_max_left _ _)
  linarith [slitT_pos hm hd z]

theorem split_root (hm : 0 < m) (hd : Width δ) :
    bigS δ m ≤ 2 * √m * (qScale δ m * scale δ (m/2)) := by
  have h := (split_rates hd hm).1
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have hs := S_pos hd m
  rw [div_pow,← mul_div_assoc,le_div_iff₀ (by positivity)] at h
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow,mul_pow,sq_sqrt (by positivity)]
  linarith only [h]

theorem slitT_camera (hm : 0 < m) (hd : Width δ) (z : ℝ) :
    √z / (m*(qScale δ m * scale δ (m/2))) ≤ 56000 * slitT m δ z := by
  obtain ⟨K,hK,_,h⟩ := near_program hm hd z
  have H := camera_observable hm hd hK
  have ho : 0 ≤ opNorm K := norm_nonneg _
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have hk := H.trans (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left (split_root hm hd) (by positivity : (0:ℝ) ≤ 14000 * √m)) ho)
  have hx := mul_le_mul_of_nonneg_left hk (sqrt_nonneg z)
  have he : √(m:ℝ) * √m = m := Real.mul_self_sqrt (by positivity)
  rw [div_le_iff₀ (by positivity)]
  have hh := mul_le_mul_of_nonneg_right h (by positivity :
    (0:ℝ) ≤ 28000*(m*(qScale δ m * scale δ (m/2))))
  have hh' := congrArg (fun t : ℝ => 28000 * t * (qScale δ m * scale δ (m/2)) * (√z * opNorm K)) he
  linarith only [hx,hh,hh']

theorem program_last (hm : 0 < m) (hd : Width δ) (z : ℝ) :
    ∃ K, feasible m δ K ∧ shotNorm K δ ≤ 10^32 * slitT m δ z ∧
      √z * opNorm K ≤ 10^32 * slitT m δ z ∧
      opNorm K ≤ 10^22 / (qScale δ m * scale δ (m/2)) := by
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have ht := slitT_pos hm hd z
  rcases le_or_gt (√z) (scale δ (m/2)) with h|h
  · obtain ⟨K,hK,h1,h2⟩ := balanced_feasible hm hd
    have hu : √2 ≤ (2:ℝ) := by rw [sqrt_le_iff]; norm_num
    have hr : 1/qScale δ m ≤ balanceCost * slitT m δ z := (program_sandwich hm hd z).1
    have hh : √2/qScale δ m ≤ 2*balanceCost*slitT m δ z :=
      (div_le_div_of_nonneg_right hu hq.le).trans (by simp only [div_eq_mul_inv] at hr ⊢; linarith)
    unfold balanceCost at hh
    refine ⟨K,hK,h1.trans (by linarith only [ht,hh]),?_,h2.trans ?_⟩
    · have ho : 0 ≤ opNorm K := norm_nonneg _
      apply (mul_le_mul h h2 ho hl.le).trans
      rw [mul_left_comm,mul_div_cancel₀ _ hl.ne']
      linarith only [ht,hh]
    field_simp
    linarith
  obtain ⟨K,hK,h1,h2⟩ := near_program hm hd z
  refine ⟨K,hK,h1.trans (by linarith only [ht]),h2.trans (by linarith only [ht]),?_⟩
  have hu : slitT m δ z ≤ balanceCost * balancedScale δ z m := (program_sandwich hm hd z).2
  apply le_of_mul_le_mul_left _ (hl.trans h)
  apply h2.trans
  apply (mul_le_mul_of_nonneg_left hu (by norm_num : (0:ℝ) ≤ 2)).trans
  unfold balanceCost balancedScale
  field_simp
  linarith

end Img.Proofs
