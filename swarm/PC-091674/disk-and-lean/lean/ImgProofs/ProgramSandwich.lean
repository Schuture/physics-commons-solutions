import ImgProofs.ExactAssembly
import ImgProofs.SlitProgram
import ImgProofs.DarkBalance

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z η τ : ℝ}

theorem balance_one : 1 ≤ balanceCost := by norm_num [balanceCost]
theorem balance_pos : 0 < balanceCost := zero_lt_one.trans_le balance_one

theorem shot_comparison : shotConstant ≤ balanceCost := by
  unfold shotConstant balanceCost
  rw [mul_comm,← le_div_iff₀ (by norm_num : (0:ℝ) < 4),sqrt_le_iff]
  norm_num [purCost]

theorem program_sandwich (hm : 0 < m) (hd : Width δ) (z : ℝ) :
    1 / qScale δ m ≤ balanceCost * optimum (slitProgram m δ) z ∧
    optimum (slitProgram m δ) z ≤ balanceCost * balancedScale δ z m := by
  obtain ⟨K,hK,h1,h2⟩ := balanced_feasible hm hd
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have hc := balance_pos
  let a : (slitProgram m δ).K := ⟨K,hK⟩
  have ht (b : (slitProgram m δ).K) :
      1/qScale δ m / balanceCost ≤ objective (slitProgram m δ) z b := by
    obtain ⟨hs,_,hb⟩ := (show feasible m δ b.val from b.property)
    have he := shot_lower hm hd hs (by rw [hb m hm le_rfl,ite_eq_left rfl])
    apply le_trans _ (le_max_left _ _)
    rw [div_le_iff₀ hc,div_le_iff₀ hq]
    exact he.trans ((mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right shot_comparison hq.le)
      (shot_nn b.val δ)).trans_eq (by change _ = shotNorm b.val δ * _ * _; ring))
  have hlo : 1/qScale δ m / balanceCost ≤ optimum (slitProgram m δ) z :=
    le_csInf ⟨_,a,rfl⟩ (by rintro _ ⟨b,rfl⟩; exact ht b)
  refine ⟨by simpa only [mul_comm balanceCost] using (div_le_iff₀ hc).mp hlo,?_⟩
  have hb : BddBelow (Set.range (objective (slitProgram m δ) z)) :=
    ⟨_,by rintro _ ⟨b,rfl⟩; exact ht b⟩
  apply (csInf_le hb (Set.mem_range_self a)).trans
  have hs : √2 ≤ (2:ℝ) := by rw [sqrt_le_iff]; norm_num
  have hi : 0 ≤ √z / scale δ (m/2) / qScale δ m := by positivity
  have ho : 0 < 1 / qScale δ m := by positivity
  apply max_le
  · apply h1.trans
    have h := div_le_div_of_nonneg_right hs hq.le
    unfold balanceCost balancedScale
    simp only [div_eq_mul_inv] at hi ho h ⊢
    linarith only [hi,ho,h]
  apply (mul_le_mul_of_nonneg_left h2 (sqrt_nonneg z)).trans
  have h := mul_le_mul_of_nonneg_right hs hi
  unfold balanceCost balancedScale
  simp only [div_eq_mul_inv] at hi ho h ⊢
  linarith only [hi,ho,h]

theorem cutoff_scale (hd : Width δ) (hm : 0 < m) (hz : 0 ≤ z)
    (hl : z ≤ scale δ (m/2)^2) :
    qRate δ m ≤ noiseRate δ z m ∧ noiseRate δ z m ≤ 2*qRate δ m ∧
      1 / qScale δ m ≤ programScale δ z m ∧ programScale δ z m ≤ 2 / qScale δ m := by
  have hq := q_pos hd m
  have hS := S_pos hd m
  have hp : 0 ≤ penalty δ z m := by unfold penalty; positivity
  have hu := (penalty_bounds hd hz m).1.trans ((div_le_one
    (sq_pos_of_pos (scale_pos hd.1 _))).mpr hl)
  have hr : 0 < qRate δ m := by unfold qRate; positivity
  have hr' : noiseRate δ z m ≤ 2*qRate δ m := by
    unfold noiseRate
    linarith only [mul_le_mul_of_nonneg_left hu hr.le]
  refine ⟨le_mul_of_one_le_right hr.le (by linarith),hr',
    le_add_of_nonneg_right (by positivity),?_⟩
  apply le_of_sq_le_sq _ (by positivity)
  exact (programScale_sq hd hz hm).2.trans ((mul_le_mul_of_nonneg_left hr'
    (by norm_num : (0:ℝ) ≤ 2)).trans_eq (by unfold qRate; ring))

end Img.Proofs
