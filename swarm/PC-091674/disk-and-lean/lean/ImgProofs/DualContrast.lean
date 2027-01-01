import ImgProofs.DualSize

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ}

theorem dual_tail (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (D : DualContrast m δ z)
    {t : Fin m} (ht : degree t = m) :
    ∑ i ∈ Finset.univ.erase t, |D.h i| ≤ 10^31/m := by
  have hp : (0:ℝ) < m := by exact_mod_cast hm
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have hh (i : Fin m) (hi : i ≠ t) : |D.h i| ≤ 10^30/m * (3/4:ℝ)^gap i := by
    by_cases he : degree i%2 = m%2
    · have h1 : degree i < m := by
        unfold degree at ht ⊢
        have := Fin.ext_iff.not.mp hi
        omega
      have h2 : i.val%2 = t.val%2 := by unfold degree at he ht; omega
      have hs := gap_product hd i t h1 h2
      have h3 : degree t/2 = m/2 := by rw [ht]
      rw [h3,← mul_assoc (m:ℝ),← mul_assoc (8*_)] at hs
      have hg := le_of_mul_le_mul_right hs hl
      have hu := dual_scaled hm hd hz D i
      rw [scaled,abs_mul,abs_of_pos (scale_pos hd.1 _)] at hu
      rw [div_mul_eq_mul_div,le_div_iff₀ hp]
      apply le_of_mul_le_mul_left _ hq
      have hw := mul_le_mul_of_nonneg_right hg (abs_nonneg (D.h i))
      have hv := mul_le_mul_of_nonneg_left hu (by positivity : (0:ℝ) ≤ 8*(1/2:ℝ)^gap i)
      have hy := pow_le_pow_left₀ (by norm_num) (by norm_num : (1/2:ℝ) ≤ 3/4) (gap i)
      linarith only [hw,hv,mul_le_mul_of_nonneg_left hy hq.le,
        show 0 ≤ qScale δ m*(3/4:ℝ)^gap i by positivity]
    rw [D.parity _ he,abs_zero]; positivity
  apply (Finset.sum_le_sum fun i hi => hh i (Finset.mem_erase.mp hi).1).trans
  rw [← Finset.mul_sum]
  have hs := (Finset.sum_le_sum_of_subset_of_nonneg (Finset.erase_subset t Finset.univ)
    (fun i _ _ => by positivity)).trans (geometric_gaps m)
  apply (mul_le_mul_of_nonneg_left hs (by positivity : (0:ℝ) ≤ 10^30/m)).trans
  field_simp
  norm_num

theorem small_dual (hm : 0 < m) (hd : Width δ) (hz : 0 < z) :
    ∃ D : DualContrast m δ z, ∀ t : Fin m, degree t = m →
      ∑ i ∈ Finset.univ.erase t, |D.h i| ≤ 10^31/m := by
  obtain ⟨D⟩ := slit_dual hm hd hz
  exact ⟨D,fun _ ht => dual_tail hm hd hz.le D ht⟩

theorem dual_gap (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 ≤ z)
    (D : DualContrast m δ z) (t : Fin m) (ht : degree t = m) :
    (∑ i, |D.h i| ≤ 11/10) ∧ 98/100 ≤ dot (thetaC m t) D.h := by
  have hp : (0:ℝ) < m := by linarith
  have h := (dual_tail (by exact_mod_cast hp) hd hz D ht).trans
    (show (10:ℝ)^31/m ≤ 1/100 from (div_le_iff₀ hp).mpr (by linarith only [hm]))
  have hg : |∑ i ∈ Finset.univ.erase t, thetaC m t i * D.h i| ≤ 2*(1/100) := by
    apply (Finset.abs_sum_le_sum_abs _ _).trans
    apply le_trans _ (mul_le_mul_of_nonneg_left h (by norm_num : (0:ℝ) ≤ 2))
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_right (thetaC_size _ _) (abs_nonneg _)
  constructor
  · rw [← Finset.sum_erase_add _ _ (Finset.mem_univ t),D.last t ht,abs_one]
    linarith
  rw [dot,← Finset.sum_erase_add _ _ (Finset.mem_univ t),D.last t ht,mul_one]
  linarith only [(abs_le.mp hg).1,thetaC_diag t]

end Img.Proofs
