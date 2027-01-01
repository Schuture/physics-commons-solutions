import ImgProofs.KernelTail

noncomputable section
namespace Img.Proofs.DualRow
open Real
variable {k : ℕ} {δ : ℝ} {j : Fin (k+1)} (D : DualRow δ j)

def e (r : ℕ) := D.projection (j.val+2*r) * chebΛ (j.val+2*r)^2 / chebΛ j^2

theorem main_e (hd : Width δ) : D.e 0 = 1 := by
  have hp := zero_lt_one.trans_le (chebΛ_bounds j).1
  simp [e,D.projection_le hd le_rfl,hp.ne']

theorem corr_eq (hd : Width δ) (r : ℕ) :
    corrSize j D.e r = |D.projection (j.val+2*r)| := by
  by_cases h : r=0
  · subst r
    simp [corrSize,D.main_e hd,D.projection_le hd le_rfl]
  have hs : chebΛ (j.val+2*r)^2 = 2 := by
    rw [chebΛ,ite_eq_right (by omega),sq_sqrt (by norm_num)]
  by_cases hj : j.val = 0
  · rw [corrSize,ite_eq_left ⟨hj,Nat.pos_of_ne_zero h⟩,e,hs]
    simp [chebΛ,hj,abs_mul]
  · have he : chebΛ j ^ 2 = 2 := by rw [chebΛ,ite_eq_right hj,sq_sqrt (by norm_num)]
    rw [corrSize,ite_eq_right (by simp [hj]),e,hs,he,mul_div_cancel_right₀ _ (by norm_num)]

theorem first_sum (hd : Width δ) (N : ℕ) :
    ∑ r ∈ Finset.range N, ((r:ℝ)+1)*corrSize j D.e (r+1) ≤ 1/10 := by
  let f (i : Fin (k+1)) := |D.b i| * kTail δ i j N
  have hs : ∑ r ∈ Finset.range N, ((r:ℝ)+1)*corrSize j D.e (r+1) ≤ ∑ i, f i := by
    simp only [f,kTail,Finset.mul_sum]
    rw [Finset.sum_comm (s:=Finset.univ)]
    apply Finset.sum_le_sum
    intro r _
    rw [D.corr_eq hd,projection]
    apply (mul_le_mul_of_nonneg_left (Finset.abs_sum_le_sum_abs _ _) (by positivity)).trans
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    rw [abs_mul,mul_left_comm]
  have h1 : ∑ i ∈ Finset.univ.filter (fun i => i ≤ j), f i ≤ D.mass * ((176/175)/14) := by
    have ht : ∑ i ∈ Finset.univ.filter (fun i => i ≤ j), |D.b i| ≤ D.mass :=
      Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) (fun _ _ _ => abs_nonneg _)
    apply le_trans _ (mul_le_mul_of_nonneg_right ht (by norm_num : (0:ℝ) ≤ 176/175/14))
    rw [Finset.sum_mul]
    apply Finset.sum_le_sum
    intro i hi
    exact mul_le_mul_of_nonneg_left (tail_low hd (Finset.mem_filter.mp hi).2 N) (abs_nonneg _)
  have h2 : ∑ i ∈ Finset.univ.filter (fun i => j < i), f i ≤
      5/2*((9/20*D.mass)*(1/128)/(1-1/128)) := by
    apply le_trans _ (mul_le_mul_of_nonneg_left (D.b_weighted hd) (by norm_num : (0:ℝ) ≤ 5/2))
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i hi
    by_cases he : i.val%2=j.val%2
    · have h := (Finset.mem_filter.mp hi).2
      have hg : i.val = j.val + 2*modeGap j i := by unfold modeGap; omega
      have hh := tail_high hd (modeGap j i) j.val N
      rw [← hg] at hh
      exact (mul_le_mul_of_nonneg_left hh (abs_nonneg _)).trans_eq (by ring)
    simp [f,D.b_parity i he]
  rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun i => i ≤ j)] at hs
  simp only [not_le] at hs
  apply (hs.trans (add_le_add h1 h2)).trans
  norm_num
  linarith only [D.mass_bound hd]

theorem corrections (hd : Width δ) : Corrections j D.e := by
  refine ⟨D.main_e hd,?_,?_⟩
  · intro N
    rw [Finset.sum_range_succ']
    have hb := (Finset.sum_le_sum (s:=Finset.range N) (fun r _ =>
      le_mul_of_one_le_left (corr_nn j D.e (r+1)) (by simp : 1 ≤ (r:ℝ)+1))).trans (D.first_sum hd N)
    simpa [corrSize,D.main_e hd] using
      (show (∑ r ∈ Finset.range N, corrSize j D.e (r+1))+1 ≤ 11/10 by linarith)
  · intro N
    rw [Finset.sum_range_succ']
    simp only [Nat.cast_succ,Nat.cast_zero,zero_mul,add_zero]
    exact (D.first_sum hd N).trans (by norm_num)

end Img.Proofs.DualRow
