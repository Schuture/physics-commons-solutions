import ImgProofs.ModeReflection
import ImgProofs.KernelDecay

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m : ℕ} {δ : ℝ} {K : ModeOp (6*m)}

theorem cam_two (hd : Width δ) (hm : 0 < m) :
    dCam δ (m+2) ≤ (δ/m)*dCam δ m := by
  have hp : (0:ℝ) < m := by exact_mod_cast hm
  have hδ := hd.1
  apply (cam_next hd (Nat.succ_pos m)).trans
  have h1 : √(δ/(↑(m+1:ℕ):ℝ)) ≤ √(δ/m) := sqrt_le_sqrt
    (div_le_div_of_nonneg_left hδ.le hp (by simp))
  apply (mul_le_mul h1 (cam_next hd hm) (cam_pos hd _).le (sqrt_nonneg _)).trans_eq
  rw [← mul_assoc,← sq,sq_sqrt (by positivity)]

theorem penultimate_shift (hm : 0 < m) (hd : Width δ) (a : Source)
    (t : Fin (m+1)) (ht : degree t = m) :
    |tailShift (m+1) δ a t| ≤ 40*(δ/m) := by
  have h := camH_scale hd _ (tail_column hd a) t
  rw [ht] at h
  apply le_of_mul_le_mul_left _ (cam_pos hd m)
  have hg := (mul_le_mul_of_nonneg_right (cam_le hd m) (abs_nonneg _)).trans h
  exact hg.trans ((mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_left (cam_two hd hm) (by norm_num : (0:ℝ) ≤ 20))
    (by norm_num : (0:ℝ) ≤ 2)).trans_eq (by ring))

theorem modeRead_last (hd : Width δ) (h : feasible m δ K)
    (t : Fin (m+1)) (ht : degree t = m) (v : Vec (m+1)) :
    modeRead K δ v = v t := by
  unfold modeRead
  rw [Finset.sum_eq_single_of_mem t (Finset.mem_univ _)]
  · rw [h.2.2 (degree t) (Nat.succ_pos _) ht.le,ite_eq_left ht,mul_one]
  intro i _ hi
  by_cases he : degree i ≤ m
  · have hn : degree i ≠ m := by
      intro hx
      exact hi (Fin.ext (by unfold degree at hx ht; omega))
    rw [h.2.2 (degree i) (Nat.succ_pos _) he,ite_eq_right hn,mul_zero]
  have he' : degree i = m+1 := by unfold degree at he ⊢; omega
  rw [he',next_moment hd h.2.1,mul_zero]

theorem moment_bias (hm : 0 < m) (hd : Width δ) (h : feasible m δ K) (a : Source) :
    |allObjects.integral a (signal K δ) - arcMean (signal K δ) - sourceC a m| ≤
      40*(δ/m) + √((6*m:ℕ)+1:ℝ) * opNorm K * (840*bigS δ (m+2)) := by
  let t : Fin (m+1) := ⟨m-1,by omega⟩
  have ht : degree t = m := Nat.sub_add_cancel hm
  have hc := kernel_geometric (kernel_rest K hd a (tailShift (m+1) δ a)) hd
    (by norm_num : (0:ℝ) ≤ 140) (n:=m+2)
    (fun _ hl hn => rest_cancel hd a hl (by omega)) (fun _ _ => rest_bound hd a _ _)
  have he : cMoment (m+1) a t = sourceC a m := by
    change sourceC a (degree t) = _
    rw [ht]
  rw [modeRead_last hd h t ht,Pi.add_apply,he,← sub_sub] at hc
  have hs := penultimate_shift hm hd a t ht
  rw [abs_le] at hc hs ⊢
  constructor <;> linarith only [hs,hc]

theorem point_moment_bias (hm : 0 < m) (hd : Width δ) (h : feasible m δ K) (u : Point) :
    |signal K δ u.val - arcMean (signal K δ) - chebC m u.val| ≤
      40*(δ/m) + √((6*m:ℕ)+1:ℝ) * opNorm K * (840*bigS δ (m+2)) := by
  let a : Source := ⟨Measure.dirac u,inferInstance⟩
  simpa only [a,sourceC,Mixtures.integral,allObjects,integral_dirac] using moment_bias hm hd h a

end Img.Proofs
