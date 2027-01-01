import ImgProofs.KernelColumn
import ImgProofs.PassResidual

noncomputable section
namespace Img.Proofs
open Real
variable {m n k : ℕ} {K : ModeOp k} {δ r b : ℝ} {x : ℕ → ℝ}

theorem kernel_geometric (H : KernelSignal K r x) (hd : Width δ) (hb : 0 ≤ b)
    (hz : ∀ l : ℕ, 0 < l → l < n → x l = 0)
    (hx : ∀ l ≥ n, |x l| ≤ b*dCam δ n*dCam δ l) :
    |r| ≤ √((k:ℝ)+1)*opNorm K*(6*b*bigS δ n) := by
  have hs := S_pos hd n
  have hn := cam_pos hd n
  apply H.limit (by positivity)
  intro z
  have h (l : ℕ) : |‖centerWave x z (l+n)‖| ≤ (3*b*bigS δ n)*(1/2:ℝ)^l := by
    rw [abs_of_nonneg (norm_nonneg _),centerWave,norm_mul,color_norm,one_mul,Complex.norm_real,
      norm_eq_abs,abs_mul]
    have hf : |centeredC (l+n) z| ≤ 3 := (abs_sub _ _).trans
      (by linarith only [chebC_abs (l+n) z,chebC_abs (l+n) 0])
    have hc := cam_geo hd (show n ≤ l+n by omega)
    rw [Nat.add_sub_cancel] at hc
    exact (mul_le_mul ((hx _ (by omega)).trans (mul_le_mul_of_nonneg_left hc (by positivity)))
      hf (abs_nonneg _) (by positivity)).trans_eq (by rw [← cam_sq hd]; ring)
  have he : ∑ l ∈ Finset.range n, centerWave x z l = 0 := by
    apply Finset.sum_eq_zero
    intro l hl
    rcases Nat.eq_zero_or_pos l with h0|h0
    · simp [h0,centerWave,centeredC,chebC]
    simp [centerWave,hz l h0 (Finset.mem_range.mp hl)]
  obtain ⟨ha,ha'⟩ := geom_dom (by norm_num) (by norm_num) h
  rw [← (H.decay.center z).sum_add_tsum_nat_add n,he,zero_add]
  apply (norm_tsum_le_tsum_norm ha).trans
  exact (le_abs_self _).trans (ha'.trans_eq (by ring))

theorem camera_observable (hm : 0 < m) (hd : Width δ) {K : ModeOp (6*m)}
    (h : feasible m δ K) : 1 ≤ 14000 * √m * bigS δ m * opNorm K := by
  let t : Fin m := ⟨m-1,by omega⟩
  have ht : degree t = m := Nat.sub_add_cancel hm
  let x : Vec m := fun i => if i=t then bigS δ m else 0
  let w := act (camH m δ) x
  have hp := cam_pos hd m
  have hs := S_pos hd m
  have hx (i : Fin m) : |x i| ≤ dCam δ m * normCam δ (degree i) := by
    by_cases h : i=t
    · subst i
      rw [show x t = bigS δ m from ite_eq_left rfl,abs_of_pos hs,ht,← cam_sq hd,sq]
      exact mul_le_mul_of_nonneg_left (cam_le hd m) hp.le
    have hi := normCam_pos hd (degree i)
    simp only [x,ite_eq_right h,abs_zero]
    positivity
  have hz (l : ℕ) (hl : 0 < l) (hl' : l < m) : passColumn δ w l = 0 := by
    let i : Fin m := ⟨l-1,by omega⟩
    have hi : degree i = l := Nat.sub_add_cancel hl
    rw [← hi]
    exact (camH_apply hd x i).trans (ite_eq_right (show i ≠ t from fun e => by
      have := congrArg degree e; omega))
  have hl := kernel_geometric (kernel_column K hd w) hd (by norm_num : (0:ℝ) ≤ 6) hz
    (fun l _ => pass_extend hd x hx hp.le l)
  have he : modeRead K δ w = camH m δ t t * bigS δ m := by
    have he' (i : Fin m) : noiseMoment K δ (degree i) = if i=t then 1 else 0 := by
      have hh : degree i = m ↔ i = t := by unfold degree at ht ⊢; rw [Fin.ext_iff]; omega
      simp only [h.2.2 (degree i) (Nat.succ_pos _) i.isLt,hh]
    simp [modeRead,he',w,act,dot,x]
  rw [he,abs_mul,abs_of_pos hs] at hl
  have hk : √((6*m:ℕ)+1:ℝ) ≤ 3 * √(m:ℝ) := by
    rw [sqrt_le_iff,mul_pow,sq_sqrt (by positivity)]
    push_cast
    exact ⟨by positivity,by linarith [show (1:ℝ) ≤ m by exact_mod_cast hm]⟩
  have ho : 0 ≤ opNorm K := norm_nonneg _
  have hc := camH_pivot hd t ht
  have hu := mul_le_mul_of_nonneg_right hk (mul_nonneg ho hs.le)
  have hv : 0 ≤ √(m:ℝ)*opNorm K*bigS δ m := by positivity
  linarith only [hu,hv,hc,hl]

end Img.Proofs
