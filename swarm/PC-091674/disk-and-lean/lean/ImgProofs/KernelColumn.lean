import ImgProofs.KernelSignals

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {k m : ℕ} {δ : ℝ} (K : ModeOp k)

def modeRead (δ : ℝ) (v : Vec m) := ∑ i, v i * noiseMoment K δ (degree i)

theorem kernel_small (hd : Width δ) {v : Vec m} (hv : ∑ i, |v i| ≤ 11/10) :
    KernelSignal K (modeRead K δ v) (passColumn δ v) := by
  obtain ⟨a,hv',_,_,_⟩ := tilted_sources hv δ
  have he (l : ℕ) : sourceC (a true) l - sourceC (a false) l =
      arcMean (fun u => packetC v u * chebC l u) := by
    change (∫ u, chebC l u.val ∂(a true).val) - (∫ u, chebC l u.val ∂(a false).val) = _
    rw [hv',hv',tilted_eval hv _ (chebC_cont _),tilted_eval hv _ (chebC_cont _)]
    norm_num; ring
  have hc : cMoment m (a true)-cMoment m (a false) = v := by
    funext i
    exact (he (degree i)).trans (packet_moment _ _)
  have hh (l : ℕ) (hl : m < l) : sourceC (a true) l = sourceC (a false) l := by
    rw [← sub_eq_zero,he,packet_mean _ (chebC_cont l)]
    apply Finset.sum_eq_zero
    intro i _
    have h : degree i ≠ l := by unfold degree; omega
    simp [arc_pair_nat,h]
  have ht (i : ℕ) : passTail m δ (a true) i = passTail m δ (a false) i := by
    apply tsum_congr
    intro r
    rw [hh _ (by omega)]
  have h : passCoord δ (a true) - passCoord δ (a false) = passColumn δ v := by
    funext i
    rw [Pi.sub_apply,coord_split hd _ m,coord_split hd (a false) m,ht,add_sub_add_right_eq_sub,
      add_sub_add_left_eq_sub,← passColumn_sub,hc]
  have hg : modeRead K δ v = allObjects.integral (a true) (signal K δ) -
      allObjects.integral (a false) (signal K δ) := by
    unfold modeRead noiseMoment
    rw [← packet_mean _ (signal_cont _ _)]
    simp only [Mixtures.integral,allObjects,hv',tilted_eval hv _ (signal_cont _ _)]
    norm_num
    ring
  rw [← h,hg]
  exact kernel_difference K hd _ _

theorem kernel_column (hd : Width δ) (v : Vec m) :
    KernelSignal K (modeRead K δ v) (passColumn δ v) := by
  let c := 1+∑ i, |v i|
  have hp : 0 < c := by unfold c; positivity
  let w (i) := v i / c
  have hw : ∑ i, |w i| ≤ 11/10 := by
    simp only [w,abs_div,abs_of_pos hp,← Finset.sum_div]
    rw [div_le_iff₀ hp]
    unfold c
    linarith [Finset.sum_nonneg (s:=Finset.univ) (f:=fun i => |v i|) (fun _ _ => abs_nonneg _)]
  have he : c*modeRead K δ w = modeRead K δ v := by
    simp only [modeRead,w,Finset.mul_sum,← mul_assoc,mul_div_cancel₀ _ hp.ne']
  have hf : (fun l => c*passColumn δ w l) = passColumn δ v := by
    funext l
    simp only [passColumn,w,Finset.mul_sum,mul_left_comm c,mul_div_cancel₀ _ hp.ne']
  rw [← he,← hf]
  exact (kernel_small K hd hw).mul c

theorem kernel_rest (hd : Width δ) (a : Source) (v : Vec m) :
    KernelSignal K (allObjects.integral a (signal K δ) - arcMean (signal K δ) -
      modeRead K δ (cMoment m a + v)) (passRest δ a v) := by
  obtain ⟨b,hb,_⟩ := base_source
  have hh : passCoord δ a - passCoord δ b - passColumn δ (cMoment m a + v) = passRest δ a v := by
    funext l
    rw [Pi.sub_apply,Pi.sub_apply,coord_split hd a m,arc_coord hd b hb,passColumn_add,passRest]
    ring
  have he : arcMean (signal K δ) = allObjects.integral b (signal K δ) := by
    simp only [Mixtures.integral,allObjects,hb,arcMean]
  rw [← hh,he]
  exact (kernel_difference K hd a b).sub (kernel_column K hd _)

end Img.Proofs
