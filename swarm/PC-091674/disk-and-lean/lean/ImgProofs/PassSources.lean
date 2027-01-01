import ImgProofs.BandSignal

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m : ℕ} {δ : ℝ}

theorem coord_split (hd : Width δ) (a : Source) (m i : ℕ) :
    passCoord δ a i = passEntry δ i 0 + passColumn δ (cMoment m a) i + passTail m δ a i := by
  have := a.property
  have hz : sourceC a 0 = 1 := by
    change (∫ u, chebC 0 u.val ∂a.val) = 1
    simp [chebC]
  rw [passCoord,← (passCoord_bound hd a i).1.sum_add_tsum_nat_add (m+1),
    Finset.sum_range_succ',hz,mul_one,add_comm _ (passEntry _ _ _)]
  congr 1
  · rw [← Fin.sum_univ_eq_sum_range (fun j => passEntry δ i (j+1) * sourceC a (j+1))]; rfl
  · apply tsum_congr
    intro j
    rw [Nat.add_comm j]

theorem passColumn_sub (δ : ℝ) (x y : Vec m) (i : ℕ) :
    passColumn δ (x-y) i = passColumn δ x i - passColumn δ y i := by
  simp [passColumn,mul_sub,Finset.sum_sub_distrib]

theorem passColumn_add (δ : ℝ) (x y : Vec m) (i : ℕ) :
    passColumn δ (x+y) i = passColumn δ x i + passColumn δ y i := by
  simp [passColumn,mul_add,Finset.sum_add_distrib]

theorem small_packet_band (hd : Width δ) {v : Vec m} (hv : ∑ i, |v i| ≤ 11/10) :
    BandSignal δ (synthesis δ v) (passColumn δ v) := by
  obtain ⟨a,hv',_,hs,_⟩ := tilted_sources hv δ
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
  rw [← h,← funext hs]
  exact source_difference hd _ _

theorem column_band (hd : Width δ) (v : Vec m) :
    BandSignal δ (synthesis δ v) (passColumn δ v) := by
  let c := 1+∑ i, |v i|
  have hp : 0 < c := by unfold c; positivity
  let w (i) := v i / c
  have hw : ∑ i, |w i| ≤ 11/10 := by
    simp only [w,abs_div,abs_of_pos hp,← Finset.sum_div]
    rw [div_le_iff₀ hp]
    unfold c
    linarith [Finset.sum_nonneg (s:=Finset.univ) (f:=fun i => |v i|) (fun _ _ => abs_nonneg _)]
  have he : (fun x => c*synthesis δ w x) = synthesis δ v := by
    funext x
    simp only [synthesis,w,Finset.mul_sum,← mul_assoc,mul_div_cancel₀ _ hp.ne']
  have hf : (fun l => c*passColumn δ w l) = passColumn δ v := by
    funext l
    simp only [passColumn,w,Finset.mul_sum,mul_left_comm c,mul_div_cancel₀ _ hp.ne']
  rw [← he,← hf]
  exact (small_packet_band hd hw).mul c

theorem arc_coord (hd : Width δ) (a : Source) (ha : a.val = arcsine) (l : ℕ) :
    passCoord δ a l = passEntry δ l 0 := by
  have hz (i : ℕ) (hi : 0 < i) : sourceC a i = 0 := by
    change (∫ u, chebC i u.val ∂a.val) = 0
    rw [ha]; exact arc_C hi
  rw [coord_split hd _ 0]
  have hh (r : ℕ) := hz (0+1+r) (by omega)
  simp only [passColumn,passTail,hh,mul_zero,Finset.univ_eq_empty,Finset.sum_empty,add_zero,tsum_zero]

theorem rest_band (hd : Width δ) (a : Source) (v : Vec m) :
    BandSignal δ (remainder δ a v) (passRest δ a v) := by
  obtain ⟨b,hb,he⟩ := base_source
  have hh : passCoord δ a - passCoord δ b - passColumn δ (cMoment m a + v) = passRest δ a v := by
    funext l
    rw [Pi.sub_apply,Pi.sub_apply,coord_split hd a m,arc_coord hd b hb,passColumn_add,passRest]
    ring
  unfold remainder
  rw [← hh,← he]
  exact (source_difference hd a b).sub (column_band hd _)

end Img.Proofs
