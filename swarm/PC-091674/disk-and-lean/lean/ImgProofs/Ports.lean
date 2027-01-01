import ImgDefs.Ports
import ImgProofs.Moments
import ImgProofs.Scales

noncomputable section
namespace Img.Proofs
variable {m i j : ℕ} {h : ℕ → ℝ}

theorem ports_card (m : ℕ) : Fintype.card (Port m) = m+1 := by
  unfold Port
  rw [Fintype.card_sum, Fintype.card_prod, Fintype.card_fin, Fintype.card_bool, Fintype.card_fin]
  unfold halfUp stars
  split <;> omega

theorem k_pos (hm : 0 < m) : 0 < halfUp m := by unfold halfUp; omega

theorem down_nn (m j : ℕ) : 0 ≤ down m j := by unfold down; split_ifs <;> norm_num
theorem down_le (m j : ℕ) : down m j ≤ 1 := by unfold down; split_ifs <;> norm_num
theorem up_nn (m j : ℕ) : 0 ≤ up m j := sub_nonneg.mpr (down_le _ _)
theorem up_le (m j : ℕ) : up m j ≤ 1 := sub_le_self _ (down_nn _ _)
theorem down_lb (m : ℕ) (hj : 0 < j) : 1/2 ≤ down m j := by
  unfold down
  rw [ite_eq_right hj.ne']
  split <;> norm_num

theorem up_lb (hi : i < halfUp m) : 1/2 ≤ up m i := by
  simp [up, down, hi.ne]
  split <;> norm_num

theorem up_mid (hi : 0 < i) (hik : i < halfUp m) : up m i = 1/2 := by
  simp [up, down, hi.ne', hik.ne]
  norm_num

theorem top_even (hm : 0 < m) (he : m%2=0) : up m (halfUp m) = 1/2 := by
  simp [up, down, (k_pos hm).ne', he]
  norm_num

theorem top_odd (hm : 0 < m) (ho : m%2=1) : up m (halfUp m) = 0 := by
  simp [up, down, (k_pos hm).ne', ho]

theorem pair_total (m : ℕ) (h : ℕ → ℝ) (i : ℕ) :
    pairProb m h i true + pairProb m h i false =
      up m i * h i^2 + down m (i+1) * h (i+1)^2 +
      (if i=0 then 1-power m h else 0) := by
  simp only [pairProb, Bool.false_eq_true, ite_false, ite_true, one_mul, neg_one_mul]
  nlinarith only [congrArg (fun z => z * h i^2) (Real.sq_sqrt (up_nn m i)),
    congrArg (fun z => z * h (i+1)^2) (Real.sq_sqrt (down_nn m (i+1)))]

theorem pair_difference (m : ℕ) (h : ℕ → ℝ) (i : ℕ) :
    pairProb m h i true - pairProb m h i false =
      2 * Real.sqrt (up m i * down m (i+1)) * (h i * h (i+1)) := by
  simp only [pairProb, Bool.false_eq_true, ite_false, ite_true, one_mul, neg_one_mul]
  rw [Real.sqrt_mul (up_nn _ _)]
  ring

theorem split_sum (m : ℕ) (h : ℕ → ℝ) (k : ℕ) :
    (∑ i ∈ Finset.range k, (up m i * h i^2 + down m (i+1) * h (i+1)^2)) +
      up m k * h k^2 = ∑ i ∈ Finset.range (k+1), h i^2 := by
  induction k with
  | zero => simp [up, down]
  | succ k ih =>
    rw [Finset.sum_range_succ _ (k+1), Finset.sum_range_succ, ← ih]
    unfold up
    ring

theorem star_mass (hm : 0 < m) (h : ℕ → ℝ) :
    (∑ _ : Fin (stars m), up m (halfUp m) * h (halfUp m)^2) =
    up m (halfUp m) * h (halfUp m)^2 := by
  rcases Nat.mod_two_eq_zero_or_one m with he|ho
  · rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin]
    simp [stars, he]
  · simp [top_odd hm ho]

theorem port_sum (hm : 0 < m) (h : ℕ → ℝ) : ∑ x, port m h x = 1 := by
  rw [Fintype.sum_sum_type, Fintype.sum_prod_type]
  simp only [Fintype.sum_bool, port, pair_total]
  rw [star_mass hm h, Fin.sum_univ_eq_sum_range
    (fun i => up m i * h i^2 + down m (i+1) * h (i+1)^2 +
      (if i=0 then 1-power m h else 0)), Finset.sum_add_distrib]
  rw [Finset.sum_ite_eq' _ 0, ite_eq_left (Finset.mem_range.mpr (k_pos hm))]
  unfold power
  linarith [split_sum m h (halfUp m)]

theorem port_law (hm : 0 < m) (hc : power m h ≤ 1) : IsLaw (port m h) := by
  refine ⟨?_, port_sum hm h⟩
  rintro (⟨i,b⟩|x)
  · simp only [port, pairProb]
    exact div_nonneg (add_nonneg (sq_nonneg _)
      (by split; exact sub_nonneg.mpr hc; exact le_rfl)) (by norm_num)
  · exact mul_nonneg (up_nn _ _) (sq_nonneg _)

theorem port_pair_ev (h : ℕ → ℝ) (hi : i < halfUp m) (b : Bool → ℝ) :
    ev (port m h) (fun z => match z with
      | .inl (r,t) => if i+1 = r.val+1 then b t else 0
      | .inr _ => 0) =
    pairProb m h i true * b true + pairProb m h i false * b false := by
  rw [ev, Fintype.sum_sum_type, Fintype.sum_prod_type,
    Finset.sum_eq_single (⟨i,hi⟩ : Fin (halfUp m))]
  · simp [port]
  · intro j _ hj
    have hne : i ≠ j.val := by intro ha; exact hj (Fin.ext (by simp; omega))
    simp [hne]
  · simp

theorem pair_ev (h : ℕ → ℝ) (hi : i < halfUp m) :
    ev (port m h) (pairInd (i+1)) = pairProb m h i true + pairProb m h i false := by
  have hp := port_pair_ev h hi (fun _ => 1)
  simp only [mul_one] at hp
  apply Eq.trans _ hp
  apply congrArg (ev (port m h))
  funext z
  rcases z with (⟨r,t⟩|s) <;> rfl

theorem diff_ev (h : ℕ → ℝ) (hi : i < halfUp m) :
    ev (port m h) (diffInd (i+1)) = pairProb m h i true - pairProb m h i false := by
  have hp := port_pair_ev h hi (fun b => if b then 1 else -1)
  simp only [Bool.false_eq_true, ite_false, ite_true, mul_one, mul_neg] at hp
  rw [sub_eq_add_neg]
  apply Eq.trans _ hp
  apply congrArg (ev (port m h))
  funext z
  rcases z with (⟨r,t⟩|s) <;> rfl

theorem star_ev (hm : 0 < m) (h : ℕ → ℝ) :
    ev (port m h) starInd = up m (halfUp m) * h (halfUp m)^2 := by
  rw [ev, Fintype.sum_sum_type, Fintype.sum_prod_type]
  simp only [port, starInd, mul_zero, Finset.sum_const_zero, zero_add, mul_one]
  exact star_mass hm h

theorem denominator_sq (hi : i < halfUp m) :
    1 ≤ (2 * Real.sqrt (up m i * down m (i+1)))^2 := by
  rw [mul_pow, Real.sq_sqrt (mul_nonneg (up_nn _ _) (down_nn _ _))]
  nlinarith [up_lb hi, down_lb m (show 0 < i+1 by omega)]

theorem diff_mean (h : ℕ → ℝ) (hj : 0 < j) (hk : j ≤ halfUp m) :
    ev (port m h) (diffStat m j) = h (j-1) * h j := by
  cases j with
  | zero => omega
  | succ i =>
    have hi : i < halfUp m := hk
    have hn : 2 * Real.sqrt (up m i * down m (i+1)) ≠ 0 :=
      fun he => by have := denominator_sq hi; rw [he] at this; norm_num at this
    unfold diffStat
    rw [ev_div, diff_ev h hi, pair_difference, Nat.add_sub_cancel, mul_div_cancel_left₀ _ hn]

theorem sq_rec (x : Port m) (hj : j < halfUp m) :
    sqStat m j x = 2 * (pairInd (j+1) x - down m (j+1) * sqStat m (j+1) x) := by
  unfold sqStat
  rw [show halfUp m - j = halfUp m - (j+1) + 1 by omega, backward,
    show halfUp m - (halfUp m - (j+1)) = j+1 by omega]

theorem sq_error_rec (h : ℕ → ℝ) (hj : 0 < j) (hk : j < halfUp m) :
    ev (port m h) (sqStat m j) - h j^2 =
      -2 * down m (j+1) * (ev (port m h) (sqStat m (j+1)) - h (j+1)^2) := by
  have hs : sqStat m j = _ := funext (fun x => sq_rec x hk)
  rw [hs, ev_mul, ev_sub, ev_mul, pair_ev h hk, pair_total, up_mid hj hk,
    ite_eq_right hj.ne']
  ring

theorem sq_even (h : ℕ → ℝ) (he : m%2=0) (hj : 0 < j) (hk : j ≤ halfUp m) :
    ev (port m h) (sqStat m j) = h j^2 := by
  have hm : 0 < m := by unfold halfUp at hk; omega
  induction hk using Nat.decreasingInduction with
  | self =>
    simp only [sqStat, Nat.sub_self, backward, ev_mul, star_ev hm h, top_even hm he]
    ring
  | of_succ i hi ih =>
    have ht := sq_error_rec h hj hi
    rw [ih (by omega)] at ht
    linarith

theorem sq_odd (h : ℕ → ℝ) (ho : m%2=1) (hj : 0 < j) (hk : j ≤ halfUp m) :
    |ev (port m h) (sqStat m j) - h j^2| ≤ 2^(halfUp m-j) * h (halfUp m)^2 := by
  have hm : 0 < m := by omega
  induction hk using Nat.decreasingInduction with
  | self =>
    simp [sqStat, backward, ev_mul, star_ev hm h, top_odd hm ho]
  | of_succ i hi ih =>
    rw [sq_error_rec h hj hi, abs_mul, abs_mul, abs_neg, abs_of_pos (by norm_num : (0:ℝ)<2),
      abs_of_nonneg (down_nn _ _), show halfUp m - i = halfUp m - (i+1) + 1 by omega,
      pow_succ]
    apply (mul_le_mul (mul_le_mul_of_nonneg_left (down_le m (i+1)) (by norm_num : (0:ℝ)≤2))
      (ih (by omega)) (abs_nonneg _) (by norm_num)).trans_eq
    ring

end Img.Proofs
