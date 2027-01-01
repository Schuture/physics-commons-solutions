import ImgProofs.TightProjection

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ}

def projLoss (m : ℕ) (δ : ℝ) := 4*(δ^(6*m+1)/(6*m+1).factorial)

theorem factorial_product (a b : ℕ) : a.factorial * b.factorial ≤ (a+b).factorial := by
  have h := Nat.choose_mul_factorial_mul_factorial (Nat.le_add_right a b)
  rw [Nat.add_sub_cancel_left,mul_assoc] at h
  exact le_trans (le_mul_of_one_le_left (Nat.zero_le _) (Nat.choose_pos (Nat.le_add_right a b)))
    h.le

theorem projection_scale (hd : Width δ) (m : ℕ) :
    projLoss m δ ≤ 4*(qScale δ m * scale δ (m/2))^2 := by
  have ha : halfUp m + m/2 = m := by unfold halfUp; omega
  have hb := factorial_product (halfUp m) (m/2)
  rw [ha] at hb
  have hc : ((halfUp m).factorial * (m/2).factorial)^2 ≤ (6*m+1).factorial := by
    rw [sq]
    exact (Nat.mul_le_mul hb hb).trans ((factorial_product m m).trans
      (Nat.factorial_le (by omega)))
  have hh : δ^(6*m+1) ≤ ((δ/4)^m)^2 := by
    have ht : δ^3 ≤ δ/4 := by
      rw [pow_succ]
      nlinarith only [hd.1,mul_le_mul_of_nonneg_right
        (show δ^2 ≤ 1/4 by nlinarith [hd.1,hd.2]) hd.1.le]
    rw [← pow_mul]
    apply (pow_le_pow_of_le_one hd.1.le (by linarith [hd.2]) (show 3*(m*2) ≤ 6*m+1 by omega)).trans
    rw [pow_mul]
    exact pow_le_pow_left₀ (pow_nonneg hd.1.le _) ht _
  have hδ := hd.1
  unfold projLoss qScale scale
  rw [div_mul_div_comm,← pow_add,ha,div_pow]
  apply mul_le_mul_of_nonneg_left _ (by norm_num)
  exact div_le_div₀ (by positivity) hh (by positivity) (by exact_mod_cast hc)

theorem loss_price (hm : 0 < m) (hd : Width δ) (hz : z ≤ 1) :
    0 ≤ projLoss m δ ∧ projLoss m δ * slitT m δ z^2 ≤ 10^42 := by
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have ht := slitT_pos hm hd z
  have hδ := hd.1
  have hb : balancedScale δ z m ≤ 2/(qScale δ m * scale δ (m/2)) := by
    unfold balancedScale
    field_simp
    linarith only [show √z ≤ 1 by rw [sqrt_le_iff]; norm_num; exact hz,
      scale_le_one hd.1 (by linarith [hd.2]) (m/2)]
  have hh : slitT m δ z ≤ balanceCost * (2/(qScale δ m * scale δ (m/2))) :=
    (program_sandwich hm hd z).2.trans (mul_le_mul_of_nonneg_left hb balance_pos.le)
  refine ⟨by unfold projLoss; positivity,?_⟩
  apply (mul_le_mul (projection_scale hd m) (pow_le_pow_left₀ ht.le hh 2)
    (sq_nonneg _) (by positivity)).trans
  unfold balanceCost
  field_simp
  norm_num

end Img.Proofs
