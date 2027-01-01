import ImgProofs.PortMoments

noncomputable section
namespace Img.Proofs
variable {m j : ℕ} {h ell : ℕ → ℝ} {δ C : ℝ}

theorem odd_square_small (hd : Width δ) (hs : ∀ t ≤ halfUp m, h t^2 ≤ C^2*scale δ t^2)
    (ho : m%2=1) (hj : 0 < j) (hk : j ≤ halfUp m) :
    |ev (port m h) (sqStat m j) - h j^2| ≤ C^2 * scale δ j * qScale δ m := by
  have hq := q_pos hd m
  have h1 : 2^(halfUp m - j) * qScale δ m ≤ scale δ j := by
    have hx := scale_geom hd.1 (by linarith [hd.2] : δ/4 ≤ 1/2) hk
    apply (mul_le_mul_of_nonneg_left hx (by positivity : 0 ≤ (2:ℝ)^(halfUp m-j))).trans_eq
    rw [mul_left_comm, ← mul_pow]
    norm_num
  apply (sq_odd h ho hj hk).trans
  apply (mul_le_mul_of_nonneg_left (hs _ le_rfl) (by positivity)).trans
  change 2^(halfUp m-j) * (C^2 * qScale δ m ^ 2) ≤ _
  linarith only [mul_le_mul_of_nonneg_right h1 (mul_nonneg (sq_nonneg C) hq.le)]

theorem port_error (hd : Width δ) (hC : 1 ≤ C)
    (hs : ∀ t ≤ halfUp m, h t ^ 2 ≤ C^2 * scale δ t ^ 2)
    (he : ∀ j ≤ halfUp m, |ell j| ≤ C / scale δ j) (i : Fin m) :
    |mean (port m h) (yPort δ ell) i - idealPort δ ell h i| ≤ 2*C^4 * omitted δ i := by
  have hm := mode_pos i
  have hk := mode_le i
  have hp : 0 < omitted δ i := scale_pos hd.1 _
  unfold mean yPort idealPort
  rw [ev_mul, ← mul_sub, abs_mul]
  by_cases hi : degree i % 2 = 1
  · simp only [hi, ite_true, diff_mean h hm hk,
      show mode i - 1 = degree i/2 by unfold mode halfUp; omega, sub_self, abs_zero, mul_zero]
    positivity
  · have hj : degree i/2 = mode i := by unfold mode halfUp; omega
    simp only [ite_eq_right hi, hj, ← sq]
    rcases Nat.mod_two_eq_zero_or_one m with hev|ho
    · rw [sq_even h hev hm hk, sub_self, abs_zero, mul_zero]
      positivity
    · have hb := gain_bound hd hC he i
      rw [hj] at hb
      have hw : omitted δ i = qScale δ m := by
        rw [omitted, qScale]
        congr 1
        unfold blockTop gap mode halfUp
        have hdeg : degree i ≤ m := i.isLt
        omega
      have hl := scale_pos hd.1 (mode i)
      rw [hw]
      apply (mul_le_mul hb (odd_square_small hd hs ho hm hk) (abs_nonneg _) (by positivity)).trans_eq
      field_simp

theorem top_parity {i j : Fin m} (he : i.val % 2 = j.val % 2) :
    blockTop i = blockTop j := by
  unfold blockTop mode gap halfUp degree
  omega

theorem omitted_ratio (hd : Width δ) (i : Fin m) :
    omitted δ i / scale δ (mode i) ≤ 4 * (δ/m) * (1/2:ℝ)^gap i := by
  have hm : 0 < m := lt_of_le_of_lt (Nat.zero_le _) i.isLt
  have hd' := hd.1
  have hx := scale_pos hd' (mode i)
  have hdx := scale_geom (i := mode i) (j := blockTop i) hd'
    (by linarith [hd.2] : δ/4 ≤ 1/16) (by unfold blockTop; omega)
  have ht : (m:ℝ) ≤ 4 * ((blockTop i:ℝ)+1) := by
    exact_mod_cast (show m ≤ 4*(blockTop i + 1) by unfold blockTop mode gap halfUp degree; omega)
  have hu : δ/(4*((blockTop i:ℝ)+1)) ≤ δ/m := div_le_div_of_nonneg_left hd'.le
    (by positivity) ht
  have hg : (1/16:ℝ)^(blockTop i - mode i) ≤ 4*(1/2:ℝ)^gap i := by
    rw [show (1/16:ℝ) = (1/2)^4 by norm_num, ← pow_mul]
    have h := pow_le_pow_of_le_one (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num)
      (show gap i ≤ 4 * (blockTop i - mode i) + 2 by unfold blockTop; omega)
    rw [pow_add] at h
    linarith
  rw [omitted, scale_rec, div_le_iff₀ hx]
  apply (mul_le_mul (hdx.trans (mul_le_mul_of_nonneg_left hg hx.le)) hu
    (by positivity) (by positivity)).trans_eq
  ring

theorem inv_scale_ratio (hd : Width δ) (i : Fin m) :
    1 / scale δ (mode i) ≤ (4 / qScale δ m) * (1/2:ℝ)^gap i := by
  have hq := q_pos hd m
  have hs := scale_pos hd.1 (mode i)
  rw [div_mul_eq_mul_div, div_le_div_iff₀ hs hq, one_mul, mul_comm _ (scale δ _)]
  apply (tail_scale hd i).trans
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (by norm_num) (by norm_num) _) (by norm_num)) hs.le

end Img.Proofs
