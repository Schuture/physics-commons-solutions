import ImgProofs.Ports

noncomputable section
namespace Img.Proofs
variable {m i j : ℕ} {h : ℕ → ℝ} {δ C : ℝ}

theorem pair_sq (m j : ℕ) (x : Port m) : pairInd j x ^ 2 = pairInd j x := by
  rcases x with (⟨r,t⟩|s) <;> simp [pairInd, ite_pow]

theorem star_sq (m : ℕ) (x : Port m) : starInd x ^ 2 = starInd x := by
  rcases x with (⟨r,t⟩|s) <;> simp [starInd]

theorem diff_sq (m j : ℕ) (x : Port m) : diffInd j x ^ 2 = pairInd j x := by
  rcases x with (⟨r,t⟩|s) <;> simp [pairInd, diffInd, ite_pow]

theorem scale_succ_sq (hd : Width δ) (j : ℕ) :
    scale δ (j+1)^2 ≤ scale δ j ^ 2 / 256 := by
  have he : scale δ (j+1) ≤ scale δ j * (1/16) :=
    (scale_drop hd.1 j).trans (mul_le_mul_of_nonneg_left
      (by linarith [hd.2]) (scale_pos hd.1 j).le)
  exact (pow_le_pow_left₀ (scale_pos hd.1 _).le he 2).trans_eq (by ring)

theorem pair_small (hd : Width δ)
    (hs : ∀ t ≤ halfUp m, h t ^ 2 ≤ C^2 * scale δ t ^ 2)
    (hi : 0 < i) (hik : i < halfUp m) :
    ev (port m h) (pairInd (i+1)) ≤ 2*C^2 * scale δ i^2 := by
  rw [pair_ev h hik, pair_total, ite_eq_right hi.ne', add_zero]
  have ht₁ := (mul_le_of_le_one_left (sq_nonneg (h i)) (up_le m i)).trans (hs _ hik.le)
  have ht₂ := (mul_le_of_le_one_left (sq_nonneg (h (i+1))) (down_le m (i+1))).trans (hs _ hik)
  have hdrop : scale δ (i+1)^2 ≤ scale δ i^2 := by
    linarith [scale_succ_sq hd i, sq_nonneg (scale δ i)]
  linarith [mul_le_mul_of_nonneg_left hdrop (sq_nonneg C)]

theorem diff_second (hd : Width δ) (hC : 1 ≤ C) (hc : power m h ≤ 1)
    (hs : ∀ t ≤ halfUp m, h t ^ 2 ≤ C^2 * scale δ t ^ 2)
    (hj : 0 < j) (hk : j ≤ halfUp m) :
    ev (port m h) (fun x => diffStat m j x ^ 2) ≤ 2*C^2 * scale δ (j-1)^2 := by
  cases j with
  | zero => omega
  | succ i =>
    have hi : i < halfUp m := hk
    have hm : 0 < m := by unfold halfUp at hi; omega
    have hd' := denominator_sq hi
    simp only [diffStat, Nat.add_sub_cancel, div_pow, diff_sq, ev_div]
    rw [div_le_iff₀ (by linarith)]
    apply le_trans _ (le_mul_of_one_le_right (by positivity) hd')
    rcases Nat.eq_zero_or_pos i with rfl|hip
    · have h₁ : ev (port m h) (pairInd 1) ≤ 1 := by
        refine ev_bound (port_law hm hc) ?_
        rintro (⟨r,b⟩|s) <;> simp [pairInd]
        split <;> norm_num
      simpa [scale] using h₁.trans (show (1:ℝ) ≤ 2*C^2 by nlinarith)
    · exact pair_small hd hs hip hi

theorem sq_step_bound (hc : power m h ≤ 1) (hj : j < halfUp m) :
    ev (port m h) (fun x => sqStat m j x ^ 2) ≤
      8 * (ev (port m h) (pairInd (j+1)) +
        ev (port m h) (fun x => sqStat m (j+1) x ^ 2)) := by
  have hm : 0 < m := by unfold halfUp at hj; omega
  rw [← ev_add, ← ev_mul]
  refine ev_mono (port_law hm hc) fun x => ?_
  rw [sq_rec x hj]
  have hd := pow_le_one₀ (down_nn m (j+1)) (down_le m (j+1)) (n := 2)
  nlinarith only [pair_sq m (j+1) x,
    sq_nonneg (pairInd (j+1) x + down m (j+1) * sqStat m (j+1) x),
    mul_le_mul_of_nonneg_right hd (sq_nonneg (sqStat m (j+1) x))]

theorem sq_second (hd : Width δ) (hc : power m h ≤ 1)
    (hs : ∀ t ≤ halfUp m, h t ^ 2 ≤ C^2 * scale δ t ^ 2)
    (hj : 0 < j) (hk : j ≤ halfUp m) :
    ev (port m h) (fun x => sqStat m j x ^ 2) ≤ 32*C^2 * scale δ j^2 := by
  have hm : 0 < m := by unfold halfUp at hk; omega
  induction hk using Nat.decreasingInduction with
  | self =>
    simp only [sqStat, Nat.sub_self, backward, mul_pow, star_sq, ev_mul, star_ev hm h]
    have hle := (mul_le_of_le_one_left (sq_nonneg _) (up_le m (halfUp m))).trans
      (hs (halfUp m) le_rfl)
    linarith [sq_nonneg (h (halfUp m)), hs _ le_rfl]
  | of_succ i hi ih =>
    apply (sq_step_bound hc hi).trans
    linarith only [ih (by omega), pair_small hd hs hj hi,
      mul_le_mul_of_nonneg_left (scale_succ_sq hd i) (sq_nonneg C),
      mul_nonneg (sq_nonneg C) (sq_nonneg (scale δ i))]

theorem lower_mode (i : Fin m) : degree i / 2 ≤ mode i := by unfold mode halfUp; omega

theorem mode_pos (i : Fin m) : 0 < mode i := k_pos (Nat.succ_pos _)

theorem gain_bound {ell : ℕ → ℝ} (hd : Width δ) (hC : 1 ≤ C)
    (he : ∀ j ≤ halfUp m, |ell j| ≤ C / scale δ j) (i : Fin m) :
    |gain δ ell i| ≤ 2*C^2 / scale δ (degree i/2) := by
  have hg : |gamma i| ≤ 2 := by unfold gamma; split <;> norm_num
  have h₁ := scale_pos hd.1 (mode i)
  have h₂ := scale_pos hd.1 (degree i/2)
  have hc : 0 < C := by linarith
  rw [gain, abs_mul, abs_mul, abs_mul, abs_of_pos h₁]
  have h₃ := mul_le_mul (mul_le_mul_of_nonneg_left hg h₁.le)
    (he _ ((lower_mode i).trans (mode_le i))) (abs_nonneg _) (by positivity)
  apply (mul_le_mul h₃ (he _ (mode_le i)) (abs_nonneg _) (by positivity)).trans_eq
  field_simp

theorem port_second {ell : ℕ → ℝ} (hd : Width δ) (hC : 1 ≤ C) (hc : power m h ≤ 1)
    (hs : ∀ t ≤ halfUp m, h t ^ 2 ≤ C^2 * scale δ t ^ 2)
    (he : ∀ j ≤ halfUp m, |ell j| ≤ C / scale δ j) (i : Fin m) :
    ev (port m h) (fun x => yPort δ ell x i ^ 2) ≤ 128*C^6 := by
  have hn := scale_pos hd.1 (degree i/2)
  have ha := mode_pos i
  have hb := mode_le i
  have hraw : ev (port m h) (fun x =>
      (if degree i % 2 = 1 then diffStat m (mode i) x else sqStat m (mode i) x)^2) ≤
      32*C^2 * scale δ (degree i/2)^2 := by
    by_cases hi : degree i % 2 = 1
    · simp only [hi, ite_true]
      have hq := diff_second hd hC hc hs ha hb
      rw [show mode i - 1 = degree i/2 by unfold mode halfUp; omega] at hq
      linarith [mul_nonneg (sq_nonneg C) (sq_nonneg (scale δ (degree i/2)))]
    · simp only [ite_eq_right hi]
      have hq := sq_second hd hc hs ha hb
      exact hq.trans_eq (by rw [show degree i/2 = mode i by unfold mode halfUp; omega])
  unfold yPort
  simp only [mul_pow, ev_mul]
  apply (mul_le_mul_of_nonneg_left hraw (sq_nonneg _)).trans
  rw [← sq_abs (gain _ _ _)]
  apply (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (abs_nonneg _)
    (gain_bound hd hC he i) 2) (by positivity)).trans_eq
  field_simp
  ring

end Img.Proofs
