import ImgProofs.SignalSums

noncomputable section
namespace Img.Proofs
variable {m k b : ℕ} {δ : ℝ}

theorem last_scale (hd : Width δ) (hk : 0 < k) (h : m ≤ 2*k) :
    m*scale δ k ≤ scale δ (k-1) := by
  cases k with
  | zero => omega
  | succ k =>
    rw [Nat.succ_sub_one,scale_rec,mul_left_comm]
    apply mul_le_of_le_one_right (scale_pos hd.1 _).le
    rw [← mul_div_assoc,div_le_iff₀ (by positivity)]
    have hm : (m:ℝ) ≤ 2*(k+1:ℝ) := by exact_mod_cast h
    linarith [mul_le_mul_of_nonneg_left hd.2 (Nat.cast_nonneg (α:=ℝ) m),
      Nat.cast_nonneg (α:=ℝ) k]

theorem gap_product (hd : Width δ) (i j : Fin m) (hi : degree i < m)
    (hp : i.val%2 = j.val%2) :
    (m:ℝ)*(qScale δ m * scale δ (m/2)) ≤
      (8*(1/2:ℝ)^gap i) * (scale δ (mode i) * scale δ (degree j/2)) := by
  have hj : degree j / 2 ≤ m/2 := by unfold degree; omega
  rcases (mode_le i).eq_or_lt with he | hl
  · have h1 : m = 2*(m/2) ∧ gap i = 1 ∧ degree j / 2 ≤ m/2-1 ∧ 0 < m/2 := by
      unfold mode halfUp at he
      unfold gap degree
      unfold degree at he hi
      omega
    rw [h1.2.1,he,qScale,mul_left_comm]
    have hh := (last_scale hd h1.2.2.2 h1.1.le).trans (scale_anti hd h1.2.2.1)
    exact (mul_le_mul_of_nonneg_left hh (scale_pos hd.1 _).le).trans
      (le_mul_of_one_le_left (mul_nonneg (scale_pos hd.1 _).le
        (scale_pos hd.1 _).le) (by norm_num))
  have h1 := last_scale hd (k:=halfUp m) (by omega) (show m ≤ 2*halfUp m by unfold halfUp; omega)
  have hg := scale_geom hd.1 (by linarith [hd.2] : δ/4 ≤ 1/4)
    (show mode i ≤ halfUp m-1 by omega)
  have hh : (1/4:ℝ)^(halfUp m-1-mode i) ≤ 8*(1/2:ℝ)^gap i := by
    have hpow : gap i ≤ 2*(halfUp m-1-mode i)+3 := by unfold gap mode halfUp; omega
    have hu := pow_le_pow_of_le_one (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num) hpow
    rw [pow_add,pow_mul,show ((1:ℝ)/2)^2 = 1/4 by norm_num] at hu
    linarith
  rw [← mul_assoc _ (qScale _ _),← mul_assoc (8*_)]
  apply mul_le_mul _ (scale_anti hd hj) (scale_pos hd.1 _).le
    (mul_nonneg (by positivity) (scale_pos hd.1 _).le)
  exact (h1.trans hg).trans ((mul_le_mul_of_nonneg_left hh
    (scale_pos hd.1 _).le).trans_eq (mul_comm _ _))

theorem early_op (S : BalancedSignals m δ) (hd : Width δ) {A : Square m}
    (hr : rowBound A 4) (hp : IsParity A) (i : Fin m) (hi : degree i < m) :
    opNorm (assembly S A i (1/scale δ (mode i))) ≤
      64*90^2 / ((m:ℝ)*(qScale δ m * scale δ (m/2))) * (1/2:ℝ)^gap i := by
  have hm : 0 < m := by omega
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have ha := scale_pos hd.1 (mode i)
  let B := 64*90^2 / ((m:ℝ)*(qScale δ m * scale δ (m/2))) * (1/2:ℝ)^gap i
  have hb : 0 ≤ B := by unfold B; positivity
  have he (j : Fin m) (hj : i.val%2 = j.val%2) :
      1/scale δ (mode i) * (2*90^2/scale δ (degree j/2)) ≤ B/4 := by
    have hj' := scale_pos hd.1 (degree j/2)
    have h := gap_product hd i j hi hj
    unfold B
    field_simp
    linarith only [h]
  apply ContinuousLinearMap.opNorm_le_bound _ hb
  intro v
  change ‖assembly S A i (1/scale δ (mode i)) v‖ ≤ B*‖v‖
  rw [assembly,LinearMap.smul_apply,norm_smul,Complex.norm_real,Real.norm_eq_abs,
    abs_of_pos (one_div_pos.mpr ha),LinearMap.sum_apply]
  apply (mul_le_mul_of_nonneg_left (norm_sum_le _ _) (by positivity : (0:ℝ) ≤ 1/scale δ (mode i))).trans
  rw [Finset.mul_sum]
  calc
    _ ≤ ∑ j, |A i j| * (B/4 * ‖v‖) := by
      refine Finset.sum_le_sum fun j _ => ?_
      by_cases hj : i.val%2 = j.val%2
      · rw [LinearMap.smul_apply,norm_smul,Complex.norm_real,Real.norm_eq_abs,mul_left_comm]
        apply mul_le_mul_of_nonneg_left _ (abs_nonneg _)
        exact (mul_le_mul_of_nonneg_left (S.op j v) (by positivity :
          (0:ℝ) ≤ 1/scale δ (mode i))).trans (by
            rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right (he _ hj) (norm_nonneg _))
      simp [hp i j hj]
    _ ≤ _ := by
      rw [← Finset.sum_mul]
      exact (mul_le_mul_of_nonneg_right (hr i) (by positivity :
        0 ≤ B/4*‖v‖)).trans_eq (by ring)

end Img.Proofs
