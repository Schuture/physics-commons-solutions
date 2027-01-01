import ImgDefs.SlitLU
import ImgProofs.Balance

noncomputable section
namespace Img.Proofs
open Real
variable {m h i j a b : ℕ} {δ : ℝ}

theorem positive_compress (hd : Width δ) (m h : ℕ) : 0 < compressScale m h δ := by
  have hp := scale_pos hd.1 h
  have hq := scale_pos hd.1 (halfUp m)
  unfold compressScale qScale
  positivity

theorem scale_balance_le (hd : Width δ) (hab : m ≤ a+b) :
    scale δ a * scale δ b ≤ scale δ (m/2) * qScale δ m := by
  have hp := hd.1
  apply (mul_le_mul (scale_anti hd (min_le_left a m))
    (scale_anti hd (show m-min a m ≤ b by omega))
    (scale_pos hp _).le (scale_pos hp _).le).trans
  unfold qScale halfUp
  exact scale_balanced hp (by omega) (by omega) (by omega)

theorem odd_slots (hd : Width δ) (hi : i ≤ h) (hj : j ≤ h) (hne : i ≠ j) :
    scale δ (h-1)*scale δ h ≤ scale δ i * scale δ j := by
  rcases lt_or_gt_of_ne hne with h'|h'
  · exact mul_le_mul (scale_anti hd (by omega)) (scale_anti hd hj)
      (scale_pos hd.1 _).le (scale_pos hd.1 _).le
  · rw [mul_comm (scale δ (h-1))]
    exact mul_le_mul (scale_anti hd hi) (scale_anti hd (by omega))
      (scale_pos hd.1 _).le (scale_pos hd.1 _).le

theorem compress_denominator (hd : Width δ) (hh : h < halfUp m)
    (hi : i ≤ h) (hj : j ≤ h) (hpar : (i+j)%2=m%2) :
    scale δ (m/2) * scale δ h ^ 2 ≤
      qScale δ m * ((((halfUp m-h:ℕ):ℝ)+1)*(scale δ i * scale δ j)) := by
  have hp := scale_pos hd.1 h
  have hk := scale_pos hd.1 (halfUp m)
  by_cases he : m%2 = 0
  · rw [show m/2 = halfUp m by unfold halfUp; omega,qScale]
    apply mul_le_mul_of_nonneg_left _ hk.le
    apply le_trans _ (le_mul_of_one_le_left
      (mul_nonneg (scale_pos hd.1 _).le (scale_pos hd.1 _).le) (by simp))
    rw [sq]
    exact mul_le_mul (scale_anti hd hi) (scale_anti hd hj) hp.le (scale_pos hd.1 _).le
  have hn : i ≠ j := by omega
  have hb : 0 < h := by omega
  have hs := step_ratio hd (a:=h-1) (b:=h) (by omega) (by omega) (halfUp m-h)
  rw [show h-1+(halfUp m-h)=m/2 by unfold halfUp at *; omega,
    show h+(halfUp m-h)=halfUp m by omega] at hs
  unfold qScale
  apply le_trans _ (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left
    (odd_slots hd hi hj hn) (by positivity)) hk.le)
  linarith only [mul_le_mul_of_nonneg_right hs hp.le]

theorem compressed_ratio (hd : Width δ) (hh : h < halfUp m)
    (hi : i ≤ h) (hj : j ≤ h) (hpar : (i+j)%2=m%2) (hab : m ≤ a+b) :
    shiftedD δ i a * shiftedD δ j b ≤ compressScale m h δ := by
  have hp := scale_pos hd.1 i
  have hq := scale_pos hd.1 j
  have hr := scale_pos hd.1 h
  have ha := scale_pos hd.1 a
  have hb := scale_pos hd.1 b
  have hk : 0 < qScale δ m := scale_pos hd.1 _
  apply le_of_sq_le_sq _ (positive_compress hd _ _).le
  rw [mul_pow,shiftedD,shiftedD,sq_sqrt (by positivity),sq_sqrt (by positivity),
    compressScale,mul_pow,sq_sqrt (by positivity),div_mul_div_comm,div_pow,
    div_mul_eq_mul_div,div_le_div_iff₀ (by positivity) (by positivity)]
  linarith only [mul_le_mul_of_nonneg_right (scale_balance_le hd hab) (sq_nonneg (scale δ h)),
    mul_le_mul_of_nonneg_right (compress_denominator hd hh hi hj hpar) hk.le]

theorem decay_split (hh : h < halfUp m) (hi : i ≤ h) (hj : j ≤ h) (hab : m ≤ a+b)
    (hia : i ≤ a) (hjb : j ≤ b) :
    (2/3:ℝ)^(a-i) * (2/3:ℝ)^(b-j) ≤ 2*(1/2:ℝ)^(halfUp m-h) *
      ((7/10:ℝ)^(h-i) * (7/10:ℝ)^(h-j)) *
      ((20/21:ℝ)^(a-i) * (20/21:ℝ)^(b-j)) := by
  let t := (a-i)+(b-j)
  let d := halfUp m-h
  have ht : 2*d+(h-i+(h-j)) ≤ t+1 := by unfold t d halfUp at *; omega
  have he := pow_le_pow_of_le_one (by norm_num : (0:ℝ) ≤ 7/10) (by norm_num) ht
  rw [pow_succ,pow_add _ (2*d),pow_mul] at he
  have hu := he.trans (mul_le_mul_of_nonneg_right
    (pow_le_pow_left₀ (by norm_num) (by norm_num : (7/10:ℝ)^2 ≤ 1/2) d) (by positivity))
  rw [← pow_add,← pow_add,← pow_add,show (2/3:ℝ)=7/10*(20/21) by norm_num,mul_pow]
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  change (7/10:ℝ)^t ≤ 2*(1/2:ℝ)^d * _
  linarith only [hu,pow_nonneg (by norm_num : (0:ℝ) ≤ 7/10) t]

end Img.Proofs
