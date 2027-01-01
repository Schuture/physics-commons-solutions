import ImgDefs.Section
import ImgProofs.ChebTargets
import ImgProofs.ExplicitLower
import ImgProofs.Scales

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ C : ℝ}

theorem df_pos (hd : Width δ) (i : Fin m) : 0 < dFrac δ i :=
  sqrt_pos.mpr (div_pos (S_pos hd m) (S_pos hd _))

theorem df_top (hd : Width δ) (t : Fin m) (ht : degree t = m) : dFrac δ t = 1 := by
  rw [dFrac,ht,div_self (S_pos hd _).ne',sqrt_one]

theorem df_decay (hd : Width δ) (i : Fin m) : dFrac δ i ≤ (1/2:ℝ)^gap i := by
  have hp := hd.1
  rw [dFrac]
  apply sqrt_le_iff.mpr
  refine ⟨by positivity,(div_le_iff₀ (S_pos hd _)).mpr ?_⟩
  rw [mul_comm,← pow_mul,Nat.mul_comm (gap i),pow_mul]
  exact scale_geom (by positivity) (by linarith [hd.2]) i.isLt

theorem df_strict (hd : Width δ) (i : Fin m) (hi : degree i < m) :
    dFrac δ i ≤ 2*√(δ/m)*(1/2:ℝ)^gap i := by
  have hp := hd.1
  obtain _|l := m
  · exact (Nat.not_lt_zero _ hi).elim
  have hg : gap i = l-degree i+1 := by unfold gap; omega
  have hd' := scale_geom (show 0 < 2*δ by positivity) (R:=(1/2:ℝ)^2) (by linarith [hd.2])
    (show degree i ≤ l by omega)
  rw [dFrac,hg,pow_succ,show ∀ a b : ℝ, 2*a*(b*(1/2))=a*b by intros; ring]
  apply sqrt_le_iff.mpr
  refine ⟨by positivity,(div_le_iff₀ (S_pos hd _)).mpr ?_⟩
  rw [S_rec,mul_pow,sq_sqrt (by positivity),← pow_mul,Nat.mul_comm (l-degree i),pow_mul,
    Nat.cast_succ]
  calc
    _ ≤ (bigS δ (degree i)*((1/2:ℝ)^2)^(l-degree i))*(δ/((l:ℝ)+1)) := by
      exact mul_le_mul hd' (div_le_div_of_nonneg_left hp.le (by positivity) (by linarith))
        (by positivity) (by have := S_pos hd (degree i); positivity)
    _ = _ := by ring

theorem geometric_gaps (m : ℕ) :
    (∑ i : Fin m, (3/4:ℝ)^gap i) ≤ 4 := by
  suffices (∑ i : Fin m, (3/4:ℝ)^gap i) = 4 - 4*(3/4:ℝ)^m by
    rw [this]
    exact sub_le_self _ (by positivity)
  induction m with
  | zero => norm_num
  | succ m ih =>
    rw [Fin.sum_univ_succ]
    have hs (i : Fin m) : gap i.succ = gap i := by unfold gap degree; simp
    have hz : gap (0 : Fin (m+1)) = m := by simp [gap, degree]
    simp only [hz, hs, ih, pow_succ (3/4:ℝ) m]
    ring

theorem thetaC_size (i j : Fin m) : |thetaC m j i| ≤ 2 := by
  rw [thetaC, thetaT, abs_div,abs_of_pos (by positivity : (0:ℝ)<√2),
    abs_of_nonneg (chebCoeff_nn _ _), div_le_iff₀ (by positivity)]
  exact chebCoeff_size _ _

theorem thetaC_diag (j : Fin m) : 1 ≤ thetaC m j j := by
  have hd : 0 < degree j := Nat.succ_pos _
  rw [thetaC,thetaT,chebCoeff_diag hd,le_div_iff₀ (by positivity)]
  have ha : 0 ≤ sep (degree j) := by unfold sep; positivity
  exact le_of_sq_le_sq (by nlinarith [sep_sq hd,sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)])
    (by positivity)

theorem theta_row (hd : Width δ) {F : ℝ} (hF : 0 ≤ F) {v : Vec m}
    (hv : ∀ i, |v i| ≤ F * dFrac δ i) (j : Fin m) :
    |dot (thetaC m j) v| ≤ 8 * F * (2/3:ℝ)^gap j := by
  calc
    _ ≤ ∑ i : Fin m, (2*F*(2/3:ℝ)^gap j) * (3/4:ℝ)^gap i := by
      apply (Finset.abs_sum_le_sum_abs _ _).trans
      refine Finset.sum_le_sum fun i _ => ?_
      by_cases hi : j < i
      · rw [thetaC,theta_lower hi,zero_div,zero_mul,abs_zero]
        positivity
      have hg : gap j ≤ gap i := by unfold gap degree; omega
      rw [abs_mul]
      apply (mul_le_mul (thetaC_size i j) (hv i) (abs_nonneg _) (by norm_num)).trans
      have hs : dFrac δ i ≤ (2/3:ℝ)^gap j * (3/4:ℝ)^gap i := by
        apply (df_decay hd i).trans
        rw [show (1/2:ℝ) = 2/3*(3/4) by norm_num,mul_pow]
        exact mul_le_mul_of_nonneg_right
          (pow_le_pow_of_le_one (by norm_num) (by norm_num) hg) (by positivity)
      exact (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hs hF)
        (by norm_num : (0:ℝ) ≤ 2)).trans_eq (by ring)
    _ ≤ _ := by
      rw [← Finset.mul_sum]
      exact (mul_le_mul_of_nonneg_left (geometric_gaps m) (by positivity :
        0 ≤ 2*F*(2/3:ℝ)^gap j)).trans_eq (by ring)

theorem theta_sq (hd : Width δ) {F : ℝ} (hF : 0 ≤ F) {v : Vec m}
    (hv : ∀ i, |v i| ≤ F * dFrac δ i) (j : Fin m) :
    dot (thetaC m j) v ^ 2 ≤ (1/2:ℝ)^gap j * (8*F)^2 := by
  have h := pow_le_pow_left₀ (abs_nonneg _) (theta_row hd hF hv j) 2
  rw [sq_abs,mul_pow (8*F),← pow_mul,Nat.mul_comm (gap j),pow_mul,mul_comm] at h
  exact h.trans (mul_le_mul_of_nonneg_right
    (pow_le_pow_left₀ (by norm_num) (by norm_num) _) (sq_nonneg _))

theorem theta_tail (hd : Width δ) (hC : 0 < C) {v : Vec m}
    (hv : ∀ i, |v i| ≤ C * √(δ/m) * dFrac δ i) :
    lenSq (act (thetaC m) v) ≤ 128 * C^2 / m := by
  have hp := hd.1
  have hf : 0 ≤ C * √(δ/m) := by positivity
  apply (Finset.sum_le_sum (s:=Finset.univ) (fun j _ => theta_sq hd hf hv j)).trans
  rw [← Finset.sum_mul]
  apply (mul_le_mul_of_nonneg_right (geom_sum_half m) (sq_nonneg _)).trans
  rw [mul_pow,mul_pow,sq_sqrt (by positivity)]
  apply le_trans (b:=128*C^2*δ/m) (le_of_eq (by ring))
  exact div_le_div_of_nonneg_right (mul_le_of_le_one_right (by positivity)
    (by linarith [hd.2])) (by positivity)

end Img.Proofs
