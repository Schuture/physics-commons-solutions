import ImgProofs.BandFourier
import ImgProofs.BandRecurrence

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m n : ℕ} {δ B : ℝ}

theorem band_recurrence (x : Vec m) (hn : 0 < n) :
    4*arcMean (fun z => shielding x z * chebC (n+2) z) =
      2*rawCoeff x (n+2) - rawCoeff x n - rawCoeff x (n+4) := by
  let f (j : ℕ) := fun z => bandSum x cPoly z * chebC j z
  have hc (j : ℕ) : Continuous (f j) := (bandSum_cont x cPoly_cont).mul (chebC_cont _)
  have he : 4*arcMean (fun z => shielding x z * chebC (n+2) z) =
      arcMean (fun z => 2*f (n+2) z - f n z - f (n+4) z) := by
    rw [← arc_mul]
    unfold arcMean
    apply integral_congr_ae
    filter_upwards with z
    simp only [shielding,f]
    linear_combination bandSum x cPoly z.val * band_recur_point hn z.property
  have hc' : Continuous (fun z => 2*f (n+2) z) := continuous_const.mul (hc _)
  have hc'' : Continuous (fun z => 2*f (n+2) z - f n z) := hc'.sub (hc _)
  rw [he,arc_minus hc'' (hc _),arc_minus hc' (hc _),arc_mul]
  rfl

/-- Back substitution of the two-step second difference, with zero
boundary values above m. -/
theorem reverse_steps (c : ℕ → ℝ) (hp : 0 ≤ B) (hz : ∀ n > m, c n = 0)
    (hd : ∀ n : ℕ, n > 0 → (n:ℝ) * |2*c (n+2) - c n - c (n+4)| ≤ B)
    (N : ℕ) (hn : 0 < n) (h : m < n+N) :
    (n:ℝ) * |c n - c (n+2)| ≤ B*N ∧ (n:ℝ) * |c n| ≤ B*N^2 := by
  induction N generalizing n with
  | zero => simp [hz n (by omega),hz (n+2) (by omega)]
  | succ N ih =>
    obtain ⟨hs,ht⟩ := ih (n:=n+2) (by omega) (by omega)
    rw [show n+2+2 = n+4 by omega] at hs
    have hc (y : ℝ) : n*|y| ≤ (↑(n+2:ℕ):ℝ)*|y| :=
      mul_le_mul_of_nonneg_right (by simp) (abs_nonneg _)
    have h₁ := (hc _).trans hs
    have h₂ := (hc _).trans ht
    have h₃ : (n:ℝ)*|c n - c (n+2)| ≤ B*↑(N+1:ℕ) := by
      have he := abs_sub (c (n+2)-c (n+4)) (2*c (n+2)-c n-c (n+4))
      rw [show c (n+2)-c (n+4)-(2*c (n+2)-c n-c (n+4)) = c n - c (n+2) by ring] at he
      push_cast
      linarith only [mul_le_mul_of_nonneg_left he (Nat.cast_nonneg n),h₁,hd n hn]
    refine ⟨h₃,?_⟩
    have he := abs_add_le (c n - c (n+2)) (c (n+2))
    rw [sub_add_cancel] at he
    push_cast at h₃ ⊢
    linarith only [mul_le_mul_of_nonneg_left he (Nat.cast_nonneg n),h₂,h₃,
      mul_nonneg hp (Nat.cast_nonneg N)]

theorem band_second (hd : 0 < δ) (x : Vec m) (n : ℕ) (hn : 0 < n) :
    (n:ℝ)*|2*rawCoeff x (n+2) - rawCoeff x n - rawCoeff x (n+4)| ≤ 24*aNorm δ x := by
  rw [← band_recurrence x hn,abs_mul,abs_of_pos (show (0:ℝ) < 4 by norm_num)]
  have he := band_fourier hd x (show 0 < n+2 by omega)
  rw [abs_mul,Nat.abs_cast,Nat.cast_add,Nat.cast_ofNat] at he
  linarith only [he,abs_nonneg (arcMean (fun z => shielding x z * chebC (n+2) z))]

theorem band_coordinate (hd : 0 < δ) (x : Vec m) (i : Fin m) :
    |x i| ≤ 24 * ((gap i:ℝ)+1)^2 / degree i * aNorm δ x := by
  have hi : 0 < degree i := Nat.succ_pos _
  have hp : 0 ≤ aNorm δ x := sqrt_nonneg _
  have h := (reverse_steps (B:=24*aNorm δ x) (rawCoeff x) (by positivity) (fun _ => raw_vanish x)
    (band_second hd x) (gap i + 1) hi (by unfold gap; omega)).2
  rw [raw_degree,Nat.cast_succ] at h
  rw [div_mul_eq_mul_div,le_div_iff₀ (by positivity)]
  linarith only [h]

end Img.Proofs
