import ImgProofs.ChebSeries

noncomputable section
namespace Img.Proofs
open Real
variable {m n i j : ℕ} {u : ℝ}

theorem cheb_cont (n : ℕ) : Continuous (chebT n) :=
  continuous_cos.comp (continuous_const.mul continuous_arccos)

theorem cheb_abs (n : ℕ) (u : ℝ) : |chebT n u| ≤ 1 := abs_cos_le_one _

theorem cheb_zero (u : ℝ) : chebT 0 u = 1 := by simp [chebT]

theorem cheb_angle (n : ℕ) {θ : ℝ} (hθ : θ ∈ Set.Icc 0 π) :
    chebT n (cos θ) = cos (n*θ) := by
  rw [chebT,arccos_cos hθ.1 hθ.2]

theorem cheb_product (i j : ℕ) (h : i ≤ j) (u : ℝ) :
    2 * chebT i u * chebT j u = chebT (i+j) u + chebT (j-i) u := by
  simp only [chebT,Nat.cast_add,Nat.cast_sub h,add_mul,sub_mul,cos_add,cos_sub]
  ring

theorem harmonic_degree (hi : i ≤ n) : harmonic n i ≤ n := by
  unfold harmonic
  split <;> omega

theorem harmonic_eval (hi : i ≤ n) (θ : ℝ) :
    seriesWave n i θ = cos (harmonic n i * θ) := by
  rw [seriesWave,harmonic]
  split
  · next h =>
    rw [Nat.cast_sub (by omega : i ≤ n-i),Nat.cast_sub hi]
    ring_nf
  · next h =>
    rw [Nat.cast_sub (by omega : n ≤ i+i),Nat.cast_add,← cos_neg (((n:ℝ)-2*i)*θ)]
    ring_nf

theorem series_size (hi : i ≤ n) :
    √(2*n+1:ℝ)*seriesCoeff n i ≤ √2 := by
  have hp := mul_le_mul (centralH_sq i) (centralH_sq (n-i))
    (by positivity) (by norm_num)
  push_cast [Nat.cast_sub hi] at hp
  rw [seriesCoeff]
  apply Real.le_sqrt_of_sq_le
  rw [mul_pow,sq_sqrt (by positivity),mul_pow]
  have h : 2*(n:ℝ)+1 ≤ 2*((i:ℝ)+1)*(n-i+1:ℝ) := by
    nlinarith only [mul_nonneg (Nat.cast_nonneg (α:=ℝ) i) (by
      exact sub_nonneg.mpr (Nat.cast_le.mpr hi) : 0 ≤ (n:ℝ)-i)]
  linarith only [hp,mul_le_mul_of_nonneg_right h
    (mul_nonneg (sq_nonneg (centralH i)) (sq_nonneg (centralH (n-i))))]

theorem chebCoeff_nn (n j : ℕ) : 0 ≤ chebCoeff n j := by
  refine Finset.sum_nonneg fun i _ => ?_
  split
  · exact mul_nonneg (sqrt_nonneg _) (mul_nonneg (centralH_pos _).le (centralH_pos _).le)
  · exact le_rfl

theorem chebCoeff_size (n j : ℕ) : chebCoeff n j ≤ 2*√2 := by
  let S := Finset.range (n+1)
  let a := (n-j)/2
  let b := (n+j)/2
  calc
    _ ≤ ∑ i ∈ S, ((if a=i then √2 else (0:ℝ)) + (if b=i then √2 else (0:ℝ))) := by
      apply Finset.sum_le_sum
      intro i hi
      have hi' := Nat.le_of_lt_succ (Finset.mem_range.mp hi)
      split
      · next he =>
        have he' : a=i ∨ b=i := by
          unfold harmonic at he
          unfold a b
          split at he <;> omega
        apply (series_size hi').trans
        rcases he' with h|h <;> rw [h] <;> simp only [ite_true] <;>
          split <;> linarith [sqrt_nonneg (2:ℝ)]
      · split <;> split <;> positivity
    _ ≤ _ := by
      rw [Finset.sum_add_distrib,Finset.sum_ite_eq,Finset.sum_ite_eq]
      split <;> split <;> linarith [sqrt_nonneg (2:ℝ)]

theorem chebCoeff_vanish (h : n < j) : chebCoeff n j = 0 := by
  refine Finset.sum_eq_zero fun i hi => ?_
  exact ite_eq_right (ne_of_lt ((harmonic_degree (Nat.le_of_lt_succ (Finset.mem_range.mp hi))).trans_lt h))

theorem chebCoeff_diag (hn : 0 < n) :
    chebCoeff n n = 2*sep n := by
  have he (i) (hi : i ∈ Finset.range (n+1)) :
      (if harmonic n i = n then √(2*n+1:ℝ)*seriesCoeff n i else 0) =
      (if 0=i then sep n else 0) + (if n=i then sep n else 0) := by
    have hi' := Finset.mem_range.mp hi
    by_cases h0 : i=0
    · subst i
      simp [harmonic,seriesCoeff,hn.ne',sep,centralH,mul_div_assoc]
    by_cases hn' : n=i
    · subst i
      simp [harmonic,seriesCoeff,show ¬ n+n ≤ n by omega,Ne.symm h0,
        sep,centralH,mul_div_assoc]
    have hne : harmonic n i ≠ n := by unfold harmonic; split <;> omega
    simp [hne,Ne.symm h0,hn']
  rw [chebCoeff,Finset.sum_congr rfl he,Finset.sum_add_distrib,
    Finset.sum_ite_eq,Finset.sum_ite_eq]
  simp [two_mul]

theorem cheb_conversion (hn : n ≤ m) (hu : |u| ≤ 1) :
    legCoord n u = ∑ j ∈ Finset.range (m+1), chebCoeff n j * chebT j u := by
  have hu' := abs_le.mp hu
  have hl : legendre n u = legSeries n (arccos u) := by
    rw [← legendre_series,cos_arccos hu'.1 hu'.2]
  simp only [legCoord,hl,legSeries,Finset.mul_sum,chebCoeff,Finset.sum_mul,ite_mul,zero_mul]
  rw [Finset.sum_comm (s:=Finset.range (m+1))]
  refine Finset.sum_congr rfl fun i hi => ?_
  have hi' := Nat.le_of_lt_succ (Finset.mem_range.mp hi)
  rw [Finset.sum_ite_eq,ite_eq_left (Finset.mem_range.mpr (Nat.lt_succ_of_le
    ((harmonic_degree hi').trans hn))), harmonic_eval hi',chebT,mul_assoc]

end Img.Proofs
