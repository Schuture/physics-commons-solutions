import ImgProofs.BandGram

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m n : ℕ} {a b δ z : ℝ}

theorem intGram_diag (i : Fin m) (hab : b-a = 1) {f : ℕ → ℝ → ℝ} {B : ℝ}
    (hf : ∀ z ∈ Set.Icc a b, |f (degree i) z| ≤ B) :
    intGram m a b f i i ≤ B^2 := by
  apply (le_abs_self _).trans
  rw [intGram,← Real.norm_eq_abs]
  have h : a ≤ b := by linarith
  simpa only [hab,abs_one,mul_one] using intervalIntegral.norm_integral_le_of_norm_le_const
    (a:=a) (b:=b) (C:=B^2) (f:=fun z => f (degree i) z * f (degree i) z)
    (fun z hz => by
      rw [Set.uIoc_of_le h] at hz
      rw [Real.norm_eq_abs,abs_mul,← sq]
      exact pow_le_pow_left₀ (abs_nonneg _) (hf z (Set.Ioc_subset_Icc_self hz)) 2)

theorem left_shield (hn : 0 < n) (hz : z ∈ Set.Icc (-1:ℝ) 0) :
    |halfSlope (-1) n z| ≤ 5*n := by
  exact half_bound hn (by norm_num) ⟨hz.1,by linarith [hz.2]⟩ (by simp [abs_of_nonpos hz.2])

theorem right_shield (hn : 0 < n) (hz : z ∈ Set.Icc (0:ℝ) 1) :
    |halfSlope 1 n z| ≤ 5*n := by
  exact half_bound hn (by norm_num) ⟨by linarith [hz.1],hz.2⟩ (by simp [abs_of_nonneg hz.1])

theorem band_direct (hd : Width δ) (i : Fin m) :
    aGram m δ i i ≤ (12*degree i)^2 / δ := by
  have hn : 0 < degree i := Nat.succ_pos _
  have hf (z : ℝ) (hz : z ∈ Set.Icc (0:ℝ) 1) : |foldSlope (degree i) z| ≤ 10*degree i := by
    unfold foldSlope
    apply (abs_add_le _ _).trans
    have he : z-1 ∈ Set.Icc (-1:ℝ) 0 := ⟨by linarith [hz.1],by linarith [hz.2]⟩
    linarith [left_shield hn he,right_shield hn hz]
  rw [band_entry]
  apply (add_le_add (add_le_add (intGram_diag i (by norm_num) (fun _ => left_shield hn))
    (intGram_diag i (by norm_num) (fun _ => right_shield hn)))
    (mul_le_mul_of_nonneg_left (intGram_diag i (by norm_num) hf)
      (one_div_nonneg.mpr hd.1.le))).trans
  rw [le_div_iff₀ hd.1,add_mul, mul_right_comm (1/δ),one_div_mul_cancel hd.1.ne']
  linarith only [mul_le_mul_of_nonneg_right hd.2 (sq_nonneg (degree i:ℝ)),sq_nonneg (degree i:ℝ)]

theorem band_energies (hd : 0 < δ) (x : Vec m) :
    0 ≤ quad (aGram m δ) x ∧
    (∫ z in (-1:ℝ)..0, bandSum x (halfSlope (-1)) z ^ 2) ≤ aNorm δ x ^ 2 ∧
    (∫ z in (0:ℝ)..1, bandSum x (halfSlope 1) z ^ 2) ≤ aNorm δ x ^ 2 := by
  have ht (a b : ℝ) (h : a ≤ b) (f : ℕ → ℝ → ℝ) :
      0 ≤ ∫ z in a..b, bandSum x f z ^ 2 :=
    intervalIntegral.integral_nonneg h (fun _ _ => sq_nonneg _)
  have hl := ht (-1) 0 (by norm_num) (halfSlope (-1))
  have hr := ht 0 1 zero_le_one (halfSlope 1)
  have hf := mul_nonneg (one_div_nonneg.mpr hd.le) (ht 0 1 zero_le_one foldSlope)
  have hp : 0 ≤ quad (aGram m δ) x := by rw [band_quad]; linarith
  refine ⟨hp,?_⟩
  rw [aNorm,sq_sqrt hp,band_quad]
  constructor <;> linarith

end Img.Proofs
