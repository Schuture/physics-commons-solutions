import ImgProofs.BandDerivative

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m : ℕ} {a b δ : ℝ}

def foldSlope (n : ℕ) (x : ℝ) := halfSlope 1 n x + halfSlope (-1) n (x-1)

theorem fold_cont (n : ℕ) : Continuous (foldSlope n) :=
  (half_cont _ _).add ((half_cont _ _).comp (continuous_id'.sub continuous_const))

def intGram (m : ℕ) (a b : ℝ) (f : ℕ → ℝ → ℝ) : Square m :=
  fun i j => ∫ x in a..b, f (degree i) x * f (degree j) x

theorem pair_ae {f g : ℕ → ℝ → ℝ} (hab : a ≤ b)
    (h : ∀ n, 0 < n → ∀ x ∈ Set.Ioo a b, f n x = g n x) (i j : Fin m) :
    (fun x => f (degree i) x * f (degree j) x) =ᵐ[volume.restrict (Set.uIoc a b)]
      (fun x => g (degree i) x * g (degree j) x) := by
  rw [Set.uIoc_of_le hab,← Measure.restrict_congr_set Ioo_ae_eq_Ioc]
  filter_upwards [ae_restrict_mem measurableSet_Ioo] with x hx
  rw [h (degree i) (Nat.succ_pos _) _ hx,h (degree j) (Nat.succ_pos _) _ hx]

theorem band_entry (δ : ℝ) (i j : Fin m) :
    aGram m δ i j = intGram m (-1) 0 (halfSlope (-1)) i j +
      intGram m 0 1 (halfSlope 1) i j + (1/δ)*intGram m 0 1 foldSlope i j := by
  have hl := pair_ae (f:=bandDeriv) (g:=halfSlope (-1)) (a:=-1) (b:=0)
    (by norm_num) (fun _ hn _ hz => band_neg hn hz) i j
  have hr := pair_ae (f:=bandDeriv) (g:=halfSlope 1) (a:=0) (b:=1)
    (by norm_num) (fun _ hn _ hz => band_pos hn hz) i j
  have hf := pair_ae (f:=folded) (g:=foldSlope) (a:=0) (b:=1)
    (by norm_num) (fun n hn x hz => by
      have hx : x-1 ∈ Set.Ioo (-1:ℝ) 0 := ⟨by linarith [hz.1],by linarith [hz.2]⟩
      rw [folded,band_pos hn hz,band_neg hn hx,foldSlope]) i j
  have hint (r : ℝ) (a b : ℝ) :
      IntervalIntegrable (fun x => halfSlope r (degree i) x * halfSlope r (degree j) x)
        volume a b := ((half_cont _ _).mul (half_cont _ _)).intervalIntegrable _ _
  rw [aGram,← intervalIntegral.integral_add_adjacent_intervals
    ((hint _ _ _).congr_ae hl.symm) ((hint _ _ _).congr_ae hr.symm),
    intervalIntegral.integral_congr_ae_restrict hl,intervalIntegral.integral_congr_ae_restrict hr,
    intervalIntegral.integral_congr_ae_restrict hf]
  rfl

def bandSum (x : Vec m) (f : ℕ → ℝ → ℝ) (z : ℝ) := ∑ i, x i * f (degree i) z

theorem bandSum_cont (x : Vec m) {f : ℕ → ℝ → ℝ} (hf : ∀ i, Continuous (f i)) :
    Continuous (bandSum x f) :=
  continuous_finsetSum _ fun _ _ => continuous_const.mul (hf _)

theorem intGram_quad (a b : ℝ) (x : Vec m) {f : ℕ → ℝ → ℝ} (hf : ∀ i, Continuous (f i)) :
    quad (intGram m a b f) x = ∫ z in a..b, bandSum x f z ^ 2 := by
  have he (i : Fin m) :
      (∑ j, intGram m a b f i j * x j) = ∫ z in a..b, f (degree i) z * bandSum x f z := by
    simp only [bandSum,Finset.mul_sum,intGram]
    rw [intervalIntegral.integral_finsetSum (f:=fun j z => f (degree i) z *
      (x j * f (degree j) z)) (fun _ _ => ((hf _).mul (continuous_const.mul
        (hf _))).intervalIntegrable _ _)]
    apply Finset.sum_congr rfl
    intro j _
    rw [← intervalIntegral.integral_mul_const]
    apply intervalIntegral.integral_congr
    intro z _
    ring
  unfold quad
  simp_rw [he,← intervalIntegral.integral_const_mul]
  rw [← intervalIntegral.integral_finsetSum (f:=fun i z => x i *
    (f (degree i) z * bandSum x f z)) (fun _ _ => (continuous_const.mul
      ((hf _).mul (bandSum_cont x hf))).intervalIntegrable _ _)]
  apply intervalIntegral.integral_congr
  intro z _
  simp only [sq,← mul_assoc,← Finset.sum_mul]
  rfl

theorem band_quad (δ : ℝ) (x : Vec m) :
    quad (aGram m δ) x = (∫ z in (-1:ℝ)..0, bandSum x (halfSlope (-1)) z ^ 2) +
      (∫ z in (0:ℝ)..1, bandSum x (halfSlope 1) z ^ 2) +
      1/δ * (∫ z in (0:ℝ)..1, bandSum x foldSlope z ^ 2) := by
  rw [← intGram_quad _ _ _ (half_cont (-1)),← intGram_quad _ _ _ (half_cont 1),
    ← intGram_quad _ _ _ fold_cont]
  simp only [quad,band_entry,add_mul,mul_add,Finset.sum_add_distrib,Finset.mul_sum]
  congr 1
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  ring

end Img.Proofs
