import ImgProofs.WindowFT
import ImgProofs.BandPoint

noncomputable section
namespace Img.Proofs
open MeasureTheory Real Filter
open scoped Topology InnerProductSpace
variable {δ L h : ℝ} {p : ℝ → ℝ} {d : ℝ → ℂ}

theorem secant_bound (hl : ∀ t s, ‖cameraG p t-cameraG p s‖ ≤ L*|t-s|) (hh : 0 < h) (z : ℝ) :
    ‖secantG p h z‖ ≤ L := by
  rw [secantG,norm_smul,Real.norm_eq_abs,abs_of_pos (inv_pos.mpr hh),inv_mul_le_iff₀ hh]
  have ht := hl (z+h) z
  rwa [add_sub_cancel_left,abs_of_pos hh,mul_comm] at ht

theorem secant_limit (S : Slopes p d) (a : ℝ) :
    Tendsto (fun h => ∫ z, freqPair (secantG p h) a z) (𝓝[>] 0)
      (𝓝 (∫ z, freqPair d a z)) := by
  obtain ⟨L,hL,hl⟩ := S.lip
  have hc : Continuous (cameraG p) :=
    (show LipschitzWith ⟨L,hL⟩ (cameraG p) by
      apply lipschitzWith_iff_dist_le_mul.mpr
      intro x y; rw [dist_eq_norm,Real.dist_eq]; exact hl x y).continuous
  refine tendsto_integral_filter_of_dominated_convergence _ ?_ ?_ (window_int 2 (L^2)) ?_
  · refine Eventually.of_forall fun h => Continuous.aestronglyMeasurable ?_
    unfold freqPair secantG; fun_prop
  · filter_upwards [self_mem_nhdsWithin,eventually_nhdsWithin_of_eventually_nhds
      (gt_mem_nhds (show (0:ℝ) < 1 by norm_num))] with h hh hu
    refine ae_of_all _ fun z => ?_
    by_cases hz : z ∈ Set.Icc (-2:ℝ) 2
    · rw [Set.indicator_of_mem hz,freqPair,sq]
      exact (norm_inner_le_norm _ _).trans (mul_le_mul (secant_bound hl hh _)
        (secant_bound hl hh _) (norm_nonneg _) hL)
    have hz' : 2 ≤ |z| := le_of_not_gt fun he => hz (abs_le.mp he.le)
    rw [Set.indicator_of_notMem hz,freqPair,secant_out S hh (le_of_lt hu) hz',inner_zero_left,
      norm_zero]
  · have hs := (measurePreserving_add_right volume a).quasiMeasurePreserving.ae S.slope
    filter_upwards [S.slope,hs] with z hz hw
    exact hz.tendsto_slope_zero_right.inner (𝕜:=ℂ) hw.tendsto_slope_zero_right

theorem time_square_int (hd : Width δ) (hc : Continuous p)
    (hw : Integrable (fun x => noiseWeight δ x * p x^2)) :
    Integrable (fun x => (x*p x)^2) := by
  refine (hw.const_mul 2).mono' (by fun_prop) (ae_of_all _ fun x => ?_)
  rw [Real.norm_eq_abs,abs_of_nonneg (sq_nonneg _),mul_pow,← mul_assoc]
  apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
  have := hd.1
  rw [noiseWeight,← mul_div_assoc,le_div_iff₀ (by positivity)]
  have hs : sin x ^ 2 ≤ 1 := by simpa using pow_le_pow_left₀ (abs_nonneg _) (abs_sin_le_one x) 2
  exact (mul_le_mul_of_nonneg_left (show sin x^2 + δ^2 ≤ 2 by nlinarith [hd.2])
    (sq_nonneg _)).trans_eq (mul_comm _ _)

theorem time_limit (hc : Continuous p) (hi : Integrable (fun x => (x*p x)^2)) (a : ℝ) :
    Tendsto (fun h => ∫ x, timePair p h a x) (𝓝[>] 0)
      (𝓝 (∫ x, phaseWave (2*a) x * (↑((x*p x)^2):ℂ))) := by
  refine tendsto_integral_filter_of_dominated_convergence _ ?_ ?_ hi ?_
  · refine Eventually.of_forall fun h => Continuous.aestronglyMeasurable ?_
    have := continuous_sinc
    unfold timePair phaseWave
    fun_prop
  · refine Eventually.of_forall fun h => ae_of_all _ fun x => ?_
    rw [timePair,norm_mul,phaseWave_norm,one_mul,Complex.norm_real,Real.norm_eq_abs,
      abs_of_nonneg (sq_nonneg _),mul_pow,mul_pow,mul_pow]
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
    exact mul_le_of_le_one_right (sq_nonneg _) (by
      simpa using pow_le_pow_left₀ (abs_nonneg _) (abs_sinc_le_one (h*x)) 2)
  · refine ae_of_all _ fun x => ?_
    have he : Continuous (fun h => timePair p h a x) := by
      have := continuous_sinc
      unfold timePair
      fun_prop
    have hx : timePair p 0 a x = phaseWave (2*a) x * (↑((x*p x)^2):ℂ) := by simp [timePair]
    rw [← hx]
    exact he.continuousWithinAt

theorem harmonic_overlap (hd : Width δ) (hc : Continuous p) (hi : Integrable p)
    (hw : Integrable (fun x => noiseWeight δ x * p x^2)) (S : Slopes p d) (n : ℕ) :
    4*π*harmonicCost p n = (∫ z, freqPair d n z).re := by
  have ht := time_square_int hd hc hw
  have he := (time_limit hc ht n).const_mul (4*(π:ℂ))
  have h : (4*(π:ℂ))*(∫ x, phaseWave (2*n) x * (↑((x*p x)^2):ℂ)) =
      ∫ z, freqPair d n z := by
    refine tendsto_nhds_unique (he.congr' ?_) (secant_limit S n)
    filter_upwards [self_mem_nhdsWithin,eventually_nhdsWithin_of_eventually_nhds
      (gt_mem_nhds (show (0:ℝ) < 1 by norm_num))] with h hh hu
    exact secant_parseval hc hi S hh (le_of_lt hu) _
  rw [← h,← Complex.ofReal_ofNat (n:=4),← Complex.ofReal_mul,Complex.re_ofReal_mul,
    real_integral (f:=fun x => phaseWave (2*n) x * (↑((x*p x)^2):ℂ)) (wave_integrable ht.ofReal _)]
  unfold harmonicCost
  congr 1
  apply integral_congr_ae
  filter_upwards with x
  rw [Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,mul_zero,sub_zero,phaseWave,
    Complex.exp_re,Complex.mul_I_re,Complex.ofReal_im,neg_zero,Real.exp_zero,one_mul,
    Complex.mul_I_im,Complex.ofReal_re,neg_mul,cos_neg,mul_comm]

end Img.Proofs
