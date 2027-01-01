import ImgProofs.KernelBounds
import ImgProofs.PupilConvergence

noncomputable section
namespace Img.Proofs
open MeasureTheory Real Filter
open scoped ComplexConjugate InnerProductSpace Topology
variable {i j l : ℕ} {δ : ℝ}
attribute [local instance] arcsine_prob slit_probability

theorem phase_leg (i l : ℕ) :
    (rawLeg i l:ℂ) * ⟪(-Complex.I)^i,(-Complex.I)^l⟫_ℂ = ↑(rawLeg i l * raySign i l) := by
  by_cases h : rawLeg i l = 0
  · simp [h]
  obtain ⟨ha,hb⟩ := raw_leg_rows.support _ _ h
  have he : (-Complex.I)^l = (↑(raySign i l):ℂ) • (-Complex.I)^i := by
    simp only [raySign,Complex.ofReal_pow,Complex.ofReal_neg,Complex.ofReal_one,smul_eq_mul]
    calc
      _ = (-Complex.I)^(2*((l-i)/2)+i) := by rw [show 2*((l-i)/2)+i=l by omega]
      _ = _ := by rw [pow_add,pow_mul,neg_sq,Complex.I_sq]
  rw [he,inner_smul_right,inner_self_eq_norm_sq_to_K]
  simp [norm_pow]

theorem power_inner (i l : ℕ) (u : Point) :
    ⟪fieldL2 (pupilBasis i),fieldL2 (powerWave l 0 0 u)⟫_ℂ =
      ↑(√(2*i+1:ℝ)*rawLeg i l*raySign i l*u.val^l) := by
  have he (t : Point) : ⟪pupilBasis i t,powerWave l 0 0 u t⟫_ℂ =
      (↑(legendre i t.val*t.val^l):ℂ) *
        (↑(√(2*i+1:ℝ)*u.val^l) * ⟪(-Complex.I)^i,(-Complex.I)^l⟫_ℂ) := by
    simp only [pupilBasis,ContinuousMap.coe_mk,phasedLeg,legCoord,powerWave,bareLeg,legendre,
      cheb_zero,pow_zero,Complex.ofReal_one,mul_one,mul_pow,RCLike.inner_apply,
      map_mul,Complex.conj_ofReal]
    push_cast
    ring
  rw [field_inner]
  simp only [he,integral_mul_const,integral_complex_ofReal,raw_leg_eq]
  rw [mul_left_comm,phase_leg]
  push_cast
  ring

theorem chebC_lambda (j : ℕ) (u : ℝ) : chebC j u = chebΛ j * chebT j u := by
  by_cases h : j=0
  · simp [h,chebΛ,chebC,cheb_zero]
  · simp [h,chebΛ,chebC]

theorem power_coeff (i j l : ℕ) : coeffLinear i j (powerWave l 0 0) =
    √(2*i+1:ℝ)*rawLeg i l*raySign i l*chebΛ j*rawCheb j l := by
  change (∫ u, responseAt i j (powerWave l 0 0) u ∂arcsine) = _
  rw [rawCheb,arcMean,← integral_const_mul]
  apply integral_congr_ae
  filter_upwards with u
  rw [responseAt,power_inner,Complex.ofReal_re,chebC_lambda]
  ring

def pupilEntry (δ : ℝ) (i j : ℕ) :=
  rootS δ i * legΛ i * fourierK rawLeg δ i j * (rootS δ j * chebΛ j)

theorem coeff_term (hd : Width δ) (i j l : ℕ) :
    δ^l / (l.factorial:ℝ) * coeffLinear i j (powerWave l 0 0) =
    rootS δ i * legΛ i * xProduct rawLeg δ i j l * (rootS δ j * chebΛ j) := by
  have hd' : δ^l / (l.factorial:ℝ) = 2^l * 2^l * rootS δ l ^ 2 := by
    rw [root_sq hd.1,scale,← mul_pow,show (2:ℝ)*2=4 by norm_num,div_pow]
    field_simp
  rw [hd',power_coeff,xProduct,scaledX,scaledX,legΛ,cheb_power]
  have := root_pos hd.1 i
  have := root_pos hd.1 j
  have := raw_leg_rows.pos i
  field_simp

theorem coeff_scaled (hd : Width δ) (i j : ℕ) :
    coeffLinear i j (incident δ) = pupilEntry δ i j := by
  have h : Tendsto (fun N => coeffLinear i j (waveTaylor N δ)) atTop
      (𝓝 (coeffLinear i j (incident δ))) := by
    rw [tendsto_iff_dist_tendsto_zero]
    have ht := tendsto_pow_atTop_nhds_zero_of_lt_one
      (by norm_num : 0 ≤ (1/4:ℝ)) (by norm_num)
    refine squeeze_zero (fun _ => dist_nonneg) (fun N => ?_)
      (show Tendsto (fun N => 2*((1/4:ℝ)^N*2)) atTop (𝓝 0) by
        simpa using (ht.mul_const 2).const_mul 2)
    rw [dist_comm,dist_eq_norm,← map_sub]
    exact (coeff_size i j _).trans (mul_le_mul_of_nonneg_left (taylor_approx hd N) (by norm_num))
  have hg := ((leg_bounds hd).series i j).1.hasSum
  have hx := ((hg.mul_left (rootS δ i*legΛ i)).mul_right (rootS δ j * chebΛ j)).tendsto_sum_nat
  simp only [waveTaylor,map_sum,map_smul,smul_eq_mul,coeff_term hd] at h
  exact tendsto_nhds_unique h hx

theorem pupil_entry (hd : Width δ) {n : ℕ} (i j : Fin n) :
    pupilB n δ i j = pupilEntry δ i j := by rw [← coeff_incident,coeff_scaled hd]

end Img.Proofs
