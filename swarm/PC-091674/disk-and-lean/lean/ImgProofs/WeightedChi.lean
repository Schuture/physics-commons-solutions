import ImgProofs.BandPoint
import ImgProofs.Regular
import ImgProofs.LineLower

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m : ℕ} {δ : ℝ}

theorem diff_sq_int (δ : ℝ) (a b : Source) :
    Integrable (fun x => (lineImage δ a x - lineImage δ b x)^2) := by
  let f (x : ℝ) := lineImage δ a x - lineImage δ b x
  have hf : Continuous f := (image_cont _ _).sub (image_cont _ _)
  have hi : Integrable f := (image_int _ _).sub (image_int _ _)
  refine (hi.abs.const_mul (2*((3+2*δ^2)/π))).mono' (hf.pow 2).aestronglyMeasurable
    (ae_of_all _ fun x => ?_)
  have h (a : Source) : |lineImage δ a x| ≤ (3+2*δ^2)/π := by
    have h0 := (line_density (line_transfer δ) a).nonneg x
    rw [abs_of_nonneg h0]
    exact (le_mul_of_one_le_left h0 (le_add_of_nonneg_right (sq_nonneg _))).trans
      (image_envelope _ _ _)
  have he : |f x| ≤ 2*((3+2*δ^2)/π) := (abs_sub _ _).trans (by linarith [h a,h b])
  change ‖f x^2‖ ≤ _ * |f x|
  rw [norm_eq_abs,abs_of_nonneg (sq_nonneg _),← sq_abs,sq]
  exact mul_le_mul_of_nonneg_right he (abs_nonneg _)

theorem camera_weighted_chi (hd : Width δ) (a b : Source)
    (hf : ∀ x, baseLine δ x / 8 ≤ lineImage δ b x) :
    (∀ x, 0 < lineImage δ b x) ∧
    Integrable (fun x => (lineImage δ a x - lineImage δ b x)^2 / lineImage δ b x) ∧
    chiInt (lineImage δ a) (lineImage δ b) ≤ 133120*π *
      wEnergy δ (fun x => lineImage δ a x - lineImage δ b x) := by
  have hπ := pi_pos
  let p (x) := lineImage δ a x - lineImage δ b x
  have hw : Integrable (fun x => noiseWeight δ x * p x^2) :=
    wEnergy_int hd ((regular_image hd a).sub (regular_image hd b))
  have hi : Integrable (fun x => (1+noiseWeight δ x) * p x^2) := by
    simp only [add_mul,one_mul]
    exact (diff_sq_int _ _ _).add hw
  have hlo (x : ℝ) : 1/(2048*π) ≤ (1+noiseWeight δ x) * lineImage δ b x := by
    have hn := weight_nn δ x
    refine le_trans ?_ (mul_le_mul_of_nonneg_left (hf x) (by positivity))
    rw [← mul_div_assoc,show 1/(2048*π) = 1/(256*π)/8 by ring]
    exact div_le_div_of_nonneg_right (base_floor hd _) (by norm_num)
  have hpos (x : ℝ) : 0 < lineImage δ b x :=
    pos_of_mul_pos_right (lt_of_lt_of_le (by positivity) (hlo x)) (add_nonneg
      (by norm_num) (weight_nn _ _))
  obtain ⟨hint,hχ⟩ := weighted_chi (line_density (line_transfer _) a) (line_density
    (line_transfer _) b) (w:=fun x => 1+noiseWeight δ x) (by positivity : 0 < 1/(2048*π))
    hpos hlo hi
  refine ⟨hpos,hint,?_⟩
  have hb := hχ.trans (mass_weight hd (diff_sq_int δ a b) hw (line_diff_point δ a b))
  rw [one_div,inv_mul_eq_div,div_le_iff₀ (by positivity)] at hb
  exact hb.trans_eq (by ring)

theorem packet_positive {v : Vec m} (hv : ∑ j, |v j| ≤ 11/10) (u : ℝ) (b : Bool) :
    1/8 ≤ angularTilt (packetC v) b u := by
  have hs : |packetC v u| ≤ (3/2)*(11/10) := by
    refine (Finset.abs_sum_le_sum_abs _ _).trans (le_trans ?_
      (mul_le_mul_of_nonneg_left hv (by norm_num : (0:ℝ) ≤ 3/2)))
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    rw [abs_mul,mul_comm]
    exact mul_le_mul_of_nonneg_right (chebC_abs _ _) (abs_nonneg _)
  unfold angularTilt
  split <;> linarith [abs_le.mp hs]

theorem tilted_mean {v : Vec m} (hv : ∑ j, |v j| ≤ 11/10) (b : Bool)
    {f : ℝ → ℝ} (_hf : Continuous f) :
    (∫ u, f u.val ∂tiltedArc (packetC v) b) =
      arcMean (fun u => angularTilt (packetC v) b u * f u) := by
  have hc : Continuous (fun u : Point => angularTilt (packetC v) b u.val) := by
    have hp : Continuous (fun u : Point => packetC v u.val) := (packet_cont v).comp continuous_subtype_val
    unfold angularTilt
    fun_prop
  have hp (u : Point) : 0 ≤ angularTilt (packetC v) b u.val :=
    le_trans (by norm_num) (packet_positive hv _ _)
  rw [tiltedArc,integral_withDensity_eq_integral_toReal_smul hc.measurable.ennreal_ofReal
    (ae_of_all _ fun _ => ENNReal.ofReal_lt_top)]
  simp only [arcMean,ENNReal.toReal_ofReal (hp _),smul_eq_mul]

theorem tilted_eval {v : Vec m} (hv : ∑ j, |v j| ≤ 11/10) (b : Bool)
    {f : ℝ → ℝ} (hf : Continuous f) :
    (∫ u, f u.val ∂tiltedArc (packetC v) b) =
      arcMean f + ((if b then (1:ℝ) else -1)/2)*arcMean (fun u => packetC v u * f u) := by
  let c : ℝ := (if b then (1:ℝ) else -1)/2
  have he (u : ℝ) : angularTilt (packetC v) b u * f u = f u + c * (packetC v u * f u) := by
    unfold angularTilt c
    ring
  rw [tilted_mean hv b hf]
  simp only [he]
  rw [arc_add hf (g:=fun u => c * (packetC v u * f u))
    (continuous_const.mul ((packet_cont v).mul hf)),arc_mul]

theorem tilted_sources {v : Vec m} (hv : ∑ j, |v j| ≤ 11/10) (δ : ℝ) :
    ∃ a : Bool → Source, (∀ b, (a b).val = tiltedArc (packetC v) b) ∧
    (∀ x, baseLine δ x / 8 ≤ lineImage δ (a false) x) ∧
    (∀ x, lineImage δ (a true) x - lineImage δ (a false) x = synthesis δ v x) ∧
    (∀ j, slitBeta m (a true) j - slitBeta m (a false) j = dot (thetaC m j) v) := by
  have hp (b) : IsProbabilityMeasure (tiltedArc (packetC v) b) := by
    rw [isProbabilityMeasure_iff, ← ENNReal.toReal_eq_one_iff]
    have h := tilted_eval hv b (f:=fun _ => 1) continuous_const
    simpa [mul_one,packet_zero,arc_const,integral_const,Measure.real] using h
  let a (b) : Source := ⟨_,hp b⟩
  have diff {f : ℝ → ℝ} (hf : Continuous f) :
      allObjects.integral (a true) f - allObjects.integral (a false) f =
        arcMean (fun u => packetC v u * f u) := by
    change (∫ u, f u.val ∂tiltedArc (packetC v) true) -
      (∫ u, f u.val ∂tiltedArc (packetC v) false) = _
    rw [tilted_eval hv _ hf,tilted_eval hv _ hf]
    norm_num
    ring
  refine ⟨a,fun _ => rfl,?_,?_,?_⟩
  · intro x
    change arcMean (slitPSF δ x) / 8 ≤ (∫ u, slitPSF δ x u.val ∂tiltedArc (packetC v) false)
    rw [tilted_mean hv _ (psf_cont _ _),div_eq_inv_mul,← arc_mul]
    refine arc_mono (continuous_const.mul (psf_cont _ _))
      ((show Continuous (angularTilt (packetC v) false) by
        have := packet_cont v; unfold angularTilt; fun_prop).mul (psf_cont _ _)) fun u => ?_
    exact mul_le_mul_of_nonneg_right (by rw [← one_div]; exact packet_positive hv _ _) (base_pos _)
  · intro x
    rw [lineImage,lineImage,diff (psf_cont _ _),packet_mean _ (psf_cont _ _)]
    rfl
  · intro j
    have he (i : Fin m) : cMoment m (a true) i - cMoment m (a false) i = v i := by
      rw [cMoment,cMoment,diff (chebC_cont _),packet_moment]
    rw [target_chebC,target_chebC,add_sub_add_left_eq_sub,dot,dot,dot,← Finset.sum_sub_distrib]
    simp only [← mul_sub,he]

end Img.Proofs
