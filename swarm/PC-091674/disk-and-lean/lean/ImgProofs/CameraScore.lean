import ImgProofs.WeightedGram
import ImgProofs.DensityAverage

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m n : ℕ} {δ τ : ℝ} {A : Square m}

theorem cam_bias_identity (hd : Width δ) (ha : ∀ j, act (wGram m δ) (A j) = thetaC m j)
    (a : Source) (v : Vec m) (j : Fin m) :
    densityMean (lineImage δ a) (wReadout δ A) j - slitBeta m a j =
      dot (thetaC m j) v + wPair δ (synthesis δ (A j)) (remainder δ a v) := by
  have hp := line_density (line_transfer δ) a
  have hm := score_mean hd (regular_image hd a) (A j)
  have hb := (score_mean hd (regular_base hd) (A j)).val
  have hx := xp_add (xp_const hp (thetaOffset m j)) (xp_sub hm
    (xp_const hp (expectation (baseLine δ) (wScore δ (A j)))))
  have he : densityMean (lineImage δ a) (wReadout δ A) j = _ := hx.val
  have ht := regular_syn hd (A j)
  unfold remainder
  rw [he,hb,target_chebC,
    wPair_sub hd ht ((regular_image hd a).sub (regular_base hd)) (regular_syn hd _),
    wPair_sub hd ht (regular_image hd a) (regular_base hd),wPair_gram hd,ha]
  simp only [dot,Pi.add_apply,mul_add,Finset.sum_add_distrib]
  ring

theorem cam_bias_sum (hd : Width δ) (ha : ∀ j, act (wGram m δ) (A j) = thetaC m j)
    (a : Source) (v : Vec m) :
    sqDist (densityMean (lineImage δ a) (wReadout δ A)) (slitBeta m a) ≤
      2 * (lenSq (act (thetaC m) v) +
        (∑ j, wEnergy δ (synthesis δ (A j))) * wEnergy δ (remainder δ a v)) := by
  let r := fun j => wPair δ (synthesis δ (A j)) (remainder δ a v)
  have he : lenSq r ≤ (∑ j, wEnergy δ (synthesis δ (A j))) * wEnergy δ (remainder δ a v) := by
    rw [Finset.sum_mul]
    exact Finset.sum_le_sum fun _ _ => wPair_sq hd (regular_syn hd _) (regular_rem hd _ _)
  simp only [sqDist,cam_bias_identity hd ha a v]
  exact (lenSq_add_le (act (thetaC m) v) r).trans
    (mul_le_mul_of_nonneg_left (add_le_add le_rfl he) (by norm_num))

theorem cam_score_moments (hd : Width δ) (a : Source) (A : Square m) (j : Fin m) :
    Expect (lineImage δ a) (fun x => wReadout δ A x j)
      (densityMean (lineImage δ a) (wReadout δ A) j) ∧
    ∃ r, Expect (lineImage δ a) (fun x => wReadout δ A x j ^ 2) r ∧
      r - densityMean (lineImage δ a) (wReadout δ A) j ^ 2 ≤ 8 * wEnergy δ (synthesis δ (A j)) := by
  have hp := line_density (line_transfer δ) a
  have hm := score_mean hd (regular_image hd a) (A j)
  obtain ⟨r,hr,hv⟩ := score_sq hd a (A j)
  let c := expectation (baseLine δ) (wScore δ (A j)) - thetaOffset m j
  have he (x) : wScore δ (A j) x - c = wReadout δ A x j := by
    unfold c wReadout
    ring
  have hx := xp_congr (xp_sub hm (xp_const hp c)) he rfl
  have hy := xp_shifted_square hp hm hr c
  have heq : densityMean (lineImage δ a) (wReadout δ A) j = _ := hx.val
  refine ⟨⟨hx.int,rfl⟩,_,xp_congr hy (fun x => congrArg (· ^ 2) (he x)) rfl,?_⟩
  rw [heq]
  nlinarith [sq_nonneg (wPair δ (synthesis δ (A j)) (lineImage δ a))]

/-- Finite sufficient condition for the estimator of (S:camest), with the
dual weights obtained by solving K a^j = Θ_j. -/
theorem weighted_readout (hd : Width δ) (ha : ∀ j, act (wGram m δ) (A j) = thetaC m j)
    {R B T : ℝ} (hs : (∑ j, wEnergy δ (synthesis δ (A j))) ≤ R)
    (ht : ∀ a, ∃ v : Vec m, lenSq (act (thetaC m) v) ≤ B ∧ wEnergy δ (remainder δ a v) ≤ T)
    (hn : 0 < n) (h : 8 * R ≤ (τ^2-2*(B+R*T))*n) :
    densitySuccess (slitBeta m) (lineImage δ) τ n := by
  have hm : Measurable (wReadout δ A) := by
    refine Measurable.of_eval fun j => ?_
    exact (continuous_const.add (((weight_cont hd).mul
      (regular_syn hd (A j)).cont).sub continuous_const)).measurable
  have hR : 0 ≤ R := le_trans (Finset.sum_nonneg fun _ _ => wEnergy_nn _ _) hs
  choose z hz hv using fun a j => (cam_score_moments hd a A j).2
  refine density_sufficient (fun a => line_density (line_transfer _) a) hm
    (fun a j => (cam_score_moments hd a A j).1) hz ?_ ?_ hn h
  · intro a
    obtain ⟨v,hv₁,hv₂⟩ := ht a
    exact (cam_bias_sum hd ha a v).trans (mul_le_mul_of_nonneg_left
      (add_le_add hv₁ (mul_le_mul hs hv₂ (wEnergy_nn _ _) hR)) (by norm_num))
  · intro a
    apply le_trans _ (mul_le_mul_of_nonneg_left hs (by norm_num : (0:ℝ) ≤ 8))
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun j _ => hv a j

end Img.Proofs
