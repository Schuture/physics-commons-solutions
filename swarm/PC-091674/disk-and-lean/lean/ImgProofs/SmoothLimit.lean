import ImgProofs.Smoothing
import ImgProofs.SpinComparison

noncomputable section
namespace Img.Proofs
open MeasureTheory Set Filter
open scoped Topology
attribute [local instance] slit_probability
variable {δ ε : ℝ}

theorem smooth_near (n : ℕ) (v : Point × Point) :
    dist (smoothMap n v) v.1 ≤ noiseFrac n*2 := by
  rw [Subtype.dist_eq,Real.dist_eq]
  change |(1-noiseFrac n)*v.1.val+noiseFrac n*v.2.val-v.1.val| ≤ _
  rw [show (1-noiseFrac n)*v.1.val+noiseFrac n*v.2.val-v.1.val =
    noiseFrac n*(v.2.val-v.1.val) by ring,abs_mul,abs_of_pos (frac_pos n)]
  exact mul_le_mul_of_nonneg_left ((abs_sub _ _).trans (by linarith [point_abs v.1,point_abs v.2]))
    (frac_pos _).le

theorem smooth_uniform {Y : Type} [PseudoMetricSpace Y] {f : Point → Y}
    (h : Continuous f) (he : 0 < ε) :
    ∀ᶠ n in atTop, ∀ v : Point × Point, dist (f (smoothMap n v)) (f v.1) < ε := by
  obtain ⟨r,hr,hf⟩ := Metric.uniformContinuous_iff.mp (CompactSpace.uniformContinuous_of_continuous h) ε he
  have ht : Tendsto noiseFrac atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  filter_upwards [ht.eventually (gt_mem_nhds (show 0 < r/2 by positivity))] with n hn
  exact fun v => hf ((smooth_near n v).trans_lt (by linarith))

theorem smooth_bound (a : Source) (n : ℕ) {f : Point → ℝ} (hf : Continuous f)
    (h : ∀ v : Point × Point, |f (smoothMap n v) - f v.1| ≤ ε) :
    |(∫ u, f u ∂(smoothed a n).val) - (∫ u, f u ∂a.val)| ≤ ε := by
  have := a.property
  let μ := a.val.prod uniformSlit
  have hu : (∫ v, f v.1 ∂μ) = ∫ u, f u ∂a.val := by
    unfold μ; rw [integral_fun_fst,probReal_univ,one_smul]
  have hi {g : Point × Point → ℝ} (hg : Continuous g) : Integrable g μ :=
    integrableOn_univ.mp (hg.continuousOn.integrableOn_compact isCompact_univ)
  change |(∫ u, f u ∂μ.map (smoothMap n)) - _| ≤ _
  rw [integral_map (smooth_cont n).measurable.aemeasurable hf.aestronglyMeasurable,
    ← hu,← integral_sub (hi (g:=fun v => f (smoothMap n v)) (hf.comp (smooth_cont n))) (hi (g:=fun v => f v.1) (hf.comp continuous_fst)),← Real.norm_eq_abs]
  simpa only [probReal_univ,mul_one] using! norm_integral_le_of_norm_le_const (μ:=μ)
    (f:=fun v => f (smoothMap n v)-f v.1) (C:=ε)
    (ae_of_all _ (fun v => by rw [Real.norm_eq_abs]; exact h v))

theorem smooth_weak (a : Source) {f : Point → ℝ} (hf : Continuous f) :
    Tendsto (fun n => ∫ u, f u ∂(smoothed a n).val) atTop (𝓝 (∫ u, f u ∂a.val)) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  filter_upwards [smooth_uniform hf (half_pos hε)] with n hn
  rw [Real.dist_eq]
  exact (smooth_bound a n hf (fun v => by rw [← Real.dist_eq]; exact (hn v).le)).trans_lt
    (half_lt_self hε)

theorem smooth_beta (a : Source) (m : ℕ) :
    Tendsto (fun n => slitBeta m (smoothed a n)) atTop (𝓝 (slitBeta m a)) := by
  exact tendsto_pi_nhds.mpr fun i => smooth_weak a ((legCoord_cont (degree i)).comp continuous_subtype_val)

def ScoresClose (P Q : Incident) (ε : ℝ) :=
  ∀ {Y : Type} [Fintype Y] (B : Effects Point Y), POVM uniformSlit B →
    ∀ t : Y → ℝ, IsLaw t → ∀ g : Y → ℝ, (∀ y, |g y| ≤ 1) →
      |ev (fun x => P (B x) (t x)) g - ev (fun x => Q (B x) (t x)) g| ≤ 2*ε

theorem scene_close (a : Source) (δ : ℝ) (he : 0 < ε) :
    ∀ᶠ n in atTop, ScoresClose (scene δ (smoothed a n)) (scene δ a) ε := by
  filter_upwards [smooth_uniform ((plane_continuous δ).comp continuous_subtype_val) he] with n hn
  intro Y _ B hB t ht g hg
  have hm (a : Source) := fieldScore_mean hB g a (δ:=δ)
    (p:=fun x => scene δ a (B x) (t x)) (fun _ => rfl)
  rw [← hm,← hm]
  refine smooth_bound _ _ ((fieldScore_cont hB g _).comp continuous_subtype_val) (fun v => ?_)
  let u := plane δ (smoothMap n v).val
  let w := plane δ v.1.val
  have hu (x) : ‖fieldL2 (plane δ x)‖ = 1 := by
    apply (sq_eq_sq₀ (norm_nonneg _) zero_le_one).mp
    rw [field_energy,plane_energy,one_pow]
  have hv : ‖fieldL2 u - fieldL2 w‖ ≤ ε := by
    rw [← map_sub]
    apply le_trans _ (show ‖u-w‖ ≤ ε by rw [← dist_eq_norm]; exact (hn v).le)
    exact le_of_sq_le_sq ((field_energy _).trans_le (energy_bound _)) (norm_nonneg _)
  apply (score_difference hB g hg u w).trans
  unfold u w at *
  rw [hu,hu]
  linarith

end Img.Proofs
