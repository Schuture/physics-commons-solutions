import ImgProofs.CutOverlap
import ImgProofs.Born

noncomputable section
namespace Img.Proofs
open MeasureTheory Filter Real
open scoped Topology
variable {T Y : Type} [TopologicalSpace T] [CompactSpace T] [MeasurableSpace T]
  [BorelSpace T] [Fintype Y] {ν μ : Measure T} [IsProbabilityMeasure ν]
  [IsProbabilityMeasure μ] {B : Effects T Y}
  {N n m : ℕ} {δ e : ℝ}
attribute [local instance] slit_probability

omit [BorelSpace T] in
theorem effect_majorant (H : POVM ν B) (v : Beam T) (y : Y) :
    ‖B y v v‖ ≤ ‖v‖^2 := by
  rw [norm_eq_abs,abs_of_nonneg (H.pos _ _)]
  apply (Finset.single_le_sum (f:=fun y => B y v v) (fun _ _ => H.pos _ _)
    (Finset.mem_univ y)).trans
  rw [H.total]
  exact energy_bound _

theorem effect_limit (H : POVM ν B) {v : ℕ → T → Beam T} {w : T → Beam T}
    (hc : ∀ N, Continuous (v N)) (hp : ∀ u, Tendsto (fun N => v N u) atTop (𝓝 (w u)))
    (hb : ∃ K : ℝ, ∀ᶠ N in atTop, ∀ u, ‖v N u‖ ≤ K) (y : Y) :
    Tendsto (fun N => ∫ u, B y (v N u) (v N u) ∂μ) atTop (𝓝 (∫ u, B y (w u) (w u) ∂μ)) := by
  obtain ⟨K,hK⟩ := hb
  apply tendsto_integral_filter_of_dominated_convergence (fun _ => K^2)
  · exact Eventually.of_forall fun N => ((effect_continuous H y).comp
      (hc N)).aestronglyMeasurable
  · filter_upwards [hK] with N hN
    exact ae_of_all _ fun u => (effect_majorant H _ y).trans
      (pow_le_pow_left₀ (norm_nonneg _) (hN u) 2)
  · exact integrable_const _
  · exact ae_of_all _ fun u => ((effect_continuous H y).tendsto _).comp (hp u)

theorem cut_limit (h : UniformPupil δ) (u : Point) :
    Tendsto (fun N => pupilCut N δ u) atTop (𝓝 (plane δ u.val)) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨M,hM⟩ := h (ε/2) (by positivity)
  filter_upwards [eventually_ge_atTop M] with N hN
  rw [dist_eq_norm]
  exact (hM N hN u).trans_lt (by linarith)

theorem cut_bounded (h : UniformPupil δ) :
    ∀ᶠ N in atTop, ∀ u, ‖pupilCut N δ u‖ ≤ 2 := by
  obtain ⟨M,hM⟩ := h 1 one_pos
  filter_upwards [eventually_ge_atTop M] with N hN u
  have hp : ‖plane δ u.val‖ ≤ 1 := by
    apply (ContinuousMap.norm_le _ zero_le_one).mpr
    exact fun _ => (Complex.norm_exp_ofReal_mul_I _).le
  linarith [norm_le_norm_sub_add (pupilCut N δ u) (plane δ u.val),hM N hN u]

theorem product_cont (n : ℕ) : Continuous (productField (n:=n)) := by
  apply ContinuousMap.continuous_of_continuous_uncurry
  simp only [product_apply]
  fun_prop

theorem joint_cut_cont (N n : ℕ) (δ : ℝ) : Continuous (jointCut (n:=n) N δ) :=
  (product_cont n).comp (continuous_pi fun r => (cut_cont _ _).comp (continuous_apply r))

theorem joint_cut_limit (h : UniformPupil δ) (u : ArrayPoint n) :
    Tendsto (fun N => jointCut N δ u) atTop (𝓝 (tensorPlane δ u)) := by
  have hl : Tendsto (fun N r => pupilCut N δ (u r)) atTop (𝓝 (fun r => plane δ (u r).val)) :=
    tendsto_pi_nhds.mpr fun _ => cut_limit h _
  exact ((product_cont n).tendsto _).comp hl

theorem joint_cut_bounded (h : UniformPupil δ) (n : ℕ) :
    ∀ᶠ N in atTop, ∀ u : ArrayPoint n, ‖jointCut N δ u‖ ≤ 2^n := by
  filter_upwards [cut_bounded h] with N hN u
  apply (ContinuousMap.norm_le _ (by positivity)).mpr
  intro t
  rw [jointCut,product_apply]
  apply (Finset.norm_prod_le _ _).trans
  have he (i : Fin n) : ‖pupilCut N δ (u i) (t i)‖ ≤ 2 :=
    ((pupilCut N δ (u i)).norm_coe_le_norm _).trans (hN _)
  simpa using Finset.prod_le_prod₀ (s:=Finset.univ)
    (fun i _ => norm_nonneg (pupilCut N δ (u i) (t i))) (fun i _ => he i)

theorem cut_law_limit (h : UniformPupil δ) (hm : 0 < m) {D : Effects Point Y}
    (H : POVM uniformSlit D) (s : Bool) (y : Y) :
    Tendsto (fun N => cutLaw N m δ D s y) atTop
      (𝓝 (∫ u, D y (plane δ u.val) (plane δ u.val) ∂arcMeasure m s)) := by
  let _ := arc_prob hm s
  exact effect_limit H (fun N => cut_cont N δ) (cut_limit h) ⟨2,cut_bounded h⟩ y

theorem joint_law_limit (h : UniformPupil δ) (hm : 0 < m) {D : Effects (ArrayPoint n) Y}
    (H : POVM (copies uniformSlit n) D) (s : Bool) (y : Y) :
    Tendsto (fun N => jointCutLaw N m δ D s y) atTop
      (𝓝 (∫ u, D y (tensorPlane δ u) (tensorPlane δ u) ∂copies (arcMeasure m s) n)) := by
  let _ := copies_probability n (arc_prob hm s)
  let _ := copies_probability n slit_probability
  exact effect_limit H (fun N => joint_cut_cont N n δ) (joint_cut_limit h)
    ⟨2^n,joint_cut_bounded h n⟩ y

theorem cut_norm_limit (h : UniformPupil δ) (hm : 0 < m) (s : Bool) :
    Tendsto (fun N => cutLaw N m δ pool s ()) atTop (𝓝 1) := by
  let _ := arc_prob hm s
  have he (u : Point) : pool () (plane δ u.val) (plane δ u.val) = 1 := by
    rw [pool,beamPair_self]
    simp only [plane,ContinuousMap.coe_mk,phaseWave,Complex.norm_exp_ofReal_mul_I,one_pow,integral_const,probReal_univ,one_smul]
  simpa only [he,integral_const,probReal_univ,one_smul] using
    cut_law_limit h hm pool_measurement s ()

end Img.Proofs
