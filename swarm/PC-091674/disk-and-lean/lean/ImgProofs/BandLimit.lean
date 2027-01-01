import ImgProofs.BandSlopes

/-! Convergence of the finite derivative Gram sections. -/
noncomputable section
namespace Img.Proofs
open Real MeasureTheory Filter
open scoped Topology ComplexConjugate
variable {δ a l r z : ℝ} {p : ℝ → ℝ} {x : ℕ → ℝ}

def readBand : ℂ →L[ℝ] ℝ := Complex.reCLM - Complex.imCLM

theorem read_color (i : ℕ) (t : ℝ) : readBand (color i * ↑t) = t := by
  rcases Nat.mod_two_eq_zero_or_one i with h|h <;> simp [readBand,color,h]

def SeriesLimit (x : ℕ → ℝ) (f : ℕ → ℝ → ℝ) (l r : ℝ) (d : ℝ → ℂ) :=
  ∃ u : ℕ → ℝ, Summable u ∧ ∀ z ∈ Set.Ioo l r,
    HasSum (fun i => x (i+1)*f (i+1) z) (readBand (d z)) ∧
    ∀ i, |x (i+1)*f (i+1) z| ≤ u i

theorem half_series (S : BandSignal δ p x) (ha : HalfPatch a l r)
    (he : ∀ z ∈ Set.Ioo l r, z ≠ 0 ∧ |z| < 1) :
    SeriesLimit x (halfSlope a) l r (chosenD p) := by
  obtain ⟨u,hu,hb⟩ := dPiece_major S.decay
  refine ⟨u,hu,fun z hz => ?_⟩
  have hm (i : ℕ) := hb _ _ _ ha i z (Set.Ioo_subset_Icc_self hz)
  have hf := Summable.of_norm_bounded hu hm
  obtain ⟨h₀,hz'⟩ := he z hz
  have hh := (patch_deriv S ha hz).unique (chosen_deriv S h₀ hz')
  refine ⟨?_,fun i => ?_⟩
  · have hs := hf.hasSum.map readBand readBand.continuous
    rw [hh] at hs
    simpa only [Function.comp_def,dPiece,read_color] using hs
  simpa only [dPiece,norm_mul,color_norm,one_mul,Complex.norm_real,Real.norm_eq_abs,abs_mul] using hm i

theorem fold_series {d : ℝ → ℂ} (hl : SeriesLimit x (halfSlope (-1)) (-1) 0 d)
    (hr : SeriesLimit x (halfSlope 1) 0 1 d) :
    SeriesLimit x foldSlope 0 1 (fun z => d z + d (z-1)) := by
  obtain ⟨u,hu,hb⟩ := hl
  obtain ⟨v,hv,hc⟩ := hr
  refine ⟨fun i => v i + u i,hv.add hu,fun z hz => ?_⟩
  obtain ⟨hl,hl'⟩ := hb (z-1) ⟨by linarith [hz.1],by linarith [hz.2]⟩
  obtain ⟨hr,hr'⟩ := hc z hz
  simp only [foldSlope,mul_add,map_add]
  exact ⟨hr.add hl,fun i => (abs_add_le _ _).trans (add_le_add (hr' i) (hl' i))⟩

theorem series_energy {f : ℕ → ℝ → ℝ} {d : ℝ → ℂ} (h : SeriesLimit x f l r d)
    (hf : ∀ i, Continuous (f i)) (hl : l ≤ r) :
    IntervalIntegrable (fun z => readBand (d z)^2) volume l r ∧
    Tendsto (fun n => ∫ z in l..r, bandSum (truncBand x n) f z ^ 2) atTop
      (𝓝 (∫ z in l..r, readBand (d z)^2)) := by
  obtain ⟨u,hu,hb⟩ := h
  let μ := volume.restrict (Set.Ioc l r)
  let F (n : ℕ) (z : ℝ) := bandSum (truncBand x n) f z ^ 2
  have he (n : ℕ) (z : ℝ) : F n z = (∑ i ∈ Finset.range n, x (i+1) * f (i+1) z)^2 := by
    rw [← Fin.sum_univ_eq_sum_range]
    rfl
  have hm (n : ℕ) : AEStronglyMeasurable (F n) μ :=
    ((bandSum_cont _ hf).pow 2).aestronglyMeasurable
  have ha : ∀ᵐ z ∂μ, z ∈ Set.Ioo l r := by
    have hn : ∀ᵐ z : ℝ ∂volume, z ≠ r := by simp [ae_iff]
    filter_upwards [ae_restrict_mem measurableSet_Ioc,ae_restrict_of_ae hn] with z hz ht
    exact ⟨hz.1,lt_of_le_of_ne hz.2 ht⟩
  have ht : ∀ᵐ z ∂μ, Tendsto (fun n => F n z) atTop (𝓝 (readBand (d z)^2)) := by
    filter_upwards [ha] with z hz
    simp_rw [he]
    exact (hb z hz).1.tendsto_sum_nat.pow 2
  have hi : Integrable (fun _ => (∑' i, u i)^2) μ := integrableOn_const (by simp [Real.volume_Ioc])
  have hm' : ∀ᵐ z ∂μ, ∀ n, ‖F n z‖ ≤ (∑' i, u i)^2 := by
    filter_upwards [ha] with z hz n
    have hc := (hb z hz).2
    rw [he,Real.norm_eq_abs,abs_pow]
    apply pow_le_pow_left₀ (abs_nonneg _)
    exact (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum fun i _ => hc i).trans
      (hu.sum_le_tsum _ fun i _ => (abs_nonneg _).trans (hc i)))
  rw [intervalIntegrable_iff_integrableOn_Ioc_of_le hl]
  constructor
  · apply hi.mono' (aestronglyMeasurable_of_tendsto_ae _ hm ht)
    filter_upwards [ht,hm'] with z h h'
    exact le_of_tendsto h.norm (Eventually.of_forall h')
  simp only [intervalIntegral.integral_of_le hl]
  exact tendsto_integral_of_dominated_convergence _ hm hi (fun n => hm'.mono fun z h => h n) ht

end Img.Proofs
