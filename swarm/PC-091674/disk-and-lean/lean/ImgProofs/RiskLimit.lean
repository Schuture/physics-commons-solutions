import ImgProofs.ProtocolLimit
import ImgProofs.MeasureTest

noncomputable section
namespace Img.Proofs
open MeasureTheory Filter
open scoped Topology ENNReal
variable {X : Type} [MeasurableSpace X] {m : ℕ} {R : ℝ} {μ : Measure X}

theorem risk_of_lintegral {f : X → ℝ} (hf : Measurable f) (hp : ∀ x, 0 ≤ f x)
    (hr : 0 ≤ R) (hl : (∫⁻ x, ENNReal.ofReal (f x) ∂μ) ≤ ENNReal.ofReal R) :
    Integrable f μ ∧ (∫ x, f x ∂μ) ≤ R := by
  have hn : 0 ≤ᵐ[μ] f := ae_of_all _ hp
  refine ⟨⟨hf.aestronglyMeasurable,(hasFiniteIntegral_iff_ofReal hn).mpr
    (hl.trans_lt ENNReal.ofReal_lt_top)⟩,?_⟩
  rw [integral_eq_lintegral_of_nonneg_ae hn hf.aestronglyMeasurable]
  exact (ENNReal.toReal_mono ENNReal.ofReal_ne_top hl).trans_eq (ENNReal.toReal_ofReal hr)

theorem risk_fatou {f : X → ℝ} {g : ℕ → X → ℝ} (hf : Measurable f)
    (hp : ∀ x, 0 ≤ f x) (hr : 0 ≤ R) (hg : ∀ n x, 0 ≤ g n x)
    (ht : ∀ x, Tendsto (fun n => g n x) atTop (𝓝 (f x)))
    (h : ∀ n, Integrable (g n) μ ∧ (∫ x, g n x ∂μ) ≤ R) :
    Integrable f μ ∧ (∫ x, f x ∂μ) ≤ R := by
  apply risk_of_lintegral hf hp hr
  have hm (n : ℕ) : AEMeasurable (fun x => ENNReal.ofReal (g n x)) μ :=
    (h n).1.aemeasurable.ennreal_ofReal
  refine le_trans ?_ ((lintegral_liminf_le' (u:=atTop) hm).trans
    (liminf_le_of_frequently_le' (Eventually.frequently (Eventually.of_forall fun n => ?_))))
  · exact lintegral_mono fun x => (ENNReal.tendsto_ofReal (ht x)).liminf_eq.symm.le
  rw [← ofReal_integral_eq_lintegral_ofReal (h n).1 (ae_of_all _ (hg n))]
  exact ENNReal.ofReal_le_ofReal (h n).2

theorem risk_setwise {f : X → ℝ} {ν : ℕ → Measure X} [IsFiniteMeasure μ]
    [∀ n, IsFiniteMeasure (ν n)] {r : ℕ → ℝ} (hf : Measurable f) (hp : ∀ x, 0 ≤ f x)
    (hr : 0 ≤ R) (ht : ∀ s, MeasurableSet s →
      Tendsto (fun n => (ν n).real s) atTop (𝓝 (μ.real s))) (hc : Tendsto r atTop (𝓝 R))
    (h : ∀ n, (∫⁻ x, ENNReal.ofReal (f x) ∂ν n) ≤ ENNReal.ofReal (r n)) :
    Integrable f μ ∧ (∫ x, f x ∂μ) ≤ R := by
  apply risk_of_lintegral hf hp hr
  have hs (s : Set X) (hm : MeasurableSet s) :
      Tendsto (fun n => ν n s) atTop (𝓝 (μ s)) := by
    simpa only [Measure.real,ENNReal.ofReal_toReal (measure_ne_top _ _)] using
      ENNReal.tendsto_ofReal (ht s hm)
  rw [lintegral]
  refine iSup₂_le fun φ hφ => ?_
  have he : Tendsto (fun n => φ.lintegral (ν n)) atTop (𝓝 (φ.lintegral μ)) := by
    unfold SimpleFunc.lintegral
    refine tendsto_finsetSum _ fun x hx =>
      ENNReal.Tendsto.const_mul (hs _ (φ.measurableSet_fiber x)) (Or.inr ?_)
    obtain ⟨u,rfl⟩ := SimpleFunc.mem_range.mp hx
    exact (lt_of_le_of_lt (hφ u) ENNReal.ofReal_lt_top).ne
  apply le_of_tendsto_of_tendsto' he (ENNReal.tendsto_ofReal hc)
  intro n
  apply le_trans _ (h n)
  rw [lintegral]
  exact le_iSup₂_of_le φ hφ le_rfl

theorem target_adjust (a b x : Vec m) {r : ℝ} (hr : 0 < r) :
    sqDist x a ≤ (1+r)*sqDist x b + (1+1/r)*sqDist b a := by
  unfold sqDist
  rw [Finset.mul_sum,Finset.mul_sum,← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i _
  field_simp
  linarith only [sq_nonneg (r*(x i-b i)-(b i-a i))]

theorem risk_moving_target {a : Vec m} {b : ℕ → Vec m} {Q : Measure (Vec m)}
    [IsProbabilityMeasure Q] {P : ℕ → Measure (Vec m)} [∀ n, IsProbabilityMeasure (P n)]
    (ht : ∀ s, MeasurableSet s → Tendsto (fun n => (P n).real s) atTop (𝓝 (Q.real s)))
    (ha : Tendsto (fun n => sqDist (b n) a) atTop (𝓝 0)) (hr : 0 ≤ R)
    (h : ∀ n, Integrable (fun x => sqDist x (b n)) (P n) ∧ (∫ x, sqDist x (b n) ∂P n) ≤ R) :
    Integrable (fun x => sqDist x a) Q ∧ (∫ x, sqDist x a ∂Q) ≤ R := by
  have hh (r : ℝ) (hpos : 0 < r) : Integrable (fun x => sqDist x a) Q ∧
      (∫ x, sqDist x a ∂Q) ≤ (1+r)*R := by
    have hc : Tendsto (fun n => (1+r)*R+(1+1/r)*sqDist (b n) a) atTop (𝓝 ((1+r)*R)) := by
      simpa only [mul_zero,add_zero] using
        (tendsto_const_nhds (x:=(1+r)*R)).add (ha.const_mul (1+1/r))
    refine risk_setwise (by unfold sqDist; fun_prop) (fun x => sqDist_nn _ _) (by positivity) ht hc ?_
    intro n
    let g (x : Vec m) := (1+r)*sqDist x (b n) + (1+1/r)*sqDist (b n) a
    have hi : Integrable g (P n) := ((h n).1.const_mul _).add (integrable_const _)
    have hn (x) : 0 ≤ g x := (sqDist_nn x a).trans (target_adjust _ _ _ hpos)
    apply le_trans (lintegral_mono (fun x => ENNReal.ofReal_le_ofReal
      (show sqDist x a ≤ g x from target_adjust _ _ _ hpos)))
    rw [← ofReal_integral_eq_lintegral_ofReal hi (ae_of_all _ hn)]
    apply ENNReal.ofReal_le_ofReal
    unfold g
    rw [integral_add ((h n).1.const_mul _) (integrable_const _),integral_const_mul,
      integral_const,probReal_univ,one_smul]
    exact add_le_add (mul_le_mul_of_nonneg_left (h n).2 (by positivity)) le_rfl
  refine ⟨(hh 1 zero_lt_one).1,?_⟩
  have hu : Tendsto (fun r : ℝ => (1+r)*R) (𝓝[>] 0) (𝓝 R) := by
    have ht' : Continuous (fun r : ℝ => (1+r)*R) := by fun_prop
    simpa only [ContinuousWithinAt,add_zero,one_mul] using ht'.continuousWithinAt (s:=Set.Ioi 0) (x:=0)
  exact ge_of_tendsto hu (eventually_mem_nhdsWithin.mono fun r hr' => (hh r hr').2)

end Img.Proofs
