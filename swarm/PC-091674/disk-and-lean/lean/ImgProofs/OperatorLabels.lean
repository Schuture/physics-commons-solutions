import ImgProofs.PhotonCost
import ImgProofs.SlitLabels

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped Function
variable {m n : ℕ} {X : Type} [MeasurableSpace X] [Fintype X] [MeasurableSingletonClass X]

theorem density_realize (d : Density uniformSlit) :
    ∃ a ∈ densityClass, ∀ f : Point → ℝ, (∫ u, f u ∂a.val) = ∫ u, d.f u * f u ∂uniformSlit := by
  let μ := uniformSlit.withDensity (fun u => ENNReal.ofReal (d.f u))
  have h (f : Point → ℝ) : (∫ u, f u ∂μ) = ∫ u, d.f u * f u ∂uniformSlit := by
    rw [integral_withDensity_eq_integral_toReal_smul₀ d.integrable.aemeasurable.ennreal_ofReal
      (ae_of_all _ fun _ => ENNReal.ofReal_lt_top)]
    simp only [ENNReal.toReal_ofReal (d.nonneg _),smul_eq_mul]
  have hp : IsProbabilityMeasure μ := by
    rw [isProbabilityMeasure_iff,← ENNReal.toReal_eq_one_iff]
    simpa [integral_const,Measure.real,d.mass] using h (fun _ => 1)
  exact ⟨⟨μ,hp⟩,withDensity_absolutelyContinuous _ _,h⟩

theorem singleton_total (μ : Measure X) [IsFiniteMeasure μ] :
    ∑ x, μ.real {x} = μ.real Set.univ := by
  have hh : Pairwise (Disjoint on (fun x : X => ({x} : Set X))) := by
    intro x y h
    exact Set.disjoint_singleton.mpr h
  rw [← measureReal_iUnion_fintype hh (fun x => measurableSet_singleton x)]
  rw [show (⋃ x : X, ({x} : Set X)) = Set.univ by ext; simp]

def labelLaw (R : OperatorMeasurement 1 X) (δ : ℝ) (a : Source) (x : X) :=
  (observation R δ a).real {x}

theorem operator_label_pair (R : OperatorMeasurement 1 X) (δ : ℝ) (h : Fintype.card X ≤ m) :
    ∃ a ∈ densityClass, ∃ b ∈ densityClass, labelLaw R δ a = labelLaw R δ b ∧
      4 ≤ sqDist (slitBeta m a) (slitBeta m b) := by
  have := slit_probability
  let ψ (u : Point) := pupilVector (tensorPlane (n:=1) δ (fun _ => u))
  have hc (x : X) : Continuous (fun u => (R.weight (ψ u)).real {x}) :=
    (outcome_cont R δ (measurableSet_singleton x)).comp (continuous_pi fun _ => continuous_id')
  let L : Labels Point X :=
    { p := fun x u => (R.weight (ψ u)).real {x}
      meas := fun x => (hc x).measurable
      valid := fun u => ⟨fun _ => measureReal_nonneg,by
        have := R.finite (ψ u)
        rw [singleton_total,R.total]
        unfold ψ
        rw [embed_eq,embed_norm,tensor_mass]⟩ }
  have hl (d : Density uniformSlit) : ∃ a ∈ densityClass,
      labelLaw R δ a = (L.channel uniformSlit).p d ∧ slitBeta m a = (slitFrame m).target d := by
    obtain ⟨a,ha,he⟩ := density_realize d
    refine ⟨a,ha,?_,funext fun i => he _⟩
    have := a.property
    funext x
    have hp := measurePreserving_eval (fun _ : Fin 1 => a.val) 0
    have hi : (∫ u, L.p x u ∂a.val) = ∫ u, L.p x (u 0) ∂copies a.val 1 := by
      conv_lhs => rw [← hp.map_eq]
      exact integral_map hp.measurable.aemeasurable (hc x).aestronglyMeasurable
    change (observation R δ a).real {x} = ∫ u, d.f u * L.p x u ∂uniformSlit
    rw [observation_event _ _ _ (measurableSet_singleton x),← he,hi]
    refine integral_congr_ae (ae_of_all _ fun u => ?_)
    have ht : (fun _ : Fin 1 => u 0) = u := funext fun j => congrArg u (Subsingleton.elim _ _)
    change _ = (R.weight (pupilVector (tensorPlane δ (fun _ : Fin 1 => u 0)))).real {x}
    rw [ht]
  obtain ⟨d,f,hlaw,hgap⟩ := label_pair L (slitFrame m) h
  obtain ⟨a,ha,ha',ha''⟩ := hl d
  obtain ⟨b,hb,hb',hb''⟩ := hl f
  exact ⟨a,ha,b,hb,ha'.trans (hlaw.trans hb'.symm),by rw [ha'',hb'']; exact hgap⟩

theorem operator_labels (R : OperatorMeasurement 1 X) (δ : ℝ) (h : Fintype.card X ≤ m)
    (n : ℕ) (g : (Fin n → X) → Vec m) :
    ∃ a ∈ densityClass, 1 ≤ risk (tensor (labelLaw R δ a) n) g (slitBeta m a) := by
  obtain ⟨a,ha,b,hb,he,hg⟩ := operator_label_pair R δ h
  have := observation_prob R δ a
  have hl : IsLaw (labelLaw R δ a) :=
    ⟨fun _ => measureReal_nonneg,(singleton_total _).trans probReal_univ⟩
  have hv := tensor_law hl n
  have ht := le_cam hv hv g (slitBeta m a) (slitBeta m b)
  have hz : tv (tensor (labelLaw R δ a) n) (tensor (labelLaw R δ a) n) = 0 := by simp [tv]
  rw [hz] at ht
  by_cases hr : 1 ≤ risk (tensor (labelLaw R δ a) n) g (slitBeta m a)
  · exact ⟨a,ha,hr⟩
  exact ⟨b,hb,by rw [← he]; linarith⟩

end Img.Proofs
