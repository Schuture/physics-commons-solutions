import ImgProofs.EffectPairs

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace
variable {T Y I J : Type} [TopologicalSpace T] [CompactSpace T] [MeasurableSpace T]
  [BorelSpace T] [T2Space T] [Fintype Y] [Fintype I] [Fintype J]
  {ν μ : Measure T} {B : Effects T Y}

theorem measure_gram [IsProbabilityMeasure μ] (H : POVM ν B) (F : I → Beam T)
    {a : T → I → ℝ} (ha : ∀ i, Continuous (fun t => a t i)) (V : I → J → ℝ)
    (hV : ∀ i j, (∫ t, a t i * a t j ∂μ) = ∑ k, V i k * V j k) (y : Y) :
    (∫ t, B y (fieldCombination F (a t)) (fieldCombination F (a t)) ∂μ) =
      ∑ k, B y (fieldCombination F (fun i => V i k)) (fieldCombination F (fun i => V i k)) := by
  let f := fun i j t => a t i * a t j * B y (F i) (F j)
  have hf (i j : I) : Integrable (f i j) μ := integrableOn_univ.mp
    ((show Continuous (f i j) from ((ha i).mul (ha j)).mul continuous_const).continuousOn.integrableOn_compact isCompact_univ)
  have hg (i : I) : Integrable (fun t => ∑ j, f i j t) μ :=
    integrable_finsetSum _ fun j _ => hf i j
  simp only [effect_expand H]
  rw [integral_finsetSum _ (fun i _ => hg i), Finset.sum_comm (γ:=J)]
  apply Finset.sum_congr rfl
  intro i _
  rw [integral_finsetSum _ (fun j _ => hf i j),Finset.sum_comm (γ:=J)]
  apply Finset.sum_congr rfl
  intro j _
  simp only [f,integral_mul_const,hV,Finset.sum_mul]

variable [IsProbabilityMeasure ν] [DecidableEq I]

theorem measure_overlap (H : POVM ν B) (F : I → Beam T) (hf : orthoFields ν F)
    (V : Bool → I → J → ℝ) (p : Bool → Y → ℝ)
    (he : ∀ s y, p s y = ∑ k, B y (fieldCombination F (fun i => V s i k))
      (fieldCombination F (fun i => V s i k))) :
    |∑ i, ∑ k, V true i k * V false i k| ≤ finiteAffinity (p true) (p false) := by
  let W (s : Bool) (k : J) := fieldCombination F (fun i => V s i k)
  have hw : (∑ i, ∑ k, V true i k * V false i k) =
      ∑ y, ∑ k, B y (W true k) (W false k) := by
    rw [Finset.sum_comm,Finset.sum_comm (γ:=Y)]
    exact Finset.sum_congr rfl fun k _ => (effect_frame H F hf _ _).symm
  rw [hw]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply Finset.sum_le_sum
  intro y _
  rw [he,he]
  exact effect_sum_bound H y (W true) (W false)

theorem measure_mass (H : POVM ν B) (F : I → Beam T) (hf : orthoFields ν F)
    (V : I → J → ℝ) (p : Y → ℝ)
    (he : ∀ y, p y = ∑ k, B y (fieldCombination F (fun i => V i k))
      (fieldCombination F (fun i => V i k))) :
    ∑ y, p y = ∑ i, ∑ k, (V i k)^2 := by
  simp only [he,sq]
  rw [Finset.sum_comm,Finset.sum_comm (γ:=I)]
  exact Finset.sum_congr rfl fun k _ => effect_frame H F hf _ _

end Img.Proofs
