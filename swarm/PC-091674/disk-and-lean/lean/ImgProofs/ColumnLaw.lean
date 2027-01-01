import ImgProofs.ColumnEnergy

noncomputable section
namespace Img.Proofs
open Real
open scoped ComplexConjugate
variable {I J K X U : Type} [Fintype I] [Fintype J] [Fintype K] [Fintype X] [Fintype U]

omit [Fintype X] in
theorem output_form (D : Device I X U) (V : Columns I J) (x : X) :
    (output D V x : ℂ) = ∑ u, ∑ i, ∑ k, (D x u i * conj (D x u k)) * densityMatrix V i k := by
  rw [output,← pairC_self]
  simp only [pairC,acted,map_sum,map_mul,Finset.sum_mul]
  simp only [densityMatrix,Finset.mul_sum]
  simp_rw [Finset.sum_comm (γ:=J) (α:=I)]
  exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ =>
    Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring

omit [Fintype X] in
theorem output_eq {V : Columns I J} {W : Columns I K}
    (h : densityMatrix V = densityMatrix W)
    (n : ℕ) (D : Device (Fin n → I) X U) :
    output D (tensorColumns n V) = output D (tensorColumns n W) := by
  funext x
  apply Complex.ofReal_injective
  simp only [output_form,tensor_gram,h]

omit [Fintype X] in
theorem output_sub {V : Columns I J} {W : Columns I K} (e : J → K)
    (he : Function.Injective e) (h : ∀ i j, W i (e j) = V i j)
    (n : ℕ) (D : Device (Fin n → I) X U) (x : X) :
    output D (tensorColumns n V) x ≤ output D (tensorColumns n W) x := by
  classical
  let f (j : Fin n → J) := fun i => e (j i)
  have hf : Function.Injective f := fun _ _ heq => funext fun i => he (congrFun heq i)
  unfold output energy
  apply Finset.sum_le_sum
  intro u _
  apply le_trans _ (Finset.sum_le_sum_of_subset_of_nonneg
    (Finset.subset_univ (Finset.univ.image f)) (fun _ _ _ => sq_nonneg _))
  rw [Finset.sum_image hf.injOn]
  simp only [acted,tensorColumns,f,h,le_refl]

variable [DecidableEq I] {D : Device I X U}

theorem pass_energy (h : IsDevice D) (V : Columns I J) :
    ∑ x, output D V x = energy V := by
  apply Complex.ofReal_injective
  simp only [Complex.ofReal_sum,output,← pairC_self,pass_pair h]

theorem output_law (h : IsDevice D) {V : Columns I J} (hu : energy V = 1) : IsLaw (output D V) :=
  ⟨fun _ => energy_nn _,(pass_energy h V).trans hu⟩

theorem pass_overlap (h : IsDevice D) (V W : Columns I J) :
    ‖pairC V W‖ ≤ finiteAffinity (output D V) (output D W) := by
  rw [← pass_pair h]
  exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun _ _ => pairC_cs _ _)

end Img.Proofs
