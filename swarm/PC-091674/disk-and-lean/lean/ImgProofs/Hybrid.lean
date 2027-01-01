import ImgDefs.Joint

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {n : ℕ} {p q : Measure Point} [IsProbabilityMeasure p] [IsProbabilityMeasure q]
  {f : ArrayPoint (n+1) → ℝ} {C : ℝ}

theorem integral_slice (hf : Continuous f) (μ : Fin (n+1) → Measure Point)
    [∀ j, IsProbabilityMeasure (μ j)] (i : Fin (n+1)) :
    Integrable (fun u : ArrayPoint n =>
      ∫ x, f (Fin.insertNth (α:=fun _ => Point) i x u) ∂μ i)
      (Measure.pi fun j => μ (i.succAbove j)) ∧
    (∫ u, f u ∂Measure.pi μ) = ∫ u : ArrayPoint n,
      (∫ x, f (Fin.insertNth (α:=fun _ => Point) i x u) ∂μ i)
      ∂Measure.pi (fun j => μ (i.succAbove j)) := by
  have hi : Integrable f (Measure.pi μ) :=
    integrableOn_univ.mp (hf.continuousOn.integrableOn_compact isCompact_univ)
  have he := (measurePreserving_piFinSuccAbove μ i).symm
  have hi' := he.integrable_comp_of_integrable hi
  refine ⟨hi'.integral_prod_right,?_⟩
  rw [← he.integral_comp']
  exact integral_prod_symm _ hi'

theorem hybrid_step (hf : Continuous f) (i : Fin (n+1))
    {μ ν : Fin (n+1) → Measure Point} [∀ j, IsProbabilityMeasure (μ j)]
    [∀ j, IsProbabilityMeasure (ν j)]
    (hx : ∀ j, j ≠ i → μ j = ν j)
    (h : ∀ u : ArrayPoint n,
      |(∫ x, f (Fin.insertNth (α:=fun _ => Point) i x u) ∂μ i) -
       (∫ x, f (Fin.insertNth (α:=fun _ => Point) i x u) ∂ν i)| ≤ C) :
    |(∫ u, f u ∂Measure.pi μ) - (∫ u, f u ∂Measure.pi ν)| ≤ C := by
  have he : (fun j => μ (i.succAbove j)) = fun j => ν (i.succAbove j) :=
    funext fun j => hx _ (Fin.succAbove_ne _ _)
  obtain ⟨hi,h1⟩ := integral_slice hf μ i
  obtain ⟨hj,h2⟩ := integral_slice hf ν i
  rw [he] at hi h1
  rw [h1,h2,← integral_sub hi hj,← Real.norm_eq_abs]
  have hh := norm_integral_le_of_norm_le_const (μ:=Measure.pi fun j => ν (i.succAbove j))
    (C:=C) (f:=fun u : ArrayPoint n =>
      (∫ x, f (Fin.insertNth (α:=fun _ => Point) i x u) ∂μ i) -
       (∫ x, f (Fin.insertNth (α:=fun _ => Point) i x u) ∂ν i))
    (ae_of_all _ (fun u => by rw [Real.norm_eq_abs]; exact h u))
  simpa only [probReal_univ,mul_one] using hh

theorem hybrid (hf : Continuous f)
    (h : ∀ i : Fin (n+1), ∀ u : ArrayPoint n,
      |(∫ x, f (Fin.insertNth (α:=fun _ => Point) i x u) ∂p) -
       (∫ x, f (Fin.insertNth (α:=fun _ => Point) i x u) ∂q)| ≤ C) :
    |(∫ u, f u ∂copies p (n+1)) - (∫ u, f u ∂copies q (n+1))| ≤ (↑(n+1):ℝ)*C := by
  let μ (k : ℕ) (i : Fin (n+1)) := if i.val < k then p else q
  have hμ (k) (i) : IsProbabilityMeasure (μ k i) := by unfold μ; split <;> infer_instance
  have hg (k : ℕ) (hk : k ≤ n+1) :
      |(∫ u, f u ∂Measure.pi (μ k)) - (∫ u, f u ∂Measure.pi (μ 0))| ≤ (k:ℝ)*C := by
    induction k with
    | zero => simp
    | succ k ih =>
      let i : Fin (n+1) := ⟨k,hk⟩
      have hi : μ (k+1) i = p := by simp [μ,i]
      have hj : μ k i = q := by simp [μ,i]
      have hs := hybrid_step (μ:=μ (k+1)) (ν:=μ k) hf i (C:=C) (by
        intro j hne
        have h' : j.val ≠ k := fun hj => hne (Fin.ext hj)
        simp only [μ,show j.val < k+1 ↔ j.val < k by omega]) (by
          rw [hi,hj]
          exact h i)
      rw [Nat.cast_succ,add_mul,one_mul,add_comm (_ * C)]
      exact (abs_sub_le _ _ _).trans (add_le_add hs (ih (by omega)))
  have h1 : μ (n+1) = fun _ => p := funext fun i => by simp [μ,i.isLt]
  have h0 : μ 0 = fun _ => q := funext fun i => by simp [μ]
  simpa only [h1,h0,copies] using hg (n+1) le_rfl

end Img.Proofs
