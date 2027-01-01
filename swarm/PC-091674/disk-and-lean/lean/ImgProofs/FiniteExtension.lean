import ImgProofs.FiniteSupport

noncomputable section
namespace Img.Proofs
variable {I E : Type} [Nonempty I] [AddCommGroup E] [Module ℝ E] [FiniteDimensional ℝ E]

theorem finite_extension (W : Submodule ℝ E) (G : I → E →ₗ[ℝ] ℝ) (L : E →ₗ[ℝ] ℝ)
    (h : ∀ x ∈ W, x ≠ 0 → ∃ i, L x < G i x) :
    ∃ (J : Type) (_ : Fintype J) (w : J → ℝ) (a : J → I),
      IsLaw w ∧ ∀ x ∈ W, L x = ∑ j, w j * G (a j) x := by
  let B := (Module.finBasis ℝ W).equivFun.symm
  let D := W.subtype.comp B.toLinearMap
  have he : ∀ x, x ≠ 0 → ∃ i, L.comp D x < (G i).comp D x := by
    intro x hx
    apply h (B x) (B x).property
    intro h0
    exact hx (B.injective (by rw [map_zero]; exact Subtype.ext h0))
  obtain ⟨J,hJ,w,a,hw,hg⟩ := finite_separation (fun i => (G i).comp D) (L.comp D) he
  refine ⟨J,hJ,w,a,hw,fun x hx => ?_⟩
  have h1 := hg (B.symm ⟨x,hx⟩)
  simpa only [LinearMap.comp_apply,D,LinearEquiv.coe_coe,LinearEquiv.apply_symm_apply,
    Submodule.subtype_apply] using h1

end Img.Proofs
