import ImgProofs.FiniteExtension

noncomputable section
namespace Img.Proofs

theorem support_null {I E : Type} [Nonempty I] [AddCommGroup E]
    [Module ℝ E] [FiniteDimensional ℝ E]
    (W : Submodule ℝ E) (G : I → E →ₗ[ℝ] ℝ) (L : E →ₗ[ℝ] ℝ)
    (h : ∀ x ∈ W, (∀ i, G i x ≤ L x) → L x = 0 ∧ ∀ i, G i x = 0) :
    ∃ (J : Type) (_ : Fintype J) (w : J → ℝ) (a : J → I),
      IsLaw w ∧ ∀ x ∈ W, L x = ∑ j, w j * G (a j) x := by
  let N := W ⊓ (LinearMap.ker L ⊓ ⨅ i, LinearMap.ker (G i))
  obtain ⟨U,hU⟩ := N.exists_isCompl
  have hc (x) (hx : x ∈ W ⊓ U) (hn : x ≠ 0) : ∃ i, L x < G i x := by
    by_contra! hh
    obtain ⟨h0,hi⟩ := h x hx.1 hh
    have he : x ∈ N := ⟨hx.1,h0,(Submodule.mem_iInf _).mpr (fun i => LinearMap.mem_ker.mpr (hi i))⟩
    exact hn (Submodule.disjoint_def.mp hU.disjoint x he hx.2)
  obtain ⟨J,hJ,w,a,hw,he⟩ := finite_extension _ G L hc
  refine ⟨J,hJ,w,a,hw,fun x hx => ?_⟩
  have hn : x ∈ N ⊔ U := by rw [hU.sup_eq_top]; exact Submodule.mem_top
  obtain ⟨y,hy,z,hz,rfl⟩ := Submodule.mem_sup.mp hn
  have hz' : z ∈ W ⊓ U := ⟨by simpa using W.sub_mem hx hy.1,hz⟩
  have hy' (j) : G (a j) y = 0 := LinearMap.mem_ker.mp ((Submodule.mem_iInf _).mp hy.2.2 (a j))
  simpa only [map_add,show L y = 0 from hy.2.1,hy',zero_add] using he z hz'

end Img.Proofs
