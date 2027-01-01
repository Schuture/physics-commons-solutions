import ImgProofs.ProductStep

noncomputable section
namespace Img.Proofs
open MeasureTheory Filter
open scoped Topology
attribute [local instance] slit_probability
variable {n : ℕ} {Y : Type} [Fintype Y] {δ : ℝ} {B : Effects Point Y}

theorem tensor_mass (δ : ℝ) (u : ArrayPoint n) :
    (∫ t, ‖tensorPlane δ u t‖^2 ∂copies uniformSlit n) = 1 := by
  have := copies_probability n slit_probability
  simp only [tensorPlane,ContinuousMap.coe_mk,norm_prod,phaseWave,
    Complex.norm_exp_ofReal_mul_I,Finset.prod_const_one,one_pow,integral_const,probReal_univ,one_smul]

def idealTensor (B : Effects Point Y) (δ : ℝ) (u : ArrayPoint n) (y : Fin n → Y) :=
  ∏ i, B (y i) (plane δ (u i).val) (plane δ (u i).val)

theorem ideal_total (h : POVM uniformSlit B) (δ : ℝ) (u : ArrayPoint n) :
    ∑ y, idealTensor B δ u y = 1 := by
  unfold idealTensor
  rw [← Fintype.prod_sum (κ:=fun _ : Fin n => Y)
    (fun i j => B j (plane δ (u i).val) (plane δ (u i).val))]
  simp only [h.total,plane_energy,Finset.prod_const_one]

theorem product_measurement (hB : POVM uniformSlit B) (hd : Width δ) (n : ℕ) :
    ∃ D : Effects (ArrayPoint n) (Fin n → Y), POVM (copies uniformSlit n) D ∧
      ∀ (u : ArrayPoint n) y, D y (tensorPlane δ u) (tensorPlane δ u) = idealTensor B δ u y := by
  have hy : Nonempty Y := by
    by_contra! hi
    have he := hB.total (plane δ 0)
    simp only [plane_energy,Fintype.sum_empty] at he
    norm_num at he
  induction n with
  | zero =>
    have := copies_probability 0 slit_probability
    let P := pupilPairing (copies uniformSlit 0)
    have h := pairing_unit_povm (ν:=copies uniformSlit 0)
    refine ⟨fun _ => P,⟨fun _ => h.symm (),fun _ => h.add (),fun _ => h.scale (),
      fun _ => h.phase (),fun _ => h.pos (),fun v => ?_⟩,fun u y => ?_⟩
    · rw [Fintype.sum_unique]
      simpa only [Fintype.sum_unique] using h.total v
    · simp only [P,pupilPairing,real_inner_self_eq_norm_sq,tensor_mass,idealTensor,Fintype.prod_empty]
  | succ n ih =>
    obtain ⟨C,hC,hp⟩ := ih
    have := copies_probability (n+1) slit_probability
    choose F hf hF using fun k => step_readout hB hC hy.some k δ
    obtain ⟨D,hd',ht⟩ := readout_limit F hf
    refine ⟨D,hd',fun u y => ?_⟩
    have hl (x : Fin (n+1) → Y) :
        idealTensor B δ u x ≤ D x (tensorPlane δ u) (tensorPlane δ u) := by
      let t (i : Fin n) := u i.succ
      let z (i : Fin n) := x i.succ
      have he := (tap_convergence hB hd (u 0) (x 0)).mono_left (Ultrafilter.of_le atTop)
      have hg := he.mul_const (C z (tensorPlane δ t) (tensorPlane δ t))
      have hm := le_of_tendsto_of_tendsto' hg (ht x (tensorPlane δ u) (tensorPlane δ u)) (fun k => hF k x u)
      rw [hp] at hm
      rw [idealTensor,Fin.prod_univ_succ]
      exact hm
    have hj : ∑ x, idealTensor B δ u x = ∑ x, D x (tensorPlane δ u) (tensorPlane δ u) := by
      rw [ideal_total hB,hd'.total,tensor_mass]
    exact ((Finset.sum_eq_sum_iff_of_le (fun x _ => hl x)).mp hj y (Finset.mem_univ _)).symm

theorem joint_repeat {F : Experiment Source} (hd : Width δ) (h : BornSingle δ F) (n : ℕ) :
    BornJoint δ n (repeatExp F n) := by
  obtain ⟨B,hB,hf⟩ := h
  obtain ⟨D,hD,he⟩ := product_measurement hB hd n
  refine ⟨D,hD,fun a y => ?_⟩
  have := a.property
  change Fin n → F.X at y
  change (∏ i, F.p a (y i)) = _
  simp only [he,copies,idealTensor,hf]
  rw [integral_fintype_prod_eq_prod (E:=fun _ : Fin n => Point)
    (fun i u => B (y i) (plane δ u.val) (plane δ u.val))]
  rfl

theorem joint_iff {E : Experiment Source} (hd : Width δ) :
    E ∈ slitJoint δ n ↔ BornJoint δ n E := by
  refine ⟨?_,Or.inl⟩
  rintro (h|⟨F,h,rfl⟩)
  · exact h
  exact joint_repeat hd h n

end Img.Proofs
