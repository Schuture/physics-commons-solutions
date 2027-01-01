import ImgProofs.DualWeights

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ}

theorem all_moments (hd : Width δ) (m : ℕ) :
    ∃ U : Fin m → ModeOp (6*m),
      (∀ i, U i ∈ paritySpace (6*m) (degree i)) ∧
      ∀ i j : Fin m, linearMoment (6*m) δ (degree j) (U i) = if i=j then 1 else 0 := by
  obtain ⟨S⟩ := balanced_signals hd m
  obtain ⟨A,hA,hr,hp⟩ := exact_stable hd S
  let c (i : Fin m) := √2/scale δ (mode i)
  let U (i) := assembly S A i (c i)
  refine ⟨U,fun i => ⟨assembly_symm _ _ _ _,assembly_parity S hp _ _⟩,fun i j => ?_⟩
  have h : 0 < c j := div_pos (by norm_num) (scale_pos hd.1 _)
  have he : c j * linearMoment (6*m) δ (degree j) (U i) = c i * (if i=j then 1 else 0) :=
    extract_assembly S hA i j (c i)
  apply mul_left_cancel₀ h.ne'
  rw [he]
  by_cases hi : i=j <;> simp [hi]

theorem dual_coordinates (hm : 0 < m) (hd : Width δ) (z : ℝ)
    (g : ModeOp (6*m) →ₗ[ℝ] ℝ) (hg : ∀ K ∈ cleanSpace (6*m) m δ,
      slitT m δ z/2 * noiseMoment K δ m = g K) :
    ∃ h : Vec m, (∀ i, degree i = m → h i = 1) ∧
      (∀ i, degree i % 2 ≠ m % 2 → h i = 0) ∧
      ∀ K ∈ paritySpace (6*m) m, slitT m δ z/2 * modeRead K δ h = g K := by
  obtain ⟨U,hu,ht⟩ := all_moments hd m
  let T := slitT m δ z / 2
  have hp : 0 < T := half_pos (slitT_pos hm hd z)
  let h : Vec m := fun i => if degree i%2=m%2 then g (U i) / T else 0
  refine ⟨h,?_,fun i hi => ite_eq_right hi,?_⟩
  · intro i hi
    have hc : U i ∈ cleanSpace (6*m) m δ := by
      refine ⟨?_,fun j hj hj' => ?_⟩
      · simpa only [hi] using hu i
      let l : Fin m := ⟨j-1,by omega⟩
      have hl : degree l=j := Nat.sub_add_cancel hj
      have he : i ≠ l := by intro ha; have := congrArg degree ha; omega
      rw [← hl,ht,ite_eq_right he]
    have he : noiseMoment (U i) δ m = 1 := by
      have he' := ht i i
      rw [hi,ite_eq_left rfl] at he'
      exact he'
    have ha := hg (U i) hc
    rw [he,mul_one] at ha
    rw [show h i = g (U i)/T from ite_eq_left (by rw [hi]),← ha]
    exact div_self hp.ne'
  intro K hK
  let x : Vec m := fun i => linearMoment _ δ (degree i) K
  let V := ∑ i, x i • U i
  have hx (i : Fin m) (hi : degree i%2 ≠ m%2) : x i = 0 :=
    parity_zero hd hK.2 hi
  have hv : V ∈ paritySpace (6*m) m := by
    apply Submodule.sum_mem
    intro i _
    by_cases he : degree i%2 = m%2
    · have he' : U i ∈ paritySpace (6*m) m := by
        exact ⟨(hu i).1,fun v => by rw [sign_parity he.symm]; exact (hu i).2 v⟩
      exact Submodule.smul_mem _ _ he'
    rw [hx _ he,zero_smul]
    exact Submodule.zero_mem _
  have hz (j : ℕ) (hj : 1 ≤ j) (hj' : j ≤ m) : linearMoment _ δ j (K-V) = 0 := by
    let l : Fin m := ⟨j-1,by omega⟩
    have hl : degree l=j := Nat.sub_add_cancel hj
    rw [← hl,map_sub]
    simp only [V,map_sum,map_smul,ht,smul_eq_mul,mul_ite,mul_one,mul_zero,
      Finset.sum_ite_eq',Finset.mem_univ,ite_true,sub_eq_zero]
    rfl
  have he := hg (K-V) ⟨Submodule.sub_mem _ hK hv,fun j hj hj' => hz _ hj hj'.le⟩
  have hh : noiseMoment (K-V) δ m = 0 := hz _ hm le_rfl
  rw [hh,mul_zero,map_sub,eq_comm,sub_eq_zero] at he
  rw [he]
  unfold V modeRead
  rw [map_sum,Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [map_smul,smul_eq_mul]
  change T * (h i * x i) = _
  by_cases hi : degree i%2 = m%2
  · rw [show h i = g (U i)/T from ite_eq_left hi,← mul_assoc,mul_div_cancel₀ _ hp.ne',mul_comm]
  rw [hx i hi,mul_zero,mul_zero,zero_mul]

end Img.Proofs
