import ImgProofs.VectorWitness

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ}

theorem atom_weights (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) :
    ∃ (J : Type) (_ : Fintype J) (w : J → ℝ) (a : J → SupportAtom (6*m)),
      IsLaw w ∧ ∀ K ∈ cleanSpace (6*m) m δ,
        slitT m δ z/2 * noiseMoment K δ m = ∑ j, w j * atomEval δ z (a j) K := by
  have : Nonempty (SupportAtom (6*m)) :=
    ⟨⟨⟨0,by norm_num⟩,axis 0,0,0,axis_norm _,by simp,by simp,Or.inl rfl⟩⟩
  apply support_null _ _ ((slitT m δ z/2) • linearMoment (6*m) δ m)
  intro K hK h
  let x := slitT m δ z/2 * noiseMoment K δ m
  have ha : max (shotNorm K δ) (√z * opNorm K) ≤ x := atoms_control K h
  have ht := slitT_pos hm hd z
  have h0 := (shot_nn _ _).trans ((le_max_left _ _).trans ha)
  have he : x = 0 := by
    by_contra hn
    have hp : 0 < noiseMoment K δ m := pos_of_mul_pos_right (lt_of_le_of_ne h0 (Ne.symm hn))
      (by positivity)
    have hl := (clean_normalize hK hp z).trans
      (mul_le_mul_of_nonneg_left ha (one_div_pos.mpr hp).le)
    unfold x at hl
    field_simp at hl
    linarith
  rw [he,max_le_iff] at ha
  refine ⟨he,fun t => ?_⟩
  have hu := (shot_bound K δ t.p).trans ha.1
  have hs : 0 ≤ opNorm K := norm_nonneg _
  have hb := pow_le_pow_left₀ (norm_nonneg _) hu 2
  have hh := pow_le_pow_left₀ (mul_nonneg (sqrt_nonneg _) hs) ha.2 2
  rw [mul_pow,sq_sqrt hz] at hh
  nlinarith only [hb,hh,atom_bound K δ hz t]

theorem vector_dual (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) :
    ∃ (D : DualContrast m δ z) (a : D.I → SupportAtom (6*m)), (∀ i, (a i).p = D.p i) ∧
      ∀ K ∈ paritySpace (6*m) m,
        slitT m δ z/2 * modeRead K δ D.h = ∑ i, D.w i * atomEval δ z (a i) K := by
  obtain ⟨J,hJ,w,a,hw,he⟩ := atom_weights hm hd hz
  let g := ∑ j, w j • atomEval δ z (a j)
  have hg (K) : g K = ∑ j, w j * atomEval δ z (a j) K := by
    simp only [g,LinearMap.sum_apply,LinearMap.smul_apply,smul_eq_mul]
  obtain ⟨h,h1,h2,h3⟩ := dual_coordinates hm hd z g (fun K h => (he K h).trans (hg K).symm)
  have hu (K) (hK : K ∈ paritySpace (6*m) m) :=
    (h3 K hK).trans (hg K)
  refine ⟨⟨h,h1,h2,J,w,hw,fun i => (a i).p,?_⟩,a,fun _ => rfl,hu⟩
  intro K hs hp
  have hh := (mean_square hw (fun i => atomEval δ z (a i) K)).trans
    (ev_mono hw (fun i => atom_bound K δ hz (a i)))
  rw [ev_add,ev_const hw] at hh
  change (slitT m δ z * modeRead K δ h)^2 ≤ _
  rw [show slitT m δ z * modeRead K δ h =
      2 * ev w (fun i => atomEval δ z (a i) K) by
    unfold ev; linarith only [hu K ⟨hs,hp⟩],mul_pow]
  rw [show (2:ℝ)^2=4 by norm_num]
  exact mul_le_mul_of_nonneg_left hh (by norm_num)

end Img.Proofs
