import ImgProofs.ToyBasic

noncomputable section
namespace Img.Proofs
open Toy
variable {m : ℕ} {δ : ℝ}

theorem toy_bank (hm : 0 < m) (hd : Width δ) :
    Nonempty (QuantumBank (slit m δ) δ 8) := by
  have hq := q_pos hd m
  have hv := coin_law hq (toy_qsmall hm hd)
  refine ⟨⟨Bool, setting m δ, fun a _ => hv a, obs m δ, w m, 0, beta m, ?_,
    fun i => by rw [toy_w]; norm_num, ?_, fixed_access _, ?_, toy_mom hm hd⟩⟩
  · intro a j
    simp [w, ite_mul]
  · intro i
    rw [toy_w]
    have h : (0:ℝ) ≤ gap i := by positivity
    nlinarith
  · intro a i
    have he : ev (setting m δ a i) (obs m δ i) = beta m a i := by
      unfold setting obs beta
      rw [ev_mul, ev_div, coin_ev]
      field_simp
    rw [he, sub_self, abs_zero]
    have := hd.1
    positivity

theorem toy_purified (hm : 0 < m) (hd : Width δ) :
    Nonempty (PurifiedPair (beta m) (repeated (quantum m δ)) (8*qScale δ m^2)) := by
  have hq := q_pos hd m
  have hq' := toy_qsmall hm hd
  refine ⟨⟨true,false,by rw [toy_gap hm]; norm_num, 1 - qScale δ m ^ 2,
    ⟨by nlinarith, by nlinarith⟩, by nlinarith, ?_⟩⟩
  intro n E he _
  change E = repeatExp (quantum m δ) n at he
  subst E
  have hπ := alloc_law hm (show ∀ i, 0 < len (w m i) by simp [toy_w]) (ratio_pos hd)
  have hv := mix_valid (p := setting m δ) (fun a _ => coin_law hq hq' a) hπ
  have h := affinity_tensor (hv true) (hv false) n
  have ha : (∑ z, Real.sqrt ((quantum m δ).p true z * (quantum m δ).p false z))^2 =
      1-qScale δ m^2 := coin_mix_affinity hq' hq hπ
  rw [ha] at h
  exact h

theorem toy_camera_valid (hm : 0 < m) (hd : Width δ) : (camera m δ).Valid :=
  coin_law (toy_dpos hm hd) (by linarith [toy_dsmall hd m])

theorem toy_contrast (hm : 0 < m) (hd : Width δ) {g : GramData m δ 8}
    (hg : g.r = m) : Nonempty (CameraPair (slit m δ) g) := by
  have hS := S_pos hd m
  have ha := toy_dpos hm hd
  have ha' := toy_dsmall hd m
  refine ⟨⟨true,false,?_,?_,(bigS δ m)⁻¹,?_,(m:ℝ)^2,?_,?_⟩⟩
  · change (9/10:ℝ)^2 ≤ sqDist (beta m true) (beta m false)
    rw [toy_gap hm]
    norm_num
  · change Dominated (coin (camAmp m δ) true) (coin (camAmp m δ) false)
    intro x hx
    cases x <;> simp [coin, Toy.sign] at hx <;> linarith
  · rw [abs_of_pos (by positivity)]
    field_simp
    norm_num
  · rw [hg]
    nlinarith
  · apply (mul_le_mul_of_nonneg_right (coin_chi ha ha') (sq_nonneg _)).trans_eq
    unfold camAmp
    field_simp

theorem toy_Z (hm : 0 < m) (hd : Width δ) (a : Bool) (v : Vec m) :
    ev ((camera m δ).p a) (fun x => dot v (feature m x)^2) ≤ 8 * lenSq v := by
  apply ev_bound (toy_camera_valid hm hd a)
  intro x
  have hf : lenSq (feature m x) = 1 := by
    obtain ⟨t,_,ht⟩ := toy_last hm
    cases x <;> simp [lenSq, feature, Toy.sign, ht, ite_pow]
  apply (dot_sq v _).trans
  rw [hf]
  linarith [lenSq_nn v]

theorem toy_R (hm : 0 < m) (hd : Width δ) :
    ∑ i, lenSq (reconstruct m δ i) ≤ 8 * dRate δ m m := by
  obtain ⟨t,_,ht⟩ := toy_last hm
  have ha := toy_dpos hm hd
  change _ ≤ 8 * (1 / camAmp m δ ^ 2)
  rw [Finset.sum_eq_single t]
  · simp [reconstruct, lenSq, ht, mul_ite, ite_pow]
    field_simp
    norm_num
  · intro i _ hi
    simp [lenSq, reconstruct, ht, hi]
  · simp

theorem toy_mean (hm : 0 < m) (hd : Width δ) (a : Bool) (j : Fin m) :
    dot (reconstruct m δ j) (mean ((camera m δ).p a) (feature m)) = beta m a j := by
  obtain ⟨t,_,ht⟩ := toy_last hm
  have ha := toy_dpos hm hd
  rw [dot, Finset.sum_eq_single t]
  · simp only [camera, reconstruct, mean, feature, ev_mul, coin_ev, ht t, ite_true, beta]
    field_simp
  · intro i _ hi
    simp [reconstruct, ht, hi]
  · simp

theorem toy_fit (hm : 0 < m) (hd : Width δ) {g : GramData m δ 8}
    (hg : g.r = m) : Nonempty (CameraFit (slit m δ) g) := by
  refine ⟨⟨toy_camera_valid hm hd, feature m, reconstruct m δ, 0, toy_Z hm hd,
    by rw [hg]; exact toy_R hm hd, ?_⟩⟩
  intro a
  have := hd.1
  refine ⟨0,0,?_,?_,?_⟩
  · intro j
    change (0:ℝ) + dot (reconstruct m δ j) (mean ((camera m δ).p a) (feature m)) -
      beta m a j = 0 + dot (reconstruct m δ j) 0
    rw [toy_mean hm hd]
    simp [dot]
  · simp only [lenSq, Pi.zero_apply, zero_pow (by decide : 2 ≠ 0), Finset.sum_const_zero]
    positivity
  · simp only [lenSq, Pi.zero_apply, zero_pow (by decide : 2 ≠ 0), Finset.sum_const_zero]
    positivity

theorem toy_hyp : SlitHyp Toy.slit (fun m _ => m) := by
  refine ⟨8,by norm_num,1,?_⟩
  intro m hm δ hd
  obtain ⟨g,hg⟩ := toy_gram hm hd
  exact ⟨⟨g,hg,(toy_bank hm hd).some,(toy_purified hm hd).some,
    (toy_fit hm hd hg).some,(toy_contrast hm hd hg).some⟩⟩

end Img.Proofs
