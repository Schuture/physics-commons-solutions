import ImgProofs.MirrorShift

noncomputable section
namespace Img.Proofs
open Real
attribute [local instance] slit_probability
variable {m : ℕ} {δ z : ℝ} {D : DualContrast m δ z}
variable (a : D.I → SupportAtom (6*m))

def fromScene (K : ModeOp (6*m)) :=
  ∑ i, D.w i * evalOp (a i).y (projected _ δ (a i).p.val) (parityPart m K)

def fromStray (K : ModeOp (6*m)) :=
  ∑ i, D.w i * evalOp (a i).u (a i).v (parityPart m K)

theorem move_source (hd : Width δ) (ha : ∀ i, (a i).p = D.p i) (r : ℝ) :
    ∃ o : Source, Movement (scene δ o) 1 0 (2*projLoss m δ + 2*r^2)
      (fun K => 2*r*fromScene a K) := by
  obtain ⟨o,ho⟩ := common_source D
  have hm := move_sum D.law (fun i => shift_plane hd (a i).p (a i).y (a i).hy r)
  have he : (fun K => 2*r*fromScene a K) =
      fun K => ∑ i, D.w i * (2*r*evalOp (a i).y (projected _ δ (a i).p.val) (parityPart m K)) := by
    funext K
    rw [fromScene,Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => mul_left_comm _ _ _
  refine ⟨o,?_⟩
  rw [he]
  apply move_eq hm
  intro X _ B hB t _ x
  rw [scene,ho (fun u => B x (plane δ u) (plane δ u)) ((effect_continuous hB x).comp (plane_continuous δ))]
  simp only [Finset.sum_apply,Pi.smul_apply,smul_eq_mul,ha,symmetricMean,symmetricBeam,Pi.add_apply,bare]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem move_stray (r : ℝ) :
    ∃ s : StrayState, Movement (fun F _ => s.read F) 1 0 (2*r^2)
      (fun K => 2*r*fromStray a K) := by
  let V i := legSynth (a i).v
  let W i := legSynth (reflectMode (a i).v)
  let p (F : PupilForm) := ∑ i, D.w i * (1/2*(F (V i) (V i) + F (W i) (W i)))
  have hh : (∑ i, D.w i • symmetricBeam (V i) (W i)) = (fun F (_ : ℝ) => p F) := by
    funext F t
    simp only [p,Finset.sum_apply,symmetricBeam,bare,Pi.smul_apply,smul_eq_mul,Pi.add_apply]
  have hm := move_sum D.law (fun i => shift_stray (a i).unit (a i).hu m r)
  have he : (fun K => 2*r*fromStray a K) =
      fun K => ∑ i, D.w i * (2*r*evalOp (a i).u (a i).v (parityPart m K)) := by
    funext K
    rw [fromStray,Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => mul_left_comm _ _ _
  dsimp only [V,W] at hh
  rw [hh,← he] at hm
  refine ⟨⟨p,hm.1,?_⟩,hm⟩
  intro c F
  unfold p
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [Pi.smul_apply,smul_eq_mul]
  ring

theorem stray_sources (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 ≤ z) (o : Source)
    (D : DualContrast m δ z) :
    ∃ p q u : Source, (7/10:ℝ)^2 ≤ sqDist (slitBeta m p) (slitBeta m q) ∧
      SameState ((1/4:ℝ) • scene δ o + (3/4:ℝ) • scene δ u) (scene δ p) ∧
      ∀ K : ModeOp (6*m), allObjects.integral p (signal K δ) -
        allObjects.integral q (signal K δ) = (3/4)*modeRead K δ D.h := by
  have hp : 0 < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  let t : Fin m := ⟨m-1,by omega⟩
  have ht : degree t = m := Nat.sub_add_cancel hp
  obtain ⟨hv,hgap⟩ := dual_gap hm hd hz D t ht
  obtain ⟨s,hs,_,_,hdiff⟩ := tilted_sources hv δ
  choose b hb using fun j => two_sources o (s j)
    (by norm_num : (0:ℝ) ≤ 1/4) (by norm_num)
  have hh (f : ℝ → ℝ) (hf : Continuous f) :
      allObjects.integral (b true) f - allObjects.integral (b false) f =
      3/4*(allObjects.integral (s true) f - allObjects.integral (s false) f) := by
    rw [hb true f hf,hb false f hf]; ring
  refine ⟨b true,b false,s true,?_,?_,?_⟩
  · apply le_trans _ (Finset.single_le_sum
      (f:=fun i => (slitBeta m (b true) i-slitBeta m (b false) i)^2)
      (fun i _ => sq_nonneg _) (Finset.mem_univ t))
    have he : slitBeta m (b true) t - slitBeta m (b false) t =
        3/4*(slitBeta m (s true) t - slitBeta m (s false) t) :=
      hh _ (legCoord_cont _)
    rw [he,hdiff]
    exact pow_le_pow_left₀ (by norm_num) (by linarith) _
  · intro X _ B hB t _ x
    simp only [Pi.add_apply,Pi.smul_apply,smul_eq_mul,scene]
    rw [hb true (fun u => B x (plane δ u) (plane δ u)) ((effect_continuous hB x).comp (plane_continuous δ))]
    ring
  intro K
  rw [hh _ (signal_cont K δ)]
  apply congrArg ((3/4:ℝ) * ·)
  unfold modeRead noiseMoment
  rw [← packet_mean _ (signal_cont _ _)]
  simp only [Mixtures.integral,allObjects,hs,tilted_eval hv _ (signal_cont _ _)]
  norm_num
  ring

end Img.Proofs
