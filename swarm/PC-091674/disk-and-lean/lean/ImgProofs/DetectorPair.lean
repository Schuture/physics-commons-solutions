import ImgProofs.CommonSource
import ImgProofs.LegendreOrtho

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {m : ℕ} {δ z : ℝ}

structure DetectorPair (D : DualContrast m δ z) (a b : Source) : Prop where
  gap : (7/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b)
  common : ∀ f : ℝ → ℝ, Continuous f → (∀ u : Point, 0 ≤ f u.val) →
    symmetricMean D f ≤ 4*allObjects.integral a f
  contrast : ∀ K : ModeOp (6*m), allObjects.integral a (signal K δ) -
    allObjects.integral b (signal K δ) = (3/4)*modeRead K δ D.h

theorem detector_pair (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 < z) :
    ∃ (D : DualContrast m δ z) (a b : Source), DetectorPair D a b := by
  have hp : 0 < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  obtain ⟨D⟩ := slit_dual hp hd hz
  let t : Fin m := ⟨m-1,by omega⟩
  have ht : degree t = m := Nat.sub_add_cancel hp
  obtain ⟨hv,hgap⟩ := dual_gap hm hd hz.le D t ht
  obtain ⟨s,hs,_,_,hdiff⟩ := tilted_sources hv δ
  obtain ⟨r,hr⟩ := common_source D
  choose a ha using fun j => two_sources r (s j)
    (by norm_num : (0:ℝ) ≤ 1/4) (by norm_num)
  have hh (f : ℝ → ℝ) (hf : Continuous f) :
      allObjects.integral (a true) f - allObjects.integral (a false) f =
      3/4*(allObjects.integral (s true) f - allObjects.integral (s false) f) := by
    rw [ha true f hf,ha false f hf]
    ring
  refine ⟨D,a true,a false,?_,?_,?_⟩
  · apply le_trans _ (Finset.single_le_sum
      (f:=fun i => (slitBeta m (a true) i-slitBeta m (a false) i)^2)
      (fun i _ => sq_nonneg _) (Finset.mem_univ t))
    have he : slitBeta m (a true) t - slitBeta m (a false) t =
        3/4*(slitBeta m (s true) t - slitBeta m (s false) t) :=
      hh _ (legCoord_cont _)
    rw [he,hdiff]
    exact pow_le_pow_left₀ (by norm_num) (by linarith) _
  · intro f hf hf'
    rw [ha _ f hf,hr f hf]
    have h : 0 ≤ allObjects.integral (s true) f := integral_nonneg hf'
    linarith
  intro K
  rw [hh _ (signal_cont K δ)]
  apply congrArg ((3/4:ℝ) * ·)
  unfold modeRead noiseMoment
  rw [← packet_mean _ (signal_cont _ _)]
  simp only [Mixtures.integral,allObjects,hs,tilted_eval hv _ (signal_cont _ _)]
  norm_num
  ring

end Img.Proofs
