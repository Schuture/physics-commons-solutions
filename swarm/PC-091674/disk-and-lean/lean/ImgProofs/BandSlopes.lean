import ImgProofs.BandUniform

noncomputable section
namespace Img.Proofs
open Real MeasureTheory Filter
open scoped Topology ComplexConjugate
variable {δ z : ℝ} {p : ℝ → ℝ} {x : ℕ → ℝ}

theorem lip_cut {f : ℝ → ℂ} {s t L : ℝ} (a : ℝ) (h : s ≤ t)
    (hl : ∀ v, s ≤ v → v ≤ t → v ≤ a → ‖f v-f s‖ ≤ L*|v-s|)
    (hr : ∀ v, s ≤ v → v ≤ t → a ≤ v → ‖f t-f v‖ ≤ L*|t-v|) :
    ‖f t-f s‖ ≤ L*|t-s| := by
  rcases le_total t a with ha|ha
  · exact hl _ h le_rfl ha
  rcases le_total a s with hb|hb
  · exact hr _ le_rfl h hb
  have htri := dist_triangle (f t) (f a) (f s)
  simp only [dist_eq_norm] at htri
  apply htri.trans
  apply (add_le_add (hr _ hb ha le_rfl) (hl _ hb ha le_rfl)).trans_eq
  rw [← mul_add,abs_of_nonneg (sub_nonneg.mpr ha),abs_of_nonneg (sub_nonneg.mpr hb),
    abs_of_nonneg (sub_nonneg.mpr h)]
  ring

theorem band_zero (S : BandSignal δ p x) (z : ℝ) (hz : 1 ≤ |z|) :
    cameraG p z = 0 := by
  have he : 2 ≤ |2*z| := by rw [abs_mul,abs_of_pos (by norm_num : (0:ℝ) < 2)]; linarith
  change realFT p z = _
  rw [S.rep,bandSignal,tri_zero he,Complex.ofReal_zero,zero_mul]

theorem band_lip (S : BandSignal δ p x) :
    ∃ L : ℝ, 0 ≤ L ∧ ∀ t s, ‖cameraG p t-cameraG p s‖ ≤ L*|t-s| := by
  obtain ⟨u,hu,hb⟩ := dPiece_major S.decay
  let L := ∑' i, u i
  have hl : 0 ≤ L := tsum_nonneg fun i => (norm_nonneg _).trans
    (hb _ _ _ patch_r i 0 (by simp))
  have hz (s t : ℝ) (hs : 1 ≤ |s|) (ht : 1 ≤ |t|) :
      ‖cameraG p t-cameraG p s‖ ≤ L*|t-s| := by
    rw [band_zero S s hs,band_zero S t ht,sub_self,norm_zero]
    exact mul_nonneg hl (abs_nonneg _)
  have he (s t : ℝ) (h : s ≤ t) : ‖cameraG p t-cameraG p s‖ ≤ L*|t-s| := by
    apply lip_cut 0 h
    · intro v hv _ ha
      apply lip_cut (-1) hv
      · intro w hw _ hh
        apply hz <;> rw [abs_of_nonpos (by linarith)] <;> linarith
      · intro w _ hw hh
        exact patch_lip S patch_l hu (hb _ _ _ patch_l) ⟨hh.trans hw,ha⟩ ⟨hh,hw.trans ha⟩
    · intro v _ hv ha
      apply lip_cut 1 hv
      · intro w hw _ hh
        exact patch_lip S patch_r hu (hb _ _ _ patch_r) ⟨ha.trans hw,hh⟩ ⟨ha,hw.trans hh⟩
      · intro w _ hw hh
        apply hz <;> rw [abs_of_nonneg (by linarith)] <;> linarith
  refine ⟨L,hl,fun t s => ?_⟩
  rcases le_total s t with h|h
  · exact he s t h
  rw [norm_sub_rev,abs_sub_comm]
  exact he t s h

def chosenD (p : ℝ → ℝ) (z : ℝ) :=
  if z = 0 ∨ 1 ≤ |z| then 0 else deriv (cameraG p) z

theorem chosen_deriv (S : BandSignal δ p x) (hz : z ≠ 0) (h : |z| < 1) :
    HasDerivAt (cameraG p) (chosenD p z) z := by
  rw [chosenD,ite_eq_right (by simp [hz,h.not_ge])]
  rcases lt_or_gt_of_ne hz with he|he
  · exact (patch_deriv S patch_l ⟨(abs_lt.mp h).1,he⟩).differentiableAt.hasDerivAt
  exact (patch_deriv S patch_r ⟨he,(abs_lt.mp h).2⟩).differentiableAt.hasDerivAt

theorem band_slopes (S : BandSignal δ p x) : Slopes p (chosenD p) := by
  refine ⟨band_zero S,band_lip S,?_,fun z h => by simp [chosenD,h]⟩
  have he (a : ℝ) : ∀ᵐ z : ℝ ∂volume, z ≠ a := by
    simp [ae_iff]
  filter_upwards [he 0,he 1,he (-1)] with z hz h₁ h₂
  rcases lt_or_ge |z| 1 with h|h
  · exact chosen_deriv S hz h
  have ht : 1 < |z| := by
    rcases le_total z 0 with ha|ha
    · rw [abs_of_nonpos ha] at *; grind
    rw [abs_of_nonneg ha] at *; grind
  simp only [chosenD,h,or_true,ite_true]
  apply (hasDerivAt_const (x:=z) (0:ℂ)).congr_of_eventuallyEq
  filter_upwards [continuous_abs.continuousAt.eventually (lt_mem_nhds ht)] with t ht'
  exact band_zero S t (le_of_lt ht')

theorem camera_reflect (p : ℝ → ℝ) (z : ℝ) :
    cameraG p (-z) = conj (cameraG p z) := by
  simp only [cameraG,angularFT,← integral_conj,phaseWave,map_mul,Complex.conj_ofReal,
    ← Complex.exp_conj,Complex.conj_I]
  apply integral_congr_ae
  exact ae_of_all _ fun t => by simp

theorem chosen_reflect (S : BandSignal δ p x) (z : ℝ) :
    chosenD p (-z) = -conj (chosenD p z) := by
  by_cases h : z = 0 ∨ 1 ≤ |z|
  · simp [chosenD,h]
  push Not at h
  have ht := chosen_deriv S h.1 h.2
  have hs := chosen_deriv S (neg_ne_zero.mpr h.1) (by simpa using h.2)
  have hl := hs.scomp z (hasDerivAt_id' z).neg
  have hr := Complex.conjCLE.toContinuousLinearMap.hasFDerivAt.comp_hasDerivAt z ht
  have hf : cameraG p ∘ (fun y => -y) = Complex.conjCLE.toContinuousLinearMap ∘ cameraG p :=
    funext (camera_reflect p)
  rw [hf] at hl
  have he : -chosenD p (-z) = conj (chosenD p z) := by simpa using hl.unique hr
  exact neg_eq_iff_eq_neg.mp he

end Img.Proofs
