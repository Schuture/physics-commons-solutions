import ImgProofs.Protocol
import ImgProofs.ReadObservable
import ImgProofs.ShotBound

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ τ z η C : ℝ}

theorem slit_bounds (hm : 0 < m) (hd : Width δ) (hC : shotConstant ≤ C)
    (B : BandDesign m δ z C) : ProgramBounds (slitProgram m δ) m δ z C := by
  obtain ⟨K,hK,h1,h2⟩ := B.upper
  refine ⟨?_,fun a => B.lower _ a.property,⟨⟨K,hK⟩,h1,h2⟩⟩
  intro a
  have h : feasible m δ a.val := a.property
  have ht : noiseMoment a.val δ m = 1 := by rw [h.2.2 _ hm le_rfl,ite_eq_left rfl]
  exact (shot_lower hm hd h.1 ht).trans
    (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right hC (q_pos hd m).le) (shot_nn _ _))

theorem slit_dark (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (he : 0 < η) (he' : η ≤ 1) (hC : 1 ≤ C) (hf : shotConstant ≤ C) (hb : C/m ≤ τ^2/2)
    (B : BandDesign m δ z C)
    (A : ObservableBank m δ z (optimum (slitProgram m δ) z) C)
    {a b : Source} (hg : (7/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b))
    (hl : SingleLeakage δ z (C/(40*optimum (slitProgram m δ) z^2)) a b) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ (protocolCount m δ η z τ) ∧
    NoisyLaw (protocolCount m δ η z τ) (slitProgram m δ) m δ z η C τ := by
  obtain ⟨D,hp,hq,hs⟩ := read_observable A
  exact protocol_noise ⟨D,A.peak,A.pos,hp,hq,hs,a,b,hg,hl⟩
    (slit_bounds hm hd hf B) hm hd hz ht hC he he' hb

end Img.Proofs
