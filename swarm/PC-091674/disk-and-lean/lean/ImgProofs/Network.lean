import ImgProofs.Purification
import ImgProofs.PhysicalReceiver

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ C τ : ℝ}

theorem network_comparison (H : SlitNetwork m δ C) (P : CholeskyControl m δ C)
    (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hC : 3 ≤ C)
    (hb : (259840*C*(2*C^4+C))^2 / m ≤ τ^2 / 2) :
    (∃ n, succeeds (slitBeta m) (repeated H.channel) τ n) ∧
    1/(16*C^2)*qRate δ m ≤ slitQ τ m δ ∧
    jointCount m δ τ ≤ photons (slitBeta m) (repeated H.channel) τ ∧
    (photons (slitBeta m) (repeated H.channel) τ:ℝ) ≤
      (2*(16*(128*C^6)*(64960*C)^2)/τ^2 + 1)*qRate δ m := by
  obtain ⟨n,hn,hu⟩ := network_cost H hm hd ht.1 hC hb
  obtain ⟨R⟩ := sharp_test P hm hd (by linarith)
  have hs := success_mono (realize_receiver H hm hC).available (minimum ⟨n,hn⟩).1
  have hq := q_necessary (D:=H.system) R hd ht (by have : 0 < C := (by linarith); positivity)
    (minimum ⟨_,hs⟩).1
  rw [show (4:ℝ)*(4*C^2) = 16*C^2 by ring] at hq
  exact ⟨⟨n,hn⟩,hq.le,photon_le hs,(Nat.cast_le.mpr (photon_le hn)).trans hu⟩

theorem slit_receiver (ht : Tolerance τ) (H : NetworkInputs) :
    UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧ NetworkLaw τ := by
  obtain ⟨C,hC,l,hl⟩ := H
  have hC' : 0 < C := by linarith
  have ht' := ht.1
  obtain ⟨k,hk⟩ := bias_cutoff ((259840*C*(2*C^4+C))^2) ht'
  let K := (2*(16*(128*C^6)*(64960*C)^2)/τ^2+1)
  have hp : 0 < K := by unfold K; positivity
  constructor
  · refine ⟨1/(16*C^2),K,by positivity,hp,max l k,?_⟩
    intro m hm δ hd
    obtain ⟨hm₁,hm₂⟩ := max_le_iff.mp hm
    obtain ⟨⟨N⟩,⟨P⟩⟩ := hl m hm₁ δ hd
    obtain ⟨_,hq,hn,hu⟩ := network_comparison N P (hk m hm₂).1 hd ht hC (hk m hm₂).2
    exact ⟨hq,(Nat.cast_le.mpr hn).trans hu⟩
  · refine ⟨C,K*(16*C^2),hC,by positivity,max l k,?_⟩
    intro m hm δ hd
    obtain ⟨hm₁,hm₂⟩ := max_le_iff.mp hm
    obtain ⟨⟨N⟩,⟨P⟩⟩ := hl m hm₁ δ hd
    obtain ⟨hs,hq,hn,hu⟩ := network_comparison N P (hk m hm₂).1 hd ht hC (hk m hm₂).2
    refine ⟨N,ports_card _,network_born (hk m hm₂).1 N,hs,hn,hu.trans ?_⟩
    rw [mul_assoc K]
    apply mul_le_mul_of_nonneg_left _ hp.le
    rw [one_div,inv_mul_eq_div,div_le_iff₀ (by positivity),mul_comm _ (16*C^2)] at hq
    exact hq

end Img.Proofs
