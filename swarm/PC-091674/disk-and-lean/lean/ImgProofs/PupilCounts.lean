import ImgProofs.PupilConvergence
import ImgProofs.OpticalAffinity
import ImgProofs.ModeSeries
import ImgProofs.Joint

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ C τ : ℝ}

theorem lu_test (hm : 0 < m) (hd : Width δ) (hc : 0 < C)
    (P : ∀ N, Nonempty (PupilLU N δ C)) :
    Nonempty (PurifiedPair (slitBeta m) (slitJoint δ) (purCost C * qScale δ m ^ 2)) := by
  exact pupil_pair_test hm hd hc (uniform_pupil hd) P

theorem lu_necessary (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hc : 0 < C)
    (P : ∀ N, Nonempty (PupilLU N δ C)) :
    1/(4*purCost C)*qRate δ m < slitQ τ m δ := by
  obtain ⟨R⟩ := lu_test hm hd hc P
  exact q_necessary (D:=⟨Source,slitBeta m,slitJoint δ,rotatedChannel m δ⟩)
    R hd ht (pur_cost_pos hc) (minimum ⟨_,joint_sufficient hm hd ht⟩).1

theorem mode_budget (ht : Tolerance τ) (H : PupilModeInputs) :
    ∃ K : ℝ, 0 < K ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
      Fintype.card (Port m) = m+1 ∧ BornSingle δ (rotatedChannel m δ) ∧
      (∃ n, succeeds (slitBeta m) (repeated (rotatedChannel m δ)) τ n) ∧
      jointCount m δ τ ≤ photons (slitBeta m) (repeated (rotatedChannel m δ)) τ ∧
      (photons (slitBeta m) (repeated (rotatedChannel m δ)) τ:ℝ) ≤ K * qRate δ m := by
  obtain ⟨C,hC,l,hl⟩ := H
  let B := 3*C
  have hB : 3 ≤ B := by unfold B; linarith
  have hp : 0 < B := by linarith
  have ht' := ht.1
  obtain ⟨k,hk⟩ := bias_cutoff ((259840*B*(2*B^4+B))^2) ht'
  refine ⟨2*(16*(128*B^6)*(64960*B)^2)/τ^2+1,by positivity,max l k,?_⟩
  intro m hm δ hd
  obtain ⟨hm₁,hm₂⟩ := max_le_iff.mp hm
  obtain ⟨R⟩ := hl m hm₁ δ hd
  obtain ⟨N,he,_⟩ := specified_network R hd hC
  obtain ⟨hm',hb⟩ := hk m hm₂
  obtain ⟨n,hn,hu⟩ := network_cost N hm' hd ht.1 hB hb
  have hs := success_mono (realize_receiver N hm' hB).available (minimum ⟨n,hn⟩).1
  rw [← he]
  exact ⟨ports_card _,network_born hm' N,⟨n,hn⟩,photon_le hs,
    (Nat.cast_le.mpr (photon_le hn)).trans hu⟩

theorem lu_receiver (ht : Tolerance τ) (L : PupilInputs) (H : PupilModeInputs) :
    UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧ SpecifiedReceiver τ := by
  obtain ⟨C,hC,h⟩ := L
  obtain ⟨K,hK,l,hl⟩ := mode_budget ht H
  have hp : 0 < C := by linarith
  have hf := pur_cost_pos hp
  constructor
  · refine ⟨1/(4*purCost C),K,by positivity,hK,max 1 l,?_⟩
    intro m hm δ hd
    obtain ⟨hm₁,hm₂⟩ := max_le_iff.mp hm
    obtain ⟨_,_,_,hn,hu⟩ := hl m hm₂ δ hd
    exact ⟨(lu_necessary hm₁ hd ht hp (h _ hd)).le,(Nat.cast_le.mpr hn).trans hu⟩
  · refine ⟨K*(4*purCost C),by positivity,max 1 l,?_⟩
    intro m hm δ hd
    obtain ⟨hm₁,hm₂⟩ := max_le_iff.mp hm
    obtain ⟨ha,hb,hs,hn,hu⟩ := hl m hm₂ δ hd
    refine ⟨ha,hb,hs,hn,hu.trans ?_⟩
    have hq := (lu_necessary hm₁ hd ht hp (h _ hd)).le
    rw [one_div,inv_mul_eq_div,div_le_iff₀ (by positivity),mul_comm _ (4*purCost C)] at hq
    rw [mul_assoc]
    exact mul_le_mul_of_nonneg_left hq hK.le

theorem slit_counts (ht : Tolerance τ) (L : PupilInputs) (H : PupilModeInputs)
    (D : SharpCameraInputs) : SlitCounts τ ∧ SpecifiedReceiver τ := by
  obtain ⟨hq,hn⟩ := lu_receiver ht L H
  exact ⟨⟨hq,slit_camera ht D⟩,hn⟩

end Img.Proofs
