import ImgDefs.Disk
import ImgProofs.DiskGram
import ImgProofs.Packet
import ImgProofs.Program

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {U X : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
  {m d p n : ℕ} {A : Frame μ d} {δ C B τ V : ℝ} {D : Disk μ m}

/-- A cube test with a generic single-position image estimate. -/
theorem packet_camera [Fintype X] (L : Labels U X) (H : Packet A p) (hp : 0 < p)
    (ht : Tolerance τ) (hc : 0 < C) (hv : 0 < V)
    (hb : ∀ i, packetEnergy L H i ≤ C/V)
    (h : succeeds A.target (repeated (L.channel μ)) τ n) :
    3*Real.log 2/(16*C)*V ≤ n := by
  obtain ⟨E,he,hev,g,hg⟩ := h
  change E = repeatExp (L.channel μ) n at he
  subst E
  obtain ⟨G,hG⟩ := packet_density H
  by_contra! hl
  apply cube_impossible hp ht H.orth hev (packet_gap hG) _ hg
  intro x i
  obtain ⟨ha,hb'⟩ := packet_chi hG L x i
  apply chi_test (label_valid L _) (label_valid L _) ha
  apply (mul_le_mul_of_nonneg_left (hb'.trans
    (mul_le_mul_of_nonneg_left (hb i) (by norm_num : (0:ℝ) ≤ 16/3)))
    (Nat.cast_nonneg (α := ℝ) n)).trans
  field_simp at hl ⊢
  linarith

theorem disk_D_lower (H : DiskInputs D δ C B) (hm : 0 < m) (hd : Width δ)
    (ht : Tolerance τ) (hC : 1 ≤ C)
    (h : succeeds D.A.target (repeated (D.camera.channel μ)) τ n) (i : Fin (m+1)) :
    diskDLower C * max (diskE δ H.r i) (δ*diskDRate δ m) ≤ n := by
  have hc : 0 < C := by linarith
  have hp := (band_size hm H.width).1
  have hE := disk_E_pos hd H.radii
  have hlog : 0 < Real.log 2 := Real.log_pos (by norm_num)
  unfold diskDLower
  rw [mul_max_of_nonneg _ _ (by positivity)]
  apply max_le
  · obtain ⟨P,hP⟩ := H.individual i
    have hs := packet_camera D.camera P (by norm_num) ht hc (hE i)
      (C := C) (fun j => by rw [Subsingleton.elim j 0]; exact hP) h
    apply le_trans _ hs
    apply mul_le_mul_of_nonneg_right _ (hE i).le
    apply div_le_div_of_nonneg_left (by positivity) (by positivity)
    exact le_mul_of_one_le_right (by positivity) (by nlinarith)
  · have hs := packet_camera D.camera H.corrected hp ht hc
      (mul_pos (by positivity) (hE H.edge)) H.image h
    apply le_trans _ hs
    apply (mul_le_mul_of_nonneg_left (band_E_lower hm hd H.radii H.width H.edge H.central)
      (by positivity : 0 ≤ 3*Real.log 2/(16*C*(6400*C^2)))).trans_eq
    field_simp

theorem disk_Q_lower (H : DiskInputs D δ C B) (hm : 0 < m) (hd : Width δ)
    (ht : Tolerance τ) (hC : 1 ≤ C) (h : succeeds D.A.target D.joint τ n) :
    diskQLower C * diskQRate δ m ≤ n := by
  have hc : 0 < C := by linarith
  have hp := (band_size hm H.width).1
  have hq := q_pos hd m
  obtain ⟨E,he,hv,g,hg⟩ := h
  obtain ⟨G,hG⟩ := packet_density H.quantum
  have hl : noisyLower C < packetTravel m H.p n δ := by
    by_contra! h1
    apply cube_impossible hp ht H.quantum.orth hv (packet_gap hG) _ hg
    intro x i
    apply (H.contraction G hG n E he hv x i).trans
    exact le_of_not_gt fun h2 => (root_test hC (by unfold packetTravel; positivity) h2).not_ge h1
  have hs := mul_le_mul_of_nonneg_right H.width.2 (Real.sqrt_nonneg m)
  rw [Real.mul_self_sqrt (by positivity)] at hs
  unfold noisyLower packetTravel at hl
  unfold diskQLower diskQRate qRate
  field_simp at hl ⊢
  nlinarith only [hl,hs]

end Img.Proofs
