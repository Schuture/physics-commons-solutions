import ImgProofs.SectionLower
import ImgProofs.SectionUpper
import ImgProofs.Network
import ImgProofs.Exposure

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ C τ : ℝ}

theorem sharp_position (S : CameraSection m δ C) (hd : Width δ) (hC : 1 ≤ C)
    (H : CameraRemainder m δ C) (ht : Tolerance τ)
    (hm : sectionThreshold C ≤ √m) (hb : sectionBias C / m ≤ τ^2/2) :
    Between (log 2 / chiFactor C) (16*dualFactor C/τ^2 + C^2)
      (slitD τ m δ) (dRate δ (slitRadius m δ) m) := by
  obtain ⟨n,hn,hu⟩ := section_budget S hd hC H ht.1 hb
  have hs := density_minimum ⟨n,hn⟩
  exact ⟨(section_necessary S hd (by linarith) ht hm hs.1).le,
    (Nat.cast_le.mpr (hs.2 hn)).trans hu⟩

theorem slit_camera (ht : Tolerance τ) (H : SharpCameraInputs) :
    UniformOrder (slitD τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧
    RadiusRange slitRadius := by
  obtain ⟨C,hC,l,hl⟩ := H
  have hc : 0 < C := by linarith
  have hp := ht.1
  have hf := dual_factor_pos hc
  obtain ⟨k,hk⟩ := bias_cutoff (sectionBias C) hp
  obtain ⟨n,hn⟩ := exists_nat_gt (sectionThreshold C ^ 2)
  constructor
  · have hg : 0 < log 2 := log_pos (by norm_num)
    refine ⟨log 2/chiFactor C,16*dualFactor C/τ^2 + C^2,
      by unfold chiFactor; positivity, by positivity, max l (max k n),?_⟩
    intro m hm δ hd
    obtain ⟨hl',h⟩ := max_le_iff.mp hm
    obtain ⟨hk',hn'⟩ := max_le_iff.mp h
    obtain ⟨⟨S⟩,hr⟩ := hl m hl' δ hd
    exact sharp_position S hd hC hr ht
      (le_sqrt_of_sq_le (hn.le.trans (Nat.cast_le.mpr hn'))) (hk m hk').2
  · refine ⟨C,hC,l,?_⟩
    intro m hm δ hd
    obtain ⟨⟨S⟩,_⟩ := hl m hm δ hd
    exact (slit_r_range S hd hc).2

/-- The uniform constant-level laws for the same two counts as in the short
proof. The object class, camera density and pupil effects are fixed. -/
theorem optical_counts (ht : Tolerance τ) (Q : NetworkInputs) (D : SharpCameraInputs) :
    SlitCounts τ := by
  exact ⟨(slit_receiver ht Q).1,slit_camera ht D⟩

theorem optical_precision (H : SlitCounts τ) :
    PreciseLog (slitQ τ) 1 ∧ PreciseLog (slitD τ) 2 ∧ PreciseLog (slitRatio τ) 1 := by
  obtain ⟨hq,hd,hr⟩ := H
  have h₁ := precise_transfer hq quantum_precision
  have h₂ := precise_transfer hd (camera_precision hr)
  exact ⟨h₁,h₂,ratio_precision h₁ h₂⟩

theorem optical_inverse (ht : Tolerance τ) (Q : NetworkInputs) (D : SharpCameraInputs) :
    HasOrders (slitQ τ) ∧ HasOrders (slitD τ) ∧
    InverseLaw (slitQ τ) 1 ∧ InverseLaw (slitD τ) 2 ∧
    ExposureRatio (slitQ τ) (slitD τ) 2 := by
  obtain ⟨hq,hd,_⟩ := optical_precision (optical_counts ht Q D)
  exact ⟨has_orders le_rfl (by norm_num) hq,has_orders (by norm_num) le_rfl hd,
    inverse_law le_rfl (by norm_num) hq,inverse_law (by norm_num) le_rfl hd, exposure_ratio hq hd⟩

end Img.Proofs
