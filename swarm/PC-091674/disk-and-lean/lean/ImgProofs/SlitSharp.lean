import ImgProofs.BandEnergy
import ImgProofs.PassResidual

/-! The two sharp laws for the same object family and photon counts as the explicit bounds. -/
noncomputable section
namespace Img.Proofs
variable {τ : ℝ}

theorem sharp_camera_inputs : SharpCameraInputs := by
  exact camera_inputs (fun _ hd => passband_bounds hd)

theorem sharp_camera (ht : Tolerance τ) :
    UniformOrder (slitD τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧ RadiusRange slitRadius := by
  exact slit_camera ht sharp_camera_inputs

theorem sharp (ht : Tolerance τ) : SlitCounts τ ∧ SpecifiedReceiver τ := by
  exact counts_passband ht (fun _ hd => passband_bounds hd)

theorem counts_precision (ht : Tolerance τ) :
    PreciseLog (slitQ τ) 1 ∧ PreciseLog (slitD τ) 2 ∧ PreciseLog (slitRatio τ) 1 := by
  exact optical_precision (sharp ht).1

theorem sharp_inverse (ht : Tolerance τ) :
    HasOrders (slitQ τ) ∧ HasOrders (slitD τ) ∧
    InverseLaw (slitQ τ) 1 ∧ InverseLaw (slitD τ) 2 ∧
    ExposureRatio (slitQ τ) (slitD τ) 2 := by
  obtain ⟨hq,hd,_⟩ := counts_precision ht
  exact ⟨has_orders le_rfl (by norm_num) hq,has_orders (by norm_num) le_rfl hd,
    inverse_law le_rfl (by norm_num) hq,inverse_law (by norm_num) le_rfl hd, exposure_ratio hq hd⟩

end Img.Proofs
