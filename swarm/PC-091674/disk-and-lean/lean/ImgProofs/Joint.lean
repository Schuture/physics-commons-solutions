import ImgProofs.GridPOVM
import ImgProofs.PlaneIntegral
import ImgProofs.JointLower
import ImgProofs.ExplicitUpper

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {m : ℕ} {h δ τ : ℝ}

theorem plane_effect (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (δ u : ℝ)
    (B : GridBasis m) (y : Option (Cell m)) :
    gridEffect h B y (plane δ u) (plane δ u) = born B (gridState m h (h*δ) u) y := by
  have := slit_probability
  cases y with
  | none =>
    rw [effect_none,projection_plane hm hh hmh,beamPair_self,born]
    have he (t : Point) : ‖plane δ u t‖ = 1 := Complex.norm_exp_ofReal_mul_I _
    simp [he]
  | some j => rw [effect_some,projection_plane hm hh hmh,born]

theorem grid_single (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (δ : ℝ)
    (B : Fin (m+1) → GridBasis m) :
    BornSingle δ (randomized (gridExperiment allObjects h (h*δ) B)) := by
  refine ⟨gridPOVM h B,grid_povm hm hh hmh B,?_⟩
  intro a y
  simp only [gridPOVM,plane_effect hm hh hmh,object_mul,gridExperiment,
    Nat.cast_succ]

theorem slit_access (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (δ : ℝ) :
    GridAccess (slitJoint δ) allObjects m h (h*δ) :=
  fun B _ => Or.inr ⟨_,grid_single hm hh hmh δ B,rfl⟩

theorem joint_sufficient (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    succeeds (slitBeta m) (slitJoint δ) τ (qUpper δ τ m) := by
  obtain ⟨h1,h2⟩ := angle_range hm hd ht
  obtain ⟨hh,hmh⟩ := step_range hm ht
  obtain ⟨S⟩ := spectral_grid hm hh hmh h1 h2 (slit_access hm hh hmh δ)
  exact explicit_Q_sufficient hm hd ht S
    (explicit_approx allObjects (slitBeta m) (fun _ _ => rfl) h1 h2).1

theorem joint_explicit (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    qLower δ m < jointCount m δ τ ∧ jointCount m δ τ ≤ qUpper δ τ m := by
  have h := joint_sufficient hm hd ht
  exact ⟨joint_necessary hm hd ht (minimum ⟨_,h⟩).1,photon_le h⟩

end Img.Proofs
