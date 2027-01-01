import ImgProofs.RotationSeries

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ τ : ℝ}

theorem mode_series (hd : Width δ) (m : ℕ) : Nonempty (ModeSeries m δ 30) := by
  let D (j : Fin (halfUp m+1)) := Classical.choice (dual_exists hd j)
  let ell (j : ℕ) := if h : j ≤ halfUp m then (D ⟨j,Nat.lt_succ_of_le h⟩).ell else 0
  let e (j : ℕ) := if h : j ≤ halfUp m then (D ⟨j,Nat.lt_succ_of_le h⟩).e else 0
  refine ⟨⟨ell,?_,?_,e,?_,?_⟩⟩
  · intro j hj
    simp only [ell,dite_eq_left hj]
    exact (D ⟨j,Nat.lt_succ_of_le hj⟩).ell_bound hd
  · intro j hj
    simp only [ell,dite_eq_left hj]
    exact (D ⟨j,Nat.lt_succ_of_le hj⟩).ell_floor hd
  · intro j hj
    simp only [e,dite_eq_left hj]
    exact (D ⟨j,Nat.lt_succ_of_le hj⟩).corrections hd
  · intro j hj u
    simp only [ell,e,dite_eq_left hj]
    exact (D ⟨j,Nat.lt_succ_of_le hj⟩).expansion hd u

theorem pupil_mode_inputs : PupilModeInputs := by
  exact ⟨30,le_rfl,0,fun m _ _ hd => mode_series hd m⟩

theorem rotated_network (hd : Width δ) (m : ℕ) :
    ∃ N : SlitNetwork m δ 90, N.channel = rotatedChannel m δ ∧ N.h = rotatedResponse m δ := by
  obtain ⟨M⟩ := mode_series hd m
  obtain ⟨N,hc,hh,_⟩ := specified_network M hd le_rfl
  rw [show (90:ℝ) = 3*30 by norm_num]
  exact ⟨N,hc,hh⟩

theorem slit_quantum (ht : Tolerance τ) :
    UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧ SpecifiedReceiver τ := by
  exact lu_receiver ht pupil_inputs pupil_mode_inputs

theorem sharp_receiver (ht : Tolerance τ) : SpecifiedReceiver τ := by
  exact (slit_quantum ht).2

theorem sharp_via_camera (ht : Tolerance τ) (D : SharpCameraInputs) :
    SlitCounts τ ∧ SpecifiedReceiver τ := by
  exact slit_counts ht pupil_inputs pupil_mode_inputs D

end Img.Proofs
