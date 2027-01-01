import ImgProofs.OperatorReceiver

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {δ τ : ℝ} {m : ℕ}

theorem operator_ports (hm : 0 < m) (hd : Width δ) :
    Fintype.card (Port m) = m+1 ∧
      ∃ (_ : MeasurableSpace (Port m)) (_ : MeasurableSingletonClass (Port m))
        (R : OperatorMeasurement 1 (Port m)), ∀ a x,
          (observation R δ a).real {x} = (rotatedChannel m δ).p a x := by
  obtain ⟨N,hN,_⟩ := rotated_network hd m
  have hb := network_born hm N
  rw [hN] at hb
  let hM : MeasurableSpace (rotatedChannel m δ).X := ⊤
  let hS : MeasurableSingletonClass (rotatedChannel m δ).X := ⟨fun _ => trivial⟩
  obtain ⟨R,hR⟩ := operator_single hd hb
  exact ⟨ports_card m,hM,hS,R,hR⟩

theorem main_slit (ht : Tolerance τ) :
    UniformOrder (quantumQ Set.univ τ) (fun m δ => qRate δ m) ∧
    UniformOrder (slitD τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧
    RadiusRange slitRadius ∧ LogLaw (quantumQ Set.univ τ) 1 ∧ LogLaw (slitD τ) 2 ∧
    LogLaw (fun m δ => slitD τ m δ / quantumQ Set.univ τ m δ) 1 ∧
    ExposureRatio (quantumQ Set.univ τ) (slitD τ) 2 := by
  obtain ⟨hq,hd,hr⟩ := slit_photon_counts (Set.subset_univ _) ht
  have he : classD Set.univ τ = slitD τ := by
    funext m r
    exact congrArg Nat.cast (congrArg sInf (Set.ext fun _ => camera_density (Set.subset_univ _)))
  obtain ⟨ha,hb,hc⟩ := slit_log (Set.subset_univ _) ht
  have hi := (slit_inverse (Set.subset_univ _) ht).2.2.2.2
  rw [← he]
  exact ⟨hq,hd,hr,ha,hb,hc,hi⟩

end Img.Proofs
