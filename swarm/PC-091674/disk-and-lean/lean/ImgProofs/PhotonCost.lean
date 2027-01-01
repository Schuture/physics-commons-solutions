import ImgProofs.OperatorLaw

/-! Photon costs with arbitrary joint outcome spaces on the completed pupil.
No optical hypotheses in this module. -/
noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {m n : ℕ} {δ τ : ℝ} {A : Set Source}

theorem quantum_iff : quantumSuccess A m δ τ n ↔ hilbertSuccess A m δ τ n := by
  constructor
  · rintro ⟨X,_,R,g,hg,h⟩
    obtain ⟨D,he⟩ := measure_estimate R δ hg
    refine ⟨D,fun a ha => ?_⟩
    have hm : Measurable (fun z => sqDist z (slitBeta m a)) := by unfold sqDist; fun_prop
    rw [he,integrable_map_measure hm.aestronglyMeasurable hg.aemeasurable,
      integral_map hg.aemeasurable hm.aestronglyMeasurable]
    exact h a ha
  rintro ⟨D,h⟩
  obtain ⟨R,he⟩ := read_estimate D
  exact ⟨_,_,R,id,measurable_id,fun a ha => by rw [he]; exact h a ha⟩

theorem quantum_count (A : Set Source) (m : ℕ) (δ τ : ℝ) :
    quantumCount A m δ τ = hilbertCount A m δ τ := by
  exact congrArg sInf (Set.ext fun _ => quantum_iff)

theorem quantum_minimum (A : Set Source) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    IsLeast {n | quantumSuccess A m δ τ n} (quantumCount A m δ τ) := by
  rw [quantum_count,show {n | quantumSuccess A m δ τ n} = {n | hilbertSuccess A m δ τ n}
    from Set.ext fun _ => quantum_iff]
  exact hilbert_minimum A hm hd ht

theorem quantum_density (hd : Width δ) (hA : densityClass ⊆ A) (m : ℕ) (τ : ℝ) :
    quantumCount A m δ τ = quantumCount Set.univ m δ τ ∧ classCount A m δ τ = lineCount m δ τ := by
  rw [quantum_count,quantum_count]
  exact hilbert_density hd hA m τ

theorem q_cost_eq (A : Set Source) (τ : ℝ) :
    quantumQ A τ = hilbertQ A τ := by
  funext m δ
  exact congrArg Nat.cast (quantum_count A m δ τ)

theorem slit_explicit (hA : densityClass ⊆ A) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    (qLower δ m < quantumCount A m δ τ ∧ quantumCount A m δ τ ≤ qUpper δ τ m) ∧
    (dLower δ m < classCount A m δ τ ∧ classCount A m δ τ ≤ dUpper δ τ m) := by
  rw [quantum_count]
  exact hilbert_explicit hA hm hd ht

theorem slit_photon_counts (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    UniformOrder (quantumQ A τ) (fun m δ => qRate δ m) ∧
    UniformOrder (classD A τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧ RadiusRange slitRadius := by
  rw [q_cost_eq]
  exact hilbert_sharp hA ht

theorem slit_precision (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    PreciseLog (quantumQ A τ) 1 ∧ PreciseLog (classD A τ) 2 ∧
    PreciseLog (fun m δ => classD A τ m δ / quantumQ A τ m δ) 1 := by
  rw [q_cost_eq]
  exact hilbert_precision hA ht

theorem slit_log (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    LogLaw (quantumQ A τ) 1 ∧ LogLaw (classD A τ) 2 ∧
    LogLaw (fun m δ => classD A τ m δ / quantumQ A τ m δ) 1 := by
  rw [q_cost_eq]
  exact hilbert_log hA ht

theorem slit_inverse (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    HasOrders (quantumQ A τ) ∧ HasOrders (classD A τ) ∧
    InverseLaw (quantumQ A τ) 1 ∧ InverseLaw (classD A τ) 2 ∧
    ExposureRatio (quantumQ A τ) (classD A τ) 2 := by
  rw [q_cost_eq]
  exact hilbert_inverse hA ht

theorem quantum_receiver (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    ∃ K : ℝ, 0 < K ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
      Fintype.card (Port m) = m+1 ∧ BornSingle δ (rotatedChannel m δ) ∧
      (∃ n, succeeds (slitBeta m) (repeated (rotatedChannel m δ)) τ n) ∧
      quantumCount A m δ τ ≤ photons (slitBeta m) (repeated (rotatedChannel m δ)) τ ∧
      (photons (slitBeta m) (repeated (rotatedChannel m δ)) τ:ℝ) ≤ K * quantumQ A τ m δ := by
  simp only [q_cost_eq,quantum_count]
  exact hilbert_receiver hA ht

end Img.Proofs
