import ImgProofs.L2Restrict
import ImgProofs.FullCounts

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ τ : ℝ} {A : Set Source}

theorem hilbert_density (hd : Width δ) (hA : densityClass ⊆ A) (m : ℕ) (τ : ℝ) :
    hilbertCount A m δ τ = hilbertCount Set.univ m δ τ ∧
      classCount A m δ τ = lineCount m δ τ := by
  rw [hilbert_count_eq _ _ _ hd,hilbert_count_eq _ _ _ hd]
  exact class_counts_equal hd hA m τ

theorem hilbert_explicit (hA : densityClass ⊆ A) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    (qLower δ m < hilbertCount A m δ τ ∧ hilbertCount A m δ τ ≤ qUpper δ τ m) ∧
    (dLower δ m < classCount A m δ τ ∧ classCount A m δ τ ≤ dUpper δ τ m) := by
  rw [hilbert_count_eq _ _ _ hd]
  exact ⟨full_explicit hA hm hd ht,class_explicit hA hm hd ht⟩

theorem hilbert_sharp (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    UniformOrder (hilbertQ A τ) (fun m δ => qRate δ m) ∧
    UniformOrder (classD A τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧ RadiusRange slitRadius := by
  obtain ⟨⟨c,C,hc,hC,M,hM⟩,hl⟩ := full_sharp hA ht
  refine ⟨⟨c,C,hc,hC,M,fun m hm r hr => ?_⟩,hl⟩
  unfold hilbertQ
  rw [hilbert_count_eq _ _ _ hr]
  exact hM m hm r hr

theorem hilbert_precision (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    PreciseLog (hilbertQ A τ) 1 ∧ PreciseLog (classD A τ) 2 ∧
    PreciseLog (fun m δ => classD A τ m δ / hilbertQ A τ m δ) 1 := by
  obtain ⟨hq,hd,hr⟩ := hilbert_sharp hA ht
  have h₁ := precise_transfer hq quantum_precision
  have h₂ := precise_transfer hd (camera_precision hr)
  exact ⟨h₁,h₂,ratio_precision h₁ h₂⟩

theorem hilbert_log (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    LogLaw (hilbertQ A τ) 1 ∧ LogLaw (classD A τ) 2 ∧
    LogLaw (fun m δ => classD A τ m δ / hilbertQ A τ m δ) 1 := by
  obtain ⟨hq,hd,hr⟩ := hilbert_precision hA ht
  exact ⟨precise_limit le_rfl hq,precise_limit (by norm_num) hd,precise_limit le_rfl hr⟩

theorem hilbert_inverse (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    HasOrders (hilbertQ A τ) ∧ HasOrders (classD A τ) ∧
    InverseLaw (hilbertQ A τ) 1 ∧ InverseLaw (classD A τ) 2 ∧
    ExposureRatio (hilbertQ A τ) (classD A τ) 2 := by
  obtain ⟨hq,hd,_⟩ := hilbert_precision hA ht
  exact ⟨has_orders le_rfl (by norm_num) hq,has_orders (by norm_num) le_rfl hd,
    inverse_law le_rfl (by norm_num) hq,inverse_law (by norm_num) le_rfl hd,exposure_ratio hq hd⟩

theorem hilbert_receiver (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    ∃ K : ℝ, 0 < K ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
      Fintype.card (Port m) = m+1 ∧ BornSingle δ (rotatedChannel m δ) ∧
      (∃ n, succeeds (slitBeta m) (repeated (rotatedChannel m δ)) τ n) ∧
      hilbertCount A m δ τ ≤ photons (slitBeta m) (repeated (rotatedChannel m δ)) τ ∧
      (photons (slitBeta m) (repeated (rotatedChannel m δ)) τ:ℝ) ≤ K * hilbertQ A τ m δ := by
  obtain ⟨K,hK,M,hM⟩ := full_receiver hA ht
  refine ⟨K,hK,M,fun m hm r hr => ?_⟩
  unfold hilbertQ
  rw [hilbert_count_eq _ _ _ hr]
  exact hM m hm r hr

end Img.Proofs
