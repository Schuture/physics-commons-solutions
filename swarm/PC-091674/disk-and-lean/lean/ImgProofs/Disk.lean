import ImgProofs.DiskLower
import ImgProofs.PointScore
import ImgProofs.Labels
import ImgProofs.Sharp

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {U X : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
  {m n : ℕ} {δ C B τ : ℝ} {D : Disk μ m}

theorem disk_Q_large (hm : 0 < m) (hd : Width δ) : 1 ≤ diskQRate δ m := by
  have h : 1 ≤ qRate δ m := by simpa only [one_mul] using q_rate_large hd m
  exact one_le_mul_of_one_le_of_one_le (by exact_mod_cast hm) h

omit [IsProbabilityMeasure μ] in
theorem disk_D_large (H : DiskInputs D δ C B) (hm : 0 < m) (hd : Width δ) :
    1 ≤ 6400*C^2 * diskTotal δ H.r := by
  have hp : (0:ℝ) < H.p := by exact_mod_cast (band_size hm H.width).1
  have ht := hd.1
  have hS := S_pos hd m
  have h₀ : (H.p:ℝ) * Real.sqrt m ≤ m := by
    have h1 : (H.p:ℝ) ≤ Real.sqrt m := by linarith [H.width.1]
    exact (mul_le_mul_of_nonneg_right h1 (Real.sqrt_nonneg _)).trans_eq
      (Real.mul_self_sqrt (by positivity))
  have h₁ : (H.p:ℝ) ≤ δ*diskDRate δ m := by
    rw [diskDRate,← mul_div_assoc,mul_one,le_div_iff₀ (by positivity)]
    have h2 := pow_le_pow_left₀ (by positivity) (mS_le hd m) 2
    nlinarith only [h2,mul_le_mul_of_nonneg_right h₀
      (show 0 ≤ m*bigS δ m^2 by positivity),show δ^2 ≤ δ by nlinarith [hd.2]]
  have h₂ := h₁.trans (band_E_lower hm hd H.radii H.width H.edge H.central)
  have h₃ : diskE δ H.r H.edge ≤ diskTotal δ H.r :=
    Finset.single_le_sum (f := diskE δ H.r) (fun i _ => (disk_E_pos hd H.radii i).le)
      (Finset.mem_univ _)
  apply le_of_mul_le_mul_left _ hp
  nlinarith only [h₂, mul_le_mul_of_nonneg_left h₃ (show 0 ≤ 6400*C^2*H.p by positivity)]

theorem disk_counts (H : DiskInputs D δ C B) (hm : 0 < m) (hd : Width δ)
    (ht : Tolerance τ) (hC : 1 ≤ C) (hb : B ≤ τ^2/2) :
    DiskCounts D δ C τ H.r H.ports := by
  have hc : 0 < C := by linarith
  have hq := disk_Q_large hm hd
  have hq' : 0 < diskQRate δ m := by linarith
  have hD := disk_D_large H hm hd
  have hD' : 0 < diskTotal δ H.r :=
    pos_of_mul_pos_right ((by norm_num : (0:ℝ) < 1).trans_le hD) (by positivity)
  obtain ⟨R⟩ := point_score_readout H.fixed
  obtain ⟨S⟩ := point_score_readout H.estimator
  obtain ⟨n,hn,hn'⟩ := readout_count R ht.1 hc hq'
    (by simpa only [one_mul] using hq : 1 ≤ 1 * diskQRate δ m) hb
  obtain ⟨k,hk,hk'⟩ := readout_count S ht.1 hc hD' hD hb
  have hlo := disk_Q_lower H hm hd ht hC (minimum ⟨n,success_mono H.accessible hn⟩).1
  have has := (minimum ⟨n,hn⟩).1
  refine ⟨⟨n,hn⟩,hlo,photon_le (success_mono H.accessible has),?_,?_,?_,disk_total_upper hm hd H.radii⟩
  · exact (Nat.cast_le.mpr (photon_le hn)).trans hn'
  · exact fun i => disk_D_lower H hm hd ht hC (minimum ⟨k,hk⟩).1 i
  · exact (Nat.cast_le.mpr (photon_le hk)).trans hk'

theorem disk_labels [Fintype X] (L : Labels U X) (A : Frame μ (diskDim m))
    (h : Fintype.card X < (m+2).choose 2) (n : ℕ)
    (g : (Fin n → X) → Vec (diskDim m)) :
    1 ≤ worst A.target (repeatExp (L.channel μ) n) g := by
  rw [← (disk_dimension m).1] at h
  exact minimum_labels L A (by omega) n g

theorem disk_law {F : DiskFamily μ} (ht : Tolerance τ) (h : DiskHyp F) : DiskLaw F τ := by
  obtain ⟨C,hC,h⟩ := h
  have hτ := ht.1
  have hc : 0 < C := by linarith
  have hlog : 0 < Real.log 2 := Real.log_pos (by norm_num)
  obtain ⟨M,hM⟩ := h (τ^2/2) (by positivity)
  refine ⟨⟨diskQLower C,diskUpper C τ,by unfold diskQLower; positivity,
    by unfold diskUpper; positivity,M+1,?_⟩,
    ⟨diskDLower C,(2*C/τ^2 + 6400*C^2)*(48*C^2),by unfold diskDLower; positivity,
      by positivity,M+1,?_⟩⟩
  · intro m hm δ hd
    obtain ⟨H⟩ := hM m (by omega) δ hd
    obtain ⟨_,h1,h2,h3,_⟩ := disk_counts H (by omega) hd ht hC le_rfl
    exact ⟨h1,(Nat.cast_le.mpr h2).trans h3⟩
  · intro m hm δ hd
    obtain ⟨H⟩ := hM m (by omega) δ hd
    obtain ⟨_,_,_,_,h1,h2,h3⟩ := disk_counts H (by omega) hd ht hC le_rfl
    constructor
    · rw [mul_assoc]
      exact (mul_le_mul_of_nonneg_left (le_max_right _ _)
        (by unfold diskDLower; positivity)).trans (h1 H.edge)
    · rw [mul_assoc]
      exact h2.trans (mul_le_mul_of_nonneg_left h3 (by positivity))

end Img.Proofs
