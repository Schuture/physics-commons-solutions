import ImgProofs.FullLower

noncomputable section
namespace Img.Proofs
open Real
variable {τ : ℝ} {A : Set Source}

/-- General measurable final estimates. Both the original density class and
the larger class of all probability measures satisfy the inclusion. -/
theorem full_sharp (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    UniformOrder (fullQ A τ) (fun m δ => qRate δ m) ∧
    UniformOrder (classD A τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧ RadiusRange slitRadius := by
  obtain ⟨⟨⟨_,Q,_,hQ,k,hk⟩,⟨_,D,_,hD,l,hl⟩,hr⟩,_⟩ := sharp ht
  have hp := pur_cost_pos (by norm_num : (0:ℝ) < 64)
  refine ⟨?_,?_,hr⟩
  · refine ⟨1/(4*purCost 64),Q,by positivity,hQ,max k 1,?_⟩
    intro m hm δ hd
    obtain ⟨hm',hm⟩ := max_le_iff.mp hm
    exact ⟨(full_lower hA hm hd ht).le,(Nat.cast_le.mpr (full_le_joint A hm hd ht)).trans
      (hk m hm' δ hd).2⟩
  obtain ⟨C,hC,j,hj⟩ := sharp_camera_inputs
  obtain ⟨N,hN⟩ := exists_nat_gt (sectionThreshold C ^ 2)
  have hc : 0 < C := by linarith
  have h₁ : 0 < log 2 := log_pos (by norm_num)
  refine ⟨log 2 / chiFactor C,D,by unfold chiFactor; positivity,hD,
    max (max l j) (max 1 N),?_⟩
  intro m hm δ hd
  obtain ⟨h,h'⟩ := max_le_iff.mp hm
  obtain ⟨hl',hj'⟩ := max_le_iff.mp h
  obtain ⟨hm',hn⟩ := max_le_iff.mp h'
  obtain ⟨⟨S⟩,_⟩ := hj m hj' δ hd
  exact ⟨(class_lower hA hm' hd ht S hc
    (le_sqrt_of_sq_le (hN.le.trans (Nat.cast_le.mpr hn)))).le,
    (Nat.cast_le.mpr (class_le_line A hm' hd ht)).trans (hl m hl' δ hd).2⟩

theorem full_receiver (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    ∃ K : ℝ, 0 < K ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
      Fintype.card (Port m) = m+1 ∧ BornSingle δ (rotatedChannel m δ) ∧
      (∃ n, succeeds (slitBeta m) (repeated (rotatedChannel m δ)) τ n) ∧
      fullCount A m δ τ ≤ photons (slitBeta m) (repeated (rotatedChannel m δ)) τ ∧
      (photons (slitBeta m) (repeated (rotatedChannel m δ)) τ:ℝ) ≤ K * fullQ A τ m δ := by
  obtain ⟨K,hK,l,hl⟩ := mode_budget ht pupil_mode_inputs
  have hf := pur_cost_pos (by norm_num : (0:ℝ) < 64)
  refine ⟨K*(4*purCost 64),by positivity,max 1 l,?_⟩
  intro m hm δ hd
  obtain ⟨hm₁,hm₂⟩ := max_le_iff.mp hm
  obtain ⟨ha,hb,hs,hn,hu⟩ := hl m hm₂ δ hd
  refine ⟨ha,hb,hs,(full_le_joint A hm₁ hd ht).trans hn,hu.trans ?_⟩
  have hq := (full_lower hA hm₁ hd ht).le
  rw [one_div,inv_mul_eq_div,div_le_iff₀ (by positivity),mul_comm _ (4*purCost 64)] at hq
  rw [mul_assoc]
  exact mul_le_mul_of_nonneg_left hq hK.le

theorem full_precision (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    PreciseLog (fullQ A τ) 1 ∧ PreciseLog (classD A τ) 2 ∧ PreciseLog (classRatio A τ) 1 := by
  obtain ⟨hq,hd,hr⟩ := full_sharp hA ht
  have h₁ := precise_transfer hq quantum_precision
  have h₂ := precise_transfer hd (camera_precision hr)
  exact ⟨h₁,h₂,ratio_precision h₁ h₂⟩

theorem full_log (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    LogLaw (fullQ A τ) 1 ∧ LogLaw (classD A τ) 2 ∧ LogLaw (classRatio A τ) 1 := by
  obtain ⟨hq,hd,hr⟩ := full_precision hA ht
  exact ⟨precise_limit le_rfl hq,precise_limit (by norm_num) hd,precise_limit le_rfl hr⟩

theorem full_inverse (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    HasOrders (fullQ A τ) ∧ HasOrders (classD A τ) ∧
    InverseLaw (fullQ A τ) 1 ∧ InverseLaw (classD A τ) 2 ∧
    ExposureRatio (fullQ A τ) (classD A τ) 2 := by
  obtain ⟨hq,hd,_⟩ := full_precision hA ht
  exact ⟨has_orders le_rfl (by norm_num) hq,has_orders (by norm_num) le_rfl hd,
    inverse_law le_rfl (by norm_num) hq,inverse_law (by norm_num) le_rfl hd,exposure_ratio hq hd⟩

end Img.Proofs
