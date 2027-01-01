import ImgDefs.PhysicalCost
import ImgProofs.SectionSum
import ImgProofs.CameraScore
import ImgProofs.Sharp

noncomputable section
namespace Img.Proofs
open Real
variable {m n : ℕ} {δ C τ : ℝ}

theorem dual_factor_pos (hC : 0 < C) : 0 < dualFactor C := by unfold dualFactor; positivity

theorem section_rate (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C) :
    0 < dRate δ (slitRadius m δ) m ∧ 1 ≤ C^2 * dRate δ (slitRadius m δ) m := by
  rw [← section_radius S hC]
  exact ⟨dRate_pos _ hd hC,d_rate_large _ hd hC⟩

theorem section_dual (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C) :
    ∃ A : Square m, (∀ j, act (wGram m δ) (A j) = thetaC m j) ∧
      (∑ j, wEnergy δ (synthesis δ (A j))) ≤ dualFactor C * dRate δ (slitRadius m δ) m := by
  have hp := (section_rate S hd hC).1
  have hh := wGram_duals hd (by positivity) (section_nondegenerate S hC) (section_row S hd hC)
  simpa only [dualFactor,mul_assoc] using hh

theorem section_sufficient (S : CameraSection m δ C) (hd : Width δ) (hC : 1 ≤ C)
    (ht : CameraRemainder m δ C) (hn : 0 < n)
    (h : 8*dualFactor C*dRate δ (slitRadius m δ) m ≤ (τ^2 - sectionBias C/m)*n) :
    densitySuccess (slitBeta m) (lineImage δ) τ n := by
  have hc : 0 < C := by linarith
  have hδ := hd.1
  have hp := (section_rate S hd hc).1
  have hD := dual_factor_pos hc
  obtain ⟨A,ha,hs⟩ := section_dual S hd hc
  have hu (a) : ∃ v : Vec m, lenSq (act (thetaC m) v) ≤ 128*C^2/m ∧
      wEnergy δ (remainder δ a v) ≤ C*m^2*bigS δ (m+1)^2/δ := by
    obtain ⟨v,hv,hr⟩ := ht a
    exact ⟨v,theta_tail hd hc hv,hr⟩
  apply weighted_readout hd ha hs hu hn
  rw [← mul_assoc]
  apply h.trans
  apply mul_le_mul_of_nonneg_right _ (Nat.cast_nonneg _)
  apply sub_le_sub_left
  have h1 := projected_tail (section_gram S hc) hd hc
  rw [section_radius S hc] at h1
  have h2 := (mul_le_mul_of_nonneg_right (le_mul_of_one_le_left hp.le hC)
    (by positivity : 0 ≤ C*m^2*bigS δ (m+1)^2/δ)).trans h1
  rw [sectionBias,mul_assoc (dualFactor C)]
  linarith only [mul_le_mul_of_nonneg_left h2 hD.le,
    show 2*(128*C^2+dualFactor C*C^4)/m =
      2*(128*C^2/m+dualFactor C*(C^4/m)) by ring]

theorem section_budget (S : CameraSection m δ C) (hd : Width δ) (hC : 1 ≤ C)
    (H : CameraRemainder m δ C) (ht : 0 < τ) (hb : sectionBias C / m ≤ τ^2/2) :
    ∃ n, densitySuccess (slitBeta m) (lineImage δ) τ n ∧
      (n:ℝ) ≤ (16*dualFactor C/τ^2 + C^2)*dRate δ (slitRadius m δ) m := by
  have hc : 0 < C := by linarith
  have hD := dual_factor_pos hc
  obtain ⟨hp,hs⟩ := section_rate S hd hc
  let y := 16*dualFactor C/τ^2 * dRate δ (slitRadius m δ) m
  have hy : 0 < y := by unfold y; positivity
  have hn : 0 < ⌈y⌉₊ := Nat.ceil_pos.mpr hy
  refine ⟨⌈y⌉₊,section_sufficient S hd hC H hn ?_,?_⟩
  · apply le_trans _ (mul_le_mul (show τ^2/2 ≤ τ^2-sectionBias C/m by linarith)
      (Nat.le_ceil y) hy.le (by nlinarith))
    unfold y
    exact le_of_eq (by field_simp; ring)
  · rw [add_mul]
    exact (Nat.ceil_lt_add_one hy.le).le.trans (add_le_add le_rfl hs)

end Img.Proofs
