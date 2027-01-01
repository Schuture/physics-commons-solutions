import ImgProofs.ScheduleTest
import ImgProofs.RoutePOVM

noncomputable section
namespace Img.Proofs
variable {m n : ℕ} {δ τ η z T C : ℝ} {P : Program}

theorem protocol_lower (H : DarkOptics m δ C T z) (hz : 0 ≤ z) (ht : Tolerance τ)
    (hC : 1 ≤ C) (he : 0 < η) (hT : 0 < T)
    (h : countSuccess (slitBeta m) (protocolModel δ η z) τ n) :
    noisyLower C * T^2 ≤ η*n := by
  have hc : 0 < C := by linarith
  have hg : 8*τ^2 < sqDist (slitBeta m H.plus) (slitBeta m H.minus) :=
    lt_of_le_of_lt (by nlinarith) (target_separated ht H.gap)
  have hl := schedule_necessary hz (by positivity) H.leak hg h
  rw [show 40*(C/(40*T^2))*(η*n)=C*η*n/T^2 by ring,lt_div_iff₀ (by positivity)] at hl
  rw [noisyLower,div_mul_eq_mul_div,div_le_iff₀ (by positivity)]
  nlinarith only [hl,mul_le_mul_of_nonneg_right hC
    (show 0 ≤ C*η*n by positivity),show 0 ≤ C*η*n by positivity]

theorem protocol_noise (H : DarkOptics m δ C (optimum P z) z) (h : ProgramBounds P m δ z C)
    (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (ht : Tolerance τ)
    (hC : 1 ≤ C) (he : 0 < η) (he' : η ≤ 1) (hb : C/m ≤ τ^2/2) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ (protocolCount m δ η z τ) ∧
    NoisyLaw (protocolCount m δ η z τ) P m δ z η C τ := by
  have hc : 0 < C := by linarith
  have hp := (program_bounds h hd hc).1
  have hT : 0 < optimum P z := pos_of_mul_pos_right (by linarith : 0 < C*optimum P z) hc.le
  apply noisy_counts (countSuccess (slitBeta m) (protocolModel δ η z) τ) h hm hd hz ht hC he he'
  · exact fun _ => protocol_lower H hz ht hC he hT
  exact fun n => dark_from_bank H.bank H.bound H.pos H.peak H.moment (optics_access H hm he n)
    hm hz he hb

end Img.Proofs
