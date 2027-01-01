import ImgProofs.SignalBank
import ImgProofs.ReadObservable
import ImgProofs.DarkFloor

noncomputable section
namespace Img.Proofs
open Real
variable {m n : ℕ} {δ z η C τ : ℝ}

theorem balanced_one (hd : Width δ) (m : ℕ) (z : ℝ) : 1 ≤ balancedScale δ z m := by
  have hl := scale_pos hd.1 (m/2)
  rw [balancedScale,one_le_div (q_pos hd _)]
  exact le_trans (scale_le_one hd.1 (by linarith [hd.2]) _) (le_add_of_nonneg_right (by positivity))

theorem small_balance (hd : Width δ) (h : z ≤ scale δ (m/2)^2) :
    balancedScale δ z m ≤ 2 / qScale δ m := by
  have hl := scale_pos hd.1 (m/2)
  apply div_le_div_of_nonneg_right _ (q_pos hd m).le
  have h' : √z / scale δ (m/2) ≤ 1 :=
    (div_le_one hl).mpr ((Real.sqrt_le_iff).mpr ⟨hl.le,h⟩)
  linarith

theorem balance_round (ok : ℕ → Prop) {T : ℝ} (hT : 1 ≤ T) (hC : 1 ≤ C)
    (ht : Tolerance τ) (he : 0 < η) (he' : η ≤ 1)
    (hu : ∀ n : ℕ, 0 < n → 8*C^2*T^2 ≤ τ^2*(η*n) → ok n) :
    ok (sInf {n | ok n}) ∧ η*(sInf {n | ok n} : ℕ) ≤ noisyUpper C τ*T^2 := by
  have hc : 0 < C := by linarith
  have hp : 0 < T := by linarith
  have ht' := ht.1
  let L := 8*C^2 * T^2 / (τ^2*η)
  have hL : 0 < L := by unfold L; positivity
  have hn : ok ⌈L⌉₊ := by
    apply hu _ (Nat.ceil_pos.mpr hL)
    have h := (div_le_iff₀ (by positivity : 0 < τ^2*η)).mp (Nat.le_ceil L)
    linarith
  refine ⟨Nat.sInf_mem ⟨_,hn⟩,?_⟩
  have hh : (sInf {n | ok n} : ℕ) ≤ (⌈L⌉₊:ℝ) := by
    exact_mod_cast (Nat.sInf_le (s:={n | ok n}) hn)
  apply (mul_le_mul_of_nonneg_left (hh.trans (Nat.ceil_lt_add_one hL.le).le) he.le).trans
  have h1 : η ≤ C^2 * T^2 := he'.trans (one_le_mul_of_one_le_of_one_le (one_le_pow₀ hC)
    (one_le_pow₀ hT))
  rw [mul_add, mul_one, noisyUpper, add_mul]
  refine add_le_add (le_of_eq ?_) h1
  unfold L
  field_simp

theorem dark_balance (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (he : 0 < η) (he' : η ≤ 1) (hb : balanceCost/m ≤ τ^2/2) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ (protocolCount m δ η z τ) ∧
    1/(4*purCost 64)*qRate δ m < η*protocolCount m δ η z τ ∧
    η*protocolCount m δ η z τ ≤ noisyUpper balanceCost τ * balancedScale δ z m ^ 2 := by
  obtain ⟨A⟩ := balanced_bank hm hd hz
  obtain ⟨hs,hu⟩ := balance_round (countSuccess (slitBeta m) (protocolModel δ η z) τ)
    (balanced_one hd m z) (show 1 ≤ balanceCost by norm_num [balanceCost]) ht he he'
    (fun n => dark_observable A hm hz he hb)
  exact ⟨hs,protocol_floor hm hd ht hz hs,hu⟩

theorem dark_small (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (hz : 0 ≤ z) (hl : z ≤ scale δ (m/2)^2)
    (he : 0 < η) (he' : η ≤ 1) (hb : balanceCost/m ≤ τ^2/2) :
    Between (1/(4*purCost 64)) (4*noisyUpper balanceCost τ)
      (η*protocolCount m δ η z τ) (qRate δ m) := by
  obtain ⟨_,h1,h2⟩ := dark_balance hm hd ht hz he he' hb
  have hc : 0 ≤ noisyUpper balanceCost τ := by unfold noisyUpper; positivity
  exact ⟨h1.le,h2.trans ((mul_le_mul_of_nonneg_left (pow_le_pow_left₀
    (zero_le_one.trans (balanced_one hd _ _)) (small_balance hd hl) 2) hc).trans_eq
      (by unfold qRate; ring))⟩

end Img.Proofs
