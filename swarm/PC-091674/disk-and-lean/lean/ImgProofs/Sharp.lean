import ImgProofs.Camera
import ImgProofs.Quantum

noncomputable section
namespace Img.Proofs
variable {m n : ℕ} {δ C r τ : ℝ} {D : Slit m}

/-- Rounding costs at most L times the rate. -/
theorem readout_count {Θ : Type} {β : Θ → Vec m} {M : Model Θ} {B V L T : ℝ}
    (H : Readout β M B (V*T)) (ht : 0 < τ) (hv : 0 < V) (hT : 0 < T)
    (hL : 1 ≤ L*T) (hb : B ≤ τ^2/2) :
    ∃ n, succeeds β M τ n ∧ (n:ℝ) ≤ (2*V/τ^2 + L)*T := by
  have hs : 0 < τ^2 - B := by nlinarith
  have hw := ceiling_sufficient (τ := τ) H.valid H.access H.f H.bias H.noise
    (mul_pos hv hT) (sub_pos.mp hs)
  refine ⟨_, hw, ?_⟩
  have hy : V*T / (τ^2-B) ≤ 2*V/τ^2 * T := by
    rw [div_mul_eq_mul_div, div_le_div_iff₀ hs (by positivity)]
    nlinarith only [mul_le_mul_of_nonneg_left hb (mul_pos hv hT).le]
  apply (Nat.ceil_lt_add_one (div_pos (mul_pos hv hT) hs).le).le.trans
  rw [add_mul]
  exact add_le_add hy hL

theorem q_rate_large (hd : Width δ) (m : ℕ) : 1 ≤ 1 * qRate δ m := by
  rw [one_mul, qRate, one_le_div (by have := q_pos hd m; positivity)]
  exact pow_le_one₀ (q_pos hd _).le (scale_le_one hd.1 (by linarith [hd.2]) _)

theorem d_rate_large (g : GramData m δ C) (hd : Width δ) (hC : 0 < C) :
    1 ≤ C^2 * dRate δ g.r m := by
  have hh := mul_pos (gram_pos g hC hd) (S_pos hd m)
  rw [dRate, ← mul_div_assoc, mul_one, one_le_div (by positivity)]
  exact pow_le_pow_left₀ hh.le (rS_le g hC hd) _

theorem q_necessary (P : PurifiedPair D.beta D.joint (C*qScale δ m^2))
    (hd : Width δ) (ht : Tolerance τ) (hC : 0 < C) (hs : succeeds D.beta D.joint τ n) :
    1/(4*C) * qRate δ m < n := by
  have hq := q_pos hd m
  rw [qRate, div_mul_div_comm, div_lt_iff₀ (by positivity)]
  linarith [purified_necessary P ht hs]

theorem d_necessary {g : GramData m δ C} (P : CameraPair D g) (hv : D.camera.Valid)
    (hd : Width δ) (ht : Tolerance τ) (hC : 0 < C)
    (hs : succeeds D.beta (repeated D.camera) τ n) :
    Real.log 2 / C^4 * dRate δ g.r m < n := by
  have h := camera_necessary (target_separated ht (by linarith [P.separation] :
    (7/10:ℝ)^2 ≤ sqDist (D.beta P.plus) (D.beta P.minus))) hv P.ac hs
  have hr := gram_pos g hC hd
  have hS := S_pos hd m
  rw [dRate, div_mul_div_comm, mul_one, div_lt_iff₀ (by positivity)]
  exact h.trans_le (mul_le_mul_of_nonneg_left (camera_chi P hv hC) (Nat.cast_nonneg _))

theorem sharp_counts (H : SharpInputs D δ r C) (hm : 0 < m) (hd : Width δ)
    (ht : Tolerance τ) (hC : 0 < C)
    (hbq : (64960*C^2)^2 / m ≤ τ^2/2) (hbd : (2*C + 2*C^4) / m ≤ τ^2/2) :
    Between (1/(4*C)) (2*(C*(32480*C)^2)/τ^2 + 1) (nQ D τ) (qRate δ m) ∧
    Between (Real.log 2/C^4) (2*C^2/τ^2 + C^2) (nD D τ) (dRate δ r m) ∧
    (m:ℝ)/C ≤ r ∧ r ≤ C*m/Real.sqrt δ := by
  rw [← H.radius_eq]
  obtain ⟨Q⟩ := quantum_readout H.bank hm hd hC
  obtain ⟨A⟩ := camera_readout H.fit hd hC
  have hq := q_pos hd m
  obtain ⟨n,hn,hn'⟩ := readout_count Q ht.1 (by positivity)
    (by unfold qRate; positivity) (q_rate_large hd m) hbq
  obtain ⟨k,hk,hk'⟩ := readout_count A ht.1 (by positivity)
    (dRate_pos H.gram hd hC) (d_rate_large H.gram hd hC) hbd
  have hq' := q_necessary H.purif hd ht hC (minimum ⟨n,hn⟩).1
  have hd' := d_necessary H.cameraPair H.fit.valid hd ht hC (minimum ⟨k,hk⟩).1
  exact ⟨⟨hq'.le, (Nat.cast_le.mpr (photon_le hn)).trans hn'⟩,
    ⟨hd'.le, (Nat.cast_le.mpr (photon_le hk)).trans hk'⟩, radius_bounds H.gram hC hd⟩

theorem bias_cutoff (B : ℝ) (ht : 0 < τ) :
    ∃ N : ℕ, ∀ m ≥ N, 0 < m ∧ B / (m:ℝ) ≤ τ^2 / 2 := by
  obtain ⟨n, hn⟩ := exists_nat_gt (B / (τ^2/2))
  refine ⟨n+1, fun m hm => ?_⟩
  have hmp : 0 < m := by omega
  have hl : (n:ℝ) ≤ m := by exact_mod_cast (show n ≤ m by omega)
  refine ⟨hmp, (div_le_iff₀ (by positivity)).mpr ?_⟩
  rw [mul_comm]
  exact (div_le_iff₀ (by positivity)).mp (hn.le.trans hl)

theorem photon_counts {F : (m : ℕ) → ℝ → Slit m} {R : ℕ → ℝ → ℝ}
    (ht : Tolerance τ) (H : SlitHyp F R) : SharpLaw F R τ := by
  obtain ⟨C,hC,m₀,h⟩ := H
  have hC' : 0 < C := by linarith
  have ht' := ht.1
  obtain ⟨n,hn⟩ := bias_cutoff ((64960*C^2)^2) ht'
  obtain ⟨k,hk⟩ := bias_cutoff (2*C+2*C^4) ht'
  let N := max m₀ (max n k)
  have hs (m : ℕ) (hm : N ≤ m) (δ : ℝ) (hd : Width δ) := by
    obtain ⟨hm₀, hm₁⟩ := max_le_iff.mp hm
    obtain ⟨hmn, hmk⟩ := max_le_iff.mp hm₁
    exact sharp_counts (h m hm₀ δ hd).some (hn m hmn).1 hd ht hC'
      (hn m hmn).2 (hk m hmk).2
  have hlog : 0 < Real.log 2 := Real.log_pos (by norm_num)
  exact ⟨⟨1/(4*C), 2*(C*(32480*C)^2)/τ^2 + 1, by positivity, by positivity, N,
      fun m hm δ hd => (hs m hm δ hd).1⟩,
    ⟨Real.log 2/C^4, 2*C^2/τ^2 + C^2, by positivity, by positivity, N,
      fun m hm δ hd => (hs m hm δ hd).2.1⟩,
    ⟨C,hC,N,fun m hm δ hd => (hs m hm δ hd).2.2⟩⟩

end Img.Proofs
