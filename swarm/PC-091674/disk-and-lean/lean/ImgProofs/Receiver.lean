import ImgProofs.MixedPorts
import ImgProofs.Sharp

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {Θ : Type} {δ C B V τ : ℝ} {A : Square m}
  {E : Experiment Θ} {Y : E.X → Vec m} {β : Θ → Vec m} {D : Slit m}

/-- The bound before choosing the number of photons, with the actual
inverse and a deterministic single-shot estimator. -/
theorem calibrated_risk (H : Calibrated β E Y δ C B V) (hv : E.Valid)
    (hC : 0 < C) (hd : Width δ) (hB : 0 ≤ B) (hV : 0 ≤ V) :
    ∃ A, inversePair H.net.G A ∧ rowBound A (1/(1-71/100)) ∧
      ∀ a n, 0 < n →
      risk (tensor (E.p a) n) (average (portEstimate δ H.conv H.net A Y) n) (β a) ≤
        (259840*C*B*(δ/m))^2 + (16*V*(64960*C)^2) * qRate δ m / n := by
  obtain ⟨A,ha,hr⟩ := stable_inverse H.net.rows
  have hr' : rowBound A 4 := fun i => (hr i).trans (by norm_num)
  refine ⟨A,ha,hr,?_⟩
  intro a n hn
  rw [bias_variance (hv a) _ _ hn]
  exact add_le_add (port_est_bias H hv hC hd hB ha hr' a)
    (div_le_div_of_nonneg_right (port_est_variance H hv hC hd hV hr' a) (by positivity))

theorem receiver_readout (H : Receiver D δ C) (hm : 0 < m) (hd : Width δ) (hC : 1 ≤ C) :
    Nonempty (Readout D.beta H.fixed ((259840*C*(2*C^4+C))^2 / m)
      ((16*(128*C^6)*(64960*C)^2) * qRate δ m)) := by
  have hC' : 0 < C := by linarith
  have hδ := hd.1
  have hv := receiver_valid H hm
  obtain ⟨K⟩ := receiver_calibrated H hm hd hC
  obtain ⟨A,ha,hr⟩ := stable_inverse K.net.rows
  have hr' : rowBound A 4 := fun i => (hr i).trans (by norm_num)
  refine ⟨⟨_,hv,fixed_access _,_,?_,port_est_variance K hv hC' hd (by positivity) hr'⟩⟩
  intro a
  apply (port_est_bias K hv hC' hd (by positivity) ha hr' a).trans
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  rw [mul_pow, div_eq_mul_one_div _ (m:ℝ)]
  calc
    _ ≤ (259840*C*(2*C^4+C))^2 * (1 / (m:ℝ)) := by
      apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
      rw [← div_eq_mul_one_div, div_pow]
      exact div_le_div₀ (by norm_num) (by nlinarith [hd.2]) (by positivity) (by nlinarith)
    _ = _ := by ring

theorem receiver_counts (H : Receiver D δ C) (P : PurifiedPair D.beta D.joint (C*qScale δ m^2))
    (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hC : 1 ≤ C)
    (hb : (259840*C*(2*C^4+C))^2 / m ≤ τ^2 / 2) :
    (∃ n, succeeds D.beta H.fixed τ n) ∧
    nQ D τ ≤ photons D.beta H.fixed τ ∧
    (photons D.beta H.fixed τ : ℝ) ≤
      ((2*(16*(128*C^6)*(64960*C)^2)/τ^2+1)*(4*C)) * nQ D τ := by
  have hC' : 0 < C := by linarith
  have hq := q_pos hd m
  have ht' := ht.1
  obtain ⟨K⟩ := receiver_readout H hm hd hC
  obtain ⟨n,hn,hn'⟩ := readout_count K ht.1 (by positivity)
    (by unfold qRate; positivity) (q_rate_large hd m) hb
  have hmin : succeeds D.beta H.fixed τ (photons D.beta H.fixed τ) := (minimum ⟨_, hn⟩).1
  have hminQ := success_mono H.available hmin
  have hlow : 1/(4*C) * qRate δ m < nQ D τ :=
    q_necessary P hd ht hC' (minimum ⟨_,hminQ⟩).1
  have hb' : qRate δ m ≤ 4*C*nQ D τ := by
    rw [one_div, inv_mul_eq_div, div_lt_iff₀ (by positivity), mul_comm _ (4*C)] at hlow
    exact hlow.le
  refine ⟨⟨n,hn⟩, photon_le hminQ, (Nat.cast_le.mpr (photon_le hn)).trans (hn'.trans ?_)⟩
  rw [mul_assoc _ (4*C)]
  exact mul_le_mul_of_nonneg_left hb' (by positivity)

theorem fixed_receiver {F : (m : ℕ) → ℝ → Slit m} (ht : Tolerance τ)
    (H : ReceiverHyp F) : ReceiverLaw F τ := by
  obtain ⟨C,hC,n,hn⟩ := H
  have hC' : 0 < C := by linarith
  have ht' := ht.1
  obtain ⟨k,hk⟩ := bias_cutoff ((259840*C*(2*C^4+C))^2) ht'
  refine ⟨C, (2*(16*(128*C^6)*(64960*C)^2)/τ^2+1)*(4*C), hC, by positivity, max n k, ?_⟩
  intro m hm δ hd
  obtain ⟨hmn,hmk⟩ := max_le_iff.mp hm
  obtain ⟨⟨R⟩,⟨P⟩⟩ := hn m hmn δ hd
  exact ⟨R, ports_card _, receiver_counts R P (hk m hmk).1 hd ht hC (hk m hmk).2⟩

end Img.Proofs
