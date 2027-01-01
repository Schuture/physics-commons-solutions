import ImgProofs.Allocation
import ImgProofs.Scales
import ImgProofs.Testing

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ C : ℝ} {D : Slit m}

theorem ratio_pos (hd : Width δ) (i : Fin m) : 0 < scaleRatio δ i :=
  Real.sqrt_pos.mpr (div_pos (q_pos hd m) (scale_pos hd.1 _))

theorem ratio_tail (hd : Width δ) (i : Fin m) : scaleRatio δ i ≤ 2 * (3/4:ℝ)^gap i := by
  unfold scaleRatio
  apply Real.sqrt_le_iff.mpr
  refine ⟨by positivity, (div_le_iff₀ (scale_pos hd.1 _)).mpr ?_⟩
  apply (tail_scale hd i).trans
  rw [mul_comm _ (scale δ _), mul_pow, ← pow_mul, Nat.mul_comm (gap i), pow_mul]
  apply mul_le_mul_of_nonneg_left _ (scale_pos hd.1 _).le
  exact mul_le_mul (by norm_num) (pow_le_pow_left₀ (by norm_num) (by norm_num) _) (by positivity) (by positivity)

theorem half_decay (i : Fin m) : (1/2:ℝ)^(halfUp m - mode i) ≤ 2 * (3/4:ℝ)^gap i := by
  have h := pow_le_pow_of_le_one (by norm_num : (0:ℝ) ≤ 3/4) (by norm_num) (gap_mode i)
  rw [pow_succ, pow_mul] at h
  have hb := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1/2)
    (by norm_num : (1/2:ℝ) ≤ (3/4)^2) (halfUp m - mode i)
  linarith [show 0 ≤ (1/2:ℝ)^(halfUp m - mode i) by positivity]

theorem weighted_tail (H : QuantumBank D δ C) (hC : 0 < C) {d : Vec m}
    (hd : ∀ i, d i ≤ 2 * (3/4:ℝ)^gap i) :
    (∑ i, len (H.w i) * d i) ≤ 32480 * C := by
  calc
    _ ≤ ∑ i : Fin m, (2*C) * (((gap i:ℝ)+1)^4 * (3/4:ℝ)^gap i) := by
      refine Finset.sum_le_sum fun i _ => ?_
      apply (mul_le_mul_of_nonneg_left (hd i) (len_nn _)).trans
      have hi : ((gap i:ℝ)+1)^2 ≤ ((gap i:ℝ)+1)^4 :=
        pow_le_pow_right₀ (by simp) (by decide)
      exact (mul_le_mul_of_nonneg_right ((H.column i).trans
        (mul_le_mul_of_nonneg_left hi hC.le)) (by positivity)).trans_eq (by ring)
    _ ≤ _ := by
      rw [← Finset.mul_sum]
      nlinarith [tail_sum m]

theorem quantum_variance (H : QuantumBank D δ C) (hm : 0 < m) (hd : Width δ) (hC : 0 < C)
    (a : D.Obj) :
    variance ((mixture H.p (allocation H.w (scaleRatio δ))).p a)
      (allocated H.w H.offset (allocation H.w (scaleRatio δ)) H.Y) ≤
      (C * (32480*C)^2) * qRate δ m := by
  have hq := q_pos hd m
  have hY (i : Fin m) : ev (H.p a i) (fun x => H.Y i x ^ 2) ≤
      (C * qRate δ m) * scaleRatio δ i ^ 2 := by
    have hs := scale_pos hd.1 (mode i)
    apply (H.moment a i).trans_eq
    rw [scaleRatio, Real.sq_sqrt (by positivity), qRate]
    field_simp
  apply (allocated_variance hm H.leading (ratio_pos hd) H.valid a H.offset H.Y hY).trans
  have hs := weighted_tail H hC (ratio_tail hd)
  have hr : 0 < qRate δ m := by unfold qRate; positivity
  exact (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (alloc_den_pos hm H.leading (ratio_pos hd)).le hs 2)
    (mul_pos hC hr).le).trans_eq (by ring)

theorem quantum_bias (H : QuantumBank D δ C) (hm : 0 < m) (hd : Width δ) (hC : 0 < C)
    (a : D.Obj) :
    sqDist (mean ((mixture H.p (allocation H.w (scaleRatio δ))).p a)
      (allocated H.w H.offset (allocation H.w (scaleRatio δ)) H.Y)) (D.beta a) ≤
      (64960*C^2)^2 / m := by
  have hπ := alloc_law hm H.leading (ratio_pos hd)
  apply (allocated_bias H.valid hπ (alloc_pos hm H.leading (ratio_pos hd))
    a H.w H.offset H.Y (H.z a) _ (H.identity a)).trans
  have hd' := hd.1
  have hk : 0 < halfUp m := by unfold halfUp; omega
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hl : (m:ℝ) ≤ 2 * halfUp m := by exact_mod_cast show m ≤ 2 * halfUp m by unfold halfUp; omega
  have he : δ / halfUp m ≤ 2 / (m:ℝ) := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [hd.2]
  have hem : (∑ i, len (H.w i) * |ev (H.p a i) (H.Y i) - H.z a i|) ≤ 64960*C^2 / m := by
    calc
      _ ≤ ∑ i, (C * (δ / halfUp m)) * (len (H.w i) * (1/2:ℝ)^(halfUp m - mode i)) := by
        exact Finset.sum_le_sum fun i _ =>
          (mul_le_mul_of_nonneg_left (H.response a i) (len_nn _)).trans_eq (by ring)
      _ ≤ (C * (2/m)) * (32480*C) := by
        rw [← Finset.mul_sum]
        exact mul_le_mul (mul_le_mul_of_nonneg_left he hC.le) (weighted_tail H hC half_decay)
          (Finset.sum_nonneg fun i _ => mul_nonneg (len_nn _) (by positivity)) (by positivity)
      _ = _ := by ring
  apply (pow_le_pow_left₀ (Finset.sum_nonneg fun _ _ =>
    mul_nonneg (len_nn _) (abs_nonneg _)) hem 2).trans
  rw [div_pow]
  exact div_le_div_of_nonneg_left (sq_nonneg _) (by positivity) (by nlinarith)

theorem quantum_readout (H : QuantumBank D δ C) (hm : 0 < m) (hd : Width δ) (hC : 0 < C) :
    Nonempty (Readout D.beta D.joint ((64960*C^2)^2 / m) ((C * (32480*C)^2) * qRate δ m)) :=
  ⟨⟨_, mix_valid H.valid (alloc_law hm H.leading (ratio_pos hd)), H.access, _,
    quantum_bias H hm hd hC, quantum_variance H hm hd hC⟩⟩

theorem fidelity_power {F : ℝ} (hF : 0 ≤ F ∧ F ≤ 1) (n : ℕ) : 1 - F^n ≤ n * (1-F) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    nlinarith [mul_le_mul_of_nonneg_right
      (pow_le_one₀ hF.1 hF.2 (n := n)) (sub_nonneg.mpr hF.2)]

theorem target_separated {τ y : ℝ} (ht : Tolerance τ) (hy : (7/10:ℝ)^2 ≤ y) :
    16*τ^2 < y := by
  linarith [pow_le_pow_left₀ ht.1.le ht.2 2]

theorem purified_necessary {Θ : Type} {β : Θ → Vec m} {M : Model Θ} {τ e : ℝ} {n : ℕ}
    (P : PurifiedPair β M e) (ht : Tolerance τ) (hs : succeeds β M τ n) :
    1/4 < n * e := by
  obtain ⟨E, he, hv, f, hf⟩ := hs
  have htv := distinguish (target_separated ht P.separation) hv hf
  have h := (P.contraction n E he hv).trans ((fidelity_power P.unit n).trans
    (mul_le_mul_of_nonneg_left P.distance (Nat.cast_nonneg _)))
  nlinarith

end Img.Proofs
