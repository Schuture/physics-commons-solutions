import ImgProofs.Vector
import ImgProofs.Scales
import ImgProofs.Testing

/-! Propagation of the weighted Gram bounds for the camera. -/
noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ C : ℝ} {D : Slit m} {g : GramData m δ C}

theorem dRate_pos (g : GramData m δ C) (hd : Width δ) (hC : 0 < C) :
    0 < dRate δ g.r m :=
  one_div_pos.mpr (sq_pos_of_pos (mul_pos (gram_pos g hC hd) (S_pos hd m)))

theorem next_image_le (hd : Width δ) (m : ℕ) :
    m * bigS δ (m+1) ≤ δ * bigS δ m := by
  have hδ := hd.1
  have hS := S_pos hd m
  rw [S_rec, ← mul_assoc, ← mul_div_assoc, div_le_iff₀ (by positivity)]
  nlinarith only [mul_nonneg (Nat.cast_nonneg (α := ℝ) m) (mul_nonneg hδ.le hS.le),
    mul_nonneg hδ.le hS.le]

theorem projected_tail (g : GramData m δ C) (hd : Width δ) (hC : 0 < C) :
    C * dRate δ g.r m * (C * m^2 * bigS δ (m+1)^2 / δ) ≤ C^4 / m := by
  have hm : 0 < m := lt_of_le_of_lt (Nat.zero_le _) g.t.isLt
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hS := S_pos hd m
  have hr := gram_pos g hC hd
  have hδ := hd.1
  have hSr := S_pos hd (m+1)
  have ha : δ ≤ (m:ℝ) := by linarith [hd.2]
  calc
    _ = C * dRate δ g.r m * (C * (m * bigS δ (m+1))^2 / δ) := by ring
    _ ≤ C * dRate δ g.r m * (C * (δ * bigS δ m)^2 / δ) := by
      have := dRate_pos g hd hC
      exact mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (by positivity) (next_image_le hd m) 2) hC.le) hδ.le) (by positivity)
    _ = C^2 * δ / g.r^2 := by
      unfold dRate
      field_simp
    _ ≤ C^2 * m / ((m:ℝ)/C)^2 := by
      gcongr
      exact (radius_bounds g hC hd).1
    _ = _ := by field_simp

theorem camera_bias (H : CameraFit D g) (hd : Width δ) (hC : 0 < C) (a : D.Obj) :
    sqDist (mean (D.camera.p a) (linearReadout H.Z H.R H.shift)) (D.beta a) ≤
      (2*C + 2*C^4) / m := by
  obtain ⟨e,u,heq,he,hu⟩ := H.tail a
  have h₁ : lenSq e ≤ C/m := by
    exact he.trans (div_le_div_of_nonneg_right
      (mul_le_of_le_one_right hC.le (by linarith [hd.2])) (by positivity))
  have h₂ : lenSq (fun j => dot (H.R j) u) ≤ C^4/m :=
    (matrix_sq H.R u).trans ((mul_le_mul H.hs hu (lenSq_nn u)
      (mul_nonneg hC.le (dRate_pos g hd hC).le)).trans (projected_tail g hd hC))
  calc
    _ = lenSq (fun j => e j + dot (H.R j) u) := by
      unfold sqDist lenSq
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [linear_mean (H.valid a), heq]
    _ ≤ 2 * (C/m + C^4/m) := (lenSq_add_le e (fun j => dot (H.R j) u)).trans
      (mul_le_mul_of_nonneg_left (add_le_add h₁ h₂) (by norm_num))
    _ = _ := by ring

theorem camera_variance (H : CameraFit D g) (hC : 0 < C) (a : D.Obj) :
    variance (D.camera.p a) (linearReadout H.Z H.R H.shift) ≤ C^2 * dRate δ g.r m := by
  have hv := linear_var (H.valid a) H.Z H.R H.shift (H.directional a)
  exact (hv.trans (mul_le_mul_of_nonneg_left H.hs hC.le)).trans_eq (by ring)

theorem camera_readout (H : CameraFit D g) (hd : Width δ) (hC : 0 < C) :
    Nonempty (Readout D.beta (repeated D.camera) ((2*C + 2*C^4) / m) (C^2 * dRate δ g.r m)) :=
  ⟨⟨D.camera, H.valid, fixed_access _, linearReadout H.Z H.R H.shift,
    camera_bias H hd hC, camera_variance H hC⟩⟩

theorem camera_chi (P : CameraPair D g) (hv : D.camera.Valid) (hC : 0 < C) :
    chiSq (D.camera.p P.plus) (D.camera.p P.minus) ≤ C^4 * (g.r * bigS δ m)^2 := by
  let χ := chiSq (D.camera.p P.plus) (D.camera.p P.minus)
  have hc : 0 ≤ χ := chi_nn _ (hv _)
  have hp := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1) P.pivot 2
  rw [one_pow, mul_pow, sq_abs] at hp
  calc
    χ ≤ χ * ((C * bigS δ m)^2 * P.v^2) := le_mul_of_one_le_right hc hp
    _ = (C * bigS δ m)^2 * (χ * P.v^2) := by ring
    _ ≤ (C * bigS δ m)^2 * (C * (C*g.r^2)) :=
      mul_le_mul_of_nonneg_left (P.floor.trans (mul_le_mul_of_nonneg_left P.approx hC.le))
        (sq_nonneg _)
    _ = _ := by ring

end Img.Proofs
