import ImgProofs.DiskBinomial

noncomputable section
namespace Img.Proofs
variable {m p : ℕ} {δ C : ℝ} {r : Vec (m+1)}

theorem diskW_eq (hd : Width δ) (i : Fin (m+1)) :
    diskW δ i = m.choose i.val / ((2:ℝ)^m * bigS δ m) := by
  have := hd.1
  rw [diskW,bigS,scale,show 2*δ/4=δ/2 by ring,div_pow]
  field_simp

theorem disk_r_sq (h : DiskRadii δ C r) (i : Fin (m+1)) : 0 < r i ^ 2 :=
  pos_of_mul_pos_right ((by positivity : 0 < ((shortIndex i:ℝ)+1)^3).trans_le
    (h.lower i)) (sq_nonneg C)

theorem disk_E_pos (hd : Width δ) (h : DiskRadii δ C r) (i : Fin (m+1)) :
    0 < diskE δ r i := by
  have h1 : 0 < m.choose i.val := Nat.choose_pos (by omega)
  have h2 := hd.1
  exact div_pos (by unfold diskW; positivity) (disk_r_sq h i)

theorem disk_D_pos (hm : 0 < m) (hd : Width δ) : 0 < diskDRate δ m := by
  have := S_pos hd m
  unfold diskDRate
  positivity

theorem disk_E_upper (hm : 0 < m) (hd : Width δ) (h : DiskRadii δ C r)
    (i : Fin (m+1)) :
    diskE δ r i ≤ 48*C^2*diskDRate δ m * (m.choose i.val/(2:ℝ)^m) := by
  have hr := disk_r_sq h i
  have hS := S_pos hd m
  have ht : 0 < (m.choose i.val:ℝ) := by exact_mod_cast Nat.choose_pos (by omega : i.val ≤ m)
  rw [diskE,diskW_eq hd,diskDRate]
  have hs := (weighted_choose i).trans (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left (h.lower i) (show (0:ℝ) ≤ 48 by norm_num))
    (show (0:ℝ) ≤ 2^m by positivity))
  field_simp
  rw [div_le_iff₀ hr]
  linarith only [hs]

theorem disk_total_upper (hm : 0 < m) (hd : Width δ) (h : DiskRadii δ C r) :
    diskTotal δ r ≤ 48*C^2*diskDRate δ m := by
  apply (Finset.sum_le_sum (s := Finset.univ) (fun i => fun _ => disk_E_upper hm hd h i)).trans
  have he : (∑ i : Fin (m+1), (m.choose i.val:ℝ)) = 2^m := by
    rw [Fin.sum_univ_eq_sum_range (fun j => (m.choose j:ℝ))]
    exact_mod_cast Nat.sum_range_choose m
  simp only [← Finset.mul_sum,div_eq_mul_inv,← Finset.sum_mul,he]
  rw [mul_inv_cancel₀ (by positivity : (2:ℝ)^m ≠ 0),mul_one]

theorem band_E_estimate (hm : 0 < m) (hd : Width δ) (h : DiskRadii δ C r)
    (hb : band m p) (i : Fin (m+1)) (hi : m/2 ≤ shortIndex i + p) :
    δ ≤ 32*C^2*m^2*bigS δ m^2*diskE δ r i := by
  have hj := (short_index i).1
  have hc := band_choose hm hb hj hi
  rw [(short_index i).2] at hc
  have ht : (2^m:ℝ)^2 ≤ 16*m*(m.choose i.val:ℝ)^2 := by
    nlinarith only [(central_rates hm).1,mul_le_mul_of_nonneg_left
      (pow_le_pow_left₀ (Nat.cast_nonneg _) hc 2) (Nat.cast_nonneg (α := ℝ) m)]
  have hr := disk_r_sq h i
  have hS := S_pos hd m
  have h1 : δ*r i^2 ≤ C^2 * ((m:ℝ)+1)^3 :=
    (h.upper i).trans (by gcongr; omega)
  have h2 : ((m:ℝ)+1)^3 ≤ 2*m*((m:ℝ)+1)^2 := by
    have ht' : 1 ≤ (m:ℝ) := by exact_mod_cast hm
    nlinarith only [mul_le_mul_of_nonneg_right ht' (sq_nonneg ((m:ℝ)+1))]
  have h3 := mul_le_mul (h1.trans (mul_le_mul_of_nonneg_left h2 (sq_nonneg _))) ht
    (sq_nonneg _) (by positivity)
  rw [diskE,diskW_eq hd]
  field_simp
  rw [le_div_iff₀ hr]
  linarith only [h3]

theorem band_E_lower (hm : 0 < m) (hd : Width δ) (h : DiskRadii δ C r)
    (hb : band m p) (i : Fin (m+1)) (hi : m/2 ≤ shortIndex i + p) :
    δ * diskDRate δ m ≤ 6400*C^2*p*diskE δ r i := by
  have hS := S_pos hd m
  have he := disk_E_pos hd h i
  have h1 := band_E_estimate hm hd h hb i hi
  have h2 := mul_le_mul_of_nonneg_right hb.2
    (show 0 ≤ 32*C^2*m*Real.sqrt m*bigS δ m^2*diskE δ r i by positivity)
  have h3 : Real.sqrt m * (32*C^2*m*Real.sqrt m*bigS δ m^2*diskE δ r i) =
      32*C^2*m^2*bigS δ m^2*diskE δ r i := by
    linear_combination 32*C^2*m*bigS δ m^2*diskE δ r i * Real.sq_sqrt
      (show (0:ℝ) ≤ m by positivity)
  rw [h3] at h2
  rw [diskDRate]
  field_simp
  linarith only [h1,h2]

end Img.Proofs
