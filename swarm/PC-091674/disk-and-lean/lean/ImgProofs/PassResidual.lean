import ImgProofs.PassSection

noncomputable section
namespace Img.Proofs
open Real MeasureTheory Filter
variable {m n : ℕ} {δ : ℝ}

theorem source_bound (a : Source) (i : ℕ) : |sourceC a i| ≤ 2 := by
  have := a.property
  change |∫ u, chebC i u.val ∂a.val| ≤ 2
  rw [← Real.norm_eq_abs]
  simpa using norm_integral_le_of_norm_le_const (μ:=a.val)
    (f:=fun u : Point => chebC i u.val) (C:=2) (ae_of_all _ fun u => by
      rw [Real.norm_eq_abs]; exact (chebC_abs _ _).trans (by norm_num))

theorem pass_tail (hd : Width δ) (a : Source) (m l : ℕ) :
    Summable (fun r => passEntry δ l (m+1+r)*sourceC a (m+1+r)) ∧
    |passTail m δ a l| ≤ 20 * dCam δ (m+1) * dCam δ l := by
  have hp := cam_pos hd l
  have hn := cam_pos hd (m+1)
  have h (r : ℕ) : |passEntry δ l (m+1+r)*sourceC a (m+1+r)| ≤
      (10*dCam δ (m+1)*dCam δ l)*(1/2:ℝ)^r := by
    have he := cam_geo hd (show m+1 ≤ m+1+r by omega)
    rw [Nat.add_sub_cancel_left] at he
    rw [abs_mul]
    apply (mul_le_mul ((pass_bound hd _ _).trans
      (mul_le_mul_of_nonneg_left he (by positivity))) (source_bound a _) (abs_nonneg _)
      (by positivity)).trans_eq
    ring
  obtain ⟨hs,hb⟩ := geom_dom (by norm_num) (by norm_num) h
  exact ⟨hs,hb.trans_eq (by ring)⟩

def tailShift (m : ℕ) (δ : ℝ) (a : Source) :=
  act (camH m δ) (truncBand (passTail m δ a) m)

theorem tail_column (hd : Width δ) (a : Source) (i : Fin m) :
    |truncBand (passTail m δ a) m i| ≤ 20 * dCam δ (m+1) * normCam δ (degree i) :=
  (pass_tail hd a m (degree i)).2.trans (mul_le_mul_of_nonneg_left (cam_le hd _)
    (mul_nonneg (by norm_num) (cam_pos hd _).le))

theorem shift_bound (hd : Width δ) (a : Source) (i : Fin m) :
    |tailShift m δ a i| ≤ 40 * √(δ/m) * dFrac δ i := by
  have hp := cam_pos hd (degree i)
  have h := camH_scale hd _ (tail_column hd a) i
  have hm := Nat.zero_lt_of_lt i.isLt
  rw [df_eq hd,← mul_div_assoc,le_div_iff₀ hp,mul_comm |tailShift m δ a i|]
  have hh := (mul_le_mul_of_nonneg_right (cam_le hd (degree i))
    (abs_nonneg (tailShift m δ a i))).trans h
  exact hh.trans ((mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_left (cam_next hd hm) (by norm_num : (0:ℝ) ≤ 20))
    (by norm_num : (0:ℝ) ≤ 2)).trans_eq (by ring))

theorem rest_bound (hd : Width δ) (a : Source) (m l : ℕ) :
    |passRest δ a (tailShift m δ a) l| ≤ (140 * dCam δ (m+1)) * dCam δ l := by
  have := cam_pos hd (m+1)
  exact (abs_sub _ _).trans ((add_le_add (pass_tail hd a m l).2
    (pass_extend hd _ (tail_column hd a (m:=m)) (by positivity) l)).trans_eq (by ring))

theorem rest_cancel (hd : Width δ) (a : Source) {l : ℕ} (hp : 0 < l) (hl : l ≤ m) :
    passRest δ a (tailShift m δ a) l = 0 := by
  let i : Fin m := ⟨l-1,by omega⟩
  have he : degree i = l := Nat.sub_add_cancel hp
  have h := camH_apply hd (truncBand (passTail m δ a) m) i
  simp only [truncBand,he] at h
  exact sub_eq_zero.mpr h.symm

theorem rest_energy (hd : Width δ) (hm : 0 < m) (a : Source) (n : ℕ) :
    quad (aGram n δ) (truncBand (passRest δ a (tailShift m δ a)) n) ≤
      26880^2 * m^2 * bigS δ (m+1)^2 / δ := by
  have := cam_pos hd (m+1)
  have h := band_tail_bound hd hm (truncBand (passRest δ a (tailShift m δ a)) n)
    (by positivity : 0 ≤ 140*dCam δ (m+1)) (fun i hi => rest_cancel hd a (Nat.succ_pos _) hi)
    (fun i _ => rest_bound hd a _ _)
  rw [← aNorm_sq hd]
  apply (pow_le_pow_left₀ (show 0 ≤ aNorm _ _ from sqrt_nonneg _) h 2).trans_eq
  rw [div_pow,sq_sqrt hd.1.le,← cam_sq hd]
  ring

theorem pass_remainder (P : PassbandBounds δ) (hd : Width δ) (hm : 0 < m) :
    CameraRemainder m δ 1000000000000 := by
  intro a
  have hp := hd.1
  refine ⟨tailShift m δ a,fun i => (shift_bound hd a i).trans (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_right (by norm_num) (sqrt_nonneg _)) (df_pos hd i).le),?_⟩
  obtain ⟨Q,hQ,_,hu⟩ := P.rest m a (tailShift m δ a)
  apply (hu.trans (mul_le_mul_of_nonneg_left (le_of_tendsto' hQ (rest_energy hd hm a))
    (by norm_num : (0:ℝ) ≤ 64))).trans
  rw [← mul_div_assoc,← mul_assoc,← mul_assoc]
  gcongr
  norm_num

theorem camera_inputs (P : ∀ δ, Width δ → PassbandBounds δ) : SharpCameraInputs := by
  refine ⟨1000000000000,by norm_num,3000000000^2,?_⟩
  intro m hm δ hd
  have h : 3000000000 ≤ √(m:ℝ) := by
    rw [le_sqrt (by norm_num) (by positivity)]
    exact_mod_cast hm
  exact ⟨pass_section (P _ hd) hd h,pass_remainder (P _ hd) hd (lt_of_lt_of_le (by decide) hm)⟩

theorem counts_passband {τ : ℝ} (ht : Tolerance τ) (P : ∀ δ, Width δ → PassbandBounds δ) :
    SlitCounts τ ∧ SpecifiedReceiver τ := by
  exact sharp_via_camera ht (camera_inputs P)

end Img.Proofs
