import ImgDefs.Scales

noncomputable section
namespace Img.Proofs
variable {δ C : ℝ} {m i j : ℕ}

theorem scale_pos (h : 0 < δ) (j : ℕ) : 0 < scale δ j := by unfold scale; positivity

theorem scale_rec (c : ℝ) (j : ℕ) :
    scale c (j+1) = scale c j * (c / (4 * ((j:ℝ)+1))) := by
  rw [scale, scale, pow_succ, Nat.factorial_succ]
  push_cast
  field_simp

theorem scale_drop (h : 0 < δ) (j : ℕ) :
    scale δ (j+1) ≤ scale δ j * (δ/4) := by
  rw [scale_rec]
  gcongr
  · exact (scale_pos h _).le
  · linarith [(Nat.cast_nonneg (α := ℝ) j)]

theorem scale_geom {c R : ℝ} (hc : 0 < c) (hr : c/4 ≤ R) (hij : i ≤ j) :
    scale c j ≤ scale c i * R^(j-i) := by
  have hr' : 0 < R := by linarith
  induction j, hij using Nat.le_induction with
  | base => simp
  | succ j hj ih =>
    rw [Nat.succ_sub hj, pow_succ, ← mul_assoc]
    exact (scale_drop hc j).trans
      (mul_le_mul ih hr (by positivity) (by have := scale_pos hc i; positivity))

theorem scale_le_one (h : 0 < δ) (h' : δ ≤ 4) (m : ℕ) : scale δ m ≤ 1 := by
  simpa [scale] using scale_geom (i := 0) h (by linarith : δ/4 ≤ 1) (Nat.zero_le m)

theorem q_pos (hd : Width δ) (m : ℕ) : 0 < qScale δ m := scale_pos hd.1 _

theorem S_pos (hd : Width δ) (m : ℕ) : 0 < bigS δ m :=
  scale_pos (mul_pos (by norm_num) hd.1) _

theorem S_rec (δ : ℝ) (m : ℕ) : bigS δ (m+1) = bigS δ m * (δ / (2*((m:ℝ)+1))) := by
  rw [bigS, bigS, scale_rec]
  field_simp
  ring

theorem mS_le (hd : Width δ) (m : ℕ) : m * bigS δ m ≤ δ := by
  have hd' := hd.1
  cases m with
  | zero => simpa using hd'.le
  | succ n =>
    rw [S_rec, Nat.cast_succ, show ((n:ℝ)+1) * (bigS δ n * (δ/(2*((n:ℝ)+1)))) =
      bigS δ n * (δ/2) by field_simp]
    have h : bigS δ n ≤ 1 := scale_le_one (by positivity) (by linarith [hd.2]) _
    nlinarith

theorem qRate_eq (hd : Width δ) (m : ℕ) :
    qRate δ m = ((Nat.factorial (halfUp m):ℝ) * (4/δ)^halfUp m)^2 := by
  have h := hd.1
  rw [qRate, qScale, scale, div_pow (4:ℝ) δ, div_pow δ 4]
  field_simp

theorem dRate_eq (hd : Width δ) (r : ℝ) (m : ℕ) :
    dRate δ r m = 1/r^2 * ((Nat.factorial m:ℝ) * (2/δ)^m)^2 := by
  have h := hd.1
  by_cases hr : r = 0
  · simp [dRate, hr]
  rw [dRate, bigS, scale, show 2*δ/4 = δ/2 by ring, div_pow (2:ℝ), div_pow δ]
  field_simp

theorem gram_unit (G : Square m) (t : Fin m) : G t t ∈ energies G t := by
  refine ⟨fun i => if i = t then 1 else 0, by simp, ?_⟩
  simp [quad, ite_mul, mul_ite]

theorem radius_bounds (g : GramData m δ C) (hC : 0 < C) (hd : Width δ) :
    (m:ℝ) / C ≤ g.r ∧ g.r ≤ C * m / Real.sqrt δ := by
  have hd' := hd.1
  have hn := gram_unit g.G g.t
  have hlo : ((m:ℝ) / C)^2 ≤ sInf (energies g.G g.t) := by
    apply le_csInf ⟨_,hn⟩
    rintro y ⟨x, hx, rfl⟩
    rw [div_pow, div_le_iff₀ (by positivity), mul_comm]
    simpa [hx] using g.leading x
  have hb : BddBelow (energies g.G g.t) := by
    refine ⟨0, ?_⟩
    rintro y ⟨x, _, rfl⟩
    exact nonneg_of_mul_nonneg_right ((sq_nonneg _).trans (g.leading x)) (by positivity)
  have hu := (csInf_le hb hn).trans g.direct
  rw [GramData.r, radius]
  constructor
  · exact Real.le_sqrt_of_sq_le hlo
  · exact Real.sqrt_le_iff.mpr ⟨by positivity, by rwa [div_pow, Real.sq_sqrt hd'.le]⟩

theorem gram_pos (g : GramData m δ C) (hC : 0 < C) (hd : Width δ) : 0 < g.r := by
  have hm : 0 < m := lt_of_le_of_lt (Nat.zero_le _) g.t.isLt
  exact lt_of_lt_of_le (by positivity) (radius_bounds g hC hd).1

theorem rS_le (g : GramData m δ C) (hC : 0 < C) (hd : Width δ) :
    g.r * bigS δ m ≤ C := by
  have hδ := hd.1
  have hS := S_pos hd m
  have hsq : δ ≤ Real.sqrt δ := Real.le_sqrt_of_sq_le (by nlinarith [hd.2])
  apply (mul_le_mul_of_nonneg_right (radius_bounds g hC hd).2 hS.le).trans
  rw [div_mul_eq_mul_div, mul_assoc, div_le_iff₀ (by positivity)]
  exact mul_le_mul_of_nonneg_left ((mS_le hd m).trans hsq) hC.le

theorem mode_le (a : Fin m) : mode a ≤ halfUp m := by
  unfold mode degree halfUp
  omega

theorem gap_mode (a : Fin m) : gap a ≤ 2*(halfUp m - mode a) + 1 := by
  unfold gap mode degree halfUp
  omega

theorem tail_scale (hd : Width δ) (a : Fin m) :
    qScale δ m ≤ scale δ (mode a) * (4 * (1/4:ℝ)^gap a) := by
  have hs := scale_geom hd.1 (by linarith [hd.2] : δ/4 ≤ 1/16) (mode_le a)
  apply hs.trans
  apply mul_le_mul_of_nonneg_left _ (scale_pos hd.1 _).le
  rw [show (1:ℝ)/16 = (1/4)^2 by norm_num, ← pow_mul]
  have h := pow_le_pow_of_le_one (by norm_num : (0:ℝ) ≤ 1/4) (by norm_num) (gap_mode a)
  rw [pow_succ] at h
  linarith

/-- A geometric envelope, including all polynomial weights through fourth degree. -/
private def P (t : ℝ) := 4*t^4 + 64*t^3 + 672*t^2 + 4672*t + 16240

theorem tail_sum (m : ℕ) :
    (∑ a : Fin m, ((gap a:ℝ)+1)^4 * (3/4:ℝ)^gap a) ≤ 16240 := by
  suffices (∑ a : Fin m, ((gap a:ℝ)+1)^4 * (3/4:ℝ)^gap a) =
      16240 - P m * (3/4:ℝ)^m by
    rw [this]
    exact sub_le_self _ (by unfold P; positivity)
  induction m with
  | zero => norm_num [P]
  | succ m ih =>
    rw [Fin.sum_univ_succ]
    have hs (i : Fin m) : gap i.succ = gap i := by unfold gap degree; simp
    have hz : gap (0 : Fin (m+1)) = m := by simp [gap, degree]
    simp only [hz, hs, ih, Nat.cast_succ, pow_succ (3/4:ℝ) m]
    unfold P
    ring

theorem geom_sum_half (m : ℕ) :
    (∑ a : Fin m, (1/2:ℝ)^gap a) ≤ 2 := by
  suffices (∑ a : Fin m, (1/2:ℝ)^gap a) = 2 - 2*(1/2:ℝ)^m by
    rw [this]
    exact sub_le_self _ (by positivity)
  induction m with
  | zero => norm_num
  | succ m ih =>
    rw [Fin.sum_univ_succ]
    have hs (i : Fin m) : gap i.succ = gap i := by unfold gap degree; simp
    have hz : gap (0 : Fin (m+1)) = m := by simp [gap, degree]
    simp only [hz, hs, ih, pow_succ (1/2:ℝ) m]
    ring

end Img.Proofs
