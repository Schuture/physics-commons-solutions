import ImgProofs.PassEntry

noncomputable section
namespace Img.Proofs
open Real Matrix
variable {m : ℕ} {δ R : ℝ}

def camInv (m : ℕ) (δ : ℝ) : Mat m := (camK (2*δ) m)⁻¹

def camH (m : ℕ) (δ : ℝ) : Mat m := Matrix.of fun i j =>
  (camInv m δ i j * revSign (degree j)) / (normCam δ (degree i) * normCam δ (degree j))

theorem cam_unit (hd : Width δ) (m : ℕ) : IsUnit (camK (2*δ) m).det :=
  near_unit (cam_near (mul_pos (by norm_num) hd.1) (by linarith [hd.2]) m) (by norm_num)

theorem cam_inv_bound (hd : Width δ) (m : ℕ) : rowBound (camInv m δ) 2 := by
  have h := inverse_rows (cam_near (mul_pos (by norm_num) hd.1) (by linarith [hd.2]) m)
    (by norm_num) (inv_pair (cam_unit hd m))
  exact fun i => (h i).trans (by norm_num)

theorem cam_inv_diag (hd : Width δ) (i : Fin m) : 1/50 ≤ |camInv m δ i i| := by
  have he := near_inv (cam_near (δ:=2*δ) (mul_pos (by norm_num) hd.1) (by linarith [hd.2]) m)
    (by norm_num)
  have h := row_entry (near_off he) i i
  rw [Matrix.sub_apply,one_apply_eq] at h
  norm_num at h
  unfold camInv
  linarith only [(abs_le.mp h).1,le_abs_self ((camK (2*δ) m)⁻¹ i i)]

theorem camH_abs (hd : Width δ) (i j : Fin m) :
    |camH m δ i j| * (normCam δ (degree i) * normCam δ (degree j)) = |camInv m δ i j| := by
  have hi := normCam_pos hd (degree i)
  have hj := normCam_pos hd (degree j)
  rw [camH,of_apply,abs_div,abs_mul,rev_abs,mul_one,abs_of_pos (mul_pos hi hj),
    div_mul_cancel₀ _ (mul_pos hi hj).ne']

theorem camH_entry (hd : Width δ) (i j : Fin m) :
    bigS δ m * |camH m δ i j| ≤ 2 * dFrac δ i * dFrac δ j := by
  have hi := cam_pos hd (degree i)
  have hj := cam_pos hd (degree j)
  have hm := cam_pos hd m
  have hb := (camH_abs hd i j).le.trans (row_entry (cam_inv_bound hd _) i j)
  have hh := (mul_le_mul_of_nonneg_left (mul_le_mul (cam_le hd (degree i)) (cam_le hd (degree j))
    hj.le (normCam_pos hd _).le) (abs_nonneg _)).trans hb
  rw [df_eq hd,df_eq hd,← cam_sq hd]
  field_simp
  linarith

theorem camH_pivot (hd : Width δ) (t : Fin m) (ht : degree t = m) :
    1 ≤ 128 * (bigS δ m * |camH m δ t t|) := by
  have h := (cam_inv_diag hd t).trans_eq (camH_abs hd t t).symm
  rw [ht,← sq,normCam,mul_pow,cam_sq hd] at h
  have hs := mul_nonneg (S_pos hd m).le (abs_nonneg (camH m δ t t))
  have hl := (chebΛ_bounds m).2
  have hu := pow_le_pow_left₀ (zero_lt_one.trans_le (chebΛ_bounds m).1).le hl 2
  linarith only [h,hs,mul_le_mul_of_nonneg_left hu hs]

theorem camH_mul (hd : Width δ) (m : ℕ) :
    (Matrix.of (passMatrix m δ)) * camH m δ = 1 := by
  ext i j
  let a := revSign (degree i) * normCam δ (degree i) * revSign (degree j) /
    normCam δ (degree j)
  have he : (Matrix.of (passMatrix m δ) * camH m δ) i j =
      a * (camK (2*δ) m * camInv m δ) i j := by
    rw [Matrix.mul_apply,Matrix.mul_apply,Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro l _
    rw [of_apply,passMatrix,pass_entry hd,camH,of_apply,camK,of_apply]
    have hp := normCam_pos hd (degree l)
    have hq := normCam_pos hd (degree j)
    change _ = a * (fourierK rawCheb (2*δ) (degree i) (degree l)*_)
    unfold a
    field_simp
  rw [he,camInv,mul_nonsing_inv _ (cam_unit hd _),one_apply]
  split
  · next h =>
    subst j
    have := normCam_pos hd (degree i)
    unfold a
    rw [mul_right_comm,← sq,rev_sq,one_mul,div_self this.ne',one_mul]
  · exact mul_zero _

theorem camH_apply (hd : Width δ) (x : Vec m) (i : Fin m) :
    passColumn δ (act (camH m δ) x) (degree i) = x i := by
  change (Matrix.of (passMatrix m δ) *ᵥ (camH m δ *ᵥ x)) i = _
  rw [mulVec_mulVec,camH_mul hd,one_mulVec]

theorem camH_scale (hd : Width δ) (x : Vec m)
    (h : ∀ i, |x i| ≤ R*normCam δ (degree i)) (i : Fin m) :
    normCam δ (degree i) * |act (camH m δ) x i| ≤ 2*R := by
  have hi := normCam_pos hd (degree i)
  have hp : 0 ≤ R := nonneg_of_mul_nonneg_left ((abs_nonneg _).trans (h i)) hi
  change normCam δ (degree i) * |∑ j, camH m δ i j * x j| ≤ _
  apply (mul_le_mul_of_nonneg_left (Finset.abs_sum_le_sum_abs _ _) hi.le).trans
  apply le_trans _ (mul_le_mul_of_nonneg_right (cam_inv_bound hd m i) hp)
  rw [Finset.mul_sum,Finset.sum_mul]
  apply Finset.sum_le_sum
  intro j _
  rw [abs_mul,← camH_abs hd]
  exact (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (h j) (abs_nonneg _))
    hi.le).trans_eq (by ring)

theorem pass_extend (hd : Width δ) (x : Vec m) (h : ∀ i, |x i| ≤ R*normCam δ (degree i))
    (hp : 0 ≤ R) (l : ℕ) :
    |passColumn δ (act (camH m δ) x) l| ≤ 6*R*dCam δ l := by
  have hl := normCam_pos hd l
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  have hr := cam_row hd (degree (m:=m)) (fun a b he => Fin.ext (Nat.add_right_cancel he))
    Finset.univ l
  calc
    _ ≤ ∑ i : Fin m, |fourierK rawCheb (2*δ) l (degree i)| * (normCam δ l * (2*R)) := by
      apply Finset.sum_le_sum
      intro i _
      rw [pass_entry hd,abs_mul,abs_mul,abs_mul,abs_mul,rev_abs,one_mul,abs_of_pos hl,
        abs_of_pos (normCam_pos hd _)]
      apply le_trans _ (mul_le_mul_of_nonneg_left
        (mul_le_mul_of_nonneg_left (camH_scale hd x h i) hl.le) (abs_nonneg _))
      exact le_of_eq (by ring)
    _ ≤ _ := by
      rw [← Finset.sum_mul]
      exact (mul_le_mul hr (mul_le_mul_of_nonneg_right (cam_up hd l)
        (by positivity : 0 ≤ 2*R)) (by positivity) (by norm_num)).trans_eq (by ring)

end Img.Proofs
