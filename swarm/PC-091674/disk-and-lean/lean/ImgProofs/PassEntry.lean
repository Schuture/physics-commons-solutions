import ImgDefs.Passband
import ImgProofs.QuantumSharp

noncomputable section
namespace Img.Proofs
open Real Matrix
variable {δ : ℝ} {m : ℕ}

def revSign (i : ℕ) : ℝ := (-1)^(i/2)
def dCam (δ : ℝ) := rootS (2*δ)
def normCam (δ : ℝ) (i : ℕ) := dCam δ i * chebΛ i

theorem rev_abs (i : ℕ) : |revSign i| = 1 := by simp [revSign,abs_pow]
theorem rev_sq (i : ℕ) : revSign i ^ 2 = 1 := by rw [← sq_abs,rev_abs,one_pow]

theorem cam_pos (hd : Width δ) (i : ℕ) : 0 < dCam δ i :=
  root_pos (mul_pos (by norm_num) hd.1) _

theorem cam_le (hd : Width δ) (i : ℕ) : dCam δ i ≤ normCam δ i :=
  le_mul_of_one_le_right (cam_pos hd _).le (chebΛ_bounds _).1

theorem normCam_pos (hd : Width δ) (i : ℕ) : 0 < normCam δ i :=
  (cam_pos hd i).trans_le (cam_le hd i)

theorem cam_up (hd : Width δ) (i : ℕ) : normCam δ i ≤ 3/2*dCam δ i := by
  rw [normCam,mul_comm]
  exact mul_le_mul_of_nonneg_right (chebΛ_bounds _).2 (cam_pos hd _).le

theorem cam_sq (hd : Width δ) (i : ℕ) : dCam δ i ^ 2 = bigS δ i :=
  root_sq (mul_pos (by norm_num) hd.1) _

theorem cam_geo (hd : Width δ) {i j : ℕ} (h : i ≤ j) :
    dCam δ j ≤ dCam δ i * (1/2:ℝ)^(j-i) := by
  rw [mul_comm,← div_le_iff₀ (cam_pos hd i)]
  exact root_ratio (mul_pos (by norm_num) hd.1) (by norm_num) (by linarith [hd.2]) h

theorem df_eq (hd : Width δ) (i : Fin m) :
    dFrac δ i = dCam δ m / dCam δ (degree i) := by
  rw [dFrac,sqrt_div (S_pos hd _).le]; rfl

theorem pass_moment (i l : ℕ) : cosPowerMoment i l = chebΛ i * rawCheb i l := by
  simp only [cosPowerMoment,chebC_lambda,mul_assoc,arc_mul,rawCheb]

theorem pass_term_factor (hd : Width δ) (i j l : ℕ) :
    passTerm δ i j l = revSign i * normCam δ i * normCam δ j * xProduct rawCheb (2*δ) i j l := by
  have he : (2*δ)^l / (l.factorial:ℝ) = 2^l * 2^l * dCam δ l ^ 2 := by
    rw [cam_sq hd,bigS,scale,← mul_pow,show (2:ℝ)*2=4 by norm_num,div_pow]
    field_simp
  rw [passTerm,he,pass_moment,pass_moment,xProduct,scaledX,scaledX,cheb_power,cheb_power]
  by_cases h : rawCheb i l = 0
  · simp [h]
  have hp := raw_cheb_rows.support _ _ h
  have hs : (-1:ℝ)^(l/2) = revSign i * raySign i l := by
    rw [revSign,raySign,← pow_add,show i/2+(l-i)/2 = l/2 by omega]
  rw [hs]
  have := cam_pos hd i
  have := cam_pos hd j
  unfold normCam dCam at *
  field_simp

theorem pass_sum (hd : Width δ) (i j : ℕ) :
    HasSum (passTerm δ i j)
      (revSign i * normCam δ i * normCam δ j * fourierK rawCheb (2*δ) i j) := by
  have hh := (cheb_bounds (c:=2*δ) (mul_pos (by norm_num) hd.1)
    (by linarith [hd.2])).series i j
  simp_rw [show passTerm δ i j = fun l => revSign i * normCam δ i * normCam δ j *
      xProduct rawCheb (2*δ) i j l from funext (pass_term_factor hd i j)]
  exact hh.1.hasSum.mul_left _

theorem pass_entry (hd : Width δ) (i j : ℕ) :
    passEntry δ i j = revSign i * normCam δ i * normCam δ j * fourierK rawCheb (2*δ) i j :=
  (pass_sum hd i j).tsum_eq

theorem cam_row (hd : Width δ) {I : Type} (v : I → ℕ) (hv : Function.Injective v)
    (s : Finset I) (i : ℕ) :
    ∑ j ∈ s, |fourierK rawCheb (2*δ) i (v j)| ≤ 2 := by
  classical
  let K := fourierK rawCheb (2*δ)
  have h := (cheb_bounds (c:=2*δ) (mul_pos (by norm_num) hd.1)
    (by linarith [hd.2])).envelope.weighted (by norm_num) (by norm_num) (by norm_num)
    (le_refl 1) (by norm_num) (by norm_num) s v hv i
  have hd' : (∑ j ∈ s, |(if i=v j then (1:ℝ) else 0)|) ≤ 1 := by
    by_cases he : ∃ x ∈ s, i=v x
    · obtain ⟨x,hx,rfl⟩ := he
      simp [hv.eq_iff,hx,apply_ite abs]
    · push Not at he
      rw [Finset.sum_eq_zero (fun j hj => by simp [he j hj])]
      norm_num
  norm_num [spread,offMass] at h
  refine le_trans ?_ ((add_le_add h hd').trans (by norm_num))
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_le_sum fun j _ => by
    simpa only [sub_zero] using abs_sub_le (K i (v j)) (if i=v j then 1 else 0) 0

theorem pass_bound (hd : Width δ) (i j : ℕ) :
    |passEntry δ i j| ≤ 5 * dCam δ i * dCam δ j := by
  have hk := cam_row hd id Function.injective_id {j} i
  simp only [Finset.sum_singleton,id_eq] at hk
  rw [pass_entry hd,abs_mul,abs_mul,abs_mul,rev_abs,one_mul,abs_of_pos (normCam_pos hd _),
    abs_of_pos (normCam_pos hd _)]
  have hi := cam_pos hd i
  have hj := cam_pos hd j
  apply (mul_le_mul (mul_le_mul (cam_up hd i) (cam_up hd j) (normCam_pos hd _).le
    (by positivity)) hk (abs_nonneg _) (by positivity)).trans
  linarith only [mul_pos hi hj]

end Img.Proofs
