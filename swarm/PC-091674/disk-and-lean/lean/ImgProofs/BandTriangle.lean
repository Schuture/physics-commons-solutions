import ImgProofs.CameraBlock

noncomputable section
namespace Img.Proofs
open Real
variable {m n : ℕ} {δ : ℝ}

theorem aNorm_sq (hd : Width δ) (x : Vec m) : aNorm δ x ^ 2 = quad (aGram m δ) x :=
  sq_sqrt (band_nonneg hd x)

theorem band_pair_bound (hd : Width δ) (x : Vec m) (i : Fin m) :
    |act (aGram m δ) x i| ≤ (12*degree i)/√δ * aNorm δ x := by
  have hp := hd.1
  have hn : 0 ≤ aNorm δ x := sqrt_nonneg _
  have ha : 0 ≤ 12*(degree i:ℝ)/√δ := by positivity
  apply le_of_sq_le_sq _ (mul_nonneg ha hn)
  rw [sq_abs,mul_pow,aNorm_sq hd,div_pow,sq_sqrt hp.le]
  by_cases hx : quad (aGram m δ) x = 0
  · simp [band_definite hd x hx,act,dot,quad]
  have hx' := (band_nonneg hd x).lt_of_ne (Ne.symm hx)
  let G := aGram m δ
  let e : Vec m := Pi.single i 1
  have he : quad G e = G i i := by simp [quad,e,Pi.single_apply,ite_mul,mul_ite]
  have hf : dot e (act G x) = act G x i := by simp [dot,e,Pi.single_apply,ite_mul]
  let c := act G x i / quad G x
  have h := band_nonneg hd (fun j => e j - c*x j)
  rw [quad_diff_linear (gram_symm _ _),he,hf] at h
  apply le_trans _ (mul_le_mul_of_nonneg_right (band_direct hd i) hx'.le)
  change act G x i ^ 2 ≤ G i i * quad G x
  have hh : 0 < quad G x := hx'
  unfold c at h
  change 0 ≤ G i i - 2*(act G x i/quad G x)*act G x i +
    (act G x i/quad G x)^2 * quad G x at h
  field_simp at h
  linarith

theorem band_l1 (hd : Width δ) (x : Vec m) :
    aNorm δ x ≤ 12/√δ * ∑ i, degree i * |x i| := by
  rcases (show 0 ≤ aNorm δ x from sqrt_nonneg _).eq_or_lt with h|h
  · rw [← h]; positivity
  apply le_of_mul_le_mul_right _ h
  rw [← sq,aNorm_sq hd,Finset.mul_sum,Finset.sum_mul]
  change dot x (act (aGram m δ) x) ≤ _
  apply Finset.sum_le_sum
  intro i _
  apply (le_abs_self _).trans
  rw [abs_mul]
  exact (mul_le_mul_of_nonneg_left (band_pair_bound hd x i) (abs_nonneg _)).trans_eq (by ring)

theorem band_sum_sq (hd : Width δ) (x y : Vec m) :
    quad (aGram m δ) (x+y) ≤ 2*(quad (aGram m δ) x + quad (aGram m δ) y) := by
  have hm := band_nonneg hd (fun i => x i - (1:ℝ)*y i)
  rw [quad_diff_linear (gram_symm _ _)] at hm
  have he : x+y = (fun i => x i - (-1:ℝ)*y i) := by ext; simp
  rw [he,quad_diff_linear (gram_symm _ _)]
  linarith only [hm]

theorem band_close (hd : Width δ) (x y : Vec m) (h : aNorm δ (y-x) ≤ aNorm δ x/2) :
    quad (aGram m δ) x ≤ 4*quad (aGram m δ) y ∧
    quad (aGram m δ) y ≤ 3*quad (aGram m δ) x := by
  have he := pow_le_pow_left₀ (by exact sqrt_nonneg _) h 2
  rw [div_pow,aNorm_sq hd,aNorm_sq hd] at he
  have h1 := band_sum_sq hd x (y-x)
  have h2 := band_sum_sq hd y (x-y)
  have hn : quad (aGram m δ) (x-y) = quad (aGram m δ) (y-x) := by
    rw [show x-y=-(y-x) by abel]
    simp only [quad,Pi.neg_apply,neg_neg,mul_neg,neg_mul,Finset.sum_neg_distrib]
  rw [add_sub_cancel] at h1
  rw [add_sub_cancel,hn] at h2
  constructor <;> linarith [band_nonneg hd x]

def padBand (n : ℕ) (x : Vec m) : Vec n :=
  fun i => if h : i.val < m then x ⟨i.val,h⟩ else 0

theorem pad_sum (hm : m ≤ n) (x : Vec m) (f : ℕ → ℝ → ℝ) (z : ℝ) :
    bandSum (padBand n x) f z = bandSum x f z := by
  symm
  apply Finset.sum_of_injOn (Fin.castLE hm)
  · exact (Fin.castLE_injective hm).injOn
  · exact fun _ _ => Finset.mem_univ _
  · intro i _ hi
    have h : ¬ i.val < m := by
      intro h
      exact hi ⟨⟨i.val,h⟩,Finset.mem_univ _,Fin.ext rfl⟩
    simp [padBand,h]
  · intro i _
    simp [padBand,degree]

theorem pad_quad (hm : m ≤ n) (δ : ℝ) (x : Vec m) :
    quad (aGram n δ) (padBand n x) = quad (aGram m δ) x := by
  simp only [band_quad,pad_sum hm]

end Img.Proofs
