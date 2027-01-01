import ImgProofs.SectionInverse

noncomputable section
namespace Img.Proofs
open Matrix
variable {m : ℕ} {K : Mat m} {ρ δ : ℝ}

/-- A leading section, padded with the identity on the remaining indices. -/
def headMat (K : Mat m) (r : Fin m) : Mat m :=
  Matrix.of fun i j => if i ≤ r ∧ j ≤ r then K i j else (1 : Mat m) i j

def eliminate (K : Mat m) : Mat m := Matrix.of fun i j => (headMat K i)⁻¹ i j

theorem head_near (hk : nearId K ρ) (r : Fin m) : nearId (headMat K r) ρ := by
  intro i
  apply le_trans _ (hk i)
  apply Finset.sum_le_sum
  intro j _
  rw [headMat,of_apply,one_apply]
  split
  · exact le_rfl
  · simp

theorem head_parity (hk : IsParity K) (r : Fin m) : IsParity (headMat K r) := by
  intro i j hij
  have h : i ≠ j := by intro e; exact hij (by rw [e])
  simp [headMat,hk i j hij,one_apply,h]

theorem eliminate_parity (hk : nearId K ρ) (hr : ρ < 1) (hp : IsParity K) : IsParity (eliminate K) :=
  fun i => inverse_parity (head_parity hp i) (inv_pair (near_unit (head_near hk i) hr)) i

theorem eliminate_near (hk : nearId K ρ) (hr : ρ < 1) :
    nearId (eliminate K) (ρ/(1-ρ)) := fun i => near_inv (head_near hk i) hr i

theorem head_inv_hi (hk : nearId K ρ) (hr : ρ < 1) {i j r : Fin m} (hj : r < j) :
    (headMat K r)⁻¹ i j = (1 : Mat m) i j := by
  have h := congrArg (fun M : Mat m => M i j)
    (nonsing_inv_mul (headMat K r) (near_unit (head_near hk r) hr))
  have he (k : Fin m) : headMat K r k j = (1 : Mat m) k j := by simp [headMat,hj.not_ge]
  simpa only [Matrix.mul_apply,he,one_apply,mul_ite,mul_one,mul_zero,Finset.sum_ite_eq',
    Finset.mem_univ,ite_true] using h

theorem eliminate_lower (hk : nearId K ρ) (hr : ρ < 1) :
    (eliminate K).IsLowerTriangular := by
  intro i j h
  rw [eliminate,of_apply,head_inv_hi hk hr (show i < j from h),one_apply_ne (show i < j from h).ne]

theorem eliminate_eq (hk : nearId K ρ) (hr : ρ < 1) {i j : Fin m} (hj : j ≤ i) :
    (eliminate K*K) i j = (1 : Mat m) i j := by
  have he := congrArg (fun M : Mat m => M i j)
    (nonsing_inv_mul (headMat K i) (near_unit (head_near hk i) hr))
  refine Eq.trans ?_ he
  simp only [Matrix.mul_apply]
  apply Finset.sum_congr rfl
  intro k _
  by_cases h : k ≤ i
  · simp only [eliminate,of_apply,headMat,ite_eq_left (And.intro h hj)]
  · rw [eliminate_lower hk hr (i:=i) (j:=k) (lt_of_not_ge h),head_inv_hi hk hr (lt_of_not_ge h),
      one_apply_ne (lt_of_not_ge h).ne,zero_mul,zero_mul]

theorem eliminate_upper (hk : nearId K ρ) (hr : ρ < 1) :
    (eliminate K*K).IsUpperTriangular := by
  intro i j h
  rw [eliminate_eq hk hr (show j < i from h).le,one_apply_ne (show j < i from h).ne']

theorem parity_product {P Q : Mat m} (hp : IsParity P) (hq : IsParity Q) :
    IsParity (P*Q : Mat m) := by
  intro i j hij
  rw [Matrix.mul_apply]
  apply Finset.sum_eq_zero
  intro k _
  by_cases he : i.val%2=k.val%2
  · rw [hq k j (fun h => hij (he.trans h)),mul_zero]
  · rw [hp i k he,zero_mul]

theorem leg_parity (hd : Width δ) (m : ℕ) : IsParity (legK δ m) :=
  fun _ _ => (leg_bounds hd).envelope.parity _ _

theorem leg_entry_decay (hd : Width δ) {i j : ℕ} (hij : i ≤ j) :
    |fourierK rawLeg δ i j| ≤ (176/175)*(1/4:ℝ)^(j-i) := by
  by_cases h : i%2=j%2
  · let r := (j-i)/2
    have he : j=i+2*r := by unfold r; omega
    rw [he,Nat.add_sub_cancel_left,pow_mul]
    exact ((leg_bounds hd).envelope.up i r).trans_eq (by norm_num; ring)
  rw [(leg_bounds hd).envelope.parity _ _ h,abs_zero]
  positivity

theorem upper_decay (hd : Width δ) {i j : Fin m} (hij : i ≤ j) :
    |(eliminate (legK δ m)*legK δ m) i j| ≤ 5/4*(1/4:ℝ)^(j.val-i.val) := by
  let T := eliminate (legK δ m)
  have ht : rowBound T (1+18/100/(1-18/100)) :=
    near_rows (eliminate_near (leg_near hd m) (by norm_num))
  rw [Matrix.mul_apply]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  calc
    _ ≤ ∑ k, |T i k| * (176/175*(1/4:ℝ)^(j.val-i.val)) := by
      apply Finset.sum_le_sum
      intro k _
      rw [abs_mul]
      by_cases h : k ≤ i
      · apply mul_le_mul_of_nonneg_left _ (abs_nonneg _)
        apply (leg_entry_decay hd (show k.val ≤ j.val by omega)).trans
        exact mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one (by norm_num)
          (by norm_num) (by omega)) (by norm_num)
      · have he : T i k = 0 := eliminate_lower (leg_near hd m) (by norm_num)
          (i:=i) (j:=k) (lt_of_not_ge h)
        change |T i k| * _ ≤ _
        rw [he,abs_zero,zero_mul,zero_mul]
    _ ≤ _ := by
      rw [← Finset.sum_mul,← mul_assoc]
      gcongr
      linarith only [ht i]

end Img.Proofs
