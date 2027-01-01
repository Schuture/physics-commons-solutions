import ImgProofs.DualRow

noncomputable section
namespace Img.Proofs
open Matrix Real
variable {k : ℕ} {δ : ℝ} {j : Fin (k+1)}

def columnNorm (δ : ℝ) (j : ℕ) := rootS δ j * (chebΛ j)^2

theorem columnNorm_pos (hd : Width δ) (j : ℕ) : 0 < columnNorm δ j := by
  have := root_pos hd.1 j
  have := zero_lt_one.trans_le (chebΛ_bounds j).1
  unfold columnNorm; positivity

namespace DualRow
variable (D : DualRow δ j)

def b (i : Fin (k+1)) := D.v i * (rootS δ i*legΛ i) * columnNorm δ j
def w (l : Fin (k+1)) := D.z l * (rootS δ l*chebΛ l) * columnNorm δ j * scale δ j

def projection (l : ℕ) := ∑ i, D.b i * fourierK rawLeg δ i l
def mass := ∑ i, |D.b i|

theorem b_mass : 0 ≤ D.mass := Finset.sum_nonneg fun _ _ => abs_nonneg _
theorem b_le (i) : |D.b i| ≤ D.mass :=
  Finset.single_le_sum (f:=fun i => |D.b i|) (fun _ _ => abs_nonneg _) (Finset.mem_univ i)

theorem b_parity : onlyParity D.b j := by
  intro i hi
  simp [b,D.parity i hi]

theorem projection_eq (l : ℕ) :
    D.projection l * (rootS δ l * chebΛ l) =
      (∑ i, D.v i * pupilEntry δ i l) * columnNorm δ j := by
  rw [projection,Finset.sum_mul,Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  unfold b pupilEntry
  ring

theorem projection_le (hd : Width δ) {l : Fin (k+1)} (hl : l ≤ j) :
    D.projection l = if j=l then 1 else 0 := by
  have hp := root_pos hd.1 l.val
  have hq := zero_lt_one.trans_le (chebΛ_bounds l).1
  apply mul_right_cancel₀ (mul_pos hp hq).ne'
  rw [projection_eq]
  have he : (∑ i, D.v i * pupilEntry δ i l) = (D.v ᵥ* pupilB (k+1) δ) l := by
    simp only [vecMul,dotProduct,pupil_entry hd]
  rw [he,D.columns l hl]
  split
  · next h =>
    subst j
    unfold columnNorm
    field_simp
  · simp

theorem projection_parity (l : ℕ) (hd : Width δ) (hl : j.val%2 ≠ l%2) :
    D.projection l = 0 := by
  apply Finset.sum_eq_zero
  intro i _
  by_cases he : i.val%2=j.val%2
  · rw [(leg_bounds hd).envelope.parity _ _ (by omega),mul_zero]
  · rw [D.b_parity i he,zero_mul]

theorem w_high {l : Fin (k+1)} (hl : j < l) : D.w l = 0 := by simp [w,D.supported _ hl]

theorem kw_v (hd : Width δ) (i : Fin (k+1)) :
    (legK δ (k+1) *ᵥ D.w) i * (rootS δ i*legΛ i) =
      D.v i * columnNorm δ j * scale δ j := by
  rw [D.span_eq,mulVec,dotProduct,mulVec,dotProduct,Finset.sum_mul,Finset.sum_mul,Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro l _
  rw [pupil_entry hd,w,pupilEntry,legK,of_apply]
  ring

theorem kw_b (hd : Width δ) (i : Fin (k+1)) :
    (legK δ (k+1) *ᵥ D.w) i * (scale δ i * legΛ i^2) = D.b i * scale δ j := by
  rw [← root_sq hd.1,← mul_pow,sq,← mul_assoc,kw_v _ hd,b]; ring

theorem w_bound (hd : Width δ) (i : Fin (k+1)) :
    |D.w i| ≤ D.mass / (1-18/100) := by
  refine near_lower (head_near (leg_near hd _) j) (by norm_num) D.w ?_ i
  intro l
  by_cases h : l ≤ j
  · have he : act (headMat (legK δ _) j) D.w l = (legK δ (k+1) *ᵥ D.w) l := by
      change (∑ i, headMat (legK δ _) j l i * D.w i) = _
      rw [mulVec,dotProduct]
      apply Finset.sum_congr rfl
      intro r _
      by_cases hr : r ≤ j
      · simp [headMat,h,hr]
      · rw [D.w_high (lt_of_not_ge hr),mul_zero,mul_zero]
    rw [he]
    have hp := scale_pos hd.1 l.val
    have hq := scale_pos hd.1 j.val
    have hl := (legΛ_bounds l).1
    have hb : 0 < legΛ l := by linarith
    apply le_of_mul_le_mul_right _ (show 0 < scale δ l * legΛ l ^ 2 by positivity)
    rw [← abs_of_pos (by positivity : 0 < scale δ l * legΛ l^2),← abs_mul,kw_b _ hd,
      abs_mul,abs_of_pos hq,abs_of_pos (by positivity : 0 < scale δ l * legΛ l^2)]
    apply mul_le_mul (D.b_le l) _ hq.le D.b_mass
    have ha := root_anti hd (show l.val ≤ j.val from h)
    have hs := pow_le_pow_left₀ (root_pos hd.1 _).le ha 2
    rw [root_sq hd.1,root_sq hd.1] at hs
    exact hs.trans (le_mul_of_one_le_right hp.le (one_le_pow₀ hl))
  · have he : act (headMat (legK δ _) j) D.w l = D.w l := by
      simp [act,dot,headMat,h,one_apply,ite_mul]
    rw [he,D.w_high (lt_of_not_ge h),abs_zero]
    exact D.b_mass

theorem kw_high (hd : Width δ) {i : Fin (k+1)} (h : j < i) :
    |(legK δ (k+1) *ᵥ D.w) i| ≤ 9/40 * D.mass := by
  have hb := (abs_dot_row ((legK δ (k+1)-1 : Mat (k+1)) i) D.w (D.w_bound hd)).trans
    (mul_le_mul_of_nonneg_right (near_off (leg_near hd _) i)
      (div_nonneg D.b_mass (by norm_num)))
  change |((legK δ (k+1)-1) *ᵥ D.w) i| ≤ _ at hb
  rw [sub_mulVec,one_mulVec,Pi.sub_apply,D.w_high h,sub_zero] at hb
  norm_num at hb
  linarith only [D.b_mass,hb]

end DualRow
end Img.Proofs
