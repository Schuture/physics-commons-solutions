import ImgProofs.Inverse
import ImgProofs.MatrixNorm
import ImgProofs.GeometricRows

noncomputable section
namespace Img.Proofs
open Matrix
variable {m : ℕ} {δ ρ a b : ℝ} {A B : Mat m}

theorem near_unit (h : nearId A ρ) (hρ : ρ < 1) : IsUnit A.det :=
  A.isUnit_iff_isUnit_det.mp (mulVec_injective_iff_isUnit.mp (near_injective h hρ))

theorem inv_pair (h : IsUnit A.det) : inversePair A (A⁻¹ : Mat m) := by
  constructor <;> intro x
  · change A⁻¹ *ᵥ (A *ᵥ x) = x
    rw [mulVec_mulVec,nonsing_inv_mul A h,one_mulVec]
  · change A *ᵥ (A⁻¹ *ᵥ x) = x
    rw [mulVec_mulVec,mul_nonsing_inv A h,one_mulVec]

theorem row_entry (h : rowBound A ρ) (i j : Fin m) : |A i j| ≤ ρ :=
  (Finset.single_le_sum (f:=fun k => |A i k|) (fun _ _ => abs_nonneg _)
    (Finset.mem_univ j)).trans (h i)

theorem row_id (m : ℕ) : rowBound (1 : Mat m) 1 := by intro i; simp [one_apply,apply_ite abs]

theorem near_off (h : nearId A ρ) : rowBound (A-1 : Mat m) ρ := by
  intro i
  simpa only [Matrix.sub_apply,one_apply] using h i

theorem near_rows (h : nearId A ρ) : rowBound A (1+ρ) := by
  intro i
  apply le_trans _ (add_le_add (row_id m i) (near_off h i))
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_le_sum fun j _ => by
    rw [Matrix.sub_apply]
    simpa only [sub_zero,add_comm] using abs_sub_le (A i j) ((1 : Mat m) i j) 0

theorem row_mul (ha : rowBound A a) (hb : rowBound B b) (hp : 0 ≤ b) :
    rowBound (A*B : Mat m) (a*b) := by
  intro i
  calc
    _ ≤ ∑ j, ∑ k, |A i k| * |B k j| := by
      apply Finset.sum_le_sum
      intro j _
      rw [Matrix.mul_apply]
      simpa only [abs_mul] using Finset.abs_sum_le_sum_abs (fun k => A i k * B k j) Finset.univ
    _ ≤ _ := by
      rw [Finset.sum_comm]
      simp only [← Finset.mul_sum]
      exact (Finset.sum_le_sum fun k _ => mul_le_mul_of_nonneg_left (hb k) (abs_nonneg _)).trans
        (by rw [← Finset.sum_mul]; exact mul_le_mul_of_nonneg_right (ha i) hp)

theorem near_inv (h : nearId A ρ) (hρ : ρ < 1) :
    nearId (A⁻¹ : Mat m) (ρ/(1-ρ)) := by
  have hinv : rowBound (A⁻¹ : Mat m) (1/(1-ρ)) := inverse_rows h hρ (inv_pair (near_unit h hρ))
  have he := row_mul (near_off h) hinv (one_div_nonneg.mpr (by linarith))
  rw [Matrix.sub_mul,mul_nonsing_inv _ (near_unit h hρ),one_mul,mul_one_div] at he
  intro i
  simpa only [Matrix.sub_apply,one_apply,abs_sub_comm (ite _ _ _ : ℝ)] using he i

theorem KernelEnvelope.flip {K : Moments} (H : KernelEnvelope K a b) :
    KernelEnvelope (fun i j => K j i) b a := by
  constructor
  · intro i j h; exact H.parity j i (Ne.symm h)
  · intro i; simpa only [mul_comm b a] using H.diag i
  · intro i r; simpa only [mul_comm b a] using H.down i r
  · intro i r; simpa only [mul_comm b a] using H.up i r

theorem KernelEnvelope.near {K : Moments} (H : KernelEnvelope K a b)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hs : a*b < 1) (hu : a < 1) (hd : b < 1)
    (hr : offMass a b 1 ≤ ρ) (v : Fin m → ℕ) (hv : Function.Injective v) :
    nearId (Matrix.of fun i j => K (v i) (v j) : Mat m) ρ := by
  intro i
  have he := H.weighted ha hb hs le_rfl (by simpa) (by simpa) Finset.univ v hv (v i)
  simpa only [of_apply,spread,one_pow,mul_one,hv.eq_iff] using he.trans hr

def legK (δ : ℝ) (n : ℕ) : Mat n := Matrix.of fun i j => fourierK rawLeg δ i j
def camK (c : ℝ) (n : ℕ) : Mat n := Matrix.of fun i j => fourierK rawCheb c (i.val+1) (j.val+1)

theorem leg_near (hd : Width δ) (m : ℕ) : nearId (legK δ m) (18/100) :=
  (leg_bounds hd).envelope.near (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num [offMass]) _ Fin.val_injective

theorem leg_near_t (hd : Width δ) (m : ℕ) : nearId (legK δ m)ᵀ (18/100) :=
  (leg_bounds hd).envelope.flip.near (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num [offMass]) _ Fin.val_injective

theorem cam_near (hp : 0 < δ) (hw : δ ≤ 1/2) (m : ℕ) : nearId (camK δ m) (494/1000) :=
  (cheb_bounds hp hw).envelope.near (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num [offMass]) (fun i : Fin m => i.val+1)
    (by intro x y h; exact Fin.ext (Nat.add_right_cancel h))

end Img.Proofs
