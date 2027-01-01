import ImgProofs.Elimination
import ImgProofs.Schur
import ImgProofs.FourierCoeffs

noncomputable section
namespace Img.Proofs
open Matrix Real
variable {n i j : ℕ} {δ : ℝ}

theorem root_ratio {c t : ℝ} (hc : 0 < c) (ht : 0 ≤ t) (h : c/4 ≤ t^2) (hi : i ≤ j) :
    rootS c j / rootS c i ≤ t^(j-i) := by
  apply le_of_sq_le_sq _ (by positivity)
  rw [div_pow,root_sq hc,root_sq hc,← pow_mul,mul_comm (j-i),pow_mul,
    div_le_iff₀ (scale_pos hc i),mul_comm]
  exact scale_geom hc h hi

theorem root_geometric (hd : Width δ) (hi : i ≤ j) :
    rootS δ j / rootS δ i ≤ (1/4:ℝ)^(j-i) :=
  root_ratio hd.1 (by norm_num) (by linarith [hd.2]) hi

theorem root_anti (hd : Width δ) (hi : i ≤ j) : rootS δ j ≤ rootS δ i :=
  (div_le_one (root_pos hd.1 i)).mp
    ((root_geometric hd hi).trans (pow_le_one₀ (by norm_num) (by norm_num)))

theorem jump_eq (hd : Width δ) (i j : ℕ) : shiftedD δ i j = rootS δ j / rootS δ i := by
  rw [shiftedD,sqrt_div (scale_pos hd.1 _).le]; rfl

def slitL (n : ℕ) (δ : ℝ) : Mat n := Matrix.of fun i j =>
  legΛ i * (eliminate (legK δ n))⁻¹ i j * (rootS δ i / rootS δ j)
def slitU (n : ℕ) (δ : ℝ) : Mat n := Matrix.of fun i j =>
  (eliminate (legK δ n)*legK δ n) i j * (chebΛ j / chebΛ i) * (rootS δ j / rootS δ i)

theorem elimination_unit (hd : Width δ) (n : ℕ) : IsUnit (eliminate (legK δ n)).det :=
  near_unit (eliminate_near (leg_near hd n) (by norm_num)) (by norm_num)

theorem slit_factor (hd : Width δ) (n : ℕ) : pupilB n δ =
    slitL n δ * diagonal (fun i : Fin n => scale δ i * chebΛ i) * slitU n δ := by
  let T := eliminate (legK δ n)
  ext i j
  rw [pupil_entry hd,pupilEntry]
  have he : fourierK rawLeg δ i j = (T⁻¹ * (T*legK δ n)) i j := by
    rw [← mul_assoc,nonsing_inv_mul T (elimination_unit hd n),one_mul]; rfl
  rw [he,Matrix.mul_apply,Matrix.mul_apply,Finset.mul_sum,Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro k _
  rw [mul_diagonal,slitL,slitU,of_apply,of_apply,← root_sq hd.1]
  have hp := root_pos hd.1 k.val
  have hq : 0 < chebΛ k := lt_of_lt_of_le zero_lt_one (chebΛ_bounds k).1
  unfold T
  field_simp

theorem slit_left (hd : Width δ) (n : ℕ) : sqOpBound (slitL n δ) 64 := by
  have hn := eliminate_near (leg_near hd n) (by norm_num)
  have hb := inverse_rows hn (by norm_num) (inv_pair (elimination_unit hd n))
  have ht : ((eliminate (legK δ n))⁻¹).IsLowerTriangular := by
    let _ := invertibleOfIsUnitDet _ (elimination_unit hd n)
    exact blockTriangular_inv_of_blockTriangular (eliminate_lower (leg_near hd n) (by norm_num))
  rw [show (64:ℝ)=8^2 by norm_num]
  apply schur_geo (show (0:ℝ) ≤ 3 by norm_num) (show (0:ℝ) ≤ 1/4 by norm_num)
    (by norm_num) 0 _ (by norm_num)
  intro i j h
  have hij : j ≤ i := by
    by_contra! he
    simp [slitL,ht (i:=i) (j:=j) he] at h
  refine ⟨Nat.zero_le _,?_⟩
  have hl := legΛ_bounds i
  have hi := root_pos hd.1 i.val
  have hj := root_pos hd.1 j.val
  rw [slitL,of_apply,abs_mul,abs_mul,abs_of_pos (by linarith : 0 < legΛ i),
    abs_of_pos (by positivity : 0 < rootS δ i / rootS δ j),Nat.sub_eq_zero_of_le
      (show j.val ≤ i.val from hij),Nat.add_zero]
  refine mul_le_mul ?_ (root_geometric hd hij) (by positivity) (by norm_num)
  exact (mul_le_mul hl.2 (row_entry hb i j) (abs_nonneg _) (by norm_num)).trans (by norm_num)

theorem slit_upper_tri (hd : Width δ) (n : ℕ) : (slitU n δ).IsUpperTriangular := by
  intro i j h
  rw [slitU,of_apply,eliminate_upper (leg_near hd n) (by norm_num) (i:=i) (j:=j) h]
  ring

theorem slit_upper_diag (hd : Width δ) (i : Fin n) : slitU n δ i i = 1 := by
  have hp : 0 < chebΛ i := lt_of_lt_of_le zero_lt_one (chebΛ_bounds i).1
  rw [slitU,of_apply,eliminate_eq (leg_near hd n) (by norm_num) le_rfl,
    one_apply_eq,div_self hp.ne',div_self (root_pos hd.1 _).ne',one_mul,one_mul]

theorem slit_upper_decay (hd : Width δ) {i j : Fin n} (hij : i ≤ j) :
    |slitU n δ i j| ≤ 2*(1/4:ℝ)^(j.val-i.val) * (rootS δ j/rootS δ i) := by
  have hi := root_pos hd.1 i.val
  have hj := root_pos hd.1 j.val
  obtain ⟨ha,hb⟩ := chebΛ_bounds i
  obtain ⟨hx,hy⟩ := chebΛ_bounds j
  rw [slitU,of_apply,abs_mul,abs_mul,
    abs_of_pos (div_pos (by linarith : 0 < chebΛ j) (by linarith : 0 < chebΛ i)),
    abs_of_pos (div_pos hj hi)]
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  have hz := (div_le_self (by linarith : 0 ≤ chebΛ j) ha).trans hy
  exact (mul_le_mul (upper_decay hd hij) hz (by apply div_nonneg <;> linarith)
    (by positivity)).trans (by linarith [show 0 ≤ (1/4:ℝ)^(j.val-i.val) by positivity])

theorem slit_right (hd : Width δ) (n : ℕ) : sqOpBound (slitU n δ) 4 ∧ sqOpFloor (slitU n δ) 4 := by
  apply schur_close
  apply schur_geo (show (0:ℝ) ≤ 2 by norm_num) (show (0:ℝ) ≤ 1/16 by norm_num)
    (by norm_num) 1 _ (by norm_num)
  intro i j h
  have hij : i < j := by
    rcases lt_trichotomy i j with h'|rfl|h'
    · exact h'
    · simp [slit_upper_diag hd] at h
    · simp [slit_upper_tri hd n (i:=i) (j:=j) h',one_apply,h'.ne'] at h
  refine ⟨by omega,?_⟩
  rw [Matrix.sub_apply,one_apply_ne hij.ne,sub_zero,Nat.sub_eq_zero_of_le
    (show i.val ≤ j.val from hij.le),zero_add]
  exact (slit_upper_decay hd hij.le).trans ((mul_le_mul_of_nonneg_left
    (root_geometric hd hij.le) (by positivity)).trans_eq (by
      rw [mul_assoc,← mul_pow]; norm_num))

theorem slit_fast (hd : Width δ) (n : ℕ) : FastUpper δ 64 (slitU n δ) := by
  refine ⟨slit_upper_tri hd n,?_,?_⟩
  · intro i j h
    have hp := leg_parity hd n
    have ht := eliminate_parity (leg_near hd n) (by norm_num) hp
    rw [slitU,of_apply,parity_product ht hp i j h]
    ring
  intro i j h
  rw [jump_eq hd,mul_right_comm]
  have := root_pos hd.1 i.val
  have := root_pos hd.1 j.val
  apply (slit_upper_decay hd h).trans
  gcongr <;> norm_num

theorem pupil_lu (hd : Width δ) (n : ℕ) : Nonempty (PupilLU n δ 64) := by
  obtain ⟨hu,hf⟩ := slit_right hd n
  refine ⟨⟨slitL n δ,slitU n δ,fun i => chebΛ i,slit_factor hd n,?_,slit_left hd n,
    fun v => (hu v).trans ?_,fun v => (hf v).trans ?_,slit_fast hd n⟩⟩
  · intro i
    obtain ⟨h1,h2⟩ := chebΛ_bounds i
    nlinarith
  · exact mul_le_mul_of_nonneg_right (by norm_num) (lenSq_nn _)
  · exact mul_le_mul_of_nonneg_right (by norm_num) (lenSq_nn _)

theorem pupil_inputs : PupilInputs := ⟨64,by norm_num,fun _ h => pupil_lu h⟩

end Img.Proofs
