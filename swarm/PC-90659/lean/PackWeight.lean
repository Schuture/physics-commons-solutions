import NormalForm
/- Packing in a ball at one scale. A logarithmic cost in the dimension suffices
   in the pressure proof. Use unnormalized Gaussian densities as in (U12). -/
open Finset MeasureTheory
open scoped RealInnerProductSpace
namespace MatrixMoment
noncomputable section
set_option maxHeartbeats 2000000
variable {d m : ℕ}

theorem wt_pair (x v : Space d) {K : ℝ} (hv : ‖v‖^2/2 ≤ K) :
    2 * Real.exp (-K) * wt x ≤ wt (x+v) + wt (x+ -v) := by
  let a := -(‖x‖^2)/2 - ‖v‖^2/2
  have h : 2 ≤ Real.exp (-⟪x,v⟫) + Real.exp ⟪x,v⟫ := by
    linarith only [Real.add_one_le_exp ⟪x,v⟫,Real.add_one_le_exp (-⟪x,v⟫)]
  have he : wt (x+v) + wt (x+ -v) = Real.exp a *
      (Real.exp (-⟪x,v⟫) + Real.exp ⟪x,v⟫) := by
    unfold wt a
    rw [←sub_eq_add_neg,norm_add_sq_real,norm_sub_sq_real,mul_add,←Real.exp_add,←Real.exp_add]
    congr 2 <;> ring
  rw [he,mul_comm (Real.exp a)]
  rw [mul_assoc]
  apply mul_le_mul h _ (by unfold wt; positivity) (by positivity)
  unfold a wt
  rw [←Real.exp_add]
  exact Real.exp_le_exp.mpr (by linarith only [hv])

def shifted (B : Set (Space d)) (v x : Space d) : ℝ :=
  B.indicator (fun y => wt (y+v)) x

lemma shifted_int {B : Set (Space d)} (hb : MeasurableSet B) (v : Space d) :
    Integrable (shifted B v) :=
  ((weighted_one d).comp_add_right v).indicator hb

lemma sum_shifted {B : Set (Space d)} (hb : MeasurableSet B) (v : Fin m → Space d)
    (hd : ∀ x i j, x - v i ∈ B → x - v j ∈ B → i=j) :
    (∑ i, ∫ x, shifted B (v i) x) ≤ ∫ x : Space d, wt x := by
  classical
  have eq (i : Fin m) : (∫ x, shifted B (v i) x) =
      ∫ x, shifted B (v i) (x-v i) := (integral_sub_right_eq_self _ (v i)).symm
  simp_rw [eq]
  have hi (i : Fin m) (_ : i ∈ univ) :
      Integrable (fun x => shifted B (v i) (x-v i)) :=
    (shifted_int hb _).comp_sub_right (v i)
  rw [←integral_finsetSum univ hi]
  apply integral_mono (integrable_finsetSum univ hi) (weighted_one d)
  intro x
  change (∑ i, shifted B (v i) (x-v i)) ≤ wt x
  by_cases ha : ∃ i, x-v i ∈ B
  · obtain ⟨i,hi⟩ := ha
    rw [sum_eq_single i]
    · simp [shifted,hi]
    · intro j _ hne
      exact Set.indicator_of_notMem (fun h => hne (hd x j i h hi)) _
    · simp
  · push Not at ha
    simp only [shifted,Set.indicator_of_notMem (ha _),sum_const_zero]
    exact (Real.exp_pos _).le

lemma pack_translates {B : Set (Space d)} (hb : MeasurableSet B) (v : Fin m → Space d)
    (hd : ∀ x i j, x - v i ∈ B → x - v j ∈ B → i=j) (K : ℝ)
    (hk : ∀ i, ‖v i‖^2/2 ≤ K) :
    (m:ℝ)*Real.exp (-K)*(∫ x, B.indicator wt x) ≤ ∫ x : Space d, wt x := by
  have hd' : ∀ x i j, x - -v i ∈ B → x - -v j ∈ B → i=j := by
    intro x i j hi hj
    apply hd (x+v i+v j)
    · convert hj using 1 <;> abel
    · convert hi using 1 <;> abel
  have h1 := sum_shifted hb v hd
  have h2 := sum_shifted hb (fun i => -v i) hd'
  have step (i : Fin m) : 2 * Real.exp (-K) * (∫ x, B.indicator wt x) ≤
      (∫ x, shifted B (v i) x) + ∫ x, shifted B (-v i) x := by
    rw [←integral_add (shifted_int hb _) (shifted_int hb _),←integral_const_mul]
    refine integral_mono (((weighted_one d).indicator hb).const_mul _)
      ((shifted_int hb _).add (shifted_int hb _)) ?_
    intro x
    by_cases h : x ∈ B
    · simpa only [Pi.add_apply,shifted,Set.indicator_of_mem h] using wt_pair x (v i) (hk i)
    · simp [shifted,h]
  have h := sum_le_sum (s:=univ) (fun i _ => step i)
  rw [sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul,Finset.sum_add_distrib] at h
  linarith only [h,h1,h2]


/-- A separated family of functionals inside a ball of radius 2r.
    The convex body B of Gaussian mass at least a half is only required to
    lie in the displayed slabs. -/
theorem local_packing {B : Set (Space d)} (hb : MeasurableSet B)
    (hm : (∫ x : Space d, wt x) ≤ 2 * ∫ x, B.indicator wt x)
    (t : Fin m → Space d) {r M : ℝ} (hr : 0<r) (hM : 0<M) (z : Space d)
    (ht : ∀ i, ‖t i-z‖ ≤ 2*r) (hs : ∀ i j, i≠j → r ≤ ‖t i-t j‖)
    (hp : ∀ x ∈ B, ∀ i, |⟪x,t i⟫| ≤ 2*M) :
    (m:ℝ) ≤ 2*Real.exp (162*(M/r)^2) := by
  let a := 9*M/r^2
  let v := fun i => a • (t i-z)
  have ha : 0<a := by unfold a; positivity
  have hd (x : Space d) (i j : Fin m) (hi : x - v i ∈ B) (hj : x - v j ∈ B) : i=j := by
    by_contra hne
    have b (y : Space d) (hy : y ∈ B) : |⟪y,t i-t j⟫| ≤ 4*M := by
      rw [inner_sub_right]
      exact (abs_sub _ _).trans (by linarith only [hp y hy i, hp y hy j])
    have hl : |⟪(x-v j)-(x-v i),t i-t j⟫| ≤ 8*M := by
      rw [inner_sub_left]
      exact (abs_sub _ _).trans (by linarith only [b _ hi, b _ hj])
    have he : x-v j-(x-v i)=a • (t i-t j) := by
      unfold v
      rw [smul_sub,smul_sub,smul_sub]; abel
    rw [he,real_inner_smul_left,real_inner_self_eq_norm_sq] at hl
    have hg : a*r^2 ≤ a*‖t i-t j‖^2 :=
      mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hr.le (hs i j hne) _) ha.le
    have he' : a*r^2=9*M := div_mul_cancel₀ _ (by positivity)
    linarith only [hl,le_abs_self (a*‖t i-t j‖^2),hg,he',hM]
  have hk (i : Fin m) : ‖v i‖^2/2 ≤ 162*(M/r)^2 := by
    unfold v
    rw [norm_smul,Real.norm_of_nonneg ha.le]
    calc
      _ ≤ (a*(2*r))^2/2 := by gcongr; exact ht i
      _ = _ := by unfold a; field_simp; ring
  have h := (pack_translates hb v hd _ hk).trans hm
  have h0 : 0 < ∫ x : Space d, wt x := by
    apply (integral_pos_iff_support_of_nonneg (fun x => (Real.exp_pos _).le)
      (weighted_one d)).mpr
    have he : Function.support (wt (d:=d)) = Set.univ :=
      Set.eq_univ_of_forall (fun _ => (Real.exp_pos _).ne')
    change 0 < volume (Function.support (wt (d:=d)))
    rw [he]
    exact isOpen_univ.measure_pos volume Set.univ_nonempty
  have hb0 : 0 < ∫ x, B.indicator wt x := by linarith
  have h' := le_of_mul_le_mul_right h hb0
  rw [Real.exp_neg,←div_eq_mul_inv] at h'
  exact (div_le_iff₀ (Real.exp_pos _)).mp h'
end
end MatrixMoment
#print axioms MatrixMoment.local_packing

