import ImgDefs.ProductMoments
import ImgProofs.MomentLimit

noncomputable section
namespace Img.Proofs
open Real Filter Topology MeasureTheory
attribute [local instance] arcsine_prob
variable {m : ℕ} {δ C : ℝ} {i : Fin m} {e f : ℕ → ℝ}

theorem sharp_row_action (N : ℕ) (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f)
    {z : Vec m} (hz : ∀ j, |z j| ≤ 1) :
    |dot (rowMatrix N δ i e f) z - z i| < 7/10 := by
  have h := signal_weight hd hz
  have h1 := row_correction N hd ha hb (fun n _ => h n)
  have h2 := leading_correction hd ha hb h (signal_zero _ _)
  rw [signal_slot,mul_div_cancel₀ _ (scale_pos hd.1 _).ne'] at h2
  rw [← row_apply]
  exact (abs_sub_le _ (mixEval δ i e f (0,0) (rowSignal δ z)) _).trans_lt
    ((add_le_add h1 h2).trans_lt (by norm_num))

theorem tight_rows (N : ℕ) (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f) :
    ∑ j, |rowMatrix N δ i e f j - (if i=j then 1 else 0)| < 7/10 := by
  let g := rowMatrix N δ i e f
  let a := fun j => g j - (if i=j then 1 else 0)
  let z := fun j => if 0 ≤ a j then (1:ℝ) else -1
  have he (j) : |a j| = a j*z j := by
    unfold z
    split
    · next h => rw [abs_of_nonneg h,mul_one]
    · next h => rw [abs_of_neg (lt_of_not_ge h),mul_neg_one]
  change ∑ j, |a j| < _
  simp only [he]
  change dot a z < _
  have hv : dot a z = dot g z - z i := by
    simp [dot,a,sub_mul,Finset.sum_sub_distrib,ite_mul]
  rw [hv]
  exact (le_abs_self _).trans_lt (sharp_row_action N hd ha hb (z:=z)
    (by intro j; unfold z; split <;> norm_num))

theorem offset_basis (δ : ℝ) (n : ℕ) :
    arcMean (chebT n) = atomAt δ 0 n := by
  by_cases hn : n = 0
  · subst n
    simp [arcMean,cheb_zero,atomAt,slotWeight,scale,halfUp]
  simp [arc_T (Nat.pos_of_ne_zero hn),atomAt,hn]

theorem offset_integral (δ : ℝ) (N : ℕ) (i : Fin m) (a b : ℕ → ℝ) :
    arcMean (fun u => rowEval N δ i a b (fun n => chebT n u)) = rowOffset N δ i a b := by
  unfold rowOffset rowEval
  rw [arc_sum (combo N)
    (fun p u => mixEval δ i a b p (fun n => chebT n u)) (fun p =>
      continuous_const.mul ((cheb_cont _).add (cheb_cont _)))]
  refine Finset.sum_congr rfl fun p _ => ?_
  unfold mixEval
  rw [arc_mul _ (fun u => chebT (freqSum i p) u + chebT (freqDiff i p) u),
    arc_add (cheb_cont _) (cheb_cont _),offset_basis δ,offset_basis δ]

def partialResponse (H : RotatedModes m δ C) (i : Fin m) (N : ℕ) (u : ℝ) :=
  scale δ (mode i) * gamma i *
    (cutWave N δ (degree i/2) (H.e (degree i/2)) u * cutWave N δ (mode i) (H.e (mode i)) u)

theorem moment_converges (hd : Width δ) (H : RotatedModes m δ C) (i : Fin m) (j : ℕ) :
    Tendsto (fun N => arcMean (fun u => chebC j u * partialResponse H i N u))
      atTop (𝓝 (productMoment δ H.ell H.h i j)) := by
  let a := degree i/2
  let b := mode i
  let W (l N : ℕ) := cutWave N δ l (H.e l)
  have hW (l N) : Continuous (W l N) :=
    continuous_finsetSum _ (fun _ _ => continuous_const.mul (cheb_cont _))
  have ha : a ≤ halfUp m := (lower_mode i).trans (mode_le i)
  have hb : b ≤ halfUp m := mode_le i
  let f (N) (u : ℝ) := scale δ b * gamma i * (W a N u * W b N u)
  have hf (N) : Continuous (f N) := continuous_const.mul ((hW _ _).mul (hW _ _))
  have hc (N) (u : ℝ) : |f N u| ≤ |scale δ b * gamma i| *(11/5*(11/5)) := by
    unfold f
    rw [abs_mul,abs_mul (W a N u)]
    exact mul_le_mul_of_nonneg_left (mul_le_mul (cut_bound hd (H.coeff a ha) u N)
      (cut_bound hd (H.coeff b hb) u N) (abs_nonneg _) (by norm_num)) (abs_nonneg _)
  have ht (u : Point) : Tendsto (fun N => f N u.val) atTop (𝓝 (idealPort δ H.ell (H.h u) i)) := by
    have h (l) (hl : l ≤ halfUp m) :
        Tendsto (fun N => W l N u.val) atTop (𝓝 (H.ell l * H.h u l)) :=
      (H.expansion l hl u).tendsto_sum_nat.comp (tendsto_add_atTop_nat 1)
    rw [show idealPort δ H.ell (H.h u) i = scale δ b * gamma i *
      ((H.ell a * H.h u a)*(H.ell b * H.h u b)) by unfold idealPort gain a b; ring]
    exact tendsto_const_nhds.mul ((h a ha).mul (h b hb))
  unfold productMoment arcMean
  refine tendsto_integral_of_dominated_convergence
    (fun _ => 3/2 * (|scale δ b * gamma i| *(11/5*(11/5))))
    (fun N => (arc_int ((chebC_cont j).mul (hf N))).aestronglyMeasurable)
    (integrable_const _) ?_ ?_
  · intro N
    filter_upwards with u
    rw [Real.norm_eq_abs,abs_mul]
    exact mul_le_mul (chebC_abs _ _) (hc N _) (abs_nonneg _) (by norm_num)
  filter_upwards with u
  exact tendsto_const_nhds.mul (ht u)

theorem product_limits (hd : Width δ) (H : RotatedModes m δ C) (i j : Fin m) :
    Tendsto (fun N => rowMatrix N δ i (H.e (degree i/2)) (H.e (mode i)) j)
        atTop (𝓝 (productMatrix m δ H.ell H.h i j)) := by
  apply ((moment_converges hd H i (degree j)).const_mul (√2/scale δ (mode j))).congr'
  filter_upwards with N
  simpa only [extractSlot,row_product,partialResponse] using
    extract_row δ N i j (H.e (degree i/2)) (H.e (mode i))

theorem offset_limit (hd : Width δ) (H : RotatedModes m δ C) (i : Fin m) :
    Tendsto (fun N => rowOffset N δ i (H.e (degree i/2)) (H.e (mode i)))
        atTop (𝓝 (productOffset m δ H.ell H.h i)) := by
  apply (moment_converges hd H i 0).congr'
  filter_upwards with N
  simpa only [chebC,ite_true,one_mul,row_product,partialResponse] using
    offset_integral δ N i (H.e (degree i/2)) (H.e (mode i))

end Img.Proofs
