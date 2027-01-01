import ImgProofs.MomentEval

noncomputable section
namespace Img.Proofs
open Real Filter Topology MeasureTheory
attribute [local instance] arcsine_prob
variable {m : ℕ} {δ : ℝ}

theorem extract_limit (δ : ℝ) (j : Fin m) (f : ℕ → ℝ → ℝ) (g : ℝ → ℝ)
    (hc : ∀ N, Continuous (f N)) {b : ℝ} (hb : ∀ N u, |f N u| ≤ b)
    (ht : ∀ u : Point, Tendsto (fun N => f N u.val) atTop (𝓝 (g u.val))) :
    Tendsto (fun N => extractSlot δ j (f N)) atTop (𝓝 (extractSlot δ j g)) := by
  unfold extractSlot arcMean
  refine tendsto_const_nhds.mul (tendsto_integral_of_dominated_convergence
    (fun _ => 3/2*b) (fun N => (arc_int ((chebC_cont (degree j)).mul (hc N))).aestronglyMeasurable)
    (integrable_const _) ?_ ?_)
  · intro N
    filter_upwards with u
    rw [Real.norm_eq_abs,abs_mul]
    exact mul_le_mul (chebC_abs _ _) (hb N _) (abs_nonneg _) (by norm_num)
  filter_upwards with u
  exact tendsto_const_nhds.mul (ht u)

def exactRows (S : BalancedSignals m δ) : Square m :=
  fun i j => extractSlot δ j (signal (S.L i) δ)

def approxRows (S : BalancedSignals m δ) (N : ℕ) : Square m :=
  fun i => rowMatrix N δ i (S.N.e (degree i/2)) (S.N.e (mode i))

theorem rows_limit (hd : Width δ) (S : BalancedSignals m δ) (i j : Fin m) :
    Tendsto (fun N => approxRows S N i j) atTop (𝓝 (exactRows S i j)) := by
  let a := degree i/2
  let b := mode i
  let W (l N : ℕ) := cutWave N δ l (S.N.e l)
  have hW (l N) : Continuous (W l N) :=
    continuous_finsetSum _ (fun _ _ => continuous_const.mul (cheb_cont _))
  have ha : a ≤ halfUp m := (lower_mode i).trans (mode_le i)
  have hb : b ≤ halfUp m := mode_le i
  let f (N) (u : ℝ) := scale δ b * gamma i * (W a N u * W b N u)
  have hf (N) : Continuous (f N) := continuous_const.mul ((hW _ _).mul (hW _ _))
  have hc (N) (u : ℝ) : |f N u| ≤ |scale δ b * gamma i| *(11/5*(11/5)) := by
    unfold f
    rw [abs_mul,abs_mul (W a N u)]
    exact mul_le_mul_of_nonneg_left (mul_le_mul (cut_bound hd (S.N.coeff a ha) u N)
      (cut_bound hd (S.N.coeff b hb) u N) (abs_nonneg _) (by norm_num)) (abs_nonneg _)
  have ht (u : Point) : Tendsto (fun N => f N u.val) atTop (𝓝 (signal (S.L i) δ u.val)) := by
    have h (l) (hl : l ≤ halfUp m) :
        Tendsto (fun N => W l N u.val) atTop (𝓝 (S.N.ell l * S.N.h u l)) :=
      (S.N.expansion l hl u).tendsto_sum_nat.comp (tendsto_add_atTop_nat 1)
    rw [S.mean,show idealPort δ S.N.ell (S.N.h u) i = scale δ b * gamma i *
      ((S.N.ell a * S.N.h u a)*(S.N.ell b * S.N.h u b)) by unfold idealPort gain a b; ring]
    exact tendsto_const_nhds.mul ((h a ha).mul (h b hb))
  apply (extract_limit δ j f (signal (S.L i) δ) hf hc ht).congr'
  filter_upwards with N
  simpa only [f,W,a,b,approxRows,row_product] using extract_row δ N i j (S.N.e a) (S.N.e b)

theorem exact_stable (hd : Width δ) (S : BalancedSignals m δ) :
    ∃ A, inversePair (exactRows S) A ∧ rowBound A 4 ∧ IsParity A := by
  have hp : IsParity (exactRows S) := by
    intro i j h
    exact tendsto_nhds_unique (rows_limit hd S i j)
      (tendsto_const_nhds.congr' (Eventually.of_forall fun N =>
        (harmonic_parity N δ i j _ _ h).symm))
  have hn : nearId (exactRows S) (71/100) := by
    intro i
    apply le_of_tendsto' (tendsto_finsetSum _ (fun j _ =>
      ((rows_limit hd S i j).sub_const (if i=j then 1 else 0)).abs))
    exact fun N => (harmonic_rows N hd (i:=i) (S.N.coeff _
      ((lower_mode i).trans (mode_le i))) (S.N.coeff _ (mode_le i))).le
  obtain ⟨A,hA⟩ := inverse_exists hn (by norm_num)
  exact ⟨A,hA,fun i => (inverse_rows hn (by norm_num) hA i).trans (by norm_num),
    inverse_parity hp hA⟩

end Img.Proofs
