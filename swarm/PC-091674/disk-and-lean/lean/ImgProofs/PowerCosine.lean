import ImgProofs.PassResidual

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {n i l : ℕ}
attribute [local instance] arcsine_prob

def cosProject (n : ℕ) (f : ℝ → ℝ) (z : ℝ) :=
  ∑ j ∈ Finset.range n, arcMean (fun u => chebC j u * f u) * chebC j z

theorem cosProject_linear {f g h : ℝ → ℝ} {a b : ℝ} (hf : Continuous f) (hg : Continuous g)
    (he : ∀ u : Point, h u.val = a * f u.val + b * g u.val) (n : ℕ) (z : ℝ) :
    cosProject n h z = a*cosProject n f z + b*cosProject n g z := by
  unfold cosProject
  rw [Finset.mul_sum,Finset.mul_sum,← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  have hh : arcMean (fun u => chebC i u * h u) =
      a*arcMean (fun u => chebC i u * f u) + b*arcMean (fun u => chebC i u * g u) := by
    simp only [arcMean,← integral_const_mul]
    rw [← integral_add ((arc_int (f:=fun u => chebC i u * f u) ((chebC_cont i).mul hf)).const_mul _)
      ((arc_int (f:=fun u => chebC i u * g u) ((chebC_cont i).mul hg)).const_mul _)]
    apply integral_congr_ae
    filter_upwards with u
    rw [he]
    ring
  rw [hh]; ring

theorem cosProject_basis (h : i < n) (z : ℝ) :
    cosProject n (chebT i) z = chebT i z := by
  have hp := zero_lt_one.trans_le (chebΛ_bounds i).1
  apply mul_left_cancel₀ hp.ne'
  rw [cosProject,← chebC_lambda,Finset.mul_sum]
  have he (j : ℕ) :
      chebΛ i * arcMean (fun u => chebC j u * chebT i u) =
      if j=i then 1 else 0 := by
    rw [← arc_pair_nat j i,← arc_mul]
    congr 1
    funext u
    rw [chebC_lambda i]
    ring
  simp only [← mul_assoc,he,ite_mul,one_mul,zero_mul,Finset.sum_ite_eq',
    Finset.mem_range,h,ite_true]

theorem cosProject_power (hi : i+l < n) (z : Point) :
    cosProject n (fun u => u^l * chebT i u) z.val = z.val^l * chebT i z.val := by
  induction l generalizing i with
  | zero => simpa using cosProject_basis (by omega : i < n) z.val
  | succ l ih =>
    obtain ⟨a,b,he⟩ := raise_object i
    have h (u : Point) : u.val^(l+1)*chebT i u.val =
        a*(u.val^l*chebT (i+1) u.val) + b*(u.val^l*chebT (i-1) u.val) := by
      rw [pow_succ,mul_assoc,he]; ring
    rw [cosProject_linear (h:=fun u => u^(l+1)*chebT i u)
      (f:=fun u => u^l*chebT (i+1) u) (g:=fun u => u^l*chebT (i-1) u)
      ((continuous_id'.pow _).mul (cheb_cont _)) ((continuous_id'.pow _).mul (cheb_cont _)) h,
      ih (by omega),ih (by omega),h]

theorem power_cosine (l : ℕ) (z : Point) :
    ∑ j ∈ Finset.range (l+1), cosPowerMoment j l * chebC j z.val = z.val^l := by
  simpa [cosProject,cheb_zero,cosPowerMoment] using
    cosProject_power (by omega : 0+l < l+1) z

theorem cosPower_zero (h : l < i) : cosPowerMoment i l = 0 := by
  have he : rawCheb i l = 0 := by_contra fun hh => h.not_ge (raw_cheb_rows.support _ _ hh).1
  rw [pass_moment,he,mul_zero]

theorem cosPower_bound (i l : ℕ) : |cosPowerMoment i l| ≤ 2 := by
  unfold cosPowerMoment arcMean
  rw [← Real.norm_eq_abs]
  simpa using norm_integral_le_of_norm_le_const (μ:=arcsine)
    (f:=fun u : Point => chebC i u.val * u.val^l) (C:=2) (ae_of_all _ fun u => by
      rw [Real.norm_eq_abs,abs_mul,abs_pow]
      exact (mul_le_of_le_one_right (abs_nonneg _) (pow_le_one₀ (abs_nonneg _) (point_abs u))).trans
        ((chebC_abs _ _).trans (by norm_num)))

def objPower (a : Source) (l : ℕ) := ∫ u, u.val^l ∂a.val

theorem objPower_bound (a : Source) (l : ℕ) : |objPower a l| ≤ 1 := by
  have := a.property
  unfold objPower
  rw [← Real.norm_eq_abs]
  simpa using norm_integral_le_of_norm_le_const (μ:=a.val)
    (f:=fun u : Point => u.val^l) (C:=1) (ae_of_all _ fun u => by
      rw [Real.norm_eq_abs,abs_pow]
      exact pow_le_one₀ (abs_nonneg _) (point_abs u))

theorem objPower_sum (a : Source) (l : ℕ) :
    ∑ j ∈ Finset.range (l+1), cosPowerMoment j l * sourceC a j = objPower a l := by
  have := a.property
  have hi (j : ℕ) : Integrable (fun u : Point => cosPowerMoment j l * chebC j u.val) a.val :=
    on_points <| continuous_const.mul ((chebC_cont j).comp continuous_subtype_val)
  change ∑ j ∈ Finset.range (l+1), cosPowerMoment j l * ∫ u, chebC j u.val ∂a.val = _
  simp only [← integral_const_mul]
  rw [← integral_finsetSum _ (fun j _ => hi j)]
  exact integral_congr_ae (ae_of_all _ (power_cosine l))

end Img.Proofs
