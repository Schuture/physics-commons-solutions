import ImgProofs.ModeSpace
import ImgProofs.ArcMean
import ImgProofs.MeasurementGram
import ImgProofs.LineSource

noncomputable section
namespace Img.Proofs
open MeasureTheory Matrix
open scoped InnerProductSpace
variable {N n m : ℕ} {δ e : ℝ}
attribute [local instance] slit_probability

theorem cut_coeff_cont (δ : ℝ) (i : Fin N) :
    Continuous (fun u => cutCoeff N δ u i) := by
  simp only [cutCoeff,mulVec,dotProduct]
  exact continuous_finsetSum _ fun _ _ =>
    continuous_const.mul ((chebC_cont _).comp continuous_subtype_val)

theorem cut_cont (N : ℕ) (δ : ℝ) : Continuous (pupilCut N δ) :=
  continuous_finsetSum _ fun i _ => (cut_coeff_cont δ i).smul continuous_const

theorem cut_ortho (N : ℕ) :
    orthoFields uniformSlit (fun i : Fin N => pupilBasis i) := by
  intro i j
  let a : Fin (N+1) := i.castSucc
  let b : Fin (N+1) := j.castSucc
  have he := (orthonormal_iff_ite.mp (phased_orth N)) a b
  rw [field_inner] at he
  have hab : a = b ↔ i = j := Fin.castSucc_inj
  simp only [hab] at he
  exact he

theorem cut_moment (hm : 0 < m) (V : PupilPair N m δ e) (s : Bool) (i j : Fin N) :
    (∫ u, cutCoeff N δ u i * cutCoeff N δ u j ∂arcMeasure m s) =
      ∑ k, V.V s i k * V.V s j k := by
  let _ := arc_prob hm s
  let W := pupilB N δ
  have hu (k : Fin N) : Continuous (fun u : Point => W i k * chebC k u.val *
      cutCoeff N δ u j) :=
    (continuous_const.mul ((chebC_cont _).comp continuous_subtype_val)).mul (cut_coeff_cont _ _)
  change _ = (V.V s * (V.V s)ᵀ) i j
  rw [V.gram,pupilState,mul_assoc,Matrix.mul_apply]
  have he (u) : cutCoeff N δ u i * cutCoeff N δ u j =
      ∑ k, W i k * chebC k u.val * cutCoeff N δ u j :=
    Finset.sum_mul Finset.univ (fun k => W i k * chebC k u.val) (cutCoeff N δ u j)
  simp_rw [he]
  rw [integral_finsetSum _ (fun k _ => on_points (hu k))]
  refine Finset.sum_congr rfl fun k _ => ?_
  simp only [cutCoeff,Matrix.mul_apply,transpose_apply,mulVec,dotProduct,Finset.mul_sum]
  have hc (l : Fin N) : Continuous (fun u : Point =>
      W i k * chebC k u.val * (W j l * chebC l u.val)) :=
    (continuous_const.mul ((chebC_cont _).comp continuous_subtype_val)).mul
      (continuous_const.mul ((chebC_cont _).comp continuous_subtype_val))
  rw [integral_finsetSum _ (fun l _ => on_points (hc l))]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [tiltGram,Matrix.of_apply,← integral_mul_const,← integral_const_mul]
  apply integral_congr_ae
  filter_upwards with u
  unfold W
  ring

theorem many_cont (δ : ℝ) (p : Paths N n) :
    Continuous (fun u : ArrayPoint n => manyCoeff N δ u p) :=
  continuous_finsetProd _ fun r _ => (cut_coeff_cont _ _).comp (continuous_apply r)

theorem product_apply (v : Fin n → Beam Point) (t : ArrayPoint n) :
    productField v t = ∏ i, v i (t i) := rfl

theorem many_cut (N : ℕ) (δ : ℝ) (u : ArrayPoint n) :
    jointCut N δ u = fieldCombination (manyBasis N n) (manyCoeff N δ u) := by
  ext t
  simp only [jointCut,product_apply,pupilCut,fieldCombination,manyBasis,manyCoeff,cutCoeff,
    ContinuousMap.sum_apply,ContinuousMap.smul_apply,Complex.real_smul]
  rw [Fintype.prod_sum (κ:=fun _ : Fin n => Fin N)]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [Finset.prod_mul_distrib,Complex.ofReal_prod]

theorem many_moment (hm : 0 < m) (V : PupilPair N m δ e) (s : Bool) (p q : Paths N n) :
    (∫ u : ArrayPoint n, manyCoeff N δ u p * manyCoeff N δ u q ∂copies (arcMeasure m s) n) =
      ∑ r, manyColumns (V.V s) p r * manyColumns (V.V s) q r := by
  let _ := arc_prob hm s
  simp only [manyCoeff,manyColumns,← Finset.prod_mul_distrib,copies]
  rw [integral_fintype_prod_eq_prod (E:=fun _ : Fin n => Point)
    (fun r u => cutCoeff N δ u (p r) * cutCoeff N δ u (q r))]
  simp only [cut_moment hm V]
  rw [Fintype.prod_sum (κ:=fun _ : Fin n => Fin N)]

theorem many_ortho (N n : ℕ) : orthoFields (copies uniformSlit n) (manyBasis N n) := by
  intro p q
  have he (t : ArrayPoint n) :
      ⟪manyBasis N n p t,manyBasis N n q t⟫_ℂ =
        ∏ r, ⟪pupilBasis (p r) (t r),pupilBasis (q r) (t r)⟫_ℂ := by
    simp only [manyBasis,product_apply,RCLike.inner_apply,map_prod,Finset.prod_mul_distrib]
  simp only [he,copies]
  rw [integral_fintype_prod_eq_prod (E:=fun _ : Fin n => Point)
    (fun r u => ⟪pupilBasis (p r) u,pupilBasis (q r) u⟫_ℂ)]
  have hcut (i j : Fin N) : (∫ t, ⟪pupilBasis i t,pupilBasis j t⟫_ℂ ∂uniformSlit) =
      if i=j then 1 else 0 := cut_ortho N i j
  simp only [hcut]
  by_cases h : p=q
  · simp [h]
  rw [ite_eq_right h]
  obtain ⟨r,hr⟩ := Function.ne_iff.mp h
  exact Finset.prod_eq_zero (Finset.mem_univ r) (ite_eq_right hr)

end Img.Proofs
