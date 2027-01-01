import ImgProofs.PupilLower

noncomputable section
namespace Img.Proofs
open MeasureTheory Matrix Real Filter
open scoped Topology InnerProductSpace
variable {k N : ℕ} {δ : ℝ}
attribute [local instance] arcsine_prob slit_probability

theorem cut_coordinate (i : Fin N) (δ : ℝ) (u : Point) :
    ⟪fieldL2 (pupilBasis i),fieldL2 (pupilCut N δ u)⟫_ℂ = ↑(cutCoeff N δ u i) := by
  change ⟪_,fieldL2 (∑ a : Fin N, cutCoeff N δ u a • pupilBasis a)⟫_ℂ = _
  rw [map_sum,inner_sum]
  have he (a : Fin N) : ⟪fieldL2 (pupilBasis i),fieldL2 (pupilBasis a)⟫_ℂ =
      if i=a then 1 else 0 := by rw [field_inner]; exact cut_ortho _ i a
  simp only [response_smul,he,mul_ite,mul_one,mul_zero,Finset.sum_ite_eq,Finset.mem_univ,ite_true]

theorem proj_limit (hd : Width δ) (i : Fin (k+1)) (u : Point) :
    Tendsto (fun N => ((∑ j ∈ Finset.range N, pupilEntry δ i j*chebC j u.val : ℝ):ℂ))
      atTop (𝓝 (legProject k (plane δ u.val) i)) := by
  have ht : Tendsto (fun N => pupilCut N δ u) atTop (𝓝 (plane δ u.val)) := by
    apply Metric.tendsto_nhds.mpr
    intro ε hε
    obtain ⟨N,hN⟩ := uniform_pupil hd _ (half_pos hε)
    filter_upwards [eventually_ge_atTop N] with n hn
    rw [dist_eq_norm]
    exact (hN n hn u).trans_lt (half_lt_self hε)
  have hg := ((EuclideanSpace.proj (𝕜:=ℂ) i).continuous.comp
    (leg_proj_cont k)).continuousAt.tendsto.comp ht
  apply hg.congr'
  filter_upwards [eventually_gt_atTop i.val] with N hN
  change legProject k (pupilCut N δ u) i = _
  rw [proj_leg_inner]
  let a : Fin N := ⟨i.val,hN⟩
  have he : legField i = pupilBasis a := rfl
  rw [he,cut_coordinate,cutCoeff,mulVec,dotProduct,
    ← Fin.sum_univ_eq_sum_range (fun j => pupilEntry δ i j * chebC j u.val)]
  simp only [pupil_entry hd]
  rfl

theorem proj_real (hd : Width δ) (i : Fin (k+1)) (u : Point) :
    (↑(legProject k (plane δ u.val) i).re : ℂ) = legProject k (plane δ u.val) i := by
  have ht := proj_limit hd i u
  have hg := Complex.continuous_ofReal.continuousAt.tendsto.comp
    (Complex.continuous_re.continuousAt.tendsto.comp ht)
  exact tendsto_nhds_unique hg ht

theorem slit_column (hd : Width δ) (i j : Fin (k+1)) :
    slitColumn k δ j i = ↑(pupilB (k+1) δ i j) := by
  let L := EuclideanSpace.proj (𝕜:=ℂ) i
  have hc : Continuous (fun u : Point => chebC j u.val • legProject k (plane δ u.val)) :=
    ((chebC_cont j).comp continuous_subtype_val).smul
      ((leg_proj_cont k).comp ((plane_continuous δ).comp continuous_subtype_val))
  change L (∫ u : Point, chebC j u.val • legProject k (plane δ u.val) ∂arcsine) = _
  rw [← L.integral_comp_comm (hc.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)),pupilB,of_apply,← integral_complex_ofReal]
  apply integral_congr_ae
  filter_upwards with u
  change (chebC j u.val • legProject k (plane δ u.val)) i =
    ↑(chebC j u.val * (legProject k (plane δ u.val) i).re)
  rw [Complex.ofReal_mul,proj_real hd,PiLp.smul_apply,Complex.real_smul]

theorem pupil_parity (hd : Width δ) (n : ℕ) : IsParity (pupilB n δ) := by
  intro i j h
  simp [pupil_entry hd,pupilEntry,(leg_bounds hd).envelope.parity _ _ h]

theorem pupil_injective (hd : Width δ) (n : ℕ) :
    Function.Injective (pupilB n δ).mulVec := by
  intro x y he
  let w (v : Vec n) := fun i : Fin n => rootS δ i * chebΛ i * v i
  have h (v : Vec n) (i : Fin n) :
      (pupilB n δ *ᵥ v) i = rootS δ i * legΛ i * (legK δ n *ᵥ w v) i := by
    simp only [mulVec,dotProduct,pupil_entry hd,pupilEntry,legK,of_apply,w,Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro _ _
    ring
  have hw : w x = w y := by
    apply near_injective (leg_near hd n) (by norm_num)
    funext i
    have hp := root_pos hd.1 i.val
    have hl : 0 < legΛ i := zero_lt_one.trans_le (legΛ_bounds i).1
    apply mul_left_cancel₀ (mul_pos hp hl).ne'
    change rootS δ i * legΛ i * (legK δ n *ᵥ w x) i = rootS δ i * legΛ i * (legK δ n *ᵥ w y) i
    rw [← h,← h,he]
  funext i
  exact mul_left_cancel₀ (mul_pos (root_pos hd.1 i.val)
    (zero_lt_one.trans_le (chebΛ_bounds i).1)).ne' (congrFun hw i)

end Img.Proofs
