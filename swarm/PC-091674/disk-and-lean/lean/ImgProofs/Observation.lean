import ImgProofs.ModePOVM

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace
variable {k : ℕ} {δ : ℝ} {K : ModeOp k}

theorem signal_cont (K : ModeOp k) (δ : ℝ) : Continuous (signal K δ) :=
  Complex.continuous_re.comp ((projected_cont δ k).inner (𝕜:=ℂ)
    (K.continuous_of_finiteDimensional.comp (projected_cont δ k)))

theorem shot_bound (K : ModeOp k) (δ : ℝ) (u : Point) :
    ‖K (projected k δ u.val)‖ ≤ shotNorm K δ := by
  have h : Continuous (fun u : Point => ‖K (projected k δ u.val)‖) := (K.continuous_of_finiteDimensional.comp
    ((projected_cont δ k).comp continuous_subtype_val)).norm
  exact le_csSup (isCompact_range h).bddAbove (Set.mem_range_self u)

theorem shot_nn (K : ModeOp k) (δ : ℝ) : 0 ≤ shotNorm K δ :=
  (norm_nonneg _).trans (shot_bound K δ ⟨0,by norm_num⟩)

theorem operator_action (K : ModeOp k) (v : ModeSpace k) :
    ‖K v‖ ≤ opNorm K * ‖v‖ := K.toContinuousLinearMap.le_opNorm v

theorem score_peak (K : ModeOp k) (B : ModeBasis k) (f : Option (Fin (k+1)) → ℝ)
    (h : ∀ x, ev (born B x) (fun i => f i ^ 2) = ‖K x‖^2) (i) :
    |f i| ≤ opNorm K := by
  have hp : 0 ≤ opNorm K := norm_nonneg _
  cases i with
  | none =>
    have he := h 0
    simp [ev,born,Fintype.sum_option] at he
    simpa [he] using hp
  | some i =>
    have hu : ‖B i‖ = 1 := B.orthonormal.norm_eq_one _
    have hb := born_law B (x:=B i) (by simp [hu])
    have hs := Finset.single_le_sum (f:=fun j => born B (B i) j * f j^2)
      (fun j _ => mul_nonneg (hb.nonneg _) (sq_nonneg _)) (Finset.mem_univ (some i))
    rw [← ev,h (B i),born,inner_self_eq_norm_sq_to_K,hu] at hs
    apply (le_of_sq_le_sq _ (norm_nonneg _)).trans (show ‖K (B i)‖ ≤ opNorm K by
      simpa [hu] using operator_action K (B i))
    simpa [sq_abs] using hs

theorem observe (δ : ℝ) (K : ModeOp k) (h : K.IsSymmetric) :
    ∃ (B : ModeBasis k) (f : Option (Fin (k+1)) → ℝ),
      (∀ i, |f i| ≤ opNorm K) ∧ ∀ a : Source,
      ev ((modeLaw δ B).p a) f = allObjects.integral a (signal K δ) ∧
      ev ((modeLaw δ B).p a) (fun i => f i^2) ≤ shotNorm K δ ^ 2 := by
  obtain ⟨B,f,hf⟩ := spectral_basis K h finrank_euclideanSpace_fin
  refine ⟨B,f,score_peak K B f (fun x => (hf x).2),fun a => ?_⟩
  constructor
  · rw [mode_ev]
    apply congrArg (allObjects.integral a)
    funext u
    exact (Complex.ofReal_re _).symm.trans (congrArg Complex.re (hf _).1)
  refine (mode_ev δ B a (fun i => f i ^ 2)).trans_le ?_
  simp_rw [fun x => (hf x).2]
  have := a.property
  have hi : Integrable (fun u : Point => ‖K (projected k δ u.val)‖^2) a.val :=
    on_points (f:=fun u => ‖K (projected k δ u.val)‖^2)
      ((K.continuous_of_finiteDimensional.comp
        ((projected_cont δ k).comp continuous_subtype_val)).norm.pow 2)
  apply (integral_mono hi (integrable_const (shotNorm K δ^2))
    (fun u => pow_le_pow_left₀ (norm_nonneg _) (shot_bound K δ u) 2)).trans_eq
  simp

end Img.Proofs
