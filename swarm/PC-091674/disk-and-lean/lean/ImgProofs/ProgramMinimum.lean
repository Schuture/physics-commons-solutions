import ImgProofs.MomentSpace

noncomputable section
namespace Img.Proofs
open Real Metric
variable {m k : ℕ} {δ z : ℝ}

theorem minimize_first {A E : Type} [AddCommGroup A] [Module ℝ A]
    [FiniteDimensional ℝ A] [NormedAddCommGroup E] [NormedSpace ℝ E]
    (Q : A →ₗ[ℝ] E × ℝ) (a : A) (ha : (Q a).2 = 1) :
    ∃ b, (Q b).2 = 1 ∧ ∀ c, (Q c).2 = 1 → ‖(Q b).1‖ ≤ ‖(Q c).1‖ := by
  let V := LinearMap.range Q
  have : FiniteDimensional ℝ V := inferInstanceAs (FiniteDimensional ℝ (LinearMap.range Q))
  have : ProperSpace V := FiniteDimensional.proper ℝ V
  let S : Set V := {x | x.val.2 = 1}
  have hs : IsClosed S := isClosed_eq continuous_subtype_val.snd continuous_const
  let u : V := ⟨Q a,LinearMap.mem_range_self _ _⟩
  have hc := (isCompact_closedBall (0 : V) ‖u‖).inter_right hs
  have hn : (closedBall (0 : V) ‖u‖ ∩ S).Nonempty :=
    ⟨u,mem_closedBall_zero_iff.mpr le_rfl,ha⟩
  obtain ⟨⟨y,b,rfl⟩,hb,hmin⟩ := hc.exists_isMinOn hn
    (continuous_subtype_val.fst.norm.continuousOn)
  refine ⟨b,hb.2,fun c h => ?_⟩
  by_cases hl : ‖(Q c).1‖ ≤ ‖(Q a).1‖
  · let v : V := ⟨Q c,LinearMap.mem_range_self _ _⟩
    have hv : v ∈ closedBall (0:V) ‖u‖ := by
      rw [mem_closedBall_zero_iff]
      change ‖Q c‖ ≤ ‖Q a‖
      rw [Prod.norm_def,Prod.norm_def,h,ha]
      exact max_le_max hl le_rfl
    exact hmin (show v ∈ closedBall (0 : V) ‖u‖ ∩ S from ⟨hv,h⟩)
  exact (hmin (show u ∈ closedBall (0 : V) ‖u‖ ∩ S from
    ⟨mem_closedBall_zero_iff.mpr le_rfl,ha⟩)).trans (le_of_not_ge hl)

def actionMap (k : ℕ) (δ z : ℝ) : ModeOp k →ₗ[ℝ]
    C(Point,ModeSpace k) × (ModeSpace k →L[ℂ] ModeSpace k) where
  toFun K := (⟨fun u => K (projected k δ u.val),K.continuous_of_finiteDimensional.comp
    ((projected_cont δ k).comp continuous_subtype_val)⟩,√z • K.toContinuousLinearMap)
  map_add' K L := by
    apply Prod.ext
    · ext; rfl
    change √z • (K.toContinuousLinearMap + L.toContinuousLinearMap) = _
    exact smul_add _ _ _
  map_smul' r K := by
    apply Prod.ext
    · ext; rfl
    change √z • (r • K.toContinuousLinearMap) = _
    exact smul_comm _ _ _

theorem action_norm (K : ModeOp k) (δ z : ℝ) :
    ‖actionMap k δ z K‖ = max (shotNorm K δ) (√z * opNorm K) := by
  rw [Prod.norm_def]
  apply congrArg₂ max
  · rw [ContinuousMap.norm_eq_iSup_norm]
    rfl
  change ‖√z • K.toContinuousLinearMap‖ = _
  rw [norm_smul,Real.norm_eq_abs,abs_of_nonneg (sqrt_nonneg _)]
  rfl

theorem program_minimum (hm : 0 < m) (hd : Width δ) (z : ℝ) :
    ∃ K, feasible m δ K ∧ max (shotNorm K δ) (√z * opNorm K) =
      optimum (slitProgram m δ) z := by
  let V := cleanSpace (6*m) m δ
  let Q := ((actionMap (6*m) δ z).prod (linearMoment (6*m) δ m)).comp V.subtype
  have hh (K) (h : feasible m δ K) : K ∈ V ∧ noiseMoment K δ m = 1 :=
    ⟨⟨⟨h.1,h.2.1⟩,fun j hj hj' => (h.2.2 j hj hj'.le).trans (ite_eq_right hj'.ne)⟩,
      (h.2.2 m hm le_rfl).trans (ite_eq_left rfl)⟩
  obtain ⟨K,hK,_⟩ := balanced_feasible hm hd
  obtain ⟨b,hb,hu⟩ := minimize_first Q ⟨K,(hh K hK).1⟩ (hh K hK).2
  have hB : feasible m δ b.val := by
    refine ⟨b.property.1.1,b.property.1.2,fun j hj hj' => ?_⟩
    rcases hj'.eq_or_lt with he|he
    · subst j
      rw [ite_eq_left rfl]
      exact hb
    rw [ite_eq_right he.ne]
    exact b.property.2 j hj he
  refine ⟨b.val,hB,?_⟩
  have hl (a : (slitProgram m δ).K) :
      max (shotNorm b.val δ) (√z * opNorm b.val) ≤ objective (slitProgram m δ) z a := by
    change _ ≤ max (shotNorm a.val δ) (√z * opNorm a.val)
    rw [← action_norm,← action_norm]
    exact hu ⟨a.val,(hh _ a.property).1⟩ (hh _ a.property).2
  let x : (slitProgram m δ).K := ⟨b.val,hB⟩
  have hlow := Set.forall_mem_range.mpr hl
  exact le_antisymm (le_csInf ⟨_,x,rfl⟩ hlow) (csInf_le ⟨_,hlow⟩ (Set.mem_range_self x))

end Img.Proofs
