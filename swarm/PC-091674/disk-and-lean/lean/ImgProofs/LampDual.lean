import ImgProofs.TurnMovement

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ} {D : DualContrast m δ z} {I : Type} [Fintype I]
  {w : I → ℝ}

theorem move_propagated (a : D.I → SupportAtom (6*m)) (hd : Width δ)
    (ha : ∀ i, (a i).p = D.p i) (r : ℝ) (hw : IsLaw w) (U : I → Spin (6*m)) :
    ∃ o : Source, Movement (spun w U δ o) 1 0 (2*projLoss m δ + 2*r^2)
      (fun K => 2*r*fromScene a (spinAverage w U K)) := by
  obtain ⟨o,ho⟩ := move_source a hd ha r
  let L (i : D.I) := evalOp (a i).y (projected _ δ (a i).p.val)
  let M (i : D.I) := evalOp (signedMirror m (a i).y) (reflectMode (projected _ δ (a i).p.val))
  refine ⟨o,spin_move hw U ho ((2*r) • (∑ i, D.w i • ((1/2:ℝ) • (L i + M i)))) ?_⟩
  intro K
  simp only [LinearMap.smul_apply,LinearMap.sum_apply,LinearMap.add_apply,smul_eq_mul]
  apply congrArg (2*r*·)
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [shift_formula]
  unfold L M; ring

theorem lamp_dual (a : D.I → SupportAtom (6*m)) (hz : 0 ≤ z) (hz' : z ≤ 1/64) :
    ∃ U : (D.I × Bool) × Bool → Spin (6*m), (∀ j, spinSize (U j)^2 ≤ z) ∧
      ∀ r : ℝ, Movement (spun (twice (twice D.w)) U δ centerSpot) 1 0 (lampCost r)
        (fun K => 2*r*√z * fromStray a (spinAverage (twice (twice D.w)) U K)) := by
  let v (j : D.I × Bool) := if j.2 then (a j.1).v else reflectMode (a j.1).v
  let y (j : D.I × Bool) := if j.2 then (a j.1).u else signedMirror m (a j.1).u
  have hv (j) : ‖v j‖ = 1 := by unfold v; split <;> simp [(a _).unit,reflect_norm]
  have hy (j) : ‖y j‖ ≤ 1 := by
    unfold y; split
    · exact (a _).hu
    simpa only [signedMirror,norm_smul,norm_pow,norm_neg,norm_one,one_pow,one_mul,reflect_norm]
      using (a j.1).hu
  obtain ⟨U,hU,h⟩ := lamp_law (twice_law D.law) v y hv hy hz hz'
  have he (K) : fromStray a K = ∑ i, twice D.w i * evalOp (y i) (v i) K := by
    change fromStray a K = ev (twice D.w) (fun i => evalOp (y i) (v i) K)
    rw [twice_ev]
    exact Finset.sum_congr rfl fun i _ => congrArg (D.w i * ·)
      (shift_formula _ (a i).v (a i).u K)
  refine ⟨U,hU,fun r => ?_⟩
  simp_rw [he]; exact h _ _

theorem spin_dual_eq (a : D.I → SupportAtom (6*m)) (hd : Width δ)
    (h : ∀ K ∈ paritySpace (6*m) m, slitT m δ z/2 * modeRead K δ D.h =
      ∑ i, D.w i * atomEval δ z (a i) K) (K : ModeOp (6*m)) (hk : K.IsSymmetric) :
    slitT m δ z/2 * modeRead K δ D.h = fromScene a K + √z*fromStray a K := by
  have hu := h (parityPart m K) ⟨part_symmetric hk _,part_parity K _⟩
  rw [part_contrast hd] at hu
  rw [hu,fromScene,fromStray,Finset.mul_sum,← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [atomEval,LinearMap.add_apply,LinearMap.smul_apply,smul_eq_mul]
  ring

theorem half_scene (δ : ℝ) (a b : Source) :
    ∃ c, SameState ((1/2:ℝ) • scene δ a + (1/2:ℝ) • scene δ b) (scene δ c) := by
  have := slit_probability
  obtain ⟨c,h⟩ := two_sources a b (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num)
  refine ⟨c,?_⟩
  intro X _ B hB t _ x
  simp only [Pi.add_apply,Pi.smul_apply,smul_eq_mul,scene]
  rw [h (fun u => B x (plane δ u) (plane δ u)) ((effect_continuous hB x).comp (plane_continuous δ))]
  ring

end Img.Proofs
