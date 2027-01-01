import ImgProofs.LampDual

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z η : ℝ} {I : Type} [Fintype I] {w : I → ℝ}

theorem price_spin {T ε : ℝ} (ht : 0 < T) (he : 0 < η) (hp : 0 ≤ ε)
    (hb : ε*T^2 ≤ 10^42) (r : ℝ) (hr : r = -6/T) :
    η*(1/4*(1/2*(2*ε+2*r^2)+1/2*lampCost r)) + η*(4*ε) ≤ 10^44*η/T^2 := by
  rw [le_div_iff₀ (by positivity)]
  have hl : r^2 * T^2 = 36 := by rw [hr,div_pow,div_mul_cancel₀ _ (by positivity)]; norm_num
  unfold lampCost
  linarith only [congrArg (η * ·) hl,mul_le_mul_of_nonneg_left hb he.le,he]

theorem spin_shift (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 ≤ z) (hz' : z ≤ 1/64)
    (he : 0 < η) (he' : η ≤ 1) :
    ∃ (J : Type) (_ : Fintype J) (p : J → ℝ) (U : J → Spin (6*m)) (a b : Source)
      (l c : ℝ) (L : ModeOp (6*m) → ℝ), IsLaw p ∧ (∀ j, spinSize (U j)^2 ≤ z) ∧
      (7/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b) ∧
      Movement (spinInput δ η p U a) 1 l c L ∧ 1/2 ≤ l ∧
      c + η*(4*projLoss m δ) ≤ 10^44*η/slitT m δ z^2 ∧
      ∀ K : ModeOp (6*m), K.IsSymmetric → L K = η*(
        allObjects.integral b (signal (spinAverage p U K) δ) -
        allObjects.integral a (signal (spinAverage p U K) δ)) := by
  have hp : 0 < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  obtain ⟨D,F,hF,h⟩ := vector_dual hp hd hz
  have hT := slitT_pos hp hd z
  let r := -6/slitT m δ z
  obtain ⟨U,hU,hB⟩ := lamp_dual F hz hz'
  have hh := twice_law (twice_law D.law)
  obtain ⟨o,ho⟩ := move_propagated F hd hF r hh U
  obtain ⟨d,hD⟩ := half_scene δ o centerSpot
  obtain ⟨a,b,u,hg,ha,hb⟩ := stray_sources hm hd hz d D
  have hd' := move_eq (move_add (move_scale (by norm_num : (0:ℝ) ≤ 1/2) ho)
    (move_scale (by norm_num : (0:ℝ) ≤ 1/2) (hB r))) (spin_add U _ hD)
  have ha' := move_eq (move_add (move_scale (by norm_num : (0:ℝ) ≤ 1/4) hd')
    (move_scale (by norm_num : (0:ℝ) ≤ 3/4) (stay (spun_mass hh U δ u)))) (spin_add U _ ha)
  have hv := move_add (move_scale (sub_nonneg.mpr he') (stay mass_vacuum))
    (move_scale he.le ha')
  simp only [mul_zero,zero_add,add_zero,mul_one] at hv
  rw [show 1-η + η*(1/4*(1/2+1/2)+3/4) = 1 by ring] at hv
  obtain ⟨h0,h1⟩ := loss_price hp hd (show z ≤ 1 by linarith)
  refine ⟨_,_,_,U,a,b,_,_,_,hh,hU,hg,hv,?_,price_spin hT he h0 h1 r rfl,fun K hK => ?_⟩
  · linarith only [he']
  let M := spinAverage (twice (twice D.w)) U K
  have hl := spin_dual_eq F hd h M (avg_symm _ _ hK)
  change η*(1/4*(1/2*(2*r*fromScene F M) + 1/2*(2*r*√z*fromStray F M))) = η*_
  apply congrArg (η*·)
  change _ = allObjects.integral b (signal M δ) - allObjects.integral a (signal M δ)
  unfold r
  field_simp
  linarith only [hl,congrArg (slitT m δ z * ·) (hb M)]

theorem scan_turn (s : Scan (6*m)) (a : Source) (hd : Width δ) (U : Spin (6*m)) :
    |scan s (pullSpin U (scene δ a)) - allObjects.integral a (signal (turn U s.K) δ)|
      ≤ 2*projLoss m δ := by
  let B : Effects Point s.X := fun i v w => s.B i (U.W v) (U.W w)
  have hr (x y : ModeSpace (6*m)) :
      (inner ℂ (turn U s.K x) y).re = ∑ i, B i (legSynth x) (legSynth y)*s.g i := by
    unfold B
    rw [turn_symm U s.symm x y,turn_eval,← s.symm,s.read,spin_synth,spin_synth]
  exact scan_scene ⟨s.X,B,s.t,spin_povm U s.hB,s.ht,s.g,s.hg,_,turn_symm U s.symm,hr⟩ a hd

theorem scan_spun (s : Scan (6*m)) (a : Source) (hd : Width δ) (hw : IsLaw w)
    (U : I → Spin (6*m)) :
    |scan s (spun w U δ a) - allObjects.integral a (signal (spinAverage w U s.K) δ)|
      ≤ 2*projLoss m δ := by
  have he : signal (spinAverage w U s.K) δ = fun u => ∑ i, w i*signal (turn (U i) s.K) δ u := by
    funext u
    rw [eval_signal]
    change evalOp _ _ (∑ i, w i • turn (U i) s.K) = _
    rw [map_sum]
    exact Finset.sum_congr rfl fun i _ => map_smul (evalOp _ _) _ _
  rw [he,object_sum allObjects a _ (fun i u => w i*signal (turn (U i) s.K) δ u)
    (fun i => continuous_const.mul (signal_cont _ _)),spun,map_sum,← Finset.sum_sub_distrib]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply le_trans _ (ev_const hw (2*projLoss m δ)).le
  refine Finset.sum_le_sum fun i _ => ?_
  rw [map_smul,smul_eq_mul,object_mul,← mul_sub,abs_mul,abs_of_nonneg (hw.nonneg _)]
  exact mul_le_mul_of_nonneg_left (scan_turn s a hd (U i)) (hw.nonneg _)

end Img.Proofs
