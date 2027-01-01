import ImgProofs.Observation
import ImgProofs.PupilLower

noncomputable section
namespace Img.Proofs
open Real MeasureTheory Filter
variable {m k : ℕ} {δ : ℝ}

theorem affinity_moment {X : Type} [Fintype X] {p q : X → ℝ} {e M : ℝ} (f : X → ℝ)
    (hp : IsLaw p) (hq : IsLaw q) (ha : 1-e/2 ≤ finiteAffinity p q)
    (hp' : ev p (fun x => f x ^ 2) ≤ M^2) (hq' : ev q (fun x => f x ^ 2) ≤ M^2) :
    (ev p f-ev q f)^2 ≤ e * (4*M^2) := by
  let v x := √(p x)-√(q x)
  let w x := (√(p x)+√(q x))*f x
  have hv : ∑ x, v x ^ 2 ≤ e := by
    simp only [v,sub_sq,sq_sqrt (hp.nonneg _),sq_sqrt (hq.nonneg _),Finset.sum_add_distrib,
      Finset.sum_sub_distrib,mul_assoc,← Finset.mul_sum,hp.mass,hq.mass]
    unfold finiteAffinity at ha; linarith
  have hw : ∑ x, w x ^ 2 ≤ 4*M^2 := by
    have hh (x : X) : w x ^ 2 ≤ 2*(p x*f x^2 + q x*f x^2) := by
      unfold w
      rw [← add_mul,← mul_assoc,mul_pow]
      apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
      nlinarith [sq_sqrt (hp.nonneg x),sq_sqrt (hq.nonneg x),sq_nonneg (√(p x)-√(q x))]
    apply (Finset.sum_le_sum (s:=Finset.univ) (fun x _ => hh x)).trans
    rw [← Finset.mul_sum,Finset.sum_add_distrib]
    unfold ev at hp' hq'
    linarith
  have he : ev p f-ev q f = ∑ x, v x*w x := by
    rw [ev,ev,← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro x _
    unfold v w
    rw [← mul_assoc,mul_comm (√(p x)-√(q x)),← sq_sub_sq,
      sq_sqrt (hp.nonneg _),sq_sqrt (hq.nonneg _),sub_mul]
  rw [he]
  have hn : 0 ≤ e := le_trans (Finset.sum_nonneg (fun _ _ => sq_nonneg _)) hv
  exact (Finset.sum_mul_sq_le_sq_mul_sq _ v w).trans
    (mul_le_mul hv hw (Finset.sum_nonneg (fun _ _ => sq_nonneg _)) hn)

theorem single_purification (hm : 0 < m) (hd : Width δ) {F : Experiment Source}
    (H : BornSingle δ F) {a : Bool → Source} (ha : ∀ b, (a b).val = arcMeasure m b) :
    1-purCost 64*qScale δ m^2/2 ≤ finiteAffinity (F.p (a true)) (F.p (a false)) := by
  let e := purCost 64*qScale δ m^2
  have hw : ∀ᶠ N in atTop, Nonempty (PupilPair N m δ e) := by
    filter_upwards [eventually_ge_atTop (halfUp m)] with N hN
    obtain ⟨L⟩ := pupil_lu hd N
    exact finite_purification L hm hd (by norm_num) hN
  have hl := optical_affinity hm (uniform_pupil hd) hw a ha 1 (repeatExp F 1)
    (Or.inr ⟨F,H,rfl⟩)
  change (max 0 (1-e/2))^1 ≤ finiteAffinity (tensor (F.p (a true)) 1)
    (tensor (F.p (a false)) 1) at hl
  rw [affinity_power (single_valid H _) (single_valid H _),pow_one,pow_one] at hl
  exact (le_max_right _ _).trans hl

theorem observable_contrast (hm : 0 < m) (K : ModeOp k) (δ : ℝ) {a : Bool → Source}
    (ha : ∀ b, (a b).val = arcMeasure m b) :
    noiseMoment K δ m = √2 * (allObjects.integral (a true) (signal K δ) -
      allObjects.integral (a false) (signal K δ)) := by
  have hf := signal_cont K δ
  have hi (s : Bool) := arc_int
    (show Continuous (fun z => (1+(if s then 1 else -1)*chebT m z/2)*signal K δ z) from
      (continuous_const.add ((continuous_const.mul (cheb_cont m)).div_const _)).mul hf)
  simp only [Mixtures.integral,allObjects,ha]
  rw [tilt_mean m true hf,tilt_mean m false hf,noiseMoment,arcMean,arcMean,arcMean]
  rw [← integral_sub (hi true) (hi false),← integral_const_mul]
  apply integral_congr_ae
  filter_upwards with u
  simp only [chebC,ite_eq_right hm.ne',ite_true,Bool.false_eq_true,ite_false]
  ring

theorem shot_lower (hm : 0 < m) (hd : Width δ) {K : ModeOp k} (h : K.IsSymmetric)
    (ht : noiseMoment K δ m = 1) : 1 ≤ shotConstant*qScale δ m*shotNorm K δ := by
  obtain ⟨a,ha,_⟩ := hard_sources hm
  obtain ⟨B,f,hf,he⟩ := observe δ K h
  have ho := mode_born δ B
  have hl := affinity_moment f (single_valid ho _) (single_valid ho _)
    (single_purification hm hd ho ha) (he _).2 (he _).2
  erw [(he (a true)).1,(he (a false)).1] at hl
  have hh := congrArg (fun x : ℝ => x^2) (ht.symm.trans (observable_contrast hm K δ ha))
  rw [one_pow,mul_pow,sq_sqrt (by norm_num : (0:ℝ) ≤ 2)] at hh
  have hp := pur_cost_pos (by norm_num : (0:ℝ) < 64)
  have hq := q_pos hd m
  have hs := shot_nn K δ
  unfold shotConstant
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow,mul_pow,mul_pow,sq_sqrt hp.le]
  linarith only [hh,hl]

end Img.Proofs
