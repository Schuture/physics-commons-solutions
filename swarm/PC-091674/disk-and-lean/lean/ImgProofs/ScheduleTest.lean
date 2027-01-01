import ImgProofs.Batch

noncomputable section
namespace Img.Proofs
open Real
variable {δ z η N e τ : ℝ} {a b : Source} {S : Schedule} {n m : ℕ}

theorem schedule_root (h : S.Permitted δ N) (hz : 0 ≤ z) (he : 0 ≤ e)
    (H : SingleDark δ z e a b) (x : S.Hist) :
    exp (-(e*N)/2) * S.weight (midRate a b z) x ≤
      √(S.law z a x)*√(S.law z b x) := by
  induction S generalizing N with
  | stop =>
    change exp (-(e*N)/2)*1 ≤ √1*√1
    rw [mul_one,sqrt_one,one_mul,exp_le_one_iff]
    rw [Schedule.Permitted] at h
    exact div_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (by positivity)) (by norm_num)
  | run B go ih =>
    rw [Schedule.Permitted] at h
    change Σ i : B.Record, (go i).Hist at x
    obtain ⟨i,w⟩ := x
    change exp (-(e*N)/2) * (recordProb (midRate a b z) B i *
      (go i).weight (midRate a b z) w) ≤
      √(recordProb (Batch.rate a z) B i * (go i).law z a w) *
      √(recordProb (Batch.rate b z) B i * (go i).law z b w)
    have hn (a) := (batch_law (r:=Batch.rate a z) (batch_nn h.1 hz a)).nonneg i
    have hc := (batch_law (B:=B) (r:=midRate a b z) (fun y => by unfold midRate; positivity)).nonneg i
    have ht := (schedule_law (h.2.2 i) (r:=midRate a b z)
      (fun B _ y => by unfold midRate; positivity)).nonneg w
    rw [sqrt_mul (hn a),sqrt_mul (hn b),mul_mul_mul_comm (√_),batch_root h.1 hz]
    have he' : exp (-(e*N)/2) ≤
        exp (-batchDiff a b z B/2) * exp (-(e*(N-B.cost))/2) := by
      rw [← Real.exp_add,exp_le_exp]
      linarith only [batch_bound h.1 H]
    apply (mul_le_mul_of_nonneg_right he' (mul_nonneg hc ht)).trans
    rw [mul_mul_mul_comm (exp _)]
    exact mul_le_mul_of_nonneg_left (ih i (h.2.2 i) w) (mul_nonneg (exp_pos _).le hc)

theorem schedule_test_dist (h : S.Permitted δ N) (hz : 0 ≤ z) (he : 0 ≤ e)
    (H : SingleDark δ z e a b) :
    DiscreteLaw (S.law z a) ∧ DiscreteLaw (S.law z b) ∧
    exp (-(e*N)/2) ≤ Img.affinity (S.law z a) (S.law z b) ∧
    totalVar (S.law z a) (S.law z b)^2 ≤ 1-exp (-(e*N)) := by
  have hl (u : Source) : DiscreteLaw (S.law z u) :=
    schedule_law h (fun B hB => batch_nn hB hz u)
  have hc := schedule_law h (r:=midRate a b z) (fun B _ y => by unfold midRate; positivity)
  have ha := hasSum_le (schedule_root h hz he H)
    (hc.mass.mul_left (exp (-(e*N)/2))) (root_sum (hl a) (hl b))
  rw [mul_one] at ha
  refine ⟨hl a,hl b,ha,?_⟩
  have hu := pow_le_pow_left₀ (exp_pos _).le ha 2
  rw [sq, ← Real.exp_add,show -(e*N)/2 + -(e*N)/2 = -(e*N) by ring] at hu
  linarith [disc_fidelity (hl a) (hl b)]

theorem schedule_necessary_dist (hz : 0 ≤ z) (he : 0 ≤ e) (H : SingleDark δ z e a b)
    (hg : 8*τ^2 < sqDist (slitBeta m a) (slitBeta m b))
    (hs : countSuccess (slitBeta m) (protocolModel δ η z) τ n) :
    1/4 < e*(η*n) := by
  obtain ⟨E,⟨S,h,f,hf⟩,_,g,hg'⟩ := hs
  obtain ⟨hp,hq,_,ht⟩ := schedule_test_dist h hz he H
  have hr (a : Source) := hg' a
  simp_rw [hf] at hr
  have hl' : 1/2 < totalVar (S.law z a) (S.law z b) := by
    by_contra! hc
    exact hg.not_ge (discrete_testing hp hq (equivalent_risk f (hr a)) (equivalent_risk f (hr b)) hc)
  nlinarith [Real.add_one_le_exp (-(e*(η*n)))]


theorem schedule_test (h : S.Permitted δ N) (hz : 0 ≤ z) (he : 0 ≤ e)
    (H : SingleLeakage δ z e a b) :
    DiscreteLaw (S.law z a) ∧ DiscreteLaw (S.law z b) ∧
    exp (-(40*e*N)/2) ≤ Img.affinity (S.law z a) (S.law z b) ∧
    totalVar (S.law z a) (S.law z b)^2 ≤ 1-exp (-(40*e*N)) := by
  exact schedule_test_dist h hz (by positivity : 0 ≤ 40*e)
    (fun _ hF => leakage_limit hz (H _ hF))

theorem schedule_necessary (hz : 0 ≤ z) (he : 0 ≤ e) (H : SingleLeakage δ z e a b)
    (hg : 8*τ^2 < sqDist (slitBeta m a) (slitBeta m b))
    (hs : countSuccess (slitBeta m) (protocolModel δ η z) τ n) :
    1/4 < 40*e*(η*n) := by
  exact schedule_necessary_dist hz (by positivity : 0 ≤ 40*e)
    (fun _ hF => leakage_limit hz (H _ hF)) hg hs

end Img.Proofs
