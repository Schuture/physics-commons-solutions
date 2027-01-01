import ImgProofs.Optical
import ImgProofs.Exposure

noncomputable section
namespace Img.Proofs
open Real
variable {N Q D : Cost} {a τ ε : ℝ}

theorem error_growth (ha : 1 ≤ a) (ha' : a ≤ 2) (hp : LogLaw N a) (he : 0 < ε) :
    ∃ M : ℕ, ∀ m ≥ M, ∀ δ, Width δ →
      0 < N m δ ∧ |log (N m δ) - a * leading m δ| ≤ ε * growth m δ := by
  obtain ⟨k,hk⟩ := hp (ε/4) (by positivity)
  obtain ⟨j,hj⟩ := log_eventually (4/ε)
  refine ⟨max k j,fun m hm δ hd => ?_⟩
  obtain ⟨hn,hg,h⟩ := hk m (by omega) δ hd
  obtain ⟨_,hl⟩ := hj m (by omega) δ hd
  have hA : 0 < a := by linarith
  have hb := mul_pos hA hg
  rw [div_sub_one hb.ne',abs_div,abs_of_pos hb,div_lt_iff₀ hb] at h
  have hw : |log (N m δ) - a*growth m δ| ≤ ε/2*growth m δ := by
    linarith [mul_le_mul_of_nonneg_left ha' (mul_nonneg he.le hg.le)]
  have hf : |a*growth m δ - a*leading m δ| ≤ 2*m := by
    rw [growth,leading,abs_le]
    have h0 := mul_le_mul_of_nonneg_right ha' (Nat.cast_nonneg (α:=ℝ) m)
    have h1 := mul_nonneg (mul_nonneg hA.le (Nat.cast_nonneg (α:=ℝ) m)) log_two_range.1
    have h2 := mul_le_mul_of_nonneg_left log_two_range.2
      (mul_nonneg hA.le (Nat.cast_nonneg (α:=ℝ) m))
    constructor <;> linarith
  refine ⟨hn,(abs_sub_le _ (a * growth m δ) _).trans ((add_le_add hw hf).trans ?_)⟩
  rw [div_le_iff₀ he] at hl
  unfold growth
  linarith [mul_le_mul_of_nonneg_left hl (Nat.cast_nonneg (α:=ℝ) m)]

theorem order_log_error (ha : 1 ≤ a) (ha' : a ≤ 2) (hp : LogLaw N a) (he : 0 < ε) :
    ∃ M : ℕ, ∀ δ, Width δ → ∀ n m, OrderAt N δ n m → M ≤ m →
      2 ≤ logScale m δ ∧ |log n - a*leading m δ| ≤ (ε*m) * logScale m δ := by
  obtain ⟨k,hk⟩ := error_growth ha ha' hp (by positivity : 0 < ε/8)
  obtain ⟨l,hl⟩ := log_eventually 2
  obtain ⟨j,hj⟩ := exists_nat_ge (12/ε)
  refine ⟨max k (max l j),?_⟩
  intro δ hd n m ho hm
  obtain ⟨hm',hs⟩ := hl m (by omega) δ hd
  have hm1 : (1:ℝ) ≤ m := by exact_mod_cast hm'
  have hs' : 0 < logScale m δ := by linarith
  have hm2 := (div_le_iff₀ he).mp (hj.trans (Nat.cast_le.mpr (show j ≤ m by omega)))
  obtain ⟨hp₁,h₁⟩ := hk m (by omega) δ hd
  obtain ⟨_,h₂⟩ := hk (m+1) (by omega) δ hd
  have hn := log_le_log hp₁ ho.1.2
  have hn' := log_lt_log (hp₁.trans_le ho.1.2) (order_fails ho (Nat.lt_succ_self m))
  obtain ⟨h₃,h₄⟩ := next_log hd hm' hs
  have he₁ : ε/8 * growth (m+1) δ ≤ (ε*m)*logScale m δ/2 := by
    rw [growth,Nat.cast_add,Nat.cast_one]
    have h := mul_le_mul (show (m:ℝ)+1 ≤ 2*m by linarith) h₃
      (hs'.le.trans (log_mono hd (by positivity) (by linarith))) (by positivity)
    linarith [mul_le_mul_of_nonneg_left h he.le]
  rw [Nat.cast_succ] at h₂
  rw [abs_le] at h₁ h₂
  have ha₁ : 0 ≤ a := by linarith
  have hu : a * (leading (m+1) δ - leading m δ) ≤ 6 * logScale m δ := by
    linarith [mul_le_mul_of_nonneg_left h₄ ha₁,mul_le_mul_of_nonneg_right ha' hs'.le]
  refine ⟨hs,abs_le.mpr ⟨?_,?_⟩⟩
  · unfold growth at h₁
    linarith [show 0 ≤ ε*m*logScale m δ by positivity]
  · linarith [mul_le_mul_of_nonneg_right hm2 hs'.le]

theorem exposure_log (hq : LogLaw Q 1) (hd : LogLaw D 2) : ExposureRatio Q D 2 := by
  intro ε he
  let η := min (ε/32) (1/4)
  have hη : 0 < η := by unfold η; positivity
  obtain ⟨j,hj⟩ := order_log_error le_rfl (by norm_num) hq hη
  obtain ⟨k,hk⟩ := order_log_error (by norm_num) le_rfl hd hη
  obtain ⟨l,hl⟩ := log_eventually (32/ε)
  obtain ⟨M,hM⟩ := orders_together_log hq hd (max j (max k l))
  refine ⟨M,?_⟩
  intro δ hδ n q d oq od hm
  obtain ⟨hmq,hmd⟩ := hM δ hδ n q d oq od hm
  obtain ⟨_,ha⟩ := hj δ hδ n q oq (by omega)
  obtain ⟨hs,hb⟩ := hk δ hδ n d od (by omega)
  rw [one_mul] at ha
  have hp : (0:ℝ) < q := by exact_mod_cast oq.1.1
  have hp' : (0:ℝ) < d := by exact_mod_cast od.1.1
  have hc := compare_orders hδ hp hp' (by positivity) (by positivity) hs ha hb
  let x := logScale (max (q:ℝ) (2*d)) δ
  have hx : logScale d δ ≤ x := log_mono hδ hp' (le_max_of_le_right (by linarith))
  have hxp : 0 < x := by linarith
  have h₁ := (div_le_iff₀ he).mp ((hl d (by omega) δ hδ).2.trans hx)
  have h₂ : 2*(η*q+η*d)*x ≤ (1/2)*|(q:ℝ)-2*d| * x + (6*ε/32)*d*x := by
    rw [← add_mul]
    apply mul_le_mul_of_nonneg_right _ hxp.le
    have hq' := le_abs_self ((q:ℝ)-2*d)
    linarith only [mul_le_mul_of_nonneg_left hq' hη.le,
      mul_le_mul_of_nonneg_right (show η ≤ 1/4 from min_le_right _ _)
        (abs_nonneg ((q:ℝ)-2*d)),
      mul_le_mul_of_nonneg_right (show η ≤ ε/32 from min_le_left _ _) hp'.le]
  rw [div_sub' hp'.ne',mul_comm (d:ℝ) 2,abs_div,abs_of_pos hp',div_lt_iff₀ hp']
  apply lt_of_mul_lt_mul_right _ hxp.le
  change |(q:ℝ)-2*d| * x ≤ 2*(η*q+η*d)*x + 4*d at hc
  linarith only [hc,h₂,mul_le_mul_of_nonneg_right h₁ hp'.le,hp']

theorem optical_exposure (ht : Tolerance τ) :
    HasOrders (slitQ τ) ∧ HasOrders (slitD τ) ∧ ExposureRatio (slitQ τ) (slitD τ) 2 := by
  obtain ⟨hq,hd,_⟩ := optical_log_laws ht
  exact ⟨has_orders_log le_rfl (by norm_num) hq,has_orders_log (by norm_num) le_rfl hd,
    exposure_log hq hd⟩

end Img.Proofs
