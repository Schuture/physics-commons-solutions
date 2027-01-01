import ImgProofs.ScheduleTest
import ImgProofs.ShotBound

noncomputable section
namespace Img.Proofs
open Real
variable {m n : ℕ} {δ τ z η : ℝ}

theorem add_background {p q : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q) (hz : 0 ≤ z) :
    (√(p+z)-√(q+z))^2 ≤ (√p-√q)^2 := by
  have hh : √p*√q + z ≤ √(p+z)*√(q+z) := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [add_sq,mul_pow,mul_pow,sq_sqrt hp,sq_sqrt hq,sq_sqrt (add_nonneg hp hz),
      sq_sqrt (add_nonneg hq hz)]
    have hg := sq_nonneg (√p-√q)
    rw [sub_sq,sq_sqrt hp,sq_sqrt hq] at hg
    linarith only [mul_nonneg hg hz]
  rw [sub_sq,sub_sq,sq_sqrt hp,sq_sqrt hq,sq_sqrt (add_nonneg hp hz),
    sq_sqrt (add_nonneg hq hz)]
  linarith

theorem protocol_floor (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (hs : countSuccess (slitBeta m) (protocolModel δ η z) τ n) :
    1/(4*purCost 64)*qRate δ m < η*n := by
  obtain ⟨a,ha,_,j,_,hj⟩ := hard_sources hm
  have H : SingleDark δ z (purCost 64*qScale δ m^2) (a true) (a false) := by
    intro F hF
    have h := single_purification hm hd hF ha
    have hp := single_valid hF (a true)
    have hq := single_valid hF (a false)
    apply (Finset.sum_le_sum (s:=Finset.univ) (fun x _ => add_background
      (hp.nonneg x) (hq.nonneg x) hz)).trans
    simp only [sub_sq,sq_sqrt (hp.nonneg _),sq_sqrt (hq.nonneg _),Finset.sum_add_distrib,
      Finset.sum_sub_distrib,mul_assoc,← Finset.mul_sum,hp.mass,hq.mass]
    unfold finiteAffinity at h
    linarith
  have hf := pur_cost_pos (by norm_num : (0:ℝ) < 64)
  have hq := q_pos hd m
  have hn := schedule_necessary_dist hz (by positivity) H
    (lt_of_le_of_lt (by nlinarith : 8*τ^2 ≤ 16*τ^2) (sep_sufficient ht hj)) hs
  rw [qRate,div_mul_div_comm,div_lt_iff₀ (by positivity)]
  linarith

end Img.Proofs
