import ImgProofs.SpinComparison
import ImgProofs.SpinBank

noncomputable section
namespace Img.Proofs
open Real
variable {m n : ℕ} {δ η z τ : ℝ}

theorem spin_converse (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 ≤ z) (hz' : z ≤ 1/64)
    (he : 0 < η) (he' : η ≤ 1) :
    ∃ (J : Type) (_ : Fintype J) (p : J → ℝ) (U : J → Spin (6*m)) (a b : Source),
      IsLaw p ∧ (∀ j, spinSize (U j)^2 ≤ z) ∧
      (7/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b) ∧
      ∀ (n : ℕ) (E : Experiment Source), E ∈ incidentModel (spinInput δ η p U) n → E.Valid →
        tv (E.p a) (E.p b) ≤
          √(n*(2*(10^44*η/optimum (slitProgram m δ) z^2))) + n*(10^44*η/optimum (slitProgram m δ) z^2) := by
  obtain ⟨J,hJ,p,U,a,b,l,c,L,hp,hU,hg,h,hl,hc,hs⟩ := spin_shift hm hd hz hz' he he'
  have hx : 0 < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  have hT := slitT_pos hx hd z
  have hε := (loss_price hx hd (show z ≤ 1 by linarith)).1
  refine ⟨J,hJ,p,U,a,b,hp,hU,hg,fun n E hE hv => ?_⟩
  apply movement_test (show 0 ≤ 10^44*η/slitT m δ z^2 by positivity) h hl
    ((le_add_of_nonneg_right (by positivity)).trans hc) (mass_spinInput he he' hp U δ b) _ hE hv
  intro s
  have h1 (x) : scan s (spinInput δ η p U x) =
      (1-η)*scan s vacuum + η*scan s (spun p U δ x) := by
    change scan s ((1-η) • vacuum + η • spun p U δ x) = _
    rw [map_add,map_smul,map_smul,smul_eq_mul,smul_eq_mul]
  rw [h1,h1,add_sub_add_left_eq_sub,hs s.K s.symm,← mul_sub,← mul_sub,abs_mul,abs_of_pos he]
  refine le_trans ?_ (le_sub_iff_add_le.mpr ((add_comm _ _).trans_le hc))
  apply mul_le_mul_of_nonneg_left _ he.le
  rw [abs_le]
  constructor <;> linarith only [(abs_le.mp (scan_spun s a hd hp U)).1,(abs_le.mp (scan_spun s a hd hp U)).2,
    (abs_le.mp (scan_spun s b hd hp U)).1,(abs_le.mp (scan_spun s b hd hp U)).2]

theorem spin_lower (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 ≤ z) (hz' : z ≤ 1/64)
    (he : 0 < η) (he' : η ≤ 1) (ht : Tolerance τ) {sure : Bool}
    (h : spinSuccess m δ η z τ sure n) :
    1/10^80 * optimum (slitProgram m δ) z^2 ≤ η*n := by
  obtain ⟨J,hJ,w,U,p,q,hw,hU,hg,hy⟩ := spin_converse hm hd hz hz' he he'
  have hs : spinOK sure z w U := ⟨hw,by split; exact hU; exact ev_bound hw hU⟩
  obtain ⟨E,hE,hv,g,hg'⟩ := h w U hs
  have hx : 0 < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  have hT := slitT_pos hx hd z
  have hh := (distinguish (target_separated ht hg) hv hg').trans_le (hy n E hE hv)
  change 1/2 < √(n*(2*(10^44*η/slitT m δ z^2))) + n*(10^44*η/slitT m δ z^2) at hh
  rw [mul_left_comm (n:ℝ)] at hh
  have hu := noisy_test_small (by positivity) hh
  rw [← mul_div_assoc,lt_div_iff₀ (by positivity)] at hu
  change _ * slitT m δ z^2 ≤ _
  linarith only [hu,sq_nonneg (slitT m δ z)]

end Img.Proofs
