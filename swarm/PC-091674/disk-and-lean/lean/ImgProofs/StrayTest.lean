import ImgProofs.StrayShift
import ImgProofs.StrayBank

noncomputable section
namespace Img.Proofs
open Real
variable {m n : ℕ} {δ η z τ : ℝ}

theorem scan_scene (s : Scan (6*m)) (a : Source) (hd : Width δ) :
    |scan s (scene δ a) - allObjects.integral a (signal s.K δ)| ≤ 2*projLoss m δ := by
  have h := score_fidelity hd s.hB s.g s.hg s.K (fun x =>
    (congrArg Complex.re (s.symm x x).symm).trans (s.read x x)) a
  rw [fieldScore_mean s.hB _ a (p:=fun i => scene δ a (s.B i) (s.t i)) (fun _ => rfl)] at h
  exact h

theorem stray_converse (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 ≤ z) (hz' : z ≤ 1/4)
    (he : 0 < η) (he' : η ≤ 1) :
    ∃ (s : StrayState) (p q : Source), (7/10:ℝ)^2 ≤ sqDist (slitBeta m p) (slitBeta m q) ∧
      ∀ (n : ℕ) (E : Experiment Source), E ∈ strayModel δ η z s n → E.Valid →
        tv (E.p p) (E.p q) ≤
          √(n*(2*(10^44*η/optimum (slitProgram m δ) z^2))) + n*(10^44*η/optimum (slitProgram m δ) z^2) := by
  obtain ⟨s,p,q,l,c,L,hg,hp,hl,hc,hs⟩ := stray_shift hm hd hz hz' he he'
  have h0 := hz'.trans (by norm_num : (1:ℝ)/4 ≤ 1)
  have hx : 0 < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  have hT := slitT_pos hx hd z
  have hε := (loss_price hx hd h0).1
  refine ⟨s,p,q,hg,fun n E hE hv => ?_⟩
  apply movement_test (show 0 ≤ 10^44*η/slitT m δ z^2 by positivity) hp hl
    ((le_add_of_nonneg_right (by positivity)).trans hc) (mass_replaced he he' hz h0 s q) _ hE hv
  intro u
  have h1 : scan u (replaced δ η z s q) - scan u (replaced δ η z s p) =
      η*(1-z)*(scan u (scene δ q) - scan u (scene δ p)) := by
    rw [← map_sub,← map_sub,← smul_eq_mul (η*(1-z)) (scan u _),← map_smul]
    apply congrArg (scan u)
    funext F t
    simp only [replaced,Pi.smul_apply,smul_eq_mul,Pi.sub_apply]; ring
  rw [h1,hs u.K u.symm,← mul_sub,abs_mul,abs_of_nonneg (mul_nonneg he.le (sub_nonneg.mpr h0))]
  refine le_trans ?_ (le_sub_iff_add_le.mpr ((add_comm _ _).trans_le hc))
  apply mul_le_mul (mul_le_of_le_one_right he.le (by linarith : 1-z ≤ 1)) _ (abs_nonneg _) he.le
  rw [abs_le]
  constructor <;> linarith only [(abs_le.mp (scan_scene u p hd)).1,(abs_le.mp (scan_scene u p hd)).2,
    (abs_le.mp (scan_scene u q hd)).1,(abs_le.mp (scan_scene u q hd)).2]

theorem noisy_test_small {x : ℝ} (_hx : 0 ≤ x) (h : 1/2 < √(2*x)+x) :
    1/32 < x := by
  by_contra! hn
  have hu : √(2*x) ≤ 1/4 := by rw [sqrt_le_iff]; constructor <;> linarith
  linarith

theorem stray_lower (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 ≤ z) (hz' : z ≤ 1/4)
    (he : 0 < η) (he' : η ≤ 1) (ht : Tolerance τ)
    (h : robust (slitBeta m) (strayModel δ η z) τ n) :
    1/10^80 * optimum (slitProgram m δ) z^2 ≤ η*n := by
  obtain ⟨s,p,q,hg,hy⟩ := stray_converse hm hd hz hz' he he'
  obtain ⟨E,hE,hv,g,hg'⟩ := h s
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
