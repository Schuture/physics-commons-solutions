import ImgProofs.StraySource
import ImgProofs.MovementTest

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z η T ε r t : ℝ} {D : DualContrast m δ z}

def shiftCost (z η ε r t : ℝ) := η*((1-z)*(1/4)*(2*ε + 2*r^2) + z*(2*t^2))

theorem stray_price (ht : 0 < T) (he : 0 < η) (hz : 0 ≤ z) (hz' : z ≤ 1/4)
    (hp : 0 ≤ ε) (hb : ε*T^2 ≤ 10^42)
    (hr : r = -3/T) (ht' : t = -(1-z)*3/(4*√z*T)) :
    shiftCost z η ε r t + η*(4*ε) ≤ 10^44*η/T^2 := by
  subst r t
  have hz1 : 0 ≤ 1-z := by linarith
  have h1 : z*(2*(-(1-z)*3/(4*√z*T))^2)*T^2 ≤ 2 := by
    rcases hz.eq_or_lt with hx|hx
    · simp [← hx]
    have := sqrt_pos_of_pos hx
    rw [div_pow,mul_pow,mul_pow,mul_pow,sq_sqrt hz]
    field_simp
    nlinarith
  rw [le_div_iff₀ (by positivity),shiftCost]
  have h2 : ((1-z)*(1/4)*(2*ε+2*(-3/T)^2))*T^2 ≤ 10^43 := by
    rw [mul_assoc,add_mul,mul_assoc (2:ℝ) ((-3/T)^2),div_pow,div_mul_cancel₀ _
      (by positivity : T^2 ≠ 0)]
    linarith only [hb,hz,mul_nonneg hz (mul_nonneg hp (sq_nonneg T))]
  linarith only [mul_le_mul_of_nonneg_left h1 he.le,mul_le_mul_of_nonneg_left h2 he.le,
    mul_le_mul_of_nonneg_left hb he.le,he]

theorem stray_adjust (a : D.I → SupportAtom (6*m)) (hd : Width δ) (hz : 0 ≤ z)
    (h : ∀ K ∈ paritySpace (6*m) m, slitT m δ z/2 * modeRead K δ D.h =
      ∑ i, D.w i * atomEval δ z (a i) K) (hT : 0 < slitT m δ z)
    (hr : r = -3/slitT m δ z) (ht : t = -(1-z)*3/(4*√z*slitT m δ z))
    (K : ModeOp (6*m)) (hk : K.IsSymmetric) :
    (1-z)*(1/4*(2*r*fromScene a K)) + z*(2*t*fromStray a K) =
      -(1-z)*(3/4)*modeRead K δ D.h := by
  have hu := h (parityPart m K) ⟨part_symmetric hk _,part_parity K _⟩
  rw [part_contrast hd] at hu
  have hh : slitT m δ z/2 * modeRead K δ D.h = fromScene a K + √z*fromStray a K := by
    rw [hu,fromScene,fromStray,Finset.mul_sum,← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [atomEval,LinearMap.add_apply,LinearMap.smul_apply,smul_eq_mul]
    ring
  have he : z*(2*t) = (1-z)/2*r*√z := by
    rw [hr,ht]
    rcases hz.eq_or_lt with hx|hx
    · simp [← hx]
    have := sqrt_pos_of_pos hx
    field_simp
    nlinarith only [congrArg (fun w => (1-z)*w) (sq_sqrt hz)]
  rw [← mul_assoc z,he]
  calc
    _ = (1-z)/2*r*(fromScene a K + √z*fromStray a K) := by ring
    _ = _ := by rw [← hh,hr]; field_simp; ring

theorem stray_shift (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 ≤ z) (hz' : z ≤ 1/4)
    (he : 0 < η) (he' : η ≤ 1) :
    ∃ (s : StrayState) (p q : Source) (l c : ℝ) (L : ModeOp (6*m) → ℝ),
      (7/10:ℝ)^2 ≤ sqDist (slitBeta m p) (slitBeta m q) ∧
      Movement (replaced δ η z s p) 1 l c L ∧ 1/2 ≤ l ∧
      c + η*(4*projLoss m δ) ≤ 10^44*η/slitT m δ z^2 ∧
      ∀ K : ModeOp (6*m), K.IsSymmetric →
        L K = η*(1-z)*(allObjects.integral q (signal K δ) - allObjects.integral p (signal K δ)) := by
  have hp : 0 < m := by exact_mod_cast (show (0:ℝ) < m by linarith)
  obtain ⟨D,a,ha,h⟩ := vector_dual hp hd hz
  have hT := slitT_pos hp hd z
  let r := -3/slitT m δ z
  let t := -(1-z)*3/(4*√z*slitT m δ z)
  obtain ⟨s,hs⟩ := move_stray a t
  obtain ⟨o,ho⟩ := move_source a hd ha r
  obtain ⟨p,q,u,hg,hp',hq⟩ := stray_sources hm hd hz o D
  have hu := move_eq (move_add (move_scale (by norm_num : (0:ℝ) ≤ 1/4) ho)
    (move_scale (by norm_num : (0:ℝ) ≤ 3/4) (stay (mass_scene δ u)))) hp'
  have hv := move_add (move_scale (sub_nonneg.mpr he') (stay mass_vacuum))
    (move_scale he.le (move_add (move_scale (show 0 ≤ 1-z by linarith) hu) (move_scale hz hs)))
  simp only [mul_zero,zero_add,add_zero,mul_one] at hv
  rw [show 1-η + η*((1-z)*(1/4+3/4)+z) = 1 by ring] at hv
  obtain ⟨h0,h1⟩ := loss_price hp hd (show z ≤ 1 by linarith)
  refine ⟨s,p,q,_,_,_,hg,hv,?_,?_,fun K hK => ?_⟩
  · nlinarith only [he,he',mul_le_mul_of_nonneg_left hz' he.le]
  · rw [← mul_assoc (1-z) (1/4)]
    exact stray_price hT he hz hz' h0 h1 rfl rfl
  rw [stray_adjust a hd hz h hT rfl rfl K hK,show allObjects.integral q (signal K δ) -
    allObjects.integral p (signal K δ) = -(3/4)*modeRead K δ D.h by linarith only [hq K]]
  ring

end Img.Proofs
