import ExchangeClear

/- Quantitative comparison of the upper exchange envelope (S 56703–56783).
   The good alternate gaps are checked on the rounded configuration. -/
open MeasureTheory Set Filter
namespace Jellium.UpperGrid
open Grid Exchange
noncomputable section
set_option maxHeartbeats 900000

structure PricedEnvelope (a d Q R κ η β : ℝ) : Prop where
  pos : 0<a
  small : a≤1/16
  mesh : 0<d
  budget : 1000*d≤a^4
  first : Q≤a/2
  last : 1≤a*R
  slope : κ≤levelFloor a/4
  good : 0≤η
  tolerance : η≤a
  bad : 0≤β
  cap : β≤20

namespace PricedEnvelope
variable {a d Q R κ η β : ℝ} {z : PhasePoint}

theorem radius_error (hd : 0<d) (p : Point) : radialNorm (Grid.round d p-p)≤3*d :=
  (radialNorm_le_three _).trans (mul_le_mul_of_nonneg_left (round_error hd p) (by norm_num))

theorem alt_error (hd : 0<d) (z : PhasePoint) :
    radialNorm ((swapHoles (sampleThree (Grid.round d) z)).1-(swapHoles z).1)≤9*d := by
  apply (radial_add_error ..).trans
  apply (add_le_add ((radial_add_error ..).trans (add_le_add (radius_error hd z.1)
    (radius_error hd z.2.1))) (radius_error hd z.2.2)).trans_eq
  ring

theorem mesh_sq (h : PricedEnvelope a d Q R κ η β) : 9*d≤a^2/2 ∧ 9*d≤a/2 := by
  have ha := h.pos
  have ha' : a≤1 := by linarith only [h.small]
  have h₁ := sq_le ha.le ha'
  have h₂ : a^4≤a^2 := by
    rw [show a^4=(a^2)^2 by ring]
    exact sq_le (sq_nonneg _) (h₁.trans ha')
  constructor <;> linarith only [h.budget,h₁,h₂,h.mesh]

theorem stable (h : PricedEnvelope a d Q R κ η β) {q y : Point} (hl : a<radialNorm q)
    (he : radialNorm (y-q)≤9*d) :
    a/2<radialNorm y ∧ radialNorm y≤2*radialNorm q ∧ clippedRatio q y≤1+3*a := by
  have he' := (abs_le.mp ((radial_lip y q).trans he))
  have ha := h.pos
  have h₁ : a/2<radialNorm y := by linarith only [he'.1,h.mesh_sq.2,hl]
  have h₂ : radialNorm y≤2*radialNorm q := by linarith only [he'.2,h.mesh_sq.2,hl,ha]
  refine ⟨h₁,h₂,(min_le_right ..).trans ?_⟩
  rw [momentumSq_euclidean,momentumSq_euclidean]
  change (radialNorm q)^2/(radialNorm y)^2≤1+3*a
  have hy := (half_pos ha).trans h₁
  have hr : radialNorm q≤(1+a)*radialNorm y := by
    linarith only [he'.1,h.mesh_sq.1,mul_le_mul_of_nonneg_left h₁.le ha.le]
  rw [div_le_iff₀ (sq_pos_of_pos hy)]
  apply (pow_le_pow_left₀ (show 0≤radialNorm q from norm_nonneg _) hr 2).trans
  rw [mul_pow]
  apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
  linarith only [sq_le ha.le (show a≤1 by linarith only [h.small])]

theorem square_error (h : PricedEnvelope a d Q R κ η β) {p y : Point} (hp : a*radialNorm p≤1)
    (hy : radialNorm (y-p)≤9*d) : |momentumSq y-momentumSq p|≤a^3/4 := by
  have ha := h.pos
  have hd := h.mesh
  apply (deviation_lip y p hy).trans
  apply le_of_mul_le_mul_left _ ha
  rw [← mul_assoc]
  have hu : a*(2*radialNorm p+9*d)≤3 := by
    linarith only [hp,mul_le_mul_of_nonneg_left h.mesh_sq.2 ha.le,
      sq_le ha.le (show a≤1 by linarith only [h.small]),h.small]
  apply (mul_le_mul_of_nonneg_right hu (by positivity : 0≤9*d)).trans
  linarith only [h.budget,hd]

theorem hole_norm {q p : Point} (hp : p∈particleHoleLune q) : radialNorm p≤1 := by
  have hl := hp.1
  rw [momentumSq_euclidean] at hl
  change (radialNorm p)^2≤1 at hl
  nlinarith only [hl]

theorem gap (h : PricedEnvelope a d Q R κ η β) {p q w : Point} (hp : p∈particleHoleLune q)
    (hw : w∈particleHoleLune q) (hq : a*radialNorm q≤1/4) {t : ℝ} (ht : a<t)
    (hl : levelFloor a*t ≤ (momentumSq (p+q)-momentumSq w)/2) {s : ℝ} (hs : 0≤s) (hs' : s≤2*t) :
    κ*s ≤ pointDev (Grid.round d p+Grid.round d q)+pointDev (Grid.round d w) := by
  have ha := h.pos
  have hw' := mul_le_of_le_one_right ha.le (hole_norm hw)
  have hp' := mul_le_of_le_one_right ha.le (hole_norm hp)
  have hb : a*radialNorm (p+q)≤1 := by
    linarith only [mul_le_mul_of_nonneg_left (radial_add p q) ha.le,hp',hq,h.small]
  have hx := (abs_le.mp (h.square_error hb (show
      radialNorm ((Grid.round d p+Grid.round d q)-(p+q))≤9*d by
    apply (radial_add_error ..).trans
    linarith only [radius_error h.mesh p,radius_error h.mesh q,h.mesh]))).1
  have hy := (abs_le.mp (h.square_error (hw'.trans (show a≤1 by linarith only [h.small])) (show
      radialNorm (Grid.round d w-w)≤9*d by linarith only [radius_error h.mesh w,h.mesh]))).2
  have ht' : a^2*a≤levelFloor a*t :=
    mul_le_mul (levelFloor_sq ha h.small) ht.le ha.le (floor_nonneg ha)
  have hk := mul_le_mul h.slope hs' hs (div_nonneg (floor_nonneg ha) (by norm_num))
  unfold pointDev
  linarith only [hl,hx,hy,ht',hk,show 0≤a^3 by positivity,
    le_abs_self (momentumSq (Grid.round d p+Grid.round d q)-1),
    neg_le_abs (momentumSq (Grid.round d w)-1)]

theorem alternate (h : PricedEnvelope a d Q R κ η β) (hz : Clear a z) (hw : Clear a (swapHoles z)) :
    alternateBand Q R κ (sampleThree (Grid.round d) z) := by
  let s := altRadius (sampleThree (Grid.round d) z)
  let t := altRadius z
  have ht := h.stable hw.inner (alt_error h.mesh z)
  have hs : 0≤s := norm_nonneg _
  have ha := h.pos
  have hR : s≤R := by
    change radialNorm (swapHoles (sampleThree (Grid.round d) z)).1≤R
    apply le_of_mul_le_mul_left _ ha
    linarith only [mul_le_mul_of_nonneg_left ht.2.1 ha.le,hw.trunc ha h.small,h.last]
  have h₁ := hw.first
  have h₂ := hw.second
  change levelFloor a*t≤(momentumSq (-z.2.2+(z.1+z.2.1+z.2.2))-momentumSq (-z.2.2))/2 at h₁
  change levelFloor a*t≤(momentumSq (-z.2.1+(z.1+z.2.1+z.2.2))-momentumSq (-z.2.1))/2 at h₂
  rw [show -z.2.2+(z.1+z.2.1+z.2.2)=z.2.1+z.1 by abel,squared_neg] at h₁
  rw [show -z.2.1+(z.1+z.2.1+z.2.2)=z.2.2+z.1 by abel,squared_neg] at h₂
  have hq := hz.trunc ha h.small
  exact ⟨h.first.trans_lt ht.1,hR,h.gap hz.mem.1 hz.mem.2 hq hw.inner h₁ hs ht.2.1,
    h.gap hz.mem.2 hz.mem.1 hq hw.inner h₂ hs ht.2.1⟩


theorem point (h : PricedEnvelope a d Q R κ η β) (hz : Clear a z) (hw : Clear a (swapHoles z)) :
    crossEnvelope d Q R κ η β z ≤ bareCrossedIntegrand z*((1+3*a)*(1+3*a)*(1+2*a)) := by
  have ha := h.pos
  have hn := (bareCrossedIntegrand_bounds z).1
  have hc := (h.stable hz.inner (show radialNorm (Grid.round d z.1-z.1)≤9*d by
    linarith only [radius_error h.mesh z.1,h.mesh])).2.2
  have ht := (h.stable hw.inner (alt_error h.mesh z)).2.2
  have hf : 0≤1+2*η := by linarith only [h.good]
  have hu : 1+2*η≤1+2*a := by linarith only [h.tolerance]
  dsimp only [crossEnvelope,bandFactor]
  rw [if_pos (h.alternate hz hw)]
  exact (mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left hc hn) ht (clippedRatio_nonneg _ _)
    (by positivity)) hu hf (by positivity)).trans_eq (by ring)

theorem domination (h : PricedEnvelope a d Q R κ η β) (z : PhasePoint) :
    crossEnvelope d Q R κ η β z ≤ bareCrossedIntegrand z+(688*a)*joint z := by
  have ha := h.pos
  have hb := (bareCrossedIntegrand_bounds z).1
  have ha₁ : a≤1 := by linarith only [h.small]
  rcases cheap_or_clear ha z with he | ⟨h₁,h₂⟩
  · apply (envelope_bounds h.good h.bad z).2.trans
    have hs : 16*(1+2*η+2*β) ≤ 688 := by linarith only [h.tolerance,ha₁,h.cap]
    linarith only [mul_le_mul_of_nonneg_left hs hb,he,hb]
  · apply (h.point h₁ h₂).trans
    have hx : (1+3*a)*(1+3*a)*(1+2*a) ≤ 1+688*a := by
      linarith only [sq_le ha.le ha₁,mul_le_mul_of_nonneg_left ha₁ (sq_nonneg a),ha]
    linarith only [mul_le_mul_of_nonneg_left hx hb,mul_le_mul_of_nonneg_left (bare_le_joint z) ha.le]

def constant := (3/(32*Real.pi^5))*688*(∫ z,joint z)

theorem estimate (h : PricedEnvelope a d Q R κ η β) :
    (3/(32*Real.pi^5))*(∫ z,crossEnvelope d Q R κ η β z)≤continuumExchangeEnergy+constant*a := by
  have hi := bareCrossedIntegrand_integrable
  have hb := joint_integrable.const_mul (688*a)
  have H := integral_mono (envelope_integrable h.good h.bad) (hi.add hb) h.domination
  simp only [Pi.add_apply] at H
  rw [integral_add hi hb,integral_const_mul] at H
  apply (mul_le_mul_of_nonneg_left H (show 0≤3/(32*Real.pi^5) by positivity)).trans_eq
  unfold continuumExchangeEnergy constant; ring

end PricedEnvelope
end
end Jellium.UpperGrid

