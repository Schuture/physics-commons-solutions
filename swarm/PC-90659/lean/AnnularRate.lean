import ExchangeClear

/- One quantitative version of the lower exchange comparison, S 44713–44724. -/
open MeasureTheory Set Filter
namespace Jellium.Exchange
open Grid
noncomputable section
set_option maxHeartbeats 900000

structure CostedAnnulus (a m B Q R γ : ℝ) : Prop where
  pos : 0<a
  small : a≤1/16
  mpos : 0<m
  ordered : m≤B
  msmall : m≤a^2
  Blarge : 1≤a*B
  Qsmall : Q≤a
  Rlarge : 1≤a*R^2
  Rpos : 0≤R
  floor : 0≤γ
  cut : γ≤a^4

namespace CostedAnnulus
variable {a m B Q R γ : ℝ} {z : PhasePoint}

theorem gaussian_cost (h : CostedAnnulus a m B Q R γ) {r : ℝ} (hr : a<r) (hu : a*r^2≤1) :
    1-5*a ≤ Real.exp (-r^2/(4*B^2))-Real.exp (-r^2/(4*m^2)) := by
  have ha := h.pos
  have hm := h.mpos
  have hB := h.mpos.trans_le h.ordered
  have hr' := ha.trans hr
  have ha₁ : a≤1 := by linarith only [h.small]
  have hhigh : r^2/(4*B^2)≤a := by
    apply (div_le_iff₀ (by positivity : 0<4*B^2)).mpr
    apply le_of_mul_le_mul_left _ ha
    calc
      a*r^2 ≤ 1 := hu
      _ ≤ (a*B)^2 := one_le_pow₀ h.Blarge
      _ ≤ a*(a*(4*B^2)) := by nlinarith only [sq_nonneg (a*B)]
  have hlow : Real.exp (-r^2/(4*m^2))≤4*a := by
    have hmr : m≤a*r := h.msmall.trans (by rw [sq]; exact mul_le_mul_of_nonneg_left hr.le ha.le)
    have hsmall : m^2 ≤ a*r^2 := calc
      _ ≤ (a*r)^2 := pow_le_pow_left₀ hm.le hmr 2
      _ ≤ a*r^2 := by rw [mul_pow]; exact mul_le_mul_of_nonneg_right (sq_le ha.le ha₁) (sq_nonneg r)
    have hx : 0<r^2/(4*m^2) := by positivity
    rw [neg_div,Real.exp_neg,← one_div]
    refine (one_div_le_one_div_of_le hx (le_trans (le_add_of_nonneg_right zero_le_one) (Real.add_one_le_exp _))).trans ?_
    rw [one_div_div,div_le_iff₀ (by positivity : 0<r^2)]
    linarith only [hsmall]
  have hh := Real.add_one_le_exp (-r^2/(4*B^2))
  rw [neg_div] at hh ⊢
  linarith only [hh,hlow,hhigh]

theorem symbol (h : CostedAnnulus a m B Q R γ) (hz : Clear a z) :
    4*Real.pi/momentumSq z.1*(1-5*a)≤hardSymbol m B Q R z.1 := by
  have hr := h.pos.trans hz.inner
  have hu : radialNorm z.1≤R := by
    have hh := le_of_mul_le_mul_left (hz.outer.trans h.Rlarge) h.pos
    nlinarith only [hh,h.Rpos]
  have hq : z.1∈transferAnnulus Q R := ⟨h.Qsmall.trans_lt hz.inner,hu⟩
  have he : momentumSq z.1=(radialNorm z.1)^2 := momentumSq_euclidean _
  rw [hardSymbol,indicator_of_mem hq,bandSymbol_eq h.mpos h.ordered,spectralBand,he,
    if_neg (pow_ne_zero 2 hr.ne')]
  exact mul_le_mul_of_nonneg_left (h.gaussian_cost hz.inner hz.outer) (by positivity)

theorem denominator (h : CostedAnnulus a m B Q R γ) (hz : Clear a z) :
    1-4*a ≤ totalGap z/(totalGap z+4*γ) := by
  have hγ := h.floor
  have hg := totalGap_pos hz.mem
  have ha := h.pos
  have hb : γ ≤ a*totalGap z := h.cut.trans (by
    rw [show a^4=a*a^3 by ring]
    exact mul_le_mul_of_nonneg_left (hz.gap ha h.small) ha.le)
  apply (le_div_iff₀ (by positivity)).mpr
  linarith only [hb,mul_nonneg ha.le hγ]

theorem point (h : CostedAnnulus a m B Q R γ) (hz : Clear a z) (hw : Clear a (swapHoles z)) :
    (1-14*a)*((4*Real.pi)^2*bareCrossedIntegrand z)≤amplitudeCross (hardSymbol m B Q R) γ z := by
  have ha := h.pos
  have hb : 0≤1-5*a := by linarith only [h.small]
  have hc : 0≤1-4*a := by linarith only [h.small]
  have hg := totalGap_pos hz.mem
  have hγ := h.floor
  have hr : 0<momentumSq z.1 := by rw [momentumSq_euclidean]; exact sq_pos_of_pos (ha.trans hz.inner)
  have ht : 0<momentumSq (swapHoles z).1 := by rw [momentumSq_euclidean]; exact sq_pos_of_pos (ha.trans hw.inner)
  have hp := mul_le_mul (h.symbol hz) (h.symbol hw) (by positivity) (hardSymbol_nonneg ..)
  have hm : 1-14*a ≤ (1-5*a)^2 * (totalGap z/(totalGap z+4*γ)) := calc
    _ ≤ (1-5*a)^2*(1-4*a) := by
      have h₁ := mul_le_mul_of_nonneg_right (show 1-10*a≤(1-5*a)^2 by nlinarith only [sq_nonneg (5*a)]) hc
      linarith only [h₁,sq_nonneg a]
    _ ≤ _ := mul_le_mul_of_nonneg_left (h.denominator hz) (sq_nonneg _)
  apply (mul_le_mul_of_nonneg_right hm (mul_nonneg (sq_nonneg _) (bareCrossedIntegrand_bounds z).1)).trans
  rw [amplitudeCross,indicator_of_mem hz.mem,bareCrossedIntegrand,indicator_of_mem hz.mem]
  apply le_trans _ (div_le_div_of_nonneg_right hp (by positivity : 0≤totalGap z+4*γ))
  apply le_of_eq
  field_simp [hr.ne',ht.ne',hg.ne'] <;> ring

theorem domination (h : CostedAnnulus a m B Q R γ) (z : PhasePoint) :
    (4*Real.pi)^2*bareCrossedIntegrand z ≤
      amplitudeCross (hardSymbol m B Q R) γ z+((4*Real.pi)^2*(14*a))*joint z := by
  have hπ : 0≤(4*Real.pi)^2 := sq_nonneg _
  have ha := h.pos
  rcases cheap_or_clear ha z with h₁|⟨h₁,h₂⟩
  · have hx := amplitudeCross_nonneg _ (hardSymbol_nonneg m B Q R) h.floor z
    linarith only [mul_le_mul_of_nonneg_left h₁ hπ,hx,
      mul_nonneg hπ (mul_nonneg ha.le (joint_nonneg z))]
  · have hm := mul_le_mul_of_nonneg_left (bare_le_joint z) (mul_nonneg hπ ha.le)
    linarith only [h.point h₁ h₂,hm]

def constant := (3/(512*Real.pi^7))*((4*Real.pi)^2*14)*(∫ z,joint z)

theorem estimate (h : CostedAnnulus a m B Q R γ) :
    continuumExchangeEnergy ≤ annularExchange m B Q R γ+constant*a := by
  let X := amplitudeCross (hardSymbol m B Q R) γ
  have hi : Integrable X := (bareCrossedIntegrand_integrable.const_mul ((4*Real.pi)^2)).mono'
    (amplitudeCross_measurable _ (hardSymbol_measurable h.mpos h.ordered Q R) γ).aestronglyMeasurable
    (Eventually.of_forall (hardCross_le h.mpos h.ordered h.floor Q R))
  have h₁ := integral_mono (bareCrossedIntegrand_integrable.const_mul ((4*Real.pi)^2))
    (hi.add (joint_integrable.const_mul ((4*Real.pi)^2*(14*a)))) h.domination
  simp only [Pi.add_apply] at h₁
  rw [integral_add hi (joint_integrable.const_mul _),integral_const_mul,integral_const_mul] at h₁
  have he : 3/(512*Real.pi^7)*((4*Real.pi)^2*(∫ z,bareCrossedIntegrand z))=continuumExchangeEnergy := by
    unfold continuumExchangeEnergy; field_simp [Real.pi_ne_zero]; ring
  rw [← he]
  apply (mul_le_mul_of_nonneg_left h₁ (show 0≤3/(512*Real.pi^7) by positivity)).trans_eq
  unfold annularExchange constant X; ring

end CostedAnnulus
end
end Jellium.Exchange

