import AnnularRate
import EnvelopeRate
import PowerLower
import PowerUpper

/- From the two many-body inequalities to a rate relative to the continuum
   ring functional.  Uniformity over the trial translations is explicit. -/
open MeasureTheory Set Filter Asymptotics
open scoped Topology
namespace Jellium.Scaling
open Exchange
noncomputable section
set_option maxHeartbeats 1200000

theorem log_density_radius (z : ℝ) : logDensity (physicalRadius z)=z := by
  rw [logDensity,inverse_at_radius,factor_charge,Real.log_exp,neg_neg]

theorem factor_le {z : ℝ} (hz : 0<z) {a b : ℝ} (h : b≤a) : factor a 0 z≤factor b 0 z := by
  simp only [factor,zpow_zero,mul_one,Real.exp_le_exp]
  exact mul_le_mul_of_nonneg_right (neg_le_neg h) hz.le

theorem factor_pow_zero (a z : ℝ) (i : ℕ) : (factor a 0 z)^i = factor (a*i) 0 z := by
  simp only [factor,zpow_zero,mul_one,← Real.exp_nat_mul]
  congr 1; ring

theorem rate_constant {X : Type*} {u f : X→ℝ} {l : Filter X} {a : ℝ} {i : ℤ}
    (hu : Tendsto u l atTop) (hf : Rate l u f a i) :
    ∃ C : ℝ,0<C ∧ ∀ᶠ x in l, |f x|≤C*factor a i (u x) := by
  obtain ⟨C,hC,h⟩ := isBigO_iff'.mp hf
  refine ⟨C,hC,?_⟩
  filter_upwards [h,hu.eventually (eventually_gt_atTop (0:ℝ))] with x hx hp
  rwa [Real.norm_of_nonneg (factor_positive a i hp).le,Real.norm_eq_abs] at hx

namespace PowerLower.DensityGrid

theorem price_annulus : ∀ᶠ p in regime,
    CostedAnnulus (factor (19/1000) 0 p.z) p.D.m p.D.B p.D.Q p.D.R p.X.g := by
  have he := grows.eventually ((factor_decay (a := 19/1000) (k := 0) (Or.inl (by norm_num))).eventually
    (Iic_mem_nhds (by norm_num : (0:ℝ)<1/16)))
  filter_upwards [he] with p hp
  have hz := p.core.positive
  change CostedAnnulus (factor (19/1000) 0 p.z) (factor (1019/2000) 0 p.z) (factor (-1) 0 p.z)
    (factor (33/80) 0 p.z) (factor (-13/1000) 0 p.z) (factor (11/10) 0 p.z)
  exact ⟨factor_positive _ _ hz,hp,factor_positive _ _ hz,factor_le hz (by norm_num),
    by rw [factor_pow_zero]; exact factor_le hz (by norm_num),
    by rw [factor_mul _ _ _ _ hz.ne']; exact (factor_one p.z).symm.trans_le (factor_le hz (by norm_num)),
    factor_le hz (by norm_num),
    by rw [factor_pow_zero,factor_mul _ _ _ _ hz.ne']; exact (factor_one p.z).symm.trans_le (factor_le hz (by norm_num)),
    (factor_positive _ _ hz).le,(factor_positive _ _ hz).le,
    by rw [factor_pow_zero]; exact factor_le hz (by norm_num)⟩

theorem physical_lower_rate :
    ∃ C : ℝ,0<C ∧ ∀ᶠ rs in 𝓝[>] (0:ℝ),
      continuumExchangeEnergy - C * factor (19/1000) 1 (logDensity rs) ≤
        thermodynamicEnergy rs - homogeneousHF rs - continuumRingEnergy rs := by
  have hE := ((exactRate z regime (19/1000) 0).smul CostedAnnulus.constant).weaken grows
    (b := 19/1000) (j := 1) (by norm_num)
  obtain ⟨C,hC,h⟩ := rate_constant grows (Asymptotics.IsBigO.sub hE scalar_power)
  refine ⟨C,hC,density_transfer _ ?_⟩
  filter_upwards [h,price_annulus,correlation_lower_on_grids] with p hp he hh
  rw [log_density_radius]
  have hc : CostedAnnulus.constant*factor (19/1000) 0 p.z-p.scalarRemainder≤C*factor (19/1000) 1 p.z :=
    (le_abs_self _).trans hp
  linarith only [he.estimate,hh,hc]

end PowerLower.DensityGrid
end
end Jellium.Scaling

namespace Jellium.PowerUpper.Design
open Scaling UpperGrid DFT UpperGrid.SoftWindow Exchange
noncomputable section
set_option maxHeartbeats 1200000

def allowance (t : ℝ) := factor (1/6653) 0 t

theorem price_envelope : ∀ᶠ p in regime,PricedEnvelope (allowance p.z) p.V.d p.W.Q p.R
    p.V.slope (p.V.profileTolerance p.W.a) (p.V.envelopeScale 1) := by
  have he := grows.eventually ((factor_decay (a := 1/6653) (k := 0) (Or.inl (by norm_num))).eventually
    (Iic_mem_nhds (by norm_num : (0:ℝ)<1/16)))
  have hp := (profile_bound.zeroLimit grows (by norm_num)).eventually (Iic_mem_nhds one_pos)
  have hd := d_bound.eventually_small grows (b := (1/6653)*(4:ℕ)) (j := 0) (by norm_num)
    (by norm_num : (0:ℝ)<1/1000)
  have hQ := Q_bound.eventually_small grows (b := 1/6653) (j := 0) (by norm_num)
    (by norm_num : (0:ℝ)<1/2)
  have hκ := slope_bound.eventually_small grows (b := (1/6653)*(20001/20000:ℝ)) (j := 0) (by norm_num)
    (by norm_num : (0:ℝ)<1/4)
  have hη := tolerance_bound.eventually_small grows (b := 1/6653) (j := 0) (by norm_num) one_pos
  filter_upwards [he,hp,hd,hQ,hκ,hη] with p ha h₀ hm hq hs ht
  have hz := p.pos
  have h₁ : 0≤profileError (Fin 3) (side p.z) p.V.width := by
    unfold profileError; positivity [Real.log_nonneg (show 1≤(side p.z:ℝ)+1 by linarith only [Nat.cast_nonneg (α := ℝ) (side p.z)])]
  have h₂ := pow_le_pow_left₀ (add_nonneg zero_le_one h₁)
    (show 1+profileError (Fin 3) (side p.z) p.V.width≤2 by linarith only [h₀]) 2
  have h : 0<allowance p.z := factor_positive _ _ p.pos
  refine ⟨h,ha,p.V.hd,?_,?_,?_,?_,p.W.tolerance_nonneg,?_,by unfold envelopeScale; positivity,
    by unfold envelopeScale; linarith only [h₂]⟩
  · change 1000*p.d≤(factor (1/6653) 0 p.z)^4
    rw [factor_pow_zero]; linarith only [hm]
  · change p.Q≤factor (1/6653) 0 p.z/2
    linarith only [hq]
  · unfold R allowance
    rw [mul_add,factor_mul _ _ _ _ hz.ne',show (1/6653:ℝ)+ -1/6653=0 by norm_num,
      zero_add,factor_one]
    exact le_add_of_nonneg_right (mul_nonneg h.le (by norm_num))
  · change p.slope≤levelFloor (factor (1/6653) 0 p.z)/4
    have hE : levelFloor (factor (1/6653) 0 p.z) = factor ((1/6653)*(20001/20000:ℝ)) 0 p.z := by
      rw [levelFloor, Real.rpow_def_of_pos (factor_positive (1/6653) 0 p.pos)]
      simp only [factor, zpow_zero, mul_one, Real.log_exp]
      congr 1
      ring
    rw [hE]
    linarith only [hs]
  · rwa [one_mul] at ht

theorem physical_upper_rate :
    ∃ C : ℝ,0<C ∧ ∀ᶠ rs in 𝓝[>] (0:ℝ),
      thermodynamicEnergy rs - homogeneousHF rs - continuumRingEnergy rs ≤
        continuumExchangeEnergy + C * allowance (logDensity rs) := by
  have hρ := rho_rate.eventually_small grows (b := 1/6653) (j := 0) (by norm_num) one_pos
  have hTrial := scaled_trial_remainder_rate.eventually_small grows
    (b := 1/6653) (j := 0) (by norm_num) one_pos
  obtain ⟨C,hC,hGain⟩ := rate_constant grows continuum_cost_rate
  have h_all : ∀ᶠ p : Design in regime,p.W.Regular p.R p.fee ∧ p.W.Control p.N p.R p.ε p.U p.θ ∧
      p.W.rhoError p.prices p.N≤allowance p.z ∧
      (fermiMomentum (physicalRadius p.z))^2/Warp.gasMass*p.V.d^3*p.W.energyResidual p.N p.R p.ε p.U p.θ p.fee≤allowance p.z := by
    filter_upwards [regular_design,admissible_trial,hρ,hTrial] with p h c hr he
    rw [one_mul] at hr he
    exact ⟨h.1,c,hr,he⟩
  let B := |continuumExchangeEnergy|+|PricedEnvelope.constant|
  refine ⟨C+B+|PricedEnvelope.constant|+1,by unfold B; positivity,transfer _ ?_⟩
  filter_upwards [regular_design,uniform h_all,hGain,price_envelope] with p hp hshift hg hx
  rw [log_density_radius]
  have hF : 1+p.R≤3*p.V.boxRadius := by change 1+p.R≤3*(p.R+2+8); linarith only [p.Rlarge]
  have H := p.W.physical_comparison (physicalRadius_pos p.z) p.coupling (m := amount (15001/16632500) p.z) rfl hp.2.1 hF p.V.hγ hp.2.2.1
    (N := p.N) (ε := p.ε) (U := p.U) (θ := p.θ) (D := allowance p.z) (E := allowance p.z) (fun s => hshift s)
  have hx' : p.W.exchangePrice p.R≤continuumExchangeEnergy+PricedEnvelope.constant*allowance p.z := hx.estimate
  have hb := hx'.trans (add_le_add (le_abs_self _) (mul_le_mul_of_nonneg_right (le_abs_self _) hx.pos.le))
  have hB : p.W.exchangePrice p.R≤B := hb.trans
    (add_le_add le_rfl (mul_le_of_le_one_right (abs_nonneg _) (by linarith only [hx.small])))
  have hG : (fermiMomentum (physicalRadius p.z))^2/Warp.gasMass*p.W.continuumError p.R≤C*allowance p.z :=
    (le_abs_self _).trans hg
  linarith only [H,hG,hb,mul_le_mul_of_nonneg_left hB hx.pos.le,hx',
    mul_le_mul_of_nonneg_right (le_abs_self PricedEnvelope.constant) hx.pos.le]

end
end Jellium.PowerUpper.Design

