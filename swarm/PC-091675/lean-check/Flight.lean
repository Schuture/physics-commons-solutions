import TimeChange
/-! Ordinary zeroth-order motion in physical time. With mass m and magnetic
moment μ positive and charge e nonzero, take a = √(2μ/m) and q = μ/e.
The drift terms have coefficients m/e = 2q/a² and μ/e = q. -/
noncomputable section
open QS Set MeasureTheory Drift
namespace Verification
variable {S V : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {I : Set ℝ}
    {a q T : ℝ} {z : ℝ → E3} {v : ℝ → ℝ}

def acceleration (B : E3 → E3) (a : ℝ) (y : E3) :=
  -(a^2/2) * fderiv ℝ (fun x => ‖B x‖) y (unitB B y)

def driftRate (B : E3 → E3) (s : E3 → ℝ) (a q : ℝ) (y : E3) (w : ℝ) :=
  inner ℝ (((2*q/a^2)*w^2/‖B y‖) • perpCurl B y +
    (q/‖B y‖) • cross (unitB B y) (gradient (fun x => ‖B x‖) y)) (gradient s y)

def Leg (S : Set E3) (B : E3 → E3) (a T : ℝ) (z : ℝ → E3) (v : ℝ → ℝ) :=
  ∀ t ∈ Icc (0:ℝ) T, z t ∈ S ∧
    HasDerivWithinAt z (v t • unitB B (z t)) (Icc 0 T) t ∧
    HasDerivWithinAt v (acceleration B a (z t)) (Icc 0 T) t

/-- Every closed trajectory, written in two equal time intervals.
Both position and parallel velocity match at both joins. -/
def PeriodTests (S : Set E3) (B : E3 → E3) (s : E3 → ℝ) (a q : ℝ) :=
  ∀ T : ℝ, 0 < T → ∀ (z y : ℝ → E3) (v w : ℝ → ℝ),
    Leg S B a T z v → Leg S B a T y w →
    z T = y 0 → v T = w 0 → y T = z 0 → w T = v 0 →
    ((∫ t in (0:ℝ)..T, driftRate B s a q (z t) (v t)) +
     (∫ t in (0:ℝ)..T, driftRate B s a q (y t) (w t))) / (2*T) = 0

theorem reverse_leg (h : Leg S B a T z v) :
    Leg S B a T (fun t => z (T-t)) (fun t => -v (T-t)) := by
  intro t ht
  let r := fun u => T-u
  have maps : MapsTo r (Icc 0 T) (Icc 0 T) := fun _ hu =>
    ⟨sub_nonneg.mpr hu.2,sub_le_self _ hu.1⟩
  have dr : HasDerivWithinAt r (-1) (Icc 0 T) t :=
    ((hasDerivAt_id' t).const_sub T).hasDerivWithinAt
  obtain ⟨mem,dx,dv⟩ := h (r t) (maps ht)
  refine ⟨mem, ?_, ?_⟩
  · simpa only [neg_smul,one_smul,Function.comp_def,r] using dx.scomp t dr maps
  · simpa only [Function.comp_def,Pi.neg_def,mul_neg_one,neg_neg,r] using (dv.comp t dr maps).neg

theorem outbound_zero (av : PeriodTests S B s a q) (pos : 0 < T)
    (out : Leg S B a T z v) (l : v 0 = 0) (r : v T = 0) :
    (∫ t in (0:ℝ)..T, driftRate B s a q (z t) (v t)) = 0 := by
  have eq := av T pos _ _ _ _ out (reverse_leg out)
    (by simp) (by simp [r]) (by simp) (by simp [l])
  have even (x : E3) (w : ℝ) : driftRate B s a q x (-w) = driftRate B s a q x w := by
    simp only [driftRate,neg_sq]
  simp_rw [even] at eq
  have symm := intervalIntegral.integral_comp_sub_left (a := (0:ℝ)) (b := T)
    (fun t => driftRate B s a q (z t) (v t)) T
  rw [sub_self, sub_zero] at symm
  rw [symm] at eq
  linarith [(div_eq_zero_iff.mp eq).resolve_right (by positivity)]

theorem rate_eq (B : E3 → E3) (s : E3 → ℝ) (ap : 0 < a) (q : ℝ)
    {x : E3} {h : ℝ} (less : ‖B x‖ < h) :
    driftRate B s a q x (a * Real.sqrt (h - ‖B x‖)) = q * radial B s h x := by
  rw [driftRate,inner_add_left,real_inner_smul_left,real_inner_smul_left,
    mul_pow,Real.sq_sqrt (sub_nonneg.mpr less.le), radial]
  have key : 2*q/a^2*(a^2*(h-‖B x‖)) = 2*q*(h-‖B x‖) := by field_simp
  rw [key]
  ring

/-- Given the time change, the outbound path obeys both equations even
at the endpoints. -/
theorem outbound_leg (band : IsRegularBand V B p s I)
    (sub : S ⊆ V) {x : ℝ → E3} (mem : ∀ u, x u ∈ S) (vel : Follows B x)
    {h l r : ℝ} (inside : ∀ u ∈ Ioo l r, ‖B (x u)‖ < h)
    (pos : 0 < T) {u : ℝ → ℝ} (cu : ContinuousOn u (Icc 0 T))
    (der : ∀ t ∈ Ioo 0 T, u t ∈ Ioo l r ∧
      HasDerivAt u (‖B (x (u t))‖ * (a * Real.sqrt (h - ‖B (x (u t))‖))) t) :
    Leg S B a T (fun t => x (u t)) (fun t => a * Real.sqrt (h - ‖B (x (u t))‖)) := by
  let z := x ∘ u
  let f (y : ℝ) := ‖B (x y)‖
  let v (t : ℝ) := a * Real.sqrt (h - f (u t))
  have frame := QS.JointBoozer.frameHyp_of_band band
  have cx : Continuous x := continuous_iff_continuousAt.mpr fun y => (vel y).continuousAt
  have nz (y : ℝ) := frame.nonzero _ (sub (mem y))
  have cB (y : ℝ) := frame.contDiffAt_field (sub (mem y))
  have cf : Continuous f := (line_analytic band.equilibrium (fun y => sub (mem y)) vel).continuous
  have cz : ContinuousOn z (Icc 0 T) := cx.comp_continuousOn cu
  have cv : ContinuousOn v (Icc 0 T) :=
    continuousOn_const.mul (continuousOn_const.sub (cf.comp_continuousOn cu)).sqrt
  have cb : Continuous (fun y => unitB B (x y)) := by
    exact (cf.inv₀ fun y => norm_ne_zero_iff.mpr (nz y)).smul
      (continuous_iff_continuousAt.mpr fun y => (cB y).continuousAt.comp (f := x) cx.continuousAt)
  have ca : Continuous (fun y => acceleration B a (x y)) := by
    have cd : Continuous (fun y => fderiv ℝ (fun z => ‖B z‖) (x y)) :=
      continuous_iff_continuousAt.mpr fun y =>
        (((cB y).norm ℝ (nz y)).continuousAt_fderiv (by simp)).comp (f := x) cx.continuousAt
    exact continuous_const.mul (cd.clm_apply cb)
  have dx (t : ℝ) (ht : t ∈ Ioo 0 T) :
      HasDerivAt z (v t • unitB B (z t)) t := by
    have h0 := norm_ne_zero_iff.mpr (nz (u t))
    have d := (vel (u t)).scomp t (der t ht).2
    rw [smul_smul] at d
    have key : (f (u t) * v t) * (f (u t)^2)⁻¹ = v t * (f (u t))⁻¹ := by
      have hh : f (u t) ≠ 0 := h0
      field_simp
    change HasDerivAt z (((f (u t)*v t)*(f (u t)^2)⁻¹) • B (z t)) t at d
    rw [key, mul_smul] at d
    exact d
  have dv (t : ℝ) (ht : t ∈ Ioo 0 T) :
      HasDerivAt v (acceleration B a (z t)) t := by
    have d := (((cB (u t)).norm ℝ (nz _)).differentiableAt
      (by simp)).hasFDerivAt.comp_hasDerivAt t (dx t ht)
    have hn := sub_pos.mpr (inside _ (der t ht).1)
    have h0 : Real.sqrt (h - ‖B (z t)‖) ≠ 0 := (Real.sqrt_pos.mpr hn).ne'
    have dt := (((d.const_sub h).sqrt hn.ne')).const_mul a
    change HasDerivAt v _ t at dt
    rw [map_smul, smul_eq_mul] at dt
    convert dt using 1
    let j := fderiv ℝ (fun y => ‖B y‖) (z t) (unitB B (z t))
    change -(a^2/2) * j =
      a * (-(a * Real.sqrt (h - ‖B (z t)‖) * j) / (2 * Real.sqrt (h - ‖B (z t)‖)))
    field_simp
  intro t ht
  exact ⟨mem _, extend_leg pos cz (cv.smul (cb.comp_continuousOn cu)) dx t ht,
    extend_leg pos cv (ca.comp_continuousOn cu) dv t ht⟩

end Verification

#print Verification.driftRate
#print Verification.acceleration
#print Verification.Leg
#print Verification.PeriodTests
#print axioms Verification.reverse_leg
#print axioms Verification.outbound_zero
#print axioms Verification.outbound_leg
#print axioms Verification.rate_eq
