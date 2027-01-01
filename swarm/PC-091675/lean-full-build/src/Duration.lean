import Abel
import Mathlib.Analysis.Calculus.DSlope
import Mathlib.MeasureTheory.Function.LocallyIntegrable

/-!
A simple turning point gives a finite duration, and a nontrivial
ordinary bounce has positive duration. This justifies time normalization
and checks that the real integral convention outside the domain of
integrability plays no role for the individual tests.
-/
open Set Filter MeasureTheory Real Function
noncomputable section
namespace Duration

variable {l r h : ℝ} {f : ℝ → ℝ}

theorem arcsine (lr : l < r) :
    IntegrableOn (fun u => 1 / √((u-l)*(r-u))) (Icc l r) := by
  let F (u : ℝ) := arcsin ((2*u-l-r)/(r-l))
  have c : Continuous F := by unfold F; fun_prop
  rw [integrableOn_Icc_iff_integrableOn_Ioc]
  apply intervalIntegral.integrableOn_deriv_of_nonneg c.continuousOn _ (fun x _ => by positivity)
  intro u hu
  obtain ⟨ul,ur⟩ := hu
  have d := sub_pos.mpr lr
  have a := sub_pos.mpr ul
  have b := sub_pos.mpr ur
  have w := mul_pos a b
  have lo : -1 < (2*u-l-r)/(r-l) := (lt_div_iff₀ d).mpr (by linarith)
  have hi : (2*u-l-r)/(r-l) < 1 := (div_lt_iff₀ d).mpr (by linarith)
  have k : √(1-((2*u-l-r)/(r-l))^2) = 2*√((u-l)*(r-u))/(r-l) := by
    have e : 1-((2*u-l-r)/(r-l))^2 = (2*√((u-l)*(r-u))/(r-l))^2 := by
      rw [div_pow,div_pow,mul_pow,Real.sq_sqrt w.le]
      field_simp
      ring
    rw [e,Real.sqrt_sq (by positivity)]
  have der : HasDerivAt (fun x : ℝ => (2*x-l-r)/(r-l)) (2/(r-l)) u := by
    simpa only [mul_one] using ((((hasDerivAt_id' u).const_mul 2).sub_const l).sub_const r).div_const (r-l)
  have t := (Real.hasDerivAt_arcsin lo.ne' hi.ne).comp u der
  convert t using 1
  · rfl
  rw [k]
  have hs := Real.sqrt_pos.mpr w
  field_simp

structure Simple (f : ℝ → ℝ) (h l r : ℝ) : Prop where
  analytic : AnalyticOnNhd ℝ f univ
  pos : ∀ u, 0 < f u
  lr : l < r
  left : f l = h
  right : f r = h
  dl : deriv f l ≠ 0
  dr : deriv f r ≠ 0
  inside : ∀ u ∈ Ioo l r, f u < h

namespace Simple
variable (s : Simple f h l r)
include s

theorem factorization : ∃ W : ℝ → ℝ, Continuous W ∧ (∀ u ∈ Icc l r, 0 < W u) ∧
    ∀ u ∈ Ioo l r, h-f u = ((u-l)*(r-u))*W u := by
  let D := dslope f l
  let G := dslope D r
  have ag : AnalyticOnNhd ℝ G univ := (s.analytic.dslope l).dslope r
  have A (u : ℝ) : (u-l)*D u = f u-h := by
    simpa only [s.left,smul_eq_mul] using sub_smul_dslope f l u
  have atR : D r = 0 :=
    (mul_eq_zero.mp ((A r).trans (sub_eq_zero.mpr s.right))).resolve_left
      (sub_ne_zero.mpr s.lr.ne')
  have E (u : ℝ) : (u-r)*G u = D u := by
    simpa only [smul_eq_mul,atR,sub_zero] using sub_smul_dslope D r u
  have fac (u : ℝ) : h-f u = ((u-l)*(r-u))*G u := by
    rw [mul_assoc,←neg_sub u r,neg_mul,E,mul_neg,A,neg_sub]
  have deriv_formula (u : ℝ) :
      HasDerivAt f ((u-l)*(u-r)*deriv G u + ((u-r)+(u-l))*G u) u := by
    have du := hasDerivAt_id' u
    have d := ((((du.sub_const l).mul (du.sub_const r)).mul
      (ag u (mem_univ _)).differentiableAt.hasDerivAt).const_add h)
    have iden : f = fun x => h + (x-l)*(x-r)*G x := by
      funext x
      rw [mul_assoc,E,A,add_sub_cancel]
    convert d using 1
    · simp only [Pi.mul_apply,one_mul,mul_one]
      ring
  have interior_pos : ∀ u ∈ Ioo l r, 0 < G u := by
    intro u hu
    have pos : 0 < ((u-l)*(r-u))*G u := (fac u) ▸ sub_pos.mpr (s.inside u hu)
    exact pos_of_mul_pos_right pos (mul_nonneg (sub_nonneg.mpr hu.1.le) (sub_nonneg.mpr hu.2.le))
  refine ⟨fun u => |G u|,ag.continuous.abs,?_,fun u hu => by dsimp only; rw [abs_of_pos (interior_pos u hu),fac]⟩
  intro u hu
  apply abs_pos.mpr
  rcases hu.1.eq_or_lt with e | ul
  · subst u
    intro zero
    apply s.dl
    rw [(deriv_formula l).deriv,zero]
    simp
  rcases hu.2.eq_or_lt with e | ur
  · subst u
    intro zero
    apply s.dr
    rw [(deriv_formula r).deriv,zero]
    simp
  exact (interior_pos u ⟨ul,ur⟩).ne'

theorem weighted {g : ℝ → ℝ} (c : Continuous g) :
    IntegrableOn (fun u => g u / (f u * √(h-f u))) (Ioo l r) := by
  obtain ⟨W,cw,pos,fac⟩ := s.factorization
  have continuous : ContinuousOn (fun u => g u / (f u * √(W u))) (Icc l r) :=
    c.continuousOn.div (s.analytic.continuous.mul cw.sqrt).continuousOn
      (fun u hu => (mul_pos (s.pos u) (Real.sqrt_pos.mpr (pos u hu))).ne')
  have int := ((arcsine s.lr).mul_continuousOn continuous isCompact_Icc).mono_set
    Ioo_subset_Icc_self
  apply int.congr_fun _ measurableSet_Ioo
  intro u hu
  have nn := mul_nonneg (sub_nonneg.mpr hu.1.le) (sub_nonneg.mpr hu.2.le)
  dsimp only
  rw [fac u hu,Real.sqrt_mul nn]
  simp only [div_eq_mul_inv,mul_inv_rev]
  ring

theorem positive : 0 <  ∫ u in Ioo l r, (1:ℝ) / (f u * √(h-f u)) := by
  let g (u : ℝ) := (1:ℝ) / (f u * √(h-f u))
  have pos (u : ℝ) (hu : u ∈ Ioo l r) : 0 < g u :=
    one_div_pos.mpr (mul_pos (s.pos u) (Real.sqrt_pos.mpr (sub_pos.mpr (s.inside u hu))))
  have nonneg : 0 ≤ᵐ[volume.restrict (Ioo l r)] g := by
    filter_upwards [ae_restrict_mem measurableSet_Ioo] with u hu
    exact (pos u hu).le
  rw [setIntegral_pos_iff_support_of_nonneg_ae nonneg (s.weighted continuous_const)]
  exact lt_of_lt_of_le (isOpen_Ioo.measure_pos volume (nonempty_Ioo.mpr s.lr))
    (measure_mono fun u hu => ⟨(pos u hu).ne',hu⟩)

#print axioms Duration.Simple.weighted
#print axioms Duration.Simple.positive
#check Duration.Simple.positive
end Simple
end Duration
end
