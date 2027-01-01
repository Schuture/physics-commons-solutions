import QS.Proofs.MagneticTimeAnalytic
import QS.Proofs.JointBoozerFrame
import QS.Lib.AnalyticODE
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.Analytic
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.Deriv
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
Transferring magnetic trajectory analyticity to the parameter with
velocity B/|B|². Only the scalar ordinary differential equation
v'(t) = h(t) is used from the analytic ODE library.
-/
open QS Filter Set Topology Function
noncomputable section
namespace Drift

theorem primitive {h g : ℝ → ℝ} (a : AnalyticAt ℝ h 0)
    (vel : ∀ᶠ t in 𝓝 0, HasDerivAt g (h t) t) : AnalyticAt ℝ g 0 := by
  have ah : AnalyticAt ℝ (fun p : ℝ × ℝ => h p.1) (0,g 0) :=
    AnalyticAt.comp (g := h) a analyticAt_fst
  obtain ⟨ε,pos,v,av,initial,dv⟩ := AnalyticODE.exists_solution ah
  have mem : (0:ℝ) ∈ Ioo (-ε) ε := ⟨neg_lt_zero.mpr pos,pos⟩
  obtain ⟨l,r,m,sub⟩ := mem_nhds_iff_exists_Ioo_subset.mp
    (inter_mem (isOpen_Ioo.mem_nhds mem) vel)
  have diff (t : ℝ) (ht : t ∈ Ioo l r) : HasDerivAt (g-v) 0 t := by
    obtain ⟨ht1,ht2⟩ := sub ht
    have a₁ : HasDerivAt g (h t) t := ht2
    have a₂ : HasDerivAt v (h t) t := dv t ht1
    simpa only [sub_self] using a₁.sub a₂
  apply (av 0 mem).congr
  filter_upwards [isOpen_Ioo.mem_nhds m] with t ht
  have e := isOpen_Ioo.is_const_of_deriv_eq_zero isPreconnected_Ioo
    (fun u hu => (diff u hu).differentiableAt.differentiableWithinAt)
    (fun u hu => (diff u hu).deriv) ht m
  simp only [Pi.sub_apply,initial,sub_self] at e
  exact (sub_eq_zero.mp e).symm

theorem norm_analytic {γ : ℝ → E3} (a : AnalyticAt ℝ γ 0) (ne : γ 0 ≠ 0) :
    AnalyticAt ℝ (fun t => ‖γ t‖) 0 := by
  have c (i : Fin 3) : AnalyticAt ℝ (fun t => γ t i) 0 :=
    ((EuclideanSpace.proj (𝕜 := ℝ) i).analyticAt _).comp a
  have square : AnalyticAt ℝ (fun t => ‖γ t‖ ^ 2) 0 := by
    simp_rw [FillingExample.norm_sq_eq3]
    exact (((c 0).fun_pow 2).add ((c 1).fun_pow 2)).add ((c 2).fun_pow 2)
  have pos := norm_pos_iff.mpr ne
  have pow : AnalyticAt ℝ (fun x : ℝ => x^2) ‖γ 0‖ := analyticAt_id.fun_pow 2
  have der : deriv (fun x : ℝ => x^2) ‖γ 0‖ ≠ 0 := by
    have d : HasDerivAt (fun x : ℝ => x^2) (‖γ 0‖ + ‖γ 0‖) ‖γ 0‖ := by
      simpa only [sq,one_mul,mul_one] using! (hasDerivAt_id' ‖γ 0‖).mul (hasDerivAt_id' ‖γ 0‖)
    rw [d.deriv]
    exact (add_pos pos pos).ne'
  have root : AnalyticAt ℝ Real.sqrt (‖γ 0‖^2) := by
    apply (analyticAt_comp_iff_of_deriv_ne_zero pow der).mp
    apply analyticAt_id.congr
    filter_upwards [lt_mem_nhds pos] with x hx
    exact (Real.sqrt_sq hx.le).symm
  have res := root.comp (f := fun t => ‖γ t‖ ^ 2) square
  simpa only [comp_def,Real.sqrt_sq (norm_nonneg _)] using res

theorem clock {w : ℝ → ℝ} (cw : Continuous w) (pos : ∀ u, 0 < w u) (b : ℝ) :
    ∃ g : ℝ → ℝ, g 0 = b ∧ ∀ᶠ t in 𝓝 0, HasDerivAt g (w (g t)) t := by
  let A (u : ℝ) := ∫ x in b..u, (w x)⁻¹
  have c := cw.inv₀ (fun x => (pos x).ne')
  have d (u : ℝ) : HasDerivAt A (w u)⁻¹ u :=
    intervalIntegral.integral_hasDerivAt_right (c.intervalIntegrable _ _)
      c.aestronglyMeasurable.stronglyMeasurableAtFilter c.continuousAt
  have ds (u : ℝ) : HasStrictDerivAt A (w u)⁻¹ u :=
    hasStrictDerivAt_of_hasDerivAt_of_continuousAt (Eventually.of_forall d) c.continuousAt
  have p (u : ℝ) : 0 < (w u)⁻¹ := inv_pos.mpr (pos u)
  have inc : StrictMono A := strictMono_of_deriv_pos fun u => (d u).deriv.symm ▸ p u
  let g := invFun A
  have left : LeftInverse g A := leftInverse_invFun inc.injective
  have zero : A b = 0 := by simp [A]
  have op : IsOpenMap A := isOpenMap_of_hasStrictDerivAt ds fun u => (p u).ne'
  have nb : A '' univ ∈ 𝓝 0 := zero ▸ op.image_mem_nhds (univ_mem (α := ℝ) (f := 𝓝 b))
  refine ⟨g,zero ▸ left b,?_⟩
  filter_upwards [nb] with t ht
  obtain ⟨u,_,rfl⟩ := ht
  have hg : HasStrictDerivAt g ((w u)⁻¹)⁻¹ (A u) :=
    (ds u).to_local_left_inverse (p u).ne' (Eventually.of_forall left)
  rw [left u]
  simpa only [inv_inv] using hg.hasDerivAt


/-- The parameter u has x'(u) = B/|B|². -/
def Follows (B : E3 → E3) (x : ℝ → E3) :=
  ∀ u, HasDerivAt x ((‖B (x u)‖^2)⁻¹ • B (x u)) u

theorem line_analytic {V : Set E3} {B : E3 → E3} {p : E3 → ℝ} {x : ℝ → E3}
    (eq : IsEquilibrium V B p) (mem : ∀ u, x u ∈ V) (follows : Follows B x) :
    AnalyticOnNhd ℝ (fun u => ‖B (x u)‖) univ := by
  intro b _
  have nz (u) := eq.nonzero (x u) (mem u)
  have cx : Continuous x :=
    continuous_iff_continuousAt.mpr fun u => (follows u).continuousAt
  let w (u : ℝ) := ‖B (x u)‖^2
  have cw : Continuous w :=
    (eq.field_smooth.continuousOn.comp_continuous cx mem).norm.pow 2
  have pos (u) : 0 < w u := sq_pos_of_ne_zero (norm_ne_zero_iff.mpr (nz u))
  obtain ⟨g,gb,dg⟩ := clock cw pos b
  obtain ⟨l,r,lr,inside⟩ := mem_nhds_iff_exists_Ioo_subset.mp dg
  let y := x ∘ g
  have vel (t : ℝ) (ht : t ∈ Ioo l r) : HasDerivAt y (B (y t)) t := by
    have ct : HasDerivAt g (w (g t)) t := inside ht
    have combined := (follows (g t)).scomp t ct
    simpa only [y,w,comp_apply,smul_smul,mul_inv_cancel₀ (show ‖B (x (g t))‖^2 ≠ 0
        from (pos _).ne'), one_smul] using! combined
  have mhd : IsScalarMHD V B p :=
    ⟨eq.isOpen,eq.field_smooth,eq.pressure_smooth,eq.solenoidal,eq.balance⟩
  have traj : IsMagneticTrajectory V B (Ioo l r) y :=
    ⟨isOpen_Ioo,ordConnected_Ioo,⟨0,lr⟩,fun _ _ => mem _,
      fun t ht => (vel t ht).hasDerivWithinAt⟩
  have ay := (MagneticTimeAnalytic.proof V B p mhd).1 _ y traj 0 lr
  have field : AnalyticAt ℝ (B ∘ y) 0 := by
    apply ay.deriv.congr
    filter_upwards [isOpen_Ioo.mem_nhds lr] with t ht
    exact (vel t ht).deriv
  have speed : AnalyticAt ℝ (fun t => ‖B (x (g t))‖) 0 :=
    norm_analytic field (nz _)
  have speed2 : AnalyticAt ℝ (fun t => w (g t)) 0 := speed.fun_pow 2
  have ag := primitive speed2 dg
  have ng : deriv g 0 ≠ 0 := (dg.self_of_nhds.deriv).symm ▸ (pos _).ne'
  have final := (analyticAt_comp_iff_of_deriv_ne_zero
    (g := fun u => ‖B (x u)‖) ag ng).mp speed
  rwa [gb] at final

#print axioms Drift.primitive
#print axioms Drift.norm_analytic
#print axioms Drift.clock
#print axioms Drift.line_analytic
#check Drift.line_analytic
end Drift
end
