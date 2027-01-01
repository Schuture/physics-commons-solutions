import Orders
import Periodic

/-!
Main formal result. For a nonconstant strength on an abstract surface
with the straight-flow and bounce hypotheses in Surface.lean, there is
a positive time which preserves the strength at EVERY point. Joint
analyticity of the strength and a decomposition into well families
are both absent from the hypotheses.
-/
open Filter Set Topology
noncomputable section
namespace Powers

variable {X : Type*} [TopologicalSpace X] {F : X → ℝ → ℝ}

theorem stratum (h : Family F) (d : X → ℕ)
    (first : ∀ x, Leading (taylor (F x)) (d x))
    (hd : ∀ x, 0 < d x ∧ 0 < taylor (F x) (d x))
    {G : X → ℝ → ℝ} {C : X → ℕ → ℝ}
    (br : ∀ x, IsBranch (unit (d x) (hd x).1) (F x) (taylor (F x)) (G x) (C x))
    (x : X) (n : ℕ) : ContinuousWithinAt (fun y => C y n) {y | d y = d x} x := by
  let U := {y | d y = d x}
  have ref (y : U) : d y.val = d x := y.property
  have pos (y : U) : 0 < taylor (F y.val) (d x) := by
    rw [← ref y]
    exact (hd y.val).2
  have lead (y : U) : Leading (taylor (F y.val)) (d x) := by
    rw [← ref y]
    exact first y.val
  have lift (y : X) (k : ℕ) (hk : 0 < k) (eq : d y = k) :
      IsBranch (unit k hk) (F y) (taylor (F y)) (G y) (C y) := by
    subst k
    exact br y
  let root := unit (d x) (hd x).1
  have ok (y : U) : IsBranch root (F y.val) (taylor (F y.val)) (G y.val) (C y.val) :=
    lift y.val _ _ (ref y)
  have cont : CoeffCont (fun y : U => taylor (F y.val)) :=
    fun i => (h.cont i).comp continuous_subtype_val
  have result : CoeffCont (fun y : U => C y.val) :=
    continuity root (fun y : U => h.expr y.val) lead pos cont ok
  have onSet : ContinuousOn (fun y => C y n) U :=
    continuousOn_iff_continuous_domRestrict.mpr (result n)
  exact onSet x rfl

theorem Family.construct [CompactSpace X] (h : Family F) :
    ∃ (I : GapReturn.Inverse X) (M : ℕ), 0 < M ∧
      ∀ x, ∀ᶠ t in 𝓝[>] (0:ℝ),
        0 < I.g x (t ^ I.m x) ∧ I.g x (-(t ^ I.m x)) < 0 ∧
        F x (I.g x (t ^ I.m x)) = t^M ∧ F x (I.g x (-(t ^ I.m x))) = t^M := by
  obtain ⟨d, first, hd, upper⟩ := h.orders
  obtain ⟨M, hM, dv⟩ := denominator d (fun x => (hd x).1) upper
  obtain ⟨pos, lower, eq⟩ := reindex hM dv upper
  choose G C br using fun x => branch_exists (unit (d x) (hd x).1) (h.expr x)
    (first x) (hd x).2
  have on_order (x : X) (i : ℕ) :
      ContinuousWithinAt (fun y => C y i) {y | M / d y = M / d x} x :=
    (stratum h d first hd br x i).mono (fun y hy => eq x y hy)
  let I : GapReturn.Inverse X :=
    ⟨fun x => M / d x, G, C, pos, lower, fun x => (br x).series,
      fun x => (br x).series.at_zero.symm.trans (br x).zero, fun x => (br x).pos, on_order⟩
  refine ⟨I, M, hM, ?_⟩
  exact fun x => (br x).both (h.expr x) (first x) (h.origin x) (h.pos x)
    (pos x) (Nat.div_mul_cancel (dv x))

end Powers
namespace Orbit.Surface

variable {Z : Type*} [TopologicalSpace Z] (S : Orbit.Surface Z)

/-- Smoothness in straight coordinates gives this continuity of the
ordinary time derivatives at the points of the maximum set. -/
def TaylorContinuous : Prop :=
  ∀ n, Continuous (fun P : S.Peak =>
    iteratedDeriv n (fun u => S.F - S.f (S.T u P.val)) 0)

theorem losses (ct : S.TaylorContinuous) :
    Powers.Family (fun (P : S.Peak) u => S.F - S.f (S.T u P.val)) := by
  refine ⟨fun P => analyticOnNhd_const.sub (S.along _).analytic, ?_,
    fun P => sub_eq_zero.mpr ((S.initial P.val).trans P.property).symm,
    fun _ _ => sub_nonneg.mpr (S.upper _), ct⟩
  intro P
  obtain ⟨x,y,ne⟩ := (S.along P.val).varies
  by_contra! all
  exact ne ((sub_eq_zero.mp (all x)).symm.trans (sub_eq_zero.mp (all y)))

variable [CompactSpace Z]

/-- Single-surface theorem through the positive-period conclusion.
All input hypotheses are in Surface and TaylorContinuous. -/
theorem period (ct : S.TaylorContinuous) :
    ∃ u > 0, ∀ z, S.f (S.T u z) = S.f z := by
  obtain ⟨I, M, hm, r⟩ := (S.losses ct).construct
  apply S.period_of_inverse I hm
  intro P
  filter_upwards [r P] with t ht
  have flip (a b c : ℝ) (h : a-b = c) : b = a-c := by linarith
  exact ⟨ht.1, ht.2.1, flip _ _ _ ht.2.2.1, flip _ _ _ ht.2.2.2⟩

#print axioms Powers.Family.construct
#print axioms Orbit.Surface.period
#check Orbit.Surface.period

end Orbit.Surface
end
