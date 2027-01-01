import Deficit

/-!
With identical inverse germs at one pair of forward hits, analyticity
along time and density give a period valid on the entire surface.
-/

open Filter Topology Set
noncomputable section
namespace Orbit.Surface
variable {Z : Type*} [TopologicalSpace Z] (S : Orbit.Surface Z)

theorem identify (I : GapReturn.Inverse S.Peak) {M : ℕ} (roots : S.Roots I M)
    (P Q : S.Peak) (same : I.m Q = I.m P) (inv : I.g Q =ᶠ[𝓝 0] I.g P) :
    S.line Q.val = S.line P.val := by
  let h (t : ℝ) := I.g P (t^(I.m P))
  have approach : Tendsto h (𝓝[>] 0) (𝓝[≠] 0) := by
    apply tendsto_nhdsWithin_iff.mpr
    refine ⟨(S.g_tend I P).comp (p_tend (I.pos P)), ?_⟩
    exact (roots P).mono fun _ hp => hp.1.ne'
  apply (S.along Q.val).analytic.eq_of_frequently_eq (S.along P.val).analytic
    (z₀ := 0) (approach.frequently _)
  apply Eventually.frequently
  filter_upwards [roots P, roots Q, (p_tend (I.pos P)).eventually inv] with t p q e
  have qe := q.2.2.1
  rw [same, e] at qe
  exact qe.trans p.2.2.1.symm

theorem extend (P : S.Peak) {u : ℝ} (eq : S.line (S.T u P.val) = S.line P.val) :
    ∀ z, S.f (S.T u z) = S.f z := by
  intro z
  by_contra ne
  have cont : Continuous (fun w => S.f (S.T u w)) :=
    S.cont.comp (S.flow.comp (continuous_const.prodMk continuous_id))
  have ev : ∀ᶠ w in 𝓝 z, S.f (S.T u w) ≠ S.f w :=
    (cont.continuousAt.ne_iff_eventually_ne S.cont.continuousAt).mp ne
  obtain ⟨t, _, neq⟩ := S.many P.val _ z ev.self_of_nhds ev 0
  apply neq
  rw [S.add, add_comm, ← S.add]
  exact congrFun eq t

variable [CompactSpace Z]

theorem period_of_inverse (I : GapReturn.Inverse S.Peak) {M : ℕ} (hm : 0 < M)
    (roots : S.Roots I M) : ∃ u > 0, ∀ z, S.f (S.T u z) = S.f z := by
  obtain ⟨P, Q, ⟨u, hu, hit⟩, same, ge⟩ := S.twice I hm (S.law I M hm roots)
  have eq := S.identify I roots P Q same ge
  rw [hit] at eq
  exact ⟨u, hu, S.extend P eq⟩

#print axioms Orbit.Surface.period_of_inverse
#check Orbit.Surface.period_of_inverse

end Orbit.Surface
end
