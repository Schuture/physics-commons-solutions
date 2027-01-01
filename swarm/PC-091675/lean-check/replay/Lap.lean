import Between
import Return

/-!
Pass from the topological section to a repeating component. Pull the
inverse series back to that component and apply the two-circuit result.
-/

open Filter Set Topology Function Powers
noncomputable section
namespace Orbit.Surface

variable {Z : Type*} [TopologicalSpace Z] [CompactSpace Z] (S : Orbit.Surface Z)

theorem lap :
    ∃ P : S.Peak, ∃ k : ℕ, 0 < k ∧
      MapsTo (S.R^[k]) (connectedComponent P) (connectedComponent P) := by
  have components : IsLocallyConstant (connectedComponent : S.Peak → Set S.Peak) := by
    apply (IsLocallyConstant.iff_eventually_eq _).mpr
    intro z
    filter_upwards [S.component_nhds z] with w hw
    exact (connectedComponent_eq hw).symm
  obtain ⟨P⟩ := S.nonempty_peak
  let c (i : ℕ) := connectedComponent (S.R^[i] P)
  have fin : (range c).Finite := components.range_finite.subset
    (by rintro _ ⟨i,rfl⟩; exact ⟨S.R^[i] P,rfl⟩)
  have rep : ∃ i j, i < j ∧ c i = c j := by
    by_contra! no
    apply infinite_range_of_injective _ fin
    intro i j eq
    rcases lt_trichotomy i j with l | e | g
    · exact (no i j l eq).elim
    · exact e
    · exact (no j i g eq.symm).elim
  obtain ⟨i, j, lt, same⟩ := rep
  refine ⟨S.R^[i] P, j-i, Nat.sub_pos_of_lt lt, mapsTo_iff_image_subset.mpr ?_⟩
  apply ((S.R_cont.iterate _).image_connectedComponent_subset (S.R^[i] P)).trans
  rw [← iterate_add_apply, Nat.sub_add_cancel lt.le]
  exact same.symm.subset

theorem advance (P : S.Peak) (k : ℕ) :
    ∃ u : ℝ, 0 ≤ u ∧ (0 < k → 0 < u) ∧ (S.R^[k] P).val = S.T u P.val := by
  induction k with
  | zero =>
    exact ⟨0,le_rfl,fun h => (lt_irrefl _ h).elim,(S.zero _).symm⟩
  | succ n ih =>
    obtain ⟨u, hu, _, eu⟩ := ih
    let t := S.time (S.R^[n] P)
    have pos : 0 < t+u := add_pos_of_pos_of_nonneg (S.next _).1 hu
    refine ⟨t+u, pos.le, fun _ => pos, ?_⟩
    rw [iterate_succ_apply']
    change S.T t (S.R^[n] P).val = _
    rw [eu, S.add]

theorem mass_on_component {Y : Type*} [TopologicalSpace Y] [PreconnectedSpace Y]
    {V : Y → S.Peak} (hV : Continuous V) (x y : Y) :
    S.time (V x) = S.time (V y) ∧ ∀ h ∈ Ioo 0 S.F, S.mass h (V x) = S.mass h (V y) := by
  exact ⟨(S.time_local.comp_continuous hV).apply_eq_of_preconnectedSpace x y,
    fun _ hh => ((S.mass_local hh).comp_continuous hV).apply_eq_of_preconnectedSpace x y⟩

def pull {Y : Type*} [TopologicalSpace Y]
    (I : GapReturn.Inverse S.Peak) {V : Y → S.Peak} (hV : Continuous V) : GapReturn.Inverse Y where
  m := I.m ∘ V
  g := I.g ∘ V
  c := I.c ∘ V
  pos := fun y => I.pos (V y)
  lower := fun y => hV.continuousAt.eventually (I.lower (V y))
  series := fun y => I.series (V y)
  zero := fun y => I.zero (V y)
  leading := fun y => I.leading (V y)
  cont := by
    intro y i
    exact (I.cont (V y) i).comp hV.continuousWithinAt (fun _ h => h)

def Law (I : GapReturn.Inverse S.Peak) (M : ℕ) :=
  ∀ P : S.Peak, ∀ᶠ t in 𝓝[>] (0 : ℝ),
    S.time P - S.mass (S.F-t^M) P =
    deficit (I.g P) (I.g (S.R P)) (I.m P) (I.m (S.R P)) t

omit [CompactSpace Z] in
theorem low {M : ℕ} (hm : 0 < M) :
    ∀ᶠ t in 𝓝[>] (0 : ℝ), S.F - t^M ∈ Ioo 0 S.F := by
  have ct : Continuous (fun t : ℝ => t^M) := continuous_id.pow M
  have le : (0 : ℝ)^M < S.F := by rw [zero_pow hm.ne']; exact S.attained
  filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds
    (ct.continuousAt.eventually (gt_mem_nhds le))] with t ht h
  exact ⟨sub_pos.mpr h, sub_lt_self _ (pow_pos (show 0 < t from ht) _)⟩

theorem twice (I : GapReturn.Inverse S.Peak) {M : ℕ} (hm : 0 < M) (law : S.Law I M) :
    ∃ P Q : S.Peak, (∃ u > 0, Q.val = S.T u P.val) ∧
      I.m Q = I.m P ∧ I.g Q =ᶠ[𝓝 0] I.g P := by
  obtain ⟨P,k,hk,maps⟩ := S.lap
  let C := connectedComponent P
  let _ : CompactSpace C := isCompact_iff_compactSpace.mp isClosed_connectedComponent.isCompact
  let _ : PreconnectedSpace C := isPreconnected_iff_preconnectedSpace.mp
    isPreconnected_connectedComponent
  let x : C := ⟨P, mem_connectedComponent⟩
  let T (y : C) : C := ⟨S.R^[k] y.val, maps y.property⟩
  let V (i : ℕ) (y : C) := S.R^[i] y.val
  have cv (i) : Continuous (V i) := (S.R_cont.iterate i).comp continuous_subtype_val
  let X (i : ℕ) := S.pull I (cv i)
  have step (i : ℕ) (y : C) : V (i+1) y = S.R (V i y) := iterate_succ_apply' _ _ _
  have laws (i : ℕ) (_ : i < k) : GapReturn.Same (X i) (X (i+1)) := by
    intro y z
    have same := S.mass_on_component (cv i) y z
    filter_upwards [law (V i y), law (V i z), S.low hm] with t hy hz ht
    change deficit (I.g (V i y)) (I.g (V (i+1) y)) (I.m (V i y)) (I.m (V (i+1) y)) t =
      deficit (I.g (V i z)) (I.g (V (i+1) z)) (I.m (V i z)) (I.m (V (i+1) z)) t
    rw [step, step, ← hy, ← hz, same.1, same.2 _ ht]
  have same := GapReturn.return_germ k hk T X laws (fun _ => rfl) (fun _ => rfl) x
  refine ⟨P, (T (T x)).val, ?_, same⟩
  obtain ⟨u, _, hu, eq⟩ := S.advance P (k+k)
  rw [iterate_add_apply] at eq
  exact ⟨u, hu (by omega), eq⟩

#print axioms Orbit.Surface.twice
#check Orbit.Surface.twice

end Orbit.Surface
end
