import Section

/-!
The set K of all points attaining the maximum is a compact topological
section. Its components are open in K. Every orbit meets it again.
-/

open Filter Topology Set
noncomputable section
namespace Orbit.Surface
variable {Z : Type*} [TopologicalSpace Z] (S : Orbit.Surface Z)

abbrev Peak := {z : Z // S.f z = S.F}

instance nonempty_peak : Nonempty S.Peak := by
  obtain ⟨z, hz⟩ := S.peak
  exact ⟨z,hz⟩

def Next (P : S.Peak) (u : ℝ) : Prop :=
  0 < u ∧ S.line P.val u = S.F ∧ ∀ t ∈ Ioo 0 u, S.line P.val t < S.F

theorem next_unique (P : S.Peak) {u v : ℝ} (hu : S.Next P u) (hv : S.Next P v) :
    u = v := by
  rcases lt_trichotomy u v with l | eq | g
  · exact ((hv.2.2 _ ⟨hu.1, l⟩).ne hu.2.1).elim
  · exact eq
  · exact ((hu.2.2 _ ⟨hv.1, g⟩).ne hv.2.1).elim

variable [CompactSpace Z]

instance peak_compact : CompactSpace S.Peak :=
  isCompact_iff_compactSpace.mp (isClosed_eq S.cont (continuous_const (y := S.F))).isCompact

theorem through (P : S.Peak) {a b : ℝ} (ab : (0 : ℝ) ∈ Ioo a b) :
    ∃ l ∈ Ioo a 0, ∃ r ∈ Ioo 0 b, ∃ p : ℝ → ℝ, p 0 = 0 ∧
      ∀ᶠ y in 𝓝 0, S.GraphAt P.val l r p y :=
  S.section_at P.val ((S.initial P.val).trans P.property) ab

theorem forward (P : S.Peak) (z : Z) : ∃ u > 0, S.line z u = S.F := by
  obtain ⟨l, hl, r, hr, p, _, ev⟩ :=
    S.through P (show (0 : ℝ) ∈ Ioo (-1) 1 from ⟨by norm_num, one_pos⟩)
  have nb := S.box P.val (Ioo l r) _ (Ioo_mem_nhds hl.2 hr.1) ev
  obtain ⟨u, hu, y, hy, v, hv, eq⟩ := S.many z _ _ (mem_of_mem_nhds nb) nb (r-l)
  have hit : S.GraphAt P.val l r p y := hy
  refine ⟨p y - v + u, by linarith [hit.2.1.1, hv.2], ?_⟩
  unfold line
  rw [← S.add, eq, S.add, sub_add_cancel]
  exact hit.2.2.1

theorem first (P : S.Peak) : ∃ u, S.Next P u := by
  obtain ⟨v, hv, eq⟩ := S.forward P P.val
  let A := {x ∈ Ioc 0 v | S.line P.val x = S.F}
  have fin : A.Finite :=
    ((S.along P.val).level (a := 0) (b := v) S.F).subset
      (fun _ hx => ⟨Ioc_subset_Icc_self hx.1, hx.2⟩)
  obtain ⟨u, hu, hmin⟩ := fin.isCompact.exists_isMinOn (show A.Nonempty from
    ⟨v, ⟨hv, le_rfl⟩, eq⟩) continuousOn_id
  refine ⟨u, hu.1.1, hu.2, ?_⟩
  intro t ht
  apply (S.upper _).lt_of_ne
  intro ht'
  exact ht.2.not_ge (hmin (show t ∈ A from ⟨⟨ht.1,ht.2.le.trans hu.1.2⟩, ht'⟩))

def time (P : S.Peak) := (S.first P).choose
theorem next (P : S.Peak) : S.Next P (S.time P) := (S.first P).choose_spec
def R (P : S.Peak) : S.Peak := ⟨S.T (S.time P) P.val, (S.next P).2.1⟩

omit [CompactSpace Z] in
/-- Every small patch of the graph contains a neighbourhood in K. -/
theorem graph_neighborhood (P : S.Peak) {l r : ℝ} (hl : l < 0) (hr : 0 < r)
    {p : ℝ → ℝ} {E : S.Peak → Prop}
    (ev : ∀ᶠ y in 𝓝 0, S.GraphAt P.val l r p y ∧
      ∀ Q : S.Peak, Q.val = S.point P.val y (p y) → E Q) :
    ∀ᶠ Q in 𝓝 P, E Q := by
  have nb := S.box P.val (Ioo l r) _ (Ioo_mem_nhds hl hr) ev
  filter_upwards [continuous_subtype_val.continuousAt (x := P) nb] with Q hq
  obtain ⟨y, hy, u, hu, eq⟩ := hq
  apply hy.2 Q
  have top : S.sheet P.val y u = S.F := by
    change S.f (S.T u (S.C P.val y)) = S.F
    rw [← eq]
    exact Q.property
  exact eq.trans (congrArg (S.point P.val y) (hy.1.2.2.2 u (Ioo_subset_Icc_self hu) top))

theorem component_nhds (P : S.Peak) : connectedComponent P ∈ 𝓝 P := by
  obtain ⟨l, hl, r, hr, p, zero, ev⟩ :=
    S.through P (show (0 : ℝ) ∈ Ioo (-1) 1 from ⟨by norm_num, one_pos⟩)
  obtain ⟨a,b,ab,ok⟩ := mem_nhds_iff_exists_Ioo_subset.mp ev
  let Y := Ioo a b
  let _ : PreconnectedSpace Y := isPreconnected_iff_preconnectedSpace.mp isPreconnected_Ioo
  let g (y : Y) : S.Peak := ⟨S.point P.val y.val (p y.val), (ok y.property).2.2.1⟩
  have cp : ContinuousOn p Y := fun _ hy => (ok hy).1.continuousWithinAt
  have cg : Continuous g := by
    have pc := continuousOn_iff_continuous_domRestrict.mp cp
    exact ((S.point_cont P.val).comp (continuous_subtype_val.prodMk pc)).subtype_mk _
  have mem : P ∈ range g := by
    refine ⟨⟨0, ab⟩, Subtype.ext ?_⟩
    change S.T (p 0) (S.C P.val 0) = P.val
    rw [zero, S.origin, S.zero]
  have sub : range g ⊆ connectedComponent P :=
    (isPreconnected_range cg).subset_connectedComponent mem
  apply S.graph_neighborhood P hl.2 hr.1 (p := p)
  filter_upwards [isOpen_Ioo.mem_nhds ab] with y hy
  exact ⟨ok hy, fun Q eq => sub ⟨⟨y,hy⟩, Subtype.ext eq.symm⟩⟩

#print axioms Orbit.Surface.first
#print axioms Orbit.Surface.component_nhds
#check Orbit.Surface.component_nhds

end Orbit.Surface
end
