import Bounce
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Topology.LocallyConstant.Basic
import Mathlib.SetTheory.Cardinal.Finite

/-!
The regular crossing argument in §4. The parameter type can be taken to be
the open transverse interval. The variable in the compact set is the real
line parameter u, and the relation states that the strength equals h.
-/

open Filter Set Topology

namespace Crossings
variable {Y : Type*} [TopologicalSpace Y] {K : Set ℝ} {y : Y}
    {D : Y → ℝ → Prop}

/-- Compactness makes a condition in a neighbourhood of each point of a
slice valid simultaneously at every point of the slice. -/
theorem uniform (hk : IsCompact K) (p : Y → ℝ → Prop)
    (ev : ∀ x ∈ K, ∀ᶠ z in 𝓝 (y,x), p z.1 z.2) :
    ∀ᶠ t in 𝓝 y, ∀ x ∈ K, p t x := by
  have hm : {z : Y × ℝ | p z.1 z.2} ∈ (𝓝 y) ×ˢ (𝓝ˢ K) := by
    apply hk.mem_prod_nhdsSet_of_forall
    intro x hx
    rw [← nhds_prod_eq]
    exact ev x hx
  obtain ⟨s, hs, t, ht, sub⟩ := mem_prod_iff.mp hm
  filter_upwards [hs] with b hb
  exact fun x hx => sub (show (b, x) ∈ s ×ˢ t from ⟨hb, subset_of_mem_nhdsSet ht hx⟩)

/-- A simple crossing has a local root and no other nearby root.
Away from the neighbourhood the representative g can be arbitrary. -/
def Branch (D : Y → ℝ → Prop) (K : Set ℝ) (y : Y) (x : ℝ) : Prop :=
  ∃ g : Y → ℝ, g y = x ∧ ContinuousAt g y ∧
    (∀ᶠ t in 𝓝 y, g t ∈ K ∧ D t (g t)) ∧
    ∀ᶠ z in 𝓝 (y, x), D z.1 z.2 → z.2 = g z.1

structure Simple (D : Y → ℝ → Prop) (K : Set ℝ) : Prop where
  off : ∀ y x, x ∈ K → ¬ D y x → ∀ᶠ z in 𝓝 (y, x), ¬ D z.1 z.2
  branch : ∀ y x, x ∈ K → D y x → Branch D K y x
  finite : ∀ y, {x ∈ K | D y x}.Finite

noncomputable def count (D : Y → ℝ → Prop) (K : Set ℝ) (y : Y) :=
  Nat.card {x : ℝ // x ∈ K ∧ D y x}

theorem local_count (h : Simple D K) (hk : IsCompact K) :
    IsLocallyConstant (count D K) := by
  apply (IsLocallyConstant.iff_eventually_eq _).mpr
  intro y
  let Z := {x : ℝ // x ∈ K ∧ D y x}
  let _ : Finite Z := (h.finite y).to_subtype
  have hb (x : Z) := h.branch y x.val x.property.1 x.property.2
  unfold Branch at hb
  choose g eq ct ok single using hb
  have unique (x x' : Z) : ∀ᶠ b in 𝓝 y, g x b = g x' b → x = x' := by
    by_cases he : x = x'
    · exact Eventually.of_forall fun _ _ => he
    · have ne : g x y ≠ g x' y := by rw [eq, eq]; exact fun hx => he (Subtype.ext hx)
      filter_upwards [((ct x).ne_iff_eventually_ne (ct x')).mp ne] with b hb'
      exact fun eq' => (hb' eq').elim
  have onto : ∀ᶠ b in 𝓝 y, ∀ x ∈ K, D b x → ∃ r : Z, g r b = x := by
    apply uniform hk (fun b x => D b x → ∃ r : Z, g r b = x)
    intro x hx
    by_cases hd : D y x
    · let z : Z := ⟨x, hx, hd⟩
      filter_upwards [single z] with a ha
      exact fun hr => ⟨z, (ha hr).symm⟩
    · filter_upwards [h.off y x hx hd] with a ha
      exact fun hr => (ha hr).elim
  have inj : ∀ᶠ b in 𝓝 y, ∀ x x' : Z, g x b = g x' b → x = x' :=
    eventually_all.mpr fun x => eventually_all.mpr (unique x)
  have all : ∀ᶠ b in 𝓝 y, ∀ x : Z, g x b ∈ K ∧ D b (g x b) :=
    eventually_all.mpr ok
  filter_upwards [inj, onto, all] with b hi ho ha
  let j : Z → {x : ℝ // x ∈ K ∧ D b x} := fun x => ⟨g x b, ha x⟩
  have bij : Function.Bijective j := by
    refine ⟨fun x x' he => hi x x' (congrArg Subtype.val he), ?_⟩
    intro z
    obtain ⟨x, hx⟩ := ho z.val z.property.1 z.property.2
    exact ⟨x, Subtype.ext hx⟩
  exact Nat.card_congr (Equiv.ofBijective j bij).symm

theorem invariant [PreconnectedSpace Y] (h : Simple D K) (hk : IsCompact K) (y y' : Y) :
    count D K y = count D K y' :=
  (local_count h hk).apply_eq_of_preconnectedSpace y y'

variable {f : Y → ℝ → ℝ} {x h a b : ℝ}

theorem select (hd : D y x)
    (persistent : ∀ V ∈ 𝓝 x, ∀ᶠ t in 𝓝 y, ∃ u ∈ V, D t u)
    (U : Set ℝ) (hu : U ∈ 𝓝 x) (sub : U ⊆ K)
    (unique : ∀ᶠ t in 𝓝 y, ∀ u ∈ U, ∀ v ∈ U, D t u → D t v → u = v) :
    Branch D K y x := by
  classical
  let g (t : Y) := if e : ∃ u ∈ U, D t u then e.choose else x
  have pick (t : Y) (ht : ∃ u ∈ U, D t u) : g t ∈ U ∧ D t (g t) := by
    simp only [g, dite_eq_left ht]
    exact ht.choose_spec
  have atY : g y = x := by
    have h1 := pick y (persistent U hu).self_of_nhds
    exact unique.self_of_nhds _ h1.1 _ (mem_of_mem_nhds hu) h1.2 hd
  refine ⟨g, atY, ?_, ?_, ?_⟩
  · rw [ContinuousAt, atY]
    intro V hV
    change ∀ᶠ t in 𝓝 y, g t ∈ V
    filter_upwards [unique, persistent U hu, persistent (U ∩ V) (inter_mem hu hV)]
      with t ht he hr
    obtain ⟨u, ⟨hu', hv⟩, hd'⟩ := hr
    obtain ⟨h1, h2⟩ := pick t he
    rwa [ht (g t) h1 u hu' h2 hd']
  · filter_upwards [persistent U hu] with t ht
    exact ⟨sub (pick t ht).1, (pick t ht).2⟩
  · rw [nhds_prod_eq]
    filter_upwards [prod_mem_prod (unique.and (persistent U hu)) hu] with z hz
    obtain ⟨⟨ht, he⟩, hm⟩ := hz
    exact fun hr => ht _ hm _ (pick z.1 he).1 hr (pick z.1 he).2

theorem persists (hc : Continuous (Function.uncurry f))
    (U : Set ℝ) (hu : U ∈ 𝓝 x)
    (strict : StrictMonoOn (f y) U ∨ StrictAntiOn (f y) U) (he : f y x = h)
    (V : Set ℝ) (hv : V ∈ 𝓝 x) :
    ∀ᶠ t in 𝓝 y, ∃ u ∈ V, f t u = h := by
  obtain ⟨l, r, lr, sub⟩ := mem_nhds_iff_exists_Ioo_subset.mp (inter_mem hu hv)
  obtain ⟨m, lm, mx⟩ := exists_between lr.1
  obtain ⟨n, xn, nr⟩ := exists_between lr.2
  have hm := (sub (show m ∈ Ioo l r from ⟨lm, mx.trans lr.2⟩)).1
  have hn := (sub (show n ∈ Ioo l r from ⟨lr.1.trans xn, nr⟩)).1
  have hx := (sub lr).1
  have inside : Ioo m n ⊆ V := fun u h' => (sub ⟨lm.trans h'.1, h'.2.trans nr⟩).2
  have ct (u : ℝ) : Continuous (fun t => f t u) :=
    hc.comp (continuous_id.prodMk continuous_const)
  have line (t : Y) : Continuous (f t) :=
    hc.comp (continuous_const.prodMk continuous_id)
  rcases strict with inc | dec
  · have low : f y m < h := (inc hm hx mx).trans_eq he
    have high : h < f y n := he.symm.trans_lt (inc hx hn xn)
    filter_upwards [(ct m).continuousAt.eventually (gt_mem_nhds low),
      (ct n).continuousAt.eventually (lt_mem_nhds high)] with t hl hh
    obtain ⟨u, hu', eq⟩ := intermediate_value_Ioo (mx.trans xn).le (line t).continuousOn
      (show h ∈ Ioo (f t m) (f t n) from ⟨hl, hh⟩)
    exact ⟨u, inside hu', eq⟩
  · have high : h < f y m := he.symm.trans_lt (dec hm hx mx)
    have low : f y n < h := (dec hx hn xn).trans_eq he
    filter_upwards [(ct m).continuousAt.eventually (lt_mem_nhds high),
      (ct n).continuousAt.eventually (gt_mem_nhds low)] with t hh hl
    obtain ⟨u, hu', eq⟩ := intermediate_value_Ioo' (mx.trans xn).le (line t).continuousOn
      (show h ∈ Ioo (f t n) (f t m) from ⟨hl, hh⟩)
    exact ⟨u, inside hu', eq⟩

theorem simple_branch (hc : Continuous (Function.uncurry f))
    (dc : Continuous (fun z : Y × ℝ => deriv (f z.1) z.2))
    (hx : x ∈ Ioo a b) (he : f y x = h) (reg : deriv (f y) x ≠ 0) :
    Branch (fun t u => f t u = h) (Icc a b) y x := by
  have line (t : Y) : Continuous (f t) := hc.comp (continuous_const.prodMk continuous_id)
  have sgn : ∀ᶠ z in 𝓝 (y, x),
      (0 < deriv (f y) x → 0 < deriv (f z.1) z.2) ∧
      (deriv (f y) x < 0 → deriv (f z.1) z.2 < 0) := by
    rcases lt_or_gt_of_ne reg with neg | pos
    · filter_upwards [dc.continuousAt.eventually (gt_mem_nhds neg)] with z hz
      exact ⟨fun hh => (not_lt_of_ge neg.le hh).elim, fun _ => hz⟩
    · filter_upwards [dc.continuousAt.eventually (lt_mem_nhds pos)] with z hz
      exact ⟨fun _ => hz, fun hh => (not_lt_of_ge pos.le hh).elim⟩
  rw [nhds_prod_eq] at sgn
  obtain ⟨V, hv, U, hu, sign⟩ := mem_prod_iff.mp sgn
  obtain ⟨l, r, lr, sub⟩ :=
    mem_nhds_iff_exists_Ioo_subset.mp (inter_mem hu (isOpen_Ioo.mem_nhds hx))
  have strict : ∀ᶠ t in 𝓝 y,
      StrictMonoOn (f t) (Ioo l r) ∨ StrictAntiOn (f t) (Ioo l r) := by
    filter_upwards [hv] with t ht
    rcases lt_or_gt_of_ne reg with neg | pos
    · right
      apply strictAntiOn_of_deriv_neg (convex_Ioo l r) (line t).continuousOn
      intro u h'
      exact (sign (show (t,u) ∈ V ×ˢ U from ⟨ht, (sub (interior_subset h')).1⟩)).2 neg
    · left
      apply strictMonoOn_of_deriv_pos (convex_Ioo l r) (line t).continuousOn
      intro u h'
      exact (sign (show (t,u) ∈ V ×ˢ U from ⟨ht, (sub (interior_subset h')).1⟩)).1 pos
  refine select he
    (persists hc _ (isOpen_Ioo.mem_nhds lr) strict.self_of_nhds he)
    (Ioo l r) (isOpen_Ioo.mem_nhds lr) (fun _ hz => Ioo_subset_Icc_self (sub hz).2) ?_
  filter_upwards [strict] with t ht
  intro u hu' v hv' eu ev
  exact (ht.elim (fun i => i.injOn) (fun i => i.injOn)) hu' hv' (eu.trans ev.symm)

theorem crossings [PreconnectedSpace Y] (hc : Continuous (Function.uncurry f))
    (dc : Continuous (fun z : Y × ℝ => deriv (f z.1) z.2))
    (prof : ∀ y, Bounce.Profile (f y))
    (ends : ∀ y, f y a < h ∧ f y b < h)
    (reg : ∀ y x, x ∈ Icc a b → f y x = h → deriv (f y) x ≠ 0)
    (y y' : Y) :
    Nat.card {x : ℝ // x ∈ Icc a b ∧ f y x = h} =
    Nat.card {x : ℝ // x ∈ Icc a b ∧ f y' x = h} := by
  apply invariant (D := fun t u => f t u = h) _ isCompact_Icc
  refine ⟨fun t u _ ne => hc.continuousAt.eventually_ne ne, ?_,
    fun t => (prof t).level h⟩
  intro t u hu eq
  have ha : a < u := hu.1.lt_of_ne fun e => (ends t).1.ne (e.symm ▸ eq)
  have hb : u < b := hu.2.lt_of_ne fun e => (ends t).2.ne (e ▸ eq)
  exact simple_branch hc dc ⟨ha, hb⟩ eq (reg t u hu eq)

#print axioms Crossings.crossings
#check Crossings.crossings
end Crossings
