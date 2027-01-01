import Bounce
import Mathlib.Order.Interval.Set.Infinite

/-!
Abstract model of a nonconstant strength on a single irrational surface.
T u z = z + u X, C z y = z + y Y. Only the longitudinal dependence
is analytic. G z y u is the transverse derivative, and D is Xf.
-/

open Filter Set Topology
noncomputable section
namespace Orbit

structure Surface (Z : Type*) [TopologicalSpace Z] where
  T : ℝ → Z → Z
  C : Z → ℝ → Z
  f : Z → ℝ
  F : ℝ
  D : Z → ℝ
  G : Z → ℝ → ℝ → ℝ
  zero : ∀ z, T 0 z = z
  add : ∀ u v z, T u (T v z) = T (u+v) z
  origin : ∀ z, C z 0 = z
  flow : Continuous (Function.uncurry T)
  cross : ∀ z, Continuous (C z)
  box : ∀ z (I J : Set ℝ), I ∈ 𝓝 0 → J ∈ 𝓝 0 →
    {w | ∃ y ∈ J, ∃ u ∈ I, w = T u (C z y)} ∈ 𝓝 z
  many : ∀ z (U : Set Z), ∀ w ∈ U, U ∈ 𝓝 w → ∀ r : ℝ, ∃ u > r, T u z ∈ U
  past : ∀ z (U : Set Z), ∀ w ∈ U, U ∈ 𝓝 w → ∃ u < 0, T u z ∈ U
  cont : Continuous f
  upper : ∀ z, f z ≤ F
  peak : ∃ z, f z = F
  along : ∀ z, Bounce.Profile (fun u => f (T u z))
  diff : ∀ z u, HasDerivAt (fun t => f (T t z)) (D (T u z)) u
  slope : Continuous D
  reg : ∀ z, Segment.Data (fun y u => f (T u (C z y))) (G z)
  tests : ∀ z y, Bounce.Tests (fun u => f (T u (C z y))) (G z y)

variable {Z : Type*} [TopologicalSpace Z] (S : Surface Z)
namespace Surface

def line (z : Z) (t : ℝ) := S.f (S.T t z)
def sheet (z : Z) (y t : ℝ) := S.line (S.C z y) t
def point (z : Z) (y t : ℝ) := S.T t (S.C z y)

@[simp] theorem base (z : Z) (t : ℝ) : S.sheet z 0 t = S.line z t := by
  simp [sheet, S.origin]

@[simp] theorem initial (z : Z) : S.line z 0 = S.f z := by simp [line, S.zero]

theorem positive (z : Z) : 0 < S.f z := by
  simpa only [S.origin, S.zero] using (S.reg z).pos 0 0

theorem attained : 0 < S.F := by
  obtain ⟨z, hz⟩ := S.peak
  exact (S.positive z).trans_eq hz

theorem point_cont (z : Z) : Continuous (Function.uncurry (S.point z)) :=
  S.flow.comp (continuous_snd.prodMk ((S.cross z).comp continuous_fst))

theorem sheet_cont (z : Z) : Continuous (Function.uncurry (S.sheet z)) :=
  S.cont.comp (S.point_cont z)

theorem vertical (z : Z) (u : ℝ) : Continuous (fun y => S.sheet z y u) :=
  (S.sheet_cont z).comp (continuous_id.prodMk continuous_const)

theorem sheet_deriv (z : Z) (y u : ℝ) :
    deriv (S.sheet z y) u = S.D (S.point z y u) := (S.diff _ _).deriv

theorem dc (z : Z) : Continuous (fun p : ℝ × ℝ => deriv (S.sheet z p.1) p.2) := by
  simp only [sheet_deriv]
  exact S.slope.comp (S.point_cont z)

def critical (c : ℝ) (U : Set Z) :=
  S.f '' {z ∈ U | S.f z ≤ c ∧ S.D z = 0}

theorem around (z : Z) {c : ℝ} (hc : c < S.F) :
    ∃ U ∈ 𝓝 z, (S.critical c U).Finite := by
  obtain ⟨H, ch, hf⟩ := exists_between hc
  obtain ⟨w, hw⟩ := S.peak
  have top : {x | H < S.f x} ∈ 𝓝 w := S.cont.continuousAt.eventually
    (lt_mem_nhds (hf.trans_eq hw.symm))
  obtain ⟨a, ha, la⟩ := S.past z _ w (mem_of_mem_nhds top) top
  obtain ⟨b, hb, lb⟩ := S.many z _ w (mem_of_mem_nhds top) top 0
  have va : H < S.sheet z 0 a := by rw [base]; exact la
  have vb : H < S.sheet z 0 b := by rw [base]; exact lb
  obtain ⟨l, r, lr, window⟩ := mem_nhds_iff_exists_Ioo_subset.mp
    (((S.vertical z a).continuousAt.eventually (lt_mem_nhds va)).and
      ((S.vertical z b).continuousAt.eventually (lt_mem_nhds vb)))
  have strip : Bounce.Strip (S.sheet z) (S.G z) (Ioo l r) a b H :=
    ⟨S.reg z, isOpen_Ioo, isPreconnected_Ioo, fun y _ => S.along (S.C z y),
      fun _ hy => window hy, fun y _ => S.tests z y⟩
  refine ⟨_, S.box z (Ioo a b) (Ioo l r) (Ioo_mem_nhds ha hb)
    (isOpen_Ioo.mem_nhds lr), (strip.finite ⟨0,lr⟩).subset ?_⟩
  rintro _ ⟨x, ⟨⟨y, hy, u, hu, rfl⟩, xc, eq⟩, rfl⟩
  refine ⟨⟨S.positive _, xc.trans_lt ch⟩, y, hy, u, hu, rfl, ?_⟩
  rw [← eq]
  exact S.diff _ _

variable [CompactSpace Z]

theorem finite_below {c : ℝ} (hc : c < S.F) : (S.critical c univ).Finite := by
  apply isCompact_univ.induction_on (p := fun t => (S.critical c t).Finite)
  · simp [critical]
  · intro A B hsub fin
    exact fin.subset (image_mono fun z hz => ⟨hsub hz.1, hz.2⟩)
  · intro A B hA hB
    apply (hA.union hB).subset
    rintro _ ⟨x, ⟨hx | hx, prop⟩, rfl⟩
    · exact Or.inl ⟨x, ⟨hx,prop⟩, rfl⟩
    · exact Or.inr ⟨x, ⟨hx,prop⟩, rfl⟩
  · intro x _
    obtain ⟨U, hU, fin⟩ := S.around x hc
    exact ⟨U, mem_nhdsWithin_of_mem_nhds hU, fin⟩

theorem heights {c : ℝ} (hc : c < S.F) :
    ∃ h : ℕ → ℝ, StrictMono h ∧ Tendsto h atTop (𝓝 S.F) ∧
      (∀ i, h i ∈ Ioo c S.F) ∧ (∀ i z, S.f z = h i → S.D z ≠ 0) := by
  obtain ⟨u, inc, inside, tend⟩ := exists_seq_strictMono_tendsto' hc
  have ex (i : ℕ) : ∃ r ∈ Ioo (u i) (u (i+1)), r ∉ S.critical (u (i+1)) univ := by
    by_contra! h
    exact Ioo_infinite (inc (Nat.lt_succ_self i))
      ((S.finite_below (inside (i+1)).2).subset h)
  choose h between outside using ex
  refine ⟨h, strictMono_nat_of_lt_succ (fun i => (between i).2.trans (between (i+1)).1),
    ?_, ?_, ?_⟩
  · exact tendsto_of_tendsto_of_tendsto_of_le_of_le tend tendsto_const_nhds
      (fun i => (between i).1.le) (fun i => ((between i).2.trans (inside (i+1)).2).le)
  · exact fun i => ⟨(inside i).1.trans (between i).1, (between i).2.trans (inside (i+1)).2⟩
  · intro i z hz hd
    exact outside i ⟨z, ⟨mem_univ _, hz.trans_le (between i).2.le, hd⟩, hz⟩

#print axioms Orbit.Surface.heights
#check Orbit.Surface.heights
end Surface
end Orbit
end
