import Directions
import Primitive
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Tactic.FieldSimp

/-!
Recover one integer phase on the unit angular torus. The profile is the
restriction of the original lift to a line, so smoothness is inherited.
A full line of translations is preserved under a continuous parameter limit.
-/

open Filter Set Topology Function
open scoped ContDiff
noncomputable section
namespace Directions

def phase (m n : ℤ) (x : Plane) : ℝ := (m:ℝ)*x.1 + (n:ℝ)*x.2

variable {f : Plane → ℝ}

theorem projected (invariant : UnitPeriod f) :
    ∃ (a b : ℝ) (v : Plane), (a ≠ 0 ∨ b ≠ 0) ∧ (∀ s : ℝ, a*(s • v).1+b*(s • v).2 = s) ∧
      ∀ x : Plane, f x = f ((a*x.1 + b*x.2) • v) := by
  obtain ⟨w, unit, inv⟩ := invariant
  have nz : w.2 ≠ 0 ∨ -w.1 ≠ 0 := by
    by_contra! h
    have wz : w = 0 := Prod.ext (neg_eq_zero.mp h.2) h.1
    rw [wz, norm_zero] at unit
    exact zero_ne_one unit
  have pos : 0 < w.1^2 + w.2^2 := by
    rcases nz with h | h
    · exact add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_ne_zero h)
    · exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero (neg_ne_zero.mp h)) (sq_nonneg _)
  let d := w.1^2 + w.2^2
  let v : Plane := (w.2/d, -w.1/d)
  have nd : d ≠ 0 := pos.ne'
  refine ⟨w.2,-w.1,v,nz,?_,?_⟩
  · intro s
    simp only [Prod.smul_fst,Prod.smul_snd,v,smul_eq_mul]
    field_simp
    unfold d
    ring
  · intro x
    let t := (w.1*x.1 + w.2*x.2)/d
    have dec : (w.2*x.1 + -w.1*x.2) • v + t • w = x := by
      ext <;> simp only [t,v,Prod.fst_add,Prod.snd_add,Prod.smul_fst,Prod.smul_snd,smul_eq_mul]
        <;> field_simp <;> unfold d <;> ring
    exact (congrArg f dec).symm.trans (inv t _)

theorem restriction (ct : Continuous f) (h1 : Periodic f e₁) (h2 : Periodic f e₂)
    (invariant : UnitPeriod f) :
    ∃ (m n : ℤ) (u : Plane), IsCoprime m n ∧ Periodic (fun t : ℝ => f (t • u)) 1 ∧
      ∀ x, f x = f (phase m n x • u) := by
  by_cases const : ∀ x, f x = f 0
  · exact ⟨1,0,0, isCoprime_one_left, fun t => by simp, fun x => by simpa using const x⟩
  obtain ⟨a,b,v,nz,right,all⟩ := projected invariant
  let g (s : ℝ) := f (s • v)
  have cg : Continuous g := ct.comp (continuous_id.smul continuous_const)
  have ne : ∃ x y, g x ≠ g y := by
    push Not at const
    obtain ⟨x,hx⟩ := const
    refine ⟨a*x.1+b*x.2,0,?_⟩
    simpa only [g,zero_smul,← all x] using hx
  have P (w : Plane) (per : Periodic f w) : Periodic g (a*w.1+b*w.2) := by
    intro s
    have e : (s + (a*w.1+b*w.2)) = a*((s • v)+w).1 + b*((s • v)+w).2 := by
      simp only [Prod.fst_add, Prod.snd_add]
      linarith [right s]
    unfold g
    rw [e, ← all, per]
  have pa : Periodic g a := by simpa [e₁] using P e₁ h1
  have pb : Periodic g b := by simpa [e₂] using P e₂ h2
  obtain ⟨m,n,c,pr,pc,hm,hn⟩ := integer_pair cg ne pa pb nz
  refine ⟨m, n, c • v, pr, ?_, ?_⟩
  · intro s
    dsimp only
    rw [smul_smul,smul_smul,add_mul,one_mul]
    exact pc (s*c)
  · intro x
    rw [smul_smul, phase]
    exact (all x).trans (by rw [← hm, ← hn]; ring_nf)

theorem smooth (cf : ContDiff ℝ ∞ f) (h1 : Periodic f e₁) (h2 : Periodic f e₂)
    (invariant : UnitPeriod f) :
    ∃ (m n : ℤ) (b : ℝ → ℝ), IsCoprime m n ∧ ContDiff ℝ ∞ b ∧
      Periodic b 1 ∧ ∀ x, f x = b (phase m n x) := by
  obtain ⟨m,n,v,pr,per,eq⟩ := restriction cf.continuous h1 h2 invariant
  exact ⟨m,n,_,pr,cf.comp (contDiff_id.smul contDiff_const),per,eq⟩

variable {Y : Type*} [TopologicalSpace Y] {G : Y → Plane → ℝ}

/-- The family has no fixed integer helicity in this hypothesis. -/
theorem limit_set (ct : Continuous (uncurry G)) : IsClosed {y | UnitPeriod (G y)} := by
  let D := Metric.sphere (0:Plane) 1
  let _ : CompactSpace D := isCompact_iff_compactSpace.mp (isCompact_sphere _ _)
  let B := {p : Y × D | ∀ (t : ℝ) (x : Plane), G p.1 (x + t • p.2.val) = G p.1 x}
  have cl : IsClosed B := by
    simp only [B, ofPred_forall]
    apply isClosed_iInter
    intro t
    apply isClosed_iInter
    intro x
    have cx : Continuous (fun p : Y × D => (p.1, x + t • p.2.val)) := by fun_prop
    have cy : Continuous (fun p : Y × D => (p.1,x)) := by fun_prop
    exact isClosed_eq (ct.comp cx) (ct.comp cy)
  have same : {y | UnitPeriod (G y)} = Prod.fst '' B := by
    ext y
    constructor
    · rintro ⟨v,hv,inv⟩
      have mem : v ∈ D := by unfold D; rw [Metric.mem_sphere,dist_zero_right]; exact hv
      exact ⟨(y,⟨v,mem⟩),inv,rfl⟩
    · rintro ⟨⟨y,v⟩,hin,rfl⟩
      have hv : v.val ∈ Metric.sphere (0:Plane) 1 := v.property
      rw [Metric.mem_sphere,dist_zero_right] at hv
      exact ⟨v.val,hv,hin⟩
  rw [same]
  exact isClosedMap_fst_of_compactSpace B cl

#print axioms Directions.restriction
#print axioms Directions.smooth
#print axioms Directions.limit_set
#check Directions.smooth
#check Directions.limit_set
end Directions
end
