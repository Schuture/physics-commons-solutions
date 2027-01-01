import Band
import Current
import QS.Proofs.AnalyticRigidityChart
import QS.Proofs.AnalyticRigidityBracket
import QS.Proofs.NestedRegion

/-!
Main unconditional formal result in Euclidean space. The chart construction
uses the smooth frame lemmas in QS.Analytic. There is no spatial analyticity
assumption on the field, the strength, the pressure, or the flux label.
-/
open QS QS.JointBoozer Set
noncomputable section
namespace Drift
variable {U Γ V : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {I : Set ℝ}

/-- A scalar pressure profile on the regular surfaces. -/
def PressureOn (V : Set E3) (p s : E3 → ℝ) :=
  ∀ x ∈ V, ∀ y ∈ V, s x = s y → p x = p y

theorem regular (h : IsNestedEquilibrium U Γ B p s) (law : PressureOn (U \ Γ) p s) :
    IsRegularBand (U \ Γ) B p s (s '' (U \ Γ)) := by
  have op := QS.Analytic.isOpen_regular h
  have f := QS.Analytic.frameHyp h
  have eq : IsEquilibrium (U \ Γ) B p :=
    ⟨op,f.field,h.equilibrium.pressure_smooth.mono sdiff_subset,
      f.nonzero,fun x hx => h.equilibrium.solenoidal x hx.1,
      fun x hx => h.equilibrium.balance x hx.1⟩
  obtain ⟨x,hx,_⟩ := h.label.small 1 one_pos
  exact ⟨eq,op,QS.Analytic.open_image f op (Subset.refl _),QS.Analytic.ordConnected_image h,
    ⟨s x,mem_image_of_mem s hx⟩,rfl,h.label.smooth,h.label.regular,h.label.tangent,
    h.label.compact,h.label.connected,fun _ _ a ha b hb => law a ha.1 b hb.1 (ha.2.trans hb.2.symm)⟩

/-- Construct charts from commuting frame fields using compactness
and connectedness of the levels. -/
theorem charts (h : IsRegularBand V B p s I) : HasJointCharts V B s I := by
  intro t ht
  have f := frameHyp_of_band h
  have compact := h.label.compact t ht
  have conn := h.label.connected t ht
  have maps (x : E3) (hx : x ∈ leaf V s t) :=
    QS.Analytic.exists_frameMap f (fun a ha => QS.Analytic.frame_comm f
      h.equilibrium.solenoidal (current h) ha) compact hx
  obtain ⟨x,hx⟩ := conn.nonempty
  obtain ⟨Y,hy,_⟩ := maps x hx
  exact QS.Analytic.exists_jointChart f compact hy
    (QS.Analytic.range_frameMap f compact conn maps hy)

/-- The regular-band conclusion requires no magnetic axis. -/
theorem all_surfaces (h : IsRegularBand V B p s I) (tests : DenseTests V B s I) :
    ∀ t ∈ I, IsQuasisymmetricOn (leaf V s t) B s :=
  band h (charts h) tests

/-- Every hypothesis and the conclusion use spatial quantities. The
conclusion is the exact published input to QS.Rigidity. -/
theorem quasisymmetric (h : IsNestedEquilibrium U Γ B p s)
    (law : PressureOn (U \ Γ) p s)
    (tests : DenseTests (U \ Γ) B s (s '' (U \ Γ))) :
    IsQuasisymmetricFilling U Γ B p s :=
  ⟨h.solid,h.equilibrium,h.nonzero,h.axis,h.label,all_surfaces (regular h law) tests⟩

#print Drift.PressureOn
#print Drift.Follows
#print Drift.NoReturn
#print Drift.unitB
#print Drift.perpCurl
#print Drift.radial
#print axioms Drift.charts
#print axioms Drift.all_surfaces
#print axioms Drift.quasisymmetric
#check Drift.all_surfaces
#check Drift.quasisymmetric
end Drift
end
