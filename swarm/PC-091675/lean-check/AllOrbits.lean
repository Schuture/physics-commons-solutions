import Orbit
import Rate

/-! The only use of exact omnigenity is restriction to actual periodic
solutions of the zeroth-order equations. No hypothesis on the number of
turning points, period, or energy is part of AllMeans. -/
noncomputable section
open QS Set MeasureTheory Drift Filter Topology
namespace Verification

def Trajectory (S : Set E3) (B : E3 → E3) (a : ℝ) (z : ℝ → E3) (v : ℝ → ℝ) :=
  ∀ t : ℝ, z t ∈ S ∧ HasDerivAt z (v t • unitB B (z t)) t ∧
    HasDerivAt v (acceleration B a (z t)) t

def AllMeans (S : Set E3) (B : E3 → E3) (s : E3 → ℝ) (a q : ℝ) :=
  ∀ (z : ℝ → E3) (v : ℝ → ℝ), Trajectory S B a z v →
    Tendsto (fun u : ℝ => (∫ t in (0:ℝ)..u, driftRate B s a q (z t) (v t)) / u)
      atTop (𝓝 0)

def Omnigenous (V : Set E3) (B : E3 → E3) (s : E3 → ℝ) (m μ e : ℝ) :=
  ∀ t ∈ s '' V, AllMeans (leaf V s t) B s (Real.sqrt (2*μ/m)) (μ/e)

variable {S V U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {I : Set ℝ}
    {a q T : ℝ} {z y : ℝ → E3} {v w : ℝ → ℝ}

namespace Orbit
theorem periodic_solution (pos : 0 < T) (h : Leg S B a T z v) (j : Leg S B a T y w)
    (mid : z T = y 0) (mv : v T = w 0) (endpt : y T = z 0) (ev : w T = v 0) :
    Trajectory S B a (loop pos z y) (loop pos v w) := by
  intro x
  refine ⟨?_,?_,?_⟩
  · let u := toIcoMod (show 0 < 2*T by positivity) 0 x
    have hu : u ∈ Ico 0 (2*T) := toIcoMod_mem_Ico' _ x
    change (if u ≤ T then z u else y (u-T)) ∈ S
    split
    · exact (h _ ⟨hu.1,by assumption⟩).1
    · exact (j _ ⟨by linarith,by linarith [hu.2]⟩).1
  · refine assemble (d := fun t => loop pos v w t • unitB B (loop pos z y t))
      pos mid endpt ?_ ?_ ?_ x
    · intro t
      simp only [periods pos v w t, periods pos z y t]
    · intro t ht
      rw [left pos v w ht, left pos z y ht]
      exact (h t ht).2.1
    · intro t ht
      rw [right pos mv ev ht, right pos mid endpt ht]
      exact (j t ht).2.1
  · refine assemble (d := fun t => acceleration B a (loop pos z y t))
      pos mv ev ?_ ?_ ?_ x
    · intro t
      simp only [periods pos z y t]
    · intro t ht
      rw [left pos z y ht]
      exact (h t ht).2.2
    · intro t ht
      rw [right pos mid endpt ht]
      exact (j t ht).2.2
end Orbit

open Verification.Orbit in
theorem all_periods (band : IsRegularBand V B p s I) (sub : S ⊆ V)
    (av : AllMeans S B s a q) : PeriodTests S B s a q := by
  intro T pos z y v w h j mid mv endpt ev
  have sol := periodic_solution pos h j mid mv endpt ev
  let r t := driftRate B s a q (loop pos z y t) (loop pos v w t)
  have per : Function.Periodic r (2*T) := by
    intro t
    unfold r
    rw [periods pos z y t, periods pos v w t]
  have cont : Continuous r := rate_continuous band a q (fun u => sub (sol u).1)
    (continuous_iff_continuousAt.mpr fun u => (sol u).2.1.continuousAt)
    (continuous_iff_continuousAt.mpr fun u => (sol u).2.2.continuousAt)
  have ok (a b) := cont.intervalIntegrable a b (μ := volume)
  have mean := vanishes (by positivity) per ok (av _ _ sol)
  have first : (∫ t in (0:ℝ)..T, driftRate B s a q (z t) (v t)) = ∫ t in (0:ℝ)..T, r t := by
    apply intervalIntegral.integral_congr
    rw [uIcc_of_le pos.le]
    intro t ht
    unfold r
    rw [left pos z y ht, left pos v w ht]
  have last : (∫ t in (0:ℝ)..T, driftRate B s a q (y t) (w t)) = ∫ t in T..2*T, r t := by
    rw [two_mul]
    have step := intervalIntegral.integral_comp_add_right (a := 0) (b := T) r T
    rw [zero_add] at step
    rw [← step]
    apply intervalIntegral.integral_congr
    rw [uIcc_of_le pos.le]
    intro t ht
    unfold r
    simp only [right pos mid endpt ht, right pos mv ev ht]
  rw [first,last,intervalIntegral.integral_add_adjacent_intervals (ok _ _) (ok _ _)]
  exact mean

theorem dense_orbits (h : IsNestedEquilibrium U Γ B p s)
    (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : s '' (U \ Γ) ⊆ closure {t ∈ s '' (U \ Γ) | NoReturn (leaf (U \ Γ) s t) B})
    (omni : Omnigenous (U \ Γ) B s m μ e) : DenseMeans (U \ Γ) B s :=
  dense_time h law mass moment charge ⟨many, fun t ht =>
    all_periods (regular h law) (fun _ hx => hx.1) (omni t ht)⟩

theorem exact_filling (h : IsNestedEquilibrium U Γ B p s)
    (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : s '' (U \ Γ) ⊆ closure {t ∈ s '' (U \ Γ) | NoReturn (leaf (U \ Γ) s t) B})
    (omni : Omnigenous (U \ Γ) B s m μ e) : IsQuasisymmetricFilling U Γ B p s :=
  filling h law (dense_orbits h law mass moment charge many omni)

#print Trajectory
#print AllMeans
#print Omnigenous
#check exact_filling
#print axioms Orbit.periodic_solution
#print axioms all_periods
#print axioms dense_orbits
#print axioms exact_filling
end Verification
