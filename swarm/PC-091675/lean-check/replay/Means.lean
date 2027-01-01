import Equilibrium
import Duration

/-!
Bounce average along a straight-time parametrization x. Energy ratio h
eliminates the constant time scale. The physical drift is μ/e times this
mean. For the simple bounces both integrals exist and the duration is positive.
-/
open QS QS.JointBoozer Set MeasureTheory Function
open scoped ContDiff
noncomputable section
namespace Drift

def mean (B : E3 → E3) (s : E3 → ℝ) (x : ℝ → E3) (h l r : ℝ) :=
  (∫ u in Ioo l r, radial B s h (x u) / (‖B (x u)‖ * √(h - ‖B (x u)‖))) /
  (∫ u in Ioo l r, (1:ℝ) / (‖B (x u)‖ * √(h - ‖B (x u)‖)))

def ZeroMeans (S : Set E3) (B : E3 → E3) (s : E3 → ℝ) :=
  ∀ x : ℝ → E3, (∀ u, x u ∈ S) → Follows B x →
  ∀ h : ℝ, 0 < h → ∀ l r : ℝ, l < r →
    ‖B (x l)‖ = h → ‖B (x r)‖ = h →
    deriv (fun u => ‖B (x u)‖) l ≠ 0 → deriv (fun u => ‖B (x u)‖) r ≠ 0 →
    (∀ u ∈ Ioo l r, ‖B (x u)‖ < h) → mean B s x h l r = 0

def DenseMeans (V : Set E3) (B : E3 → E3) (s : E3 → ℝ) :=
  s '' V ⊆ closure {t ∈ s '' V | NoReturn (leaf V s t) B ∧ ZeroMeans (leaf V s t) B s}

variable {V U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {I : Set ℝ} {x : ℝ → E3}

theorem radial_continuous (band : IsRegularBand V B p s I)
    (mem : ∀ u, x u ∈ V) (vel : Follows B x) (h : ℝ) :
    Continuous (fun u => radial B s h (x u)) := by
  have frame := frameHyp_of_band band
  have cx : Continuous x := continuous_iff_continuousAt.mpr fun u => (vel u).continuousAt
  have nz (u) := frame.nonzero (x u) (mem u)
  have d (u) := (frame.contDiffAt_field (mem u)).differentiableAt (by simp)
  have cf := (line_analytic band.equilibrium mem vel).continuous
  have cd : Continuous (fun u => fderiv ℝ (fun z => ‖B z‖) (x u)) := by
    apply continuous_iff_continuousAt.mpr
    intro u
    exact (((frame.contDiffAt_field (mem u)).norm ℝ (nz u)).continuousAt_fderiv
      (by simp)).comp (f := x) cx.continuousAt
  have cy : Continuous (fun u => frameField B s 0 1 (x u)) :=
    continuous_iff_continuousAt.mpr fun u =>
      (frame.contDiffAt_frameField (mem u) 0 1).continuousAt.comp (f := x) cx.continuousAt
  have cw : Continuous (fun u => transverse B s (x u)) := by
    simpa only [frameField,zero_smul,one_smul,zero_add,transverse] using! cd.clm_apply cy
  have er (u) := radial_formula (nz u) (d u) (frame.tangent _ (mem u)) (current band _ (mem u)) h
  simp_rw [er]
  exact ((continuous_const.div cf (fun u => norm_ne_zero_iff.mpr (nz u))).sub continuous_const).mul cw

theorem well_defined (band : IsRegularBand V B p s I)
    (mem : ∀ u, x u ∈ V) (vel : Follows B x) {h l r : ℝ} (lr : l < r)
    (low : ‖B (x l)‖ = h) (high : ‖B (x r)‖ = h)
    (dl : deriv (fun u => ‖B (x u)‖) l ≠ 0)
    (dr : deriv (fun u => ‖B (x u)‖) r ≠ 0)
    (inside : ∀ u ∈ Ioo l r, ‖B (x u)‖ < h) :
    IntegrableOn (fun u => radial B s h (x u) / (‖B (x u)‖ * √(h - ‖B (x u)‖))) (Ioo l r) ∧
    IntegrableOn (fun u => (1:ℝ) / (‖B (x u)‖ * √(h - ‖B (x u)‖))) (Ioo l r) ∧
    0 < ∫ u in Ioo l r, (1:ℝ) / (‖B (x u)‖ * √(h - ‖B (x u)‖)) := by
  have simple : Duration.Simple (fun u => ‖B (x u)‖) h l r :=
    ⟨line_analytic band.equilibrium mem vel,fun u => norm_pos_iff.mpr
      (band.equilibrium.nonzero _ (mem u)),lr,low,high,dl,dr,inside⟩
  exact ⟨simple.weighted (radial_continuous band mem vel h),
    simple.weighted continuous_const,simple.positive⟩

theorem from_means (h : IsRegularBand V B p s I) (av : DenseMeans V B s) :
    DenseTests V B s I := by
  have eq := h.label.image_eq
  subst I
  intro t ht
  apply closure_mono _ (av ht)
  rintro y ⟨mem,nr,zero⟩
  refine ⟨mem,nr,?_⟩
  intro x inside vel h0 pos l r lr low high dl dr below
  have defn := well_defined h (fun u => (inside u).1) vel lr low high dl dr below
  have z := zero x inside vel h0 pos l r lr low high dl dr below
  exact (div_eq_zero_iff.mp z).resolve_right defn.2.2.ne'

theorem filling (h : IsNestedEquilibrium U Γ B p s) (law : PressureOn (U \ Γ) p s)
    (av : DenseMeans (U \ Γ) B s) : IsQuasisymmetricFilling U Γ B p s :=
  quasisymmetric h law (from_means (regular h law) av)

#print Drift.mean
#print Drift.ZeroMeans
#print Drift.DenseMeans
#print axioms Drift.well_defined
#print axioms Drift.from_means
#print axioms Drift.filling
#check Drift.well_defined
#check Drift.filling
end Drift
end
