import Flight
import Bridge

/-! A time-domain version of the drift test. This checks the physical
interpretation of the input to the reduction. -/
noncomputable section
open QS Set MeasureTheory Drift
namespace Verification
variable {S V U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {I : Set ℝ}
    {a q : ℝ}

/-- The constants in Leg and driftRate in terms of mass, moment and charge. -/
theorem scales {m μ e : ℝ} (hm : 0 < m) (hp : 0 < μ) (he : e ≠ 0) :
    (Real.sqrt (2*μ/m))^2 / 2 = μ/m ∧
    2*(μ/e)/(Real.sqrt (2*μ/m))^2 = m/e := by
  rw [Real.sq_sqrt (by positivity)]
  constructor <;> field_simp

theorem from_periods (band : IsRegularBand V B p s I) (sub : S ⊆ V)
    (ap : 0 < a) (qn : q ≠ 0) (av : PeriodTests S B s a q) :
    ZeroMeans S B s := by
  intro x mem vel h _ l r lr low high dl dr inside
  have mv (y) := sub (mem y)
  let f (y : ℝ) := ‖B (x y)‖
  have simple : Duration.Simple f h l r := ⟨line_analytic band.equilibrium mv vel,
    fun y => norm_pos_iff.mpr (band.equilibrium.nonzero _ (mv y)),lr,low,high,dl,dr,inside⟩
  obtain ⟨T,pos,u,cu,u0,uT,der,changeTime⟩ := time_change simple ap
  have out := outbound_leg (a := a) band sub mem vel inside pos cu der
  have eq := outbound_zero av pos out (by simp [u0,low]) (by simp [uT,high])
  let g (y : ℝ) := driftRate B s a q (x y) (a * Real.sqrt (h - f y))
  change (∫ t in (0:ℝ)..T, g (u t)) = 0 at eq
  rw [changeTime g] at eq
  have key : (q/a) * (∫ y in Ioo l r, radial B s h (x y) /
      (f y * Real.sqrt (h - f y))) = 0 := by
    rw [← eq, ← integral_const_mul]
    apply setIntegral_congr_fun measurableSet_Ioo
    intro y hy
    have eg : g y = q * radial B s h (x y) := rate_eq B s ap q (inside y hy)
    simp only [eg,density]
    ring
  exact div_eq_zero_iff.mpr (Or.inl
    ((mul_eq_zero.mp key).resolve_left (div_ne_zero qn ap.ne')))

/-- Mean first-order radial drift zero over every closed zeroth-order
trajectory on the regular levels, together with density of irrational levels. -/
def TimeHypotheses (V : Set E3) (B : E3 → E3) (s : E3 → ℝ) (m μ e : ℝ) : Prop :=
  s '' V ⊆ closure {t ∈ s '' V | NoReturn (leaf V s t) B} ∧
  ∀ t ∈ s '' V, PeriodTests (leaf V s t) B s (Real.sqrt (2*μ/m)) (μ/e)

theorem dense_time (h : IsNestedEquilibrium U Γ B p s)
    (law : PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (av : TimeHypotheses (U \ Γ) B s m μ e) : DenseMeans (U \ Γ) B s :=
  dense_of_all av.1 fun t ht =>
    from_periods (regular h law) (fun _ hx => hx.1) (by positivity)
      (div_ne_zero moment.ne' charge) (av.2 t ht)

theorem physical_filling (h : IsNestedEquilibrium U Γ B p s)
    (law : PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (av : TimeHypotheses (U \ Γ) B s m μ e) : IsQuasisymmetricFilling U Γ B p s :=
  filling h law (dense_time h law mass moment charge av)

#print TimeHypotheses
#check physical_filling
#print axioms scales
#print axioms from_periods
#print axioms dense_time
#print axioms physical_filling
end Verification
