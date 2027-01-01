import Mathlib.Analysis.Analytic.OfScalars
import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.Tactic.Ring

/-!
Substitute ε = t^M in an inverse branch. If M is a multiple of its order d,
the argument of g is ±t^m with m = M/d. Compare two deficits on t > 0,
without any joint analyticity or common lower bound on a radius of convergence.
-/

open Filter Topology
noncomputable section
namespace Powers

def Expands (g : ℝ → ℝ) (c : ℕ → ℝ) : Prop :=
  ∀ᶠ t in 𝓝 (0 : ℝ), HasSum (fun i => t^i * c i) (g t)

variable {g f : ℝ → ℝ} {c b : ℕ → ℝ} {m n : ℕ}

theorem Expands.series (e : Expands g c) :
    HasFPowerSeriesAt g (FormalMultilinearSeries.ofScalars ℝ c) 0 := by
  rw [hasFPowerSeriesAt_iff]
  simpa only [FormalMultilinearSeries.coeff_ofScalars, zero_add, smul_eq_mul, Expands] using e

theorem Expands.unique (e : Expands g c) (e' : Expands f b)
    (same : ∀ᶠ t in 𝓝[>] (0 : ℝ), g t = f t) : c = b := by
  apply FormalMultilinearSeries.ofScalars_series_injective ℝ ℝ
  apply e.series.eq_formalMultilinearSeries_of_eventually e'.series
  apply (e.series.analyticAt.frequently_eq_iff_eventually_eq e'.series.analyticAt).mp
  exact same.frequently.filter_mono (nhdsGT_le_nhdsNE 0)

theorem Expands.germ (e : Expands g c) (e' : Expands f c) : g =ᶠ[𝓝 0] f := by
  filter_upwards [e, e'] with t ht ht'
  exact ht.unique ht'

def slot (m : ℕ) (c : ℕ → ℝ) (j : ℕ) := if m ∣ j then c (j/m) else 0

theorem read_slot (hm : 0 < m) (c : ℕ → ℝ) (i : ℕ) : slot m c (m*i) = c i := by
  simp [slot, Nat.mul_div_cancel_left i hm]

theorem Expands.subst (e : Expands g c) (hm : 0 < m) (s : ℝ) :
    Expands (fun t => g (s * t^m)) (fun j => s^(j/m) * slot m c j) := by
  have mono : Function.Injective (fun i => m*i) := fun _ _ h => Nat.mul_left_cancel hm h
  have tend : Tendsto (fun t : ℝ => s*t^m) (𝓝 0) (𝓝 0) := by
    have ct : Continuous (fun t : ℝ => s*t^m) := continuous_const.mul (continuous_id.pow m)
    simpa only [zero_pow hm.ne', mul_zero] using ct.tendsto 0
  filter_upwards [tend.eventually e] with t ht
  apply (mono.hasSum_iff _).mp
  · apply ht.congr_fun
    intro i
    simp only [Function.comp_apply, read_slot hm, Nat.mul_div_cancel_left i hm, pow_mul, mul_pow]
    ring
  · intro i hn
    have nd : ¬ m ∣ i := fun ⟨x, eq⟩ => hn ⟨x, eq.symm⟩
    simp [slot, nd]

def deficit (g f : ℝ → ℝ) (m n : ℕ) (t : ℝ) := g (t^m) - f (-(t^n))
def diff (c b : ℕ → ℝ) (m n j : ℕ) :=
  slot m c j - (-1 : ℝ)^(j/n) * slot n b j

theorem Expands.deficit (e : Expands g c) (e' : Expands f b) (hm : 0 < m) (hn : 0 < n) :
    Expands (Powers.deficit g f m n) (diff c b m n) := by
  filter_upwards [e.subst hm 1, e'.subst hn (-1)] with t ht ht'
  simp only [one_mul, one_pow, neg_one_mul] at ht ht'
  apply (ht.sub ht').congr_fun
  intro i
  exact mul_sub _ _ _

/-- Compare coefficients in a common root variable. All four orders
may differ and one of the two terms may be missing at a given power. -/
theorem compare {g' f' : ℝ → ℝ} {c' b' : ℕ → ℝ} {m' n' : ℕ}
    (eg : Expands g c) (ef : Expands f b) (eg' : Expands g' c') (ef' : Expands f' b')
    (hm : 0 < m) (hn : 0 < n) (hm' : 0 < m') (hn' : 0 < n')
    (same : ∀ᶠ t in 𝓝[>] (0 : ℝ), deficit g f m n t = deficit g' f' m' n' t) :
    diff c b m n = diff c' b' m' n' :=
  (eg.deficit ef hm hn).unique (eg'.deficit ef' hm' hn') same

#print axioms Powers.compare
#check Powers.compare
end Powers
end
