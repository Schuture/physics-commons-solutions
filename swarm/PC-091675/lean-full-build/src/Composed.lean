import Powers
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.Analytic
import Mathlib.Analysis.SpecialFunctions.Pow.Continuity
import Mathlib.Analysis.Calculus.Deriv.Pow

/-!
Continuity of coefficients under local inversion. In a composed series at
a fixed positive power n, only the one-block composition uses the nth inner
coefficient. This supplies a recurrence with continuous operations only.
-/
open Filter Topology Set FormalMultilinearSeries
noncomputable section
namespace Powers
variable {g f : ℝ → ℝ} {a b : ℕ → ℝ}

theorem from_series {p : FormalMultilinearSeries ℝ ℝ ℝ} (e : HasFPowerSeriesAt f p 0) :
    Expands f p.coeff := by
  simpa only [Expands, zero_add, smul_eq_mul] using hasFPowerSeriesAt_iff.mp e

theorem exists_expansion (e : AnalyticAt ℝ f 0) : ∃ a, Expands f a := by
  obtain ⟨p,hp⟩ := e
  exact ⟨p.coeff, from_series hp⟩

theorem Expands.at_zero (e : Expands f a) : f 0 = a 0 := by
  simpa [ofScalars] using (e.series.coeff_zero (fun _ => (1:ℝ))).symm

theorem Expands.derivative (e : Expands f a) : deriv f 0 = a 1 := by
  simpa [ofScalars] using e.series.hasDerivAt.deriv

def term {n : ℕ} (a b : ℕ → ℝ) (p : Composition n) :=
  a p.length * ∏ i, b (p.blocksFun i)

def composed (a b : ℕ → ℝ) (n : ℕ) := ∑ p : Composition n, term a b p

theorem comp_scalars (a b : ℕ → ℝ) :
    ((ofScalars ℝ a).comp (ofScalars ℝ b)).coeff = composed a b := by
  funext n
  simp [FormalMultilinearSeries.coeff, FormalMultilinearSeries.comp, composed,
    term, ofScalars, List.prod_ofFn,
    FormalMultilinearSeries.applyComposition, Function.comp_def]

theorem Expands.comp (e : Expands f a) (h : Expands g b) (zero : g 0 = 0) :
    Expands (f ∘ g) (composed a b) := by
  have f0 : HasFPowerSeriesAt f (ofScalars ℝ a) (g 0) := by rw [zero]; exact e.series
  simpa only [comp_scalars] using from_series (f0.comp h.series)

theorem one_block (a b : ℕ → ℝ) {n : ℕ} (hn : 0 < n) :
    term a b (Composition.single n hn) = a 1 * b n := by
  have eq : (fun i => b ((Composition.single n hn).blocksFun i)) =
      (fun _ => b n) := funext fun i => congrArg b (Composition.single_blocksFun hn i)
  rw [term, eq, Finset.prod_const, Finset.card_univ, Fintype.card_fin, Composition.single_length, pow_one]

variable {X : Type*} [TopologicalSpace X] {A B : X → ℕ → ℝ}

def CoeffCont (A : X → ℕ → ℝ) := ∀ n, Continuous (fun x => A x n)

theorem CoeffCont.compose (hA : CoeffCont A) (hB : CoeffCont B) :
    CoeffCont (fun x => composed (A x) (B x)) := by
  intro n
  apply continuous_finsetSum
  intro p _
  exact (hA p.length).mul (continuous_finsetProd _ fun i _ => hB (p.blocksFun i))

theorem CoeffCont.inner (hA : CoeffCont A) (hB : CoeffCont (fun x => composed (A x) (B x)))
    (ne : ∀ x, A x 1 ≠ 0) (zero : ∀ x, B x 0 = 0) : CoeffCont B := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    by_cases hn : n = 0
    · simp only [hn, zero]; exact continuous_const
    let c := Composition.single n (Nat.pos_of_ne_zero hn)
    let rest (x : X) := ∑ p ∈ Finset.univ.erase c, term (A x) (B x) p
    have ct : Continuous rest := by
      apply continuous_finsetSum
      intro p hp
      have small := (Composition.ne_single_iff (Nat.pos_of_ne_zero hn)).mp
        (Finset.mem_erase.mp hp).1
      exact (hA p.length).mul (continuous_finsetProd _ fun i _ => ih _ (small i))
    have formula : (fun x => B x n) = fun x =>
        (composed (A x) (B x) n - rest x) / A x 1 := by
      funext x
      apply (eq_div_iff (ne x)).mpr
      unfold composed
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ c), one_block]
      change B x n * A x 1 = A x 1 * B x n + rest x - rest x
      ring
    rw [formula]
    exact ((hB n).sub ct).div (hA 1) ne

theorem CoeffCont.inverse {F G : X → ℝ → ℝ} (hA : CoeffCont A)
    (ef : ∀ x, Expands (F x) (A x)) (eg : ∀ x, Expands (G x) (B x))
    (ne : ∀ x, A x 1 ≠ 0) (zero : ∀ x, G x 0 = 0)
    (inv : ∀ x, ∀ᶠ u in 𝓝 (0:ℝ), F x (G x u) = u) : CoeffCont B := by
  obtain ⟨a, ha⟩ := exists_expansion (analyticAt_id : AnalyticAt ℝ id (0:ℝ))
  apply hA.inner _ ne (fun x => (eg x).at_zero.symm.trans (zero x))
  have eq (x) : composed (A x) (B x) = a :=
    ((ef x).comp (eg x) (zero x)).unique ha (eventually_nhdsWithin_of_eventually_nhds (inv x))
  intro n
  simp only [eq]
  exact continuous_const

#print axioms Powers.CoeffCont.inverse
#check Powers.CoeffCont.inverse
end Powers
end
