import HydrogenMatter
import Mathlib

/-! The bound with the count `Ne + Np - 1` for all systems of at least 13 particles, from the
per-particle bound proved in `Solution.lean` (`hydrogen_bound`). -/

open HydrogenMatter

theorem bulk_thirteen (h : PerParticleBound (92101 / 100000 : ℝ)) :
    (99777 / 100000 : ℝ) * atomBinding < atomBinding ∧ ∀ Ne Np : ℕ, 13 ≤ Ne + Np →
      LowerBound Ne Np (-((99777 / 100000 : ℝ) * atomBinding * ((Ne : ℝ) + Np - 1))) := by
  have hE : 0 < atomBinding := by unfold atomBinding protonMass; norm_num
  refine ⟨by linarith, fun Ne Np hn => ?_⟩
  have hn' : (13 : ℝ) ≤ (Ne : ℝ) + Np := by exact_mod_cast hn
  have h2 : (92101 / 100000 : ℝ) * ((Ne : ℝ) + Np) ≤ 99777 / 100000 * ((Ne : ℝ) + Np - 1) := by
    linarith
  have h3 := mul_le_mul_of_nonneg_left h2 hE.le
  intro ψ hψ
  have h4 := h Ne Np ψ hψ
  refine le_trans ?_ h4
  first
    | nlinarith [mass_nonneg ψ]
    | exact mul_le_mul_of_nonneg_right (by linarith) (by unfold mass; positivity)

#print axioms bulk_thirteen
