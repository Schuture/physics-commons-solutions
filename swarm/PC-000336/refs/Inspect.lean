import Solution
open PhysicsCommons.PhotonicBandGaps
#print axioms bcc_arbitrarily_small_contrast_at_high_bands

-- Spell out the two simultaneous ranks, without using HasCompleteGap.
example : ∀ (N : ℕ) (d : ℝ), 0 < d →
    ∃ (j : ℕ) (c : ℝ) (e : ReducedVector → ℝ),
      N ≤ j ∧ 1 < c ∧ c < 1+d ∧ IsPrimitiveDielectric c e ∧ 0 < j ∧
      ∃ a b : ℝ, 0 ≤ a ∧ a < b ∧ ∀ k ∈ reciprocalCell,
        HasTrialSpace e k j a ∧ ¬HasTrialSpace e k (j+1) b :=
  bcc_arbitrarily_small_contrast_at_high_bands
