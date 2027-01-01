import Root

/-!
Consequences of dividing the analytic strength deficit by its first
nonvanishing power. Include the exact signs and the continuity statement
needed on a fixed-order stratum of the section.
-/
open Filter Topology
noncomputable section
namespace Powers

variable {a c : ℕ → ℝ} {f g : ℝ → ℝ} {d : ℕ}

structure IsBranch (r : UnitRoot d) (f : ℝ → ℝ) (a : ℕ → ℝ)
    (g : ℝ → ℝ) (c : ℕ → ℝ) : Prop where
  series : Expands g c
  zero : g 0 = 0
  pos : 0 < c 1
  inverse : ∀ᶠ t in 𝓝 (0:ℝ), coord r f a (g t) = t

theorem branch_exists (r : UnitRoot d) (ef : Expands f a) (ha : Leading a d)
    (lead : 0 < a d) : ∃ g c, IsBranch r f a g c := by
  let j := coord r f a
  have ej : Expands j (jets r a) := coord_expands r ef ha
  have j0 : j 0 = 0 := coord_zero r f a
  have an := ej.series.analyticAt
  have pos : 0 < deriv j 0 := by rw [ej.derivative, jets_one r ef ha]; exact root_pos lead
  let g := an.hasStrictDerivAt.localInverse j (deriv j 0) 0 pos.ne'
  have ga : AnalyticAt ℝ g 0 := j0 ▸ an.analyticAt_localInverse pos.ne'
  have ge : g (j 0) = 0 := (an.hasStrictDerivAt.eventually_left_inverse pos.ne').self_of_nhds
  have gv : ∀ᶠ t in 𝓝 (j 0), j (g t) = t := an.hasStrictDerivAt.eventually_right_inverse pos.ne'
  have gd : HasStrictDerivAt g (deriv j 0)⁻¹ (j 0) := an.hasStrictDerivAt.to_localInverse pos.ne'
  rw [j0] at ge gv gd
  obtain ⟨c,hc⟩ := exists_expansion ga
  refine ⟨g,c,hc,ge,?_,gv⟩
  rw [← hc.derivative, gd.hasDerivAt.deriv]
  exact inv_pos.mpr pos

theorem IsBranch.near {r : UnitRoot d} (h : IsBranch r f a g c)
    (ef : Expands f a) (ha : Leading a d) (zero : f 0 = 0) (hd : 0 < d)
    (lead : 0 < a d) : ∀ᶠ t in 𝓝 (0:ℝ),
    f (g t) = t^d ∧ (0 < t → 0 < g t) ∧ (t < 0 → g t < 0) := by
  have tend : Tendsto g (𝓝 0) (𝓝 0) := by
    have cg := h.series.series.analyticAt.continuousAt.tendsto
    rwa [h.zero] at cg
  filter_upwards [h.inverse, tend.eventually (coord_law r ef ha zero hd lead)]
    with t ht hw
  refine ⟨hw.1.symm.trans (congrArg (fun x : ℝ => x^d) ht), ?_, ?_⟩
  · intro pos
    have gt := pos.trans_eq ht.symm
    exact pos_of_mul_pos_left gt hw.2.le
  · intro neg
    by_contra! ge
    exact neg.not_ge (ht ▸ mul_nonneg ge hw.2.le)

theorem IsBranch.both {r : UnitRoot d} (h : IsBranch r f a g c)
    (ef : Expands f a) (ha : Leading a d) (zero : f 0 = 0) (positive : ∀ u, 0 ≤ f u)
    {m M : ℕ} (hm : 0 < m) (prod : m*d = M) :
    ∀ᶠ t in 𝓝[>] (0:ℝ),
      0 < g (t^m) ∧ g (-(t^m)) < 0 ∧ f (g (t^m)) = t^M ∧ f (g (-(t^m))) = t^M := by
  obtain ⟨hd, lead, parity⟩ := data ef zero positive ha
  have low := h.near ef ha zero hd lead
  have tend : Tendsto (fun t : ℝ => t^m) (𝓝[>] 0) (𝓝 0) := by
    have c : Continuous (fun t : ℝ => t^m) := continuous_id.pow m
    simpa only [zero_pow hm.ne'] using (c.tendsto 0).mono_left nhdsWithin_le_nhds
  have tn : Tendsto (fun t : ℝ => -(t^m)) (𝓝[>] 0) (𝓝 0) := by
    simpa only [neg_zero] using tend.neg
  filter_upwards [self_mem_nhdsWithin, tend.eventually low, tn.eventually low]
    with t ht plus minus
  have pow := pow_pos (show 0 < t from ht) m
  refine ⟨plus.2.1 pow,minus.2.2 (neg_neg_of_pos pow),?_,?_⟩
  · rw [plus.1,← pow_mul,prod]
  · rw [minus.1, neg_eq_neg_one_mul, mul_pow, parity, one_mul, ← pow_mul, prod]

theorem continuity {X : Type*} [TopologicalSpace X] (r : UnitRoot d)
    {F G : X → ℝ → ℝ} {A C : X → ℕ → ℝ}
    (ef : ∀ x, Expands (F x) (A x)) (first : ∀ x, Leading (A x) d)
    (pos : ∀ x, 0 < A x d) (cont : CoeffCont A)
    (inverse : ∀ x, IsBranch r (F x) (A x) (G x) (C x)) : CoeffCont C := by
  apply (cont.jets r (fun x => (first x).1)).inverse
    (fun x => coord_expands r (ef x) (first x)) (fun x => (inverse x).series)
    _ (fun x => (inverse x).zero) (fun x => (inverse x).inverse)
  intro x
  rw [jets_one r (ef x) (first x)]
  exact (root_pos (pos x)).ne'

#print axioms Powers.IsBranch.both
#print axioms Powers.continuity
#check Powers.continuity
end Powers
end
