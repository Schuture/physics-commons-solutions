import Factor

/-!
For a fixed order d take a single analytic inverse to z ↦ z^d - 1
near 1. Composing it with the normalized Taylor tail constructs the
coordinate whose d-th power is the strength difference.
-/
open Filter Topology Set
noncomputable section
namespace Powers

structure UnitRoot (d : ℕ) where
  r : ℝ → ℝ
  c : ℕ → ℝ
  expr : Expands r c
  at_zero : r 0 = 1
  identity : ∀ᶠ t in 𝓝 (0:ℝ), (r t)^d = 1 + t

variable {d : ℕ}

theorem unit_exists (hd : 0 < d) : Nonempty (UnitRoot d) := by
  let f (x : ℝ) := x^d - 1
  have fa : AnalyticAt ℝ f 1 := (analyticAt_id.pow d).sub analyticAt_const
  have f0 : f 1 = 0 := by simp [f]
  have fd : deriv f 1 ≠ 0 := by
    have der := ((hasDerivAt_id' (1:ℝ)).fun_pow d).sub_const 1
    change deriv (fun x : ℝ => x^d - 1) 1 ≠ 0
    rw [der.deriv]
    simp [hd.ne']
  let r := fa.hasStrictDerivAt.localInverse f (deriv f 1) 1 fd
  have ra : AnalyticAt ℝ r 0 := f0 ▸ fa.analyticAt_localInverse fd
  have hr : r (f 1) = 1 := (fa.hasStrictDerivAt.eventually_left_inverse fd).self_of_nhds
  obtain ⟨c,ec⟩ := exists_expansion ra
  refine ⟨r, c, ec, f0 ▸ hr, ?_⟩
  have inv : ∀ᶠ t in 𝓝 (f 1), f (r t) = t := fa.hasStrictDerivAt.eventually_right_inverse fd
  rw [f0] at inv
  filter_upwards [inv] with t ht
  unfold f at ht
  linarith

def unit (d : ℕ) (hd : 0 < d) : UnitRoot d := Classical.choice (unit_exists hd)

def root0 (a : ℕ → ℝ) (d : ℕ) := a d ^ (d:ℝ)⁻¹
def scaled (f : ℝ → ℝ) (a : ℕ → ℝ) (d : ℕ) (t : ℝ) := (a d)⁻¹ * tail f a d t - 1
def normalized (a : ℕ → ℝ) (d : ℕ) := center (fun i => (a d)⁻¹ * a (i+d))
def coord (r : UnitRoot d) (f : ℝ → ℝ) (a : ℕ → ℝ) (t : ℝ) :=
  t * (root0 a d * r.r (scaled f a d t))
def jets (r : UnitRoot d) (a : ℕ → ℝ) :=
  shift (fun i => root0 a d * composed r.c (normalized a d) i)

variable {a : ℕ → ℝ} {f : ℝ → ℝ}

theorem scaled_zero (f : ℝ → ℝ) (ha : Leading a d) : scaled f a d 0 = 0 := by
  simp [scaled,tail,inv_mul_cancel₀ ha.1]

theorem scaled_expands (ef : Expands f a) (ha : Leading a d) :
    Expands (scaled f a d) (normalized a d) := by
  simpa only [zero_add, inv_mul_cancel₀ ha.1, normalized] using!
    ((ef.tail ha.2).scale (a d)⁻¹).centered

theorem coord_expands (r : UnitRoot d) (ef : Expands f a) (ha : Leading a d) :
    Expands (coord r f a) (jets r a) :=
  ((r.expr.comp (scaled_expands ef ha) (scaled_zero f ha)).scale (root0 a d)).shifted

theorem coord_zero (r : UnitRoot d) (f : ℝ → ℝ) (a : ℕ → ℝ) : coord r f a 0 = 0 := by
  simp [coord]

theorem root_pos (ha : 0 < a d) : 0 < root0 a d := Real.rpow_pos_of_pos ha _

theorem jets_one (r : UnitRoot d) (ef : Expands f a) (ha : Leading a d) :
    jets r a 1 = root0 a d := by
  have h := (r.expr.comp (scaled_expands ef ha) (scaled_zero f ha)).at_zero
  rw [Function.comp_apply, scaled_zero f ha, r.at_zero] at h
  simp [jets, shift, h.symm]

theorem coord_law (r : UnitRoot d) (ef : Expands f a) (ha : Leading a d)
    (zero : f 0 = 0) (hd : 0 < d) (lead : 0 < a d) :
    ∀ᶠ t in 𝓝 (0:ℝ), (coord r f a t)^d = f t ∧ 0 < root0 a d * r.r (scaled f a d t) := by
  have near : Tendsto (scaled f a d) (𝓝 0) (𝓝 0) := by
    have h := (scaled_expands ef ha).series.analyticAt.continuousAt.tendsto
    rwa [scaled_zero f ha] at h
  have rp : ∀ᶠ u in 𝓝 (0:ℝ), 0 < r.r u :=
    r.expr.series.analyticAt.continuousAt.eventually (lt_mem_nhds (one_pos.trans_eq r.at_zero.symm))
  filter_upwards [near.eventually r.identity, near.eventually rp] with t ht hp
  refine ⟨?_, mul_pos (root_pos lead) hp⟩
  have pow : (root0 a d)^d = a d := Real.rpow_inv_natCast_pow lead.le hd.ne'
  rw [coord, mul_pow, mul_pow, pow, ht, scaled, add_sub_cancel, mul_inv_cancel_left₀ ha.1]
  exact (factor hd zero t (a := a)).symm

theorem CoeffCont.jets {X : Type*} [TopologicalSpace X] {A : X → ℕ → ℝ} (c : CoeffCont A)
    (r : UnitRoot d) (nz : ∀ x, A x d ≠ 0) :
    CoeffCont (fun x => Powers.jets r (A x)) := by
  have norm : CoeffCont (fun x => normalized (A x) d) := by
    intro i
    by_cases hi : i = 0
    · simp only [hi, normalized, center, ite_true]; exact continuous_const
    · simp only [normalized, center, ite_eq_right hi]
      exact ((c d).inv₀ nz).mul (c (i+d))
  have cr : CoeffCont (fun _ : X => r.c) := fun _ => continuous_const
  have c0 : Continuous (fun x => root0 (A x) d) := (c d).rpow_const fun x => Or.inl (nz x)
  intro i
  by_cases hi : i = 0
  · simp only [hi, Powers.jets, shift, ite_true]; exact continuous_const
  · simp only [Powers.jets, shift, ite_eq_right hi]
    exact c0.mul ((cr.compose norm) (i-1))

#print axioms Powers.coord_law
#print axioms Powers.CoeffCont.jets
#check Powers.coord_law

end Powers
end
