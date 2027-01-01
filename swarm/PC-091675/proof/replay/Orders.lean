import Inversion
import Mathlib.Analysis.Calculus.IteratedDeriv.Defs

/-!
A single compact family of nonnegative longitudinal germs at maxima.
The parameter space need not even be a manifold. Only the actual
derivatives at zero are assumed continuous in that parameter.
-/

open Filter Topology Set
noncomputable section
namespace Powers
variable {X : Type*} [TopologicalSpace X] {f : ℝ → ℝ}

def taylor (f : ℝ → ℝ) (i : ℕ) : ℝ := iteratedDeriv i f 0 / i.factorial

theorem expansions (h : AnalyticAt ℝ f 0) : Expands f (taylor f) := by
  obtain ⟨a, ha⟩ := exists_expansion h
  obtain ⟨r, e⟩ := ha.series
  have eq : taylor f = a := by
    funext i
    have j := e.factorial_smul 1 i
    rw [FormalMultilinearSeries.ofScalars_apply_eq, one_pow, smul_eq_mul, mul_one,
      nsmul_eq_mul, ← iteratedDeriv_eq_iteratedFDeriv] at j
    rw [taylor, ← j, mul_div_cancel_left₀ _ (Nat.cast_ne_zero.mpr i.factorial_ne_zero)]
  exact eq.symm ▸ ha

structure Family (F : X → ℝ → ℝ) : Prop where
  analytic : ∀ x, AnalyticOnNhd ℝ (F x) univ
  varies : ∀ x, ∃ t, F x t ≠ 0
  origin : ∀ x, F x 0 = 0
  pos : ∀ x t, 0 ≤ F x t
  jets : ∀ i, Continuous (fun x => iteratedDeriv i (F x) 0)

variable {F : X → ℝ → ℝ}

theorem Family.expr (h : Family F) (x : X) : Expands (F x) (taylor (F x)) :=
  expansions (h.analytic x _ (mem_univ 0))

theorem Family.cont (h : Family F) : CoeffCont (fun x => taylor (F x)) :=
  fun n => (h.jets n).div_const _

theorem Family.orders (h : Family F) :
    ∃ d : X → ℕ, (∀ x, Leading (taylor (F x)) (d x)) ∧
      (∀ x, 0 < d x ∧ 0 < taylor (F x) (d x)) ∧
      ∀ x, ∀ᶠ y in 𝓝 x, d y ≤ d x := by
  choose d first using fun x => order (h.expr x) (h.analytic x) (h.varies x)
  refine ⟨d,first,?_,?_⟩
  · intro x
    obtain ⟨a,b,_⟩ := data (h.expr x) (h.origin x) (h.pos x) (first x)
    exact ⟨a,b⟩
  · intro x
    filter_upwards [(h.cont (d x)).continuousAt.eventually_ne (first x).1] with y hn
    exact le_of_not_gt fun lt => hn ((first y).2 (d x) lt)

variable [CompactSpace X]

theorem denominator (d : X → ℕ) (pos : ∀ x, 0 < d x)
    (upper : ∀ x, ∀ᶠ y in 𝓝 x, d y ≤ d x) :
    ∃ M : ℕ, 0 < M ∧ ∀ x, d x ∣ M := by
  have all : ∃ M : ℕ, 0 < M ∧ ∀ x ∈ (univ : Set X), d x ∣ M := by
    apply isCompact_univ.induction_on
      (p := fun s => ∃ M : ℕ, 0 < M ∧ ∀ x ∈ s, d x ∣ M)
    · exact ⟨1,one_pos,fun _ hx => hx.elim⟩
    · rintro _ _ st ⟨M,hM,dv⟩
      exact ⟨M,hM,fun _ hx => dv _ (st hx)⟩
    · rintro _ _ ⟨a,ha,h1⟩ ⟨b,hb,h2⟩
      refine ⟨a*b,Nat.mul_pos ha hb,?_⟩
      rintro x (hx|hx)
      · exact dvd_mul_of_dvd_left (h1 x hx) _
      · exact dvd_mul_of_dvd_right (h2 x hx) _
    · intro x _
      exact ⟨_, mem_nhdsWithin_of_mem_nhds (upper x), (d x).factorial, Nat.factorial_pos _,
        fun y hy => Nat.dvd_factorial (pos y) hy⟩
  simpa using all

omit [CompactSpace X] in
theorem reindex {d : X → ℕ} {M : ℕ} (hM : 0 < M) (dv : ∀ x, d x ∣ M)
    (upper : ∀ x, ∀ᶠ y in 𝓝 x, d y ≤ d x) :
    (∀ x, 0 < M / d x) ∧ (∀ x, ∀ᶠ y in 𝓝 x, M / d x ≤ M / d y) ∧
    (∀ x y, M / d y = M / d x → d y = d x) := by
  have prod (x) := Nat.div_mul_cancel (dv x)
  have pos (x : X) : 0 < M / d x := by
    by_contra! h
    have eq := prod x
    rw [Nat.eq_zero_of_le_zero h, zero_mul] at eq
    exact hM.ne eq
  refine ⟨pos,?_,?_⟩
  · intro x
    filter_upwards [upper x] with y hy
    exact Nat.le_of_mul_le_mul_right
      (show M / d x * d y ≤ M / d y * d y from
        (Nat.mul_le_mul_left _ hy).trans (le_of_eq ((prod x).trans (prod y).symm)))
      (Nat.pos_of_dvd_of_pos (dv y) hM)
  · intro x y eq
    have same := (prod y).trans (prod x).symm
    rw [eq] at same
    exact Nat.mul_left_cancel (pos x) same

#print axioms Powers.Family.orders
#print axioms Powers.denominator
#check Powers.Family.orders

end Powers
end
