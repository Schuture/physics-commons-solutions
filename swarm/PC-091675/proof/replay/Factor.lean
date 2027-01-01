import Composed
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
Factor a nonnegative, analytic germ with finite vanishing order d.
The shifted series is continuous and strictly positive at zero. This
also forces the parity used on the left of a maximum.
-/

open Filter Topology Set
noncomputable section
namespace Powers
variable {f g : ℝ → ℝ} {a b : ℕ → ℝ} {d : ℕ}

theorem at_zero_sum (a : ℕ → ℝ) : HasSum (fun i => (0:ℝ)^i * a i) (a 0) := by
  have h := hasSum_single (f := fun i : ℕ => (0:ℝ)^i * a i) 0
    (fun i hi => by simp [zero_pow hi])
  simpa using h

theorem Expands.scale (e : Expands f a) (k : ℝ) :
    Expands (fun t => k * f t) (fun i => k * a i) := by
  filter_upwards [e] with t ht
  exact (ht.mul_left k).congr_fun fun i => by ring

def center (a : ℕ → ℝ) (i : ℕ) := if i = 0 then 0 else a i

theorem Expands.centered (e : Expands f a) :
    Expands (fun t => f t - a 0) (center a) := by
  filter_upwards [e] with t ht
  have c : HasSum (fun i : ℕ => if i = 0 then a 0 else 0) (a 0) := by
    simpa using hasSum_single (f := fun i : ℕ => if i = 0 then a 0 else 0) 0
      (fun i hi => by simp [hi])
  apply (ht.sub c).congr_fun
  intro i
  by_cases h : i = 0
  · simp [h,center]
  · simp [h,center]

def shift (a : ℕ → ℝ) (i : ℕ) := if i = 0 then 0 else a (i-1)
theorem Expands.shifted (e : Expands f a) :
    Expands (fun t => t * f t) (shift a) := by
  filter_upwards [e] with t ht
  apply (hasSum_nat_add_iff' 1).mp
  rw [Finset.sum_range_one]
  simp only [shift, ite_true, mul_zero, sub_zero, Nat.add_one_ne_zero,
    ite_false, Nat.add_sub_cancel]
  apply (ht.mul_left t).congr_fun
  intro i
  rw [pow_succ']
  ring

def tail (f : ℝ → ℝ) (a : ℕ → ℝ) (d : ℕ) (t : ℝ) := if t = 0 then a d else f t / t^d

theorem Expands.tail (e : Expands f a) (vanish : ∀ i < d, a i = 0) :
    Expands (Powers.tail f a d) (fun i => a (i+d)) := by
  filter_upwards [e] with t ht
  by_cases t0 : t = 0
  · subst t
    simpa [Powers.tail] using at_zero_sum (fun i => a (i+d))
  have z : (∑ i ∈ Finset.range d, t ^ i * a i) = 0 :=
    Finset.sum_eq_zero fun i hi => by rw [vanish i (Finset.mem_range.mp hi), mul_zero]
  have h := (hasSum_nat_add_iff' d).mpr ht
  rw [z, sub_zero] at h
  apply (hasSum_mul_left_iff (pow_ne_zero d t0)).mp
  rw [Powers.tail, ite_eq_right t0, mul_div_cancel₀ _ (pow_ne_zero d t0)]
  apply h.congr_fun
  intro i
  rw [pow_add]
  ring

def Leading (a : ℕ → ℝ) (d : ℕ) : Prop := a d ≠ 0 ∧ ∀ i < d, a i = 0

theorem order (e : Expands f a) (hf : AnalyticOnNhd ℝ f univ)
    (notzero : ∃ x, f x ≠ 0) : ∃ d, Leading a d := by
  classical
  have has : ∃ i, a i ≠ 0 := by
    by_contra! all
    have ez : Expands (fun _ => 0) a := by
      apply Eventually.of_forall
      intro t
      simp [all]
    have eq := hf.eq_of_eventuallyEq (analyticOnNhd_const (v := (0:ℝ))) (e.germ ez)
    obtain ⟨x,hx⟩ := notzero
    exact hx (congrFun eq x)
  exact ⟨Nat.find has, Nat.find_spec has, fun i hi => not_ne_iff.mp (Nat.find_min has hi)⟩

theorem factor (hd : 0 < d) (zero : f 0 = 0) (t : ℝ) : f t = t^d * tail f a d t := by
  by_cases h : t = 0
  · subst t
    simp [zero,zero_pow hd.ne']
  · rw [tail, ite_eq_right h, mul_div_cancel₀ _ (pow_ne_zero d h)]

theorem data (e : Expands f a) (zero : f 0 = 0) (positive : ∀ t, 0 ≤ f t)
    (first : Leading a d) :
    0 < d ∧ 0 < a d ∧ (-1:ℝ)^d = 1 := by
  have hd : 0 < d := Nat.pos_of_ne_zero (fun h => first.1 (h.symm ▸ e.at_zero.symm.trans zero))
  have ct := (e.tail first.2).series.analyticAt.continuousAt
  have val : tail f a d 0 = a d := by simp [tail]
  have hp : 0 < a d := by
    rcases lt_or_gt_of_ne first.1 with neg | pos
    · obtain ⟨t, lt, neg'⟩ := (show ∀ᶠ t in 𝓝[>] (0:ℝ), 0 < t ∧ tail f a d t < 0 from
        (eventually_mem_nhdsWithin).and (eventually_nhdsWithin_of_eventually_nhds
          (ct.eventually (gt_mem_nhds (val.trans_lt neg))))).exists
      have h : f t < 0 := by
        rw [factor (d := d) (a := a) hd zero t]
        exact mul_neg_of_pos_of_neg (pow_pos lt _) neg'
      exact (h.not_ge (positive t)).elim
    · exact pos
  refine ⟨hd,hp,?_⟩
  obtain ⟨t, lt, pos'⟩ := (show ∀ᶠ t in 𝓝[<] (0:ℝ), t < 0 ∧ 0 < tail f a d t from
    (eventually_mem_nhdsWithin).and (eventually_nhdsWithin_of_eventually_nhds
      (ct.eventually (lt_mem_nhds (hp.trans_eq val.symm))))).exists
  have sq : ((-1:ℝ)^d)^2 = 1 := by rw [← pow_mul, mul_comm, pow_mul]; simp
  rcases sq_eq_one_iff.mp sq with one | minus
  · exact one
  have bad : t^d < 0 := by
    have h := pow_pos (neg_pos.mpr lt) d
    rw [neg_eq_neg_one_mul t, mul_pow, minus, neg_one_mul] at h
    exact neg_pos.mp h
  have nonneg := positive t
  rw [factor (d := d) (a := a) hd zero t] at nonneg
  exact (nonneg.not_gt (mul_neg_of_neg_of_pos bad pos')).elim

#print axioms Powers.data
#check Powers.data
end Powers
end
