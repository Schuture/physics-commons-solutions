import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Tactic.Ring

/-!
Finite, noncommutative freezing step of T7a.

The ring A can be a ring of operators. The commutative ring C provides
multiplication operators, whose images commute with one another. No
commutation is assumed between the fixed directions d i. An index with
d i = 1 and D i = 0 can encode a zeroth-order term. The factor 1/m is
included in the directions and the action on coefficients.

A vertex W may carry labels in addition to its coefficient list, such as
its designation, scale, and the number of available derivative bounds.
The hit operation assigns labels to the result too. Only its exact
coefficient identity is required for the algebraic part.
-/

namespace Frozen

variable {I C A W : Type*} [Fintype I] [CommRing C] [Ring A]

structure Frame (I C A W : Type*) [Fintype I] [CommRing C] [Ring A] where
  ι : C →+* A
  d : I → A
  D : I → C → C
  code : W → I → C
  hit : W → W → W
  rule : ∀ i c, d i * ι c = ι c * d i + ι (D i c)
  contraction : ∀ u v j, code (hit u v) j = ∑ i, code u i * D i (code v j)

variable (F : Frame I C A W)

def op (v : W) : A := ∑ i, F.ι (F.code v i) * F.d i

def moving (P : List W) : A := (P.map (op F)).prod

/-- The accumulator a contains exactly the ordered derivative slots
already exposed, with no coefficient multipliers between them. -/
def fr : List W → A → A
  | [], a => a
  | v :: R, a => ∑ i, F.ι (F.code v i) * fr R (a * F.d i)

/-- One list for each possible target of the first derivative. -/
def hits : W → List W → List (List W)
  | _, [] => []
  | u, v :: R => (F.hit u v :: R) :: (hits u R).map (List.cons v)

theorem cross (u v : W) (j : I) :
    op F u * F.ι (F.code v j) =
      F.ι (F.code v j) * op F u + F.ι (F.code (F.hit u v) j) := by
  unfold op
  rw [F.contraction, map_sum, Finset.sum_mul, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [mul_assoc, F.rule, mul_add, ← mul_assoc, ← map_mul,
    mul_comm (F.code u i), map_mul, mul_assoc, map_mul]

theorem sum_cons (v : W) (L : List (List W)) (a : A) :
    ((L.map (List.cons v)).map (fun Y => fr F Y a)).sum =
      ∑ j, F.ι (F.code v j) * (L.map (fun Y => fr F Y (a * F.d j))).sum := by
  induction L with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons, ih, mul_add, Finset.sum_add_distrib]
    rw [fr]

theorem push (u : W) (R : List W) (a : A) :
    op F u * fr F R a =
      (∑ i, F.ι (F.code u i) * fr F R (F.d i * a)) +
        ((hits F u R).map (fun Y => fr F Y a)).sum := by
  induction R generalizing a with
  | nil =>
    simp only [fr, hits, List.map_nil, List.sum_nil, add_zero, op,
      Finset.sum_mul, mul_assoc]
  | cons v R ih =>
    rw [fr, Finset.mul_sum, hits, List.map_cons, List.sum_cons, sum_cons]
    simp only [← mul_assoc (op F u), cross, add_mul, mul_assoc _ (op F u),
      ih, mul_add, Finset.sum_add_distrib]
    rw [fr.eq_2 F a (F.hit u v) R]
    suffices (∑ j, F.ι (F.code v j) *
        (∑ i, F.ι (F.code u i) * fr F R (F.d i * (a * F.d j)))) =
        ∑ i, F.ι (F.code u i) * fr F (v :: R) (F.d i * a) by
      rw [this]
      rw [add_assoc]
      congr 1
      exact add_comm _ _
    simp only [Finset.mul_sum, fr.eq_2]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    rw [mul_assoc (F.d i), ← mul_assoc, ← map_mul, mul_comm (F.code v j),
      map_mul, mul_assoc]

theorem one_hit (u : W) (R : List W) :
    op F u * fr F R 1 =
      fr F (u :: R) 1 + ((hits F u R).map (fun Y => fr F Y 1)).sum := by
  rw [push, fr.eq_2 F 1 u R]
  simp only [one_mul, mul_one]


/-- We need only the triangle inequalities and the value at zero.
For example, n B can be the L² norm of B applied to one fixed array. -/
structure Gauge (A : Type*) [Ring A] where
  n : A → ℝ
  zero : n 0 = 0
  subadd : ∀ a b, n (a+b) ≤ n a + n b
  diff : ∀ a b, n a ≤ n (a+b) + n b

variable (N : Gauge A)

theorem cost_sum {β : Type*} (L : List β) (f : β → A) (M : ℝ)
    (h : ∀ x ∈ L, N.n (f x) ≤ M) :
    N.n (L.map f).sum ≤ L.length * M := by
  induction L with
  | nil => simp [N.zero]
  | cons x xs ih =>
    rw [List.map_cons, List.sum_cons, List.length_cons, Nat.cast_succ, add_mul, one_mul, add_comm _ M]
    exact le_trans (N.subadd _ _)
      (add_le_add (h x List.mem_cons_self) (ih (fun y hy => h y (List.mem_cons_of_mem _ hy))))

theorem hits_length (u : W) (R : List W) :
    (hits F u R).length = R.length := by
  induction R with
  | nil => rfl
  | cons x xs ih => simp only [hits, List.length_cons, List.length_map, ih]

/-- ok r describes coefficients closed under r further hits. -/
structure Budget (F : Frame I C A W) where
  wt : W → ℝ
  nn : ∀ x, 0 ≤ wt x
  ok : ℕ → W → Prop
  weaken : ∀ {s r : ℕ} {x}, r ≤ s → ok s x → ok r x
  hit_ok : ∀ {r : ℕ} {x y}, ok (r+1) x → ok (r+1) y → ok r (F.hit x y)
  hit_wt : ∀ {r : ℕ} {x y}, ok (r+1) x → ok (r+1) y →
    wt (F.hit x y) ≤ wt x * wt y

variable (B : Budget F)

def weight (R : List W) : ℝ := (R.map B.wt).prod

theorem weight_cons (x : W) (R : List W) :
    weight F B (x :: R) = B.wt x * weight F B R := by
  simp [weight]

theorem weight_nn (R : List W) : 0 ≤ weight F B R := by
  induction R with
  | nil => simp [weight]
  | cons v R ih =>
    rw [weight_cons]
    exact mul_nonneg (B.nn v) ih

theorem hit_term {u : W} {r : ℕ} (hu : B.ok (r+1) u)
    (R : List W) (hr : ∀ v ∈ R, B.ok (r+1) v) (Y : List W) (hy : Y ∈ hits F u R) :
    Y.length = R.length ∧ (∀ v ∈ Y, B.ok r v) ∧
      weight F B Y ≤ B.wt u * weight F B R := by
  induction R generalizing Y with
  | nil => simp [hits] at hy
  | cons v R ih =>
    have hv := hr v List.mem_cons_self
    have ht : ∀ w ∈ R, B.ok (r+1) w := fun w hw => hr w (List.mem_cons_of_mem _ hw)
    rw [hits, List.mem_cons, List.mem_map] at hy
    rcases hy with rfl | ⟨Z, hz, rfl⟩
    · refine ⟨rfl, ?_, ?_⟩
      · intro w hw
        rcases List.mem_cons.mp hw with rfl | hw'
        · exact B.hit_ok hu hv
        · exact B.weaken (Nat.le_succ _) (ht w hw')
      · rw [weight_cons, weight_cons, ← mul_assoc]
        exact mul_le_mul_of_nonneg_right (B.hit_wt hu hv) (weight_nn F B R)
    · obtain ⟨hlen, hok, hwt⟩ := ih ht Z hz
      refine ⟨by simp [hlen], ?_, ?_⟩
      · intro w hw
        rcases List.mem_cons.mp hw with rfl | hw'
        · exact B.weaken (Nat.le_succ _) hv
        · exact hok w hw'
      · rw [weight_cons, weight_cons, mul_left_comm (B.wt u)]
        exact mul_le_mul_of_nonneg_left hwt (B.nn v)

/-- A variable prefix may differentiate all the coefficients of the
frozen suffix, including those already formed by earlier contractions.

Assume an ordinary moving-word bound at lengths through D, with uniform
constant M and the indicated per-vertex weights. Then each suffix of
length s costs at most s! times that bound. -/
theorem suffix (D : ℕ) (M : ℝ) (hm : 0 ≤ M)
    (base : ∀ P : List W, P.length ≤ D → (∀ x ∈ P, B.ok 0 x) →
      N.n (moving F P) ≤ M * weight F B P)
    (s : ℕ) (P R : List W) (hs : R.length = s) (hlen : P.length + s ≤ D)
    (hp : ∀ x ∈ P, B.ok 0 x) (hr : ∀ x ∈ R, B.ok s x) :
    N.n (moving F P * fr F R 1) ≤
      (s.factorial : ℝ) * M * weight F B P * weight F B R := by
  induction s generalizing P R with
  | zero =>
    have he : R = [] := List.length_eq_zero_iff.mp hs
    subst R
    simpa only [fr, mul_one, Nat.factorial_zero, Nat.cast_one, one_mul,
      weight, List.map_nil, List.prod_nil] using base P (by omega) hp
  | succ s ih =>
    cases R with
    | nil => simp at hs
    | cons u R =>
      have hrlen : R.length = s := by simpa using hs
      have hu := hr u List.mem_cons_self
      have ht : ∀ v ∈ R, B.ok (s+1) v := fun v hv => hr v (List.mem_cons_of_mem _ hv)
      let K := (s.factorial : ℝ) * M * weight F B P
      have hk : 0 ≤ K := mul_nonneg (mul_nonneg (Nat.cast_nonneg _) hm) (weight_nn F B P)
      have lead : N.n (moving F (P ++ [u]) * fr F R 1) ≤ K * weight F B (u :: R) := by
        have hp' : ∀ x ∈ P ++ [u], B.ok 0 x := by
          intro x hx
          rcases List.mem_append.mp hx with h | h
          · exact hp x h
          · have : x = u := by simpa using h
            subst x
            exact B.weaken (Nat.zero_le _) hu
        have h := ih (P ++ [u]) R hrlen (by simp; omega) hp'
          (fun x hx => B.weaken (Nat.le_succ _) (ht x hx))
        have hw : weight F B (P ++ [u]) = weight F B P * B.wt u := by
          simp [weight]
        rw [hw] at h
        simpa only [K, weight_cons, mul_assoc] using h
      have err := cost_sum N (hits F u R) (fun Y => moving F P * fr F Y 1)
        (K * weight F B (u :: R)) (by
          intro Y hy
          obtain ⟨hl, ho, hw⟩ := hit_term F B hu R ht Y hy
          rw [weight_cons]
          exact le_trans (ih P Y (hl.trans hrlen) (by omega) hp ho)
            (mul_le_mul_of_nonneg_left hw hk))
      rw [hits_length, hrlen] at err
      have swap : moving F (P ++ [u]) * fr F R 1 =
          moving F P * fr F (u :: R) 1 +
            ((hits F u R).map (fun Y => moving F P * fr F Y 1)).sum := by
        simp only [moving, List.map_append, List.prod_append, List.map_singleton,
          List.prod_singleton, mul_assoc, one_hit, mul_add, List.sum_map_mul_left]
      have bound := N.diff (moving F P * fr F (u :: R) 1)
        ((hits F u R).map (fun Y => moving F P * fr F Y 1)).sum
      rw [← swap] at bound
      refine le_trans (le_trans bound (add_le_add lead err)) ?_
      rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_succ]
      unfold K
      exact le_of_eq (by ring)

/-- With t=m^(-1/4) one hit supplies t^2. It pays for up to two
lost designations even if both inputs already carried small factors.
This is the only arithmetic needed to check hit_wt in this application. -/
theorem pay (t a b : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (i j : ℕ) (hi : i ≤ 1) (hj : j ≤ 1) :
    a * b * t^2 ≤ (a * t^i) * (b * t^j) := by
  have h : t^2 ≤ t^i * t^j := by
    have aux (k : ℕ) (hk : k ≤ 1) : t ≤ t^k := by
      rcases (show k = 0 ∨ k = 1 by omega) with rfl | rfl
      · simpa using ht'
      · exact le_of_eq (pow_one t).symm
    rw [pow_two]
    exact mul_le_mul (aux i hi) (aux j hj) ht (le_trans ht (aux i hi))
  exact le_trans (mul_le_mul_of_nonneg_left h (mul_nonneg ha hb))
    (le_of_eq (by ring))

theorem tagged (D : ℕ) (M t : ℝ) (hm : 0 ≤ M)
    (base : ∀ P : List W, P.length ≤ D → (∀ x ∈ P, B.ok 0 x) →
      N.n (moving F P) ≤ M * weight F B P)
    (R : List W) (hlen : R.length ≤ D) (hr : ∀ x ∈ R, B.ok R.length x)
    (tag : W → ℕ) (hw : ∀ x ∈ R, B.wt x = t ^ (tag x)) :
    N.n (fr F R 1) ≤ (R.length.factorial : ℝ) * M * t ^ (R.map tag).sum := by
  have weights (L : List W) (h : ∀ x ∈ L, B.wt x = t ^ (tag x)) :
      weight F B L = t ^ (L.map tag).sum := by
    induction L with
    | nil => simp [weight]
    | cons x L ih =>
      rw [weight_cons, h x List.mem_cons_self,
        ih (fun y hy => h y (List.mem_cons_of_mem _ hy)), List.map_cons,
        List.sum_cons, pow_add]
  have h := suffix F N B D M hm base R.length [] R rfl (by simpa) (by simp) hr
  rw [weights R hw] at h
  simpa [weight, moving] using h

#print axioms one_hit
#print axioms suffix
#print axioms pay
#print axioms tagged
end Frozen
