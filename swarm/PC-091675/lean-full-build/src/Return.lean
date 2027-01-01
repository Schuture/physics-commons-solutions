import Contact
import Cycle
import Powers

/-!
A single deduction from constant gap deficits and returning to the same
component after k steps to equality of the analytic inverse germs after
2k steps. The function of x at step i is evaluated at R^i x. The real
variable t satisfies ε = t^M, so the leading exponent m is M/d.
-/

open Filter Topology Powers
noncomputable section
namespace GapReturn
variable {Z : Type*} [TopologicalSpace Z]

structure Inverse (Z : Type*) [TopologicalSpace Z] where
  m : Z → ℕ
  g : Z → ℝ → ℝ
  c : Z → ℕ → ℝ
  pos : ∀ x, 0 < m x
  lower : ∀ x, ∀ᶠ y in 𝓝 x, m x ≤ m y
  series : ∀ x, Expands (g x) (c x)
  zero : ∀ x, c x 0 = 0
  leading : ∀ x, 0 < c x 1
  cont : ∀ x i, ContinuousWithinAt (fun z => c z i) {y | m y = m x} x

variable (A B : Inverse Z)

def val (j : ℕ) (x : Z) := slot (A.m x) (A.c x) j

def side (s : ℝ) (hs : s = 1 ∨ s = -1) : Contact.Side Z where
  m := A.m
  coeff := fun j x => s * s^(j / A.m x) * val A j x
  lower := A.lower
  absent := by
    intro j x hj
    by_cases h0 : j = 0
    · simp [h0, val, slot, A.zero]
    have nd : ¬ A.m x ∣ j := fun d => (Nat.le_of_dvd (Nat.pos_of_ne_zero h0) d).not_gt hj
    simp [val, slot, nd]
  leading := by
    intro x
    have one : val A (A.m x) x = A.c x 1 := by
      simpa only [val, mul_one] using read_slot (A.pos x) (A.c x) 1
    rw [one, Nat.div_self (A.pos x), pow_one]
    rcases hs with rfl | rfl <;> simpa using A.leading x
  on_stratum := by
    intro j x
    let z : ℝ := s * s^(j / A.m x)
    by_cases h : A.m x ∣ j
    · apply (continuousWithinAt_const (b := z) |>.mul (A.cont x (j / A.m x))).congr
      · intro y hy
        change A.m y = A.m x at hy
        simp [z, val, slot, hy, h]
      · simp [z, val, slot, h]
    · apply (continuousWithinAt_const (b := (0 : ℝ))).congr
      · intro y hy
        change A.m y = A.m x at hy
        simp [val, slot, hy, h]
      · simp [val, slot, h]

def Same : Prop := ∀ x y, ∀ᶠ t in 𝓝[>] (0 : ℝ),
    deficit (A.g x) (B.g x) (A.m x) (B.m x) t =
    deficit (A.g y) (B.g y) (A.m y) (B.m y) t

theorem equal (same : Same A B) (j : ℕ) (x y : Z) :
    val A j x - (-1 : ℝ)^(j / B.m x) * val B j x =
    val A j y - (-1 : ℝ)^(j / B.m y) * val B j y :=
  congrFun (Powers.compare (A.series x) (B.series x) (A.series y) (B.series y)
    (A.pos x) (B.pos x) (A.pos y) (B.pos y) (same x y)) j

theorem fixed (same : Same A B) :
    Contact.FixedSum (side A 1 (Or.inl rfl)) (side B (-1) (Or.inr rfl)) := by
  intro j
  apply (IsLocallyConstant.iff_eventually_eq _).mpr
  intro x
  apply Eventually.of_forall
  intro y
  simpa [side, sub_eq_add_neg] using equal A B same j y x

variable [PreconnectedSpace Z]

theorem orders (same : Same A B) (x y : Z) : A.m x = A.m y ∧ B.m x = B.m y :=
  Contact.onComponent _ _ (fixed A B same) x y

theorem step (same : Same A B) (j : ℕ) (x : Z) :
    Cycle.Step (val A j) (val B j) := by
  have rel (y : Z) := equal A B same j y x
  let e := (-1 : ℝ)^(j / B.m x)
  refine ⟨val A j x - e * val B j x, ?_⟩
  have constant (y : Z) : val A j y - e * val B j y = val A j x - e * val B j x := by
    have r := rel y
    rw [(orders A B same y x).2] at r
    exact r
  have sign : e = 1 ∨ e = -1 := by
    have sq : e^2 = 1 := by
      unfold e
      rw [← pow_mul, mul_comm, pow_mul]
      simp
    exact sq_eq_one_iff.mp sq
  rcases sign with he | he
  · left
    intro y
    simpa only [he, one_mul] using constant y
  · right
    intro y
    simpa only [he, neg_one_mul, sub_neg_eq_add] using constant y

theorem value_continuous (same : Same A B) (j : ℕ) : Continuous (val A j) := by
  have ct : ∀ x, ContinuousAt (side A 1 (Or.inl rfl) |>.coeff j) x := by
    intro x
    apply ((side A 1 (Or.inl rfl)).on_stratum j x).continuousAt
    exact Eventually.of_forall fun y => (orders A B same y x).1
  simpa [side] using continuous_iff_continuousAt.mpr ct

/-- X i is the inverse data at the i-th maximum starting from x in the
chosen component. T is the return after k maxima. -/
theorem return_germ [CompactSpace Z] (k : ℕ) (hk : 0 < k) (T : Z → Z)
    (X : ℕ → Inverse Z)
    (laws : ∀ i < k, Same (X i) (X (i+1)))
    (back_m : ∀ x, (X k).m x = (X 0).m (T x))
    (back_c : ∀ x, (X k).c x = (X 0).c (T x)) (x : Z) :
    (X 0).m (T (T x)) = (X 0).m x ∧ (X 0).g (T (T x)) =ᶠ[𝓝 0] (X 0).g x := by
  have ord := (orders _ _ (laws 0 hk) (T (T x)) x).1
  refine ⟨ord, ?_⟩
  have coeff (j : ℕ) : val (X 0) j (T (T x)) = val (X 0) j x := by
    apply Cycle.twoTurns k (fun i => val (X i) j) T _ _ (value_continuous _ _ (laws 0 hk) j)
    · exact fun i hi => step _ _ (laws i hi) j x
    · intro u
      simp only [val, back_m, back_c]
  have same : (X 0).c (T (T x)) = (X 0).c x := by
    funext i
    have c := coeff ((X 0).m x * i)
    simp only [val, ord, read_slot ((X 0).pos x)] at c
    exact c
  have ss := (X 0).series (T (T x))
  rw [same] at ss
  exact ss.germ ((X 0).series x)

#print axioms GapReturn.return_germ
#check GapReturn.return_germ

end GapReturn
end
