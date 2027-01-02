import Mathlib.Data.List.Perm.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
Finite norm induction with nested supports for the tagged words in T7a.

A word with l tags is measured in units Δ^(l/2). The analytic local
inequalities in the paper supply the hypotheses Rules. The main theorem
proves that they suffice, including every support index in the recursion.
The rightward argument is allowed one further support because every
error it calls has already lost at least one tag.
-/

namespace LocalTags

/-- Exact localized difference of squares, using the real part of a
pairing. Only pairings with a cutoff on the second vector need adjoints.
N and T are a differential operator and its formal adjoint. D and E are
the multiplication terms from one derivative on the squared cutoff. -/
theorem boundary {V : Type*} [AddCommGroup V]
    (B : V → V → ℝ) (χ N T D E : V → V) (g : V)
    (add : ∀ x y, B g (x+y) = B g x + B g y)
    (sub : ∀ x y, B g (x-y) = B g x - B g y)
    (loc : ∀ x, B (χ x) (χ x) = B x (χ (χ x)))
    (ibp₁ : ∀ v, B (T g) (χ (χ v)) = B g (N (χ (χ v))))
    (ibp₂ : ∀ v, B (N g) (χ (χ v)) = B g (T (χ (χ v))))
    (prod₁ : ∀ v, N (χ (χ v)) = χ (χ (N v)) + D v)
    (prod₂ : ∀ v, T (χ (χ v)) = χ (χ (T v)) + E v)
    (lin : ∀ x y, χ (x-y) = χ x - χ y) :
    B (χ (T g)) (χ (T g)) - B (χ (N g)) (χ (N g)) =
      B g (χ (χ (N (T g) - T (N g)))) + B g (D (T g)) - B g (E (N g)) := by
  rw [loc, loc, ibp₁, ibp₂, prod₁, prod₂, add, add, lin, lin, sub]
  ring

inductive Kind
| ordinary
| right       -- null or two-body difference
| left        -- formal adjoint
deriving DecidableEq

variable {W : Type*}

/-- L bounds the number of atoms, R is the index of the largest open
support. Validity includes the tag count l, bounds on atomic length
and enough potential coefficient contractions for l more reductions. -/
structure Model (W : Type*) where
  L : ℕ
  R : ℕ
  K : ℝ
  Kge : 1 ≤ K
  kind : W → Kind
  valid : ℕ → List W → Prop
  size : ∀ {l w}, valid l w → w.length ≤ L
  perm : ∀ {l w y}, valid l w → w.Perm y → valid l y
  tagged : ∀ {l w}, 0 < l → valid l w → ∃ x ∈ w, kind x ≠ .ordinary
  cost : ℕ → List W → ℝ
  nn : ∀ s w, 0 ≤ cost s w

variable (M : Model W)

/-- One previous norm, for instance the largest normalized norm among
finitely many shorter-tag error terms, or zero for an empty sum. -/
def old (l : ℕ) (a : ℝ) : Prop :=
  a = 0 ∨ ∃ (j s : ℕ) (w : List W),
    j < l ∧ s+j ≤ M.R ∧ M.valid j w ∧ a = M.cost s w

/-- These are local assumptions, prior to the induction. In adj the
auxiliary X bounds the actual norm on the smaller support. The comparison
word u :: T is measured on the next support with the same number of tags. -/
structure Rules (M : Model W) : Prop where
  swap : ∀ {s l : ℕ} {P T : List W} {x y : W}, 0 < l → s+l ≤ M.R+1 →
    M.valid l (P ++ x :: y :: T) → (M.kind x ≠ .ordinary ∨ M.kind y ≠ .ordinary) →
    ∃ a, old M l a ∧ M.cost s (P ++ x :: y :: T) ≤ M.cost s (P ++ y :: x :: T) + M.K*a
  terminal : ∀ {s l : ℕ} {P : List W} {x : W}, 0 < l → s+l ≤ M.R+1 →
    M.valid l (P ++ [x]) → M.kind x = .right →
    ∃ a, old M l a ∧ M.cost s (P ++ [x]) ≤ M.K*a
  adj : ∀ {s l : ℕ} {T : List W} {x : W}, 0 < l → s+l ≤ M.R →
    M.valid l (x :: T) → M.kind x = .left →
    ∃ (a X : ℝ) (u : W), old M l a ∧ M.kind u = .right ∧ M.valid l (u :: T) ∧
      M.cost s (x :: T) ≤ X ∧
      X^2 ≤ (M.cost (s+1) (u :: T))^2 + M.K*a^2 +
        M.K*a*(X + M.cost (s+1) (u :: T))

variable (Q : Rules M)
include Q

theorem goRight {s l : ℕ} {H : ℝ} {P T : List W} {x : W}
    (hl : 0 < l) (hs : s+l ≤ M.R+1) (hk : M.kind x = .right)
    (hw : M.valid l (P ++ x :: T))
    (ho : ∀ a, old M l a → a ≤ H) :
    M.cost s (P ++ x :: T) ≤ (T.length + 1 : ℝ) * (M.K*H) := by
  have kn : 0 ≤ M.K := le_trans zero_le_one M.Kge
  induction T generalizing P with
  | nil =>
    obtain ⟨a, ha, hb⟩ := Q.terminal hl hs hw hk
    simpa using le_trans hb (mul_le_mul_of_nonneg_left (ho a ha) kn)
  | cons y T ih =>
    obtain ⟨a, ha, hb⟩ := Q.swap hl hs hw (Or.inl (by simp [hk]))
    have hw' := M.perm hw ((List.Perm.swap y x T).append_left P)
    rw [List.append_cons P y] at hw' hb
    refine le_trans hb (le_trans
      (add_le_add (ih hw') (mul_le_mul_of_nonneg_left (ho a ha) kn)) ?_)
    rw [List.length_cons, Nat.cast_succ]
    exact le_of_eq (by ring)

omit Q in
theorem absorb {X Y a C : ℝ} (hc : 1 ≤ C) (ha : 0 ≤ a) (hy : 0 ≤ Y)
    (h : X^2 ≤ Y^2 + C*a^2 + C*a*(X+Y)) :
    X ≤ Y + 2*C*a := by
  have ca : a ≤ C*a := by simpa using mul_le_mul_of_nonneg_right hc ha
  have nn : 0 ≤ C*a := le_trans ha ca
  by_contra bad
  have big : Y + 2*C*a < X := lt_of_not_ge bad
  have h1 : 0 < (X - Y - 2*C*a)*(X+Y) := mul_pos (by linarith) (by linarith)
  have h2 : 0 ≤ C*a*(X+Y-a) := mul_nonneg nn (by linarith)
  nlinarith only [h,h1,h2]


omit Q in
theorem old_nn {a : ℝ} {l : ℕ} (h : old M l a) : 0 ≤ a := by
  rcases h with rfl | ⟨j,s,w,_,_,_,rfl⟩
  · exact le_rfl
  · exact M.nn s w

theorem goLeft {s l : ℕ} {H : ℝ} {P T : List W} {x : W}
    (hl : 0 < l) (hs : s+l ≤ M.R) (hk : M.kind x = .left)
    (hw : M.valid l (P.reverse ++ x :: T))
    (ho : ∀ a, old M l a → a ≤ H) :
    M.cost s (P.reverse ++ x :: T) ≤ (P.length + M.L + 3 : ℝ) * (M.K*H) := by
  have kn : 0 ≤ M.K := le_trans zero_le_one M.Kge
  have hn : 0 ≤ H := ho 0 (Or.inl rfl)
  have nn : 0 ≤ M.K * H := mul_nonneg kn hn
  induction P generalizing T with
  | nil =>
    simp only [List.reverse_nil, List.nil_append] at hw ⊢
    obtain ⟨a, X, u, ha, hu, hU, leX, ineq⟩ := Q.adj hl hs hw hk
    have hX := absorb M.Kge (old_nn M ha) (M.nn _ _) ineq
    have right := goRight M Q (s:=s+1) (x:=u) (P:=[]) (T:=T) hl
      (by omega) hu hU ho
    rw [List.nil_append] at right
    have len : (T.length : ℝ) ≤ M.L := by
      have len' := M.size hw
      rw [List.length_cons] at len'
      exact Nat.cast_le.mpr (by omega)
    have h1 := mul_le_mul_of_nonneg_right (add_le_add_left len 1) nn
    have h2 := mul_le_mul_of_nonneg_left (ho a ha) kn
    rw [List.length_nil, Nat.cast_zero]
    exact le_trans leX (le_trans hX (by linarith))
  | cons y P ih =>
    simp only [List.reverse_cons, List.append_assoc, List.cons_append,
        List.nil_append] at hw ⊢
    obtain ⟨a, ha, hb⟩ := Q.swap hl (Nat.le_succ_of_le hs) hw (Or.inr (by simp [hk]))
    have hw' := M.perm hw ((List.Perm.swap x y T).append_left P.reverse)
    refine le_trans hb (le_trans
      (add_le_add (ih hw') (mul_le_mul_of_nonneg_left (ho a ha) kn)) ?_)
    rw [List.length_cons, Nat.cast_succ]
    exact le_of_eq (by ring)

/-- One simultaneous bound per tag count, uniform on s+l ≤ R. -/
theorem step {s l : ℕ} {H : ℝ} {w : List W} (hl : 0 < l) (hs : s+l ≤ M.R)
    (hw : M.valid l w) (ho : ∀ a, old M l a → a ≤ H) :
    M.cost s w ≤ (2*(M.L:ℝ)+3)*M.K*H := by
  have hn : 0 ≤ H := ho 0 (Or.inl rfl)
  have kn : 0 ≤ M.K := le_trans zero_le_one M.Kge
  obtain ⟨x,hx,hk⟩ := M.tagged hl hw
  obtain ⟨P,T,rfl⟩ := List.mem_iff_append.mp hx
  have len := M.size hw
  rw [List.length_append, List.length_cons] at len
  have lp : (P.length:ℝ) ≤ M.L := Nat.cast_le.mpr (by omega)
  have lt : (T.length:ℝ) ≤ M.L := Nat.cast_le.mpr (by omega)
  rw [mul_assoc]
  cases he : M.kind x with
  | ordinary => exact (hk he).elim
  | right =>
    refine le_trans (goRight M Q hl (Nat.le_succ_of_le hs) he hw ho)
      (mul_le_mul_of_nonneg_right ?_ (mul_nonneg kn hn))
    have : (0:ℝ) ≤ M.L := Nat.cast_nonneg _
    linarith
  | left =>
    have h := goLeft M Q (P:=P.reverse) (T:=T) hl hs he
      (by simpa using hw) ho
    rw [List.reverse_reverse, List.length_reverse] at h
    exact le_trans h (mul_le_mul_of_nonneg_right (by linarith) (mul_nonneg kn hn))


/-- From an ordinary bound B, control every word with at most n tags
on each support where the word's own tag count leaves enough room. -/
theorem all_tags {B : ℝ} (hb : 0 ≤ B)
    (hbase : ∀ (s : ℕ) (w : List W), s ≤ M.R → M.valid 0 w → M.cost s w ≤ B)
    (n l s : ℕ) (w : List W) (hl : l ≤ n) (hs : s+l ≤ M.R) (hw : M.valid l w) :
    M.cost s w ≤ ((2*(M.L:ℝ)+3)*M.K)^n * B := by
  let A := (2*(M.L:ℝ)+3)*M.K
  have hg : 1 ≤ A := by
    have hn : (0:ℝ) ≤ M.L := Nat.cast_nonneg _
    have h' : 1 ≤ 2*(M.L:ℝ)+3 := by linarith
    exact le_trans M.Kge (by simpa [A] using
      mul_le_mul_of_nonneg_right h' (le_trans zero_le_one M.Kge))
  change M.cost s w ≤ A^n * B
  induction n generalizing l s w with
  | zero =>
    have he : l = 0 := by omega
    subst l
    rw [pow_zero, one_mul]
    exact hbase s w (by omega) hw
  | succ n ih =>
    have nn : 0 ≤ A^n * B := mul_nonneg (pow_nonneg (le_trans zero_le_one hg) n) hb
    rw [pow_succ', mul_assoc]
    by_cases h : l = 0
    · have hi := ih l s w (by omega) hs hw
      exact le_trans hi (by simpa using mul_le_mul_of_nonneg_right hg nn)
    · apply step M Q (by omega) hs hw
      intro a ha
      rcases ha with rfl | ⟨j,r,v,lt,hs',hv,rfl⟩
      · exact nn
      · exact ih j r v (by omega) hs' hv

#print axioms boundary
#print axioms absorb
#print axioms goRight
#print axioms goLeft
#print axioms all_tags
end LocalTags
