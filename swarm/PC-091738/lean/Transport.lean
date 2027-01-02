/- Forest transport for any noncommutative group. Use any root in each tree.
   The two orientations on an edge have inverse transports.
   Paths are finite lists of all vertices after the initial one. -/
import Mathlib.Algebra.Group.Basic
namespace Transport

variable {V G : Type} [Group G]
variable (parent : V → V) (depth : V → Nat) (hop : V → V → G)

def Adj (u v : V) : Prop :=
  (parent u = v ∧ depth u = depth v + 1) ∨
  (parent v = u ∧ depth v = depth u + 1)

def climb : Nat → V → G
| 0, _ => 1
| n+1, v => hop v (parent v) * climb n (parent v)

def gauge (v : V) := climb parent hop (depth v) v

theorem up {u v : V} (hp : parent u = v) (hd : depth u = depth v + 1) :
    hop u v = gauge parent depth hop u * (gauge parent depth hop v)⁻¹ := by
  unfold gauge
  rw [hd, climb, hp, mul_assoc, mul_inv_cancel, mul_one]

variable (reverse : ∀ u v, Adj parent depth u v → hop v u = (hop u v)⁻¹)
include reverse in
theorem transport {u v : V} (h : Adj parent depth u v) :
    hop u v = gauge parent depth hop u * (gauge parent depth hop v)⁻¹ := by
  rcases h with h|h
  · exact up parent depth hop h.1 h.2
  · rw [reverse v u (Or.inl h), up parent depth hop h.1 h.2, mul_inv_rev, inv_inv]

def valid : V → List V → Prop
| _, [] => True
| u, v :: l => Adj parent depth u v ∧ valid v l

def prod : V → List V → G
| _, [] => 1
| u, v :: l => hop u v * prod v l

def dest : V → List V → V
| u, [] => u
| _, v :: l => dest v l

include reverse in
theorem telescope {u : V} {l : List V} (h : valid parent depth u l) :
    prod hop u l = gauge parent depth hop u * (gauge parent depth hop (dest u l))⁻¹ := by
  induction l generalizing u with
  | nil => rw [prod, dest, mul_inv_cancel]
  | cons v l ih =>
    rw [valid] at h
    rw [prod, dest, transport parent depth hop reverse h.1, ih h.2,
      mul_assoc, inv_mul_cancel_left]

include reverse in
theorem equal_routes {u : V} {l r : List V}
    (hl : valid parent depth u l) (hr : valid parent depth u r)
    (he : dest u l = dest u r) : prod hop u l = prod hop u r := by
  rw [telescope parent depth hop reverse hl, telescope parent depth hop reverse hr, he]

include reverse in
theorem closed {u : V} {l : List V}
    (hl : valid parent depth u l) (he : dest u l = u) : prod hop u l = 1 := by
  rw [telescope parent depth hop reverse hl, he, mul_inv_cancel]

#print axioms equal_routes
#print axioms closed
end Transport
