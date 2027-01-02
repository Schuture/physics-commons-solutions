/- The contraction with |01> - |10> has squared norm two.
   The spin dot product is represented by (2 swap - I)/4.
   This file uses only the Lean kernel and core definitions. -/
import Std
namespace Contacts

abbrev Bits := Bool × Bool
abbrev Four := Bits × Bits
abbrev Vector := Four → Int
abbrev Op := Vector → Vector

def delta (x y : Bits) : Int := if x = y then 1 else 0
def dot4 (x y : Bits) : Int := 2 * delta y (x.2,x.1) - delta x y

def ket (y : Bits) : Vector := fun x =>
  delta x.1 y * (delta x.2 (false,true) - delta x.2 (true,false))

def sandwich (T : Op) (x y : Bits) : Int :=
  T (ket y) (x,false,true) - T (ket y) (x,true,false)

def clockwise : Op := fun f x => f ((x.1.2,x.2.1), x.1.1, x.2.2)
def counter : Op := fun f x => f ((x.2.1,x.1.1), x.1.2, x.2.2)
def loopOp : Op := fun f x => 2 * f x - clockwise f x - counter f x

-- Both tests below use physical sites 0 and 1 and the singlet on 2,3.
def leftOp : Op := fun f x => 2 * f ((x.2.1,x.1.2),x.1.1,x.2.2) - f x
def rightOp : Op := fun f x => 2 * f ((x.1.1,x.2.2),x.2.1,x.1.2) - f x
def sameOp : Op := fun f x => 2 * f ((x.1.1,x.2.1),x.1.2,x.2.2) - f x

-- Finite equalities proved by case analysis in the kernel.
macro "by_bits" : tactic =>
  `(tactic| (intro x y
             rcases x with ⟨(_|_),(_|_)⟩ <;>
               rcases y with ⟨(_|_),(_|_)⟩ <;> decide))

theorem cycle_inverse (f : Vector) (x : Four) :
    clockwise (counter f) x = f x ∧ counter (clockwise f) x = f x :=
  ⟨rfl, rfl⟩

theorem norm_two : ∀ x y, sandwich id x y = 2 * delta x y := by by_bits

theorem compressed_cycle : ∀ x y, sandwich loopOp x y = 3 * delta x y - dot4 x y := by
  by_bits

theorem linear_zero : ∀ x y, sandwich leftOp x y = 0 ∧
    sandwich rightOp x y = 0 ∧ sandwich sameOp x y = 0 := by
  by_bits

theorem squared : ∀ x y,
    sandwich (leftOp ∘ leftOp) x y = 6 * delta x y ∧
    sandwich (rightOp ∘ rightOp) x y = 6 * delta x y ∧
    sandwich (sameOp ∘ sameOp) x y = 6 * delta x y := by by_bits

theorem opposite_ends : ∀ x y,
    sandwich (leftOp ∘ rightOp) x y = -2 * dot4 x y ∧
    sandwich (rightOp ∘ leftOp) x y = -2 * dot4 x y := by by_bits

theorem common_end : ∀ x y,
    sandwich (leftOp ∘ sameOp) x y = 2 * dot4 x y ∧
    sandwich (sameOp ∘ leftOp) x y = 2 * dot4 x y := by by_bits

#print axioms compressed_cycle
#print axioms opposite_ends
#print axioms common_end
end Contacts
