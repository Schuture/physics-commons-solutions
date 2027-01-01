import StarJet

/-! Adapted from Finn Rudolph's QS/Proofs/AlgStarCompute.lean at 0cf8fd5,
Apache-2.0. This diagnostic uses the same arithmetic with executable
recursion and prefix tables, with an equality proof for the entire test.
No code here is imported by the application. -/
open QS QS.Cert QS.PressurePlace
open QS.ParticularAlg.Fast.Branch.Signed.StarSeries
open QS.ParticularAlg.Fast.Branch.Signed.StarSeries.Compute (γ variableAt)
open QS.PressurePlace.SeriesJet (Jet Value)
namespace Diagnostic.Star
open Poly
set_option maxHeartbeats 2000000

def initial : ℕ → Jet
  | 0 => constant 0
  | 1 => constant 1
  | 2 => constant 0
  | 3 => constant 2
  | 4 => constant (-4)
  | 5 => constant 0
  | 6 => fun n => Value.raw (bif Nat.beq n 0 then variableAt 5 0 else [])
  | _ => fun n => Value.raw (bif Nat.beq n 0 then variableAt 6 0 else [])

theorem initial_eq : initial = Compute.start := by
  funext i
  match i with
  | 0 | 1 | 2 | 3 | 4 | 5 | 6 | _+7 => simp only [initial, constant_eq, Compute.start]

def factor (z : ℤ) := shift z 0

theorem factor_eq : factor = Compute.times := by unfold factor; rw [shift_eq]; rfl

def pivot : CPoly :=
  let X := variableAt 0 2
  let Y := variableAt 1 2
  let B := variableAt 2 2
  let V := variableAt 3 4
  let A := variableAt 4 4
  let P := plus (factor (-3) X) (plus (factor 4 Y) (factor 3 B))
  let Q := plus (factor (-3) Y) (factor (-1) B)
  plus (divide 8 (plus (times X P) (times Y Q))) (plus (factor 4 V) (factor (-5) A))

theorem pivot_eq : pivot = Compute.pivot := by
  simp only [pivot,Compute.pivot,divide_eq,plus_eq,times_eq,factor_eq]

def solve (old : ℕ → Jet) (n : ℕ) : Table CPoly :=
  let src := tab 6 fun j => (subst (n+1) old (velocity j)).read n |>.poly
  let two := Nat.beq n 2
  let four := Nat.beq n 4
  let slow := fun p => divide (Nat.mul 32 (Nat.sub n 2)) p
  let fast := fun p => divide (Nat.mul 32 (Nat.sub n 4)) p
  let X := bif two then variableAt 0 2 else slow (src.read 0)
  let Y := bif two then variableAt 1 2 else slow (src.read 5)
  let T := bif four then variableAt 3 4 else bif two then [] else fast (src.read 1)
  let A := bif four then variableAt 4 4 else bif two then divide 4 (negative (plus X Y))
    else fast (plus (src.read 2) (factor 16 (plus X Y)))
  let S := bif two then variableAt 2 2 else
    slow (plus (src.read 4) (factor 32 (plus (plus X Y) (plus (factor 4 A) (factor (-8) T)))))
  let B := bif four then pivot else bif two then plus A (divide 2 (negative S))
    else fast (plus (src.read 3) (factor 32 (plus S (plus (factor 4 T) (factor (-2) A)))))
  tab 8 (args X T A B S Y [] [])

theorem solve_eq (old : ℕ → Jet) (n : ℕ) : (solve old n).read = Compute.solve old n := by
  funext i
  simp only [solve, Compute.solve, tab_eq, subst_eq, divide_eq, negative_eq, plus_eq,
    factor_eq, pivot_eq]

def extend (old : ℕ → Jet) (n : ℕ) : Table Jet :=
  let col := solve old n
  tab 8 fun i m => bif Nat.beq m n then Value.raw (col.read i) else old i m

theorem extend_eq (old : ℕ → Jet) (n : ℕ) : (extend old n).read = Compute.extend old n := by
  funext i m
  simp only [extend,tab_eq,solve_eq,Compute.extend]

def expand : ℕ → Table Jet
  | 0 => tab 8 initial
  | k+1 => extend (expand k).read (Nat.mul 2 (Nat.succ k))

theorem expand_eq (k : ℕ) : (expand k).read = Compute.expand k := by
  induction k with
  | zero => rw [expand,tab_eq,initial_eq]; rfl
  | succ k ih => rw [expand,extend_eq,ih]; rfl

def residual (offset z n : ℕ) : Value :=
  let i := Nat.add offset (Nat.div n 2)
  let k := Nat.div (Nat.mul z (Nat.pow γ n)) (denominator i)
  Value.raw (bif Nat.beq (Nat.mod n 2) 0 then factor (Int.ofNat k) (residualRow i) else [])

theorem residual_eq : residual = Compute.residual := by
  unfold residual
  rw [factor_eq]
  rfl

def test : Bool :=
  let u := expand 11
  let sub := subst 23 u.read
  let vs := tab 6 fun j => (sub (velocity j)).read
  let m := sub rForm
  let v := sub nForm
  let w := tab 23 (add m.read (neg (residual 0 16)))
  let left := tab 23 (mul (sub mRate).read w.read)
  let right := tab 23 (add (mul (sub nRate).read v.read) (residual 12 480))
  let field := fun n => all (fun i => veq (vs.read i n) (scale 32 (euler (u.read i)) n)) 6
  let a := fun n => veq (euler w.read n) (left.read n)
  let b := fun n => veq (euler v.read n) (right.read n)
  let pole := veq (scale (Int.ofNat wDenominator) m.read 12)
    (Value.raw (factor (Int.ofNat (Nat.mul 12 (Nat.pow γ 12))) wRow))
  all (fun n => field n && a n && b n) 23 && pole

theorem test_eq : test = (Compute.check 23 && Compute.pole) := by
  simp only [test, tab_eq, expand_eq, subst_eq, add_eq, neg_eq, mul_eq, scale_eq, euler_eq,
    veq_eq, all_eq, residual_eq, factor_eq, Compute.check, Compute.pole, Compute.fields,
    Compute.pressure, Compute.transport, Compute.modelW, Compute.modelM, Compute.modelN,
    Compute.state]

#print axioms test_eq
end Diagnostic.Star
