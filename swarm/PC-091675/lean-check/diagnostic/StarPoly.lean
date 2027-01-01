import QS.Proofs.AlgStarCompute

/-! Executable counterparts of the explicit recursors in QS.Lib.CertCheck,
for a separate diagnostic. Prove agreement by structural induction. No
special compiler attributes, value overrides or changes to the QS sources. -/
open QS QS.Cert QS.PressurePlace QS.PressurePlace.SeriesJet
open QS.ParticularAlg.Fast.Branch.Signed.StarSeries
namespace Diagnostic.Poly

def zero : ℤ → Bool
  | .ofNat n => Nat.beq n 0
  | .negSucc _ => false

theorem zero_eq : zero = intIsZero := by funext z; cases z <;> rfl

def nilTest : CPoly → Bool
  | [] => true
  | _::_ => false

theorem nilTest_eq : nilTest = isNil := by funext p; cases p <;> rfl

def insertOne (x : ℤ × ℕ) (k : CPoly → CPoly) : CPoly → CPoly
  | [] => x :: k []
  | y :: ys =>
    bif Nat.blt x.2 y.2 then x :: k (y :: ys)
    else bif Nat.beq x.2 y.2 then
      (bif zero (Int.add x.1 y.1) then k ys else (Int.add x.1 y.1, x.2) :: k ys)
    else y :: insertOne x k ys

theorem insertOne_eq : insertOne = addAux := by
  funext x k ys
  induction ys with
  | nil => rfl
  | cons y ys ih => rw [insertOne, ih, zero_eq]; rfl

def plus : CPoly → CPoly → CPoly
  | [] => fun ys => ys
  | x :: xs => insertOne x (plus xs)

theorem plus_eq : plus = addP := by
  funext xs
  induction xs with
  | nil => rfl
  | cons x xs ih => rw [plus,insertOne_eq,ih]; rfl

def shift (c : ℤ) (m : ℕ) : CPoly → CPoly
  | [] => []
  | t :: r => (Int.mul c t.1, Nat.add m t.2) :: shift c m r

theorem shift_eq : shift = shiftP := by
  funext c m p
  induction p with
  | nil => rfl
  | cons t p ih => rw [shift,ih]; rfl

def negative : CPoly → CPoly
  | [] => []
  | t :: r => (Int.neg t.1, t.2) :: negative r

theorem negative_eq : negative = negP := by
  funext p
  induction p with
  | nil => rfl
  | cons t p ih => rw [negative,ih]; rfl

def pairs : List CPoly → List CPoly
  | [] => []
  | [x] => [x]
  | x :: y :: ps => plus x y :: pairs ps

theorem pairs_eq : pairs = pairUp := by
  funext ps
  induction ps using pairs.induct with
  | case1 => rfl
  | case2 => rfl
  | case3 x y ps ih => rw [pairs,plus_eq,ih]; rfl

def total : List CPoly → CPoly
  | [] => []
  | p :: ps => plus p (total ps)

theorem total_eq : total = sumRounds 0 := by
  funext ps
  induction ps with
  | nil => rfl
  | cons p ps ih => rw [total,plus_eq,ih]; rfl

def rounds : ℕ → List CPoly → CPoly
  | 0 => total
  | n+1 => fun ps => match ps with
    | [] => []
    | [p] => p
    | _::_::_ => rounds n (pairs ps)

theorem rounds_eq : rounds = sumRounds := by
  funext n
  induction n with
  | zero => exact total_eq
  | succ n ih =>
    funext ps
    rw [rounds,ih,pairs_eq]
    cases ps with
    | nil => rfl
    | cons p ps => cases ps <;> rfl

def times (q p : CPoly) : CPoly :=
  let terms := q.map fun t => shift t.1 t.2 p
  rounds terms.length terms

theorem times_eq : times = mulP := by
  funext q p
  unfold times mulP sumAll
  rw [rounds_eq,shift_eq]
  have h : (q.map fun t => shiftP t.1 t.2 p) =
      List.rec (motive := fun _ => List CPoly) [] (fun t _ r => shiftP t.1 t.2 p :: r) q := by
    induction q with
    | nil => rfl
    | cons x q ih => rw [List.map_cons,ih]
  simp only [h]

def codes : CPoly → ℕ
  | [] => 0
  | t::r => Nat.lor t.2 (codes r)

theorem codes_eq : codes = orAll := by
  funext p
  induction p with
  | nil => rfl
  | cons x p ih => rw [codes,ih]; rfl

def fit : ℕ → ℕ → ℕ → Bool
  | 0 => fun a b => Nat.beq a 0 || Nat.beq b 0
  | n+1 => fun a b => Nat.beq a 0 || Nat.beq b 0 ||
      (Nat.blt (Nat.add (Nat.mod a 256) (Nat.mod b 256)) 256 &&
        fit n (Nat.div a 256) (Nat.div b 256))

theorem fit_eq : fit = noCarryN := by
  funext n
  induction n with
  | zero => rfl
  | succ n ih => rw [fit,ih]; rfl

def divide (k : ℕ) : CPoly → CPoly
  | [] => []
  | t::r => (Int.ediv t.1 (Int.ofNat k),t.2) :: divide k r

theorem divide_eq : divide = Compute.divide := by
  funext k p
  induction p with
  | nil => rfl
  | cons x p ih => rw [divide,ih]; rfl

def vadd (a b : Value) : Value := ⟨a.ok && b.ok,plus a.poly b.poly⟩
def vneg (a : Value) : Value := ⟨a.ok,negative a.poly⟩
def vmul (a b : Value) : Value :=
  ⟨a.ok && b.ok && fit 256 (codes a.poly) (codes b.poly),times a.poly b.poly⟩
def vconst (c : ℤ) := Value.raw (bif zero c then [] else [(c,0)])
def veq (a b : Value) : Bool :=
  let d := vadd a (vneg b)
  d.ok && nilTest d.poly

theorem vadd_eq : vadd = Value.add := by unfold vadd; rw [plus_eq]; rfl
theorem vneg_eq : vneg = Value.neg := by unfold vneg; rw [negative_eq]; rfl
theorem vmul_eq : vmul = Value.mul := by
  unfold vmul
  rw [fit_eq,codes_eq,times_eq]
  rfl
theorem vconst_eq : vconst = Value.const := by unfold vconst; rw [zero_eq]; rfl
theorem veq_eq : veq = Value.equal := by
  unfold veq
  simp only [vadd_eq,vneg_eq,nilTest_eq]
  rfl

end Diagnostic.Poly
