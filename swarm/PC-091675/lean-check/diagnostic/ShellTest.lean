import StarPoly
import QS.Lib.ShellCutMatrix

/-! Adapted from F. Rudolph's QS/Lib/{CertCheck,ActiveClockFieldPacked,
ShellCutJets,ShellCutMatrix}.lean at 0cf8fd5, Apache-2.0. Use executable
polynomial operations on the section inputs. The elimination below is the
original one. Check the equality of the entire Boolean in Lean. -/

open QS QS.IndependentClock.Shell QS.IndependentClock.Shell.CutTest
open QS.ActiveClock QS.Cert QS.RowLift QS.IndependentClock.Pole.Formula
open QS.IndependentClock.Pole.Formula.Term (c v)
namespace Diagnostic.Shell

def sum (ps : List CPoly) := Poly.rounds ps.length ps
theorem sum_eq : sum = sumAll := by unfold sum; rw [Poly.rounds_eq]; rfl

def deriv (B k : ℕ) (cs : List (ℕ × CPoly)) (p : CPoly) : CPoly :=
  sum (List.rec (motive := fun _ => List CPoly) []
    (fun comp _ r =>
      List.rec (motive := fun _ => List CPoly) r
        (fun t _ r' => shiftP t.1 t.2 (derivVar B k comp.1 p) :: r') comp.2) cs)

theorem deriv_eq : deriv = derivD := by unfold deriv; rw [sum_eq]; rfl

def checkD (B k : ℕ) (cs : List (ℕ × CPoly)) (p q : CPoly) : Bool :=
  compsOk p cs 0 && isNil (Poly.plus (deriv B k cs p) (negP q))

theorem checkD_eq : checkD = checkDeriv := by
  unfold checkD
  rw [Poly.plus_eq,deriv_eq]
  rfl

def plus (p q : Packed) : Packed := ⟨Poly.plus p.terms q.terms, p.ok && q.ok⟩
def times (p q : Packed) : Packed :=
  ⟨Poly.times p.terms q.terms, p.ok && q.ok && noCarry (orAll p.terms) (orAll q.terms)⟩

theorem plus_eq : plus = Packed.plus := by unfold plus; rw [Poly.plus_eq]; rfl
theorem times_eq : times = Packed.times := by unfold times; rw [Poly.times_eq]; rfl

def collect (ps : List Packed) : Packed :=
  ⟨sum (ps.map Packed.terms), ps.all Packed.ok⟩

def expand (i : ℕ) (q : Packed) (a : ℤ) : ℕ → ℕ → Packed :=
  Nat.rec (motive := fun _ => ℕ → Packed) (fun m => Packed.raw [(a,m)])
    (fun _ r m => times (r (m - 256 ^ i)) q)

def replace (p : Packed) (i : ℕ) (q : Packed) : Packed :=
  let r := collect (p.terms.map fun a => expand i q a.1 (digit a.2 i) a.2)
  ⟨r.terms, p.ok && q.ok && r.ok⟩

theorem replace_eq : replace = Packed.subst := by
  unfold replace collect expand
  simp only [times_eq,sum_eq]
  rfl

def diff (p : Packed) (cs : List (ℕ × Packed)) (fixed : List ℕ) : Packed :=
  let r := deriv 0 0 (Packed.comps cs) p.terms
  ⟨r, p.ok && cs.all (fun c => c.2.ok) &&
    suppOk (fixed ++ (Packed.comps cs).map Prod.fst) 64 (orAll p.terms) &&
    checkD 0 0 (Packed.comps cs) p.terms r⟩

theorem diff_eq : diff = Packed.diff := by unfold diff; rw [deriv_eq,checkD_eq]; rfl

def pack : Term → Packed
  | c n => Packed.const n
  | v i => Packed.v (slot i)
  | Term.plus f g => plus (pack f) (pack g)
  | Term.times f g => times (pack f) (pack g)
  | Term.sq f => times (pack f) (pack f)

theorem pack_eq : pack = CutTest.encode := by
  funext f
  induction f <;> simp only [pack,CutTest.encode,Packed.sq,times_eq,plus_eq, *]

def assoc : List (ℕ × Packed) :=
  (List.range 6).map fun i => (i,pack (Lie.field (source i)))

def jet : ℕ → Packed
  | 0 => pack quartic
  | n+1 => diff (jet n) assoc []

theorem jet_eq : jet = CutTest.full := by
  funext n
  induction n with
  | zero => rw [jet,pack_eq]; rfl
  | succ n ih => rw [jet,ih,diff_eq]; unfold assoc; rw [pack_eq]; rfl

def sectionInput (n : ℕ) :=
  replace (jet n) 5 (plus (Packed.v 0) (Packed.v 2))

theorem section_eq : sectionInput = sectionJet := by
  unfold sectionInput
  rw [replace_eq,jet_eq,plus_eq]
  rfl

def rows (n : ℕ) : List ℕ :=
  let terms := (sectionInput n).terms
  (codes (11-n)).reverse.map fun m => row m terms

def matrixInput : List ℕ :=
  remaining.map (fun m => unitRow (idx m)) ++ (List.range 10).flatMap rows

def valid (n : ℕ) : Bool :=
  let f := sectionInput n
  f.ok && Nat.ble f.terms.length 1200 && f.terms.all (fun t => CutTest.good (4+n) t.2)

def test : Bool := (List.range 10).all valid && fullRank 2160 matrixInput

theorem test_eq : test = CutTest.check := by
  have h : valid = inputOK := by unfold valid; rw [section_eq]; rfl
  have g : rows = multiples := by unfold rows; rw [section_eq]; rfl
  unfold test matrixInput
  rw [h,g]
  rfl

#print axioms test_eq
end Diagnostic.Shell
