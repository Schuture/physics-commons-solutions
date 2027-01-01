import ImgDefs.Factors

/-! Arbitrary adaptive arrays of physical one-photon instruments. The bank
of settings and all their exposure amounts may change after each record. -/
noncomputable section
namespace Img

structure Batch where
  settings : ℕ
  port : Fin settings → Experiment Source
  amount : Vec settings

namespace Batch

abbrev Index (B : Batch) := Σ i, (B.port i).X
abbrev Record (B : Batch) := B.Index → ℕ

def cost (B : Batch) := ∑ i, B.amount i

def Ready (B : Batch) (δ : ℝ) :=
  ∀ i, 0 ≤ B.amount i ∧ BornSingle δ (B.port i)

def rate (a : Source) (z : ℝ) (B : Batch) (y : B.Index) :=
  B.amount y.1 * ((B.port y.1).p a y.2 + z)

end Batch

inductive Schedule where
  | stop
  | run (B : Batch) (go : B.Record → Schedule)

abbrev Rates := (B : Batch) → B.Index → ℝ

namespace Schedule

def Hist : Schedule → Type
  | stop => Unit
  | run B go => Σ x : B.Record, Hist (go x)

def weight : (S : Schedule) → Rates → S.Hist → ℝ
  | stop, _, _ => 1
  | run B go, r, ⟨x,h⟩ => (∏ y, poisson (r B y) (x y)) * weight (go x) r h

def Permitted : Schedule → ℝ → ℝ → Prop
  | stop, _, N => 0 ≤ N
  | run B go, δ, N => B.Ready δ ∧ B.cost ≤ N ∧ ∀ x, Permitted (go x) δ (N-B.cost)

def law (S : Schedule) (z : ℝ) (a : Source) := S.weight (Batch.rate a z)

end Schedule

def protocolModel (δ η z : ℝ) : CountModel Source := fun n =>
  {E | ∃ S : Schedule, S.Permitted δ (η*n) ∧
    ∃ e : E.X ≃ S.Hist, ∀ a, E.p a = S.law z a ∘ e}

def protocolCount (m : ℕ) (δ η z τ : ℝ) :=
  darkCount (slitBeta m) (protocolModel δ η z) τ

def SingleLeakage (δ z e : ℝ) (a b : Source) :=
  ∀ F : Experiment Source, BornSingle δ F → LeakLimit (F.p a) (F.p b) z e

structure DarkOptics (m : ℕ) (δ C T z : ℝ) where
  bank : NoiseBank (slitBeta m) C T
  bound : Vec m
  pos : ∀ i, 0 < bound i
  peak : ∀ i x, |bank.Y i x| ≤ bound i
  moment : ∀ a i, ev (bank.p a i) (fun x => bank.Y i x^2) + z*bound i^2 ≤ bank.d i^2
  born : ∀ i, BornSingle δ ⟨bank.X,fun a => bank.p a i⟩
  plus : Source
  minus : Source
  gap : (7/10:ℝ)^2 ≤ sqDist (slitBeta m plus) (slitBeta m minus)
  leak : SingleLeakage δ z (C/(40*T^2)) plus minus

end Img
