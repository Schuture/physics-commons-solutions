import ImgDefs.Section

/-! Real coordinates of the signed camera transform. With the minus convention
the even frequencies are real and the odd frequencies have common phase -i.
The signs are incorporated in the rows, so aGram uses ordinary real entries. -/
noncomputable section
namespace Img
open MeasureTheory Real Filter
open scoped Topology
variable {m : ℕ}

def cosPowerMoment (i l : ℕ) :=
  arcMean (fun u => chebC i u * u ^ l)

def passTerm (δ : ℝ) (i j l : ℕ) :=
  (-1:ℝ)^(l/2) * ((2*δ)^l / (l.factorial:ℝ)) * cosPowerMoment i l * cosPowerMoment j l

def passEntry (δ : ℝ) (i j : ℕ) := ∑' l, passTerm δ i j l

def passMatrix (m : ℕ) (δ : ℝ) : Square m :=
  fun i j => passEntry δ (degree i) (degree j)

def passColumn (δ : ℝ) (v : Vec m) (l : ℕ) :=
  ∑ i, passEntry δ l (degree i) * v i

def sourceC (a : Source) (i : ℕ) := allObjects.integral a (chebC i)

def passTail (m : ℕ) (δ : ℝ) (a : Source) (l : ℕ) :=
  ∑' r, passEntry δ l (m+1+r) * sourceC a (m+1+r)

def passRest (δ : ℝ) (a : Source) (v : Vec m) (l : ℕ) :=
  passTail m δ a l - passColumn δ v l

def truncBand (x : ℕ → ℝ) (n : ℕ) : Vec n := fun i => x (degree i)

def passNorm (δ : ℝ) (p : ℝ → ℝ) (x : ℕ → ℝ) :=
  ∃ Q : ℝ, Tendsto (fun n => quad (aGram n δ) (truncBand x n)) atTop (𝓝 Q) ∧
    Q ≤ 64 * wEnergy δ p ∧ wEnergy δ p ≤ 64 * Q

structure PassbandBounds (δ : ℝ) : Prop where
  column : ∀ m (v : Vec m), passNorm δ (synthesis δ v) (passColumn δ v)
  rest : ∀ m (a : Source) (v : Vec m), passNorm δ (remainder δ a v) (passRest δ a v)

end Img
