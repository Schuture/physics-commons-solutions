import ImgDefs.Scales
import Mathlib.Data.Nat.Choose.Sum

noncomputable section
namespace Img
variable {m : ℕ}

def diskDim (m : ℕ) : ℕ := (m+2).choose 2 - 1

/-- Signed harmonics are indexed by their second letter count.
This lists each real angular coordinate once with the stated multiplicity. -/
def shortIndex (i : Fin (m+1)) := min i.val (m-i.val)

def diskW (δ : ℝ) (i : Fin (m+1)) : ℝ :=
  (m.factorial:ℝ) / δ^m * m.choose i.val

def diskE (δ : ℝ) (r : Vec (m+1)) (i : Fin (m+1)) :=
  ((m:ℝ)+1)^2 * diskW δ i ^ 2 / r i ^ 2

def diskTotal (δ : ℝ) (r : Vec (m+1)) := ∑ i, diskE δ r i

def diskQRate (δ : ℝ) (m : ℕ) := m * qRate δ m

def diskDRate (δ : ℝ) (m : ℕ) :=
  1 / (m * Real.sqrt m * bigS δ m ^ 2)

structure DiskRadii (δ C : ℝ) (r : Vec (m+1)) : Prop where
  lower : ∀ i, ((shortIndex i:ℝ)+1)^3 ≤ C^2 * r i^2
  upper : ∀ i, δ*r i^2 ≤ C^2 * ((shortIndex i:ℝ)+1)^3

def band (m p : ℕ) :=
  100*(p:ℝ) ≤ Real.sqrt m ∧ Real.sqrt m ≤ 200*p

end Img
