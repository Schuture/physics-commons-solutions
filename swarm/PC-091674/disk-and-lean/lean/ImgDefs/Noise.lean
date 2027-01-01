import ImgDefs.Sharp

noncomputable section
namespace Img

/-- Number of mode pairs above cutoff, minus one. This also handles z=0. -/
def depth (δ z : ℝ) (m : ℕ) : ℕ :=
  Nat.findGreatest (fun d => scale δ (m/2-d)^2 ≤ z) (m/2)

def penalty (δ z : ℝ) (m : ℕ) :=
  z / ((1 + (depth δ z m:ℝ))^2 * scale δ (m/2)^2)

def noiseRate (δ z : ℝ) (m : ℕ) :=
  qRate δ m * (1 + penalty δ z m)

def programScale (δ z : ℝ) (m : ℕ) :=
  1 / qScale δ m + Real.sqrt (m*z) / ((1 + (depth δ z m:ℝ)) * bigS δ m)

/-- Model of the feasible set in (S:program). The indices represent
observables satisfying the constraints. The two norms are on that set. -/
structure Program where
  K : Type
  shot : K → ℝ
  op : K → ℝ

def objective (P : Program) (z : ℝ) (a : P.K) :=
  max (P.shot a) (Real.sqrt z * P.op a)

def optimum (P : Program) (z : ℝ) := sInf (Set.range (objective P z))

end Img
