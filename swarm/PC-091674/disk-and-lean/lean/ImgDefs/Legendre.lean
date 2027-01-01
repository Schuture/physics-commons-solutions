import ImgDefs.Explicit

noncomputable section
namespace Img
open Real

/-- Multiplication by x in the monomial basis. -/
def shiftRow (v : ℕ → ℝ) : ℕ → ℝ
  | 0 => 0
  | j+1 => v j

def legRow : ℕ → ℕ → ℝ
  | 0 => fun i => if i = 0 then 1 else 0
  | 1 => fun i => if i = 1 then 1 else 0
  | n+2 => fun i => ((2*(n:ℝ)+3)*shiftRow (legRow (n+1)) i -
       ((n:ℝ)+1)*legRow n i) / ((n:ℝ)+2)

def legMatrix (m : ℕ) : Coeffs m :=
  fun j i => sqrt (multiplicity j) * legRow (j.val+1) i.val

def arcPoint (x : ℝ) : ℂ := ⟨x, sqrt (1-x^2)⟩

/-- A contraction of the second coordinate in the Bonnet recurrence. -/
def damp (n : ℕ) (z : ℂ) : ℂ := ⟨z.re, (n:ℝ)/((n:ℝ)+1)*z.im⟩

def legState (x : ℝ) : ℕ → ℂ
  | 0 => 1
  | n+1 => arcPoint x * damp n (legState x n)

end Img
