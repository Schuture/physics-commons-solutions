import ImgDefs.Poisson

noncomputable section
namespace Img
variable {X : Type}

structure Centered (p f : X → ℝ) (V : ℝ) : Prop where
  law : DiscreteLaw p
  zero : HasSum (fun x => p x * f x) 0
  power : HasSum (fun x => p x * f x ^ 2) V

variable [Fintype X]

def arrayLaw (p : X → ℝ) (N z : ℝ) (k : X → ℕ) :=
  ∏ x, poisson (N*(p x+z)) (k x)

def arrayStat (f : X → ℝ) (N z : ℝ) (k : X → ℕ) :=
  ∑ x, f x * (k x - N*z) / N

end Img
