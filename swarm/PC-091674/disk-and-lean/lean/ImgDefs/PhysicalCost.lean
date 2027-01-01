import ImgDefs.Section

noncomputable section
namespace Img

def dualFactor (C : ℝ) := 2 * (8*(C*(32480*C^2+1)))^2 * C

def sectionBias (C : ℝ) := 2 * (128*C^2 + dualFactor C*C^4)

def sectionThreshold (C : ℝ) := 160*C^2*(32480*C^2+1)

def chiFactor (C : ℝ) := 532480*Real.pi*C^3

def unitLast {m : ℕ} (v : Vec m) (t : Fin m) : Vec m := fun i => v i / v t

end Img
