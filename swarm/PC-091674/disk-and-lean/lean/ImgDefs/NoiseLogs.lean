import ImgDefs.Spin
import ImgDefs.Schedule
import ImgDefs.Logs

noncomputable section
namespace Img

inductive NoiseKind
  | rotation (sure : Bool)
  | stray
  | dark

def NoiseKind.admissible (z : ℝ) : NoiseKind → Prop
  | .rotation _ => z ≤ 1/64
  | .stray => z ≤ 1/4
  | .dark => True

def NoiseKind.count (m : ℕ) (δ η z τ : ℝ) : NoiseKind → ℕ
  | .rotation sure => spinCount m δ η z τ sure
  | .stray => strayCount m δ η z τ
  | .dark => protocolCount m δ η z τ

def detected (p : NoiseKind) (m : ℕ) (δ η z τ : ℝ) := η * p.count m δ η z τ
def excess (m : ℕ) (δ z : ℝ) := max 1 (z/scale δ (m/2)^2)

def Operating (p : NoiseKind) (δ η z : ℝ) :=
  Width δ ∧ 0 < η ∧ η ≤ 1 ∧ 0 ≤ z ∧ p.admissible z

end Img
