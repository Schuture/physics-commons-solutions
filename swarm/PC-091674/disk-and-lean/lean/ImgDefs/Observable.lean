import ImgDefs.Rotation
import ImgDefs.PupilPair
import ImgDefs.Noisy

noncomputable section
namespace Img
open MeasureTheory Real
open scoped InnerProductSpace
variable {k m : ℕ}

abbrev ModeOp (k : ℕ) := ModeSpace k →ₗ[ℂ] ModeSpace k

def projected (k : ℕ) (δ u : ℝ) := legProject k (plane δ u)

def signal (K : ModeOp k) (δ u : ℝ) :=
  (⟪projected k δ u,K (projected k δ u)⟫_ℂ).re

def noiseMoment (K : ModeOp k) (δ : ℝ) (j : ℕ) :=
  arcMean (fun u => chebC j u * signal K δ u)

def shotNorm (K : ModeOp k) (δ : ℝ) :=
  sSup (Set.range (fun u : Point => ‖K (projected k δ u.val)‖))

def opNorm (K : ModeOp k) := ‖K.toContinuousLinearMap‖

def reflectMode (v : ModeSpace k) : ModeSpace k :=
  WithLp.toLp 2 fun i => (-1:ℂ)^i.val * v i

def modeParity (K : ModeOp k) (m : ℕ) :=
  ∀ v, reflectMode (K (reflectMode v)) = ((-1:ℂ)^m) • K v

def feasible (m : ℕ) (δ : ℝ) (K : ModeOp (6*m)) :=
  K.IsSymmetric ∧ modeParity K m ∧
    ∀ j : ℕ, 1 ≤ j → j ≤ m → noiseMoment K δ j = if j=m then 1 else 0

def slitProgram (m : ℕ) (δ : ℝ) : Program where
  K := {K : ModeOp (6*m) // feasible m δ K}
  shot A := shotNorm A.val δ
  op A := opNorm A.val

def shotConstant := 4 * √(purCost 64)

def modeLaw (δ : ℝ) (B : ModeBasis k) : Experiment Source where
  X := Option (Fin (k+1))
  p a y := allObjects.integral a (fun u => born B (projected k δ u) y)

/-- Finite real vector reconstruction by measurement of Hermitian observables.
The inequality on cost is before allocation of the incident photons. -/
structure ObservableBank (m : ℕ) (δ z T C : ℝ) where
  K : Fin m → ModeOp (6*m)
  symm : ∀ i, (K i).IsSymmetric
  w : Fin m → Vec m
  offset : Vec m
  pw : ∀ i, 0 < len (w i)
  peak : Vec m
  pos : ∀ i, 0 < peak i
  bound : ∀ i, opNorm (K i) ≤ peak i
  d : Vec m
  pd : ∀ i, 0 < d i
  power : ∀ i, shotNorm (K i) δ ^ 2 + z * peak i ^ 2 ≤ d i ^ 2
  cost : ∑ i, len (w i)*d i ≤ C*T
  bias : ∀ u : Point, sqDist
    (fun j => offset j + ∑ i, w i j * signal (K i) δ u.val)
    (fun j => legCoord (degree j) u.val) ≤ C/m

def balancedScale (δ z : ℝ) (m : ℕ) :=
  (1 + √z / scale δ (m/2)) / qScale δ m

def balanceCost : ℝ := 10^20

/-- Analytic band estimates of BAND.md for the concrete pupil program. -/
structure BandDesign (m : ℕ) (δ z C : ℝ) : Prop where
  lower : ∀ K, feasible m δ K → √(m*z) ≤ C*((1+(depth δ z m:ℝ))*bigS δ m) *
    max (shotNorm K δ) (√z * opNorm K)
  upper : ∃ K, feasible m δ K ∧ shotNorm K δ ≤ C*programScale δ z m ∧
    √z * opNorm K ≤ C*programScale δ z m

end Img
