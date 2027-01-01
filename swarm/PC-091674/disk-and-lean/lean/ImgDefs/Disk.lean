import ImgDefs.DiskGram
import ImgDefs.Packet
import ImgDefs.Logs

noncomputable section
namespace Img
open MeasureTheory
variable {U X : Type} [MeasurableSpace U] {μ : Measure U} {m d p : ℕ}

def atPoint [Fintype X] (L : Labels U X) (u : U) := fun x => L.p x u

/-- Optical pointwise estimates, before averaging over unknown objects. -/
structure PointScore [Fintype X] (A : Frame μ d) (L : Labels U X) (B V : ℝ) where
  f : X → Vec d
  response : ∀ u, sqDist (mean (atPoint L u) f) (fun j => A.a (some j) u) ≤ B
  power : ∀ u, ev (atPoint L u) (fun x => lenSq (f x)) ≤ V

structure Disk (μ : Measure U) (m : ℕ) where
  A : Frame μ (diskDim m)
  joint : Model (Density μ)
  X : Type
  [fin : Fintype X]
  camera : Labels U X

attribute [instance] Disk.fin

abbrev Disk.problem (D : Disk μ m) : Slit (diskDim m) :=
  ⟨Density μ,D.A.target,D.joint,D.camera.channel μ⟩

def packetEnergy [Fintype X] (L : Labels U X) {A : Frame μ d} (H : Packet A p) (i : Fin p) :=
  ∑ y, packetImage L H i y ^ 2 / floorMass L μ y

/-- Neighboring joint-measurement estimate (S:diskJ), (S:diskTV). -/
def packetTravel (m p n : ℕ) (δ : ℝ) :=
  n * qScale δ m ^ 2 / (p * Real.sqrt m)

structure DiskInputs (D : Disk μ m) (δ C B : ℝ) where
  p : ℕ
  width : band m p
  quantum : Packet D.A p
  contraction : ∀ G : Cube p → Density μ, (∀ x, (G x).f = packetF quantum x) →
    ∀ n E, E ∈ D.joint n → E.Valid → ∀ x i,
      tv (E.p (G x)) (E.p (G (flipBit i x))) ≤
      C * (packetTravel m p n δ + Real.sqrt (packetTravel m p n δ))
  ports : Labels U (Fin ((m+2).choose 2))
  accessible : Accessible D.joint (ports.channel μ)
  fixed : PointScore D.A ports B (C * diskQRate δ m)
  r : Vec (m+1)
  radii : DiskRadii δ C r
  corrected : Packet D.A p
  edge : Fin (m+1)
  central : m/2 ≤ shortIndex edge + p
  image : ∀ i, packetEnergy D.camera corrected i ≤ C / (p * diskE δ r edge)
  individual : ∀ i, ∃ H : Packet D.A 1,
    packetEnergy D.camera H 0 ≤ C / diskE δ r i
  estimator : PointScore D.A D.camera B (C * diskTotal δ r)

def diskQLower (C : ℝ) := 1/(3200*C^2)
def diskDLower (C : ℝ) := 3*Real.log 2/(16*C*(6400*C^2))
def diskUpper (C τ : ℝ) := 2*C/τ^2 + 1

def DiskCounts (D : Disk μ m) (δ C τ : ℝ) (r : Vec (m+1))
    (L : Labels U (Fin ((m+2).choose 2))) :=
  (∃ n, succeeds D.A.target (repeated (L.channel μ)) τ n) ∧
  diskQLower C * diskQRate δ m ≤ nQ D.problem τ ∧
  nQ D.problem τ ≤ photons D.A.target (repeated (L.channel μ)) τ ∧
  (photons D.A.target (repeated (L.channel μ)) τ:ℝ) ≤ diskUpper C τ * diskQRate δ m ∧
  (∀ i, diskDLower C * max (diskE δ r i) (δ*diskDRate δ m) ≤ nD D.problem τ) ∧
  (nD D.problem τ:ℝ) ≤ (2*C/τ^2 + 6400*C^2) * diskTotal δ r ∧
  diskTotal δ r ≤ 48*C^2*diskDRate δ m

abbrev DiskFamily (μ : Measure U) := (m : ℕ) → ℝ → Disk μ m

def diskQuantum (F : DiskFamily μ) (τ : ℝ) : Cost := fun m δ => nQ (F m δ).problem τ
def diskCamera (F : DiskFamily μ) (τ : ℝ) : Cost := fun m δ => nD (F m δ).problem τ

def DiskHyp (F : DiskFamily μ) :=
  ∃ C : ℝ, 1 ≤ C ∧ ∀ B : ℝ, 0 < B → ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
    Nonempty (DiskInputs (F m δ) δ C B)

def DiskLaw (F : DiskFamily μ) (τ : ℝ) :=
  UniformOrder (diskQuantum F τ) (fun m δ => diskQRate δ m) ∧
  ∃ c C : ℝ, 0 < c ∧ 0 < C ∧ ∃ M : ℕ, ∀ m ≥ M, ∀ δ, Width δ →
    c*δ*diskDRate δ m ≤ diskCamera F τ m δ ∧ diskCamera F τ m δ ≤ C*diskDRate δ m

end Img
