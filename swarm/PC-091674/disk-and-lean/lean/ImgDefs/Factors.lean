import ImgDefs.Ensemble
import ImgDefs.Disk
import ImgDefs.Noisy

noncomputable section
namespace Img
open MeasureTheory Filter
open scoped Topology
variable {X : Type} [Fintype X] {m : ℕ} {Θ Λ : Type} {U : Type} [MeasurableSpace U] {μ : Measure U}

/-- Includes truncation limits of the finite witnesses. No restriction
on how dimensions vary with the truncation index. -/
def FactorLimit (p q : X → ℝ) (n : ℕ) (e : ℝ) :=
  ∃ (f g : ℕ → X → ℝ) (r : ℕ → ℝ), Tendsto f atTop (𝓝 p) ∧ Tendsto g atTop (𝓝 q) ∧
    Tendsto r atTop (𝓝 e) ∧ ∀ᶠ k in atTop, FactorTest (f k) (g k) n (r k)

/-- For one array, the leakage term is handled separately. Its trace
norm has squared bound z e. The other residual is paid linearly. -/
def LeakTest (p q : X → ℝ) (z e : ℝ) :=
  ∃ (i j k l r b c u : ℕ) (A : Columns (Fin i) (Fin j)) (V Y : Columns (Fin i) (Fin k))
    (P : Columns (Fin i) (Fin l)) (Q : Columns (Fin i) (Fin r))
    (B : Columns (Fin i) (Fin b)) (C : Columns (Fin i) (Fin c))
    (D : Device (Fin i) X (Fin u)),
    energy A = 1 ∧ energy V = 1 ∧ OneSided A V Y (joinColumns P B) (joinColumns Q C) ∧
    energy Y + energy P + energy Q ≤ e ∧ (energy B + energy C)^2 ≤ z*e ∧
    IsDevice D ∧ p = output D A ∧ q = output D V

def LeakLimit (p q : X → ℝ) (z e : ℝ) :=
  ∃ (f g : ℕ → X → ℝ) (r : ℕ → ℝ), Tendsto f atTop (𝓝 p) ∧ Tendsto g atTop (𝓝 q) ∧
    Tendsto r atTop (𝓝 e) ∧ ∀ᶠ k in atTop, LeakTest (f k) (g k) z (r k)

structure KnownFactors (β : Θ → Vec m) (M : Λ → Model Θ) (C T η : ℝ) where
  bank : Λ → NoiseBank β C T
  moment : ∀ l a i, ev ((bank l).p a i) (fun x => (bank l).Y i x^2) ≤
    (4/η)*(bank l).d i^2
  access : ∀ l, Accessible (M l)
    (mixture (bank l).p (allocation (bank l).w (bank l).d))
  worstLaw : Λ
  plus : Θ
  minus : Θ
  gap : (7/10:ℝ)^2 ≤ sqDist (β plus) (β minus)
  factors : ∀ n E, E ∈ M worstLaw n → E.Valid →
    FactorLimit (E.p plus) (E.p minus) n (C*η/T^2)

structure DiskFactors (D : Disk μ m) (δ C B : ℝ) where
  p : ℕ
  width : band m p
  quantum : Packet D.A p
  factors : ∀ G : Cube p → Density μ, (∀ x, (G x).f = packetF quantum x) →
    ∀ n E, E ∈ D.joint n → E.Valid → ∀ x i,
      FactorLimit (E.p (G x)) (E.p (G (flipBit i x))) n
        (C * qScale δ m ^ 2 / (p * Real.sqrt m))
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

end Img
