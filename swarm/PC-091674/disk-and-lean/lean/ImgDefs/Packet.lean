import ImgDefs.Cube
import ImgDefs.Labels

noncomputable section
namespace Img
open MeasureTheory
variable {U : Type} [MeasurableSpace U] {μ : Measure U} {d p : ℕ}

/-- A zero-mean combination of the target polynomials. -/
def wave (A : Frame μ d) (c : Vec d) :=
  A.expand (fun j => match j with | none => 0 | some i => c i)

def packetMass (A : Frame μ d) (c : Fin p → Vec d) :=
  ∑ i, ∫ u, |wave A (c i) u| ∂μ

/-- The directions count top-degree coefficients. Extra lower-degree
corrections in the camera packets need only preserve the indicated projection. -/
structure Packet (A : Frame μ d) (p : ℕ) where
  c : Fin p → Vec d
  dirs : Fin p → Vec d
  orth : OrthogonalRows dirs
  projection : ∀ i, dot (dirs i) (c i) = 1 / Real.sqrt p
  small : packetMass A c ≤ 11/4

def packetF {A : Frame μ d} (H : Packet A p) (x : Cube p) (u : U) :=
  1 - packetMass A H.c / 3 + (∑ i, (|wave A (H.c i) u| +
    bitSign (x i) * wave A (H.c i) u)) / 3

def packetImage {X : Type} [Fintype X] (L : Labels U X) {A : Frame μ d} (H : Packet A p)
    (i : Fin p) (y : X) := ∫ u, wave A (H.c i) u * L.p y u ∂μ

def floorMass {X : Type} [Fintype X] (L : Labels U X) (μ : Measure U) (y : X) :=
    ∫ u, L.p y u ∂μ

end Img
