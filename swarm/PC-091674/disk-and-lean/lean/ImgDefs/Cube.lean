import ImgDefs.Sharp

noncomputable section
namespace Img

abbrev Cube (p : ℕ) := Fin p → Bool

def bitSign (b : Bool) : ℝ := if b then 1 else -1

def flipBit {p : ℕ} (i : Fin p) (x : Cube p) : Cube p :=
  fun j => if i = j then !(x j) else x j

def OrthogonalRows {d p : ℕ} (u : Fin p → Vec d) :=
  ∀ i j, dot (u i) (u j) = if i = j then 1 else 0

def projectedLoss {X : Type} [Fintype X] {d : ℕ}
    (r : X → ℝ) (g : X → Vec d) (a u : Vec d) :=
  ev r (fun x => (dot u (g x) - dot u a)^2)

end Img
