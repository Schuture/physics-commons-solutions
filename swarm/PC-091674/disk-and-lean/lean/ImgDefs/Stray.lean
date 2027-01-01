import ImgDefs.Observable
import ImgDefs.Projection

/-! Incident states with a separate vacuum sector. An input acts on a
pupil effect and on the probability of its outcome given the vacuum. -/
noncomputable section
namespace Img
variable {X : Type} [Fintype X] {n : ℕ}

abbrev PupilForm := Beam Point → Beam Point → ℝ
abbrev Incident := PupilForm → ℝ → ℝ

def Mass (P : Incident) (d : ℝ) :=
  0 ≤ d ∧ ∀ {Y : Type} [Fintype Y] (B : Effects Point Y), POVM uniformSlit B →
    ∀ t : Y → ℝ, IsLaw t →
      (∀ x, 0 ≤ P (B x) (t x)) ∧ ∑ x, P (B x) (t x) = d

def bare (v : Beam Point) : Incident := fun F _ => F v v
def vacuum : Incident := fun _ t => t
def scene (δ : ℝ) (a : Source) : Incident :=
  fun F _ => allObjects.integral a (fun u => F (plane δ u) (plane δ u))

structure StrayState where
  read : PupilForm → ℝ
  valid : Mass (fun F _ => read F) 1
  scale : ∀ (r : ℝ) (F : PupilForm), read (r • F) = r * read F

def replaced (δ η z : ℝ) (s : StrayState) (a : Source) : Incident := fun F t =>
  (1-η)*t + η*((1-z)*scene δ a F t + z*s.read F)

/-- Fixed inputs on some factors, arbitrary pure product fields on the others. -/
def BasicPair (P Q : Incident) (c : ℝ) :=
  (P = Q ∧ Mass P c) ∨ ∃ v w, P = bare v ∧ Q = bare w ∧ c = beamPair v w

/-- A joint measurement specified on products of subnormalized states.
The slice in one argument is a pupil POVM and a vacuum law, scaled by
the mass of the other inputs. The last clause expresses positivity on
two simple tensors, with any common mixed inputs held fixed. -/
structure JointReadout (n : ℕ) (X : Type) [Fintype X] where
  prob : (Fin n → Incident) → X → ℝ
  total : ∀ (P : Fin n → Incident) (d : Fin n → ℝ), (∀ i, Mass (P i) (d i)) →
    (∀ x, 0 ≤ prob P x) ∧ ∑ x, prob P x = ∏ i, d i
  slice : ∀ (P : Fin n → Incident) (d : Fin n → ℝ), (∀ i, Mass (P i) (d i)) → ∀ i,
    ∃ (B : Effects Point X) (t : X → ℝ), POVM uniformSlit B ∧ IsLaw t ∧
      ∀ Q e, Mass Q e → ∀ x, prob (Function.update P i Q) x =
        (∏ j ∈ Finset.univ.erase i, d j) * Q (B x) (t x)
  cross : ∀ (P Q : Fin n → Incident) (c : Fin n → ℝ), (∀ i, BasicPair (P i) (Q i) (c i)) →
    ∃ w : X → ℝ, ∑ x, w x = ∏ i, c i ∧ ∀ x, (w x)^2 ≤ prob P x * prob Q x

def incidentModel (P : Source → Incident) : Model Source := fun n => {E |
  (∃ J : JointReadout n E.X, ∀ a, E.p a = J.prob (fun _ => P a)) ∨
  ∃ F : Experiment Source, (∃ (B : Effects Point F.X) (t : F.X → ℝ),
    POVM uniformSlit B ∧ IsLaw t ∧ ∀ a x, F.p a x = P a (B x) (t x)) ∧
    E = repeatExp F n}

def strayModel (δ η z : ℝ) (s : StrayState) := incidentModel (replaced δ η z s)

def strayCount (m : ℕ) (δ η z τ : ℝ) :=
  knownCount (slitBeta m) (strayModel δ η z) τ

end Img
