import ImgProofs.IncidentTest
import ImgProofs.ScoreBridge
import ImgProofs.VectorDual

noncomputable section
namespace Img.Proofs
open Real
open scoped InnerProductSpace
variable {k : ℕ}

structure Scan (k : ℕ) where
  X : Type
  [fin : Fintype X]
  B : Effects Point X
  t : X → ℝ
  hB : POVM uniformSlit B
  ht : IsLaw t
  g : X → ℝ
  hg : ∀ x, |g x| ≤ 1
  K : ModeOp k
  symm : K.IsSymmetric
  read : ∀ x y, (⟪K x,y⟫_ℂ).re = ∑ i, B i (legSynth x) (legSynth y) * g i

attribute [instance] Scan.fin

def scan (s : Scan k) : Incident →ₗ[ℝ] ℝ where
  toFun P := ev (fun x => P (s.B x) (s.t x)) s.g
  map_add' := by intros; simp only [Pi.add_apply,ev,add_mul,Finset.sum_add_distrib]
  map_smul' := by intros; simp only [ev,Pi.smul_apply,smul_eq_mul,RingHom.id_apply,mul_assoc,Finset.mul_sum]

/-- Approximate the desired shift L by moving vectors in a common ensemble.
The first mass is d. The new mass is bounded below by b. Both the squared
purification cost and the remaining signed readout error are at most e. -/
def Movement (P : Incident) (d b e : ℝ) (L : ModeOp k → ℝ) :=
  Mass P d ∧ ∃ R f c, Mass R f ∧ b ≤ f ∧ Paired P R c ∧ d+f-2*c ≤ e ∧
    ∀ s : Scan k, |scan s R - scan s P - L s.K| ≤ e

variable {P Q : Incident} {d b e a h u r : ℝ} {L M : ModeOp k → ℝ}

theorem stay (hp : Mass P d) : Movement P d d 0 (fun _ : ModeOp k => 0) :=
  ⟨hp,P,d,d,hp,le_rfl,paired_common hp,by linarith,by simp⟩

theorem move_add (hp : Movement P d b e L) (hq : Movement Q a h u M) :
    Movement (P+Q) (d+a) (b+h) (e+u) (fun K => L K + M K) := by
  obtain ⟨h1,R,f,c,h2,h3,h4,h5,h6⟩ := hp
  obtain ⟨h7,S,g,v,h8,h9,h10,h11,h12⟩ := hq
  refine ⟨mass_add h1 h7,R+S,f+g,c+v,mass_add h2 h8,add_le_add h3 h9,paired_add h4 h10,
    by linarith only [h5,h11],fun s => ?_⟩
  rw [map_add,map_add]
  rw [abs_le]
  exact ⟨by linarith only [(abs_le.mp (h6 s)).1,(abs_le.mp (h12 s)).1],
         by linarith only [(abs_le.mp (h6 s)).2,(abs_le.mp (h12 s)).2]⟩

theorem move_scale (hr : 0 ≤ r) (hp : Movement P d b e L) :
    Movement (r • P) (r*d) (r*b) (r*e) (fun K => r * L K) := by
  obtain ⟨h1,R,f,c,h2,h3,h4,h5,h6⟩ := hp
  refine ⟨mass_smul hr h1,r • R,r*f,r*c,mass_smul hr h2,mul_le_mul_of_nonneg_left h3 hr,
    paired_smul hr h4,?_,fun s => ?_⟩
  · linarith only [mul_le_mul_of_nonneg_left h5 hr]
  rw [map_smul,map_smul,smul_eq_mul,smul_eq_mul,← mul_sub,← mul_sub,abs_mul,abs_of_nonneg hr]
  exact mul_le_mul_of_nonneg_left (h6 s) hr

theorem move_sum {I : Type} [Fintype I] {p : I → Incident} {L : I → ModeOp k → ℝ}
    {w : I → ℝ} (hw : IsLaw w) (hp : ∀ i, Movement (p i) d b e (L i)) :
    Movement (∑ i, w i • p i) d b e (fun K => ∑ i, w i * L i K) := by
  classical
  have hS (S : Finset I) :
      Movement (∑ i ∈ S, w i • p i) ((∑ i ∈ S, w i)*d) ((∑ i ∈ S, w i)*b)
        ((∑ i ∈ S, w i)*e) (fun K => ∑ i ∈ S, w i * L i K) := by
    induction S using Finset.induction_on with
    | empty =>
      simp only [Finset.sum_empty,zero_mul]
      apply stay
      simpa using mass_smul (le_refl (0:ℝ)) mass_vacuum
    | insert i S hi ih =>
      simpa only [Finset.sum_insert hi,add_mul] using move_add (move_scale (hw.nonneg i) (hp i)) ih
  simpa only [hw.mass,one_mul] using hS Finset.univ

def SameState (P Q : Incident) :=
  ∀ {X : Type} [Fintype X] (B : Effects Point X), POVM uniformSlit B →
    ∀ t, IsLaw t → ∀ x, P (B x) (t x) = Q (B x) (t x)

theorem move_eq (hp : Movement P d b e L) (he : SameState P Q) :
    Movement Q d b e L := by
  obtain ⟨h1,R,f,c,h2,h3,⟨_,_,h4⟩,h5,h6⟩ := hp
  have hh : Mass Q d := by
    refine ⟨h1.1,fun B hB t ht => ?_⟩
    simp only [← he B hB t ht]
    exact h1.2 B hB t ht
  refine ⟨hh,R,f,c,h2,h3,⟨⟨_,hh⟩,⟨_,h2⟩,?_⟩,h5,fun s => ?_⟩
  · intro X _ F G hF hG x h
    have hx := h4 F G hF hG x h
    obtain ⟨B,t,r,hB,ht,_,hf⟩ := hF
    rwa [show F Q = F P by funext y; rw [hf _ _ hh,hf _ _ h1,he B hB t ht]]
  have hx : scan s P = scan s Q := by
    change ev _ _ = ev _ _
    exact congrArg (fun p => ev p s.g) (funext (he s.B s.hB s.t s.ht))
  rw [← hx]
  exact h6 s

end Img.Proofs
