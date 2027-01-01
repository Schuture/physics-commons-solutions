import ImgProofs.LampLaw

noncomputable section
namespace Img.Proofs
open Real
variable {k : ℕ} {P Q : Incident} {d b e c : ℝ} {L : ModeOp k → ℝ}
    {I : Type} [Fintype I] {w : I → ℝ}

def deliver (A : Spin k) (P : Incident) : Incident :=
  fun B t => P (fun v u => B (A.W v) (A.W u)) t

theorem mass_deliver (A : Spin k) (h : Mass P d) : Mass (deliver A P) d :=
  ⟨h.1,fun _ hB _ ht => h.2 _ (spin_povm A hB) _ ht⟩

theorem basic_deliver (A : Spin k) (h : BasicPair P Q c) :
    BasicPair (deliver A P) (deliver A Q) c := by
  rcases h with ⟨rfl,hp⟩|⟨v,u,rfl,rfl,rfl⟩
  · exact Or.inl ⟨rfl,mass_deliver A hp⟩
  refine Or.inr ⟨A.W v,A.W u,rfl,rfl,?_⟩
  have hl := beam_difference (A.W v) (A.W u)
  rw [beamPair_self,beamPair_self (A.W u),← field_energy,← field_energy,spin_energy,spin_energy,
    ← map_sub,← map_sub,spin_energy,map_sub] at hl
  have hr := beam_difference v u
  rw [beamPair_self,beamPair_self u,← field_energy,← field_energy] at hr
  linarith only [hl,hr]

theorem read_deliver {Y : Type} [Fintype Y] (A : Spin k)
    {F : Incident → Y → ℝ} (h : AffineRead F) :
    AffineRead (F ∘ deliver A) := by
  obtain ⟨B,t,r,hB,ht,hr,h⟩ := h
  exact ⟨_,t,r,spin_povm A hB,ht,hr,fun P _ hp => h _ _ (mass_deliver A hp)⟩

theorem paired_deliver (A : Spin k) (h : Paired P Q c) :
    Paired (deliver A P) (deliver A Q) c := by
  obtain ⟨⟨_,hp⟩,⟨_,hq⟩,h⟩ := h
  refine ⟨⟨_,mass_deliver A hp⟩,⟨_,mass_deliver A hq⟩,?_⟩
  intro X _ F G hF hG r hr
  exact h _ _ (read_deliver A hF) (read_deliver A hG) r
    (fun _ _ _ hh => hr _ _ _ (basic_deliver A hh))

theorem move_deliver (A : Spin k) (h : Movement P d b e L) :
    Movement (deliver A P) d b e (fun K => L (turn A K)) := by
  obtain ⟨hp,Q,f,x,hq,hf,hh,h1,h2⟩ := h
  refine ⟨mass_deliver A hp,_,f,x,mass_deliver A hq,hf,paired_deliver A hh,h1,fun s => ?_⟩
  let B : Effects Point s.X := fun i v u => s.B i (A.W v) (A.W u)
  have hr (x y : ModeSpace k) :
      (inner ℂ (turn A s.K x) y).re = ∑ i, B i (legSynth x) (legSynth y)*s.g i := by
    unfold B
    rw [turn_symm A s.symm x y,turn_eval,← s.symm, s.read,spin_synth,spin_synth]
  let u : Scan k := ⟨s.X,B,s.t,spin_povm A s.hB,s.ht,s.g,s.hg,_,turn_symm A s.symm,hr⟩
  exact h2 u

theorem spin_move {δ : ℝ} {a : Source} (hw : IsLaw w) (U : I → Spin k)
    (h : Movement (scene δ a) d b e L) (hL : ModeOp k →ₗ[ℝ] ℝ)
    (he : ∀ K, L K = hL K) :
    Movement (spun w U δ a) d b e (fun K => L (spinAverage w U K)) := by
  have hh := move_sum hw (fun i => move_deliver (U i) h)
  have h1 (K) : L (spinAverage w U K) = ∑ i, w i * L (turn (U i) K) := by
    simp only [he,spinAverage,LinearMap.coe_mk,AddHom.coe_mk,map_sum,map_smul,smul_eq_mul]
  simp_rw [h1]
  exact hh

theorem spin_add (U : I → Spin k) (w : I → ℝ) {δ : ℝ} {a b c : Source} {r s : ℝ}
    (hh : SameState (r • scene δ a + s • scene δ b) (scene δ c)) :
    SameState (r • spun w U δ a + s • spun w U δ b) (spun w U δ c) := by
  intro X _ B hB t ht x
  simp only [spun,Finset.sum_apply,Pi.add_apply,Pi.smul_apply,smul_eq_mul,Finset.mul_sum,
    ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [mul_left_comm r,mul_left_comm s,← mul_add]
  exact congrArg (w i * ·) (hh _ (spin_povm (U i) hB) t ht x)

end Img.Proofs
