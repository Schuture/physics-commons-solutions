import ImgDefs.Spin
import ImgProofs.StrayTest

noncomputable section
namespace Img.Proofs
open Real
open scoped InnerProductSpace
variable {k : ℕ} {I : Type} [Fintype I] {w : I → ℝ}

def spinOf (U : ModeSpace k ≃ₗᵢ[ℂ] ModeSpace k) : Spin k where
  U := U
  W := LinearMap.id + (synthMap k).comp
    ((U.toLinearEquiv.toLinearMap - LinearMap.id).comp (legMap k).toLinearMap)
  action v t := by
    change v t + legSynth (U (legProject k v) - legProject k v) t = _
    rw [synth_eval]; rfl

def turn (A : Spin k) (K : ModeOp k) :=
  A.U.symm.toLinearEquiv.toLinearMap.comp (K.comp A.U.toLinearEquiv.toLinearMap)

theorem turn_eval (A : Spin k) (K : ModeOp k) (x y : ModeSpace k) :
    ⟪y, turn A K x⟫_ℂ = ⟪A.U y,K (A.U x)⟫_ℂ := by
  change ⟪y,A.U.symm (K (A.U x))⟫_ℂ = _
  rw [← A.U.inner_map_map y (A.U.symm _),A.U.apply_symm_apply]

theorem turn_symm (A : Spin k) {K : ModeOp k} (h : K.IsSymmetric) :
    (turn A K).IsSymmetric := by
  intro x y
  rw [← inner_conj_symm (turn A K x) y,turn_eval,turn_eval,← h,inner_conj_symm]

theorem spin_action (A : Spin k) (v : Beam Point) :
    A.W v = v + legSynth (A.U (legProject k v) - legProject k v) := by
  ext t : 1
  rw [A.action,ContinuousMap.add_apply,synth_eval]; rfl

theorem spin_synth (A : Spin k) (x : ModeSpace k) :
    A.W (legSynth x) = legSynth (A.U x) := by
  rw [spin_action,synth_project]
  change synthMap k x + synthMap k _ = synthMap k _
  rw [map_sub,add_sub_cancel]

theorem spin_project (A : Spin k) (v : Beam Point) :
    legProject k (A.W v) = A.U (legProject k v) := by
  rw [spin_action]
  change legMap k (_ + _) = _
  rw [map_add]
  change legProject k v + legProject k (legSynth _) = _
  rw [synth_project,add_sub_cancel]

theorem spin_energy (A : Spin k) (v : Beam Point) :
    ‖fieldL2 (A.W v)‖ = ‖fieldL2 v‖ := by
  let r := v - legSynth (legProject k v)
  have hr : legProject k r = 0 := by
    change legMap k (_-_) = _
    rw [map_sub]
    change legProject k v - legProject k (legSynth _) = _
    rw [synth_project,sub_self]
  have he (x : ModeSpace k) : ‖fieldL2 (legSynth x + r)‖^2 = ‖x‖^2 + ‖fieldL2 r‖^2 := by
    rw [map_add,norm_add_sq (𝕜:=ℂ),synth_isometry,synth_inner,hr,inner_zero_right]
    simp
  have h1 : legSynth (A.U (legProject k v)) + r = A.W v := by
    rw [spin_action,show legSynth (A.U (legProject k v)-legProject k v) =
      legSynth (A.U (legProject k v)) - legSynth (legProject k v) from map_sub (synthMap k) _ _]
    unfold r; abel
  have h2 : legSynth (legProject k v) + r = v := by unfold r; abel
  have ha := he (A.U (legProject k v))
  have hb := he (legProject k v)
  rw [h1,A.U.norm_map] at ha
  rw [h2] at hb
  exact (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (ha.trans hb.symm)

def pullSpin (A : Spin k) (P : Incident) : Incident :=
  fun B _ => P (fun v u => B (A.W v) (A.W u)) 0

theorem spin_povm {Y : Type} [Fintype Y] (A : Spin k) {B : Effects Point Y} (h : POVM uniformSlit B) :
    POVM uniformSlit (fun i v w => B i (A.W v) (A.W w)) := by
  refine ⟨fun i v w => h.symm _ _ _,fun i v w z => by rw [map_add,h.add],?_,
    fun i v => by rw [map_smul,h.phase],fun i v => h.pos _ _,fun v => ?_⟩
  · intro i c v w
    rw [show A.W (c • v) = c • A.W v from map_smul (A.W.restrictScalars ℝ) c v,h.scale]
  rw [h.total,← field_energy,spin_energy,field_energy]

theorem mass_turn (A : Spin k) (δ : ℝ) (a : Source) : Mass (pullSpin A (scene δ a)) 1 := by
  refine ⟨zero_le_one,fun B hB t ht => ?_⟩
  exact (mass_scene δ a).2 _ (spin_povm A hB) t ht

theorem mass_spinInput {η : ℝ} (he : 0 < η) (he' : η ≤ 1) (hw : IsLaw w)
    (U : I → Spin k) (δ : ℝ) (a : Source) : Mass (spinInput δ η w U a) 1 := by
  have h := mass_add (mass_smul (sub_nonneg.mpr he') mass_vacuum)
    (mass_smul he.le (mass_sum fun i => mass_smul (hw.nonneg i) (mass_turn (U i) δ a)))
  simpa only [mul_one,hw.mass,sub_add_cancel] using! h

end Img.Proofs
