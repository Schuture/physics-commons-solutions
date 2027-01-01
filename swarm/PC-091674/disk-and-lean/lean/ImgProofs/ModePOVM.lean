import ImgDefs.Observable
import ImgProofs.GridPOVM
import ImgProofs.ModeSpace
import ImgProofs.GridReadout
import ImgProofs.PhysicalReceiver
import ImgProofs.Born

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace
variable {k : ℕ}

def modeEffects (B : ModeBasis k) : Effects Point (Option (Fin (k+1)))
  | none, v, w => beamPair v w - ⟪legMap k v,legMap k w⟫_ℝ
  | some j, v, w => ⟪⟪B j, legMap k v⟫_ℂ, ⟪B j, legMap k w⟫_ℂ⟫_ℝ

theorem legMap_real (k : ℕ) (c : ℝ) (v : Beam Point) :
    legMap k (c • v) = c • legMap k v := by
  rw [← Complex.coe_smul c v,map_smul,Complex.coe_smul]

theorem mode_some (B : ModeBasis k) (j : Fin (k+1)) (v : Beam Point) :
    modeEffects B (some j) v v = ‖⟪B j,legMap k v⟫_ℂ‖^2 :=
  real_inner_self_eq_norm_sq _

theorem mode_none (B : ModeBasis k) (v : Beam Point) :
    modeEffects B none v v = beamPair v v - ‖legMap k v‖^2 := by
  simp only [modeEffects,real_inner_self_eq_norm_sq]

theorem mode_povm (B : ModeBasis k) :
    POVM uniformSlit (modeEffects B) := by
  constructor
  · rintro (_|j) v w
    · rw [modeEffects, modeEffects,beamPair_symm v w,real_inner_comm]
    · exact real_inner_comm _ _
  · rintro (_|j) v w z
    · simp only [modeEffects,map_add,inner_add_left,beamPair_add]
      ring
    · simp only [modeEffects,map_add,inner_add_right,inner_add_left]
  · rintro (_|j) c v w
    · simp only [modeEffects,legMap_real,real_inner_smul_left,beamPair_smul,mul_sub]
    · simp only [modeEffects,← Complex.coe_smul c v,map_smul,inner_smul_right,← Complex.real_smul,
        real_inner_smul_left]
  · rintro (_|j) v
    · simp only [mode_none,beamPair_self,map_smul,ContinuousMap.smul_apply,norm_smul,
        Complex.norm_I,one_mul]
    · simp only [mode_some,map_smul,inner_smul_right,norm_mul,Complex.norm_I,one_mul]
  · rintro (_|j) v
    · rw [mode_none,beamPair_self]
      exact sub_nonneg.mpr (leg_bessel k v)
    · rw [mode_some]
      exact sq_nonneg _
  · intro v
    rw [Fintype.sum_option, mode_none,beamPair_self]
    simp only [mode_some,B.sum_sq_norm_inner_right,sub_add_cancel]

theorem mode_born (δ : ℝ) (B : ModeBasis k) : BornSingle δ (modeLaw δ B) := by
  refine ⟨modeEffects B,mode_povm B,?_⟩
  intro a y
  change Option (Fin (k+1)) at y
  change allObjects.integral a (fun u => born B (projected k δ u) y) = _
  apply congrArg (allObjects.integral a)
  funext u
  cases y with
  | none => rw [mode_none,beamPair_self,plane_energy]; rfl
  | some i => rw [mode_some]; rfl

theorem projected_cont (δ : ℝ) (k : ℕ) : Continuous (projected k δ) :=
  (leg_proj_cont k).comp (plane_continuous δ)

theorem mode_ev (δ : ℝ) (B : ModeBasis k) (a : Source) (f : Option (Fin (k+1)) → ℝ) :
    ev ((modeLaw δ B).p a) f =
    allObjects.integral a (fun u => ev (born B (projected k δ u)) f) := by
  have hc (x : Option (Fin (k+1))) : Continuous (fun u => born B (projected k δ u) x) := by
    have ht := projected_cont δ k
    cases x <;> simp only [born] <;> fun_prop
  simp only [ev,modeLaw]
  rw [object_sum allObjects a _ (fun x u => born B (projected k δ u) x * f x)
      (fun x => (hc x).mul continuous_const)]
  simp only [Mixtures.integral,integral_mul_const]
  rfl

end Img.Proofs
