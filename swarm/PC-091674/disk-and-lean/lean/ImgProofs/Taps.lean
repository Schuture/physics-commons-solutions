import ImgDefs.PhysicalPorts
import ImgProofs.GridPOVM
import ImgProofs.Ports

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace
variable {m : ℕ} {A : ℕ → Tap}

theorem tapMix_scale (m : ℕ) (A : ℕ → Tap) (i : ℕ) (b : Bool) (c : ℂ) (v : Beam Point) :
    tapMix m A i b (c • v) = c • tapMix m A i b v := by
  simp only [tapMix, map_smul, smul_eq_mul]
  ring

theorem tapMix_add (m : ℕ) (A : ℕ → Tap) (i : ℕ) (b : Bool) (v w : Beam Point) :
    tapMix m A i b (v+w) = tapMix m A i b v + tapMix m A i b w := by
  simp only [tapMix, map_add]
  ring

theorem tap_real (a : Tap) (c : ℝ) (v : Beam Point) : a (c • v) = c • a v := by
  rw [← Complex.coe_smul c v, map_smul, Complex.coe_smul]

theorem tapWasted_self (m : ℕ) (A : ℕ → Tap) (v : Beam Point) :
    tapWasted m A v v = (∫ t, ‖v t‖^2 ∂uniformSlit) - power m (fun i => ‖A i v‖) := by
  simp only [tapWasted,beamPair_self,real_inner_self_eq_norm_sq,power]

theorem tap_pair (m : ℕ) (A : ℕ → Tap) (v : Beam Point) (i : Fin (halfUp m)) :
    portEffects m A (.inl (i,true)) v v + portEffects m A (.inl (i,false)) v v =
      up m i * ‖A i v‖^2 + down m (i.val+1) * ‖A (i.val+1) v‖^2 +
      (if i.val=0 then tapWasted m A v v else 0) := by
  simp only [portEffects,tapMix,real_inner_self_eq_norm_sq, Bool.false_eq_true,ite_false,ite_true,
    one_mul,Complex.ofReal_neg,neg_mul,← sub_eq_add_neg]
  have h := parallelogram_law_with_norm ℂ ((√(up m i):ℂ)*A i v)
    ((√(down m (i.val+1)):ℂ)*A (i.val+1) v)
  rw [norm_mul,norm_mul,Complex.norm_real,Complex.norm_real,Real.norm_eq_abs,Real.norm_eq_abs,
    mul_pow,mul_pow,sq_abs,sq_abs,sq_sqrt (up_nn _ _),sq_sqrt (down_nn _ _)] at h
  linarith

theorem tap_total (hm : 0 < m) (A : ℕ → Tap) (v : Beam Point) :
    ∑ y, portEffects m A y v v = ∫ t, ‖v t‖^2 ∂uniformSlit := by
  rw [Fintype.sum_sum_type, Fintype.sum_prod_type]
  simp only [Fintype.sum_bool,tap_pair]
  let h := fun i => ‖A i v‖
  have star (x : Fin (stars m)) :
      portEffects m A (.inr x) v v = up m (halfUp m) * h (halfUp m)^2 := by
    simp only [portEffects,real_inner_self_eq_norm_sq,h]
  simp only [star]
  rw [star_mass hm h, Fin.sum_univ_eq_sum_range
    (fun i => up m i * h i^2 + down m (i+1) * h (i+1)^2 +
      (if i=0 then tapWasted m A v v else 0)), Finset.sum_add_distrib,
    Finset.sum_ite_eq' _ 0,ite_eq_left (Finset.mem_range.mpr (k_pos hm)),tapWasted_self]
  unfold power
  dsimp only [h] at *
  linarith [split_sum m (fun i => ‖A i v‖) (halfUp m)]

theorem passive_povm (hm : 0 < m) (hA : Passive m A) : POVM uniformSlit (portEffects m A) := by
  constructor
  · rintro (⟨i,b⟩|x) v w
    · have ht : tapWasted m A v w = tapWasted m A w v := by
        rw [tapWasted, tapWasted,beamPair_symm v w]
        congr 1
        exact Finset.sum_congr rfl fun _ _ => real_inner_comm _ _
      rw [portEffects,portEffects,ht,real_inner_comm]
    · rw [portEffects,portEffects,real_inner_comm]
  · rintro (⟨i,b⟩|x) v w z
    · simp only [portEffects, tapWasted,tapMix_add,inner_add_left,beamPair_add,map_add,
        Finset.sum_add_distrib]
      split <;> ring
    · simp only [portEffects,map_add,inner_add_left,mul_add]
  · rintro (⟨i,b⟩|x) c v w
    · have he : tapMix m A i b (c • v) = c • tapMix m A i b v := by
        rw [← Complex.coe_smul c v,tapMix_scale,Complex.coe_smul]
      simp only [portEffects,tapWasted,he,beamPair_smul,tap_real,real_inner_smul_left,
        ← Finset.mul_sum]
      split <;> ring
    · simp only [portEffects,tap_real,real_inner_smul_left]
      ring
  · rintro (⟨i,b⟩|x) v <;>
      simp only [portEffects,real_inner_self_eq_norm_sq,tapMix_scale,tapWasted_self,power,
        ContinuousMap.smul_apply,map_smul,norm_smul,Complex.norm_I,one_mul]
  · rintro (⟨i,b⟩|x) v
    · rw [portEffects,real_inner_self_eq_norm_sq,tapWasted_self]
      exact div_nonneg (add_nonneg (sq_nonneg _) (by
        split; exact sub_nonneg.mpr (hA v); exact le_rfl)) (by norm_num)
    · rw [portEffects,real_inner_self_eq_norm_sq]
      exact mul_nonneg (up_nn _ _) (sq_nonneg _)
  · exact tap_total hm A

end Img.Proofs
