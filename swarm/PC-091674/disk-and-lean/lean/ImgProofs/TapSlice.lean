import ImgProofs.TapFamily
import ImgProofs.CompactPOVM
import ImgProofs.Hybrid

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped InnerProductSpace
variable {n : ℕ} {Y : Type} [Fintype Y]
attribute [local instance] slit_probability

theorem effect_scale_complex {C : Effects (ArrayPoint n) Y}
    (h : POVM (copies uniformSlit n) C) (y : Y) (v : Beam (ArrayPoint n)) (c : ℂ) :
    C y (c • v) (c • v) = ‖c‖^2*C y v v := by
  have ha (x w) : C y (x+w) (x+w) = C y x x + 2*C y x w + C y w w := by
    rw [h.add,h.symm _ x,h.symm _ w,h.add,h.add,h.symm _ w x]
    ring
  have hc (x) (r : ℝ) : C y (r • x) (r • x) = r^2*C y x x := by
    rw [h.scale,h.symm,h.scale]; ring
  have hz : C y v (Complex.I • v) = 0 := by
    have he := h.phase y (v+Complex.I • v)
    rw [smul_add Complex.I v (Complex.I • v),smul_smul Complex.I Complex.I v,Complex.I_mul_I,show (-1:ℂ) • v = (-1:ℝ) • v by rw [← Complex.coe_smul (-1) v,Complex.ofReal_neg,Complex.ofReal_one],
      ha,hc,h.symm y (Complex.I • v) ((-1:ℝ) • v),h.scale,ha] at he
    linarith
  have hd : c • v = c.re • v + c.im • (Complex.I • v) := by
    rw [← Complex.coe_smul c.re v,← Complex.coe_smul c.im (Complex.I • v),smul_smul (c.im:ℂ) Complex.I v,← add_smul (c.re:ℂ) _ v,Complex.re_add_im]
  rw [hd,ha,hc,hc,h.scale,h.symm y v (c.im • (Complex.I • v)),h.scale,h.symm y (Complex.I • v) v,hz,h.phase,
    Complex.sq_norm,Complex.normSq_apply]
  ring

def firstSlice (v : Beam (ArrayPoint (n+1))) (t : ArrayPoint n) : Beam Point :=
  ⟨fun x => v (Fin.cons x t),v.continuous.comp (Continuous.finCons (A:=fun _ => Point)
    continuous_id' continuous_const)⟩

theorem slice_cont (v : Beam (ArrayPoint (n+1))) : Continuous (firstSlice v) := by
  apply ContinuousMap.continuous_of_continuous_uncurry
  exact v.continuous.comp (Continuous.finCons (A:=fun _ => Point) continuous_snd continuous_fst)

def sliceMap (F : Tap) : Beam (ArrayPoint (n+1)) →ₗ[ℂ] Beam (ArrayPoint n) where
  toFun v := ⟨fun t => F (firstSlice v t),F.continuous.comp (slice_cont v)⟩
  map_add' v w := by
    ext t : 1
    exact map_add F (firstSlice v t) (firstSlice w t)
  map_smul' c v := by
    ext t : 1
    exact map_smul F c (firstSlice v t)

theorem slice_plane (F : Tap) (δ : ℝ) (u : ArrayPoint (n+1)) :
    sliceMap F (tensorPlane δ u) =
      F (plane δ (u 0).val) • tensorPlane δ (fun i : Fin n => u i.succ) := by
  let u' (i : Fin n) := u i.succ
  ext t : 1
  have he : firstSlice (tensorPlane δ u) t =
      tensorPlane δ u' t • plane δ (u 0).val := by
    ext x : 1
    simp only [firstSlice,tensorPlane,plane,ContinuousMap.smul_apply,ContinuousMap.coe_mk,
      smul_eq_mul,Fin.prod_univ_succ,Fin.cons_zero,Fin.cons_succ,u']
    rw [mul_comm]
  change F (firstSlice _ _) = F _ * tensorPlane δ u' t
  rw [he,map_smul,smul_eq_mul,mul_comm]

theorem slice_energy {I : Type} [Fintype I] {F : Y → I → Tap}
    (hF : ∀ v, ∑ y, ∑ i, ‖F y i v‖^2 ≤ ∫ t, ‖v t‖^2 ∂uniformSlit)
    (v : Beam (ArrayPoint (n+1))) :
    ∑ y, ∑ i, (∫ t : ArrayPoint n, ‖sliceMap (F y i) v t‖^2 ∂copies uniformSlit n)
      ≤ ∫ t, ‖v t‖^2 ∂copies uniformSlit (n+1) := by
  have := copies_probability n slit_probability
  obtain ⟨hi,he⟩ := integral_slice (v.continuous.norm.pow 2) (fun _ => uniformSlit) 0
  have ht (y i) : Integrable (fun t => ‖sliceMap (F y i) v t‖^2) (copies uniformSlit n) :=
    integrableOn_univ.mp (((sliceMap (F y i) v).continuous.norm.pow 2).continuousOn.integrableOn_compact
      isCompact_univ)
  apply le_trans _ he.symm.le
  simp_rw [← integral_finsetSum _ (fun i _ => ht _ i)]
  rw [← integral_finsetSum _ (fun y _ => integrable_finsetSum _ (fun i _ => ht y i))]
  apply integral_mono (integrable_finsetSum _ (fun y _ => integrable_finsetSum _ (fun i _ => ht y i))) hi
  intro t
  simp only [Fin.insertNth_zero']
  exact hF (firstSlice v t)

end Img.Proofs
