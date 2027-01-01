import ImgProofs.TapSlice

noncomputable section
namespace Img.Proofs
open MeasureTheory Filter
open scoped Topology
attribute [local instance] slit_probability
variable {n : ℕ} {Y I : Type} [Fintype Y] [Fintype I]
  {B : Effects Point Y} {C : Effects (ArrayPoint n) (Fin n → Y)}

def productStep (F : Y → I → Tap) (C : Effects (ArrayPoint n) (Fin n → Y)) :
    Effects (ArrayPoint (n+1)) (Fin (n+1) → Y) := fun y v w =>
  ∑ i, C (fun j => y j.succ) (sliceMap (F (y 0) i) v) (sliceMap (F (y 0) i) w)

theorem step_sub {F : Y → I → Tap}
    (hF : ∀ v, ∑ y, ∑ i, ‖F y i v‖^2 ≤ ∫ t, ‖v t‖^2 ∂uniformSlit)
    (h : POVM (copies uniformSlit n) C) :
    SubEffects (copies uniformSlit (n+1)) (productStep F C) := by
  constructor
  · intro y v w
    exact Finset.sum_congr rfl (fun _ _ => h.symm _ _ _)
  · intro y v w z
    simp only [productStep,map_add,h.add,Finset.sum_add_distrib]
  · intro y c v w
    have hm (D : Tap) : sliceMap D (c • v) = c • sliceMap D v :=
      map_smul ((sliceMap D).restrictScalars ℝ) c v
    simp only [productStep,hm,h.scale,Finset.mul_sum]
  · intro y v
    simp only [productStep,map_smul,h.phase]
  · exact fun y v => Finset.sum_nonneg (fun _ _ => h.pos _ _)
  intro v
  rw [sum_cons]
  refine le_trans ?_ (slice_energy hF v)
  refine Finset.sum_le_sum (fun y _ => ?_)
  simp only [productStep,Fin.cons_zero,Fin.cons_succ]
  rw [Finset.sum_comm]
  exact Finset.sum_le_sum fun i _ => (h.total _).le

theorem step_plane (F : Y → I → Tap) (h : POVM (copies uniformSlit n) C)
    (δ : ℝ) (y : Fin (n+1) → Y) (u : ArrayPoint (n+1)) :
    productStep F C y (tensorPlane δ u) (tensorPlane δ u) =
      (∑ i, ‖F (y 0) i (plane δ (u 0).val)‖^2) *
        C (fun j => y j.succ) (tensorPlane δ (fun j => u j.succ)) (tensorPlane δ (fun j => u j.succ)) := by
  simp only [productStep,slice_plane,effect_scale_complex h,Finset.sum_mul]

theorem step_readout (hB : POVM uniformSlit B) (h : POVM (copies uniformSlit n) C)
    (i : Y) (k : ℕ) (δ : ℝ) :
    ∃ D : Effects (ArrayPoint (n+1)) (Fin (n+1) → Y), POVM (copies uniformSlit (n+1)) D ∧
      ∀ y u, B (y 0) (legSynth (projected k δ (u 0).val)) (legSynth (projected k δ (u 0).val)) *
        C (fun j => y j.succ) (tensorPlane δ (fun j => u j.succ)) (tensorPlane δ (fun j => u j.succ)) ≤
        D y (tensorPlane δ u) (tensorPlane δ u) := by
  have := copies_probability (n+1) slit_probability
  obtain ⟨F,hF⟩ := effect_taps hB k
  have hl (v) : ∑ y, ∑ j, ‖F y j v‖^2 ≤ ∫ t, ‖v t‖^2 ∂uniformSlit := by
    simp only [hF,hB.total]
    exact tap_energy k v
  obtain ⟨D,hd,hp⟩ := extend_readout (step_sub hl h) (fun _ => i)
  refine ⟨D,hd,fun y u => ?_⟩
  apply le_trans _ (hp y (tensorPlane δ u))
  rw [step_plane F h,hF]
  exact le_rfl

end Img.Proofs
