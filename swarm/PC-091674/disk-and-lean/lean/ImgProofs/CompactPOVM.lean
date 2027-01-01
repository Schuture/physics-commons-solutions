import ImgProofs.Effects

noncomputable section
namespace Img.Proofs
open MeasureTheory Filter
open scoped Topology InnerProductSpace
variable {T Y : Type} [TopologicalSpace T] [CompactSpace T] [MeasurableSpace T]
  [T2Space T] [BorelSpace T] [Fintype Y] {ν : Measure T} [IsProbabilityMeasure ν]

def pupilPairing (ν : Measure T) (v w : Beam T) := ∫ t, ⟪v t,w t⟫_ℝ ∂ν

theorem pairing_unit_povm : POVM ν (fun _ : Unit => pupilPairing ν) := by
  have hi (v w : Beam T) : Integrable (fun t => ⟪v t,w t⟫_ℝ) ν :=
    integrableOn_univ.mp ((v.continuous.inner (𝕜:=ℝ) w.continuous).continuousOn.integrableOn_compact
      isCompact_univ)
  constructor
  · exact fun _ v w => integral_congr_ae (ae_of_all _ fun _ => real_inner_comm _ _)
  · intro y v w z
    simp only [pupilPairing,ContinuousMap.add_apply,inner_add_left]
    exact integral_add (hi v z) (hi w z)
  · intro y c v w
    simp only [pupilPairing,ContinuousMap.smul_apply,real_inner_smul_left,integral_const_mul]
  · intro y v
    simp only [pupilPairing,real_inner_self_eq_norm_sq,ContinuousMap.smul_apply,norm_smul,Complex.norm_I,one_mul]
  · exact fun _ _ => integral_nonneg (fun _ => real_inner_self_nonneg)
  · intro v
    simp only [pupilPairing,real_inner_self_eq_norm_sq,Fintype.sum_unique]

structure SubEffects (ν : Measure T) (B : Effects T Y) : Prop where
  symm : ∀ y v w, B y v w = B y w v
  add : ∀ y v w z, B y (v+w) z = B y v z + B y w z
  scale : ∀ y (c : ℝ) v w, B y (c • v) w = c*B y v w
  phase : ∀ y v, B y (Complex.I • v) (Complex.I • v) = B y v v
  pos : ∀ y v, 0 ≤ B y v v
  total : ∀ v, ∑ y, B y v v ≤ ∫ t, ‖v t‖^2 ∂ν

theorem extend_readout {B : Effects T Y} (h : SubEffects ν B) (i : Y) :
    ∃ A : Effects T Y, POVM ν A ∧ ∀ y v, B y v v ≤ A y v v := by
  classical
  let R (v w : Beam T) := pupilPairing ν v w - ∑ y, B y v w
  let A : Effects T Y := fun y v w => B y v w + if y=i then R v w else 0
  have hu := pairing_unit_povm (ν:=ν)
  have hp (v : Beam T) : 0 ≤ R v v := sub_nonneg.mpr (by
    simpa [pupilPairing,real_inner_self_eq_norm_sq] using h.total v)
  refine ⟨A,?_,fun y v => le_add_of_nonneg_right (by split; exact hp v; exact le_rfl)⟩
  constructor
  · intro y v w
    unfold A R
    rw [hu.symm () v w]
    simp only [h.symm _ v w]
  · intro y v w z
    unfold A R
    simp only [h.add,hu.add (),Finset.sum_add_distrib]
    split <;> ring
  · intro y c v w
    unfold A R
    simp only [h.scale,hu.scale (),← Finset.mul_sum]
    split <;> ring
  · intro y v
    simp only [A,R,h.phase,hu.phase ()]
  · intro y v
    exact add_nonneg (h.pos y v) (by split; exact hp v; exact le_rfl)
  intro v
  simp only [A,R,pupilPairing,real_inner_self_eq_norm_sq]
  simp [Finset.sum_add_distrib]

def tailChoice := Ultrafilter.of (atTop : Filter ℕ)

omit [BorelSpace T] [T2Space T] in
theorem readout_limit (B : ℕ → Effects T Y) (h : ∀ k, POVM ν (B k)) :
    ∃ A : Effects T Y, POVM ν A ∧ ∀ y v w,
      Tendsto (fun k => B k y v w) (tailChoice : Filter ℕ) (𝓝 (A y v w)) := by
  have hh (y : Y) (v w : Beam T) :
      ∃ x, Tendsto (fun k => B k y v w) (tailChoice : Filter ℕ) (𝓝 x) := by
    let r := ‖v‖*‖w‖
    have hb (k) : |B k y v w| ≤ r :=
      (Finset.single_le_sum (s:=Finset.univ) (f:=fun i => |B k i v w|)
        (fun i _ => abs_nonneg _) (Finset.mem_univ y)).trans (povm_contraction (h k) v w)
    obtain ⟨x,_,hx⟩ := (isCompact_Icc (a:= -r) (b:=r)).ultrafilter_le_nhds'
      (tailChoice.map fun k => B k y v w) (by
        change ∀ᶠ k in (tailChoice : Filter ℕ), B k y v w ∈ Set.Icc (-r) r
        exact Eventually.of_forall fun k => abs_le.mp (hb k))
    exact ⟨x,hx⟩
  choose A ha using hh
  refine ⟨A,?_,ha⟩
  constructor
  · intro y v w
    exact tendsto_nhds_unique (ha y v w) ((ha y w v).congr' (Eventually.of_forall fun k => (h k).symm _ _ _))
  · intro y v w z
    exact tendsto_nhds_unique (ha y (v+w) z)
      (((ha y v z).add (ha y w z)).congr' (Eventually.of_forall fun k => ((h k).add _ _ _ _).symm))
  · intro y c v w
    exact tendsto_nhds_unique (ha y (c • v) w)
      ((tendsto_const_nhds.mul (ha y v w)).congr' (Eventually.of_forall fun k => ((h k).scale _ _ _ _).symm))
  · intro y v
    exact tendsto_nhds_unique (ha y _ _)
      ((ha y v v).congr' (Eventually.of_forall fun k => ((h k).phase _ _).symm))
  · exact fun y v => ge_of_tendsto' (ha y v v) fun k => (h k).pos _ _
  exact fun v => tendsto_nhds_unique (tendsto_finsetSum _ fun y _ => ha y v v)
    (tendsto_const_nhds.congr' (Eventually.of_forall fun k => ((h k).total v).symm))

end Img.Proofs
