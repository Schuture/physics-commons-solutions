import ImgProofs.Batch
noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {m n : ℕ} {δ C η z T : ℝ}

theorem route_povm {F : Experiment Source} (H : BornSingle δ F)
    {X : Type} [Fintype X] (K : F.X → X → ℝ) (hK : ∀ i, IsLaw (K i)) :
    BornSingle δ ⟨X,fun a => route (F.p a) K⟩ := by
  obtain ⟨B,hB,he⟩ := H
  let D : Effects Point X := fun x v w => ∑ i, B i v w * K i x
  refine ⟨D,?_,?_⟩
  · refine ⟨fun x v w => ?_,fun x v w t => ?_,fun x c v w => ?_,fun x v => ?_,fun x v => ?_,
      fun v => ?_⟩
    · exact Finset.sum_congr rfl fun i _ => by rw [hB.symm]
    · simp only [D,hB.add,add_mul,Finset.sum_add_distrib]
    · simp only [D,hB.scale,mul_assoc,Finset.mul_sum]
    · simp only [D,hB.phase]
    · exact Finset.sum_nonneg fun i _ => mul_nonneg (hB.pos _ _) ((hK i).nonneg _)
    · unfold D
      rw [Finset.sum_comm]
      simp only [← Finset.mul_sum,(hK _).mass,mul_one,hB.total]
  intro a x
  have := a.property
  have := slit_probability
  change route (F.p a) K x = ∫ u, D x (plane δ u.val) (plane δ u.val) ∂a.val
  rw [integral_finsetSum _ (f:=fun i (u : Point) => B i (plane δ u.val) (plane δ u.val) * K i x)
    (fun i _ => (response_int (μ:=a.val) hB (ψ:=fun u => plane δ u.val)
      ((plane_continuous δ).comp continuous_subtype_val) i).mul_const _)]
  simp only [integral_mul_const,route,ev,he,Mixtures.integral,allObjects]

theorem array_available {Y : Fin m → Type} [∀ i, Fintype (Y i)]
    (p : Source → (i : Fin m) → Y i → ℝ)
    (h : ∀ i, BornSingle δ ⟨Y i,fun a => p a i⟩)
    {π : Vec m} (hπ : IsLaw π) (he : 0 < η) (n : ℕ) (z : ℝ) :
    countArray p π (η*n) z ∈ protocolModel δ η z n := by
  let B : Batch := ⟨m,fun i => ⟨Y i,fun a => p a i⟩,fun i => η*n*π i⟩
  have hb : B.cost = η*n := by simp only [Batch.cost,B,← Finset.mul_sum,hπ.mass,mul_one]
  let S := Schedule.run B (fun _ => .stop)
  have ht : S.Permitted δ (η*n) := by
    rw [show S = Schedule.run B (fun _ => .stop) from rfl,Schedule.Permitted]
    exact ⟨fun i => ⟨mul_nonneg (by positivity) (hπ.nonneg i),h i⟩,hb.le,
      fun x => by rw [Schedule.Permitted,hb,sub_self]⟩
  let e : Arrays Y ≃ S.Hist :=
    { toFun := fun x => ⟨x,()⟩
      invFun := fun y => y.1
      left_inv := fun _ => rfl
      right_inv := fun y => by obtain ⟨x,⟨⟩⟩ := y; rfl }
  refine ⟨S,ht,e,fun a => ?_⟩
  funext x
  change _ = (∏ y, poisson (Batch.rate a z B y) (x y))*1
  rw [mul_one]; rfl

theorem optics_access (H : DarkOptics m δ C T z) (hm : 0 < m) (he : 0 < η)
    (n : ℕ) (k : Fin m → ℕ) (K : (i : Fin m) → H.bank.X → Levels (k i) → ℝ)
    (hK : ∀ i x, IsLaw (K i x)) :
    countArray (fun a i => route (H.bank.p a i) (K i))
      (allocation H.bank.w H.bank.d) (η*n) z ∈ protocolModel δ η z n := by
  exact array_available _ (fun i => route_povm (H.born i) (K i) (hK i))
    (alloc_law hm H.bank.pw H.bank.pd) he n z

end Img.Proofs
