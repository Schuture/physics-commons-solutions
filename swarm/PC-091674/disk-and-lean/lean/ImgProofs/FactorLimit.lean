import ImgDefs.Factors
import ImgProofs.OneSided
import ImgProofs.Known
import ImgProofs.Disk

noncomputable section
namespace Img.Proofs
open MeasureTheory Real Filter
open scoped Topology
variable {X : Type} [Fintype X] {p q : X → ℝ} {e C x : ℝ} {n : ℕ}

theorem factor_limit (H : FactorLimit p q n e) :
    tv p q ≤ n*e + √(n*e) := by
  obtain ⟨f,g,r,hf,hg,hr,h⟩ := H
  have hl : Tendsto (fun k => tv (f k) (g k)) atTop (𝓝 (tv p q)) := by
    unfold tv
    apply Tendsto.div_const
    apply tendsto_finsetSum
    intro i _
    exact ((tendsto_pi_nhds.mp hf i).sub (tendsto_pi_nhds.mp hg i)).abs
  have ht := hr.const_mul (n:ℝ)
  exact le_of_tendsto_of_tendsto hl (ht.add ht.sqrt) (h.mono fun _ hk => factor_test hk)

theorem factor_scaled (H : FactorLimit p q n e) (hC : 1 ≤ C) 
    (he : n*e = C*x) : tv p q ≤ C * (x+√x) := by
  apply (factor_limit H).trans
  rw [he,mul_add,sqrt_mul (by linarith : 0 ≤ C)]
  exact add_le_add le_rfl (mul_le_mul_of_nonneg_right (sqrt_le_iff.mpr ⟨by linarith,by nlinarith⟩) (sqrt_nonneg _))

variable {P : Program} {Θ Λ : Type} {m : ℕ} {δ z η τ B : ℝ}
  {β : Θ → Vec m} {M : Λ → Model Θ}

theorem known_factored (H : KnownFactors β M C (optimum P z) η) (h : ProgramBounds P m δ z C)
    (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (ht : Tolerance τ)
    (hC : 1 ≤ C) (he : 0 < η) (he' : η ≤ 1) (hb : C/m ≤ τ^2/2) :
    robust β M τ (knownCount β M τ) ∧ NoisyLaw (knownCount β M τ) P m δ z η C τ := by
  apply known_noise _ h hm hd hz ht hC he he' hb
  refine ⟨H.bank,H.moment,H.access,H.worstLaw,H.plus,H.minus,H.gap,fun n E hE hv => ?_⟩
  exact factor_scaled (H.factors n E hE hv) hC (by ring)

variable {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ] {D : Disk μ m}

theorem disk_factored (H : DiskFactors D δ C B) (hm : 0 < m) (hd : Width δ)
    (ht : Tolerance τ) (hC : 1 ≤ C) (hb : B ≤ τ^2/2) :
    DiskCounts D δ C τ H.r H.ports := by
  have hf : ∀ G : Cube H.p → Density μ, (∀ x, (G x).f = packetF H.quantum x) →
      ∀ n E, E ∈ D.joint n → E.Valid → ∀ x i,
        tv (E.p (G x)) (E.p (G (flipBit i x))) ≤
          C * (packetTravel m H.p n δ + √(packetTravel m H.p n δ)) := by
    intro G hg n E hE hv x i
    apply factor_scaled (H.factors G hg n E hE hv x i) hC
    unfold packetTravel; ring
  let F : DiskInputs D δ C B :=
    ⟨H.p,H.width,H.quantum,hf,H.ports,H.accessible,H.fixed,H.r,H.radii,H.corrected,
      H.edge,H.central,H.image,H.individual,H.estimator⟩
  exact disk_counts F hm hd ht hC hb

end Img.Proofs
