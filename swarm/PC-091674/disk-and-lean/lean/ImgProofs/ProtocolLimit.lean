import ImgProofs.IncidentLimit
import ImgProofs.Batch

noncomputable section
namespace Img.Proofs
open Filter
open scoped Topology
attribute [local instance] slit_probability
variable {m n : ℕ} {δ η z N τ : ℝ}

theorem smooth_born (a : Source) {F : Experiment Source} (h : BornSingle δ F) (x : F.X) :
    Tendsto (fun j => F.p (smoothed a j) x) atTop (𝓝 (F.p a x)) := by
  obtain ⟨B,hB,hp⟩ := h
  simp only [hp]
  exact smooth_weak a ((effect_continuous hB x).comp
    ((plane_continuous δ).comp continuous_subtype_val))

theorem smooth_schedule (a : Source) {S : Schedule} (h : S.Permitted δ N)
    (z : ℝ) (x : S.Hist) :
    Tendsto (fun j => S.law z (smoothed a j) x) atTop (𝓝 (S.law z a x)) := by
  unfold Schedule.law
  induction S generalizing N with
  | stop => exact tendsto_const_nhds (x:=(1:ℝ))
  | run B go ih =>
    rw [Schedule.Permitted] at h
    obtain ⟨y,t⟩ := x
    simp only [Schedule.weight]
    refine Tendsto.mul (tendsto_finsetProd _ ?_) (ih y (h.2.2 y) t)
    intro i _
    have ht : Tendsto (fun j => Batch.rate (smoothed a j) z B i) atTop
        (𝓝 (Batch.rate a z B i)) := tendsto_const_nhds.mul
      ((smooth_born a (h.1 i.1).2 i.2).add tendsto_const_nhds)
    exact ht.neg.rexp.mul ((ht.pow _).div_const _)

theorem dark_density {E : CountExp Source} (hE : E ∈ protocolModel δ η z n)
    (hv : E.Valid) (g : E.X → Vec m) :
    (∀ a ∈ densityClass, uniformRisk (E.p a) g (slitBeta m a) (τ^2)) ↔
      ∀ a, uniformRisk (E.p a) g (slitBeta m a) (τ^2) := by
  refine ⟨fun hg a => ?_,fun hg a _ => hg a⟩
  obtain ⟨S,hS,e,he⟩ := hE
  let f (a : Source) (x : E.X) := E.p a x * sqDist (g x) (slitBeta m a)
  have hp (a : Source) : 0 ≤ f a := fun x =>
    mul_nonneg ((hv a).nonneg x) (Finset.sum_nonneg fun _ _ => sq_nonneg _)
  have ht (x : E.X) : Tendsto (fun j => f (smoothed a j) x) atTop (𝓝 (f a x)) := by
    unfold f
    simp only [he,Function.comp_apply]
    exact (smooth_schedule a hS z (e x)).mul (smooth_dist a (g x))
  have hs (s : Finset E.X) : ∑ x ∈ s, f a x ≤ τ^2 := by
    apply le_of_tendsto' (tendsto_finsetSum s fun x _ => ht x)
    intro j
    obtain ⟨r,hr,hh⟩ := hg _ (smooth_density a j)
    exact (hh.summable.sum_le_tsum s (fun x _ => hp _ x)).trans (hh.tsum_eq.trans_le hr)
  exact ⟨_,Real.tsum_le_of_sum_le (hp a) hs,(summable_of_sum_le (hp a) hs).hasSum⟩

end Img.Proofs
