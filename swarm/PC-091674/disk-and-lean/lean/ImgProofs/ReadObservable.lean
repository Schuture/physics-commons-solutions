import ImgProofs.Observation
import ImgProofs.LegendreOrtho
import ImgProofs.RoutePOVM

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {m n : ℕ} {δ τ C T z η : ℝ}

theorem observable_bias (A : ObservableBank m δ z T C) (a : Source) :
    sqDist (fun j => A.offset j + ∑ i, A.w i j * allObjects.integral a (signal (A.K i) δ))
      (slitBeta m a) ≤ C/m := by
  have := a.property
  let b : Vec m := fun j => A.offset j + ∑ i, A.w i j * allObjects.integral a (signal (A.K i) δ)
    - slitBeta m a j
  let f (j : Fin m) (u : ℝ) := ∑ i, A.w i j * signal (A.K i) δ u
  let e (j : Fin m) (u : Point) := A.offset j + f j u.val - legCoord (degree j) u.val
  have hf (j) : Continuous (f j) := continuous_finsetSum _ (fun i _ =>
    continuous_const.mul (signal_cont (A.K i) δ))
  have hi (j) : Integrable (fun u : Point => f j u.val) a.val :=
    on_points ((hf j).comp continuous_subtype_val)
  have he (j) : Integrable (e j) a.val := ((integrable_const _).add (hi j)).sub
    (on_points ((legCoord_cont _).comp continuous_subtype_val))
  have hb (j) : (∫ u, e j u ∂a.val) = b j := by
    have hl : Integrable (fun u : Point => legCoord (degree j) u.val) a.val :=
      on_points ((legCoord_cont _).comp continuous_subtype_val)
    unfold b e
    have hi' : Integrable (fun u : Point => A.offset j + f j u.val) a.val := (integrable_const _).add (hi j)
    rw [integral_sub hi' hl,integral_add (integrable_const _) (hi j)]
    simp only [integral_const,probReal_univ,one_smul]
    apply congrArg (· - slitBeta m a j)
    apply congrArg (A.offset j + ·)
    exact (object_sum allObjects a Finset.univ (fun i u => A.w i j * signal (A.K i) δ u)
      (fun i => continuous_const.mul (signal_cont _ _))).trans
        (Finset.sum_congr rfl (fun i _ => object_mul allObjects a _ _))
  have hq (u : Point) : ∑ j, e j u*b j ≤ (C/m + lenSq b)/2 := by
    have h1 : 2 * (∑ j, e j u * b j) ≤ lenSq (fun j => e j u) + lenSq b := by
      rw [Finset.mul_sum,lenSq,lenSq,← Finset.sum_add_distrib]
      exact Finset.sum_le_sum fun j _ => by nlinarith [sq_nonneg (e j u-b j)]
    have h2 : lenSq (fun j => e j u) ≤ C/m := A.bias u
    linarith
  have hw (j) : Integrable (fun u => e j u * b j) a.val := (he j).mul_const _
  have h := integral_mono (integrable_finsetSum _ (fun j _ => hw j))
    (integrable_const _) hq
  rw [integral_finsetSum _ (fun j _ => hw j)] at h
  simp only [integral_const,probReal_univ,one_smul,integral_mul_const,hb,← sq] at h
  change lenSq b ≤ C/m
  change lenSq b ≤ _ at h
  linarith

theorem read_observable (A : ObservableBank m δ z T C) :
    ∃ B : NoiseBank (slitBeta m) C T, (∀ i x, |B.Y i x| ≤ A.peak i) ∧
      (∀ a i, ev (B.p a i) (fun x => B.Y i x^2) + z*A.peak i^2 ≤ B.d i^2) ∧
      ∀ i, BornSingle δ ⟨B.X,fun a => B.p a i⟩ := by
  choose R f hf he using fun i => observe δ (A.K i) (A.symm i)
  let p (a : Source) (i : Fin m) (x : Option (Fin (6*m+1))) := (modeLaw δ (R i)).p a x
  have hb (a : Source) :
      sqDist (fun j => A.offset j + ∑ i, A.w i j * ev (p a i) (f i)) (slitBeta m a) ≤ C/m := by
    have ht (i) : ev (p a i) (f i) = allObjects.integral a (signal (A.K i) δ) := (he i a).1
    simp only [ht]
    exact observable_bias A a
  let B : NoiseBank (slitBeta m) C T :=
    ⟨_,p,fun a i => single_valid (mode_born δ (R i)) a,f,A.w,A.offset,A.d,A.pw,A.pd,A.cost,hb⟩
  exact ⟨B,fun i x => (hf i x).trans (A.bound i),fun a i =>
    (add_le_add_left (he i a).2 _).trans (A.power i),fun i => mode_born δ (R i)⟩

theorem dark_observable (A : ObservableBank m δ z T C) (hm : 0 < m) (hz : 0 ≤ z)
    (he : 0 < η) (hb : C/m ≤ τ^2/2) (hn : 0 < n)
    (hl : 8*C^2 * T^2 ≤ τ^2*(η*n)) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ n := by
  obtain ⟨B,hp,hm',hs⟩ := read_observable A
  refine dark_from_bank B A.peak A.pos hp hm' ?_ hm hz he hb hn hl
  exact fun k K hK => array_available _ (fun i => route_povm (hs i) (K i) (hK i))
    (alloc_law hm B.pw B.pd) he n z

end Img.Proofs
