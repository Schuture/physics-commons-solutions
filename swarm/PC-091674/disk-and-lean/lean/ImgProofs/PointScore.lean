import ImgDefs.Disk
import ImgProofs.Frame
import ImgProofs.Vector

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {U X : Type} [MeasurableSpace U] {μ : Measure U} [Fintype X]
  {m : ℕ} {L : Labels U X} {A : Frame μ m} {B V : ℝ}

theorem point_score_id (L : Labels U X) (d : Density μ) (g : X → ℝ) :
    Integrable (fun u => d.f u * ev (atPoint L u) g) μ ∧
    ∫ u, d.f u * ev (atPoint L u) g ∂μ = ev ((L.channel μ).p d) g := by
  have h (x : X) : Integrable (fun u => d.f u * L.p x u * g x) μ :=
    (label_mul L x d.integrable).mul_const _
  simp only [ev,atPoint,Finset.mul_sum,← mul_assoc]
  exact ⟨integrable_finsetSum _ (fun x _ => h x),by
    rw [integral_finsetSum _ (fun x _ => h x)]
    simp only [integral_mul_const]⟩

theorem point_score_bias (H : PointScore A L B V) (d : Density μ) :
    sqDist (mean ((L.channel μ).p d) H.f) (A.target d) ≤ B := by
  let b : Vec m := fun j => mean ((L.channel μ).p d) H.f j - A.target d j
  let e := fun u j => mean (atPoint L u) H.f j - A.a (some j) u
  have hi (j : Fin m) : Integrable (fun u => d.f u * e u j) μ ∧
      ∫ u, d.f u * e u j ∂μ = b j := by
    have h1 := point_score_id L d (fun x => H.f x j)
    obtain ⟨C,hC⟩ := A.bound (some j)
    have h2 : Integrable (fun u => d.f u * A.a (some j) u) μ :=
      d.integrable.mul_bdd (A.meas _).aestronglyMeasurable (c := C)
        (ae_of_all _ (fun u => by rw [Real.norm_eq_abs]; exact hC u))
    simp only [e,mul_sub,mean]
    exact ⟨h1.1.sub h2, by rw [integral_sub h1.1 h2]; exact congrArg (· - A.target d j) h1.2⟩
  let w := fun u j => d.f u * e u j * b j
  have hw (j) : Integrable (fun u => w u j) μ := (hi j).1.mul_const _
  have hr : (∫ u, ∑ j, w u j ∂μ) = lenSq b := by
    rw [integral_finsetSum _ (fun j _ => hw j)]
    simp only [w,integral_mul_const,fun j => (hi j).2,lenSq,sq]
  have hs (u) : ∑ j, w u j ≤ d.f u * ((B+lenSq b)/2) := by
    have hb : lenSq (e u) ≤ B := H.response u
    have h1 : 2 * (∑ j, e u j * b j) ≤ lenSq (e u) + lenSq b := by
      rw [Finset.mul_sum,lenSq,lenSq,← Finset.sum_add_distrib]
      exact Finset.sum_le_sum fun j _ => by nlinarith [sq_nonneg (e u j-b j)]
    simp only [w,mul_assoc,← Finset.mul_sum]
    exact mul_le_mul_of_nonneg_left (by linarith) (d.nonneg u)
  have h := integral_mono (integrable_finsetSum _ (fun j _ => hw j))
    (d.integrable.mul_const _) hs
  rw [hr,integral_mul_const,d.mass] at h
  change lenSq b ≤ B
  linarith

theorem point_score_readout (H : PointScore A L B V) :
    Nonempty (Readout A.target (repeated (L.channel μ)) B V) := by
  refine ⟨⟨_,label_valid L,fixed_access _,H.f, point_score_bias H,fun d => ?_⟩⟩
  have h := point_score_id L d (fun x => lenSq (H.f x))
  have h1 := integral_mono h.1 (d.integrable.mul_const V)
    (fun u => mul_le_mul_of_nonneg_left (H.power u) (d.nonneg u))
  rw [h.2,integral_mul_const,d.mass,one_mul] at h1
  apply (var_le (label_valid L d) H.f 0).trans
  simpa only [risk,sqDist,Pi.zero_apply,sub_zero,lenSq] using h1

end Img.Proofs
