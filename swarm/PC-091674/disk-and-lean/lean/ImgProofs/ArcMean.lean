import ImgDefs.Weighted
import ImgProofs.ChebTargets
import ImgProofs.Transform

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m n : ℕ} {f g : ℝ → ℝ}

theorem arc_mean (hf : Continuous f) :
    arcMean f = (∫ θ in (0:ℝ)..π, f (cos θ)) / π := by
  have he : Continuous cosinePoint := continuous_cos.subtype_mk _
  rw [arcMean, arcsine, integral_map (f:=fun u : Point => f u.val) he.aemeasurable
    (hf.comp continuous_subtype_val).aestronglyMeasurable,integral_smul_measure,
    ENNReal.toReal_inv,ENNReal.toReal_ofReal pi_pos.le,smul_eq_mul,inv_mul_eq_div,
    intervalIntegral.integral_of_le pi_pos.le]
  rfl

theorem arcsine_prob : IsProbabilityMeasure arcsine := by
  rw [isProbabilityMeasure_iff, ← ENNReal.toReal_eq_one_iff]
  have h := arc_mean (f:=fun _ => 1) continuous_const
  simpa [arcMean,intervalIntegral.integral_const,integral_const,Measure.real,pi_pos.ne'] using h

attribute [local instance] arcsine_prob

theorem arc_int (hf : Continuous f) : Integrable (fun u : Point => f u.val) arcsine :=
  on_points (f:=fun u => f u.val) (hf.comp continuous_subtype_val)

theorem arc_const (c : ℝ) : arcMean (fun _ => c) = c := by simp [arcMean]

theorem arc_mul (c : ℝ) (f : ℝ → ℝ) :
    arcMean (fun u => c*f u) = c*arcMean f := integral_const_mul _ _

theorem arc_add (hf : Continuous f) (hg : Continuous g) :
    arcMean (fun u => f u + g u) = arcMean f + arcMean g :=
  integral_add (arc_int hf) (arc_int hg)

theorem arc_sum {I : Type} (s : Finset I) (F : I → ℝ → ℝ) (h : ∀ i, Continuous (F i)) :
    arcMean (fun u => ∑ i ∈ s, F i u) = ∑ i ∈ s, arcMean (F i) :=
  integral_finsetSum s (f:=fun i (u : Point) => F i u.val) (fun i _ => arc_int (h i))

theorem arc_mono (hf : Continuous f) (hg : Continuous g) (hle : ∀ u : Point, f u.val ≤ g u.val) :
    arcMean f ≤ arcMean g := integral_mono (arc_int hf) (arc_int hg) hle

theorem arc_T (hn : 0 < n) : arcMean (chebT n) = 0 := by
  rw [arc_mean (cheb_cont n)]
  have e : (∫ θ in (0:ℝ)..π, chebT n (cos θ)) = ∫ θ in (0:ℝ)..π, cos (n*θ) :=
    intervalIntegral.integral_congr (fun _ h => cheb_angle n (by rwa [Set.uIcc_of_le pi_pos.le] at h))
  rw [e,cos_integral hn,zero_div]

theorem chebC_cont (n : ℕ) : Continuous (chebC n) := by
  unfold chebC
  by_cases h : n = 0
  · simp [h]; exact continuous_const
  · simp only [h,ite_false]
    exact continuous_const.mul (cheb_cont _)

theorem chebC_abs (n : ℕ) (u : ℝ) : |chebC n u| ≤ 3/2 := by
  rw [chebC]
  split
  · norm_num
  rw [abs_mul, abs_of_pos (by positivity : (0:ℝ) < √2)]
  apply (mul_le_of_le_one_right (by positivity : 0 ≤ √2) (cheb_abs n u)).trans
  exact sqrt_le_iff.mpr ⟨by norm_num,by norm_num⟩

theorem arc_C (hn : 0 < n) : arcMean (chebC n) = 0 := by
  unfold chebC
  simp only [hn.ne',ite_false,arc_mul,arc_T hn,mul_zero]

theorem arc_ortho_lt {i j : ℕ} (h : i < j) :
    arcMean (fun u => chebC i u * chebC j u) = 0 := by
  by_cases hi : i = 0
  · simp only [hi,chebC,ite_true,one_mul]
    exact arc_C (Nat.zero_lt_of_lt h)
  have hj : 0 < j := Nat.zero_lt_of_lt h
  have he (u) : chebC i u * chebC j u = chebT (i+j) u + chebT (j-i) u := by
    rw [← cheb_product _ _ h.le,chebC,chebC,ite_eq_right hi,ite_eq_right hj.ne']
    nlinarith only [congrArg (fun t => t * (chebT i u * chebT j u)) (sq_sqrt
      (show (0:ℝ) ≤ 2 by norm_num))]
  simp only [he,arc_add (cheb_cont _) (cheb_cont _),arc_T (by omega : 0 < i+j),
    arc_T (by omega : 0 < j-i),add_zero]

theorem arc_ortho (i j : Fin m) :
    arcMean (fun u => chebC (degree i) u * chebC (degree j) u) = if i=j then 1 else 0 := by
  rcases lt_trichotomy i j with h|rfl|h
  · rw [ite_eq_right h.ne]
    exact arc_ortho_lt (Nat.succ_lt_succ h)
  · have he (u) : chebC (degree i) u * chebC (degree i) u =
        chebT (degree i+degree i) u + 1 := by
      have ht := cheb_product (degree i) (degree i) le_rfl u
      rw [Nat.sub_self,cheb_zero] at ht
      rw [← ht,chebC_pos_degree]
      nlinarith only [congrArg (fun t => t * (chebT (degree i) u ^ 2)) (sq_sqrt
        (show (0:ℝ) ≤ 2 by norm_num))]
    simp only [he, arc_add (cheb_cont _) (continuous_const (y:=(1:ℝ))),
      arc_T (by unfold degree; omega : 0 < degree i+degree i),arc_const,zero_add,ite_true]
  · rw [ite_eq_right h.ne']
    simp_rw [mul_comm (chebC (degree i) _)]
    exact arc_ortho_lt (Nat.succ_lt_succ h)

theorem packet_cont (v : Vec m) : Continuous (packetC v) :=
  continuous_finsetSum _ fun _ _ => continuous_const.mul (chebC_cont _)

theorem packet_mean (v : Vec m) {f : ℝ → ℝ} (hf : Continuous f) :
    arcMean (fun u => packetC v u * f u) =
      ∑ i, v i * arcMean (fun u => chebC (degree i) u * f u) := by
  simp only [packetC,Finset.sum_mul,mul_assoc]
  rw [arc_sum _ (fun i u => v i * (chebC (degree i) u * f u))
    (fun _ => continuous_const.mul ((chebC_cont _).mul hf))]
  simp only [arc_mul]

theorem packet_zero (v : Vec m) : arcMean (packetC v) = 0 := by
  have hr (i : Fin m) : 0 < degree i := Nat.succ_pos _
  simpa only [mul_one,fun i => arc_C (hr i),mul_zero, Finset.sum_const_zero] using
    packet_mean v (f:=fun _ => 1) continuous_const

theorem packet_moment (v : Vec m) (j : Fin m) :
    arcMean (fun u => packetC v u * chebC (degree j) u) = v j := by
  rw [packet_mean _ (chebC_cont _)]
  simp [arc_ortho]

end Img.Proofs
