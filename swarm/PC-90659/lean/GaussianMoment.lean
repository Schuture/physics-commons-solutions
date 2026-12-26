import TraceYoung
import NormalForm
/- (U12), directly for Hermitian matrices, standard real Gaussian inputs.
   No hypothesis about their trace moments or integration by parts. -/
open Matrix Finset MeasureTheory
open scoped Matrix Matrix.Norms.Frobenius
namespace MatrixMoment
noncomputable section
set_option maxHeartbeats 2600000
variable {d n : ℕ}
def series (A : Fin d → Mat n) (x : Space d) : Mat n := ∑ i, x i • A i

lemma series_herm {A : Fin d → Mat n} (hA : ∀ i, (A i).IsHermitian) (x : Space d) :
    (series A x).IsHermitian := by
  simp [IsHermitian,series,conjTranspose_sum,fun i => (hA i).eq]

lemma series_temp (A : Fin d → Mat n) : Function.HasTemperateGrowth (series A) := by
  unfold series
  exact Function.HasTemperateGrowth.sum (fun i _ =>
    (projected i).smul (Function.HasTemperateGrowth.const (A i)))

lemma series_line (A : Fin d → Mat n) (x : Space d) (i : Fin d) :
    HasDerivAt (fun t : ℝ => series A (x+t • basis i)) (A i) 0 := by
  have he (t : ℝ) : series A (x+t • basis i) = series A x + t • A i := by
    simp [series,PiLp.add_apply,PiLp.smul_apply,basis,PiLp.single_apply,
          add_smul,Finset.sum_add_distrib,ite_smul]
  simp_rw [he]
  simpa only [one_smul] using! ((hasDerivAt_id' (0:ℝ)).smul_const (A i)).const_add (series A x)

def tr : Mat n →L[ℝ] ℝ := Complex.reCLM.comp
    (Matrix.traceLinearMap (Fin n) ℝ ℂ).toContinuousLinearMap
@[simp] lemma tr_eq (M : Mat n) : tr M = M.trace.re := rfl

lemma tr_temp {f : Space d → Mat n} (hf : Function.HasTemperateGrowth f) :
    Function.HasTemperateGrowth (fun x => (f x).trace.re) :=
  tr.hasTemperateGrowth.comp hf

lemma grow_diff (A : Fin d → Mat n) (i : Fin d) (p : ℕ) :
    Function.HasTemperateGrowth (fun x => diffRow (A i) (series A x) p) := by
  have ha : Function.HasTemperateGrowth (fun _ : Space d => A i) := .const _
  have hb := series_temp A
  unfold diffRow
  refine Function.HasTemperateGrowth.sum ?_
  intro k _
  exact tr_temp (((ha.mul (hb.pow k)).mul ha).mul (hb.pow (p-1-k)))


lemma line_diff (A : Fin d → Mat n) (i : Fin d) (p : ℕ) (x : Space d) :
    HasLineDerivAt ℝ (fun x => (A i * series A x ^ p).trace.re)
      (diffRow (A i) (series A x) p) x (basis i) := by
  have h := HasFDerivAt.comp_hasDerivAt (0:ℝ) tr.hasFDerivAt
               (((series_line A x i).pow' p).const_mul (A i))
  simp only [zero_smul,add_zero] at h
  unfold HasLineDerivAt
  convert h using 1
  · rfl
  unfold diffRow
  change _ = (A i * ∑ l ∈ range p, series A x ^ (p.pred-l) * A i * series A x ^ l).trace.re
  simp only [Finset.mul_sum,Matrix.trace_sum,Complex.re_sum]
  apply sum_congr rfl
  intro j _
  rw [Nat.pred_eq_sub_one]
  rw [mul_assoc (A i * _),trace_mul_comm]
  simp only [mul_assoc]

lemma scalar_temp (A : Fin d → Mat n) (i : Fin d) (p : ℕ) :
    Function.HasTemperateGrowth (fun x => (A i * series A x ^ p).trace.re) :=
  tr_temp ((Function.HasTemperateGrowth.const (A i)).mul ((series_temp A).pow p))

theorem trace_ibp (A : Fin d → Mat n) (p : ℕ) :
    (∫ x, wt x * (series A x ^ (p+1)).trace.re) =
      ∫ x, wt x * (∑ i, diffRow (A i) (series A x) p) := by
  have he (x : Space d) : (series A x ^ (p+1)).trace.re =
      ∑ i, x i * (A i * series A x ^ p).trace.re := by
    rw [pow_succ']
    conv_lhs => enter [1,1,1]; unfold series
    simp only [Finset.sum_mul, smul_mul_assoc, Matrix.trace_sum, Matrix.trace_smul,Complex.re_sum,
      Complex.real_smul, Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,zero_mul,sub_zero]
  simp_rw [he,Finset.mul_sum]
  rw [integral_finsetSum,integral_finsetSum]
  · exact sum_congr rfl fun i _ => ibp i _ _ (scalar_temp A i p) (grow_diff A i p) (line_diff A i p)
  · exact fun i _ => weighted (grow_diff A i p)
  · exact fun i _ => weighted ((projected i).mul (scalar_temp A i p))


/-- The trace moment inequality, with m = s+1, and the Gaussian normalizing factor
    common to the two sides. -/
theorem gaussian_moment (A : Fin d → Mat n) (ha : ∀ i, (A i).IsHermitian) (s : ℕ) :
    (∫ x, wt x * (series A x ^ (2*(s+1))).trace.re) ≤
      ((2:ℝ)*s+1)^(s+1)*((cov A)^(s+1)).trace.re * (∫ x : Space d, wt x) := by
  let c := ((2:ℝ)*s+1)^(s+1)*((cov A)^(s+1)).trace.re
  let P := fun x => wt x * (series A x ^ (2*(s+1))).trace.re
  let Q := fun x => wt x * (∑ i, diffRow (A i) (series A x) (2*s+1))
  have hp : Integrable P := weighted (tr_temp ((series_temp A).pow _))
  have hq : Integrable Q := weighted (Function.HasTemperateGrowth.sum
    (fun i _ => grow_diff A i _))
  have he : (∫ x, P x) = ∫ x, Q x := by
    unfold P Q
    rw [show 2*(s+1)=2*s+1+1 by omega]
    exact trace_ibp A (2*s+1)
  have hm : (∫ x, ((s:ℝ)+1)*Q x) ≤ ∫ x, c*wt x+s*P x := by
    apply integral_mono (hq.const_mul _) (((weighted_one d).const_mul c).add (hp.const_mul _))
    intro x
    have hx := mul_le_mul_of_nonneg_left (contraction_sum A ha (series_herm ha x) s)
      (show 0 ≤ wt x from (Real.exp_pos _).le)
    simp only [Pi.add_apply, P, Q, c]
    convert hx using 1 <;> ring
  rw [integral_add ((weighted_one d).const_mul c) (hp.const_mul _),integral_const_mul,
    integral_const_mul,integral_const_mul,←he] at hm
  change (∫ x, P x) ≤ c * (∫ x : Space d, wt x)
  linarith only [hm]

end
end MatrixMoment
#print axioms MatrixMoment.trace_ibp
#print axioms MatrixMoment.gaussian_moment

