import ImgProofs.MeasureTest
import ImgProofs.ArcDensity
import ImgProofs.Optical

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m n : ℕ} {δ τ : ℝ} {A : Set Source}

theorem full_minimum (A : Set Source) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    IsLeast {n | fullSuccess A m δ τ n} (fullCount A m δ τ) := by
  have h := full_of_finite A (joint_sufficient hm hd ht)
  exact ⟨Nat.sInf_mem ⟨_,h⟩,fun _ hx => Nat.sInf_le hx⟩

theorem class_of_line (A : Set Source) (hs : densitySuccess (slitBeta m) (lineImage δ) τ n) :
    densitySuccess (fun a : A => slitBeta m a.val) (fun a => lineImage δ a.val) τ n := by
  obtain ⟨g,hg,h⟩ := hs
  exact ⟨g,hg,fun a => h a.val⟩

theorem class_minimum (A : Set Source) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    IsLeast {n | densitySuccess (fun a : A => slitBeta m a.val) (fun a => lineImage δ a.val) τ n}
      (classCount A m δ τ) := by
  exact density_minimum ⟨_,class_of_line A (line_sufficient hm hd ht (line_transfer δ))⟩

theorem full_le_joint (A : Set Source) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    fullCount A m δ τ ≤ jointCount m δ τ := by
  exact (full_minimum A hm hd ht).2 (full_of_finite A (minimum ⟨_,joint_sufficient hm hd ht⟩).1)

theorem class_le_line (A : Set Source) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    classCount A m δ τ ≤ lineCount m δ τ := by
  exact (class_minimum A hm hd ht).2 (class_of_line A
    (density_minimum ⟨_,line_sufficient hm hd ht (line_transfer δ)⟩).1)

theorem class_sources (hA : densityClass ⊆ A) {a : Bool → Source}
    (ha : ∀ b, (a b).val = arcMeasure m b) (b : Bool) : a b ∈ A := by
  apply hA
  change (a b).val ≪ uniformSlit
  rw [ha]; exact arc_measure_ac _ _

theorem full_explicit (hA : densityClass ⊆ A) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    qLower δ m < fullCount A m δ τ ∧ fullCount A m δ τ ≤ qUpper δ τ m := by
  refine ⟨?_,(full_le_joint A hm hd ht).trans (joint_explicit hm hd ht).2⟩
  obtain ⟨a,ha,_,j,_,hj⟩ := hard_sources hm
  obtain ⟨E,hE,hg⟩ := full_test (full_minimum A hm hd ht).1
    (class_sources hA ha true) (class_sources hA ha false) (sep_sufficient ht hj)
  have hp := hd.1
  have h : 1 < fullCount A m δ τ * taylorE δ m := by linarith [slit_tv hm hp hE ha]
  rw [taylorE,← mul_div_assoc,lt_div_iff₀ (by positivity),one_mul] at h
  exact (div_lt_iff₀ (by positivity : 0 < (2*δ)^m)).mpr h

theorem class_chi (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    {a b : Source} (ha : a ∈ A) (hb : b ∈ A)
    (hg : 16 * τ^2 < sqDist (slitBeta m a) (slitBeta m b))
    (hp : ∀ x, 0 < lineImage δ b x)
    (hi : Integrable (fun x => (lineImage δ a x-lineImage δ b x)^2/lineImage δ b x)) :
    log 2 < classCount A m δ τ * chiInt (lineImage δ a) (lineImage δ b) := by
  exact density_necessary (a:=(⟨a,ha⟩ : A)) (b:=(⟨b,hb⟩ : A))
    (β:=fun a : A => slitBeta m a.val) (P:=fun a => lineImage δ a.val)
    hg (line_density (line_transfer δ) _) (line_density (line_transfer δ) _) hp hi
    (class_minimum A hm hd ht).1

theorem class_explicit (hA : densityClass ⊆ A) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    dLower δ m < classCount A m δ τ ∧ classCount A m δ τ ≤ dUpper δ τ m := by
  refine ⟨?_,(class_le_line A hm hd ht).trans (camera_explicit hm hd ht).2⟩
  obtain ⟨a,he,ha,j,_,hj⟩ := hard_sources hm
  have hp := hd.1
  obtain ⟨hi,hc⟩ := tilted_chi hd hm (line_transfer δ) (line_power hm hd)
  rw [← ha δ true,← ha δ false] at hi hc
  have hpos (x : ℝ) : 0 < lineImage δ (a false) x := by
    rw [ha]
    exact lt_of_lt_of_le (by positivity) (camera_floor hd m false x)
  have hχ := class_chi hm hd ht (class_sources hA he true) (class_sources hA he false)
    (sep_sufficient ht hj) hpos hi
  have h' := hχ.trans_le (mul_le_mul_of_nonneg_left hc (Nat.cast_nonneg (classCount A m δ τ)))
  have he : 0 < taylorE δ m := by unfold taylorE; positivity
  have heq : dLower δ m = log 2 /
      (576 / 25 * (1 + (m+1:ℝ)^2/4) * taylorE δ m ^ 2 / δ^2) := by
    rw [dLower,taylorE,Nat.mul_comm 2 m,pow_mul]
    field_simp
  rw [heq]
  exact (div_lt_iff₀ (by positivity)).mpr h'

end Img.Proofs
