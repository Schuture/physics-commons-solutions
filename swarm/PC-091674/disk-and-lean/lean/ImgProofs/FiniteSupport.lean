import ImgDefs.Basic
import Mathlib.Analysis.LocallyConvex.Separation
import Mathlib.Analysis.Convex.Topology
import Mathlib.Analysis.Normed.Module.FiniteDimension

noncomputable section
namespace Img.Proofs
open Set Metric
variable {n : ℕ} {I E : Type} [Nonempty I]

theorem coord_split_linear (f : Vec n →ₗ[ℝ] ℝ) (x : Vec n) :
    f x = ∑ i, x i * f (Pi.single i 1) := by
  have he : x = ∑ i, x i • (Pi.single i (1:ℝ) : Vec n) := by
    ext j
    simp [Finset.sum_apply,Pi.single_apply]
  conv_lhs => rw [he]
  simp only [map_sum,map_smul,smul_eq_mul]

theorem finite_domination (G : I → Vec n →ₗ[ℝ] ℝ) (L : Vec n →ₗ[ℝ] ℝ)
    (h : ∀ x, x ≠ 0 → ∃ i, L x < G i x) :
    ∃ s : Finset I, ∀ x, ∃ i ∈ s, L x ≤ G i x := by
  classical
  let U (i) := {x | L x < G i x}
  have ho (i) : IsOpen (U i) := isOpen_lt L.continuous_of_finiteDimensional
    (G i).continuous_of_finiteDimensional
  have hs : sphere (0:Vec n) 1 ⊆ ⋃ i, U i := by
    intro x hx
    rw [mem_sphere_zero_iff_norm] at hx
    exact mem_iUnion.mpr (h x (by intro he; simp [he] at hx))
  obtain ⟨s,he⟩ := (isCompact_sphere _ _).elim_finite_subcover U ho hs
  obtain ⟨j⟩ := (inferInstance : Nonempty I)
  refine ⟨insert j s,fun x => ?_⟩
  by_cases hx : x = 0
  · exact ⟨j,Finset.mem_insert_self _ _,by simp [hx]⟩
  have hp := norm_pos_iff.mpr hx
  have hu : ‖x‖⁻¹ • x ∈ sphere (0:Vec n) 1 := by
    rw [mem_sphere_zero_iff_norm,norm_smul,Real.norm_eq_abs,abs_of_pos (by positivity),
      inv_mul_cancel₀ hp.ne']
  obtain ⟨i,hi,hg⟩ := mem_iUnion₂.mp (he hu)
  change L (‖x‖⁻¹ • x) < G i (‖x‖⁻¹ • x) at hg
  rw [map_smul,map_smul,smul_eq_mul,smul_eq_mul] at hg
  exact ⟨i,Finset.mem_insert_of_mem hi,(lt_of_mul_lt_mul_left hg (by positivity)).le⟩

theorem finite_separation (G : I → Vec n →ₗ[ℝ] ℝ) (L : Vec n →ₗ[ℝ] ℝ)
    (h : ∀ x, x ≠ 0 → ∃ i, L x < G i x) :
    ∃ (J : Type) (_ : Fintype J) (w : J → ℝ) (a : J → I),
      IsLaw w ∧ ∀ x, L x = ∑ j, w j * G (a j) x := by
  classical
  obtain ⟨s,hs⟩ := finite_domination G L h
  let v (f : Vec n →ₗ[ℝ] ℝ) : Vec n := fun i => f (Pi.single i 1)
  let T : Set (Vec n) := (fun i => v (G i)) '' (s : Set I)
  have ht : T.Finite := s.finite_toSet.image _
  have hl : v L ∈ convexHull ℝ T := by
    by_contra hn
    obtain ⟨f,u,hf,hu⟩ := geometric_hahn_banach_closed_point
      (convex_convexHull ℝ T) (ht.isCompact_convexHull ℝ).isClosed hn
    let x : Vec n := fun i => f (Pi.single i 1)
    have he (g : Vec n →ₗ[ℝ] ℝ) : f (v g) = g x := by
      rw [← ContinuousLinearMap.coe_coe,coord_split_linear,coord_split_linear g]
      exact Finset.sum_congr rfl (fun _ _ => mul_comm _ _)
    obtain ⟨i,hi,hg⟩ := hs x
    have hh := hf (v (G i)) (subset_convexHull ℝ T ⟨i,hi,rfl⟩)
    rw [he] at hh hu
    linarith
  obtain ⟨J,hJ,w,z,hw,hw',hz,he⟩ := mem_convexHull_iff_exists_fintype.mp hl
  choose a _ ha using hz
  have h1 (i) : L (Pi.single i 1) = ∑ j, w j * G (a j) (Pi.single i 1) := by
    have hx := congrFun he.symm i
    simpa only [Finset.sum_apply,Pi.smul_apply,smul_eq_mul,← ha,v] using hx
  refine ⟨J,hJ,w,a,⟨hw,hw'⟩,fun x => ?_⟩
  rw [coord_split_linear L x]
  simp only [h1,Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  rw [coord_split_linear (G (a j)) x,Finset.mul_sum]
  exact Finset.sum_congr rfl fun _ _ => mul_left_comm _ _ _

end Img.Proofs
