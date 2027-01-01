import ImgDefs.Pupil
import ImgProofs.Binomial

noncomputable section
namespace Img.Proofs
open scoped InnerProductSpace ComplexConjugate
open Real
variable {m a r s : ℕ} {h q : ℝ}

theorem grid_index (ha : a ≤ halfUp m) (hr : r ≤ a) :
    (gridIndex m a r).val = halfUp m - a + 2*r := by
  unfold gridIndex
  exact min_eq_left (by omega)

theorem grid_phase (ha : a ≤ halfUp m) (hr : r ≤ a) (x : ℝ) :
    gridPhase (gridIndex m a r) x = phase a r x := by
  rw [gridPhase,phase,grid_index ha hr,Nat.cast_add,Nat.cast_sub ha,freq]
  push_cast
  ring_nf

theorem grid_length (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) :
    gridSize m * (h/2) ≤ 1 := by
  have hk : gridSize m ≤ 3*m := by unfold gridSize halfUp; omega
  have hk' : (gridSize m:ℝ) ≤ 3*m := by exact_mod_cast hk
  nlinarith

theorem grid_norm (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (q u : ℝ) :
    ‖gridState m h q u‖^2 ≤ 1 := by
  rw [PiLp.norm_sq_eq_of_L2]
  apply le_trans (b := ∑ _ : Cell m, h/2)
  · refine Finset.sum_le_sum fun i _ => ?_
    simp only [gridState,WithLp.ofLp_toLp,gridPhase,norm_mul,Complex.norm_exp_ofReal_mul_I,
      mul_one,Complex.norm_real,Real.norm_eq_abs,sq_abs,mul_pow,Real.sq_sqrt (by positivity : 0 ≤ h/2)]
    have h1 := pow_le_pow_left₀ (abs_nonneg _) (abs_sinc_le_one (q*u/2)) 2
    rw [sq_abs,one_pow] at h1
    exact mul_le_of_le_one_right (by positivity) h1
  · simpa only [Finset.sum_const,Finset.card_univ,Cell,Fintype.card_fin,nsmul_eq_mul]
      using grid_length hm hh hmh

theorem grid_cont (m : ℕ) (h q : ℝ) : Continuous (gridState m h q) := by
  apply (PiLp.continuous_toLp 2 (fun _ : Cell m => ℂ)).comp
    (f := fun u j => ↑(Real.sqrt (h/2)*Real.sinc (q*u/2)) * gridPhase j (q*u))
  apply continuous_pi
  intro i
  have hs : Continuous (fun u => sinc (q*u/2)) :=
    continuous_sinc.comp (show Continuous (fun u => q*u/2) by fun_prop)
  unfold gridPhase
  fun_prop

theorem single_norm_sum {d : ℕ} (S : Finset ℕ) (j : ℕ → Fin d)
    (hj : ∀ i ∈ S, ∀ k ∈ S, j i = j k → i = k) (v : ℕ → ℂ) :
    ‖∑ i ∈ S, EuclideanSpace.single (j i) (v i)‖^2 = ∑ i ∈ S, ‖v i‖^2 := by
  apply Complex.ofReal_injective
  have he (x : EuclideanSpace ℂ (Fin d)) : ⟪x,x⟫_ℂ = (↑‖x‖:ℂ)^2 := inner_self_eq_norm_sq_to_K _
  rw [Complex.ofReal_sum,Complex.ofReal_pow,← he,sum_inner]
  refine Finset.sum_congr rfl fun i hi => ?_
  rw [inner_sum,Finset.sum_eq_single_of_mem i hi,EuclideanSpace.inner_single_left,
    EuclideanSpace.single,PiLp.single_eq_same,Complex.conj_mul',Complex.ofReal_pow]
  intro k hk hne
  have hn : j i ≠ j k := fun he => hne (hj i hi k hk he).symm
  rw [EuclideanSpace.inner_single_left,EuclideanSpace.single,PiLp.single_eq_of_ne _ hn,mul_zero]

theorem grid_mode_norm (hh : 0 < h) (q : ℝ) (ha : a ≤ halfUp m) :
    ‖gridMode m h q a‖^2 = 2/h * ∑ r ∈ Finset.range (a+1), ‖coeff q a r‖^2 := by
  have hinj : ∀ i ∈ Finset.range (a+1), ∀ k ∈ Finset.range (a+1),
      gridIndex m a i = gridIndex m a k → i = k := by
    intro i hi k hk he
    have he' := congrArg Fin.val he
    rw [grid_index ha (Nat.le_of_lt_succ (Finset.mem_range.mp hi)),
      grid_index ha (Nat.le_of_lt_succ (Finset.mem_range.mp hk))] at he'
    omega
  rw [gridMode,single_norm_sum _ _ hinj,Finset.mul_sum]
  simp only [norm_mul,Complex.norm_conj,Complex.norm_real,Real.norm_eq_abs,mul_pow,sq_abs,
    Real.sq_sqrt (by positivity : 0 ≤ 2/h)]

theorem grid_overlap (hh : 0 < h) (ha : a ≤ halfUp m) (q u : ℝ) :
    ⟪gridMode m h q a,gridState m h q u⟫_ℂ = ↑(sinc (q*u/2) * warp q u ^ a) := by
  have h1 : sqrt (2/h)*sqrt (h/2) = 1 := by
    rw [← sqrt_mul (by positivity), show 2/h * (h/2) = 1 by field_simp,Real.sqrt_one]
  have h2 := congrArg Complex.ofReal h1
  rw [Complex.ofReal_mul,Complex.ofReal_one] at h2
  rw [gridMode,sum_inner,Complex.ofReal_mul,Complex.ofReal_pow,binomial,Finset.mul_sum]
  refine Finset.sum_congr rfl fun i hi => ?_
  rw [EuclideanSpace.inner_single_left]
  simp only [gridState,WithLp.ofLp_toLp,grid_phase ha (Nat.le_of_lt_succ (Finset.mem_range.mp hi)),
    map_mul,Complex.conj_ofReal,starRingEnd_self_apply,Complex.ofReal_mul]
  linear_combination coeff q a i * (↑(sinc (q*u/2)):ℂ) * phase a i (q*u) * h2

end Img.Proofs
