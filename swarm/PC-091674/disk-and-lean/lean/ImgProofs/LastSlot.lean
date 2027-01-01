import ImgProofs.ProgramComparison

noncomputable section
namespace Img.Proofs
open Real
variable {m k : ℕ} {δ z : ℝ} {K : ModeOp (6*m)}

theorem two_steps (hm : 0 < m) (hd : Width δ) :
    bigS δ (m+2) ≤ bigS δ m * (1/m)^2 := by
  have h1 (n : ℕ) (hn : m ≤ n) : bigS δ (n+1) ≤ bigS δ n * (1/m) := by
    rw [S_rec]
    apply mul_le_mul_of_nonneg_left _ (S_pos hd n).le
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    have h : (m:ℝ) ≤ n := by exact_mod_cast hn
    linarith [Nat.cast_nonneg (α:=ℝ) m,mul_le_mul_of_nonneg_right hd.2 (Nat.cast_nonneg (α:=ℝ) m)]
  rw [sq,← mul_assoc]
  exact (h1 (m+1) (by omega)).trans
    (mul_le_mul_of_nonneg_right (h1 m le_rfl) (by positivity))

theorem last_accuracy (hm : 0 < m) (hd : Width δ) (h : feasible m δ K)
    (ho : opNorm K ≤ 10^22 / (qScale δ m * scale δ (m/2))) (u : Point) :
    |signal K δ u.val - arcMean (signal K δ) - chebC m u.val| ≤ 10^32/m := by
  have hp : (0:ℝ) < m := by exact_mod_cast hm
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have he : √((6*m:ℕ)+1:ℝ) ≤ 3 * √(m:ℝ) := by
    rw [sqrt_le_iff,mul_pow,sq_sqrt (by positivity)]
    push_cast
    exact ⟨by positivity,by linarith [show (1:ℝ) ≤ m by exact_mod_cast hm]⟩
  have hs := (two_steps hm hd).trans
    (mul_le_mul_of_nonneg_right (split_root hm hd) (by positivity))
  have hc := S_pos hd (m+2)
  have ha : 0 ≤ opNorm K := norm_nonneg _
  apply (point_moment_bias hm hd h u).trans
  apply (add_le_add (le_refl _) (mul_le_mul (mul_le_mul he ho ha (by positivity))
    (mul_le_mul_of_nonneg_left hs (by norm_num : (0:ℝ) ≤ 840)) (by positivity) (by positivity))).trans
  field_simp
  nlinarith only [sq_sqrt hp.le,hd.2,hp.le,mul_le_mul_of_nonneg_right hd.2 hp.le]

structure NoiseSlot (δ z : ℝ) (i : Fin m) where
  K : ModeOp (6*m)
  symm : K.IsSymmetric
  shot : shotNorm K δ ≤ 10^32 * slitT m δ z * (1/2:ℝ)^gap i
  noise : √z * opNorm K ≤ 10^32 * slitT m δ z * (1/2:ℝ)^gap i
  base : ℝ
  error : ∀ u : Point, |signal K δ u.val - base - chebT (degree i) u.val| ≤
    10^32 / m * (1/2:ℝ)^gap i

theorem shrink_hermitian (δ : ℝ) (K : ModeOp k) {c : ℝ} (hc : 0 ≤ c) (hc' : c ≤ 1) :
    shotNorm ((c:ℂ) • K) δ ≤ shotNorm K δ ∧ opNorm ((c:ℂ) • K) ≤ opNorm K := by
  have hh (v : ModeSpace k) : ‖((c:ℂ) • K) v‖ ≤ ‖K v‖ := by
    rw [LinearMap.smul_apply,norm_smul,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg hc]
    exact mul_le_of_le_one_left (norm_nonneg _) hc'
  constructor
  · apply csSup_le ⟨_,Set.mem_range_self (⟨0,by norm_num⟩ : Point)⟩
    rintro _ ⟨u,rfl⟩
    exact (hh _).trans (shot_bound K δ u)
  exact ContinuousLinearMap.opNorm_le_bound _ (norm_nonneg _) (fun x => (hh x).trans (operator_action K x))

theorem last_slot (hm : 0 < m) (hd : Width δ) (z : ℝ) (i : Fin m) (hi : degree i = m) :
    Nonempty (NoiseSlot δ z i) := by
  obtain ⟨K,h,h1,h2,h3⟩ := program_last hm hd z
  have hc : 0 ≤ 1/√2 := by positivity
  have hc' : 1/√2 ≤ 1 := by rw [div_le_one (by positivity),le_sqrt (by norm_num) (by norm_num)]; norm_num
  obtain ⟨ha,hb⟩ := shrink_hermitian δ K hc hc'
  have hg : (1/2:ℝ)^gap i = 1 := by simp [gap,hi]
  let c := 1/√2
  refine ⟨⟨(c:ℂ) • K,real_symmetric _ h.1,by rw [hg,mul_one]; exact ha.trans h1,
    by rw [hg,mul_one]; exact (mul_le_mul_of_nonneg_left hb (sqrt_nonneg _)).trans h2,
    c * arcMean (signal K δ),fun u => ?_⟩⟩
  have he : signal ((c:ℂ) • K) δ u.val = c * signal K δ u.val := by
    simp only [signal,LinearMap.smul_apply,inner_smul_right,Complex.mul_re,Complex.ofReal_re,
      Complex.ofReal_im,zero_mul,sub_zero]
  have ht : chebT m u.val = c * chebC m u.val := by
    rw [chebC,ite_eq_right hm.ne',← mul_assoc,show c*√2=1 by unfold c; field_simp,one_mul]
  rw [hi,he,ht,← mul_sub,← mul_sub,abs_mul,hg,mul_one,abs_of_nonneg hc]
  exact (mul_le_of_le_one_left (abs_nonneg _) hc').trans (last_accuracy hm hd h h3 u)

end Img.Proofs
