import Mathlib

/- Deterministic estimates for (U12) in arbitrary finite dimension. -/
open Matrix Finset
open scoped ComplexConjugate Matrix ComplexOrder
namespace MatrixMoment
noncomputable section
set_option maxHeartbeats 3000000
abbrev Mat (n : ℕ) := Matrix (Fin n) (Fin n) ℂ
variable {n : ℕ}
def D (x : Fin n → ℝ) := diagonal fun i => (x i : ℂ)

lemma D_pow (x : Fin n → ℝ) (k : ℕ) : D x ^ k = D fun i => x i ^ k := by
  simp [D,diagonal_pow,funext_iff]

lemma diag_rotate {H : Mat n} (h : H.IsHermitian) :
    ∃ U : Mat n, Uᴴ*U=1 ∧ U*Uᴴ=1 ∧ Uᴴ*H*U = D h.eigenvalues := by
  let U : Mat n := h.eigenvectorUnitary.val
  have hu : U * Uᴴ = 1 := (mem_unitaryGroup_iff.mp h.eigenvectorUnitary.property)
  refine ⟨U,mul_eq_one_comm.mp hu,hu,?_⟩
  simpa [Unitary.conjStarAlgAut_apply,Matrix.star_eq_conjTranspose,D,U,Function.comp_def] using h.conjStarAlgAut_star_eigenvectorUnitary

lemma rot_trace (A U : Mat n) (hu : U*Uᴴ=1) : (Uᴴ*A*U).trace = A.trace := by
  rw [trace_mul_comm,←mul_assoc,hu,one_mul]

lemma rot_mul (A B U : Mat n) (hu : U*Uᴴ=1) :
    Uᴴ*(A*B)*U = Uᴴ*A*U*(Uᴴ*B*U) := by
  simp only [←mul_assoc]
  rw [mul_assoc (Uᴴ*A) U Uᴴ,hu,mul_one]

lemma rot_pow (A U : Mat n) (hu : U*Uᴴ=1) (p : ℕ) :
    Uᴴ*A^p*U = (Uᴴ*A*U)^p := by
  induction p with
  | zero => simp [mul_eq_one_comm.mp hu]
  | succ p ih => rw [pow_succ,rot_mul _ _ U hu,ih,pow_succ]

lemma expand (B : Mat n) (x y : Fin n → ℝ) :
    (Bᴴ * D x * B * D y).trace.re =
      ∑ i, ∑ j, ‖B i j‖^2*x i*y j := by
  simp only [Matrix.trace, diag_apply,D,Matrix.mul_diagonal,Complex.re_sum]
  rw [sum_comm (f:=fun i j => ‖B i j‖^2*x i*y j)]
  apply sum_congr rfl
  intro j _
  rw [Matrix.mul_apply]
  simp only [Matrix.mul_diagonal,Matrix.conjTranspose_apply,Complex.star_def,Finset.sum_mul,Complex.re_sum]
  apply sum_congr rfl
  intro i _
  rw [mul_right_comm (conj (B i j)),Complex.conj_mul']
  rw [←Complex.ofReal_pow,←Complex.ofReal_mul,←Complex.ofReal_mul,Complex.ofReal_re]

lemma sym_power (a b : ℝ) (l k s : ℕ) (hl : l+k=2*s) :
    a^l*b^k+b^l*a^k ≤ a^(2*s)+b^(2*s) := by
  have e (a : ℝ) : |a|^l * |a|^k = a^(2*s) := by
    rw [← pow_add,hl,pow_mul,pow_mul,sq_abs]
  have h : |a|^l*|b|^k+|b|^l*|a|^k ≤ |a|^l*|a|^k+|b|^l*|b|^k := by
    rcases le_total |a| |b| with h|h
    · nlinarith only [mul_nonneg (sub_nonneg.mpr (pow_le_pow_left₀ (abs_nonneg _) h l))
        (sub_nonneg.mpr (pow_le_pow_left₀ (abs_nonneg _) h k))]
    · nlinarith only [mul_nonneg (sub_nonneg.mpr (pow_le_pow_left₀ (abs_nonneg _) h l))
        (sub_nonneg.mpr (pow_le_pow_left₀ (abs_nonneg _) h k))]
  rw [e,e] at h
  refine le_trans ?_ h
  simpa only [abs_mul,abs_pow] using add_le_add (le_abs_self (a^l*b^k)) (le_abs_self (b^l*a^k))

lemma scalar_young (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (s : ℕ) :
    (s+1:ℝ)*a*b^s ≤ a^(s+1)+(s:ℝ)*b^(s+1) := by
  rcases hb.eq_or_lt with h|h
  · subst b
    cases s with
    | zero => simp
    | succ n => simp; positivity
  have h1 := one_add_mul_le_pow (show -2 ≤ a/b-1 by
    linarith only [div_nonneg ha hb]) (s+1)
  rw [add_sub_cancel,div_pow] at h1
  push_cast at h1
  have hp := (le_div_iff₀ (pow_pos h (s+1))).mp h1
  have e : (1 + ((s:ℝ)+1)*(a/b-1))*b^(s+1) = (s+1:ℝ)*a*b^s - s*b^(s+1) := by
    rw [pow_succ]; field_simp; ring
  rw [e] at hp
  linarith


lemma expand_pow (B : Mat n) (x : Fin n → ℝ) (l k : ℕ) :
    (Bᴴ * D x ^ l * B * D x ^ k).trace.re =
      ∑ i, ∑ j, ‖B i j‖^2*x i ^ l*x j ^ k := by rw [D_pow,D_pow,expand]

lemma diag_compare {B : Mat n} (hB : B.IsHermitian) (x : Fin n → ℝ)
    (l k s : ℕ) (hl : l+k=2*s) :
    (B*D x^l*B*D x^k).trace.re ≤ (B^2*D x^(2*s)).trace.re := by
  have h (l k : ℕ) : (B * D x ^ l * B * D x ^ k).trace.re =
      ∑ i, ∑ j, ‖B i j‖^2*x i ^ l*x j ^ k := by
    simpa only [hB.eq] using expand_pow B x l k
  have he (l k : ℕ) : (B*D x^l*B*D x^k).trace = (B*D x^k*B*D x^l).trace := by
    rw [mul_assoc (B*_),mul_assoc (B*D x^k),trace_mul_comm]
  have hc : (B*D x^l*B*D x^k).trace.re + (B*D x^k*B*D x^l).trace.re ≤
      (B*D x^(2*s)*B*D x^0).trace.re + (B*D x^0*B*D x^(2*s)).trace.re := by
    simp only [h, ← Finset.sum_add_distrib]
    refine sum_le_sum fun i _ => sum_le_sum fun j _ => ?_
    convert mul_le_mul_of_nonneg_left (sym_power (x i) (x j) l k s hl) (sq_nonneg ‖B i j‖) using 1 <;> ring
  rw [he k l,he (2*s),pow_zero,mul_one] at hc
  rw [sq]
  linarith only [hc]

theorem compare {A H : Mat n} (ha : A.IsHermitian) (hh : H.IsHermitian)
    {l k s : ℕ} (hl : l+k=2*s) :
    (A*H^l*A*H^k).trace.re ≤ (A^2*H^(2*s)).trace.re := by
  obtain ⟨U,hu,hu',hx⟩ := diag_rotate hh
  have hb : (Uᴴ * A * U).IsHermitian := by
    unfold Matrix.IsHermitian
    rw [conjTranspose_mul,conjTranspose_mul,ha.eq,conjTranspose_conjTranspose,
      mul_assoc]
  rw [←rot_trace (A*H^l*A*H^k) U hu',←rot_trace (A^2*H^(2*s)) U hu']
  simp only [rot_mul _ _ U hu',rot_pow _ U hu',hx]
  exact diag_compare hb _ l k s hl


lemma unitary_young (B : Mat n) (hb : Bᴴ*B=1) (hb' : B*Bᴴ=1)
    (x y : Fin n → ℝ) (hx : ∀ i, 0 ≤ x i) (r : ℝ) (hr : 0 ≤ r) (s : ℕ) :
    (s+1:ℝ)*r*(Bᴴ * D x * B * D y ^ (2*s)).trace.re ≤
      r^(s+1)*(D x^(s+1)).trace.re+(s:ℝ)*(D y^(2*(s+1))).trace.re := by
  have hD : (Bᴴ * D x ^ (s+1) * B * D y ^ 0).trace = (D x ^ (s+1)).trace := by
    rw [pow_zero,mul_one,rot_trace _ _ hb']
  have hE : (Bᴴ * D x ^ 0 * B * D y ^ (2*(s+1))).trace = (D y^(2*(s+1))).trace := by
    rw [pow_zero,mul_one,hb,one_mul]
  rw [←hD,←hE]
  rw [D_pow x (s+1),D_pow y (2*(s+1)),D_pow x 0,D_pow y 0,D_pow y (2*s)]
  simp only [expand,Finset.mul_sum,←Finset.sum_add_distrib]
  refine sum_le_sum fun i _ => sum_le_sum fun j _ => ?_
  have h := mul_le_mul_of_nonneg_left
    (scalar_young (r*x i) ((y j)^2) (mul_nonneg hr (hx i)) (sq_nonneg _) s)
    (sq_nonneg ‖B i j‖)
  convert h using 1 <;> rw [pow_mul] <;> ring

theorem young {M H : Mat n} (hm : M.PosSemidef) (hh : H.IsHermitian)
    (r : ℝ) (hr : 0 ≤ r) (s : ℕ) :
    (s+1:ℝ)*r*(M*H^(2*s)).trace.re ≤
    r^(s+1)*(M^(s+1)).trace.re+(s:ℝ)*(H^(2*(s+1))).trace.re := by
  obtain ⟨U,hu,hu',hx⟩ := diag_rotate hm.isHermitian
  obtain ⟨V,hv,hv',hy⟩ := diag_rotate hh
  have hb : (Uᴴ*V)ᴴ*(Uᴴ*V)=1 := by
    rw [conjTranspose_mul,conjTranspose_conjTranspose,←mul_assoc,mul_assoc Vᴴ U,hu',mul_one,hv]
  have hb' : (Uᴴ*V)*(Uᴴ*V)ᴴ=1 := by
    rw [conjTranspose_mul,conjTranspose_conjTranspose,←mul_assoc,mul_assoc Uᴴ V,hv',mul_one,hu]
  have hm' : Vᴴ*M*V=(Uᴴ*V)ᴴ*D hm.isHermitian.eigenvalues*(Uᴴ*V) := by
    rw [←hx,conjTranspose_mul,conjTranspose_conjTranspose]
    simp only [← mul_assoc]
    rw [mul_assoc Vᴴ U,hu',mul_one,mul_assoc (Vᴴ*M) U,hu',mul_one]
  rw [←rot_trace (M*H^(2*s)) V hv',rot_mul _ _ V hv',hm',rot_pow _ V hv',hy,
    ←rot_trace (M^(s+1)) U hu',rot_pow _ U hu',hx,
    ←rot_trace (H^(2*(s+1))) V hv',rot_pow _ V hv',hy]
  exact unitary_young _ hb hb' _ _ hm.eigenvalues_nonneg _ hr s


variable {d : ℕ}
def cov (A : Fin d → Mat n) : Mat n := ∑ i, (A i)^2
def diffRow (a H : Mat n) (k : ℕ) : ℝ :=
  ∑ l ∈ Finset.range k, (a * H^l * a * H^(k-1-l)).trace.re

theorem contraction_sum (A : Fin d → Mat n) (ha : ∀ i, (A i).IsHermitian)
    {H : Mat n} (hh : H.IsHermitian) (s : ℕ) :
    (s+1:ℝ) * (∑ i, diffRow (A i) H (2*s+1)) ≤
      ((2:ℝ)*s+1)^(s+1)*((cov A)^(s+1)).trace.re+
        (s:ℝ)*(H^(2*(s+1))).trace.re := by
  have hm : (cov A).PosSemidef := by
    apply Matrix.posSemidef_sum
    intro i _
    rw [sq,←(ha i).eq] -- identify the square
    simpa [(ha i).eq] using Matrix.posSemidef_conjTranspose_mul_self (A i)
  refine le_trans ?_ (young hm hh (2*s+1) (by positivity) s)
  rw [mul_assoc]
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  simp only [cov, Finset.sum_mul, Matrix.trace_sum, Complex.re_sum, Finset.mul_sum]
  refine sum_le_sum fun i _ => ?_
  have h : diffRow (A i) H (2*s+1) ≤
      ∑ _l ∈ Finset.range (2*s+1), ((A i)^2 * H^(2*s)).trace.re := by
    apply sum_le_sum
    intro k hk
    apply compare (ha i) hh
    have := Finset.mem_range.mp hk
    omega
  simpa [nsmul_eq_mul] using h

end
end MatrixMoment
#print axioms MatrixMoment.compare
#print axioms MatrixMoment.young
#print axioms MatrixMoment.contraction_sum

