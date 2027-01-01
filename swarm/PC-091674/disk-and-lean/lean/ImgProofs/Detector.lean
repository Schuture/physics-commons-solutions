import ImgDefs.Detector
import ImgProofs.Basic

noncomputable section
namespace Img.Proofs
variable {X Y : Type} [Fintype X] [Fintype Y] {p q : X → ℝ} {η z M : ℝ}

theorem stray_valid (hp : IsLaw p) (hq : IsLaw q) (he : 0 < η) (he' : η ≤ 1)
    (hz : 0 ≤ z) (hz' : z ≤ 1/4) : IsLaw (stray p q η z) := by
  constructor
  · rintro (_|x)
    · exact sub_nonneg.mpr he'
    · have := hp.nonneg x
      have := hq.nonneg x
      have hz1 : 0 ≤ 1-z := by linarith
      unfold stray
      positivity
  · rw [Fintype.sum_option]
    simp only [stray, ← Finset.mul_sum, Finset.sum_add_distrib, hp.mass, hq.mass]
    ring

theorem replace_mean (p q f : X → ℝ) (η z : ℝ) (c : ℝ) :
    ev (stray p q η z) (fun x => (match x with
      | none => 0
      | some y => f y / c)) = η * ((1-z)*ev p f + z*ev q f) / c := by
  rw [ev, Fintype.sum_option, ev, ev]
  simp only [mul_zero,zero_add,stray,div_eq_mul_inv,mul_add,add_mul,
    Finset.mul_sum,Finset.sum_add_distrib,Finset.sum_mul,mul_assoc]

theorem stray_moments (hp : IsLaw p) (hq : IsLaw q) (he : 0 < η) (he' : η ≤ 1)
    (hz : 0 ≤ z) (hz' : z ≤ 1/4) (f : X → ℝ) (hf : ∀ x, |f x| ≤ M) :
    IsLaw (stray p q η z) ∧
    ev (stray p q η z) (corrected f η z) - z * ev q f / (1-z) = ev p f ∧
    ev (stray p q η z) (fun x => corrected f η z x ^ 2) ≤
      2 / η * (ev p (fun x => f x^2) + z * M^2) := by
  have h : 0 < 1-z := by linarith
  refine ⟨stray_valid hp hq he he' hz hz',?_,?_⟩
  · change ev _ (fun x => match x with
      | none => 0
      | some y => f y / (η*(1-z))) - _ = _
    erw [replace_mean p q f η z (η*(1-z))]
    field_simp
    ring
  · have heq : (fun x => corrected f η z x ^ 2) = (fun x => match x with
        | none => 0
        | some y => f y^2 / (η*(1-z))^2) := by
      funext x
      cases x <;> simp [corrected,div_pow]
    rw [heq, replace_mean]
    have hs : 0 ≤ ev p (fun x => f x^2) :=
      Finset.sum_nonneg fun x _ => mul_nonneg (hp.nonneg x) (sq_nonneg _)
    have ht : ev q (fun x => f x^2) ≤ M^2 := ev_bound hq fun x => by
      simpa only [sq_abs] using pow_le_pow_left₀ (abs_nonneg _) (hf x) 2
    have hn : 1 ≤ 2*(1-z)^2 := by nlinarith
    field_simp
    nlinarith only [mul_nonneg hz hs, mul_le_mul_of_nonneg_left ht hz,
      mul_le_mul_of_nonneg_left hn (show 0 ≤ ev p (fun x => f x^2) + z*M^2 by positivity)]

theorem route_ev (p : X → ℝ) (K : X → Y → ℝ) (f : Y → ℝ) :
    ev (route p K) f = ev p (fun x => ev (K x) f) := by
  unfold route ev
  simp only [Finset.sum_mul, Finset.mul_sum, mul_assoc]
  rw [Finset.sum_comm]

theorem route_valid (hp : IsLaw p) {K : X → Y → ℝ} (hK : ∀ x, IsLaw (K x)) :
    IsLaw (route p K) := by
  constructor
  · exact fun y => Finset.sum_nonneg fun x _ => mul_nonneg (hp.nonneg x) ((hK x).nonneg y)
  · unfold route ev
    rw [Finset.sum_comm]
    simp only [← Finset.mul_sum, fun x => (hK x).mass, mul_one, hp.mass]

theorem geometric_power (M : ℝ) (n : ℕ) :
    ∑ y : Levels n, level M y ^ 2 ≤ 8/3 * M^2 := by
  have hs : ∑ i ∈ Finset.range n, (1/4:ℝ)^i ≤ 4/3 := by
    linarith [geom_sum_mul (1/4:ℝ) n, show (0:ℝ) ≤ (1/4:ℝ)^n by positivity]
  rw [Fintype.sum_option, Fintype.sum_prod_type]
  have he (i : Fin n) : ∑ b, level M (some (i,b)) ^ 2 = 2*M^2 * (1/4:ℝ)^i.val := by
    simp only [Fintype.sum_bool, level, Bool.false_eq_true, ↓reduceIte]
    rw [show (1/4:ℝ) = (1/2:ℝ)^2 by norm_num, pow_right_comm (1/2:ℝ) 2]
    ring
  simp only [he, show level (n:=n) M none = 0 by rfl, zero_pow (show (2:ℕ) ≠ 0 by decide), zero_add, ← Finset.mul_sum]
  rw [Fin.sum_univ_eq_sum_range (fun i => (1/4:ℝ)^i)]
  nlinarith only [mul_le_mul_of_nonneg_left hs (sq_nonneg M)]

/-- For each nonzero eigenvalue use its two adjacent levels, with
a common finite depth for all eigenvalues. -/
theorem dyadic_bracket {x : ℝ} (h : 0 < x) (h' : x ≤ M) :
    ∃ j : ℕ, M*(1/2:ℝ)^(j+1) ≤ x ∧ x ≤ M*(1/2:ℝ)^j := by
  have hM := h.trans_le h'
  have hs : ∃ n : ℕ, M * (1/2:ℝ)^n < x := by
    obtain ⟨n,hn⟩ := exists_pow_lt_of_lt_one (div_pos h hM) (by norm_num : (1/2:ℝ)<1)
    exact ⟨n, by rw [mul_comm]; exact (lt_div_iff₀ hM).mp hn⟩
  have he := Nat.find_spec hs
  generalize hN : Nat.find hs = n at he
  cases n with
  | zero => simp at he; linarith
  | succ j =>
    exact ⟨j, he.le, le_of_not_gt (Nat.find_min hs (by omega))⟩

theorem split_levels {n : ℕ} {x : ℝ} (hM : 0 < M)
    (h : ∃ j, j+1 < n ∧ M*(1/2:ℝ)^(j+1) ≤ |x| ∧ |x| ≤ M*(1/2:ℝ)^j) :
    ∃ p : Levels n → ℝ, IsLaw p ∧ ev p (level M) = x ∧
      ev p (fun y => level M y ^ 2) ≤ 4 * x^2 := by
  obtain ⟨j,hj,hl,hu⟩ := h
  let a := M*(1/2:ℝ)^j
  have ha : 0 < a := by unfold a; positivity
  rw [pow_succ, ← mul_assoc] at hl
  have hs : a*(1/2) ≤ |x| := hl
  let t := (2*|x| - a) / a
  have ht : 0 ≤ t := div_nonneg (by linarith) ha.le
  have ht' : t ≤ 1 := (div_le_iff₀ ha).mpr (by change |x| ≤ a at hu; linarith)
  let b := decide (0 ≤ x)
  let u : Levels n := some (⟨j,by omega⟩,b)
  let v : Levels n := some (⟨j+1,hj⟩,b)
  let p : Levels n → ℝ := fun y => (if y = u then t else 0) + (if y = v then 1-t else 0)
  have he (g : Levels n → ℝ) : ev p g = t*g u + (1-t)*g v := by
    simp [ev,p,add_mul,ite_mul,Finset.sum_add_distrib]
  let s : ℝ := if b then 1 else -1
  have eu : level M u = s*a := rfl
  have ev' : level M v = s*(a/2) := by
    simp only [level,v,s,a,pow_succ]
    ring
  refine ⟨p, ⟨?_,?_⟩,?_,?_⟩
  · intro y
    unfold p
    split_ifs <;> linarith
  · simp [p, Finset.sum_add_distrib]
  · rw [he,eu,ev',show t * (s*a) + (1-t)*(s*(a/2)) = s*|x| by unfold t; field_simp; ring]
    by_cases hx : 0 ≤ x
    · simp [s,b,hx,abs_of_nonneg hx]
    · simp [s,b,hx,abs_of_neg (lt_of_not_ge hx)]
  · rw [he,eu,ev', mul_pow s a, mul_pow s (a/2), show s^2 = 1 by unfold s; split <;> norm_num]
    have h1 : a^2 ≤ 4*x^2 := by
      have h2 := pow_le_pow_left₀ (by positivity) hs 2
      rw [sq_abs] at h2
      linarith
    nlinarith only [h1, mul_nonneg (sub_nonneg.mpr ht') (sq_nonneg a)]

theorem point_level (M : ℝ) (n : ℕ) :
    ∃ p : Levels n → ℝ, IsLaw p ∧ ev p (level M) = 0 ∧
      ev p (fun y => level M y ^ 2) ≤ 4 * (0:ℝ)^2 := by
  refine ⟨fun y => if y = none then 1 else 0, ⟨?_,by simp⟩,?_,?_⟩
  · intro y
    split <;> norm_num
  · simp [ev,ite_mul,level]
  · simp [ev,ite_mul,level]

theorem dark_routing (hM : 0 < M) (f : X → ℝ) (hf : ∀ x, |f x| ≤ M) :
    ∃ n : ℕ, ∃ K : X → Levels n → ℝ,
      (∀ x, IsLaw (K x) ∧ ev (K x) (level M) = f x ∧
        ev (K x) (fun y => level M y ^ 2) ≤ 4 * f x^2) ∧
      ∀ p : X → ℝ, IsLaw p → IsLaw (route p K) ∧ ev (route p K) (level M) = ev p f ∧
        ∀ z, 0 ≤ z → detectorPower (route p K) (level M) z ≤
          4*ev p (fun x => f x^2) + (8/3)*z*M^2 := by
  have hex (x : X) : ∃ j, f x ≠ 0 →
      M*(1/2:ℝ)^(j+1) ≤ |f x| ∧ |f x| ≤ M*(1/2:ℝ)^j := by
    by_cases h : f x = 0
    · exact ⟨0,fun hh => False.elim (hh h)⟩
    obtain ⟨j,hj⟩ := dyadic_bracket (abs_pos.mpr h) (hf x)
    exact ⟨j,fun _ => hj⟩
  choose j hj using hex
  let n := Finset.univ.sup j + 2
  have hK (x : X) : ∃ p : Levels n → ℝ, IsLaw p ∧ ev p (level M) = f x ∧
      ev p (fun y => level M y ^ 2) ≤ 4 * f x^2 := by
    by_cases h : f x = 0
    · rw [h]
      exact point_level M n
    have hi : j x ≤ Finset.univ.sup j := Finset.le_sup (Finset.mem_univ x)
    exact split_levels hM ⟨j x, by unfold n; omega,hj x h⟩
  choose K hK using hK
  refine ⟨n,K,hK,fun p hp => ⟨route_valid hp (fun x => (hK x).1),?_,?_⟩⟩
  · simp only [route_ev, fun x => (hK x).2.1]
  · intro z hz
    have he := ev_mono hp (fun x => (hK x).2.2)
    rw [ev_mul] at he
    unfold detectorPower
    simp only [add_mul, Finset.sum_add_distrib, ← Finset.mul_sum]
    change ev (route p K) (fun y => level M y ^ 2) + _ ≤ _
    rw [route_ev]
    exact add_le_add he (by linarith only [mul_le_mul_of_nonneg_left (geometric_power M n) hz])

end Img.Proofs
