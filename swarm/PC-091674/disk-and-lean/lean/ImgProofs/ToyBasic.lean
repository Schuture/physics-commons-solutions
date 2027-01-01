import ImgDefs.Toy
import ImgProofs.Affinity
import ImgProofs.Sharp

noncomputable section
namespace Img.Proofs
open Toy
variable {m : ℕ} {δ s : ℝ}

theorem coin_law (hs : 0 < s) (hs' : s < 1) (a : Bool) : IsLaw (coin s a) := by
  constructor
  · intro x
    cases a <;> cases x <;> simp [coin, Toy.sign] <;> linarith
  · cases a <;> simp [coin, Toy.sign] <;> ring

theorem coin_ev (s : ℝ) (a : Bool) : ev (coin s a) Toy.sign = s * Toy.sign a := by
  simp [ev, coin, Toy.sign]
  ring

theorem coin_chi (hs : 0 < s) (hs' : s ≤ 1/4) :
    chiSq (coin s true) (coin s false) ≤ 8*s^2 := by
  have h₁ : 0 < 1-s := by linarith
  have h₂ : 0 < 1+s := by linarith
  have h (x : Bool) : (coin s true x - coin s false x)^2 = s^2 := by
    cases x <;> simp [coin, Toy.sign] <;> ring
  have hl (x : Bool) : (1:ℝ)/4 ≤ coin s false x := by
    cases x <;> simp [coin, Toy.sign] <;> linarith
  have hb (x : Bool) : s^2 / coin s false x ≤ 4*s^2 := by
    rw [div_le_iff₀ (by linarith [hl x])]
    nlinarith only [mul_le_mul_of_nonneg_left (hl x) (sq_nonneg s)]
  rw [chiSq, Fintype.sum_bool, h, h]
  linarith [hb true, hb false]

theorem coin_affinity (hs : s < 1) (hs' : 0 < s) :
    (∑ x, Real.sqrt (coin s true x * coin s false x))^2 = 1-s^2 := by
  have h (x : Bool) : coin s true x * coin s false x = (1-s^2)/4 := by
    cases x <;> simp [coin, Toy.sign] <;> ring
  rw [Fintype.sum_bool, h, h, ← two_mul, mul_pow, Real.sq_sqrt (by nlinarith)]
  ring

theorem coin_mix_affinity (hs : s < 1) (hs' : 0 < s) {π : Vec m} (hπ : IsLaw π) :
    (∑ z : Fin m × Bool, Real.sqrt ((π z.1 * coin s true z.2) *
      (π z.1 * coin s false z.2)))^2 = 1-s^2 := by
  have h (i : Fin m) (x : Bool) :
      Real.sqrt ((π i * coin s true x) * (π i * coin s false x)) =
        π i * Real.sqrt (coin s true x * coin s false x) := by
    rw [mul_mul_mul_comm, ← sq, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (hπ.nonneg _)]
  simp only [Fintype.sum_prod_type, h, ← Finset.mul_sum, ← Finset.sum_mul, hπ.mass, one_mul]
  exact coin_affinity hs hs'

theorem toy_last (hm : 0 < m) : ∃ t : Fin m, degree t = m ∧
    ∀ i : Fin m, Toy.last m i = if i = t then 1 else 0 := by
  refine ⟨⟨m-1, by omega⟩, by unfold degree; simp; omega, ?_⟩
  intro i
  unfold Toy.last degree
  split_ifs <;> first | rfl | exfalso; simp_all [Fin.ext_iff]; omega

theorem toy_gap (hm : 0 < m) : sqDist (beta m true) (beta m false) = 1 := by
  obtain ⟨t,_,ht⟩ := toy_last hm
  rw [sqDist, Finset.sum_eq_single t]
  · norm_num [beta, ht, Toy.sign]
  · intro j _ hj
    simp [beta, ht, hj]
  · simp

theorem toy_gram (hm : 0 < m) (hd : Width δ) :
    ∃ g : GramData m δ 8, g.r = (m:ℝ) := by
  obtain ⟨t,ht,h⟩ := toy_last hm
  have he (x : Vec m) : ((m:ℝ) * x t)^2 ≤ quad (G m) x := by
    have hid : quad (G m) x = ∑ i, ((m:ℝ) * x i)^2 := by
      simp only [quad, G, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ,
        ite_true]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [hid]
    exact Finset.single_le_sum (f := fun i => ((m:ℝ) * x i)^2)
      (fun i _ => sq_nonneg _) (Finset.mem_univ t)
  have hl (x : Vec m) : ((m:ℝ) * x t)^2 ≤ 8^2 * quad (G m) x := by
    linarith [he x, sq_nonneg ((m:ℝ) * x t)]
  have hdiag : G m t t = (m:ℝ)^2 := by simp [G]
  have hu : G m t t ≤ (8 * (m:ℝ))^2 / δ := by
    rw [hdiag, le_div_iff₀ hd.1]
    nlinarith [mul_le_mul_of_nonneg_left hd.2 (sq_nonneg (m:ℝ))]
  refine ⟨⟨G m,t,ht,hl,hu⟩, ?_⟩
  change radius (G m) t = (m:ℝ)
  have hmin : IsLeast (energies (G m) t) ((m:ℝ)^2) := by
    refine ⟨hdiag ▸ gram_unit (G m) t, ?_⟩
    rintro y ⟨x,hx,rfl⟩
    simpa [hx] using he x
  rw [radius, hmin.csInf_eq, Real.sqrt_sq (Nat.cast_nonneg _)]

theorem toy_qsmall (hm : 0 < m) (hd : Width δ) : qScale δ m < 1 := by
  have h : 0 < halfUp m := by unfold halfUp; omega
  unfold qScale
  obtain ⟨j,hj⟩ := Nat.exists_eq_succ_of_ne_zero h.ne'
  rw [hj]
  apply (scale_drop hd.1 j).trans_lt
  have ha := scale_le_one hd.1 (by linarith [hd.2]) j
  nlinarith [hd.1, hd.2]

theorem toy_dpos (hm : 0 < m) (hd : Width δ) : 0 < camAmp m δ :=
  mul_pos (by positivity) (S_pos hd m)

theorem toy_dsmall (hd : Width δ) (m : ℕ) : camAmp m δ ≤ 1/4 :=
  (mS_le hd m).trans hd.2

theorem toy_w (i : Fin m) : len (w m i) = 1 := by
  simp [len, lenSq, w, ite_pow]

theorem toy_mom (hm : 0 < m) (hd : Width δ) (a : Bool) (i : Fin m) :
    ev (setting m δ a i) (fun x => obs m δ i x ^ 2) ≤
      8 / (qScale δ m * scale δ (mode i)) := by
  apply ev_bound (coin_law (q_pos hd m) (toy_qsmall hm hd) a)
  intro x
  have hq := q_pos hd m
  have hs := scale_pos hd.1 (mode i)
  by_cases hi : degree i = m
  · have he : scale δ (mode i) = qScale δ m := by rw [mode, hi]; rfl
    rw [he, obs, Toy.last, ite_eq_left hi, one_mul, div_pow]
    have h : Toy.sign x ^ 2 = 1 := by cases x <;> norm_num [Toy.sign]
    rw [h]
    field_simp
    norm_num
  · rw [obs, Toy.last, ite_eq_right hi, zero_mul, zero_pow (by decide)]
    positivity

end Img.Proofs
