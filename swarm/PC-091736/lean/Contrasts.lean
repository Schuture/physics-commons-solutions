import Mathlib.Tactic

/- Finite identities used for the photon group construction and exclusions.
   All identities are exact. The grid algebra can be the functions on a finite set.
   No probability or asymptotic assertions are formalized in this file. -/

namespace ArrayContrast

def cut (p : ℕ) := (p+2)/3
def mid (p : ℕ) := (2*p+2)/3

section Algebra
variable {A : Type*} [CommRing A]

theorem pairWeight (x y t xLo xHi yLo yHi : A)
    (hx : x = xLo*xHi) (hy : y = yLo*yHi) :
    (1+t)*x = xHi*(xLo+t*yLo) - t*yLo*(xHi+t*yHi) + t*(x+t*y) := by
  rw [hx,hy]
  ring

theorem thirdSlot (x y : A) :
    x^2 = 2*(x+y)*x - (x+y)^2 + y^2 := by ring

theorem dilations (a b c d : A) :
    let f := fun t : A => a + b*t + c*t^2 + d*t^3
    4 * f 1 - 6 * f 2 + 4 * f 3 - f 4 = a := by
  dsimp
  ring

/-- With coefficients (1,-1,0) the contrast factors into two pieces. -/
theorem factor (x y z l r s : A) :
    ((x-l)*r*s + l*(y-r)*(z-s)) - ((y-r)*l*s + r*(x-l)*(z-s)) =
      (x*r-y*l)*(2*s-z) := by ring

end Algebra

theorem rough_minimum (k : ℕ) (hk : 0 < k) :
    8 * (k/2) ≤ 3 * k ↔ k = 1 ∨ k = 3 := by omega

theorem diffusion (k : ℕ) : 2 * (k/2) ≤ k := by omega

/-- These are exactly the interpolation and duality hypotheses used below. -/
structure Grid (K A : Type*) [Field K] [CommRing A] [Algebra K A] (p : ℕ) where
  u : A
  L : A →ₗ[K] A
  w : A →ₗ[K] K
  pos : 0 < p
  low : ∀ x, ∃ c : ℕ → K, L x = ∑ i ∈ Finset.range (cut p), c i • u^i
  power : ∀ i, i ≤ p → L (u^i) = if i < cut p then u^i else 0
  vanish : ∀ i, i < p → w (u^i) = 0
  norm : w (u^p) = 1

namespace Grid
variable {K A : Type*} [Field K] [CommRing A] [Algebra K A] {p : ℕ}
variable (G : Grid K A p)

/-- Realized pointwise in the station function ring. -/
def form (x y z : A) : A := (x * G.L y - y * G.L x) * (2 * G.L z - z)

lemma low_one (x : A) (a : ℕ) (ha : a + cut p ≤ p) :
    G.w (G.u^a * G.L x) = 0 := by
  obtain ⟨c,hc⟩ := G.low x
  rw [hc, Finset.mul_sum, map_sum]
  apply Finset.sum_eq_zero
  intro i hi
  have := Finset.mem_range.mp hi
  rw [mul_smul_comm, ← pow_add, map_smul, G.vanish _ (by omega), smul_zero]

lemma low_two (x y : A) (a : ℕ) (ha : a + 2*cut p ≤ p+1) :
    G.w (G.u^a * G.L x * G.L y) = 0 := by
  obtain ⟨c,hc⟩ := G.low x
  rw [hc, Finset.mul_sum, Finset.sum_mul, map_sum]
  apply Finset.sum_eq_zero
  intro i hi
  have := Finset.mem_range.mp hi
  rw [mul_smul_comm, ← pow_add, smul_mul_assoc, map_smul, G.low_one _ _ (by omega), smul_zero]

theorem pure_low (i j k : ℕ) (h : i+j+k < p) :
    G.w (G.form (G.u^i) (G.u^j) (G.u^k)) = 0 := by
  have hw : G.w (G.u^i * G.u^j * G.u^k) = 0 := by
    rw [← pow_add, ← pow_add, G.vanish _ h]
  unfold form
  rw [G.power i (by omega),G.power j (by omega),G.power k (by omega)]
  split_ifs <;> solve
  | convert G.w.map_zero using 2; ring
  | convert hw using 2; ring
  | have hp : G.w (-(G.u^i * G.u^j * G.u^k)) = 0 := by rw [map_neg,hw,neg_zero]
    convert hp using 2; ring

theorem response :
    G.w (G.form (G.u^p) 1 1) = 1 ∧
    G.w (G.form 1 (G.u^p) 1) = -1 ∧ G.w (G.form 1 1 (G.u^p)) = 0 := by
  have hp := G.pos
  have h0 : G.L 1 = 1 := by
    simpa [show 0 < cut p by unfold cut; omega] using G.power 0 (Nat.zero_le p)
  have h1 : G.L (G.u^p) = 0 := by
    rw [G.power p le_rfl,ite_eq_right (by unfold cut; omega)]
  have h2 : (2:A)*1 - 1 = 1 := by ring
  simp only [form,h0,h1,h2]
  simp [G.norm]

def charge (f x y z : A) : A :=
    G.form (f*x) y z + G.form x (f*y) z + G.form x y (f*z)

lemma charge_expand (f x y z : A) :
    G.charge f x y z =
      (x*G.L (f*y) - y*G.L (f*x)) * (2*G.L z-z) +
      (x*G.L y - y*G.L x) * (2*G.L (f*z) + 2*f*(G.L z-z)) := by
  unfold charge form
  ring

lemma one_aux (f : A) (i j k : ℕ) (h : i+j+k < mid p) :
    G.w ((G.u^i * G.L (f*G.u^j) - G.u^j * G.L (f*G.u^i)) * G.u^k) = 0 := by
  have hp := G.pos
  have a := G.low_one (f*G.u^j) (i+k) (by unfold mid at h; unfold cut; omega)
  have b := G.low_one (f*G.u^i) (j+k) (by unfold mid at h; unfold cut; omega)
  rw [pow_add] at a b
  rw [sub_mul, mul_right_comm _ _ (G.u^k), mul_right_comm (G.u^j) _ (G.u^k),map_sub,a,b,sub_zero]

theorem one_charge (f : A) (i j k : ℕ) (h : i+j+k < mid p) :
    G.w (G.charge f (G.u^i) (G.u^j) (G.u^k)) = 0 := by
  have hp := G.pos
  have hm : mid p ≤ p ∧ mid p ≤ 2*cut p := by unfold mid cut; omega
  have aux := G.one_aux f i j k h
  have a := G.low_one (f*G.u^k) (i+j) (by unfold mid at h; unfold cut; omega)
  rw [pow_add] at a
  rw [G.charge_expand,map_add]
  refine (congrArg₂ (· + ·) ?_ ?_).trans (zero_add (0:K))
  · rw [G.power k (by omega)]
    split
    · rw [show 2*G.u^k-G.u^k=G.u^k by ring,aux]
    · rw [mul_zero,zero_sub,mul_neg,map_neg,aux,neg_zero]
  · by_cases hk : k < cut p
    · rw [G.power k (by omega), ite_eq_left hk,sub_self,mul_zero,add_zero]
      have a2 : G.w (G.u^i * G.u^j * (2 * G.L (f * G.u^k))) = 0 := by
        rw [two_mul, mul_add, map_add, a,add_zero]
      rw [G.power i (by omega),G.power j (by omega)]
      split_ifs <;> solve
      | convert G.w.map_zero using 2; ring
      | convert a2 using 2; ring
      | have h2 := congrArg Neg.neg a2
        rw [neg_zero,← map_neg] at h2
        convert h2 using 2; ring
    · rw [G.power i (by omega),G.power j (by omega), ite_eq_left (by omega),ite_eq_left (by omega),
        mul_comm (G.u^i) _,sub_self,zero_mul,map_zero]


/-- The nine ordered insertions, grouping the three same-slot ones. -/
def doubleCharge (f g x y z : A) : A :=
    G.charge (f*g) x y z +
    (G.form (f*x) (g*y) z + G.form (g*x) (f*y) z +
     G.form (f*x) y (g*z) + G.form (g*x) y (f*z) +
     G.form x (f*y) (g*z) + G.form x (g*y) (f*z))

lemma double_expand (f g x y z : A) (hx : G.L x = x) (hy : G.L y = y) (hz : G.L z = z) :
    G.doubleCharge f g x y z = G.charge (f*g) x y z +
       2 * (x*G.L (f*y)*G.L (g*z) - y*G.L (f*x)*G.L (g*z) +
            x*G.L (g*y)*G.L (f*z) - y*G.L (g*x)*G.L (f*z)) := by
  unfold doubleCharge
  congr 1
  unfold form
  rw [hx,hy,hz]
  ring

theorem two_charges (f g : A) (i j k : ℕ) (h : i+j+k < cut p) :
    G.w (G.doubleCharge f g (G.u^i) (G.u^j) (G.u^k)) = 0 := by
  have hp := G.pos
  have hm : cut p ≤ mid p ∧ cut p ≤ p ∧ 3*cut p ≤ p+2 := by unfold mid cut; omega
  have hi : G.L (G.u^i) = G.u^i := by rw [G.power _ (by omega),ite_eq_left (by omega)]
  have hj : G.L (G.u^j) = G.u^j := by rw [G.power _ (by omega),ite_eq_left (by omega)]
  have hk : G.L (G.u^k) = G.u^k := by rw [G.power _ (by omega),ite_eq_left (by omega)]
  rw [G.double_expand _ _ _ _ _ hi hj hk,map_add,G.one_charge _ _ _ _ (by omega),zero_add,
      two_mul,map_add]
  have a := fun r s => G.low_two r s i (by omega)
  have b := fun r s => G.low_two r s j (by omega)
  simp only [map_sub,map_add,a,b,sub_zero,add_zero]

end Grid
end ArrayContrast

#print axioms ArrayContrast.Grid.one_charge
#print axioms ArrayContrast.Grid.two_charges


namespace ArrayContrast.Split
variable {R : Type*} [CommRing R]

theorem cubicCorrection (f p : R) :
    f * (p^2 + p * (p - f) + (p - f)^2) = p^3 - (p - f)^3 := by
  ring

theorem three (a b c : R) :
    a*b = (a*b + b*c + c*a) - c*(a+b+c) + c^2 := by
  ring

/-- The exceptional four-input identity in Section 14, for arbitrary values. -/
theorem four (a b c d e f g h : R) :
    let py := a+b+c+d
    let qy := a+b
    let qz := e+f
    let pz := e+f+g+h
    2*qz*(a^2+b^2) =
        qz*(a^2+b^2+c^2+d^2-py^2+2*py*qy)
      - 2*((e*a+f*b)*qy-(e*a^2+f*b^2))
      + 2*pz*c*d - 2*((g*c+h*d)*(c+d)-(g*c^2+h*d^2)) := by
  dsimp
  ring

/-- The five-input identity after clearing the product of the three witness
    factors. u,v,w are their elementary symmetric polynomials. -/
theorem five (a b u v w : R) :
    let e1 := a+b+u
    let e2 := a*b+(a+b)*u+v
    let e3 := (a+b)*v+a*b*u+w
    let e4 := (a+b)*w+a*b*v
    w*a*b = w*e2-u*e4-v*e3+v*((a+b)*e2-(a^2+b^2)*e1+(a^3+b^3)) := by
  dsimp
  ring

/-- The integer degree of a monomial in the divided difference. -/
theorem uniqueSplit (a b i j : ℕ) (sum : i+j = a+b)
    (low1 : a ≤ i) (low2 : b ≤ j) : i = a ∧ j = b := by omega

/-- Balancing a split minimizes the larger of its two degrees. -/
theorem balanced (a b k : ℕ) (hk : k = a+b+1) :
    (k+1)/2 ≤ 1 + max a b ∧ (k-1)/2 + k/2 = k - 1 := by omega

end ArrayContrast.Split

#print axioms ArrayContrast.Split.four
#print axioms ArrayContrast.Split.five

