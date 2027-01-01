import ImgProofs.MomentBounds

noncomputable section
namespace Img.Proofs
open Real
variable {a b c t C : ℝ} {M : Moments}

def raySign (i l : ℕ) : ℝ := (-1)^((l-i)/2)
def xProduct (M : Moments) (c : ℝ) (i j l : ℕ) :=
  raySign i l * scaledX M c i l * scaledX rawCheb c j l
def fourierK (M : Moments) (c : ℝ) (i j : ℕ) := ∑' l, xProduct M c i j l

structure KernelEnvelope (K : Moments) (a b : ℝ) : Prop where
  parity : ∀ i j : ℕ, i%2 ≠ j%2 → K i j = 0
  diag : ∀ i, |K i i - 1| ≤ a*b/(1-a*b)
  up : ∀ i r, |K i (i+2*r)| ≤ a^r/(1-a*b)
  down : ∀ j r, |K (j+2*r) j| ≤ b^r/(1-a*b)

structure StepBounds (M : Moments) (c a b : ℝ) : Prop where
  pos : 0 < c
  apos : 0 < a
  bpos : 0 < b
  small : a*b < 1
  rows : ∃ s, MomentRows M s
  left : ∀ i r, |scaledX M c i (i+2*r)| ≤ a^r
  right : ∀ i r, |scaledX rawCheb c i (i+2*r)| ≤ b^r

theorem leg_bounds (hd : Width c) : StepBounds rawLeg c (1/16) (1/11) :=
  ⟨hd.1,by norm_num,by norm_num,by norm_num,⟨1,raw_leg_rows⟩,
    x_bound raw_leg_rows hd.1 (by norm_num) (leg_step hd),
    x_bound raw_cheb_rows hd.1 (by norm_num) (cheb_step hd.1.le (by linarith [hd.2]))⟩

theorem cheb_bounds (hc : 0 < c) (hw : c ≤ 1/2) : StepBounds rawCheb c (2/11) (2/11) := by
  have h := x_bound raw_cheb_rows hc (show (0:ℝ) ≤ 2/11 by norm_num)
    (cheb_step hc.le (by linarith))
  exact ⟨hc,by norm_num,by norm_num,by norm_num,⟨0,raw_cheb_rows⟩,h,h⟩

theorem geom_dom {f : ℕ → ℝ} (ht : 0 ≤ t) (hu : t < 1)
    (hf : ∀ n, |f n| ≤ C*t^n) :
    Summable f ∧ |∑' n, f n| ≤ C/(1-t) := by
  have hg := (hasSum_geometric_of_lt_one ht hu).mul_left C
  have hb (n) : ‖f n‖ ≤ C*t^n := by rw [Real.norm_eq_abs]; exact hf n
  have hs := Summable.of_norm_bounded hg.summable hb
  refine ⟨hs,?_⟩
  rw [div_eq_mul_inv,← Real.norm_eq_abs,← hg.tsum_eq]
  exact (norm_tsum_le_tsum_norm hs.norm).trans (hs.norm.tsum_le_tsum hb hg.summable)

theorem StepBounds.support (H : StepBounds M c a b) {i j l : ℕ}
    (h : xProduct M c i j l ≠ 0) : i%2=j%2 ∧ ∃ n, max i j+2*n=l := by
  obtain ⟨s,hs⟩ := H.rows
  have hi := x_support (c:=c) (i:=i) (l:=l) hs (by intro he; simp [xProduct,he] at h)
  have hj := x_support (c:=c) (i:=j) (l:=l) raw_cheb_rows
    (by intro he; simp [xProduct,he] at h)
  exact ⟨by omega,⟨(l-max i j)/2,by omega⟩⟩

theorem StepBounds.series (H : StepBounds M c a b) (i j : ℕ) :
    Summable (xProduct M c i j) ∧
    fourierK M c i j = ∑' n, xProduct M c i j (max i j+2*n) ∧
    |fourierK M c i j| ≤ (a^((j-i)/2)*b^((i-j)/2))/(1-a*b) := by
  let g (n : ℕ) := max i j + 2*n
  have hinj : Function.Injective g := by intro p q; unfold g; omega
  have hout (x) (hx : x ∉ Set.range g) : xProduct M c i j x = 0 :=
    by_contra fun h => hx (H.support h).2
  have := H.apos
  have := H.bpos
  have hb (n) : |(xProduct M c i j ∘ g) n| ≤
      (a^((j-i)/2)*b^((i-j)/2))*(a*b)^n := by
    by_cases h : xProduct M c i j (g n) = 0
    · rw [Function.comp_apply,h,abs_zero]; positivity
    have hp := (H.support h).1
    have hu := H.left i ((j-i)/2+n)
    have hv := H.right j ((i-j)/2+n)
    rw [show i+2*((j-i)/2+n)=g n by unfold g; omega,pow_add] at hu
    rw [show j+2*((i-j)/2+n)=g n by unfold g; omega,pow_add] at hv
    simp only [Function.comp_apply,xProduct,raySign,abs_mul,abs_pow,abs_neg,abs_one,one_pow,
      one_mul,mul_pow]
    exact (mul_le_mul hu hv (abs_nonneg _) (by positivity)).trans_eq (by ring)
  obtain ⟨hs,hr⟩ := geom_dom (by positivity) H.small hb
  have he := ((hinj.hasSum_iff hout).mp hs.hasSum).tsum_eq
  exact ⟨(hinj.summable_iff hout).mp hs,he,by rw [fourierK,he]; exact hr⟩

theorem StepBounds.envelope (H : StepBounds M c a b) : KernelEnvelope (fourierK M c) a b := by
  have := H.apos
  have := H.bpos
  constructor
  · intro i j h
    have he (l) : xProduct M c i j l = 0 := by_contra fun hn => h (H.support hn).1
    simp [fourierK,he]
  · intro i
    obtain ⟨s,hs⟩ := H.rows
    let g (n : ℕ) := xProduct M c i i (i+2*n)
    have he : g 0 = 1 := by
      simp [g,xProduct,x_diag hs H.pos,x_diag raw_cheb_rows H.pos,raySign]
    have hb (n : ℕ) : |g n| ≤ (a*b)^n := by
      simp only [g,xProduct,raySign,abs_mul,abs_pow,abs_neg,abs_one,one_pow,one_mul,mul_pow]
      exact mul_le_mul (H.left _ _) (H.right _ _) (abs_nonneg _) (by positivity)
    have hg : Summable g := (H.series i i).1.comp_injective
      (i:=fun n : ℕ => i+2*n) (by intro p q h; dsimp at h; omega)
    rw [(H.series i i).2.1,max_self]
    change |(∑' n, g n)-1| ≤ _
    rw [hg.tsum_eq_zero_add,he,add_sub_cancel_left]
    apply (geom_dom (by positivity) H.small ?_).2
    intro n
    simpa [pow_succ',mul_comm] using hb (n+1)
  · intro i r
    simpa [Nat.add_sub_cancel_left,show i-(i+2*r)=0 by omega] using (H.series i (i+2*r)).2.2
  · intro j r
    simpa [Nat.add_sub_cancel_left,show j-(j+2*r)=0 by omega] using (H.series (j+2*r) j).2.2

end Img.Proofs
