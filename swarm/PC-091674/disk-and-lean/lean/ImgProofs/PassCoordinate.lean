import ImgProofs.PowerCosine

noncomputable section
namespace Img.Proofs
open Real
variable {δ : ℝ}

theorem triangle_sum {E : Type} [NormedAddCommGroup E] [CompleteSpace E] {f : ℕ → ℕ → E} {C : ℝ}
    (hc : 0 ≤ C) (hs : ∀ i l, l < i → f l i = 0)
    (h : ∀ i l, ‖f l i‖ ≤ C*(1/2:ℝ)^l) :
    Summable (Function.uncurry f) := by
  have ha := (summable_geometric_of_lt_one (by norm_num : (0:ℝ) ≤ 2/3)
    (by norm_num)).mul_left C
  have hb := summable_geometric_of_lt_one (by norm_num : (0:ℝ) ≤ 3/4) (by norm_num)
  apply Summable.of_norm_bounded (ha.mul_of_nonneg hb (fun _ => by simp only [Pi.zero_apply]; positivity)
    (fun _ => by simp only [Pi.zero_apply]; positivity))
  rintro ⟨l,i⟩
  change ‖f l i‖ ≤ C*(2/3:ℝ)^l*(3/4:ℝ)^i
  by_cases hi : i ≤ l
  · refine (h i l).trans ?_
    rw [mul_assoc]
    apply mul_le_mul_of_nonneg_left _ hc
    apply le_trans _ (mul_le_mul_of_nonneg_left
      (pow_le_pow_of_le_one (by norm_num : (0:ℝ) ≤ 3/4) (by norm_num) hi)
      (by positivity : 0 ≤ (2/3:ℝ)^l))
    rw [← mul_pow,show (2/3:ℝ)*(3/4)=1/2 by ring]
  rw [hs i l (lt_of_not_ge hi),norm_zero]; positivity

def taylorMass (δ : ℝ) (l : ℕ) := revSign l * ((2*δ)^l/(l.factorial:ℝ))
def passCoord (δ : ℝ) (a : Source) (i : ℕ) :=
  ∑' j, passEntry δ i j * sourceC a j

theorem tm_le (hd : Width δ) (l : ℕ) : |taylorMass δ l| ≤ (1/2:ℝ)^l := by
  have hp := hd.1
  have hf : (1:ℝ) ≤ l.factorial := by exact_mod_cast Nat.factorial_pos _
  rw [taylorMass,abs_mul,rev_abs,one_mul,abs_of_pos (by positivity)]
  exact (div_le_self (by positivity) hf).trans (pow_le_pow_left₀ (by positivity)
    (by linarith [hd.2]) _)

theorem passCoord_sum (hd : Width δ) (a : Source) (i : ℕ) :
    passCoord δ a i = ∑' l, taylorMass δ l * cosPowerMoment i l * objPower a l := by
  let f (l j : ℕ) := passTerm δ i j l * sourceC a j
  have hf (j l : ℕ) (h : l < j) : f l j = 0 := by simp [f,passTerm,cosPower_zero h]
  have hs : Summable (Function.uncurry f) := by
    apply triangle_sum (show (0:ℝ) ≤ 8 by norm_num) hf
    intro j l
    change ‖taylorMass δ l * cosPowerMoment i l * cosPowerMoment j l * sourceC a j‖ ≤ _
    rw [Real.norm_eq_abs,abs_mul,abs_mul,abs_mul]
    apply (mul_le_mul (mul_le_mul (mul_le_mul (tm_le hd l) (cosPower_bound i l)
      (abs_nonneg _) (by positivity)) (cosPower_bound j l) (abs_nonneg _) (by positivity))
      (source_bound a _) (abs_nonneg _) (by positivity)).trans_eq
    ring
  calc
    _ = ∑' j, ∑' l, f l j := by
      apply tsum_congr
      intro j
      exact ((pass_sum hd i j).summable.tsum_mul_right (sourceC a j)).symm
    _ = ∑' l, ∑' j, f l j := hs.tsum_comm
    _ = _ := by
      apply tsum_congr
      intro l
      rw [tsum_eq_sum (s:=Finset.range (l+1)) (fun j hj => hf j l
        (by simp at hj; omega)),← objPower_sum,Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro j _
      exact mul_assoc _ _ _

theorem cam_decay (hd : Width δ) (i : ℕ) : dCam δ i ≤ (1/2:ℝ)^i := by
  simpa [dCam,rootS,scale] using cam_geo hd (Nat.zero_le i)

theorem passCoord_bound (hd : Width δ) (a : Source) (i : ℕ) :
    Summable (fun j => passEntry δ i j * sourceC a j) ∧
    |passCoord δ a i| ≤ 20*(1/2:ℝ)^i := by
  have hp := cam_pos hd i
  have h (j : ℕ) : |passEntry δ i j*sourceC a j| ≤
      (10*dCam δ i)*(1/2:ℝ)^j := by
    rw [abs_mul]
    apply (mul_le_mul ((pass_bound hd _ _).trans
      (mul_le_mul_of_nonneg_left (cam_decay hd j) (by positivity))) (source_bound a _)
      (abs_nonneg _) (by positivity)).trans_eq
    ring
  obtain ⟨hs,hb⟩ := geom_dom (by norm_num) (by norm_num) h
  exact ⟨hs,hb.trans ((show 10*dCam δ i/(1-1/2) = 20*dCam δ i by ring).le.trans
    (mul_le_mul_of_nonneg_left (cam_decay hd _) (by norm_num)))⟩

end Img.Proofs
