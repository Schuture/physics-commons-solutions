import ImgDefs.Factors
import ImgProofs.OneSided
import ImgProofs.Leakage

noncomputable section
namespace Img.Proofs
open Real Filter
variable {I J K X U : Type} [Fintype I] [Fintype J] [Fintype K] [Fintype X] [Fintype U]

omit [Fintype X] in
theorem output_join (D : Device I X U) (V : Columns I J) (W : Columns I K) (x : X) :
    output D (joinColumns V W) x = output D V x + output D W x := by
  have hh : acted D (joinColumns V W) x =
      joinColumns (acted D V x) (acted D W x) := by
    funext u j; cases j <;> rfl
  rw [output,hh,energy_join]; rfl

omit [Fintype X] in
theorem output_add (D : Device I X U) (V Y : Columns I J) (x : X) :
    output D (V+Y) x = output D V x +
      2*(pairC (acted D V x) (acted D Y x)).re + output D Y x := by
  have hh : acted D (V+Y) x = acted D V x + acted D Y x := by
    funext u j
    simp only [acted,Pi.add_apply,mul_add,Finset.sum_add_distrib]
  rw [output,hh,energy_add]; rfl

theorem output_diff [DecidableEq I] {D : Device I X U} (h : IsDevice D)
    (V : Columns I J) (W : Columns I K) :
    ∑ x, |output D V x-output D W x| ≤ energy V + energy W := by
  rw [← pass_energy h V,← pass_energy h W,← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro x _
  exact (abs_sub _ _).trans_eq (by rw [abs_of_nonneg (show 0 ≤ output D V x from energy_nn _),
    abs_of_nonneg (show 0 ≤ output D W x from energy_nn _)])

theorem common_bounds [DecidableEq I] {D : Device I X U} (h : IsDevice D)
    (V Y : Columns I J) (a : X → ℝ)
    (ha : ∀ x, a x = 2*(pairC (acted D V x) (acted D Y x)).re) :
    (∀ x, output D V x = 0 → a x = 0) ∧
      ∑ x, a x ^ 2 / output D V x ≤ 4 * energy Y := by
  have hb (x) : a x ^ 2 ≤ 4 * output D V x * output D Y x := by
    have hh : |(pairC (acted D V x) (acted D Y x)).re| ≤
        √(output D V x) * √(output D Y x) :=
      (Complex.abs_re_le_norm _).trans (pairC_cs _ _)
    have ht := pow_le_pow_left₀ (abs_nonneg _) hh 2
    rw [sq_abs,mul_pow,sq_sqrt (show 0 ≤ output D V x from energy_nn _),
      sq_sqrt (show 0 ≤ output D Y x from energy_nn _)] at ht
    rw [ha]
    linarith
  constructor
  · intro x hx
    have ht := hb x
    rw [hx] at ht; nlinarith
  rw [← pass_energy h Y,Finset.mul_sum]
  apply Finset.sum_le_sum
  intro x _
  rcases (show 0 ≤ output D V x from energy_nn _).eq_or_lt with hx|hx
  · rw [← hx,div_zero]
    exact mul_nonneg (by norm_num) (energy_nn _)
  rw [div_le_iff₀ hx,mul_right_comm]
  exact hb x

variable {p q : X → ℝ} {z e : ℝ}

theorem leakage_device (hz : 0 ≤ z) (H : LeakTest p q z e) :
    darkDistance p q z ≤ 40*e := by
  obtain ⟨i,j,k,l,r,b,c,u,A,V,Y,P,Q,B,C,D,hA,hV,hs,he,hz',hD,rfl,rfl⟩ := H
  let a := fun x => 2*(pairC (acted D V x) (acted D Y x)).re
  obtain ⟨hac,ha⟩ := common_bounds hD V Y a (fun _ => rfl)
  have hy := energy_nn Y
  have hp := energy_nn P
  have hq := energy_nn Q
  have heq (x) : output D A x-output D V x = a x +
      (output D C x-output D B x) + (output D Q x-output D P x) := by
    have h : output D (joinColumns (joinColumns A Y) (joinColumns P B)) x =
        output D (joinColumns (V+Y) (joinColumns Q C)) x := by
      apply Complex.ofReal_injective
      unfold OneSided at hs
      rw [output_form,hs,output_form]
    simp only [output_join,output_add] at h
    unfold a; linarith
  have hf := (pow_le_pow_left₀ (Finset.sum_nonneg (fun _ _ => abs_nonneg _))
    (output_diff hD C B) 2).trans (by rw [add_comm]; exact hz' : (energy C+energy B)^2 ≤ z*e)
  apply (dark_bound (output_law hD hA) (output_law hD hV) hz heq hac ha hf (output_diff hD Q P)
    (by linarith)).trans
  linarith

theorem leakage_limit (hz : 0 ≤ z) (H : LeakLimit p q z e) :
    darkDistance p q z ≤ 40*e := by
  obtain ⟨f,g,r,hf,hg,hr,h⟩ := H
  have hl : Tendsto (fun k => darkDistance (f k) (g k) z) atTop
      (nhds (darkDistance p q z)) := by
    unfold darkDistance
    apply tendsto_finsetSum
    intro i _
    exact (((tendsto_pi_nhds.mp hf i).add_const z).sqrt.sub
      ((tendsto_pi_nhds.mp hg i).add_const z).sqrt).pow 2
  exact le_of_tendsto_of_tendsto hl (hr.const_mul 40) (h.mono fun _ hk => leakage_device hz hk)

end Img.Proofs
