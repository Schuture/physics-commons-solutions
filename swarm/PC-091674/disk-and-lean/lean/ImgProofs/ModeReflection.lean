import ImgProofs.ModeParity

noncomputable section
namespace Img.Proofs
open Real Filter Topology
open scoped InnerProductSpace
variable {m k : ℕ} {δ : ℝ} {K : ModeOp k}

theorem cheb_reflect (i : ℕ) (u : ℝ) :
    chebC i (-u) = (-1:ℝ)^i * chebC i u := by
  rw [c_weight,c_weight,chebT,chebT,arccos_neg,mul_sub,cos_nat_mul_pi_sub]
  ring

theorem projected_reflect (hd : Width δ) (u : Point) (k : ℕ) :
    projected k δ (-u.val) = reflectMode (projected k δ u.val) := by
  let v : Point := ⟨-u.val,by constructor <;> linarith [u.property.1,u.property.2]⟩
  ext i : 1
  refine tendsto_nhds_unique (proj_limit hd i v) ?_
  apply (tendsto_const_nhds.mul (a:=(-1:ℂ)^i.val) (proj_limit hd i u)).congr'
  filter_upwards with N
  simp only [Complex.ofReal_sum,Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  rw [show v.val = -u.val from rfl,cheb_reflect]
  by_cases h : i.val%2 = j%2
  · rw [sign_parity h]; push_cast; ring
  have he : pupilEntry δ i j = 0 := by
    simp [pupilEntry,(leg_bounds hd).envelope.parity i j h]
  simp [he]

theorem signal_reflect (hd : Width δ) (hp : modeParity K m) (u : Point) :
    signal K δ (-u.val) = (-1:ℝ)^m * signal K δ u.val := by
  rw [signal,signal,projected_reflect hd,← reflect_inner,hp,inner_smul_right]
  rw [show (-1:ℂ)^m = ↑((-1:ℝ)^m) by push_cast; rfl]
  simp only [Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,zero_mul,sub_zero]

theorem arc_odd {f : ℝ → ℝ} (hf : Continuous f) (h : ∀ u : Point, f (-u.val) = -f u.val) :
    arcMean f = 0 := by
  let g (x : ℝ) := f (cos x)
  have hk : (fun x => g (π-x)) = (fun x => -g x) := by
    funext x
    unfold g
    rw [cos_pi_sub]
    exact h ⟨cos x,neg_one_le_cos x,cos_le_one x⟩
  have he := intervalIntegral.integral_comp_sub_left (a:=0) (b:=π) g π
  rw [hk,intervalIntegral.integral_neg,sub_self,sub_zero] at he
  rw [arc_mean hf]
  change (∫ x in (0:ℝ)..π, g x)/π = 0
  rw [show (∫ x in (0:ℝ)..π, g x) = 0 by linarith,zero_div]

theorem next_moment (hd : Width δ) (hp : modeParity K m) : noiseMoment K δ (m+1) = 0 := by
  apply arc_odd ((chebC_cont _).mul (signal_cont _ _))
  intro u
  rw [Pi.mul_apply,Pi.mul_apply,cheb_reflect,signal_reflect hd hp,pow_succ]
  have he : ((-1:ℝ)^m)^2 = 1 := by rw [pow_right_comm]; norm_num
  linear_combination -(chebC (m+1) u.val * signal K δ u.val) * he

end Img.Proofs
