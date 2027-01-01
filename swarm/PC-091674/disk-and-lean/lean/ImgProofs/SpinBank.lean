import ImgProofs.SpinAccess
import ImgProofs.OptimalBank

noncomputable section
namespace Img.Proofs
variable {m n : ℕ} {δ η z τ : ℝ}

theorem spin_upper (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (hz' : z ≤ 1/64)
    (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^81/m ≤ τ^2/2) (hn : 0 < n)
    (hl : 8*(10^81)^2 * optimum (slitProgram m δ) z ^ 2 ≤ τ^2*(η*n)) (sure : Bool) :
    spinSuccess m δ η z τ sure n := by
  intro I _ w U h
  obtain ⟨A⟩ := optimal_bank hm hd hz
  choose B f hf using fun i => spin_read h.1 (spin_mean _ h) hz hz' (A.symm i) δ
  let p (a : Source) (i : Fin m) := fun x => spun w U δ a (modeEffects (B i) x) 0
  have hv (a i) : IsLaw (p a i) := spun_law h.1 U δ a (mode_povm (B i))
  let q (a : Source) (i : Fin m) := stray (p a i) (p a i) η 0
  let Y (i : Fin m) := corrected (f i) η 0
  have hp (a i) := stray_moments (hv a i) (hv a i) he he' (le_refl (0:ℝ))
    (by norm_num) (f i) (M:=∑ x, |f i x|) (fun x =>
      Finset.single_le_sum (f:=fun x => |f i x|) (fun _ _ => abs_nonneg _) (Finset.mem_univ x))
  have heq (a i) : ev (q a i) (Y i) = allObjects.integral a (signal (A.K i) δ) := by
    have ha : ev (q a i) (Y i) = ev (p a i) (f i) := by
      simpa only [zero_mul,zero_div,sub_zero] using! (hp a i).2.1
    exact ha.trans (hf i a).1
  let d (i) := 8*A.d i
  have hd' (i) : 0 < d i := mul_pos (by norm_num) (A.pd i)
  have hc : ∑ i, len (A.w i) * d i ≤ 10^81 * optimum (slitProgram m δ) z := by
    simp only [d,mul_left_comm (len _) (8:ℝ),← Finset.mul_sum]
    have ht : 0 < optimum (slitProgram m δ) z := slitT_pos hm hd z
    linarith only [ht,A.cost]
  have ha (a) :
      sqDist (fun j => A.offset j + ∑ i, A.w i j * ev (q a i) (Y i)) (slitBeta m a) ≤ 10^81/m := by
    simp only [heq]
    exact (observable_bias A a).trans (div_le_div_of_nonneg_right (by norm_num) (by positivity))
  let N : NoiseBank (slitBeta m) (10^81) (optimum (slitProgram m δ) z) :=
    ⟨_,q,fun a i => (hp a i).1,Y,A.w,A.offset,d,A.pw,hd',hc,ha⟩
  apply incident_upper N (spin_access _ _ _ _ (fun i => mode_povm (B i))
    (alloc_law hm A.pw hd')) _ hm he hb hn hl
  intro a i
  have ht := (hp a i).2.2
  simp only [zero_mul,add_zero] at ht
  apply ht.trans
  have h1 := pow_le_pow_left₀ (show 0 ≤ opNorm (A.K i) from norm_nonneg _) (A.bound i) 2
  have h2 := (hf i a).2.trans (mul_le_mul_of_nonneg_left
    ((add_le_add le_rfl (mul_le_mul_of_nonneg_left h1 hz)).trans (A.power i)) (by norm_num))
  apply (mul_le_mul_of_nonneg_left h2 (by positivity : 0 ≤ 2/η)).trans
  change _ ≤ 4/η*(8*A.d i)^2
  field_simp
  nlinarith [sq_nonneg (A.d i)]

end Img.Proofs
