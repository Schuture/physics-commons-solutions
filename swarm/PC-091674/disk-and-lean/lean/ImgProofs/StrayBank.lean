import ImgProofs.StrayAccess
import ImgProofs.ReadObservable

noncomputable section
namespace Img.Proofs
variable {m n : ℕ} {δ η z τ C T : ℝ}

theorem incident_upper {M : Model Source} (A : NoiseBank (slitBeta m) C T)
    (ha : Accessible M (mixture A.p (allocation A.w A.d)))
    (hV : ∀ a i, ev (A.p a i) (fun x => A.Y i x^2) ≤ (4/η)*A.d i^2)
    (hm : 0 < m) (he : 0 < η) (hb : C/m ≤ τ^2/2) (hn : 0 < n)
    (hl : 8*C^2 * T^2 ≤ τ^2*(η*n)) : succeeds (slitBeta m) M τ n := by
  have hp := alloc_law hm A.pw A.pd
  apply sufficient (mix_valid A.valid hp) ha (allocated A.w A.offset (allocation A.w A.d) A.Y)
    (B := C/m) (V := 4/η * (C*T)^2) _ _ hn
  · rw [div_mul_eq_mul_div, div_le_iff₀ he]
    nlinarith only [hl, mul_le_mul_of_nonneg_right hb
      (mul_nonneg he.le (Nat.cast_nonneg (α := ℝ) n))]
  · intro a
    rw [funext (allocated_mean A.valid hp (alloc_pos hm A.pw A.pd) a A.w A.offset A.Y)]
    exact A.bias a
  · intro a
    apply (allocated_variance hm A.pw A.pd A.valid a A.offset A.Y (hV a)).trans
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (alloc_den_pos hm A.pw A.pd).le A.cost 2)
      (by positivity)

theorem stray_bank (A : ObservableBank m δ z T C)
    (hm : 0 < m) (he : 0 < η) (he' : η ≤ 1) (hz : 0 ≤ z) (hz' : z ≤ 1/4)
    (hb : C/m ≤ τ^2/2) (hn : 0 < n) (hl : 8*C^2*T^2 ≤ τ^2*(η*n)) :
    robust (slitBeta m) (strayModel δ η z) τ n := by
  intro s
  obtain ⟨B,hp,hm',hs⟩ := read_observable A
  obtain ⟨q,hq,ha⟩ := stray_access (η:=η) (z:=z) s hs (alloc_law hm B.pw B.pd)
  let p (a : Source) (i : Fin m) := stray (B.p a i) (q i) η z
  let f (i : Fin m) := corrected (B.Y i) η z
  let c (i : Fin m) := z*ev (q i) (B.Y i)/(1-z)
  let b (j : Fin m) := B.offset j - ∑ i, B.w i j * c i
  have h (a i) := stray_moments (B.valid a i) (hq i) he he' hz hz' (B.Y i) (hp i)
  have h1 (a i) : ev (B.p a i) (B.Y i) = ev (p a i) (f i) - c i := (h a i).2.1.symm
  have h2 (a) : sqDist (fun j => b j + ∑ i, B.w i j * ev (p a i) (f i))
      (slitBeta m a) ≤ C/m := by
    have h3 := B.bias a
    simp only [h1,mul_sub,Finset.sum_sub_distrib] at h3
    simpa only [b,sub_add_eq_add_sub,← add_sub_assoc] using h3
  let N : NoiseBank (slitBeta m) C T :=
    ⟨_,p,fun a i => (h a i).1,f,B.w,b,B.d,B.pw,B.pd,B.cost,h2⟩
  apply incident_upper N ha _ hm he hb hn hl
  intro a i
  apply (h a i).2.2.trans
  apply (mul_le_mul_of_nonneg_left (hm' a i) (by positivity : 0 ≤ 2/η)).trans
  exact mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right (by norm_num) he.le) (sq_nonneg _)

end Img.Proofs
