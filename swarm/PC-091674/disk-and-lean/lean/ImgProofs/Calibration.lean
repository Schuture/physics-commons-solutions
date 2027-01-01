import ImgDefs.Calibration
import ImgProofs.PortMeans
import ImgProofs.Inverse

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {Θ X : Type} {δ C B V : ℝ} {A : Square m}
  {E : Experiment Θ} {Y : E.X → Vec m} {β : Θ → Vec m}

theorem conversion_sum (T : Conversion m C) (hC : 0 < C)
    {f : Vec m} {b : ℝ} (hb : 0 ≤ b) (hf : ∀ i, f i ≤ b * (1/2:ℝ)^gap i) :
    ∑ i, len (T.T i) * f i ≤ 16240*C*b := by
  calc
    _ ≤ ∑ i : Fin m, C*b * (((gap i:ℝ)+1)^4 * (3/4:ℝ)^gap i) := by
      refine Finset.sum_le_sum fun i _ => ?_
      have h₁ : len (T.T i) ≤ C*((gap i:ℝ)+1)^4 := (T.columns i).trans
        (mul_le_mul_of_nonneg_left (pow_le_pow_right₀ (by simp) (by decide)) hC.le)
      have h₂ := (hf i).trans (mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (by norm_num) (by norm_num : (1/2:ℝ) ≤ 3/4) _) hb)
      apply (mul_le_mul_of_nonneg_left h₂ (len_nn _)).trans
      exact (mul_le_mul_of_nonneg_right h₁ (by positivity)).trans_eq (by ring)
    _ ≤ _ := by
      rw [← Finset.mul_sum]
      exact (mul_le_mul_of_nonneg_left (tail_sum m) (by positivity : 0 ≤ C*b)).trans_eq (by ring)

theorem solved_error {G : Square m} (hA : inversePair G A) (hr : rowBound A 4)
    (hp : IsParity A) (hd : Width δ) (hB : 0 ≤ B) {x t : Vec m}
    (he : ∀ i, |x i - act G (scaled δ t) i| ≤ B * omitted δ i) (i : Fin m) :
    |act A x i / scale δ (mode i) - t i| ≤
      (16*B*(δ/m)) * (1/2:ℝ)^gap i := by
  let e := x - act G (scaled δ t)
  have hl (j : Fin m) : |A i j * e j| ≤ |A i j| * (B * omitted δ i) := by
    rw [abs_mul]
    by_cases hij : i.val%2 = j.val%2
    · have heq : omitted δ i = omitted δ j := by rw [omitted, omitted, top_parity hij]
      rw [heq]
      exact mul_le_mul_of_nonneg_left (he j) (abs_nonneg _)
    · simp [hp _ _ hij]
  have hpos : 0 < omitted δ i := scale_pos hd.1 _
  have he' : |act A e i| ≤ 4 * (B * omitted δ i) := by
    rw [act, dot]
    apply (Finset.abs_sum_le_sum_abs (fun j => A i j * e j) _).trans
    have hl' := Finset.sum_le_sum (s := Finset.univ) (fun j _ => hl j)
    rw [← Finset.sum_mul] at hl'
    exact hl'.trans (mul_le_mul_of_nonneg_right (hr i) (by positivity))
  have hs := scale_pos hd.1 (mode i)
  have hv : act A x i / scale δ (mode i) - t i = act A e i / scale δ (mode i) := by
    unfold e
    rw [act_sub, hA.1, Pi.sub_apply, scaled]
    field_simp
  rw [hv, abs_div, abs_of_pos hs]
  apply (div_le_div_of_nonneg_right he' hs.le).trans
  calc
    _ = 4*B * (omitted δ i / scale δ (mode i)) := by ring
    _ ≤ _ := (mul_le_mul_of_nonneg_left (omitted_ratio hd i) (by positivity : 0 ≤ 4*B)).trans_eq
      (by ring)

theorem decode_error (T : Conversion m C) (hC : 0 < C) (hd : Width δ) (hB : 0 ≤ B)
    {G : Square m} (hA : inversePair G A) (hr : rowBound A 4) (hp : IsParity A)
    {x t : Vec m} (he : ∀ i, |x i - act G (scaled δ t) i| ≤ B * omitted δ i) :
    sqDist (decode δ T A x) (combine T.T T.b t) ≤ (259840*C*B*(δ/m))^2 := by
  let e (i : Fin m) := act A x i / scale δ (mode i) - t i
  have hs := solved_error hA hr hp hd hB he
  have hδ := hd.1
  have hb : 0 ≤ 16*B*(δ/m) := by positivity
  have hv := (len_linear T.T e).trans (conversion_sum T hC hb hs)
  apply le_trans _ (pow_le_pow_left₀ (len_nn _) hv 2 |>.trans_eq
    (show (16240*C*(16*B*(δ/m)))^2 = (259840*C*B*(δ/m))^2 by ring))
  rw [len_sq]
  unfold sqDist lenSq
  apply le_of_eq
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [decode, combine, combine, add_sub_add_left_eq_sub]
  simp only [e, mul_sub, Finset.sum_sub_distrib]

theorem port_est_mean [Fintype X] (Y : X → Vec m) {p : X → ℝ} (hv : IsLaw p)
    (δ : ℝ) (T : Conversion m C) (G : Electronics m) (A : Square m) :
    mean p (portEstimate δ T G A Y) = decode δ T A (mean p Y - G.baseline) := by
  funext j
  simp only [mean, portEstimate, decode, combine, ev_add, ev_mul, ev_const hv, ev_sum, ev_div,
    act, dot, Pi.sub_apply, ev_sub]

theorem port_est_bias (H : Calibrated β E Y δ C B V) (hv : E.Valid)
    (hC : 0 < C) (hd : Width δ) (hB : 0 ≤ B)
    (hA : inversePair H.net.G A) (hr : rowBound A 4) (a : Θ) :
    sqDist (mean (E.p a) (portEstimate δ H.conv H.net A Y)) (β a) ≤
      (259840*C*B*(δ/m))^2 := by
  rw [port_est_mean Y (hv a), H.target a]
  exact decode_error _ hC hd hB hA hr (inverse_parity H.net.parity hA) (H.residual a)

theorem decode_scatter (δ : ℝ) (T : Conversion m C) (G : Electronics m) (A : Square m)
    (z : Vec m) (hd : Width δ) :
    sqDist (decode δ T A (z-G.baseline)) (decode δ T A (-G.baseline)) ≤
      (∑ i, len (T.T i) / scale δ (mode i) * |act A z i|)^2 := by
  let v (i : Fin m) := act A z i / scale δ (mode i)
  have hs : (∑ i, len (T.T i) * |v i|) = ∑ i, len (T.T i) / scale δ (mode i) * |act A z i| := by
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [show v i = _ from rfl, abs_div, abs_of_pos (scale_pos hd.1 _)]
    ring
  rw [← hs]
  apply le_trans _ (pow_le_pow_left₀ (len_nn _) (len_linear T.T v) 2)
  rw [len_sq]
  apply le_of_eq
  have he (i : Fin m) : act A (-G.baseline) i = -act A G.baseline i := by
    simp [act, dot, Finset.sum_neg_distrib]
  unfold sqDist lenSq
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [decode, decode, combine, combine, add_sub_add_left_eq_sub, ← Finset.sum_sub_distrib]
  congr 1
  exact Finset.sum_congr rfl fun i _ => by
    rw [he, act_sub, Pi.sub_apply]
    unfold v
    ring

theorem port_est_variance (H : Calibrated β E Y δ C B V) (hv : E.Valid)
    (hC : 0 < C) (hd : Width δ) (hV : 0 ≤ V)
    (hr : rowBound A 4) (a : Θ) :
    variance (E.p a) (portEstimate δ H.conv H.net A Y) ≤ (16*V*(64960*C)^2) * qRate δ m := by
  have hq := q_pos hd m
  have hu (i : Fin m) : ev (E.p a) (fun x => |act A (Y x) i|^2) ≤ 16 * V := by
    simp only [sq_abs]
    have h := ev_linear_sq (hv a) (A i) (fun j x => Y x j) (H.raw a)
    apply h.trans
    have hs := pow_le_pow_left₀ (Finset.sum_nonneg (fun _ _ => abs_nonneg _)) (hr i) 2
    exact mul_le_mul_of_nonneg_right (by linarith) hV
  let W (i : Fin m) := len (H.conv.T i) / scale δ (mode i)
  have hw (i : Fin m) : 0 ≤ W i := div_nonneg (len_nn _) (scale_pos hd.1 _).le
  have ht : (∑ i, |W i|) ≤ 16240*C*(4/qScale δ m) := by
    simp only [abs_of_nonneg (hw _)]
    simp only [W, div_eq_mul_inv]
    simpa only [div_eq_mul_inv, one_mul] using
      conversion_sum H.conv hC (by positivity) (inv_scale_ratio hd)
  apply (var_le (hv a) _ (decode δ H.conv A (-H.net.baseline))).trans
  apply (ev_mono (hv a) (fun x => decode_scatter δ H.conv H.net A (Y x) hd)).trans
  apply (ev_linear_sq (hv a) W (fun i x => |act A (Y x) i|) hu).trans
  apply (mul_le_mul_of_nonneg_right
    (pow_le_pow_left₀ (Finset.sum_nonneg fun _ _ => abs_nonneg _) ht 2)
      (by positivity : 0 ≤ 16*V)).trans_eq
  unfold qRate
  ring

end Img.Proofs
