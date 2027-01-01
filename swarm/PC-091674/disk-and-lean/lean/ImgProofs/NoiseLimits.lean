import ImgProofs.NoisePrecision

noncomputable section
namespace Img.Proofs
open Real Filter
open scoped Topology
variable {τ : ℝ} {p : ℕ → NoiseKind} {δ η z : ℕ → ℝ}

theorem noise_reduced (ht : Tolerance τ)
    (h : ∀ᶠ m in atTop, Operating (p m) (δ m) (η m) (z m)) :
    Tendsto (fun m => log (detected (p m) m (δ m) (η m) (z m) τ) / growth m (δ m) -
      log (excess m (δ m) (z m)) / growth m (δ m)) atTop (𝓝 1) := by
  obtain ⟨M,hM⟩ := eventually_atTop.1 h
  obtain ⟨K,hK,J,hJ⟩ := noise_precision ht
  let X : Cost := fun m r => detected (p m) m r (η m) (z m) τ / excess m r (z m)
  have hp : PreciseLog X 1 := by
    refine ⟨K,hK,max M J,?_⟩
    intro m hm r hr
    obtain ⟨_,hg⟩ := hM m (by omega)
    obtain ⟨hx,he⟩ := hJ m (by omega) (p m) r (η m) (z m) ⟨hr,hg⟩
    have hq := excess_pos m r (z m)
    refine ⟨div_pos hx hq,?_⟩
    unfold X
    rw [log_div hx.ne' hq.ne',one_mul]
    exact he
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨L,hL⟩ := precise_limit le_rfl hp ε hε
  filter_upwards [eventually_ge_atTop (max L J),h] with m hm ho
  have hx := (hJ m (by omega) _ _ _ _ ho).1
  have he := (hL m (by omega) _ ho.1).2.2
  unfold X at he
  rw [log_div hx.ne' (excess_pos _ _ _).ne',one_mul,sub_div] at he
  rw [Real.dist_eq]
  exact he

theorem noise_ideal_iff (ht : Tolerance τ)
    (h : ∀ᶠ m in atTop, Operating (p m) (δ m) (η m) (z m)) :
    Tendsto (fun m => log (detected (p m) m (δ m) (η m) (z m) τ) / growth m (δ m)) atTop (𝓝 1) ↔
    Tendsto (fun m => log (excess m (δ m) (z m)) / growth m (δ m)) atTop (𝓝 0) := by
  have he := noise_reduced ht h
  constructor
  · intro hh
    simpa only [sub_sub_cancel,sub_self] using hh.sub he
  intro hh
  simpa only [sub_add_cancel,add_zero] using he.add hh

theorem floor_tendsto (h : ∀ᶠ m in atTop, Width (δ m)) :
    Tendsto (fun m => log (1 / scale (δ m) (m/2)^2) / growth m (δ m)) atTop (𝓝 1) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨M,hM⟩ := precise_limit le_rfl floor_precision ε hε
  filter_upwards [eventually_ge_atTop M,h] with m hm hd
  simpa only [Real.dist_eq,one_mul] using (hM m hm _ hd).2.2

theorem excess_identity {m : ℕ} {r u : ℝ} (hd : Width r) (hu : 0 < u)
    (hg : 0 < growth m r) :
    max 0 (log u / growth m r + log (1/scale r (m/2)^2) / growth m r) =
      log (excess m r u) / growth m r := by
  have hl := scale_pos hd.1 (m/2)
  have hp : 0 < u/scale r (m/2)^2 := by positivity
  rw [← add_div,← log_mul hu.ne' (by positivity),mul_one_div]
  have he : log (excess m r u) = max 0 (log (u/scale r (m/2)^2)) := by
    unfold excess
    rcases le_total (u/scale r (m/2)^2) 1 with h|h
    · rw [max_eq_left h,log_one,max_eq_left (log_nonpos hp.le h)]
    rw [max_eq_right h,max_eq_right (log_nonneg h)]
  rw [he,← max_div_div_right hg.le,zero_div]

theorem noise_exponent (ht : Tolerance τ)
    (h : ∀ᶠ m in atTop, Operating (p m) (δ m) (η m) (z m))
    (hz : ∀ᶠ m in atTop, 0 < z m) {c : ℝ}
    (hc : Tendsto (fun m => log (z m) / growth m (δ m)) atTop (𝓝 (-c))) :
    Tendsto (fun m => log (detected (p m) m (δ m) (η m) (z m) τ) / growth m (δ m))
      atTop (𝓝 (max 1 (2-c))) := by
  have he := floor_tendsto (h.mono fun _ hm => hm.1)
  have hu : Tendsto (fun m => log (excess m (δ m) (z m)) / growth m (δ m))
      atTop (𝓝 (max 0 (-c+1))) := by
    apply (tendsto_const_nhds.max (hc.add he)).congr'
    obtain ⟨J,hJ⟩ := log_eventually 1
    filter_upwards [h,hz,eventually_ge_atTop J] with m hm hzm hj
    obtain ⟨hp,hl⟩ := hJ m hj _ hm.1
    exact excess_identity hm.1 hzm (mul_pos (by positivity) (zero_lt_one.trans_le hl))
  have hi : 1+max 0 (-c+1) = max 1 (2-c) := by
    rw [add_max,add_zero,show 1+(-c+1) = 2-c by ring]
  simpa only [sub_add_cancel,hi] using (noise_reduced ht h).add hu

end Img.Proofs
