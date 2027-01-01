import ImgProofs.LogLaws

/-! From thresholds to largest orders. These arguments need no separate
monotonicity assumption in the order. -/
noncomputable section
namespace Img.Proofs
open Real
variable {N Q D : Cost} {a δ : ℝ} {n m q d : ℕ}

theorem order_fails (ho : OrderAt N δ n m) {j : ℕ} (hj : m < j) : (n:ℝ) < N j δ := by
  by_contra! hk
  exact hj.not_ge (ho.2 ⟨by omega,hk⟩)

theorem growth_range_log (ha : 1 ≤ a) (ha' : a ≤ 2) (hp : LogLaw N a) :
    ∃ M : ℕ, ∀ m ≥ M, ∀ δ, Width δ →
      0 < m ∧ 2 ≤ logScale m δ ∧ 0 < N m δ ∧
      growth m δ / 2 ≤ log (N m δ) ∧ log (N m δ) ≤ 3 * growth m δ := by
  obtain ⟨M,hM⟩ := hp (1/2) (by norm_num)
  obtain ⟨k,hk⟩ := log_eventually 2
  refine ⟨max M k,fun m hm δ hd => ?_⟩
  obtain ⟨h₁,h₂,h₃⟩ := hM m (by omega) δ hd
  obtain ⟨h₄,h₅⟩ := hk m (by omega) δ hd
  have hh : 0 < a * growth m δ := mul_pos (by linarith) h₂
  rw [div_sub_one hh.ne', abs_div, abs_of_pos hh, div_lt_iff₀ hh, abs_lt] at h₃
  have hl := mul_le_mul_of_nonneg_right ha h₂.le
  have hu := mul_le_mul_of_nonneg_right ha' h₂.le
  exact ⟨h₄,h₅,h₁,by linarith,by linarith⟩

theorem growth_range (ha : 1 ≤ a) (ha' : a ≤ 2) (hp : PreciseLog N a) :
    ∃ M : ℕ, ∀ m ≥ M, ∀ δ, Width δ →
      0 < m ∧ 2 ≤ logScale m δ ∧ 0 < N m δ ∧
      growth m δ / 2 ≤ log (N m δ) ∧ log (N m δ) ≤ 3 * growth m δ :=
  growth_range_log ha ha' (precise_limit ha hp)

theorem has_orders_log (ha : 1 ≤ a) (ha' : a ≤ 2) (hp : LogLaw N a) : HasOrders N := by
  obtain ⟨M,hM⟩ := growth_range_log ha ha' hp
  intro δ hd k
  let j := max M k
  have hmj : M ≤ j := le_max_left _ _
  have hj := (hM j hmj δ hd).1
  obtain ⟨n₀, hn₀⟩ := exists_nat_ge (N j δ)
  refine ⟨n₀, fun n hn => ?_⟩
  let S := {i : ℕ | 0 < i ∧ N i δ ≤ (n:ℝ)}
  have hjS : j ∈ S := ⟨hj, hn₀.trans (Nat.cast_le.mpr hn)⟩
  have hbd : BddAbove S := by
    refine ⟨max M n,?_⟩
    rintro m ⟨_,h⟩
    rcases le_total M m with hm|hm
    · obtain ⟨_,hl,hp',hx,_⟩ := hM m hm δ hd
      have hl₁ : (m:ℝ) ≤ growth m δ / 2 := by
        unfold growth
        linarith [mul_le_mul_of_nonneg_left hl (Nat.cast_nonneg (α := ℝ) m)]
      have hl₂ : (m:ℝ) ≤ n := hl₁.trans (hx.trans
        ((log_le_sub_one_of_pos hp').trans (by linarith)))
      exact (Nat.cast_le.mp hl₂).trans (le_max_right _ _)
    · exact hm.trans (le_max_left _ _)
  exact ⟨sSup S, (show k ≤ j from le_max_right _ _).trans (le_csSup hbd hjS),
    Nat.sSup_mem ⟨_,hjS⟩ hbd, fun _ hi => le_csSup hbd hi⟩

theorem has_orders (ha : 1 ≤ a) (ha' : a ≤ 2) (hp : PreciseLog N a) : HasOrders N :=
  has_orders_log ha ha' (precise_limit ha hp)

theorem next_log (hd : Width δ) (hm : 0 < m) (hl : 2 ≤ logScale m δ) :
    logScale (m+1) δ ≤ 2 * logScale m δ ∧
    leading (m+1) δ - leading m δ ≤ 3 * logScale m δ := by
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have h := log_mono hd (by positivity : (0:ℝ)<m+1) (by linarith : (m:ℝ)+1 ≤ 2*m)
  rw [log_double hd (by positivity)] at h
  have he := (leading_step hd (by positivity : (0:ℝ)<m) (le_add_of_nonneg_right zero_le_one)).2
  exact ⟨by linarith [log_two_range.2], by linarith [log_two_range.2]⟩

theorem order_precision (ha : 1 ≤ a) (ha' : a ≤ 2) (hp : PreciseLog N a) :
    ∃ K : ℝ, 1 ≤ K ∧ ∃ M : ℕ, ∀ δ, Width δ → ∀ n m, OrderAt N δ n m → M ≤ m →
      1 < n ∧ 2 ≤ logScale m δ ∧ |log n - a*leading m δ| ≤ K * logScale m δ := by
  obtain ⟨k,hk⟩ := growth_range ha ha' hp
  obtain ⟨C,hC,M,hM⟩ := hp
  refine ⟨2*C+6,by linarith,max k M,?_⟩
  intro δ hd n m ho hm
  obtain ⟨hm',hl,hp,h₀,_⟩ := hk m (by omega) δ hd
  have hL : 0 < logScale m δ := by linarith
  have hg : 0 < growth m δ := mul_pos (by positivity) hL
  have hn : (1:ℝ) < n := ((log_pos_iff hp.le).mp (by linarith)).trans_le ho.1.2
  have hmin := log_le_log hp ho.1.2
  have hmax := log_lt_log (by linarith : (0:ℝ)<n) (order_fails ho (Nat.lt_succ_self m))
  have h₁ := (hM m (by omega) δ hd).2
  have h₂ := (hM (m+1) (by omega) δ hd).2
  rw [Nat.cast_succ] at h₂
  obtain ⟨hs₁,hs₂⟩ := next_log hd hm' hl
  have hb := mul_le_mul_of_nonneg_left hs₁ (by linarith : 0 ≤ C)
  have hc := mul_le_mul_of_nonneg_left hs₂ (by linarith : 0 ≤ a)
  have ht := mul_le_mul_of_nonneg_right ha' hL.le
  rw [abs_le] at h₁ h₂
  refine ⟨by exact_mod_cast hn,hl,abs_le.mpr ?_⟩
  constructor <;> linarith [mul_le_mul_of_nonneg_right hC hL.le]

theorem small_other {A B : Cost} {j : ℕ}
    (ha : OrderAt A δ n m) (hb : OrderAt B δ n j) (hd : Width δ) {k : ℕ}
    (hj : j < k) (hkm : k ≤ m) (hm : 0 < A m δ)
    (hl : 2 ≤ logScale m δ) (hA : growth m δ / 2 ≤ log (A m δ))
    (hB : log (B k δ) ≤ 3 * growth k δ) : m < 6*k := by
  have h := log_lt_log hm (ha.1.2.trans_lt (order_fails hb hj))
  have hk : 0 < k := by omega
  have hs := log_mono hd (by positivity : (0:ℝ) < k) (Nat.cast_le.mpr hkm)
  unfold growth at hA hB
  have ht : (m:ℝ)*logScale m δ < 6*k*logScale m δ := by
    linarith [mul_le_mul_of_nonneg_left hs (Nat.cast_nonneg (α := ℝ) k)]
  exact_mod_cast (lt_of_mul_lt_mul_right ht (by linarith : 0 ≤ logScale m δ))

theorem orders_together_log (hQ : LogLaw Q 1) (hD : LogLaw D 2) (k : ℕ) :
    ∃ M : ℕ, ∀ δ, Width δ → ∀ n q d, OrderAt Q δ n q → OrderAt D δ n d →
      M ≤ max q d → k ≤ q ∧ k ≤ d := by
  obtain ⟨q₀,hq⟩ := growth_range_log le_rfl (by norm_num) hQ
  obtain ⟨d₀,hd⟩ := growth_range_log (by norm_num) le_rfl hD
  let r := max k (max q₀ d₀)
  have hkr : k ≤ r := le_max_left _ _
  have hqr : q₀ ≤ r := by unfold r; omega
  have hdr : d₀ ≤ r := by unfold r; omega
  refine ⟨6*r,?_⟩
  intro δ hδ n q d oq od hl
  constructor
  · by_contra! he
    obtain ⟨_,h₁,h₂,h₃,_⟩ := hd d (by omega) δ hδ
    have hx := small_other od oq hδ (show q < r by omega) (by omega)
      h₂ h₁ h₃ (hq r hqr δ hδ).2.2.2.2
    omega
  · by_contra! he
    obtain ⟨_,h₁,h₂,h₃,_⟩ := hq q (by omega) δ hδ
    have hx := small_other oq od hδ (show d < r by omega) (by omega)
      h₂ h₁ h₃ (hd r hdr δ hδ).2.2.2.2
    omega

theorem orders_together (hQ : PreciseLog Q 1) (hD : PreciseLog D 2) (k : ℕ) :
    ∃ M : ℕ, ∀ δ, Width δ → ∀ n q d, OrderAt Q δ n q → OrderAt D δ n d →
      M ≤ max q d → k ≤ q ∧ k ≤ d :=
  orders_together_log (precise_limit le_rfl hQ) (precise_limit (by norm_num) hD) k

end Img.Proofs
