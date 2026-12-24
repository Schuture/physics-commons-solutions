import Dimer3D
import Mathlib

/-! ### part Defs -/
section

open Dimer3D Finset Classical

namespace D3

noncomputable section

/-- number of edges of `M` at `x` (the count in `IsCover`) -/
def cnt {L : ℕ} (M : Finset (Edge L)) (x : Site L) : ℕ :=
  (Finset.univ.filter (fun i : Fin 3 => (x, i) ∈ M)).card +
    (Finset.univ.filter (fun i : Fin 3 => (x - unit i, i) ∈ M)).card

/-- covers as a finset -/
def cov (L : ℕ) [NeZero L] : Finset (Finset (Edge L)) := covers L Ensemble.uniform

/-- number of covers -/
def Zc (L : ℕ) [NeZero L] : ℝ := ((cov L).card : ℝ)

/-- number of edge sets with monomers exactly at the sites in `l`; zero if `l` has a repetition -/
def Zp {L : ℕ} [NeZero L] (l : List (Site L)) : ℝ :=
  if l.Nodup then
    ((Finset.univ.filter (fun M : Finset (Edge L) => ∀ x, cnt M x = if x ∈ l then 0 else 1)).card : ℝ)
  else 0

/-- site function of the monomer-dimer model with monomer weight `f` -/
def gs (f : ℂ) (K : ℕ) : ℂ := if K = 0 then f else if K = 1 then 1 else 0

/-- partition function with general site functions -/
def ZG {L : ℕ} [NeZero L] (G : Site L → ℕ → ℂ) : ℂ :=
  ∑ M : Finset (Edge L), ∏ x, G x (cnt M x)

/-- monomer-dimer partition function with site weights `f` -/
def Zt {L : ℕ} [NeZero L] (f : Site L → ℂ) : ℂ := ZG (fun x => gs (f x))

/-- plane sites, layer states, in-plane edge configurations -/
abbrev Pl (L : ℕ) := Fin 2 → ZMod L
abbrev St (L : ℕ) := Pl L → Bool
abbrev Ed (L : ℕ) := Pl L × Fin 2 → Bool

/-- the site at height `t` over `p` -/
def st {L : ℕ} (t : ZMod L) (p : Pl L) : Site L := Fin.cons t p

/-- vertical edges leaving layer `t` upwards (to layer `t+1`) -/
def bitV {L : ℕ} (M : Finset (Edge L)) (t : ZMod L) : St L := fun p => decide ((st t p, (0 : Fin 3)) ∈ M)
/-- in-plane edges in layer `t` -/
def bitE {L : ℕ} (M : Finset (Edge L)) (t : ZMod L) : Ed L :=
  fun e => decide ((st t e.1, Fin.succ e.2) ∈ M)

/-- in-plane degree -/
def dg {L : ℕ} (E : Ed L) (p : Pl L) : ℕ :=
  ∑ j : Fin 2, ((E (p, j)).toNat + (E (p - Pi.single j 1, j)).toNat)

/-- layer transfer matrix with general site functions; row index: vertical dimers from below,
column index: vertical dimers going up -/
def WG {L : ℕ} [NeZero L] (G : Pl L → ℕ → ℂ) : Matrix (St L) (St L) ℂ := fun S S' =>
  ∑ E : Ed L, ∏ p, G p ((S p).toNat + (S' p).toNat + dg E p)

/-- layer matrix with monomer weights -/
def Wf {L : ℕ} [NeZero L] (f : Pl L → ℂ) : Matrix (St L) (St L) ℂ := WG (fun p => gs (f p))
/-- the pure dimer layer matrix -/
def W (L : ℕ) [NeZero L] : Matrix (St L) (St L) ℂ := Wf (fun _ => 0)

/-- pure dimer layer matrix with an insertion depending on the in-plane edges -/
def WI {L : ℕ} [NeZero L] (I : Ed L → ℂ) : Matrix (St L) (St L) ℂ := fun S S' =>
  ∑ E : Ed L, I E * ∏ p, gs 0 ((S p).toNat + (S' p).toNat + dg E p)

/-- cyclic product of layer matrices -/
def cyc {I : Type*} [Fintype I] [DecidableEq I] {L : ℕ} (A : ZMod L → Matrix I I ℂ) : Matrix I I ℂ :=
  ((List.range L).map (fun n : ℕ => A (n : ZMod L))).prod

/-- monomer insertion matrix -/
def bx {L : ℕ} [NeZero L] (p : Pl L) : Matrix (St L) (St L) ℂ := fun S S' =>
  if S p = false ∧ S' = Function.update S p true then 1 else 0

/-- exponential of monomer insertions: `∏_p (1 + f_p b_p)` -/
def BB {L : ℕ} [NeZero L] (f : Pl L → ℂ) : Matrix (St L) (St L) ℂ := fun S S' =>
  ∏ p, (if S p = S' p then 1 else if S p = false then f p else 0)

/-- plane sublattice sign -/
def eps {L : ℕ} (p : Pl L) : ℝ := (-1) ^ (∑ j, (p j).val)

/-- plane waves -/
def pw {L : ℕ} [NeZero L] {ι : Type*} [Fintype ι] (k x : ι → ZMod L) : ℂ :=
  ZMod.stdAddChar (∑ i, k i * x i)

/-- integer mode vector as momentum -/
def md {L : ℕ} {ι : Type*} (κ : ι → ℤ) : ι → ZMod L := fun i => (κ i : ZMod L)

/-- Fourier transform of the field -/
def Bh {L : ℕ} [NeZero L] (M : Finset (Edge L)) (k : Site L) (i : Fin 3) : ℂ :=
  ∑ x : Site L, pw k x * (field M x i : ℂ)

/-- the pair insertion operator of the Bogoliubov inequality -/
def YY {L : ℕ} [NeZero L] (m : Pl L) : Matrix (St L) (St L) ℂ :=
  ∑ x : Pl L, ∑ y : Pl L, (if eps x = 1 ∧ eps y = -1 then
    (starRingEnd ℂ (pw m x) - starRingEnd ℂ (pw m y)) else 0) • (bx x * bx y)

/-- lattice dispersion `∑ 2 (1 - cos k_i)` in three dimensions -/
def ep3 {L : ℕ} (k : Fin 3 → ZMod L) : ℝ := ∑ i, 2 * (1 - Real.cos (2 * Real.pi * (k i).val / L))

/-- Gaussian-domination size of a plane wave on one sublattice -/
def NN {L : ℕ} (k : Fin 3 → ZMod L) : ℝ :=
  if ep3 k = 0 ∨ ep3 k = 12 then (L : ℝ) ^ 3 else
    Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt (ep3 k) + 1 / Real.sqrt (12 - ep3 k))

/-- lattice Fourier coefficients of a smooth field -/
def gh (L : ℕ) [NeZero L] (g : Point → Point) (k : Site L) (i : Fin 3) : ℂ :=
  (∑ x : Site L, (g (position x) i : ℂ) * pw (-k) x) / (L : ℂ) ^ 3

end

end D3

end

/-! ### part Defs2 -/
section

open Finset Dimer3D Classical

namespace D3

/-- lattice Laplacian -/
noncomputable def lap {L : ℕ} (u : Site L → ℂ) (x : Site L) : ℂ :=
  ∑ i : Fin 3, (u (x + unit i) + u (x - unit i) - 2 * u x)

/-- the second factor in the Bogoliubov inequality for the pair operator with in-plane mode `m`,
momentum `θ` along the transfer direction -/
noncomputable def QQ (L : ℕ) [NeZero L] (m : Pl L) (θ : ℝ) : ℝ :=
  2 * ∑ r ∈ range (L / 2),
    ((Matrix.trace ((YY m).conjTranspose * W L ^ (2 * r) * YY m * W L ^ (L - 2 * r))).re +
     (Matrix.trace ((YY m).conjTranspose * W L ^ (2 * r + 2) * YY m * W L ^ (L - (2 * r + 2)))).re +
     2 * Real.cos θ * (Matrix.trace ((YY m).conjTranspose * W L ^ (2 * r + 1) * YY m * W L ^ (L - (2 * r + 1)))).re)

end D3

end

/-! ### part TH -/
section

open Finset Matrix

namespace D3

/-- `t`-th letter of the alternating word with parity offset `b` and labels `h` -/
noncomputable def th_B {n J : Type*} (M : J → Matrix n n ℂ) (b : ℕ) (h : ℕ → J) (t : ℕ) :
    Matrix n n ℂ :=
  if Even (t + b) then M (h t) else (M (h t))ᴴ

/-- product of the first `k` letters of the alternating word -/
noncomputable def th_P {n J : Type*} [Fintype n] [DecidableEq n] (M : J → Matrix n n ℂ)
    (b : ℕ) (h : ℕ → J) (k : ℕ) : Matrix n n ℂ :=
  ((List.range k).map (th_B M b h)).prod

theorem th_B_congr {n J : Type*} (M : J → Matrix n n ℂ) {b b' : ℕ} {h h' : ℕ → J} {t t' : ℕ}
    (hb : (t + b) % 2 = (t' + b') % 2) (hh : h t = h' t') : th_B M b h t = th_B M b' h' t' := by
  unfold th_B
  have hiff : Even (t + b) ↔ Even (t' + b') := by
    rw [Nat.even_iff, Nat.even_iff, hb]
  rw [hh]
  by_cases hE : Even (t + b)
  · rw [ite_eq_left hE, ite_eq_left (hiff.1 hE)]
  · rw [ite_eq_right hE, ite_eq_right (fun hE' => hE (hiff.2 hE'))]

theorem th_B_star {n J : Type*} (M : J → Matrix n n ℂ) {b b' : ℕ} {h h' : ℕ → J} {t t' : ℕ}
    (hb : (t + b) % 2 = (t' + b' + 1) % 2) (hh : h t = h' t') :
    (th_B M b h t)ᴴ = th_B M b' h' t' := by
  unfold th_B
  have hiff : Even (t + b) ↔ ¬ Even (t' + b') := by
    rw [Nat.even_iff, Nat.even_iff]; omega
  rw [hh]
  by_cases hE : Even (t + b)
  · rw [ite_eq_left hE, ite_eq_right (hiff.1 hE)]
  · have hE' : Even (t' + b') := by
      by_contra hcon
      exact hE (hiff.2 hcon)
    rw [ite_eq_right hE, ite_eq_left hE', conjTranspose_conjTranspose]

section
variable {n J : Type*} [Fintype n] [DecidableEq n] (M : J → Matrix n n ℂ)

theorem th_P_congr {b b' k : ℕ} {h h' : ℕ → J} (hb : b % 2 = b' % 2)
    (hh : ∀ t < k, h t = h' t) : th_P M b h k = th_P M b' h' k := by
  unfold th_P
  congr 1
  apply List.map_congr_left
  intro t ht
  exact th_B_congr M (by omega) (hh t (List.mem_range.1 ht))

theorem th_P_zero (b : ℕ) (h : ℕ → J) : th_P M b h 0 = 1 := by
  simp [th_P]

theorem th_P_succ (b : ℕ) (h : ℕ → J) (k : ℕ) :
    th_P M b h (k + 1) = th_P M b h k * th_B M b h k := by
  simp [th_P, List.range_succ]

theorem th_P_add (b : ℕ) (h : ℕ → J) (k l : ℕ) :
    th_P M b h (k + l) = th_P M b h k * th_P M (b + k) (fun t => h (k + t)) l := by
  induction l with
  | zero => simp [th_P_zero]
  | succ l ih =>
    rw [← add_assoc, th_P_succ, ih, th_P_succ, Matrix.mul_assoc]
    congr 2
    exact th_B_congr M (by omega) rfl

theorem th_P_one (b : ℕ) (h : ℕ → J) : th_P M b h 1 = th_B M b h 0 := by
  rw [show (1 : ℕ) = 0 + 1 from rfl, th_P_succ, th_P_zero, Matrix.one_mul]

/-- adjoint of an alternating word: reversed labels, shifted parity -/
theorem th_P_star (b : ℕ) (h : ℕ → J) (k : ℕ) :
    (th_P M b h k)ᴴ = th_P M (b + k) (fun t => h (k - 1 - t)) k := by
  induction k with
  | zero => simp [th_P_zero]
  | succ k ih =>
    rw [th_P_succ, conjTranspose_mul, ih, add_comm k 1, th_P_add, th_P_one]
    congr 1
    · exact th_B_star M (by omega) (by simp)
    · apply th_P_congr M (by omega)
      intro t _
      congr 1
      omega

omit [DecidableEq n] in
/-- Cauchy--Schwarz for the trace pairing -/
theorem th_cs (X Y : Matrix n n ℂ) :
    ‖trace (X * Y)‖ ^ 2 ≤ ‖trace (X * Xᴴ)‖ * ‖trace (Yᴴ * Y)‖ := by
  have hX : trace (X * Xᴴ) = ((∑ i, ∑ k, ‖X i k‖ ^ 2 : ℝ) : ℂ) := by
    simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, conjTranspose_apply]
    push_cast
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun k _ => ?_
    exact Complex.mul_conj' (X i k)
  have hY : trace (Yᴴ * Y) = ((∑ i, ∑ k, ‖Y k i‖ ^ 2 : ℝ) : ℂ) := by
    simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, conjTranspose_apply]
    push_cast
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun k _ => ?_
    exact Complex.conj_mul' (Y k i)
  have hX0 : (0 : ℝ) ≤ ∑ i, ∑ k, ‖X i k‖ ^ 2 :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun k _ => sq_nonneg _
  have hY0 : (0 : ℝ) ≤ ∑ i, ∑ k, ‖Y k i‖ ^ 2 :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun k _ => sq_nonneg _
  rw [hX, hY, Complex.norm_real, Complex.norm_real, Real.norm_of_nonneg hX0,
    Real.norm_of_nonneg hY0]
  have h1 : ‖trace (X * Y)‖ ≤ ∑ p : n × n, ‖X p.1 p.2‖ * ‖Y p.2 p.1‖ := by
    simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply]
    rw [Fintype.sum_prod_type]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)
    exact (norm_mul _ _).le
  have h2 := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (n × n))
    (fun p => ‖X p.1 p.2‖) (fun p => ‖Y p.2 p.1‖)
  have h3 : ∑ p : n × n, ‖X p.1 p.2‖ ^ 2 = ∑ i, ∑ k, ‖X i k‖ ^ 2 := Fintype.sum_prod_type _
  have h4 : ∑ p : n × n, ‖Y p.2 p.1‖ ^ 2 = ∑ i, ∑ k, ‖Y k i‖ ^ 2 := Fintype.sum_prod_type _
  rw [h3, h4] at h2
  exact (pow_le_pow_left₀ (norm_nonneg _) h1 2).trans h2

/-- norm of the trace of the alternating word of length `2 m` -/
noncomputable def th_F (m b : ℕ) (h : ℕ → J) : ℝ := ‖trace (th_P M b h (2 * m))‖

theorem th_F_nonneg (m b : ℕ) (h : ℕ → J) : 0 ≤ th_F M m b h := norm_nonneg _

theorem th_F_congr {m b b' : ℕ} {h h' : ℕ → J} (hb : b % 2 = b' % 2)
    (hh : ∀ t < 2 * m, h t = h' t) : th_F M m b h = th_F M m b' h' := by
  unfold th_F
  rw [th_P_congr M hb hh]

/-- reflection of the first half -/
theorem th_XX (m b : ℕ) (h : ℕ → J) :
    th_P M b h m * (th_P M b h m)ᴴ =
      th_P M b (fun t => if t < m then h t else h (2 * m - 1 - t)) (2 * m) := by
  rw [two_mul, th_P_add, th_P_star]
  congr 1
  · apply th_P_congr M rfl
    intro t ht
    simp [ht]
  · apply th_P_congr M rfl
    intro t ht
    have h1 : ¬ (m + t < m) := by omega
    simp only [h1, ite_false]
    congr 1
    omega

/-- reflection of the second half -/
theorem th_YY (m b : ℕ) (h : ℕ → J) :
    (th_P M (b + m) (fun t => h (m + t)) m)ᴴ * th_P M (b + m) (fun t => h (m + t)) m =
      th_P M b (fun t => if t < m then h (2 * m - 1 - t) else h t) (2 * m) := by
  rw [two_mul, th_P_add, th_P_star]
  congr 1
  · apply th_P_congr M (by omega)
    intro t ht
    simp only [ht, ite_true]
    congr 1
    omega
  · apply th_P_congr M rfl
    intro t ht
    have h1 : ¬ (m + t < m) := by omega
    simp only [h1, ite_false]

/-- reflection positivity -/
theorem th_reflect (m b : ℕ) (h : ℕ → J) :
    th_F M m b h ^ 2 ≤ th_F M m b (fun t => if t < m then h t else h (2 * m - 1 - t)) *
      th_F M m b (fun t => if t < m then h (2 * m - 1 - t) else h t) := by
  unfold th_F
  rw [← th_XX, ← th_YY]
  have h1 : th_P M b h (2 * m) = th_P M b h m * th_P M (b + m) (fun t => h (m + t)) m := by
    rw [two_mul, th_P_add]
  rw [h1]
  exact th_cs _ _

/-- rotation by one step (cyclicity of the trace) -/
theorem th_rot (m b : ℕ) (hm : 0 < m) (h : ℕ → J) :
    th_F M m b h = th_F M m (b + 1) (fun t => if t + 1 < 2 * m then h (t + 1) else h 0) := by
  unfold th_F
  obtain ⟨k, hk⟩ : ∃ k, 2 * m = k + 1 := ⟨2 * m - 1, by omega⟩
  have hL : th_P M b h (2 * m) =
      th_B M b h 0 * th_P M (b + 1) (fun t => h (1 + t)) k := by
    rw [hk, add_comm k 1, th_P_add, th_P_one]
  have hR : th_P M (b + 1) (fun t => if t + 1 < 2 * m then h (t + 1) else h 0) (2 * m) =
      th_P M (b + 1) (fun t => h (1 + t)) k * th_B M b h 0 := by
    rw [hk, th_P_succ]
    congr 1
    · apply th_P_congr M rfl
      intro t ht
      have h1 : t + 1 < k + 1 := by omega
      simp only [h1, ite_true]
      congr 1
      omega
    · have h1 : ¬ (k + 1 < k + 1) := by omega
      apply th_B_congr M (by omega)
      simp only [h1, ite_false]
  rw [hL, hR, trace_mul_comm]

/-- existence of a maximiser -/
theorem th_exists_max [Finite J] [Nonempty J] (m : ℕ) :
    ∃ (b : ℕ) (h : ℕ → J), ∀ (b' : ℕ) (h' : ℕ → J), th_F M m b' h' ≤ th_F M m b h := by
  classical
  let j₀ : J := Classical.arbitrary J
  let ext : (Fin (2 * m) → J) → ℕ → J := fun g t => if ht : t < 2 * m then g ⟨t, ht⟩ else j₀
  obtain ⟨p, hp⟩ := Finite.exists_max
    (fun p : Fin 2 × (Fin (2 * m) → J) => th_F M m (p.1 : ℕ) (ext p.2))
  refine ⟨(p.1 : ℕ), ext p.2, fun b' h' => ?_⟩
  have h1 := hp (⟨b' % 2, Nat.mod_lt _ (by norm_num)⟩, fun t => h' t)
  refine le_trans (le_of_eq ?_) h1
  apply th_F_congr M
  · simp
  · intro t ht
    simp [ext, ht]

/-- reflecting a maximiser gives a maximiser -/
theorem th_max_reflect (m b : ℕ) (h : ℕ → J)
    (hmax : ∀ (b' : ℕ) (h' : ℕ → J), th_F M m b' h' ≤ th_F M m b h) :
    ∀ (b' : ℕ) (h' : ℕ → J), th_F M m b' h' ≤
      th_F M m b (fun t => if t < m then h t else h (2 * m - 1 - t)) := by
  intro b' h'
  refine (hmax b' h').trans ?_
  have h1 := th_reflect M m b h
  have h2 := hmax b (fun t => if t < m then h (2 * m - 1 - t) else h t)
  have h3 := th_F_nonneg M m b h
  have h4 := th_F_nonneg M m b (fun t => if t < m then h t else h (2 * m - 1 - t))
  rcases h3.eq_or_lt with h5 | h5
  · rw [← h5]; exact h4
  · have h6 := h1.trans (mul_le_mul_of_nonneg_left h2 h4)
    rw [pow_two] at h6
    exact le_of_mul_le_mul_right h6 h5

/-- there is a maximiser which is constant on the block `[m - l, m)` -/
theorem th_block [Finite J] [Nonempty J] (m : ℕ) (l : ℕ) (hl : 1 ≤ l) (hlm : l ≤ m) :
    ∃ (b : ℕ) (h : ℕ → J) (j : J), (∀ (b' : ℕ) (h' : ℕ → J), th_F M m b' h' ≤ th_F M m b h) ∧
      ∀ t, m - l ≤ t → t < m → h t = j := by
  induction l, hl using Nat.le_induction with
  | base =>
    obtain ⟨b, h, hmax⟩ := th_exists_max M m
    refine ⟨b, h, h (m - 1), hmax, fun t h1 h2 => ?_⟩
    congr 1
    omega
  | succ l hl ih =>
    obtain ⟨b, h, j, hmax, hconst⟩ := ih (by omega)
    have h1 := th_max_reflect M m b h hmax
    rw [th_rot M m b (by omega)] at h1
    refine ⟨_, _, j, h1, fun t ht1 ht2 => ?_⟩
    have ht3 : t + 1 < 2 * m := by omega
    simp only [ht3, ite_true]
    by_cases ht4 : t + 1 < m
    · simp only [ht4, ite_true]
      exact hconst _ (by omega) (by omega)
    · simp only [ht4, ite_false]
      exact hconst _ (by omega) (by omega)

/-- a constant maximiser with parity offset zero -/
theorem th_const [Finite J] [Nonempty J] (m : ℕ) (hm : 0 < m) :
    ∃ j : J, ∀ (b' : ℕ) (h' : ℕ → J), th_F M m b' h' ≤ th_F M m 0 (fun _ => j) := by
  obtain ⟨b, h, j, hmax, hconst⟩ := th_block M m m hm le_rfl
  have h1 := th_max_reflect M m b h hmax
  refine ⟨j, fun b' h' => (h1 b' h').trans (le_of_eq ?_)⟩
  have h2 : th_F M m b (fun t => if t < m then h t else h (2 * m - 1 - t)) =
      th_F M m b (fun _ => j) := by
    apply th_F_congr M rfl
    intro t ht
    by_cases ht4 : t < m
    · simp only [ht4, ite_true]
      exact hconst _ (by omega) (by omega)
    · simp only [ht4, ite_false]
      exact hconst _ (by omega) (by omega)
  rw [h2]
  rcases Nat.mod_two_eq_zero_or_one b with hb | hb
  · exact th_F_congr M (by omega) (fun _ _ => rfl)
  · rw [th_rot M m b hm]
    apply th_F_congr M (by omega)
    intro t _
    simp

end

/-- max form of the trace Hölder inequality for alternating products (reflection positivity) -/
theorem trace_holder_max {n J : Type*} [Fintype n] [DecidableEq n] [Fintype J] [Nonempty J]
    (m : ℕ) (hm : 0 < m) (M : J → Matrix n n ℂ) (h : ℕ → J) :
    ∃ j, ‖trace ((List.range (2 * m)).map (fun t => if Even t then M (h t) else (M (h t))ᴴ)).prod‖ ≤
      ‖trace ((List.range (2 * m)).map (fun t => if Even t then M j else (M j)ᴴ)).prod‖ := by
  obtain ⟨j, hj⟩ := th_const M m hm
  exact ⟨j, hj 0 h⟩

end D3

end

/-! ### part SP -/
section

open Finset Matrix

namespace D3

/-! ### Scalar facts -/

lemma sp_exp_pow (l : ℕ) (θ : ℝ) (hθ : ∃ k : ℤ, θ * ((2 * l : ℕ) : ℝ) = 2 * Real.pi * k) :
    Complex.exp (θ * Complex.I) ^ (2 * l) = 1 := by
  obtain ⟨k, hk⟩ := hθ
  rw [← Complex.exp_nat_mul, Complex.exp_eq_one_iff]
  refine ⟨k, ?_⟩
  have h : (θ : ℂ) * ((2 * l : ℕ) : ℂ) = 2 * Real.pi * k := by exact_mod_cast hk
  linear_combination Complex.I * h

lemma sp_re_term (θ a b : ℝ) (t m : ℕ) :
    ((-(Complex.exp (θ * Complex.I) * (b : ℂ))) ^ t * (a : ℂ) ^ m).re =
      Real.cos (θ * t) * (-1) ^ t * (b ^ t * a ^ m) := by
  have h0 : (t : ℂ) * (θ * Complex.I) = ((θ * t : ℝ) : ℂ) * Complex.I := by push_cast; ring
  have h : (-(Complex.exp (θ * Complex.I) * (b : ℂ))) ^ t * (a : ℂ) ^ m =
      (((-1) ^ t * (b ^ t * a ^ m) : ℝ) : ℂ) *
        Complex.exp (((θ * t : ℝ) : ℂ) * Complex.I) := by
    rw [neg_pow, mul_pow, ← Complex.exp_nat_mul, h0]
    push_cast
    ring
  rw [h, Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re]
  ring

lemma sp_neg_one_pow_sub (l t : ℕ) (ht : t ≤ 2 * l) : (-1 : ℝ) ^ (2 * l - t) = (-1) ^ t := by
  have h1 : (-1 : ℝ) ^ (2 * l - t) * (-1) ^ t = 1 := by
    rw [← pow_add, Nat.sub_add_cancel ht, pow_mul]; simp
  have h2 : (-1 : ℝ) ^ t * (-1) ^ t = 1 := by
    rw [← pow_add, ← two_mul, pow_mul]; simp
  calc (-1 : ℝ) ^ (2 * l - t) = (-1 : ℝ) ^ (2 * l - t) * ((-1) ^ t * (-1) ^ t) := by
        rw [h2, mul_one]
    _ = (-1) ^ t := by rw [← mul_assoc, h1, one_mul]

lemma sp_cos_symm (l : ℕ) (θ : ℝ) (hθ : ∃ k : ℤ, θ * ((2 * l : ℕ) : ℝ) = 2 * Real.pi * k)
    (t : ℕ) (ht : t ≤ 2 * l) :
    Real.cos (θ * ((2 * l - t : ℕ) : ℝ)) * (-1) ^ (2 * l - t) =
      Real.cos (θ * t) * (-1) ^ t := by
  obtain ⟨k, hk⟩ := hθ
  have h1 : Real.cos (θ * ((2 * l - t : ℕ) : ℝ)) = Real.cos (θ * t) := by
    have h : θ * ((2 * l - t : ℕ) : ℝ) = k * (2 * Real.pi) - θ * t := by
      rw [Nat.cast_sub ht, mul_sub, hk]; ring
    rw [h, Real.cos_int_mul_two_pi_sub]
  rw [h1, sp_neg_one_pow_sub l t ht]

/-- the modulus square of `a + e^{iθ} b` -/
lemma sp_D_eq (θ a b : ℝ) :
    ((a ^ 2 + b ^ 2 + 2 * Real.cos θ * (a * b) : ℝ) : ℂ) =
      (a + Complex.exp (θ * Complex.I) * b) *
        (a + (starRingEnd ℂ) (Complex.exp (θ * Complex.I)) * b) := by
  have hre : (Complex.exp (θ * Complex.I)).re = Real.cos θ := Complex.exp_ofReal_mul_I_re θ
  have him : (Complex.exp (θ * Complex.I)).im = Real.sin θ := Complex.exp_ofReal_mul_I_im θ
  have hcs := Real.sin_sq_add_cos_sq θ
  apply Complex.ext
  · simp only [Complex.mul_re, Complex.add_re, Complex.add_im, Complex.mul_im, Complex.ofReal_re,
      Complex.ofReal_im, Complex.conj_re, Complex.conj_im, hre, him]
    linear_combination (-b ^ 2) * hcs
  · simp only [Complex.mul_re, Complex.add_re, Complex.add_im, Complex.mul_im, Complex.ofReal_re,
      Complex.ofReal_im, Complex.conj_re, Complex.conj_im, hre, him]
    ring

lemma sp_conj_mul (θ : ℝ) :
    (starRingEnd ℂ) (Complex.exp (θ * Complex.I)) * Complex.exp (θ * Complex.I) = 1 := by
  have hre : (Complex.exp (θ * Complex.I)).re = Real.cos θ := Complex.exp_ofReal_mul_I_re θ
  have him : (Complex.exp (θ * Complex.I)).im = Real.sin θ := Complex.exp_ofReal_mul_I_im θ
  have hcs := Real.sin_sq_add_cos_sq θ
  apply Complex.ext
  · simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im, hre, him, Complex.one_re]
    linear_combination hcs
  · simp only [Complex.mul_im, Complex.conj_re, Complex.conj_im, hre, him, Complex.one_im]
    ring

lemma sp_neg_mul_pow (l : ℕ) (z : ℂ) (hz : z ^ (2 * l) = 1) (b : ℂ) :
    (-(z * b)) ^ (2 * l) = b ^ (2 * l) := by
  rw [Even.neg_pow (even_two_mul l), mul_pow, hz, one_mul]

/-- twisted geometric sum -/
lemma sp_S (l : ℕ) (θ : ℝ) (hz : Complex.exp (θ * Complex.I) ^ (2 * l) = 1) (a b : ℝ) :
    (a ^ 2 + b ^ 2 + 2 * Real.cos θ * (a * b)) *
      ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (b ^ t * a ^ (2 * l - t)) =
      a * (a + b * Real.cos θ) * (a ^ (2 * l) - b ^ (2 * l)) := by
  have hre : (Complex.exp (θ * Complex.I)).re = Real.cos θ := Complex.exp_ofReal_mul_I_re θ
  have hD := sp_D_eq θ a b
  have h3 := sp_neg_mul_pow l _ hz (b : ℂ)
  have hS : ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (b ^ t * a ^ (2 * l - t)) =
      ((a : ℂ) * ∑ t ∈ range (2 * l), (-(Complex.exp (θ * Complex.I) * b)) ^ t *
        (a : ℂ) ^ (2 * l - 1 - t)).re := by
    rw [Finset.mul_sum, Complex.re_sum]
    refine Finset.sum_congr rfl fun t ht => ?_
    have ht' := Finset.mem_range.mp ht
    rw [← sp_re_term]
    congr 1
    have h : 2 * l - t = (2 * l - 1 - t) + 1 := by omega
    rw [h, pow_succ]; ring
  have h2 := geom_sum₂_mul (-(Complex.exp (θ * Complex.I) * b)) (a : ℂ) (2 * l)
  rw [h3] at h2
  rw [hS, ← Complex.re_ofReal_mul, hD]
  generalize (∑ t ∈ range (2 * l), (-(Complex.exp (θ * Complex.I) * b)) ^ t *
        (a : ℂ) ^ (2 * l - 1 - t)) = P at h2 ⊢
  have h4 : ((a : ℂ) + Complex.exp (θ * Complex.I) * b) *
        (a + (starRingEnd ℂ) (Complex.exp (θ * Complex.I)) * b) * (a * P) =
      ((a * (a ^ (2 * l) - b ^ (2 * l)) : ℝ) : ℂ) *
        (a + (starRingEnd ℂ) (Complex.exp (θ * Complex.I)) * b) := by
    push_cast
    linear_combination (-(a : ℂ) * (a + (starRingEnd ℂ) (Complex.exp (θ * Complex.I)) * b)) * h2
  rw [h4, Complex.re_ofReal_mul]
  have h5 : ((a : ℂ) + (starRingEnd ℂ) (Complex.exp (θ * Complex.I)) * b).re =
      a + b * Real.cos θ := by
    simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
      Complex.conj_re, hre]
    ring
  rw [h5]; ring

/-- shifted twisted geometric sum -/
lemma sp_V (l : ℕ) (hl : 0 < l) (θ : ℝ) (hz : Complex.exp (θ * Complex.I) ^ (2 * l) = 1)
    (a b : ℝ) :
    (a ^ 2 + b ^ 2 + 2 * Real.cos θ * (a * b)) *
      ∑ k ∈ Ico 1 (2 * l), Real.cos (θ * k) * (-1) ^ k * (b ^ (k - 1) * a ^ (2 * l - k - 1)) =
      -(Real.cos θ * (a ^ (2 * l) + b ^ (2 * l)) + a * b ^ (2 * l - 1) + a ^ (2 * l - 1) * b) := by
  have hre : (Complex.exp (θ * Complex.I)).re = Real.cos θ := Complex.exp_ofReal_mul_I_re θ
  have hD := sp_D_eq θ a b
  have hcj := sp_conj_mul θ
  obtain ⟨n, hn⟩ : ∃ n, 2 * l = n + 1 := ⟨2 * l - 1, by omega⟩
  have hS : ∑ k ∈ Ico 1 (2 * l), Real.cos (θ * k) * (-1) ^ k *
        (b ^ (k - 1) * a ^ (2 * l - k - 1)) =
      (-Complex.exp (θ * Complex.I) * ∑ t ∈ range n, (-(Complex.exp (θ * Complex.I) * b)) ^ t *
        (a : ℂ) ^ (n - 1 - t)).re := by
    rw [Finset.sum_Ico_eq_sum_range, Finset.mul_sum, Complex.re_sum]
    have h : 2 * l - 1 = n := by omega
    rw [h]
    refine Finset.sum_congr rfl fun t ht => ?_
    have ht' := Finset.mem_range.mp ht
    have h1 := sp_re_term θ a 1 (1 + t) (n - 1 - t)
    have e1 : 1 + t - 1 = t := by omega
    have e2 : 2 * l - (1 + t) - 1 = n - 1 - t := by omega
    rw [e1, e2]
    have h2 : -Complex.exp (θ * Complex.I) * ((-(Complex.exp (θ * Complex.I) * b)) ^ t *
        (a : ℂ) ^ (n - 1 - t)) = ((b ^ t : ℝ) : ℂ) *
        ((-(Complex.exp (θ * Complex.I) * ((1 : ℝ) : ℂ))) ^ (1 + t) * (a : ℂ) ^ (n - 1 - t)) := by
      push_cast
      rw [neg_pow (Complex.exp (θ * Complex.I) * b), mul_pow, mul_one,
        neg_pow (Complex.exp (θ * Complex.I)), pow_add, pow_add]
      ring
    rw [h2, Complex.re_ofReal_mul, h1]
    ring
  have h2 := geom_sum₂_mul (-(Complex.exp (θ * Complex.I) * b)) (a : ℂ) n
  -- `z (-(z b))^n = - b^n`
  have h3 : Complex.exp (θ * Complex.I) * (-(Complex.exp (θ * Complex.I) * b)) ^ n =
      -(b : ℂ) ^ n := by
    have hodd : Odd n := by
      rcases Nat.even_or_odd n with h | h
      · exfalso
        obtain ⟨m, hm⟩ := h
        omega
      · exact h
    rw [Odd.neg_pow hodd, mul_pow]
    rw [hn, pow_succ] at hz
    linear_combination (-(b : ℂ) ^ n) * hz
  have hn' : 2 * l - 1 = n := by omega
  rw [hS, ← Complex.re_ofReal_mul, hD, hn', hn]
  generalize (∑ t ∈ range n, (-(Complex.exp (θ * Complex.I) * b)) ^ t *
        (a : ℂ) ^ (n - 1 - t)) = P at h2 ⊢
  generalize hz' : Complex.exp (θ * Complex.I) = z at *
  have h4 : ((a : ℂ) + z * b) * (a + (starRingEnd ℂ) z * b) * (-z * P) =
      -(((a ^ (n + 1) : ℝ) : ℂ) * z + ((b ^ (n + 1) : ℝ) : ℂ) * (starRingEnd ℂ) z +
        ((a * b ^ n + a ^ n * b : ℝ) : ℂ)) := by
    push_cast
    linear_combination (z * (a + (starRingEnd ℂ) z * b)) * h2 +
      (a + (starRingEnd ℂ) z * b) * h3 - (a : ℂ) ^ n * b * hcj
  rw [h4]
  simp only [Complex.neg_re, Complex.add_re, Complex.re_ofReal_mul, Complex.conj_re, hre,
    Complex.ofReal_re]
  ring

/-- density argument: a continuous function nonnegative off two points is nonnegative -/
lemma sp_dense_nonneg (f : ℝ → ℝ) (hf : Continuous f) (u v : ℝ)
    (h : ∀ a, a ≠ u → a ≠ v → 0 ≤ f a) (a : ℝ) : 0 ≤ f a := by
  have hd : Dense (({u, v} : Set ℝ)ᶜ) :=
    Set.Countable.dense_compl ℝ (Set.toFinite {u, v}).countable
  have hc : IsClosed {x : ℝ | 0 ≤ f x} := isClosed_le continuous_const hf
  have hsub : (({u, v} : Set ℝ)ᶜ) ⊆ {x : ℝ | 0 ≤ f x} := by
    intro x hx
    simp only [Set.mem_compl_iff, Set.mem_insert_iff, Set.mem_singleton_iff, not_or] at hx
    exact h x hx.1 hx.2
  have := hc.closure_subset_iff.mpr hsub (hd a)
  exact this

/-- `(a² - b²)(a^{2l} - b^{2l}) ≥ 0` -/
lemma sp_mul_nonneg (l : ℕ) (a b : ℝ) :
    0 ≤ (a ^ 2 - b ^ 2) * (a ^ (2 * l) - b ^ (2 * l)) := by
  rw [pow_mul, pow_mul]
  rcases le_total (a ^ 2) (b ^ 2) with h | h
  · have := pow_le_pow_left₀ (sq_nonneg a) h l
    exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
  · have := pow_le_pow_left₀ (sq_nonneg b) h l
    exact mul_nonneg (by linarith) (by linarith)

lemma sp_D_nonneg (θ a b : ℝ) : 0 ≤ a ^ 2 + b ^ 2 + 2 * Real.cos θ * (a * b) := by
  have h1 := Real.cos_sq_le_one θ
  nlinarith [sq_nonneg (a + b * Real.cos θ), mul_nonneg (sq_nonneg b) (sub_nonneg.mpr h1)]

lemma sp_D_pos (θ a b : ℝ) (h : a ≠ -(b * Real.cos θ)) :
    0 < a ^ 2 + b ^ 2 + 2 * Real.cos θ * (a * b) := by
  have h1 := Real.cos_sq_le_one θ
  have h2 : 0 < (a + b * Real.cos θ) ^ 2 := by
    apply sq_pos_of_ne_zero
    intro h3
    exact h (by linarith)
  nlinarith [mul_nonneg (sq_nonneg b) (sub_nonneg.mpr h1)]

/-- the symmetrised kernel of the first factor, multiplied by `|a + e^{iθ} b|²` -/
lemma sp_K_mul (l : ℕ) (θ : ℝ) (hz : Complex.exp (θ * Complex.I) ^ (2 * l) = 1) (a b : ℝ) :
    (a ^ 2 + b ^ 2 + 2 * Real.cos θ * (a * b)) *
      (∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (b ^ t * a ^ (2 * l - t)) +
        ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (a ^ t * b ^ (2 * l - t))) =
      (a ^ 2 - b ^ 2) * (a ^ (2 * l) - b ^ (2 * l)) := by
  have h1 := sp_S l θ hz a b
  have h2 := sp_S l θ hz b a
  linear_combination h1 + h2

/-- the symmetrised kernel of the first factor is nonnegative -/
lemma sp_K_nonneg (l : ℕ) (θ : ℝ) (hz : Complex.exp (θ * Complex.I) ^ (2 * l) = 1) (a b : ℝ) :
    0 ≤ ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (b ^ t * a ^ (2 * l - t)) +
        ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (a ^ t * b ^ (2 * l - t)) := by
  refine sp_dense_nonneg (fun a => ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t *
      (b ^ t * a ^ (2 * l - t)) + ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t *
      (a ^ t * b ^ (2 * l - t))) (by fun_prop) (-(b * Real.cos θ)) (-(b * Real.cos θ)) ?_ a
  intro a ha _
  have hD := sp_D_pos θ a b ha
  have h := sp_mul_nonneg l a b
  rw [← sp_K_mul l θ hz a b] at h
  exact (mul_nonneg_iff_of_pos_left hD).mp h

/-- the kernel for `mono_abs` is nonnegative -/
lemma sp_R_nonneg (l : ℕ) (hl : 0 < l) (θ : ℝ)
    (hz : Complex.exp (θ * Complex.I) ^ (2 * l) = 1) (a b : ℝ) :
    0 ≤ ∑ k ∈ Ico 1 (2 * l), (-1) ^ k * (Real.cos (θ * k) - 1) *
      (b ^ (k - 1) * a ^ (2 * l - k - 1)) := by
  refine sp_dense_nonneg (fun a => ∑ k ∈ Ico 1 (2 * l), (-1) ^ k * (Real.cos (θ * k) - 1) *
      (b ^ (k - 1) * a ^ (2 * l - k - 1))) (by fun_prop) (-(b * Real.cos θ))
      (-(b * Real.cos 0)) ?_ a
  intro a ha hb
  have hD1 := sp_D_pos θ a b ha
  have hD0 := sp_D_pos 0 a b hb
  have hz0 : Complex.exp (((0 : ℝ) : ℂ) * Complex.I) ^ (2 * l) = 1 := by simp
  have h1 := sp_V l hl θ hz a b
  have h0 := sp_V l hl 0 hz0 a b
  have hR : ∑ k ∈ Ico 1 (2 * l), (-1) ^ k * (Real.cos (θ * k) - 1) *
      (b ^ (k - 1) * a ^ (2 * l - k - 1)) =
      ∑ k ∈ Ico 1 (2 * l), Real.cos (θ * k) * (-1) ^ k * (b ^ (k - 1) * a ^ (2 * l - k - 1)) -
      ∑ k ∈ Ico 1 (2 * l), Real.cos (0 * k) * (-1) ^ k * (b ^ (k - 1) * a ^ (2 * l - k - 1)) := by
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [zero_mul, Real.cos_zero]; ring
  show 0 ≤ ∑ k ∈ Ico 1 (2 * l), (-1) ^ k * (Real.cos (θ * k) - 1) *
      (b ^ (k - 1) * a ^ (2 * l - k - 1))
  rw [hR]
  generalize (∑ k ∈ Ico 1 (2 * l), Real.cos (θ * k) * (-1) ^ k *
    (b ^ (k - 1) * a ^ (2 * l - k - 1))) = V1 at h1 ⊢
  generalize (∑ k ∈ Ico 1 (2 * l), Real.cos (0 * k) * (-1) ^ k *
    (b ^ (k - 1) * a ^ (2 * l - k - 1))) = V0 at h0 ⊢
  have hm := sp_mul_nonneg l a b
  obtain ⟨n, hn⟩ : ∃ n, 2 * l = n + 1 := ⟨2 * l - 1, by omega⟩
  have hn' : 2 * l - 1 = n := by omega
  rw [hn', hn] at h1 h0
  rw [hn] at hm
  rw [Real.cos_zero] at h0 hD0
  have hc : 0 ≤ 1 - Real.cos θ := by linarith [Real.cos_le_one θ]
  have key : (a ^ 2 + b ^ 2 + 2 * Real.cos θ * (a * b)) * (a ^ 2 + b ^ 2 + 2 * 1 * (a * b)) *
      (V1 - V0) = (1 - Real.cos θ) * ((a ^ 2 - b ^ 2) * (a ^ (n + 1) - b ^ (n + 1))) := by
    linear_combination (a ^ 2 + b ^ 2 + 2 * 1 * (a * b)) * h1 -
      (a ^ 2 + b ^ 2 + 2 * Real.cos θ * (a * b)) * h0
  have h2 := mul_nonneg hc hm
  rw [← key] at h2
  exact (mul_nonneg_iff_of_pos_left (mul_pos hD1 hD0)).mp h2

/-- scalar inequality behind `pair_pos`, ordered case -/
lemma sp_pair_aux (l : ℕ) (α : ℝ) (c : ℕ → ℝ)
    (hc : ∀ r ∈ Set.Icc (-1 : ℝ) 1, 0 ≤ α * (1 - r ^ (2 * l)) * (1 - r ^ 2) +
      ∑ t ∈ range (2 * l), c t * (r ^ (t + 1) + r ^ (2 * l - t + 1)))
    (x y w w' : ℝ) (hw : 0 ≤ w) (h : w * y ^ 2 = x ^ 2 * w')
    (hxy : |y| ≤ |x|) :
    0 ≤ w * (α * (x ^ (2 * l) - y ^ (2 * l)) +
        ∑ t ∈ range (2 * l), c t * (y ^ (t + 1) * x ^ (2 * l - t - 1))) +
      w' * (α * (y ^ (2 * l) - x ^ (2 * l)) +
        ∑ t ∈ range (2 * l), c t * (x ^ (t + 1) * y ^ (2 * l - t - 1))) := by
  by_cases hx : x = 0
  · have hy : y = 0 := by
      rw [hx, abs_zero] at hxy
      exact abs_nonpos_iff.mp hxy
    subst hx; subst hy
    simp
  · obtain ⟨r, hr⟩ : ∃ r, y = r * x := ⟨y / x, by field_simp⟩
    subst hr
    have hr1 : |r| ≤ 1 := by
      rw [abs_mul] at hxy
      have hx' : 0 < |x| := abs_pos.mpr hx
      nlinarith
    have hw' : w' = w * r ^ 2 := by
      have hx2 : x ^ 2 ≠ 0 := pow_ne_zero 2 hx
      apply mul_left_cancel₀ hx2
      rw [← h]; ring
    subst hw'
    have hsum : w * ∑ t ∈ range (2 * l), c t * ((r * x) ^ (t + 1) * x ^ (2 * l - t - 1)) +
        w * r ^ 2 * ∑ t ∈ range (2 * l), c t * (x ^ (t + 1) * (r * x) ^ (2 * l - t - 1)) =
        w * x ^ (2 * l) * ∑ t ∈ range (2 * l), c t * (r ^ (t + 1) + r ^ (2 * l - t + 1)) := by
      rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun t ht => ?_
      have ht' := Finset.mem_range.mp ht
      obtain ⟨m, hm⟩ : ∃ m, 2 * l = t + 1 + m := ⟨2 * l - t - 1, by omega⟩
      have e1 : 2 * l - t - 1 = m := by omega
      have e2 : 2 * l - t + 1 = m + 2 := by omega
      rw [e1, e2, hm]
      ring
    have hfin : w * (α * (x ^ (2 * l) - (r * x) ^ (2 * l)) +
        ∑ t ∈ range (2 * l), c t * ((r * x) ^ (t + 1) * x ^ (2 * l - t - 1))) +
      w * r ^ 2 * (α * ((r * x) ^ (2 * l) - x ^ (2 * l)) +
        ∑ t ∈ range (2 * l), c t * (x ^ (t + 1) * (r * x) ^ (2 * l - t - 1))) =
        w * x ^ (2 * l) * (α * (1 - r ^ (2 * l)) * (1 - r ^ 2) +
          ∑ t ∈ range (2 * l), c t * (r ^ (t + 1) + r ^ (2 * l - t + 1))) := by
      rw [mul_pow]
      linear_combination hsum
    rw [hfin]
    have hxl : 0 ≤ x ^ (2 * l) := by rw [pow_mul]; positivity
    exact mul_nonneg (mul_nonneg hw hxl) (hc r (abs_le.mp hr1))

/-- scalar inequality behind `pair_pos` -/
lemma sp_pair_scalar (l : ℕ) (α : ℝ) (c : ℕ → ℝ)
    (hc : ∀ r ∈ Set.Icc (-1 : ℝ) 1, 0 ≤ α * (1 - r ^ (2 * l)) * (1 - r ^ 2) +
      ∑ t ∈ range (2 * l), c t * (r ^ (t + 1) + r ^ (2 * l - t + 1)))
    (x y w w' : ℝ) (hw : 0 ≤ w) (hw' : 0 ≤ w') (h : w * y ^ 2 = x ^ 2 * w') :
    0 ≤ w * (α * (x ^ (2 * l) - y ^ (2 * l)) +
        ∑ t ∈ range (2 * l), c t * (y ^ (t + 1) * x ^ (2 * l - t - 1))) +
      w' * (α * (y ^ (2 * l) - x ^ (2 * l)) +
        ∑ t ∈ range (2 * l), c t * (x ^ (t + 1) * y ^ (2 * l - t - 1))) := by
  rcases le_total |y| |x| with hxy | hxy
  · exact sp_pair_aux l α c hc x y w w' hw h hxy
  · rw [add_comm]
    exact sp_pair_aux l α c hc y x w' w hw' (by linarith) hxy

/-- the kernel of the second factor of the Bogoliubov inequality -/
lemma sp_G_mul (l : ℕ) (a b : ℝ) :
    (a ^ 2 - b ^ 2) * ∑ r ∈ range l, (b ^ 2) ^ r * (a ^ 2) ^ (l - 1 - r) =
      a ^ (2 * l) - b ^ (2 * l) := by
  have h := geom_sum₂_mul (b ^ 2) (a ^ 2) l
  rw [pow_mul, pow_mul]
  linear_combination -h

lemma sp_G_nonneg (l : ℕ) (a b : ℝ) :
    0 ≤ ∑ r ∈ range l, (b ^ 2) ^ r * (a ^ 2) ^ (l - 1 - r) :=
  Finset.sum_nonneg fun _ _ => by positivity

lemma sp_Q_eq (l : ℕ) (θ a b : ℝ) :
    ∑ r ∈ range l, (b ^ (2 * r) * a ^ (2 * l - 2 * r) +
      b ^ (2 * r + 2) * a ^ (2 * l - (2 * r + 2)) +
      2 * Real.cos θ * (b ^ (2 * r + 1) * a ^ (2 * l - (2 * r + 1)))) =
    (a ^ 2 + b ^ 2 + 2 * Real.cos θ * (a * b)) *
      ∑ r ∈ range l, (b ^ 2) ^ r * (a ^ 2) ^ (l - 1 - r) := by
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun r hr => ?_
  have hr' := Finset.mem_range.mp hr
  obtain ⟨m, hm⟩ : ∃ m, l = r + 1 + m := ⟨l - r - 1, by omega⟩
  have e1 : 2 * l - 2 * r = 2 * m + 2 := by omega
  have e2 : 2 * l - (2 * r + 2) = 2 * m := by omega
  have e3 : 2 * l - (2 * r + 1) = 2 * m + 1 := by omega
  have e4 : l - 1 - r = m := by omega
  rw [e1, e2, e3, e4]
  ring

/-! ### Diagonalisation and trace formulas -/

lemma sp_diag {n : Type*} [Fintype n] [DecidableEq n] (W : Matrix n n ℂ) (hW : W.IsHermitian) :
    ∃ (U : Matrix n n ℂ) (ev : n → ℝ), Uᴴ * U = 1 ∧ U * Uᴴ = 1 ∧
      W = U * diagonal (fun i => (ev i : ℂ)) * Uᴴ := by
  refine ⟨hW.eigenvectorUnitary, hW.eigenvalues, ?_, ?_, ?_⟩
  · rw [← star_eq_conjTranspose]; exact Unitary.coe_star_mul_self _
  · rw [← star_eq_conjTranspose]; exact Unitary.coe_mul_star_self _
  · have h := hW.spectral_theorem
    rw [Unitary.conjStarAlgAut_apply] at h
    exact h

lemma sp_pow {n : Type*} [Fintype n] [DecidableEq n] (U : Matrix n n ℂ) (ev : n → ℝ)
    (h1 : Uᴴ * U = 1) (h2 : U * Uᴴ = 1) (m : ℕ) :
    (U * diagonal (fun i => (ev i : ℂ)) * Uᴴ) ^ m =
      U * diagonal (fun i => ((ev i ^ m : ℝ) : ℂ)) * Uᴴ := by
  induction m with
  | zero => simp [h2]
  | succ m ih =>
    rw [pow_succ, ih]
    have h3 : U * diagonal (fun i => ((ev i ^ m : ℝ) : ℂ)) * Uᴴ *
        (U * diagonal (fun i => (ev i : ℂ)) * Uᴴ) =
        U * (diagonal (fun i => ((ev i ^ m : ℝ) : ℂ)) * (Uᴴ * U) *
          diagonal (fun i => (ev i : ℂ))) * Uᴴ := by
      simp only [Matrix.mul_assoc]
    rw [h3, h1, Matrix.mul_one, diagonal_mul_diagonal]
    congr 3
    ext i
    push_cast
    ring

lemma sp_trace {n : Type*} [Fintype n] [DecidableEq n] (W U : Matrix n n ℂ) (ev : n → ℝ)
    (h1 : Uᴴ * U = 1) (h2 : U * Uᴴ = 1)
    (hW : W = U * diagonal (fun i => (ev i : ℂ)) * Uᴴ) (X Y : Matrix n n ℂ) (m k : ℕ) :
    trace (X * W ^ m * Y * W ^ k) =
      ∑ i, ∑ j, ((ev j ^ m * ev i ^ k : ℝ) : ℂ) * ((Uᴴ * X * U) i j * (Uᴴ * Y * U) j i) := by
  rw [hW, sp_pow U ev h1 h2, sp_pow U ev h1 h2]
  have h3 : trace (X * (U * diagonal (fun i => ((ev i ^ m : ℝ) : ℂ)) * Uᴴ) * Y *
        (U * diagonal (fun i => ((ev i ^ k : ℝ) : ℂ)) * Uᴴ)) =
      trace ((Uᴴ * X * U) * diagonal (fun i => ((ev i ^ m : ℝ) : ℂ)) *
        ((Uᴴ * Y * U) * diagonal (fun i => ((ev i ^ k : ℝ) : ℂ)))) := by
    rw [← Matrix.mul_assoc, Matrix.trace_mul_comm _ Uᴴ]
    simp only [Matrix.mul_assoc]
  rw [h3, Matrix.trace]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Matrix.diag_apply, Matrix.mul_apply]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Matrix.mul_diagonal, Matrix.mul_diagonal]
  push_cast
  ring

lemma sp_conj_entry {n : Type*} [Fintype n] (U X : Matrix n n ℂ) (i j : n) :
    (Uᴴ * Xᴴ * U) j i = (starRingEnd ℂ) ((Uᴴ * X * U) i j) := by
  have h : Uᴴ * Xᴴ * U = (Uᴴ * X * U)ᴴ := by
    simp only [conjTranspose_mul, conjTranspose_conjTranspose, Matrix.mul_assoc]
  rw [h, conjTranspose_apply]
  rfl

lemma sp_trace_re {n : Type*} [Fintype n] [DecidableEq n] (W U : Matrix n n ℂ) (ev : n → ℝ)
    (h1 : Uᴴ * U = 1) (h2 : U * Uᴴ = 1)
    (hW : W = U * diagonal (fun i => (ev i : ℂ)) * Uᴴ) (X : Matrix n n ℂ) (m k : ℕ) :
    (trace (X * W ^ m * Xᴴ * W ^ k)).re =
      ∑ i, ∑ j, ‖(Uᴴ * X * U) i j‖ ^ 2 * (ev j ^ m * ev i ^ k) := by
  rw [sp_trace W U ev h1 h2 hW, Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Complex.re_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [sp_conj_entry, Complex.mul_conj', Complex.re_ofReal_mul, ← Complex.ofReal_pow,
    Complex.ofReal_re]
  ring

lemma sp_trace_re' {n : Type*} [Fintype n] [DecidableEq n] (W U : Matrix n n ℂ) (ev : n → ℝ)
    (h1 : Uᴴ * U = 1) (h2 : U * Uᴴ = 1)
    (hW : W = U * diagonal (fun i => (ev i : ℂ)) * Uᴴ) (Y : Matrix n n ℂ) (m k : ℕ) :
    (trace (Yᴴ * W ^ m * Y * W ^ k)).re =
      ∑ i, ∑ j, ‖(Uᴴ * Y * U) j i‖ ^ 2 * (ev j ^ m * ev i ^ k) := by
  have h := sp_trace_re W U ev h1 h2 hW Yᴴ m k
  rw [conjTranspose_conjTranspose] at h
  rw [h]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  rw [sp_conj_entry, RCLike.norm_conj]

/-- exchange of the finite sum over the powers with the double sum over matrix entries -/
lemma sp_sum_swap {n ι : Type*} [Fintype n] (s : Finset ι) (N : n → n → ℝ) (c : ι → ℝ)
    (f : ι → n → n → ℝ) :
    ∑ t ∈ s, c t * ∑ i, ∑ j, N i j * f t i j = ∑ i, ∑ j, N i j * ∑ t ∈ s, c t * f t i j := by
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun t _ => ?_
  ring

lemma sp_trace_comm {n : Type*} [Fintype n] [DecidableEq n] (W X Y : Matrix n n ℂ) (L : ℕ) :
    trace ((X * Y - Y * X) * W ^ L) =
      trace (X * W ^ 0 * Y * W ^ L) - trace (X * W ^ L * Y * W ^ 0) := by
  rw [pow_zero, Matrix.mul_one, Matrix.mul_one, Matrix.sub_mul, trace_sub]
  congr 1
  rw [Matrix.mul_assoc Y X, Matrix.trace_mul_comm Y]

lemma sp_trace_comm_sum {n : Type*} [Fintype n] [DecidableEq n] (W U : Matrix n n ℂ) (ev : n → ℝ)
    (h1 : Uᴴ * U = 1) (h2 : U * Uᴴ = 1)
    (hW : W = U * diagonal (fun i => (ev i : ℂ)) * Uᴴ) (X Y : Matrix n n ℂ) (L : ℕ) :
    trace ((X * Y - Y * X) * W ^ L) =
      ∑ i, ∑ j, ((ev i ^ L - ev j ^ L : ℝ) : ℂ) * ((Uᴴ * X * U) i j * (Uᴴ * Y * U) j i) := by
  rw [sp_trace_comm, sp_trace W U ev h1 h2 hW, sp_trace W U ev h1 h2 hW,
    ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  push_cast
  ring

lemma sp_trace_comm_re {n : Type*} [Fintype n] [DecidableEq n] (W U : Matrix n n ℂ) (ev : n → ℝ)
    (h1 : Uᴴ * U = 1) (h2 : U * Uᴴ = 1)
    (hW : W = U * diagonal (fun i => (ev i : ℂ)) * Uᴴ) (X : Matrix n n ℂ) (L : ℕ) :
    (trace ((X * Xᴴ - Xᴴ * X) * W ^ L)).re =
      ∑ i, ∑ j, ‖(Uᴴ * X * U) i j‖ ^ 2 * (ev i ^ L - ev j ^ L) := by
  rw [sp_trace_comm, Complex.sub_re, sp_trace_re W U ev h1 h2 hW, sp_trace_re W U ev h1 h2 hW,
    ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  ring

/-- the first factor of the Bogoliubov inequality is symmetric under `t ↦ 2l - t` -/
lemma sp_symm {n : Type*} [Fintype n] [DecidableEq n] (W J : Matrix n n ℂ)
    (hJ : J * Jᴴ = Jᴴ * J) (l : ℕ) (θ : ℝ)
    (hθ : ∃ k : ℤ, θ * ((2 * l : ℕ) : ℝ) = 2 * Real.pi * k) :
    ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t *
        (trace (J * W ^ t * Jᴴ * W ^ (2 * l - t))).re =
      ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t *
        (trace (J * W ^ (2 * l - t) * Jᴴ * W ^ t)).re := by
  have hs0 : trace (J * W ^ (2 * l) * Jᴴ * W ^ 0) = trace (J * W ^ 0 * Jᴴ * W ^ (2 * l)) := by
    rw [pow_zero, Matrix.mul_one, Matrix.mul_one, hJ, Matrix.trace_mul_comm (J * W ^ (2 * l)),
      Matrix.mul_assoc]
  have e := Finset.sum_range_reflect (fun t : ℕ => Real.cos (θ * t) * (-1) ^ t *
        (trace (J * W ^ (2 * l - t) * Jᴴ * W ^ t)).re) (2 * l + 1)
  have e2 : ∑ j ∈ range (2 * l + 1), (fun t : ℕ => Real.cos (θ * t) * (-1) ^ t *
        (trace (J * W ^ (2 * l - t) * Jᴴ * W ^ t)).re) (2 * l + 1 - 1 - j) =
      ∑ t ∈ range (2 * l + 1), Real.cos (θ * t) * (-1) ^ t *
        (trace (J * W ^ t * Jᴴ * W ^ (2 * l - t))).re := by
    refine Finset.sum_congr rfl fun t ht => ?_
    have ht' : t ≤ 2 * l := by have := Finset.mem_range.mp ht; omega
    have e3 : 2 * l + 1 - 1 - t = 2 * l - t := by omega
    have e4 : 2 * l - (2 * l - t) = t := by omega
    simp only [e3, e4]
    rw [sp_cos_symm l θ hθ t ht']
  rw [e2, Finset.sum_range_succ, Finset.sum_range_succ, Nat.sub_self, hs0] at e
  linarith

/-- Bogoliubov type inequality for a Hermitian transfer matrix on a circle of even length `2l` -/
theorem bogoliubov {n : Type*} [Fintype n] [DecidableEq n] (W J Y : Matrix n n ℂ) (hW : W.IsHermitian)
    (hJ : J * Jᴴ = Jᴴ * J) (l : ℕ) (hl : 0 < l) (θ : ℝ)
    (hθ : ∃ k : ℤ, θ * ((2 * l : ℕ) : ℝ) = 2 * Real.pi * k) :
    ‖trace (W ^ (2 * l) * (J * Y - Y * J))‖ ^ 2 ≤
      (∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (trace (J * W ^ t * Jᴴ * W ^ (2 * l - t))).re) *
      (2 * ∑ r ∈ range l, ((trace (Yᴴ * W ^ (2 * r) * Y * W ^ (2 * l - 2 * r))).re +
        (trace (Yᴴ * W ^ (2 * r + 2) * Y * W ^ (2 * l - (2 * r + 2)))).re +
        2 * Real.cos θ * (trace (Yᴴ * W ^ (2 * r + 1) * Y * W ^ (2 * l - (2 * r + 1)))).re)) := by
  obtain ⟨U, ev, h1, h2, h3⟩ := sp_diag W hW
  have hz := sp_exp_pow l θ hθ
  have hsym := sp_symm W J hJ l θ hθ
  -- the first factor
  have hF1 : 2 * (∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t *
        (trace (J * W ^ t * Jᴴ * W ^ (2 * l - t))).re) =
      ∑ i, ∑ j, ‖(Uᴴ * J * U) i j‖ ^ 2 *
        (∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (ev j ^ t * ev i ^ (2 * l - t)) +
        ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (ev i ^ t * ev j ^ (2 * l - t))) := by
    rw [two_mul]
    nth_rewrite 2 [hsym]
    simp only [sp_trace_re W U ev h1 h2 h3 J]
    rw [sp_sum_swap, sp_sum_swap, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [mul_add]
    congr 2
    refine Finset.sum_congr rfl fun t _ => ?_
    ring
  -- the second factor
  have hF2 : ∑ r ∈ range l, ((trace (Yᴴ * W ^ (2 * r) * Y * W ^ (2 * l - 2 * r))).re +
        (trace (Yᴴ * W ^ (2 * r + 2) * Y * W ^ (2 * l - (2 * r + 2)))).re +
        2 * Real.cos θ * (trace (Yᴴ * W ^ (2 * r + 1) * Y * W ^ (2 * l - (2 * r + 1)))).re) =
      ∑ i, ∑ j, ‖(Uᴴ * Y * U) j i‖ ^ 2 *
        ((ev i ^ 2 + ev j ^ 2 + 2 * Real.cos θ * (ev i * ev j)) *
          ∑ r ∈ range l, (ev j ^ 2) ^ r * (ev i ^ 2) ^ (l - 1 - r)) := by
    simp only [sp_trace_re' W U ev h1 h2 h3 Y]
    have h4 : ∀ r ∈ range l, (∑ i, ∑ j, ‖(Uᴴ * Y * U) j i‖ ^ 2 *
          (ev j ^ (2 * r) * ev i ^ (2 * l - 2 * r)) +
        ∑ i, ∑ j, ‖(Uᴴ * Y * U) j i‖ ^ 2 *
          (ev j ^ (2 * r + 2) * ev i ^ (2 * l - (2 * r + 2))) +
        2 * Real.cos θ * ∑ i, ∑ j, ‖(Uᴴ * Y * U) j i‖ ^ 2 *
          (ev j ^ (2 * r + 1) * ev i ^ (2 * l - (2 * r + 1)))) =
        1 * ∑ i, ∑ j, ‖(Uᴴ * Y * U) j i‖ ^ 2 * (ev j ^ (2 * r) * ev i ^ (2 * l - 2 * r) +
          ev j ^ (2 * r + 2) * ev i ^ (2 * l - (2 * r + 2)) +
          2 * Real.cos θ * (ev j ^ (2 * r + 1) * ev i ^ (2 * l - (2 * r + 1)))) := by
      intro r _
      rw [one_mul, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      ring
    rw [Finset.sum_congr rfl h4, sp_sum_swap (range l) (fun i j => ‖(Uᴴ * Y * U) j i‖ ^ 2)
      (fun _ => 1) (fun r i j => ev j ^ (2 * r) * ev i ^ (2 * l - 2 * r) +
          ev j ^ (2 * r + 2) * ev i ^ (2 * l - (2 * r + 2)) +
          2 * Real.cos θ * (ev j ^ (2 * r + 1) * ev i ^ (2 * l - (2 * r + 1))))]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [← sp_Q_eq]
    simp only [one_mul]
  -- the left side
  have hL : ‖trace (W ^ (2 * l) * (J * Y - Y * J))‖ ≤
      ∑ p : n × n, |ev p.1 ^ (2 * l) - ev p.2 ^ (2 * l)| *
        (‖(Uᴴ * J * U) p.1 p.2‖ * ‖(Uᴴ * Y * U) p.2 p.1‖) := by
    rw [Matrix.trace_mul_comm, sp_trace_comm_sum W U ev h1 h2 h3,
      ← Fintype.sum_prod_type' (fun i j => ((ev i ^ (2 * l) - ev j ^ (2 * l) : ℝ) : ℂ) *
        ((Uᴴ * J * U) i j * (Uᴴ * Y * U) j i))]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun p _ => ?_)
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs]
  have hre : (∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t *
        (trace (J * W ^ t * Jᴴ * W ^ (2 * l - t))).re) *
      (2 * ∑ r ∈ range l, ((trace (Yᴴ * W ^ (2 * r) * Y * W ^ (2 * l - 2 * r))).re +
        (trace (Yᴴ * W ^ (2 * r + 2) * Y * W ^ (2 * l - (2 * r + 2)))).re +
        2 * Real.cos θ * (trace (Yᴴ * W ^ (2 * r + 1) * Y * W ^ (2 * l - (2 * r + 1)))).re)) =
      (2 * (∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t *
        (trace (J * W ^ t * Jᴴ * W ^ (2 * l - t))).re)) *
      ∑ r ∈ range l, ((trace (Yᴴ * W ^ (2 * r) * Y * W ^ (2 * l - 2 * r))).re +
        (trace (Yᴴ * W ^ (2 * r + 2) * Y * W ^ (2 * l - (2 * r + 2)))).re +
        2 * Real.cos θ * (trace (Yᴴ * W ^ (2 * r + 1) * Y * W ^ (2 * l - (2 * r + 1)))).re) := by
    ring
  rw [hre, hF1, hF2]
  refine (pow_le_pow_left₀ (norm_nonneg _) hL 2).trans ?_
  rw [← Fintype.sum_prod_type' (fun i j => ‖(Uᴴ * J * U) i j‖ ^ 2 *
        (∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (ev j ^ t * ev i ^ (2 * l - t)) +
        ∑ t ∈ range (2 * l), Real.cos (θ * t) * (-1) ^ t * (ev i ^ t * ev j ^ (2 * l - t)))),
    ← Fintype.sum_prod_type' (fun i j => ‖(Uᴴ * Y * U) j i‖ ^ 2 *
        ((ev i ^ 2 + ev j ^ 2 + 2 * Real.cos θ * (ev i * ev j)) *
          ∑ r ∈ range l, (ev j ^ 2) ^ r * (ev i ^ 2) ^ (l - 1 - r)))]
  refine Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul _ ?_ ?_ ?_
  · intro p _
    exact mul_nonneg (sq_nonneg _) (sp_K_nonneg l θ hz _ _)
  · intro p _
    exact mul_nonneg (sq_nonneg _) (mul_nonneg (sp_D_nonneg θ _ _) (sp_G_nonneg l _ _))
  · intro p _
    have hK := sp_K_mul l θ hz (ev p.1) (ev p.2)
    have hG := sp_G_mul l (ev p.1) (ev p.2)
    apply le_of_eq
    rw [mul_pow, sq_abs, mul_pow]
    linear_combination (-(‖(Uᴴ * J * U) p.1 p.2‖ ^ 2 * ‖(Uᴴ * Y * U) p.2 p.1‖ ^ 2 *
        ∑ r ∈ range l, (ev p.2 ^ 2) ^ r * (ev p.1 ^ 2) ^ (l - 1 - r))) * hK -
      (‖(Uᴴ * J * U) p.1 p.2‖ ^ 2 * ‖(Uᴴ * Y * U) p.2 p.1‖ ^ 2 *
        (ev p.1 ^ (2 * l) - ev p.2 ^ (2 * l))) * hG

/-- monotonicity of the structure factor in the momentum along the transfer direction -/
theorem mono_abs {n : Type*} [Fintype n] [DecidableEq n] (W X : Matrix n n ℂ) (hW : W.IsHermitian)
    (l : ℕ) (hl : 0 < l) (θ : ℝ) (hθ : ∃ k : ℤ, θ * ((2 * l : ℕ) : ℝ) = 2 * Real.pi * k) :
    0 ≤ ∑ k ∈ Ico 1 (2 * l), (-1) ^ k * (Real.cos (θ * k) - 1) *
      (trace (X * W ^ (k - 1) * Xᴴ * W ^ (2 * l - k - 1))).re := by
  obtain ⟨U, ev, h1, h2, h3⟩ := sp_diag W hW
  have hz := sp_exp_pow l θ hθ
  simp only [sp_trace_re W U ev h1 h2 h3 X]
  rw [sp_sum_swap]
  exact Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ =>
    mul_nonneg (sq_nonneg _) (sp_R_nonneg l hl θ hz (ev i) (ev j))

lemma sp_intertwine {n : Type*} [Fintype n] [DecidableEq n] (W U : Matrix n n ℂ) (ev : n → ℝ)
    (h1 : Uᴴ * U = 1) (hW : W = U * diagonal (fun i => (ev i : ℂ)) * Uᴴ)
    (A B : Matrix n n ℂ) (h : A * W = W * Bᴴ) (i j : n) :
    ‖(Uᴴ * A * U) i j‖ ^ 2 * ev j ^ 2 = ev i ^ 2 * ‖(Uᴴ * B * U) j i‖ ^ 2 := by
  have h4 : Uᴴ * A * U * diagonal (fun i => (ev i : ℂ)) =
      diagonal (fun i => (ev i : ℂ)) * (Uᴴ * Bᴴ * U) := by
    calc Uᴴ * A * U * diagonal (fun i => (ev i : ℂ))
        = Uᴴ * A * U * diagonal (fun i => (ev i : ℂ)) * (Uᴴ * U) := by rw [h1, Matrix.mul_one]
      _ = Uᴴ * (A * (U * diagonal (fun i => (ev i : ℂ)) * Uᴴ)) * U := by
          simp only [Matrix.mul_assoc]
      _ = Uᴴ * ((U * diagonal (fun i => (ev i : ℂ)) * Uᴴ) * Bᴴ) * U := by rw [← hW, h]
      _ = (Uᴴ * U) * (diagonal (fun i => (ev i : ℂ)) * (Uᴴ * Bᴴ * U)) := by
          simp only [Matrix.mul_assoc]
      _ = diagonal (fun i => (ev i : ℂ)) * (Uᴴ * Bᴴ * U) := by rw [h1, Matrix.one_mul]
  have h5 := congrFun (congrFun h4 i) j
  rw [Matrix.mul_diagonal, Matrix.diagonal_mul, sp_conj_entry] at h5
  have h6 := congrArg (fun z : ℂ => ‖z‖ ^ 2) h5
  simp only [norm_mul, mul_pow, RCLike.norm_conj, Complex.norm_real, Real.norm_eq_abs,
    sq_abs] at h6
  exact h6

/-- positivity transfer: a scalar inequality on `[-1,1]` gives a trace inequality -/
theorem pair_pos {n : Type*} [Fintype n] [DecidableEq n] (W A B : Matrix n n ℂ) (hW : W.IsHermitian)
    (h1 : A * W = W * Bᴴ) (h2 : B * W = W * Aᴴ) (l : ℕ) (hl : 0 < l) (α : ℝ) (c : ℕ → ℝ)
    (hc : ∀ r ∈ Set.Icc (-1 : ℝ) 1, 0 ≤ α * (1 - r ^ (2 * l)) * (1 - r ^ 2) +
      ∑ t ∈ range (2 * l), c t * (r ^ (t + 1) + r ^ (2 * l - t + 1))) :
    0 ≤ α * ((trace ((A * Aᴴ - Aᴴ * A) * W ^ (2 * l))).re + (trace ((B * Bᴴ - Bᴴ * B) * W ^ (2 * l))).re) +
      ∑ t ∈ range (2 * l), c t * ((trace (A * W ^ (t + 1) * Aᴴ * W ^ (2 * l - t - 1))).re +
        (trace (B * W ^ (t + 1) * Bᴴ * W ^ (2 * l - t - 1))).re) := by
  obtain ⟨U, ev, hU1, hU2, h3⟩ := sp_diag W hW
  have hA := sp_intertwine W U ev hU1 h3 A B h1
  have hB := sp_intertwine W U ev hU1 h3 B A h2
  rw [sp_trace_comm_re W U ev hU1 hU2 h3 A, sp_trace_comm_re W U ev hU1 hU2 h3 B]
  simp only [sp_trace_re W U ev hU1 hU2 h3 A, sp_trace_re W U ev hU1 hU2 h3 B]
  -- the total as a single weighted double sum
  have hT : α * (∑ i, ∑ j, ‖(Uᴴ * A * U) i j‖ ^ 2 * (ev i ^ (2 * l) - ev j ^ (2 * l)) +
        ∑ i, ∑ j, ‖(Uᴴ * B * U) i j‖ ^ 2 * (ev i ^ (2 * l) - ev j ^ (2 * l))) +
      ∑ t ∈ range (2 * l), c t *
        (∑ i, ∑ j, ‖(Uᴴ * A * U) i j‖ ^ 2 * (ev j ^ (t + 1) * ev i ^ (2 * l - t - 1)) +
          ∑ i, ∑ j, ‖(Uᴴ * B * U) i j‖ ^ 2 * (ev j ^ (t + 1) * ev i ^ (2 * l - t - 1))) =
      ∑ i, ∑ j, (‖(Uᴴ * A * U) i j‖ ^ 2 + ‖(Uᴴ * B * U) i j‖ ^ 2) *
        (α * (ev i ^ (2 * l) - ev j ^ (2 * l)) +
          ∑ t ∈ range (2 * l), c t * (ev j ^ (t + 1) * ev i ^ (2 * l - t - 1))) := by
    simp only [mul_add, Finset.sum_add_distrib]
    rw [sp_sum_swap, sp_sum_swap]
    simp only [Finset.mul_sum, add_mul, Finset.sum_add_distrib]
    have e : ∀ X : Matrix n n ℂ, ∑ i, ∑ j, α * (‖(Uᴴ * X * U) i j‖ ^ 2 *
        (ev i ^ (2 * l) - ev j ^ (2 * l))) =
        ∑ i, ∑ j, ‖(Uᴴ * X * U) i j‖ ^ 2 * (α * (ev i ^ (2 * l) - ev j ^ (2 * l))) := by
      intro X
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      ring
    rw [e A, e B]
  rw [hT]
  have hswap := Finset.sum_comm (s := (Finset.univ : Finset n)) (t := (Finset.univ : Finset n))
    (f := fun i j => (‖(Uᴴ * A * U) i j‖ ^ 2 + ‖(Uᴴ * B * U) i j‖ ^ 2) *
        (α * (ev i ^ (2 * l) - ev j ^ (2 * l)) +
          ∑ t ∈ range (2 * l), c t * (ev j ^ (t + 1) * ev i ^ (2 * l - t - 1))))
  have hpos : 0 ≤ ∑ i, ∑ j, ((‖(Uᴴ * A * U) i j‖ ^ 2 + ‖(Uᴴ * B * U) i j‖ ^ 2) *
        (α * (ev i ^ (2 * l) - ev j ^ (2 * l)) +
          ∑ t ∈ range (2 * l), c t * (ev j ^ (t + 1) * ev i ^ (2 * l - t - 1))) +
      (‖(Uᴴ * A * U) j i‖ ^ 2 + ‖(Uᴴ * B * U) j i‖ ^ 2) *
        (α * (ev j ^ (2 * l) - ev i ^ (2 * l)) +
          ∑ t ∈ range (2 * l), c t * (ev i ^ (t + 1) * ev j ^ (2 * l - t - 1)))) := by
    refine Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => ?_
    refine sp_pair_scalar l α c hc (ev i) (ev j) _ _ (by positivity) (by positivity) ?_
    linear_combination hA i j + hB i j
  simp only [Finset.sum_add_distrib] at hpos
  linarith

end D3

end

/-! ### part NU -/
section

open Finset

namespace D3

/-- normalised two-dimensional lattice symbol `(cos q₁ + cos q₂)/2` -/
noncomputable def gq {L : ℕ} (q : Fin 2 → ZMod L) : ℝ :=
  (Real.cos (2 * Real.pi * (q 0).val / L) + Real.cos (2 * Real.pi * (q 1).val / L)) / 2

/-! ### normalised central binomial coefficients -/

/-- normalised central binomial coefficient `binom(2n,n)/4^n` -/
noncomputable def nu_c (n : ℕ) : ℝ := (Nat.centralBinom n : ℝ) / 4 ^ n

lemma nu_c_zero : nu_c 0 = 1 := by simp [nu_c]

lemma nu_c_pos (n : ℕ) : 0 < nu_c n := by
  unfold nu_c
  have : (0 : ℝ) < (Nat.centralBinom n : ℝ) := by exact_mod_cast Nat.centralBinom_pos n
  positivity

lemma nu_c_succ (n : ℕ) : (2 * (n : ℝ) + 2) * nu_c (n + 1) = (2 * (n : ℝ) + 1) * nu_c n := by
  have h := Nat.succ_mul_centralBinom_succ n
  have h' : ((n : ℝ) + 1) * (Nat.centralBinom (n + 1) : ℝ)
      = 2 * (2 * (n : ℝ) + 1) * (Nat.centralBinom n : ℝ) := by
    exact_mod_cast h
  unfold nu_c
  have e : (4 : ℝ) ^ (n + 1) = 4 ^ n * 4 := pow_succ _ _
  have h4 : (4 : ℝ) ^ n ≠ 0 := by positivity
  rw [e, mul_div_assoc', mul_div_assoc', div_eq_div_iff (by positivity) h4]
  linear_combination (2 * (4 : ℝ) ^ n) * h'

/-- the convolution square of `nu_c` is constant `1` -/
lemma nu_conv (n : ℕ) : ∑ p ∈ antidiagonal n, nu_c p.1 * nu_c p.2 = 1 := by
  induction n with
  | zero => simp [nu_c_zero]
  | succ n ih =>
    have h1 : ∀ m : ℕ, ∑ p ∈ antidiagonal m, (p.1 : ℝ) * (nu_c p.1 * nu_c p.2)
        = ∑ p ∈ antidiagonal m, (p.2 : ℝ) * (nu_c p.1 * nu_c p.2) := by
      intro m
      rw [← Finset.Nat.sum_antidiagonal_swap]
      refine Finset.sum_congr rfl fun p _ => ?_
      simp only [Prod.fst_swap, Prod.snd_swap]
      ring
    have h2 : ∀ m : ℕ, 2 * ∑ p ∈ antidiagonal m, (p.1 : ℝ) * (nu_c p.1 * nu_c p.2)
        = m * ∑ p ∈ antidiagonal m, nu_c p.1 * nu_c p.2 := by
      intro m
      rw [two_mul]
      nth_rewrite 2 [h1 m]
      rw [← Finset.sum_add_distrib, Finset.mul_sum]
      refine Finset.sum_congr rfl fun p hp => ?_
      have : (p.1 : ℝ) + p.2 = m := by
        exact_mod_cast Finset.HasAntidiagonal.mem_antidiagonal.mp hp
      rw [← this]; ring
    have h3 : 2 * ∑ p ∈ antidiagonal (n + 1), (p.1 : ℝ) * (nu_c p.1 * nu_c p.2)
        = 2 * ∑ p ∈ antidiagonal n, (p.1 : ℝ) * (nu_c p.1 * nu_c p.2)
          + ∑ p ∈ antidiagonal n, nu_c p.1 * nu_c p.2 := by
      rw [Finset.Nat.sum_antidiagonal_succ]
      simp only [Nat.cast_zero, zero_mul, zero_add]
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun p _ => ?_
      have := nu_c_succ p.1
      push_cast
      linear_combination (nu_c p.2) * this
    rw [h2, h2, ih] at h3
    have h4 : ((n : ℝ) + 1) ≠ 0 := by positivity
    apply mul_left_cancel₀ h4
    push_cast at h3
    linarith

lemma nu_P_sq (N : ℕ) (y : ℝ) (hy0 : 0 ≤ y) :
    ∑ n ∈ range N, y ^ n ≤ (∑ n ∈ range N, nu_c n * y ^ n) ^ 2 := by
  have h1 : ∀ n : ℕ, y ^ n
      = ∑ k ∈ range (n + 1), (nu_c k * y ^ k) * (nu_c (n - k) * y ^ (n - k)) := by
    intro n
    have h := nu_conv n
    rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ (fun a b => nu_c a * nu_c b)] at h
    calc y ^ n = (∑ k ∈ range n.succ, nu_c k * nu_c (n - k)) * y ^ n := by rw [h, one_mul]
      _ = ∑ k ∈ range (n + 1), (nu_c k * y ^ k) * (nu_c (n - k) * y ^ (n - k)) := by
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl fun k hk => ?_
        have hk' : k ≤ n := Nat.lt_succ_iff.mp (Finset.mem_range.mp hk)
        have : y ^ n = y ^ k * y ^ (n - k) := by rw [← pow_add, Nat.add_sub_cancel' hk']
        rw [this]; ring
  calc ∑ n ∈ range N, y ^ n
      = ∑ n ∈ range N, ∑ k ∈ range (n + 1), (nu_c k * y ^ k) * (nu_c (n - k) * y ^ (n - k)) :=
        Finset.sum_congr rfl fun n _ => h1 n
    _ = ∑ m ∈ range N, ∑ k ∈ range (N - m), (nu_c m * y ^ m) * (nu_c k * y ^ k) :=
        Finset.sum_range_diag_flip N (fun a b => (nu_c a * y ^ a) * (nu_c b * y ^ b))
    _ ≤ ∑ m ∈ range N, ∑ k ∈ range N, (nu_c m * y ^ m) * (nu_c k * y ^ k) := by
        refine Finset.sum_le_sum fun m _ => ?_
        refine Finset.sum_le_sum_of_subset_of_nonneg
          (Finset.range_mono (Nat.sub_le _ _)) fun k _ _ => ?_
        have := (nu_c_pos m).le
        have := (nu_c_pos k).le
        positivity
    _ = (∑ n ∈ range N, nu_c n * y ^ n) ^ 2 := by
        rw [sq, Finset.sum_mul_sum]

/-- truncated binomial series for `(1-y)^{-1/2}` -/
lemma nu_trunc (N : ℕ) (y : ℝ) (hy0 : 0 ≤ y) (hy1 : y < 1) :
    1 / Real.sqrt (1 - y) ≤ ∑ n ∈ range N, nu_c n * y ^ n + y ^ N * (1 / Real.sqrt (1 - y)) := by
  have hs : 0 < Real.sqrt (1 - y) := Real.sqrt_pos.mpr (by linarith)
  have hs2 : Real.sqrt (1 - y) ^ 2 = 1 - y := Real.sq_sqrt (by linarith)
  set s := Real.sqrt (1 - y) with hsdef
  set P := ∑ n ∈ range N, nu_c n * y ^ n with hP
  have hP0 : 0 ≤ P := Finset.sum_nonneg fun n _ => by
    have := (nu_c_pos n).le
    positivity
  have h1 := nu_P_sq N y hy0
  have h2 : (1 - y) * ∑ n ∈ range N, y ^ n = 1 - y ^ N := mul_neg_geom_sum y N
  have hyN : y ^ N ≤ 1 := pow_le_one₀ hy0 hy1.le
  have hyN0 : 0 ≤ y ^ N := pow_nonneg hy0 N
  have h3 : (1 - y ^ N) ^ 2 ≤ (P * s) ^ 2 := by
    calc (1 - y ^ N) ^ 2 ≤ 1 - y ^ N := by nlinarith
      _ = (1 - y) * ∑ n ∈ range N, y ^ n := h2.symm
      _ ≤ (1 - y) * P ^ 2 := mul_le_mul_of_nonneg_left h1 (by linarith)
      _ = (P * s) ^ 2 := by rw [mul_pow, hs2]; ring
  have h4 : 1 - y ^ N ≤ P * s :=
    (sq_le_sq₀ (by linarith) (by positivity)).mp h3
  have h5 : (1 - y ^ N) * (1 / s) ≤ P := by
    rw [mul_one_div, div_le_iff₀ hs]; exact h4
  linarith

/-- `∑ c_n^3 < 1.3942` -/
lemma nu_cube_sum (N : ℕ) : ∑ n ∈ range N, nu_c n ^ 3 ≤ 6971 / 5000 := by
  have step : ∀ n : ℕ, 3 ≤ n → nu_c n ^ 3 + (2 * ((n + 1 : ℕ) : ℝ) + 11 / 10) * nu_c (n + 1) ^ 3
      ≤ (2 * (n : ℝ) + 11 / 10) * nu_c n ^ 3 := by
    intro n hn
    have hn' : (3 : ℝ) ≤ n := by exact_mod_cast hn
    have h := nu_c_succ n
    have hc := nu_c_pos n
    have h2 : nu_c (n + 1) = nu_c n * ((2 * (n : ℝ) + 1) / (2 * n + 2)) := by
      field_simp
      linarith
    have h3 : (2 * ((n + 1 : ℕ) : ℝ) + 11 / 10) * ((2 * (n : ℝ) + 1) / (2 * n + 2)) ^ 3
        ≤ 2 * n + 1 / 10 := by
      rw [div_pow, mul_div_assoc', div_le_iff₀ (by positivity)]
      push_cast
      nlinarith [mul_nonneg (sub_nonneg.mpr hn') (sub_nonneg.mpr hn')]
    rw [h2, mul_pow]
    have hc3 : 0 ≤ nu_c n ^ 3 := by positivity
    nlinarith [mul_le_mul_of_nonneg_left h3 hc3]
  have c1 : nu_c 1 = 1 / 2 := by have := nu_c_succ 0; rw [nu_c_zero] at this; norm_num at this ⊢; linarith
  have c2 : nu_c 2 = 3 / 8 := by have := nu_c_succ 1; rw [c1] at this; norm_num at this ⊢; linarith
  have c3 : nu_c 3 = 5 / 16 := by have := nu_c_succ 2; rw [c2] at this; norm_num at this ⊢; linarith
  have c4 : nu_c 4 = 35 / 128 := by have := nu_c_succ 3; rw [c3] at this; norm_num at this ⊢; linarith
  have c5 : nu_c 5 = 63 / 256 := by have := nu_c_succ 4; rw [c4] at this; norm_num at this ⊢; linarith
  have key : ∀ M : ℕ, ∑ n ∈ range (5 + M), nu_c n ^ 3
      + (2 * ((5 + M : ℕ) : ℝ) + 11 / 10) * nu_c (5 + M) ^ 3 ≤ 6971 / 5000 := by
    intro M
    induction M with
    | zero =>
      simp only [add_zero, Finset.sum_range_succ, Finset.sum_range_zero]
      rw [nu_c_zero, c1, c2, c3, c4, c5]
      norm_num
    | succ M ih =>
      rw [← add_assoc, Finset.sum_range_succ]
      have := step (5 + M) (by omega)
      linarith
  have h1 : ∑ n ∈ range N, nu_c n ^ 3 ≤ ∑ n ∈ range (5 + N), nu_c n ^ 3 :=
    Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_mono (by omega)) fun n _ _ => by
      have := (nu_c_pos n).le
      positivity
  have h2 : 0 ≤ (2 * ((5 + N : ℕ) : ℝ) + 11 / 10) * nu_c (5 + N) ^ 3 := by
    have := (nu_c_pos (5 + N)).le
    positivity
  linarith [key N]

/-! ### exact moments of the symbol -/

/-- the cosine through the standard additive character -/
lemma nu_cos_char {L : ℕ} [NeZero L] (a : ZMod L) :
    ((Real.cos (2 * Real.pi * a.val / L) : ℝ) : ℂ)
      = (ZMod.stdAddChar a + ZMod.stdAddChar (-a)) / 2 := by
  have h1 : ZMod.stdAddChar a = Complex.exp ((2 * Real.pi * a.val / L : ℝ) * Complex.I) := by
    rw [ZMod.stdAddChar_apply, ZMod.toCircle_apply]
    congr 1
    push_cast
    ring
  have h2 : ZMod.stdAddChar (-a) = Complex.exp (-((2 * Real.pi * a.val / L : ℝ) : ℂ) * Complex.I) := by
    rw [AddChar.map_neg_eq_inv, h1, ← Complex.exp_neg]
    congr 1
    ring
  rw [h1, h2, Complex.ofReal_cos, Complex.cos]

/-- factorisation of the symbol -/
lemma nu_gq_char {L : ℕ} [NeZero L] (q : Fin 2 → ZMod L) :
    ((gq q : ℝ) : ℂ) = (ZMod.stdAddChar (q 0 + q 1) + 1)
      * (ZMod.stdAddChar (q 0) + ZMod.stdAddChar (q 1)) * ZMod.stdAddChar (-(q 0 + q 1)) / 4 := by
  unfold gq
  rw [Complex.ofReal_div, Complex.ofReal_add, nu_cos_char, nu_cos_char]
  have h0 : (ZMod.stdAddChar (q 0) : ℂ) * ZMod.stdAddChar (-(q 0)) = 1 := by
    rw [← AddChar.map_add_eq_mul, add_neg_cancel, AddChar.map_zero_eq_one]
  have h1 : (ZMod.stdAddChar (q 1) : ℂ) * ZMod.stdAddChar (-(q 1)) = 1 := by
    rw [← AddChar.map_add_eq_mul, add_neg_cancel, AddChar.map_zero_eq_one]
  have h2 : (ZMod.stdAddChar (q 0 + q 1) : ℂ) = ZMod.stdAddChar (q 0) * ZMod.stdAddChar (q 1) :=
    AddChar.map_add_eq_mul _ _ _
  have h3 : (ZMod.stdAddChar (-(q 0 + q 1)) : ℂ)
      = ZMod.stdAddChar (-(q 0)) * ZMod.stdAddChar (-(q 1)) := by
    rw [neg_add, AddChar.map_add_eq_mul]
  rw [h2, h3]
  push_cast
  linear_combination (-(ZMod.stdAddChar (q 0) + ZMod.stdAddChar (q 1)) / 4
      * (ZMod.stdAddChar (q 1) * ZMod.stdAddChar (-(q 1))) - ZMod.stdAddChar (-(q 1)) / 4) * h0
      + (-(ZMod.stdAddChar (q 0) + ZMod.stdAddChar (q 1)) / 4 - ZMod.stdAddChar (-(q 0)) / 4) * h1

/-- orthogonality of characters -/
lemma nu_char_sum {L : ℕ} [NeZero L] (b : ZMod L) :
    ∑ a : ZMod L, (ZMod.stdAddChar (a * b) : ℂ) = if b = 0 then (L : ℂ) else 0 := by
  have h := AddChar.sum_mulShift (R' := ℂ) b (ZMod.isPrimitive_stdAddChar L)
  rw [h, ZMod.card]
  split_ifs <;> simp

/-- sums over pairs -/
lemma nu_sum_fin2 {L : ℕ} [NeZero L] {M : Type*} [AddCommMonoid M] (F : ZMod L → ZMod L → M) :
    ∑ q : Fin 2 → ZMod L, F (q 0) (q 1) = ∑ a : ZMod L, ∑ b : ZMod L, F a b := by
  rw [← Fintype.sum_prod_type' F]
  exact Fintype.sum_equiv (finTwoArrowEquiv (ZMod L)) _ _ (fun q => by simp [finTwoArrowEquiv])

/-- expansion of an even power of the symbol in characters -/
lemma nu_pow_char {L : ℕ} [NeZero L] (n : ℕ) (a b : ZMod L) :
    ((ZMod.stdAddChar (a + b) + 1) * (ZMod.stdAddChar a + ZMod.stdAddChar b)
      * ZMod.stdAddChar (-(a + b)) : ℂ) ^ (2 * n)
    = ∑ j ∈ range (2 * n + 1), ∑ l ∈ range (2 * n + 1),
        (((2 * n).choose j : ℂ) * ((2 * n).choose l : ℂ))
          * (ZMod.stdAddChar (a * ((j : ZMod L) + (l : ZMod L) - ((2 * n : ℕ) : ZMod L)))
            * ZMod.stdAddChar (b * ((j : ZMod L) - (l : ZMod L)))) := by
  rw [mul_pow, mul_pow, add_pow, add_pow, Finset.sum_mul_sum, Finset.sum_mul]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun l hl => ?_
  have hl' : l ≤ 2 * n := Nat.lt_succ_iff.mp (Finset.mem_range.mp hl)
  have e : (ZMod.stdAddChar (a * ((j : ZMod L) + (l : ZMod L) - ((2 * n : ℕ) : ZMod L))) : ℂ)
        * ZMod.stdAddChar (b * ((j : ZMod L) - (l : ZMod L)))
      = ZMod.stdAddChar (a + b) ^ j * (ZMod.stdAddChar a ^ l * ZMod.stdAddChar b ^ (2 * n - l))
        * ZMod.stdAddChar (-(a + b)) ^ (2 * n) := by
    rw [← AddChar.map_nsmul_eq_pow, ← AddChar.map_nsmul_eq_pow, ← AddChar.map_nsmul_eq_pow,
      ← AddChar.map_nsmul_eq_pow, ← AddChar.map_add_eq_mul, ← AddChar.map_add_eq_mul,
      ← AddChar.map_add_eq_mul, ← AddChar.map_add_eq_mul]
    congr 1
    simp only [nsmul_eq_mul, Nat.cast_sub hl']
    ring
  rw [e, one_pow]
  ring

/-- exact even moments of the symbol -/
lemma nu_moment (L : ℕ) [NeZero L] (n : ℕ) (hn : 2 * n < L) :
    ∑ q : Fin 2 → ZMod L, gq q ^ (2 * n) = nu_c n ^ 2 * (L : ℝ) ^ 2 := by
  have key : ((∑ q : Fin 2 → ZMod L, gq q ^ (2 * n) : ℝ) : ℂ)
      = ((nu_c n ^ 2 * (L : ℝ) ^ 2 : ℝ) : ℂ) := by
    rw [Complex.ofReal_sum]
    obtain ⟨G, hG⟩ : ∃ G : ZMod L → ZMod L → ℂ, ∀ a b, G a b
        = (∑ j ∈ range (2 * n + 1), ∑ l ∈ range (2 * n + 1),
          (((2 * n).choose j : ℂ) * ((2 * n).choose l : ℂ))
          * (ZMod.stdAddChar (a * ((j : ZMod L) + (l : ZMod L) - ((2 * n : ℕ) : ZMod L)))
            * ZMod.stdAddChar (b * ((j : ZMod L) - (l : ZMod L))))) / 4 ^ (2 * n) :=
      ⟨_, fun _ _ => rfl⟩
    have h1 : ∀ q : Fin 2 → ZMod L, ((gq q ^ (2 * n) : ℝ) : ℂ) = G (q 0) (q 1) := by
      intro q
      rw [hG, Complex.ofReal_pow, nu_gq_char, div_pow, nu_pow_char]
    rw [Finset.sum_congr rfl fun q _ => h1 q, nu_sum_fin2 G]
    simp_rw [hG]
    have h2 : ∑ a : ZMod L, ∑ b : ZMod L, (∑ j ∈ range (2 * n + 1), ∑ l ∈ range (2 * n + 1),
          (((2 * n).choose j : ℂ) * ((2 * n).choose l : ℂ))
          * (ZMod.stdAddChar (a * ((j : ZMod L) + (l : ZMod L) - ((2 * n : ℕ) : ZMod L)))
            * ZMod.stdAddChar (b * ((j : ZMod L) - (l : ZMod L))))) / 4 ^ (2 * n)
        = (∑ j ∈ range (2 * n + 1), ∑ l ∈ range (2 * n + 1),
          (((2 * n).choose j : ℂ) * ((2 * n).choose l : ℂ))
          * ((∑ a : ZMod L, ZMod.stdAddChar (a * ((j : ZMod L) + (l : ZMod L) - ((2 * n : ℕ) : ZMod L))))
            * (∑ b : ZMod L, ZMod.stdAddChar (b * ((j : ZMod L) - (l : ZMod L)))))) / 4 ^ (2 * n) := by
      simp_rw [← Finset.sum_div]
      congr 1
      simp_rw [Finset.sum_mul_sum, Finset.mul_sum]
      rw [Finset.sum_congr rfl fun a _ => Finset.sum_comm]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [Finset.sum_congr rfl fun a _ => Finset.sum_comm]
      rw [Finset.sum_comm]
    rw [h2]
    simp_rw [nu_char_sum]
    have h3 : ∀ j ∈ range (2 * n + 1), ∀ l ∈ range (2 * n + 1),
        ((j : ZMod L) + (l : ZMod L) - ((2 * n : ℕ) : ZMod L) = 0) → ((j : ZMod L) - (l : ZMod L) = 0) → j = n ∧ l = n := by
      intro j hj l hl e1 e2
      have hj' : j ≤ 2 * n := Nat.lt_succ_iff.mp (Finset.mem_range.mp hj)
      have hl' : l ≤ 2 * n := Nat.lt_succ_iff.mp (Finset.mem_range.mp hl)
      have f2 : (((j : ℤ) - l : ℤ) : ZMod L) = 0 := by push_cast; exact e2
      have f1 : (((j : ℤ) + l - 2 * n : ℤ) : ZMod L) = 0 := by push_cast; push_cast at e1; exact e1
      rw [ZMod.intCast_zmod_eq_zero_iff_dvd] at f1 f2
      have g2 : (j : ℤ) - l = 0 := Int.eq_zero_of_abs_lt_dvd f2 (by rw [abs_lt]; constructor <;> omega)
      have g1 : (j : ℤ) + l - 2 * n = 0 :=
        Int.eq_zero_of_abs_lt_dvd f1 (by rw [abs_lt]; constructor <;> omega)
      constructor <;> omega
    rw [Finset.sum_eq_single n, Finset.sum_eq_single n]
    · have e1 : ((n : ZMod L) + (n : ZMod L) - ((2 * n : ℕ) : ZMod L)) = 0 := by push_cast; ring
      rw [ite_eq_left e1, ite_eq_left (sub_self _)]
      unfold nu_c
      rw [Nat.centralBinom_eq_two_mul_choose]
      push_cast
      rw [pow_mul' (4 : ℂ) 2 n, div_pow]
      ring
    · intro l hl hln
      by_cases c1 : ((n : ZMod L) + (l : ZMod L) - ((2 * n : ℕ) : ZMod L)) = 0
      · by_cases c2 : ((n : ZMod L) - (l : ZMod L)) = 0
        · exact absurd (h3 n (Finset.mem_range.mpr (by omega)) l hl c1 c2).2 hln
        · rw [ite_eq_right c2]; simp
      · rw [ite_eq_right c1]; simp
    · intro h; exact absurd (Finset.mem_range.mpr (by omega)) h
    · intro j hj hjn
      refine Finset.sum_eq_zero fun l hl => ?_
      by_cases c1 : ((j : ZMod L) + (l : ZMod L) - ((2 * n : ℕ) : ZMod L)) = 0
      · by_cases c2 : ((j : ZMod L) - (l : ZMod L)) = 0
        · exact absurd (h3 j hj l hl c1 c2).1 hjn
        · rw [ite_eq_right c2]; simp
      · rw [ite_eq_right c1]; simp
    · intro h; exact absurd (Finset.mem_range.mpr (by omega)) h
  exact_mod_cast key

/-! ### the majorant -/

/-- polynomial inequality behind the majorant -/
lemma nu_poly (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 1) :
    x * (((1 + x) / (7 / 5) + 7 / 5 * (2 - x)) / 2)
      + (2 - x) * ((((1 - x ^ 2) / (9 / 10) + 9 / 10) / 2) * (5 / 4 * (1 - x ^ 2) * (1 + x ^ 4)))
      ≤ (2 - x) * (99 / 70) := by
  obtain ⟨z, hz⟩ : ∃ z : ℝ, z = 1 - x := ⟨_, rfl⟩
  have hz0 : 0 ≤ z := by linarith
  have key : (2 - x) * (99 / 70) - (x * (((1 + x) / (7 / 5) + 7 / 5 * (2 - x)) / 2)
      + (2 - x) * ((((1 - x ^ 2) / (9 / 10) + 9 / 10) / 2) * (5 / 4 * (1 - x ^ 2) * (1 + x ^ 4))))
      = z * ((793/2520)*z^8 + (925/1008)*x*z^7 + (31/120)*x^2*z^6 + (143/240)*x^3*z^5
        + (431/72)*x^4*z^4 + (37/5)*x^5*z^3 + (53/36)*x^6*z^2 + (121/2520)*x^7*z + (33/140)*x^8) := by
    rw [hz]; ring
  have : 0 ≤ z * ((793/2520)*z^8 + (925/1008)*x*z^7 + (31/120)*x^2*z^6 + (143/240)*x^3*z^5
        + (431/72)*x^4*z^4 + (37/5)*x^5*z^3 + (53/36)*x^6*z^2 + (121/2520)*x^7*z + (33/140)*x^8) := by
    positivity
  linarith

/-- the majorant with even polynomial correction -/
lemma nu_major (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x < 1) :
    x * (1 / Real.sqrt ((1 - x) * (2 - x)))
      ≤ 99 / 70 * (1 / Real.sqrt (1 - x ^ 2)) - 5 / 4 * (1 - x ^ 2) * (1 + x ^ 4) := by
  have h1x : 0 < 1 - x := by linarith
  have h2x : 0 < 2 - x := by linarith
  have hy : 0 < 1 - x ^ 2 := by nlinarith
  have hs : 0 < Real.sqrt (1 - x ^ 2) := Real.sqrt_pos.mpr hy
  have hs2 : Real.sqrt (1 - x ^ 2) ^ 2 = 1 - x ^ 2 := Real.sq_sqrt hy.le
  have hR : 0 < Real.sqrt ((1 - x) * (2 - x)) := Real.sqrt_pos.mpr (by positivity)
  have hR2 : Real.sqrt ((1 - x) * (2 - x)) ^ 2 = (1 - x) * (2 - x) := Real.sq_sqrt (by positivity)
  set s := Real.sqrt (1 - x ^ 2) with hsdef
  set R := Real.sqrt ((1 - x) * (2 - x)) with hRdef
  -- the ratio `s / R` is `sqrt ((1+x)/(2-x))`
  have ht2 : (s / R) ^ 2 * (2 - x) = 1 + x := by
    rw [div_pow, hs2, hR2]
    field_simp
    ring
  have ht : (s / R) * (2 - x) ≤ ((1 + x) / (7 / 5) + 7 / 5 * (2 - x)) / 2 := by
    have h0 : 0 ≤ (s / R - 7 / 5) ^ 2 * (2 - x) := by positivity
    nlinarith
  have hsV : s ≤ ((1 - x ^ 2) / (9 / 10) + 9 / 10) / 2 := by
    nlinarith [sq_nonneg (s - 9 / 10)]
  have hQ : 0 ≤ 5 / 4 * (1 - x ^ 2) * (1 + x ^ 4) := by positivity
  have hpoly := nu_poly x hx0 hx1.le
  have h1 : x * ((s / R) * (2 - x)) + (2 - x) * (s * (5 / 4 * (1 - x ^ 2) * (1 + x ^ 4)))
      ≤ (2 - x) * (99 / 70) := by
    have a1 := mul_le_mul_of_nonneg_left ht hx0
    have a2 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hsV hQ) h2x.le
    linarith
  have h2 : x * (s / R) + s * (5 / 4 * (1 - x ^ 2) * (1 + x ^ 4)) ≤ 99 / 70 := by
    have : (2 - x) * (x * (s / R) + s * (5 / 4 * (1 - x ^ 2) * (1 + x ^ 4)))
        ≤ (2 - x) * (99 / 70) := by linarith
    exact le_of_mul_le_mul_left this h2x
  have h3 : x * (1 / R) = (x * (s / R)) * (1 / s) := by
    field_simp
  have h4 : (x * (s / R) + s * (5 / 4 * (1 - x ^ 2) * (1 + x ^ 4))) * (1 / s) ≤ 99 / 70 * (1 / s) :=
    mul_le_mul_of_nonneg_right h2 (by positivity)
  have h5 : (x * (s / R) + s * (5 / 4 * (1 - x ^ 2) * (1 + x ^ 4))) * (1 / s)
      = (x * (s / R)) * (1 / s) + 5 / 4 * (1 - x ^ 2) * (1 + x ^ 4) := by
    field_simp
  rw [h3]
  linarith

/-! ### uniform bound for the singular part -/

/-- lower bound for `|sin (π m / L)|`, regularised at `m = 0` -/
noncomputable def nu_b (L m : ℕ) : ℝ := min ((m : ℝ) + 1) ((L : ℝ) - m) / L

lemma nu_b_ge {L m : ℕ} (hm : m < L) : 1 / (L : ℝ) ≤ nu_b L m := by
  unfold nu_b
  have hL : (0 : ℝ) < L := by exact_mod_cast (Nat.zero_lt_of_lt hm)
  have h : (m : ℝ) + 1 ≤ L := by exact_mod_cast hm
  have h0 : (0 : ℝ) ≤ m := Nat.cast_nonneg m
  exact div_le_div_of_nonneg_right (le_min (by linarith) (by linarith)) hL.le

lemma nu_b_pos {L m : ℕ} (hm : m < L) : 0 < nu_b L m := by
  have hL : (0 : ℝ) < L := by exact_mod_cast (Nat.zero_lt_of_lt hm)
  exact lt_of_lt_of_le (by positivity) (nu_b_ge hm)

lemma nu_b_zero {L : ℕ} (hL : 0 < L) : nu_b L 0 = 1 / (L : ℝ) := by
  unfold nu_b
  have h : (1 : ℝ) ≤ L := by exact_mod_cast hL
  rw [Nat.cast_zero, zero_add, sub_zero, min_eq_left h]

lemma nu_sin_lb {L m : ℕ} (h0 : 0 < m) (hm : m < L) :
    nu_b L m ≤ Real.sin (Real.pi * m / L) := by
  have hL : (0 : ℝ) < L := by exact_mod_cast (Nat.zero_lt_of_lt hm)
  have h1 : (m : ℝ) + 1 ≤ L := by exact_mod_cast hm
  have h2 : (1 : ℝ) ≤ m := by exact_mod_cast h0
  have hpi := Real.pi_pos
  unfold nu_b
  by_cases hc : 2 * (m : ℝ) ≤ L
  · have h3 : 2 / Real.pi * (Real.pi * m / L) ≤ Real.sin (Real.pi * m / L) := by
      refine Real.mul_le_sin (by positivity) ?_
      rw [div_le_div_iff₀ hL two_pos]
      nlinarith
    have h4 : 2 / Real.pi * (Real.pi * m / L) = 2 * m / L := by field_simp
    rw [h4] at h3
    refine le_trans (div_le_div_of_nonneg_right ?_ hL.le) h3
    exact le_trans (min_le_left _ _) (by linarith)
  · push Not at hc
    have h3 : 2 / Real.pi * (Real.pi * (L - m) / L) ≤ Real.sin (Real.pi * (L - m) / L) := by
      refine Real.mul_le_sin ?_ ?_
      · have : (0 : ℝ) ≤ L - m := by linarith
        positivity
      · rw [div_le_div_iff₀ hL two_pos]
        nlinarith
    have h4 : 2 / Real.pi * (Real.pi * (L - m) / L) = 2 * (L - m) / L := by field_simp
    have h5 : Real.sin (Real.pi * (L - m) / L) = Real.sin (Real.pi * m / L) := by
      rw [← Real.sin_pi_sub]
      congr 1
      field_simp
      ring
    rw [h4, h5] at h3
    refine le_trans (div_le_div_of_nonneg_right ?_ hL.le) h3
    exact le_trans (min_le_right _ _) (by linarith)

lemma nu_b_mul_le {L m1 m2 : ℕ} (h1 : m1 < L) (h2 : m2 < L) (h : ¬ (m1 = 0 ∧ m2 = 0)) :
    nu_b L m1 * nu_b L m2
      ≤ Real.sin (Real.pi * m1 / L) ^ 2 + Real.sin (Real.pi * m2 / L) ^ 2 := by
  have hL : 0 < L := Nat.zero_lt_of_lt h1
  have p1 := nu_b_pos h1
  have p2 := nu_b_pos h2
  have g1 := nu_b_ge h1
  have g2 := nu_b_ge h2
  rcases Nat.eq_zero_or_pos m1 with e1 | e1
  · have e2 : 0 < m2 := by omega
    have s2 := nu_sin_lb e2 h2
    have z1 : nu_b L m1 = 1 / (L : ℝ) := by rw [e1]; exact nu_b_zero hL
    have : nu_b L m1 * nu_b L m2 ≤ nu_b L m2 * nu_b L m2 :=
      mul_le_mul_of_nonneg_right (by rw [z1]; exact g2) p2.le
    nlinarith [sq_nonneg (Real.sin (Real.pi * m1 / L))]
  · have s1 := nu_sin_lb e1 h1
    rcases Nat.eq_zero_or_pos m2 with e2 | e2
    · have z2 : nu_b L m2 = 1 / (L : ℝ) := by rw [e2]; exact nu_b_zero hL
      have : nu_b L m1 * nu_b L m2 ≤ nu_b L m1 * nu_b L m1 :=
        mul_le_mul_of_nonneg_left (by rw [z2]; exact g1) p1.le
      nlinarith [sq_nonneg (Real.sin (Real.pi * m2 / L))]
    · have s2 := nu_sin_lb e2 h2
      have : nu_b L m1 * nu_b L m2
          ≤ Real.sin (Real.pi * m1 / L) * Real.sin (Real.pi * m2 / L) :=
        mul_le_mul s1 s2 p2.le (le_trans p1.le s1)
      nlinarith [sq_nonneg (Real.sin (Real.pi * m1 / L) - Real.sin (Real.pi * m2 / L)),
        sq_nonneg (Real.sin (Real.pi * m1 / L)), sq_nonneg (Real.sin (Real.pi * m2 / L))]

lemma nu_one_sub_gq {L : ℕ} (q : Fin 2 → ZMod L) :
    1 - gq q = Real.sin (Real.pi * (q 0).val / L) ^ 2 + Real.sin (Real.pi * (q 1).val / L) ^ 2 := by
  unfold gq
  rw [Real.sin_sq_eq_half_sub, Real.sin_sq_eq_half_sub]
  have e0 : 2 * (Real.pi * ((q 0).val : ℝ) / L) = 2 * Real.pi * (q 0).val / L := by ring
  have e1 : 2 * (Real.pi * ((q 1).val : ℝ) / L) = 2 * Real.pi * (q 1).val / L := by ring
  rw [e0, e1]
  ring

lemma nu_gq_lb {L : ℕ} [NeZero L] (q : Fin 2 → ZMod L) (h : gq q < 1) :
    nu_b L (q 0).val * nu_b L (q 1).val ≤ 1 - gq q := by
  rw [nu_one_sub_gq]
  refine nu_b_mul_le (ZMod.val_lt _) (ZMod.val_lt _) ?_
  rintro ⟨h0, h1⟩
  have : gq q = 1 := by
    unfold gq
    rw [h0, h1]
    simp
  linarith

/-- the cosine only depends on the residue class -/
lemma nu_cos_nat {L : ℕ} [NeZero L] (n : ℕ) :
    Real.cos (2 * Real.pi * ((n : ZMod L)).val / L) = Real.cos (2 * Real.pi * n / L) := by
  have hL : (L : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne L
  rw [ZMod.val_natCast]
  have h : (n : ℝ) = (n % L : ℕ) + (L : ℝ) * (n / L : ℕ) := by exact_mod_cast (Nat.mod_add_div n L).symm
  have h2 : 2 * Real.pi * n / L = 2 * Real.pi * (n % L : ℕ) / L + (n / L : ℕ) * (2 * Real.pi) := by
    rw [h]
    field_simp
  rw [h2, Real.cos_add_nat_mul_two_pi]

/-- the shift by `(L/2, L/2)` changes the sign of the symbol -/
lemma nu_shift {L : ℕ} [NeZero L] (hL : Even L) :
    ∃ c : Fin 2 → ZMod L, ∀ q : Fin 2 → ZMod L, gq (q + c) = - gq q := by
  obtain ⟨K, hK⟩ := hL
  have hLne : (L : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne L
  have hKL : (L : ℝ) = 2 * K := by rw [hK]; push_cast; ring
  have h1 : ∀ a : ZMod L, Real.cos (2 * Real.pi * (a + ((K : ℕ) : ZMod L)).val / L)
      = - Real.cos (2 * Real.pi * a.val / L) := by
    intro a
    have e : a + ((K : ℕ) : ZMod L) = ((a.val + K : ℕ) : ZMod L) := by
      rw [Nat.cast_add, ZMod.natCast_zmod_val]
    rw [e, nu_cos_nat, ← Real.cos_add_pi]
    congr 1
    have hK0 : (K : ℝ) ≠ 0 := by
      intro h0; rw [h0] at hKL; simp at hKL; exact hLne (by rw [hKL]; simp)
    push_cast
    rw [hKL]
    field_simp
  refine ⟨fun _ => ((K : ℕ) : ZMod L), fun q => ?_⟩
  unfold gq
  simp only [Pi.add_apply]
  rw [h1, h1]
  ring

/-- `∑_{j ≤ K} j^{-3/4} ≤ 4 K^{1/4}` -/
lemma nu_sum_rpow (K : ℕ) :
    ∑ j ∈ range K, ((j : ℝ) + 1) ^ (-(3 / 4) : ℝ) ≤ 4 * (K : ℝ) ^ (1 / 4 : ℝ) := by
  induction K with
  | zero => simp
  | succ K ih =>
    rw [Finset.sum_range_succ]
    have hK : (0 : ℝ) ≤ K := Nat.cast_nonneg K
    have hK1 : (0 : ℝ) < (K : ℝ) + 1 := by positivity
    set a := ((K : ℝ) + 1) ^ (1 / 4 : ℝ) with ha
    set b := (K : ℝ) ^ (1 / 4 : ℝ) with hb
    have ha0 : 0 < a := Real.rpow_pos_of_pos hK1 _
    have hb0 : 0 ≤ b := Real.rpow_nonneg hK _
    have ha4 : a ^ 4 = (K : ℝ) + 1 := by
      rw [ha, ← Real.rpow_natCast, ← Real.rpow_mul hK1.le]; norm_num
    have hb4 : b ^ 4 = (K : ℝ) := by
      rw [hb, ← Real.rpow_natCast, ← Real.rpow_mul hK]; norm_num
    have hc : ((K : ℝ) + 1) ^ (-(3 / 4) : ℝ) = 1 / a ^ 3 := by
      rw [ha, ← Real.rpow_natCast, ← Real.rpow_mul hK1.le, one_div, ← Real.rpow_neg hK1.le]
      norm_num
    have key : 1 / a ^ 3 ≤ 4 * a - 4 * b := by
      rw [div_le_iff₀ (by positivity)]
      have h1 : 0 ≤ (a - b) ^ 2 * (3 * a ^ 2 + 2 * a * b + b ^ 2) := by positivity
      nlinarith
    push_cast
    rw [hc, ← ha]
    linarith

/-- one-dimensional sum -/
lemma nu_sum_b (L : ℕ) (hL : 0 < L) :
    ∑ m ∈ range L, (nu_b L m) ^ (-(3 / 4) : ℝ) ≤ 8 * L := by
  have hL' : (0 : ℝ) < L := by exact_mod_cast hL
  have h1 : ∀ m ∈ range L, (nu_b L m) ^ (-(3 / 4) : ℝ)
      ≤ (L : ℝ) ^ (3 / 4 : ℝ) * ((m : ℝ) + 1) ^ (-(3 / 4) : ℝ)
        + (L : ℝ) ^ (3 / 4 : ℝ) * (((L - 1 - m : ℕ) : ℝ) + 1) ^ (-(3 / 4) : ℝ) := by
    intro m hm
    have hm' := Finset.mem_range.mp hm
    have e : (((L - 1 - m : ℕ) : ℝ) + 1) = (L : ℝ) - m := by
      have : (L - 1 - m) + 1 + m = L := by omega
      have h2 : (((L - 1 - m : ℕ) : ℝ) + 1 + m) = L := by exact_mod_cast this
      linarith
    have hm1 : (m : ℝ) + 1 ≤ L := by exact_mod_cast hm'
    have hm0 : (0 : ℝ) ≤ m := Nat.cast_nonneg m
    have hdiv : ∀ t : ℝ, 0 < t → (t / L) ^ (-(3 / 4) : ℝ)
        = (L : ℝ) ^ (3 / 4 : ℝ) * t ^ (-(3 / 4) : ℝ) := by
      intro t ht
      rw [Real.div_rpow ht.le hL'.le, Real.rpow_neg hL'.le, div_inv_eq_mul, mul_comm]
    rw [e]
    have p1 : 0 ≤ (L : ℝ) ^ (3 / 4 : ℝ) * ((m : ℝ) + 1) ^ (-(3 / 4) : ℝ) := by positivity
    have p2 : 0 ≤ (L : ℝ) ^ (3 / 4 : ℝ) * ((L : ℝ) - m) ^ (-(3 / 4) : ℝ) :=
      mul_nonneg (Real.rpow_nonneg hL'.le _) (Real.rpow_nonneg (by linarith) _)
    unfold nu_b
    rcases min_choice ((m : ℝ) + 1) ((L : ℝ) - m) with h | h
    · rw [h, hdiv _ (by linarith)]; linarith
    · rw [h, hdiv _ (by linarith)]; linarith
  refine le_trans (Finset.sum_le_sum h1) ?_
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
    Finset.sum_range_reflect (fun j : ℕ => ((j : ℝ) + 1) ^ (-(3 / 4) : ℝ)) L]
  have h2 := nu_sum_rpow L
  have h3 : (L : ℝ) ^ (3 / 4 : ℝ) * (L : ℝ) ^ (1 / 4 : ℝ) = L := by
    rw [← Real.rpow_add hL']; norm_num
  have h4 := mul_le_mul_of_nonneg_left h2 (Real.rpow_nonneg hL'.le (3 / 4 : ℝ))
  nlinarith

/-- sums over residues as sums over `range` -/
lemma nu_sum_val (L : ℕ) [NeZero L] (f : ℕ → ℝ) :
    ∑ a : ZMod L, f a.val = ∑ m ∈ range L, f m := by
  obtain ⟨n, rfl⟩ : ∃ n, L = n + 1 := ⟨L - 1, (Nat.succ_pred_eq_of_ne_zero (NeZero.ne L)).symm⟩
  exact Fin.sum_univ_eq_sum_range f (n + 1)

/-- one-sided uniform bound -/
lemma nu_unif_one (L : ℕ) [NeZero L] :
    ∑ q : Fin 2 → ZMod L, (if gq q < 1 then (1 - gq q) ^ (-(3 / 4) : ℝ) else 0)
      ≤ 64 * (L : ℝ) ^ 2 := by
  have hL : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have h1 : ∀ q : Fin 2 → ZMod L, (if gq q < 1 then (1 - gq q) ^ (-(3 / 4) : ℝ) else 0)
      ≤ (nu_b L (q 0).val) ^ (-(3 / 4) : ℝ) * (nu_b L (q 1).val) ^ (-(3 / 4) : ℝ) := by
    intro q
    have p0 := nu_b_pos (ZMod.val_lt (q 0))
    have p1 := nu_b_pos (ZMod.val_lt (q 1))
    split_ifs with h
    · rw [← Real.mul_rpow p0.le p1.le]
      exact Real.rpow_le_rpow_of_nonpos (mul_pos p0 p1) (nu_gq_lb q h) (by norm_num)
    · positivity
  refine le_trans (Finset.sum_le_sum fun q _ => h1 q) ?_
  rw [nu_sum_fin2 (fun a b : ZMod L =>
    (nu_b L a.val) ^ (-(3 / 4) : ℝ) * (nu_b L b.val) ^ (-(3 / 4) : ℝ))]
  rw [← Finset.sum_mul_sum]
  rw [nu_sum_val L (fun m => (nu_b L m) ^ (-(3 / 4) : ℝ))]
  have h2 := nu_sum_b L hL
  have h3 : 0 ≤ ∑ m ∈ range L, (nu_b L m) ^ (-(3 / 4) : ℝ) := Finset.sum_nonneg fun m hm =>
    Real.rpow_nonneg (nu_b_pos (Finset.mem_range.mp hm)).le _
  nlinarith

/-- two-sided uniform bound -/
lemma nu_unif (L : ℕ) [NeZero L] (hL : Even L) :
    ∑ q : Fin 2 → ZMod L, (if |gq q| < 1 then (1 - |gq q|) ^ (-(3 / 4) : ℝ) else 0)
      ≤ 128 * (L : ℝ) ^ 2 := by
  obtain ⟨c, hc⟩ := nu_shift hL
  have h0 := nu_unif_one L
  have h1 : ∑ q : Fin 2 → ZMod L, (if -gq q < 1 then (1 - (-gq q)) ^ (-(3 / 4) : ℝ) else 0)
      = ∑ q : Fin 2 → ZMod L, (if gq q < 1 then (1 - gq q) ^ (-(3 / 4) : ℝ) else 0) := by
    simp_rw [← hc]
    exact Fintype.sum_equiv (Equiv.addRight c) _ _ (fun q => rfl)
  have h2 : ∀ q : Fin 2 → ZMod L, (if |gq q| < 1 then (1 - |gq q|) ^ (-(3 / 4) : ℝ) else 0)
      ≤ (if gq q < 1 then (1 - gq q) ^ (-(3 / 4) : ℝ) else 0)
        + (if -gq q < 1 then (1 - (-gq q)) ^ (-(3 / 4) : ℝ) else 0) := by
    intro q
    have n1 : 0 ≤ (if gq q < 1 then (1 - gq q) ^ (-(3 / 4) : ℝ) else 0) := by
      split_ifs with h
      · exact Real.rpow_nonneg (by linarith) _
      · exact le_rfl
    have n2 : 0 ≤ (if -gq q < 1 then (1 - (-gq q)) ^ (-(3 / 4) : ℝ) else 0) := by
      split_ifs with h
      · exact Real.rpow_nonneg (by linarith) _
      · exact le_rfl
    rcases abs_choice (gq q) with h | h
    · rw [h]; linarith
    · rw [h]; linarith
  refine le_trans (Finset.sum_le_sum fun q _ => h2 q) ?_
  rw [Finset.sum_add_distrib, h1]
  linarith

/-- gap: `1 - |g| ≥ 1/L^2` unless `|g| = 1` -/
lemma nu_gap (L : ℕ) [NeZero L] (hL : Even L) (q : Fin 2 → ZMod L) (h : |gq q| < 1) :
    1 / (L : ℝ) ^ 2 ≤ 1 - |gq q| := by
  have hL0 : (0 : ℝ) < L := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  have key : ∀ q : Fin 2 → ZMod L, gq q < 1 → 1 / (L : ℝ) ^ 2 ≤ 1 - gq q := by
    intro q hq
    refine le_trans ?_ (nu_gq_lb q hq)
    have g0 := nu_b_ge (ZMod.val_lt (q 0))
    have g1 := nu_b_ge (ZMod.val_lt (q 1))
    have : 1 / (L : ℝ) ^ 2 = 1 / L * (1 / L) := by field_simp
    rw [this]
    exact mul_le_mul g0 g1 (by positivity) (le_trans (by positivity) g0)
  obtain ⟨c, hc⟩ := nu_shift hL
  rcases abs_choice (gq q) with h1 | h1
  · rw [h1] at h ⊢; exact key q h
  · rw [h1] at h ⊢; rw [← hc] at h ⊢; exact key _ h

/-! ### assembly -/

/-- fourth roots -/
lemma nu_root (t : ℝ) (ht : 0 < t) : ∃ r : ℝ, 0 < r ∧ t = r ^ 4 ∧ Real.sqrt t = r ^ 2
    ∧ t ^ (-(3 / 4) : ℝ) = 1 / r ^ 3 := by
  have hr4 : (t ^ (1 / 4 : ℝ)) ^ 4 = t := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul ht.le]; norm_num
  refine ⟨t ^ (1 / 4 : ℝ), Real.rpow_pos_of_pos ht _, hr4.symm, ?_, ?_⟩
  · have h2 : ((t ^ (1 / 4 : ℝ)) ^ 2) ^ 2 = t := by rw [← pow_mul]; exact hr4
    calc Real.sqrt t = Real.sqrt (((t ^ (1 / 4 : ℝ)) ^ 2) ^ 2) := by rw [h2]
      _ = (t ^ (1 / 4 : ℝ)) ^ 2 := Real.sqrt_sq (by positivity)
  · rw [← Real.rpow_natCast, ← Real.rpow_mul ht.le, one_div, ← Real.rpow_neg ht.le]
    norm_num

/-- the remainder of the truncated series is small compared with `t^{-3/4}` -/
lemma nu_small (ε : ℝ) (hε : 0 < ε) : ∃ N : ℕ, ∀ t : ℝ, 0 < t → t ≤ 1 →
    (1 - t) ^ N * (1 / Real.sqrt t) ≤ ε * t ^ (-(3 / 4) : ℝ) := by
  obtain ⟨N, hN⟩ := exists_nat_ge (1 / ε ^ 4)
  refine ⟨N, fun t ht ht1 => ?_⟩
  obtain ⟨r, hr, h1, h2, h3⟩ := nu_root t ht
  rw [h2, h3]
  have hN' : 1 ≤ (N : ℝ) * ε ^ 4 := by
    rw [div_le_iff₀ (by positivity)] at hN; exact hN
  have hz0 : 0 ≤ (1 - t) ^ N := pow_nonneg (by linarith) N
  have hz1 : (1 - t) ^ N ≤ 1 := pow_le_one₀ (by linarith) (by linarith)
  have hb : (1 - t) ^ N * (1 + N * t) ≤ 1 := by
    have b1 : 1 + (N : ℝ) * t ≤ (1 + t) ^ N := one_add_mul_le_pow (by linarith) N
    calc (1 - t) ^ N * (1 + N * t) ≤ (1 - t) ^ N * (1 + t) ^ N := mul_le_mul_of_nonneg_left b1 hz0
      _ = (1 - t ^ 2) ^ N := by rw [← mul_pow]; ring_nf
      _ ≤ 1 := pow_le_one₀ (by nlinarith) (by nlinarith)
  set z := (1 - t) ^ N with hz
  have h4 : z * t ≤ ε ^ 4 := by
    have e4 : 0 < ε ^ 4 := by positivity
    have c1 : z * t * N ≤ 1 := by nlinarith
    have hNpos : (0 : ℝ) < N := by
      by_contra hcon
      have : (N : ℝ) * ε ^ 4 ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (not_lt.mp hcon) e4.le
      linarith
    have c2 : z * t * N ≤ ε ^ 4 * N := by linarith
    exact le_of_mul_le_mul_right c2 hNpos
  have h5 : (z * r) ^ 4 ≤ ε ^ 4 := by
    have z4 : z ^ 4 ≤ z := by
      calc z ^ 4 = z * z ^ 3 := by ring
        _ ≤ z * 1 := mul_le_mul_of_nonneg_left (pow_le_one₀ hz0 hz1) hz0
        _ = z := mul_one z
    calc (z * r) ^ 4 = z ^ 4 * t := by rw [mul_pow, ← h1]
      _ ≤ z * t := mul_le_mul_of_nonneg_right z4 ht.le
      _ ≤ ε ^ 4 := h4
  have h6 : z * r ≤ ε := (pow_le_pow_iff_left₀ (by positivity) hε.le (by norm_num)).mp h5
  have h7 : z * (1 / r ^ 2) = (z * r) * (1 / r ^ 3) := by field_simp
  rw [h7]
  exact mul_le_mul_of_nonneg_right h6 (by positivity)

/-- the term `1/(L(1-|g|))` is small compared with `(1-|g|)^{-3/4}` -/
lemma nu_err (L : ℝ) (hL : 10 ^ 10 ≤ L) (t : ℝ) (ht : 1 / L ^ 2 ≤ t) :
    1 / (L * t) ≤ 1 / 10 ^ 5 * t ^ (-(3 / 4) : ℝ) := by
  have hL0 : 0 < L := lt_of_lt_of_le (by norm_num) hL
  have ht0 : 0 < t := lt_of_lt_of_le (by positivity) ht
  obtain ⟨r, hr, h1, _, h3⟩ := nu_root t ht0
  rw [h3]
  have h4 : 1 ≤ t * L ^ 2 := by
    rw [div_le_iff₀ (by positivity)] at ht; exact ht
  have h5 : (1 : ℝ) ^ 4 ≤ (1 / 10 ^ 5 * L * r) ^ 4 := by
    have e : (1 / 10 ^ 5 * L * r) ^ 4 = (1 / 10 ^ 10 * L) ^ 2 * (t * L ^ 2) := by rw [h1]; ring
    have h6 : 1 ≤ 1 / 10 ^ 10 * L := by linarith
    have h7 : 1 ≤ (1 / 10 ^ 10 * L) ^ 2 := one_le_pow₀ h6
    rw [e, one_pow]
    nlinarith
  have h6 : 1 ≤ 1 / 10 ^ 5 * L * r :=
    (pow_le_pow_iff_left₀ (by norm_num) (by positivity) (by norm_num)).mp h5
  have h7 : 1 / 10 ^ 5 * (1 / r ^ 3) = (1 / 10 ^ 5 * L * r) * (1 / (L * t)) := by
    rw [h1]; field_simp
  rw [h7]
  exact le_mul_of_one_le_left (by positivity) h6

/-- pointwise bound -/
lemma nu_point (L : ℝ) (hL : 10 ^ 10 ≤ L) (N : ℕ) (ε : ℝ) (hε : 0 < ε)
    (hN : ∀ t : ℝ, 0 < t → t ≤ 1 → (1 - t) ^ N * (1 / Real.sqrt t) ≤ ε * t ^ (-(3 / 4) : ℝ))
    (g : ℝ) (hg : |g| < 1) (hgap : 1 / L ^ 2 ≤ 1 - |g|) :
    |g| * (1 / Real.sqrt ((1 - |g|) * (2 - |g|)) + 1 / (L * (1 - |g|)) + 1 / L)
      ≤ 99 / 70 * (∑ n ∈ range N, nu_c n * g ^ (2 * n)) - 5 / 4 * (1 - g ^ 2 + g ^ 4 - g ^ 6)
        + (99 / 70 * ε + 1 / 10 ^ 5) * (1 - |g|) ^ (-(3 / 4) : ℝ) + 1 / L := by
  have hL0 : 0 < L := lt_of_lt_of_le (by norm_num) hL
  have hx0 : 0 ≤ |g| := abs_nonneg g
  have e2 : g ^ 2 = |g| ^ 2 := (sq_abs g).symm
  have e4 : g ^ 4 = |g| ^ 4 := by
    calc g ^ 4 = (g ^ 2) ^ 2 := by ring
      _ = |g| ^ 4 := by rw [e2]; ring
  have e6 : g ^ 6 = |g| ^ 6 := by
    calc g ^ 6 = (g ^ 2) ^ 3 := by ring
      _ = |g| ^ 6 := by rw [e2]; ring
  have eP : ∑ n ∈ range N, nu_c n * g ^ (2 * n) = ∑ n ∈ range N, nu_c n * (|g| ^ 2) ^ n :=
    Finset.sum_congr rfl fun n _ => by rw [pow_mul, e2]
  rw [e4, e6, eP, e2]
  set x := |g| with hx
  have hx1 : 0 < 1 - x := by linarith
  have hy0 : 0 ≤ x ^ 2 := by positivity
  have hy1 : x ^ 2 < 1 := by nlinarith
  have m1 := nu_major x hx0 hg
  have m2 := nu_trunc N (x ^ 2) hy0 hy1
  have m3 := hN (1 - x ^ 2) (by linarith) (by linarith)
  rw [sub_sub_cancel] at m3
  have m4 : (1 - x ^ 2) ^ (-(3 / 4) : ℝ) ≤ (1 - x) ^ (-(3 / 4) : ℝ) :=
    Real.rpow_le_rpow_of_nonpos hx1 (by nlinarith) (by norm_num)
  have m5 := mul_le_mul_of_nonneg_left m4 hε.le
  have m6 := nu_err L hL (1 - x) hgap
  have m7 : x * (1 / (L * (1 - x))) ≤ 1 / (L * (1 - x)) :=
    mul_le_of_le_one_left (by positivity) hg.le
  have m8 : x * (1 / L) ≤ 1 / L := mul_le_of_le_one_left (by positivity) hg.le
  have m9 : 5 / 4 * (1 - x ^ 2) * (1 + x ^ 4) = 5 / 4 * (1 - x ^ 2 + x ^ 4 - x ^ 6) := by ring
  rw [m9] at m1
  rw [mul_add, mul_add]
  linarith

/-- the bound at points with `|g| = 1` -/
lemma nu_point_one (L : ℝ) (hL : 0 < L) (N : ℕ) (g : ℝ) (hg : |g| = 1) :
    0 ≤ 99 / 70 * (∑ n ∈ range N, nu_c n * g ^ (2 * n)) - 5 / 4 * (1 - g ^ 2 + g ^ 4 - g ^ 6)
        + 1 / L := by
  have e2 : g ^ 2 = 1 := by rw [← sq_abs, hg, one_pow]
  have e4 : g ^ 4 = 1 := by
    calc g ^ 4 = (g ^ 2) ^ 2 := by ring
      _ = 1 := by rw [e2]; ring
  have e6 : g ^ 6 = 1 := by
    calc g ^ 6 = (g ^ 2) ^ 3 := by ring
      _ = 1 := by rw [e2]; ring
  have eP : 0 ≤ ∑ n ∈ range N, nu_c n * g ^ (2 * n) := Finset.sum_nonneg fun n _ => by
    rw [pow_mul, e2, one_pow, mul_one]
    exact (nu_c_pos n).le
  have : 0 < 1 / L := by positivity
  rw [e2, e4, e6]
  linarith

lemma nu_abs_le_one {L : ℕ} (q : Fin 2 → ZMod L) : |gq q| ≤ 1 := by
  unfold gq
  rw [abs_le]
  constructor
  · linarith [Real.neg_one_le_cos (2 * Real.pi * (q 0).val / L),
      Real.neg_one_le_cos (2 * Real.pi * (q 1).val / L)]
  · linarith [Real.cos_le_one (2 * Real.pi * (q 0).val / L),
      Real.cos_le_one (2 * Real.pi * (q 1).val / L)]

theorem num_sum : ∃ δ : ℝ, 0 < δ ∧ ∃ L0 : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L0 ≤ L →
    (∑ q : Fin 2 → ZMod L, if |gq q| < 1 then
      |gq q| * (1 / Real.sqrt ((1 - |gq q|) * (2 - |gq q|)) + 1 / (L * (1 - |gq q|)) + 1 / L) else 0)
      ≤ (1 - δ) * (L : ℝ) ^ 2 := by
  obtain ⟨N, hN⟩ := nu_small (1 / 10 ^ 5) (by norm_num)
  refine ⟨1 / 100, by norm_num, max (10 ^ 10) (2 * N + 7), ?_⟩
  intro L _ hE hL
  have hL1 : 10 ^ 10 ≤ L := le_trans (le_max_left _ _) hL
  have hL2 : 2 * N + 7 ≤ L := le_trans (le_max_right _ _) hL
  have hL1' : (10 : ℝ) ^ 10 ≤ L := by exact_mod_cast hL1
  have hL0 : (0 : ℝ) < L := lt_of_lt_of_le (by norm_num) hL1'
  -- pointwise bound
  have h1 : ∀ q : Fin 2 → ZMod L, (if |gq q| < 1 then
      |gq q| * (1 / Real.sqrt ((1 - |gq q|) * (2 - |gq q|)) + 1 / (L * (1 - |gq q|)) + 1 / L) else 0)
      ≤ 99 / 70 * (∑ n ∈ range N, nu_c n * gq q ^ (2 * n))
        - 5 / 4 * (1 - gq q ^ 2 + gq q ^ 4 - gq q ^ 6)
        + (99 / 70 * (1 / 10 ^ 5) + 1 / 10 ^ 5)
          * (if |gq q| < 1 then (1 - |gq q|) ^ (-(3 / 4) : ℝ) else 0) + 1 / L := by
    intro q
    split_ifs with h
    · exact nu_point L hL1' N _ (by norm_num) hN (gq q) h (nu_gap L hE q h)
    · have := nu_point_one L hL0 N (gq q) (le_antisymm (nu_abs_le_one q) (not_lt.mp h))
      linarith
  refine le_trans (Finset.sum_le_sum fun q _ => h1 q) ?_
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum]
  -- the main series
  have s1 : ∑ q : Fin 2 → ZMod L, ∑ n ∈ range N, nu_c n * gq q ^ (2 * n)
      = (∑ n ∈ range N, nu_c n ^ 3) * (L : ℝ) ^ 2 := by
    rw [Finset.sum_comm, Finset.sum_mul]
    refine Finset.sum_congr rfl fun n hn => ?_
    have hn' := Finset.mem_range.mp hn
    rw [← Finset.mul_sum, nu_moment L n (by omega)]
    ring
  have c1 : nu_c 1 = 1 / 2 := by have := nu_c_succ 0; rw [nu_c_zero] at this; norm_num at this ⊢; linarith
  have c2 : nu_c 2 = 3 / 8 := by have := nu_c_succ 1; rw [c1] at this; norm_num at this ⊢; linarith
  have c3 : nu_c 3 = 5 / 16 := by have := nu_c_succ 2; rw [c2] at this; norm_num at this ⊢; linarith
  have m0 : ∑ q : Fin 2 → ZMod L, (1 : ℝ) = (L : ℝ) ^ 2 := by simp
  have m1 : ∑ q : Fin 2 → ZMod L, gq q ^ 2 = 1 / 4 * (L : ℝ) ^ 2 := by
    have := nu_moment L 1 (by omega)
    rw [c1] at this
    norm_num at this ⊢; exact this
  have m2 : ∑ q : Fin 2 → ZMod L, gq q ^ 4 = 9 / 64 * (L : ℝ) ^ 2 := by
    have := nu_moment L 2 (by omega)
    rw [c2] at this
    norm_num at this ⊢; exact this
  have m3 : ∑ q : Fin 2 → ZMod L, gq q ^ 6 = 25 / 256 * (L : ℝ) ^ 2 := by
    have := nu_moment L 3 (by omega)
    rw [c3] at this
    norm_num at this ⊢; exact this
  have s2 : ∑ q : Fin 2 → ZMod L, (1 - gq q ^ 2 + gq q ^ 4 - gq q ^ 6)
      = 203 / 256 * (L : ℝ) ^ 2 := by
    rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_sub_distrib, m0, m1, m2, m3]
    ring
  have s3 := nu_unif L hE
  have s4 : ∑ q : Fin 2 → ZMod L, 1 / (L : ℝ) = L := by
    have : ∑ q : Fin 2 → ZMod L, 1 / (L : ℝ) = (∑ q : Fin 2 → ZMod L, (1 : ℝ)) * (1 / L) := by
      rw [Finset.sum_mul]; simp
    rw [this, m0]
    field_simp
  rw [s1, s2, s4]
  have s5 := nu_cube_sum N
  have hLsq : (0 : ℝ) < (L : ℝ) ^ 2 := by positivity
  have s6 : (∑ n ∈ range N, nu_c n ^ 3) * (L : ℝ) ^ 2 ≤ 6971 / 5000 * (L : ℝ) ^ 2 :=
    mul_le_mul_of_nonneg_right s5 hLsq.le
  have s7 : (L : ℝ) ≤ 1 / 10 ^ 10 * (L : ℝ) ^ 2 := by nlinarith
  linarith

end D3

end

/-! ### part SU -/
section

open Finset Dimer3D

namespace D3

/-- one-dimensional dispersion -/
noncomputable def su_e1 {L : ℕ} (a : ZMod L) : ℝ :=
  2 * (1 - Real.cos (2 * Real.pi * a.val / L))

lemma su_e1_nonneg {L : ℕ} (a : ZMod L) : 0 ≤ su_e1 a := by
  unfold su_e1
  have := Real.cos_le_one (2 * Real.pi * a.val / L)
  linarith

lemma su_e1_le {L : ℕ} (a : ZMod L) : su_e1 a ≤ 4 := by
  unfold su_e1
  have := Real.neg_one_le_cos (2 * Real.pi * a.val / L)
  linarith

lemma su_e1_zero {L : ℕ} : su_e1 (0 : ZMod L) = 0 := by
  simp [su_e1]

/-- the three-dimensional dispersion splits -/
lemma su_ep3 {L : ℕ} (w : ZMod L) (p : Pl L) :
    ep3 (st w p) = su_e1 w + (su_e1 (p 0) + su_e1 (p 1)) := by
  simp [ep3, st, su_e1, Fin.sum_univ_succ]

/-- the dispersion at an integer mode -/
lemma su_e1_int {L : ℕ} [NeZero L] (m : ℤ) :
    su_e1 ((m : ℤ) : ZMod L) = 2 * (1 - Real.cos (2 * Real.pi * m / L)) := by
  have hL : (L : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne L)
  have h1 : (((m : ℤ) : ZMod L).val : ℤ) = m % L := ZMod.val_intCast m
  unfold su_e1
  generalize ((m : ℤ) : ZMod L).val = v at h1 ⊢
  have h3 : (m : ℤ) = (v : ℤ) + L * (m / L) := by
    rw [h1]; exact (Int.emod_add_mul_ediv m L).symm
  have h2 : (m : ℝ) = (v : ℝ) + L * ((m / L : ℤ) : ℝ) := by exact_mod_cast h3
  have h4 : 2 * Real.pi * (m : ℝ) / L
      = 2 * Real.pi * (v : ℝ) / L + ((m / L : ℤ) : ℝ) * (2 * Real.pi) := by
    generalize ((m / L : ℤ) : ℝ) = q at h2 ⊢
    rw [h2]
    field_simp
  rw [h4, Real.cos_add_int_mul_two_pi]

/-- quadratic lower bound -/
lemma su_e1_int_ge {L : ℕ} [NeZero L] (m : ℤ) (h : 2 * |(m : ℝ)| ≤ L) :
    16 * (m : ℝ) ^ 2 / (L : ℝ) ^ 2 ≤ su_e1 ((m : ℤ) : ZMod L) := by
  have hL : (0 : ℝ) < L := Nat.cast_pos.mpr (Nat.pos_of_ne_zero (NeZero.ne L))
  have hpi := Real.pi_pos
  rw [su_e1_int]
  have h1 : |2 * Real.pi * (m : ℝ) / L| ≤ Real.pi := by
    rw [abs_div, abs_mul, abs_of_pos hL, abs_of_pos (by positivity : (0 : ℝ) < 2 * Real.pi),
      div_le_iff₀ hL]
    nlinarith
  have h2 := Real.cos_le_one_sub_mul_cos_sq h1
  have h3 : 2 / Real.pi ^ 2 * (2 * Real.pi * (m : ℝ) / L) ^ 2 = 8 * (m : ℝ) ^ 2 / (L : ℝ) ^ 2 := by
    field_simp
    ring
  rw [h3] at h2
  have h4 : 16 * (m : ℝ) ^ 2 / (L : ℝ) ^ 2 = 2 * (8 * (m : ℝ) ^ 2 / (L : ℝ) ^ 2) := by ring
  rw [h4]
  linarith

/-- quadratic upper bound -/
lemma su_e1_int_le {L : ℕ} [NeZero L] (m : ℤ) :
    su_e1 ((m : ℤ) : ZMod L) ≤ 40 * (m : ℝ) ^ 2 / (L : ℝ) ^ 2 := by
  have hL : (0 : ℝ) < L := Nat.cast_pos.mpr (Nat.pos_of_ne_zero (NeZero.ne L))
  have hpi := Real.pi_pos
  have hpi2 := Real.pi_lt_d2
  rw [su_e1_int]
  have h2 := Real.one_sub_sq_div_two_le_cos (x := 2 * Real.pi * (m : ℝ) / L)
  have h3 : (2 * Real.pi * (m : ℝ) / L) ^ 2 = 4 * Real.pi ^ 2 * ((m : ℝ) ^ 2 / (L : ℝ) ^ 2) := by
    field_simp
    ring
  have h5 : 0 ≤ (m : ℝ) ^ 2 / (L : ℝ) ^ 2 := by positivity
  have h6 : 4 * Real.pi ^ 2 ≤ 40 := by nlinarith
  have h7 := mul_le_mul_of_nonneg_right h6 h5
  have h4 : 40 * (m : ℝ) ^ 2 / (L : ℝ) ^ 2 = 40 * ((m : ℝ) ^ 2 / (L : ℝ) ^ 2) := by ring
  rw [h4]
  rw [h3] at h2
  linarith

/-- shift by half a period -/
lemma su_e1_half {L : ℕ} [NeZero L] (hev : Even L) (w : ZMod L) :
    su_e1 (w + ((L / 2 : ℕ) : ZMod L)) = 4 - su_e1 w := by
  have hL : (0 : ℝ) < L := Nat.cast_pos.mpr (Nat.pos_of_ne_zero (NeZero.ne L))
  obtain ⟨h, hh⟩ := hev
  have h2 : L / 2 = h := by omega
  have h3 : w + ((L / 2 : ℕ) : ZMod L) = (((w.val : ℤ) + (h : ℤ) : ℤ) : ZMod L) := by
    rw [h2]; push_cast; rw [ZMod.natCast_zmod_val]
  rw [h3, su_e1_int]
  unfold su_e1
  have h4 : 2 * Real.pi * (((w.val : ℤ) + (h : ℤ) : ℤ) : ℝ) / L
      = 2 * Real.pi * (w.val : ℝ) / L + Real.pi := by
    have h5 : (L : ℝ) = 2 * h := by rw [hh]; push_cast; ring
    push_cast
    have h6 : (h : ℝ) = L / 2 := by linarith
    rw [h6]
    field_simp
  rw [h4, Real.cos_add_pi]
  ring

/-- pointwise bound of the inverse square root of the dispersion -/
lemma su_inv_le {L : ℕ} (hL0 : 0 < L) (j : ℕ) (hj : j < L) :
    1 / Real.sqrt (2 * (1 - Real.cos (2 * Real.pi * (j : ℝ) / L)))
      ≤ (L : ℝ) / 4 * (1 / (j : ℝ) + 1 / ((L : ℝ) - j)) := by
  have hL : (0 : ℝ) < L := Nat.cast_pos.mpr hL0
  have hpi := Real.pi_pos
  have hjL : (j : ℝ) < L := Nat.cast_lt.mpr hj
  have hd : (0 : ℝ) < (L : ℝ) - j := by linarith
  rcases Nat.eq_zero_or_pos j with h0 | h0
  · subst h0
    simp
    positivity
  have hj0 : (0 : ℝ) < j := Nat.cast_pos.mpr h0
  -- the key bound for a number in the first half
  have key : ∀ x : ℝ, 0 < x → 2 * x ≤ L →
      1 / Real.sqrt (2 * (1 - Real.cos (2 * Real.pi * x / L))) ≤ (L : ℝ) / 4 * (1 / x) := by
    intro x hx hx2
    have h1 : |2 * Real.pi * x / L| ≤ Real.pi := by
      rw [abs_of_pos (by positivity), div_le_iff₀ hL]
      nlinarith
    have h2 := Real.cos_le_one_sub_mul_cos_sq h1
    have h3 : 2 / Real.pi ^ 2 * (2 * Real.pi * x / L) ^ 2 = 8 * x ^ 2 / (L : ℝ) ^ 2 := by
      field_simp
      ring
    rw [h3] at h2
    have h4 : (4 * x / L) ^ 2 ≤ 2 * (1 - Real.cos (2 * Real.pi * x / L)) := by
      have : (4 * x / L) ^ 2 = 2 * (8 * x ^ 2 / (L : ℝ) ^ 2) := by ring
      rw [this]; linarith
    have h5 : 4 * x / L ≤ Real.sqrt (2 * (1 - Real.cos (2 * Real.pi * x / L))) :=
      Real.le_sqrt_of_sq_le h4
    have h6 : 0 < 4 * x / L := by positivity
    calc 1 / Real.sqrt (2 * (1 - Real.cos (2 * Real.pi * x / L))) ≤ 1 / (4 * x / L) :=
          one_div_le_one_div_of_le h6 h5
      _ = (L : ℝ) / 4 * (1 / x) := by field_simp
  have hp1 : 0 ≤ (L : ℝ) / 4 * (1 / (j : ℝ)) := by positivity
  have hp2 : 0 ≤ (L : ℝ) / 4 * (1 / ((L : ℝ) - j)) := by positivity
  rw [mul_add]
  rcases le_total (2 * (j : ℝ)) L with h | h
  · have := key j hj0 h
    linarith
  · have h7 := key ((L : ℝ) - j) hd (by linarith)
    have h8 : Real.cos (2 * Real.pi * ((L : ℝ) - j) / L) = Real.cos (2 * Real.pi * (j : ℝ) / L) := by
      have : 2 * Real.pi * ((L : ℝ) - j) / L = 2 * Real.pi - 2 * Real.pi * (j : ℝ) / L := by
        field_simp
      rw [this, Real.cos_two_pi_sub]
    rw [h8] at h7
    linarith

/-- partial sums of the harmonic series against the square root -/
lemma su_harm (n : ℕ) : ∑ j ∈ range n, 1 / ((j : ℝ) + 1) ≤ 2 * Real.sqrt n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    have h1 : (0 : ℝ) < (n : ℝ) + 1 := by linarith
    have hs1 := Real.sq_sqrt hn
    have hs2 := Real.sq_sqrt h1.le
    have hp1 := Real.sqrt_nonneg (n : ℝ)
    have hp2 := Real.sqrt_pos.mpr h1
    have hp3 : Real.sqrt (n : ℝ) ≤ Real.sqrt ((n : ℝ) + 1) := Real.sqrt_le_sqrt (by linarith)
    have hp4 : 1 ≤ Real.sqrt ((n : ℝ) + 1) := by
      rw [Real.one_le_sqrt]; linarith
    push_cast
    generalize Real.sqrt (n : ℝ) = a at *
    generalize Real.sqrt ((n : ℝ) + 1) = b at *
    have h2 : 1 / ((n : ℝ) + 1) ≤ 2 * b - 2 * a := by
      rw [div_le_iff₀ h1, ← hs2]
      have h5 : b ^ 2 - a ^ 2 = 1 := by rw [hs1, hs2]; ring
      -- `1 = (b - a) (b + a) ≤ 2 b (b - a) ≤ 2 b ^ 2 (b - a)`
      have h6 : 0 ≤ b - a := by linarith
      nlinarith [mul_nonneg h6 h6, mul_nonneg (mul_nonneg h6 hp2.le) (sub_nonneg.mpr hp4)]
    linarith

/-- the sum of inverse square roots over the circle -/
lemma su_A {L : ℕ} [NeZero L] :
    ∑ w : ZMod L, 1 / Real.sqrt (su_e1 w) ≤ (L : ℝ) * Real.sqrt L := by
  have hL0 : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have hL : (0 : ℝ) < L := Nat.cast_pos.mpr hL0
  have h1 : ∑ w : ZMod L, 1 / Real.sqrt (su_e1 w)
      = ∑ j ∈ range L, 1 / Real.sqrt (2 * (1 - Real.cos (2 * Real.pi * (j : ℝ) / L))) := by
    refine Finset.sum_nbij (fun w : ZMod L => w.val) ?_ ?_ ?_ ?_
    · intro w _
      exact mem_range.mpr (ZMod.val_lt w)
    · intro a _ b _ hab
      exact ZMod.val_injective L hab
    · intro j hj
      have hj' : j < L := by simpa using hj
      exact ⟨(j : ZMod L), by simp, ZMod.val_natCast_of_lt hj'⟩
    · intro w _
      rfl
  rw [h1]
  have h2 : ∑ j ∈ range L, 1 / Real.sqrt (2 * (1 - Real.cos (2 * Real.pi * (j : ℝ) / L)))
      ≤ ∑ j ∈ range L, (L : ℝ) / 4 * (1 / (j : ℝ) + 1 / ((L : ℝ) - j)) :=
    sum_le_sum (fun j hj => su_inv_le hL0 j (mem_range.mp hj))
  refine h2.trans ?_
  rw [← mul_sum, sum_add_distrib]
  have h3 : ∑ j ∈ range L, 1 / (j : ℝ) ≤ 2 * Real.sqrt L := by
    refine le_trans ?_ (su_harm L)
    obtain ⟨n, rfl⟩ : ∃ n, L = n + 1 := ⟨L - 1, by omega⟩
    rw [sum_range_succ', sum_range_succ]
    have : (0 : ℝ) ≤ 1 / ((n : ℝ) + 1) := by positivity
    simp only [Nat.cast_add, Nat.cast_one, Nat.cast_zero, div_zero, add_zero]
    linarith
  have h4 : ∑ j ∈ range L, 1 / ((L : ℝ) - j) ≤ 2 * Real.sqrt L := by
    refine le_trans (le_of_eq ?_) (su_harm L)
    rw [← sum_range_reflect (fun j : ℕ => 1 / ((j : ℝ) + 1)) L]
    refine sum_congr rfl (fun j hj => ?_)
    have hj' : j < L := mem_range.mp hj
    have h5 : ((L - 1 - j : ℕ) : ℝ) + 1 = (L : ℝ) - j := by
      have h6 : L - 1 - j + 1 + j = L := by omega
      have h7 : ((L - 1 - j : ℕ) : ℝ) + 1 + j = L := by exact_mod_cast h6
      linarith
    rw [h5]
  calc (L : ℝ) / 4 * (∑ j ∈ range L, 1 / (j : ℝ) + ∑ j ∈ range L, 1 / ((L : ℝ) - j))
      ≤ (L : ℝ) / 4 * (2 * Real.sqrt L + 2 * Real.sqrt L) :=
        mul_le_mul_of_nonneg_left (add_le_add h3 h4) (by positivity)
    _ = (L : ℝ) * Real.sqrt L := by ring

/-- the zero set of the dispersion -/
lemma su_e1_pos {L : ℕ} [NeZero L] (w : ZMod L) (hw : w ≠ 0) : 0 < su_e1 w := by
  have hL0 : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have hL : (0 : ℝ) < L := Nat.cast_pos.mpr hL0
  have hpi := Real.pi_pos
  have h1 : 0 < w.val := Nat.pos_of_ne_zero (fun h => hw ((ZMod.val_eq_zero w).mp h))
  have h2 : w.val < L := ZMod.val_lt w
  have h1' : (0 : ℝ) < w.val := Nat.cast_pos.mpr h1
  have h2' : (w.val : ℝ) < L := Nat.cast_lt.mpr h2
  refine lt_of_le_of_ne (su_e1_nonneg w) (fun h => ?_)
  unfold su_e1 at h
  have h3 : Real.cos (2 * Real.pi * (w.val : ℝ) / L) = 1 := by linarith
  have h4 : 2 * Real.pi * (w.val : ℝ) / L = 0 := by
    refine (Real.cos_eq_one_iff_of_lt_of_lt ?_ ?_).mp h3
    · have : 0 < 2 * Real.pi * (w.val : ℝ) / L := by positivity
      linarith
    · rw [div_lt_iff₀ hL]
      nlinarith
  have h5 : 0 < 2 * Real.pi * (w.val : ℝ) / L := by positivity
  linarith

lemma su_NN_nonneg {L : ℕ} (k : Fin 3 → ZMod L) : 0 ≤ NN k := by
  unfold NN
  split_ifs <;> positivity

/-- the size function away from the two singular points -/
lemma su_NN_le {L : ℕ} (k : Fin 3 → ZMod L) (h0 : 0 < ep3 k) (h5 : ep3 k ≤ 5) :
    NN k ≤ 2 * Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt (ep3 k)) := by
  unfold NN
  rw [ite_eq_right (by rintro (h | h) <;> linarith)]
  have h1 : 1 / Real.sqrt (12 - ep3 k) ≤ 1 / Real.sqrt (ep3 k) :=
    one_div_le_one_div_of_le (Real.sqrt_pos.mpr h0) (Real.sqrt_le_sqrt (by linarith))
  have h2 := Real.sqrt_nonneg ((L : ℝ) ^ 3)
  have h3 := mul_le_mul_of_nonneg_left h1 h2
  linarith

/-- the size function at zero plane momentum -/
lemma su_NN_zero_le {L : ℕ} [NeZero L] (w : ZMod L) :
    NN (st w (md (0 : Fin 2 → ℤ))) ≤
      (if w = 0 then (L : ℝ) ^ 3 else 0) +
        2 * Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt (su_e1 w)) := by
  have hep : ep3 (st w (md (0 : Fin 2 → ℤ))) = su_e1 w := by
    rw [su_ep3]
    simp [md, su_e1_zero]
  by_cases hw : w = 0
  · subst hw
    have h1 : NN (st (0 : ZMod L) (md (0 : Fin 2 → ℤ))) = (L : ℝ) ^ 3 := by
      unfold NN
      rw [hep, su_e1_zero]
      simp
    rw [h1, su_e1_zero]
    simp
  · have h1 := su_NN_le (st w (md (0 : Fin 2 → ℤ))) (by rw [hep]; exact su_e1_pos w hw)
      (by rw [hep]; linarith [su_e1_le w])
    rw [hep] at h1
    rw [ite_eq_right hw, zero_add]
    exact h1

/-- the size function at a small nonzero plane momentum with plane dispersion `e` -/
lemma su_NN_m_le {L : ℕ} [NeZero L] (w : ZMod L) (p : Pl L) (e : ℝ)
    (he : e = su_e1 (p 0) + su_e1 (p 1)) (he0 : 0 < e) (he1 : e ≤ 1) :
    NN (st w p) ≤ 2 * Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt (su_e1 w + e)) := by
  have hep : ep3 (st w p) = su_e1 w + e := by rw [su_ep3, he]
  have h0 := su_e1_nonneg w
  have h4 := su_e1_le w
  have h1 := su_NN_le (st w p) (by rw [hep]; linarith) (by rw [hep]; linarith)
  rwa [hep] at h1

/-- first mode sum -/
lemma su_first {L : ℕ} [NeZero L] (p : Pl L) (e : ℝ)
    (he : e = su_e1 (p 0) + su_e1 (p 1)) (he0 : 0 < e) (he1 : e ≤ 1) :
    ∑ w : ZMod L, NN (st w p) * NN (st w (md (0 : Fin 2 → ℤ)))
      ≤ 6 * (L : ℝ) ^ 4 * Real.sqrt L * (1 / Real.sqrt e) := by
  have hL : (0 : ℝ) < L := Nat.cast_pos.mpr (Nat.pos_of_ne_zero (NeZero.ne L))
  have hs : Real.sqrt ((L : ℝ) ^ 3) = L * Real.sqrt L := by
    rw [show (L : ℝ) ^ 3 = (L : ℝ) ^ 2 * L by ring, Real.sqrt_mul (by positivity),
      Real.sqrt_sq hL.le]
  have hr2 : Real.sqrt (L : ℝ) ^ 2 = L := Real.sq_sqrt hL.le
  have hr0 : 0 ≤ Real.sqrt (L : ℝ) := Real.sqrt_nonneg _
  have hA := su_A (L := L)
  have hq : 0 ≤ 1 / Real.sqrt e := by positivity
  have h1 : ∀ w : ZMod L, NN (st w p) * NN (st w (md (0 : Fin 2 → ℤ))) ≤
      2 * Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt e) *
        ((if w = 0 then (L : ℝ) ^ 3 else 0) +
          2 * Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt (su_e1 w))) := by
    intro w
    refine mul_le_mul ?_ (su_NN_zero_le w) (su_NN_nonneg _) (by positivity)
    refine (su_NN_m_le w p e he he0 he1).trans ?_
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    exact one_div_le_one_div_of_le (Real.sqrt_pos.mpr he0)
      (Real.sqrt_le_sqrt (by linarith [su_e1_nonneg w]))
  refine (sum_le_sum (fun w _ => h1 w)).trans ?_
  rw [← mul_sum, sum_add_distrib, ← mul_sum, sum_ite_eq' univ (0 : ZMod L)]
  simp only [mem_univ, ite_true]
  rw [hs]
  generalize Real.sqrt (L : ℝ) = r at *
  generalize (1 / Real.sqrt e) = u at *
  generalize ∑ w : ZMod L, 1 / Real.sqrt (su_e1 w) = A at *
  have h2 : (L : ℝ) ^ 3 + 2 * (L * r) * A ≤ 3 * (L : ℝ) ^ 3 := by
    have h3 : 2 * (L * r) * A ≤ 2 * (L * r) * (L * r) :=
      mul_le_mul_of_nonneg_left hA (by positivity)
    have h4 : 2 * (L * r) * (L * r) = 2 * (L : ℝ) ^ 3 := by
      calc 2 * (L * r) * (L * r) = 2 * (L : ℝ) ^ 2 * r ^ 2 := by ring
        _ = 2 * (L : ℝ) ^ 3 := by rw [hr2]; ring
    linarith
  calc 2 * (L * r) * u * ((L : ℝ) ^ 3 + 2 * (L * r) * A)
      ≤ 2 * (L * r) * u * (3 * (L : ℝ) ^ 3) :=
        mul_le_mul_of_nonneg_left h2 (by positivity)
    _ = 6 * (L : ℝ) ^ 4 * r * u := by ring

/-- pointwise bound for the shifted product -/
lemma su_prod {x e u : ℝ} (hx0 : 0 < x) (hx4 : x ≤ 4) (he0 : 0 < e)
    (hu : 1 / Real.sqrt e ≤ u) :
    1 / Real.sqrt (4 - x + e) * (1 / Real.sqrt x) ≤
      1 / Real.sqrt x + 1 / Real.sqrt (4 - x) + (if x = 4 then u else 0) := by
  have hpx : 0 ≤ 1 / Real.sqrt x := by positivity
  have hpy : 0 ≤ 1 / Real.sqrt (4 - x) := by positivity
  have hpz : 0 ≤ 1 / Real.sqrt (4 - x + e) := by positivity
  have hpe : 0 ≤ 1 / Real.sqrt e := by positivity
  have hif : 0 ≤ (if x = 4 then u else 0) := by
    split_ifs
    · linarith
    · exact le_rfl
  have hone : ∀ y : ℝ, 1 ≤ y → 1 / Real.sqrt y ≤ 1 := by
    intro y hy
    have : 1 ≤ Real.sqrt y := by rw [Real.one_le_sqrt]; exact hy
    rw [div_le_one (by linarith)]
    exact this
  rcases le_total x 2 with h | h
  · have h1 := hone (4 - x + e) (by linarith)
    have h2 := mul_le_mul_of_nonneg_right h1 hpx
    linarith
  · have h1 := hone x (by linarith)
    have h2 := mul_le_mul_of_nonneg_left h1 hpz
    have h3 : 1 / Real.sqrt (4 - x + e) ≤ 1 / Real.sqrt (4 - x) + (if x = 4 then u else 0) := by
      by_cases h4 : x = 4
      · rw [ite_eq_left h4, h4]
        simpa using hu
      · have h5 : 0 < 4 - x := by
          rcases lt_or_eq_of_le hx4 with h6 | h6
          · linarith
          · exact absurd h6 h4
        rw [ite_eq_right h4, add_zero]
        exact one_div_le_one_div_of_le (Real.sqrt_pos.mpr h5) (Real.sqrt_le_sqrt (by linarith))
    linarith

/-- second mode sum -/
lemma su_second {L : ℕ} [NeZero L] (hev : Even L) (p : Pl L) (e : ℝ)
    (he : e = su_e1 (p 0) + su_e1 (p 1)) (he0 : 0 < e) (he1 : e ≤ 1)
    (hu : 1 / Real.sqrt e ≤ L / 4) :
    ∑ w : ZMod L, NN (st (w + ((L / 2 : ℕ) : ZMod L)) p) * NN (st w (md (0 : Fin 2 → ℤ)))
      ≤ 11 * (L : ℝ) ^ 4 * Real.sqrt L := by
  have hL1 : (1 : ℝ) ≤ L := Nat.one_le_cast.mpr (Nat.pos_of_ne_zero (NeZero.ne L))
  have hL : (0 : ℝ) < L := by linarith
  have hs : Real.sqrt ((L : ℝ) ^ 3) = L * Real.sqrt L := by
    rw [show (L : ℝ) ^ 3 = (L : ℝ) ^ 2 * L by ring, Real.sqrt_mul (by positivity),
      Real.sqrt_sq hL.le]
  have hr2 : Real.sqrt (L : ℝ) ^ 2 = L := Real.sq_sqrt hL.le
  have hr1 : 1 ≤ Real.sqrt (L : ℝ) := by rw [Real.one_le_sqrt]; exact hL1
  have hA := su_A (L := L)
  -- the translated sum
  have hA' : ∑ w : ZMod L, 1 / Real.sqrt (4 - su_e1 w) ≤ (L : ℝ) * Real.sqrt L := by
    refine le_trans (le_of_eq ?_) hA
    rw [← Equiv.sum_comp (Equiv.addRight ((L / 2 : ℕ) : ZMod L))
      (fun w : ZMod L => 1 / Real.sqrt (su_e1 w))]
    refine sum_congr rfl (fun w _ => ?_)
    rw [Equiv.coe_addRight, su_e1_half hev]
  -- the dispersion is maximal at one point only
  have hmax : ∀ w : ZMod L, (if su_e1 w = 4 then (L : ℝ) / 4 else 0) ≤
      (if w + ((L / 2 : ℕ) : ZMod L) = 0 then (L : ℝ) / 4 else 0) := by
    intro w
    by_cases h : su_e1 w = 4
    · have h1 : w + ((L / 2 : ℕ) : ZMod L) = 0 := by
        by_contra h2
        have h3 := su_e1_pos _ h2
        rw [su_e1_half hev, h] at h3
        linarith
      rw [ite_eq_left h, ite_eq_left h1]
    · rw [ite_eq_right h]
      split_ifs <;> positivity
  have h1 : ∀ w : ZMod L,
      NN (st (w + ((L / 2 : ℕ) : ZMod L)) p) * NN (st w (md (0 : Fin 2 → ℤ))) ≤
        (if w = 0 then 2 * Real.sqrt ((L : ℝ) ^ 3) * (L : ℝ) ^ 3 else 0) +
        4 * (L : ℝ) ^ 3 * (1 / Real.sqrt (su_e1 w) + 1 / Real.sqrt (4 - su_e1 w) +
          (if w + ((L / 2 : ℕ) : ZMod L) = 0 then (L : ℝ) / 4 else 0)) := by
    intro w
    have h2 := su_NN_m_le (w + ((L / 2 : ℕ) : ZMod L)) p e he he0 he1
    rw [su_e1_half hev] at h2
    have h3 := su_NN_zero_le w
    have hp4 : 0 ≤ 4 - su_e1 w := by linarith [su_e1_le w]
    have hs2 : Real.sqrt ((L : ℝ) ^ 3) * Real.sqrt ((L : ℝ) ^ 3) = (L : ℝ) ^ 3 :=
      Real.mul_self_sqrt (by positivity)
    refine (mul_le_mul h2 h3 (su_NN_nonneg _) (by positivity)).trans ?_
    by_cases hw : w = 0
    · subst hw
      rw [ite_eq_left rfl, ite_eq_left rfl, su_e1_zero]
      have h5 : 1 / Real.sqrt (4 - 0 + e) ≤ 1 := by
        have h6 : 1 ≤ Real.sqrt (4 - 0 + e) := by rw [Real.one_le_sqrt]; linarith
        rw [div_le_one (by linarith)]
        exact h6
      have h7 : (0 : ℝ) ≤ 4 * (L : ℝ) ^ 3 * (1 / Real.sqrt 0 + 1 / Real.sqrt (4 - 0) +
          (if (0 : ZMod L) + ((L / 2 : ℕ) : ZMod L) = 0 then (L : ℝ) / 4 else 0)) := by
        have : (0 : ℝ) ≤ (if (0 : ZMod L) + ((L / 2 : ℕ) : ZMod L) = 0 then (L : ℝ) / 4 else 0) := by
          split_ifs <;> positivity
        positivity
      have h8 : 2 * Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt (4 - 0 + e)) *
          ((L : ℝ) ^ 3 + 2 * Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt 0)) ≤
          2 * Real.sqrt ((L : ℝ) ^ 3) * (L : ℝ) ^ 3 := by
        rw [Real.sqrt_zero, div_zero, mul_zero, add_zero]
        refine mul_le_mul_of_nonneg_right ?_ (by positivity)
        exact mul_le_of_le_one_right (by positivity) h5
      linarith
    · rw [ite_eq_right hw, ite_eq_right hw, zero_add, zero_add]
      have h9 := su_prod (su_e1_pos w hw) (su_e1_le w) he0 hu
      have h10 := hmax w
      calc 2 * Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt (4 - su_e1 w + e)) *
            (2 * Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt (su_e1 w)))
          = 4 * (Real.sqrt ((L : ℝ) ^ 3) * Real.sqrt ((L : ℝ) ^ 3)) *
              (1 / Real.sqrt (4 - su_e1 w + e) * (1 / Real.sqrt (su_e1 w))) := by ring
        _ = 4 * (L : ℝ) ^ 3 *
              (1 / Real.sqrt (4 - su_e1 w + e) * (1 / Real.sqrt (su_e1 w))) := by rw [hs2]
        _ ≤ _ := mul_le_mul_of_nonneg_left (by linarith) (by positivity)
  refine (sum_le_sum (fun w _ => h1 w)).trans ?_
  have h11 : ∑ w : ZMod L, (if w + ((L / 2 : ℕ) : ZMod L) = 0 then (L : ℝ) / 4 else 0)
      = (L : ℝ) / 4 := by
    refine (Equiv.sum_comp (Equiv.addRight ((L / 2 : ℕ) : ZMod L))
      (fun w : ZMod L => if w = 0 then (L : ℝ) / 4 else 0)).trans ?_
    simp
  rw [sum_add_distrib, ← mul_sum, sum_add_distrib, sum_add_distrib, h11,
    sum_ite_eq' univ (0 : ZMod L)]
  simp only [mem_univ, ite_true]
  rw [hs]
  generalize Real.sqrt (L : ℝ) = r at *
  generalize ∑ w : ZMod L, 1 / Real.sqrt (su_e1 w) = A at *
  generalize ∑ w : ZMod L, 1 / Real.sqrt (4 - su_e1 w) = A' at *
  have h12 : A + A' + (L : ℝ) / 4 ≤ 9 / 4 * (L * r) := by
    have : (L : ℝ) * 1 ≤ L * r := mul_le_mul_of_nonneg_left hr1 hL.le
    linarith
  have h13 := mul_le_mul_of_nonneg_left h12 (by positivity : (0 : ℝ) ≤ 4 * (L : ℝ) ^ 3)
  calc 2 * (L * r) * (L : ℝ) ^ 3 + 4 * (L : ℝ) ^ 3 * (A + A' + (L : ℝ) / 4)
      ≤ 2 * (L * r) * (L : ℝ) ^ 3 + 4 * (L : ℝ) ^ 3 * (9 / 4 * (L * r)) := by linarith
    _ = 11 * (L : ℝ) ^ 4 * r := by ring

/-- mode sums of Gaussian-domination sizes -/
theorem sumNN : ∃ C : ℝ, 0 < C ∧ ∀ m : Fin 2 → ℤ, m ≠ 0 → ∃ L0 : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L0 ≤ L →
    (∑ ω : ZMod L, NN (st ω (md m)) * NN (st ω (md 0))) ^ 2 ≤
        C * (L : ℝ) ^ 11 / ((m 0 : ℝ) ^ 2 + (m 1 : ℝ) ^ 2) ∧
    (∑ ω : ZMod L, NN (st (ω + ((L / 2 : ℕ) : ZMod L)) (md m)) * NN (st ω (md 0))) ^ 2 ≤ C * (L : ℝ) ^ 9 := by
  refine ⟨121, by norm_num, fun m hm => ⟨(7 * (|m 0| + |m 1|)).toNat, fun L _ hev hL0 => ?_⟩⟩
  have hL1 : (1 : ℝ) ≤ L := Nat.one_le_cast.mpr (Nat.pos_of_ne_zero (NeZero.ne L))
  have hL : (0 : ℝ) < L := by linarith
  have hLm : 7 * (|(m 0 : ℝ)| + |(m 1 : ℝ)|) ≤ L := by
    have h1 : 7 * (|m 0| + |m 1|) ≤ (L : ℤ) := Int.toNat_le.mp hL0
    exact_mod_cast h1
  have ha0 := abs_nonneg (m 0 : ℝ)
  have ha1 := abs_nonneg (m 1 : ℝ)
  have hsq0 := sq_abs (m 0 : ℝ)
  have hsq1 := sq_abs (m 1 : ℝ)
  -- the squared length of the mode is at least one
  have hq1 : (1 : ℝ) ≤ (m 0 : ℝ) ^ 2 + (m 1 : ℝ) ^ 2 := by
    have h1 : (1 : ℤ) ≤ (m 0) ^ 2 + (m 1) ^ 2 := by
      by_contra h2
      have h3 : (m 0) ^ 2 + (m 1) ^ 2 = 0 := by nlinarith [sq_nonneg (m 0), sq_nonneg (m 1)]
      have h4 : m 0 = 0 := by nlinarith [sq_nonneg (m 0), sq_nonneg (m 1)]
      have h5 : m 1 = 0 := by nlinarith [sq_nonneg (m 0), sq_nonneg (m 1)]
      apply hm
      funext i
      fin_cases i
      · exact h4
      · exact h5
    exact_mod_cast h1
  have hge0 := su_e1_int_ge (L := L) (m 0) (by linarith)
  have hge1 := su_e1_int_ge (L := L) (m 1) (by linarith)
  have hle0 := su_e1_int_le (L := L) (m 0)
  have hle1 := su_e1_int_le (L := L) (m 1)
  obtain ⟨e, he⟩ : ∃ e : ℝ, e = su_e1 ((md m : Pl L) 0) + su_e1 ((md m : Pl L) 1) := ⟨_, rfl⟩
  have he' : e = su_e1 ((m 0 : ℤ) : ZMod L) + su_e1 ((m 1 : ℤ) : ZMod L) := he
  have hq2 : 49 * ((m 0 : ℝ) ^ 2 + (m 1 : ℝ) ^ 2) ≤ (L : ℝ) ^ 2 := by
    have h1 : (7 * (|(m 0 : ℝ)| + |(m 1 : ℝ)|)) ^ 2 ≤ (L : ℝ) ^ 2 :=
      pow_le_pow_left₀ (by positivity) hLm 2
    nlinarith [mul_nonneg ha0 ha1]
  have hsqrt := Real.sq_sqrt hL.le
  generalize hq : (m 0 : ℝ) ^ 2 + (m 1 : ℝ) ^ 2 = q at *
  have hq0 : 0 < q := by linarith
  have hege : 16 * q / (L : ℝ) ^ 2 ≤ e := by
    have : 16 * q / (L : ℝ) ^ 2 = 16 * (m 0 : ℝ) ^ 2 / (L : ℝ) ^ 2 + 16 * (m 1 : ℝ) ^ 2 / (L : ℝ) ^ 2 := by
      rw [← hq]; ring
    rw [this, he']
    linarith
  have he0 : 0 < e := lt_of_lt_of_le (by positivity) hege
  have he1 : e ≤ 1 := by
    have h1 : e ≤ 40 * q / (L : ℝ) ^ 2 := by
      have : 40 * q / (L : ℝ) ^ 2 = 40 * (m 0 : ℝ) ^ 2 / (L : ℝ) ^ 2 + 40 * (m 1 : ℝ) ^ 2 / (L : ℝ) ^ 2 := by
        rw [← hq]; ring
      rw [this, he']
      linarith
    refine h1.trans ?_
    rw [div_le_one (by positivity)]
    linarith
  -- the inverse square root
  have hu2 : (1 / Real.sqrt e) ^ 2 ≤ (L : ℝ) ^ 2 / (16 * q) := by
    rw [div_pow, one_pow, Real.sq_sqrt he0.le, div_le_div_iff₀ he0 (by positivity)]
    rw [div_le_iff₀ (by positivity)] at hege
    linarith
  have hu : 1 / Real.sqrt e ≤ L / 4 := by
    refine le_of_sq_le_sq ?_ (by positivity)
    refine hu2.trans ?_
    rw [div_pow, div_le_div_iff₀ (by positivity) (by norm_num)]
    nlinarith [mul_nonneg (sq_nonneg (L : ℝ)) (sub_nonneg.mpr hq1)]
  constructor
  · have h1 := su_first (md m) e he he0 he1
    have h2 : 0 ≤ ∑ w : ZMod L, NN (st w (md m)) * NN (st w (md (0 : Fin 2 → ℤ))) :=
      sum_nonneg (fun w _ => mul_nonneg (su_NN_nonneg _) (su_NN_nonneg _))
    refine (pow_le_pow_left₀ h2 h1 2).trans ?_
    calc (6 * (L : ℝ) ^ 4 * Real.sqrt L * (1 / Real.sqrt e)) ^ 2
        = 36 * (L : ℝ) ^ 8 * Real.sqrt L ^ 2 * (1 / Real.sqrt e) ^ 2 := by ring
      _ = 36 * (L : ℝ) ^ 9 * (1 / Real.sqrt e) ^ 2 := by rw [hsqrt]; ring
      _ ≤ 36 * (L : ℝ) ^ 9 * ((L : ℝ) ^ 2 / (16 * q)) :=
          mul_le_mul_of_nonneg_left hu2 (by positivity)
      _ = 9 / 4 * ((L : ℝ) ^ 11 / q) := by field_simp; ring
      _ ≤ 121 * ((L : ℝ) ^ 11 / q) :=
          mul_le_mul_of_nonneg_right (by norm_num) (by positivity)
      _ = 121 * (L : ℝ) ^ 11 / q := by ring
  · have h1 := su_second hev (md m) e he he0 he1 hu
    have h2 : 0 ≤ ∑ w : ZMod L, NN (st (w + ((L / 2 : ℕ) : ZMod L)) (md m)) *
        NN (st w (md (0 : Fin 2 → ℤ))) :=
      sum_nonneg (fun w _ => mul_nonneg (su_NN_nonneg _) (su_NN_nonneg _))
    refine (pow_le_pow_left₀ h2 h1 2).trans (le_of_eq ?_)
    calc (11 * (L : ℝ) ^ 4 * Real.sqrt L) ^ 2 = 121 * (L : ℝ) ^ 8 * Real.sqrt L ^ 2 := by ring
      _ = 121 * (L : ℝ) ^ 9 := by rw [hsqrt]; ring

end D3

end

/-! ### part FO -/
section

open Finset Dimer3D

namespace D3

/-! ### Phase functions, the unit cell and the half-open cube -/

/-- the phase function `exp(-2πi κ·x)` -/
noncomputable def fo_e (κ : Fin 3 → ℤ) (x : Point) : ℂ :=
  Complex.exp (-(2 * Real.pi * Complex.I * ∑ j, (κ j : ℂ) * (x j : ℂ)))

/-- continuum Fourier coefficient over the unit cell -/
noncomputable def fo_c (g : Point → Point) (κ : Fin 3 → ℤ) (i : Fin 3) : ℂ :=
  ∫ x in cell, (g x i : ℂ) * fo_e κ x

lemma fo_e_continuous (κ : Fin 3 → ℤ) : Continuous (fo_e κ) := by
  unfold fo_e
  fun_prop

lemma fo_pw {L : ℕ} [NeZero L] (κ : Fin 3 → ℤ) (x : Site L) :
    pw (-(md κ)) x = fo_e κ (position x) := by
  have h : (∑ i, (-(md κ : Site L)) i * x i) =
      ((-(∑ i, κ i * ((x i).val : ℤ)) : ℤ) : ZMod L) := by
    simp [md]
  have hL : (L : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne L
  unfold pw fo_e position
  rw [h, ZMod.stdAddChar_coe]
  congr 1
  push_cast
  simp only [Fin.sum_univ_three]
  field_simp

/-- the half-open unit cube -/
def fo_s : Set (Fin 3 → ℝ) := Set.pi Set.univ (fun _ => Set.Ico (0 : ℝ) 1)

lemma fo_s_bdd : Bornology.IsBounded fo_s := by
  refine (Metric.isBounded_Icc (0 : Fin 3 → ℝ) 1).subset ?_
  intro x hx
  exact ⟨fun i => (hx i trivial).1, fun i => (hx i trivial).2.le⟩

lemma fo_s_meas : MeasurableSet fo_s :=
  MeasurableSet.univ_pi (fun _ => measurableSet_Ico)

lemma fo_s_frontier : MeasureTheory.volume (frontier fo_s) = 0 :=
  (convex_pi (fun _ _ => convex_Ico (0 : ℝ) 1)).addHaar_frontier _

lemma fo_s_ae : fo_s =ᵐ[MeasureTheory.volume] cell :=
  MeasureTheory.Measure.univ_pi_Ico_ae_eq_Icc

/-! ### Riemann sums -/

open scoped Pointwise in
/-- the lattice points of the half-open cube with mesh `1/L` -/
def fo_pts (L : ℕ) : Set (Fin 3 → ℝ) :=
  fo_s ∩ (L : ℝ)⁻¹ • (↑(Submodule.span ℤ (Set.range (Pi.basisFun ℝ (Fin 3)))) : Set (Fin 3 → ℝ))

lemma fo_mem_pts {L : ℕ} [NeZero L] (v : Fin 3 → ℝ) :
    v ∈ fo_pts L ↔ (∀ i, 0 ≤ v i ∧ v i < 1) ∧ ∀ i, ∃ a : ℤ, (a : ℝ) = (L : ℝ) * v i := by
  unfold fo_pts
  rw [Set.mem_inter_iff, ← Submodule.coe_pointwise_smul, SetLike.mem_coe,
    BoxIntegral.unitPartition.mem_smul_span_iff]
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨fun i => h1 i trivial, fun i => h2 i⟩
  · rintro ⟨h1, h2⟩
    exact ⟨fun i _ => h1 i, fun i => h2 i⟩

lemma fo_position_mem {L : ℕ} [NeZero L] (x : Site L) : position x ∈ fo_pts L := by
  have hL : (0 : ℝ) < L := by exact_mod_cast NeZero.pos L
  rw [fo_mem_pts]
  refine ⟨fun i => ⟨?_, ?_⟩, fun i => ⟨((x i).val : ℤ), ?_⟩⟩
  · unfold position
    positivity
  · unfold position
    rw [div_lt_one hL]
    exact_mod_cast ZMod.val_lt (x i)
  · unfold position
    push_cast
    field_simp

lemma fo_position_bij (L : ℕ) [NeZero L] :
    Function.Bijective (fun x : Site L => (⟨position x, fo_position_mem x⟩ : fo_pts L)) := by
  have hL : (0 : ℝ) < L := by exact_mod_cast NeZero.pos L
  constructor
  · intro x y hxy
    have h := congrArg Subtype.val hxy
    funext i
    have hi := congrFun h i
    simp only [position] at hi
    rw [div_left_inj' hL.ne'] at hi
    exact ZMod.val_injective L (by exact_mod_cast hi)
  · rintro ⟨v, hv⟩
    rw [fo_mem_pts] at hv
    obtain ⟨h1, h2⟩ := hv
    choose a ha using h2
    refine ⟨fun i => ((a i).toNat : ZMod L), Subtype.ext ?_⟩
    funext i
    have h0 : 0 ≤ a i := by
      have : (0 : ℝ) ≤ (a i : ℝ) := by rw [ha i]; exact mul_nonneg hL.le (h1 i).1
      exact_mod_cast this
    have h3 : a i < L := by
      have : (a i : ℝ) < (L : ℝ) := by
        rw [ha i]
        nlinarith [(h1 i).2]
      exact_mod_cast this
    have h4 : (a i).toNat < L := by omega
    have h5 : (((a i).toNat : ℕ) : ℝ) = (a i : ℝ) := by
      have : (((a i).toNat : ℕ) : ℤ) = a i := Int.toNat_of_nonneg h0
      exact_mod_cast this
    simp only [position]
    rw [ZMod.val_cast_of_lt h4, h5, ha i]
    field_simp

/-- Riemann sums of a continuous real function -/
lemma fo_riemann_real (F : (Fin 3 → ℝ) → ℝ) (hF : Continuous F) :
    Filter.Tendsto (fun n : ℕ => (∑ x : Site (n + 1), F (position x)) / ((n + 1 : ℕ) : ℝ) ^ 3)
      Filter.atTop (nhds (∫ x in cell, F x)) := by
  have h := tendsto_tsum_div_pow_atTop_integral fo_s F hF fo_s_bdd fo_s_meas fo_s_frontier
  rw [MeasureTheory.setIntegral_congr_set fo_s_ae] at h
  have h' := h.comp (Filter.tendsto_add_atTop_nat 1)
  refine h'.congr (fun n => ?_)
  simp only [Function.comp_apply, Fintype.card_fin]
  congr 1
  have e := (Equiv.ofBijective _ (fo_position_bij (n + 1))).tsum_eq
    (fun v : fo_pts (n + 1) => F v)
  rw [tsum_fintype] at e
  exact e.symm

/-- Riemann sums of a continuous complex function -/
lemma fo_riemann (F : (Fin 3 → ℝ) → ℂ) (hF : Continuous F) :
    Filter.Tendsto (fun n : ℕ => (∑ x : Site (n + 1), F (position x)) / ((n + 1 : ℕ) : ℂ) ^ 3)
      Filter.atTop (nhds (∫ x in cell, F x)) := by
  have hint : MeasureTheory.IntegrableOn F cell := by
    exact hF.continuousOn.integrableOn_compact isCompact_Icc
  have hre := fo_riemann_real (fun x => (F x).re) (Complex.continuous_re.comp hF)
  have him := fo_riemann_real (fun x => (F x).im) (Complex.continuous_im.comp hF)
  have h1 : (∫ x in cell, F x) =
      ((∫ x in cell, (F x).re : ℝ) : ℂ) + ((∫ x in cell, (F x).im : ℝ) : ℂ) * Complex.I := by
    have := integral_re_add_im hint
    simpa using this.symm
  rw [h1]
  have h2 := ((Complex.continuous_ofReal.tendsto _).comp hre).add
    (((Complex.continuous_ofReal.tendsto _).comp him).mul_const Complex.I)
  refine h2.congr (fun n => ?_)
  simp only [Function.comp_apply]
  push_cast
  rw [div_mul_eq_mul_div, ← add_div, Finset.sum_mul, ← Finset.sum_add_distrib]
  congr 1
  refine Finset.sum_congr rfl (fun x _ => ?_)
  exact Complex.re_add_im _

/-- the lattice Fourier coefficients converge to the continuum ones -/
lemma fo_gh_tendsto (g : Point → Point) (hg : Continuous g) (κ : Fin 3 → ℤ) (i : Fin 3) :
    Filter.Tendsto (fun n : ℕ => gh (n + 1) g (md κ) i) Filter.atTop (nhds (fo_c g κ i)) := by
  have hc : Continuous (fun x : Point => (g x i : ℂ) * fo_e κ x) :=
    (Complex.continuous_ofReal.comp ((continuous_apply i).comp hg)).mul (fo_e_continuous κ)
  refine (fo_riemann _ hc).congr (fun n => ?_)
  unfold gh
  congr 1
  refine Finset.sum_congr rfl (fun x _ => ?_)
  rw [fo_pw]

/-! ### Parseval's identity over the unit cell -/

lemma fo_periodic_int {E : Type} (g : Point → E) (hg : Dimer3D.Periodic g) (x : Point)
    (m : Fin 3 → ℤ) : g (fun i => x i + (m i : ℝ)) = g x := by
  have h1 : ∀ i, Function.Periodic g (Pi.single i 1) := fun i x => hg x i
  have h2 := fun i (n : ℤ) => (h1 i).zsmul n
  have h3 : (fun i => x i + (m i : ℝ)) =
      x + m 0 • Pi.single 0 1 + m 1 • Pi.single 1 1 + m 2 • Pi.single 2 1 := by
    funext i
    fin_cases i <;> simp
  rw [h3, h2 2, h2 1, h2 0]

/-- the projection to the torus -/
def fo_proj (x : Fin 3 → ℝ) : UnitAddTorus (Fin 3) := fun i => ((x i : ℝ) : UnitAddCircle)

lemma fo_proj_quot : IsOpenQuotientMap fo_proj :=
  IsOpenQuotientMap.piMap (fun _ => QuotientAddGroup.isOpenQuotientMap_mk)

lemma fo_proj_eq {x y : Fin 3 → ℝ} (h : fo_proj x = fo_proj y) :
    ∃ m : Fin 3 → ℤ, x = fun i => y i + (m i : ℝ) := by
  have h1 : ∀ i, ∃ m : ℤ, x i = y i + (m : ℝ) := by
    intro i
    have h2 : ((x i : ℝ) : UnitAddCircle) = ((y i : ℝ) : UnitAddCircle) := congrFun h i
    rw [QuotientAddGroup.eq_iff_sub_mem, AddSubgroup.mem_zmultiples_iff] at h2
    obtain ⟨n, hn⟩ := h2
    refine ⟨n, ?_⟩
    rw [zsmul_eq_mul, mul_one] at hn
    linarith
  choose m hm using h1
  exact ⟨m, funext hm⟩

/-- the function on the torus defined by a periodic function -/
noncomputable def fo_G (g : Point → Point) (i : Fin 3) (t : UnitAddTorus (Fin 3)) : ℂ :=
  (g (Function.surjInv fo_proj_quot.surjective t) i : ℂ)

lemma fo_G_proj (g : Point → Point) (hg : Dimer3D.Periodic g) (i : Fin 3) (x : Fin 3 → ℝ) :
    fo_G g i (fo_proj x) = (g x i : ℂ) := by
  obtain ⟨m, hm⟩ := fo_proj_eq (Function.surjInv_eq fo_proj_quot.surjective (fo_proj x))
  unfold fo_G
  rw [hm, fo_periodic_int g hg]

lemma fo_G_cont (g : Point → Point) (hg : Dimer3D.Periodic g) (hc : Continuous g) (i : Fin 3) :
    Continuous (fo_G g i) := by
  rw [fo_proj_quot.isQuotientMap.continuous_iff]
  have : fo_G g i ∘ fo_proj = fun x => (g x i : ℂ) := funext (fo_G_proj g hg i)
  rw [this]
  exact Complex.continuous_ofReal.comp ((continuous_apply i).comp hc)

lemma fo_ioc_ae : {x : Fin 3 → ℝ | ∀ i, x i ∈ Set.Ioc ((0 : Fin 3 → ℝ) i) ((0 : Fin 3 → ℝ) i + 1)}
    =ᵐ[MeasureTheory.volume] cell := by
  have h : {x : Fin 3 → ℝ | ∀ i, x i ∈ Set.Ioc ((0 : Fin 3 → ℝ) i) ((0 : Fin 3 → ℝ) i + 1)} =
      Set.pi Set.univ (fun i => Set.Ioc ((0 : Fin 3 → ℝ) i) ((1 : Fin 3 → ℝ) i)) := by
    ext x
    simp [Set.mem_pi]
  rw [h]
  exact MeasureTheory.Measure.univ_pi_Ioc_ae_eq_Icc

lemma fo_mFourier (κ : Fin 3 → ℤ) (x : Fin 3 → ℝ) :
    UnitAddTorus.mFourier (-κ) (fun i => ((x i : ℝ) : UnitAddCircle)) = fo_e κ x := by
  have h : UnitAddTorus.mFourier (-κ) (fun i => ((x i : ℝ) : UnitAddCircle)) =
      ∏ i, fourier ((-κ) i) ((x i : ℝ) : AddCircle (1 : ℝ)) := rfl
  rw [h]
  simp only [fourier_coe_apply]
  rw [← Complex.exp_sum]
  unfold fo_e
  congr 1
  simp only [Fin.sum_univ_three, Pi.neg_apply]
  push_cast
  ring

section

/-- the normalised measure on the circle -/
noncomputable local instance fo_ms : MeasureTheory.MeasureSpace UnitAddCircle := ⟨AddCircle.haarAddCircle⟩

local instance fo_haar :
    MeasureTheory.Measure.IsAddHaarMeasure (MeasureTheory.volume : MeasureTheory.Measure UnitAddCircle) :=
  inferInstanceAs (MeasureTheory.Measure.IsAddHaarMeasure AddCircle.haarAddCircle)

local instance fo_prob :
    MeasureTheory.IsProbabilityMeasure (MeasureTheory.volume : MeasureTheory.Measure UnitAddCircle) :=
  inferInstanceAs (MeasureTheory.IsProbabilityMeasure AddCircle.haarAddCircle)

/-- Parseval's identity over the unit cell -/
lemma fo_parseval (g : Point → Point) (hg : Dimer3D.Periodic g) (hc : Continuous g) (i : Fin 3) :
    HasSum (fun κ : Fin 3 → ℤ => ‖fo_c g κ i‖ ^ 2) (∫ x in cell, g x i ^ 2) := by
  set f : C(UnitAddTorus (Fin 3), ℂ) := ⟨fo_G g i, fo_G_cont g hg hc i⟩ with hf
  have hfx : ∀ x : Fin 3 → ℝ, f (fun j => ((x j : ℝ) : UnitAddCircle)) = (g x i : ℂ) :=
    fun x => fo_G_proj g hg i x
  have h := UnitAddTorus.hasSum_sq_mFourierCoeff
    (ContinuousMap.toLp 2 (MeasureTheory.volume : MeasureTheory.Measure (UnitAddTorus (Fin 3))) ℂ f)
  have h1 : ∀ κ : Fin 3 → ℤ, UnitAddTorus.mFourierCoeff
      (ContinuousMap.toLp 2 (MeasureTheory.volume : MeasureTheory.Measure (UnitAddTorus (Fin 3))) ℂ f)
      κ = fo_c g κ i := by
    intro κ
    rw [UnitAddTorus.mFourierCoeff_toLp, UnitAddTorus.mFourierCoeff_eq_integral _ _ 0,
      MeasureTheory.setIntegral_congr_set fo_ioc_ae]
    unfold fo_c
    refine MeasureTheory.integral_congr_ae (Filter.Eventually.of_forall (fun x => ?_))
    show UnitAddTorus.mFourier (-κ) (fun j => ((x j : ℝ) : UnitAddCircle)) •
      f (fun j => ((x j : ℝ) : UnitAddCircle)) = _
    rw [fo_mFourier, hfx, smul_eq_mul, mul_comm]
  have h2 : (∫ t : UnitAddTorus (Fin 3), ‖(ContinuousMap.toLp 2
      (MeasureTheory.volume : MeasureTheory.Measure (UnitAddTorus (Fin 3))) ℂ f) t‖ ^ 2) =
      ∫ x in cell, g x i ^ 2 := by
    have h3 : (∫ t : UnitAddTorus (Fin 3), ‖(ContinuousMap.toLp 2
        (MeasureTheory.volume : MeasureTheory.Measure (UnitAddTorus (Fin 3))) ℂ f) t‖ ^ 2) =
        ∫ t : UnitAddTorus (Fin 3), ‖f t‖ ^ 2 := by
      refine MeasureTheory.integral_congr_ae ?_
      filter_upwards [ContinuousMap.coeFn_toLp (p := 2) (𝕜 := ℂ)
        (MeasureTheory.volume : MeasureTheory.Measure (UnitAddTorus (Fin 3))) f] with t ht
      rw [ht]
    rw [h3, UnitAddTorus.integral_preimage _ 0, MeasureTheory.setIntegral_congr_set fo_ioc_ae]
    refine MeasureTheory.integral_congr_ae (Filter.Eventually.of_forall (fun x => ?_))
    show ‖f (fun j => ((x j : ℝ) : UnitAddCircle))‖ ^ 2 = _
    rw [hfx, Complex.norm_real, Real.norm_eq_abs, sq_abs]
  rw [h2] at h
  simpa only [h1] using h

end

/-! ### Divergence-free fields have transverse coefficients -/

lemma fo_e_periodic (κ : Fin 3 → ℤ) : Dimer3D.Periodic (fo_e κ) := by
  intro x i
  unfold fo_e
  have h : (∑ j, (κ j : ℂ) * (((x + Pi.single i 1 : Point) j : ℝ) : ℂ)) =
      (∑ j, (κ j : ℂ) * (x j : ℂ)) + κ i := by
    simp only [Pi.add_apply, Complex.ofReal_add, mul_add, Finset.sum_add_distrib]
    congr 1
    rw [Finset.sum_eq_single i]
    · simp
    · intro j _ hj
      simp [Pi.single_eq_of_ne hj]
    · simp
  rw [h]
  have h2 : -(2 * (Real.pi : ℂ) * Complex.I * ((∑ j, (κ j : ℂ) * (x j : ℂ)) + κ i)) =
      -(2 * (Real.pi : ℂ) * Complex.I * (∑ j, (κ j : ℂ) * (x j : ℂ))) +
        ((-(κ i) : ℤ) : ℂ) * (2 * Real.pi * Complex.I) := by
    push_cast
    ring
  rw [h2, Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, mul_one]

/-- derivative of the phase -/
noncomputable def fo_D (κ : Fin 3 → ℤ) : (Fin 3 → ℝ) →L[ℝ] ℂ :=
  (-(2 * Real.pi * Complex.I)) • ∑ j, (κ j : ℂ) •
    (Complex.ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) j))

lemma fo_D_apply (κ : Fin 3 → ℤ) (v : Fin 3 → ℝ) :
    fo_D κ v = -(2 * Real.pi * Complex.I) * ∑ j, (κ j : ℂ) * (v j : ℂ) := by
  unfold fo_D
  simp [Fin.sum_univ_three]
  ring

lemma fo_e_hasFDerivAt (κ : Fin 3 → ℤ) (x : Point) :
    HasFDerivAt (fo_e κ) (fo_e κ x • fo_D κ) x := by
  have h : fo_e κ = fun x => Complex.exp (fo_D κ x) := by
    funext y
    unfold fo_e
    rw [fo_D_apply]
    congr 1
    ring
  rw [h]
  exact ((fo_D κ).hasFDerivAt).cexp

lemma fo_insert (i : Fin 3) (y : Fin 2 → ℝ) :
    (i.insertNth (1 : ℝ) y : Fin 3 → ℝ) = (i.insertNth (0 : ℝ) y : Fin 3 → ℝ) + Pi.single i 1 := by
  funext j
  refine Fin.succAboveCases i ?_ (fun k => ?_) j
  · simp
  · simp

/-- the continuum Fourier coefficients of a divergence-free field are transverse -/
lemma fo_div (g : Point → Point) (hg : Transverse g) (κ : Fin 3 → ℤ) :
    ∑ i, (κ i : ℂ) * fo_c g κ i = 0 := by
  have hgc : Continuous g := hg.smooth.continuous
  have hgd : ∀ x, HasFDerivAt g (fderiv ℝ g x) x := fun x =>
    ((hg.smooth.differentiable (by simp)) x).hasFDerivAt
  let f : Fin 3 → (Fin 3 → ℝ) → ℂ := fun i x => (g x i : ℂ) * fo_e κ x
  let f' : Fin 3 → (Fin 3 → ℝ) → (Fin 3 → ℝ) →L[ℝ] ℂ := fun i x =>
    (g x i : ℂ) • (fo_e κ x • fo_D κ) + fo_e κ x •
      (Complex.ofRealCLM.comp ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).comp
        (fderiv ℝ g x)))
  have hf : ∀ i, Continuous (f i) := fun i =>
    (Complex.continuous_ofReal.comp ((continuous_apply i).comp hgc)).mul (fo_e_continuous κ)
  have hf' : ∀ x i, HasFDerivAt (f i) (f' i x) x := by
    intro x i
    have h1 : HasFDerivAt (fun x => (g x i : ℂ))
        (Complex.ofRealCLM.comp ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).comp
          (fderiv ℝ g x))) x := by
      have h2 : HasFDerivAt (fun x => g x i)
          ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).comp (fderiv ℝ g x)) x :=
        (hasFDerivAt_pi'.1 (hgd x)) i
      exact (Complex.ofRealCLM.hasFDerivAt).comp x h2
    exact h1.mul (fo_e_hasFDerivAt κ x)
  have hpt : ∀ x, ∑ i, f' i x (Pi.single i 1) =
      -(2 * Real.pi * Complex.I) * ∑ i, (κ i : ℂ) * ((g x i : ℂ) * fo_e κ x) := by
    intro x
    have hd := hg.divergence_free x
    unfold divergence at hd
    have hd' : ((∑ i, fderiv ℝ g x (Pi.single i 1) i : ℝ) : ℂ) = 0 := by rw [hd]; simp
    rw [Complex.ofReal_sum] at hd'
    have h1 : ∀ i, f' i x (Pi.single i 1) =
        -(2 * Real.pi * Complex.I) * ((κ i : ℂ) * ((g x i : ℂ) * fo_e κ x)) +
          fo_e κ x * ((fderiv ℝ g x (Pi.single i 1) i : ℝ) : ℂ) := by
      intro i
      have h2 : ∑ j, (κ j : ℂ) * (((Pi.single i 1 : Fin 3 → ℝ) j : ℝ) : ℂ) = κ i := by
        rw [Finset.sum_eq_single i]
        · simp
        · intro j _ hj
          simp [Pi.single_eq_of_ne hj]
        · simp
      simp only [f', add_apply, smul_apply, fo_D_apply, h2,
        smul_eq_mul, ContinuousLinearMap.comp_apply, Complex.ofRealCLM_apply,
        ContinuousLinearMap.proj_apply]
      ring
    simp only [h1, Finset.sum_add_distrib, ← Finset.mul_sum, hd', mul_zero, add_zero]
  have hcont : Continuous (fun x : Fin 3 → ℝ =>
      -(2 * (Real.pi : ℂ) * Complex.I) * ∑ i, (κ i : ℂ) * f i x) :=
    continuous_const.mul (continuous_finsetSum _ (fun i _ => continuous_const.mul (hf i)))
  have key := MeasureTheory.integral_divergence_of_hasFDerivAt_off_countable' (0 : Fin 3 → ℝ) 1
    (fun _ => zero_le_one) f f' ∅ Set.countable_empty (fun i => (hf i).continuousOn)
    (fun x _ i => hf' x i)
    (by
      simp only [hpt]
      exact hcont.continuousOn.integrableOn_compact isCompact_Icc)
  have hR : ∀ i : Fin 3, ∀ y : Fin 2 → ℝ,
      f i (i.insertNth ((1 : Fin 3 → ℝ) i) y) = f i (i.insertNth ((0 : Fin 3 → ℝ) i) y) := by
    intro i y
    simp only [f, Pi.one_apply, Pi.zero_apply]
    rw [fo_insert, hg.periodic, fo_e_periodic]
  simp only [hR, sub_self, Finset.sum_const_zero, hpt] at key
  rw [MeasureTheory.integral_const_mul, MeasureTheory.integral_finsetSum] at key
  · have h2 : -(2 * (Real.pi : ℂ) * Complex.I) ≠ 0 := by
      simp [Real.pi_ne_zero, Complex.I_ne_zero]
    have h3 := (mul_eq_zero.1 key).resolve_left h2
    rw [← h3]
    refine Finset.sum_congr rfl (fun i _ => ?_)
    rw [MeasureTheory.integral_const_mul]
    rfl
  · intro i _
    exact ((continuous_const.mul (hf i)).continuousOn.integrableOn_compact isCompact_Icc)

/-! ### The finite set of modes -/

lemma fo_normSq (g : Point → Point) (hgc : Continuous g) :
    ∑ i, ∫ x in cell, g x i ^ 2 = normSq g := by
  unfold normSq
  rw [MeasureTheory.integral_finsetSum]
  intro i _
  exact ((((continuous_apply i).comp hgc).pow 2).continuousOn.integrableOn_compact isCompact_Icc)

lemma fo_zero (g : Point → Point) (hg : Transverse g) (i : Fin 3) : fo_c g 0 i = 0 := by
  unfold fo_c
  have h : ∀ x : Point, (g x i : ℂ) * fo_e 0 x = ((g x i : ℝ) : ℂ) := by
    intro x
    simp [fo_e]
  simp only [h]
  rw [integral_complex_ofReal, hg.mean_zero i]
  simp

/-- a smooth transverse field is captured by finitely many lattice modes -/
theorem four_red (g : Point → Point) (hg : Transverse g) :
    ∃ F : Finset (Fin 3 → ℤ), (0 ∉ F) ∧ ∃ L0 : ℕ, ∀ (L : ℕ) [NeZero L], L0 ≤ L →
      normSq g / 2 ≤ ∑ κ ∈ F, ((3 / 4) * ∑ i, ‖gh L g (md κ) i‖ ^ 2 -
        ‖∑ i, (κ i : ℂ) * gh L g (md κ) i‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2) := by
  classical
  have hgc : Continuous g := hg.smooth.continuous
  have hsum : HasSum (fun κ : Fin 3 → ℤ => ∑ i, ‖fo_c g κ i‖ ^ 2) (normSq g) := by
    have h := hasSum_sum (s := (Finset.univ : Finset (Fin 3)))
      (fun i _ => fo_parseval g hg.periodic hgc i)
    rwa [fo_normSq g hgc] at h
  have hN : 0 ≤ normSq g := by
    unfold normSq
    exact MeasureTheory.integral_nonneg (fun x => Finset.sum_nonneg (fun i _ => sq_nonneg _))
  rcases hN.eq_or_lt with hN0 | hNpos
  · exact ⟨∅, by simp, 0, fun L _ _ => by simp [← hN0]⟩
  · have h1 : ∀ᶠ F in Filter.atTop, (3 / 4) * normSq g <
        ∑ κ ∈ F, ∑ i, ‖fo_c g κ i‖ ^ 2 :=
      hsum.eventually (lt_mem_nhds (by linarith))
    obtain ⟨F0, hF0⟩ := h1.exists
    refine ⟨F0.erase 0, by simp, ?_⟩
    have h2 : ∑ κ ∈ F0.erase 0, ∑ i, ‖fo_c g κ i‖ ^ 2 = ∑ κ ∈ F0, ∑ i, ‖fo_c g κ i‖ ^ 2 :=
      Finset.sum_erase _ (by simp [fo_zero g hg])
    have h3 : Filter.Tendsto (fun n : ℕ => ∑ κ ∈ F0.erase 0,
        ((3 / 4) * ∑ i, ‖gh (n + 1) g (md κ) i‖ ^ 2 -
          ‖∑ i, (κ i : ℂ) * gh (n + 1) g (md κ) i‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2)) Filter.atTop
        (nhds (∑ κ ∈ F0.erase 0, ((3 / 4) * ∑ i, ‖fo_c g κ i‖ ^ 2 -
          ‖∑ i, (κ i : ℂ) * fo_c g κ i‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2))) := by
      refine tendsto_finsetSum _ (fun κ _ => ?_)
      refine Filter.Tendsto.sub ?_ ?_
      · exact Filter.Tendsto.const_mul _
          (tendsto_finsetSum _ (fun i _ => ((fo_gh_tendsto g hgc κ i).norm.pow 2)))
      · exact Filter.Tendsto.div_const
          ((tendsto_finsetSum _ (fun i _ => (fo_gh_tendsto g hgc κ i).const_mul _)).norm.pow 2) _
    have h4 : ∑ κ ∈ F0.erase 0, ((3 / 4) * ∑ i, ‖fo_c g κ i‖ ^ 2 -
          ‖∑ i, (κ i : ℂ) * fo_c g κ i‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2) =
        (3 / 4) * ∑ κ ∈ F0, ∑ i, ‖fo_c g κ i‖ ^ 2 := by
      rw [← h2, Finset.mul_sum]
      refine Finset.sum_congr rfl (fun κ _ => ?_)
      rw [fo_div g hg κ]
      simp
    rw [h4] at h3
    have h5 : normSq g / 2 < (3 / 4) * ∑ κ ∈ F0, ∑ i, ‖fo_c g κ i‖ ^ 2 := by linarith
    obtain ⟨n0, hn0⟩ := Filter.eventually_atTop.1 (h3.eventually (lt_mem_nhds h5))
    refine ⟨n0 + 1, fun L inst hL => ?_⟩
    obtain ⟨n, rfl⟩ : ∃ n, L = n + 1 := ⟨L - 1, by omega⟩
    exact (hn0 n (by omega)).le

end D3

end

/-! ### part MO -/
section

open Finset Matrix Dimer3D Classical

namespace D3

/-- path expansion of a product of matrices -/
theorem mo_path {I : Type*} [Fintype I] [DecidableEq I] (n : ℕ) :
    ∀ (A : ℕ → Matrix I I ℂ) (F : I → I → ℂ),
    ∑ s : Fin (n + 1) → I, F (s 0) (s (Fin.last n)) * ∏ i : Fin n, A i (s i.castSucc) (s i.succ) =
      ∑ a, ∑ b, F a b * ((List.range n).map A).prod a b := by
  induction n with
  | zero =>
    intro A F
    rw [← (Equiv.funUnique (Fin 1) I).symm.sum_comp]
    simp [Matrix.one_apply]
  | succ n ih =>
    intro A F
    rw [← (Fin.consEquiv (fun _ : Fin (n + 2) => I)).sum_comp, Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun a _ => ?_
    have h := ih (fun i => A (i + 1)) (fun b c => F a c * A 0 a b)
    have h2 : ∀ s : Fin (n + 1) → I,
        F ((Fin.consEquiv (fun _ : Fin (n + 2) => I)) (a, s) 0)
          ((Fin.consEquiv (fun _ : Fin (n + 2) => I)) (a, s) (Fin.last (n + 1))) *
          ∏ i : Fin (n + 1), A i ((Fin.consEquiv (fun _ : Fin (n + 2) => I)) (a, s) i.castSucc)
            ((Fin.consEquiv (fun _ : Fin (n + 2) => I)) (a, s) i.succ) =
        (F a (s (Fin.last n)) * A 0 a (s 0)) *
          ∏ i : Fin n, A (i + 1) (s i.castSucc) (s i.succ) := by
      intro s
      rw [Fin.prod_univ_succ, mul_assoc]
      rfl
    rw [Finset.sum_congr rfl fun s _ => h2 s]
    refine h.trans ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [List.range_succ_eq_map, List.map_cons, List.prod_cons, Matrix.mul_apply, Finset.mul_sum,
      List.map_map]
    refine Finset.sum_congr rfl fun b _ => ?_
    simp only [Function.comp_def, Nat.succ_eq_add_one]
    ring

variable {L : ℕ} [NeZero L]

/-- path expansion of the trace of a cyclic product -/
theorem mo_trace_cyc {I : Type*} [Fintype I] [DecidableEq I] (A : ZMod L → Matrix I I ℂ) :
    trace (cyc A) = ∑ s : ZMod L → I, ∏ t, A t (s t) (s (t + 1)) := by
  obtain ⟨k, rfl⟩ : ∃ k, L = k + 1 := Nat.exists_eq_succ_of_ne_zero (NeZero.ne L)
  have h := mo_path (I := I) k (fun n => A (n : ZMod (k + 1))) (fun a b => A (k : ZMod (k + 1)) b a)
  have h1 : trace (cyc A) = ∑ a, ∑ b, A (k : ZMod (k + 1)) b a *
      ((List.range k).map (fun n : ℕ => A (n : ZMod (k + 1)))).prod a b := by
    unfold cyc
    rw [List.range_succ, List.map_append, List.prod_append]
    simp only [List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, mul_one, Matrix.trace,
      Matrix.diag_apply, Matrix.mul_apply]
    exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => mul_comm _ _
  rw [h1, ← h]
  have e : ∀ i : Fin (k + 1), ((i.val : ℕ) : ZMod (k + 1)) = (show ZMod (k + 1) from i) :=
    fun i => ZMod.natCast_zmod_val (n := k + 1) i
  have h2 : ∀ g : ZMod (k + 1) → ℂ, ∏ t, g t = (∏ i : Fin k, g ((i : ℕ) : ZMod (k + 1))) * g ((k : ℕ) : ZMod (k + 1)) := by
    intro g
    have h3 := Fin.prod_univ_castSucc (n := k) (fun i : Fin (k + 1) => g ((i.val : ℕ) : ZMod (k + 1)))
    have h4 : ∏ t, g t = ∏ i : Fin (k + 1), g ((i.val : ℕ) : ZMod (k + 1)) :=
      Finset.prod_congr rfl fun t _ => congrArg g (e t).symm
    rw [h4, h3]
    rfl
  refine Finset.sum_congr rfl fun (s : ZMod (k + 1) → I) _ => ?_
  have h5 := h2 (fun t => A t (s t) (s (t + 1)))
  refine Eq.trans ?_ h5.symm
  rw [mul_comm]
  congr 1
  · refine Finset.prod_congr rfl fun i _ => ?_
    have h6 : s ((i : ℕ) : ZMod (k + 1)) = s i.castSucc := congrArg s (e i.castSucc)
    have h7 : s (((i : ℕ) : ZMod (k + 1)) + 1) = s i.succ := by
      have := congrArg s (e i.succ)
      rw [← this]
      congr 1
      simp
    show _ = A _ (s _) (s _)
    rw [h6, h7]
  · have h6 : s ((k : ℕ) : ZMod (k + 1)) = s (Fin.last k) := congrArg s (e (Fin.last k))
    have h7 : s (((k : ℕ) : ZMod (k + 1)) + 1) = s 0 := by
      congr 1
      have := ZMod.natCast_self (k + 1)
      push_cast at this
      exact this
    show _ = A _ (s _) (s _)
    rw [h6, h7]
    rfl

/-! ## cyclic products -/

theorem trace_cyc_shift {I : Type*} [Fintype I] [DecidableEq I] (A : ZMod L → Matrix I I ℂ) (s : ZMod L) :
    trace (cyc (fun t => A (t + s))) = trace (cyc A) := by
  rw [mo_trace_cyc, mo_trace_cyc]
  refine Fintype.sum_equiv (Equiv.arrowCongr (Equiv.addRight s) (Equiv.refl I)) _ _ fun x => ?_
  refine Fintype.prod_equiv (Equiv.addRight s) _ _ fun t => ?_
  simp [Equiv.arrowCongr, add_right_comm]

theorem trace_cyc_mul {I K : Type*} [Fintype I] [DecidableEq I] [Fintype K] [DecidableEq K]
    (A : ZMod L → Matrix I K ℂ) (B : ZMod L → Matrix K I ℂ) :
    trace (cyc (fun t => A t * B t)) = trace (cyc (fun t => B t * A (t + 1))) := by
  rw [mo_trace_cyc, mo_trace_cyc]
  have h1 : ∀ s : ZMod L → I, ∏ t, (A t * B t) (s t) (s (t + 1)) =
      ∑ u : ZMod L → K, ∏ t, A t (s t) (u t) * B t (u t) (s (t + 1)) := by
    intro s
    simp only [Matrix.mul_apply]
    rw [Finset.prod_univ_sum, Fintype.piFinset_univ]
  have h2 : ∀ u : ZMod L → K, ∏ t, (B t * A (t + 1)) (u t) (u (t + 1)) =
      ∑ s : ZMod L → I, ∏ t, B t (u t) (s t) * A (t + 1) (s t) (u (t + 1)) := by
    intro s
    simp only [Matrix.mul_apply]
    rw [Finset.prod_univ_sum, Fintype.piFinset_univ]
  simp only [h1, h2]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun u _ => ?_
  refine Fintype.sum_equiv (Equiv.arrowCongr (Equiv.subRight 1) (Equiv.refl I)) _ _ fun s => ?_
  have hs : ∀ t, (Equiv.arrowCongr (Equiv.subRight (1 : ZMod L)) (Equiv.refl I)) s t = s (t + 1) := by
    intro t
    simp [Equiv.arrowCongr]
  simp only [hs]
  rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib, mul_comm]
  congr 1
  refine Fintype.prod_equiv (Equiv.subRight 1) _ _ fun t => ?_
  simp

/-! ## layer decomposition -/

omit [NeZero L] in
theorem mo_st_sub_zero (t : ZMod L) (p : Pl L) : st t p - unit 0 = st (t - 1) p := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · simp [st, unit]
  · simp [st, unit]

omit [NeZero L] in
theorem mo_st_sub_succ (t : ZMod L) (p : Pl L) (j : Fin 2) :
    st t p - unit (Fin.succ j) = st t (p - Pi.single j 1) := by
  funext i
  refine Fin.cases ?_ (fun j' => ?_) i
  · simp [st, unit]
  · simp only [st, unit, Pi.sub_apply, Fin.cons_succ]
    by_cases h : j' = j
    · subst h; simp
    · rw [Pi.single_eq_of_ne h, Pi.single_eq_of_ne (fun h' => h (Fin.succ_injective _ h'))]

theorem mo_card_three (P : Fin 3 → Prop) [DecidablePred P] :
    (Finset.univ.filter (fun i : Fin 3 => P i)).card =
      (decide (P 0)).toNat + ∑ j : Fin 2, (decide (P (Fin.succ j))).toNat := by
  rw [Finset.card_filter, Fin.sum_univ_succ]
  congr 1
  · by_cases h : P 0 <;> simp [h]
  · refine Finset.sum_congr rfl fun j _ => ?_
    by_cases h : P (Fin.succ j) <;> simp [h]

theorem cnt_st (M : Finset (Edge L)) (t : ZMod L) (p : Pl L) :
    cnt M (st t p) = (bitV M (t - 1) p).toNat + (bitV M t p).toNat + dg (bitE M t) p := by
  unfold cnt
  rw [mo_card_three, mo_card_three]
  simp only [mo_st_sub_zero, mo_st_sub_succ, dg, bitV, bitE, Finset.sum_add_distrib]
  ring

/-- edge sets as families of layer data -/
theorem mo_layers_bij : Function.Bijective
    (fun M : Finset (Edge L) => ((bitV M, bitE M) : (ZMod L → St L) × (ZMod L → Ed L))) := by
  constructor
  · intro M M' h
    have h1 : bitV M = bitV M' := congrArg Prod.fst h
    have h2 : bitE M = bitE M' := congrArg Prod.snd h
    ext ⟨x, i⟩
    have hx : x = st (x 0) (Fin.tail x) := (Fin.cons_self_tail x).symm
    rw [hx]
    refine Fin.cases ?_ (fun j => ?_) i
    · have := congrFun (congrFun h1 (x 0)) (Fin.tail x)
      simpa [bitV] using this
    · have := congrFun (congrFun h2 (x 0)) (Fin.tail x, j)
      simpa [bitE] using this
  · rintro ⟨s, E⟩
    refine ⟨Finset.univ.filter (fun e : Edge L =>
      (Fin.cons (s (e.1 0) (Fin.tail e.1)) (fun j => E (e.1 0) (Fin.tail e.1, j)) : Fin 3 → Bool) e.2 = true), ?_⟩
    refine Prod.ext ?_ ?_
    · funext t p
      simp [bitV, st]
    · funext t e
      simp [bitE, st]

theorem sum_layers (Φ : ZMod L → St L → Ed L → St L → ℂ) :
    ∑ M : Finset (Edge L), ∏ t, Φ t (bitV M (t - 1)) (bitE M t) (bitV M t) =
      trace (cyc (fun t => (fun S S' => ∑ E, Φ t S E S' : Matrix (St L) (St L) ℂ))) := by
  refine Eq.trans ?_ (mo_trace_cyc _).symm
  rw [Fintype.sum_bijective _ mo_layers_bij _
    (fun x : (ZMod L → St L) × (ZMod L → Ed L) => ∏ t, Φ t (x.1 (t - 1)) (x.2 t) (x.1 t)) (fun M => rfl)]
  rw [Fintype.sum_prod_type]
  refine Fintype.sum_equiv (Equiv.arrowCongr (Equiv.addRight 1) (Equiv.refl (St L))) _ _ fun s => ?_
  rw [Finset.prod_univ_sum, Fintype.piFinset_univ]
  refine Finset.sum_congr rfl fun E _ => ?_
  refine Finset.prod_congr rfl fun t _ => ?_
  simp [Equiv.arrowCongr, sub_eq_add_neg]

/-- products over sites as products over layers and plane sites -/
theorem mo_prod_site (F : Site L → ℂ) : ∏ x, F x = ∏ t : ZMod L, ∏ p : Pl L, F (st t p) := by
  rw [← (Fin.consEquiv (fun _ : Fin 3 => ZMod L)).prod_comp, Fintype.prod_prod_type]
  rfl

theorem ZG_eq (G : Site L → ℕ → ℂ) : ZG G = trace (cyc (fun t => WG (fun p => G (st t p)))) := by
  have h := sum_layers (L := L)
    (fun t S E S' => ∏ p, G (st t p) ((S p).toNat + (S' p).toNat + dg E p))
  refine Eq.trans ?_ h
  unfold ZG
  refine Finset.sum_congr rfl fun M _ => ?_
  rw [mo_prod_site]
  refine Finset.prod_congr rfl fun t _ => Finset.prod_congr rfl fun p _ => ?_
  rw [cnt_st]

theorem mem_cov (M : Finset (Edge L)) : M ∈ cov L ↔ ∀ x, cnt M x = 1 := by
  simp only [cov, covers, Finset.mem_filter, Finset.mem_univ, true_and]
  rfl

theorem mo_gs_zero (K : ℕ) : gs 0 K = if K = 1 then 1 else 0 := by
  unfold gs
  by_cases h : K = 0
  · subst h; simp
  · simp [h]

theorem mo_prod_ind {ι : Type*} [Fintype ι] (P : ι → Prop) [DecidablePred P] [Decidable (∀ x, P x)] :
    ∏ x, (if P x then (1 : ℂ) else 0) = if ∀ x, P x then 1 else 0 := by
  by_cases h : ∀ x, P x
  · simp [h]
  · obtain ⟨x, hx⟩ := not_forall.mp h
    rw [Finset.prod_eq_zero (Finset.mem_univ x) (by simp [hx])]
    simp [h]

theorem mo_prod_gs (M : Finset (Edge L)) :
    ∏ x, gs 0 (cnt M x) = if M ∈ cov L then 1 else 0 := by
  simp only [mo_gs_zero, mem_cov]
  exact mo_prod_ind _

/-- sums over covers as weighted sums over all edge sets -/
theorem mo_sum_cov (F : Finset (Edge L) → ℂ) :
    ∑ M ∈ cov L, F M = ∑ M : Finset (Edge L), F M * ∏ x, gs 0 (cnt M x) := by
  simp only [mo_prod_gs, mul_ite, mul_one, mul_zero]
  rw [Finset.sum_ite_mem, Finset.univ_inter]

omit [NeZero L] in
theorem mo_cyc_const {I : Type*} [Fintype I] [DecidableEq I] (A : Matrix I I ℂ) :
    cyc (fun _ : ZMod L => A) = A ^ L := by
  unfold cyc
  rw [List.map_const', List.prod_replicate, List.length_range]

theorem Zc_eq : (Zc L : ℂ) = trace (W L ^ L) := by
  have h := ZG_eq (L := L) (fun _ => gs 0)
  have h1 : (fun _ : ZMod L => WG (fun _ : Pl L => gs 0)) = fun _ => W L := rfl
  rw [h1, mo_cyc_const] at h
  rw [← h]
  unfold ZG Zc
  have h2 := mo_sum_cov (L := L) (fun _ => 1)
  simp only [one_mul] at h2
  rw [← h2]
  simp

/-! ## algebra of layer matrices -/

theorem WG_transpose (G : Pl L → ℕ → ℂ) : (WG G)ᵀ = WG G := by
  ext S S'
  simp only [Matrix.transpose_apply, WG]
  refine Finset.sum_congr rfl fun E _ => Finset.prod_congr rfl fun p _ => ?_
  rw [Nat.add_comm (S' p).toNat]

theorem WI_transpose (I : Ed L → ℂ) : (WI I)ᵀ = WI I := by
  ext S S'
  simp only [Matrix.transpose_apply, WI]
  refine Finset.sum_congr rfl fun E _ => ?_
  congr 1
  refine Finset.prod_congr rfl fun p _ => ?_
  rw [Nat.add_comm (S' p).toNat]

theorem mo_conj_gs (K : ℕ) : starRingEnd ℂ (gs 0 K) = gs 0 K := by
  rw [mo_gs_zero]
  split_ifs <;> simp

theorem WI_conjTranspose (I : Ed L → ℂ) : (WI I)ᴴ = WI (fun E => starRingEnd ℂ (I E)) := by
  rw [← WI_transpose]
  ext S S'
  simp only [Matrix.conjTranspose_apply, Matrix.transpose_apply, WI, ← starRingEnd_apply, map_sum, map_mul,
    map_prod, mo_conj_gs]

theorem mo_W_eq_WI : W L = WI (fun _ => 1) := by
  ext S S'
  simp [W, Wf, WG, WI]

theorem W_herm : (W L).IsHermitian := by
  unfold Matrix.IsHermitian
  rw [mo_W_eq_WI, WI_conjTranspose]
  simp

theorem W_transpose : (W L)ᵀ = W L := WG_transpose _

theorem BB_mul_Wf (f g : Pl L → ℂ) : BB f * Wf g = Wf (f + g) := by
  ext S S'
  simp only [Matrix.mul_apply, BB, Wf, WG, Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun E _ => ?_
  simp only [← Finset.prod_mul_distrib]
  have h := Finset.prod_univ_sum (fun _ : Pl L => (Finset.univ : Finset Bool))
    (fun p b => (if S p = b then 1 else if S p = false then f p else 0) *
      gs (g p) (b.toNat + (S' p).toNat + dg E p))
  rw [Fintype.piFinset_univ] at h
  rw [← h]
  refine Finset.prod_congr rfl fun p _ => ?_
  rw [Fintype.sum_bool]
  simp only [add_assoc, Pi.add_apply]
  generalize (S' p).toNat + dg E p = K
  cases S p
  · rcases K with _ | _ | K
    · simp [gs, add_comm]
    · simp [gs]
    · simp [gs]
  · rcases K with _ | K
    · simp [gs]
    · simp [gs]

theorem Wf_mul_BBT (f g : Pl L → ℂ) : Wf g * (BB f)ᵀ = Wf (f + g) := by
  have h := congrArg Matrix.transpose (BB_mul_Wf f g)
  rw [Matrix.transpose_mul] at h
  have h1 : ∀ f : Pl L → ℂ, (Wf f)ᵀ = Wf f := fun f => WG_transpose _
  rwa [h1, h1] at h

/-! ### entries of products with insertion matrices -/

theorem mo_bx_mul (p : Pl L) (A : Matrix (St L) (St L) ℂ) (S S' : St L) :
    (bx p * A) S S' = if S p = false then A (Function.update S p true) S' else 0 := by
  rw [Matrix.mul_apply]
  by_cases h : S p = false
  · rw [Finset.sum_eq_single (Function.update S p true)]
    · simp [bx, h]
    · intro T _ hT
      simp [bx, hT]
    · simp
  · simp [bx, h]

omit [NeZero L] in
theorem mo_bxT_iff (p : Pl L) (S T : St L) :
    (T p = false ∧ S = Function.update T p true) ↔ (S p = true ∧ T = Function.update S p false) := by
  constructor
  · rintro ⟨h1, rfl⟩
    refine ⟨by simp, ?_⟩
    funext r
    by_cases hr : r = p
    · subst hr; simp [h1]
    · simp [hr]
  · rintro ⟨h1, rfl⟩
    refine ⟨by simp, ?_⟩
    funext r
    by_cases hr : r = p
    · subst hr; simp [h1]
    · simp [hr]

theorem mo_bxT_mul (p : Pl L) (A : Matrix (St L) (St L) ℂ) (S S' : St L) :
    ((bx p)ᵀ * A) S S' = if S p = true then A (Function.update S p false) S' else 0 := by
  rw [Matrix.mul_apply]
  have h0 : ∀ T : St L, (bx p)ᵀ S T = if (S p = true ∧ T = Function.update S p false) then 1 else 0 := by
    intro T
    simp only [Matrix.transpose_apply, bx, mo_bxT_iff p S T]
  simp only [h0]
  by_cases h : S p = true
  · rw [Finset.sum_eq_single (Function.update S p false)]
    · simp [h]
    · intro T _ hT
      simp [hT]
    · simp
  · simp [h]

/-! ### layers with monomers -/

/-- site function: monomer or dimer -/
noncomputable def mo_G (a : Bool) (K : ℕ) : ℂ := if a then (if K = 0 then 1 else 0) else gs 0 K

/-- layer with monomers at the marked sites -/
noncomputable def mo_WX (X : Pl L → Bool) : Matrix (St L) (St L) ℂ := WG (fun p => mo_G (X p))

theorem mo_WX_false : mo_WX (fun _ : Pl L => false) = W L := by
  unfold mo_WX W Wf
  congr 1

theorem mo_WX_transpose (X : Pl L → Bool) : (mo_WX X)ᵀ = mo_WX X := WG_transpose _

theorem mo_bx_WX (p : Pl L) (X : Pl L → Bool) :
    bx p * mo_WX X = if X p = false then mo_WX (Function.update X p true) else 0 := by
  ext S S'
  rw [mo_bx_mul]
  by_cases hX : X p = false
  · rw [show (if X p = false then mo_WX (Function.update X p true) else 0) =
      mo_WX (Function.update X p true) by simp [hX]]
    by_cases hS : S p = false
    · simp only [hS, ite_true, mo_WX, WG]
      refine Finset.sum_congr rfl fun E _ => Finset.prod_congr rfl fun q _ => ?_
      by_cases hq : q = p
      · subst hq
        simp only [Function.update_self, hX, hS, mo_G, mo_gs_zero, add_assoc]
        generalize (S' q).toNat + dg E q = K
        simp
      · rw [Function.update_of_ne hq, Function.update_of_ne hq]
    · simp only [hS, mo_WX, WG]
      symm
      refine Finset.sum_eq_zero fun E _ => Finset.prod_eq_zero (Finset.mem_univ p) ?_
      simp [mo_G, hS]
  · rw [show (if X p = false then mo_WX (Function.update X p true) else 0) =
      (0 : Matrix (St L) (St L) ℂ) by simp [hX]]
    by_cases hS : S p = false
    · simp only [hS, ite_true, mo_WX, WG, Matrix.zero_apply]
      refine Finset.sum_eq_zero fun E _ => Finset.prod_eq_zero (Finset.mem_univ p) ?_
      simp [mo_G, hX]
    · simp [hS]

/-! ### algebra of insertion matrices -/

theorem bx_mul_W (p : Pl L) : bx p * W L = W L * (bx p)ᵀ := by
  have h : (bx p * W L)ᵀ = bx p * W L := by
    rw [← mo_WX_false, mo_bx_WX]
    simp only [ite_true]
    exact mo_WX_transpose _
  rw [← h, Matrix.transpose_mul, W_transpose]

theorem bx_comm (p q : Pl L) : bx p * bx q = bx q * bx p := by
  by_cases hpq : p = q
  · rw [hpq]
  · ext S S'
    rw [mo_bx_mul, mo_bx_mul]
    have h1 : Function.update S p true q = S q := Function.update_of_ne (Ne.symm hpq) _ _
    have h2 : Function.update S q true p = S p := Function.update_of_ne hpq _ _
    simp only [bx, h1, h2, Function.update_comm hpq]
    by_cases h3 : S p = false <;> by_cases h4 : S q = false <;> simp [h3, h4]

theorem bx_comm_T (p q : Pl L) (h : p ≠ q) : bx p * (bx q)ᵀ = (bx q)ᵀ * bx p := by
  ext S S'
  rw [mo_bx_mul, mo_bxT_mul]
  have h1 : Function.update S q false p = S p := Function.update_of_ne h _ _
  simp only [Matrix.transpose_apply, bx, h1, ← ite_and]
  refine if_congr ?_ rfl rfl
  constructor
  · rintro ⟨h2, h3, h4⟩
    have h5 : S q = true := by
      have := congrFun h4 q
      rw [Function.update_of_ne (Ne.symm h)] at this
      simpa using this
    refine ⟨h5, h2, ?_⟩
    funext r
    have h6 := congrFun h4 r
    by_cases hr : r = q
    · subst hr
      rw [Function.update_of_ne (Ne.symm h)]
      simp [h3]
    · rw [Function.update_of_ne hr] at h6
      rw [← h6]
      by_cases hr' : r = p
      · subst hr'; simp
      · rw [Function.update_of_ne hr', Function.update_of_ne hr', Function.update_of_ne hr]
  · rintro ⟨h2, h3, h4⟩
    refine ⟨h3, ?_, ?_⟩
    · rw [h4, Function.update_of_ne (Ne.symm h)]
      simp
    · funext r
      by_cases hr : r = q
      · subst hr
        rw [Function.update_of_ne (Ne.symm h)]
        simp [h2]
      · rw [Function.update_of_ne hr, h4]
        by_cases hr' : r = p
        · subst hr'; simp
        · rw [Function.update_of_ne hr', Function.update_of_ne hr', Function.update_of_ne hr]

theorem bx_sq (p : Pl L) : bx p * bx p = 0 := by
  ext S S'
  rw [mo_bx_mul]
  simp [bx]

theorem mo_bx_bxT (p : Pl L) : bx p * (bx p)ᵀ = diagonal (fun S : St L => if S p = false then (1 : ℂ) else 0) := by
  ext S S'
  rw [mo_bx_mul, Matrix.diagonal_apply]
  simp only [Matrix.transpose_apply, bx]
  by_cases h : S = S'
  · subst h
    by_cases h1 : S p = false <;> simp [h1]
  · by_cases h1 : S p = false
    · have h2 : ¬ (S' p = false ∧ Function.update S p true = Function.update S' p true) := by
        rintro ⟨h2, h3⟩
        apply h
        funext r
        by_cases hr : r = p
        · subst hr; rw [h1, h2]
        · have := congrFun h3 r
          rwa [Function.update_of_ne hr, Function.update_of_ne hr] at this
      simp [h, h1, h2]
    · simp [h, h1]

theorem mo_bxT_bx (p : Pl L) : (bx p)ᵀ * bx p = diagonal (fun S : St L => if S p then (1 : ℂ) else 0) := by
  ext S S'
  rw [mo_bxT_mul, Matrix.diagonal_apply]
  simp only [bx]
  by_cases h1 : S p = true
  · have h2 : Function.update (Function.update S p false) p true = S := by
      rw [Function.update_idem, ← h1, Function.update_eq_self]
    simp [h1, h2, eq_comm]
  · simp [h1]

theorem bx_anti (p : Pl L) : bx p * (bx p)ᵀ + (bx p)ᵀ * bx p = 1 := by
  rw [mo_bx_bxT, mo_bxT_bx, Matrix.diagonal_add, ← Matrix.diagonal_one]
  congr 1
  funext S
  cases S p <;> simp

/-- `bᵀ b` is the occupation number of the vertical edge -/
theorem bxT_mul_bx (p : Pl L) : (bx p)ᵀ * bx p = diagonal (fun S : St L => if S p then (1 : ℂ) else 0) := by
  exact mo_bxT_bx p

/-- a string of insertions on a plain layer is a layer with monomers -/
theorem mo_BX (l : List (Pl L)) :
    (l.map bx).prod * W L = if l.Nodup then mo_WX (fun r => decide (r ∈ l)) else 0 := by
  induction l with
  | nil => simp [mo_WX_false]
  | cons p l ih =>
    rw [List.map_cons, List.prod_cons, Matrix.mul_assoc, ih]
    by_cases h1 : l.Nodup
    · by_cases h2 : p ∈ l
      · simp [h1, h2, mo_bx_WX]
      · simp only [h1, ite_true, mo_bx_WX, h2, decide_false, List.nodup_cons, not_false_eq_true, and_self]
        congr 1
        funext r
        by_cases hr : r = p
        · subst hr; simp
        · simp [hr]
    · simp [h1]

/-! ### cyclic products with one or two special layers -/

theorem mo_range_prod {I : Type*} [Fintype I] [DecidableEq I] (V : Matrix I I ℂ) (k : ℕ) (f : ℕ → Matrix I I ℂ)
    (h : ∀ m, 1 ≤ m → m ≤ k → f m = V) :
    ((List.range (k + 1)).map f).prod = f 0 * V ^ k := by
  rw [List.range_succ_eq_map, List.map_cons, List.prod_cons, List.map_map]
  have h1 : (List.range k).map (f ∘ Nat.succ) = (List.range k).map (fun _ => V) := by
    refine List.map_congr_left fun m hm => ?_
    have := List.mem_range.mp hm
    exact h _ (Nat.succ_le_succ (Nat.zero_le m)) this
  rw [h1, List.map_const', List.prod_replicate, List.length_range]

theorem mo_cyc_one {I : Type*} [Fintype I] [DecidableEq I] (A : ZMod L → Matrix I I ℂ) (V : Matrix I I ℂ)
    (t : ZMod L) (h : ∀ s, s ≠ t → A s = V) :
    trace (cyc A) = trace (A t * V ^ (L - 1)) := by
  rw [← trace_cyc_shift A t]
  unfold cyc
  have hL : L = (L - 1) + 1 := (Nat.succ_pred_eq_of_ne_zero (NeZero.ne L)).symm
  have h1 := mo_range_prod V (L - 1) (fun n : ℕ => A ((n : ZMod L) + t)) (by
    intro m h1 h2
    refine h _ fun h3 => ?_
    have h4 : (m : ZMod L) = 0 := by simpa using h3
    rw [ZMod.natCast_eq_zero_iff] at h4
    have := Nat.le_of_dvd (by omega) h4
    omega)
  rw [← hL] at h1
  rw [h1]
  simp

theorem mo_cyc_two {I : Type*} [Fintype I] [DecidableEq I] (A : ZMod L → Matrix I I ℂ) (V : Matrix I I ℂ)
    (t : ZMod L) (n : ℕ) (h1 : 1 ≤ n) (hn : n < L) (h : ∀ s, s ≠ t → s ≠ t + n → A s = V) :
    trace (cyc A) = trace (A t * V ^ (n - 1) * A (t + n) * V ^ (L - n - 1)) := by
  rw [← trace_cyc_shift A t]
  unfold cyc
  have hv : ∀ m : ℕ, 1 ≤ m → m < L → m ≠ n → A ((m : ZMod L) + t) = V := by
    intro m hm1 hm2 hm3
    refine h _ (fun h3 => ?_) (fun h3 => ?_)
    · have h4 : (m : ZMod L) = 0 := by simpa using h3
      rw [ZMod.natCast_eq_zero_iff] at h4
      have := Nat.le_of_dvd (by omega) h4
      omega
    · have h4 : (m : ZMod L) = (n : ZMod L) := by
        rw [add_comm t] at h3
        exact add_right_cancel h3
      rw [ZMod.natCast_eq_natCast_iff', Nat.mod_eq_of_lt hm2, Nat.mod_eq_of_lt hn] at h4
      exact hm3 h4
  have e1 := mo_range_prod V (n - 1) (fun m : ℕ => A ((m : ZMod L) + t)) (by
    intro m hm1 hm2
    exact hv m hm1 (by omega) (by omega))
  have e2 := mo_range_prod V (L - n - 1) (fun m : ℕ => A (((n + m : ℕ) : ZMod L) + t)) (by
    intro m hm1 hm2
    exact hv (n + m) (by omega) (by omega) (by omega))
  have hn1 : n - 1 + 1 = n := by omega
  have hn2 : L - n - 1 + 1 = L - n := by omega
  have hL : List.range L = List.range (n + (L - n)) := by rw [Nat.add_sub_cancel' hn.le]
  rw [hn1] at e1
  rw [hn2] at e2
  rw [hL, List.range_add, List.map_append, List.prod_append, List.map_map]
  rw [e1]
  refine congrArg trace ?_
  rw [Matrix.mul_assoc (A t * V ^ (n - 1))]
  have e3 : (fun m : ℕ => A ((m : ZMod L) + t)) ∘ (fun m => n + m) = fun m : ℕ => A (((n + m : ℕ) : ZMod L) + t) := rfl
  rw [e3, e2]
  simp [add_comm]

omit [NeZero L] in
theorem mo_ne_add (t : ZMod L) (n : ℕ) (h1 : 1 ≤ n) (hn : n < L) : t ≠ t + n := by
  intro h
  have h4 : (n : ZMod L) = 0 := by simpa using h.symm
  rw [ZMod.natCast_eq_zero_iff] at h4
  have := Nat.le_of_dvd (by omega) h4
  omega

/-! ## two-point functions of vertical and in-plane observables -/

theorem mo_prod_gs_layers (M : Finset (Edge L)) :
    ∏ x, gs 0 (cnt M x) =
      ∏ t : ZMod L, ∏ p : Pl L, gs 0 ((bitV M (t - 1) p).toNat + (bitV M t p).toNat + dg (bitE M t) p) := by
  rw [mo_prod_site]
  refine Finset.prod_congr rfl fun t _ => Finset.prod_congr rfl fun p _ => ?_
  rw [cnt_st]

/-- cover sums of products of layer functions -/
theorem mo_cov_layers (Ψ : ZMod L → Ed L → St L → ℂ) :
    ∑ M ∈ cov L, ∏ t, Ψ t (bitE M t) (bitV M t) =
      trace (cyc (fun t => (fun S S' => ∑ E, Ψ t E S' *
        ∏ p, gs 0 ((S p).toNat + (S' p).toNat + dg E p) : Matrix (St L) (St L) ℂ))) := by
  rw [mo_sum_cov]
  refine Eq.trans ?_ (sum_layers (fun t S E S' => Ψ t E S' * ∏ p, gs 0 ((S p).toNat + (S' p).toNat + dg E p)))
  refine Finset.sum_congr rfl fun M _ => ?_
  rw [mo_prod_gs_layers, Finset.prod_mul_distrib]

theorem mo_prod_two (F G : ZMod L → ℂ) (t s : ZMod L) :
    ∏ r, ((if r = t then F r else 1) * (if r = s then G r else 1)) = F t * G s := by
  rw [Finset.prod_mul_distrib]
  simp

theorem mo_W_entry (S S' : St L) :
    W L S S' = ∑ E : Ed L, ∏ p, gs 0 ((S p).toNat + (S' p).toNat + dg E p) := rfl

theorem two_vert (J1 J2 : St L → ℂ) (t : ZMod L) (n : ℕ) (hn : n < L) :
    ∑ M ∈ cov L, J1 (bitV M t) * J2 (bitV M (t + n)) =
      trace (diagonal J1 * W L ^ n * diagonal J2 * W L ^ (L - n)) := by
  have h0 := mo_cov_layers (L := L)
    (fun r _ S' => (if r = t then J1 S' else 1) * (if r = t + n then J2 S' else 1))
  have h1 : ∀ M : Finset (Edge L), ∏ r, ((if r = t then J1 (bitV M r) else 1) *
      (if r = t + n then J2 (bitV M r) else 1)) = J1 (bitV M t) * J2 (bitV M (t + n)) :=
    fun M => mo_prod_two (fun r => J1 (bitV M r)) (fun r => J2 (bitV M r)) t (t + n)
  simp only [h1] at h0
  rw [h0]
  set A : ZMod L → Matrix (St L) (St L) ℂ := fun r => (fun S S' => ∑ E : Ed L,
    ((if r = t then J1 S' else 1) * (if r = t + n then J2 S' else 1)) *
        ∏ p, gs 0 ((S p).toNat + (S' p).toNat + dg E p) : Matrix (St L) (St L) ℂ) with hA
  have hA' : ∀ r S S', A r S S' = ((if r = t then J1 S' else 1) * (if r = t + n then J2 S' else 1)) * W L S S' := by
    intro r S S'
    rw [hA, mo_W_entry, Finset.mul_sum]
  by_cases hn0 : n = 0
  · subst hn0
    have h2 : A t = W L * (diagonal J1 * diagonal J2) := by
      ext S S'
      rw [hA', Matrix.diagonal_mul_diagonal, Matrix.mul_diagonal]
      simp [mul_comm]
    have h3 : ∀ s, s ≠ t → A s = W L := by
      intro s hs
      ext S S'
      rw [hA']
      simp [hs]
    rw [mo_cyc_one A (W L) t h3, h2]
    have hL : L - 0 = (L - 1) + 1 := by
      have := Nat.pos_of_ne_zero (NeZero.ne L)
      omega
    rw [hL, pow_succ, pow_zero, Matrix.mul_one, Matrix.mul_assoc, Matrix.trace_mul_comm, Matrix.mul_assoc]
  · have hn1 : 1 ≤ n := Nat.pos_of_ne_zero hn0
    have hne := mo_ne_add t n hn1 hn
    have h2 : A t = W L * diagonal J1 := by
      ext S S'
      rw [hA', Matrix.mul_diagonal]
      simp only [hne, ite_true, ite_false, mul_one]
      rw [mul_comm]
    have h2' : A (t + n) = W L * diagonal J2 := by
      ext S S'
      rw [hA', Matrix.mul_diagonal]
      simp only [hne.symm, ite_true, ite_false, one_mul]
      rw [mul_comm]
    have h3 : ∀ s, s ≠ t → s ≠ t + n → A s = W L := by
      intro s hs hs'
      ext S S'
      rw [hA']
      simp [hs, hs']
    rw [mo_cyc_two A (W L) t n hn1 hn h3, h2, h2']
    have hL : L - n = (L - n - 1) + 1 := by omega
    have hn2 : n = (n - 1) + 1 := by omega
    have e1 : W L ^ n = W L ^ (n - 1) * W L := by
      conv_lhs => rw [hn2]
      rw [pow_succ]
    have e2 : W L ^ (L - n) = W L ^ (L - n - 1) * W L := by
      conv_lhs => rw [hL]
      rw [pow_succ]
    rw [e1, e2]
    simp only [Matrix.mul_assoc]
    rw [Matrix.trace_mul_comm]
    simp only [Matrix.mul_assoc]

theorem two_plane (I1 I2 : Ed L → ℂ) (t : ZMod L) (n : ℕ) (h1 : 1 ≤ n) (hn : n < L) :
    ∑ M ∈ cov L, I1 (bitE M t) * I2 (bitE M (t + n)) =
      trace (WI I1 * W L ^ (n - 1) * WI I2 * W L ^ (L - n - 1)) := by
  have h0 := mo_cov_layers (L := L)
    (fun r E _ => (if r = t then I1 E else 1) * (if r = t + n then I2 E else 1))
  have h1' : ∀ M : Finset (Edge L), ∏ r, ((if r = t then I1 (bitE M r) else 1) *
      (if r = t + n then I2 (bitE M r) else 1)) = I1 (bitE M t) * I2 (bitE M (t + n)) :=
    fun M => mo_prod_two (fun r => I1 (bitE M r)) (fun r => I2 (bitE M r)) t (t + n)
  simp only [h1'] at h0
  rw [h0]
  have hne := mo_ne_add t n h1 hn
  set A : ZMod L → Matrix (St L) (St L) ℂ := fun r => (fun S S' => ∑ E : Ed L,
    ((if r = t then I1 E else 1) * (if r = t + n then I2 E else 1)) *
        ∏ p, gs 0 ((S p).toNat + (S' p).toNat + dg E p) : Matrix (St L) (St L) ℂ) with hA
  have h2 : A t = WI I1 := by
    ext S S'
    simp only [hA, hne, ite_true, ite_false, mul_one, WI]
  have h3 : A (t + n) = WI I2 := by
    ext S S'
    simp only [hA, hne.symm, ite_true, ite_false, one_mul, WI]
  have h4 : ∀ s, s ≠ t → s ≠ t + n → A s = W L := by
    intro s hs hs'
    ext S S'
    simp only [hA, hs, hs', ite_false, one_mul, mo_W_entry]
  rw [mo_cyc_two A (W L) t n h1 hn h4, h2, h3]

theorem one_plane (I : Ed L → ℂ) (t s : ZMod L) :
    ∑ M ∈ cov L, I (bitE M t) = ∑ M ∈ cov L, I (bitE M s) := by
  have h : ∀ t : ZMod L, ∑ M ∈ cov L, I (bitE M t) = trace (WI I * W L ^ (L - 1)) := by
    intro t
    have h0 := mo_cov_layers (L := L) (fun r E _ => (if r = t then I E else 1))
    have h1 : ∀ M : Finset (Edge L), ∏ r, (if r = t then I (bitE M r) else 1) = I (bitE M t) := by
      intro M
      simp
    simp only [h1] at h0
    rw [h0]
    set A : ZMod L → Matrix (St L) (St L) ℂ := fun r => (fun S S' => ∑ E : Ed L,
      (if r = t then I E else 1) *
          ∏ p, gs 0 ((S p).toNat + (S' p).toNat + dg E p) : Matrix (St L) (St L) ℂ) with hA
    have h2 : A t = WI I := by
      ext S S'
      simp only [hA, ite_true, WI]
    have h3 : ∀ r, r ≠ t → A r = W L := by
      intro r hr
      ext S S'
      simp only [hA, hr, ite_false, one_mul, mo_W_entry]
    rw [mo_cyc_one A (W L) t h3, h2]
  rw [h t, h s]

/-! ## monomer correlations -/

omit [NeZero L] in
theorem mo_st_inj (t s : ZMod L) (p q : Pl L) : st t p = st s q ↔ t = s ∧ p = q := by
  constructor
  · intro h
    exact Fin.cons_injective2 h
  · rintro ⟨rfl, rfl⟩
    rfl

/-- monomer partition functions as traces of layers with monomers -/
theorem mo_Zp (l : List (Site L)) (hl : l.Nodup) :
    (Zp l : ℂ) = trace (cyc (fun s => mo_WX (fun p => decide (st s p ∈ l)))) := by
  refine Eq.trans ?_ (ZG_eq (L := L) (fun x => mo_G (decide (x ∈ l))))
  unfold ZG Zp
  have h2 : ∀ M : Finset (Edge L), ∏ x, mo_G (decide (x ∈ l)) (cnt M x) =
      if ∀ x, cnt M x = if x ∈ l then 0 else 1 then 1 else 0 := by
    intro M
    rw [← mo_prod_ind]
    refine Finset.prod_congr rfl fun x _ => ?_
    by_cases hx : x ∈ l
    · simp [mo_G, hx]
    · simp [mo_G, hx, mo_gs_zero]
  simp only [h2]
  simp [hl]

theorem mo_Zp_zero (l : List (Site L)) (hl : ¬ l.Nodup) : (Zp l : ℂ) = 0 := by
  unfold Zp
  simp [hl]

theorem mo_pow_two (V : Matrix (St L) (St L) ℂ) (m k : ℕ) (h : m = k + 1) : V ^ m = V * V ^ k := by
  rw [h, pow_succ']

theorem mo_pow_two' (V : Matrix (St L) (St L) ℂ) (m k : ℕ) (h : m = k + 1) : V ^ m = V ^ k * V := by
  rw [h, pow_succ]

theorem mo_WX_one (p : Pl L) : mo_WX (fun r => decide (r = p)) = bx p * W L := by
  have h := mo_BX [p]
  simp only [List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, mul_one, List.nodup_singleton,
    ite_true, List.mem_singleton] at h
  exact h.symm

theorem mo_WX_two (p q : Pl L) (hpq : p ≠ q) :
    mo_WX (fun r => decide (r = p ∨ r = q)) = bx p * bx q * W L := by
  have h := mo_BX [p, q]
  have h1 : [p, q].Nodup := by simp [hpq]
  rw [show (if [p, q].Nodup then mo_WX (fun r => decide (r ∈ [p, q])) else 0) =
    mo_WX (fun r => decide (r ∈ [p, q])) by simp [h1]] at h
  simp only [List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, mul_one,
    List.mem_cons, List.not_mem_nil, or_false] at h
  exact h.symm

theorem Zp_two (t : ZMod L) (n : ℕ) (hn : n < L) (p q : Pl L) :
    (Zp [st t p, st (t + n) q] : ℂ) = trace (bx p * W L ^ (n + 1) * (bx q)ᵀ * W L ^ (L - n - 1)) := by
  by_cases hn0 : n = 0
  · subst hn0
    have e : bx p * W L ^ (0 + 1) * (bx q)ᵀ = bx p * bx q * W L := by
      rw [zero_add, pow_one, Matrix.mul_assoc, ← bx_mul_W, Matrix.mul_assoc]
    rw [e]
    by_cases hpq : p = q
    · subst hpq
      rw [mo_Zp_zero _ (by simp), bx_sq]
      simp
    · rw [mo_Zp _ (by simp [mo_st_inj, hpq])]
      have h1 : mo_WX (fun r => decide (st t r ∈ [st t p, st (t + (0 : ℕ)) q])) = bx p * bx q * W L := by
        rw [← mo_WX_two p q hpq]
        congr 1
        funext r
        simp [mo_st_inj]
      have h2 : ∀ s, s ≠ t → mo_WX (fun r => decide (st s r ∈ [st t p, st (t + (0 : ℕ)) q])) = W L := by
        intro s hs
        rw [← mo_WX_false]
        congr 1
        funext r
        simp [mo_st_inj, hs]
      rw [mo_cyc_one (fun s => mo_WX (fun r => decide (st s r ∈ [st t p, st (t + (0 : ℕ)) q]))) (W L) t h2, h1]
      rfl
  · have hn1 : 1 ≤ n := Nat.pos_of_ne_zero hn0
    have hne := mo_ne_add t n hn1 hn
    rw [mo_Zp _ (by simp [mo_st_inj, hne])]
    have h1 : mo_WX (fun r => decide (st t r ∈ [st t p, st (t + (n : ZMod L)) q])) = bx p * W L := by
      rw [← mo_WX_one p]
      congr 1
      funext r
      simp only [List.mem_cons, List.not_mem_nil, or_false, mo_st_inj, hne, false_and, true_and]
    have h1' : mo_WX (fun r => decide (st (t + (n : ZMod L)) r ∈ [st t p, st (t + (n : ZMod L)) q])) = W L * (bx q)ᵀ := by
      rw [← bx_mul_W, ← mo_WX_one q]
      congr 1
      funext r
      simp only [List.mem_cons, List.not_mem_nil, or_false, mo_st_inj, hne.symm, false_and, true_and, false_or]
    have h2 : ∀ s, s ≠ t → s ≠ t + n → mo_WX (fun r => decide (st s r ∈ [st t p, st (t + (n : ZMod L)) q])) = W L := by
      intro s hs hs'
      rw [← mo_WX_false]
      congr 1
      funext r
      simp [mo_st_inj, hs, hs']
    rw [mo_cyc_two (fun s => mo_WX (fun r => decide (st s r ∈ [st t p, st (t + (n : ZMod L)) q]))) (W L) t n hn1 hn h2,
      h1, h1']
    rw [pow_succ, mo_pow_two (W L) n (n - 1) (by omega)]
    simp only [Matrix.mul_assoc]

theorem Zp_layer (t : ZMod L) (p q : Pl L) :
    (Zp [st t p, st t q] : ℂ) = trace (W L ^ L * (bx p * bx q)) := by
  have hL : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have h := Zp_two t 0 hL p q
  rw [show t + ((0 : ℕ) : ZMod L) = t by simp] at h
  rw [h, zero_add, pow_one, Matrix.mul_assoc (bx p), ← bx_mul_W, Matrix.trace_mul_comm (W L ^ L),
    mo_pow_two (W L) L (L - 0 - 1) (by omega)]
  simp only [Matrix.mul_assoc]

theorem Zp_four (t : ZMod L) (n : ℕ) (hn : n < L) (x y z w : Pl L) :
    (Zp [st t x, st t y, st (t + n + 1) z, st (t + n + 1) w] : ℂ) =
      trace ((bx y)ᵀ * (bx x)ᵀ * W L ^ n * (bx z * bx w) * W L ^ (L - n)) := by
  -- the upper block of the layer with monomers `x`, `y`
  have hyx : W L * ((bx y)ᵀ * (bx x)ᵀ) = bx y * bx x * W L := by
    rw [← Matrix.mul_assoc, ← bx_mul_W, Matrix.mul_assoc, ← bx_mul_W, Matrix.mul_assoc]
  by_cases hnL : n + 1 = L
  · -- all four monomers in one layer
    have ht : t + (n : ZMod L) + 1 = t := by
      have h1 : ((n + 1 : ℕ) : ZMod L) = 0 := by rw [hnL]; exact ZMod.natCast_self L
      push_cast at h1
      rw [add_assoc, h1, add_zero]
    have e : trace ((bx y)ᵀ * (bx x)ᵀ * W L ^ n * (bx z * bx w) * W L ^ (L - n)) =
        trace ((([z, w, y, x] : List (Pl L)).map bx).prod * W L * W L ^ (L - 1)) := by
      rw [show L - n = 1 by omega, show L - 1 = n by omega, pow_one]
      simp only [List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, mul_one]
      rw [Matrix.mul_assoc ((bx y)ᵀ * (bx x)ᵀ * W L ^ n), Matrix.trace_mul_comm]
      refine congrArg trace ?_
      rw [Matrix.mul_assoc (bx z * bx w), ← Matrix.mul_assoc (W L), hyx]
      simp only [Matrix.mul_assoc]
    rw [e, mo_BX, ht]
    by_cases hd : ([z, w, y, x] : List (Pl L)).Nodup
    · have hd' : ([st t x, st t y, st t z, st t w] : List (Site L)).Nodup := by
        simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, mo_st_inj, true_and,
          not_or, not_false_eq_true, List.nodup_nil, and_true] at hd ⊢
        obtain ⟨⟨h1, h2, h3⟩, ⟨h4, h5⟩, h6⟩ := hd
        exact ⟨⟨Ne.symm h6, Ne.symm h3, Ne.symm h5⟩, ⟨Ne.symm h2, Ne.symm h4⟩, h1⟩
      rw [mo_Zp _ hd']
      have h1 : mo_WX (fun r => decide (st t r ∈ [st t x, st t y, st t z, st t w])) =
          mo_WX (fun r => decide (r ∈ [z, w, y, x])) := by
        congr 1
        funext r
        refine decide_eq_decide.mpr ?_
        simp only [List.mem_cons, List.not_mem_nil, or_false, mo_st_inj, true_and]
        tauto
      have h2 : ∀ s, s ≠ t → mo_WX (fun r => decide (st s r ∈ [st t x, st t y, st t z, st t w])) = W L := by
        intro s hs
        rw [← mo_WX_false]
        congr 1
        funext r
        simp [mo_st_inj, hs]
      rw [mo_cyc_one (fun s => mo_WX (fun r => decide (st s r ∈ [st t x, st t y, st t z, st t w]))) (W L) t h2, h1]
      rw [show (if ([z, w, y, x] : List (Pl L)).Nodup then mo_WX (fun r => decide (r ∈ [z, w, y, x])) else 0) =
        mo_WX (fun r => decide (r ∈ [z, w, y, x])) by simp only [hd, ite_true]]
    · have hd' : ¬ ([st t x, st t y, st t z, st t w] : List (Site L)).Nodup := by
        intro hd'
        apply hd
        simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, mo_st_inj, true_and,
          not_or, not_false_eq_true, List.nodup_nil, and_true] at hd' ⊢
        obtain ⟨⟨h1, h2, h3⟩, ⟨h4, h5⟩, h6⟩ := hd'
        exact ⟨⟨h6, Ne.symm h4, Ne.symm h2⟩, ⟨Ne.symm h5, Ne.symm h3⟩, Ne.symm h1⟩
      rw [mo_Zp_zero _ hd']
      simp only [hd, ite_false, Matrix.zero_mul, Matrix.trace_zero]
  · -- two different layers
    have hn1 : n + 1 < L := by omega
    have ht : t + (n : ZMod L) + 1 = t + ((n + 1 : ℕ) : ZMod L) := by push_cast; ring
    have hne := mo_ne_add t (n + 1) (by omega) hn1
    rw [ht]
    have hL : W L ^ (L - n) = W L * W L ^ (L - (n + 1) - 1) * W L := by
      rw [mo_pow_two (W L) (L - n) (L - n - 1) (by omega),
        mo_pow_two' (W L) (L - n - 1) (L - (n + 1) - 1) (by omega), Matrix.mul_assoc]
    have e : trace ((bx y)ᵀ * (bx x)ᵀ * W L ^ n * (bx z * bx w) * W L ^ (L - n)) =
        trace (bx y * bx x * W L * W L ^ (n + 1 - 1) * (bx z * bx w * W L) * W L ^ (L - (n + 1) - 1)) := by
      rw [hL, ← hyx, Nat.add_sub_cancel, ← Matrix.mul_assoc _ _ (W L), Matrix.trace_mul_comm]
      simp only [Matrix.mul_assoc]
    rw [e]
    by_cases hxy : x = y
    · subst hxy
      rw [mo_Zp_zero _ (by simp), bx_sq]
      simp
    · by_cases hzw : z = w
      · subst hzw
        rw [mo_Zp_zero _ (by simp), bx_sq]
        simp
      · have hd : ([st t x, st t y, st (t + ((n + 1 : ℕ) : ZMod L)) z,
            st (t + ((n + 1 : ℕ) : ZMod L)) w] : List (Site L)).Nodup := by
          simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, mo_st_inj, true_and,
            not_false_eq_true, List.nodup_nil, and_true, hne, false_and, hxy, hzw]
        rw [mo_Zp _ hd]
        have h1 : mo_WX (fun r => decide (st t r ∈ [st t x, st t y, st (t + ((n + 1 : ℕ) : ZMod L)) z,
            st (t + ((n + 1 : ℕ) : ZMod L)) w])) = bx y * bx x * W L := by
          rw [← mo_WX_two y x (Ne.symm hxy)]
          congr 1
          funext r
          refine decide_eq_decide.mpr ?_
          simp only [List.mem_cons, List.not_mem_nil, or_false, mo_st_inj, true_and, hne, false_and]
          tauto
        have h1' : mo_WX (fun r => decide (st (t + ((n + 1 : ℕ) : ZMod L)) r ∈
            [st t x, st t y, st (t + ((n + 1 : ℕ) : ZMod L)) z,
            st (t + ((n + 1 : ℕ) : ZMod L)) w])) = bx z * bx w * W L := by
          rw [← mo_WX_two z w hzw]
          congr 1
          funext r
          refine decide_eq_decide.mpr ?_
          simp only [List.mem_cons, List.not_mem_nil, or_false, mo_st_inj, true_and, hne.symm, false_and,
            false_or]
        have h2 : ∀ s, s ≠ t → s ≠ t + ((n + 1 : ℕ) : ZMod L) →
            mo_WX (fun r => decide (st s r ∈ [st t x, st t y, st (t + ((n + 1 : ℕ) : ZMod L)) z,
            st (t + ((n + 1 : ℕ) : ZMod L)) w])) = W L := by
          intro s hs hs'
          rw [← mo_WX_false]
          congr 1
          funext r
          simp only [List.mem_cons, List.not_mem_nil, or_false, mo_st_inj, hs, hs', false_and, decide_false]
        rw [mo_cyc_two (fun s => mo_WX (fun r => decide (st s r ∈
          [st t x, st t y, st (t + ((n + 1 : ℕ) : ZMod L)) z, st (t + ((n + 1 : ℕ) : ZMod L)) w])))
          (W L) t (n + 1) (by omega) hn1 h2, h1, h1']

end D3

end

/-! ### part SY -/
section

open Finset Dimer3D Classical

namespace D3

variable {L : ℕ} [NeZero L]

/-! ### automorphisms of the torus graph -/

theorem sy_mem_cov {M : Finset (Edge L)} : M ∈ cov L ↔ ∀ x, cnt M x = 1 := by
  simp only [cov, covers, Finset.mem_filter, Finset.mem_univ, true_and]
  rfl

theorem sy_cnt_eq {L : ℕ} (M : Finset (Edge L)) (x : Site L) :
    cnt M x = ∑ i : Fin 3,
      ((if (x, i) ∈ M then 1 else 0) + (if (x - unit i, i) ∈ M then 1 else 0)) := by
  simp only [cnt, Finset.card_filter, Finset.sum_add_distrib]

/-- a pair of bijections of sites and edges which preserves the number of edges at a site -/
structure Sy_Aut (L : ℕ) where
  s : Site L ≃ Site L
  e : Edge L ≃ Edge L
  h : ∀ (M : Finset (Edge L)) (x : Site L), cnt (M.map e.toEmbedding) (s x) = cnt M x

theorem sy_mem_map {α β : Type*} (e : α ≃ β) (s : Finset α) {b : β} {c : α} (h : e c = b) :
    b ∈ s.map e.toEmbedding ↔ c ∈ s := by
  subst h
  exact Finset.mem_map' e.toEmbedding

theorem sy_Zp (τ : Sy_Aut L) (l : List (Site L)) : Zp (l.map τ.s) = Zp l := by
  have hn : (l.map τ.s).Nodup ↔ l.Nodup := List.nodup_map_iff τ.s.injective
  unfold Zp
  by_cases h : l.Nodup
  · rw [ite_eq_left (hn.2 h), ite_eq_left h]
    congr 1
    symm
    apply Finset.card_equiv (Equiv.finsetCongr τ.e)
    intro M
    simp only [mem_filter, mem_univ, true_and, Equiv.finsetCongr_apply]
    constructor
    · intro hM x
      obtain ⟨y, rfl⟩ := τ.s.surjective x
      rw [τ.h, hM y]
      simp only [List.mem_map_of_injective τ.s.injective]
    · intro hM x
      have := hM (τ.s x)
      rw [τ.h] at this
      simpa only [List.mem_map_of_injective τ.s.injective] using this
  · rw [ite_eq_right (fun h' => h (hn.1 h')), ite_eq_right h]

theorem sy_Zt (τ : Sy_Aut L) (f : Site L → ℂ) : Zt (fun x => f (τ.s x)) = Zt f := by
  unfold Zt ZG
  refine Fintype.sum_equiv (Equiv.finsetCongr τ.e) _ _ ?_
  intro M
  refine Fintype.prod_equiv τ.s _ _ ?_
  intro x
  simp only [Equiv.finsetCongr_apply, τ.h]

theorem sy_sum_cov {E : Type*} [AddCommMonoid E] (τ : Sy_Aut L) (G : Finset (Edge L) → E) :
    ∑ M ∈ cov L, G M = ∑ M ∈ cov L, G (M.map τ.e.toEmbedding) := by
  symm
  refine Finset.sum_equiv (Equiv.finsetCongr τ.e) ?_ ?_
  · intro M
    simp only [sy_mem_cov, Equiv.finsetCongr_apply]
    constructor
    · intro hM x
      obtain ⟨y, rfl⟩ := τ.s.surjective x
      rw [τ.h, hM]
    · intro hM x
      have := hM (τ.s x)
      rwa [τ.h] at this
  · intro M _
    rfl

/-- translation -/
def sy_tr (a : Site L) : Sy_Aut L where
  s := Equiv.addRight a
  e := (Equiv.addRight a).prodCongr (Equiv.refl _)
  h := by
    intro M x
    rw [sy_cnt_eq, sy_cnt_eq]
    refine Finset.sum_congr rfl fun i _ => ?_
    have h1 : (((Equiv.addRight a) x, i) : Edge L) ∈
        M.map ((Equiv.addRight a).prodCongr (Equiv.refl (Fin 3))).toEmbedding ↔ (x, i) ∈ M :=
      sy_mem_map _ _ rfl
    have h2 : (((Equiv.addRight a) x - unit i, i) : Edge L) ∈
        M.map ((Equiv.addRight a).prodCongr (Equiv.refl (Fin 3))).toEmbedding ↔
          (x - unit i, i) ∈ M := by
      refine sy_mem_map _ _ ?_
      refine Prod.ext ?_ rfl
      change x - unit i + a = x + a - unit i
      abel
    simp only [h1, h2]

/-- coordinate permutation on sites -/
def sy_ps (σ : Equiv.Perm (Fin 3)) : Site L ≃ Site L where
  toFun x := x ∘ σ
  invFun x := x ∘ σ.symm
  left_inv x := by
    funext i
    simp
  right_inv x := by
    funext i
    simp

theorem sy_unit_perm {L : ℕ} (σ : Equiv.Perm (Fin 3)) (j : Fin 3) :
    (unit j : Site L) ∘ σ = unit (σ.symm j) := by
  funext i
  simp only [unit, Function.comp_apply, Pi.single_apply]
  congr 1
  rw [Equiv.eq_symm_apply]

/-- coordinate permutation -/
def sy_pe (σ : Equiv.Perm (Fin 3)) : Sy_Aut L where
  s := sy_ps σ
  e := (sy_ps σ).prodCongr σ.symm
  h := by
    intro M x
    rw [sy_cnt_eq, sy_cnt_eq]
    refine (Fintype.sum_equiv σ.symm _ _ ?_).symm
    intro i
    have h1 : (((sy_ps σ) x, σ.symm i) : Edge L) ∈
        M.map ((sy_ps σ).prodCongr σ.symm).toEmbedding ↔ (x, i) ∈ M :=
      sy_mem_map _ _ rfl
    have h2 : (((sy_ps σ) x - unit (σ.symm i), σ.symm i) : Edge L) ∈
        M.map ((sy_ps σ).prodCongr σ.symm).toEmbedding ↔ (x - unit i, i) ∈ M := by
      refine sy_mem_map _ _ ?_
      refine Prod.ext ?_ rfl
      change (x - unit i) ∘ σ = x ∘ σ - unit (σ.symm i)
      rw [← sy_unit_perm]
      rfl
    simp only [h1, h2]

/-- reflection of one coordinate on sites -/
def sy_R {L : ℕ} (i : Fin 3) (x : Site L) : Site L := Function.update x i (-(x i))

theorem sy_R_apply {L : ℕ} (i : Fin 3) (x : Site L) (j : Fin 3) :
    sy_R i x j = if j = i then -(x j) else x j := by
  unfold sy_R
  by_cases h : j = i
  · subst h
    simp
  · simp [h]

theorem sy_R_R {L : ℕ} (i : Fin 3) (x : Site L) : sy_R i (sy_R i x) = x := by
  funext j
  simp only [sy_R_apply]
  split_ifs <;> simp

theorem sy_R_sub_unit {L : ℕ} (i : Fin 3) (x : Site L) :
    sy_R i (x - unit i) = sy_R i x + unit i := by
  funext j
  simp only [sy_R_apply, Pi.add_apply, Pi.sub_apply, unit, Pi.single_apply]
  split_ifs
  · ring
  · ring

theorem sy_R_sub_unit_ne {L : ℕ} (i : Fin 3) (x : Site L) {j : Fin 3} (hj : j ≠ i) :
    sy_R i (x - unit j) = sy_R i x - unit j := by
  funext k
  simp only [sy_R_apply, Pi.sub_apply, unit, Pi.single_apply]
  by_cases h1 : k = i
  · simp [h1, hj.symm]
  · simp [h1]

/-- reflection of one coordinate on edges -/
def sy_Re {L : ℕ} (i : Fin 3) (p : Edge L) : Edge L :=
  (if p.2 = i then sy_R i p.1 - unit i else sy_R i p.1, p.2)

theorem sy_Re_Re {L : ℕ} (i : Fin 3) (p : Edge L) : sy_Re i (sy_Re i p) = p := by
  obtain ⟨x, j⟩ := p
  unfold sy_Re
  by_cases h : j = i
  · simp only [h, ite_true, sy_R_sub_unit, sy_R_R]
    simp
  · simp only [h, ite_false, sy_R_R]

/-- reflection of one coordinate -/
def sy_re (i : Fin 3) : Sy_Aut L where
  s := Function.Involutive.toPerm (sy_R i) (sy_R_R i)
  e := Function.Involutive.toPerm (sy_Re i) (sy_Re_Re i)
  h := by
    intro M x
    rw [sy_cnt_eq, sy_cnt_eq]
    refine Finset.sum_congr rfl fun j _ => ?_
    by_cases hj : j = i
    · subst hj
      have h1 : (((Function.Involutive.toPerm (sy_R j) (sy_R_R j)) x, j) : Edge L) ∈
          M.map (Function.Involutive.toPerm (sy_Re j) (sy_Re_Re j)).toEmbedding ↔
            (x - unit j, j) ∈ M := by
        refine sy_mem_map _ _ ?_
        refine Prod.ext ?_ rfl
        change (if j = j then sy_R j (x - unit j) - unit j else _) = sy_R j x
        rw [ite_eq_left rfl, sy_R_sub_unit]
        abel
      have h2 : (((Function.Involutive.toPerm (sy_R j) (sy_R_R j)) x - unit j, j) : Edge L) ∈
          M.map (Function.Involutive.toPerm (sy_Re j) (sy_Re_Re j)).toEmbedding ↔
            (x, j) ∈ M := by
        refine sy_mem_map _ _ ?_
        refine Prod.ext ?_ rfl
        change (if j = j then sy_R j x - unit j else _) = sy_R j x - unit j
        rw [ite_eq_left rfl]
      simp only [h1, h2]
      rw [add_comm]
    · have h1 : (((Function.Involutive.toPerm (sy_R i) (sy_R_R i)) x, j) : Edge L) ∈
          M.map (Function.Involutive.toPerm (sy_Re i) (sy_Re_Re i)).toEmbedding ↔
            (x, j) ∈ M := by
        refine sy_mem_map _ _ ?_
        refine Prod.ext ?_ rfl
        change (if j = i then _ else sy_R i x) = sy_R i x
        rw [ite_eq_right hj]
      have h2 : (((Function.Involutive.toPerm (sy_R i) (sy_R_R i)) x - unit j, j) : Edge L) ∈
          M.map (Function.Involutive.toPerm (sy_Re i) (sy_Re_Re i)).toEmbedding ↔
            (x - unit j, j) ∈ M := by
        refine sy_mem_map _ _ ?_
        refine Prod.ext ?_ rfl
        change (if j = i then _ else sy_R i (x - unit j)) = sy_R i x - unit j
        rw [ite_eq_right hj, sy_R_sub_unit_ne i x hj]
      simp only [h1, h2]

/-! ## symmetries of monomer correlations -/
theorem Zp_translate (a : Site L) (l : List (Site L)) : Zp (l.map (fun x => x + a)) = Zp l :=
  sy_Zp (sy_tr a) l

theorem Zp_perm (σ : Equiv.Perm (Fin 3)) (l : List (Site L)) : Zp (l.map (fun x => x ∘ σ)) = Zp l :=
  sy_Zp (sy_pe σ) l

theorem Zp_reflect (i : Fin 3) (l : List (Site L)) :
    Zp (l.map (fun x => Function.update x i (-(x i)))) = Zp l :=
  sy_Zp (sy_re i) l

theorem Zp_list_perm {l l' : List (Site L)} (h : l.Perm l') : Zp l = Zp l' := by
  unfold Zp
  simp only [h.nodup_iff, h.mem_iff]

theorem Zt_perm (σ : Equiv.Perm (Fin 3)) (f : Site L → ℂ) : Zt (fun x => f (x ∘ σ)) = Zt f :=
  sy_Zt (sy_pe σ) f

/-! ### the sublattice sign -/

theorem sy_two_le (hL : Even L) : 2 ≤ L := by
  have h0 : L ≠ 0 := NeZero.ne L
  obtain ⟨m, hm⟩ := hL
  omega

theorem sy_pow_mod {L : ℕ} (hL : Even L) (n : ℕ) : (-1 : ℝ) ^ (n % L) = (-1) ^ n := by
  conv_rhs => rw [← Nat.div_add_mod n L]
  rw [pow_add, pow_mul, hL.neg_one_pow, one_pow, one_mul]

/-- parity sign of a residue -/
noncomputable def sy_p {L : ℕ} (a : ZMod L) : ℝ := (-1) ^ a.val

theorem sy_p_add (hL : Even L) (a b : ZMod L) : sy_p (a + b) = sy_p a * sy_p b := by
  unfold sy_p
  rw [ZMod.val_add, sy_pow_mod hL, pow_add]

theorem sy_p_zero {L : ℕ} : sy_p (0 : ZMod L) = 1 := by
  simp [sy_p]

theorem sy_p_one (hL : Even L) : sy_p (1 : ZMod L) = -1 := by
  have := sy_two_le hL
  unfold sy_p
  rw [ZMod.val_one'' (by omega), pow_one]

theorem sy_p_sq {L : ℕ} (a : ZMod L) : sy_p a * sy_p a = 1 := by
  unfold sy_p
  rw [← mul_pow]
  norm_num

theorem sy_p_neg (hL : Even L) (a : ZMod L) : sy_p (-a) = sy_p a := by
  have h : sy_p (-a) * sy_p a = 1 := by
    rw [← sy_p_add hL, neg_add_cancel, sy_p_zero]
  calc sy_p (-a) = sy_p (-a) * (sy_p a * sy_p a) := by rw [sy_p_sq, mul_one]
    _ = (sy_p (-a) * sy_p a) * sy_p a := by ring
    _ = sy_p a := by rw [h, one_mul]

theorem sy_sign_eq {L : ℕ} (x : Site L) : sign x = ∏ i, sy_p (x i) := by
  unfold sign sy_p
  rw [Finset.prod_pow_eq_pow_sum]

theorem sy_sign_add (hL : Even L) (x a : Site L) : sign (x + a) = sign x * sign a := by
  simp only [sy_sign_eq, Pi.add_apply, sy_p_add hL, Finset.prod_mul_distrib]

theorem sy_sign_unit (hL : Even L) (i : Fin 3) : sign (unit i : Site L) = -1 := by
  rw [sy_sign_eq, Finset.prod_eq_single i]
  · simp [unit, sy_p_one hL]
  · intro j _ hj
    simp [unit, hj, sy_p_zero]
  · intro h
    exact absurd (Finset.mem_univ i) h

theorem sy_sign_add_unit (hL : Even L) (x : Site L) (i : Fin 3) :
    sign (x + unit i) = -sign x := by
  rw [sy_sign_add hL, sy_sign_unit hL]
  ring

theorem sy_sign_sub_unit (hL : Even L) (x : Site L) (i : Fin 3) :
    sign (x - unit i) = -sign x := by
  have h := sy_sign_add_unit hL (x - unit i) i
  rw [sub_add_cancel] at h
  linarith

theorem sy_sign_perm {L : ℕ} (σ : Equiv.Perm (Fin 3)) (x : Site L) : sign (x ∘ σ) = sign x := by
  rw [sy_sign_eq, sy_sign_eq]
  exact Equiv.prod_comp σ (fun i => sy_p (x i))

theorem sy_sign_R (hL : Even L) (i : Fin 3) (x : Site L) : sign (sy_R i x) = sign x := by
  rw [sy_sign_eq, sy_sign_eq]
  refine Finset.prod_congr rfl fun j _ => ?_
  rw [sy_R_apply]
  split_ifs
  · exact sy_p_neg hL _
  · rfl

theorem sy_sign_mul_self {L : ℕ} (x : Site L) : sign x * sign x = 1 := by
  unfold sign
  rw [← mul_pow]
  norm_num

theorem sy_sign_ne_zero {L : ℕ} (x : Site L) : sign x ≠ 0 := by
  intro h
  have := sy_sign_mul_self x
  rw [h] at this
  norm_num at this

theorem sy_sum_sign (hL : Even L) : ∑ x : Site L, sign x = 0 := by
  have h : ∑ x : Site L, sign (x + unit 0) = ∑ x : Site L, sign x :=
    Equiv.sum_comp (Equiv.addRight (unit 0 : Site L)) (fun x => sign x)
  simp only [sy_sign_add_unit hL, Finset.sum_neg_distrib] at h
  linarith

/-- the signed degree sum vanishes for every edge set -/
theorem sy_sum_sign_cnt (hL : Even L) (M : Finset (Edge L)) :
    ∑ x : Site L, sign x * (cnt M x : ℝ) = 0 := by
  have h1 : ∀ i : Fin 3, ∑ x : Site L, sign x * (if (x - unit i, i) ∈ M then (1 : ℝ) else 0) =
      ∑ x : Site L, sign (x + unit i) * (if (x, i) ∈ M then (1 : ℝ) else 0) := by
    intro i
    rw [← Equiv.sum_comp (Equiv.addRight (unit i : Site L))]
    refine Finset.sum_congr rfl fun x _ => ?_
    simp only [Equiv.coe_addRight, add_sub_cancel_right]
  calc ∑ x : Site L, sign x * (cnt M x : ℝ)
      = ∑ x : Site L, ∑ i : Fin 3, (sign x * (if (x, i) ∈ M then (1 : ℝ) else 0) +
          sign x * (if (x - unit i, i) ∈ M then (1 : ℝ) else 0)) := by
        refine Finset.sum_congr rfl fun x _ => ?_
        rw [sy_cnt_eq, Nat.cast_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl fun i _ => ?_
        push_cast
        ring
    _ = ∑ i : Fin 3, (∑ x : Site L, sign x * (if (x, i) ∈ M then (1 : ℝ) else 0) +
          ∑ x : Site L, sign x * (if (x - unit i, i) ∈ M then (1 : ℝ) else 0)) := by
        rw [Finset.sum_comm]
        simp only [Finset.sum_add_distrib]
    _ = 0 := by
        refine Finset.sum_eq_zero fun i _ => ?_
        rw [h1, ← Finset.sum_add_distrib]
        refine Finset.sum_eq_zero fun x _ => ?_
        rw [sy_sign_add_unit hL]
        ring

/-- monomers on the same sublattice: no covers -/
theorem Zp_same_sign (hL : Even L) (x y : Site L) (h : sign x = sign y) : Zp [x, y] = 0 := by
  unfold Zp
  by_cases hn : [x, y].Nodup
  · rw [ite_eq_left hn]
    have hxy : x ≠ y := by
      intro hxy
      subst hxy
      simp at hn
    rw [Nat.cast_eq_zero, Finset.card_eq_zero, Finset.filter_eq_empty_iff]
    intro M _ hM
    have h1 := sy_sum_sign_cnt hL M
    have h2 : ∀ z : Site L, sign z * (cnt M z : ℝ) =
        sign z - (if z = x then sign z else 0) - (if z = y then sign z else 0) := by
      intro z
      rw [hM z]
      by_cases hzx : z = x
      · subst hzx
        simp [hxy]
      · by_cases hzy : z = y
        · subst hzy
          simp [hzx]
        · simp [hzx, hzy]
    simp only [h2, Finset.sum_sub_distrib, sy_sum_sign hL, Finset.sum_ite_eq', Finset.mem_univ,
      ite_true] at h1
    rw [← h] at h1
    have := sy_sign_ne_zero x
    apply this
    linarith
  · rw [ite_eq_right hn]

/-! ### edge occupation -/

/-- number of covers containing a given edge -/
noncomputable def sy_occ (x : Site L) (i : Fin 3) : ℝ :=
  ∑ M ∈ cov L, (if (x, i) ∈ M then (1 : ℝ) else 0)

theorem sy_occ_tr (a x : Site L) (i : Fin 3) : sy_occ (x + a) i = sy_occ x i := by
  unfold sy_occ
  rw [sy_sum_cov (sy_tr a)]
  refine Finset.sum_congr rfl fun M _ => ?_
  have h1 : ((x + a, i) : Edge L) ∈ M.map (sy_tr a).e.toEmbedding ↔ (x, i) ∈ M :=
    sy_mem_map _ _ rfl
  simp only [h1]

theorem sy_occ_pe (σ : Equiv.Perm (Fin 3)) (x : Site L) (i : Fin 3) :
    sy_occ (x ∘ σ) (σ.symm i) = sy_occ x i := by
  unfold sy_occ
  rw [sy_sum_cov (sy_pe σ)]
  refine Finset.sum_congr rfl fun M _ => ?_
  have h1 : ((x ∘ σ, σ.symm i) : Edge L) ∈ M.map (sy_pe σ).e.toEmbedding ↔ (x, i) ∈ M :=
    sy_mem_map _ _ rfl
  simp only [h1]

theorem sy_occ_const (x : Site L) (i : Fin 3) : sy_occ x i = sy_occ (0 : Site L) 0 := by
  have h1 : sy_occ x i = sy_occ (0 : Site L) i := by
    have := sy_occ_tr x 0 i
    rwa [zero_add] at this
  have h2 := sy_occ_pe (Equiv.swap 0 i) (0 : Site L) i
  have h3 : (0 : Site L) ∘ (Equiv.swap 0 i) = 0 := rfl
  rw [h3, Equiv.symm_swap, Equiv.swap_apply_right] at h2
  rw [h1, h2]

theorem sy_occ_sum (x : Site L) :
    ∑ i : Fin 3, (sy_occ x i + sy_occ (x - unit i) i) = Zc L := by
  unfold sy_occ Zc
  simp only [← Finset.sum_add_distrib]
  rw [Finset.sum_comm, Finset.card_eq_sum_ones, Nat.cast_sum]
  refine Finset.sum_congr rfl fun M hM => ?_
  have h := (sy_mem_cov.1 hM) x
  rw [sy_cnt_eq] at h
  rw [← h]
  push_cast
  rfl

/-- each edge is occupied with probability 1/6 -/
theorem occ_sixth (hL : Even L) (x : Site L) (i : Fin 3) :
    ∑ M ∈ cov L, (if (x, i) ∈ M then (1 : ℝ) else 0) = Zc L / 6 := by
  have _ := hL
  change sy_occ x i = _
  have h := sy_occ_sum (0 : Site L)
  have h2 : ∀ (y : Site L) (j : Fin 3), sy_occ y j = sy_occ x i := by
    intro y j
    rw [sy_occ_const y j, sy_occ_const x i]
  simp only [h2, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at h
  push_cast at h
  linarith

/-! ### nearest neighbour monomers -/

theorem sy_ne_add_unit (hL : Even L) (x : Site L) (i : Fin 3) : x ≠ x + unit i := by
  intro h
  have h1 := sy_sign_add_unit hL x i
  rw [← h] at h1
  have := sy_sign_ne_zero x
  apply this
  linarith

/-- effect of one more edge on the counts -/
theorem sy_cnt_insert {L : ℕ} (M : Finset (Edge L)) (x y : Site L) (i : Fin 3)
    (h : (x, i) ∉ M) :
    cnt (insert (x, i) M) y =
      cnt M y + ((if y = x then 1 else 0) + (if y = x + unit i then 1 else 0)) := by
  rw [sy_cnt_eq, sy_cnt_eq]
  have h1 : ∀ z : Site L, ∀ j : Fin 3, (if (z, j) ∈ insert (x, i) M then 1 else 0) =
      (if (z, j) ∈ M then 1 else 0) + (if j = i then (if z = x then 1 else 0) else 0) := by
    intro z j
    by_cases hzj : ((z, j) : Edge L) = (x, i)
    · rw [hzj]
      obtain ⟨rfl, rfl⟩ := Prod.mk.inj hzj
      simp [h]
    · have h2 : ¬ (j = i ∧ z = x) := by
        rintro ⟨rfl, rfl⟩
        exact hzj rfl
      by_cases hj : j = i
      · have hz : z ≠ x := fun hz => h2 ⟨hj, hz⟩
        simp [Finset.mem_insert, hz]
      · simp [Finset.mem_insert, hj]
  simp only [h1]
  have h3 : ∀ j : Fin 3,
      ((if (y, j) ∈ M then 1 else 0) + (if j = i then (if y = x then 1 else 0) else 0) +
        ((if (y - unit j, j) ∈ M then 1 else 0) +
          (if j = i then (if y - unit j = x then 1 else 0) else 0))) =
      ((if (y, j) ∈ M then 1 else 0) + (if (y - unit j, j) ∈ M then 1 else 0)) +
        (if j = i then ((if y = x then 1 else 0) + (if y - unit j = x then 1 else 0)) else 0) := by
    intro j
    split_ifs <;> rfl
  rw [Finset.sum_congr rfl fun j _ => h3 j, Finset.sum_add_distrib, Finset.sum_ite_eq']
  simp only [Finset.mem_univ, ite_true, sub_eq_iff_eq_add]

/-- nearest neighbour monomer pair -/
theorem Zp_nn (hL : Even L) (x : Site L) (i : Fin 3) : Zp [x, x + unit i] = Zc L / 6 := by
  have hne := sy_ne_add_unit hL x i
  rw [← occ_sixth hL x i]
  unfold Zp
  rw [ite_eq_left (by simp [hne]), Finset.sum_boole]
  congr 1
  have key : ∀ y : Site L, (if y ∈ [x, x + unit i] then 0 else 1) +
      ((if y = x then 1 else 0) + (if y = x + unit i then 1 else 0)) = 1 := by
    intro y
    by_cases h1 : y = x
    · subst h1
      simp [hne]
    · by_cases h2 : y = x + unit i
      · have h3 : y ∈ [x, x + unit i] := by
          rw [h2]
          exact List.mem_cons_of_mem _ (List.mem_singleton.2 rfl)
        rw [ite_eq_left h3, ite_eq_right h1, ite_eq_left h2]
      · simp [h1, h2]
  refine Finset.card_nbij' (fun M => insert (x, i) M) (fun M => M.erase (x, i)) ?_ ?_ ?_ ?_
  · intro M hM
    have hM' : ∀ y, cnt M y = if y ∈ [x, x + unit i] then 0 else 1 := by
      simpa using hM
    have hx : ((x, i) : Edge L) ∉ M := by
      intro hx
      have h0 := hM' x
      rw [ite_eq_left (by simp), sy_cnt_eq] at h0
      have h1 := (Finset.sum_eq_zero_iff.1 h0) i (Finset.mem_univ i)
      simp [hx] at h1
    simp only [Finset.coe_filter, Set.mem_ofPred_eq, Finset.mem_insert_self, and_true]
    rw [sy_mem_cov]
    intro y
    rw [sy_cnt_insert M x y i hx, hM' y, key y]
  · intro M hM
    have hM' : M ∈ cov L ∧ (x, i) ∈ M := by
      simpa using hM
    obtain ⟨hc, hx⟩ := hM'
    rw [sy_mem_cov] at hc
    simp only [Finset.coe_filter, Finset.mem_univ, true_and, Set.mem_ofPred_eq]
    intro y
    have h1 := sy_cnt_insert (M.erase (x, i)) x y i (Finset.notMem_erase _ _)
    rw [Finset.insert_erase hx, hc y] at h1
    have h2 := key y
    omega
  · intro M hM
    have hM' : ∀ y, cnt M y = if y ∈ [x, x + unit i] then 0 else 1 := by
      simpa using hM
    have hx : ((x, i) : Edge L) ∉ M := by
      intro hx
      have h0 := hM' x
      rw [ite_eq_left (by simp), sy_cnt_eq] at h0
      have h1 := (Finset.sum_eq_zero_iff.1 h0) i (Finset.mem_univ i)
      simp [hx] at h1
    exact Finset.erase_insert hx
  · intro M hM
    have hM' : M ∈ cov L ∧ (x, i) ∈ M := by
      simpa using hM
    exact Finset.insert_erase hM'.2

theorem sy_p_eq_one_iff {L : ℕ} (a : ZMod L) : sy_p a = 1 ↔ Even a.val := by
  unfold sy_p
  exact neg_one_pow_eq_one_iff_even (by norm_num)

theorem sy_p_cases {L : ℕ} (a : ZMod L) : sy_p a = 1 ∨ sy_p a = -1 := by
  unfold sy_p
  exact neg_one_pow_eq_or ℝ _

theorem one_le_Zc (hL : Even L) : 1 ≤ Zc L := by
  have hmem : (Finset.univ.filter (fun e : Edge L => e.2 = 0 ∧ sy_p (e.1 0) = 1)) ∈ cov L := by
    rw [sy_mem_cov]
    intro x
    rw [sy_cnt_eq, Finset.sum_eq_single 0]
    · have h1 : sy_p ((x - unit 0 : Site L) 0) = - sy_p (x 0) := by
        have h2 : sy_p (x 0) = sy_p ((x - unit 0 : Site L) 0) * sy_p (1 : ZMod L) := by
          rw [← sy_p_add hL]
          simp [unit]
        rw [h2, sy_p_one hL]
        ring
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, h1]
      rcases sy_p_cases (x 0) with h | h <;> rw [h] <;> norm_num
    · intro j _ hj
      simp [hj]
    · intro h
      exact absurd (Finset.mem_univ _) h
  unfold Zc
  have : 1 ≤ (cov L).card := Finset.card_pos.2 ⟨_, hmem⟩
  exact_mod_cast this

/-! ### plane waves -/

theorem sy_pw_add (k x y : Site L) : pw k (x + y) = pw k x * pw k y := by
  unfold pw
  rw [← AddChar.map_add_eq_mul, ← Finset.sum_add_distrib]
  simp only [Pi.add_apply, mul_add]

theorem sy_pw_unit (k : Site L) (i : Fin 3) : pw k (unit i) = ZMod.stdAddChar (k i) := by
  unfold pw
  rw [Finset.sum_eq_single i]
  · simp [unit]
  · intro j _ hj
    simp [unit, hj]
  · intro h
    exact absurd (Finset.mem_univ i) h

theorem sy_norm_char (a : ZMod L) : ‖(ZMod.stdAddChar a : ℂ)‖ = 1 := by
  rw [ZMod.stdAddChar_apply]
  exact Circle.norm_coe _

theorem sy_conj_pw (k x : Site L) : (starRingEnd ℂ) (pw k x) = pw (-k) x := by
  unfold pw
  rw [← Complex.inv_eq_conj (sy_norm_char _), ← AddChar.map_neg_eq_inv]
  congr 1
  simp [Finset.sum_neg_distrib]

theorem sy_pw_mul (k k' x : Site L) : pw k x * pw k' x = pw (k + k') x := by
  unfold pw
  rw [← AddChar.map_add_eq_mul, ← Finset.sum_add_distrib]
  simp only [Pi.add_apply, add_mul]

/-- orthogonality of plane waves -/
theorem sy_sum_pw (k : Site L) :
    ∑ a : Site L, pw k a = if k = 0 then (L : ℂ) ^ 3 else 0 := by
  have h1 : ∀ a : Site L, pw k a = ∏ i, (ZMod.stdAddChar (k i * a i) : ℂ) := by
    intro a
    unfold pw
    rw [Fin.sum_univ_three, Fin.prod_univ_three, AddChar.map_add_eq_mul, AddChar.map_add_eq_mul]
  have h2 : ∑ a : Site L, pw k a = ∏ i, ∑ b : ZMod L, (ZMod.stdAddChar (k i * b) : ℂ) := by
    simp only [h1]
    rw [Finset.prod_univ_sum, Fintype.piFinset_univ]
  have h3 : ∀ c : ZMod L, ∑ b : ZMod L, (ZMod.stdAddChar (c * b) : ℂ) =
      if c = 0 then (L : ℂ) else 0 := by
    intro c
    have h := AddChar.sum_mulShift (R' := ℂ) c (ZMod.isPrimitive_stdAddChar L)
    rw [ZMod.card] at h
    have h' : ∑ b : ZMod L, (ZMod.stdAddChar (c * b) : ℂ) =
        ∑ b : ZMod L, (ZMod.stdAddChar (b * c) : ℂ) :=
      Finset.sum_congr rfl fun b _ => by rw [mul_comm]
    rw [h', h]
    split_ifs <;> simp
  rw [h2]
  simp only [h3]
  by_cases hk : k = 0
  · subst hk
    simp
  · rw [ite_eq_right hk]
    obtain ⟨i, hi⟩ := Function.ne_iff.1 hk
    refine Finset.prod_eq_zero (Finset.mem_univ i) ?_
    exact ite_eq_right hi

/-- Parseval -/
theorem sy_parseval (v : Site L → ℂ) :
    ∑ a : Site L, ‖∑ k, pw k a * v k‖ ^ 2 = (L : ℝ) ^ 3 * ∑ k, ‖v k‖ ^ 2 := by
  have hc : ((∑ a : Site L, ‖∑ k, pw k a * v k‖ ^ 2 : ℝ) : ℂ) =
      (((L : ℝ) ^ 3 * ∑ k, ‖v k‖ ^ 2 : ℝ) : ℂ) := by
    push_cast
    simp only [← Complex.mul_conj']
    calc ∑ a : Site L, (∑ k, pw k a * v k) * (starRingEnd ℂ) (∑ k, pw k a * v k)
        = ∑ a : Site L, ∑ k, ∑ k', (v k * (starRingEnd ℂ) (v k')) * pw (k - k') a := by
          refine Finset.sum_congr rfl fun a _ => ?_
          rw [map_sum, Finset.sum_mul_sum]
          refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun k' _ => ?_
          rw [map_mul, sy_conj_pw, sub_eq_add_neg, ← sy_pw_mul]
          ring
      _ = ∑ k, ∑ k', (v k * (starRingEnd ℂ) (v k')) * ∑ a : Site L, pw (k - k') a := by
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun k' _ => ?_
          rw [Finset.mul_sum]
      _ = ∑ k, (v k * (starRingEnd ℂ) (v k)) * (L : ℂ) ^ 3 := by
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [Finset.sum_eq_single k]
          · rw [sub_self, sy_sum_pw, ite_eq_left rfl]
          · intro k' _ hk'
            rw [sy_sum_pw, ite_eq_right (sub_ne_zero.2 hk'.symm), mul_zero]
          · intro h
            exact absurd (Finset.mem_univ k) h
      _ = (L : ℂ) ^ 3 * ∑ k, v k * (starRingEnd ℂ) (v k) := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun k _ => ?_
          ring
  exact_mod_cast hc

/-! ## the field in Fourier space -/

theorem sy_field_tr (hL : Even L) (a : Site L) (M : Finset (Edge L)) (x : Site L) (i : Fin 3) :
    field (M.map (sy_tr a).e.toEmbedding) (x + a) i = sign a * field M x i := by
  unfold field
  have h1 : ((x + a, i) : Edge L) ∈ M.map (sy_tr a).e.toEmbedding ↔ (x, i) ∈ M :=
    sy_mem_map _ _ rfl
  simp only [h1, sy_sign_add hL]
  ring

theorem sy_Bh_tr (hL : Even L) (a : Site L) (M : Finset (Edge L)) (k : Site L) (i : Fin 3) :
    Bh (M.map (sy_tr a).e.toEmbedding) k i = (sign a : ℂ) * (pw k a * Bh M k i) := by
  unfold Bh
  rw [← Equiv.sum_comp (Equiv.addRight a), Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [Equiv.coe_addRight, sy_field_tr hL, sy_pw_add]
  push_cast
  ring

theorem sy_norm_sign {L : ℕ} (x : Site L) : ‖(sign x : ℂ)‖ = 1 := by
  unfold sign
  simp

/-- translation invariance: different momenta are orthogonal -/
theorem sum_cov_orth (hL : Even L) (c : Site L → Fin 3 → ℂ) :
    ∑ M ∈ cov L, ‖∑ k, ∑ i, c k i * Bh M k i‖ ^ 2 = ∑ k, ∑ M ∈ cov L, ‖∑ i, c k i * Bh M k i‖ ^ 2 := by
  have h1 : ∀ a : Site L, ∑ M ∈ cov L, ‖∑ k, ∑ i, c k i * Bh M k i‖ ^ 2 =
      ∑ M ∈ cov L, ‖∑ k, pw k a * ∑ i, c k i * Bh M k i‖ ^ 2 := by
    intro a
    rw [sy_sum_cov (sy_tr a)]
    refine Finset.sum_congr rfl fun M _ => ?_
    have h2 : ∑ k, ∑ i, c k i * Bh (M.map (sy_tr a).e.toEmbedding) k i =
        (sign a : ℂ) * ∑ k, pw k a * ∑ i, c k i * Bh M k i := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [Finset.mul_sum, Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [sy_Bh_tr hL]
      ring
    rw [h2, norm_mul, sy_norm_sign, one_mul]
  have hpos : (0 : ℝ) < (L : ℝ) ^ 3 := by
    have : (0 : ℝ) < L := Nat.cast_pos.2 (Nat.pos_of_ne_zero (NeZero.ne L))
    positivity
  have h3 : (L : ℝ) ^ 3 * ∑ M ∈ cov L, ‖∑ k, ∑ i, c k i * Bh M k i‖ ^ 2 =
      (L : ℝ) ^ 3 * ∑ k, ∑ M ∈ cov L, ‖∑ i, c k i * Bh M k i‖ ^ 2 := by
    calc (L : ℝ) ^ 3 * ∑ M ∈ cov L, ‖∑ k, ∑ i, c k i * Bh M k i‖ ^ 2
        = ∑ _a : Site L, ∑ M ∈ cov L, ‖∑ k, ∑ i, c k i * Bh M k i‖ ^ 2 := by
          rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
          congr 1
          simp [ZMod.card]
      _ = ∑ a : Site L, ∑ M ∈ cov L, ‖∑ k, pw k a * ∑ i, c k i * Bh M k i‖ ^ 2 :=
          Finset.sum_congr rfl fun a _ => h1 a
      _ = ∑ M ∈ cov L, (L : ℝ) ^ 3 * ∑ k, ‖∑ i, c k i * Bh M k i‖ ^ 2 := by
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun M _ => ?_
          exact sy_parseval (fun k => ∑ i, c k i * Bh M k i)
      _ = (L : ℝ) ^ 3 * ∑ k, ∑ M ∈ cov L, ‖∑ i, c k i * Bh M k i‖ ^ 2 := by
          rw [← Finset.mul_sum, Finset.sum_comm]
  exact mul_left_cancel₀ hpos.ne' h3

theorem sy_gauss (hL : Even L) {M : Finset (Edge L)} (hM : M ∈ cov L) (x : Site L) :
    ∑ i, (field M x i - field M (x - unit i) i) = 0 := by
  have h := (sy_mem_cov.1 hM) x
  rw [sy_cnt_eq] at h
  have h' : ∑ i : Fin 3, ((if (x, i) ∈ M then (1 : ℝ) else 0) +
      (if (x - unit i, i) ∈ M then (1 : ℝ) else 0)) = 1 := by
    exact_mod_cast h
  have h2 : ∀ i : Fin 3, field M x i - field M (x - unit i) i =
      sign x * (((if (x, i) ∈ M then (1 : ℝ) else 0) +
      (if (x - unit i, i) ∈ M then (1 : ℝ) else 0)) - 1 / 3) := by
    intro i
    unfold field
    rw [sy_sign_sub_unit hL]
    ring
  simp only [h2]
  rw [← Finset.mul_sum, Finset.sum_sub_distrib, h']
  simp

theorem gauss_Bh (hL : Even L) {M : Finset (Edge L)} (hM : M ∈ cov L) (k : Site L) :
    ∑ i, (1 - ZMod.stdAddChar (k i)) * Bh M k i = 0 := by
  have h1 : ∀ i : Fin 3, ZMod.stdAddChar (k i) * Bh M k i =
      ∑ x : Site L, pw k x * (field M (x - unit i) i : ℂ) := by
    intro i
    rw [← Equiv.sum_comp (Equiv.addRight (unit i : Site L))]
    unfold Bh
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Equiv.coe_addRight, add_sub_cancel_right, sy_pw_add, sy_pw_unit]
    ring
  calc ∑ i, (1 - ZMod.stdAddChar (k i)) * Bh M k i
      = ∑ i, ∑ x : Site L, pw k x * ((field M x i - field M (x - unit i) i : ℝ) : ℂ) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [sub_mul, one_mul, h1]
        unfold Bh
        rw [← Finset.sum_sub_distrib]
        refine Finset.sum_congr rfl fun x _ => ?_
        push_cast
        ring
    _ = ∑ x : Site L, pw k x * ((∑ i, (field M x i - field M (x - unit i) i) : ℝ) : ℂ) := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun x _ => ?_
        rw [Complex.ofReal_sum, Finset.mul_sum]
    _ = 0 := by
        refine Finset.sum_eq_zero fun x _ => ?_
        rw [sy_gauss hL hM, Complex.ofReal_zero, mul_zero]

theorem sy_field_pe {L : ℕ} (σ : Equiv.Perm (Fin 3)) (M : Finset (Edge L)) (x : Site L) (i : Fin 3) :
    field (M.map (sy_pe σ).e.toEmbedding) (x ∘ σ) (σ.symm i) = field M x i := by
  unfold field
  have h1 : ((x ∘ σ, σ.symm i) : Edge L) ∈ M.map (sy_pe σ).e.toEmbedding ↔ (x, i) ∈ M :=
    sy_mem_map _ _ rfl
  simp only [h1, sy_sign_perm]

theorem sy_pw_perm (σ : Equiv.Perm (Fin 3)) (k x : Site L) : pw (k ∘ σ) (x ∘ σ) = pw k x := by
  unfold pw
  congr 1
  exact Equiv.sum_comp σ (fun i => k i * x i)

theorem sum_cov_perm (hL : Even L) (σ : Equiv.Perm (Fin 3)) (F : (Site L → Fin 3 → ℂ) → ℝ) :
    ∑ M ∈ cov L, F (Bh M) = ∑ M ∈ cov L, F (fun k i => Bh M (k ∘ σ) (σ.symm i)) := by
  have _ := hL
  symm
  rw [sy_sum_cov (sy_pe σ)]
  refine Finset.sum_congr rfl fun M _ => ?_
  congr 1
  funext k i
  unfold Bh
  rw [← Equiv.sum_comp (sy_ps σ)]
  refine Finset.sum_congr rfl fun x _ => ?_
  change pw (k ∘ σ) (x ∘ σ) * ((field (M.map (sy_pe σ).e.toEmbedding) (x ∘ σ) (σ.symm i) : ℝ) : ℂ) = _
  rw [sy_field_pe, sy_pw_perm]

theorem sy_field_re_ne (hL : Even L) (M : Finset (Edge L)) (x : Site L) (i j : Fin 3)
    (hj : j ≠ i) :
    field (M.map (sy_re i).e.toEmbedding) (sy_R i x) j = field M x j := by
  unfold field
  have h1 : ((sy_R i x, j) : Edge L) ∈ M.map (sy_re i).e.toEmbedding ↔ (x, j) ∈ M := by
    refine sy_mem_map _ _ ?_
    change sy_Re i (x, j) = _
    simp [sy_Re, hj]
  simp only [h1, sy_sign_R hL]

theorem sy_field_re_eq (hL : Even L) (M : Finset (Edge L)) (x : Site L) (i : Fin 3) :
    field (M.map (sy_re i).e.toEmbedding) (sy_R i x - unit i) i = - field M x i := by
  unfold field
  have h1 : ((sy_R i x - unit i, i) : Edge L) ∈ M.map (sy_re i).e.toEmbedding ↔ (x, i) ∈ M := by
    refine sy_mem_map _ _ ?_
    change sy_Re i (x, i) = _
    simp [sy_Re]
  simp only [h1, sy_sign_sub_unit hL, sy_sign_R hL]
  ring

theorem sy_pw_R (k x : Site L) (i : Fin 3) (hk : k i = 0) : pw k (sy_R i x) = pw k x := by
  unfold pw
  congr 1
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [sy_R_apply]
  split_ifs with h
  · rw [h, hk]
    ring
  · rfl

theorem sy_pw_R_sub (k x : Site L) (i : Fin 3) (hk : k i = 0) :
    pw k (sy_R i x - unit i) = pw k x := by
  have h1 : pw k (unit i) = 1 := by
    rw [sy_pw_unit, hk, AddChar.map_zero_eq_one]
  have h2 := sy_pw_add k (sy_R i x - unit i) (unit i)
  rw [sub_add_cancel, h1, mul_one, sy_pw_R k x i hk] at h2
  exact h2.symm

theorem sy_sum_R (i : Fin 3) (f : Site L → ℂ) : ∑ x, f (sy_R i x) = ∑ x, f x :=
  Equiv.sum_comp (Function.Involutive.toPerm (sy_R i) (sy_R_R i)) f

theorem sy_sum_R_sub (i : Fin 3) (f : Site L → ℂ) : ∑ x, f (sy_R i x - unit i) = ∑ x, f x := by
  rw [sy_sum_R i (fun x => f (x - unit i))]
  exact Equiv.sum_comp (Equiv.subRight (unit i : Site L)) f

theorem sy_Bh_re_eq (hL : Even L) (M : Finset (Edge L)) (k : Site L) (i : Fin 3) (hk : k i = 0) :
    Bh (M.map (sy_re i).e.toEmbedding) k i = -Bh M k i := by
  unfold Bh
  rw [← sy_sum_R_sub i, ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [sy_field_re_eq hL, sy_pw_R_sub k x i hk, Complex.ofReal_neg, mul_neg]

theorem sy_Bh_re_ne (hL : Even L) (M : Finset (Edge L)) (k : Site L) (i j : Fin 3) (hj : j ≠ i)
    (hk : k i = 0) :
    Bh (M.map (sy_re i).e.toEmbedding) k j = Bh M k j := by
  unfold Bh
  rw [← sy_sum_R i]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [sy_field_re_ne hL M x i j hj, sy_pw_R k x i hk]

theorem sum_cov_reflect (hL : Even L) (k : Site L) (hk : k 0 = 0) (F : (Fin 3 → ℂ) → ℝ) :
    ∑ M ∈ cov L, F (Bh M k) = ∑ M ∈ cov L, F (fun i => if i = 0 then -Bh M k i else Bh M k i) := by
  rw [sy_sum_cov (sy_re 0)]
  refine Finset.sum_congr rfl fun M _ => ?_
  refine congrArg F ?_
  funext i
  by_cases hi : i = 0
  · rw [ite_eq_left hi, hi]
    exact sy_Bh_re_eq hL M k 0 hk
  · rw [ite_eq_right hi]
    exact sy_Bh_re_ne hL M k 0 i hi hk

end D3

end

/-! ### part GD -/
section

open Finset Matrix Dimer3D Classical

namespace D3

/-! ## abstract steps -/

/-- alternating trace inequality for cyclic products over the layers -/
theorem gd_holder {L : ℕ} [NeZero L] (hL : Even L) {n : Type*} [Fintype n] [DecidableEq n]
    (M : ZMod L → Matrix n n ℂ) :
    ∃ j, ‖trace (cyc (fun t : ZMod L => if Even t.val then M t else (M t)ᴴ))‖ ≤
      ‖trace (cyc (fun t : ZMod L => if Even t.val then M j else (M j)ᴴ))‖ := by
  obtain ⟨m, hm⟩ := hL
  have hm' : L = 2 * m := by omega
  have hm0 : 0 < m := by
    have := NeZero.ne L
    omega
  obtain ⟨j, hj⟩ := trace_holder_max m hm0 M (fun t => (t : ZMod L))
  refine ⟨j, ?_⟩
  rw [← hm'] at hj
  have e1 : cyc (fun t : ZMod L => if Even t.val then M t else (M t)ᴴ) =
      ((List.range L).map (fun t : ℕ => if Even t then M (t : ZMod L) else (M (t : ZMod L))ᴴ)).prod := by
    unfold cyc
    congr 1
    apply List.map_congr_left
    intro t ht
    have h1 : ((t : ZMod L)).val = t := ZMod.val_natCast_of_lt (List.mem_range.1 ht)
    simp only [h1]
  have e2 : cyc (fun t : ZMod L => if Even t.val then M j else (M j)ᴴ) =
      ((List.range L).map (fun t : ℕ => if Even t then M j else (M j)ᴴ)).prod := by
    unfold cyc
    congr 1
    apply List.map_congr_left
    intro t ht
    have h1 : ((t : ZMod L)).val = t := ZMod.val_natCast_of_lt (List.mem_range.1 ht)
    simp only [h1]
  rw [e1, e2]
  exact hj

/-- three-direction step -/
theorem gd_chess3 {L : ℕ} {J : Type*} (F : (Site L → J) → ℝ)
    (h1 : ∀ ψ, ∃ t, F ψ ≤ F (fun x => ψ (Function.update x 0 t)))
    (h2 : ∀ (σ : Equiv.Perm (Fin 3)) ψ, F (fun x => ψ (x ∘ σ)) = F ψ) (ψ : Site L → J) :
    ∃ x0, F ψ ≤ F (fun _ => ψ x0) := by
  obtain ⟨t0, a0⟩ := h1 ψ
  rw [← h2 (Equiv.swap 0 1) (fun x => ψ (Function.update x 0 t0))] at a0
  obtain ⟨t1, a1⟩ := h1 (fun x => ψ (Function.update (x ∘ (Equiv.swap (0 : Fin 3) 1)) 0 t0))
  rw [← h2 (Equiv.swap 0 2) (fun x => ψ (Function.update
    ((Function.update x 0 t1) ∘ (Equiv.swap (0 : Fin 3) 1)) 0 t0))] at a1
  obtain ⟨t2, a2⟩ := h1 (fun x => ψ (Function.update
    ((Function.update (x ∘ (Equiv.swap (0 : Fin 3) 2)) 0 t1) ∘ (Equiv.swap (0 : Fin 3) 1)) 0 t0))
  refine ⟨![t0, t1, t2], (a0.trans (a1.trans a2)).trans (le_of_eq ?_)⟩
  congr 1
  funext x
  congr 1
  funext i
  fin_cases i
  · simp
  · simp
  · simp [Equiv.swap_apply_of_ne_of_ne]

/-! ## elementary facts on sites -/

theorem gd_st_surj {L : ℕ} (x : Site L) : x = st (x 0) (fun j => x (Fin.succ j)) := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · rfl
  · rfl

theorem gd_update_st {L : ℕ} (t s : ZMod L) (p : Pl L) : Function.update (st t p) 0 s = st s p := by
  unfold st
  exact Fin.update_cons_zero _ _ _

/-- sum over sites = sum over layers and plane sites -/
theorem gd_sum_site {L : ℕ} [NeZero L] {R : Type*} [AddCommMonoid R] (g : Site L → R) :
    ∑ x : Site L, g x = ∑ t : ZMod L, ∑ p : Pl L, g (st t p) := by
  rw [← Fintype.sum_prod_type' (fun (t : ZMod L) (p : Pl L) => g (st t p))]
  symm
  exact Fintype.sum_equiv (Fin.consEquiv (fun _ : Fin 3 => ZMod L)) _ _ (fun _ => rfl)

/-! ## monomer correlations -/

/-- site function of the model with monomers exactly at `X` -/
noncomputable def gd_G {L : ℕ} (X : Site L → Bool) (x : Site L) (K : ℕ) : ℂ :=
  if K = (if X x = true then 0 else 1) then 1 else 0

/-- number of configurations with monomers exactly at `X` -/
noncomputable def gd_N {L : ℕ} [NeZero L] (X : Site L → Bool) : ℝ :=
  Zp ((Finset.univ.filter (fun x => X x = true)).toList)

theorem gd_Zp_nodup {L : ℕ} [NeZero L] (l : List (Site L)) (h : l.Nodup) :
    Zp l = ((Finset.univ.filter
      (fun M : Finset (Edge L) => ∀ x, cnt M x = if x ∈ l then 0 else 1)).card : ℝ) := by
  unfold Zp
  rw [ite_eq_left h]

theorem gd_N_eq {L : ℕ} [NeZero L] (X : Site L → Bool) :
    gd_N X = ((Finset.univ.filter
      (fun M : Finset (Edge L) => ∀ x, cnt M x = if X x = true then 0 else 1)).card : ℝ) := by
  unfold gd_N
  rw [gd_Zp_nodup _ (Finset.nodup_toList _)]
  congr 2
  ext M
  simp

theorem gd_N_nonneg {L : ℕ} [NeZero L] (X : Site L → Bool) : 0 ≤ gd_N X := by
  rw [gd_N_eq]
  positivity

theorem gd_N_ZG {L : ℕ} [NeZero L] (X : Site L → Bool) : (gd_N X : ℂ) = ZG (gd_G X) := by
  rw [gd_N_eq]
  unfold ZG gd_G
  rw [Finset.card_filter]
  push_cast
  refine Finset.sum_congr rfl fun M _ => ?_
  rw [Finset.prod_ite_zero]
  simp only [Finset.mem_univ, forall_const, Finset.prod_const_one]
  split_ifs <;> simp

/-- layer matrices with real entries are Hermitian -/
theorem gd_WG_herm {L : ℕ} [NeZero L] (G : Pl L → ℕ → ℂ)
    (hG : ∀ p K, starRingEnd ℂ (G p K) = G p K) : (WG G)ᴴ = WG G := by
  ext S S'
  rw [conjTranspose_apply]
  unfold WG
  simp only [← starRingEnd_apply, map_sum, map_prod, hG]
  refine Finset.sum_congr rfl fun E _ => Finset.prod_congr rfl fun p _ => ?_
  rw [Nat.add_comm (S' p).toNat]

theorem gd_G_real {L : ℕ} (X : Site L → Bool) (x : Site L) (K : ℕ) :
    starRingEnd ℂ (gd_G X x K) = gd_G X x K := by
  unfold gd_G
  split_ifs <;> simp

theorem gd_N_layer {L : ℕ} [NeZero L] (hL : Even L) (X : Site L → Bool) :
    ∃ t, gd_N X ≤ gd_N (fun x => X (Function.update x 0 t)) := by
  have key : ∀ Y : Site L → Bool, gd_N Y =
      ‖trace (cyc (fun t : ZMod L => if Even t.val then WG (fun p => gd_G Y (st t p))
        else (WG (fun p => gd_G Y (st t p)))ᴴ))‖ := by
    intro Y
    have h1 : (fun t : ZMod L => if Even t.val then WG (fun p => gd_G Y (st t p))
        else (WG (fun p => gd_G Y (st t p)))ᴴ) = fun t => WG (fun p => gd_G Y (st t p)) := by
      funext t
      rw [gd_WG_herm _ (fun p K => gd_G_real Y _ K), ite_self]
    rw [h1, ← ZG_eq, ← gd_N_ZG, Complex.norm_real, Real.norm_of_nonneg (gd_N_nonneg Y)]
  obtain ⟨j, hj⟩ := gd_holder hL (fun t : ZMod L => WG (fun p => gd_G X (st t p)))
  refine ⟨j, ?_⟩
  rw [key X, key]
  refine hj.trans (le_of_eq ?_)
  congr 3
  funext t
  have h2 : (fun p : Pl L => gd_G (fun x => X (Function.update x 0 j)) (st t p)) =
      fun p => gd_G X (st j p) := by
    funext p K
    unfold gd_G
    simp only [gd_update_st]
  rw [h2]

theorem gd_N_perm {L : ℕ} [NeZero L] (σ : Equiv.Perm (Fin 3)) (X : Site L → Bool) :
    gd_N (fun x => X (x ∘ σ)) = gd_N X := by
  unfold gd_N
  rw [← Zp_perm σ ((Finset.univ.filter (fun x => X (x ∘ σ) = true)).toList)]
  apply Zp_list_perm
  have hinj : Function.Injective (fun x : Site L => x ∘ σ) := by
    intro x y h
    funext i
    have := congrFun h (σ.symm i)
    simpa using this
  apply (List.perm_ext_iff_of_nodup ((Finset.nodup_toList _).map hinj) (Finset.nodup_toList _)).2
  intro y
  simp only [List.mem_map, Finset.mem_toList, Finset.mem_filter, Finset.mem_univ, true_and]
  constructor
  · rintro ⟨x, hx, rfl⟩
    exact hx
  · intro hy
    refine ⟨y ∘ σ.symm, ?_, ?_⟩
    · have : (y ∘ σ.symm) ∘ σ = y := by
        funext i; simp
      rw [this]; exact hy
    · funext i; simp

theorem gd_N_false {L : ℕ} [NeZero L] : gd_N (fun _ : Site L => false) = Zc L := by
  rw [gd_N_eq]
  unfold Zc
  congr 2
  ext M
  rw [mem_cov]
  simp

theorem gd_N_true {L : ℕ} [NeZero L] : gd_N (fun _ : Site L => true) ≤ 1 := by
  rw [gd_N_eq]
  have h : (Finset.univ.filter
      (fun M : Finset (Edge L) => ∀ x, cnt M x = if (true = true) then 0 else 1)) ⊆ {∅} := by
    intro M hM
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, ite_true] at hM
    rw [Finset.mem_singleton, Finset.eq_empty_iff_forall_notMem]
    rintro ⟨x, i⟩ hx
    have h1 := hM x
    unfold cnt at h1
    have h2 : (Finset.univ.filter (fun i : Fin 3 => (x, i) ∈ M)).card = 0 := by omega
    rw [Finset.card_eq_zero] at h2
    have h3 : i ∈ (Finset.univ.filter (fun i : Fin 3 => (x, i) ∈ M)) := by
      simp [hx]
    rw [h2] at h3
    simp at h3
  have h2 := Finset.card_le_card h
  rw [Finset.card_singleton] at h2
  exact_mod_cast h2

theorem gd_N_le {L : ℕ} [NeZero L] (hL : Even L) (X : Site L → Bool) : gd_N X ≤ Zc L := by
  obtain ⟨x0, h⟩ := gd_chess3 (gd_N (L := L)) (gd_N_layer hL) (fun σ X => gd_N_perm σ X) X
  refine h.trans ?_
  cases X x0
  · rw [gd_N_false]
  · exact gd_N_true.trans (one_le_Zc hL)

/-- monomer correlations are at most the number of covers -/
theorem Zp_le {L : ℕ} [NeZero L] (hL : Even L) (l : List (Site L)) : Zp l ≤ Zc L := by
  by_cases h : l.Nodup
  · have h1 := gd_N_le hL (fun x => decide (x ∈ l))
    rw [gd_N_eq] at h1
    rw [gd_Zp_nodup l h]
    refine le_trans (le_of_eq ?_) h1
    congr 2
    ext M
    simp
  · unfold Zp
    rw [ite_eq_right h]
    unfold Zc
    positivity

/-! ## the crossing kernel -/

/-- expansion coefficients of the crossing kernel -/
noncomputable def gd_D (z : ℂ) (b : Bool) (k : ℕ) : ℂ :=
  (if b = true then (k : ℂ) * z ^ (k - 1) else z ^ k) / ((Real.sqrt (k.factorial : ℝ) : ℝ) : ℂ)

/-- the crossing kernel at one plane site -/
noncomputable def gd_kap (a b : ℂ) (σ σ' : Bool) : ℂ :=
  if σ = true then (if σ' = true then 1 + a * b else b) else (if σ' = true then a else 1)

theorem gd_sqrt_fac (k : ℕ) : ((Real.sqrt (k.factorial : ℝ) : ℝ) : ℂ) *
    ((Real.sqrt (k.factorial : ℝ) : ℝ) : ℂ) = (k.factorial : ℂ) := by
  rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by positivity)]
  simp

theorem gd_D_mul (a b : ℂ) (σ σ' : Bool) (k : ℕ) : gd_D a σ k * gd_D b σ' k =
    (if σ = true then (k : ℂ) * a ^ (k - 1) else a ^ k) *
      (if σ' = true then (k : ℂ) * b ^ (k - 1) else b ^ k) / (k.factorial : ℂ) := by
  unfold gd_D
  rw [div_mul_div_comm, gd_sqrt_fac]

theorem gd_hexp (z : ℂ) : HasSum (fun n : ℕ => z ^ n / (n.factorial : ℂ)) (Complex.exp z) := by
  rw [Complex.exp_eq_exp_ℂ]
  exact NormedSpace.expSeries_div_hasSum_exp z

theorem gd_fac_succ (n : ℕ) (w : ℂ) :
    ((n + 1 : ℕ) : ℂ) * w / ((n + 1).factorial : ℂ) = w / (n.factorial : ℂ) := by
  have h1 : ((n + 1 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero n
  have h2 : (n.factorial : ℂ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero n
  rw [Nat.factorial_succ, Nat.cast_mul]
  field_simp

theorem gd_hexp1 (z : ℂ) :
    HasSum (fun n : ℕ => (n : ℂ) * z ^ n / (n.factorial : ℂ)) (z * Complex.exp z) := by
  have h := (gd_hexp z).mul_left z
  refine (hasSum_nat_add_iff' 1).1 ?_
  simp only [Finset.range_one, Finset.sum_singleton, Nat.cast_zero, zero_mul, zero_div, sub_zero]
  refine h.congr_fun fun n => ?_
  rw [gd_fac_succ, pow_succ]
  ring

theorem gd_D_hasSum (a b : ℂ) (σ σ' : Bool) :
    HasSum (fun k : ℕ => gd_D a σ k * gd_D b σ' k) (Complex.exp (a * b) * gd_kap a b σ σ') := by
  simp only [gd_D_mul]
  cases σ <;> cases σ'
  · simp only [gd_kap, Bool.false_eq_true, ite_false, mul_one, ← mul_pow]
    exact gd_hexp _
  · simp only [gd_kap, Bool.false_eq_true, ite_false, ite_true]
    refine (hasSum_nat_add_iff' 1).1 ?_
    simp only [Finset.range_one, Finset.sum_singleton, Nat.cast_zero, zero_mul, mul_zero, zero_div,
      sub_zero, Nat.add_sub_cancel]
    have h := (gd_hexp (a * b)).mul_right a
    convert h using 2 with n
    rw [show a ^ (n + 1) * (((n + 1 : ℕ) : ℂ) * b ^ n) = ((n + 1 : ℕ) : ℂ) * (a ^ (n + 1) * b ^ n) by
      ring, gd_fac_succ, mul_pow, pow_succ]
    ring
  · simp only [gd_kap, Bool.false_eq_true, ite_false, ite_true]
    refine (hasSum_nat_add_iff' 1).1 ?_
    simp only [Finset.range_one, Finset.sum_singleton, Nat.cast_zero, zero_mul, zero_div,
      sub_zero, Nat.add_sub_cancel]
    have h := (gd_hexp (a * b)).mul_right b
    convert h using 2 with n
    rw [show ((n + 1 : ℕ) : ℂ) * a ^ n * b ^ (n + 1) = ((n + 1 : ℕ) : ℂ) * (a ^ n * b ^ (n + 1)) by
      ring, gd_fac_succ, mul_pow, pow_succ]
    ring
  · simp only [gd_kap, ite_true]
    refine (hasSum_nat_add_iff' 1).1 ?_
    simp only [Finset.range_one, Finset.sum_singleton, Nat.cast_zero, zero_mul, zero_div,
      sub_zero, Nat.add_sub_cancel]
    have h := (gd_hexp (a * b)).add (gd_hexp1 (a * b))
    convert h using 2 with n
    · rw [show ((n + 1 : ℕ) : ℂ) * a ^ n * (((n + 1 : ℕ) : ℂ) * b ^ n) =
        ((n + 1 : ℕ) : ℂ) * (((n + 1 : ℕ) : ℂ) * (a * b) ^ n) by rw [mul_pow]; ring, gd_fac_succ]
      push_cast
      ring
    · ring

theorem gd_D_lim (a b : ℂ) (σ σ' : Bool) :
    Filter.Tendsto (fun N : ℕ => ∑ k ∈ Finset.range N, gd_D a σ k * gd_D b σ' k) Filter.atTop
      (nhds (Complex.exp (a * b) * gd_kap a b σ σ')) :=
  (gd_D_hasSum a b σ σ').tendsto_sum_nat

theorem gd_D_conj (z : ℂ) (b : Bool) (k : ℕ) :
    starRingEnd ℂ (gd_D z b k) = gd_D (starRingEnd ℂ z) b k := by
  unfold gd_D
  rw [map_div₀, Complex.conj_ofReal]
  split_ifs <;> simp

/-! ## matrices -/

/-- truncated expansion matrix -/
noncomputable def gd_DD {L : ℕ} [NeZero L] (N : ℕ) (v : Pl L → ℂ) :
    Matrix (St L) (Pl L → Fin N) ℂ :=
  fun S κ => ∏ p, gd_D (v p) (S p) (κ p)

theorem gd_DD_mul {L : ℕ} [NeZero L] (N : ℕ) (a b : Pl L → ℂ) (S S' : St L) :
    (gd_DD N a * (gd_DD N b)ᵀ) S S' =
      ∏ p, ∑ k ∈ Finset.range N, gd_D (a p) (S p) k * gd_D (b p) (S' p) k := by
  rw [Matrix.mul_apply]
  have h1 : ∀ p : Pl L, ∑ k ∈ Finset.range N, gd_D (a p) (S p) k * gd_D (b p) (S' p) k =
      ∑ k : Fin N, gd_D (a p) (S p) k * gd_D (b p) (S' p) k := by
    intro p
    exact Finset.sum_range (fun k => gd_D (a p) (S p) k * gd_D (b p) (S' p) k)
  simp only [h1]
  rw [Fintype.prod_sum]
  refine Finset.sum_congr rfl fun κ _ => ?_
  rw [transpose_apply, gd_DD, gd_DD, ← Finset.prod_mul_distrib]

theorem gd_BB_mul {L : ℕ} [NeZero L] (a b : Pl L → ℂ) (S S' : St L) :
    ((BB b)ᵀ * BB a) S S' = ∏ p, gd_kap (a p) (b p) (S p) (S' p) := by
  rw [Matrix.mul_apply]
  have h1 : ∀ p : Pl L, gd_kap (a p) (b p) (S p) (S' p) =
      ∑ T : Bool, (if T = S p then 1 else if T = false then b p else 0) *
        (if T = S' p then 1 else if T = false then a p else 0) := by
    intro p
    rw [Fintype.sum_bool]
    unfold gd_kap
    cases S p <;> cases S' p <;> simp
    ring
  simp only [h1]
  rw [Fintype.prod_sum]
  refine Finset.sum_congr rfl fun T _ => ?_
  rw [transpose_apply, BB, BB, ← Finset.prod_mul_distrib]

theorem gd_DD_lim {L : ℕ} [NeZero L] (a b : Pl L → ℂ) :
    Filter.Tendsto (fun N : ℕ => gd_DD N a * (gd_DD N b)ᵀ) Filter.atTop
      (nhds ((∏ p, Complex.exp (a p * b p)) • ((BB b)ᵀ * BB a))) := by
  refine tendsto_pi_nhds.2 fun S => tendsto_pi_nhds.2 fun S' => ?_
  simp only [gd_DD_mul, Matrix.smul_apply, gd_BB_mul, smul_eq_mul, ← Finset.prod_mul_distrib]
  exact tendsto_finsetProd _ fun p _ => gd_D_lim _ _ _ _

theorem gd_DD_conj {L : ℕ} [NeZero L] (N : ℕ) (v : Pl L → ℂ) :
    (gd_DD N v)ᴴ = (gd_DD N (fun p => starRingEnd ℂ (v p)))ᵀ := by
  ext κ S
  rw [conjTranspose_apply, transpose_apply, gd_DD, gd_DD, ← starRingEnd_apply, map_prod]
  exact Finset.prod_congr rfl fun p _ => gd_D_conj _ _ _

theorem gd_DDT_conj {L : ℕ} [NeZero L] (N : ℕ) (v : Pl L → ℂ) :
    ((gd_DD N v)ᵀ)ᴴ = gd_DD N (fun p => starRingEnd ℂ (v p)) := by
  ext S κ
  rw [conjTranspose_apply, transpose_apply, gd_DD, gd_DD, ← starRingEnd_apply, map_prod]
  exact Finset.prod_congr rfl fun p _ => gd_D_conj _ _ _

theorem gd_gs_conj (f : ℂ) (K : ℕ) : starRingEnd ℂ (gs f K) = gs (starRingEnd ℂ f) K := by
  unfold gs
  split_ifs <;> simp

theorem gd_Wf_conj {L : ℕ} [NeZero L] (f : Pl L → ℂ) :
    (Wf f)ᴴ = Wf (fun p => starRingEnd ℂ (f p)) := by
  ext S S'
  rw [conjTranspose_apply]
  unfold Wf WG
  simp only [← starRingEnd_apply, map_sum, map_prod, gd_gs_conj]
  refine Finset.sum_congr rfl fun E _ => Finset.prod_congr rfl fun p _ => ?_
  rw [Nat.add_comm (S' p).toNat]

/-! ## cyclic products: limits and scalars -/

theorem gd_cyc_lim {I : Type*} [Fintype I] [DecidableEq I] {L : ℕ} (A : ℕ → ZMod L → Matrix I I ℂ)
    (B : ZMod L → Matrix I I ℂ)
    (h : ∀ t, Filter.Tendsto (fun N => A N t) Filter.atTop (nhds (B t))) :
    Filter.Tendsto (fun N => trace (cyc (A N))) Filter.atTop (nhds (trace (cyc B))) := by
  have h1 : Filter.Tendsto (fun N => cyc (A N)) Filter.atTop (nhds (cyc B)) := by
    unfold cyc
    exact tendsto_list_prod (f := fun (n : ℕ) (N : ℕ) => A N (n : ZMod L))
      (a := fun n : ℕ => B (n : ZMod L)) (List.range L) (fun n _ => h _)
  exact ((continuous_id.matrix_trace).tendsto (cyc B)).comp h1

theorem gd_prod_ZMod {L : ℕ} [NeZero L] {R : Type*} [CommMonoid R] (c : ZMod L → R) :
    ∏ n ∈ Finset.range L, c (n : ZMod L) = ∏ t, c t := by
  refine Finset.prod_nbij' (fun n => (n : ZMod L)) (fun t => t.val) ?_ ?_ ?_ ?_ ?_
  · intro n _; exact Finset.mem_univ _
  · intro t _; exact Finset.mem_range.2 (ZMod.val_lt t)
  · intro n hn; exact ZMod.val_natCast_of_lt (Finset.mem_range.1 hn)
  · intro t _; exact ZMod.natCast_zmod_val t
  · intro n _; rfl

theorem gd_cyc_smul {I : Type*} [Fintype I] [DecidableEq I] {L : ℕ} [NeZero L] (c : ZMod L → ℂ)
    (A : ZMod L → Matrix I I ℂ) : cyc (fun t => c t • A t) = (∏ t, c t) • cyc A := by
  have h : ∀ k : ℕ, ((List.range k).map (fun n : ℕ => c (n : ZMod L) • A (n : ZMod L))).prod =
      (∏ n ∈ Finset.range k, c (n : ZMod L)) • ((List.range k).map (fun n : ℕ => A (n : ZMod L))).prod := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      rw [List.range_succ, List.map_append, List.prod_append, ih, List.map_append, List.prod_append,
        Finset.prod_range_succ]
      simp [smul_smul, mul_comm]
  unfold cyc
  rw [h L, gd_prod_ZMod]

/-! ## signs -/

theorem gd_neg_pow_mod {L : ℕ} (hL : Even L) (n : ℕ) : (-1 : ℝ) ^ (n % L) = (-1) ^ n := by
  conv_rhs => rw [← Nat.div_add_mod n L, pow_add, pow_mul, hL.neg_one_pow, one_pow, one_mul]

theorem gd_val_add {L : ℕ} [NeZero L] (hL : Even L) (a b : ZMod L) :
    (-1 : ℝ) ^ (a + b).val = (-1) ^ a.val * (-1) ^ b.val := by
  rw [ZMod.val_add, gd_neg_pow_mod hL, pow_add]

theorem gd_val_one {L : ℕ} (hL : Even L) : (-1 : ℝ) ^ (1 : ZMod L).val = -1 := by
  rw [ZMod.val_one_eq_one_mod, gd_neg_pow_mod hL, pow_one]

theorem gd_sign_eq {L : ℕ} (x : Site L) : sign x = ∏ i, (-1 : ℝ) ^ (x i).val := by
  unfold sign
  rw [Finset.prod_pow_eq_pow_sum]

theorem gd_sign_add {L : ℕ} [NeZero L] (hL : Even L) (x y : Site L) :
    sign (x + y) = sign x * sign y := by
  simp only [gd_sign_eq, Pi.add_apply, gd_val_add hL, Finset.prod_mul_distrib]

theorem gd_sign_unit {L : ℕ} (hL : Even L) (i : Fin 3) : sign (unit i : Site L) = -1 := by
  rw [gd_sign_eq, Finset.prod_eq_single i]
  · unfold unit
    rw [Pi.single_eq_same, gd_val_one hL]
  · intro j _ hj
    unfold unit
    rw [Pi.single_eq_of_ne hj]
    simp
  · simp

theorem gd_sign_add_unit {L : ℕ} [NeZero L] (hL : Even L) (x : Site L) (i : Fin 3) :
    sign (x + unit i) = -sign x := by
  rw [gd_sign_add hL, gd_sign_unit hL, mul_neg_one]

theorem gd_sign_sub_unit {L : ℕ} [NeZero L] (hL : Even L) (x : Site L) (i : Fin 3) :
    sign (x - unit i) = -sign x := by
  have h := gd_sign_add_unit hL (x - unit i) i
  rw [sub_add_cancel] at h
  linarith

theorem gd_sign_or {L : ℕ} (x : Site L) : sign x = 1 ∨ sign x = -1 := neg_one_pow_eq_or ℝ _

theorem gd_eps_or {L : ℕ} (p : Pl L) : eps p = 1 ∨ eps p = -1 := neg_one_pow_eq_or ℝ _

theorem gd_sign_st {L : ℕ} (t : ZMod L) (p : Pl L) : sign (st t p) = (-1) ^ t.val * eps p := by
  unfold sign eps st
  rw [Fin.sum_univ_succ, pow_add]
  simp only [Fin.cons_zero, Fin.cons_succ]

/-! ## neighbours in layer coordinates -/

theorem gd_st_up {L : ℕ} (t : ZMod L) (p : Pl L) : st (t + 1) p = st t p + unit 0 := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · simp [st, unit]
  · simp [st, unit]

theorem gd_st_down {L : ℕ} (t : ZMod L) (p : Pl L) : st (t - 1) p = st t p - unit 0 := by
  rw [eq_sub_iff_add_eq, ← gd_st_up, sub_add_cancel]

theorem gd_st_in {L : ℕ} (t : ZMod L) (p : Pl L) (j : Fin 2) :
    st t (p + Pi.single j 1) = st t p + unit (Fin.succ j) := by
  funext i
  refine Fin.cases ?_ (fun k => ?_) i
  · simp [st, unit]
  · simp only [st, unit, Fin.cons_succ, Pi.add_apply, Pi.single_apply, Fin.succ_inj]

theorem gd_st_in' {L : ℕ} (t : ZMod L) (p : Pl L) (j : Fin 2) :
    st t (p - Pi.single j 1) = st t p - unit (Fin.succ j) := by
  rw [eq_sub_iff_add_eq, ← gd_st_in, sub_add_cancel]

/-! ## sources and their layer decomposition -/

/-- the source field of Gaussian domination -/
noncomputable def gd_f {L : ℕ} (s : ℂ) (u : Site L → ℂ) (x : Site L) : ℂ :=
  if sign x = 1 then starRingEnd ℂ (lap u x + s) else lap u x + s

/-- staggered conjugation -/
noncomputable def gd_sh {L : ℕ} (u : Site L → ℂ) (x : Site L) : ℂ :=
  if sign x = 1 then u x else starRingEnd ℂ (u x)

/-- staggered constant source -/
noncomputable def gd_ss {L : ℕ} (s : ℂ) (x : Site L) : ℂ :=
  if sign x = 1 then starRingEnd ℂ s else s

/-- in-plane part of the source in one layer -/
noncomputable def gd_par {L : ℕ} (r a : Pl L → ℂ) (p : Pl L) : ℂ :=
  r p - 6 * starRingEnd ℂ (a p) + ∑ j : Fin 2, (a (p + Pi.single j 1) + a (p - Pi.single j 1))

theorem gd_f_split {L : ℕ} [NeZero L] (hL : Even L) (s : ℂ) (u : Site L → ℂ) (t : ZMod L) (p : Pl L) :
    gd_f s u (st t p) = gd_sh u (st (t - 1) p) + (gd_sh u (st (t + 1) p) +
      gd_par (fun q => gd_ss s (st t q)) (fun q => gd_sh u (st t q)) p) := by
  unfold gd_par
  simp only [gd_st_up, gd_st_down, gd_st_in, gd_st_in']
  generalize st t p = x
  have h1 : ((-1 : ℝ) = 1) = False := by
    rw [eq_iff_iff, iff_false]; norm_num
  rcases gd_sign_or x with hx | hx
  · simp only [gd_f, gd_sh, gd_ss, gd_sign_add_unit hL, gd_sign_sub_unit hL, hx, h1, ite_true,
      ite_false, lap, Fin.sum_univ_succ, Fin.sum_univ_zero, map_add, map_sub, map_mul, map_ofNat,
      map_zero]
    simp
    ring
  · simp only [gd_f, gd_sh, gd_ss, gd_sign_add_unit hL, gd_sign_sub_unit hL, hx, h1, neg_neg,
      ite_true, ite_false, lap, Fin.sum_univ_succ, Fin.sum_univ_zero, Complex.conj_conj]
    simp
    ring

/-- the partition function as a cyclic product with crossing kernels -/
theorem gd_Zt_cross {L : ℕ} [NeZero L] (hL : Even L) (s : ℂ) (u : Site L → ℂ) :
    Zt (gd_f s u) = trace (cyc (fun t : ZMod L =>
      Wf (gd_par (fun q => gd_ss s (st t q)) (fun q => gd_sh u (st t q))) *
        ((BB (fun q => gd_sh u (st (t + 1) q)))ᵀ * BB (fun q => gd_sh u (st t q))))) := by
  unfold Zt
  rw [ZG_eq]
  have h1 : (fun t : ZMod L => WG (fun p : Pl L => gs (gd_f s u (st t p)))) = fun t : ZMod L =>
      BB (fun q => gd_sh u (st (t - 1) q)) *
        (Wf (gd_par (fun q => gd_ss s (st t q)) (fun q => gd_sh u (st t q))) *
          (BB (fun q => gd_sh u (st (t + 1) q)))ᵀ) := by
    funext t
    rw [Wf_mul_BBT, BB_mul_Wf]
    unfold Wf
    congr 1
    funext p
    rw [gd_f_split hL]
    rfl
  rw [h1, trace_cyc_mul (fun t : ZMod L => BB (fun q => gd_sh u (st (t - 1) q)))]
  congr 2
  funext t
  rw [add_sub_cancel_right, Matrix.mul_assoc]

/-- truncated layer matrices -/
theorem gd_lim1 {L : ℕ} [NeZero L] (hL : Even L) (s : ℂ) (u : Site L → ℂ) :
    Filter.Tendsto (fun N : ℕ => trace (cyc (fun t : ZMod L =>
      (gd_DD N (fun q => gd_sh u (st t q)))ᵀ *
        (Wf (gd_par (fun q => gd_ss s (st t q)) (fun q => gd_sh u (st t q))) *
          gd_DD N (fun q => gd_sh u (st t q)))))) Filter.atTop
      (nhds ((∏ t : ZMod L, ∏ p, Complex.exp (gd_sh u (st t p) * gd_sh u (st (t + 1) p))) *
        Zt (gd_f s u))) := by
  have h1 : (∏ t : ZMod L, ∏ p, Complex.exp (gd_sh u (st t p) * gd_sh u (st (t + 1) p))) *
        Zt (gd_f s u) = trace (cyc (fun t : ZMod L =>
      Wf (gd_par (fun q => gd_ss s (st t q)) (fun q => gd_sh u (st t q))) *
        ((∏ p, Complex.exp (gd_sh u (st t p) * gd_sh u (st (t + 1) p))) •
          ((BB (fun q => gd_sh u (st (t + 1) q)))ᵀ * BB (fun q => gd_sh u (st t q)))))) := by
    rw [gd_Zt_cross hL, ← smul_eq_mul, ← Matrix.trace_smul, ← gd_cyc_smul]
    simp only [Matrix.mul_smul]
  rw [h1]
  have h2 : ∀ N : ℕ, trace (cyc (fun t : ZMod L =>
      (gd_DD N (fun q => gd_sh u (st t q)))ᵀ *
        (Wf (gd_par (fun q => gd_ss s (st t q)) (fun q => gd_sh u (st t q))) *
          gd_DD N (fun q => gd_sh u (st t q))))) = trace (cyc (fun t : ZMod L =>
        Wf (gd_par (fun q => gd_ss s (st t q)) (fun q => gd_sh u (st t q))) *
          (gd_DD N (fun q => gd_sh u (st t q)) * (gd_DD N (fun q => gd_sh u (st (t + 1) q)))ᵀ))) := by
    intro N
    rw [← trace_cyc_shift _ (1 : ZMod L)]
    rw [← trace_cyc_mul (fun t : ZMod L =>
      Wf (gd_par (fun q => gd_ss s (st t q)) (fun q => gd_sh u (st t q))) *
          gd_DD N (fun q => gd_sh u (st t q)))
      (fun t : ZMod L => (gd_DD N (fun q => gd_sh u (st (t + 1) q)))ᵀ)]
    simp only [Matrix.mul_assoc]
  simp only [h2]
  apply gd_cyc_lim
  intro t
  exact (gd_DD_lim (fun q => gd_sh u (st t q)) (fun q => gd_sh u (st (t + 1) q))).const_mul _

/-! ## alternation -/

/-- plane staggering -/
noncomputable def gd_v {L : ℕ} (w : Pl L → ℂ) (p : Pl L) : ℂ :=
  if eps p = 1 then w p else starRingEnd ℂ (w p)

/-- plane staggered constant source -/
noncomputable def gd_r {L : ℕ} (s : ℂ) (p : Pl L) : ℂ :=
  if eps p = 1 then starRingEnd ℂ s else s

/-- layer matrix of a plane configuration -/
noncomputable def gd_A {L : ℕ} [NeZero L] (N : ℕ) (s : ℂ) (w : Pl L → ℂ) :
    Matrix (Pl L → Fin N) (Pl L → Fin N) ℂ :=
  (gd_DD N (gd_v w))ᵀ * (Wf (gd_par (gd_r s) (gd_v w)) * gd_DD N (gd_v w))

theorem gd_alt {L : ℕ} [NeZero L] (N : ℕ) (s : ℂ) (u : Site L → ℂ) (t : ZMod L) :
    (gd_DD N (fun q => gd_sh u (st t q)))ᵀ *
        (Wf (gd_par (fun q => gd_ss s (st t q)) (fun q => gd_sh u (st t q))) *
          gd_DD N (fun q => gd_sh u (st t q))) =
      if Even t.val then gd_A N s (fun p => u (st t p)) else (gd_A N s (fun p => u (st t p)))ᴴ := by
  by_cases ht : Even t.val
  · rw [ite_eq_left ht]
    have h1 : ∀ p : Pl L, sign (st t p) = eps p := by
      intro p
      rw [gd_sign_st, ht.neg_one_pow, one_mul]
    have h2 : (fun q => gd_sh u (st t q)) = gd_v (fun p => u (st t p)) := by
      funext p
      simp only [gd_sh, gd_v, h1]
    have h3 : (fun q : Pl L => gd_ss s (st t q)) = gd_r s := by
      funext p
      simp only [gd_ss, gd_r, h1]
    rw [h2, h3]
    rfl
  · rw [ite_eq_right ht]
    have ht' : Odd t.val := Nat.not_even_iff_odd.1 ht
    have h1 : ∀ p : Pl L, sign (st t p) = -eps p := by
      intro p
      rw [gd_sign_st, ht'.neg_one_pow, neg_one_mul]
    have h0 : ((-1 : ℝ) = 1) = False := by
      rw [eq_iff_iff, iff_false]; norm_num
    have h2 : (fun q => gd_sh u (st t q)) =
        fun p => starRingEnd ℂ (gd_v (fun p => u (st t p)) p) := by
      funext p
      rcases gd_eps_or p with hp | hp
      · simp only [gd_sh, gd_v, h1, hp, h0, ite_true, ite_false]
      · simp only [gd_sh, gd_v, h1, hp, h0, neg_neg, ite_true, ite_false, Complex.conj_conj]
    have h3 : (fun q : Pl L => gd_ss s (st t q)) = fun p => starRingEnd ℂ (gd_r s p) := by
      funext p
      rcases gd_eps_or p with hp | hp
      · simp only [gd_ss, gd_r, h1, hp, h0, ite_true, ite_false, Complex.conj_conj]
      · simp only [gd_ss, gd_r, h1, hp, h0, neg_neg, ite_true, ite_false]
    have h4 : gd_par (fun p : Pl L => starRingEnd ℂ (gd_r s p))
        (fun p => starRingEnd ℂ (gd_v (fun p => u (st t p)) p)) =
        fun p => starRingEnd ℂ (gd_par (gd_r s) (gd_v (fun p => u (st t p))) p) := by
      funext p
      unfold gd_par
      simp only [map_add, map_sub, map_mul, map_sum, map_ofNat]
    rw [h2, h3, h4]
    unfold gd_A
    rw [conjTranspose_mul, conjTranspose_mul, gd_DD_conj, gd_DDT_conj, gd_Wf_conj, Matrix.mul_assoc]

/-! ## energies -/

/-- weight of one layer -/
noncomputable def gd_c {L : ℕ} [NeZero L] (w : Pl L → ℂ) : ℝ :=
  Real.exp (-(∑ p : Pl L, ‖w p‖ ^ 2) -
    (∑ p : Pl L, ∑ j : Fin 2, ‖w (p + Pi.single j 1) - w p‖ ^ 2) / 2)

/-- Dirichlet energy -/
noncomputable def gd_E {L : ℕ} [NeZero L] (u : Site L → ℂ) : ℝ :=
  ∑ x : Site L, ∑ i, ‖u (x + unit i) - u x‖ ^ 2

theorem gd_re_bond {L : ℕ} [NeZero L] (hL : Even L) (u : Site L → ℂ) (t : ZMod L) (p : Pl L) :
    (gd_sh u (st t p) * gd_sh u (st (t + 1) p)).re =
      (‖u (st t p)‖ ^ 2 + ‖u (st (t + 1) p)‖ ^ 2 - ‖u (st t p + unit 0) - u (st t p)‖ ^ 2) / 2 := by
  rw [gd_st_up]
  generalize st t p = x
  have h0 : ((-1 : ℝ) = 1) = False := by
    rw [eq_iff_iff, iff_false]; norm_num
  rcases gd_sign_or x with hx | hx
  · simp only [gd_sh, gd_sign_add_unit hL, hx, h0, ite_true, ite_false, Complex.sq_norm,
      Complex.normSq_apply, Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.sub_re,
      Complex.sub_im]
    ring
  · simp only [gd_sh, gd_sign_add_unit hL, hx, h0, neg_neg, ite_true, ite_false, Complex.sq_norm,
      Complex.normSq_apply, Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.sub_re,
      Complex.sub_im]
    ring

theorem gd_energy {L : ℕ} [NeZero L] (hL : Even L) (u : Site L → ℂ) :
    (∏ t : ZMod L, gd_c (fun p => u (st t p))) *
      ‖∏ t : ZMod L, ∏ p, Complex.exp (gd_sh u (st t p) * gd_sh u (st (t + 1) p))‖ =
      Real.exp (-(gd_E u / 2)) := by
  simp only [norm_prod, Complex.norm_exp, gd_re_bond hL, gd_c, ← Real.exp_sum, ← Real.exp_add]
  congr 1
  have hshift : ∑ t : ZMod L, ∑ p : Pl L, ‖u (st (t + 1) p)‖ ^ 2 =
      ∑ t : ZMod L, ∑ p : Pl L, ‖u (st t p)‖ ^ 2 :=
    Equiv.sum_comp (Equiv.addRight (1 : ZMod L)) (fun t => ∑ p : Pl L, ‖u (st t p)‖ ^ 2)
  unfold gd_E
  rw [gd_sum_site]
  simp only [Fin.sum_univ_succ (n := 2), Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.sum_div, Finset.sum_neg_distrib, hshift, gd_st_in]
  ring

/-! ## the functional -/

/-- normalised partition function -/
noncomputable def gd_W {L : ℕ} [NeZero L] (s : ℂ) (u : Site L → ℂ) : ℝ :=
  ‖Zt (gd_f s u)‖ * Real.exp (-(gd_E u / 2))

/-- weighted layer matrix -/
noncomputable def gd_B {L : ℕ} [NeZero L] (N : ℕ) (s : ℂ) (w : Pl L → ℂ) :
    Matrix (Pl L → Fin N) (Pl L → Fin N) ℂ :=
  ((gd_c w : ℝ) : ℂ) • gd_A N s w

/-- truncated functional -/
noncomputable def gd_F {L : ℕ} [NeZero L] (N : ℕ) (s : ℂ) (u : Site L → ℂ) : ℝ :=
  ‖trace (cyc (fun t : ZMod L => if Even t.val then gd_B N s (fun p => u (st t p))
    else (gd_B N s (fun p => u (st t p)))ᴴ))‖

theorem gd_c_nonneg {L : ℕ} [NeZero L] (w : Pl L → ℂ) : 0 ≤ gd_c w := (Real.exp_pos _).le

theorem gd_F_eq {L : ℕ} [NeZero L] (N : ℕ) (s : ℂ) (u : Site L → ℂ) :
    gd_F N s u = (∏ t : ZMod L, gd_c (fun p => u (st t p))) *
      ‖trace (cyc (fun t : ZMod L =>
      (gd_DD N (fun q => gd_sh u (st t q)))ᵀ *
        (Wf (gd_par (fun q => gd_ss s (st t q)) (fun q => gd_sh u (st t q))) *
          gd_DD N (fun q => gd_sh u (st t q)))))‖ := by
  unfold gd_F
  have h1 : (fun t : ZMod L => if Even t.val then gd_B N s (fun p => u (st t p))
      else (gd_B N s (fun p => u (st t p)))ᴴ) = fun t : ZMod L =>
      ((gd_c (fun p => u (st t p)) : ℝ) : ℂ) • (if Even t.val then gd_A N s (fun p => u (st t p))
        else (gd_A N s (fun p => u (st t p)))ᴴ) := by
    funext t
    unfold gd_B
    split_ifs
    · rfl
    · rw [conjTranspose_smul, ← starRingEnd_apply, Complex.conj_ofReal]
  rw [h1, gd_cyc_smul, Matrix.trace_smul, smul_eq_mul, norm_mul]
  congr 1
  · rw [norm_prod]
    refine Finset.prod_congr rfl fun t _ => ?_
    rw [Complex.norm_real, Real.norm_of_nonneg (gd_c_nonneg _)]
  · simp only [gd_alt]

theorem gd_F_lim {L : ℕ} [NeZero L] (hL : Even L) (s : ℂ) (u : Site L → ℂ) :
    Filter.Tendsto (fun N : ℕ => gd_F N s u) Filter.atTop (nhds (gd_W s u)) := by
  have h1 := ((gd_lim1 hL s u).norm).const_mul (∏ t : ZMod L, gd_c (fun p => u (st t p)))
  have h2 : gd_W s u = (∏ t : ZMod L, gd_c (fun p => u (st t p))) *
      ‖(∏ t : ZMod L, ∏ p, Complex.exp (gd_sh u (st t p) * gd_sh u (st (t + 1) p))) *
        Zt (gd_f s u)‖ := by
    rw [norm_mul, ← mul_assoc, gd_energy hL, gd_W, mul_comm]
  rw [h2]
  simp only [gd_F_eq]
  exact h1

theorem gd_F_layer {L : ℕ} [NeZero L] (hL : Even L) (N : ℕ) (s : ℂ) (u : Site L → ℂ) :
    ∃ t, gd_F N s u ≤ gd_F N s (fun x => u (Function.update x 0 t)) := by
  obtain ⟨j, hj⟩ := gd_holder hL (fun t : ZMod L => gd_B N s (fun p => u (st t p)))
  refine ⟨j, hj.trans (le_of_eq ?_)⟩
  unfold gd_F
  simp only [gd_update_st]

theorem gd_W_layer {L : ℕ} [NeZero L] (hL : Even L) (s : ℂ) (u : Site L → ℂ) :
    ∃ t, gd_W s u ≤ gd_W s (fun x => u (Function.update x 0 t)) := by
  by_contra hcon
  push Not at hcon
  have h1 : ∀ t : ZMod L, ∀ᶠ N : ℕ in Filter.atTop,
      gd_F N s (fun x => u (Function.update x 0 t)) < gd_F N s u := fun t =>
    (gd_F_lim hL s (fun x => u (Function.update x 0 t))).eventually_lt (gd_F_lim hL s u) (hcon t)
  obtain ⟨N, hN⟩ := (Filter.eventually_all.2 h1).exists
  obtain ⟨t, ht⟩ := gd_F_layer hL N s u
  exact absurd ht (not_le.2 (hN t))

/-! ## coordinate permutations -/

theorem gd_unit_comp {L : ℕ} (σ : Equiv.Perm (Fin 3)) (i : Fin 3) :
    (unit i : Site L) ∘ σ = unit (σ.symm i) := by
  funext j
  simp only [unit, Function.comp, Pi.single_apply]
  congr 1
  rw [eq_iff_iff, Equiv.eq_symm_apply]

theorem gd_add_comp {L : ℕ} (σ : Equiv.Perm (Fin 3)) (x : Site L) (i : Fin 3) :
    (x + unit i) ∘ σ = x ∘ σ + unit (σ.symm i) := by
  rw [← gd_unit_comp]
  rfl

theorem gd_sub_comp {L : ℕ} (σ : Equiv.Perm (Fin 3)) (x : Site L) (i : Fin 3) :
    (x - unit i) ∘ σ = x ∘ σ - unit (σ.symm i) := by
  rw [← gd_unit_comp]
  rfl

theorem gd_lap_perm {L : ℕ} (σ : Equiv.Perm (Fin 3)) (u : Site L → ℂ) (x : Site L) :
    lap (fun x => u (x ∘ σ)) x = lap u (x ∘ σ) := by
  unfold lap
  simp only [gd_add_comp, gd_sub_comp]
  exact Equiv.sum_comp σ.symm (fun i => u (x ∘ σ + unit i) + u (x ∘ σ - unit i) - 2 * u (x ∘ σ))

theorem gd_sign_perm {L : ℕ} (σ : Equiv.Perm (Fin 3)) (x : Site L) : sign (x ∘ σ) = sign x := by
  unfold sign
  congr 1
  exact Equiv.sum_comp σ (fun i => (x i).val)

theorem gd_E_perm {L : ℕ} [NeZero L] (σ : Equiv.Perm (Fin 3)) (u : Site L → ℂ) :
    gd_E (fun x => u (x ∘ σ)) = gd_E u := by
  unfold gd_E
  simp only [gd_add_comp]
  have h1 : ∀ x : Site L, ∑ i, ‖u (x ∘ σ + unit (σ.symm i)) - u (x ∘ σ)‖ ^ 2 =
      ∑ i, ‖u (x ∘ σ + unit i) - u (x ∘ σ)‖ ^ 2 := fun x =>
    Equiv.sum_comp σ.symm (fun i => ‖u (x ∘ σ + unit i) - u (x ∘ σ)‖ ^ 2)
  simp only [h1]
  exact Equiv.sum_comp (Equiv.arrowCongr σ.symm (Equiv.refl (ZMod L)))
    (fun x : Site L => ∑ i, ‖u (x + unit i) - u x‖ ^ 2)

theorem gd_W_perm {L : ℕ} [NeZero L] (s : ℂ) (σ : Equiv.Perm (Fin 3)) (u : Site L → ℂ) :
    gd_W s (fun x => u (x ∘ σ)) = gd_W s u := by
  unfold gd_W
  rw [gd_E_perm, ← Zt_perm σ (gd_f s u)]
  congr 3
  funext x
  unfold gd_f
  rw [gd_lap_perm, gd_sign_perm]

/-! ## constant fields -/

theorem gd_norm_gs (f : ℂ) (K : ℕ) :
    ‖gs f K‖ = (if K = 0 then ‖f‖ else 0) + (if K = 1 then 1 else 0) := by
  unfold gs
  by_cases h0 : K = 0
  · simp [h0]
  · by_cases h1 : K = 1
    · simp [h1]
    · simp [h0, h1]

theorem gd_prod_expand {L : ℕ} [NeZero L] (a : ℝ) (M : Finset (Edge L)) :
    ∏ x : Site L, ((if cnt M x = 0 then a else 0) + (if cnt M x = 1 then 1 else 0)) =
      ∑ X : Finset (Site L), a ^ X.card *
        (if ∀ x, cnt M x = (if x ∈ X then 0 else 1) then 1 else 0) := by
  rw [Finset.prod_add, Finset.powerset_univ]
  refine Finset.sum_congr rfl fun X _ => ?_
  by_cases h : ∀ x, cnt M x = (if x ∈ X then 0 else 1)
  · rw [ite_eq_left h, mul_one]
    have h1 : ∏ x ∈ X, (if cnt M x = 0 then a else 0) = a ^ X.card := by
      rw [← Finset.prod_const]
      refine Finset.prod_congr rfl fun x hx => ?_
      rw [h x, ite_eq_left hx, ite_eq_left rfl]
    have h2 : ∏ x ∈ Finset.univ \ X, (if cnt M x = 1 then (1 : ℝ) else 0) = 1 := by
      refine Finset.prod_eq_one fun x hx => ?_
      rw [h x, ite_eq_right (Finset.mem_sdiff.1 hx).2, ite_eq_left rfl]
    rw [h1, h2, mul_one]
  · rw [ite_eq_right h, mul_zero]
    push Not at h
    obtain ⟨x, hx⟩ := h
    by_cases hX : x ∈ X
    · rw [ite_eq_left hX] at hx
      rw [Finset.prod_eq_zero hX (ite_eq_right hx), zero_mul]
    · rw [ite_eq_right hX] at hx
      rw [Finset.prod_eq_zero (i := x) (s := Finset.univ \ X) (by simp [hX]) (ite_eq_right hx),
        mul_zero]

theorem gd_const_bound {L : ℕ} [NeZero L] (hL : Even L) (a : ℝ) (ha : 0 ≤ a) (f : Site L → ℂ)
    (hf : ∀ x, ‖f x‖ = a) : ‖Zt f‖ ≤ Zc L * (1 + a) ^ (L ^ 3) := by
  have h1 : ‖Zt f‖ ≤ ∑ M : Finset (Edge L), ∏ x : Site L,
      ((if cnt M x = 0 then a else 0) + (if cnt M x = 1 then 1 else 0)) := by
    unfold Zt ZG
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun M _ => le_of_eq ?_)
    rw [norm_prod]
    refine Finset.prod_congr rfl fun x _ => ?_
    rw [gd_norm_gs, hf]
  refine h1.trans ?_
  simp only [gd_prod_expand]
  rw [Finset.sum_comm]
  have h2 : ∀ X : Finset (Site L), ∑ M : Finset (Edge L), a ^ X.card *
      (if ∀ x, cnt M x = (if x ∈ X then 0 else 1) then 1 else 0) ≤ a ^ X.card * Zc L := by
    intro X
    rw [← Finset.mul_sum]
    refine mul_le_mul_of_nonneg_left ?_ (pow_nonneg ha _)
    have h3 := gd_N_le hL (fun x => decide (x ∈ X))
    rw [gd_N_eq] at h3
    refine le_trans (le_of_eq ?_) h3
    rw [Finset.sum_boole]
    congr 2
    ext M
    simp
  refine (Finset.sum_le_sum fun X _ => h2 X).trans (le_of_eq ?_)
  rw [← Finset.sum_mul, mul_comm]
  congr 1
  have h4 := Finset.sum_pow_mul_eq_add_pow a 1 (Finset.univ : Finset (Site L))
  rw [Finset.powerset_univ] at h4
  simp only [one_pow, mul_one] at h4
  rw [h4, add_comm, Finset.card_univ]
  congr 1
  simp [ZMod.card]

theorem gd_W_const {L : ℕ} [NeZero L] (hL : Even L) (s c : ℂ) :
    gd_W s (fun _ : Site L => c) ≤ Zc L * (1 + ‖s‖) ^ (L ^ 3) := by
  unfold gd_W
  have h1 : gd_E (fun _ : Site L => c) = 0 := by
    unfold gd_E
    simp
  rw [h1]
  simp only [zero_div, neg_zero, Real.exp_zero, mul_one]
  apply gd_const_bound hL _ (norm_nonneg s)
  intro x
  have h2 : lap (fun _ : Site L => c) x = 0 := by
    unfold lap
    apply Finset.sum_eq_zero
    intro i _
    ring
  unfold gd_f
  rw [h2, zero_add]
  split_ifs
  · exact Complex.norm_conj s
  · rfl

/-- Gaussian domination with complex sources -/
theorem gauss_dom {L : ℕ} [NeZero L] (hL : Even L) (u : Site L → ℂ) (s : ℂ) :
    ‖Zt (fun x => if sign x = 1 then starRingEnd ℂ (lap u x + s) else lap u x + s)‖ ≤
      Zc L * (1 + ‖s‖) ^ (L ^ 3) * Real.exp ((∑ x : Site L, ∑ i, ‖u (x + unit i) - u x‖ ^ 2) / 2) := by
  obtain ⟨x0, h⟩ := gd_chess3 (gd_W s) (gd_W_layer hL s) (gd_W_perm s) u
  have h1 := h.trans (gd_W_const hL s (u x0))
  have h2 : ‖Zt (gd_f s u)‖ = gd_W s u * Real.exp (gd_E u / 2) := by
    unfold gd_W
    rw [mul_assoc, ← Real.exp_add, neg_add_cancel, Real.exp_zero, mul_one]
  calc ‖Zt (fun x => if sign x = 1 then starRingEnd ℂ (lap u x + s) else lap u x + s)‖
      = gd_W s u * Real.exp (gd_E u / 2) := h2
    _ ≤ _ := mul_le_mul_of_nonneg_right h1 (Real.exp_pos _).le

end D3

end

/-! ### part FP -/
section

open Finset Matrix Dimer3D Classical

namespace D3

/-! ### pinned partition functions and Cauchy estimates -/

/-- partition function with pinned monomers at the sites of `l` and site weights `h` elsewhere;
zero if `l` has a repetition -/
noncomputable def fp_Z {L : ℕ} [NeZero L] (l : List (Site L)) (h : Site L → ℂ) : ℂ :=
  if l.Nodup then
    ZG (fun x K => if x ∈ l then (if K = 0 then 1 else 0) else gs (h x) K) else 0

theorem fp_Z_nil {L : ℕ} [NeZero L] (h : Site L → ℂ) : fp_Z [] h = Zt h := by
  simp [fp_Z, Zt]

theorem fp_Z_zero {L : ℕ} [NeZero L] (l : List (Site L)) :
    fp_Z l (fun _ => 0) = (Zp l : ℂ) := by
  unfold fp_Z Zp ZG
  split_ifs with hl
  · rw [Finset.card_eq_sum_ones, Finset.sum_filter]
    push_cast
    refine Finset.sum_congr rfl fun M _ => ?_
    by_cases hM : ∀ x, cnt M x = if x ∈ l then 0 else 1
    · rw [ite_eq_left hM]
      refine Finset.prod_eq_one fun x _ => ?_
      rw [hM x]
      by_cases hx : x ∈ l <;> simp [hx, gs]
    · rw [ite_eq_right hM]
      push Not at hM
      obtain ⟨x, hx⟩ := hM
      refine Finset.prod_eq_zero (Finset.mem_univ x) ?_
      by_cases hxl : x ∈ l
      · simp only [hxl, ite_true] at hx ⊢
        rw [ite_eq_right hx]
      · simp only [hxl, ite_false] at hx ⊢
        unfold gs
        rw [ite_eq_right hx]
        simp
  · simp

theorem fp_hasDerivAt_gs (a b : ℂ) (K : ℕ) (z : ℂ) :
    HasDerivAt (fun z => gs (a + z * b) K) (if K = 0 then b else 0) z := by
  unfold gs
  by_cases h0 : K = 0
  · simp only [h0, ite_true]
    simpa using ((hasDerivAt_id z).mul_const b).const_add a
  · simp only [h0, ite_false]
    exact hasDerivAt_const _ _

/-- the derivative in the direction `f` pins one more monomer -/
theorem fp_Z_hasDerivAt {L : ℕ} [NeZero L] (l : List (Site L)) (h f : Site L → ℂ) (z : ℂ) :
    HasDerivAt (fun z => fp_Z l (fun x => h x + z * f x))
      (∑ x, f x * fp_Z (l ++ [x]) (fun y => h y + z * f y)) z := by
  by_cases hl : l.Nodup
  · have h1 : ∀ M : Finset (Edge L), HasDerivAt
        (fun z => ∏ x, (if x ∈ l then (if cnt M x = 0 then (1 : ℂ) else 0)
          else gs (h x + z * f x) (cnt M x)))
        (∑ x, (∏ y ∈ univ.erase x, (if y ∈ l then (if cnt M y = 0 then (1 : ℂ) else 0)
          else gs (h y + z * f y) (cnt M y))) •
            (if x ∈ l then 0 else if cnt M x = 0 then f x else 0)) z := by
      intro M
      refine HasDerivAt.fun_finsetProd fun x _ => ?_
      by_cases hx : x ∈ l
      · simp only [hx, ite_true]
        exact hasDerivAt_const _ _
      · simp only [hx, ite_false]
        exact fp_hasDerivAt_gs _ _ _ _
    have h2 := HasDerivAt.fun_sum (u := (univ : Finset (Finset (Edge L)))) fun M _ => h1 M
    have h3 : (∑ x, f x * fp_Z (l ++ [x]) (fun y => h y + z * f y)) =
        ∑ M : Finset (Edge L), ∑ x, (∏ y ∈ univ.erase x,
          (if y ∈ l then (if cnt M y = 0 then (1 : ℂ) else 0)
          else gs (h y + z * f y) (cnt M y))) •
            (if x ∈ l then 0 else if cnt M x = 0 then f x else 0) := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun x _ => ?_
      by_cases hx : x ∈ l
      · have : ¬ (l ++ [x]).Nodup := by
          rw [List.nodup_append]
          rintro ⟨-, -, h⟩
          exact h x hx x (by simp) rfl
        simp [fp_Z, this, hx]
      · have hnd : (l ++ [x]).Nodup := by
          rw [List.nodup_append]
          refine ⟨hl, by simp, ?_⟩
          intro a ha b hb hab
          rw [List.mem_singleton] at hb
          exact hx (by rw [← hb, ← hab]; exact ha)
        unfold fp_Z ZG
        rw [ite_eq_left hnd, Finset.mul_sum]
        refine Finset.sum_congr rfl fun M _ => ?_
        rw [← Finset.mul_prod_erase univ _ (Finset.mem_univ x)]
        have h4 : ∏ y ∈ univ.erase x, (if y ∈ l ++ [x] then (if cnt M y = 0 then (1 : ℂ) else 0)
            else gs (h y + z * f y) (cnt M y)) =
            ∏ y ∈ univ.erase x, (if y ∈ l then (if cnt M y = 0 then (1 : ℂ) else 0)
            else gs (h y + z * f y) (cnt M y)) := by
          refine Finset.prod_congr rfl fun y hy => ?_
          have hyx : y ≠ x := Finset.ne_of_mem_erase hy
          have : y ∈ l ++ [x] ↔ y ∈ l := by simp [hyx]
          simp only [this]
        rw [h4]
        have hxm : x ∈ l ++ [x] := by simp
        by_cases hc : cnt M x = 0
        · simp only [hxm, hx, hc, ite_true, ite_false, smul_eq_mul]
          ring
        · simp only [hxm, hx, hc, ite_true, ite_false, smul_eq_mul]
          ring
    rw [h3]
    have h5 : (fun z => fp_Z l (fun x => h x + z * f x)) =
        fun z => ∑ M : Finset (Edge L), ∏ x, (if x ∈ l then (if cnt M x = 0 then (1 : ℂ) else 0)
          else gs (h x + z * f x) (cnt M x)) := by
      funext w
      simp only [fp_Z, ZG, ite_eq_left hl]
    rw [h5]
    exact h2
  · have h1 : ∀ x : Site L, ¬ (l ++ [x]).Nodup := by
      intro x hx
      rw [List.nodup_append] at hx
      exact hl hx.1
    simp only [fp_Z, hl, h1, ite_false, mul_zero, Finset.sum_const_zero]
    exact hasDerivAt_const _ _

/-- Cauchy estimate for the derivative at the origin -/
theorem fp_cauchy {F F' : ℂ → ℂ} (hF : ∀ z, HasDerivAt F (F' z) z) {r C : ℝ} (hr : 0 < r)
    (hb : ∀ z, ‖z‖ ≤ r → ‖F z‖ ≤ C) : ‖F' 0‖ ≤ C / r := by
  rw [← (hF 0).deriv]
  refine Complex.norm_deriv_le_of_forall_mem_sphere_norm_le hr ?_ ?_
  · have : Differentiable ℂ F := fun z => (hF z).differentiableAt
    exact this.diffContOnCl
  · intro z hz
    exact hb z (by simpa using le_of_eq hz)

/-- four-fold Cauchy estimate: the multilinear coefficient of the partition function -/
theorem fp_multilin {L : ℕ} [NeZero L] (f1 f2 f3 f4 : Site L → ℂ) {r1 r2 r3 r4 B : ℝ}
    (h1 : 0 < r1) (h2 : 0 < r2) (h3 : 0 < r3) (h4 : 0 < r4)
    (hB : ∀ z1 z2 z3 z4 : ℂ, ‖z1‖ ≤ r1 → ‖z2‖ ≤ r2 → ‖z3‖ ≤ r3 → ‖z4‖ ≤ r4 →
      ‖Zt (fun x => 0 + z4 * f4 x + z3 * f3 x + z2 * f2 x + z1 * f1 x)‖ ≤ B) :
    ‖∑ x1 : Site L, f1 x1 * ∑ x2 : Site L, f2 x2 * ∑ x3 : Site L, f3 x3 * ∑ x4 : Site L,
      f4 x4 * (Zp [x1, x2, x3, x4] : ℂ)‖ ≤ B / r1 / r2 / r3 / r4 := by
  have s1 : ∀ z2 z3 z4 : ℂ, ‖z2‖ ≤ r2 → ‖z3‖ ≤ r3 → ‖z4‖ ≤ r4 →
      ‖∑ x1 : Site L, f1 x1 * fp_Z [x1] (fun x => 0 + z4 * f4 x + z3 * f3 x + z2 * f2 x)‖ ≤
        B / r1 := by
    intro z2 z3 z4 hz2 hz3 hz4
    have := fp_cauchy (r := r1) (C := B)
      (fp_Z_hasDerivAt [] (fun x => 0 + z4 * f4 x + z3 * f3 x + z2 * f2 x) f1) h1
      (fun z hz => by rw [fp_Z_nil]; exact hB z z2 z3 z4 hz hz2 hz3 hz4)
    simpa using this
  have s2 : ∀ z3 z4 : ℂ, ‖z3‖ ≤ r3 → ‖z4‖ ≤ r4 →
      ‖∑ x1 : Site L, f1 x1 * ∑ x2 : Site L, f2 x2 *
        fp_Z [x1, x2] (fun x => 0 + z4 * f4 x + z3 * f3 x)‖ ≤ B / r1 / r2 := by
    intro z3 z4 hz3 hz4
    have := fp_cauchy (r := r2) (C := B / r1)
      (fun z => HasDerivAt.fun_sum (u := (univ : Finset (Site L))) fun x1 _ =>
        (fp_Z_hasDerivAt [x1] (fun x => 0 + z4 * f4 x + z3 * f3 x) f2 z).const_mul (f1 x1)) h2
      (fun z hz => s1 z z3 z4 hz hz3 hz4)
    simpa using this
  have s3 : ∀ z4 : ℂ, ‖z4‖ ≤ r4 →
      ‖∑ x1 : Site L, f1 x1 * ∑ x2 : Site L, f2 x2 * ∑ x3 : Site L, f3 x3 *
        fp_Z [x1, x2, x3] (fun x => 0 + z4 * f4 x)‖ ≤ B / r1 / r2 / r3 := by
    intro z4 hz4
    have := fp_cauchy (r := r3) (C := B / r1 / r2)
      (fun z => HasDerivAt.fun_sum (u := (univ : Finset (Site L))) fun x1 _ =>
        (HasDerivAt.fun_sum (u := (univ : Finset (Site L))) fun x2 _ =>
          (fp_Z_hasDerivAt [x1, x2] (fun x => 0 + z4 * f4 x) f3 z).const_mul (f2 x2)).const_mul
            (f1 x1)) h3
      (fun z hz => s2 z z4 hz hz4)
    simpa using this
  have := fp_cauchy (r := r4) (C := B / r1 / r2 / r3)
    (fun z => HasDerivAt.fun_sum (u := (univ : Finset (Site L))) fun x1 _ =>
      (HasDerivAt.fun_sum (u := (univ : Finset (Site L))) fun x2 _ =>
        (HasDerivAt.fun_sum (u := (univ : Finset (Site L))) fun x3 _ =>
          (fp_Z_hasDerivAt [x1, x2, x3] (fun _ => 0) f4 z).const_mul (f3 x3)).const_mul
            (f2 x2)).const_mul (f1 x1)) h4
    (fun z hz => s3 z hz)
  simpa [fp_Z_zero] using this

/-! ### sources and their superposition -/

/-- the source generated by a potential `u` and a constant `s` -/
noncomputable def fp_src {L : ℕ} (u : Site L → ℂ) (s : ℂ) (x : Site L) : ℂ :=
  if sign x = 1 then starRingEnd ℂ (lap u x + s) else lap u x + s

/-- gradient energy -/
noncomputable def fp_E {L : ℕ} [NeZero L] (u : Site L → ℂ) : ℝ :=
  ∑ x : Site L, ∑ i, ‖u (x + unit i) - u x‖ ^ 2

theorem fp_lap_add {L : ℕ} (u v : Site L → ℂ) (x : Site L) :
    lap (fun y => u y + v y) x = lap u x + lap v x := by
  unfold lap
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  ring

theorem fp_lap_smul {L : ℕ} (c : ℂ) (u : Site L → ℂ) (x : Site L) :
    lap (fun y => c * u y) x = c * lap u x := by
  unfold lap
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  ring

theorem fp_src_add {L : ℕ} (u v : Site L → ℂ) (s t : ℂ) (x : Site L) :
    fp_src (fun y => u y + v y) (s + t) x = fp_src u s x + fp_src v t x := by
  unfold fp_src
  rw [fp_lap_add]
  split_ifs
  · simp only [map_add]
    ring
  · ring

theorem fp_E_add {L : ℕ} [NeZero L] (u v : Site L → ℂ) :
    fp_E (fun y => u y + v y) ≤ 2 * fp_E u + 2 * fp_E v := by
  unfold fp_E
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun x _ => ?_
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun i _ => ?_
  have h1 : u (x + unit i) + v (x + unit i) - (u x + v x) =
      (u (x + unit i) - u x) + (v (x + unit i) - v x) := by ring
  rw [h1]
  have h2 := norm_add_le (u (x + unit i) - u x) (v (x + unit i) - v x)
  have h3 := norm_nonneg ((u (x + unit i) - u x) + (v (x + unit i) - v x))
  nlinarith [sq_nonneg (‖u (x + unit i) - u x‖ - ‖v (x + unit i) - v x‖)]

theorem fp_E_smul {L : ℕ} [NeZero L] (c : ℂ) (u : Site L → ℂ) :
    fp_E (fun y => c * u y) = ‖c‖ ^ 2 * fp_E u := by
  unfold fp_E
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← mul_sub, norm_mul, mul_pow]

theorem fp_E_nonneg {L : ℕ} [NeZero L] (u : Site L → ℂ) : 0 ≤ fp_E u :=
  Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _

/-- `f` is an admissible source of size `N` -/
def fp_Adm {L : ℕ} [NeZero L] (f : Site L → ℂ) (N : ℝ) : Prop :=
  ∀ z : ℂ, ‖z‖ ≤ 1 / N → ∃ (u : Site L → ℂ) (s : ℂ),
    (∀ x, z * f x = fp_src u s x) ∧ (L : ℝ) ^ 3 * ‖s‖ ≤ 1 ∧ fp_E u ≤ 1

theorem fp_adm_of_src {L : ℕ} [NeZero L] {f : Site L → ℂ} {N : ℝ} (hN : 0 < N)
    (u : Site L → ℂ) (s : ℂ) (h : ∀ x, f x = fp_src u s x)
    (hs : (L : ℝ) ^ 3 * ‖s‖ ≤ N) (hE : fp_E u ≤ N ^ 2)
    (hsupp : (∀ x, sign x ≠ 1 → f x = 0) ∨ (∀ x, sign x = 1 → f x = 0)) : fp_Adm f N := by
  intro z hz
  have key : ∀ c : ℂ, ‖c‖ = ‖z‖ → (L : ℝ) ^ 3 * ‖c * s‖ ≤ 1 ∧ fp_E (fun y => c * u y) ≤ 1 := by
    intro c hc
    have hz0 := norm_nonneg z
    have hzN : ‖z‖ * N ≤ 1 := by
      rwa [le_div_iff₀ hN] at hz
    constructor
    · rw [norm_mul, hc]
      calc (L : ℝ) ^ 3 * (‖z‖ * ‖s‖) = ‖z‖ * ((L : ℝ) ^ 3 * ‖s‖) := by ring
        _ ≤ ‖z‖ * N := mul_le_mul_of_nonneg_left hs hz0
        _ ≤ 1 := hzN
    · rw [fp_E_smul, hc]
      calc ‖z‖ ^ 2 * fp_E u ≤ ‖z‖ ^ 2 * N ^ 2 := mul_le_mul_of_nonneg_left hE (sq_nonneg _)
        _ = (‖z‖ * N) ^ 2 := by ring
        _ ≤ 1 := pow_le_one₀ (mul_nonneg hz0 hN.le) hzN
  rcases hsupp with h0 | h0
  · refine ⟨fun y => starRingEnd ℂ z * u y, starRingEnd ℂ z * s, ?_, key _ (by simp)⟩
    intro x
    have hx := h x
    unfold fp_src at hx ⊢
    rw [fp_lap_smul, ← mul_add]
    by_cases h1 : sign x = 1
    · simp only [h1, ite_true] at hx ⊢
      rw [map_mul, Complex.conj_conj, hx]
    · have h2 := h0 x h1
      simp only [h1, ite_false] at hx ⊢
      rw [← hx, h2, mul_zero, mul_zero]
  · refine ⟨fun y => z * u y, z * s, ?_, key _ rfl⟩
    intro x
    have hx := h x
    unfold fp_src at hx ⊢
    rw [fp_lap_smul, ← mul_add]
    by_cases h1 : sign x = 1
    · have h2 := h0 x h1
      simp only [h1, ite_true] at hx ⊢
      rw [map_mul, ← hx, h2, mul_zero, mul_zero]
    · simp only [h1, ite_false] at hx ⊢
      rw [← hx]

/-- bound for the partition function with four admissible sources -/
theorem fp_Zt_bound {L : ℕ} [NeZero L] (hL : Even L) {f1 f2 f3 f4 : Site L → ℂ} {N1 N2 N3 N4 : ℝ}
    (h1 : fp_Adm f1 N1) (h2 : fp_Adm f2 N2) (h3 : fp_Adm f3 N3) (h4 : fp_Adm f4 N4)
    (z1 z2 z3 z4 : ℂ) (hz1 : ‖z1‖ ≤ 1 / N1) (hz2 : ‖z2‖ ≤ 1 / N2) (hz3 : ‖z3‖ ≤ 1 / N3)
    (hz4 : ‖z4‖ ≤ 1 / N4) :
    ‖Zt (fun x => 0 + z4 * f4 x + z3 * f3 x + z2 * f2 x + z1 * f1 x)‖ ≤ Zc L * Real.exp 12 := by
  obtain ⟨u1, s1, e1, S1, E1⟩ := h1 z1 hz1
  obtain ⟨u2, s2, e2, S2, E2⟩ := h2 z2 hz2
  obtain ⟨u3, s3, e3, S3, E3⟩ := h3 z3 hz3
  obtain ⟨u4, s4, e4, S4, E4⟩ := h4 z4 hz4
  have hf : (fun x => 0 + z4 * f4 x + z3 * f3 x + z2 * f2 x + z1 * f1 x) =
      fp_src (fun y => (u4 y + u3 y) + (u2 y + u1 y)) ((s4 + s3) + (s2 + s1)) := by
    funext x
    rw [fp_src_add (fun y => u4 y + u3 y) (fun y => u2 y + u1 y), fp_src_add, fp_src_add,
      e1, e2, e3, e4]
    ring
  have hE : fp_E (fun y => (u4 y + u3 y) + (u2 y + u1 y)) ≤ 16 := by
    have a1 := fp_E_add (fun y => u4 y + u3 y) (fun y => u2 y + u1 y)
    have a2 := fp_E_add u4 u3
    have a3 := fp_E_add u2 u1
    linarith
  have hZ : 0 ≤ Zc L := Nat.cast_nonneg _
  have hL3 : (0 : ℝ) ≤ (L : ℝ) ^ 3 := by positivity
  have hs : (L : ℝ) ^ 3 * ‖(s4 + s3) + (s2 + s1)‖ ≤ 4 := by
    have b1 : ‖(s4 + s3) + (s2 + s1)‖ ≤ (‖s4‖ + ‖s3‖) + (‖s2‖ + ‖s1‖) :=
      (norm_add_le _ _).trans (add_le_add (norm_add_le _ _) (norm_add_le _ _))
    calc (L : ℝ) ^ 3 * ‖(s4 + s3) + (s2 + s1)‖
        ≤ (L : ℝ) ^ 3 * ((‖s4‖ + ‖s3‖) + (‖s2‖ + ‖s1‖)) := mul_le_mul_of_nonneg_left b1 hL3
      _ ≤ 4 := by linarith
  have hpow : (1 + ‖(s4 + s3) + (s2 + s1)‖) ^ (L ^ 3) ≤ Real.exp 4 := by
    calc (1 + ‖(s4 + s3) + (s2 + s1)‖) ^ (L ^ 3)
        ≤ (Real.exp ‖(s4 + s3) + (s2 + s1)‖) ^ (L ^ 3) := by
          refine pow_le_pow_left₀ (by positivity) ?_ _
          rw [add_comm]
          exact Real.add_one_le_exp _
      _ = Real.exp ((L : ℝ) ^ 3 * ‖(s4 + s3) + (s2 + s1)‖) := by
          rw [← Real.exp_nat_mul]
          push_cast
          rfl
      _ ≤ Real.exp 4 := Real.exp_le_exp.mpr hs
  have hexp : Real.exp (fp_E (fun y => (u4 y + u3 y) + (u2 y + u1 y)) / 2) ≤ Real.exp 8 :=
    Real.exp_le_exp.mpr (by linarith)
  rw [hf]
  have hg := gauss_dom hL (fun y => (u4 y + u3 y) + (u2 y + u1 y)) ((s4 + s3) + (s2 + s1))
  refine hg.trans ?_
  calc Zc L * (1 + ‖(s4 + s3) + (s2 + s1)‖) ^ (L ^ 3) *
        Real.exp (fp_E (fun y => (u4 y + u3 y) + (u2 y + u1 y)) / 2)
      ≤ Zc L * Real.exp 4 * Real.exp 8 := by
        refine mul_le_mul (mul_le_mul_of_nonneg_left hpow hZ) hexp (Real.exp_pos _).le ?_
        exact mul_nonneg hZ (Real.exp_pos _).le
    _ = Zc L * Real.exp 12 := by
        rw [mul_assoc, ← Real.exp_add]
        norm_num

/-! ### the sublattice sign -/

theorem fp_sign_cases {L : ℕ} (x : Site L) : sign x = 1 ∨ sign x = -1 :=
  neg_one_pow_eq_or ℝ _

theorem fp_neg_one_pow_mod {L : ℕ} (hL : Even L) (m : ℕ) :
    ((-1 : ℝ)) ^ (m % L) = (-1) ^ m := by
  conv_rhs => rw [← Nat.div_add_mod m L, pow_add, pow_mul, hL.neg_one_pow, one_pow, one_mul]

theorem fp_sign_prod {L : ℕ} (x : Site L) : sign x = ∏ i, (-1 : ℝ) ^ (x i).val :=
  (Finset.prod_pow_eq_pow_sum _ _ _).symm

theorem fp_sign_add_unit {L : ℕ} [NeZero L] (hL : Even L) (x : Site L) (j : Fin 3) :
    sign (x + unit j) = - sign x := by
  have h1 : ∀ a : ZMod L, ((-1 : ℝ)) ^ (a + 1).val = - (-1) ^ a.val := by
    intro a
    rw [ZMod.val_add, ZMod.val_one_eq_one_mod, Nat.add_mod_mod, fp_neg_one_pow_mod hL, pow_succ]
    ring
  rw [fp_sign_prod, fp_sign_prod]
  fin_cases j <;> simp [Fin.prod_univ_three, unit, h1]

theorem fp_sign_sub_unit {L : ℕ} [NeZero L] (hL : Even L) (x : Site L) (j : Fin 3) :
    sign (x - unit j) = - sign x := by
  have h := fp_sign_add_unit hL (x - unit j) j
  rw [sub_add_cancel] at h
  rw [h, neg_neg]

/-! ### waves -/

/-- `e` is a character of the torus with unit step multipliers `α` -/
structure fp_Wave {L : ℕ} (e : Site L → ℂ) (α : Fin 3 → ℂ) : Prop where
  norm_one : ∀ j, ‖α j‖ = 1
  shift : ∀ x j, e (x + unit j) = α j * e x
  prod : ∀ x, e x = ∏ j, α j ^ (x j).val

/-- dispersion in terms of the multipliers -/
noncomputable def fp_ep (α : Fin 3 → ℂ) : ℝ := ∑ j, 2 * (1 - (α j).re)

theorem fp_Wave.norm_e {L : ℕ} {e : Site L → ℂ} {α : Fin 3 → ℂ} (h : fp_Wave e α) (x : Site L) :
    ‖e x‖ = 1 := by
  rw [h.prod, norm_prod]
  exact Finset.prod_eq_one fun j _ => by rw [norm_pow, h.norm_one, one_pow]

theorem fp_Wave.shift' {L : ℕ} {e : Site L → ℂ} {α : Fin 3 → ℂ} (h : fp_Wave e α) (x : Site L)
    (j : Fin 3) : e (x - unit j) = starRingEnd ℂ (α j) * e x := by
  have h1 := h.shift (x - unit j) j
  rw [sub_add_cancel] at h1
  have h2 : starRingEnd ℂ (α j) * α j = 1 := by
    rw [Complex.conj_mul', h.norm_one]
    norm_num
  rw [h1, ← mul_assoc, h2, one_mul]

theorem fp_Wave.conj {L : ℕ} {e : Site L → ℂ} {α : Fin 3 → ℂ} (h : fp_Wave e α) :
    fp_Wave (fun x => starRingEnd ℂ (e x)) (fun j => starRingEnd ℂ (α j)) where
  norm_one j := by rw [Complex.norm_conj, h.norm_one]
  shift x j := by simp only [h.shift, map_mul]
  prod x := by simp only [h.prod, map_prod, map_pow]

theorem fp_ep_conj (α : Fin 3 → ℂ) : fp_ep (fun j => starRingEnd ℂ (α j)) = fp_ep α := by
  simp only [fp_ep, Complex.conj_re]

theorem fp_re_bounds {a : ℂ} (h : ‖a‖ = 1) : -1 ≤ a.re ∧ a.re ≤ 1 := by
  have := Complex.abs_re_le_norm a
  rw [h] at this
  exact abs_le.mp this

theorem fp_eq_one {a : ℂ} (h : ‖a‖ = 1) (hr : a.re = 1) : a = 1 := by
  have h1 : a.re * a.re + a.im * a.im = 1 := by
    rw [← Complex.normSq_apply, Complex.normSq_eq_norm_sq, h, one_pow]
  have h2 : a.im = 0 := by
    rw [hr] at h1
    nlinarith
  exact Complex.ext (by simp [hr]) (by simp [h2])

theorem fp_eq_neg_one {a : ℂ} (h : ‖a‖ = 1) (hr : a.re = -1) : a = -1 := by
  have h1 : a.re * a.re + a.im * a.im = 1 := by
    rw [← Complex.normSq_apply, Complex.normSq_eq_norm_sq, h, one_pow]
  have h2 : a.im = 0 := by
    rw [hr] at h1
    nlinarith
  exact Complex.ext (by simp [hr]) (by simp [h2])

theorem fp_ep_nonneg {α : Fin 3 → ℂ} (h : ∀ j, ‖α j‖ = 1) : 0 ≤ fp_ep α := by
  refine Finset.sum_nonneg fun j _ => ?_
  have := (fp_re_bounds (h j)).2
  linarith

theorem fp_ep_le {α : Fin 3 → ℂ} (h : ∀ j, ‖α j‖ = 1) : fp_ep α ≤ 12 := by
  unfold fp_ep
  rw [Fin.sum_univ_three]
  have h0 := (fp_re_bounds (h 0)).1
  have h1 := (fp_re_bounds (h 1)).1
  have h2 := (fp_re_bounds (h 2)).1
  linarith

theorem fp_Wave.eq_one {L : ℕ} {e : Site L → ℂ} {α : Fin 3 → ℂ} (h : fp_Wave e α)
    (h0 : fp_ep α = 0) (x : Site L) : e x = 1 := by
  have h1 : ∀ j, α j = 1 := by
    intro j
    have h2 := (Finset.sum_eq_zero_iff_of_nonneg (s := (univ : Finset (Fin 3)))
      (f := fun j => 2 * (1 - (α j).re)) (fun j _ => by
        have := (fp_re_bounds (h.norm_one j)).2
        linarith)).mp h0 j (Finset.mem_univ j)
    exact fp_eq_one (h.norm_one j) (by linarith)
  rw [h.prod]
  exact Finset.prod_eq_one fun j _ => by rw [h1, one_pow]

theorem fp_Wave.eq_sign {L : ℕ} {e : Site L → ℂ} {α : Fin 3 → ℂ} (h : fp_Wave e α)
    (h0 : fp_ep α = 12) (x : Site L) : e x = (sign x : ℂ) := by
  have h1 : ∀ j, α j = -1 := by
    unfold fp_ep at h0
    rw [Fin.sum_univ_three] at h0
    have b0 := (fp_re_bounds (h.norm_one 0)).1
    have b1 := (fp_re_bounds (h.norm_one 1)).1
    have b2 := (fp_re_bounds (h.norm_one 2)).1
    intro j
    refine fp_eq_neg_one (h.norm_one j) ?_
    fin_cases j
    · show (α 0).re = -1
      linarith
    · show (α 1).re = -1
      linarith
    · show (α 2).re = -1
      linarith
  rw [h.prod, fp_sign_prod]
  push_cast
  exact Finset.prod_congr rfl fun j _ => by rw [h1]

/-- the Laplacian of a wave and its staggered partner -/
theorem fp_lap_wave {L : ℕ} [NeZero L] (hL : Even L) {e : Site L → ℂ} {α : Fin 3 → ℂ}
    (h : fp_Wave e α) (a b : ℝ) (x : Site L) :
    lap (fun y => ((a : ℂ) + b * (sign y : ℂ)) * e y) x =
      -(((a * fp_ep α + b * sign x * (12 - fp_ep α) : ℝ)) : ℂ) * e x := by
  unfold lap fp_ep
  have h1 : ∀ i : Fin 3, ((a : ℂ) + b * (sign (x + unit i) : ℂ)) * e (x + unit i) +
      ((a : ℂ) + b * (sign (x - unit i) : ℂ)) * e (x - unit i) -
        2 * (((a : ℂ) + b * (sign x : ℂ)) * e x) =
      (((a - b * sign x) * (2 * (α i).re) - 2 * (a + b * sign x) : ℝ) : ℂ) * e x := by
    intro i
    rw [fp_sign_add_unit hL, fp_sign_sub_unit hL, h.shift, h.shift']
    have h2 := Complex.add_conj (α i)
    push_cast at h2 ⊢
    linear_combination ((a : ℂ) - b * (sign x : ℂ)) * e x * h2
  simp only [h1]
  rw [← Finset.sum_mul, Fin.sum_univ_three, Fin.sum_univ_three]
  push_cast
  ring

/-- the gradient energy of a wave and its staggered partner -/
theorem fp_E_wave {L : ℕ} [NeZero L] (hL : Even L) {e : Site L → ℂ} {α : Fin 3 → ℂ}
    (h : fp_Wave e α) (a b : ℝ) :
    fp_E (fun y => ((a : ℂ) + b * (sign y : ℂ)) * e y) =
      (L : ℝ) ^ 3 * (a ^ 2 * fp_ep α + b ^ 2 * (12 - fp_ep α)) := by
  unfold fp_E
  have h1 : ∀ (x : Site L) (i : Fin 3),
      ‖((a : ℂ) + b * (sign (x + unit i) : ℂ)) * e (x + unit i) -
        ((a : ℂ) + b * (sign x : ℂ)) * e x‖ ^ 2 =
      a ^ 2 * (2 * (1 - (α i).re)) + b ^ 2 * (4 - 2 * (1 - (α i).re)) := by
    intro x i
    rw [fp_sign_add_unit hL, h.shift]
    have h2 : ((a : ℂ) + b * ((- sign x : ℝ) : ℂ)) * (α i * e x) -
        ((a : ℂ) + b * (sign x : ℂ)) * e x =
        (((a - b * sign x : ℝ) : ℂ) * α i - ((a + b * sign x : ℝ) : ℂ)) * e x := by
      push_cast
      ring
    rw [h2, norm_mul, h.norm_e, mul_one, Complex.sq_norm, Complex.normSq_apply]
    have h3 : (α i).re * (α i).re + (α i).im * (α i).im = 1 := by
      rw [← Complex.normSq_apply, Complex.normSq_eq_norm_sq, h.norm_one, one_pow]
    have h4 : sign x * sign x = 1 := by
      rcases fp_sign_cases x with h5 | h5 <;> rw [h5] <;> norm_num
    simp only [Complex.sub_re, Complex.sub_im, Complex.mul_re, Complex.mul_im, Complex.ofReal_re,
      Complex.ofReal_im, zero_mul, sub_zero, add_zero]
    linear_combination (a - b * sign x) ^ 2 * h3 + (2 * b ^ 2 + 2 * b ^ 2 * (α i).re) * h4
  simp only [h1]
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fun, ZMod.card, Fintype.card_fin,
    nsmul_eq_mul]
  unfold fp_ep
  rw [Fin.sum_univ_three, Fin.sum_univ_three]
  push_cast
  ring

/-! ### potentials for waves on one sublattice -/

/-- the size of a source in terms of its dispersion -/
noncomputable def fp_N (L : ℕ) (w : ℝ) : ℝ :=
  if w = 0 ∨ w = 12 then (L : ℝ) ^ 3 else
    Real.sqrt ((L : ℝ) ^ 3) * (1 / Real.sqrt w + 1 / Real.sqrt (12 - w))

theorem fp_one_le_cube (L : ℕ) [NeZero L] : (1 : ℝ) ≤ (L : ℝ) ^ 3 := by
  have h : (1 : ℝ) ≤ (L : ℝ) := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr (NeZero.ne L)
  exact one_le_pow₀ h

theorem fp_N_pos (L : ℕ) [NeZero L] {w : ℝ} (h0 : 0 ≤ w) (h1 : w ≤ 12) : 0 < fp_N L w := by
  have hL := fp_one_le_cube L
  unfold fp_N
  split_ifs with h
  · linarith
  · push Not at h
    have h2 : 0 < w := lt_of_le_of_ne h0 (Ne.symm h.1)
    have h3 : 0 < 12 - w := sub_pos.mpr (lt_of_le_of_ne h1 h.2)
    positivity

theorem fp_wave_src {L : ℕ} [NeZero L] (hL : Even L) {e : Site L → ℂ} {α : Fin 3 → ℂ}
    (h : fp_Wave e α) {σ : ℝ} (hσ : σ = 1 ∨ σ = -1) :
    ∃ (u : Site L → ℂ) (s : ℂ), (∀ x, lap u x + s = if sign x = σ then e x else 0) ∧
      (L : ℝ) ^ 3 * ‖s‖ ≤ fp_N L (fp_ep α) ∧ fp_E u ≤ fp_N L (fp_ep α) ^ 2 := by
  have hL1 := fp_one_le_cube L
  have hσ2 : σ * σ = 1 := by rcases hσ with h1 | h1 <;> rw [h1] <;> norm_num
  have hs2 : ∀ x : Site L, sign x * sign x = 1 := by
    intro x
    rcases fp_sign_cases x with h5 | h5 <;> rw [h5] <;> norm_num
  have hval : ∀ x, (if sign x = σ then e x else 0) = (((1 + σ * sign x) / 2 : ℝ) : ℂ) * e x := by
    intro x
    split_ifs with h1
    · rw [h1, hσ2]
      norm_num
    · have h2 : σ * sign x = -1 := by
        rcases hσ with h3 | h3 <;> rcases fp_sign_cases x with h4 | h4 <;> rw [h3, h4] at h1 ⊢ <;>
          first
            | exact absurd rfl h1
            | norm_num
      rw [h2]
      norm_num
  have hcube : (L : ℝ) ^ 3 / 48 ≤ ((L : ℝ) ^ 3) ^ 2 := by nlinarith
  by_cases h0 : fp_ep α = 0
  · refine ⟨fun y => (((0 : ℝ) : ℂ) + ((-σ / 24 : ℝ) : ℂ) * (sign y : ℂ)) * e y, 1 / 2, ?_, ?_, ?_⟩
    · intro x
      rw [fp_lap_wave hL h, hval, h.eq_one h0, h0]
      push_cast
      ring
    · have : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by norm_num
      rw [this, fp_N, ite_eq_left (Or.inl h0)]
      linarith
    · rw [fp_E_wave hL h, h0, fp_N, ite_eq_left (Or.inl rfl)]
      refine le_trans (le_of_eq ?_) hcube
      linear_combination (L : ℝ) ^ 3 / 48 * hσ2
  by_cases h12 : fp_ep α = 12
  · refine ⟨fun y => (((-1 / 24 : ℝ) : ℂ) + ((0 : ℝ) : ℂ) * (sign y : ℂ)) * e y,
      ((σ / 2 : ℝ) : ℂ), ?_, ?_, ?_⟩
    · intro x
      rw [fp_lap_wave hL h, hval, h.eq_sign h12, h12]
      have h5 : ((sign x : ℝ) : ℂ) * ((sign x : ℝ) : ℂ) = 1 := by
        rw [← Complex.ofReal_mul, hs2, Complex.ofReal_one]
      push_cast
      linear_combination -(σ : ℂ) / 2 * h5
    · have : ‖((σ / 2 : ℝ) : ℂ)‖ = 1 / 2 := by
        rw [Complex.norm_real]
        rcases hσ with h3 | h3 <;> rw [h3] <;> norm_num
      rw [this, fp_N, ite_eq_left (Or.inr h12)]
      linarith
    · rw [fp_E_wave hL h, h12, fp_N, ite_eq_left (Or.inr rfl)]
      refine le_trans (le_of_eq ?_) hcube
      ring
  · have hp : 0 < fp_ep α := lt_of_le_of_ne (fp_ep_nonneg h.norm_one) (Ne.symm h0)
    have hq : 0 < 12 - fp_ep α := sub_pos.mpr (lt_of_le_of_ne (fp_ep_le h.norm_one) h12)
    generalize hw : fp_ep α = w at h0 h12 hp hq
    refine ⟨fun y => (((-1 / (2 * w) : ℝ) : ℂ) + ((-σ / (2 * (12 - w)) : ℝ) : ℂ) *
      (sign y : ℂ)) * e y, 0, ?_, ?_, ?_⟩
    · intro x
      rw [fp_lap_wave hL h, hval, hw, add_zero]
      have h6 : -(-1 / (2 * w) * w + -σ / (2 * (12 - w)) * sign x * (12 - w)) =
          (1 + σ * sign x) / 2 := by
        field_simp
        ring
      rw [← Complex.ofReal_neg, h6]
    · rw [norm_zero, mul_zero]
      exact (fp_N_pos L hp.le (by linarith)).le
    · rw [fp_E_wave hL h, hw, fp_N, ite_eq_right (by push Not; exact ⟨h0, h12⟩), mul_pow,
        Real.sq_sqrt (by positivity)]
      refine mul_le_mul_of_nonneg_left ?_ (by positivity)
      have h7 : (1 / Real.sqrt w) ^ 2 = 1 / w := by
        rw [div_pow, Real.sq_sqrt hp.le, one_pow]
      have h8 : (1 / Real.sqrt (12 - w)) ^ 2 = 1 / (12 - w) := by
        rw [div_pow, Real.sq_sqrt hq.le, one_pow]
      have h9 : 0 ≤ (1 / Real.sqrt w) * (1 / Real.sqrt (12 - w)) := by positivity
      have h10 : (-1 / (2 * w)) ^ 2 * w + (-σ / (2 * (12 - w))) ^ 2 * (12 - w) =
          (1 / w + 1 / (12 - w)) / 4 := by
        have hq' : 12 - w ≠ 0 := hq.ne'
        have hp' : w ≠ 0 := hp.ne'
        have t1 : (-1 / (2 * w)) ^ 2 * w = 1 / w / 4 := by
          field_simp
          norm_num
        have t2 : (-σ / (2 * (12 - w))) ^ 2 * (12 - w) = 1 / (12 - w) / 4 := by
          have t3 : (-σ / (2 * (12 - w))) ^ 2 = (σ * σ) / (2 * (12 - w)) ^ 2 := by
            rw [div_pow]
            congr 1
            ring
          rw [t3, hσ2]
          field_simp
          norm_num
        rw [t1, t2]
        ring
      rw [h10]
      have h11 : 0 ≤ 1 / w := by positivity
      have h12' : 0 ≤ 1 / (12 - w) := by positivity
      nlinarith

/-! ### plane waves -/

theorem fp_pw_wave {L : ℕ} [NeZero L] (k : Site L) :
    fp_Wave (fun x => pw k x) (fun j => ZMod.stdAddChar (k j)) where
  norm_one j := AddChar.norm_apply _ _
  shift x j := by
    unfold pw
    rw [← AddChar.map_add_eq_mul]
    congr 1
    have h1 : ∀ i, k i * (x + unit j : Site L) i = k i * x i + k i * (unit j : Site L) i := by
      intro i
      rw [Pi.add_apply, mul_add]
    have h2 : ∑ i, k i * (unit j : Site L) i = k j := by
      simp [unit, Pi.single_apply]
    rw [Finset.sum_congr rfl fun i _ => h1 i, Finset.sum_add_distrib, h2, add_comm]
  prod x := by
    have h1 : ∀ j, (ZMod.stdAddChar (k j) : ℂ) ^ (x j).val = ZMod.stdAddChar (k j * x j) := by
      intro j
      rw [← AddChar.map_nsmul_eq_pow]
      congr 1
      rw [nsmul_eq_mul, ZMod.natCast_zmod_val, mul_comm]
    unfold pw
    rw [Fin.prod_univ_three, Fin.sum_univ_three, AddChar.map_add_eq_mul, AddChar.map_add_eq_mul,
      h1, h1, h1]

theorem fp_ep_pw {L : ℕ} [NeZero L] (k : Site L) :
    fp_ep (fun j => ZMod.stdAddChar (k j)) = ep3 k := by
  unfold fp_ep ep3
  refine Finset.sum_congr rfl fun j _ => ?_
  have h1 : (ZMod.stdAddChar (k j) : ℂ) =
      Complex.exp (((2 * Real.pi * (k j).val / L : ℝ) : ℂ) * Complex.I) := by
    rw [ZMod.stdAddChar_apply, ZMod.toCircle_apply]
    congr 1
    push_cast
    ring
  show 2 * (1 - (ZMod.stdAddChar (k j) : ℂ).re) = _
  rw [h1, Complex.exp_ofReal_mul_I_re]

theorem fp_NN_eq {L : ℕ} [NeZero L] (k : Site L) : NN k = fp_N L (ep3 k) := rfl

theorem fp_NN_pos {L : ℕ} [NeZero L] (k : Site L) : 0 < NN k := by
  rw [fp_NN_eq, ← fp_ep_pw]
  exact fp_N_pos L (fp_ep_nonneg (fp_pw_wave k).norm_one) (fp_ep_le (fp_pw_wave k).norm_one)

theorem fp_adm_pw_even {L : ℕ} [NeZero L] (hL : Even L) (k : Site L) :
    fp_Adm (fun x => if sign x = 1 then pw k x else 0) (NN k) := by
  obtain ⟨u, s, h1, h2, h3⟩ := fp_wave_src hL (fp_pw_wave k).conj (σ := 1) (Or.inl rfl)
  rw [fp_ep_conj, fp_ep_pw, ← fp_NN_eq] at h2 h3
  refine fp_adm_of_src (fp_NN_pos k) u s ?_ h2 h3 (Or.inl fun x hx => ite_eq_right hx)
  intro x
  unfold fp_src
  rw [h1]
  by_cases hx : sign x = 1
  · simp only [hx, ite_true, Complex.conj_conj]
  · simp only [hx, ite_false]

theorem fp_adm_pw_odd {L : ℕ} [NeZero L] (hL : Even L) (k : Site L) :
    fp_Adm (fun x => if sign x = -1 then pw k x else 0) (NN k) := by
  obtain ⟨u, s, h1, h2, h3⟩ := fp_wave_src hL (fp_pw_wave k) (σ := -1) (Or.inr rfl)
  rw [fp_ep_pw, ← fp_NN_eq] at h2 h3
  have hne : ∀ x : Site L, sign x = 1 → ¬ sign x = -1 := by
    intro x hx hx'
    rw [hx] at hx'
    norm_num at hx'
  refine fp_adm_of_src (fp_NN_pos k) u s ?_ h2 h3
    (Or.inr fun x hx => ite_eq_right (hne x hx))
  intro x
  unfold fp_src
  rw [h1]
  by_cases hx : sign x = 1
  · rw [ite_eq_right (hne x hx), ite_eq_left hx, map_zero]
  · rw [ite_eq_right hx]

/-- four-point bound for plane waves on alternating sublattices -/
theorem fourpt_pw : ∃ C : ℝ, 0 < C ∧ ∀ (L : ℕ) [NeZero L], Even L → ∀ k1 k2 k3 k4 : Site L,
    ‖∑ x1 : Site L, ∑ x2 : Site L, ∑ x3 : Site L, ∑ x4 : Site L,
      (if sign x1 = 1 ∧ sign x2 = -1 ∧ sign x3 = 1 ∧ sign x4 = -1 then
        pw k1 x1 * pw k2 x2 * pw k3 x3 * pw k4 x4 else 0) * (Zp [x1, x2, x3, x4] : ℂ)‖ ≤
      C * Zc L * NN k1 * NN k2 * NN k3 * NN k4 := by
  refine ⟨Real.exp 12, Real.exp_pos _, ?_⟩
  intro L _ hL k1 k2 k3 k4
  have p1 := fp_NN_pos k1
  have p2 := fp_NN_pos k2
  have p3 := fp_NN_pos k3
  have p4 := fp_NN_pos k4
  have hm := fp_multilin (fun x => if sign x = 1 then pw k1 x else 0)
    (fun x => if sign x = -1 then pw k2 x else 0) (fun x => if sign x = 1 then pw k3 x else 0)
    (fun x => if sign x = -1 then pw k4 x else 0)
    (one_div_pos.mpr p1) (one_div_pos.mpr p2) (one_div_pos.mpr p3) (one_div_pos.mpr p4)
    (fun z1 z2 z3 z4 h1 h2 h3 h4 => fp_Zt_bound hL (fp_adm_pw_even hL k1) (fp_adm_pw_odd hL k2)
      (fp_adm_pw_even hL k3) (fp_adm_pw_odd hL k4) z1 z2 z3 z4 h1 h2 h3 h4)
  have hr : Zc L * Real.exp 12 / (1 / NN k1) / (1 / NN k2) / (1 / NN k3) / (1 / NN k4) =
      Real.exp 12 * Zc L * NN k1 * NN k2 * NN k3 * NN k4 := by
    simp only [one_div, div_inv_eq_mul]
    ring
  rw [hr] at hm
  refine le_trans (le_of_eq ?_) hm
  congr 1
  refine Finset.sum_congr rfl fun x1 _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun x2 _ => ?_
  rw [Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun x3 _ => ?_
  rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun x4 _ => ?_
  by_cases a1 : sign x1 = 1
  · by_cases a2 : sign x2 = -1
    · by_cases a3 : sign x3 = 1
      · by_cases a4 : sign x4 = -1
        · rw [ite_eq_left ⟨a1, a2, a3, a4⟩, ite_eq_left a1, ite_eq_left a2, ite_eq_left a3,
            ite_eq_left a4]
          ring
        · rw [ite_eq_right (fun h => a4 h.2.2.2), ite_eq_right a4]
          ring
      · rw [ite_eq_right (fun h => a3 h.2.2.1), ite_eq_right a3]
        ring
    · rw [ite_eq_right (fun h => a2 h.2.1), ite_eq_right a2]
      ring
  · rw [ite_eq_right (fun h => a1 h.1), ite_eq_right a1]
    ring

end D3

end

/-! ### part LR -/
section

open Finset Matrix Dimer3D Classical

namespace D3

/-! ### scalar inequalities -/

/-- geometric sum with a root of unity -/
theorem lr_geom (L : ℕ) (ζ : ℂ) (h1 : ‖ζ‖ = 1) (h2 : ζ ^ L = 1) (r : ℝ) :
    (1 - 2 * r * ζ.re + r ^ 2) * ∑ t ∈ range L, (ζ ^ t).re * (r ^ (t + 1) + r ^ (L - t + 1)) =
      r * (1 - r ^ L) * (1 - r ^ 2) := by
  have hz : ζ * (starRingEnd ℂ) ζ = 1 := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, h1]; norm_num
  have e1 : (∑ t ∈ range L, ((r:ℂ) * ζ) ^ t) * ((r:ℂ) * ζ - 1) = (r:ℂ)^L - 1 := by
    rw [geom_sum_mul, mul_pow, h2, mul_one]
  have e2 : (∑ t ∈ range L, ζ ^ t * (r:ℂ) ^ (L - 1 - t)) * (ζ - r) = 1 - (r:ℂ)^L := by
    rw [geom_sum₂_mul, h2]
  have e3 : ∑ t ∈ range L, ζ ^ t * ((r:ℂ) ^ (t + 1) + (r:ℂ) ^ (L - t + 1)) =
      r * (∑ t ∈ range L, ((r:ℂ) * ζ) ^ t) + r^2 * ∑ t ∈ range L, ζ ^ t * (r:ℂ) ^ (L - 1 - t) := by
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    refine sum_congr rfl fun t ht => ?_
    have h : L - t + 1 = (L - 1 - t) + 2 := by have := mem_range.1 ht; omega
    rw [h]; ring
  have e4 : (ζ.re : ℂ) = (ζ + (starRingEnd ℂ) ζ) / 2 := Complex.re_eq_add_conj ζ
  have e5 : ((1 - 2 * r * ζ.re + r ^ 2 : ℝ) : ℂ) *
      ∑ t ∈ range L, ζ ^ t * ((r:ℂ) ^ (t + 1) + (r:ℂ) ^ (L - t + 1)) =
      ((r * (1 - r ^ L) * (1 - r ^ 2) : ℝ) : ℂ) := by
    rw [e3]
    push_cast
    rw [e4]
    linear_combination (-(r:ℂ) * (1 - r * (starRingEnd ℂ) ζ)) * e1 +
      ((r:ℂ) ^ 2 * ((starRingEnd ℂ) ζ - r)) * e2 -
      ((r:ℂ) ^ 3 * (∑ t ∈ range L, ((r:ℂ) * ζ) ^ t) +
        (r:ℂ) ^ 2 * ∑ t ∈ range L, ζ ^ t * (r:ℂ) ^ (L - 1 - t)) * hz
  have e6 := congrArg Complex.re e5
  rw [Complex.re_ofReal_mul, Complex.ofReal_re, Complex.re_sum] at e6
  rw [← e6]
  congr 1
  refine sum_congr rfl fun t _ => ?_
  have h : ((r:ℂ) ^ (t + 1) + (r:ℂ) ^ (L - t + 1)) = ((r ^ (t + 1) + r ^ (L - t + 1) : ℝ) : ℂ) := by
    push_cast; ring
  rw [h, Complex.re_mul_ofReal]

theorem lr_geom_one (L : ℕ) (r : ℝ) :
    (1 - r) ^ 2 * ∑ t ∈ range L, (r ^ (t + 1) + r ^ (L - t + 1)) =
      r * (1 - r ^ L) * (1 - r ^ 2) := by
  have h := lr_geom L 1 (by simp) (by simp) r
  simp only [one_pow, Complex.one_re, one_mul, mul_one] at h
  rw [← h]; ring

theorem lr_pow_lt_one {r : ℝ} (hr : r ∈ Set.Ioo (-1 : ℝ) 1) {L : ℕ} (hL : 0 < L) : r ^ L < 1 := by
  have h1 : |r| < 1 := abs_lt.2 ⟨hr.1, hr.2⟩
  calc r ^ L ≤ |r ^ L| := le_abs_self _
    _ = |r| ^ L := abs_pow _ _
    _ < 1 := pow_lt_one₀ (abs_nonneg _) h1 hL.ne'

/-- scalar inequality behind the infrared bound -/
theorem lr_scal_c (L : ℕ) (hL : 0 < L) (ζ : ℂ) (h1 : ‖ζ‖ = 1) (h2 : ζ ^ L = 1) (v : ℝ)
    (r : ℝ) (hr : r ∈ Set.Ioo (-1 : ℝ) 1) :
    0 ≤ (2 * (1 - ζ.re) * v ^ 2) * (1 - r ^ L) * (1 - r ^ 2) +
      ∑ t ∈ range L, (1 - (1 + 2 * (1 - ζ.re) * v) ^ 2 * (ζ ^ t).re) * (r ^ (t + 1) + r ^ (L - t + 1)) := by
  have g1 := lr_geom L ζ h1 h2 r
  have g2 := lr_geom_one L r
  have hs : ∑ t ∈ range L, (1 - (1 + 2 * (1 - ζ.re) * v) ^ 2 * (ζ ^ t).re) * (r ^ (t + 1) + r ^ (L - t + 1)) =
      ∑ t ∈ range L, (r ^ (t + 1) + r ^ (L - t + 1)) - (1 + 2 * (1 - ζ.re) * v) ^ 2 *
        ∑ t ∈ range L, (ζ ^ t).re * (r ^ (t + 1) + r ^ (L - t + 1)) := by
    rw [mul_sum, ← sum_sub_distrib]
    refine sum_congr rfl fun t _ => ?_
    ring
  rw [hs]
  set S := ∑ t ∈ range L, (ζ ^ t).re * (r ^ (t + 1) + r ^ (L - t + 1))
  set S1 := ∑ t ∈ range L, (r ^ (t + 1) + r ^ (L - t + 1))
  have hre : |ζ.re| ≤ 1 := by rw [← h1]; exact Complex.abs_re_le_norm ζ
  have hre1 := (abs_le.1 hre).1
  have hre2 := (abs_le.1 hre).2
  have hy : 0 < (1 - r) ^ 2 := by have := hr.2; exact pow_pos (by linarith) 2
  have hD : 0 < 1 - 2 * r * ζ.re + r ^ 2 := by
    rcases le_total 0 r with h | h
    · have := hr.2
      nlinarith [mul_nonneg h (sub_nonneg.2 hre2), sq_nonneg (1 - r)]
    · have h3 : 0 < (1 + r) ^ 2 := pow_pos (by linarith [hr.1]) 2
      nlinarith [mul_nonneg (neg_nonneg.2 h) (by linarith : (0:ℝ) ≤ 1 + ζ.re)]
  have hN : 0 < (1 - r ^ L) * (1 - r ^ 2) :=
    mul_pos (by linarith [lr_pow_lt_one hr hL]) (by linarith [lr_pow_lt_one hr (by norm_num : 0 < 2)])
  set c := ζ.re
  set N := r ^ L
  have key : (2 * (1 - c) * v ^ 2 * (1 - N) * (1 - r ^ 2) + (S1 - (1 + 2 * (1 - c) * v) ^ 2 * S)) *
      ((1 - r) ^ 2 * (1 - 2 * r * c + r ^ 2)) =
      ((1 - N) * (1 - r ^ 2)) * (2 * (1 - c)) * (v * (1 - r) ^ 2 - r) ^ 2 := by
    linear_combination (1 - 2 * r * c + r ^ 2) * g2 - ((1 + 2 * (1 - c) * v) ^ 2 * (1 - r) ^ 2) * g1
  have h5 : 0 ≤ (2 * (1 - c) * v ^ 2 * (1 - N) * (1 - r ^ 2) + (S1 - (1 + 2 * (1 - c) * v) ^ 2 * S)) *
      ((1 - r) ^ 2 * (1 - 2 * r * c + r ^ 2)) := by
    rw [key]
    exact mul_nonneg (mul_nonneg hN.le (by linarith)) (sq_nonneg _)
  exact nonneg_of_mul_nonneg_left h5 (mul_pos hy hD)

theorem lr_bern (ρ : ℝ) (h0 : 0 ≤ ρ) (h1 : ρ ≤ 1) (l : ℕ) :
    (l : ℝ) * ρ ^ l * (1 - ρ) ≤ ρ * (1 - ρ ^ l) := by
  induction l with
  | zero => simp
  | succ n ih =>
    push_cast
    have h2 : ρ ^ (n + 1) ≤ ρ := by
      calc ρ ^ (n + 1) ≤ ρ ^ 1 := pow_le_pow_of_le_one h0 h1 (by omega)
        _ = ρ := pow_one ρ
    have h3 := mul_le_mul_of_nonneg_left ih h0
    have h4 := mul_le_mul_of_nonneg_right h2 (by linarith : 0 ≤ 1 - ρ)
    rw [pow_succ] at *
    nlinarith

/-- scalar inequality behind the equal time bound -/
theorem lr_scal_d (l : ℕ) (hl : 0 < l) (a : ℝ) (ha : 1 ≤ a) (r : ℝ) (hr : r ∈ Set.Ioo (-1 : ℝ) 1) :
    0 ≤ (((a - 1 / a) + (1 - a ^ 2) * ((a ^ 2 + 1) / (2 * a ^ 3))) / 4 + 1 / (4 * ((2 * l : ℕ) : ℝ))) *
        (1 - r ^ (2 * l)) * (1 - r ^ 2) +
      ∑ t ∈ range (2 * l), (((a ^ 2 + 1) / (2 * a ^ 3) + 1 / ((2 * l : ℕ) : ℝ)) - if t = 0 then 1 else 0) *
        (r ^ (t + 1) + r ^ (2 * l - t + 1)) := by
  have g2 := lr_geom_one (2 * l) r
  have hs : ∑ t ∈ range (2 * l), (((a ^ 2 + 1) / (2 * a ^ 3) + 1 / ((2 * l : ℕ) : ℝ)) - if t = 0 then 1 else 0) *
        (r ^ (t + 1) + r ^ (2 * l - t + 1)) =
      ((a ^ 2 + 1) / (2 * a ^ 3) + 1 / ((2 * l : ℕ) : ℝ)) * ∑ t ∈ range (2 * l), (r ^ (t + 1) + r ^ (2 * l - t + 1))
       - (r + r * r ^ (2 * l)) := by
    simp only [sub_mul, sum_sub_distrib, ← mul_sum]
    congr 1
    simp only [ite_mul, one_mul, zero_mul]
    rw [sum_ite_eq' (range (2 * l)) 0, ite_eq_left (mem_range.2 (by omega))]
    simp only [zero_add, pow_one, Nat.sub_zero]
    ring
  rw [hs]
  set S1 := ∑ t ∈ range (2 * l), (r ^ (t + 1) + r ^ (2 * l - t + 1))
  have hr1 := hr.1
  have hr2 := hr.2
  have hy : 0 < 1 - r := by linarith
  have hy' : 0 < 1 + r := by linarith
  have hq : 0 < 1 - r ^ 2 := by nlinarith
  have hR1 : r ^ (2 * l) < 1 := lr_pow_lt_one hr (by omega)
  have hR0 : 0 ≤ r ^ (2 * l) := by rw [pow_mul]; positivity
  have hb := lr_bern (r ^ 2) (sq_nonneg r) (by linarith) l
  rw [← pow_mul] at hb
  set R := r ^ (2 * l)
  have hl' : (0:ℝ) < l := by exact_mod_cast hl
  have ha0 : 0 < a := by linarith
  have hS1 : S1 = r * (1 - R) * (1 - r ^ 2) / (1 - r) ^ 2 := by
    rw [eq_div_iff (by positivity)]; linarith
  -- the concave part
  have main : r / (1 - r ^ 2) ≤ ((a - 1 / a) + (1 - a ^ 2) * ((a ^ 2 + 1) / (2 * a ^ 3))) / 4 +
      ((a ^ 2 + 1) / (2 * a ^ 3)) * (r / (1 - r) ^ 2) := by
    have hw : 0 < (1 + r) / (1 - r) := div_pos hy' hy
    have e : ((a - 1 / a) + (1 - a ^ 2) * ((a ^ 2 + 1) / (2 * a ^ 3))) / 4 +
      ((a ^ 2 + 1) / (2 * a ^ 3)) * (r / (1 - r) ^ 2) - r / (1 - r ^ 2) =
      ((1 + r) / (1 - r) - a) ^ 2 * ((a ^ 2 + 1) * ((1 + r) / (1 - r)) + 2 * a) /
        (8 * a ^ 3 * ((1 + r) / (1 - r))) := by
      have h1 : (1 - r ^ 2) = (1 - r) * (1 + r) := by ring
      rw [h1]
      field_simp
      ring
    have : 0 ≤ ((1 + r) / (1 - r) - a) ^ 2 * ((a ^ 2 + 1) * ((1 + r) / (1 - r)) + 2 * a) /
        (8 * a ^ 3 * ((1 + r) / (1 - r))) := by positivity
    linarith
  -- the finite size remainder
  have rem : 2 * r * R ≤ ((1 - R) * (1 - r ^ 2)) * ((1 + r) ^ 2 / (4 * (2 * l) * (1 - r) ^ 2)) := by
    rcases le_total r 0 with h | h
    · have h1 : 2 * r * R ≤ 0 := by nlinarith
      have h2 : 0 ≤ ((1 - R) * (1 - r ^ 2)) * ((1 + r) ^ 2 / (4 * (2 * l) * (1 - r) ^ 2)) := by
        have : 0 < 1 - R := by linarith
        positivity
      linarith
    · rw [mul_div_assoc', le_div_iff₀ (by positivity)]
      have h1 : 16 * r * (1 - r) ^ 2 * (l * R * (1 - r ^ 2)) ≤ 16 * r * (1 - r) ^ 2 * (r ^ 2 * (1 - R)) :=
        mul_le_mul_of_nonneg_left hb (by positivity)
      have h2 : 16 * r ^ 3 ≤ (1 + r) ^ 4 := by nlinarith [sq_nonneg (1 - r), sq_nonneg (1 + r), mul_nonneg h hy.le, mul_nonneg (mul_nonneg h h) hy.le, sq_nonneg (r^2 - 1), sq_nonneg (r - r^2)]
      have h3 : 16 * r * (1 - r) ^ 2 * (r ^ 2 * (1 - R)) ≤ (1 + r) ^ 4 * ((1 - r) ^ 2 * (1 - R)) := by
        have h4 : 0 ≤ (1 - r) ^ 2 * (1 - R) := mul_nonneg (sq_nonneg _) (by linarith)
        have h5 := mul_le_mul_of_nonneg_right h2 h4
        calc _ = 16 * r ^ 3 * ((1 - r) ^ 2 * (1 - R)) := by ring
          _ ≤ _ := h5
      have h6 : (2 * r * R * (4 * (2 * l) * (1 - r) ^ 2)) * (1 - r ^ 2) ≤
          ((1 - R) * (1 - r ^ 2) * (1 + r) ^ 2) * (1 - r ^ 2) := by
        calc _ = 16 * r * (1 - r) ^ 2 * (l * R * (1 - r ^ 2)) := by ring
          _ ≤ _ := h1
          _ ≤ _ := h3
          _ = _ := by ring
      exact le_of_mul_le_mul_right h6 hq
  have hNN : 0 < (1 - R) * (1 - r ^ 2) := mul_pos (by linarith) hq
  have main' := mul_le_mul_of_nonneg_left main hNN.le
  have e1 : (1 - R) * (1 - r ^ 2) * (r / (1 - r ^ 2)) = r * (1 - R) := by
    field_simp
  have e2 : (1 + r) ^ 2 / (4 * (2 * l) * (1 - r) ^ 2) = 1 / (4 * ((2 * l : ℕ) : ℝ)) +
      1 / ((2 * l : ℕ) : ℝ) * (r / (1 - r) ^ 2) := by
    push_cast
    field_simp
    ring
  rw [e1] at main'
  rw [e2] at rem
  rw [hS1]
  have e3 : r * (1 - R) * (1 - r ^ 2) / (1 - r) ^ 2 = ((1 - R) * (1 - r ^ 2)) * (r / (1 - r) ^ 2) := by
    ring
  rw [e3]
  nlinarith [main', rem]

/-- extension of a scalar inequality to the closed interval -/
theorem lr_closure (f : ℝ → ℝ) (hf : Continuous f) (h : ∀ r ∈ Set.Ioo (-1 : ℝ) 1, 0 ≤ f r) :
    ∀ r ∈ Set.Icc (-1 : ℝ) 1, 0 ≤ f r := by
  intro r hr
  rw [← closure_Ioo (by norm_num : (-1 : ℝ) ≠ 1)] at hr
  exact closure_minimal h (isClosed_Ici.preimage hf) hr

/-! ### plane waves -/
section
variable {L : ℕ} [NeZero L] {ι : Type*} [Fintype ι]

theorem lr_norm_chi (a : ZMod L) : ‖(ZMod.stdAddChar a : ℂ)‖ = 1 := by
  rw [ZMod.stdAddChar_apply]; exact Circle.norm_coe _

theorem lr_chi_neg (a : ZMod L) : (ZMod.stdAddChar (-a) : ℂ) = starRingEnd ℂ (ZMod.stdAddChar a) := by
  rw [AddChar.map_neg_eq_inv, Complex.inv_eq_conj (lr_norm_chi a)]

theorem lr_chi_pow (a : ZMod L) (t : ℕ) : (ZMod.stdAddChar a : ℂ) ^ t = ZMod.stdAddChar (a * (t : ZMod L)) := by
  rw [← AddChar.map_nsmul_eq_pow, nsmul_eq_mul, mul_comm]

theorem lr_chi_pow_L (a : ZMod L) : (ZMod.stdAddChar a : ℂ) ^ L = 1 := by
  rw [lr_chi_pow, ZMod.natCast_self, mul_zero, AddChar.map_zero_eq_one]

theorem lr_chi_re (a : ZMod L) : (ZMod.stdAddChar a : ℂ).re = Real.cos (2 * Real.pi * a.val / L) := by
  rw [ZMod.stdAddChar_apply, ZMod.toCircle_apply]
  have : (2 * (Real.pi : ℂ) * Complex.I * (a.val : ℂ) / (L : ℂ)) =
      ((2 * Real.pi * a.val / L : ℝ) : ℂ) * Complex.I := by
    push_cast; ring
  rw [this, Complex.exp_ofReal_mul_I_re]

theorem lr_pw_add (k x y : ι → ZMod L) : pw k (x + y) = pw k x * pw k y := by
  unfold pw
  rw [← AddChar.map_add_eq_mul, ← sum_add_distrib]
  congr 1
  refine sum_congr rfl fun i _ => ?_
  rw [Pi.add_apply, mul_add]

theorem lr_pw_add_left (k q x : ι → ZMod L) : pw (k + q) x = pw k x * pw q x := by
  unfold pw
  rw [← AddChar.map_add_eq_mul, ← sum_add_distrib]
  congr 1
  refine sum_congr rfl fun i _ => ?_
  rw [Pi.add_apply, add_mul]

theorem lr_norm_pw (k x : ι → ZMod L) : ‖pw k x‖ = 1 := lr_norm_chi _

theorem lr_pw_neg (k x : ι → ZMod L) : pw k (-x) = starRingEnd ℂ (pw k x) := by
  unfold pw
  rw [← lr_chi_neg, ← sum_neg_distrib]
  congr 1
  refine sum_congr rfl fun i _ => ?_
  rw [Pi.neg_apply, mul_neg]

theorem lr_pw_neg_left (k x : ι → ZMod L) : pw (-k) x = starRingEnd ℂ (pw k x) := by
  unfold pw
  rw [← lr_chi_neg, ← sum_neg_distrib]
  congr 1
  refine sum_congr rfl fun i _ => ?_
  rw [Pi.neg_apply, neg_mul]

theorem lr_pw_zero_left (x : ι → ZMod L) : pw 0 x = 1 := by
  simp [pw]

theorem lr_pw_mul_conj (k x : ι → ZMod L) : pw k x * starRingEnd ℂ (pw k x) = 1 := by
  rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, lr_norm_pw]; norm_num

end

section
variable {L : ℕ} [NeZero L]

/-- orthogonality of the plane waves of the layer -/
theorem lr_orth (z : Pl L) : ∑ q : Pl L, pw q z = if z = 0 then (L:ℂ)^2 else 0 := by
  have h1 : ∀ q : Pl L, pw q z = ∏ i, ZMod.stdAddChar (q i * z i) := by
    intro q; unfold pw; rw [Fin.sum_univ_two, AddChar.map_add_eq_mul, Fin.prod_univ_two]
  have h2 : ∑ q : Pl L, ∏ i, (ZMod.stdAddChar (q i * z i) : ℂ) = ∏ i : Fin 2, ∑ a : ZMod L, ZMod.stdAddChar (a * z i) := by
    rw [Finset.prod_univ_sum, Fintype.piFinset_univ]
  rw [sum_congr rfl fun q _ => h1 q, h2]
  have h3 : ∀ b : ZMod L, ∑ a : ZMod L, (ZMod.stdAddChar (a * b) : ℂ) = if b = 0 then (L:ℂ) else 0 := by
    intro b
    rw [AddChar.sum_mulShift b (ZMod.isPrimitive_stdAddChar L), ZMod.card]
    split_ifs <;> simp
  simp only [h3]
  rw [Fin.prod_univ_two]
  by_cases h : z = 0
  · simp [h, sq]
  · rw [ite_eq_right h]
    have : z 0 ≠ 0 ∨ z 1 ≠ 0 := by
      by_contra hc
      push Not at hc
      exact h (funext fun i => by fin_cases i <;> simp [hc.1, hc.2])
    rcases this with h0 | h0 <;> simp [h0]

/-! ### sites as (height, plane site) -/
omit [NeZero L] in
theorem lr_st_zero : st (0 : ZMod L) (0 : Pl L) = 0 := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i <;> simp [st]

omit [NeZero L] in
theorem lr_st_add (s t : ZMod L) (x z : Pl L) : st s x + st t z = st (s + t) (x + z) := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i <;> simp [st]

theorem lr_Zp_shift (s t : ZMod L) (x z : Pl L) :
    Zp [st s x, st (s + t) (x + z)] = Zp [st 0 0, st t z] := by
  rw [← Zp_translate (st s x) [st 0 0, st t z]]
  simp only [List.map_cons, List.map_nil]
  rw [lr_st_add, lr_st_add, zero_add, zero_add, add_comm t s, add_comm z x]

theorem lr_pw_st (θ t : ZMod L) (q z : Pl L) : pw (st θ q) (st t z) = ZMod.stdAddChar (θ * t) * pw q z := by
  unfold pw
  rw [← AddChar.map_add_eq_mul, Fin.sum_univ_succ]
  simp [st]

theorem lr_sum_site {M : Type*} [AddCommMonoid M] (f : Site L → M) :
    ∑ x, f x = ∑ t : ZMod L, ∑ z : Pl L, f (st t z) := by
  rw [← Fintype.sum_prod_type']
  refine (Fintype.sum_equiv (Fin.consEquiv (fun _ => ZMod L)) _ _ fun p => ?_).symm
  rfl

theorem lr_sum_range {M : Type*} [AddCommMonoid M] (f : ZMod L → M) :
    ∑ t ∈ range L, f (t : ZMod L) = ∑ t : ZMod L, f t := by
  refine sum_bij' (fun t _ => (t : ZMod L)) (fun a _ => a.val) ?_ ?_ ?_ ?_ ?_
  · intro a _; exact mem_univ _
  · intro a _; exact mem_range.2 (ZMod.val_lt a)
  · intro a ha; exact ZMod.val_cast_of_lt (mem_range.1 ha)
  · intro a _; exact ZMod.natCast_zmod_val a
  · intro a _; rfl

/-! ### correlations in momentum space -/
/-- in-plane Fourier transform of the monomer correlation -/
noncomputable def lr_F (q : Pl L) (t : ZMod L) : ℝ := ∑ z : Pl L, (pw q z).re * Zp [st 0 0, st t z]

/-- three dimensional Fourier transform of the monomer correlation -/
noncomputable def lr_X (k : Site L) : ℝ := ∑ x : Site L, (pw k x).re * Zp [0, x]

theorem lr_F_neg (q : Pl L) (t : ZMod L) : lr_F (-q) t = lr_F q t := by
  unfold lr_F
  refine sum_congr rfl fun z _ => ?_
  rw [lr_pw_neg_left, Complex.conj_re]

theorem lr_refl0 (t : ZMod L) (z : Pl L) : Zp [0, st (-t) z] = Zp [0, st t z] := by
  rw [← Zp_reflect 0 [0, st t z]]
  simp only [List.map_cons, List.map_nil]
  congr 1
  congr 1
  · funext i
    by_cases h : i = 0
    · subst h; simp
    · simp [h]
  · congr 1
    funext i
    refine Fin.cases ?_ (fun j => ?_) i <;> simp [st, Fin.succ_ne_zero]

theorem lr_X_eq (θ : ZMod L) (q : Pl L) :
    lr_X (st θ q) = ∑ t ∈ range L, (((ZMod.stdAddChar θ : ℂ)) ^ t).re * lr_F q (t : ZMod L) := by
  have h1 : ∑ t ∈ range L, (((ZMod.stdAddChar θ : ℂ)) ^ t).re * lr_F q (t : ZMod L) =
      ∑ t : ZMod L, (ZMod.stdAddChar (θ * t) : ℂ).re * lr_F q t := by
    rw [← lr_sum_range]
    refine sum_congr rfl fun t _ => ?_
    rw [lr_chi_pow]
  rw [h1]
  unfold lr_X
  rw [lr_sum_site]
  have h2 : ∑ t : ZMod L, ∑ z : Pl L, (ZMod.stdAddChar (θ * t) : ℂ).im * (pw q z).im * Zp [0, st t z] = 0 := by
    have h3 : ∑ t : ZMod L, ∑ z : Pl L, (ZMod.stdAddChar (θ * t) : ℂ).im * (pw q z).im * Zp [0, st t z] =
        ∑ t : ZMod L, ∑ z : Pl L, (ZMod.stdAddChar (θ * (-t)) : ℂ).im * (pw q z).im * Zp [0, st (-t) z] :=
      (Equiv.sum_comp (Equiv.neg (ZMod L)) (fun t => ∑ z : Pl L, (ZMod.stdAddChar (θ * t) : ℂ).im * (pw q z).im * Zp [0, st t z])).symm
    have h4 : ∑ t : ZMod L, ∑ z : Pl L, (ZMod.stdAddChar (θ * (-t)) : ℂ).im * (pw q z).im * Zp [0, st (-t) z] =
        - ∑ t : ZMod L, ∑ z : Pl L, (ZMod.stdAddChar (θ * t) : ℂ).im * (pw q z).im * Zp [0, st t z] := by
      rw [← sum_neg_distrib]
      refine sum_congr rfl fun t _ => ?_
      rw [← sum_neg_distrib]
      refine sum_congr rfl fun z _ => ?_
      rw [lr_refl0, mul_neg, lr_chi_neg, Complex.conj_im]
      ring
    linarith
  have h5 : ∑ t : ZMod L, ∑ z : Pl L, (pw (st θ q) (st t z)).re * Zp [0, st t z] =
      ∑ t : ZMod L, (ZMod.stdAddChar (θ * t) : ℂ).re * lr_F q t -
      ∑ t : ZMod L, ∑ z : Pl L, (ZMod.stdAddChar (θ * t) : ℂ).im * (pw q z).im * Zp [0, st t z] := by
    rw [← sum_sub_distrib]
    refine sum_congr rfl fun t _ => ?_
    unfold lr_F
    rw [mul_sum, ← sum_sub_distrib]
    refine sum_congr rfl fun z _ => ?_
    rw [lr_pw_st, Complex.mul_re, lr_st_zero]
    ring
  rw [h5, h2, sub_zero]

theorem lr_X_zero (q : Pl L) : lr_X (st 0 q) = ∑ t ∈ range L, lr_F q (t : ZMod L) := by
  rw [lr_X_eq]
  refine sum_congr rfl fun t _ => ?_
  rw [AddChar.map_zero_eq_one, one_pow, Complex.one_re, one_mul]

theorem lr_X_perm (σ : Equiv.Perm (Fin 3)) (k : Site L) : lr_X (k ∘ σ) = lr_X k := by
  unfold lr_X
  refine Fintype.sum_equiv (Equiv.arrowCongr σ (Equiv.refl (ZMod L))) _ _ fun x => ?_
  have h1 : (Equiv.arrowCongr σ (Equiv.refl (ZMod L))) x = x ∘ σ.symm := by
    funext i; simp [Equiv.arrowCongr]
  rw [h1]
  have h2 : pw k (x ∘ σ.symm) = pw (k ∘ σ) x := by
    unfold pw
    congr 1
    refine (Fintype.sum_equiv σ _ _ fun i => ?_).symm
    simp
  have h3 : Zp [0, x ∘ σ.symm] = Zp [0, x] := by
    rw [← Zp_perm σ.symm [0, x]]
    simp only [List.map_cons, List.map_nil]
    rfl
  rw [h2, h3]

end

section
variable {L : ℕ} [NeZero L]

/-! ### the trace inequality -/

/-- plane wave combination of monomer insertions -/
noncomputable def lr_A (q : Pl L) : Matrix (St L) (St L) ℂ := ∑ x : Pl L, pw q x • bx x

theorem lr_bx_conj (x : Pl L) : (bx x)ᴴ = (bx x)ᵀ := by
  ext S S'
  simp only [conjTranspose_apply, transpose_apply, bx]
  split_ifs <;> simp

theorem lr_A_conj (q : Pl L) : (lr_A q)ᴴ = ∑ x : Pl L, starRingEnd ℂ (pw q x) • (bx x)ᵀ := by
  unfold lr_A
  rw [conjTranspose_sum]
  refine sum_congr rfl fun x _ => ?_
  rw [conjTranspose_smul, lr_bx_conj]
  rfl

theorem lr_A_W (q : Pl L) : lr_A q * W L = W L * (lr_A (-q))ᴴ := by
  rw [lr_A_conj]
  unfold lr_A
  rw [Finset.sum_mul, Finset.mul_sum]
  refine sum_congr rfl fun x _ => ?_
  rw [lr_pw_neg_left, Complex.conj_conj, Matrix.smul_mul, Matrix.mul_smul, bx_mul_W]

theorem lr_card_Pl : (Finset.univ : Finset (Pl L)).card = L ^ 2 := by
  rw [Finset.card_univ, Fintype.card_fun, ZMod.card, Fintype.card_fin]

theorem lr_trace1 (q : Pl L) (t : ℕ) (ht : t < L) :
    trace (lr_A q * W L ^ (t + 1) * (lr_A q)ᴴ * W L ^ (L - t - 1)) =
      (L:ℂ) ^ 2 * ∑ z : Pl L, starRingEnd ℂ (pw q z) * (Zp [st 0 0, st (t : ZMod L) z] : ℂ) := by
  have h1 : trace (lr_A q * W L ^ (t + 1) * (lr_A q)ᴴ * W L ^ (L - t - 1)) =
      ∑ x : Pl L, ∑ y : Pl L, pw q x * starRingEnd ℂ (pw q y) *
        trace (bx x * W L ^ (t + 1) * (bx y)ᵀ * W L ^ (L - t - 1)) := by
    rw [lr_A_conj]
    unfold lr_A
    simp only [Finset.sum_mul, Finset.mul_sum, trace_sum, Matrix.smul_mul, Matrix.mul_smul, trace_smul,
      smul_eq_mul]
    rw [sum_comm]
    refine sum_congr rfl fun x _ => sum_congr rfl fun y _ => ?_
    ring
  rw [h1]
  have h2 : ∀ x : Pl L, ∑ y : Pl L, pw q x * starRingEnd ℂ (pw q y) *
        trace (bx x * W L ^ (t + 1) * (bx y)ᵀ * W L ^ (L - t - 1)) =
      ∑ z : Pl L, starRingEnd ℂ (pw q z) * (Zp [st 0 0, st (t : ZMod L) z] : ℂ) := by
    intro x
    rw [← Equiv.sum_comp (Equiv.addLeft x)]
    refine sum_congr rfl fun z _ => ?_
    rw [Equiv.coe_addLeft, ← Zp_two 0 t ht, lr_Zp_shift, lr_pw_add, map_mul]
    linear_combination (starRingEnd ℂ (pw q z) * (Zp [st 0 0, st (t : ZMod L) z] : ℂ)) * lr_pw_mul_conj q x
  rw [sum_congr rfl fun x _ => h2 x, sum_const, lr_card_Pl, nsmul_eq_mul]
  push_cast
  ring

theorem lr_trace1_re (q : Pl L) (t : ℕ) (ht : t < L) :
    (trace (lr_A q * W L ^ (t + 1) * (lr_A q)ᴴ * W L ^ (L - t - 1))).re =
      (L:ℝ) ^ 2 * lr_F q (t : ZMod L) := by
  rw [lr_trace1 q t ht]
  have : ((L:ℂ) ^ 2) = (((L:ℝ) ^ 2 : ℝ) : ℂ) := by push_cast; ring
  rw [this, Complex.re_ofReal_mul, Complex.re_sum]
  unfold lr_F
  congr 1
  refine sum_congr rfl fun z _ => ?_
  rw [Complex.re_mul_ofReal, Complex.conj_re]

theorem lr_comm (q : Pl L) :
    lr_A q * (lr_A q)ᴴ - (lr_A q)ᴴ * lr_A q = ∑ x : Pl L, (1 - (2:ℂ) • ((bx x)ᵀ * bx x)) := by
  rw [lr_A_conj]
  unfold lr_A
  simp only [Finset.sum_mul, Finset.mul_sum, Matrix.smul_mul, Matrix.mul_smul]
  have h1 : ∑ x : Pl L, ∑ y : Pl L, starRingEnd ℂ (pw q y) • pw q x • (bx x * (bx y)ᵀ) -
      ∑ x : Pl L, ∑ y : Pl L, starRingEnd ℂ (pw q y) • pw q x • ((bx y)ᵀ * bx x) =
      ∑ x : Pl L, (1 - (2:ℂ) • ((bx x)ᵀ * bx x)) := by
    rw [← sum_sub_distrib]
    refine sum_congr rfl fun x _ => ?_
    rw [← sum_sub_distrib, sum_eq_single x]
    · rw [← smul_sub, ← smul_sub, smul_smul, mul_comm, lr_pw_mul_conj, one_smul, ← bx_anti x, two_smul]
      abel
    · intro y _ hy
      rw [bx_comm_T x y (Ne.symm hy), sub_self]
    · intro h; exact absurd (mem_univ x) h
  rw [← h1]
  congr 1
  · rw [sum_comm]
  · refine sum_congr rfl fun x _ => sum_congr rfl fun y _ => ?_
    rw [smul_comm]

theorem lr_occ (hL : Even L) (x : Pl L) :
    trace ((bx x)ᵀ * bx x * W L ^ L) = (Zc L : ℂ) / 6 := by
  have h := two_vert (L := L) (fun S => if S x then (1:ℂ) else 0) (fun _ => 1) 0 0 (Nat.pos_of_ne_zero (NeZero.ne L))
  rw [pow_zero, mul_one, diagonal_one, mul_one, Nat.sub_zero, ← bxT_mul_bx] at h
  rw [← h]
  have h2 := occ_sixth hL (st 0 x) 0
  have h3 := congrArg (fun r : ℝ => (r : ℂ)) h2
  simp only [Complex.ofReal_sum] at h3
  push_cast at h3
  rw [← h3]
  refine sum_congr rfl fun M _ => ?_
  simp only [bitV, decide_eq_true_eq, mul_one]
  split_ifs <;> simp

theorem lr_trace2 (hL : Even L) (q : Pl L) :
    (trace ((lr_A q * (lr_A q)ᴴ - (lr_A q)ᴴ * lr_A q) * W L ^ L)).re = (L:ℝ) ^ 2 * (2 / 3 * Zc L) := by
  have h1 : trace ((lr_A q * (lr_A q)ᴴ - (lr_A q)ᴴ * lr_A q) * W L ^ L) =
      (((L:ℝ) ^ 2 * (2 / 3 * Zc L) : ℝ) : ℂ) := by
    rw [lr_comm, Finset.sum_mul, trace_sum]
    have h2 : ∀ x : Pl L, trace ((1 - (2:ℂ) • ((bx x)ᵀ * bx x)) * W L ^ L) = 2 / 3 * (Zc L : ℂ) := by
      intro x
      rw [Matrix.sub_mul, one_mul, trace_sub, Matrix.smul_mul, trace_smul, lr_occ hL, ← Zc_eq, smul_eq_mul]
      ring
    rw [sum_congr rfl fun x _ => h2 x, sum_const, lr_card_Pl, nsmul_eq_mul]
    push_cast
    ring
  rw [h1, Complex.ofReal_re]

/-- the trace inequality: a scalar inequality on `(-1,1)` gives an inequality for `F_q` -/
theorem lr_star (hL : Even L) (q : Pl L) (α : ℝ) (c : ℕ → ℝ)
    (hc : ∀ r ∈ Set.Ioo (-1 : ℝ) 1, 0 ≤ α * (1 - r ^ L) * (1 - r ^ 2) +
      ∑ t ∈ range L, c t * (r ^ (t + 1) + r ^ (L - t + 1))) :
    0 ≤ α * (2 / 3 * Zc L) + ∑ t ∈ range L, c t * lr_F q (t : ZMod L) := by
  obtain ⟨l, hl⟩ := even_iff_two_dvd.1 hL
  have hL0 : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have hl0 : 0 < l := by omega
  have hc' : ∀ r ∈ Set.Icc (-1 : ℝ) 1, 0 ≤ α * (1 - r ^ L) * (1 - r ^ 2) +
      ∑ t ∈ range L, c t * (r ^ (t + 1) + r ^ (L - t + 1)) :=
    lr_closure (fun r => α * (1 - r ^ L) * (1 - r ^ 2) +
      ∑ t ∈ range L, c t * (r ^ (t + 1) + r ^ (L - t + 1))) (by fun_prop) hc
  have h1 := lr_A_W q
  have h2 := lr_A_W (-q)
  rw [neg_neg] at h2
  have h := pair_pos (W L) (lr_A q) (lr_A (-q)) W_herm h1 h2 l hl0 α c (by rw [← hl]; exact hc')
  rw [← hl, lr_trace2 hL, lr_trace2 hL] at h
  have h3 : ∑ t ∈ range L, c t * ((trace (lr_A q * W L ^ (t + 1) * (lr_A q)ᴴ * W L ^ (L - t - 1))).re +
        (trace (lr_A (-q) * W L ^ (t + 1) * (lr_A (-q))ᴴ * W L ^ (L - t - 1))).re) =
      2 * (L:ℝ) ^ 2 * ∑ t ∈ range L, c t * lr_F q (t : ZMod L) := by
    rw [mul_sum]
    refine sum_congr rfl fun t ht => ?_
    rw [lr_trace1_re q t (mem_range.1 ht), lr_trace1_re (-q) t (mem_range.1 ht), lr_F_neg]
    ring
  rw [h3] at h
  have h4 : 0 < 2 * (L:ℝ) ^ 2 := by positivity
  have h5 : 0 ≤ (2 * (L:ℝ) ^ 2) * (α * (2 / 3 * Zc L) + ∑ t ∈ range L, c t * lr_F q (t : ZMod L)) := by
    calc 0 ≤ _ := h
      _ = _ := by ring
  exact nonneg_of_mul_nonneg_right h5 h4

end

section
variable {L : ℕ} [NeZero L]

/-! ### infrared bound -/

/-- one dimensional lattice dispersion -/
noncomputable def lr_s (a : ZMod L) : ℝ := 2 * (1 - (ZMod.stdAddChar a : ℂ).re)

theorem lr_s_nonneg (a : ZMod L) : 0 ≤ lr_s a := by
  unfold lr_s
  have h := Complex.abs_re_le_norm (ZMod.stdAddChar a : ℂ)
  rw [lr_norm_chi] at h
  have := (abs_le.1 h).2
  linarith

theorem lr_ir (hL : Even L) (θ : ZMod L) (q : Pl L) (v : ℝ) :
    (1 + lr_s θ * v) ^ 2 * lr_X (st θ q) ≤ lr_s θ * v ^ 2 * (2 / 3 * Zc L) + lr_X (st 0 q) := by
  have h := lr_star hL q (2 * (1 - (ZMod.stdAddChar θ : ℂ).re) * v ^ 2)
    (fun t => 1 - (1 + 2 * (1 - (ZMod.stdAddChar θ : ℂ).re) * v) ^ 2 * ((ZMod.stdAddChar θ : ℂ) ^ t).re)
    (fun r hr => lr_scal_c L (Nat.pos_of_ne_zero (NeZero.ne L)) _ (lr_norm_chi θ) (lr_chi_pow_L θ) v r hr)
  have h2 : ∑ t ∈ range L, (1 - (1 + 2 * (1 - (ZMod.stdAddChar θ : ℂ).re) * v) ^ 2 *
        ((ZMod.stdAddChar θ : ℂ) ^ t).re) * lr_F q (t : ZMod L) =
      ∑ t ∈ range L, lr_F q (t : ZMod L) - (1 + 2 * (1 - (ZMod.stdAddChar θ : ℂ).re) * v) ^ 2 *
        ∑ t ∈ range L, ((ZMod.stdAddChar θ : ℂ) ^ t).re * lr_F q (t : ZMod L) := by
    rw [mul_sum, ← sum_sub_distrib]
    refine sum_congr rfl fun t _ => ?_
    ring
  rw [lr_X_eq, lr_X_zero]
  unfold lr_s
  rw [h2] at h
  linarith

theorem lr_K_pos (hL : Even L) : 0 < 2 / 3 * Zc L := by
  have := one_le_Zc hL; linarith

theorem lr_step (hL : Even L) (θ : ZMod L) (q : Pl L) (e : ℝ) (he : 0 ≤ e)
    (h : e * lr_X (st 0 q) ≤ 2 / 3 * Zc L) : (e + lr_s θ) * lr_X (st θ q) ≤ 2 / 3 * Zc L := by
  have hK := lr_K_pos hL
  have h0 := lr_ir hL θ q 0
  have h1 := lr_ir hL θ q (lr_X (st 0 q) / (2 / 3 * Zc L))
  have hs := lr_s_nonneg θ
  generalize 2 / 3 * Zc L = K at *
  generalize lr_s θ = s at *
  generalize lr_X (st θ q) = X at *
  generalize lr_X (st 0 q) = X0 at *
  rcases le_or_gt X 0 with hX | hX
  · have : (e + s) * X ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (add_nonneg he hs) hX
    linarith
  · have hX0 : 0 < X0 := by
      have : X ≤ X0 := by simpa using h0
      linarith
    have hP : 0 < K + s * X0 := by positivity
    have h2 : (K + s * X0) * X ≤ K * X0 := by
      have h3 : (K + s * X0) * ((K + s * X0) * X) ≤ (K + s * X0) * (K * X0) := by
        have h4 := mul_le_mul_of_nonneg_left h1 (sq_nonneg K)
        have e1 : K ^ 2 * ((1 + s * (X0 / K)) ^ 2 * X) = (K + s * X0) * ((K + s * X0) * X) := by
          field_simp
        have e2 : K ^ 2 * (s * (X0 / K) ^ 2 * K + X0) = (K + s * X0) * (K * X0) := by
          field_simp
          ring
        rw [e1, e2] at h4
        exact h4
      exact le_of_mul_le_mul_left h3 hP
    have h3 : ((e + s) * X) * X0 ≤ K * X0 := by
      have h4 := mul_le_mul_of_nonneg_right h hX.le
      nlinarith
    exact le_of_mul_le_mul_right h3 hX0

theorem lr_infra (hL : Even L) (q : Pl L) :
    (lr_s (q 0) + lr_s (q 1)) * lr_X (st 0 q) ≤ 2 / 3 * Zc L := by
  have a1 := lr_step hL (q 0) 0 0 le_rfl (by rw [zero_mul]; exact (lr_K_pos hL).le)
  have a2 : lr_X (st 0 ![q 0, 0]) = lr_X (st (q 0) 0) := by
    rw [← lr_X_perm (Equiv.swap 0 1) (st (q 0) 0)]
    congr 1
    funext i
    fin_cases i
    · simp [st]
    · simp [st]
    · have : (Equiv.swap (0 : Fin 3) 1) 2 = 2 := by decide
      simp only [Function.comp]
      rw [show ((⟨2, by norm_num⟩ : Fin 3)) = 2 from rfl, this]
      simp [st, Fin.cons]
      rfl
  have a3 := lr_step hL (q 1) ![q 0, 0] (0 + lr_s (q 0)) (by rw [zero_add]; exact lr_s_nonneg _)
    (by rw [a2]; exact a1)
  have a4 : lr_X (st (q 1) ![q 0, 0]) = lr_X (st 0 q) := by
    rw [← lr_X_perm (Equiv.swap 0 2) (st 0 q)]
    congr 1
    funext i
    fin_cases i
    · simp [st]
      rfl
    · have : (Equiv.swap (0 : Fin 3) 2) 1 = 1 := by decide
      simp only [Function.comp]
      rw [show ((⟨1, by norm_num⟩ : Fin 3)) = 1 from rfl, this]
      simp [st, Fin.cons]
      rfl
    · simp [st]
  rw [a4, zero_add] at a3
  exact a3

theorem lr_s_gq (q : Pl L) : lr_s (q 0) + lr_s (q 1) = 4 * (1 - gq q) := by
  unfold lr_s gq
  rw [lr_chi_re, lr_chi_re]
  ring

/-! ### equal time bound -/

theorem lr_eq_time (hL : Even L) (q : Pl L) (a : ℝ) (ha : 1 ≤ a) :
    lr_F q 0 ≤ (((a - 1 / a) + (1 - a ^ 2) * ((a ^ 2 + 1) / (2 * a ^ 3))) / 4 + 1 / (4 * (L : ℝ))) * (2 / 3 * Zc L) +
      ((a ^ 2 + 1) / (2 * a ^ 3) + 1 / (L : ℝ)) * lr_X (st 0 q) := by
  obtain ⟨l, hl⟩ := even_iff_two_dvd.1 hL
  have hL0 : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have hl0 : 0 < l := by omega
  have h := lr_star hL q (((a - 1 / a) + (1 - a ^ 2) * ((a ^ 2 + 1) / (2 * a ^ 3))) / 4 + 1 / (4 * (L : ℝ)))
    (fun t => ((a ^ 2 + 1) / (2 * a ^ 3) + 1 / (L : ℝ)) - if t = 0 then 1 else 0)
    (fun r hr => by
      have h1 := lr_scal_d l hl0 a ha r hr
      rw [← hl] at h1
      exact h1)
  have h2 : ∑ t ∈ range L, (((a ^ 2 + 1) / (2 * a ^ 3) + 1 / (L : ℝ)) - if t = 0 then 1 else 0) * lr_F q (t : ZMod L) =
      ((a ^ 2 + 1) / (2 * a ^ 3) + 1 / (L : ℝ)) * lr_X (st 0 q) - lr_F q 0 := by
    rw [lr_X_zero]
    simp only [sub_mul, sum_sub_distrib, ← mul_sum]
    congr 1
    simp only [ite_mul, one_mul, zero_mul]
    rw [sum_ite_eq' (range L) 0, ite_eq_left (mem_range.2 hL0), Nat.cast_zero]
  rw [h2] at h
  linarith

theorem lr_Fbound (hL : Even L) (q : Pl L) (hq : gq q < 1) :
    lr_F q 0 ≤ Zc L / 6 * (1 / Real.sqrt ((1 - gq q) * (2 - gq q)) + 1 / ((L : ℝ) * (1 - gq q)) + 1 / (L : ℝ)) := by
  have hi := lr_infra hL q
  rw [lr_s_gq] at hi
  have hK := lr_K_pos hL
  have hL0 : (0:ℝ) < L := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  have hu : 0 < 1 - gq q := by linarith
  have h2g : 2 - gq q = 1 + (1 - gq q) := by ring
  rw [h2g]
  generalize 1 - gq q = u at *
  have ha1 : 1 ≤ 1 + 1 / u := by have : 0 < 1 / u := by positivity
                                 linarith
  have ha2 : Real.sqrt (1 + 1 / u) ^ 2 = 1 + 1 / u := Real.sq_sqrt (by linarith)
  have ha3 : 1 ≤ Real.sqrt (1 + 1 / u) := by
    exact Real.one_le_sqrt.2 ha1
  have ht := lr_eq_time hL q (Real.sqrt (1 + 1 / u)) ha3
  have hsq : Real.sqrt (u * (1 + u)) = u * Real.sqrt (1 + 1 / u) := by
    rw [show u * (1 + u) = (u * Real.sqrt (1 + 1 / u)) ^ 2 by
      rw [mul_pow, ha2]; field_simp; ring]
    exact Real.sqrt_sq (by positivity)
  rw [hsq]
  generalize Real.sqrt (1 + 1 / u) = a at *
  have ha0 : 0 < a := by linarith
  have hX : lr_X (st 0 q) ≤ 2 / 3 * Zc L / (4 * u) := by
    rw [le_div_iff₀ (by positivity)]; linarith
  have hβ : 0 ≤ (a ^ 2 + 1) / (2 * a ^ 3) + 1 / (L : ℝ) := by positivity
  have h1 := mul_le_mul_of_nonneg_left hX hβ
  have e1 : a - 1 / a = 1 / (u * a) := by
    have : a ^ 2 - 1 = 1 / u := by linarith
    have h3 : a - 1 / a = (a ^ 2 - 1) / a := by field_simp
    rw [h3, this]
    field_simp
  have e2 : (((a - 1 / a) + (1 - a ^ 2) * ((a ^ 2 + 1) / (2 * a ^ 3))) / 4 + 1 / (4 * (L : ℝ))) * (2 / 3 * Zc L) +
      ((a ^ 2 + 1) / (2 * a ^ 3) + 1 / (L : ℝ)) * (2 / 3 * Zc L / (4 * u)) =
      Zc L / 6 * (1 / (u * a) + 1 / ((L : ℝ) * u) + 1 / (L : ℝ)) := by
    rw [e1]
    generalize hκ : (a ^ 2 + 1) / (2 * a ^ 3) = κ
    have h4 : 1 - a ^ 2 = - (1 / u) := by linarith
    rw [h4]
    field_simp
    ring
  linarith

end

section
variable {L : ℕ} [NeZero L]

/-! ### sum rule -/

theorem lr_pw_single (q : Pl L) (j : Fin 2) : pw q (Pi.single j 1) = ZMod.stdAddChar (q j) := by
  unfold pw
  congr 1
  rw [sum_eq_single j]
  · simp
  · intro b _ hb; simp [hb]
  · intro h; exact absurd (mem_univ j) h

/-- nearest neighbour pairs inside the layer -/
theorem lr_Zp_e (hL : Even L) (j : Fin 2) : Zp [st (0 : ZMod L) (0 : Pl L), st 0 (Pi.single j 1)] = Zc L / 6 := by
  rw [← Zp_nn hL (st 0 0) (Fin.succ j)]
  congr 3
  funext i
  refine Fin.cases ?_ (fun k => ?_) i
  · simp [st, Dimer3D.unit]
  · by_cases h : k = j
    · subst h; simp [st, Dimer3D.unit]
    · simp [st, Dimer3D.unit, h]

theorem lr_Zp_e' (hL : Even L) (j : Fin 2) : Zp [st (0 : ZMod L) (0 : Pl L), st 0 (-Pi.single j 1)] = Zc L / 6 := by
  rw [← lr_Zp_e hL j]
  have h := lr_Zp_shift (0 : ZMod L) 0 (Pi.single j 1) (-Pi.single j 1)
  rw [← h, add_neg_cancel, add_zero]
  exact Zp_list_perm (List.Perm.swap _ _ _)

theorem lr_sum_e (hL : Even L) (j : Fin 2) :
    ∑ q : Pl L, (ZMod.stdAddChar (q j) : ℂ).re * lr_F q 0 = (L:ℝ) ^ 2 * (Zc L / 6) := by
  have h1 : ∀ z : Pl L, ∑ q : Pl L, (ZMod.stdAddChar (q j) : ℂ).re * (pw q z).re =
      (L:ℝ) ^ 2 / 2 * ((if z = -Pi.single j 1 then 1 else 0) + (if z = Pi.single j 1 then 1 else 0)) := by
    intro z
    have h2 : ∀ q : Pl L, (ZMod.stdAddChar (q j) : ℂ).re * (pw q z).re =
        (1 / 2) * (pw q (z + Pi.single j 1) + pw q (z + -Pi.single j 1)).re := by
      intro q
      rw [lr_pw_add, lr_pw_add, lr_pw_neg, lr_pw_single, Complex.add_re, Complex.mul_re, Complex.mul_re,
        Complex.conj_re, Complex.conj_im]
      ring
    rw [sum_congr rfl fun q _ => h2 q, ← mul_sum, ← Complex.re_sum, sum_add_distrib, lr_orth, lr_orth]
    have e1 : (z + Pi.single j 1 = 0) ↔ z = -Pi.single j 1 := add_eq_zero_iff_eq_neg
    have e2 : (z + -Pi.single j 1 = 0) ↔ z = Pi.single j 1 := by
      rw [add_eq_zero_iff_eq_neg, neg_neg]
    have e3 : ((L:ℂ) ^ 2) = (((L:ℝ) ^ 2 : ℝ) : ℂ) := by push_cast; ring
    rw [e3, Complex.add_re, apply_ite Complex.re, apply_ite Complex.re, Complex.ofReal_re, Complex.zero_re]
    simp only [e1, e2]
    split_ifs <;> ring
  unfold lr_F
  have h3 : ∑ q : Pl L, (ZMod.stdAddChar (q j) : ℂ).re * ∑ z : Pl L, (pw q z).re * Zp [st 0 0, st 0 z] =
      ∑ z : Pl L, (∑ q : Pl L, (ZMod.stdAddChar (q j) : ℂ).re * (pw q z).re) * Zp [st 0 0, st 0 z] := by
    simp only [mul_sum, sum_mul]
    rw [sum_comm]
    refine sum_congr rfl fun z _ => sum_congr rfl fun q _ => ?_
    ring
  rw [h3, sum_congr rfl fun z _ => by rw [h1 z]]
  have h4 : ∑ z : Pl L, (L:ℝ) ^ 2 / 2 * ((if z = -Pi.single j 1 then 1 else 0) + (if z = Pi.single j 1 then 1 else 0)) *
      Zp [st 0 0, st 0 z] = (L:ℝ) ^ 2 / 2 * (Zp [st (0 : ZMod L) (0 : Pl L), st 0 (-Pi.single j 1)] +
        Zp [st (0 : ZMod L) (0 : Pl L), st 0 (Pi.single j 1)]) := by
    simp only [mul_assoc, ← mul_sum, add_mul, sum_add_distrib, ite_mul, one_mul, zero_mul]
    rw [sum_ite_eq', sum_ite_eq', ite_eq_left (mem_univ _), ite_eq_left (mem_univ _)]
  rw [h4, lr_Zp_e hL, lr_Zp_e' hL]
  ring

theorem lr_sumrule (hL : Even L) : ∑ q : Pl L, gq q * lr_F q 0 = (L:ℝ) ^ 2 * (Zc L / 6) := by
  have h : ∀ q : Pl L, gq q * lr_F q 0 =
      (1 / 2) * ((ZMod.stdAddChar (q 0) : ℂ).re * lr_F q 0) + (1 / 2) * ((ZMod.stdAddChar (q 1) : ℂ).re * lr_F q 0) := by
    intro q
    unfold gq
    rw [lr_chi_re, lr_chi_re]
    ring
  rw [sum_congr rfl fun q _ => h q, sum_add_distrib, ← mul_sum, ← mul_sum, lr_sum_e hL, lr_sum_e hL]
  ring

/-! ### staggered momentum -/

/-- the momentum `(L/2, L/2)` -/
def lr_pi : Pl L := fun _ => ((L / 2 : ℕ) : ZMod L)

theorem lr_chi_half (hL : Even L) : (ZMod.stdAddChar (((L / 2 : ℕ) : ZMod L)) : ℂ) = -1 := by
  have h := ZMod.stdAddChar_coe (N := L) ((L / 2 : ℕ) : ℤ)
  rw [Int.cast_natCast] at h
  rw [h]
  obtain ⟨l, hl⟩ := even_iff_two_dvd.1 hL
  have hL0 : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have hl2 : L / 2 = l := by omega
  have hl0 : (l:ℂ) ≠ 0 := by
    have : 0 < l := by omega
    exact_mod_cast this.ne'
  have e : (2 * (Real.pi : ℂ) * Complex.I * (((L / 2 : ℕ) : ℤ) : ℂ) / (L:ℂ)) = (Real.pi : ℂ) * Complex.I := by
    rw [hl2]
    have : (L:ℂ) = 2 * (l:ℂ) := by rw [hl]; push_cast; ring
    rw [this]
    push_cast
    field_simp
  rw [e, Complex.exp_pi_mul_I]

theorem lr_pw_pi (hL : Even L) (z : Pl L) : pw lr_pi z = (-1) ^ ((z 0).val + (z 1).val) := by
  unfold pw lr_pi
  rw [Fin.sum_univ_two, AddChar.map_add_eq_mul, pow_add]
  have h : ∀ a : ZMod L, (ZMod.stdAddChar ((((L / 2 : ℕ) : ZMod L)) * a) : ℂ) = (-1) ^ a.val := by
    intro a
    rw [← lr_chi_half hL, lr_chi_pow, ZMod.natCast_zmod_val]
  rw [h, h]

theorem lr_even_zero (hL : Even L) (z : Pl L) (hz : Even ((z 0).val + (z 1).val)) :
    Zp [st (0 : ZMod L) (0 : Pl L), st 0 z] = 0 := by
  apply Zp_same_sign hL
  unfold Dimer3D.sign
  rw [Fin.sum_univ_succ, Fin.sum_univ_succ (fun i => (st (0 : ZMod L) z i).val)]
  simp only [st, Fin.cons_zero, Fin.cons_succ, ZMod.val_zero, Fin.sum_univ_two, zero_add, Pi.zero_apply]
  rw [hz.neg_one_pow]
  norm_num

theorem lr_F_pi (hL : Even L) (q : Pl L) : lr_F (q + lr_pi) 0 = - lr_F q 0 := by
  unfold lr_F
  rw [← sum_neg_distrib]
  refine sum_congr rfl fun z _ => ?_
  rcases Nat.even_or_odd ((z 0).val + (z 1).val) with h | h
  · rw [lr_even_zero hL z h]; ring
  · rw [lr_pw_add_left, lr_pw_pi hL, h.neg_one_pow]
    simp

theorem lr_gq_re (q : Pl L) : gq q = ((ZMod.stdAddChar (q 0) : ℂ).re + (ZMod.stdAddChar (q 1) : ℂ).re) / 2 := by
  unfold gq
  rw [lr_chi_re, lr_chi_re]

theorem lr_gq_pi (hL : Even L) (q : Pl L) : gq (q + lr_pi) = - gq q := by
  rw [lr_gq_re, lr_gq_re]
  simp only [Pi.add_apply, lr_pi, AddChar.map_add_eq_mul, lr_chi_half hL]
  simp
  ring

theorem lr_chi_re_le (a : ZMod L) : (ZMod.stdAddChar a : ℂ).re ≤ 1 := by
  have h := Complex.abs_re_le_norm (ZMod.stdAddChar a : ℂ)
  rw [lr_norm_chi] at h
  exact (abs_le.1 h).2

theorem lr_chi_re_eq (a : ZMod L) (h : 1 ≤ (ZMod.stdAddChar a : ℂ).re) : a = 0 := by
  have h1 : (ZMod.stdAddChar a : ℂ).re = 1 := le_antisymm (lr_chi_re_le a) h
  have h2 : (ZMod.stdAddChar a : ℂ).im = 0 := by
    have h3 := lr_norm_chi a
    have h4 := Complex.sq_norm (ZMod.stdAddChar a : ℂ)
    rw [h3, Complex.normSq_apply, h1] at h4
    have h5 : (ZMod.stdAddChar a : ℂ).im * (ZMod.stdAddChar a : ℂ).im = 0 := by linarith
    exact mul_self_eq_zero.1 h5
  apply ZMod.injective_stdAddChar
  rw [AddChar.map_zero_eq_one]
  exact Complex.ext (by simpa using h1) (by simpa using h2)

theorem lr_gq_one (q : Pl L) (h : 1 ≤ gq q) : q = 0 := by
  rw [lr_gq_re] at h
  have h0 := lr_chi_re_le (q 0)
  have h1 := lr_chi_re_le (q 1)
  have e0 : q 0 = 0 := lr_chi_re_eq _ (by linarith)
  have e1 : q 1 = 0 := lr_chi_re_eq _ (by linarith)
  funext i
  fin_cases i
  · exact e0
  · exact e1

theorem lr_gq_zero : gq (0 : Pl L) = 1 := by
  rw [lr_gq_re]; simp

omit [NeZero L] in
theorem lr_pi_add (hL : Even L) : (lr_pi : Pl L) + lr_pi = 0 := by
  funext i
  simp only [Pi.add_apply, lr_pi, Pi.zero_apply]
  rw [← Nat.cast_add]
  obtain ⟨l, hl⟩ := hL
  have : L / 2 + L / 2 = L := by omega
  rw [this, ZMod.natCast_self]

theorem lr_abs_gq (hL : Even L) (q : Pl L) (h : ¬ |gq q| < 1) : q = 0 ∨ q = lr_pi := by
  rw [abs_lt, not_and_or, not_lt, not_lt] at h
  rcases h with h | h
  · right
    have h1 : 1 ≤ gq (q + lr_pi) := by rw [lr_gq_pi hL]; linarith
    have h2 := lr_gq_one _ h1
    have h3 : q + lr_pi = lr_pi + lr_pi := by rw [h2, lr_pi_add hL]
    exact add_right_cancel h3
  · left; exact lr_gq_one _ h

/-- bound of one term of the sum rule -/
theorem lr_term (hL : Even L) (q : Pl L) (hq : |gq q| < 1) :
    gq q * lr_F q 0 ≤ Zc L / 6 * (|gq q| * (1 / Real.sqrt ((1 - |gq q|) * (2 - |gq q|)) +
      1 / ((L : ℝ) * (1 - |gq q|)) + 1 / (L : ℝ))) := by
  rcases le_total 0 (gq q) with h | h
  · rw [abs_of_nonneg h] at hq ⊢
    have h1 := mul_le_mul_of_nonneg_left (lr_Fbound hL q hq) h
    calc _ ≤ _ := h1
      _ = _ := by ring
  · rw [abs_of_nonpos h] at hq ⊢
    have h2 := lr_Fbound hL (q + lr_pi) (by rw [lr_gq_pi hL]; exact hq)
    rw [lr_gq_pi hL, lr_F_pi hL] at h2
    have h1 := mul_le_mul_of_nonneg_left h2 (neg_nonneg.2 h)
    calc gq q * lr_F q 0 = -gq q * -lr_F q 0 := by ring
      _ ≤ _ := h1
      _ = _ := by ring

/-- lower bound for the zero mode -/
theorem lr_F0 (hL : Even L) (δ : ℝ)
    (h : (∑ q : Fin 2 → ZMod L, if |gq q| < 1 then
      |gq q| * (1 / Real.sqrt ((1 - |gq q|) * (2 - |gq q|)) + 1 / (L * (1 - |gq q|)) + 1 / L) else 0)
      ≤ (1 - δ) * (L : ℝ) ^ 2) :
    δ * (L:ℝ) ^ 2 * Zc L / 12 ≤ lr_F (0 : Pl L) 0 := by
  have hZ := one_le_Zc hL
  have hs := lr_sumrule hL
  have hne : (0 : Pl L) ≠ lr_pi := by
    intro h0
    have h1 := lr_gq_pi hL (0 : Pl L)
    rw [← h0, add_zero, lr_gq_zero] at h1
    norm_num at h1
  have h1 : ∑ q : Pl L, gq q * lr_F q 0 ≤
      ∑ q : Pl L, (Zc L / 6 * (if |gq q| < 1 then
      |gq q| * (1 / Real.sqrt ((1 - |gq q|) * (2 - |gq q|)) + 1 / (L * (1 - |gq q|)) + 1 / L) else 0) +
        ((if q = 0 then lr_F (0 : Pl L) 0 else 0) + (if q = lr_pi then lr_F (0 : Pl L) 0 else 0))) := by
    refine sum_le_sum fun q _ => ?_
    by_cases hq : |gq q| < 1
    · have hq0 : q ≠ 0 := by
        rintro rfl
        rw [lr_gq_zero] at hq
        norm_num at hq
      have hq1 : q ≠ lr_pi := by
        rintro rfl
        have h2 := lr_gq_pi hL (0 : Pl L)
        rw [zero_add, lr_gq_zero] at h2
        rw [h2] at hq
        norm_num at hq
      rw [ite_eq_left hq, ite_eq_right hq0, ite_eq_right hq1, add_zero, add_zero]
      exact lr_term hL q hq
    · rw [ite_eq_right hq, mul_zero, zero_add]
      rcases lr_abs_gq hL q hq with rfl | rfl
      · rw [ite_eq_left rfl, ite_eq_right hne, lr_gq_zero, one_mul, add_zero]
      · have h2 := lr_gq_pi hL (0 : Pl L)
        have h3 := lr_F_pi hL (0 : Pl L)
        rw [zero_add] at h2 h3
        rw [ite_eq_left rfl, ite_eq_right hne.symm, h2, h3, lr_gq_zero]
        linarith
  rw [hs, sum_add_distrib, sum_add_distrib, ← mul_sum, sum_ite_eq', sum_ite_eq', ite_eq_left (mem_univ _),
    ite_eq_left (mem_univ _)] at h1
  have h2 := mul_le_mul_of_nonneg_left h (by linarith : 0 ≤ Zc L / 6)
  linarith

/-! ### small momenta -/

theorem lr_cos_small (m : ℤ) (hm : 2 * |(m : ℝ)| ≤ L) :
    (ZMod.stdAddChar ((m : ℤ) : ZMod L) : ℂ).re ≤ 1 - 8 * (m:ℝ) ^ 2 / (L:ℝ) ^ 2 := by
  have hL0 : (0:ℝ) < L := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  rw [ZMod.stdAddChar_coe]
  have e : (2 * (Real.pi : ℂ) * Complex.I * (m : ℂ) / (L:ℂ)) = ((2 * Real.pi * m / L : ℝ) : ℂ) * Complex.I := by
    push_cast; ring
  rw [e, Complex.exp_ofReal_mul_I_re]
  have h1 : |2 * Real.pi * m / L| ≤ Real.pi := by
    rw [abs_div, abs_mul, abs_mul, abs_of_pos hL0, abs_of_pos Real.pi_pos, abs_of_pos (by norm_num : (0:ℝ) < 2),
      div_le_iff₀ hL0]
    nlinarith [Real.pi_pos]
  have h2 := Real.cos_le_one_sub_mul_cos_sq h1
  have hpi := Real.pi_pos
  calc _ ≤ _ := h2
    _ = 1 - 8 * (m:ℝ) ^ 2 / (L:ℝ) ^ 2 := by
      field_simp
      ring

theorem lr_small (hL : Even L) (m : Fin 2 → ℤ) (hm : m ≠ 0) (h0 : 2 * |(m 0 : ℝ)| ≤ L) (h1 : 2 * |(m 1 : ℝ)| ≤ L) :
    lr_F (md m : Pl L) 0 ≤ Zc L * L / 3 := by
  have hZ := one_le_Zc hL
  have hL0 : (0:ℝ) < L := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  have hL1 : (1:ℝ) ≤ L := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  have c0 := lr_cos_small (L := L) (m 0) h0
  have c1 := lr_cos_small (L := L) (m 1) h1
  have hms : 1 ≤ (m 0 : ℝ) ^ 2 + (m 1 : ℝ) ^ 2 := by
    have h2 : (1:ℤ) ≤ (m 0) ^ 2 + (m 1) ^ 2 := by
      by_contra hc
      push Not at hc
      have h3 : m 0 = 0 := by nlinarith [sq_nonneg (m 0), sq_nonneg (m 1)]
      have h4 : m 1 = 0 := by nlinarith [sq_nonneg (m 0), sq_nonneg (m 1)]
      exact hm (funext fun i => by fin_cases i <;> simp [h3, h4])
    exact_mod_cast h2
  have hg : 4 / (L:ℝ) ^ 2 ≤ 1 - gq (md m : Pl L) := by
    rw [lr_gq_re]
    simp only [md]
    have h5 : 4 / (L:ℝ) ^ 2 ≤ 4 * ((m 0 : ℝ) ^ 2 + (m 1 : ℝ) ^ 2) / (L:ℝ) ^ 2 := by
      gcongr
      linarith
    have h6 : 4 * ((m 0 : ℝ) ^ 2 + (m 1 : ℝ) ^ 2) / (L:ℝ) ^ 2 =
        (8 * (m 0 : ℝ) ^ 2 / (L:ℝ) ^ 2 + 8 * (m 1 : ℝ) ^ 2 / (L:ℝ) ^ 2) / 2 := by ring
    linarith
  have h4L : 0 < 4 / (L:ℝ) ^ 2 := by positivity
  have hb := lr_Fbound hL (md m : Pl L) (by linarith)
  generalize gq (md m : Pl L) = g at *
  have b1 : 1 / Real.sqrt ((1 - g) * (2 - g)) ≤ L / 2 := by
    have h2 : 2 / (L:ℝ) ≤ Real.sqrt ((1 - g) * (2 - g)) := by
      apply Real.le_sqrt_of_sq_le
      have : (2 / (L:ℝ)) ^ 2 = 4 / (L:ℝ) ^ 2 := by ring
      rw [this]
      nlinarith
    calc _ ≤ 1 / (2 / (L:ℝ)) := one_div_le_one_div_of_le (by positivity) h2
      _ = L / 2 := by field_simp
  have b2 : 1 / ((L:ℝ) * (1 - g)) ≤ L / 4 := by
    calc _ ≤ 1 / ((L:ℝ) * (4 / (L:ℝ) ^ 2)) :=
          one_div_le_one_div_of_le (by positivity) (mul_le_mul_of_nonneg_left hg hL0.le)
      _ = L / 4 := by field_simp
  have b3 : 1 / (L:ℝ) ≤ L := by
    rw [div_le_iff₀ hL0]; nlinarith
  have b4 : 1 / Real.sqrt ((1 - g) * (2 - g)) + 1 / ((L:ℝ) * (1 - g)) + 1 / (L:ℝ) ≤ 2 * L := by linarith
  have h7 := mul_le_mul_of_nonneg_left b4 (by linarith : 0 ≤ Zc L / 6)
  calc _ ≤ _ := hb
    _ ≤ _ := h7
    _ = _ := by ring

end

/-- long range order of the monomer correlation in one layer -/
theorem lro : ∃ c : ℝ, 0 < c ∧ ∀ m : Fin 2 → ℤ, m ≠ 0 → ∃ L0 : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L0 ≤ L →
    c * (L : ℝ) ^ 2 * Zc L ≤ ∑ z : Pl L, (1 - (pw (md m) z).re) * Zp [st 0 0, st 0 z] := by
  obtain ⟨δ, hδ, N0, hN⟩ := num_sum
  refine ⟨δ / 24, by positivity, fun m hm => ?_⟩
  refine ⟨N0 + ⌈2 * |(m 0 : ℝ)|⌉₊ + ⌈2 * |(m 1 : ℝ)|⌉₊ + ⌈8 / δ⌉₊, fun L _ hL hL0 => ?_⟩
  have hZ := one_le_Zc hL
  have h1 : N0 ≤ L := by omega
  have h2 : 2 * |(m 0 : ℝ)| ≤ L := by
    calc _ ≤ ((⌈2 * |(m 0 : ℝ)|⌉₊ : ℕ) : ℝ) := Nat.le_ceil _
      _ ≤ _ := Nat.cast_le.2 (by omega)
  have h3 : 2 * |(m 1 : ℝ)| ≤ L := by
    calc _ ≤ ((⌈2 * |(m 1 : ℝ)|⌉₊ : ℕ) : ℝ) := Nat.le_ceil _
      _ ≤ _ := Nat.cast_le.2 (by omega)
  have h4 : 8 / δ ≤ L := by
    calc _ ≤ ((⌈8 / δ⌉₊ : ℕ) : ℝ) := Nat.le_ceil _
      _ ≤ _ := Nat.cast_le.2 (by omega)
  have a1 := lr_F0 hL δ (hN L hL h1)
  have a2 := lr_small hL m hm h2 h3
  have e : ∑ z : Pl L, (1 - (pw (md m) z).re) * Zp [st 0 0, st 0 z] = lr_F (0 : Pl L) 0 - lr_F (md m : Pl L) 0 := by
    unfold lr_F
    rw [← sum_sub_distrib]
    refine sum_congr rfl fun z _ => ?_
    rw [lr_pw_zero_left, Complex.one_re]
    ring
  rw [e]
  have h5 : 8 ≤ δ * L := by
    rw [div_le_iff₀ hδ] at h4; linarith
  have hL1 : (0:ℝ) < L := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  have h6 : Zc L * L / 3 ≤ δ * (L:ℝ) ^ 2 * Zc L / 24 := by
    have h7 : 8 * (L * Zc L) ≤ (δ * L) * (L * Zc L) := mul_le_mul_of_nonneg_right h5 (by positivity)
    nlinarith
  linarith

end D3

end

/-! ### part QB -/
section

open Finset Matrix Dimer3D Classical

namespace D3

/-! ## contact term -/

/-- squared Frobenius norm -/
noncomputable def qb_fro {I : Type*} [Fintype I] (X : Matrix I I ℂ) : ℝ := ∑ i, ∑ k, ‖X i k‖ ^ 2

theorem qb_fro_nonneg {I : Type*} [Fintype I] (X : Matrix I I ℂ) : 0 ≤ qb_fro X :=
  Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem qb_fro_trace {I : Type*} [Fintype I] (X : Matrix I I ℂ) :
    ((qb_fro X : ℝ) : ℂ) = trace (Xᴴ * X) := by
  unfold qb_fro
  rw [Finset.sum_comm]
  simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, conjTranspose_apply]
  push_cast
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun k _ => ?_
  exact (Complex.conj_mul' (X k i)).symm

theorem qb_trace_mul_le {I : Type*} [Fintype I] (X Y : Matrix I I ℂ) :
    ‖trace (X * Y)‖ ≤ (qb_fro X + qb_fro Y) / 2 := by
  have h1 : ‖trace (X * Y)‖ ≤ ∑ i, ∑ k, ‖X i k‖ * ‖Y k i‖ := by
    simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)
    exact (norm_mul _ _).le
  have h2 : ∑ i, ∑ k, ‖X i k‖ * ‖Y k i‖ ≤ ∑ i, ∑ k, (‖X i k‖ ^ 2 / 2 + ‖Y k i‖ ^ 2 / 2) := by
    refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun k _ => ?_
    nlinarith [sq_nonneg (‖X i k‖ - ‖Y k i‖)]
  have h3 : ∑ i, ∑ k, (‖X i k‖ ^ 2 / 2 + ‖Y k i‖ ^ 2 / 2) = (qb_fro X + qb_fro Y) / 2 := by
    unfold qb_fro
    simp only [Finset.sum_add_distrib, ← Finset.sum_div]
    rw [Finset.sum_comm (f := fun i k => ‖Y k i‖ ^ 2)]
    ring
  linarith

section
variable {L : ℕ} [NeZero L]

theorem qb_bx_conj (p : Pl L) : (bx p)ᴴ = (bx p)ᵀ := by
  ext S S'
  simp only [conjTranspose_apply, transpose_apply, bx]
  split_ifs <;> simp

theorem qb_bxT_conj (p : Pl L) : ((bx p)ᵀ)ᴴ = bx p := by
  rw [← qb_bx_conj, conjTranspose_conjTranspose]

theorem qb_fro_split (p : Pl L) (X : Matrix (St L) (St L) ℂ) :
    qb_fro (bx p * X) + qb_fro ((bx p)ᵀ * X) = qb_fro X := by
  have h : ((qb_fro (bx p * X) + qb_fro ((bx p)ᵀ * X) : ℝ) : ℂ) = ((qb_fro X : ℝ) : ℂ) := by
    push_cast
    rw [qb_fro_trace, qb_fro_trace, qb_fro_trace, conjTranspose_mul, conjTranspose_mul,
      qb_bx_conj, qb_bxT_conj, ← trace_add]
    congr 1
    calc Xᴴ * (bx p)ᵀ * (bx p * X) + Xᴴ * bx p * ((bx p)ᵀ * X)
        = Xᴴ * (bx p * (bx p)ᵀ + (bx p)ᵀ * bx p) * X := by
          simp only [Matrix.mul_add, Matrix.add_mul, Matrix.mul_assoc]
          rw [add_comm]
      _ = Xᴴ * X := by rw [bx_anti, Matrix.mul_one]
  exact_mod_cast h

theorem qb_fro_bx (p : Pl L) (X : Matrix (St L) (St L) ℂ) : qb_fro (bx p * X) ≤ qb_fro X := by
  have := qb_fro_split p X
  have := qb_fro_nonneg ((bx p)ᵀ * X)
  linarith

theorem qb_fro_bxT (p : Pl L) (X : Matrix (St L) (St L) ℂ) : qb_fro ((bx p)ᵀ * X) ≤ qb_fro X := by
  have := qb_fro_split p X
  have := qb_fro_nonneg (bx p * X)
  linarith

/-- traces of contractions against the full transfer matrix -/
theorem qb_trace_contr (hL : Even L) (P : Matrix (St L) (St L) ℂ)
    (hP : ∀ X, qb_fro (P * X) ≤ qb_fro X) : ‖trace (P * W L ^ L)‖ ≤ Zc L := by
  obtain ⟨N, hN⟩ := hL
  have hpow : W L ^ L = W L ^ N * W L ^ N := by
    rw [← pow_add, ← hN]
  have hH : (W L ^ N)ᴴ = W L ^ N := (W_herm.pow N)
  have hZ : qb_fro (W L ^ N) = Zc L := by
    have h : ((qb_fro (W L ^ N) : ℝ) : ℂ) = ((Zc L : ℝ) : ℂ) := by
      rw [qb_fro_trace, hH, ← hpow, Zc_eq]
    exact_mod_cast h
  rw [hpow, ← Matrix.mul_assoc]
  have h1 := qb_trace_mul_le (P * W L ^ N) (W L ^ N)
  have h2 := hP (W L ^ N)
  linarith

theorem qb_contr1 (hL : Even L) (x y z w : Pl L) :
    ‖trace (bx x * bx y * ((bx w)ᵀ * (bx z)ᵀ) * W L ^ L)‖ ≤ Zc L := by
  apply qb_trace_contr hL
  intro X
  simp only [Matrix.mul_assoc]
  exact (qb_fro_bx _ _).trans ((qb_fro_bx _ _).trans ((qb_fro_bxT _ _).trans (qb_fro_bxT _ _)))

theorem qb_contr2 (hL : Even L) (x y z w : Pl L) :
    ‖trace ((bx w)ᵀ * (bx z)ᵀ * (bx x * bx y) * W L ^ L)‖ ≤ Zc L := by
  apply qb_trace_contr hL
  intro X
  simp only [Matrix.mul_assoc]
  exact (qb_fro_bxT _ _).trans ((qb_fro_bxT _ _).trans ((qb_fro_bx _ _).trans (qb_fro_bx _ _)))

theorem qb_comm4 (x y z w : Pl L) (h1 : x ≠ z) (h2 : x ≠ w) (h3 : y ≠ z) (h4 : y ≠ w) :
    bx x * bx y * ((bx w)ᵀ * (bx z)ᵀ) = (bx w)ᵀ * (bx z)ᵀ * (bx x * bx y) := by
  calc bx x * bx y * ((bx w)ᵀ * (bx z)ᵀ) = bx x * (bx y * (bx w)ᵀ) * (bx z)ᵀ := by
        simp only [Matrix.mul_assoc]
    _ = bx x * ((bx w)ᵀ * bx y) * (bx z)ᵀ := by rw [bx_comm_T y w h4]
    _ = (bx x * (bx w)ᵀ) * (bx y * (bx z)ᵀ) := by simp only [Matrix.mul_assoc]
    _ = ((bx w)ᵀ * bx x) * ((bx z)ᵀ * bx y) := by rw [bx_comm_T x w h2, bx_comm_T y z h3]
    _ = (bx w)ᵀ * (bx x * (bx z)ᵀ) * bx y := by simp only [Matrix.mul_assoc]
    _ = (bx w)ᵀ * ((bx z)ᵀ * bx x) * bx y := by rw [bx_comm_T x z h1]
    _ = (bx w)ᵀ * (bx z)ᵀ * (bx x * bx y) := by simp only [Matrix.mul_assoc]

/-- coefficients of the pair operator -/
noncomputable def qb_cf (m x y : Pl L) : ℂ :=
  if eps x = 1 ∧ eps y = -1 then (starRingEnd ℂ (pw m x) - starRingEnd ℂ (pw m y)) else 0

theorem qb_YY (m : Pl L) : YY m = ∑ x : Pl L, ∑ y : Pl L, qb_cf m x y • (bx x * bx y) := rfl

theorem qb_YYH (m : Pl L) :
    (YY m)ᴴ = ∑ x : Pl L, ∑ y : Pl L, starRingEnd ℂ (qb_cf m x y) • ((bx y)ᵀ * (bx x)ᵀ) := by
  rw [qb_YY, conjTranspose_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [conjTranspose_sum]
  refine Finset.sum_congr rfl fun y _ => ?_
  rw [conjTranspose_smul, conjTranspose_mul, qb_bx_conj, qb_bx_conj]
  rfl

theorem qb_norm_pw {ι : Type*} [Fintype ι] (k x : ι → ZMod L) : ‖pw k x‖ = 1 := by
  unfold pw
  rw [ZMod.stdAddChar_apply]
  exact Circle.norm_coe _

theorem qb_norm_cf (m x y : Pl L) : ‖qb_cf m x y‖ ≤ 2 := by
  unfold qb_cf
  split_ifs
  · refine (norm_sub_le _ _).trans ?_
    rw [RCLike.norm_conj, RCLike.norm_conj, qb_norm_pw, qb_norm_pw]
    norm_num
  · simp

end

section
variable {L : ℕ} [NeZero L]

theorem qb_card_Pl : Fintype.card (Pl L) = L ^ 2 := by
  simp [Pl, ZMod.card]

theorem qb_YY' (m : Pl L) :
    YY m = ∑ p : Pl L × Pl L, qb_cf m p.1 p.2 • (bx p.1 * bx p.2) := by
  rw [qb_YY, Fintype.sum_prod_type]

theorem qb_YYH' (m : Pl L) :
    (YY m)ᴴ = ∑ p : Pl L × Pl L, starRingEnd ℂ (qb_cf m p.1 p.2) • ((bx p.2)ᵀ * (bx p.1)ᵀ) := by
  rw [qb_YYH, Fintype.sum_prod_type]

theorem qb_count1 (a : ℝ) :
    ∑ p : Pl L × Pl L, ∑ q : Pl L × Pl L, (if p.1 = q.1 then a else 0) = (L : ℝ) ^ 6 * a := by
  have h : ∀ p : Pl L × Pl L, ∑ q : Pl L × Pl L, (if p.1 = q.1 then a else 0) = (L : ℝ) ^ 2 * a := by
    intro p
    calc ∑ q : Pl L × Pl L, (if p.1 = q.1 then a else 0)
        = ∑ q1 : Pl L, ∑ _q2 : Pl L, (if p.1 = q1 then a else 0) := Fintype.sum_prod_type _
      _ = (L : ℝ) ^ 2 * a := by
          rw [Finset.sum_comm]
          simp only [Finset.sum_ite_eq, Finset.mem_univ, ite_true, Finset.sum_const,
            Finset.card_univ, qb_card_Pl, nsmul_eq_mul]
          push_cast; ring
  simp only [h, Finset.sum_const, Finset.card_univ, Fintype.card_prod, qb_card_Pl, nsmul_eq_mul]
  push_cast; ring

theorem qb_count2 (a : ℝ) :
    ∑ p : Pl L × Pl L, ∑ q : Pl L × Pl L, (if p.2 = q.2 then a else 0) = (L : ℝ) ^ 6 * a := by
  have h : ∀ p : Pl L × Pl L, ∑ q : Pl L × Pl L, (if p.2 = q.2 then a else 0) = (L : ℝ) ^ 2 * a := by
    intro p
    calc ∑ q : Pl L × Pl L, (if p.2 = q.2 then a else 0)
        = ∑ _q1 : Pl L, ∑ q2 : Pl L, (if p.2 = q2 then a else 0) := Fintype.sum_prod_type _
      _ = (L : ℝ) ^ 2 * a := by
          simp only [Finset.sum_ite_eq, Finset.mem_univ, ite_true, Finset.sum_const,
            Finset.card_univ, qb_card_Pl, nsmul_eq_mul]
          push_cast; ring
  simp only [h, Finset.sum_const, Finset.card_univ, Fintype.card_prod, qb_card_Pl, nsmul_eq_mul]
  push_cast; ring

theorem qb_contact (hL : Even L) (m : Pl L) :
    ‖trace ((YY m)ᴴ * W L ^ L * YY m) - trace ((YY m)ᴴ * YY m * W L ^ L)‖ ≤
      16 * (L : ℝ) ^ 6 * Zc L := by
  have hZ : 0 ≤ Zc L := by
    unfold Zc; positivity
  have e1 : trace ((YY m)ᴴ * W L ^ L * YY m) =
      ∑ p : Pl L × Pl L, ∑ q : Pl L × Pl L, qb_cf m p.1 p.2 * starRingEnd ℂ (qb_cf m q.1 q.2) *
        trace (bx p.1 * bx p.2 * ((bx q.2)ᵀ * (bx q.1)ᵀ) * W L ^ L) := by
    rw [trace_mul_cycle, qb_YYH', qb_YY', Finset.sum_comm]
    simp only [Matrix.sum_mul, trace_sum, smul_mul_assoc, mul_smul_comm,
      trace_smul, smul_eq_mul, Finset.mul_sum]
    refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => ?_
    ring
  have e2 : trace ((YY m)ᴴ * YY m * W L ^ L) =
      ∑ p : Pl L × Pl L, ∑ q : Pl L × Pl L, qb_cf m p.1 p.2 * starRingEnd ℂ (qb_cf m q.1 q.2) *
        trace ((bx q.2)ᵀ * (bx q.1)ᵀ * (bx p.1 * bx p.2) * W L ^ L) := by
    rw [qb_YYH', qb_YY']
    simp only [Matrix.sum_mul, trace_sum, smul_mul_assoc, mul_smul_comm,
      trace_smul, smul_eq_mul, Finset.mul_sum]
    refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => ?_
    ring
  rw [e1, e2, ← Finset.sum_sub_distrib]
  simp only [← Finset.sum_sub_distrib, ← mul_sub]
  have key : ∀ p q : Pl L × Pl L, ‖qb_cf m p.1 p.2 * starRingEnd ℂ (qb_cf m q.1 q.2) *
      (trace (bx p.1 * bx p.2 * ((bx q.2)ᵀ * (bx q.1)ᵀ) * W L ^ L) -
        trace ((bx q.2)ᵀ * (bx q.1)ᵀ * (bx p.1 * bx p.2) * W L ^ L))‖ ≤
      (if p.1 = q.1 then 8 * Zc L else 0) + (if p.2 = q.2 then 8 * Zc L else 0) := by
    intro p q
    have hrhs : 0 ≤ (if p.1 = q.1 then 8 * Zc L else 0) + (if p.2 = q.2 then 8 * Zc L else 0) := by
      have : 0 ≤ 8 * Zc L := by positivity
      split_ifs <;> linarith
    by_cases hp : eps p.1 = 1 ∧ eps p.2 = -1
    swap
    · have : qb_cf m p.1 p.2 = 0 := by unfold qb_cf; rw [ite_eq_right hp]
      rw [this]; simpa using hrhs
    by_cases hq : eps q.1 = 1 ∧ eps q.2 = -1
    swap
    · have : qb_cf m q.1 q.2 = 0 := by unfold qb_cf; rw [ite_eq_right hq]
      rw [this]; simpa using hrhs
    by_cases h : p.1 = q.1 ∨ p.2 = q.2
    · have hge : 8 * Zc L ≤
          (if p.1 = q.1 then 8 * Zc L else 0) + (if p.2 = q.2 then 8 * Zc L else 0) := by
        have : 0 ≤ 8 * Zc L := by positivity
        rcases h with h | h
        · rw [ite_eq_left h]; split_ifs <;> linarith
        · rw [ite_eq_left h]; split_ifs <;> linarith
      refine le_trans ?_ hge
      have hc1 := qb_norm_cf m p.1 p.2
      have hc2 := qb_norm_cf m q.1 q.2
      have ht1 := qb_contr1 hL p.1 p.2 q.1 q.2
      have ht2 := qb_contr2 hL p.1 p.2 q.1 q.2
      rw [norm_mul, norm_mul, RCLike.norm_conj]
      calc _ ≤ (2 * 2) * (Zc L + Zc L) := by
            apply mul_le_mul
            · exact mul_le_mul hc1 hc2 (norm_nonneg _) (by norm_num)
            · exact (norm_sub_le _ _).trans (add_le_add ht1 ht2)
            · exact norm_nonneg _
            · norm_num
        _ = 8 * Zc L := by ring
    · push Not at h
      have hne : ∀ a b : Pl L, eps a = 1 → eps b = -1 → a ≠ b := by
        rintro a b ha hb rfl
        rw [ha] at hb; norm_num at hb
      rw [qb_comm4 p.1 p.2 q.1 q.2 h.1 (hne _ _ hp.1 hq.2) (hne _ _ hq.1 hp.2).symm h.2,
        sub_self, mul_zero, norm_zero]
      exact hrhs
  refine (norm_sum_le _ _).trans ?_
  refine (Finset.sum_le_sum fun p _ => (norm_sum_le _ _).trans
    (Finset.sum_le_sum fun q _ => key p q)).trans ?_
  simp only [Finset.sum_add_distrib]
  rw [qb_count1, qb_count2]
  exact le_of_eq (by ring)

end

section
variable {L : ℕ} [NeZero L]

/-- the pair-pair correlation between layers `t` and `t'` -/
noncomputable def qb_R (m : Pl L) (t t' : ZMod L) : ℂ :=
  ∑ x1 : Pl L, ∑ y1 : Pl L, ∑ x2 : Pl L, ∑ y2 : Pl L,
    starRingEnd ℂ (qb_cf m x1 y1) * qb_cf m x2 y2 *
      (Zp [st t x1, st t y1, st t' x2, st t' y2] : ℂ)

/-- the traces in the Bogoliubov factor -/
noncomputable def qb_T (m : Pl L) (k : ℕ) : ℂ :=
  trace ((YY m)ᴴ * W L ^ k * YY m * W L ^ (L - k))

theorem qb_R_pair (m : Pl L) (t t' : ZMod L) :
    qb_R m t t' = ∑ q : Pl L × Pl L, ∑ p : Pl L × Pl L,
      starRingEnd ℂ (qb_cf m p.1 p.2) * qb_cf m q.1 q.2 *
        (Zp [st t p.1, st t p.2, st t' q.1, st t' q.2] : ℂ) := by
  rw [Finset.sum_comm]
  simp only [Fintype.sum_prod_type]
  rfl

theorem qb_T_eq (m : Pl L) (t : ZMod L) (k : ℕ) (hk : k < L) :
    qb_T m k = qb_R m t (t + k + 1) := by
  rw [qb_R_pair]
  unfold qb_T
  rw [qb_YYH', qb_YY']
  simp only [Zp_four t k hk, Matrix.sum_mul, trace_sum, smul_mul_assoc,
    mul_smul_comm, trace_smul, smul_eq_mul, Finset.mul_sum]
  refine Finset.sum_congr rfl fun q _ => Finset.sum_congr rfl fun p _ => ?_
  ring

theorem qb_sum_range (f : ZMod L → ℂ) : ∑ t : ZMod L, f t = ∑ k ∈ range L, f (k : ZMod L) := by
  have hL : L ≠ 0 := NeZero.ne L
  symm
  refine Finset.sum_bij (fun (k : ℕ) _ => (k : ZMod L)) (fun _ _ => Finset.mem_univ _) ?_ ?_ ?_
  · intro a ha b hb hab
    have ha' := Finset.mem_range.1 ha
    have hb' := Finset.mem_range.1 hb
    have h := congrArg ZMod.val hab
    simpa [ZMod.val_natCast, Nat.mod_eq_of_lt ha', Nat.mod_eq_of_lt hb'] using h
  · intro b _
    exact ⟨b.val, Finset.mem_range.2 (ZMod.val_lt b), ZMod.natCast_zmod_val b⟩
  · intro a _; rfl

theorem qb_sum_shift (t : ZMod L) (f : ZMod L → ℂ) :
    ∑ t' : ZMod L, f t' = ∑ k ∈ range L, f (t + k + 1) := by
  rw [← qb_sum_range (fun s => f (t + s + 1))]
  exact (Fintype.sum_equiv ((Equiv.addLeft t).trans (Equiv.addRight 1)) _ _ (fun s => rfl)).symm

/-- layer sums with a character of order two -/
noncomputable def qb_TT (m : Pl L) (σ : ZMod L) : ℂ :=
  ∑ t : ZMod L, ∑ t' : ZMod L, ZMod.stdAddChar (σ * t) * ZMod.stdAddChar (σ * t') * qb_R m t t'

theorem qb_TT_eq (m : Pl L) (σ : ZMod L) (hσ : σ + σ = 0) :
    qb_TT m σ = L * ∑ k ∈ range L, ZMod.stdAddChar (σ * ((k : ZMod L) + 1)) * qb_T m k := by
  unfold qb_TT
  have h : ∀ t : ZMod L, ∑ t' : ZMod L,
      ZMod.stdAddChar (σ * t) * ZMod.stdAddChar (σ * t') * qb_R m t t' =
      ∑ k ∈ range L, ZMod.stdAddChar (σ * ((k : ZMod L) + 1)) * qb_T m k := by
    intro t
    rw [qb_sum_shift t]
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [qb_T_eq m t k (Finset.mem_range.1 hk), ← AddChar.map_add_eq_mul]
    congr 2
    have : σ * t + σ * (t + k + 1) = (σ + σ) * t + σ * (k + 1) := by ring
    rw [this, hσ, zero_mul, zero_add]
  rw [Finset.sum_congr rfl fun t _ => h t, Finset.sum_const, Finset.card_univ, ZMod.card,
    nsmul_eq_mul]

omit [NeZero L] in
theorem qb_half_half (hL : Even L) : ((L / 2 : ℕ) : ZMod L) + ((L / 2 : ℕ) : ZMod L) = 0 := by
  obtain ⟨N, hN⟩ := hL
  have : L / 2 + L / 2 = L := by omega
  rw [← Nat.cast_add, this, ZMod.natCast_self]

theorem qb_char_half (hL : Even L) (k : ℕ) :
    ZMod.stdAddChar (((L / 2 : ℕ) : ZMod L) * (k : ZMod L)) = (-1 : ℂ) ^ k := by
  have hL0 : (L : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne L
  obtain ⟨N, hN⟩ := hL
  have hN2 : L / 2 = N := by omega
  have h1 : ZMod.stdAddChar (((L / 2 : ℕ) : ZMod L)) = (-1 : ℂ) := by
    have := ZMod.stdAddChar_coe (N := L) ((L / 2 : ℕ) : ℤ)
    rw [show (((L / 2 : ℕ) : ℤ) : ZMod L) = ((L / 2 : ℕ) : ZMod L) from Int.cast_natCast _] at this
    rw [this, hN2, ← Complex.exp_pi_mul_I]
    congr 1
    have h2 : (L : ℂ) = N + N := by exact_mod_cast hN
    rw [h2] at hL0 ⊢
    have hN0 : (N : ℂ) ≠ 0 := by
      intro h; apply hL0; rw [h]; ring
    push_cast
    field_simp
    ring
  have h3 : ((L / 2 : ℕ) : ZMod L) * (k : ZMod L) = k • ((L / 2 : ℕ) : ZMod L) := by
    rw [nsmul_eq_mul, mul_comm]
  rw [h3, AddChar.map_nsmul_eq_pow, h1]

end

section
variable {L : ℕ} [NeZero L]

/-- layer and in-plane coordinates of a site -/
def qb_eqv : ZMod L × Pl L ≃ Site L where
  toFun p := st p.1 p.2
  invFun X := (X 0, Fin.tail X)
  left_inv p := by
    cases p
    simp [st]
  right_inv X := by
    simp [st]

theorem qb_sum_site (F : Site L → ℂ) : ∑ X : Site L, F X = ∑ t : ZMod L, ∑ x : Pl L, F (st t x) := by
  rw [← Fintype.sum_prod_type (fun p : ZMod L × Pl L => F (st p.1 p.2))]
  exact (Fintype.sum_equiv qb_eqv _ _ (fun p => rfl)).symm

omit [NeZero L] in
theorem qb_st_zero (t : ZMod L) (x : Pl L) : (st t x : Site L) 0 = t := by
  simp [st]

omit [NeZero L] in
theorem qb_st_tail (t : ZMod L) (x : Pl L) : Fin.tail (st t x : Site L) = x := by
  simp [st]

omit [NeZero L] in
theorem qb_sign_st (t : ZMod L) (x : Pl L) : sign (st t x) = (-1) ^ t.val * eps x := by
  unfold sign eps
  rw [Fin.sum_univ_succ, pow_add]
  simp [st]

omit [NeZero L] in
theorem qb_eps (x : Pl L) : eps x = 1 ∨ eps x = -1 := by
  unfold eps
  exact neg_one_pow_eq_or ℝ _

/-- conversion from in-plane parity to the parity of the site -/
theorem qb_parity (hL : Even L) (σ : ZMod L) (v : Pl L → ℂ) (G : Site L → Site L → ℂ)
    (hG : ∀ X Y, G X Y = G Y X) :
    ∑ t : ZMod L, ∑ x : Pl L, ∑ y : Pl L, ZMod.stdAddChar (σ * t) *
      (if eps x = 1 ∧ eps y = -1 then v x - v y else 0) * G (st t x) (st t y) =
    ∑ X : Site L, ∑ Y : Site L, (if sign X = 1 ∧ sign Y = -1 then
      (if X 0 = Y 0 then ZMod.stdAddChar ((σ + ((L / 2 : ℕ) : ZMod L)) * X 0) *
        (v (Fin.tail X) - v (Fin.tail Y)) else 0) else 0) * G X Y := by
  rw [qb_sum_site]
  refine Finset.sum_congr rfl fun t _ => ?_
  have h1 : ∀ x : Pl L, ∑ Y : Site L, (if sign (st t x) = 1 ∧ sign Y = -1 then
      (if (st t x : Site L) 0 = Y 0 then
        ZMod.stdAddChar ((σ + ((L / 2 : ℕ) : ZMod L)) * (st t x : Site L) 0) *
        (v (Fin.tail (st t x : Site L)) - v (Fin.tail Y)) else 0) else 0) * G (st t x) Y =
      ∑ y : Pl L, (if (-1 : ℝ) ^ t.val * eps x = 1 ∧ (-1 : ℝ) ^ t.val * eps y = -1 then
        ZMod.stdAddChar (σ * t) * (-1 : ℂ) ^ t.val * (v x - v y) else 0) *
        G (st t x) (st t y) := by
    intro x
    rw [qb_sum_site, Finset.sum_eq_single t]
    · refine Finset.sum_congr rfl fun y _ => ?_
      have hc : ZMod.stdAddChar ((σ + ((L / 2 : ℕ) : ZMod L)) * t) =
          ZMod.stdAddChar (σ * t) * (-1 : ℂ) ^ t.val := by
        rw [add_mul, AddChar.map_add_eq_mul]
        congr 1
        have := qb_char_half hL t.val
        rwa [ZMod.natCast_zmod_val] at this
      simp only [qb_st_zero, qb_st_tail, qb_sign_st, ite_true, hc]
    · intro s _ hs
      refine Finset.sum_eq_zero fun y _ => ?_
      simp only [qb_st_zero, ite_eq_right (Ne.symm hs), ite_self, zero_mul]
    · intro h; exact absurd (Finset.mem_univ _) h
  rw [Finset.sum_congr rfl fun x _ => h1 x]
  rcases Nat.even_or_odd t.val with ht | ht
  · refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
    rw [ht.neg_one_pow, ht.neg_one_pow]
    simp only [one_mul, mul_one, mul_ite, mul_zero]
  · rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
    rw [ht.neg_one_pow, ht.neg_one_pow, hG (st t x) (st t y)]
    congr 1
    have hiff : (-1 * eps x = 1 ∧ -1 * eps y = -1) ↔ (eps y = 1 ∧ eps x = -1) := by
      constructor
      · rintro ⟨h1, h2⟩; constructor <;> linarith
      · rintro ⟨h1, h2⟩; constructor <;> linarith
    simp only [hiff]
    split_ifs
    · ring
    · ring

end

section
variable {L : ℕ} [NeZero L]

theorem qb_pw_st (a : ZMod L) (κ : Pl L) (X : Site L) :
    pw (st a κ) X = ZMod.stdAddChar (a * X 0) * pw κ (Fin.tail X) := by
  unfold pw
  rw [Fin.sum_univ_succ, AddChar.map_add_eq_mul]
  rfl

theorem qb_pw_zero {ι : Type*} [Fintype ι] (x : ι → ZMod L) : pw (0 : ι → ZMod L) x = 1 := by
  unfold pw
  simp

theorem qb_pw_neg {ι : Type*} [Fintype ι] (k x : ι → ZMod L) :
    starRingEnd ℂ (pw k x) = pw (-k) x := by
  unfold pw
  rw [← AddChar.map_neg_eq_conj, ← Finset.sum_neg_distrib]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  simp

theorem qb_orth (b : ZMod L) :
    ∑ ω : ZMod L, (ZMod.stdAddChar (ω * b) : ℂ) = if b = 0 then (L : ℂ) else 0 := by
  rw [AddChar.sum_mulShift b (ZMod.isPrimitive_stdAddChar L), ZMod.card]
  split_ifs <;> simp

/-- first momentum of a term in the expansion of a pair -/
def qb_kX (ρ : ZMod L) (κ : Pl L) (τ : ZMod L × Bool) : Site L :=
  st (τ.1 + ρ) (if τ.2 then κ else 0)
/-- second momentum of a term in the expansion of a pair -/
def qb_kY (κ : Pl L) (τ : ZMod L × Bool) : Site L :=
  st (-τ.1) (if τ.2 then 0 else κ)
/-- sign of a term in the expansion of a pair -/
def qb_s (τ : ZMod L × Bool) : ℂ := if τ.2 then 1 else -1

theorem qb_fourier (ρ : ZMod L) (κ : Pl L) (X Y : Site L) :
    (if X 0 = Y 0 then ZMod.stdAddChar (ρ * X 0) *
      (pw κ (Fin.tail X) - pw κ (Fin.tail Y)) else 0) =
    (L : ℂ)⁻¹ * ∑ τ : ZMod L × Bool, qb_s τ * (pw (qb_kX ρ κ τ) X * pw (qb_kY κ τ) Y) := by
  have hL0 : (L : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne L
  have h : ∑ τ : ZMod L × Bool, qb_s τ * (pw (qb_kX ρ κ τ) X * pw (qb_kY κ τ) Y) =
      ∑ ω : ZMod L, ZMod.stdAddChar (ω * (X 0 - Y 0)) * (ZMod.stdAddChar (ρ * X 0) *
        (pw κ (Fin.tail X) - pw κ (Fin.tail Y))) := by
    rw [Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun ω _ => ?_
    have e : ZMod.stdAddChar (ω * (X 0 - Y 0)) * (ZMod.stdAddChar (ρ * X 0) : ℂ) =
        ZMod.stdAddChar ((ω + ρ) * X 0) * ZMod.stdAddChar (-ω * Y 0) := by
      rw [← AddChar.map_add_eq_mul, ← AddChar.map_add_eq_mul]
      congr 1
      ring
    rw [← mul_assoc, e, Fintype.sum_bool]
    simp only [qb_s, qb_kX, qb_kY, qb_pw_st, ite_true, qb_pw_zero, Bool.false_eq_true, ite_false]
    ring
  rw [h, ← Finset.sum_mul, qb_orth]
  by_cases hXY : X 0 = Y 0
  · rw [ite_eq_left hXY, ite_eq_left (sub_eq_zero.2 hXY)]
    field_simp
  · rw [ite_eq_right hXY, ite_eq_right (sub_ne_zero.2 hXY), zero_mul, mul_zero]

theorem qb_PF (hL : Even L) (σ : ZMod L) (κ : Pl L) (G : Site L → Site L → ℂ)
    (hG : ∀ X Y, G X Y = G Y X) :
    ∑ t : ZMod L, ∑ x : Pl L, ∑ y : Pl L, ZMod.stdAddChar (σ * t) *
      (if eps x = 1 ∧ eps y = -1 then pw κ x - pw κ y else 0) * G (st t x) (st t y) =
    (L : ℂ)⁻¹ * ∑ τ : ZMod L × Bool, qb_s τ * ∑ X : Site L, ∑ Y : Site L,
      (if sign X = 1 ∧ sign Y = -1 then
        pw (qb_kX (σ + ((L / 2 : ℕ) : ZMod L)) κ τ) X * pw (qb_kY κ τ) Y else 0) * G X Y := by
  rw [qb_parity hL σ (pw κ) G hG]
  simp only [qb_fourier]
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm (s := (Finset.univ : Finset (ZMod L × Bool)))]
  refine Finset.sum_congr rfl fun X _ => ?_
  rw [Finset.sum_comm (s := (Finset.univ : Finset (ZMod L × Bool)))]
  refine Finset.sum_congr rfl fun Y _ => ?_
  split_ifs with h
  · rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun τ _ => ?_
    ring
  · simp

/-- plane-wave sums of the four-monomer function on alternating sublattices -/
noncomputable def qb_T4 (k1 k2 k3 k4 : Site L) : ℂ :=
  ∑ x1 : Site L, ∑ x2 : Site L, ∑ x3 : Site L, ∑ x4 : Site L,
      (if sign x1 = 1 ∧ sign x2 = -1 ∧ sign x3 = 1 ∧ sign x4 = -1 then
        pw k1 x1 * pw k2 x2 * pw k3 x3 * pw k4 x4 else 0) * (Zp [x1, x2, x3, x4] : ℂ)

theorem qb_cf_eq (m x y : Pl L) :
    qb_cf m x y = if eps x = 1 ∧ eps y = -1 then pw (-m) x - pw (-m) y else 0 := by
  unfold qb_cf
  rw [qb_pw_neg, qb_pw_neg]

theorem qb_cf_conj (m x y : Pl L) :
    starRingEnd ℂ (qb_cf m x y) = if eps x = 1 ∧ eps y = -1 then pw m x - pw m y else 0 := by
  unfold qb_cf
  split_ifs
  · rw [map_sub, Complex.conj_conj, Complex.conj_conj]
  · simp

/-- partial sum over one of the two pairs -/
noncomputable def qb_G (m : Pl L) (σ : ZMod L) (X Y : Site L) : ℂ :=
  ∑ t : ZMod L, ∑ x : Pl L, ∑ y : Pl L, ZMod.stdAddChar (σ * t) *
    (if eps x = 1 ∧ eps y = -1 then pw (-m) x - pw (-m) y else 0) *
      (Zp [X, Y, st t x, st t y] : ℂ)

theorem qb_G_symm (m : Pl L) (σ : ZMod L) (X Y : Site L) : qb_G m σ X Y = qb_G m σ Y X := by
  unfold qb_G
  refine Finset.sum_congr rfl fun t _ => Finset.sum_congr rfl fun x _ =>
    Finset.sum_congr rfl fun y _ => ?_
  rw [Zp_list_perm (List.Perm.swap Y X [st t x, st t y])]

theorem qb_TT_G (m : Pl L) (σ : ZMod L) :
    qb_TT m σ = ∑ t : ZMod L, ∑ x : Pl L, ∑ y : Pl L, ZMod.stdAddChar (σ * t) *
      (if eps x = 1 ∧ eps y = -1 then pw m x - pw m y else 0) * qb_G m σ (st t x) (st t y) := by
  unfold qb_TT qb_R qb_G
  refine Finset.sum_congr rfl fun t _ => ?_
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun y _ => ?_
  refine Finset.sum_congr rfl fun t' _ => Finset.sum_congr rfl fun x2 _ =>
    Finset.sum_congr rfl fun y2 _ => ?_
  rw [qb_cf_conj, qb_cf_eq]
  ring

end

section
variable {L : ℕ} [NeZero L]

theorem qb_TT_T4 (hL : Even L) (m : Pl L) (σ : ZMod L) :
    qb_TT m σ = (L : ℂ)⁻¹ * ∑ τ1 : ZMod L × Bool, (L : ℂ)⁻¹ * ∑ τ2 : ZMod L × Bool,
      qb_s τ1 * qb_s τ2 * qb_T4 (qb_kX (σ + ((L / 2 : ℕ) : ZMod L)) m τ1) (qb_kY m τ1)
        (qb_kX (σ + ((L / 2 : ℕ) : ZMod L)) (-m) τ2) (qb_kY (-m) τ2) := by
  have hG : ∀ X Y : Site L, qb_G m σ X Y =
      (L : ℂ)⁻¹ * ∑ τ : ZMod L × Bool, qb_s τ * ∑ X2 : Site L, ∑ Y2 : Site L,
      (if sign X2 = 1 ∧ sign Y2 = -1 then
        pw (qb_kX (σ + ((L / 2 : ℕ) : ZMod L)) (-m) τ) X2 * pw (qb_kY (-m) τ) Y2 else 0) *
          (Zp [X, Y, X2, Y2] : ℂ) := by
    intro X Y
    unfold qb_G
    exact qb_PF hL σ (-m) (fun X2 Y2 => (Zp [X, Y, X2, Y2] : ℂ)) (fun X2 Y2 => by
      rw [Zp_list_perm (List.Perm.cons X (List.Perm.cons Y (List.Perm.swap Y2 X2 [])))])
  rw [qb_TT_G, qb_PF hL σ m (qb_G m σ) (qb_G_symm m σ)]
  congr 1
  refine Finset.sum_congr rfl fun τ1 _ => ?_
  simp only [hG]
  unfold qb_T4
  simp only [Finset.mul_sum]
  -- move the sum over the second momentum outside
  have e : ∀ F : Site L → Site L → (ZMod L × Bool) → ℂ,
      ∑ X : Site L, ∑ Y : Site L, ∑ τ2 : ZMod L × Bool, F X Y τ2 =
      ∑ τ2 : ZMod L × Bool, ∑ X : Site L, ∑ Y : Site L, F X Y τ2 := by
    intro F
    rw [Finset.sum_comm (s := (Finset.univ : Finset (ZMod L × Bool)))]
    refine Finset.sum_congr rfl fun X _ => ?_
    rw [Finset.sum_comm (s := (Finset.univ : Finset (ZMod L × Bool)))]
  rw [e]
  refine Finset.sum_congr rfl fun τ2 _ => Finset.sum_congr rfl fun X1 _ =>
    Finset.sum_congr rfl fun Y1 _ => Finset.sum_congr rfl fun X2 _ =>
    Finset.sum_congr rfl fun Y2 _ => ?_
  by_cases h1 : sign X1 = 1 ∧ sign Y1 = -1
  · by_cases h2 : sign X2 = 1 ∧ sign Y2 = -1
    · rw [ite_eq_left h1, ite_eq_left h2, ite_eq_left ⟨h1.1, h1.2, h2.1, h2.2⟩]
      ring
    · have h3 : ¬ (sign X1 = 1 ∧ sign Y1 = -1 ∧ sign X2 = 1 ∧ sign Y2 = -1) :=
        fun h => h2 h.2.2
      rw [ite_eq_right h2, ite_eq_right h3]
      ring
  · have h3 : ¬ (sign X1 = 1 ∧ sign Y1 = -1 ∧ sign X2 = 1 ∧ sign Y2 = -1) :=
      fun h => h1 ⟨h.1, h.2.1⟩
    rw [ite_eq_right h1, ite_eq_right h3]
    ring

theorem qb_cos_neg (a : ZMod L) :
    Real.cos (2 * Real.pi * (-a).val / L) = Real.cos (2 * Real.pi * a.val / L) := by
  have hL0 : (L : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne L
  rw [ZMod.neg_val]
  split_ifs with h
  · rw [h]; simp
  · rw [Nat.cast_sub (ZMod.val_lt a).le,
      show 2 * Real.pi * ((L : ℝ) - a.val) / L = 2 * Real.pi - 2 * Real.pi * a.val / L by
        field_simp, Real.cos_two_pi_sub]

theorem qb_NN_congr (k k' : Site L) (h : ∀ i, k' i = k i ∨ k' i = -k i) : NN k' = NN k := by
  have hep : ep3 k' = ep3 k := by
    unfold ep3
    refine Finset.sum_congr rfl fun i _ => ?_
    rcases h i with h | h
    · rw [h]
    · rw [h, qb_cos_neg]
  unfold NN
  rw [hep]

theorem qb_NN_neg (a : ZMod L) (κ : Pl L) : NN (st (-a) κ) = NN (st a κ) := by
  apply qb_NN_congr
  intro i
  refine Fin.cases ?_ (fun j => ?_) i
  · right; rfl
  · left; rfl

theorem qb_NN_neg' (a : ZMod L) (κ : Pl L) : NN (st a (-κ)) = NN (st a κ) := by
  apply qb_NN_congr
  intro i
  refine Fin.cases ?_ (fun j => ?_) i
  · left; rfl
  · right; rfl

omit [NeZero L] in
theorem qb_NN_nonneg (k : Site L) : 0 ≤ NN k := by
  unfold NN
  split_ifs <;> positivity

/-- mode sum for one pair -/
theorem qb_sum_tau (ρ : ZMod L) (hρ : ρ + ρ = 0) (κ : Pl L) :
    ∑ τ : ZMod L × Bool, NN (qb_kX ρ κ τ) * NN (qb_kY κ τ) =
      2 * ∑ ω : ZMod L, NN (st (ω + ρ) κ) * NN (st ω 0) := by
  rw [Fintype.sum_prod_type]
  simp only [Fintype.sum_bool, qb_kX, qb_kY, ite_true, Bool.false_eq_true, ite_false, qb_NN_neg]
  rw [Finset.sum_add_distrib, two_mul]
  congr 1
  rw [← Fintype.sum_equiv (Equiv.addRight ρ)
    (fun ω => NN (st (ω + ρ + ρ) (0 : Pl L)) * NN (st (ω + ρ) κ))
    (fun ω => NN (st (ω + ρ) (0 : Pl L)) * NN (st ω κ)) (fun ω => rfl)]
  refine Finset.sum_congr rfl fun ω _ => ?_
  rw [add_assoc, hρ, add_zero, mul_comm]

theorem qb_sum_tau_neg (ρ : ZMod L) (hρ : ρ + ρ = 0) (κ : Pl L) :
    ∑ τ : ZMod L × Bool, NN (qb_kX ρ (-κ) τ) * NN (qb_kY (-κ) τ) =
      2 * ∑ ω : ZMod L, NN (st (ω + ρ) κ) * NN (st ω 0) := by
  rw [qb_sum_tau ρ hρ]
  simp only [qb_NN_neg']

theorem qb_TT_bound (hL : Even L) (C : ℝ)
    (hC : ∀ k1 k2 k3 k4 : Site L,
      ‖qb_T4 k1 k2 k3 k4‖ ≤ C * Zc L * NN k1 * NN k2 * NN k3 * NN k4)
    (m : Pl L) (σ : ZMod L) (hσ : σ + σ = 0) :
    ‖qb_TT m σ‖ ≤ 4 * C * Zc L *
      (∑ ω : ZMod L, NN (st (ω + (σ + ((L / 2 : ℕ) : ZMod L))) m) * NN (st ω 0)) ^ 2 /
        (L : ℝ) ^ 2 := by
  have hL0 : (0 : ℝ) < L := by exact_mod_cast NeZero.pos L
  have hs : ∀ τ : ZMod L × Bool, ‖qb_s τ‖ = 1 := by
    intro τ; unfold qb_s; split_ifs <;> simp
  set ρ : ZMod L := σ + ((L / 2 : ℕ) : ZMod L) with hρdef
  have hρ : ρ + ρ = 0 := by
    have h := qb_half_half hL
    calc ρ + ρ = (σ + σ) + (((L / 2 : ℕ) : ZMod L) + ((L / 2 : ℕ) : ZMod L)) := by
          rw [hρdef]; ring
      _ = 0 := by rw [hσ, h, add_zero]
  rw [qb_TT_T4 hL, norm_mul, norm_inv, Complex.norm_natCast]
  have h1 : ‖∑ τ1 : ZMod L × Bool, (L : ℂ)⁻¹ * ∑ τ2 : ZMod L × Bool,
      qb_s τ1 * qb_s τ2 * qb_T4 (qb_kX ρ m τ1) (qb_kY m τ1) (qb_kX ρ (-m) τ2) (qb_kY (-m) τ2)‖ ≤
      ∑ τ1 : ZMod L × Bool, (L : ℝ)⁻¹ * ∑ τ2 : ZMod L × Bool,
        C * Zc L * NN (qb_kX ρ m τ1) * NN (qb_kY m τ1) *
          NN (qb_kX ρ (-m) τ2) * NN (qb_kY (-m) τ2) := by
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun τ1 _ => ?_)
    rw [norm_mul, norm_inv, Complex.norm_natCast]
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun τ2 _ => ?_)
    rw [norm_mul, norm_mul, hs, hs, one_mul, one_mul]
    exact hC _ _ _ _
  have h2 : ∑ τ1 : ZMod L × Bool, (L : ℝ)⁻¹ * ∑ τ2 : ZMod L × Bool,
        C * Zc L * NN (qb_kX ρ m τ1) * NN (qb_kY m τ1) *
          NN (qb_kX ρ (-m) τ2) * NN (qb_kY (-m) τ2) =
      (L : ℝ)⁻¹ * (C * Zc L) * ((∑ τ : ZMod L × Bool, NN (qb_kX ρ m τ) * NN (qb_kY m τ)) *
        (∑ τ : ZMod L × Bool, NN (qb_kX ρ (-m) τ) * NN (qb_kY (-m) τ))) := by
    rw [Finset.sum_mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun τ1 _ => ?_
    rw [Finset.mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun τ2 _ => ?_
    ring
  rw [h2, qb_sum_tau ρ hρ, qb_sum_tau_neg ρ hρ] at h1
  refine (mul_le_mul_of_nonneg_left h1 (by positivity)).trans (le_of_eq ?_)
  field_simp
  ring

end

/-- splitting of the sum over even and odd distances -/
theorem qb_alg (C : ℕ → ℝ) (c : ℝ) (N : ℕ) :
    2 * ∑ r ∈ range N, (C (2 * r) + C (2 * r + 2) + 2 * c * C (2 * r + 1)) =
      4 * ∑ k ∈ range (2 * N), C k -
        2 * (1 - c) * (∑ k ∈ range (2 * N), C k + ∑ k ∈ range (2 * N), (-1 : ℝ) ^ (k + 1) * C k) +
        2 * (C (2 * N) - C 0) := by
  induction N with
  | zero => simp
  | succ n ih =>
    have h1 : (-1 : ℝ) ^ (2 * n + 1) = -1 := (odd_two_mul_add_one n).neg_one_pow
    have h2 : (-1 : ℝ) ^ (2 * n + 1 + 1) = 1 := by rw [pow_succ, h1]; norm_num
    rw [Finset.sum_range_succ, mul_add, ih, show 2 * (n + 1) = 2 * n + 1 + 1 by ring]
    rw [Finset.sum_range_succ (fun k => C k) (2 * n + 1), Finset.sum_range_succ (fun k => C k) (2 * n),
      Finset.sum_range_succ (fun k => (-1 : ℝ) ^ (k + 1) * C k) (2 * n + 1),
      Finset.sum_range_succ (fun k => (-1 : ℝ) ^ (k + 1) * C k) (2 * n), h1, h2]
    ring

section
variable {L : ℕ} [NeZero L]

theorem qb_QQ_eq (hL : Even L) (m : Pl L) (θ : ℝ) :
    QQ L m θ = 4 * ∑ k ∈ range L, (qb_T m k).re -
        2 * (1 - Real.cos θ) * (∑ k ∈ range L, (qb_T m k).re +
          ∑ k ∈ range L, (-1 : ℝ) ^ (k + 1) * (qb_T m k).re) +
        2 * ((qb_T m L).re - (qb_T m 0).re) := by
  have h2 : 2 * (L / 2) = L := Nat.two_mul_div_two_of_even hL
  have h := qb_alg (fun k => (qb_T m k).re) (Real.cos θ) (L / 2)
  rw [h2] at h
  exact h

theorem qb_A_bound (m : Pl L) :
    |∑ k ∈ range L, (qb_T m k).re| ≤ ‖qb_TT m 0‖ / L := by
  have hL0 : (0 : ℝ) < L := by exact_mod_cast NeZero.pos L
  have h := qb_TT_eq m 0 (add_zero 0)
  simp only [zero_mul, AddChar.map_zero_eq_one, one_mul] at h
  rw [h, norm_mul, Complex.norm_natCast, mul_div_cancel_left₀ _ hL0.ne']
  rw [← Complex.re_sum]
  exact Complex.abs_re_le_norm _

theorem qb_B_bound (hL : Even L) (m : Pl L) :
    |∑ k ∈ range L, (-1 : ℝ) ^ (k + 1) * (qb_T m k).re| ≤
      ‖qb_TT m ((L / 2 : ℕ) : ZMod L)‖ / L := by
  have hL0 : (0 : ℝ) < L := by exact_mod_cast NeZero.pos L
  have h := qb_TT_eq m ((L / 2 : ℕ) : ZMod L) (qb_half_half hL)
  have h1 : ∀ k : ℕ, ZMod.stdAddChar (((L / 2 : ℕ) : ZMod L) * ((k : ZMod L) + 1)) =
      (((-1 : ℝ) ^ (k + 1) : ℝ) : ℂ) := by
    intro k
    have := qb_char_half hL (k + 1)
    push_cast at this ⊢
    exact this
  simp only [h1] at h
  rw [h, norm_mul, Complex.norm_natCast, mul_div_cancel_left₀ _ hL0.ne']
  have h2 : ∑ k ∈ range L, (-1 : ℝ) ^ (k + 1) * (qb_T m k).re =
      (∑ k ∈ range L, (((-1 : ℝ) ^ (k + 1) : ℝ) : ℂ) * qb_T m k).re := by
    rw [Complex.re_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Complex.re_ofReal_mul]
  rw [h2]
  exact Complex.abs_re_le_norm _

theorem qb_C_bound (hL : Even L) (m : Pl L) :
    |(qb_T m L).re - (qb_T m 0).re| ≤ 16 * (L : ℝ) ^ 6 * Zc L := by
  have h := qb_contact hL m
  have e1 : qb_T m L = trace ((YY m)ᴴ * W L ^ L * YY m) := by
    unfold qb_T
    rw [Nat.sub_self, pow_zero, Matrix.mul_one]
  have e2 : qb_T m 0 = trace ((YY m)ᴴ * YY m * W L ^ L) := by
    unfold qb_T
    rw [Nat.sub_zero, pow_zero, Matrix.mul_one]
  rw [← e1, ← e2] at h
  rw [← Complex.sub_re]
  exact (Complex.abs_re_le_norm _).trans h

end

/-- bound of the second factor in the Bogoliubov inequality -/
theorem Q_bound : ∃ C : ℝ, 0 < C ∧ ∀ (m : Fin 2 → ℤ) (n : ℤ), m ≠ 0 → ∃ L0 : ℕ, ∀ (L : ℕ) [NeZero L],
    Even L → L0 ≤ L →
    QQ L (md m) (2 * Real.pi * n / L) ≤
      C * Zc L * (L : ℝ) ^ 6 * (1 + (n : ℝ) ^ 2 / ((m 0 : ℝ) ^ 2 + (m 1 : ℝ) ^ 2)) := by
  obtain ⟨C1, hC1, h4⟩ := fourpt_pw
  obtain ⟨C2, hC2, hS⟩ := sumNN
  have hpi : 0 < Real.pi := Real.pi_pos
  refine ⟨32 * C1 * C2 + 16 * Real.pi ^ 2 * C1 * C2 + 32, by positivity, ?_⟩
  intro m n hm
  obtain ⟨L0, hL0⟩ := hS m hm
  refine ⟨L0, ?_⟩
  intro L _ hL hLL
  obtain ⟨hS0, hSh⟩ := hL0 L hL hLL
  have hLpos : (0 : ℝ) < L := by exact_mod_cast NeZero.pos L
  have hZ : 0 ≤ Zc L := by unfold Zc; positivity
  have hD : 0 < (m 0 : ℝ) ^ 2 + (m 1 : ℝ) ^ 2 := by
    have h01 : m 0 ≠ 0 ∨ m 1 ≠ 0 := by
      by_contra hcon
      push Not at hcon
      apply hm
      funext i
      fin_cases i
      · exact hcon.1
      · exact hcon.2
    rcases h01 with h | h
    · have : (m 0 : ℝ) ≠ 0 := by exact_mod_cast h
      positivity
    · have : (m 1 : ℝ) ≠ 0 := by exact_mod_cast h
      positivity
  set D : ℝ := (m 0 : ℝ) ^ 2 + (m 1 : ℝ) ^ 2 with hDdef
  have hmd0 : (md (0 : Fin 2 → ℤ) : Pl L) = 0 := by
    funext i; simp [md]
  rw [hmd0] at hS0 hSh
  have hhalf := qb_half_half hL
  -- the two layer sums
  have hA : |∑ k ∈ range L, (qb_T (md m : Pl L) k).re| ≤ 4 * C1 * C2 * Zc L * (L : ℝ) ^ 6 := by
    refine (qb_A_bound (md m)).trans ?_
    have h := qb_TT_bound hL C1 (h4 L hL) (md m) 0 (add_zero 0)
    rw [zero_add] at h
    rw [div_le_iff₀ hLpos]
    refine h.trans ?_
    rw [div_le_iff₀ (by positivity)]
    calc _ ≤ 4 * C1 * Zc L * (C2 * (L : ℝ) ^ 9) := by
          exact mul_le_mul_of_nonneg_left hSh (by positivity)
      _ = _ := by ring
  have hB : |∑ k ∈ range L, (-1 : ℝ) ^ (k + 1) * (qb_T (md m : Pl L) k).re| ≤
      4 * C1 * C2 * Zc L * (L : ℝ) ^ 8 / D := by
    refine (qb_B_bound hL (md m)).trans ?_
    have h := qb_TT_bound hL C1 (h4 L hL) (md m) _ hhalf
    rw [hhalf] at h
    simp only [add_zero] at h
    rw [div_le_iff₀ hLpos]
    refine h.trans ?_
    rw [div_le_iff₀ (by positivity)]
    calc _ ≤ 4 * C1 * Zc L * (C2 * (L : ℝ) ^ 11 / D) := by
          exact mul_le_mul_of_nonneg_left hS0 (by positivity)
      _ = _ := by ring
  have hC := qb_C_bound hL (md m : Pl L)
  -- the angle
  set θ : ℝ := 2 * Real.pi * n / L with hθ
  have hc0 : 0 ≤ 1 - Real.cos θ := by linarith [Real.cos_le_one θ]
  have hc2 : 1 - Real.cos θ ≤ 2 := by linarith [Real.neg_one_le_cos θ]
  have hcθ : 1 - Real.cos θ ≤ 2 * Real.pi ^ 2 * (n : ℝ) ^ 2 / (L : ℝ) ^ 2 := by
    have h := Real.one_sub_sq_div_two_le_cos (x := θ)
    have e : θ ^ 2 / 2 = 2 * Real.pi ^ 2 * (n : ℝ) ^ 2 / (L : ℝ) ^ 2 := by
      rw [hθ]; field_simp
    linarith
  rw [qb_QQ_eq hL]
  set A := ∑ k ∈ range L, (qb_T (md m : Pl L) k).re
  set B := ∑ k ∈ range L, (-1 : ℝ) ^ (k + 1) * (qb_T (md m : Pl L) k).re
  set c := 1 - Real.cos θ
  set K := (qb_T (md m : Pl L) L).re - (qb_T (md m : Pl L) 0).re
  have hA0 := abs_nonneg A
  have hB0 := abs_nonneg B
  have h1 : 4 * A ≤ 4 * (4 * C1 * C2 * Zc L * (L : ℝ) ^ 6) := by
    linarith [le_abs_self A]
  have h2 : -(2 * c * A) ≤ 4 * (4 * C1 * C2 * Zc L * (L : ℝ) ^ 6) := by
    calc -(2 * c * A) ≤ 2 * c * |A| := by
          have := neg_abs_le A
          nlinarith
      _ ≤ 2 * 2 * |A| := by nlinarith
      _ ≤ _ := by linarith
  have h3 : -(2 * c * B) ≤ 16 * Real.pi ^ 2 * C1 * C2 * Zc L * (L : ℝ) ^ 6 * ((n : ℝ) ^ 2 / D) := by
    calc -(2 * c * B) ≤ 2 * c * |B| := by
          have := neg_abs_le B
          nlinarith
      _ ≤ 2 * (2 * Real.pi ^ 2 * (n : ℝ) ^ 2 / (L : ℝ) ^ 2) *
          (4 * C1 * C2 * Zc L * (L : ℝ) ^ 8 / D) := by
          apply mul_le_mul _ hB hB0 (by positivity)
          linarith
      _ = _ := by field_simp; ring
  have h5 : 2 * K ≤ 32 * Zc L * (L : ℝ) ^ 6 := by
    linarith [le_abs_self K]
  have hx : 0 ≤ (n : ℝ) ^ 2 / D := by positivity
  have hZL : 0 ≤ Zc L * (L : ℝ) ^ 6 := by positivity
  have hCC : 0 ≤ C1 * C2 := by positivity
  calc 4 * A - 2 * c * (A + B) + 2 * K = 4 * A + -(2 * c * A) + -(2 * c * B) + 2 * K := by ring
    _ ≤ 4 * (4 * C1 * C2 * Zc L * (L : ℝ) ^ 6) + 4 * (4 * C1 * C2 * Zc L * (L : ℝ) ^ 6) +
        16 * Real.pi ^ 2 * C1 * C2 * Zc L * (L : ℝ) ^ 6 * ((n : ℝ) ^ 2 / D) +
          32 * Zc L * (L : ℝ) ^ 6 := by linarith
    _ = (32 * C1 * C2 + 32) * (Zc L * (L : ℝ) ^ 6) +
        16 * Real.pi ^ 2 * C1 * C2 * (Zc L * (L : ℝ) ^ 6) * ((n : ℝ) ^ 2 / D) := by ring
    _ ≤ (32 * C1 * C2 + 32) * (Zc L * (L : ℝ) ^ 6) +
        16 * Real.pi ^ 2 * C1 * C2 * (Zc L * (L : ℝ) ^ 6) * ((n : ℝ) ^ 2 / D) +
        ((32 * C1 * C2 + 32) * (Zc L * (L : ℝ) ^ 6) * ((n : ℝ) ^ 2 / D) +
          16 * Real.pi ^ 2 * C1 * C2 * (Zc L * (L : ℝ) ^ 6)) := by
        have : 0 ≤ (32 * C1 * C2 + 32) * (Zc L * (L : ℝ) ^ 6) * ((n : ℝ) ^ 2 / D) +
          16 * Real.pi ^ 2 * C1 * C2 * (Zc L * (L : ℝ) ^ 6) := by positivity
        linarith
    _ = _ := by ring

end D3

end

/-! ### part VE -/
section

open Finset Matrix Dimer3D Classical

namespace D3

set_option linter.unusedSectionVars false

section ve
variable {L : ℕ} [NeZero L]

theorem ve_sum_st {E : Type*} [AddCommMonoid E] (f : Site L → E) :
    ∑ x : Site L, f x = ∑ t : ZMod L, ∑ p : Pl L, f (st t p) := by
  rw [← (Fin.consEquiv (fun _ : Fin 3 => ZMod L)).sum_comp, Fintype.sum_prod_type]
  rfl

theorem ve_pow_mod (hL : Even L) (a : ℕ) : (-1 : ℝ) ^ (a % L) = (-1) ^ a := by
  conv_rhs => rw [← Nat.mod_add_div a L]
  rw [pow_add, pow_mul, hL.neg_one_pow, one_pow, mul_one]

/-- layer sign -/
noncomputable def ve_sg (t : ZMod L) : ℝ := (-1) ^ t.val

theorem ve_sg_add (hL : Even L) (t : ZMod L) (n : ℕ) : ve_sg (t + (n : ZMod L)) = ve_sg t * (-1) ^ n := by
  unfold ve_sg
  rw [ZMod.val_add, ve_pow_mod hL, pow_add, ZMod.val_natCast, ve_pow_mod hL]

theorem ve_sg_sq (t : ZMod L) : ve_sg t * ve_sg t = 1 := by
  unfold ve_sg
  rw [← pow_add, ← two_mul, pow_mul]; norm_num

theorem ve_sign_st (t : ZMod L) (p : Pl L) : sign (st t p) = ve_sg t * eps p := by
  unfold sign ve_sg eps
  rw [← pow_add, Fin.sum_univ_succ]
  rfl

theorem ve_pw_st (k : Site L) (t : ZMod L) (p : Pl L) :
    pw k (st t p) = ZMod.stdAddChar (k 0 * t) * pw (fun j => k (Fin.succ j)) p := by
  unfold pw
  rw [← AddChar.map_add_eq_mul, Fin.sum_univ_succ]
  rfl

/-- the vertical observable in one layer -/
noncomputable def ve_j (m : Pl L) (S : St L) : ℂ :=
  ∑ p : Pl L, pw m p * ((eps p * ((if S p then 1 else 0) - 1 / 6) : ℝ) : ℂ)

theorem ve_Bh (M : Finset (Edge L)) (k : Site L) :
    Bh M k 0 = ∑ t : ZMod L, ZMod.stdAddChar (k 0 * t) * (ve_sg t : ℂ) * ve_j (fun j => k (Fin.succ j)) (bitV M t) := by
  unfold Bh
  rw [ve_sum_st]
  refine Finset.sum_congr rfl fun t _ => ?_
  unfold ve_j
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [ve_pw_st]
  have : field M (st t p) 0 = ve_sg t * (eps p * ((if bitV M t p then 1 else 0) - 1 / 6)) := by
    unfold field
    rw [ve_sign_st]
    simp only [bitV, decide_eq_true_eq]
    ring
  rw [this]
  push_cast
  ring

theorem ve_sum_shift {E : Type*} [AddCommMonoid E] (f : ZMod L → E) (t : ZMod L) :
    ∑ s : ZMod L, f s = ∑ n ∈ range L, f (t + (n : ZMod L)) := by
  rw [← Equiv.sum_comp (Equiv.addLeft t) f]
  simp only [Equiv.coe_addLeft]
  symm
  apply Finset.sum_nbij' (fun n : ℕ => (n : ZMod L)) (fun s : ZMod L => s.val)
  · simp
  · intro s _; simpa using ZMod.val_lt s
  · intro n hn; exact ZMod.val_cast_of_lt (by simpa using hn)
  · intro s _; simp
  · simp

theorem ve_conj_char (x : ZMod L) : starRingEnd ℂ (ZMod.stdAddChar x) = ZMod.stdAddChar (-x) := by
  rw [AddChar.map_neg_eq_conj]

theorem ve_char_re (n : ℤ) (t : ℕ) :
    (ZMod.stdAddChar (-(((n : ℤ) : ZMod L) * (t : ZMod L))) : ℂ).re = Real.cos (2 * Real.pi * n / L * t) := by
  have : (-(((n : ℤ) : ZMod L) * (t : ZMod L))) = (((-(n * t) : ℤ)) : ZMod L) := by push_cast; ring
  rw [this, ZMod.stdAddChar_coe]
  have h2 : (2 * Real.pi * Complex.I * ((-(n * t) : ℤ) : ℂ) / (L : ℂ)) =
      ((-(2 * Real.pi * n / L * t) : ℝ) : ℂ) * Complex.I := by
    push_cast; ring
  rw [h2, Complex.exp_ofReal_mul_I_re, Real.cos_neg]

/-- structure factor of the vertical field in trace form -/
theorem ve_struct (hL : Even L) (n : ℤ) (m : Pl L) (k : Site L) (h0 : k 0 = (n : ZMod L))
    (hm : (fun j => k (Fin.succ j)) = m) :
    ∑ M ∈ cov L, ‖Bh M k 0‖ ^ 2 = L * ∑ t ∈ range L, Real.cos (2 * Real.pi * n / L * t) * (-1) ^ t *
      (trace (diagonal (ve_j m) * W L ^ t * (diagonal (ve_j m))ᴴ * W L ^ (L - t))).re := by
  set T : ℕ → ℂ := fun t => trace (diagonal (ve_j m) * W L ^ t * (diagonal (ve_j m))ᴴ * W L ^ (L - t)) with hT
  -- reality of the traces
  have hreal : ∀ t, (T t).im = 0 := by
    intro t
    have h1 : starRingEnd ℂ (T t) = T t := by
      simp only [hT]
      rw [starRingEnd_apply, ← trace_conjTranspose]
      simp only [conjTranspose_mul, conjTranspose_conjTranspose, conjTranspose_pow, (W_herm (L := L)).eq]
      rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, trace_mul_comm]
      simp only [Matrix.mul_assoc]
      rw [trace_mul_comm]
      simp only [Matrix.mul_assoc]
      rw [trace_mul_comm]
      simp only [Matrix.mul_assoc]
    exact Complex.conj_eq_iff_im.mp h1
  -- expansion of the square
  have hexp : ∀ M : Finset (Edge L), ((‖Bh M k 0‖ ^ 2 : ℝ) : ℂ) =
      ∑ t : ZMod L, ∑ r ∈ range L, ZMod.stdAddChar (-((n : ZMod L) * (r : ZMod L))) * ((-1) ^ r : ℝ) *
        (ve_j m (bitV M t) * starRingEnd ℂ (ve_j m (bitV M (t + r)))) := by
    intro M
    have h1 : ((‖Bh M k 0‖ ^ 2 : ℝ) : ℂ) = Bh M k 0 * starRingEnd ℂ (Bh M k 0) := by
      rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
    rw [h1, ve_Bh, map_sum, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun t _ => ?_
    rw [ve_sum_shift _ t]
    refine Finset.sum_congr rfl fun r _ => ?_
    rw [hm, h0]
    simp only [map_mul, Complex.conj_ofReal, ve_conj_char, ve_sg_add hL]
    have e1 : (ZMod.stdAddChar (-((n : ZMod L) * (r : ZMod L))) : ℂ) =
        ZMod.stdAddChar ((n : ZMod L) * t) * ZMod.stdAddChar (-((n : ZMod L) * (t + (r : ZMod L)))) := by
      rw [← AddChar.map_add_eq_mul]; congr 1; ring
    have e2 : ((ve_sg t : ℝ) : ℂ) * ((ve_sg t * (-1) ^ r : ℝ) : ℂ) = (((-1) ^ r : ℝ) : ℂ) := by
      rw [← Complex.ofReal_mul, ← mul_assoc, ve_sg_sq, one_mul]
    rw [e1, ← e2]
    ring
  have hsum : ((∑ M ∈ cov L, ‖Bh M k 0‖ ^ 2 : ℝ) : ℂ) =
      L * ∑ r ∈ range L, ZMod.stdAddChar (-((n : ZMod L) * (r : ZMod L))) * ((-1) ^ r : ℝ) * T r := by
    rw [Complex.ofReal_sum]
    simp_rw [hexp]
    rw [Finset.sum_comm]
    have : ∀ t : ZMod L, ∑ M ∈ cov L, ∑ r ∈ range L, ZMod.stdAddChar (-((n : ZMod L) * (r : ZMod L))) * ((-1) ^ r : ℝ) *
        (ve_j m (bitV M t) * starRingEnd ℂ (ve_j m (bitV M (t + (r : ZMod L))))) =
        ∑ r ∈ range L, ZMod.stdAddChar (-((n : ZMod L) * (r : ZMod L))) * ((-1) ^ r : ℝ) * T r := by
      intro t
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun r hr => ?_
      rw [← Finset.mul_sum]
      congr 1
      rw [two_vert (ve_j m) (fun S => starRingEnd ℂ (ve_j m S)) t r (by simpa using hr)]
      simp only [hT, diagonal_conjTranspose]
      rfl
    simp_rw [this]
    simp [ZMod.card]
  have := congrArg Complex.re hsum
  rw [Complex.ofReal_re] at this
  rw [this]
  rw [show (L : ℂ) = ((L : ℝ) : ℂ) by simp, Complex.re_ofReal_mul, Complex.re_sum]
  congr 1
  refine Finset.sum_congr rfl fun r _ => ?_
  rw [mul_assoc, mul_comm (((-1) ^ r : ℝ) : ℂ) (T r), ← mul_assoc, Complex.re_mul_ofReal, Complex.mul_re, hreal, mul_zero, sub_zero,
    ve_char_re]
  ring

/-! commutator -/
theorem ve_comm_bx (m : Pl L) (p : Pl L) :
    diagonal (ve_j m) * bx p - bx p * diagonal (ve_j m) = (-(pw m p * (eps p : ℂ))) • bx p := by
  ext S S'
  simp only [Matrix.sub_apply, diagonal_mul, mul_diagonal, Matrix.smul_apply, smul_eq_mul]
  unfold bx
  by_cases h : S p = false ∧ S' = Function.update S p true
  · rw [ite_eq_left h, mul_one, one_mul, mul_one]
    obtain ⟨h1, h2⟩ := h
    subst h2
    unfold ve_j
    rw [← Finset.sum_sub_distrib, Finset.sum_eq_single p]
    · simp [h1]; ring
    · intro q _ hq
      simp [Function.update_of_ne hq]
    · simp
  · rw [ite_eq_right h]; ring

theorem ve_comm_pair (m : Pl L) (x y : Pl L) :
    diagonal (ve_j m) * (bx x * bx y) - (bx x * bx y) * diagonal (ve_j m) =
      (-(pw m x * (eps x : ℂ) + pw m y * (eps y : ℂ))) • (bx x * bx y) := by
  have h : diagonal (ve_j m) * (bx x * bx y) - (bx x * bx y) * diagonal (ve_j m) =
      (diagonal (ve_j m) * bx x - bx x * diagonal (ve_j m)) * bx y +
      bx x * (diagonal (ve_j m) * bx y - bx y * diagonal (ve_j m)) := by
    simp only [Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_assoc]; abel
  rw [h, ve_comm_bx, ve_comm_bx, Matrix.smul_mul, Matrix.mul_smul, ← add_smul]
  congr 1; ring

/-- the layer correlation weight -/
noncomputable def ve_h (m z : Pl L) : ℝ := (1 - (pw m z).re) * Zp [st 0 0, st 0 z]

theorem ve_st_add (s t : ZMod L) (p q : Pl L) : st s p + st t q = st (s + t) (p + q) := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i <;> simp [st]

theorem ve_Zp_shift (x y : Pl L) : Zp [st 0 x, st 0 y] = Zp [st 0 0, st 0 (y - x)] := by
  rw [← Zp_translate (st 0 x) [st 0 0, st 0 (y - x)]]
  simp [ve_st_add]

theorem ve_eps_add (hL : Even L) (x y : Pl L) : eps (x + y) = eps x * eps y := by
  unfold eps
  rw [← pow_add, ← Finset.sum_add_distrib, Fin.sum_univ_two, Fin.sum_univ_two, pow_add, pow_add]
  simp only [Pi.add_apply]
  rw [ZMod.val_add, ZMod.val_add, ve_pow_mod hL, ve_pow_mod hL]

theorem ve_eps_sq (x : Pl L) : eps x = 1 ∨ eps x = -1 := by
  unfold eps; exact neg_one_pow_eq_or ℝ _

theorem ve_h_even (hL : Even L) (m z : Pl L) (hz : eps z = 1) : ve_h m z = 0 := by
  unfold ve_h
  rw [Zp_same_sign hL, mul_zero]
  rw [ve_sign_st, ve_sign_st, hz]
  simp [eps]

theorem ve_eps_neg (hL : Even L) (z : Pl L) : eps (-z) = eps z := by
  have h := ve_eps_add hL z (-z)
  have h0 : eps (0 : Pl L) = 1 := by simp [eps]
  rw [add_neg_cancel, h0] at h
  rcases ve_eps_sq z with h1 | h1 <;> rcases ve_eps_sq (-z) with h2 | h2 <;> rw [h1, h2] at h <;> rw [h1, h2] <;> norm_num at h

theorem ve_pw_neg (m z : Pl L) : pw m (-z) = starRingEnd ℂ (pw m z) := by
  unfold pw
  rw [ve_conj_char]
  congr 1
  simp

theorem ve_h_neg (m z : Pl L) : ve_h m (-z) = ve_h m z := by
  unfold ve_h
  rw [ve_pw_neg, Complex.conj_re]
  congr 1
  rw [Zp_list_perm (List.Perm.swap _ _ _), ve_Zp_shift]
  simp

theorem ve_pw_mul_conj (m x y : Pl L) : pw m x * starRingEnd ℂ (pw m y) = pw m (x - y) := by
  unfold pw
  rw [ve_conj_char, ← AddChar.map_add_eq_mul]
  congr 1
  simp only [Pi.sub_apply, mul_sub, Finset.sum_sub_distrib]
  ring

theorem ve_pw_normsq (m x : Pl L) : pw m x * starRingEnd ℂ (pw m x) = 1 := by
  rw [ve_pw_mul_conj]; simp [pw]

theorem ve_comm_trace (hL : Even L) (m : Pl L) :
    trace (W L ^ L * (diagonal (ve_j m) * YY m - YY m * diagonal (ve_j m))) =
      -((((L : ℝ) ^ 2 * ∑ z : Pl L, ve_h m z : ℝ)) : ℂ) := by
  -- termwise
  have h1 : diagonal (ve_j m) * YY m - YY m * diagonal (ve_j m) =
      ∑ x : Pl L, ∑ y : Pl L, (if eps x = 1 ∧ eps y = -1 then
        (-(((2 * (1 - (pw m (y - x)).re) : ℝ)) : ℂ)) else 0) • (bx x * bx y) := by
    unfold YY
    simp only [Matrix.mul_sum, Matrix.sum_mul, Matrix.mul_smul, Matrix.smul_mul, ← Finset.sum_sub_distrib, ← smul_sub, ve_comm_pair]
    refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
    rw [smul_smul]
    congr 1
    by_cases h : eps x = 1 ∧ eps y = -1
    · rw [ite_eq_left h, ite_eq_left h, h.1, h.2]
      have e1 := ve_pw_normsq m x
      have e2 := ve_pw_normsq m y
      have e3 := ve_pw_mul_conj m y x
      have e4 : pw m x * starRingEnd ℂ (pw m y) = starRingEnd ℂ (pw m (y - x)) := by
        rw [← e3, map_mul, Complex.conj_conj, mul_comm]
      have e5 : pw m (y - x) + starRingEnd ℂ (pw m (y - x)) = ((2 * (pw m (y - x)).re : ℝ) : ℂ) := Complex.add_conj _
      push_cast
      push_cast at e5
      linear_combination -e1 - e2 + e3 + e4 + e5
    · rw [ite_eq_right h, ite_eq_right h, zero_mul]
  rw [h1]
  simp only [Matrix.mul_sum, Matrix.trace_sum, Matrix.mul_smul, Matrix.trace_smul, ← Zp_layer 0, smul_eq_mul]
  have h2 : ∀ x y : Pl L, (if eps x = 1 ∧ eps y = -1 then
        (-(((2 * (1 - (pw m (y - x)).re) : ℝ)) : ℂ)) else 0) * (Zp [st 0 x, st 0 y] : ℂ) =
        -(((if eps x = 1 then 2 * ve_h m (y - x) else 0 : ℝ)) : ℂ) := by
    intro x y
    by_cases hx : eps x = 1
    · by_cases hy : eps y = -1
      · rw [ite_eq_left ⟨hx, hy⟩, ite_eq_left hx, ve_Zp_shift]
        unfold ve_h; push_cast; ring
      · have hy' : eps y = 1 := (ve_eps_sq y).resolve_right hy
        have : eps (y - x) = 1 := by rw [sub_eq_add_neg, ve_eps_add hL, ve_eps_neg hL, hx, hy']; norm_num
        rw [ite_eq_right (fun h => hy h.2), ite_eq_left hx, ve_h_even hL m _ this]; simp
    · rw [ite_eq_right (fun h => hx h.1), ite_eq_right hx]; simp
  simp_rw [h2]
  simp only [Finset.sum_neg_distrib, ← Complex.ofReal_sum]
  congr 2
  -- real identity
  have hS : ∀ x : Pl L, ∑ y : Pl L, ve_h m (y - x) = ∑ z, ve_h m z := by
    intro x
    exact Equiv.sum_comp (Equiv.subRight x) (ve_h m)
  have hA : ∑ x : Pl L, ∑ y : Pl L, (if eps x = 1 then 2 * ve_h m (y - x) else 0) =
      ∑ x : Pl L, ∑ y : Pl L, (if eps x = 1 then 0 else 2 * ve_h m (y - x)) := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
    have e1 : ve_h m (x - y) = ve_h m (y - x) := by rw [← ve_h_neg, neg_sub]
    by_cases hx : eps x = 1 <;> by_cases hy : eps y = 1
    · have : eps (y - x) = 1 := by rw [sub_eq_add_neg, ve_eps_add hL, ve_eps_neg hL, hx, hy]; norm_num
      simp [hx, hy, e1, ve_h_even hL m _ this]
    · simp [hx, hy]
    · simp [hx, hy, e1]
    · have hx' := (ve_eps_sq x).resolve_left hx
      have hy' := (ve_eps_sq y).resolve_left hy
      have : eps (y - x) = 1 := by rw [sub_eq_add_neg, ve_eps_add hL, ve_eps_neg hL, hx', hy']; norm_num
      simp [hx, hy, ve_h_even hL m _ this]
  have hB : ∑ x : Pl L, ∑ y : Pl L, (if eps x = 1 then 2 * ve_h m (y - x) else 0) +
      ∑ x : Pl L, ∑ y : Pl L, (if eps x = 1 then 0 else 2 * ve_h m (y - x)) = 2 * ((L : ℝ) ^ 2 * ∑ z, ve_h m z) := by
    rw [← Finset.sum_add_distrib]
    have : ∀ x : Pl L, ∑ y : Pl L, (if eps x = 1 then 2 * ve_h m (y - x) else 0) +
        ∑ y : Pl L, (if eps x = 1 then 0 else 2 * ve_h m (y - x)) = 2 * ∑ z, ve_h m z := by
      intro x
      rw [← hS x, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun y _ => ?_
      split_ifs <;> simp
    simp_rw [this]
    simp [ZMod.card]
    ring
  rw [← hA] at hB
  linarith

end ve

/-- lower bound for the vertical field component -/
theorem vert_lower : ∃ c : ℝ, 0 < c ∧ ∀ κ : Fin 3 → ℤ, (κ 1 ≠ 0 ∨ κ 2 ≠ 0) → ∃ L0 : ℕ,
    ∀ (L : ℕ) [NeZero L], Even L → L0 ≤ L →
    c * (((κ 1 : ℝ) ^ 2 + (κ 2 : ℝ) ^ 2) / ∑ i, (κ i : ℝ) ^ 2) * (L : ℝ) ^ 3 * Zc L ≤
      ∑ M ∈ cov L, ‖Bh M (md κ) 0‖ ^ 2 := by
  obtain ⟨c0, hc0, hlro⟩ := lro
  obtain ⟨C, hC, hQ⟩ := Q_bound
  refine ⟨c0 ^ 2 / C, by positivity, fun κ hκ => ?_⟩
  set m : Fin 2 → ℤ := fun j => κ (Fin.succ j) with hm
  have hm0 : m ≠ 0 := by
    intro h
    rcases hκ with h1 | h1
    · exact h1 (congrFun h 0)
    · exact h1 (congrFun h 1)
  obtain ⟨L1, h1⟩ := hlro m hm0
  obtain ⟨L2, h2⟩ := hQ m (κ 0) hm0
  refine ⟨max L1 L2, fun L _ hE hL => ?_⟩
  have hLpos : (0 : ℝ) < (L : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  have hZ : 0 < Zc L := lt_of_lt_of_le one_pos (one_le_Zc hE)
  have a1 := h1 L hE ((le_max_left _ _).trans hL)
  have a2 := h2 L hE ((le_max_right _ _).trans hL)
  have hm2 : (0 : ℝ) < (κ 1 : ℝ) ^ 2 + (κ 2 : ℝ) ^ 2 := by
    rcases hκ with h | h
    · have : (0 : ℝ) < (κ 1 : ℝ) ^ 2 := by positivity
      positivity
    · have : (0 : ℝ) < (κ 2 : ℝ) ^ 2 := by positivity
      positivity
  have hstr := ve_struct hE (κ 0) (md m) (md κ) rfl rfl
  have hl2 : 2 * (L / 2) = L := Nat.two_mul_div_two_of_even hE
  have hl0 : 0 < L / 2 := by
    have := Nat.pos_of_ne_zero (NeZero.ne L)
    omega
  have hbog := bogoliubov (W L) (diagonal (ve_j (md m))) (YY (md m)) W_herm
    (by rw [diagonal_conjTranspose, diagonal_mul_diagonal, diagonal_mul_diagonal]; congr 1; funext S; exact mul_comm _ _)
    (L / 2) hl0 (2 * Real.pi * (κ 0) / L) ⟨κ 0, by rw [hl2]; field_simp⟩
  rw [hl2] at hbog
  rw [ve_comm_trace hE, norm_neg, Complex.norm_real, Real.norm_eq_abs, sq_abs] at hbog
  set S : ℝ := ∑ t ∈ range L, Real.cos (2 * Real.pi * (κ 0) / L * t) * (-1) ^ t *
      (trace (diagonal (ve_j (md m)) * W L ^ t * (diagonal (ve_j (md m)))ᴴ * W L ^ (L - t))).re with hS
  have hbog' : ((L : ℝ) ^ 2 * ∑ z : Pl L, ve_h (md m) z) ^ 2 ≤ S * QQ L (md m) (2 * Real.pi * (κ 0) / L) := hbog
  rw [hstr]
  have a1' : c0 * (L : ℝ) ^ 2 * Zc L ≤ ∑ z : Pl L, ve_h (md m) z := a1
  have hSnn : 0 ≤ S := by
    have h : (0 : ℝ) ≤ ∑ M ∈ cov L, ‖Bh M (md κ) 0‖ ^ 2 := by positivity
    rw [hstr] at h
    exact nonneg_of_mul_nonneg_right h hLpos
  have b1 : ((L : ℝ) ^ 2 * (c0 * (L : ℝ) ^ 2 * Zc L)) ^ 2 ≤
      S * (C * Zc L * (L : ℝ) ^ 6 * (1 + (κ 0 : ℝ) ^ 2 / ((κ 1 : ℝ) ^ 2 + (κ 2 : ℝ) ^ 2))) := by
    refine le_trans ?_ (hbog'.trans (mul_le_mul_of_nonneg_left a2 hSnn))
    gcongr
  have hsum : ∑ i, (κ i : ℝ) ^ 2 = (κ 0 : ℝ) ^ 2 + ((κ 1 : ℝ) ^ 2 + (κ 2 : ℝ) ^ 2) := by
    rw [Fin.sum_univ_three]; ring
  rw [hsum]
  set A : ℝ := (κ 1 : ℝ) ^ 2 + (κ 2 : ℝ) ^ 2 with hA
  set B : ℝ := (κ 0 : ℝ) ^ 2 with hB
  have hB0 : 0 ≤ B := sq_nonneg _
  have b2 : c0 ^ 2 * (L : ℝ) ^ 2 * Zc L * A ≤ S * C * (B + A) := by
    have e1 : (1 + B / A) = (B + A) / A := by field_simp; ring
    rw [e1] at b1
    have e2 : S * (C * Zc L * (L : ℝ) ^ 6 * ((B + A) / A)) = (S * C * (B + A)) * (Zc L * (L : ℝ) ^ 6) / A := by ring
    rw [e2, le_div_iff₀ hm2] at b1
    have e3 : ((L : ℝ) ^ 2 * (c0 * (L : ℝ) ^ 2 * Zc L)) ^ 2 * A = (c0 ^ 2 * (L : ℝ) ^ 2 * Zc L * A) * (Zc L * (L : ℝ) ^ 6) := by ring
    rw [e3] at b1
    exact le_of_mul_le_mul_right b1 (by positivity)
  have hAB : 0 < B + A := by positivity
  have e4 : c0 ^ 2 / C * (A / (B + A)) * (L : ℝ) ^ 3 * Zc L = L * ((c0 ^ 2 * (L : ℝ) ^ 2 * Zc L * A) / (C * (B + A))) := by
    field_simp
  rw [e4]
  apply mul_le_mul_of_nonneg_left _ hLpos.le
  rw [div_le_iff₀ (by positivity)]
  linarith

end D3

end

/-! ### part SL -/
section

open Finset Matrix Dimer3D Classical

namespace D3

set_option linter.unusedSectionVars false

section sl
variable {L : ℕ} [NeZero L]

/-- in-plane observable -/
noncomputable def sl_I (h : Fin 2 → ℂ) (m : Pl L) (E : Ed L) : ℂ :=
  ∑ p : Pl L, ∑ j : Fin 2, h j * (pw m p * ((eps p * ((if E (p, j) then 1 else 0) - 1 / 6) : ℝ) : ℂ))

theorem sl_Bh (h : Fin 2 → ℂ) (M : Finset (Edge L)) (k : Site L) :
    ∑ j : Fin 2, h j * Bh M k (Fin.succ j) =
      ∑ t : ZMod L, ZMod.stdAddChar (k 0 * t) * (ve_sg t : ℂ) * sl_I h (fun j => k (Fin.succ j)) (bitE M t) := by
  have h1 : ∀ j : Fin 2, h j * Bh M k (Fin.succ j) =
      ∑ t : ZMod L, ∑ p : Pl L, ZMod.stdAddChar (k 0 * t) * (ve_sg t : ℂ) *
        (h j * (pw (fun j => k (Fin.succ j)) p * ((eps p * ((if bitE M t (p, j) then 1 else 0) - 1 / 6) : ℝ) : ℂ))) := by
    intro j
    unfold Bh
    rw [ve_sum_st, Finset.mul_sum]
    refine Finset.sum_congr rfl fun t _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [ve_pw_st]
    have : field M (st t p) (Fin.succ j) = ve_sg t * (eps p * ((if bitE M t (p, j) then 1 else 0) - 1 / 6)) := by
      unfold field
      rw [ve_sign_st]
      simp only [bitE, decide_eq_true_eq]
      ring
    rw [this]
    push_cast
    ring
  simp_rw [h1]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun t _ => ?_
  unfold sl_I
  rw [Finset.mul_sum, Finset.sum_comm]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [Finset.mul_sum]

/-- trace entering the in-plane structure factor -/
noncomputable def sl_T (h : Fin 2 → ℂ) (m : Pl L) (r : ℕ) : ℂ :=
  trace (WI (sl_I h m) * W L ^ (r - 1) * (WI (sl_I h m))ᴴ * W L ^ (L - r - 1))

theorem sl_T_real (h : Fin 2 → ℂ) (m : Pl L) (r : ℕ) : (sl_T h m r).im = 0 := by
  have h1 : starRingEnd ℂ (sl_T h m r) = sl_T h m r := by
    unfold sl_T
    rw [starRingEnd_apply, ← trace_conjTranspose]
    simp only [conjTranspose_mul, conjTranspose_conjTranspose, conjTranspose_pow, (W_herm (L := L)).eq]
    rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, trace_mul_comm]
    simp only [Matrix.mul_assoc]
    rw [trace_mul_comm]
    simp only [Matrix.mul_assoc]
    rw [trace_mul_comm]
    simp only [Matrix.mul_assoc]
  exact Complex.conj_eq_iff_im.mp h1

theorem sl_struct (hL : Even L) (h : Fin 2 → ℂ) (n : ℤ) (m : Pl L) :
    ∑ M ∈ cov L, ‖∑ j : Fin 2, h j * Bh M (st (n : ZMod L) m) (Fin.succ j)‖ ^ 2 =
      (∑ t : ZMod L, ∑ M ∈ cov L, ‖sl_I h m (bitE M t)‖ ^ 2) +
      L * ∑ r ∈ Ico 1 L, (-1) ^ r * Real.cos (2 * Real.pi * n / L * r) * (sl_T h m r).re := by
  have hexp : ∀ M : Finset (Edge L), ((‖∑ j : Fin 2, h j * Bh M (st (n : ZMod L) m) (Fin.succ j)‖ ^ 2 : ℝ) : ℂ) =
      ∑ t : ZMod L, ∑ r ∈ range L, ZMod.stdAddChar (-((n : ZMod L) * (r : ZMod L))) * ((-1) ^ r : ℝ) *
        (sl_I h m (bitE M t) * starRingEnd ℂ (sl_I h m (bitE M (t + (r : ZMod L))))) := by
    intro M
    have h1 : ∀ z : ℂ, ((‖z‖ ^ 2 : ℝ) : ℂ) = z * starRingEnd ℂ z := by
      intro z
      rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
    rw [h1, sl_Bh, map_sum, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun t _ => ?_
    rw [ve_sum_shift _ t]
    refine Finset.sum_congr rfl fun r _ => ?_
    have hm : (fun j => (st (n : ZMod L) m) (Fin.succ j)) = m := by funext j; simp [st]
    have h0 : (st (n : ZMod L) m) 0 = (n : ZMod L) := by simp [st]
    rw [hm, h0]
    simp only [map_mul, Complex.conj_ofReal, ve_conj_char, ve_sg_add hL]
    have e1 : (ZMod.stdAddChar (-((n : ZMod L) * (r : ZMod L))) : ℂ) =
        ZMod.stdAddChar ((n : ZMod L) * t) * ZMod.stdAddChar (-((n : ZMod L) * (t + (r : ZMod L)))) := by
      rw [← AddChar.map_add_eq_mul]; congr 1; ring
    have e2 : ((ve_sg t : ℝ) : ℂ) * ((ve_sg t * (-1) ^ r : ℝ) : ℂ) = (((-1) ^ r : ℝ) : ℂ) := by
      rw [← Complex.ofReal_mul, ← mul_assoc, ve_sg_sq, one_mul]
    rw [e1, ← e2]
    ring
  have hLpos : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have hsum : ((∑ M ∈ cov L, ‖∑ j : Fin 2, h j * Bh M (st (n : ZMod L) m) (Fin.succ j)‖ ^ 2 : ℝ) : ℂ) =
      ((∑ t : ZMod L, ∑ M ∈ cov L, ‖sl_I h m (bitE M t)‖ ^ 2 : ℝ) : ℂ) +
      L * ∑ r ∈ Ico 1 L, ZMod.stdAddChar (-((n : ZMod L) * (r : ZMod L))) * ((-1) ^ r : ℝ) * sl_T h m r := by
    rw [Complex.ofReal_sum]
    simp_rw [hexp]
    rw [Finset.sum_comm]
    have : ∀ t : ZMod L, ∑ M ∈ cov L, ∑ r ∈ range L, ZMod.stdAddChar (-((n : ZMod L) * (r : ZMod L))) * ((-1) ^ r : ℝ) *
        (sl_I h m (bitE M t) * starRingEnd ℂ (sl_I h m (bitE M (t + (r : ZMod L))))) =
        ((∑ M ∈ cov L, ‖sl_I h m (bitE M t)‖ ^ 2 : ℝ) : ℂ) +
        ∑ r ∈ Ico 1 L, ZMod.stdAddChar (-((n : ZMod L) * (r : ZMod L))) * ((-1) ^ r : ℝ) * sl_T h m r := by
      intro t
      rw [Finset.sum_comm, Finset.range_eq_Ico, Finset.sum_eq_sum_Ico_succ_bot hLpos]
      congr 1
      · rw [Complex.ofReal_sum]
        refine Finset.sum_congr rfl fun M _ => ?_
        simp [Complex.mul_conj, Complex.normSq_eq_norm_sq]
      · refine Finset.sum_congr rfl fun r hr => ?_
        rw [← Finset.mul_sum]
        congr 1
        have hr' := Finset.mem_Ico.mp hr
        rw [two_plane (sl_I h m) (fun S => starRingEnd ℂ (sl_I h m S)) t r (by omega) (by omega)]
        unfold sl_T
        rw [WI_conjTranspose]
    simp_rw [this]
    rw [Finset.sum_add_distrib, Complex.ofReal_sum]
    simp [ZMod.card]
  have := congrArg Complex.re hsum
  rw [Complex.ofReal_re, Complex.add_re, Complex.ofReal_re] at this
  rw [this, show (L : ℂ) = ((L : ℝ) : ℂ) by simp, Complex.re_ofReal_mul, Complex.re_sum]
  congr 2
  refine Finset.sum_congr rfl fun r _ => ?_
  rw [mul_assoc, mul_comm (((-1) ^ r : ℝ) : ℂ) (sl_T h m r), ← mul_assoc, Complex.re_mul_ofReal, Complex.mul_re, sl_T_real,
    mul_zero, sub_zero, ve_char_re]
  ring

/-- monotonicity in the momentum along direction 0 -/
theorem sl_mono (hL : Even L) (h : Fin 2 → ℂ) (n : ℤ) (m : Pl L) :
    ∑ M ∈ cov L, ‖∑ j : Fin 2, h j * Bh M (st 0 m) (Fin.succ j)‖ ^ 2 ≤
    ∑ M ∈ cov L, ‖∑ j : Fin 2, h j * Bh M (st (n : ZMod L) m) (Fin.succ j)‖ ^ 2 := by
  have e0 := sl_struct hL h 0 m
  rw [Int.cast_zero] at e0
  rw [e0, sl_struct hL h n m]
  have hLpos : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have hLr : (L : ℝ) ≠ 0 := by exact_mod_cast hLpos.ne'
  have hl2 : 2 * (L / 2) = L := Nat.two_mul_div_two_of_even hL
  have hl0 : 0 < L / 2 := by omega
  have hmono := mono_abs (W L) (WI (sl_I h m)) W_herm (L / 2) hl0 (2 * Real.pi * n / L) ⟨n, by rw [hl2]; field_simp⟩
  rw [hl2] at hmono
  have : ∑ k ∈ Ico 1 L, (-1 : ℝ) ^ k * (Real.cos (2 * Real.pi * n / L * k) - 1) *
      (trace (WI (sl_I h m) * W L ^ (k - 1) * (WI (sl_I h m))ᴴ * W L ^ (L - k - 1))).re =
      ∑ r ∈ Ico 1 L, (-1) ^ r * Real.cos (2 * Real.pi * n / L * r) * (sl_T h m r).re -
      ∑ r ∈ Ico 1 L, (-1) ^ r * Real.cos (2 * Real.pi * (0 : ℤ) / L * r) * (sl_T h m r).re := by
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun r _ => ?_
    unfold sl_T
    simp
    ring
  rw [this] at hmono
  have h3 := mul_nonneg (Nat.cast_nonneg (α := ℝ) L) hmono
  linarith [h3]

/-- quadratic form of the structure factor -/
noncomputable def sl_E (L : ℕ) [NeZero L] (a : Fin 3 → ℂ) (k : Site L) : ℝ := ∑ M ∈ cov L, ‖∑ i, a i * Bh M k i‖ ^ 2

theorem sl_E_perm (hL : Even L) (σ : Equiv.Perm (Fin 3)) (a : Fin 3 → ℂ) (k : Site L) :
    sl_E L a k = sl_E L (a ∘ σ) (k ∘ σ) := by
  unfold sl_E
  rw [sum_cov_perm hL σ (fun B => ‖∑ i, a i * B k i‖ ^ 2)]
  refine Finset.sum_congr rfl fun M _ => ?_
  congr 2
  rw [← Equiv.sum_comp σ]
  simp

/-- elimination of the vertical component -/
theorem sl_elim (hL : Even L) (a : Fin 3 → ℂ) (n : ℤ) (m : Pl L) :
    ∑ M ∈ cov L, ‖∑ j : Fin 2, a (Fin.succ j) * Bh M (st 0 m) (Fin.succ j)‖ ^ 2 ≤ sl_E L a (st (n : ZMod L) m) := by
  by_cases hn : (n : ZMod L) = 0
  · -- reflection symmetry
    rw [hn]
    set k : Site L := st 0 m with hk
    have hk0 : k 0 = 0 := by simp [hk, st]
    unfold sl_E
    have h1 := sum_cov_reflect hL k hk0 (fun B => ‖∑ i, a i * B i‖ ^ 2)
    have h2 : ∀ M : Finset (Edge L), ‖∑ j : Fin 2, a (Fin.succ j) * Bh M k (Fin.succ j)‖ ^ 2 ≤
        (‖∑ i, a i * Bh M k i‖ ^ 2 + ‖∑ i, a i * (if i = 0 then -Bh M k i else Bh M k i)‖ ^ 2) / 2 := by
      intro M
      rw [Fin.sum_univ_succ (f := fun i => a i * Bh M k i), Fin.sum_univ_succ (f := fun i => a i * (if i = 0 then -Bh M k i else Bh M k i))]
      simp only [Fin.succ_ne_zero, ite_false, ite_true]
      set V := ∑ j : Fin 2, a (Fin.succ j) * Bh M k (Fin.succ j)
      set U := a 0 * Bh M k 0
      have h3 := parallelogram_law_with_norm ℝ V U
      have h4 : ‖U + V‖ = ‖V + U‖ := by rw [add_comm]
      have h5 : ‖a 0 * -Bh M k 0 + V‖ = ‖V - U‖ := by congr 1; simp only [U]; ring
      rw [h4, h5]
      nlinarith [norm_nonneg U, sq_nonneg ‖U‖]
    calc _ ≤ ∑ M ∈ cov L, (‖∑ i, a i * Bh M k i‖ ^ 2 + ‖∑ i, a i * (if i = 0 then -Bh M k i else Bh M k i)‖ ^ 2) / 2 :=
          Finset.sum_le_sum fun M _ => h2 M
      _ = _ := by
        rw [← Finset.sum_div, Finset.sum_add_distrib, ← h1]; ring
  · -- Gauss law
    set d : Fin 2 → ℂ := fun j => 1 - ZMod.stdAddChar (m j) with hd
    set d0 : ℂ := 1 - ZMod.stdAddChar (n : ZMod L) with hd0
    have hd0' : d0 ≠ 0 := by
      intro h
      apply hn
      have h1 : (ZMod.stdAddChar (n : ZMod L) : ℂ) = ZMod.stdAddChar (0 : ZMod L) := by
        rw [AddChar.map_zero_eq_one]; exact (sub_eq_zero.mp h).symm
      exact ZMod.injective_stdAddChar h1
    set h : Fin 2 → ℂ := fun j => a (Fin.succ j) - a 0 / d0 * d j with hh
    have e1 : ∀ M ∈ cov L, ∑ i, a i * Bh M (st (n : ZMod L) m) i = ∑ j : Fin 2, h j * Bh M (st (n : ZMod L) m) (Fin.succ j) := by
      intro M hM
      have hg := gauss_Bh hL hM (st (n : ZMod L) m)
      rw [Fin.sum_univ_succ] at hg ⊢
      have hg' : d0 * Bh M (st (n : ZMod L) m) 0 + ∑ j : Fin 2, d j * Bh M (st (n : ZMod L) m) (Fin.succ j) = 0 := by
        simpa [st, hd, hd0] using hg
      simp only [hh, sub_mul, Finset.sum_sub_distrib]
      have : ∑ j : Fin 2, a 0 / d0 * d j * Bh M (st (n : ZMod L) m) (Fin.succ j) =
          a 0 / d0 * ∑ j : Fin 2, d j * Bh M (st (n : ZMod L) m) (Fin.succ j) := by
        rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
      rw [this, eq_neg_of_add_eq_zero_right hg']
      field_simp
      ring
    have e2 : ∀ M ∈ cov L, ∑ j : Fin 2, a (Fin.succ j) * Bh M (st 0 m) (Fin.succ j) = ∑ j : Fin 2, h j * Bh M (st 0 m) (Fin.succ j) := by
      intro M hM
      have hg := gauss_Bh hL hM (st 0 m)
      rw [Fin.sum_univ_succ] at hg
      have hg' : ∑ j : Fin 2, d j * Bh M (st 0 m) (Fin.succ j) = 0 := by
        simpa [st, hd] using hg
      simp only [hh, sub_mul, Finset.sum_sub_distrib]
      have : ∑ j : Fin 2, a 0 / d0 * d j * Bh M (st 0 m) (Fin.succ j) =
          a 0 / d0 * ∑ j : Fin 2, d j * Bh M (st 0 m) (Fin.succ j) := by
        rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
      rw [this, hg']; simp
    unfold sl_E
    have r1 : ∑ M ∈ cov L, ‖∑ i, a i * Bh M (st (n : ZMod L) m) i‖ ^ 2 =
        ∑ M ∈ cov L, ‖∑ j : Fin 2, h j * Bh M (st (n : ZMod L) m) (Fin.succ j)‖ ^ 2 :=
      Finset.sum_congr rfl fun M hM => by rw [e1 M hM]
    have r2 : ∑ M ∈ cov L, ‖∑ j : Fin 2, a (Fin.succ j) * Bh M (st 0 m) (Fin.succ j)‖ ^ 2 =
        ∑ M ∈ cov L, ‖∑ j : Fin 2, h j * Bh M (st 0 m) (Fin.succ j)‖ ^ 2 :=
      Finset.sum_congr rfl fun M hM => by rw [e2 M hM]
    rw [r1, r2]
    exact sl_mono hL h n m

end sl

theorem sl_ratio (p q : ℤ) (hq : q ≠ 0) :
    Filter.Tendsto (fun L : ℕ => (1 - Complex.exp (2 * Real.pi * Complex.I * p / L)) /
      (1 - Complex.exp (2 * Real.pi * Complex.I * q / L))) Filter.atTop (nhds ((p : ℂ) / q)) := by
  have h1 : ∀ n : ℤ, Filter.Tendsto (fun L : ℕ => (L : ℂ) * (Complex.exp (2 * Real.pi * Complex.I * n / L) - 1))
      Filter.atTop (nhds (2 * Real.pi * Complex.I * n)) := by
    intro n
    have hd : HasDerivAt (fun t : ℝ => Complex.exp (2 * Real.pi * Complex.I * n * (t : ℂ))) (2 * Real.pi * Complex.I * n) 0 := by
      have h2 : HasDerivAt (fun t : ℝ => 2 * Real.pi * Complex.I * n * (t : ℂ)) (2 * Real.pi * Complex.I * n * 1) 0 :=
        (Complex.ofRealCLM.hasDerivAt (x := (0 : ℝ))).const_mul _
      have h3 := h2.cexp
      simpa using h3
    have h4 := hd.tendsto_slope_zero
    have h5 : Filter.Tendsto (fun L : ℕ => ((L : ℝ))⁻¹) Filter.atTop (nhdsWithin 0 {0}ᶜ) := by
      rw [tendsto_nhdsWithin_iff]
      refine ⟨tendsto_inv_atTop_nhds_zero_nat, ?_⟩
      filter_upwards [Filter.eventually_gt_atTop 0] with L hL
      simp; omega
    have h6 := h4.comp h5
    refine h6.congr fun L => ?_
    simp only [Function.comp, inv_inv, zero_add, Complex.ofReal_zero, mul_zero, Complex.exp_zero, Complex.real_smul,
      Complex.ofReal_natCast, Complex.ofReal_inv]
    rw [div_eq_mul_inv]
  have hne : (2 * Real.pi * Complex.I * q : ℂ) ≠ 0 := by
    have : (Real.pi : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
    have hq' : (q : ℂ) ≠ 0 := by exact_mod_cast hq
    simp [this, hq', Complex.I_ne_zero]
  have h7 := (h1 p).div (h1 q) hne
  have e : (2 * Real.pi * Complex.I * p : ℂ) / (2 * Real.pi * Complex.I * q) = (p : ℂ) / q := by
    have : (Real.pi : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
    have hq' : (q : ℂ) ≠ 0 := by exact_mod_cast hq
    field_simp
  rw [e] at h7
  refine h7.congr' ?_
  filter_upwards [Filter.eventually_gt_atTop 0] with L hL
  have hL' : (L : ℂ) ≠ 0 := by exact_mod_cast hL.ne'
  simp only [Pi.div_apply]
  rw [mul_div_mul_left _ _ hL', ← neg_sub, ← neg_sub (1 : ℂ), neg_div_neg_eq]

theorem sl_scalar (a : Fin 3 → ℂ) (κ : Fin 3 → ℤ) (h2 : κ 2 ≠ 0) (η : ℝ) (hη : 0 < η) (ρ : ℂ)
    (hρ' : ‖ρ - κ 1 / κ 2‖ ≤ η / (4 * (|(κ 1 : ℝ)| + |(κ 2 : ℝ)|) ^ 2)) :
    ‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2 - η * ∑ i, ‖a i‖ ^ 2 ≤
      ‖a 1 - a 2 * ρ‖ ^ 2 * ((κ 2 : ℝ) ^ 2 / ((κ 1 : ℝ) ^ 2 + (κ 2 : ℝ) ^ 2)) := by
  set K : ℝ := |(κ 1 : ℝ)| + |(κ 2 : ℝ)| with hK
  have hκ2 : (κ 2 : ℝ) ≠ 0 := by exact_mod_cast h2
  have hκ2' : (κ 2 : ℂ) ≠ 0 := by exact_mod_cast h2
  have hK0 : 0 < K := by positivity
  set A : ℝ := ∑ i, ‖a i‖ ^ 2 with hA
  set N : ℝ := (κ 1 : ℝ) ^ 2 + (κ 2 : ℝ) ^ 2 with hN
  have hN1 : 1 ≤ N := by
    have : (1 : ℤ) ≤ (κ 2) ^ 2 := by have := Int.one_le_abs h2; nlinarith [sq_abs (κ 2)]
    have : (1 : ℝ) ≤ (κ 2 : ℝ) ^ 2 := by exact_mod_cast this
    nlinarith [sq_nonneg (κ 1 : ℝ)]
  have hNS : N ≤ ∑ i, (κ i : ℝ) ^ 2 := by
    rw [Fin.sum_univ_three, hN]; nlinarith [sq_nonneg (κ 0 : ℝ)]
  have hA3 : A = ‖a 0‖ ^ 2 + ‖a 1‖ ^ 2 + ‖a 2‖ ^ 2 := by rw [hA, Fin.sum_univ_three]
  have key : ‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 - η * A ≤ ‖a 1 - a 2 * ρ‖ ^ 2 * (κ 2 : ℝ) ^ 2 := by
    set x : ℂ := a 1 * κ 2 - a 2 * κ 1 with hx
    set y : ℂ := a 2 * κ 2 * (ρ - κ 1 / κ 2) with hy
    have e1 : (a 1 - a 2 * ρ) * κ 2 = x - y := by rw [hx, hy]; field_simp; ring
    have e2 : ‖a 1 - a 2 * ρ‖ ^ 2 * (κ 2 : ℝ) ^ 2 = ‖x - y‖ ^ 2 := by
      rw [← e1, norm_mul, mul_pow, Complex.norm_intCast, sq_abs]
    rw [e2]
    have hρd : ‖ρ - κ 1 / κ 2‖ ≤ η / (4 * K ^ 2) := by
      exact hρ'
    have hxn : ‖x‖ ≤ K * (‖a 1‖ + ‖a 2‖) := by
      calc ‖x‖ ≤ ‖a 1 * κ 2‖ + ‖a 2 * κ 1‖ := norm_sub_le _ _
        _ = ‖a 1‖ * |(κ 2 : ℝ)| + ‖a 2‖ * |(κ 1 : ℝ)| := by rw [norm_mul, norm_mul, Complex.norm_intCast, Complex.norm_intCast]
        _ ≤ _ := by
          rw [hK]; nlinarith [mul_nonneg (norm_nonneg (a 1)) (abs_nonneg (κ 1 : ℝ)), mul_nonneg (norm_nonneg (a 2)) (abs_nonneg (κ 2 : ℝ))]
    have hyn : ‖y‖ ≤ ‖a 2‖ * K * (η / (4 * K ^ 2)) := by
      rw [hy, norm_mul, norm_mul, Complex.norm_intCast]
      have : |(κ 2 : ℝ)| ≤ K := by rw [hK]; linarith [abs_nonneg (κ 1 : ℝ)]
      gcongr
    have h6 : ‖x‖ ≤ ‖x - y‖ + ‖y‖ := by
      calc ‖x‖ = ‖(x - y) + y‖ := by congr 1; ring
        _ ≤ _ := norm_add_le _ _
    have h7 : ‖x‖ ^ 2 - 2 * ‖x‖ * ‖y‖ ≤ ‖x - y‖ ^ 2 := by
      nlinarith [norm_nonneg x, norm_nonneg y, norm_nonneg (x - y), abs_norm_sub_norm_le x y, sq_abs (‖x‖ - ‖y‖),
        abs_nonneg (‖x‖ - ‖y‖), sq_nonneg ‖y‖]
    have h8 : 2 * ‖x‖ * ‖y‖ ≤ η * A := by
      have h9 : ‖x‖ * ‖y‖ ≤ (K * (‖a 1‖ + ‖a 2‖)) * (‖a 2‖ * K * (η / (4 * K ^ 2))) := by
        apply mul_le_mul hxn hyn (norm_nonneg _) (by positivity)
      have h10 : (K * (‖a 1‖ + ‖a 2‖)) * (‖a 2‖ * K * (η / (4 * K ^ 2))) = η / 4 * ((‖a 1‖ + ‖a 2‖) * ‖a 2‖) := by
        field_simp
      have h11 : (‖a 1‖ + ‖a 2‖) * ‖a 2‖ ≤ 2 * A := by
        rw [hA3]; nlinarith [sq_nonneg (‖a 1‖ - ‖a 2‖), sq_nonneg ‖a 0‖, sq_nonneg ‖a 1‖, sq_nonneg ‖a 2‖]
      rw [h10] at h9
      nlinarith [mul_le_mul_of_nonneg_left h11 (by positivity : 0 ≤ η / 4)]
    linarith
  have hS0 : 0 < ∑ i, (κ i : ℝ) ^ 2 := by linarith
  have hA0 : 0 ≤ A := by rw [hA3]; positivity
  have key2 : ‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2 - η * A ≤ ‖a 1 - a 2 * ρ‖ ^ 2 * ((κ 2 : ℝ) ^ 2 / N) := by
    have t1 : ‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2 ≤ ‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 / N := by
      gcongr
    have t2 : η * A / N ≤ η * A := div_le_self (by positivity) hN1
    have t3 : (‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 - η * A) / N ≤ ‖a 1 - a 2 * ρ‖ ^ 2 * (κ 2 : ℝ) ^ 2 / N := by
      gcongr
    have t4 : ‖a 1 - a 2 * ρ‖ ^ 2 * (κ 2 : ℝ) ^ 2 / N = ‖a 1 - a 2 * ρ‖ ^ 2 * ((κ 2 : ℝ) ^ 2 / N) := mul_div_assoc _ _ _
    rw [sub_div, t4] at t3
    linarith
  exact key2

theorem sl_E_single {L : ℕ} [NeZero L] (k : Site L) (l : Fin 3) :
    ∑ M ∈ cov L, ‖Bh M k l‖ ^ 2 = sl_E L (Pi.single l 1) k := by
  unfold sl_E
  refine Finset.sum_congr rfl fun M _ => ?_
  congr 2
  rw [Finset.sum_eq_single l]
  · simp
  · intro i _ hi; simp [Pi.single_eq_of_ne hi]
  · simp

theorem sl_B1 {L : ℕ} [NeZero L] (hE : Even L) (κ : Fin 3 → ℤ) :
    ∑ M ∈ cov L, ‖Bh M (st 0 (md (fun j => κ (Fin.succ j)))) 1‖ ^ 2 =
      ∑ M ∈ cov L, ‖Bh M (md ![κ 1, 0, κ 2]) 0‖ ^ 2 := by
  have p2 : ((Equiv.swap (0 : Fin 3) 1) 2) = 2 := by decide
  rw [sl_E_single, sl_E_single, sl_E_perm hE (Equiv.swap 0 1)]
  congr 1
  · funext i
    fin_cases i
    · simp
    · simp
    · simp only [Function.comp, Fin.reduceFinMk, p2]
      rw [Pi.single_eq_of_ne (by decide), Pi.single_eq_of_ne (by decide)]
  · funext i
    fin_cases i
    · simp only [Function.comp, Fin.zero_eta, Equiv.swap_apply_left]; rfl
    · simp only [Function.comp, Fin.mk_one, Equiv.swap_apply_right]; simp [st, md]
    · simp only [Function.comp, Fin.reduceFinMk, p2]; rfl

/-- the bound for the axis 0, assuming that the last mode component is nonzero -/
theorem sl_axis_aux (c : ℝ) (hc : 0 < c)
    (hv : ∀ κ : Fin 3 → ℤ, (κ 1 ≠ 0 ∨ κ 2 ≠ 0) → ∃ L0 : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L0 ≤ L →
      c * (((κ 1 : ℝ) ^ 2 + (κ 2 : ℝ) ^ 2) / ∑ i, (κ i : ℝ) ^ 2) * (L : ℝ) ^ 3 * Zc L ≤
      ∑ M ∈ cov L, ‖Bh M (md κ) 0‖ ^ 2)
    (κ : Fin 3 → ℤ) (h2 : κ 2 ≠ 0) (η : ℝ) (hη : 0 < η) : ∃ L0 : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L0 ≤ L →
    ∀ a : Fin 3 → ℂ, c * (‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2 - η * ∑ i, ‖a i‖ ^ 2) * (L : ℝ) ^ 3 * Zc L ≤
      sl_E L a (md κ) := by
  set m : Fin 2 → ℤ := fun j => κ (Fin.succ j) with hm
  set κ' : Fin 3 → ℤ := ![κ 1, 0, κ 2] with hκ'
  obtain ⟨L1, h1⟩ := hv κ' (Or.inr (by simpa [hκ'] using h2))
  set K : ℝ := |(κ 1 : ℝ)| + |(κ 2 : ℝ)| with hK
  have hκ2 : (κ 2 : ℝ) ≠ 0 := by exact_mod_cast h2
  have hκ2' : (κ 2 : ℂ) ≠ 0 := by exact_mod_cast h2
  have hK0 : 0 < K := by positivity
  obtain ⟨L2, hL2⟩ := Metric.tendsto_atTop.mp (sl_ratio (κ 1) (κ 2) h2) (η / (4 * K ^ 2)) (by positivity)
  refine ⟨max (max L1 L2) ((κ 2).natAbs + 1), fun L _ hE hL a => ?_⟩
  have hLL1 : L1 ≤ L := (le_max_left _ _).trans ((le_max_left _ _).trans hL)
  have hLL2 : L2 ≤ L := (le_max_right _ _).trans ((le_max_left _ _).trans hL)
  have hLL3 : (κ 2).natAbs + 1 ≤ L := (le_max_right _ _).trans hL
  have hLpos : (0 : ℝ) < (L : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  have hZ : 0 < Zc L := lt_of_lt_of_le one_pos (one_le_Zc hE)
  have b1 := h1 L hE hLL1
  have b2 := hL2 L hLL2
  have hmd : (md κ : Site L) = st ((κ 0 : ℤ) : ZMod L) (md m) := by
    funext i; refine Fin.cases rfl (fun j => rfl) i
  rw [hmd]
  refine le_trans ?_ (sl_elim hE a (κ 0) (md m))
  -- the second in-plane component is a multiple of the first one
  set ρ : ℂ := (1 - Complex.exp (2 * Real.pi * Complex.I * (κ 1) / L)) / (1 - Complex.exp (2 * Real.pi * Complex.I * (κ 2) / L)) with hρ
  have hd2 : (1 - Complex.exp (2 * Real.pi * Complex.I * (κ 2) / L)) ≠ 0 := by
    intro h
    rw [← ZMod.stdAddChar_coe] at h
    have h3 : (ZMod.stdAddChar ((κ 2 : ℤ) : ZMod L) : ℂ) = ZMod.stdAddChar (0 : ZMod L) := by
      rw [AddChar.map_zero_eq_one]; exact (sub_eq_zero.mp h).symm
    have h4 := ZMod.injective_stdAddChar h3
    rw [ZMod.intCast_zmod_eq_zero_iff_dvd] at h4
    have h5 := Int.eq_zero_of_abs_lt_dvd h4 (by rw [Int.abs_eq_natAbs]; exact_mod_cast (by omega : (κ 2).natAbs < L))
    exact h2 h5
  have hR : ∑ M ∈ cov L, ‖∑ j : Fin 2, a (Fin.succ j) * Bh M (st 0 (md m)) (Fin.succ j)‖ ^ 2 =
      ‖a 1 - a 2 * ρ‖ ^ 2 * ∑ M ∈ cov L, ‖Bh M (st 0 (md m)) 1‖ ^ 2 := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun M hM => ?_
    have hg := gauss_Bh hE hM (st 0 (md m))
    rw [Fin.sum_univ_three] at hg
    have g0 : (st (0 : ZMod L) (md m) : Site L) 0 = 0 := rfl
    have g1 : (st (0 : ZMod L) (md m) : Site L) 1 = ((κ 1 : ℤ) : ZMod L) := rfl
    have g2 : (st (0 : ZMod L) (md m) : Site L) 2 = ((κ 2 : ℤ) : ZMod L) := rfl
    rw [g0, g1, g2, AddChar.map_zero_eq_one, sub_self, zero_mul, zero_add, ZMod.stdAddChar_coe, ZMod.stdAddChar_coe] at hg
    have h5 : Bh M (st 0 (md m)) 2 = -ρ * Bh M (st 0 (md m)) 1 := by
      rw [hρ]
      field_simp
      linear_combination hg
    rw [Fin.sum_univ_two]
    have s0 : (Fin.succ (0 : Fin 2)) = (1 : Fin 3) := rfl
    have s1 : (Fin.succ (1 : Fin 2)) = (2 : Fin 3) := rfl
    rw [s0, s1, h5, ← mul_pow, ← norm_mul]
    congr 2; ring
  have hB1 : ∑ M ∈ cov L, ‖Bh M (st 0 (md m)) 1‖ ^ 2 = ∑ M ∈ cov L, ‖Bh M (md κ') 0‖ ^ 2 := sl_B1 hE κ
  rw [hR, hB1]
  have b3 : ((κ' 1 : ℝ) ^ 2 + (κ' 2 : ℝ) ^ 2) / ∑ i, (κ' i : ℝ) ^ 2 = (κ 2 : ℝ) ^ 2 / ((κ 1 : ℝ) ^ 2 + (κ 2 : ℝ) ^ 2) := by
    rw [Fin.sum_univ_three]; simp [hκ']
  rw [b3] at b1
  refine le_trans ?_ (mul_le_mul_of_nonneg_left b1 (sq_nonneg _))
  have hfin := mul_le_mul_of_nonneg_left (sl_scalar a κ h2 η hη ρ (by rw [← dist_eq_norm]; exact b2.le))
    (by positivity : 0 ≤ c * (L : ℝ) ^ 3 * Zc L)
  refine le_trans (le_of_eq (by ring)) (hfin.trans (le_of_eq (by ring)))

theorem sl_md_perm {L : ℕ} (κ : Fin 3 → ℤ) (σ : Equiv.Perm (Fin 3)) : (md κ : Site L) ∘ σ = md (κ ∘ σ) := rfl

/-- the bound for the axis 0 -/
theorem sl_axis (c : ℝ) (hc : 0 < c)
    (hv : ∀ κ : Fin 3 → ℤ, (κ 1 ≠ 0 ∨ κ 2 ≠ 0) → ∃ L0 : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L0 ≤ L →
      c * (((κ 1 : ℝ) ^ 2 + (κ 2 : ℝ) ^ 2) / ∑ i, (κ i : ℝ) ^ 2) * (L : ℝ) ^ 3 * Zc L ≤
      ∑ M ∈ cov L, ‖Bh M (md κ) 0‖ ^ 2)
    (κ : Fin 3 → ℤ) (η : ℝ) (hη : 0 < η) : ∃ L0 : ℕ, ∀ (L : ℕ) [NeZero L], Even L → L0 ≤ L →
    ∀ a : Fin 3 → ℂ, c * (‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2 - η * ∑ i, ‖a i‖ ^ 2) * (L : ℝ) ^ 3 * Zc L ≤
      sl_E L a (md κ) := by
  by_cases h2 : κ 2 = 0
  · by_cases h1 : κ 1 = 0
    · refine ⟨0, fun L _ hE _ a => ?_⟩
      have hZ : 0 < Zc L := lt_of_lt_of_le one_pos (one_le_Zc hE)
      have h0 : 0 ≤ sl_E L a (md κ) := by unfold sl_E; positivity
      refine le_trans ?_ h0
      have : ‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2 - η * ∑ i, ‖a i‖ ^ 2 ≤ 0 := by
        rw [h1, h2]; simp; positivity
      have h3 : 0 ≤ c * (L : ℝ) ^ 3 * Zc L := by positivity
      nlinarith [mul_nonneg h3 (neg_nonneg.mpr this)]
    · obtain ⟨L0, h⟩ := sl_axis_aux c hc hv (κ ∘ Equiv.swap 1 2) (by simpa using h1) η hη
      refine ⟨L0, fun L _ hE hL a => ?_⟩
      have h3 := h L hE hL (a ∘ Equiv.swap 1 2)
      rw [← sl_md_perm, ← sl_E_perm hE] at h3
      refine le_trans (le_of_eq ?_) h3
      have e1 : ∑ i, (((κ ∘ Equiv.swap 1 2) i : ℤ) : ℝ) ^ 2 = ∑ i, (κ i : ℝ) ^ 2 :=
        Equiv.sum_comp (Equiv.swap 1 2) (fun i => (κ i : ℝ) ^ 2)
      have e2 : ∑ i, ‖(a ∘ Equiv.swap 1 2) i‖ ^ 2 = ∑ i, ‖a i‖ ^ 2 :=
        Equiv.sum_comp (Equiv.swap 1 2) (fun i => ‖a i‖ ^ 2)
      rw [e1, e2]
      simp only [Function.comp, Equiv.swap_apply_left, Equiv.swap_apply_right]
      rw [norm_sub_rev]
  · exact sl_axis_aux c hc hv κ h2 η hη

/-- lower bound for the structure factor of the field on transverse directions -/
theorem spec_lower : ∃ c : ℝ, 0 < c ∧ ∀ κ : Fin 3 → ℤ, κ ≠ 0 → ∃ L0 : ℕ,
    ∀ (L : ℕ) [NeZero L], Even L → L0 ≤ L → ∀ a : Fin 3 → ℂ,
    c * ((3 / 4) * ∑ i, ‖a i‖ ^ 2 - ‖∑ i, (κ i : ℂ) * a i‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2) * (L : ℝ) ^ 3 * Zc L ≤
      ∑ M ∈ cov L, ‖∑ i, a i * Bh M (md κ) i‖ ^ 2 := by
  obtain ⟨c, hc, hv⟩ := vert_lower
  refine ⟨c / 3, by positivity, fun κ hκ => ?_⟩
  obtain ⟨L0, h0⟩ := sl_axis c hc hv κ (1 / 12) (by norm_num)
  obtain ⟨L1, h1⟩ := sl_axis c hc hv (κ ∘ Equiv.swap 0 1) (1 / 12) (by norm_num)
  obtain ⟨L2, h2⟩ := sl_axis c hc hv (κ ∘ Equiv.swap 0 2) (1 / 12) (by norm_num)
  refine ⟨max L0 (max L1 L2), fun L _ hE hL a => ?_⟩
  have g0 := h0 L hE ((le_max_left _ _).trans hL) a
  have g1 := h1 L hE ((le_max_left _ _).trans ((le_max_right _ _).trans hL)) (a ∘ Equiv.swap 0 1)
  have g2 := h2 L hE ((le_max_right _ _).trans ((le_max_right _ _).trans hL)) (a ∘ Equiv.swap 0 2)
  rw [← sl_md_perm, ← sl_E_perm hE] at g1 g2
  have hZ : 0 < Zc L := lt_of_lt_of_le one_pos (one_le_Zc hE)
  have hS : ∀ σ : Equiv.Perm (Fin 3), ∑ i, (((κ ∘ σ) i : ℤ) : ℝ) ^ 2 = ∑ i, (κ i : ℝ) ^ 2 :=
    fun σ => Equiv.sum_comp σ (fun i => (κ i : ℝ) ^ 2)
  have hA : ∀ σ : Equiv.Perm (Fin 3), ∑ i, ‖(a ∘ σ) i‖ ^ 2 = ∑ i, ‖a i‖ ^ 2 :=
    fun σ => Equiv.sum_comp σ (fun i => ‖a i‖ ^ 2)
  rw [hS, hA] at g1 g2
  have p1 : ((Equiv.swap (0 : Fin 3) 1) 2) = 2 := by decide
  have p2 : ((Equiv.swap (0 : Fin 3) 2) 1) = 1 := by decide
  simp only [Function.comp, Equiv.swap_apply_right, p1, p2] at g1 g2
  have hS0 : 0 < ∑ i, (κ i : ℝ) ^ 2 := by
    obtain ⟨i, hi⟩ := Function.ne_iff.mp hκ
    have : (κ i : ℝ) ≠ 0 := by exact_mod_cast hi
    exact Finset.sum_pos' (fun _ _ => sq_nonneg _) ⟨i, Finset.mem_univ i, by positivity⟩
  have lag : ‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 + ‖a 0 * κ 2 - a 2 * κ 0‖ ^ 2 + ‖a 1 * κ 0 - a 0 * κ 1‖ ^ 2 =
      (∑ i, ‖a i‖ ^ 2) * (∑ i, (κ i : ℝ) ^ 2) - ‖∑ i, (κ i : ℂ) * a i‖ ^ 2 := by
    simp only [Fin.sum_univ_three, ← Complex.normSq_eq_norm_sq, Complex.normSq_apply, Complex.sub_re, Complex.sub_im,
      Complex.mul_re, Complex.mul_im, Complex.add_re, Complex.add_im, Complex.intCast_re, Complex.intCast_im]
    ring
  change _ ≤ sl_E L a (md κ)
  set S : ℝ := ∑ i, (κ i : ℝ) ^ 2 with hSdef
  set A : ℝ := ∑ i, ‖a i‖ ^ 2 with hAdef
  have lag' : ‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 / S + ‖a 0 * κ 2 - a 2 * κ 0‖ ^ 2 / S + ‖a 1 * κ 0 - a 0 * κ 1‖ ^ 2 / S =
      A - ‖∑ i, (κ i : ℂ) * a i‖ ^ 2 / S := by
    rw [← add_div, ← add_div, lag, sub_div, mul_div_cancel_right₀ _ hS0.ne']
  have hc3 : (0 : ℝ) ≤ c * (L : ℝ) ^ 3 * Zc L := by positivity
  have : c / 3 * (3 / 4 * A - ‖∑ i, (κ i : ℂ) * a i‖ ^ 2 / S) * (L : ℝ) ^ 3 * Zc L =
      (c * (‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 / S - 1 / 12 * A) * (L : ℝ) ^ 3 * Zc L +
       c * (‖a 0 * κ 2 - a 2 * κ 0‖ ^ 2 / S - 1 / 12 * A) * (L : ℝ) ^ 3 * Zc L +
       c * (‖a 1 * κ 0 - a 0 * κ 1‖ ^ 2 / S - 1 / 12 * A) * (L : ℝ) ^ 3 * Zc L) / 3 := by
    have e : ‖∑ i, (κ i : ℂ) * a i‖ ^ 2 / S = A - (‖a 1 * κ 2 - a 2 * κ 1‖ ^ 2 / S + ‖a 0 * κ 2 - a 2 * κ 0‖ ^ 2 / S + ‖a 1 * κ 0 - a 0 * κ 1‖ ^ 2 / S) := by
      rw [lag']; ring
    rw [e]; ring
  rw [this]
  linarith

end D3

end

/-! ### part FI -/
section

open Finset Matrix Dimer3D Classical

namespace D3

theorem fi_pw_add {L : ℕ} [NeZero L] {ι : Type*} [Fintype ι] (k x y : ι → ZMod L) :
    pw k (x + y) = pw k x * pw k y := by
  unfold pw
  rw [← AddChar.map_add_eq_mul]
  congr 1
  simp [mul_add, Finset.sum_add_distrib]

theorem fi_pw_neg_mul {L : ℕ} [NeZero L] (k x y : Site L) :
    pw (-k) y * pw k x = pw k (x - y) := by
  unfold pw
  rw [← AddChar.map_add_eq_mul]
  congr 1
  simp only [Pi.neg_apply, Pi.sub_apply, mul_sub, Finset.sum_sub_distrib, neg_mul, Finset.sum_neg_distrib]
  ring

theorem fi_sum_pw {L : ℕ} [NeZero L] (z : Site L) :
    ∑ k : Site L, pw k z = if z = 0 then (L : ℂ) ^ 3 else 0 := by
  have h1 : ∀ k : Site L, pw k z = ∏ i, ZMod.stdAddChar (k i * z i) := by
    intro k
    unfold pw
    exact (map_prod ZMod.stdAddChar.toMonoidHom (fun i => Multiplicative.ofAdd (k i * z i)) Finset.univ :)
  simp_rw [h1]
  rw [show (∑ k : Site L, ∏ i, ZMod.stdAddChar (k i * z i)) =
      ∏ i : Fin 3, ∑ a : ZMod L, (ZMod.stdAddChar (a * z i) : ℂ) from ?_]
  · have h2 : ∀ i, ∑ a : ZMod L, (ZMod.stdAddChar (a * z i) : ℂ) = if z i = 0 then (L : ℂ) else 0 := by
      intro i
      have := AddChar.sum_mulShift (z i) (ZMod.isPrimitive_stdAddChar L)
      simpa [ZMod.card] using this
    simp_rw [h2]
    by_cases hz : z = 0
    · subst hz; simp
    · rw [ite_eq_right hz]
      obtain ⟨i, hi⟩ := Function.ne_iff.mp hz
      have hi' : z i ≠ 0 := by simpa using hi
      exact Finset.prod_eq_zero (Finset.mem_univ i) (ite_eq_right hi')
  · rw [Finset.prod_univ_sum]
    simp

theorem fi_inversion {L : ℕ} [NeZero L] (g : Point → Point) (M : Finset (Edge L)) :
    ∑ k : Site L, ∑ i, gh L g k i * Bh M k i =
      ((∑ x : Site L, ∑ i, field M x i * g (position x) i : ℝ) : ℂ) := by
  have hL : (L : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne L
  have step : ∀ i : Fin 3, ∑ k : Site L, gh L g k i * Bh M k i =
      ∑ x : Site L, ((field M x i * g (position x) i : ℝ) : ℂ) := by
    intro i
    have e1 : ∀ k : Site L, gh L g k i * Bh M k i =
        ∑ x : Site L, ∑ y : Site L, (g (position y) i : ℂ) * (field M x i : ℂ) / (L : ℂ) ^ 3 * pw k (x - y) := by
      intro k
      unfold gh Bh
      rw [div_mul_eq_mul_div, Finset.sum_mul_sum, Finset.sum_div, Finset.sum_comm]
      simp_rw [Finset.sum_div]
      refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
      rw [← fi_pw_neg_mul]; ring
    simp_rw [e1]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Finset.sum_comm]
    simp_rw [← Finset.mul_sum, fi_sum_pw, sub_eq_zero]
    rw [Finset.sum_eq_single x]
    · simp; field_simp
    · intro y _ hy; simp [Ne.symm hy]
    · simp
  rw [Finset.sum_comm]
  simp_rw [step]
  rw [Finset.sum_comm]
  push_cast
  rfl

theorem fi_md_inj (F : Finset (Fin 3 → ℤ)) : ∃ L0 : ℕ, ∀ (L : ℕ) [NeZero L], L0 ≤ L →
    Set.InjOn (fun κ : Fin 3 → ℤ => (md κ : Site L)) (F : Set (Fin 3 → ℤ)) := by
  refine ⟨2 * (F.sup fun κ => ∑ i, (κ i).natAbs) + 1, fun L _ hL κ hκ κ' hκ' h => ?_⟩
  funext i
  have h1 : ((κ i : ℤ) : ZMod L) = (κ' i : ℤ) := congrFun h i
  have h2 : (L : ℤ) ∣ κ' i - κ i := (ZMod.intCast_eq_intCast_iff_dvd_sub _ _ _).mp h1
  have b1 : (κ i).natAbs ≤ F.sup fun κ => ∑ i, (κ i).natAbs :=
    (Finset.single_le_sum (f := fun i => (κ i).natAbs) (fun _ _ => Nat.zero_le _) (Finset.mem_univ i)).trans
      (Finset.le_sup (f := fun κ : Fin 3 → ℤ => ∑ i, (κ i).natAbs) hκ)
  have b2 : (κ' i).natAbs ≤ F.sup fun κ => ∑ i, (κ i).natAbs :=
    (Finset.single_le_sum (f := fun i => (κ' i).natAbs) (fun _ _ => Nat.zero_le _) (Finset.mem_univ i)).trans
      (Finset.le_sup (f := fun κ : Fin 3 → ℤ => ∑ i, (κ i).natAbs) hκ')
  have h3 : κ' i - κ i = 0 := by
    apply Int.eq_zero_of_abs_lt_dvd h2
    have : |κ' i - κ i| ≤ (κ' i).natAbs + (κ i).natAbs := by
      have := abs_sub (κ' i) (κ i)
      simpa [Int.natCast_natAbs] using this
    omega
  omega

theorem lower_uniform : Dimer3D.LowerBound Dimer3D.Ensemble.uniform := by
  obtain ⟨c, hc, hspec⟩ := spec_lower
  refine ⟨c / 2, by positivity, fun g hg => ?_⟩
  obtain ⟨F, h0, L0, hF⟩ := four_red g hg
  have hspec' : ∀ κ : Fin 3 → ℤ, ∃ L0 : ℕ, κ ≠ 0 → ∀ (L : ℕ) [NeZero L], Even L → L0 ≤ L → ∀ a : Fin 3 → ℂ,
      c * ((3 / 4) * ∑ i, ‖a i‖ ^ 2 - ‖∑ i, (κ i : ℂ) * a i‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2) * (L : ℝ) ^ 3 * Zc L ≤
      ∑ M ∈ cov L, ‖∑ i, a i * Bh M (md κ) i‖ ^ 2 := by
    intro κ
    by_cases hκ : κ = 0
    · exact ⟨0, fun h => absurd hκ h⟩
    · obtain ⟨L1, h1⟩ := hspec κ hκ
      exact ⟨L1, fun _ => h1⟩
  choose L1 hL1 using hspec'
  obtain ⟨L2, hL2⟩ := fi_md_inj F
  refine ⟨max L0 (max (F.sup L1) L2), fun L _ hE hL => ?_⟩
  have hLL0 : L0 ≤ L := (le_max_left _ _).trans hL
  have hLL1 : F.sup L1 ≤ L := (le_max_left _ _).trans ((le_max_right _ _).trans hL)
  have hLL2 : L2 ≤ L := (le_max_right _ _).trans ((le_max_right _ _).trans hL)
  have hLpos : (0 : ℝ) < (L : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  have hZ : 0 < Zc L := lt_of_lt_of_le one_pos (one_le_Zc hE)
  have hF' := hF L hLL0
  -- the variance as a sum over covers
  have hsm : ∀ M : Finset (Edge L), smeared g M ^ 2 = ‖∑ k : Site L, ∑ i, gh L g k i * Bh M k i‖ ^ 2 / (L : ℝ) ^ 3 := by
    intro M
    rw [fi_inversion]
    unfold smeared
    rw [div_pow, Real.sq_sqrt (by positivity), Complex.norm_real, Real.norm_eq_abs, sq_abs]
  have hvar : variance L Ensemble.uniform g = (∑ M ∈ cov L, ‖∑ k : Site L, ∑ i, gh L g k i * Bh M k i‖ ^ 2) / (L : ℝ) ^ 3 / Zc L := by
    unfold variance mean
    simp_rw [hsm]
    rw [← Finset.sum_div]
    rfl
  rw [hvar, sum_cov_orth hE]
  have hsub : ∑ κ ∈ F, ∑ M ∈ cov L, ‖∑ i, gh L g (md κ) i * Bh M (md κ) i‖ ^ 2 ≤
      ∑ k : Site L, ∑ M ∈ cov L, ‖∑ i, gh L g k i * Bh M k i‖ ^ 2 := by
    rw [← Finset.sum_image (f := fun k : Site L => ∑ M ∈ cov L, ‖∑ i, gh L g k i * Bh M k i‖ ^ 2)
      (g := fun κ : Fin 3 → ℤ => (md κ : Site L)) (s := F) (hL2 L hLL2)]
    apply Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
    intros; positivity
  have hterm : ∑ κ ∈ F, c * ((3 / 4) * ∑ i, ‖gh L g (md κ) i‖ ^ 2 -
        ‖∑ i, (κ i : ℂ) * gh L g (md κ) i‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2) * (L : ℝ) ^ 3 * Zc L ≤
      ∑ κ ∈ F, ∑ M ∈ cov L, ‖∑ i, gh L g (md κ) i * Bh M (md κ) i‖ ^ 2 := by
    apply Finset.sum_le_sum
    intro κ hκ
    have hne : κ ≠ 0 := fun h => h0 (h ▸ hκ)
    exact hL1 κ hne L hE ((Finset.le_sup hκ).trans hLL1) _
  rw [le_div_iff₀ hZ, le_div_iff₀ (by positivity)]
  refine le_trans ?_ (hterm.trans hsub)
  rw [← Finset.sum_mul, ← Finset.sum_mul, ← Finset.mul_sum]
  have : c * (normSq g / 2) ≤ c * ∑ κ ∈ F, ((3 / 4) * ∑ i, ‖gh L g (md κ) i‖ ^ 2 -
        ‖∑ i, (κ i : ℂ) * gh L g (md κ) i‖ ^ 2 / ∑ i, (κ i : ℝ) ^ 2) := mul_le_mul_of_nonneg_left hF' hc.le
  have h3 : 0 ≤ (L : ℝ) ^ 3 * Zc L := by positivity
  nlinarith [mul_le_mul_of_nonneg_right this h3]

end D3

end

/-! ### part US -/
section

open Finset Matrix Dimer3D Classical

namespace D3

set_option linter.unusedSectionVars false

/-! ## the scalar inequality -/

theorem us_scalar (l : ℕ) (hl : 0 < l) (θ : ℝ) (hθ : ∃ k : ℤ, θ * ((2 * l : ℕ) : ℝ) = 2 * Real.pi * k)
    (hc : 0 ≤ Real.cos θ) (r : ℝ) (hr : r ∈ Set.Icc (-1 : ℝ) 1) :
    0 ≤ (1 / 2 : ℝ) * (1 - r ^ (2 * l)) * (1 - r ^ 2) +
      ∑ t ∈ range (2 * l), (-((-1) ^ t * Real.cos (θ * t))) * (r ^ (t + 1) + r ^ (2 * l - t + 1)) := by
  obtain ⟨k, hk⟩ := hθ
  obtain ⟨hr1, hr2⟩ := hr
  set z : ℂ := -((r : ℂ) * Complex.exp (θ * Complex.I)) with hz
  set G : ℂ := ∑ t ∈ range (2 * l), z ^ t with hG
  -- powers of z
  have hpow : ∀ t : ℕ, z ^ t = (((-1) ^ t * r ^ t : ℝ) : ℂ) * Complex.exp (((θ * t : ℝ) : ℂ) * Complex.I) := by
    intro t
    rw [hz, neg_pow, mul_pow, ← Complex.exp_nat_mul]
    push_cast
    rw [mul_assoc]
    congr 3
    ring
  have hre : ∀ t : ℕ, (z ^ t).re = (-1) ^ t * r ^ t * Real.cos (θ * t) := by
    intro t
    rw [hpow, Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re]
  have hzl : z ^ (2 * l) = ((r ^ (2 * l) : ℝ) : ℂ) := by
    rw [hpow, hk]
    have h1 : (((2 * Real.pi * k : ℝ) : ℂ) * Complex.I) = k * (2 * Real.pi * Complex.I) := by
      push_cast; ring
    rw [h1, Complex.exp_int_mul_two_pi_mul_I, mul_one, pow_mul (-1 : ℝ)]
    norm_num
  -- the sum in terms of z
  have hsum : ∑ t ∈ range (2 * l), ((-1) ^ t * Real.cos (θ * t)) * (r ^ (t + 1) + r ^ (2 * l - t + 1)) =
      r * ((1 + z) * G).re := by
    have e1 : ∑ t ∈ range (2 * l), z ^ (2 * l - t) = z * G := by
      rw [hG, Finset.mul_sum, ← Finset.sum_range_reflect]
      refine Finset.sum_congr rfl fun t ht => ?_
      have ht' := Finset.mem_range.mp ht
      rw [← pow_succ']
      congr 1
      omega
    rw [add_mul, one_mul, ← e1, hG, ← Finset.sum_add_distrib, Complex.re_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun t ht => ?_
    have ht' := Finset.mem_range.mp ht
    rw [Complex.add_re, hre, hre]
    have h2 : Real.cos (θ * ((2 * l - t : ℕ) : ℝ)) = Real.cos (θ * t) := by
      rw [Nat.cast_sub ht'.le, mul_sub, hk]
      rw [show 2 * Real.pi * (k : ℝ) - θ * t = k * (2 * Real.pi) - θ * t by ring, Real.cos_int_mul_two_pi_sub]
    have h3 : (-1 : ℝ) ^ (2 * l - t) = (-1) ^ t := by
      have h4 : (-1 : ℝ) ^ (2 * l - t) * (-1) ^ t = 1 := by
        rw [← pow_add, Nat.sub_add_cancel ht'.le, pow_mul]; norm_num
      have h5 : (-1 : ℝ) ^ t * (-1) ^ t = 1 := by
        rw [← pow_add, ← two_mul, pow_mul]; norm_num
      calc (-1 : ℝ) ^ (2 * l - t) = (-1 : ℝ) ^ (2 * l - t) * ((-1) ^ t * (-1) ^ t) := by rw [h5, mul_one]
        _ = ((-1 : ℝ) ^ (2 * l - t) * (-1) ^ t) * (-1) ^ t := by ring
        _ = (-1) ^ t := by rw [h4, one_mul]
    rw [h2, h3]
    ring
  have hneg : ∑ t ∈ range (2 * l), (-((-1) ^ t * Real.cos (θ * t))) * (r ^ (t + 1) + r ^ (2 * l - t + 1)) =
      -(r * ((1 + z) * G).re) := by
    rw [← hsum, ← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun t _ => by ring
  rw [hneg]
  -- closed form
  have hgeom : (1 - z) * G = ((1 - r ^ (2 * l) : ℝ) : ℂ) := by
    have h1 := mul_neg_geom_sum z (2 * l)
    rw [hG, h1, hzl]; push_cast; ring
  set ρ : ℝ := 1 - r ^ (2 * l) with hρ
  have hz1 : z.re = -(r * Real.cos θ) := by
    have := hre 1
    simpa using this
  have hz2 : z.re ^ 2 + z.im ^ 2 = r ^ 2 := by
    have h1 : Complex.normSq z = r ^ 2 := by
      rw [hz, Complex.normSq_neg, Complex.normSq_mul, Complex.normSq_ofReal, Complex.normSq_eq_norm_sq (Complex.exp _),
        Complex.norm_exp_ofReal_mul_I]
      ring
    rw [← h1, Complex.normSq_apply]; ring
  set N : ℝ := 1 + 2 * r * Real.cos θ + r ^ 2 with hN
  have hNz : N = (1 - z.re) ^ 2 + z.im ^ 2 := by
    rw [hN]; nlinarith [hz1, hz2]
  have hmain : N * ((1 + z) * G).re = (1 - r ^ 2) * ρ := by
    have g1 := congrArg Complex.re hgeom
    have g2 := congrArg Complex.im hgeom
    simp only [Complex.mul_re, Complex.mul_im, Complex.sub_re, Complex.sub_im, Complex.one_re, Complex.one_im,
      Complex.ofReal_re, Complex.ofReal_im] at g1 g2
    simp only [Complex.mul_re, Complex.add_re, Complex.add_im, Complex.one_re, Complex.one_im]
    rw [hNz, ← hz2, ← g1]
    linear_combination (-2 * z.im) * g2
  have hρ0 : 0 ≤ ρ := by
    rw [hρ, pow_mul]
    have h1 : r ^ 2 ≤ 1 := by nlinarith
    have h2 : (r ^ 2) ^ l ≤ 1 := pow_le_one₀ (sq_nonneg r) h1
    linarith
  have hr0 : 0 ≤ 1 - r ^ 2 := by nlinarith
  have hN0 : 0 ≤ N := by rw [hNz]; positivity
  have hN2 : 0 ≤ N - 2 * r := by
    by_cases h : 0 ≤ r
    · have h1 : N - 2 * r = (1 - r) ^ 2 + 2 * (r * Real.cos θ) := by rw [hN]; ring
      rw [h1]
      have := mul_nonneg h hc
      positivity
    · push Not at h
      linarith
  rcases hN0.eq_or_lt with h0 | hpos
  · -- degenerate case z = 1
    have h1 : z.re = 1 ∧ z.im = 0 := by
      rw [hNz] at h0
      constructor <;> nlinarith [sq_nonneg (1 - z.re), sq_nonneg z.im]
    have h2 : z = 1 := Complex.ext h1.1 h1.2
    have h3 : r ≤ 0 := by
      by_contra h
      push Not at h
      have := mul_nonneg h.le hc
      rw [h1.1] at hz1
      linarith
    have h4 : ((1 + z) * G).re = 4 * l := by
      rw [hG, h2]
      simp
      ring
    rw [h4]
    have h5 : 0 ≤ 1 / 2 * ρ * (1 - r ^ 2) := by positivity
    have h6 : 0 ≤ (-r) * (4 * (l : ℝ)) := mul_nonneg (by linarith) (by positivity)
    linarith
  · have h1 : 0 ≤ N * (1 / 2 * ρ * (1 - r ^ 2) + -(r * ((1 + z) * G).re)) := by
      have h2 : N * (1 / 2 * ρ * (1 - r ^ 2) + -(r * ((1 + z) * G).re)) = (N - 2 * r) * (ρ * (1 - r ^ 2)) / 2 := by
        linear_combination (-r) * hmain
      rw [h2]
      positivity
    exact nonneg_of_mul_nonneg_right h1 hpos

/-! ## insertions at the ends of an in-plane edge -/

section us1
variable {L : ℕ} [NeZero L]

/-- switching on one in-plane edge raises the degree at its two ends -/
theorem us_dg (E : Ed L) (p : Pl L) (j : Fin 2) (h : E (p, j) = false) (q : Pl L) :
    dg (Function.update E (p, j) true) q =
      dg E q + ((if q = p then 1 else 0) + (if q = p + Pi.single j 1 then 1 else 0)) := by
  have h1 : ∀ x : Pl L × Fin 2, (Function.update E (p, j) true x).toNat =
      (E x).toNat + (if x = (p, j) then 1 else 0) := by
    intro x
    by_cases hx : x = (p, j)
    · subst hx; simp [h]
    · simp [hx]
  have h2 : ∑ i : Fin 2, (if (q, i) = (p, j) then 1 else 0) = if q = p then 1 else 0 := by
    rw [Finset.sum_eq_single j]
    · simp
    · intro i _ hi; simp [hi]
    · simp
  have h3 : ∑ i : Fin 2, (if (q - Pi.single i 1, i) = (p, j) then 1 else 0) =
      if q = p + Pi.single j 1 then 1 else 0 := by
    rw [Finset.sum_eq_single j]
    · simp [sub_eq_iff_eq_add]
    · intro i _ hi; simp [hi]
    · simp
  unfold dg
  simp only [h1, Finset.sum_add_distrib]
  rw [h2, h3]
  ring

/-- switching one bit of an in-plane configuration -/
def us_flip (e : Pl L × Fin 2) : Ed L ≃ Ed L where
  toFun E := Function.update E e (!E e)
  invFun E := Function.update E e (!E e)
  left_inv E := by simp
  right_inv E := by simp

theorem us_flip_apply (e : Pl L × Fin 2) (E : Ed L) : us_flip e E = Function.update E e (!E e) := rfl

theorem us_gs_two (K : ℕ) (h : 2 ≤ K) : gs 0 K = 0 := by
  rw [mo_gs_zero, ite_eq_right (by omega)]

/-- a pair of insertions at the ends of an edge is the occupation of that edge -/
theorem us_ins (p p' : Pl L) (j : Fin 2) (hp' : p' = p + Pi.single j 1) (hne : p ≠ p') (I : Ed L → ℂ)
    (hI : ∀ E b, I (Function.update E (p, j) b) = I E) :
    bx p * bx p' * WI I = WI (fun E => (if E (p, j) then 1 else 0) * I E) := by
  ext S S'
  rw [Matrix.mul_assoc, mo_bx_mul, mo_bx_mul, Function.update_of_ne hne.symm]
  unfold WI
  refine Eq.trans ?_ (Equiv.sum_comp (us_flip (p, j)) (fun E : Ed L =>
    ((if E (p, j) then (1 : ℂ) else 0) * I E) * ∏ q, gs 0 ((S q).toNat + (S' q).toNat + dg E q)))
  have key : ∀ E : Ed L, ((if us_flip (p, j) E (p, j) then (1 : ℂ) else 0) * I (us_flip (p, j) E)) *
      ∏ q, gs 0 ((S q).toNat + (S' q).toNat + dg (us_flip (p, j) E) q) =
      if S p = false then (if S p' = false then I E * ∏ q, gs 0
        ((Function.update (Function.update S p true) p' true q).toNat + (S' q).toNat + dg E q) else 0) else 0 := by
    intro E
    rw [us_flip_apply, hI]
    cases hE : E (p, j)
    · have hd := us_dg E p j hE
      rw [← hp'] at hd
      simp only [Bool.not_false, Function.update_self, ite_true, one_mul]
      by_cases h1 : S p = false
      · by_cases h2 : S p' = false
        · rw [ite_eq_left h1, ite_eq_left h2]
          congr 1
          refine Finset.prod_congr rfl fun q _ => ?_
          rw [hd q]
          congr 1
          by_cases hq' : q = p'
          · subst hq'
            simp [h2, hne.symm]; ring
          · by_cases hq : q = p
            · subst hq
              simp [h1, hne]; ring
            · simp [hq, hq']
        · rw [ite_eq_left h1, ite_eq_right h2]
          refine mul_eq_zero_of_right _ (Finset.prod_eq_zero (Finset.mem_univ p') ?_)
          rw [hd p']
          apply us_gs_two
          have h3 : S p' = true := by simpa using h2
          rw [h3]
          simp; omega
      · rw [ite_eq_right h1]
        refine mul_eq_zero_of_right _ (Finset.prod_eq_zero (Finset.mem_univ p) ?_)
        rw [hd p]
        apply us_gs_two
        have h3 : S p = true := by simpa using h1
        rw [h3]
        simp; omega
    · have hz : ∏ q, gs 0 ((Function.update (Function.update S p true) p' true q).toNat +
          (S' q).toNat + dg E q) = 0 := by
        refine Finset.prod_eq_zero (Finset.mem_univ p) ?_
        apply us_gs_two
        have h4 : 1 ≤ dg E p := by
          unfold dg
          have h5 : (E (p, j)).toNat + (E (p - Pi.single j 1, j)).toNat ≤
              ∑ i : Fin 2, ((E (p, i)).toNat + (E (p - Pi.single i 1, i)).toNat) :=
            Finset.single_le_sum (f := fun i : Fin 2 => (E (p, i)).toNat + (E (p - Pi.single i 1, i)).toNat)
              (fun _ _ => Nat.zero_le _) (Finset.mem_univ j)
          rw [hE] at h5
          simp only [Bool.toNat_true] at h5
          omega
        rw [Function.update_of_ne hne, Function.update_self]
        simp only [Bool.toNat_true]
        omega
      rw [hz]
      simp
  simp only [key]
  by_cases h1 : S p = false
  · by_cases h2 : S p' = false
    · simp only [h1, h2, ite_true]
    · simp [h1, h2]
  · simp [h1]

end us1

/-! ## the pair operators of an in-plane component -/

section us3
variable {L : ℕ} [NeZero L]

/-- insertions at both ends of the edge `(p, j)` -/
noncomputable def us_D (j : Fin 2) (p : Pl L) : Matrix (St L) (St L) ℂ := bx p * bx (p + Pi.single j 1)

/-- staggered plane wave -/
noncomputable def us_a (m p : Pl L) : ℂ := (eps p : ℂ) * pw m p

noncomputable def us_A (j : Fin 2) (m : Pl L) : Matrix (St L) (St L) ℂ :=
  ∑ p : Pl L, us_a m p • us_D j p

noncomputable def us_B (j : Fin 2) (m : Pl L) : Matrix (St L) (St L) ℂ :=
  ∑ p : Pl L, starRingEnd ℂ (us_a m p) • us_D j p

theorem us_norm_a (m p : Pl L) : ‖us_a m p‖ = 1 := by
  unfold us_a
  rw [norm_mul, qb_norm_pw, mul_one, Complex.norm_real]
  rcases ve_eps_sq p with h | h <;> rw [h] <;> simp

theorem us_a_conj (m p : Pl L) : us_a m p * starRingEnd ℂ (us_a m p) = 1 := by
  rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, us_norm_a]
  simp

theorem us_DT (j : Fin 2) (p : Pl L) : (us_D j p)ᵀ = (bx (p + Pi.single j 1))ᵀ * (bx p)ᵀ := by
  unfold us_D
  rw [Matrix.transpose_mul]

theorem us_DH (j : Fin 2) (p : Pl L) : (us_D j p)ᴴ = (us_D j p)ᵀ := by
  rw [us_DT]
  unfold us_D
  rw [conjTranspose_mul, qb_bx_conj, qb_bx_conj]

theorem us_DW (j : Fin 2) (p : Pl L) : us_D j p * W L = W L * (us_D j p)ᵀ := by
  unfold us_D
  rw [Matrix.mul_assoc, bx_mul_W, ← Matrix.mul_assoc, bx_mul_W, Matrix.mul_assoc, ← Matrix.transpose_mul, bx_comm]

theorem us_Dsq (j : Fin 2) (p : Pl L) : us_D j p * us_D j p = 0 := by
  unfold us_D
  calc bx p * bx (p + Pi.single j 1) * (bx p * bx (p + Pi.single j 1))
      = bx p * (bx (p + Pi.single j 1) * bx p) * bx (p + Pi.single j 1) := by simp only [Matrix.mul_assoc]
    _ = bx p * (bx p * bx (p + Pi.single j 1)) * bx (p + Pi.single j 1) := by rw [bx_comm]
    _ = (bx p * bx p) * (bx (p + Pi.single j 1) * bx (p + Pi.single j 1)) := by simp only [Matrix.mul_assoc]
    _ = 0 := by rw [bx_sq, Matrix.zero_mul]

theorem us_AH (j : Fin 2) (m : Pl L) : (us_A j m)ᴴ = (us_B j m)ᵀ := by
  unfold us_A us_B
  rw [conjTranspose_sum, transpose_sum]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [conjTranspose_smul, transpose_smul, us_DH]
  rfl

theorem us_BH (j : Fin 2) (m : Pl L) : (us_B j m)ᴴ = (us_A j m)ᵀ := by
  rw [← conjTranspose_conjTranspose (us_A j m), us_AH]
  ext S S'
  simp [conjTranspose_apply, transpose_apply]

theorem us_AW (j : Fin 2) (m : Pl L) : us_A j m * W L = W L * (us_B j m)ᴴ := by
  rw [us_BH]
  unfold us_A
  rw [transpose_sum, Matrix.sum_mul, Matrix.mul_sum]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [transpose_smul, Matrix.smul_mul, Matrix.mul_smul, us_DW]

theorem us_BW (j : Fin 2) (m : Pl L) : us_B j m * W L = W L * (us_A j m)ᴴ := by
  rw [us_AH]
  unfold us_B
  rw [transpose_sum, Matrix.sum_mul, Matrix.mul_sum]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [transpose_smul, Matrix.smul_mul, Matrix.mul_smul, us_DW]

theorem us_powT (n : ℕ) : (W L ^ n)ᵀ = W L ^ n := by
  rw [Matrix.transpose_pow, W_transpose]

/-- both pair operators have the same two-point traces -/
theorem us_trace_AB (j : Fin 2) (m : Pl L) (a b : ℕ) :
    trace (us_B j m * W L ^ a * (us_B j m)ᴴ * W L ^ b) = trace (us_A j m * W L ^ a * (us_A j m)ᴴ * W L ^ b) := by
  rw [us_AH, us_BH, ← trace_transpose]
  simp only [Matrix.transpose_mul, Matrix.transpose_transpose, us_powT]
  rw [trace_mul_comm]
  simp only [Matrix.mul_assoc]

theorem us_comm_AB (j : Fin 2) (m : Pl L) (a : ℕ) :
    trace ((us_B j m * (us_B j m)ᴴ - (us_B j m)ᴴ * us_B j m) * W L ^ a) =
      trace ((us_A j m * (us_A j m)ᴴ - (us_A j m)ᴴ * us_A j m) * W L ^ a) := by
  rw [us_AH, us_BH, ← trace_transpose]
  simp only [Matrix.transpose_mul, Matrix.transpose_sub, Matrix.transpose_transpose, us_powT]
  rw [trace_mul_comm]

/-! ## the commutator -/

theorem us_comm_exp (j : Fin 2) (m : Pl L) :
    trace ((us_A j m * (us_A j m)ᴴ - (us_A j m)ᴴ * us_A j m) * W L ^ L) =
      ∑ p : Pl L, ∑ q : Pl L, us_a m p * starRingEnd ℂ (us_a m q) *
        (trace (us_D j p * (us_D j q)ᵀ * W L ^ L) - trace ((us_D j q)ᵀ * us_D j p * W L ^ L)) := by
  have e1 : us_A j m * (us_A j m)ᴴ = ∑ p : Pl L, ∑ q : Pl L, (us_a m p * starRingEnd ℂ (us_a m q)) •
      (us_D j p * (us_D j q)ᵀ) := by
    rw [us_AH]
    unfold us_A us_B
    rw [transpose_sum, Matrix.sum_mul]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [Matrix.mul_sum]
    refine Finset.sum_congr rfl fun q _ => ?_
    rw [transpose_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
  have e2 : (us_A j m)ᴴ * us_A j m = ∑ p : Pl L, ∑ q : Pl L, (us_a m p * starRingEnd ℂ (us_a m q)) •
      ((us_D j q)ᵀ * us_D j p) := by
    rw [us_AH]
    unfold us_A us_B
    rw [transpose_sum, Matrix.mul_sum]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [Matrix.sum_mul]
    refine Finset.sum_congr rfl fun q _ => ?_
    rw [transpose_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul, mul_comm]
  rw [e1, e2, Matrix.sub_mul, trace_sub]
  simp only [Matrix.sum_mul, trace_sum, Matrix.smul_mul, trace_smul, smul_eq_mul, ← Finset.sum_sub_distrib, ← mul_sub]

theorem us_comm_term (hL : Even L) (j : Fin 2) (m p q : Pl L) :
    ‖us_a m p * starRingEnd ℂ (us_a m q) *
        (trace (us_D j p * (us_D j q)ᵀ * W L ^ L) - trace ((us_D j q)ᵀ * us_D j p * W L ^ L))‖ ≤
      ((if q = p then 1 else 0) + (if q = p + Pi.single j 1 then 1 else 0) +
        (if q = p - Pi.single j 1 then 1 else 0)) * (2 * Zc L) := by
  have hZ : 0 ≤ Zc L := by unfold Zc; positivity
  rw [norm_mul, norm_mul, RCLike.norm_conj, us_norm_a, us_norm_a, one_mul, one_mul, us_DT]
  unfold us_D
  by_cases h : q = p ∨ q = p + Pi.single j 1 ∨ q = p - Pi.single j 1
  · have h1 := qb_contr1 hL p (p + Pi.single j 1) q (q + Pi.single j 1)
    have h2 := qb_contr2 hL p (p + Pi.single j 1) q (q + Pi.single j 1)
    have h3 : (1 : ℝ) ≤ ((if q = p then 1 else 0) + (if q = p + Pi.single j 1 then 1 else 0) +
        (if q = p - Pi.single j 1 then 1 else 0)) := by
      rcases h with h | h | h
      · rw [ite_eq_left h]; split_ifs <;> norm_num
      · rw [ite_eq_left h]; split_ifs <;> norm_num
      · rw [ite_eq_left h]; split_ifs <;> norm_num
    calc _ ≤ Zc L + Zc L := (norm_sub_le _ _).trans (add_le_add h1 h2)
      _ = 1 * (2 * Zc L) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right h3 (by positivity)
  · push Not at h
    obtain ⟨h1, h2, h3⟩ := h
    rw [qb_comm4 p (p + Pi.single j 1) q (q + Pi.single j 1) (Ne.symm h1)
      (fun e => h3 (eq_sub_of_add_eq e.symm)) (Ne.symm h2) (fun e => h1 (add_right_cancel e).symm),
      sub_self, norm_zero]
    simp [h1, h2, h3]

theorem us_comm_bound (hL : Even L) (j : Fin 2) (m : Pl L) :
    (trace ((us_A j m * (us_A j m)ᴴ - (us_A j m)ᴴ * us_A j m) * W L ^ L)).re ≤ 6 * (L : ℝ) ^ 2 * Zc L := by
  refine (Complex.re_le_norm _).trans ?_
  rw [us_comm_exp]
  refine (norm_sum_le _ _).trans ?_
  have h1 : ∀ p : Pl L, ‖∑ q : Pl L, us_a m p * starRingEnd ℂ (us_a m q) *
        (trace (us_D j p * (us_D j q)ᵀ * W L ^ L) - trace ((us_D j q)ᵀ * us_D j p * W L ^ L))‖ ≤ 3 * (2 * Zc L) := by
    intro p
    refine (norm_sum_le _ _).trans ((Finset.sum_le_sum fun q _ => us_comm_term hL j m p q).trans ?_)
    rw [← Finset.sum_mul]
    refine le_of_eq ?_
    congr 1
    simp only [Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    norm_num
  refine (Finset.sum_le_sum fun p _ => h1 p).trans (le_of_eq ?_)
  rw [Finset.sum_const, Finset.card_univ, qb_card_Pl, nsmul_eq_mul]
  push_cast
  ring

end us3

/-! ## insertion matrices as linear functions of the observable -/

section us4
variable {L : ℕ} [NeZero L]

theorem us_WI_sum {ι : Type*} [Fintype ι] (c : ι → ℂ) (I : ι → Ed L → ℂ) :
    WI (fun E => ∑ x, c x * I x E) = ∑ x, c x • WI (I x) := by
  ext S S'
  rw [Matrix.sum_apply]
  simp only [WI, Matrix.smul_apply, smul_eq_mul, Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun E _ => ?_
  ring

theorem us_one_plane (I : Ed L → ℂ) (t : ZMod L) :
    ∑ M ∈ cov L, I (bitE M t) = trace (WI I * W L ^ (L - 1)) := by
  have h0 := mo_cov_layers (L := L) (fun r E _ => (if r = t then I E else 1))
  have h1 : ∀ M : Finset (Edge L), ∏ r, (if r = t then I (bitE M r) else 1) = I (bitE M t) := by
    intro M
    simp
  simp only [h1] at h0
  rw [h0]
  set A : ZMod L → Matrix (St L) (St L) ℂ := fun r => (fun S S' => ∑ E : Ed L,
    (if r = t then I E else 1) *
        ∏ p, gs 0 ((S p).toNat + (S' p).toNat + dg E p) : Matrix (St L) (St L) ℂ) with hA
  have h2 : A t = WI I := by
    ext S S'
    simp only [hA, ite_true, WI]
  have h3 : ∀ r, r ≠ t → A r = W L := by
    intro r hr
    ext S S'
    simp only [hA, hr, ite_false, one_mul, mo_W_entry]
  rw [mo_cyc_one A (W L) t h3, h2]

theorem us_ne_shift (hL : Even L) (p : Pl L) (j : Fin 2) : p ≠ p + Pi.single j 1 := by
  intro h
  have h1 : (Pi.single j 1 : Pl L) = 0 := by
    have := h.symm
    rwa [add_eq_left] at this
  have h2 : (1 : ZMod L) = 0 := by
    have := congrFun h1 j
    simpa using this
  have h3 : L = 1 := by
    have h4 : ((1 : ℕ) : ZMod L) = 0 := by simpa using h2
    rw [ZMod.natCast_eq_zero_iff] at h4
    exact Nat.dvd_one.mp h4
  rw [h3] at hL
  exact absurd hL (by decide)

/-- occupation of one in-plane edge -/
noncomputable def us_n (j : Fin 2) (p : Pl L) (E : Ed L) : ℂ := if E (p, j) then 1 else 0

theorem us_n_update (j : Fin 2) (p q : Pl L) (h : p ≠ q) (E : Ed L) (b : Bool) :
    us_n j q (Function.update E (p, j) b) = us_n j q E := by
  unfold us_n
  rw [Function.update_of_ne]
  intro h1
  exact h (congrArg Prod.fst h1).symm

theorem us_WI_n (hL : Even L) (j : Fin 2) (p : Pl L) :
    WI (us_n j p) = bx p * bx (p + Pi.single j 1) * W L := by
  rw [mo_W_eq_WI, us_ins p _ j rfl (us_ne_shift hL p j) (fun _ => 1) (fun _ _ => rfl)]
  congr 1
  funext E
  rw [mul_one]
  rfl

theorem us_WI_nn (hL : Even L) (j : Fin 2) (p q : Pl L) (h : p ≠ q) :
    WI (fun E => us_n j p E * us_n j q E) =
      bx p * bx (p + Pi.single j 1) * (bx q * bx (q + Pi.single j 1)) * W L := by
  rw [Matrix.mul_assoc _ _ (W L), ← us_WI_n hL j q,
    us_ins p _ j rfl (us_ne_shift hL p j) (us_n j q) (fun E b => us_n_update j p q h E b)]
  rfl

/-- each in-plane edge is occupied with probability 1/6 -/
theorem us_occ (hL : Even L) (j : Fin 2) (p : Pl L) :
    trace (bx p * bx (p + Pi.single j 1) * W L ^ L) = ((Zc L / 6 : ℝ) : ℂ) := by
  have h1 := us_one_plane (us_n j p) (0 : ZMod L)
  rw [us_WI_n hL, Matrix.mul_assoc _ (W L)] at h1
  have h2 : W L * W L ^ (L - 1) = W L ^ L := by
    rw [← pow_succ', Nat.sub_add_cancel (Nat.one_le_iff_ne_zero.mpr (NeZero.ne L))]
  rw [h2] at h1
  rw [← h1, ← occ_sixth hL (st 0 p) (Fin.succ j), Complex.ofReal_sum]
  refine Finset.sum_congr rfl fun M _ => ?_
  unfold us_n
  simp only [bitE, decide_eq_true_eq]
  split_ifs <;> simp

end us4

/-! ## the in-plane observable -/

section us5
variable {L : ℕ} [NeZero L]

theorem us_char_re (x : ZMod L) :
    (ZMod.stdAddChar x : ℂ).re = Real.cos (2 * Real.pi * ((x.val : ℕ) : ℝ) / L) := by
  have h1 : (((x.val : ℕ) : ℤ) : ZMod L) = x := by simp
  conv_lhs => rw [← h1]
  rw [ZMod.stdAddChar_coe]
  have h2 : (2 * Real.pi * Complex.I * (((x.val : ℕ) : ℤ) : ℂ) / (L : ℂ)) =
      ((2 * Real.pi * ((x.val : ℕ) : ℝ) / L : ℝ) : ℂ) * Complex.I := by
    push_cast; ring
  rw [h2, Complex.exp_ofReal_mul_I_re]

theorem us_eps_unit (hL : Even L) (i : Fin 2) : eps (Pi.single i 1 : Pl L) = -1 := by
  have h2 : 2 ≤ L := by
    obtain ⟨a, ha⟩ := hL
    have := NeZero.ne L
    omega
  have h1 : (1 : ZMod L).val = 1 := by
    have : Fact (1 < L) := ⟨h2⟩
    exact ZMod.val_one L
  unfold eps
  rw [Finset.sum_eq_single i]
  · rw [Pi.single_eq_same, h1, pow_one]
  · intro j _ hj
    rw [Pi.single_eq_of_ne hj, ZMod.val_zero]
  · simp

theorem us_pw_add (m p q : Pl L) : pw m (p + q) = pw m p * pw m q := by
  unfold pw
  rw [← AddChar.map_add_eq_mul, ← Finset.sum_add_distrib]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Pi.add_apply, mul_add]

theorem us_pw_unit (m : Pl L) (i : Fin 2) : pw m (Pi.single i 1) = ZMod.stdAddChar (m i) := by
  unfold pw
  congr 1
  rw [Finset.sum_eq_single i]
  · simp
  · intro j _ hj; simp [Pi.single_eq_of_ne hj]
  · simp

/-- the constant part of the staggered field vanishes at these momenta -/
theorem us_sum_a (hL : Even L) (m : Pl L) (i : Fin 2)
    (h : 0 ≤ Real.cos (2 * Real.pi * (((m i).val : ℕ) : ℝ) / L)) : ∑ p : Pl L, us_a m p = 0 := by
  have h1 : ∀ p : Pl L, us_a m (p + Pi.single i 1) = -(ZMod.stdAddChar (m i) : ℂ) * us_a m p := by
    intro p
    unfold us_a
    rw [ve_eps_add hL, us_eps_unit hL, us_pw_add, us_pw_unit]
    push_cast
    ring
  have h2 : ∑ p : Pl L, us_a m p = -(ZMod.stdAddChar (m i) : ℂ) * ∑ p : Pl L, us_a m p := by
    rw [Finset.mul_sum, ← Equiv.sum_comp (Equiv.addRight (Pi.single i 1 : Pl L)) (us_a m)]
    exact Finset.sum_congr rfl fun p _ => h1 p
  have h3 : (1 + (ZMod.stdAddChar (m i) : ℂ)) * ∑ p : Pl L, us_a m p = 0 := by
    linear_combination h2
  rcases mul_eq_zero.mp h3 with h4 | h4
  · exfalso
    have h5 := congrArg Complex.re h4
    rw [Complex.add_re, us_char_re, Complex.one_re, Complex.zero_re] at h5
    linarith
  · exact h4

theorem us_sl_I (hL : Even L) (m : Pl L) (j : Fin 2)
    (h : 0 ≤ Real.cos (2 * Real.pi * (((m j).val : ℕ) : ℝ) / L)) (E : Ed L) :
    sl_I (Pi.single j 1) m E = ∑ p : Pl L, us_a m p * us_n j p E := by
  have h1 : ∀ p : Pl L, ∑ i : Fin 2, (Pi.single j 1 : Fin 2 → ℂ) i *
      (pw m p * ((eps p * ((if E (p, i) then 1 else 0) - 1 / 6) : ℝ) : ℂ)) =
      us_a m p * us_n j p E - us_a m p * (1 / 6) := by
    intro p
    rw [Finset.sum_eq_single j]
    · rw [Pi.single_eq_same]
      unfold us_a us_n
      by_cases hE : E (p, j) = true
      · simp only [hE, ite_true]; push_cast; ring
      · simp only [hE]; push_cast; simp; ring
    · intro i _ hi
      rw [Pi.single_eq_of_ne hi, zero_mul]
    · simp
  unfold sl_I
  rw [Finset.sum_congr rfl fun p _ => h1 p, Finset.sum_sub_distrib, ← Finset.sum_mul, us_sum_a hL m j h, zero_mul,
    sub_zero]

theorem us_WI_A (hL : Even L) (m : Pl L) (j : Fin 2)
    (h : 0 ≤ Real.cos (2 * Real.pi * (((m j).val : ℕ) : ℝ) / L)) :
    WI (sl_I (Pi.single j 1) m) = us_A j m * W L := by
  have h1 : sl_I (Pi.single j 1) m = fun E => ∑ p : Pl L, us_a m p * us_n j p E :=
    funext fun E => us_sl_I hL m j h E
  rw [h1, us_WI_sum]
  unfold us_A us_D
  rw [Matrix.sum_mul]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [us_WI_n hL, Matrix.smul_mul]

/-- the square of the observable in one layer -/
theorem us_WI_sq (hL : Even L) (m : Pl L) (j : Fin 2) :
    WI (fun E => (∑ p : Pl L, us_a m p * us_n j p E) * starRingEnd ℂ (∑ p : Pl L, us_a m p * us_n j p E)) =
      us_A j m * us_B j m * W L + ∑ p : Pl L, us_D j p * W L := by
  have h1 : (fun E : Ed L => (∑ p : Pl L, us_a m p * us_n j p E) *
      starRingEnd ℂ (∑ p : Pl L, us_a m p * us_n j p E)) =
      fun E => ∑ x : Pl L × Pl L, (us_a m x.1 * starRingEnd ℂ (us_a m x.2)) * (us_n j x.1 E * us_n j x.2 E) := by
    funext E
    rw [map_sum, Finset.sum_mul_sum, Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => ?_
    have : starRingEnd ℂ (us_n j q E) = us_n j q E := by
      unfold us_n; split_ifs <;> simp
    rw [map_mul, this]
    ring
  have h2 : ∀ p q : Pl L, WI (fun E => us_n j p E * us_n j q E) =
      us_D j p * us_D j q * W L + (if p = q then us_D j p * W L else 0) := by
    intro p q
    by_cases hpq : p = q
    · subst hpq
      rw [us_Dsq, Matrix.zero_mul, zero_add, ite_eq_left rfl]
      have : (fun E : Ed L => us_n j p E * us_n j p E) = us_n j p := by
        funext E
        unfold us_n; split_ifs <;> simp
      rw [this, us_WI_n hL]
      rfl
    · rw [ite_eq_right hpq, add_zero, us_WI_nn hL j p q hpq]
      rfl
  rw [h1, us_WI_sum (fun x : Pl L × Pl L => us_a m x.1 * starRingEnd ℂ (us_a m x.2))
    (fun x E => us_n j x.1 E * us_n j x.2 E), Fintype.sum_prod_type]
  simp only [h2, smul_add, Finset.sum_add_distrib]
  congr 1
  · unfold us_A us_B
    rw [Matrix.sum_mul, Matrix.sum_mul]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [Matrix.mul_sum, Matrix.sum_mul]
    refine Finset.sum_congr rfl fun q _ => ?_
    rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul, Matrix.smul_mul]
  · refine Finset.sum_congr rfl fun p _ => ?_
    rw [Finset.sum_eq_single p]
    · rw [ite_eq_left rfl, us_a_conj, one_smul]
    · intro q _ hq
      rw [ite_eq_right (Ne.symm hq), smul_zero]
    · simp

theorem us_W_pred : W L * W L ^ (L - 1) = W L ^ L := by
  rw [← pow_succ', Nat.sub_add_cancel (Nat.one_le_iff_ne_zero.mpr (NeZero.ne L))]

/-- the same-layer term -/
theorem us_same (hL : Even L) (m : Pl L) (j : Fin 2)
    (h : 0 ≤ Real.cos (2 * Real.pi * (((m j).val : ℕ) : ℝ) / L)) (t : ZMod L) :
    ∑ M ∈ cov L, ‖sl_I (Pi.single j 1) m (bitE M t)‖ ^ 2 =
      (trace (us_A j m * us_B j m * W L ^ L)).re + (L : ℝ) ^ 2 * (Zc L / 6) := by
  have h1 : ((∑ M ∈ cov L, ‖sl_I (Pi.single j 1) m (bitE M t)‖ ^ 2 : ℝ) : ℂ) =
      trace (us_A j m * us_B j m * W L ^ L) + (((L : ℝ) ^ 2 * (Zc L / 6) : ℝ) : ℂ) := by
    have h2 := us_one_plane (fun E : Ed L => (∑ p : Pl L, us_a m p * us_n j p E) *
      starRingEnd ℂ (∑ p : Pl L, us_a m p * us_n j p E)) t
    have h3 : ((∑ M ∈ cov L, ‖sl_I (Pi.single j 1) m (bitE M t)‖ ^ 2 : ℝ) : ℂ) =
        ∑ M ∈ cov L, (∑ p : Pl L, us_a m p * us_n j p (bitE M t)) *
          starRingEnd ℂ (∑ p : Pl L, us_a m p * us_n j p (bitE M t)) := by
      rw [Complex.ofReal_sum]
      refine Finset.sum_congr rfl fun M _ => ?_
      rw [us_sl_I hL m j h, Complex.mul_conj, Complex.normSq_eq_norm_sq]
    rw [h3, h2, us_WI_sq hL, Matrix.add_mul, trace_add, Matrix.mul_assoc _ (W L), us_W_pred, Matrix.sum_mul, trace_sum]
    congr 1
    have h4 : ∀ p : Pl L, trace (us_D j p * W L * W L ^ (L - 1)) = ((Zc L / 6 : ℝ) : ℂ) := by
      intro p
      rw [Matrix.mul_assoc, us_W_pred]
      exact us_occ hL j p
    rw [Finset.sum_congr rfl fun p _ => h4 p, Finset.sum_const, Finset.card_univ, qb_card_Pl, nsmul_eq_mul]
    push_cast
    ring
  have h5 := congrArg Complex.re h1
  rwa [Complex.ofReal_re, Complex.add_re, Complex.ofReal_re] at h5

/-- the different-layer terms -/
theorem us_sl_T (hL : Even L) (m : Pl L) (j : Fin 2)
    (h : 0 ≤ Real.cos (2 * Real.pi * (((m j).val : ℕ) : ℝ) / L)) (r : ℕ) (hr : 1 ≤ r) :
    sl_T (Pi.single j 1) m r = trace (us_A j m * W L ^ (r + 1) * (us_A j m)ᴴ * W L ^ (L - r - 1)) := by
  obtain ⟨s, rfl⟩ : ∃ s, r = s + 1 := ⟨r - 1, by omega⟩
  unfold sl_T
  rw [us_WI_A hL m j h, conjTranspose_mul, W_herm.eq, Nat.add_sub_cancel]
  have e : us_A j m * W L * W L ^ s * (W L * (us_A j m)ᴴ) = us_A j m * W L ^ (s + 1 + 1) * (us_A j m)ᴴ := by
    rw [pow_succ (W L) (s + 1), pow_succ' (W L) s]
    simp only [Matrix.mul_assoc]
  rw [e]

end us5

/-! ## assembly -/

section us6
variable {L : ℕ} [NeZero L]

/-- two-point trace of the pair operator -/
noncomputable def us_T (j : Fin 2) (m : Pl L) (t : ℕ) : ℝ :=
  (trace (us_A j m * W L ^ (t + 1) * (us_A j m)ᴴ * W L ^ (L - t - 1))).re

/-- the same-layer trace is the term `t = 0` -/
theorem us_T_zero (j : Fin 2) (m : Pl L) : us_T j m 0 = (trace (us_A j m * us_B j m * W L ^ L)).re := by
  have e1 : us_A j m * us_B j m * W L ^ L = us_A j m * W L * (us_A j m)ᴴ * W L ^ (L - 1) := by
    rw [← us_W_pred]
    calc us_A j m * us_B j m * (W L * W L ^ (L - 1))
        = us_A j m * (us_B j m * W L) * W L ^ (L - 1) := by simp only [Matrix.mul_assoc]
      _ = us_A j m * (W L * (us_A j m)ᴴ) * W L ^ (L - 1) := by rw [us_BW]
      _ = us_A j m * W L * (us_A j m)ᴴ * W L ^ (L - 1) := by simp only [Matrix.mul_assoc]
  unfold us_T
  simp only [zero_add, pow_one, Nat.sub_zero]
  rw [e1]

/-- structure factor of an in-plane component in terms of the pair operator -/
theorem us_struct (hL : Even L) (n : ℤ) (m : Pl L) (j : Fin 2)
    (h : 0 ≤ Real.cos (2 * Real.pi * (((m j).val : ℕ) : ℝ) / L)) :
    ∑ M ∈ cov L, ‖Bh M (st (n : ZMod L) m) (Fin.succ j)‖ ^ 2 =
      L * ((L : ℝ) ^ 2 * (Zc L / 6) +
        ∑ t ∈ range L, (-1) ^ t * Real.cos (2 * Real.pi * n / L * t) * us_T j m t) := by
  have hLpos : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have h1 : ∑ M ∈ cov L, ‖Bh M (st (n : ZMod L) m) (Fin.succ j)‖ ^ 2 =
      ∑ M ∈ cov L, ‖∑ i : Fin 2, (Pi.single j 1 : Fin 2 → ℂ) i * Bh M (st (n : ZMod L) m) (Fin.succ i)‖ ^ 2 := by
    refine Finset.sum_congr rfl fun M _ => ?_
    rw [Finset.sum_eq_single j]
    · rw [Pi.single_eq_same, one_mul]
    · intro i _ hi
      rw [Pi.single_eq_of_ne hi, zero_mul]
    · simp
  have h2 : ∑ t : ZMod L, ∑ M ∈ cov L, ‖sl_I (Pi.single j 1) m (bitE M t)‖ ^ 2 =
      L * (us_T j m 0 + (L : ℝ) ^ 2 * (Zc L / 6)) := by
    rw [Finset.sum_congr rfl fun t _ => us_same hL m j h t, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul,
      us_T_zero]
  have h3 : ∑ r ∈ Ico 1 L, (-1) ^ r * Real.cos (2 * Real.pi * n / L * r) * (sl_T (Pi.single j 1) m r).re =
      ∑ r ∈ Ico 1 L, (-1) ^ r * Real.cos (2 * Real.pi * n / L * r) * us_T j m r := by
    refine Finset.sum_congr rfl fun r hr => ?_
    rw [us_sl_T hL m j h r (Finset.mem_Ico.mp hr).1]
    rfl
  rw [h1, sl_struct hL, h2, h3, Finset.range_eq_Ico, Finset.sum_eq_sum_Ico_succ_bot hLpos]
  simp only [pow_zero, Nat.cast_zero, mul_zero, Real.cos_zero, one_mul, zero_add]
  ring

/-- upper bound on the alternating sum of two-point traces -/
theorem us_sum_T (hL : Even L) (n : ℤ) (m : Pl L) (j : Fin 2) (hc : 0 ≤ Real.cos (2 * Real.pi * n / L)) :
    ∑ t ∈ range L, (-1) ^ t * Real.cos (2 * Real.pi * n / L * t) * us_T j m t ≤ 3 * (L : ℝ) ^ 2 * Zc L := by
  have hLpos : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have hLr : (L : ℝ) ≠ 0 := by exact_mod_cast hLpos.ne'
  have hl2 : 2 * (L / 2) = L := Nat.two_mul_div_two_of_even hL
  have hl0 : 0 < L / 2 := by omega
  have hθ : ∃ k : ℤ, 2 * Real.pi * n / L * ((2 * (L / 2) : ℕ) : ℝ) = 2 * Real.pi * k :=
    ⟨n, by rw [hl2]; field_simp⟩
  have hp := pair_pos (W L) (us_A j m) (us_B j m) W_herm (us_AW j m) (us_BW j m) (L / 2) hl0 (1 / 2)
    (fun t => -((-1) ^ t * Real.cos (2 * Real.pi * n / L * t)))
    (fun r hr => us_scalar (L / 2) hl0 (2 * Real.pi * n / L) hθ hc r hr)
  rw [hl2, us_comm_AB] at hp
  simp only [us_trace_AB] at hp
  have hb := us_comm_bound hL j m
  have e : ∑ t ∈ range L, -((-1) ^ t * Real.cos (2 * Real.pi * n / L * t)) *
      ((trace (us_A j m * W L ^ (t + 1) * (us_A j m)ᴴ * W L ^ (L - t - 1))).re +
        (trace (us_A j m * W L ^ (t + 1) * (us_A j m)ᴴ * W L ^ (L - t - 1))).re) =
      -2 * ∑ t ∈ range L, (-1) ^ t * Real.cos (2 * Real.pi * n / L * t) * us_T j m t := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun t _ => ?_
    unfold us_T
    ring
  rw [e] at hp
  linarith

/-- the bound for the in-plane components -/
theorem us_plane (hL : Even L) (k : Site L) (j : Fin 2)
    (hk : ∀ i, 0 ≤ Real.cos (2 * Real.pi * ((k i).val : ℝ) / L)) :
    ∑ M ∈ cov L, ‖Bh M k (Fin.succ j)‖ ^ 2 ≤ 4 * (L : ℝ) ^ 3 * Zc L := by
  have hZ : 0 ≤ Zc L := by unfold Zc; positivity
  have hkst : k = st ((((k 0).val : ℕ) : ℤ) : ZMod L) (fun i => k (Fin.succ i)) := by
    funext i
    refine Fin.cases ?_ (fun i' => ?_) i
    · simp [st]
    · simp [st]
  have h1 := us_struct hL (((k 0).val : ℕ) : ℤ) (fun i => k (Fin.succ i)) j (hk (Fin.succ j))
  have h2 := us_sum_T hL (((k 0).val : ℕ) : ℤ) (fun i => k (Fin.succ i)) j (by
    rw [Int.cast_natCast]; exact hk 0)
  rw [← hkst] at h1
  rw [h1]
  have h3 := mul_le_mul_of_nonneg_left h2 (Nat.cast_nonneg (α := ℝ) L)
  have h4 : 0 ≤ (L : ℝ) ^ 3 * Zc L := by positivity
  rw [mul_add]
  calc _ ≤ (L : ℝ) * ((L : ℝ) ^ 2 * (Zc L / 6)) + L * (3 * (L : ℝ) ^ 2 * Zc L) := by linarith
    _ = (19 / 6) * ((L : ℝ) ^ 3 * Zc L) := by ring
    _ ≤ 4 * ((L : ℝ) ^ 3 * Zc L) := by linarith
    _ = 4 * (L : ℝ) ^ 3 * Zc L := by ring

end us6

/-- upper bound of the structure factor at all momenta with nonnegative cosines -/
theorem spec_upper {L : ℕ} [NeZero L] (hL : Even L) (k : Site L) (i : Fin 3)
    (hk : ∀ j, 0 ≤ Real.cos (2 * Real.pi * ((k j).val : ℝ) / L)) :
    ∑ M ∈ cov L, ‖Bh M k i‖ ^ 2 ≤ 4 * (L : ℝ) ^ 3 * Zc L := by
  refine Fin.cases ?_ (fun j => ?_) i
  · have h1 : ∑ M ∈ cov L, ‖Bh M k 0‖ ^ 2 =
        ∑ M ∈ cov L, ‖Bh M (k ∘ Equiv.swap (0 : Fin 3) 1) (Fin.succ (0 : Fin 2))‖ ^ 2 := by
      rw [sl_E_single, sl_E_single, sl_E_perm hL (Equiv.swap (0 : Fin 3) 1)]
      congr 1
      funext l
      have h2 : (Fin.succ (0 : Fin 2)) = (1 : Fin 3) := rfl
      rw [h2, Function.comp_apply]
      by_cases hl : l = 1
      · subst hl
        rw [Equiv.swap_apply_right, Pi.single_eq_same, Pi.single_eq_same]
      · rw [Pi.single_eq_of_ne hl, Pi.single_eq_of_ne]
        intro h3
        apply hl
        have h4 := congrArg (Equiv.swap (0 : Fin 3) 1) h3
        rwa [Equiv.swap_apply_self, Equiv.swap_apply_left] at h4
    rw [h1]
    exact us_plane hL (k ∘ Equiv.swap (0 : Fin 3) 1) 0 (fun l => hk _)
  · exact us_plane hL k j hk

end D3

end

/-! ### part UF -/
section

open Finset Dimer3D Classical

namespace D3

/-! ### lattice Fourier coefficients -/

/-- plane waves are symmetric in momentum and position -/
theorem uf_pw_symm {L : ℕ} [NeZero L] (k x : Site L) : pw k x = pw x k := by
  unfold pw
  congr 1
  exact Finset.sum_congr rfl fun i _ => mul_comm _ _

/-- lattice Fourier coefficients of a function on the sites -/
noncomputable def uf_F {L : ℕ} [NeZero L] (u : Site L → ℂ) (k : Site L) : ℂ :=
  (∑ x : Site L, u x * pw (-k) x) / (L : ℂ) ^ 3

theorem uf_gh {L : ℕ} [NeZero L] (g : Point → Point) (k : Site L) (i : Fin 3) :
    gh L g k i = uf_F (fun x : Site L => (g (position x) i : ℂ)) k := rfl

/-- Parseval's identity on the lattice -/
theorem uf_parseval {L : ℕ} [NeZero L] (u : Site L → ℂ) :
    ∑ k : Site L, ‖uf_F u k‖ ^ 2 = (∑ x : Site L, ‖u x‖ ^ 2) / (L : ℝ) ^ 3 := by
  have hL : (L : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne L
  have h1 : ∀ k : Site L, ‖uf_F u (-k)‖ ^ 2 = ‖∑ x, pw x k * u x‖ ^ 2 / ((L : ℝ) ^ 3) ^ 2 := by
    intro k
    have h2 : ∑ x : Site L, u x * pw k x = ∑ x, pw x k * u x :=
      Finset.sum_congr rfl fun x _ => by rw [uf_pw_symm, mul_comm]
    unfold uf_F
    rw [norm_div, div_pow, neg_neg, h2, norm_pow, Complex.norm_natCast]
  rw [← Equiv.sum_comp (Equiv.neg (Site L))]
  simp only [Equiv.neg_apply, h1]
  rw [← Finset.sum_div, sy_parseval]
  field_simp

/-- a translation multiplies the Fourier coefficients by a character -/
theorem uf_F_shift {L : ℕ} [NeZero L] (u : Site L → ℂ) (j : Fin 3) (k : Site L) :
    uf_F (fun x => u (x + unit j)) k = ZMod.stdAddChar (k j) * uf_F u k := by
  unfold uf_F
  rw [← mul_div_assoc, Finset.mul_sum]
  congr 1
  rw [← Equiv.sum_comp (Equiv.addRight (unit j : Site L))
    (fun x => (ZMod.stdAddChar (k j) : ℂ) * (u x * pw (-k) x))]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [Equiv.coe_addRight, sy_pw_add, sy_pw_unit]
  have h : (ZMod.stdAddChar (k j) : ℂ) * ZMod.stdAddChar ((-k) j) = 1 := by
    rw [Pi.neg_apply, ← AddChar.map_add_eq_mul, add_neg_cancel, AddChar.map_zero_eq_one]
  linear_combination (-(u (x + unit j) * pw (-k) x)) * h

/-- Fourier coefficients of the second difference -/
theorem uf_F_second {L : ℕ} [NeZero L] (u : Site L → ℂ) (j : Fin 3) (k : Site L) :
    uf_F (fun x => u (x + unit j + unit j) - u (x + unit j) - (u (x + unit j) - u x)) k =
      (1 - ZMod.stdAddChar (k j)) ^ 2 * uf_F u k := by
  have h1 := uf_F_shift u j k
  have h2 := uf_F_shift (fun x => u (x + unit j)) j k
  have h3 : uf_F (fun x => u (x + unit j + unit j) - u (x + unit j) - (u (x + unit j) - u x)) k =
      uf_F (fun x => u (x + unit j + unit j)) k - uf_F (fun x => u (x + unit j)) k -
        (uf_F (fun x => u (x + unit j)) k - uf_F u k) := by
    unfold uf_F
    rw [← sub_div, ← sub_div, ← sub_div, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib,
      ← Finset.sum_sub_distrib]
    congr 1
    refine Finset.sum_congr rfl fun x _ => ?_
    ring
  rw [h3, h2, h1]
  ring

theorem uf_char_re {L : ℕ} [NeZero L] (a : ZMod L) :
    (ZMod.stdAddChar a : ℂ).re = Real.cos (2 * Real.pi * (a.val : ℝ) / L) := by
  have h1 : (ZMod.stdAddChar a : ℂ) =
      Complex.exp (((2 * Real.pi * (a.val : ℝ) / L : ℝ) : ℂ) * Complex.I) := by
    rw [ZMod.stdAddChar_apply, ZMod.toCircle_apply]
    congr 1
    push_cast
    ring
  rw [h1, Complex.exp_ofReal_mul_I_re]

/-- where the cosine is negative the symbol of the difference operator is at least one -/
theorem uf_symbol {L : ℕ} [NeZero L] (a : ZMod L)
    (h : Real.cos (2 * Real.pi * (a.val : ℝ) / L) < 0) :
    1 ≤ ‖(1 - (ZMod.stdAddChar a : ℂ)) ^ 2‖ ^ 2 := by
  have h1 : 1 ≤ ‖1 - (ZMod.stdAddChar a : ℂ)‖ := by
    have h2 := Complex.re_le_norm (1 - (ZMod.stdAddChar a : ℂ))
    rw [Complex.sub_re, Complex.one_re, uf_char_re] at h2
    linarith
  rw [norm_pow]
  exact one_le_pow₀ (one_le_pow₀ h1)

/-! ### trivial bound on the field in Fourier space -/

theorem uf_field_le {L : ℕ} (M : Finset (Edge L)) (x : Site L) (i : Fin 3) : |field M x i| ≤ 1 := by
  unfold field sign
  rw [abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul, abs_le]
  split_ifs <;> norm_num

theorem uf_Bh_le {L : ℕ} [NeZero L] (M : Finset (Edge L)) (k : Site L) (i : Fin 3) :
    ‖Bh M k i‖ ≤ (L : ℝ) ^ 3 := by
  unfold Bh
  calc ‖∑ x : Site L, pw k x * (field M x i : ℂ)‖
      ≤ ∑ x : Site L, ‖pw k x * (field M x i : ℂ)‖ := norm_sum_le _ _
    _ ≤ ∑ _x : Site L, (1 : ℝ) := by
        refine Finset.sum_le_sum fun x _ => ?_
        have h : ‖pw k x‖ = 1 := sy_norm_char _
        rw [norm_mul, h, one_mul, Complex.norm_real]
        exact uf_field_le M x i
    _ = (L : ℝ) ^ 3 := by simp [ZMod.card]

theorem uf_cs (a b : Fin 3 → ℂ) :
    ‖∑ i, a i * b i‖ ^ 2 ≤ 3 * ∑ i, ‖a i‖ ^ 2 * ‖b i‖ ^ 2 := by
  have h1 : ‖∑ i, a i * b i‖ ≤ ∑ i, ‖a i‖ * ‖b i‖ := by
    refine (norm_sum_le _ _).trans (le_of_eq ?_)
    exact Finset.sum_congr rfl fun i _ => norm_mul _ _
  have h2 : ‖∑ i, a i * b i‖ ^ 2 ≤ (∑ i, ‖a i‖ * ‖b i‖) ^ 2 :=
    pow_le_pow_left₀ (norm_nonneg _) h1 2
  have h3 := sq_sum_le_card_mul_sum_sq (s := (Finset.univ : Finset (Fin 3)))
    (f := fun i => ‖a i‖ * ‖b i‖)
  simp only [mul_pow, Finset.card_univ, Fintype.card_fin, Nat.cast_ofNat] at h3
  exact h2.trans h3

open scoped ContDiff

/-! ### smooth periodic functions -/

/-- a continuous periodic function is bounded -/
theorem uf_bounded {E : Type} [NormedAddCommGroup E] (f : Point → E) (hc : Continuous f)
    (hp : Dimer3D.Periodic f) : ∃ C : ℝ, 0 ≤ C ∧ ∀ x, ‖f x‖ ≤ C := by
  obtain ⟨C, hC⟩ := (isCompact_Icc : IsCompact (Set.Icc (0 : Point) 1)).exists_bound_of_continuousOn
    hc.continuousOn
  refine ⟨max C 0, le_max_right _ _, fun x => ?_⟩
  have h := fo_periodic_int f hp (fun i => Int.fract (x i)) (fun i => ⌊x i⌋)
  have hx : (fun i => Int.fract (x i) + ((⌊x i⌋ : ℤ) : ℝ)) = x :=
    funext fun i => Int.fract_add_floor (x i)
  rw [hx] at h
  rw [h]
  exact (hC _ ⟨fun i => Int.fract_nonneg _, fun i => (Int.fract_lt_one _).le⟩).trans
    (le_max_left _ _)

theorem uf_fderiv_periodic {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] (f : Point → E)
    (hp : Dimer3D.Periodic f) : Dimer3D.Periodic (fderiv ℝ f) := by
  intro x i
  have h : (fun y => f (y + Pi.single i 1)) = f := funext fun y => hp y i
  rw [← fderiv_comp_add_right, h]

/-- second differences of a smooth periodic function are quadratically small -/
theorem uf_second {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] (f : Point → E)
    (hf : ContDiff ℝ ∞ f) (hp : Dimer3D.Periodic f) :
    ∃ K : ℝ, 0 ≤ K ∧ ∀ x v : Point, ‖f (x + v + v) - f (x + v) - (f (x + v) - f x)‖ ≤ K * ‖v‖ ^ 2 := by
  have hf1 : ContDiff ℝ ∞ (fderiv ℝ f) := hf.fderiv_right (by simp)
  have hd : Differentiable ℝ f := hf.differentiable (by simp)
  have hd1 : Differentiable ℝ (fderiv ℝ f) := hf1.differentiable (by simp)
  obtain ⟨K, hK0, hK⟩ := uf_bounded (fderiv ℝ (fderiv ℝ f)) (hf1.continuous_fderiv (by simp))
    (uf_fderiv_periodic _ (uf_fderiv_periodic f hp))
  refine ⟨K, hK0, fun x v => ?_⟩
  have h1 : ∀ y : Point, ‖fderiv ℝ f (y + v) - fderiv ℝ f y‖ ≤ K * ‖v‖ := by
    intro y
    have h := convex_univ.norm_image_sub_le_of_norm_fderiv_le (𝕜 := ℝ) (f := fderiv ℝ f) (C := K)
      (fun z _ => hd1 z) (fun z _ => hK z) (Set.mem_univ y) (Set.mem_univ (y + v))
    rwa [add_sub_cancel_left] at h
  have h2 : ∀ y : Point, HasFDerivAt (fun z => f (z + v) - f z) (fderiv ℝ f (y + v) - fderiv ℝ f y) y := by
    intro y
    have h3 : HasFDerivAt (fun z => f (z + v)) (fderiv ℝ f (y + v)) y :=
      (hasFDerivAt_comp_add_right v).2 (hd (y + v)).hasFDerivAt
    exact h3.sub (hd y).hasFDerivAt
  have h := convex_univ.norm_image_sub_le_of_norm_fderiv_le (𝕜 := ℝ)
    (f := fun z => f (z + v) - f z) (C := K * ‖v‖)
    (fun z _ => (h2 z).differentiableAt) (fun z _ => by rw [(h2 z).fderiv]; exact h1 z)
    (Set.mem_univ x) (Set.mem_univ (x + v))
  rw [add_sub_cancel_left] at h
  calc ‖f (x + v + v) - f (x + v) - (f (x + v) - f x)‖ ≤ K * ‖v‖ * ‖v‖ := h
    _ = K * ‖v‖ ^ 2 := by ring

/-! ### lattice translations of positions -/

theorem uf_val_shift {L : ℕ} [NeZero L] (a : ZMod L) (n : ℕ) :
    ∃ m : ℤ, (a.val : ℝ) / L + (n : ℝ) / L = ((a + (n : ZMod L)).val : ℝ) / L + (m : ℝ) := by
  have hL : (L : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne L
  have h : (a + (n : ZMod L)).val = (a.val + n) % L := by
    rw [ZMod.val_add, ZMod.val_natCast, Nat.add_mod_mod]
  have h2 : (((a.val + n) % L : ℕ) : ℝ) + (L : ℝ) * (((a.val + n) / L : ℕ) : ℝ) = (a.val : ℝ) + n := by
    exact_mod_cast Nat.mod_add_div (a.val + n) L
  refine ⟨(((a.val + n) / L : ℕ) : ℤ), ?_⟩
  rw [h, Int.cast_natCast, ← add_div, ← h2, add_div, mul_div_cancel_left₀ _ hL]

/-- a periodic function at a translated lattice position -/
theorem uf_position_shift {E : Type} {L : ℕ} [NeZero L] (f : Point → E) (hp : Dimer3D.Periodic f)
    (x : Site L) (j : Fin 3) :
    f (position (x + unit j)) = f (position x + Pi.single j (1 / (L : ℝ))) := by
  have h : ∀ i, ∃ m : ℤ, (position x + Pi.single j (1 / (L : ℝ)) : Point) i =
      position (x + unit j) i + (m : ℝ) := by
    intro i
    by_cases hij : i = j
    · subst hij
      obtain ⟨m, hm⟩ := uf_val_shift (x i) 1
      refine ⟨m, ?_⟩
      simpa [position, unit] using hm
    · refine ⟨0, ?_⟩
      simp [position, unit, hij]
  choose m hm using h
  have h2 : (position x + Pi.single j (1 / (L : ℝ)) : Point) =
      fun i => position (x + unit j) i + (m i : ℝ) := funext hm
  rw [h2, fo_periodic_int f hp]

/-- second differences on the lattice -/
theorem uf_second_lattice (g : Point → Point) (hg : ContDiff ℝ ∞ g) (hp : Dimer3D.Periodic g) :
    ∃ K : ℝ, 0 ≤ K ∧ ∀ (L : ℕ) [NeZero L] (x : Site L) (i j : Fin 3),
      |g (position (x + unit j + unit j)) i - g (position (x + unit j)) i -
        (g (position (x + unit j)) i - g (position x) i)| ≤ K / (L : ℝ) ^ 2 := by
  obtain ⟨K, hK0, hK⟩ := uf_second g hg hp
  refine ⟨K, hK0, fun L _ x i j => ?_⟩
  set v : Point := Pi.single j (1 / (L : ℝ)) with hv
  have h1 : g (position (x + unit j)) = g (position x + v) := uf_position_shift g hp x j
  have hp' : Dimer3D.Periodic (fun y => g (y + v)) := by
    intro y l
    show g (y + Pi.single l 1 + v) = g (y + v)
    rw [add_right_comm]
    exact hp _ _
  have h2 : g (position (x + unit j + unit j)) = g (position x + v + v) := by
    rw [uf_position_shift g hp (x + unit j) j]
    exact uf_position_shift (fun y => g (y + v)) hp' x j
  have h3 := hK (position x) v
  have h4 : ‖v‖ = 1 / (L : ℝ) := by
    rw [hv, Pi.norm_single, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  rw [h4, ← h1, ← h2] at h3
  have h5 := norm_le_pi_norm (g (position (x + unit j + unit j)) - g (position (x + unit j)) -
    (g (position (x + unit j)) - g (position x))) i
  rw [Real.norm_eq_abs] at h5
  calc _ ≤ _ := h5
    _ ≤ K * (1 / (L : ℝ)) ^ 2 := h3
    _ = K / (L : ℝ) ^ 2 := by ring

/-! ### fields of norm zero -/

theorem uf_zero (g : Point → Point) (hgc : Continuous g) (h : normSq g = 0) (x : Point)
    (hx : x ∈ cell) (i : Fin 3) : g x i = 0 := by
  have hc : Continuous fun x : Point => ∑ i, g x i ^ 2 := by fun_prop
  have h1 := (MeasureTheory.setIntegral_eq_zero_iff_of_nonneg_ae
    (Filter.Eventually.of_forall fun x => Finset.sum_nonneg fun i _ => sq_nonneg _)
    (hc.continuousOn.integrableOn_compact isCompact_Icc)).1 h
  have hcl : Set.Icc (0 : Point) 1 ⊆ closure (interior (Set.Icc (0 : Point) 1)) := by
    have h2 : (interior (Set.Icc (0 : Point) 1)).Nonempty := by
      refine ⟨fun _ => 1 / 2, ?_⟩
      rw [← Set.pi_univ_Icc, interior_pi_set Set.finite_univ]
      intro i _
      show (1 / 2 : ℝ) ∈ interior (Set.Icc (0 : ℝ) 1)
      rw [interior_Icc]
      constructor <;> norm_num
    rw [(convex_Icc (𝕜 := ℝ) (0 : Point) 1).closure_interior_eq_closure_of_nonempty_interior h2]
    exact subset_closure
  have h2 : Set.EqOn (fun x : Point => ∑ i, g x i ^ 2) 0 cell :=
    MeasureTheory.Measure.eqOn_of_ae_eq h1 hc.continuousOn continuousOn_const hcl
  have h3 : ∑ i, g x i ^ 2 = 0 := h2 hx
  have h4 := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => sq_nonneg _).1 h3 i (Finset.mem_univ i)
  exact pow_eq_zero_iff two_ne_zero |>.1 h4

theorem uf_position_cell {L : ℕ} [NeZero L] (x : Site L) : position x ∈ cell := by
  have h := ((fo_mem_pts _).1 (fo_position_mem x)).1
  exact ⟨fun i => (h i).1, fun i => (h i).2.le⟩

/-! ### sums over covers -/

/-- momenta with nonnegative cosines -/
def uf_good {L : ℕ} (k : Site L) : Prop :=
  ∀ j, 0 ≤ Real.cos (2 * Real.pi * ((k j).val : ℝ) / L)

theorem uf_mode {L : ℕ} [NeZero L] (hE : Even L) (k : Site L) (i : Fin 3) :
    ∑ M ∈ cov L, ‖Bh M k i‖ ^ 2 ≤
      (4 * (L : ℝ) ^ 3 + if uf_good k then 0 else (L : ℝ) ^ 6) * Zc L := by
  by_cases hk : uf_good k
  · rw [ite_eq_left hk, add_zero]
    exact spec_upper hE k i hk
  · rw [ite_eq_right hk]
    have h1 : ∑ M ∈ cov L, ‖Bh M k i‖ ^ 2 ≤ ∑ _M ∈ cov L, (L : ℝ) ^ 6 := by
      refine Finset.sum_le_sum fun M _ => ?_
      calc ‖Bh M k i‖ ^ 2 ≤ ((L : ℝ) ^ 3) ^ 2 :=
            pow_le_pow_left₀ (norm_nonneg _) (uf_Bh_le M k i) 2
        _ = (L : ℝ) ^ 6 := by ring
    have h2 : ∑ _M ∈ cov L, (L : ℝ) ^ 6 = (L : ℝ) ^ 6 * Zc L := by
      rw [Finset.sum_const, nsmul_eq_mul, mul_comm]
      rfl
    have h3 : 0 ≤ Zc L := by
      unfold Zc
      positivity
    have h4 : 0 ≤ 4 * (L : ℝ) ^ 3 * Zc L := by positivity
    rw [h2] at h1
    linarith

/-- the variance through the lattice Fourier coefficients of the test field -/
theorem uf_var {L : ℕ} [NeZero L] (hE : Even L) (g : Point → Point) :
    variance L Ensemble.uniform g ≤ 12 * ∑ i, ∑ k : Site L, ‖gh L g k i‖ ^ 2 +
      3 * (L : ℝ) ^ 3 * ∑ i, ∑ k : Site L, (if uf_good k then 0 else ‖gh L g k i‖ ^ 2) := by
  have hLpos : (0 : ℝ) < (L : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  have hZ : 0 < Zc L := lt_of_lt_of_le one_pos (one_le_Zc hE)
  have hsm : ∀ M : Finset (Edge L), smeared g M ^ 2 =
      ‖∑ k : Site L, ∑ i, gh L g k i * Bh M k i‖ ^ 2 / (L : ℝ) ^ 3 := by
    intro M
    rw [fi_inversion]
    unfold smeared
    rw [div_pow, Real.sq_sqrt (by positivity), Complex.norm_real, Real.norm_eq_abs, sq_abs]
  have hvar : variance L Ensemble.uniform g =
      (∑ M ∈ cov L, ‖∑ k : Site L, ∑ i, gh L g k i * Bh M k i‖ ^ 2) / (L : ℝ) ^ 3 / Zc L := by
    unfold variance mean
    simp_rw [hsm]
    rw [← Finset.sum_div]
    rfl
  rw [hvar, sum_cov_orth hE, div_div, div_le_iff₀ (by positivity)]
  have hmode : ∀ k : Site L, ∑ M ∈ cov L, ‖∑ i, gh L g k i * Bh M k i‖ ^ 2 ≤
      ∑ i, (12 * ‖gh L g k i‖ ^ 2 + 3 * (L : ℝ) ^ 3 *
        (if uf_good k then 0 else ‖gh L g k i‖ ^ 2)) * ((L : ℝ) ^ 3 * Zc L) := by
    intro k
    calc ∑ M ∈ cov L, ‖∑ i, gh L g k i * Bh M k i‖ ^ 2
        ≤ ∑ M ∈ cov L, 3 * ∑ i, ‖gh L g k i‖ ^ 2 * ‖Bh M k i‖ ^ 2 :=
          Finset.sum_le_sum fun M _ => uf_cs _ _
      _ = ∑ i, 3 * ‖gh L g k i‖ ^ 2 * ∑ M ∈ cov L, ‖Bh M k i‖ ^ 2 := by
          rw [← Finset.mul_sum, Finset.sum_comm, Finset.mul_sum]
          refine Finset.sum_congr rfl fun i _ => ?_
          rw [← Finset.mul_sum, mul_assoc]
      _ ≤ ∑ i, 3 * ‖gh L g k i‖ ^ 2 *
            ((4 * (L : ℝ) ^ 3 + if uf_good k then 0 else (L : ℝ) ^ 6) * Zc L) :=
          Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (uf_mode hE k i) (by positivity)
      _ = _ := by
          refine Finset.sum_congr rfl fun i _ => ?_
          split_ifs <;> ring
  refine (Finset.sum_le_sum fun k _ => hmode k).trans (le_of_eq ?_)
  rw [Finset.sum_comm]
  simp only [← Finset.sum_mul, Finset.sum_add_distrib, ← Finset.mul_sum]

/-- Parseval's identity for the test field -/
theorem uf_total {L : ℕ} [NeZero L] (g : Point → Point) :
    ∑ i, ∑ k : Site L, ‖gh L g k i‖ ^ 2 =
      (∑ x : Site L, ∑ i, g (position x) i ^ 2) / (L : ℝ) ^ 3 := by
  have h1 : ∀ i : Fin 3, ∑ k : Site L, ‖gh L g k i‖ ^ 2 =
      (∑ x : Site L, g (position x) i ^ 2) / (L : ℝ) ^ 3 := by
    intro i
    simp only [uf_gh, uf_parseval, Complex.norm_real, Real.norm_eq_abs, sq_abs]
  simp only [h1]
  rw [← Finset.sum_div, Finset.sum_comm]

/-- momenta with a negative cosine carry little weight of a field with small second differences -/
theorem uf_bad {L : ℕ} [NeZero L] (g : Point → Point) (K : ℝ)
    (hK : ∀ (x : Site L) (i j : Fin 3),
      |g (position (x + unit j + unit j)) i - g (position (x + unit j)) i -
        (g (position (x + unit j)) i - g (position x) i)| ≤ K / (L : ℝ) ^ 2) :
    ∑ i, ∑ k : Site L, (if uf_good k then 0 else ‖gh L g k i‖ ^ 2) ≤ 9 * K ^ 2 / (L : ℝ) ^ 4 := by
  have hL : (0 : ℝ) < (L : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
  have h1 : ∀ i j : Fin 3, ∑ k : Site L, ‖(1 - (ZMod.stdAddChar (k j) : ℂ)) ^ 2‖ ^ 2 *
      ‖gh L g k i‖ ^ 2 ≤ K ^ 2 / (L : ℝ) ^ 4 := by
    intro i j
    have h2 : ∀ k : Site L, ‖(1 - (ZMod.stdAddChar (k j) : ℂ)) ^ 2‖ ^ 2 * ‖gh L g k i‖ ^ 2 =
        ‖uf_F (fun x : Site L => (g (position (x + unit j + unit j)) i : ℂ) -
          (g (position (x + unit j)) i : ℂ) -
          ((g (position (x + unit j)) i : ℂ) - (g (position x) i : ℂ))) k‖ ^ 2 := by
      intro k
      rw [uf_gh, uf_F_second (fun x : Site L => (g (position x) i : ℂ)) j k, norm_mul, mul_pow]
    simp only [h2]
    rw [uf_parseval, div_le_iff₀ (by positivity)]
    calc _ ≤ ∑ _x : Site L, (K / (L : ℝ) ^ 2) ^ 2 := by
          refine Finset.sum_le_sum fun x _ => pow_le_pow_left₀ (norm_nonneg _) ?_ 2
          have h3 := hK x i j
          rw [← Real.norm_eq_abs, ← Complex.norm_real] at h3
          push_cast at h3
          exact h3
      _ = (L : ℝ) ^ 3 * (K / (L : ℝ) ^ 2) ^ 2 := by simp [ZMod.card]
      _ = K ^ 2 / (L : ℝ) ^ 4 * (L : ℝ) ^ 3 := by ring
  have h2 : ∀ (i : Fin 3) (k : Site L), (if uf_good k then 0 else ‖gh L g k i‖ ^ 2) ≤
      ∑ j, ‖(1 - (ZMod.stdAddChar (k j) : ℂ)) ^ 2‖ ^ 2 * ‖gh L g k i‖ ^ 2 := by
    intro i k
    split_ifs with hk
    · positivity
    · obtain ⟨j, hj⟩ := not_forall.1 hk
      have h3 := uf_symbol (k j) (not_le.1 hj)
      have h4 : ‖gh L g k i‖ ^ 2 ≤
          ‖(1 - (ZMod.stdAddChar (k j) : ℂ)) ^ 2‖ ^ 2 * ‖gh L g k i‖ ^ 2 :=
        le_mul_of_one_le_left (by positivity) h3
      exact h4.trans (Finset.single_le_sum
        (f := fun j => ‖(1 - (ZMod.stdAddChar (k j) : ℂ)) ^ 2‖ ^ 2 * ‖gh L g k i‖ ^ 2)
        (fun j _ => by positivity) (Finset.mem_univ j))
  calc ∑ i, ∑ k : Site L, (if uf_good k then 0 else ‖gh L g k i‖ ^ 2)
      ≤ ∑ i : Fin 3, ∑ k : Site L, ∑ j : Fin 3,
          ‖(1 - (ZMod.stdAddChar (k j) : ℂ)) ^ 2‖ ^ 2 * ‖gh L g k i‖ ^ 2 :=
        Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun k _ => h2 i k
    _ = ∑ i : Fin 3, ∑ j : Fin 3, ∑ k : Site L,
          ‖(1 - (ZMod.stdAddChar (k j) : ℂ)) ^ 2‖ ^ 2 * ‖gh L g k i‖ ^ 2 :=
        Finset.sum_congr rfl fun i _ => Finset.sum_comm
    _ ≤ ∑ _i : Fin 3, ∑ _j : Fin 3, K ^ 2 / (L : ℝ) ^ 4 :=
        Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => h1 i j
    _ = 9 * K ^ 2 / (L : ℝ) ^ 4 := by
        simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
        push_cast
        ring

/-- the variance of transverse fields is bounded above uniformly in the volume -/
theorem upper_uniform : Dimer3D.UpperBound Dimer3D.Ensemble.uniform := by
  refine ⟨25, by norm_num, fun g hg => ?_⟩
  have hgc : Continuous g := hg.smooth.continuous
  have hc : Continuous fun x : Point => ∑ i, g x i ^ 2 := by fun_prop
  have hN : 0 ≤ normSq g :=
    MeasureTheory.integral_nonneg fun x => Finset.sum_nonneg fun i _ => sq_nonneg _
  rcases hN.eq_or_lt with hN0 | hNpos
  · -- the field vanishes on the unit cell
    refine ⟨0, fun L _ _ _ => ?_⟩
    have hs : ∀ M : Finset (Edge L), smeared g M = 0 := by
      intro M
      unfold smeared
      have h : ∑ x : Site L, ∑ i, field M x i * g (position x) i = 0 := by
        refine Finset.sum_eq_zero fun x _ => Finset.sum_eq_zero fun i _ => ?_
        rw [uf_zero g hgc hN0.symm (position x) (uf_position_cell x) i, mul_zero]
      rw [h, zero_div]
    have hv : variance L Ensemble.uniform g = 0 := by
      unfold variance mean
      simp [hs]
    rw [hv, ← hN0, mul_zero]
  · obtain ⟨K, -, hK⟩ := uf_second_lattice g hg.smooth hg.periodic
    have h0 : (∫ x in cell, ∑ i, g x i ^ 2) < 2 * normSq g := by
      show normSq g < 2 * normSq g
      linarith
    obtain ⟨n0, hn0⟩ := Filter.eventually_atTop.1
      ((fo_riemann_real (fun x => ∑ i, g x i ^ 2) hc).eventually (gt_mem_nhds h0))
    obtain ⟨n1, hn1⟩ := exists_nat_ge (27 * K ^ 2 / normSq g)
    refine ⟨max (n0 + 1) n1, fun L _ hE hL => ?_⟩
    have hL0 : n0 + 1 ≤ L := (le_max_left _ _).trans hL
    have hL1 : n1 ≤ L := (le_max_right _ _).trans hL
    have hLpos : (0 : ℝ) < (L : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne L)
    have h2 : ∑ i, ∑ k : Site L, ‖gh L g k i‖ ^ 2 ≤ 2 * normSq g := by
      rw [uf_total]
      obtain ⟨n, rfl⟩ : ∃ n, L = n + 1 := ⟨L - 1, by omega⟩
      exact (hn0 n (by omega)).le
    have h3 : 3 * (L : ℝ) ^ 3 * ∑ i, ∑ k : Site L,
        (if uf_good k then 0 else ‖gh L g k i‖ ^ 2) ≤ normSq g := by
      have h4 : 27 * K ^ 2 ≤ normSq g * L := by
        have h5 : 27 * K ^ 2 / normSq g ≤ (L : ℝ) := hn1.trans (by exact_mod_cast hL1)
        rw [div_le_iff₀ hNpos] at h5
        linarith
      calc _ ≤ 3 * (L : ℝ) ^ 3 * (9 * K ^ 2 / (L : ℝ) ^ 4) :=
            mul_le_mul_of_nonneg_left (uf_bad g K (hK L)) (by positivity)
        _ = 27 * K ^ 2 / L := by
            field_simp
            ring
        _ ≤ normSq g := by
            rw [div_le_iff₀ hLpos]
            exact h4
    have h5 := uf_var hE g
    linarith

end D3

end

theorem dimer3d_order_one : Dimer3D.OrderOne Dimer3D.Ensemble.uniform := ⟨D3.upper_uniform, D3.lower_uniform⟩
