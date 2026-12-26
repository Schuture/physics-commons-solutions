import Mathlib.Tactic
import Mathlib.Basic.Real.Basic

/- Scale arithmetic in W6. Variables x,d,e,f,... in this file are exponents of
   g in (0,1). Thus a smaller d denotes a larger band. No asymptotics or
   operator estimates are assumed in the arithmetic statements below. -/
namespace Pressure.Minority
noncomputable section
set_option maxHeartbeats 2000000
def floor (x : ℝ) := 3/2 - x/2
def shell (x d : ℝ) := min x (d/2)
def mass (x d : ℝ) := d - shell x d

theorem monotonicity {x d e : ℝ} (hx : x ∈ Set.Icc (0 : ℝ) (3/5))
    (h : e ≤ d) (he : 0 ≤ e) :
    e/2 ≤ mass x e ∧ mass x e ≤ mass x d ∧ mass x d ≤ d ∧
    e - x ≤ mass x e ∧ shell x e ≤ shell x d ∧
    d + shell x d + mass x e ≥ d + e := by
  obtain ⟨_,_⟩ := hx
  unfold mass shell
  simp only [min_def] <;> split_ifs <;> constructor <;>
    repeat' first | constructor | linarith

theorem floor_identity {x : ℝ} (h : x ∈ Set.Icc (0 : ℝ) (3/5)) :
    2 * x ≤ floor x ∧ 2 * floor x + x = 3 ∧
    mass x (floor x) = floor x - x ∧ 6/5 ≤ floor x ∧ floor x ≤ 3/2 := by
  obtain ⟨_,_⟩ := h
  unfold mass shell floor
  rw [min_eq_left (by linarith : x ≤ (3 / 2 - x / 2) / 2)]
  constructor <;> repeat' first | constructor | linarith

/-- Squared exponent from (P10) for low endpoints. Internal r is the
    sum of internal exponents of mᵢ/aᵢ. An internal band is no smaller
    than the smaller endpoint band. -/
def wick (x d f n r : ℝ) :=
  n + mass x d + mass x f + r - max (d + mass x d) (f + mass x f)

theorem wick_losses {x d f n r : ℝ} (hx : x ∈ Set.Icc (0 : ℝ) (3/5))
    (hd : d ∈ Set.Icc (0 : ℝ) (floor x)) (hf : f ∈ Set.Icc (0 : ℝ) (floor x)) :
    n + r - floor x ≤ wick x d f n r ∧
    (n = 2 → -x ≤ r → 1/10 ≤ wick x d f n r / 2) ∧
    (n = 3 → -2*x ≤ r → 3/10 ≤ wick x d f n r / 2) := by
  obtain ⟨hd1,hd2⟩ := hd
  obtain ⟨hf1,hf2⟩ := hf
  have gd := (monotonicity hx le_rfl hd1).1
  have gf := (monotonicity hx le_rfl hf1).1
  have bound : n + r - floor x ≤ wick x d f n r := by
    unfold wick
    rcases le_total (d + mass x d) (f + mass x f) with h|h
    · rw [max_eq_right h]; linarith
    · rw [max_eq_left h]; linarith
  refine ⟨bound, ?_, ?_⟩ <;> intro hn hr <;>
    obtain ⟨_,_⟩ := hx <;> unfold floor at * <;> linarith

/-- The cost of a Wick pair and the two-triangular estimate for one
    intervening low soft edge, before adding the exponent of τ. -/
theorem triangular {x d e u f : ℝ} (hx : x ∈ Set.Icc (0 : ℝ) (3/5))
    (hd : d ∈ Set.Icc (0 : ℝ) (floor x)) (hf : f ∈ Set.Icc (0 : ℝ) (floor x))
    (he : 0 ≤ e) (hu : 0 ≤ u) :
    1/10 ≤ 1 + (mass x e + mass x f - e - d)/2 ∧
    -max d f / 2 + 1/10 ≤ 1 + (mass x e + mass x u - d - f - max e u)/2 := by
  obtain ⟨hd1,hd2⟩ := hd
  obtain ⟨hf1,hf2⟩ := hf
  obtain ⟨h1,_,_,h2,_⟩ := monotonicity hx (le_refl e) he
  obtain ⟨h3,_,_,h4,_⟩ := monotonicity hx (le_refl u) hu
  have gf := (monotonicity hx le_rfl hf1).1
  obtain ⟨_,_⟩ := hx
  unfold floor at *
  simp only [max_def]
  split_ifs <;> constructor <;> linarith

/-- Remaining margins in (P13), (P17) and (W21), then the soft
    gains of W6.2 and V5.5. -/
theorem hard_margins {x : ℝ} (h : x ∈ Set.Icc (0 : ℝ) (3/5)) :
    1/5 ≤ (1-x)/2 ∧
    1/10 ≤ 1 - (floor x + x)/2 ∧
    3/10 ≤ 3/2 - x - floor x / 2 ∧
    1/5 ≤ 2 - x - floor x ∧
    1/2 ≤ 2 - x/2 - floor x ∧
    16/100 ≤ 2 - 34/100 - x/2 - floor x ∧
    32/100 ≤ 182/100 - x/2 - floor x ∧
    52/100 ≤ 232/100 - x - floor x := by
  obtain ⟨_,_⟩ := h
  unfold floor
  constructor <;> repeat' first | constructor | linarith

theorem soft_margins {x : ℝ} (h : x ∈ Set.Icc (0 : ℝ) (3/5)) :
    26/100 ≤ 116/100 - (floor x + x)/2 ∧
    12/100 ≤ 132/100 - x - floor x/2 ∧
    505/1000 ≤ 755/1000 + min (1/2) (66/100 - x/2) - floor x/2 ∧
    15/1000 ≤ min (1/2) (66/100 - x/2) - 345/1000 ∧
    1/100 < min (1/2) (66/100 - x/2) - 345/1000 := by
  obtain ⟨_,_⟩ := h
  unfold floor
  simp only [min_def]
  split_ifs <;> constructor <;> repeat' first | constructor | linarith

#print axioms Pressure.Minority.monotonicity
#print axioms Pressure.Minority.floor_identity
#print axioms Pressure.Minority.wick_losses
#print axioms Pressure.Minority.triangular
#print axioms Pressure.Minority.hard_margins
#print axioms Pressure.Minority.soft_margins
end
end Pressure.Minority
