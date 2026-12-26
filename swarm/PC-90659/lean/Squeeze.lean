import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Symmetric
import Mathlib.Tactic
open Matrix
open scoped Matrix
/- The squeeze identities (U3), (U4), (U6), (U21). Inverse matrices are
   parameters with their defining two-sided relations. -/
namespace Trial
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 5000
variable {n : Type*} [Fintype n] [DecidableEq n]
abbrev Sq (n : Type*) := Matrix n n ℝ

def squeeze (S V : Sq n) := (S-1)*V
def anomalous (S I : Sq n) := (1/4 : ℝ) • (S-I)
def normal (S I : Sq n) := (1/4 : ℝ) • (S+I-2)
def weight (I : Sq n) := (1/2 : ℝ) • (1-I)
def J (n : Type*) : Sq n := Matrix.of fun _ _ => 1
def rowWeight (I : Sq n) (i : n) := ∑ j, (weight I) i j

lemma left_right (S V : Sq n) (h : (S+1)*V=1) (hv : V*(S+1)=1) :
    (1-squeeze S V)*S = 1+squeeze S V ∧
    S*(1-squeeze S V) = 1+squeeze S V := by
  have h₁ : S*V = 1-V := by
    rw [add_mul, one_mul] at h
    exact eq_sub_of_add_eq h
  have h₂ : V*S = 1-V := by
    rw [mul_add, mul_one] at hv
    exact eq_sub_of_add_eq hv
  unfold squeeze
  rw [sub_mul S, one_mul, h₁]
  constructor
  · suffices hp : 1-(1-V-V) = V+V by rw [hp, add_mul, h₂]; abel
    abel
  · suffices hp : 1-(1-V-V) = V+V by rw [hp, mul_add, h₁]; abel
    abel

theorem riccati (D S V P : Sq n) (v : ℝ) (h : (S+1)*V=1) (hv : V*(S+1)=1)
    (hD : S*D*S = D + (4*v) • P) :
    D*squeeze S V + squeeze S V*D =
      (2*v) • ((1-squeeze S V)*P*(1-squeeze S V)) := by
  let T := squeeze S V
  obtain ⟨h₁,h₂⟩ := left_right S V h hv
  have h₃ : (1+T)*D*(1+T) = (1-T)*D*(1-T) + (4*v) • ((1-T)*P*(1-T)) := by
    dsimp only [T]
    conv_lhs => lhs; lhs; rw [← h₁]
    conv_lhs => rhs; rw [← h₂]
    rw [Matrix.mul_assoc _ S D, ← Matrix.mul_assoc _ S _, Matrix.mul_assoc _ (S*D) S, hD,
      Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul]
  change D*T+T*D = _
  have h₄ : (1+T)*D*(1+T)-(1-T)*D*(1-T) = (D*T+T*D)+(D*T+T*D) := by
    noncomm_ring
  rw [h₃, add_sub_cancel_left] at h₄
  ext i j
  have he := congrArg (fun M : Sq n => M i j) h₄
  change (D*T+T*D) i j = ((2*v) • ((1-T)*P*(1-T))) i j
  simp only [Matrix.smul_apply, smul_eq_mul, Matrix.add_apply] at he ⊢
  linarith

theorem scalar_trace (D S V P : Sq n) (v : ℝ) (h : (S+1)*V=1) (hv : V*(S+1)=1)
    (hD : S*D*S = D + (4*v) • P) :
    trace (D*(S-1)) = 2*v * trace (P*(1-squeeze S V)) := by
  let T := squeeze S V
  obtain ⟨h₁,h₂⟩ := left_right S V h hv
  have h₃ : (1-T)*(S*S-1) = (S-1)+(S-1) := by
    calc (1-T)*(S*S-1)
      _ = ((1-T)*(S+1))*(S-1) := by noncomm_ring
      _ = (S-1)+(S-1) := by
        rw [mul_add, mul_one, h₁, show (1+T)+(1-T)=1+1 by abel, add_mul, one_mul]
  have h₄ := congrArg (fun M : Sq n => trace (M*(1-T))) hD
  rw [add_mul, Matrix.smul_mul, trace_add, trace_smul, smul_eq_mul,
    Matrix.mul_assoc S D S, Matrix.mul_assoc, trace_mul_comm S, Matrix.mul_assoc,
    Matrix.mul_assoc] at h₄
  have h₅ := congrArg (fun M : Sq n => trace (D*M)) h₃
  rw [Matrix.mul_sub, mul_one, Matrix.mul_sub, trace_sub, Matrix.mul_add, trace_add] at h₅
  rw [← Matrix.mul_assoc S, h₂, ← h₁, Matrix.mul_assoc] at h₄
  change trace (D*(S-1)) = 2*v*trace (P*(1-T))
  linarith


theorem covariance (S V I : Sq n) (h : (S+1)*V=1) (hv : V*(S+1)=1) (hi : I*S=1) :
    anomalous S I * (1-squeeze S V*squeeze S V) = squeeze S V ∧
    normal S I * (1-squeeze S V*squeeze S V) = squeeze S V*squeeze S V ∧
    anomalous S I - normal S I = weight I := by
  let T := squeeze S V
  have hh := (left_right S V h hv).2
  have h₁ : S*(1-T*T) = (1+T)*(1+T) := by
    rw [show 1-T*T = (1-T)*(1+T) by noncomm_ring, ← Matrix.mul_assoc, hh]
  have h₂ : I*(1-T*T) = (1-T)*(1-T) := by
    rw [show 1-T*T = (1+T)*(1-T) by noncomm_ring, ← Matrix.mul_assoc,
      ← hh, ← Matrix.mul_assoc, hi, one_mul]
  have h₃ : (S-I)*(1-T*T)=T+T+T+T := by
    rw [sub_mul, h₁, h₂]
    noncomm_ring
  have h₄ : (S+I-2)*(1-T*T)=T*T+T*T+T*T+T*T := by
    rw [sub_mul, add_mul, h₁, h₂]
    noncomm_ring
  refine ⟨?_,?_,?_⟩
  · rw [anomalous, Matrix.smul_mul, h₃]
    ext i j
    change _ = T i j
    simp only [Matrix.smul_apply, Matrix.add_apply, smul_eq_mul]
    ring
  · rw [normal, Matrix.smul_mul, h₄]
    ext i j
    change _ = (T*T) i j
    simp only [Matrix.smul_apply, Matrix.add_apply, smul_eq_mul]
    ring
  · rw [anomalous, normal, weight, show (2 : Sq n) = 1+1 by norm_num]
    ext i j
    simp only [Matrix.smul_apply, Matrix.add_apply, Matrix.sub_apply, smul_eq_mul]
    ring

theorem anomalous_eq (D S I P : Sq n) (v : ℝ) (hi : I*S=1) (hi' : S*I=1)
    (hD : S*D*S = D + (4*v) • P) :
    D*anomalous S I + anomalous S I*D = v • (P*I+I*P) := by
  have h₁ := congrArg (fun M : Sq n => M*I) hD
  have h₂ := congrArg (fun M : Sq n => I*M) hD
  rw [Matrix.mul_assoc (S*D), hi', mul_one, add_mul, Matrix.smul_mul] at h₁
  rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, hi, one_mul, mul_add, Matrix.mul_smul] at h₂
  rw [anomalous, Matrix.mul_smul, Matrix.smul_mul, mul_sub, sub_mul, h₂, h₁]
  ext i j
  simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  ring

lemma weight_sum (I : Sq n) (i : n) :
    ∑ j, I i j = 1 - 2*rowWeight I i := by
  simp only [rowWeight, weight, Matrix.smul_apply, Matrix.sub_apply, smul_eq_mul,
    ← Finset.mul_sum, Finset.sum_sub_distrib, Matrix.one_apply]
  simp

/-- Entry form of (U6) including all factors and with the denominator cleared. -/
theorem anomalous_entry (D : n → ℝ) (S I : Sq n) (v : ℝ) (hi : I*S=1) (hi' : S*I=1)
    (hs : I.IsSymm) (hD : S*diagonal D*S = diagonal D + (4*v) • J n) (i j : n) :
    (D i+D j) * anomalous S I i j = 2*v*(1-rowWeight I i-rowWeight I j) := by
  have h := congrArg (fun M : Sq n => M i j) (anomalous_eq _ _ _ _ v hi hi' hD)
  simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.diagonal_mul, Matrix.mul_diagonal] at h
  have h₁ : (J n * I) i j = ∑ k, I j k := by
    simp only [Matrix.mul_apply, J, Matrix.of_apply, one_mul]
    exact Finset.sum_congr rfl fun k _ => hs.apply j k
  have h₂ : (I * J n) i j = ∑ k, I i k := by
    simp only [Matrix.mul_apply, J, Matrix.of_apply, mul_one]
  rw [h₁, h₂, weight_sum, weight_sum] at h
  linarith

#print axioms Trial.riccati
#print axioms Trial.scalar_trace
#print axioms Trial.covariance
#print axioms Trial.anomalous_entry
end
end Trial

