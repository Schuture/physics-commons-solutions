import Overlap
open Matrix
open scoped Matrix
/- (U22) from the determinant overlap. Parameter d is the multiplicity
   and a = 1/d. The variables X,C,K are rectangular and H,P are square. -/
namespace Trial
noncomputable section
set_option maxHeartbeats 3000000
set_option maxRecDepth 5000
variable {R n m : Type*} [CommRing R] [Fintype n] [Fintype m]
variable [DecidableEq n]

/-- Matrix between the two graph states after normalizing their overlap. -/
def transition (a z : R) (H : Matrix n n R) (P : Matrix m m R)
    (X C : Matrix m n R) (K : Matrix n m R) : Matrix n n R :=
  (1-a • (K*X)) * (H + z • (Cᵀ*X)) - z • (K*(C+z • (P*X)))

lemma transition_parts (a z : R) (hz : z*z = -a) (H : Matrix n n R)
    (P : Matrix m m R) (X C : Matrix m n R) (K : Matrix n m R) :
    transition a z H P X C K =
      H + a • (K*(P*X-X*H)) +
      z • (Cᵀ*X-K*C-a • (K*(X*Cᵀ*X))) := by
  simp only [transition, Matrix.sub_mul, Matrix.mul_add, Matrix.mul_sub, one_mul,
    smul_mul_assoc, Matrix.mul_smul, Matrix.smul_mul, mul_smul_comm, smul_add, smul_sub, smul_smul, hz, neg_smul, Matrix.mul_assoc,
    mul_comm z a]
  abel

def pairEnergy (d : ℕ) (H B : Matrix n n R) : R :=
  2 * (overlap d B).coeff 2 + d * trace (H*H)

lemma even_pair (a z : R) (d : ℕ) (hz : z*z = -a) (ha : (d : R)*a=1)
    (H L W : Matrix n n R) (hH : trace H = 0) :
    pairEnergy d H (H+a • L+z • W) + pairEnergy d H (H+a • L+-z • W) =
    2 * ((trace L)^2 - d*(trace W)^2 - 2*trace (H*L) - a*trace (L*L)
      + trace (W*W)) := by
  -- The cross terms in the two signs cancel.
  let f : R → R := fun u => pairEnergy d H (H+a • L+u • W)
  have ef (u : R) :
      f u = (trace L + d*u*trace W)^2 - 2*trace (H*L) - a*trace (L*L)
            - d*u^2*trace (W*W)
            - d*u*(trace (H*W)+trace (W*H)+a*trace (L*W)+a*trace (W*L)) := by
    simp only [f, pairEnergy, overlap_two, Matrix.add_mul, Matrix.mul_add, smul_mul_assoc,
      mul_smul_comm, trace_add, trace_smul, smul_eq_mul, hH, trace_mul_comm L H]
    linear_combination
      ((d:R)*a*(trace L)^2 + (trace L)^2 + 2*d*u*trace L*trace W -
        2*trace (H*L)-a*trace (L*L)) * ha
  change f z + f (-z) = _
  rw [ef, ef]
  linear_combination
    2*((d:R)^2*(trace W)^2-d*trace (W*W))*hz -
      2*((d:R)*(trace W)^2-trace (W*W))*ha


lemma trace_three (G E F : Matrix n n R) (a : R) :
    trace ((G-E-a • F)*(G-E-a • F)) =
      trace (G*G)+trace (E*E)+a^2*trace (F*F)
      -2*trace (G*E)-2*a*trace (G*F)+2*a*trace (E*F) := by
  simp only [Matrix.sub_mul, Matrix.mul_sub, smul_mul_assoc, mul_smul_comm, trace_sub,
    trace_smul, smul_eq_mul, trace_mul_comm F G, trace_mul_comm F E, trace_mul_comm E G]
  ring

lemma trace_part (H : Matrix n n R) (P : Matrix m m R)
    (X C : Matrix m n R) (K : Matrix n m R) (a : R) :
    -2*trace (H*(K*(P*X-X*H))) +
      trace ((Cᵀ*X-K*C-a • (K*(X*Cᵀ*X)))*(Cᵀ*X-K*C-a • (K*(X*Cᵀ*X)))) =
    trace (Cᵀ*(X*Cᵀ*X)) + trace (K*C*K*C) +
    2*trace (K*(X*H*H-C*Cᵀ*X-P*X*H)) - 2*a*trace (K*(X*Cᵀ*X*Cᵀ*X))
    + 2*a*trace (K*C*K*(X*Cᵀ*X)) + a^2*trace (K*(X*Cᵀ*X)*K*(X*Cᵀ*X)) := by
  rw [trace_three, trace_mul_comm H, trace_mul_comm (Cᵀ*X) (K*C),
    trace_mul_comm (Cᵀ*X) (K*(X*Cᵀ*X))]
  simp only [Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_assoc, trace_sub]
  ring


def graphPolynomial (d : ℕ) (a : R) (H : Matrix n n R) (P : Matrix m m R)
    (X C : Matrix m n R) (K : Matrix n m R) : R :=
  let M := P*X-X*H
  let F := X*Cᵀ*X
  let ell := fun V => trace (K*V)
  let x := trace (Cᵀ*X);
  -(d : R)*(x-ell C)^2 + trace (K*C*K*C)
  + trace (Cᵀ*F) + 2*(x-ell C)*ell F - a*(ell F)^2
  + 2*ell (X*H*H-C*Cᵀ*X-P*X*H) - 2*a*ell (X*Cᵀ*X*Cᵀ*X)
  + 2*a*trace (K*C*K*F) + a^2*trace (K*F*K*F)
  + (ell M)^2 - a*trace (K*M*K*M)

/-- Ring square plus every term of (U22) for an active multiplier.
    For an inactive multiplier set x=0 and retain the ring square.
    d=2, a=1/2 gives (U22), d=1, a=1 gives (S7). -/
theorem transition_even (a z : R) (d : ℕ) (hz : z*z = -a) (ha : (d : R)*a=1)
    (H : Matrix n n R) (hH : trace H = 0) (P : Matrix m m R)
    (X C : Matrix m n R) (K : Matrix n m R) :
    pairEnergy d H (transition a z H P X C K) +
    pairEnergy d H (transition a (-z) H P X C K) =
    2 * graphPolynomial d a H P X C K := by
  have hn : (-z)*(-z) = -a := by rw [neg_mul_neg, hz]
  rw [transition_parts a z hz, transition_parts a (-z) hn, even_pair a z d hz ha _ _ _ hH]
  have h := trace_part H P X C K a
  simp only [graphPolynomial, trace_sub, trace_smul, smul_eq_mul,
    Matrix.mul_assoc] at h ⊢
  linear_combination 2*h +
    2*(2*(trace (Cᵀ*X) - trace (K*C))*trace (K*(X*(Cᵀ*X))) -
      a*(trace (K*(X*(Cᵀ*X))))^2)*ha

#print axioms Trial.transition_even
end
end Trial

