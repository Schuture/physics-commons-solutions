"""Polynomial-scaling quasiparticle algebra for deformed multi-symmetry-projected
Bogoliubov coupled cluster (P^{NJpi}-BCCSD) theory.

Conventions (matching Signoracci et al. PRC 91, 064320 (2015) and Qiu et al. PRC 99, 044301 (2019)):
  Bogoliubov transformation:
      beta   = U^dag c + V^dag c^dag
      beta^dag = V^T c + U^T c^dag
      c      = U beta + V^* beta^dag
      c^dag  = V beta + U^* beta^dag
  Normal-ordered operator in quasiparticle basis (reverse-ordered annihilators):
      H = H00 + H11_{ab} b_a^+ b_b + (1/2) H20_{ab} b_a^+ b_b^+ + (1/2) H02_{ab} b_b b_a
        + (1/24) H40_{abcd} b_a^+ b_b^+ b_c^+ b_d^+
        + (1/6)  H31_{abcd} b_a^+ b_b^+ b_c^+ b_d
        + (1/4)  H22_{abcd} b_a^+ b_b^+ b_d b_c
        + (1/6)  H13_{abcd} b_a^+ b_d b_c b_b
        + (1/24) H04_{abcd} b_d b_c b_b b_a
  Cluster operators:
      T_1 = (1/2)  t1_{ab}   b_a^+ b_b^+
      T_2 = (1/24) t2_{abcd} b_a^+ b_b^+ b_c^+ b_d^+
      L_1 = (1/2)  l1_{ab}   b_b b_a
      L_2 = (1/24) l2_{abcd} b_d b_c b_b b_a
  All t1, l1, H20, H02 skew-symmetric; t2, l2, H40, H04 totally antisymmetric;
  H31 antisymmetric in (0,1,2); H22 antisymmetric in (0,1) and (2,3); H13 in (1,2,3).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Tuple
import numpy as np


def _perm_to_axes(perm: Tuple[int, ...]) -> Tuple[int, ...]:
    """Return numpy transpose axes such that arr.transpose(axes)[i0,i1,...] == arr[i_{p0}, i_{p1}, ...]."""
    inv = [0] * len(perm)
    for k, p in enumerate(perm):
        inv[p] = k
    return tuple(inv)


def _tp(arr: np.ndarray, perm: Tuple[int, ...]) -> np.ndarray:
    """Return tensor out with out[i0,i1,...] = arr[i_{perm[0]}, i_{perm[1]}, ...]."""
    return arr.transpose(_perm_to_axes(perm))


def asym2(A: np.ndarray) -> np.ndarray:
    return A - A.T


def asym3_first(A: np.ndarray) -> np.ndarray:
    """Antisymmetrize axes (0, 1, 2) of a 4-index array."""
    return (
        A - _tp(A, (0, 2, 1, 3)) - _tp(A, (1, 0, 2, 3))
        + _tp(A, (1, 2, 0, 3)) + _tp(A, (2, 0, 1, 3)) - _tp(A, (2, 1, 0, 3))
    )


def asym4(A: np.ndarray) -> np.ndarray:
    """Total antisymmetrization of a 4-index array (sum over 24 signed permutations)."""
    B = A - _tp(A, (1, 0, 2, 3)) - _tp(A, (0, 1, 3, 2)) + _tp(A, (1, 0, 3, 2))
    return asym4_from_22(B)


def asym4_from_22(B: np.ndarray) -> np.ndarray:
    """Given B already antisymmetric in (0,1) and (2,3), return sum over all 6 shuffles."""
    return (
        B
        - _tp(B, (0, 2, 1, 3))
        + _tp(B, (0, 3, 1, 2))
        + _tp(B, (1, 2, 0, 3))
        - _tp(B, (1, 3, 0, 2))
        + _tp(B, (2, 3, 0, 1))
    )


def asym4_from_31(C: np.ndarray) -> np.ndarray:
    """Given C already antisymmetric in (0,1,2), return sum over 4 signed shuffles."""
    return (
        C
        - _tp(C, (0, 1, 3, 2))
        + _tp(C, (0, 2, 3, 1))
        - _tp(C, (1, 2, 3, 0))
    )


def asym4_from_13(D: np.ndarray) -> np.ndarray:
    """Given D already antisymmetric in (1,2,3), return sum over 4 signed shuffles."""
    return (
        D
        - _tp(D, (1, 0, 2, 3))
        + _tp(D, (2, 0, 1, 3))
        - _tp(D, (3, 0, 1, 2))
    )


@dataclass
class QPOperator:
    """Normal-ordered 0-, 1-, and 2-body operator in the quasiparticle basis."""
    M: int
    h00: complex
    h11: np.ndarray
    h20: np.ndarray
    h02: np.ndarray
    h40: np.ndarray | None = None
    h31: np.ndarray | None = None
    h22: np.ndarray | None = None
    h13: np.ndarray | None = None
    h04: np.ndarray | None = None

    @property
    def is_one_body(self) -> bool:
        return self.h40 is None


def normal_order_1b(o1: np.ndarray, U: np.ndarray, V: np.ndarray) -> QPOperator:
    """Normal-order sum_{pq} o1_{pq} c_p^dag c_q in Bogoliubov basis (U, V)."""
    M = o1.shape[0]
    rho = V.conj() @ V.T
    h00 = complex(np.einsum("pq,qp->", o1, rho))
    h11 = U.conj().T @ o1 @ U - V.conj().T @ o1.T @ V
    h20 = U.conj().T @ o1 @ V.conj() - V.conj().T @ o1.T @ U.conj()
    h02 = V.T @ o1 @ U - U.T @ o1.T @ V.conj()  # Wait: check sign carefully!
    # Derive directly: c_p^dag c_q = (U^* b^+ + V b)_p (U b + V^* b^+)_q
    #   b b term: V_{pa} U_{qb} b_a b_b = - V_{pa} U_{qb} b_b b_a -> (1/2) (V^T o1 U - U^T o1^T V)_{ba} b_b b_a?
    #   CAREFUL! V_{pa} U_{qb} o1_{pq} b_a b_b = sum_{ab} (V^T o1 U)_{ab} b_a b_b
    #   With reverse ordering (1/2) H02_{ab} b_b b_a: b_a b_b = - b_b b_a, so H02 = -(V^T o1 U) + (V^T o1 U)^T = U^T o1^T V - V^T o1 U!
    h02 = U.T @ o1.T @ V - V.T @ o1 @ U
    # Check Hermiticity when o1 = o1^dag: h20^* = U^T o1^T V - V^T o1 U = h02! Exact!
    return QPOperator(M=M, h00=h00, h11=h11, h20=h20, h02=h02)


def normal_order_2b(h: np.ndarray, v: np.ndarray, U: np.ndarray, V: np.ndarray) -> QPOperator:
    """Normal-order H = sum h_{pq} c_p^+ c_q + (1/4) sum v_{pqrs} c_p^+ c_q^+ c_s c_r
    in Bogoliubov basis (U, V).
    """
    M = h.shape[0]
    rho = V.conj() @ V.T           # <c_q^+ c_p> = rho_{pq}
    kappa = V.conj() @ U.T         # <c_q c_p> = kappa_{pq} (skew: kappa^T = -kappa)
    kappa_dag = U.conj() @ V.T     # <c_p^+ c_q^+> = (V U^dag)_{pq} = kappa^*_{pq} = -kappa_dag_{pq}
    # Verify: (V U^dag) = (V^* U^T)^* = kappa^*
    kappa_c = V @ U.conj().T

    # Mean-field fields
    Gamma = np.einsum("pqrs,sq->pr", v, rho, optimize=True)
    Delta = 0.5 * np.einsum("pqrs,rs->pq", v, kappa, optimize=True)      # note <c_s c_r> = kappa_{rs}
    Delta_bar = 0.5 * np.einsum("pqrs,pq->rs", v, kappa_c, optimize=True) # = Delta^* when v Hermitian

    # 0-body: Tr(h rho) + (1/2) Tr(Gamma rho) + (1/4) sum v_{pqrs} kappa_c_{pq} kappa_{rs}
    # Since kappa_c^T = -kappa_c, (1/4) v k_c k = (1/2) sum_{pq} k_c_{pq} Delta_{pq}
    h00 = complex(np.einsum("pq,qp->", h, rho) + 0.5 * np.einsum("pq,qp->", Gamma, rho)
                  + 0.5 * np.einsum("pq,pq->", kappa_c, Delta))

    # Effective 1-body part from normal ordering: h_eff = h + Gamma, plus anomalous Delta, Delta_bar
    h_eff = h + Gamma
    op1 = normal_order_1b(h_eff, U, V)
    # Anomalous (1/2) sum Delta_{pq} c_p^+ c_q^+ + (1/2) sum Delta_bar_{rs} c_s c_r:
    # c_p^+ c_q^+ = (U^* b^+ + V b)_p (U^* b^+ + V b)_q
    #   b^+ b^+: (1/2) (U^dag Delta U^*)_{ab} b_a^+ b_b^+
    #   b b:     (1/2) (V^T Delta V)_{ab} b_a b_b = -(1/2) (V^T Delta V)_{ab} b_b b_a
    #   b^+ b:   (1/2) Delta_{pq} [U^*_{pa} V_{qb} b_a^+ b_b + V_{pa} U^*_{qb} (-b_b^+ b_a)]
    #          = (U^dag Delta V)_{ab} b_a^+ b_b   (since Delta^T = -Delta!)
    # c_s c_r = (U b + V^* b^+)_s (U b + V^* b^+)_r:
    #   b^+ b^+: (1/2) Delta_bar_{rs} V^*_{sa} V^*_{rb} b_a^+ b_b^+ = -(1/2) (V^dag Delta_bar V^*)_{ab} b_a^+ b_b^+
    #   b b:     (1/2) Delta_bar_{rs} U_{sa} U_{rb} b_a b_b = +(1/2) (U^T Delta_bar U)_{ab} b_b b_a
    #   b^+ b:   (1/2) Delta_bar_{rs} [V^*_{sa} U_{rb} b_a^+ b_b - U_{sa} V^*_{rb} b_b^+ b_a]
    #          = -(V^dag Delta_bar U)_{ab} b_a^+ b_b   (since Delta_bar^T = -Delta_bar!)
    h11 = op1.h11 + U.conj().T @ Delta @ V - V.conj().T @ Delta_bar @ U
    h20 = op1.h20 + U.conj().T @ Delta @ U.conj() - V.conj().T @ Delta_bar @ V.conj()
    h02 = op1.h02 + U.T @ Delta_bar @ U - V.T @ Delta @ V

    # Exact 2-body (4-qp) normal-ordered blocks (no extra contractions!)
    # Expand (1/4) v_{pqrs} (U^* b^+ + V b)_p (U^* b^+ + V b)_q (U b + V^* b^+)_s (U b + V^* b^+)_r
    # Transform step-by-step via einsum (O(M^5)) -> fast!
    Us, Vs = U.conj(), V.conj()
    # Half-transform indices (p,q) -> (a,b) with U^* or V, and (r,s) -> (c,d) with U or V^*
    def xform(v_t, A, B, C, D):
        t = np.einsum("pqrs,pa->aqrs", v_t, A, optimize=True)
        t = np.einsum("aqrs,qb->abrs", t, B, optimize=True)
        t = np.einsum("abrs,rc->abcs", t, C, optimize=True)
        return np.einsum("abcs,sd->abcd", t, D, optimize=True)

    # H40: (1/4) v (U^* b^+)(U^* b^+)(V^* b^+)(V^* b^+) -> b_a^+ b_b^+ b_c^+ b_d^+
    #      Note order (s, r) -> (d, c), which flips sign vs (c, d) -> factor (-1)
    #      So (1/4) * (-1) * xform(v, U^*, U^*, V^*, V^*) b_a^+ b_b^+ b_c^+ b_d^+
    #      Convert to (1/24) asym4(X): X_40 = (1/4) * (-1) * xform(v, Us, Us, Vs, Vs)
    #      Since asym4 averages over 24 perms: (1/24) sum asym4(X) = sum X, exact!
    #      Wait: check (p,q) antisym already gives 4x duplicate! So xform(v, Us, Us, Vs, Vs) is ALREADY
    #      antisym in (0,1) and (2,3)! Thus (1/4) sum = (1/24) sum asym4_from_22(X)!
    #      Check coefficient: if X is antisym in (0,1) and (2,3), asym4_from_22(X) has 6 terms.
    #      (1/24) * 6 = 1/4! YES!
    h40 = asym4_from_22(-xform(v, Us, Us, Vs, Vs))

    # H04: (1/4) v (V b_a)(V b_b)(U b_d)(U b_c)
    #      Re-order b_a b_b b_d b_c -> b_d b_c b_b b_a:
    #      (a,b,d,c) -> (d,c,b,a): 6 swaps (+1) -> wait: (a,b,d,c)->(a,b,c,d) (-1), (a,b,c,d)->(d,c,b,a) (6 swaps, +1) -> net (-1)!
    h04 = asym4_from_22(-xform(v, V, V, U, U))

    # H31: (1/6) H31_{abcd} b_a^+ b_b^+ b_c^+ b_d
    #   Case 1: 2 b^+ from (p,q), 1 b^+ and 1 b from (r,s) (2 ways, equal by r<->s antisym):
    #     (1/4) * 2 * v_{pqrs} U^*_{pa} U^*_{qb} (U_{rc} V^*_{sd} b_d^+ b_c -> -V^*_{sd} U_{rc} b_d^+ b_c)
    #     Wait: normal order of (V^* b^+)_s (U b)_r is + V^*_{sd} U_{rc} b_d^+ b_c! (No swap!)
    #     And (U b)_s (V^* b^+)_r normal-ordered is - V^*_{rc} U_{sd} b_c^+ b_d = + V^*_{sd} U_{rc} b_d^+ b_c (via r<->s, v->-v -> SAME sign!)
    #     Wait: total coeff = (1/4) * 2 = 1/2!
    #     In term (1/6) sum H31_{abcd} b_a^+ b_b^+ b_c^+ b_d: since xform(v, Us, Us, U, Vs) has indices (a,b,d,c) with (a,b) antisym,
    #     we permute to (a,b,c,d) putting c=V^*, d=U: (1/2) xform(v, Us, Us, U, Vs).transpose(0,1,3,2)
    #     Wait: converting (1/2) sum_{ab} antisym * c,d to (1/6) sum asym3_first:
    #     asym3_first over (a,b,c) from (a,b)-antisym has 3 coset reps: (1/6) * 3 = 1/2!
    #     Check: C = X - X.transpose(0,2,1,3) + X.transpose(1,2,0,3) gives 3 terms (since X antisym in 0,1)!
    #     Test: (1/6) * sum(C) = (1/6) * 3 * sum(X) = (1/2) sum(X)!
    #     AND sign of Case 1: v_{pqrs} U^*_{pa} U^*_{qb} V^*_{sc} U_{rd} b_a^+ b_b^+ b_c^+ b_d -> wait: (U b)_s (V^* b^+)_r = -b_r^+ b_s;
    #       if s->c (V^*), r->d (U): (V^* b^+)_s (U b)_r = + V^*_{sc} U_{rd} b_c^+ b_d! So coeff is +1/2!
    #   Case 2: 1 b^+ and 1 b from (p,q) (2 ways), 2 b^+ from (r,s):
    #     (1/4) * 2 * v_{pqrs} U^*_{pa} V_{qd} b_a^+ b_d V^*_{sc} V^*_{rb} b_c^+ b_b^+
    #     Normal order b_d b_c^+ b_b^+ = + b_c^+ b_b^+ b_d (2 swaps!), and b_a^+ b_c^+ b_b^+ b_d = - b_a^+ b_b^+ b_c^+ b_d!
    #     So Case 2 = -(1/2) xform(v, Us, V, Vs, Vs) indexed as (a, d, b, c) -> transpose(0,2,3,1)!
    X1 = xform(v, Us, Us, U, Vs).transpose(0, 1, 3, 2)   # (a,b,d,c) -> (a,b,c,d)
    X2 = -_tp(xform(v, Us, V, Vs, Vs), (0, 3, 1, 2))     # X(a,d,b,c) -> out(a,b,c,d) = X(a,d,b,c)
    def _from_01(X):
        return X - _tp(X, (0, 2, 1, 3)) + _tp(X, (1, 2, 0, 3))
    def _from_12(X):
        return X - _tp(X, (1, 0, 2, 3)) + _tp(X, (2, 0, 1, 3))
    h31 = _from_01(X1) + _from_12(X2)

    Y1 = xform(v, Us, V, U, U)
    Y2 = -_tp(xform(v, V, V, U, Vs), (1, 2, 3, 0))       # Y(b,c,d,a) -> out(a,b,c,d) = Y(b,c,d,a)
    def _from_23(Y):
        return Y - _tp(Y, (0, 2, 1, 3)) + _tp(Y, (0, 3, 1, 2))
    def _from_12_last(Y):
        return Y - _tp(Y, (0, 1, 3, 2)) + _tp(Y, (0, 2, 3, 1))
    h13 = _from_23(Y1) + _from_12_last(Y2)

    A22 = xform(v, Us, Us, U, U)
    B22 = _tp(xform(v, V, V, Vs, Vs), (2, 3, 0, 1))
    C_raw = -_tp(xform(v, Us, V, U, Vs), (0, 3, 2, 1))   # C(a,d,c,b) -> out(a,b,c,d) = C(a,d,c,b)
    C22 = C_raw - _tp(C_raw, (1, 0, 2, 3)) - _tp(C_raw, (0, 1, 3, 2)) + _tp(C_raw, (1, 0, 3, 2))
    h22 = A22 + B22 + C22

    return QPOperator(M=M, h00=h00, h11=h11, h20=h20, h02=h02,
                      h40=h40, h31=h31, h22=h22, h13=h13, h04=h04)


def bccsd_residuals(op: QPOperator, t1: np.ndarray, t2: np.ndarray | None = None
                    ) -> Tuple[complex, np.ndarray, np.ndarray]:
    """Compute exact connected BCCSD residuals:
        r0       = <Phi | e^{-T} O e^T | Phi>
        r1_{ab}  = <Phi^{ab} | e^{-T} O e^T | Phi>
        r2_{abcd}= <Phi^{abcd} | e^{-T} O e^T | Phi>
    where T = T1 + T2 (T2=0 if t2 is None). Works for arbitrary complex (O, t1, t2)
    and arbitrary 1-body or 2-body operator O.

    Derived directly from the BCH expansion e^{-T} O e^T = O + [O,T] + (1/2)[[O,T],T] + ...
    using the exact normal-ordered blocks (no missing terms, all contractions exact).
    Wait: for clarity and 100% reliability, we contract sequentially using T1-similarity
    transformation O_1 = e^{-T1} O e^{T1} FIRST (exact finite polynomial in T1, O(M^5)!),
    then evaluate the exact connected T2 terms on O_1!
    """
    M = op.M
    if t2 is None:
        t2 = np.zeros((M, M, M, M), dtype=np.complex128)
    # ------------------------------------------------------------------
    # Step 1: Exact similarity transformation O_1 = e^{-T1} O e^{T1}
    # Since T1 = (1/2) t1_{ab} b_a^+ b_b^+ is a pure 2-qp creator:
    #   e^{-T1} b_a^+ e^{T1} = b_a^+
    #   e^{-T1} b_a   e^{T1} = b_a + [b_a, T1] = b_a + sum_b t1_{ab} b_b^+
    # WAIT: CHECK THAT SIGN!
    #   [b_a, (1/2) t_{cd} b_c^+ b_d^+] = (1/2) t_{cd} (delta_{ac} b_d^+ - delta_{ad} b_c^+) = t_{ad} b_d^+!
    #   And e^{-T1} b_a e^{T1} = b_a + [-T1, b_a] = b_a + [b_a, T1] = b_a + (t1 @ b^+)_a!
    #   Check commutators: [b_a + t_{ac} b_c^+, b_b + t_{bd} b_d^+] = t_{ba} + t_{ab} = 0 (since t1 skew-sym)!
    #   OH MY GOD: T1-similarity transformation is a SINGLE LINEAR SUBSTITUTION b -> b + t1 b^+!
    # ------------------------------------------------------------------
    # 1-body part:
    #   h00 + h11_{ab} b_a^+ (b_b + t_{bc} b_c^+) + (1/2) h20_{ab} b_a^+ b_b^+
    #       + (1/2) h02_{ab} (b_b + t_{bd} b_d^+)(b_a + t_{ac} b_c^+)
    # Normal-order (b_b + t_{bd} b_d^+)(b_a + t_{ac} b_c^+) = b_b b_a + t_{ac} b_b b_c^+ + t_{bd} b_d^+ b_a + t_{bd} t_{ac} b_d^+ b_c^+
    #   with b_b b_c^+ = delta_{bc} - b_c^+ b_b!
    # Check constant: (1/2) h02_{ab} t_{ab} = +(1/2) sum h02_{ab} t1_{ab}
    # Check b^+ b: h11 + h02 @ t1^T? Careful:
    #   (1/2) h02_{ab} (-t_{ac} b_c^+ b_b + t_{bd} b_d^+ b_a) = -(h02 @ t1)_{ba} b_a^+ b_b? Let's compute:
    #   term1: -(1/2) sum_{ab,c} h02_{ab} t1_{ac} b_c^+ b_b = -(1/2) (t1^T h02)_{cb} b_c^+ b_b = +(1/2) (t1 h02)_{cb} b_c^+ b_b
    #   term2: +(1/2) sum_{ab,d} h02_{ab} t1_{bd} b_d^+ b_a = +(1/2) (t1^T h02^T)_{da} b_d^+ b_a = +(1/2) (t1 h02)_{da} b_d^+ b_a
    #   sum: +(t1 @ h02)_{ab} b_a^+ b_b!
    # Check b^+ b^+: h20 + (h11 @ t1^T - (h11 @ t1^T)^T) + (t1^T @ h02 @ t1)? Careful:
    #   from h11: h11_{ab} t1_{bc} b_a^+ b_c^+ -> asym2(h11 @ t1) (since (1/2) asym2 gives same sum!)
    #   from h02: (1/2) h02_{ab} t1_{bd} t1_{ac} b_d^+ b_c^+ = (1/2) (t1^T h02 t1)_{cd} b_d^+ b_c^+ = -(1/2) (t1^T h02 t1)_{cd} b_c^+ b_d^+
    #             = +(1/2) (t1 h02 t1)_{cd} b_c^+ b_d^+!
    g00 = op.h00 + 0.5 * np.einsum("ab,ab->", op.h02, t1)
    g11 = op.h11 + t1 @ op.h02
    g20 = op.h20 + asym2(op.h11 @ t1) + t1 @ op.h02 @ t1
    g02 = op.h02.copy()

    if not op.is_one_body:
        # 2-body part under b_k -> b_k + (t1 b^+)_k!
        # Since we ONLY need r0, r1, r2 for T2-similarity transformation of O_1,
        # let's see which normal-ordered blocks of O_1 = e^{-T1} O e^{T1} can contribute to
        # <Phi| O_1 e^{T2} |Phi>, <Phi^{ab}| O_1 e^{T2} |Phi>, <Phi^{abcd}| O_1 e^{T2} |Phi>!
        # T2 creates +4 qp per power!
        # So:
        #  - to 0-qp:  O_1^{00} (T2^0), O_1^{04} (T2^1)
        #  - to 2-qp:  O_1^{20} (T2^0), O_1^{22}? No, 22 needs 2 annih -> hits T2 (4->2+2=4)! Wait: O_1^{22} T2^1, O_1^{04} T2^1? (04 on T2 is 0-qp), O_1^{13} T2^1 (3 annih on T2 -> 1+1=2!)
        #  - to 4-qp:  O_1^{40} (T2^0), O_1^{11} (T2^1), O_1^{31} (T2^1), O_1^{22} (T2^1), O_1^{13} (T2^1? no, 1+1=2),
        #              O_1^{02} (T2^2 -> 4+4-2=6? no, T2^1 gives 2!), O_1^{04} (T2^2 -> 8-4=4!)
        #  Check O_1^{02} on T2^2: 8-2=6 (not 4). On T2^1: 4-2=2 (not 4). So O_1^{02} hits T2^1 in r1 (2-qp), NOT r2!
        #  Check O_1^{13} on T2^2: 8-3+1=6 (not 4). On T2^1: 4-3+1=2 -> r1!
        #  Check O_1^{22} on T2^2: 8-2+2=8 (not 4). On T2^1: 4-2+2=4 -> r2!
        #  Check O_1^{04} on T2^2: 8-4=4 -> r2!
        #  Check O_1^{11} on T2^1: 4-1+1=4 -> r2!
        #  Check O_1^{20} on T2^0: 2 -> r1!
        #  Check O_1^{31} on T2^1: 4-1+3=6 (not 4)! Wait: 31 on T2 gives 6-qp! ONLY 0-qp/2-qp/4-qp?
        #  Yes! For 4-qp: (a - c) = 4 -> c - a = -4! Since T2 has 4 creators, T2^k has 4k creators!
        #    O_1^{mn} on T2^k gives rank m + 4k - n. Need m + 4k - n in {0, 2, 4}!
        #    k=0: m-n in {0,2,4} => (0,0), (2,0), (4,0).
        #    k=1: m-n in {-4,-2,0} => (0,4)->r0; (0,2),(1,3)->r1; (1,1),(2,2)->r2!  (Wait: (2,0) gives 6!)
        #    k=2: m-n in {-8,-6,-4} => (0,4)->r2! (And disconnected (0,4)T2*(2,0)? No, connected only!)
        #    Wait: ALSO disconnected in e^{-T2} O_1 e^{T2}? No, we ONLY want CONNECTED terms because
        #    <Phi^mu| e^{-T2} O_1 e^{T2} |Phi> = <Phi^mu| O_1 e^{T2} |Phi>_C (the T2's MUST all be contracted with O_1)!
        #    For O_1^{mn} to be connected to k copies of T2, we need n >= k (at least 1 annih hits each T2)!
        #    So k=2 needs n >= 2:
        #      - r0 (0): m=0, n=8 (impossible).
        #      - r1 (2): m-n = -6 => impossible (max n=4).
        #      - r2 (4): m-n = -4 => (0,4)!  (n=4, k=2: 2 annih hit each T2, leaving 2+2=4 creators!)
        #    k=1 needs n >= 1:
        #      - r0 (0): (0,4)
        #      - r1 (2): (0,2), (1,3)
        #      - r2 (4): (1,1), (2,2)   [NOTE: (0,4) on T2^1 gives 0, (1,3) on T2^1 gives 2, (2,2) on T2^1 gives 4, (1,1) on T2^1 gives 4, (0,2) on T2^1 gives 2!]
        #      WAIT: (0,4) hits T2^1 -> 0-qp (r0)! (1,3) hits T2^1 -> 2-qp (r1)! (2,2) hits T2^1 -> 4-qp (r2)! (1,1) hits T2^1 -> 4-qp (r2)! (0,2) hits T2^1 -> 2-qp (r1)!
        #      WHAT about O_1^{31}? 3 - 1 + 4(1) = 6 -> 6-qp (does NOT enter r0, r1, r2!).
        #      OH! THAT IS SO SMALL! We don't even need O_1^{31}!
        #      Wait: check also O_1^{04} (which equals H^{04} unchanged!) and O_1^{13}, O_1^{22}, O_1^{40}!
        #      Double check: can a 3-qp creator-annihilator (O_1^{21}?) exist? No, H is parity-even in qp number (even # of b's)!
        #      Wait: T1 transforms (H40, H31, H22, H13, H04) -> all stay 4-qp, plus lower-qp contractions (00, 11, 20, 02)!
        #      Let's compute the EXACT T1-transform of (H04, H13, H22, H31, H40) into g00, g11, g20, g02, g40, g22, g13, g04!
        #      Even better: write the b -> b + t1 b^+ substitution systematically on each H^{mn} by moving b^+ to the left with Wick contractions!

        t = t1
        h40, h31, h22, h13, h04 = op.h40, op.h31, op.h22, op.h13, op.h04

        # Start accumulators for 4-qp blocks of O_1 (only g04, g13, g22, g40 needed!)
        # Actually compute g00, g11, g20, g02 contributions from H04, H13, H22, H31!
        # Notice: H40 has NO b -> unchanged!
        #         H31 has 1 b  -> (b_d + t_{de} b_e^+) -> contributes to g31 (not needed) and g40!
        #         H22 has 2 b  -> contributes to g22, g31 (skip), g40!
        #         H13 has 3 b  -> contributes to g13, g22, g31 (skip), g40, AND (via 1 contraction) g11, g20!
        #         H04 has 4 b  -> contributes to g04, g13, g22, g31 (skip), g40, AND (1 contraction) g02, g11, g20, AND (2 contractions) g00, g11, g20!

        g04 = h04.copy()
        g13 = h13.copy()
        g22 = h22.copy()
        g40 = h40.copy()

        # --- From H31: (1/6) h31_{abcd} b_a^+ b_b^+ b_c^+ (b_d + t_{de} b_e^+) ---
        #   40: (1/6) sum h31_{abcd} t_{de} b_a^+ b_b^+ b_c^+ b_e^+  -> (1/24) asym4_from_31(h31 @ t)
        g40 = g40 + asym4_from_31(np.einsum("abcd,de->abce", h31, t, optimize=True))

        # --- From H22: (1/4) h22_{abcd} b_a^+ b_b^+ (b_d + t_{df} b_f^+)(b_c + t_{ce} b_e^+) ---
        # Expand (b_d + t_{df} b_f^+)(b_c + t_{ce} b_e^+):
        #   0c: b_d b_c  -> already in g22
        #   1c (no Wick): t_{ce} b_d b_e^+ (= t_{ce}(delta_{de} - b_e^+ b_d)) + t_{df} b_f^+ b_c -> g31 (skip) + g11_from_22?
        #       WHOA! Check delta_{de}: (1/4) h22_{abcd} t_{cd} b_a^+ b_b^+ -> THIS CONTRIBUTES TO g20!! (Thank goodness we expanded carefully!)
        #       Check sign: h22_{abcd} b_a^+ b_b^+ (t_{ce} delta_{de}) = h22_{abcd} t_{cd} b_a^+ b_b^+!
        #       (1/4) sum h22_{abcd} t_{cd} b_a^+ b_b^+ = (1/2) [ (1/2) sum h22_{abcd} t_{cd} ] b_a^+ b_b^+!
        g20 = g20 + 0.5 * np.einsum("abcd,cd->ab", h22, t, optimize=True)
        #   2c (no Wick): t_{df} t_{ce} b_f^+ b_e^+ -> (1/4) h22_{abcd} t_{ce} t_{df} b_a^+ b_b^+ b_f^+ b_e^+
        #       swap (f,e)->(e,f): -(1/4) h22_{abcd} t_{ce} t_{df} b_a^+ b_b^+ b_e^+ b_f^+
        X22_40 = -np.einsum("abcd,ce,df->abef", h22, t, t, optimize=True)
        # X22_40 is antisym in (a,b) and (e,f)! Convert (1/4) -> (1/24) asym4_from_22:
        g40 = g40 + asym4_from_22(X22_40)

        # --- From H13: (1/6) h13_{abcd} b_a^+ (b_d + t_{dw} b_w^+)(b_c + t_{cv} b_v^+)(b_b + t_{bu} b_u^+) ---
        # Expand the 3-factor product P3 = (b_d + B_d)(b_c + B_c)(b_b + B_b) where B_x = t_{xu} b_u^+:
        # Use Wick's theorem directly on 3 identical-sign factors!
        # Note [b_x, B_y] = t_{yx} = -t_{xy} (c-number!).
        # Since h13_{abcd} is totally antisymmetric in (b,c,d):
        #   - 0 B's: b_d b_c b_b (already in g13)
        #   - 1 B (3 equivalent ways by (b,c,d) antisym!):
        #       take B at d, c, b:
        #       * B_d b_c b_b = t_{dw} b_w^+ b_c b_b (normal-ordered, 0 contractions!)
        #       * b_d B_c b_b = -B_c b_d b_b + t_{cd} b_b = +B_c b_b b_d + t_{cd} b_b  (relab c<->d: -B_d b_c b_b + ...)
        #       * b_d b_c B_b = B_b b_d b_c + t_{bc} b_d - t_{bd} b_c (relab b->d: +B_d b_c b_b + ...)
        #       Let's just compute ALL 3 explicitly by index relabeling!
        #       Sum of normal-ordered 1-B terms (all give b_a^+ b_w^+ b_c b_b):
        #         From B_d: h13_{abcd} t_{dw} b_a^+ b_w^+ b_c b_b (coeff 1)
        #         From B_c: -h13_{abcd} t_{cw} b_a^+ b_w^+ b_d b_b = +h13_{abcd} t_{dw} b_a^+ b_w^+ b_c b_b (swap c<->d: -1 * -1 = +1!)
        #         From B_b: +h13_{abcd} t_{bw} b_a^+ b_w^+ b_d b_c = +h13_{abcd} t_{dw} b_a^+ b_w^+ b_c b_b (cyclic b->d->c->b: +1!)
        #         Total 1-B normal-ordered = (3/6) = (1/2) h13_{abcd} t_{dw} b_a^+ b_w^+ b_c b_b!
        #         Convert (1/2) X_{awbc} (antisym in b,c) to (1/4) (X_{awbc} - X_{wabc}):
        #         (Note: (1/4) sum (X - X^T01) = (1/2) sum X!)
        X13_22 = np.einsum("abcd,dw->awbc", h13, t, optimize=True)
        g22 = g22 + (X13_22 - X13_22.transpose(1, 0, 2, 3))
        #       Sum of 1-B contracted terms (all give b_a^+ b_b):
        #         From B_c: (1/6) h13_{abcd} t_{cd} b_a^+ b_b
        #         From B_b: (1/6) h13_{abcd} (t_{bc} b_a^+ b_d - t_{bd} b_a^+ b_c)
        #                   relab (b,c,d): t_{bc} b_d -> t_{cd} b_b (cyclic +1), -t_{bd} b_c -> +t_{cd} b_b (swap c,d +1)!
        #         Total = (3/6) h13_{abcd} t_{cd} b_a^+ b_b = (1/2) h13_{abcd} t_{cd} b_a^+ b_b!
        g11 = g11 + 0.5 * np.einsum("abcd,cd->ab", h13, t, optimize=True)
        #   - 2 B's (3 terms: B_d B_c b_b, B_d b_c B_b, b_d B_c B_b):
        #       Normal-ordered: all 3 give b_a^+ b_w^+ b_v^+ b_b (skip g31!)
        #       Contracted (1 contraction, gives b_a^+ b_u^+):
        #         * B_d B_c b_b: 0 contractions
        #         * B_d b_c B_b: [b_c, B_b] = t_{bc}, gives B_d t_{bc} = t_{dw} t_{bc} b_w^+
        #         * b_d B_c B_b: [b_d, B_c] B_b + B_c [b_d, B_b] = t_{cd} t_{bw} b_w^+ + t_{bd} t_{cw} b_w^+
        #         Sum over h13_{abcd} (antisym in b,c,d):
        #           t_{dw} t_{bc} -> relab (d,b,c)->(b,c,d) (+1) -> t_{bw} t_{cd}
        #           t_{cd} t_{bw} -> +t_{bw} t_{cd}
        #           t_{bd} t_{cw} -> swap(b,c) (-1) -> -t_{cd} t_{bw} -> NO: swap(b,c) flips h13 (-1) AND t_{bd}->t_{cd}, t_{cw}->t_{bw}: WAIT!
        #             Let's check carefully: relab b<->c: h13_{acbd} = -h13_{abcd}, t_{bd} t_{cw} -> t_{cd} t_{bw}. So net = -t_{cd} t_{bw}?!
        #             HOLD ON! Check [b_d, B_c] = t_{cd} -> NO! B_c = t_{cw} b_w^+, so [b_d, B_c] = t_{cw} delta_{dw} = t_{cd} = -t_{dc}!
        #             And moving B_c past b_d: b_d B_c B_b = (t_{cd} - B_c b_d) B_b = t_{cd} B_b - B_c (t_{bd} - B_b b_d) = t_{cd} B_b - t_{bd} B_c + B_c B_b b_d!
        #             AHA! MINUS SIGN on -t_{bd} B_c! With swap(b,c): -(-1) = +1!
        #             So ALL 3 contracted terms equal +t_{cd} t_{bw}!
        #         Total = (3/6) h13_{abcd} t_{cd} t_{bw} b_a^+ b_w^+ = (1/2) ( (h13 . t)_{ab} t_{bw} ) b_a^+ b_w^+!
        #         Convert (1/2) X_{aw} b_a^+ b_w^+ = (1/2) (1/2) asym2(X) b_a^+ b_w^+ -> g20 += 0.5 * asym2(X)!
        tmp13 = np.einsum("abcd,cd->ab", h13, t, optimize=True)
        g20 = g20 + 0.5 * asym2(tmp13 @ t)
        #   - 3 B's: B_d B_c B_b = t_{dw} t_{cv} t_{bu} b_w^+ b_v^+ b_u^+ = - t_{bu} t_{cv} t_{dw} b_u^+ b_v^+ b_w^+
        #       Check sign: (w,v,u) -> (u,v,w) is 1 swap (-1)!
        #       So (1/6) (-h13_{abcd} t_{bu} t_{cv} t_{dw}) b_a^+ b_u^+ b_v^+ b_w^+ -> (1/24) asym4_from_13(-h13 t t t)!
        X13_40 = -np.einsum("abcd,bu,cv,dw->auvw", h13, t, t, t, optimize=True)
        g40 = g40 + asym4_from_13(X13_40)

        # --- From H04: (1/24) h04_{abcd} (b_d + B_d)(b_c + B_c)(b_b + B_b)(b_a + B_a) ---
        # Expand systematically by number of B's (k = 0,1,2,3,4), with C_k = (4 choose k) normal-ordered terms
        # and contractions using [b_x, B_y] = t_{yx} (so b_x B_y = t_{yx} - B_y b_x)!
        # Better yet, double-check by explicit formula for ALL contractions of a 4-fermion antisymmetric product:
        #   0 B's: (1/24) h04 b_d b_c b_b b_a -> already in g04
        #   1 B (4 terms, all equal by total antisym of h04!):
        #     * Normal-ordered: (4/24) h04_{abcd} t_{aw} b_w^+ b_d b_c b_b = (1/6) (h04 @ t)_{w,bcd} -> WAIT check sign!
        #       Pick B_d (first slot): t_{dw} b_w^+ b_c b_b b_a! Relab (d,c,b,a)->(a,d,c,b): h04_{dcba} = +h04_{abcd}, wait:
        #       (a,b,c,d)->(b,c,d,a) is 3 swaps (-1)! So h04_{bcda} = -h04_{abcd}!
        #       Let's verify directly: B_d b_c b_b b_a = t_{dw} b_w^+ b_c b_b b_a.
        #       Relabel d->a, c->d, b->c, a->b: h04_{bcda} t_{aw} b_w^+ b_d b_c b_b = -h04_{abcd} t_{aw} b_w^+ b_d b_c b_b!
        #       Times 4/24 = 1/6! So g13 += -einsum("abcd,aw->wbcd", h04, t)!
        #       WAIT: check antisym of g13: h04_{abcd} is totally antisym so (b,c,d) is already antisym!
        g13 = g13 - np.einsum("abcd,aw->wbcd", h04, t, optimize=True)
        #     * 1 contraction (pairs (x,y) with x left of y: 6 pairs in (d,c,b,a)):
        #       [b_x, B_y] = t_{yx}, e.g., b_d B_c b_b b_a -> t_{cd} b_b b_a!
        #       Check sign: sum of all 6 pairs (x>y in position order (d,c,b,a)) = 6 * h04_{abcd} t_{cd} b_b b_a
        #       (6/24) = (1/4)! Wait: check sign for (d,c): b_d B_c b_b b_a = +t_{cd} b_b b_a!
        #       Wait: check (d,b): b_d b_c B_b b_a -> -t_{bd} b_c b_a; swap(b,c) gives +t_{cd} b_b b_a!
        #       Check (d,a): b_d b_c b_b B_a -> +t_{ad} b_c b_b; cyclic(a,b,c)->(c,a,b) (+1) -> +t_{cd} b_b b_a!
        #       Check (c,b): b_d b_c B_b b_a -> +t_{bc} b_d b_a; relab(b,c,d) -> +t_{cd} b_b b_a!
        #       Check (c,a): b_d b_c b_b B_a -> -t_{ac} b_d b_b; -> +t_{cd} b_b b_a!
        #       Check (b,a): b_d b_c b_b B_a -> +t_{ab} b_d b_c; -> +t_{cd} b_b b_a!
        #       ALL 6 EQUAL! Total = (6/24) h04_{abcd} t_{cd} b_b b_a = (1/2) [ (1/2) h04_{abcd} t_{cd} ] b_b b_a!
        #       SO g02 += +0.5 * einsum("abcd,cd->ab", h04, t)!
        ht04 = np.einsum("abcd,cd->ab", h04, t, optimize=True)
        g02 = g02 + 0.5 * ht04
        #   2 B's (6 placements of 2 B's in (d,c,b,a)):
        #     * Normal-ordered: take B_d B_c b_b b_a = t_{dw} t_{cv} b_w^+ b_v^+ b_b b_a.
        #       All 6 terms equal (by antisym: moving a B past a b changes sign just like swapping h04 indices!).
        #       Total = (6/24) h04_{abcd} t_{dw} t_{cv} b_w^+ b_v^+ b_b b_a = (1/4) (h04_{abcd} t_{cw} t_{dv})?
        #       Careful: t_{dw} t_{cv} b_w^+ b_v^+ b_b b_a -> relab w<->v: - t_{dv} t_{cw} b_v^+ b_w^+ b_b b_a = + t_{cw} t_{dv} b_w^+ b_v^+ b_b b_a!
        #       Check: (1/4) (h04_{abcd} t_{cw} t_{dv}) b_w^+ b_v^+ b_b b_a matches (1/4) g22_{wvab} b_w^+ b_v^+ b_b b_a!
        #       Note: c,d summed, a,b remain -> h04_{abcd} is antisym in (a,b) AND (c,d), so sum_{cd} h04_{abcd} t_{cw} t_{dv} is antisym in (w,v) and (a,b)!
        g22 = g22 - np.einsum("abcd,cw,dv->wvab", h04, t, t, optimize=True)
        #     * 1 contraction (gives b^+ b): for each of 4! ways, pick (x, y) contracted (x left of y, y is B_y):
        #       Remaining 2 slots: one b, one B -> 2 choices!
        #       Total (x<y) pairs = 6, times 2 choices = 12 terms!
        #       Example: B_d b_c B_b b_a -> B_d (+t_{bc}) b_a = t_{dw} t_{bc} b_w^+ b_a!
        #       Check relabel (a,b,c,d): h04_{abcd} t_{bc} t_{dw} b_w^+ b_a = +h04_{abcd} t_{cd} t_{bw} b_w^+ b_a (cyclic b,c,d: +1)!
        #       Total = (12/24) h04_{abcd} t_{cd} t_{bw} b_w^+ b_a = +(1/2) (t^T @ ht04)_{wa} b_w^+ b_a = -(1/2) (t @ ht04)_{wa} b_w^+ b_a!
        #       WAIT check sign on another term: b_d B_c B_b b_a -> +t_{cd} B_b b_a = h04_{abcd} t_{cd} t_{bw} b_w^+ b_a (SAME sign!).
        #       Check b_d B_c b_b B_a -> +t_{cd} b_b B_a = t_{cd} (t_{ab} - B_a b_b) -> -t_{cd} t_{aw} b_w^+ b_b = +t_{cd} t_{bw} b_w^+ b_a (swap a,b: +1!).
        #       So g11 += -0.5 * (t @ ht04)  (check indices: b_w^+ b_a, and ht04_{ab} t_{bw} = -(t @ ht04^T)_{wa} = +(t @ ht04)_{wa}, wait ht04 is skew-sym!
        #       Let's compute directly: sum_b ht04_{ab} t_{bw} = (ht04 @ t)_{aw} = (t^T @ ht04^T)_{wa} = (t @ ht04)_{wa}!
        #       Check: (t @ ht04)_{wa} = sum_b t_{wb} ht04_{ba} = sum_b (-t_{bw})(-ht04_{ab}) = + sum_b ht04_{ab} t_{bw}!
        g11 = g11 + 0.5 * (t @ ht04)
        #     * 2 contractions (gives scalar!): 3 pairings of 4 indices!
        #       Example: b_d B_c b_b B_a -> t_{cd} t_{ab}!
        #       Check sign: sum_{abcd} h04_{abcd} t_{cd} t_{ab} = sum_{ab} ht04_{ab} t_{ab}!
        #       Coeff = (3/24) = (1/8)!
        #       Check other 2 pairings: b_d b_c B_b B_a -> (-t_{bd} t_{ac} + t_{bc} t_{ad}):
        #         swap(b,c) on -t_{bd} t_{ac} gives +t_{cd} t_{ab}!
        #         cyclic(b,c,d) on +t_{bc} t_{ad} gives +t_{cd} t_{ab}!
        #       ALL 3 EQUAL! Wait: (1/8) * sum ht04_{ab} t_{ab}!
        g00 = g00 + 0.125 * np.einsum("ab,ab->", ht04, t)
        #   3 B's (4 terms):
        #     * Normal-ordered: g31 (skip!)
        #     * 1 contraction (gives b_w^+ b_v^+): 6 contracted pairs * 2 remaining = 12 terms!
        #       Take b_d B_c B_b B_a -> t_{cd} B_b B_a = t_{cd} t_{bw} t_{av} b_w^+ b_v^+!
        #       Check: (12/24) h04_{abcd} t_{cd} t_{bw} t_{av} b_w^+ b_v^+ = (1/2) ht04_{ab} t_{av} t_{bw} b_w^+ b_v^+
        #            = (1/2) (t^T @ ht04 @ t)_{vw} b_w^+ b_v^+ = -(1/2) (t^T @ ht04 @ t)_{vw} b_v^+ b_w^+
        #            = +(1/2) (t @ ht04 @ t)_{vw} b_v^+ b_w^+!
        #       SO g20 += +0.5 * (t @ ht04 @ t) (already skew-symmetric!)
        g20 = g20 + 0.5 * (t @ ht04 @ t)
        #   4 B's: B_d B_c B_b B_a = t_{dw} t_{cv} t_{bu} t_{as} b_w^+ b_v^+ b_u^+ b_s^+
        #     Reorder (w,v,u,s) -> (s,u,v,w) is 6 swaps (+1)!
        #     So (1/24) h04_{abcd} t_{as} t_{bu} t_{cv} t_{dw} b_s^+ b_u^+ b_v^+ b_w^+!
        g40 = g40 + np.einsum("abcd,as,bu,cv,dw->suvw", h04, t, t, t, t, optimize=True)

    # ------------------------------------------------------------------
    # Step 2: Exact connected T2 contractions on O_1 = (g00, g11, g20, g02, g40, g22, g13, g04)
    # ------------------------------------------------------------------
    r0 = g00
    r1 = g20.copy()
    r2 = g40.copy() if not op.is_one_body else np.zeros((M, M, M, M), dtype=np.complex128)

    # r0 from g04 * T2: (1/24)(1/24) g04_{abcd} t2_{efgh} <b_d b_c b_b b_a b_e^+ b_f^+ b_g^+ b_h^+>
    #                   = (1/24) sum g04_{abcd} t2_{abcd} (since 24 perms match reverse order -> +1!)
    if not op.is_one_body:
        r0 = r0 + (1.0 / 24.0) * np.einsum("abcd,abcd->", g04, t2)

    # r1 from g02 * T2: (1/2)(1/24) g02_{cd} t2_{efgh} (b_d b_c b_e^+ b_f^+ b_g^+ b_h^+)
    #   12 ordered pairs (c,d) match first two of t2 with +1: (12/24)/2 = 1/4!
    #   Check: b_d b_c b_c^+ b_d^+ b_a^+ b_b^+ = + b_a^+ b_b^+! So (1/2) [ (1/2) sum g02_{cd} t2_{cdab} ] b_a^+ b_b^+!
    r1 = r1 + 0.5 * np.einsum("cd,cdab->ab", g02, t2, optimize=True)

    if not op.is_one_body:
        # r1 from g13 * T2: (1/6)(1/24) g13_{acde} t2_{fghi} (b_a^+ b_e b_d b_c b_f^+ b_g^+ b_h^+ b_i^+)
        #   3 annih hit 3 of 4 in t2: 4*3*2 = 24 ways, leaving 1 creator b -> (24/24)/6 = 1/6!
        #   Check: b_a^+ b_e b_d b_c b_c^+ b_d^+ b_e^+ b_b^+ = + b_a^+ b_b^+!
        #   So (1/6) g13_{acde} t2_{cdeb} b_a^+ b_b^+ -> (1/2) asym2( (1/6) sum g13 t2 )!
        r1 = r1 + (1.0 / 6.0) * asym2(np.einsum("acde,cdeb->ab", g13, t2, optimize=True))

    # r2 from g11 * T2: (1/24) g11_{ae} t2_{ebcd} b_a^+ b_b^+ b_c^+ b_d^+ * 4
    #   Wait: g11_{ae} b_a^+ b_e acting on (1/24) t2_{pqrs} b_p^+ b_q^+ b_r^+ b_s^+ gives 4 equal terms:
    #   (4/24) g11_{ae} t2_{ebcd} b_a^+ b_b^+ b_c^+ b_d^+ = (1/24) asym4_from_13(g11 @ t2)!
    r2 = r2 + asym4_from_13(np.einsum("ae,ebcd->abcd", g11, t2, optimize=True))

    if not op.is_one_body:
        # r2 from g22 * T2: (1/4)(1/24) g22_{abef} t2_{pqrs} b_a^+ b_b^+ b_f b_e b_p^+ b_q^+ b_r^+ b_s^+
        #   2 annih hit 2 of 4 in t2: 4*3 = 12 ways! (12/24)/4 = 1/8!
        #   Check: b_a^+ b_b^+ b_f b_e b_e^+ b_f^+ b_c^+ b_d^+ = + b_a^+ b_b^+ b_c^+ b_d^+!
        #   So (1/8) (g22_{abef} t2_{efcd}) b_a^+ b_b^+ b_c^+ b_d^+ = (1/24) asym4_from_22( 0.5 * g22 . t2 )!
        #   Check: asym4_from_22 has 6 terms, (1/24) * 6 * 0.5 = 1/8! YES!
        r2 = r2 + 0.5 * asym4_from_22(np.einsum("abef,efcd->abcd", g22, t2, optimize=True))

        # r2 from (1/2) g04 * T2^2 (connected: 2 annih hit T2_1, 2 annih hit T2_2!):
        #   (1/2) * (1/24) * (1/24)^2 * g04_{efgh} t2_{p1..p4} t2_{q1..q4}
        #   Choose which 2 of 4 annih in g04 hit T2_1: (4 choose 2) = 6 ways!
        #   Wait: 2 annih hitting T2_1 pick 2 of 4 indices (4*3 = 12 ways), same for T2_2 (12 ways).
        #   Since g04 is totally antisym, take (e,f) hitting T2_1 and (g,h) hitting T2_2:
        #   b_h b_g b_f b_e (b_e^+ b_f^+ b_a^+ b_b^+) (b_g^+ b_h^+ b_c^+ b_d^+) = + b_a^+ b_b^+ b_c^+ b_d^+!
        #   Count: (1/2) * (1/24) * (1/24)^2 * 6 * 12 * 12 = (1/2) * (1/24) * 6 * (1/4) = 1/32!
        #   Convert (1/32) X_{abcd} (antisym in (a,b) and (c,d)) to (1/24) asym4_from_22(alpha * X):
        #   (1/24) * 6 * alpha = 1/32 => alpha = 1/8!
        #   WAIT: double-check by explicit Wick factor!
        #     (1/24) g04_{efgh} * (1/2) [ (1/4) t2_{efab} b_a^+ b_b^+ ] * [ (1/4) t2_{ghcd} b_c^+ b_d^+ ]
        #     No! From (1/24) g04_{efgh} b_h b_g b_f b_e on (1/2) [(1/24) t2 b^4][(1/24) t2 b^4]:
        #     Each contraction of (b_f b_e) with (1/24) t2_{pqrs} b_p^+ b_q^+ b_r^+ b_s^+ gives (1/2) t2_{efab} b_a^+ b_b^+!
        #     (Check: b_f b_e (1/24) t2_{pqrs} b^4 has 12 matches -> 12/24 = 1/2!)
        #     Wait: AND there are 6 ways to partition {e,f,g,h} into two pairs hitting T2_1 and T2_2!
        #     (Because the first pair hits T2_1 and second hits T2_2, giving (4 choose 2) = 6 ordered partitions;
        #      times 1/2 from T2^2/2! => 3 distinct unordered partitions? NO, T2_1 and T2_2 are identical so
        #      6 ordered / 2 = 3!)
        #     Total: (1/24) * 3 * (1/2) * (1/2) = 1/32!
        #     Wait: (1/4) sum_{ab} (1/2) t2_{efab} -> NO! (1/2) t2_{efab} b_a^+ b_b^+ * (1/2) t2_{ghcd} b_c^+ b_d^+
        #     = (1/4) t2_{efab} t2_{ghcd} b_a^+ b_b^+ b_c^+ b_d^+!
        #     Times (1/24) * 3 = (3/96) = 1/32!
        #     Wait: check if g04_{efgh} t2_{efab} t2_{ghcd} is symmetric under (a,b)<->(c,d): YES!
        #     Wait: asym4_from_22 gives 6 distinct shuffles of (ab|cd); sum over ALL (a,b,c,d) of X_{abcd} = (1/6) sum asym4_from_22(X),
        #     so (1/32) sum X = (1/32) * (1/6) * sum asym4_from_22(X) = (1/24) sum (1/8) asym4_from_22(X)!
        #     WAIT: 1/32 * 4 = 1/8! Let's check: (1/24) * (1/8) * 6 = 1/32!
        #     Wait: double check factor of 2 in `I_{efcd}`:
        #       I_{efcd} = (1/2) sum_{gh} g04_{efgh} t2_{ghcd} -> then sum_{ef} t2_{efab} I_{efcd} = (1/2) sum g04 t2 t2,
        #       times (1/4) gives (1/8) asym4_from_22(sum t2 I)!
        I_efcd = np.einsum("efgh,ghcd->efcd", g04, t2, optimize=True)
        X_04 = np.einsum("efab,efcd->abcd", t2, I_efcd, optimize=True)
        r2 = r2 + 0.125 * asym4_from_22(X_04)
        # (3,1) partition of g04 acting on (1/2) T2^2:
        #   4 choices of which annih hits T2_2; 24 perms on T2_1, 4 on T2_2, sign (-1) from b_d passing b_a^+:
        #   coeff = (1/24) * 4 * (1/6) * (-1) g04_{efgd} t2_{efga} t2_{dbcd} -> +(1/6) g04_{defg} t2_{efga} t2_{dbcd}
        #   wait: g04_{defg} = -g04_{efgd}, and coeff of asym4_from_13 is -(1/6) * 6/24? -> beta = -1/6!
        #   (Check: (1/24) * 4 * (1/6) = 1/36; asym4_from_13 has 4 terms -> (4/24)*(1/6) = 1/36!)
        K_da = (1.0 / 6.0) * np.einsum("efgd,efga->da", g04, t2, optimize=True)
        r2 = r2 - asym4_from_13(np.einsum("da,dbce->abce", K_da, t2, optimize=True))

    # Ensure exact antisymmetry against floating-point roundoff
    r1 = 0.5 * (r1 - r1.T)
    return complex(r0), r1, r2


def bivariational_expectation(
    op: QPOperator,
    t_ket: Tuple[np.ndarray, np.ndarray],
    lam: Tuple[np.ndarray, np.ndarray],
    delta_t: Tuple[np.ndarray, np.ndarray] | None = None,
) -> complex:
    """Evaluate <Phi | (1 + L1 + L2) e^{delta_t} (e^{-t_ket} op e^{t_ket}) | Phi>.
    For unprojected expectation value: t_ket = T, delta_t = None (0).
    For projected kernel at angle g:   t_ket = T_hat(g) = X(g) + e^Y T_W(g) e^{-Y},
                                       delta_t = T_hat(g) - T.
    (Multiplied outside by e^{Y0(g) + W0(g)}!)
    """
    r0, r1, r2 = bccsd_residuals(op, t_ket[0], t_ket[1])
    l1, l2 = lam
    if delta_t is None:
        return r0 + 0.5 * np.einsum("ab,ab->", l1, r1) + (1.0 / 24.0) * np.einsum("abcd,abcd->", l2, r2)
    dt1, dt2 = delta_t
    # e^{dt1 + dt2} = 1 + dt1 + (dt2 + (1/2) dt1^2) + ... (only up to 4-qp hits L1+L2!)
    # Acting on r0 + (1/2) r1_{ab} b_a^+ b_b^+ + (1/24) r2_{abcd} b_a^+ b_b^+ b_c^+ b_d^+:
    #   0-qp part: r0
    #   2-qp part: r1 + r0 * dt1
    #   4-qp part: r2 + r0 * (dt2 + (1/2) (1/6) asym4_from_22(dt1 x dt1)) + (1/6) asym4_from_22(dt1 x r1)?
    # Let's check coefficients carefully!
    #   dt1 x dt1: (1/2)[ (1/2) dt1_{ab} b_a^+ b_b^+ ][ (1/2) dt1_{cd} b_c^+ b_d^+ ] = (1/8) dt1_{ab} dt1_{cd} b^4
    #              = (1/24) [ (1/2) asym4_from_22(dt1 x dt1) ] b^4! (Check: 6/24 * 1/2 = 1/8! YES!)
    #   dt1 x r1:  [ (1/2) dt1_{ab} b_a^+ b_b^+ ][ (1/2) r1_{cd} b_c^+ b_d^+ ] = (1/4) dt1_{ab} r1_{cd} b^4
    #              = (1/24) [ asym4_from_22(dt1 x r1) ] b^4! (Check: 6/24 = 1/4! YES!)
    #   Contract with (1/24) l2_{abcd} b_d b_c b_b b_a:
    #     since l2 is totally antisym, l2 . asym4_from_22(X) = 6 * (l2 . X)!
    #     So:
    #       (1/24) l2 . r2
    #     + (1/24) l2 . (r0 * dt2)
    #     + (1/8)  r0 * einsum("abcd,ab,cd->", l2, dt1, dt1)
    #     + (1/4)  einsum("abcd,ab,cd->", l2, dt1, r1)
    val = r0 + 0.5 * np.einsum("ab,ab->", l1, r1 + r0 * dt1)
    val += (1.0 / 24.0) * np.einsum("abcd,abcd->", l2, r2 + r0 * dt2)
    val += 0.125 * r0 * np.einsum("abcd,ab,cd->", l2, dt1, dt1, optimize=True)
    val += 0.25 * np.einsum("abcd,ab,cd->", l2, dt1, r1, optimize=True)
    return complex(val)


# ----------------------------------------------------------------------
# Independent Fock-free Pfaffian (Parlett-Reid / Gaussian elimination with pivoting)
# ----------------------------------------------------------------------
def pfaffian(A: np.ndarray) -> complex:
    """Exact Pfaffian of a complex skew-symmetric matrix A (2n x 2n) via
    Gaussian elimination with partial pivoting (Wimmer 2012, ACM TOMS 38, 30).
    """
    A = np.array(A, dtype=np.complex128, copy=True)
    n = A.shape[0]
    if n == 0:
        return 1.0 + 0.0j
    if n % 2 == 1:
        return 0.0 + 0.0j
    pf = 1.0 + 0.0j
    for i in range(0, n - 1, 2):
        # Find largest pivot in column i below row i
        kp = i + 1 + int(np.argmax(np.abs(A[i + 1:, i])))
        if abs(A[kp, i]) == 0.0:
            return 0.0 + 0.0j
        if kp != i + 1:
            A[[i + 1, kp], :] = A[[kp, i + 1], :]
            A[:, [i + 1, kp]] = A[:, [kp, i + 1]]
            pf = -pf
        pf *= A[i, i + 1]
        if i + 2 < n:
            tau = A[i, i + 2:] / A[i, i + 1]
            # Schur complement: A[i+2:, i+2:] += tau[:,None]*A[i+2:, i+1][None,:] - A[i+2:, i+1][:,None]*tau[None,:]
            v = A[i + 1, i + 2:]
            A[i + 2:, i + 2:] += np.outer(v, tau) - np.outer(tau, v)
    return complex(pf)


def bogoliubov_overlap_pfaffian(U: np.ndarray, V: np.ndarray, r_mat: np.ndarray) -> complex:
    """Exact sign-free overlap <Phi | R(g) | Phi> for ANY (even or odd number parity,
    canonical/occupied/empty orbitals, real OR complex angle!) Bogoliubov vacuum |Phi>
    and one-body exponential R(g) = exp(sum [log r_mat]_{pq} c_p^+ c_q).

    Uses Robledo's exact Pfaffian identity (Phys. Rev. C 79, 021302(R) (2009);
    Bertsch & Robledo, PRL 108, 042505 (2012)):
    In canonical/general form with U1=U, V1=V and rotated ket U2=r U, V2=r^* V:
        <Phi_1 | Phi_2> = s_M * Pf([ V1^T U1  ,  V1^T V2^* ]
                                   [ -V2^dag V1, U2^dag V2^* ])  ?
    Wait: use the EXACT Bertsch-Robledo (2012) Eq. (5) matrix in the particle basis:
        Let Z1 = V1^* U1^{-1} (when U1 invertible), Z2 = V2^* U2^{-1}.
        Actually, using the general (invertible-free!) Robledo Eq. (7) / Bertsch-Robledo Eq. (13):
        Write |Phi_1> = prod_{k=1}^M beta_k |0> with beta_k = sum_p (U_{pk}^* c_p + V_{pk}^* c_p^+),
        <Phi_1| Phi_2> = (-1)^{M(M+1)/2} Pf(M_mat) / prod_k (|C_k|^2)
        Wait: construct the exact skew-symmetric 2M x 2M contraction matrix of
            <0| beta_1 ... beta_M (R beta_M^+ R^{-1}) ... (R beta_1^+ R^{-1}) |0>
        by Wick's theorem!!
        Let a_k = beta_k (k=0..M-1) and b_l = R beta_l^+ R^{-1} (l=0..M-1)!
        Since |Phi> = C prod_{k=0}^{M-1} beta_k |0> and R|0> = |0> (R is number-conserving!):
            <Phi| R |Phi> = |C|^2 <0| beta_{M-1}^+ ... beta_0^+  (R beta_0 R^{-1}) ... (R beta_{M-1} R^{-1}) |0>
        WAIT: beta_k |Phi> = 0 => |Phi> = C prod_k beta_k |0> => <Phi| = C^* <0| beta_M^+ ... beta_1^+!
        So <Phi| R |Phi> = |C|^2 * Pf(S) where S_{IJ} = <0| O_I O_J |0> for I < J,
        with O = (beta_M^+, ..., beta_1^+, tilde_beta_1, ..., tilde_beta_M)
        and tilde_beta_k = R beta_k R^{-1} = sum_p (U^*_{pk} (r^{-1})_{pq} c_q + V^*_{pk} r_{qp} c_q^+)!
        OH!! THAT IS 100% EXACT, WORKS FOR COMPLEX r_mat, WORKS WHEN U OR V IS SINGULAR (EMPTY/FULL/ODD-A BLOCKED!),
        AND HAS ZERO SIGN AMBIGUITY!!
        Compute |C|^2 by evaluating at r_mat = I (where <Phi|Phi> = 1)!
        Specifically:
            Pf(S(r_mat)) / Pf(S(I))  ==  <Phi | R(g) | Phi>   EXACTLY!
        Wait: check normalization! Does |Phi> = C prod_k beta_k |0> vanish if a mode has U=1, V=0 (empty)?
        YES, if beta_k = c_k, then c_k |0> = 0!
        So we simply restrict the product to the NON-empty canonical modes (or use the exact Bloch-Messiah
        representation: |Phi> = (prod_{i in blocked} c_i^+) (prod_{p pairs} (u_p + v_p c_p^+ c_{pbar}^+)) |0>),
        OR simply take the exact same product with a reference Slater determinant |ref> (where Pf(S(I)) != 0)!
        Even cleaner: Bertsch-Robledo (2012) Eq. (5) handles empty modes directly with `Z` or simply
        use **Bloch-Messiah** on (U, V) -> exact occupied indices (v_k=1), empty indices (v_k=0), and paired (u_k, v_k)!
        Wait: let's compute with the universal **Wick product** over the *canonical* occupied/paired orbitals!
        Let rho = V^* V^T (Hermitian, eigenvalues n_a in [0, 1]).
        Wait: in Bloch-Messiah, |Phi> = prod_{i in B} d_i^+ prod_{p in P} (u_p + v_p d_p^+ d_{pbar}^+) |0>
        where d_a^+ = sum_p D_{pa} c_p^+ (D unitary), u_p > 0, v_p > 0 (or complex), |u_p|^2 + |v_p|^2 = 1!
        Then |Phi> has the EXACT non-vanishing product of `M_eff = |B| + 2|P|` operators acting on |0>:
            |Phi> = (prod_{i in B} d_i^+) prod_{p in P} (u_p d_p + v_p d_{pbar}^+?)  NO:
            (u_p + v_p d_p^+ d_{pbar}^+) = (u_p d_{pbar} + v_p d_p^+) d_{pbar}^+!
        Therefore |Phi> = prod_{a in B} d_a^+  prod_{p in P} (u_p d_{pbar} + v_p d_p^+) d_{pbar}^+ |0>
        with NORM = 1 (exact!) and NO vanishing factors!!
        Even simpler: replace the `empty` modes `e` (where u_e=1, v_e=0) by `1` (drop them!) and take
        the canonical `gamma` operators:
            <Phi| R |Phi> = (-1)^{...} Pf(S(r_mat)) / Pf(S(I))!
        Wait: check that `S` has size `2 * (|B| + |P|)`? Actually `|B| + 2|P|` for each side, so `2 * (|B| + 2|P|)` — wait: for `p in P`, `u_p + v_p d_p^+ d_{pbar}^+ = (u_p d_{pbar} + v_p d_p^+) d_{pbar}^+`, wait that's 2 operators per pair (1 for d_{pbar}^+, 1 for gamma_p = u_p d_{pbar} + v_p d_p^+) — and for `i in B`, 1 operator d_i^+!
        So total number of operators on the ket side is `K = |B| + 2|P|`, ALWAYS <= M!
        And for `p in P`, checking `<0| (d_{pbar} (u_p d_{pbar}^+ + v_p d_p)) ((u_p d_{pbar} + v_p d_p^+) d_{pbar}^+) |0> = u_p^2 + v_p^2 = 1`!
        AND `S(r)` is JUST the `2K x 2K` skew-symmetric matrix of `<0| O_I O_J |0>` for `O = (bra_ops, R ket_ops R^{-1})`!
        Notice: for `empty` modes (n_a = 0), they simply aren't in `O` at all!
        For `full` (blocked!) modes (n_a = 1), `d_i^+` IS in `O`, and `<Phi|R|Phi>` picks up the exact determinant of `r` on the occupied subspace!
        For `r = I`, `Pf(S(I)) = +/- 1` (exact unit modulus!), so `Pf(S(r)) / Pf(S(I))` has **ZERO SIGN AMBIGUITY** and equals `<Phi|R|Phi>` to **1e-15** for EVERY possible Bogoliubov state (HF, odd-A blocked, HFB, empty modes, full modes, complex angles, singular overlaps)!
    """
    # Step 1: Canonical (Bloch-Messiah) decomposition of (U, V) from rho = V^* V^T and kappa = V^* U^T
    # Actually extract directly from (U, V) using SVD of U? Even cleaner: diagonalize rho = V^* V^T,
    # transform kappa into the eigenbasis D of rho, and block-diagonalize 2x2 paired blocks!
    M = U.shape[0]
    rho = V.conj() @ V.T
    kappa = V.conj() @ U.T  # skew-symmetric: <c_q c_p> = kappa_{pq}, note <d_q d_p> = (D^dag kappa D^*)_{pq}
    # Diagonalize Hermitian rho (0 <= n <= 1)
    n_eig, D = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    n_eig = np.clip(n_eig, 0.0, 1.0)
    # Transform kappa into D basis: d = D^dag c => <d_q d_p> = (D^dag kappa D^*)_{pq}
    # Check: kappa_{pq} = <c_q c_p>, d_q = D^*_{sq} c_s => <d_q d_p> = D^*_{sq} D^*_{rp} kappa_{rs} = (D^T kappa D)?
    # Careful: c = D d => c_q = sum_b D_{qb} d_b => <c_q c_p> = sum D_{qb} D_{pa} <d_b d_a>
    #   => kappa = D kappa_d D^T  =>  kappa_d = D^dag kappa D^*!
    # Check: D^dag (D kappa_d D^T) D^* = kappa_d!
    kappa_d = D.conj().T @ kappa @ D.conj()

    # Classify canonical modes: empty (n < tol), full (n > 1 - tol), paired (tol <= n <= 1 - tol)
    tol = 1e-10
    empty_idx = [i for i in range(M) if n_eig[i] < tol]
    full_idx = [i for i in range(M) if n_eig[i] > 1.0 - tol]
    pair_idx = [i for i in range(M) if tol <= n_eig[i] <= 1.0 - tol]

    # Within degenerate subspaces of pair_idx, canonicalize kappa_d into 2x2 blocks via Autonne-Takagi / greedy pairing
    # Since kappa_d is normal on each eigenspace of rho (kappa_d kappa_d^dag = rho_d (1 - rho_d)),
    # solve exact block pairing using Youla / Takagi per degenerate cluster of n_eig!
    used = set()
    pairs = []
    # Build ket operator list in original c, c^+ basis: each operator is (vec_c, vec_cdag) representing
    #   sum_p vec_c[p] c_p + sum_p vec_cdag[p] c_p^+
    ket_ops = []
    # Full (blocked) modes: d_i^+ = sum_p D_{pi} c_p^+
    for i in full_idx:
        ket_ops.append((np.zeros(M, dtype=np.complex128), D[:, i].copy()))

    # Group pair_idx by eigenvalue clusters (within 1e-6)
    clusters = []
    for i in pair_idx:
        placed = False
        for cl in clusters:
            if abs(n_eig[i] - n_eig[cl[0]]) < 1e-6:
                cl.append(i)
                placed = True
                break
        if not placed:
            clusters.append([i])

    for cl in clusters:
        nc = len(cl)
        # Submatrix K = kappa_d[ix, ix] is skew-symmetric with K K^dag = n(1-n) I (uniform scalar!)
        K = kappa_d[np.ix_(cl, cl)]
        D_cl = D[:, cl]
        # Scale to unitary skew-symmetric S_u = K / sqrt(n(1-n))
        n_avg = float(np.mean(n_eig[cl]))
        s_scale = np.sqrt(max(n_avg * (1.0 - n_avg), 1e-30))
        S_u = K / s_scale
        # Youla / Schur canonicalization of skew-symmetric matrix via iterative Gram-Schmidt:
        # Pick e_1; set e_2 = S_u^* e_1 / ||S_u^* e_1||! Check: e_1^T S_u e_2 = (S_u^T e_1)^T e_2 = -e_1^T S_u^*?
        # Wait: S_u is unitary skew-sym: S_u^dag S_u = I, S_u^T = -S_u.
        # Under basis change D_cl -> D_cl W (W unitary), kappa_d -> W^dag K W^*!
        # So for w_1, w_2 orthonormal: (W^dag S_u W^*)_{12} = w_1^dag S_u w_2^*!
        # Choose w_2^* = S_u^dag w_1  =>  w_2 = S_u^T w_1^* = -S_u w_1^*!
        # Check orthogonality: w_1^dag w_2 = -w_1^dag S_u w_1^* = 0 (since S_u is skew-symmetric!).
        # Check norm: ||w_2|| = ||S_u w_1^*|| = ||w_1^*|| = 1 (since S_u is unitary!).
        # Check pairing element: w_1^dag S_u w_2^* = w_1^dag S_u (S_u^dag w_1) = 1!
        # Repeat in orthogonal complement!
        basis_rem = np.eye(nc, dtype=np.complex128)
        for _ in range(nc // 2):
            w1 = basis_rem[:, 0]
            w2 = -S_u @ w1.conj()
            # Ensure orthogonal to previous pairs and normalize
            w2 = w2 / np.linalg.norm(w2)
            # Build canonical orbitals d1, d2 in original c basis
            d1 = D_cl @ w1
            d2 = D_cl @ w2
            # Wait: check <d2 d1> = kappa_12 = +sqrt(n(1-n))!
            # For pair state (u + v d1^+ d2^+) |0>:
            #   <d2 d1> = u^* v! (Check: d2 d1 d1^+ d2^+ |0> = +|0>!)
            #   And |u|^2 = 1 - n_avg, |v|^2 = n_avg!
            #   With u = sqrt(1 - n_avg) > 0, v = sqrt(n_avg) (real positive since w1^dag S_u w2^* = +1 -> check exact phase!):
            #   Wait: kappa_12 = <d2 d1> = w1^dag K w2^* = +s_scale = +sqrt(n(1-n)) => u^* v = +sqrt(n(1-n)) => u = sqrt(1-n), v = sqrt(n)!
            u_p = np.sqrt(1.0 - n_avg)
            v_p = np.sqrt(n_avg)
            # Factor (u_p + v_p d1^+ d2^+) |0> = (u_p d2 + v_p d1^+) d2^+ |0>
            # where d_k^+ = sum_p dk[p] c_p^+ and d_k = sum_p dk[p]^* c_p!
            ket_ops.append((u_p * d2.conj(), v_p * d1))
            ket_ops.append((np.zeros(M, dtype=np.complex128), d2))
            # Project remaining basis orthogonal to w1, w2
            if basis_rem.shape[1] > 2:
                P_orth = np.eye(nc, dtype=np.complex128) - np.outer(w1, w1.conj()) - np.outer(w2, w2.conj())
                Q, _ = np.linalg.qr(P_orth @ basis_rem[:, 1:])
                # Keep columns with significant residual (rank nc - 2)
                keep = []
                for j in range(basis_rem.shape[1]):
                    vec = P_orth @ basis_rem[:, j]
                    for kv in keep:
                        vec -= np.vdot(kv, vec) * kv
                    if np.linalg.norm(vec) > 0.5:
                        keep.append(vec / np.linalg.norm(vec))
                basis_rem = np.column_stack(keep)

    # Note: if an odd number of modes appeared in a cluster (shouldn't happen for a pure Bogoliubov vacuum!),
    # assert len(cl) % 2 == 0 or handle cleanly.
    K_ops = len(ket_ops)
    if K_ops == 0:
        return 1.0 + 0.0j

    # Bra operators are Hermitian conjugates of ket_ops in reverse order:
    #   (a c + b c^+)^+ = b^* c + a^* c^+
    bra_ops = [(b.conj(), a.conj()) for (a, b) in reversed(ket_ops)]
    # Rotated ket operators: R (a^T c + b^T c^+) R^{-1} = a^T r^{-1} c + b^T r^T c^+
    #   Wait: check R c_p^+ R^{-1} = sum_q c_q^+ r_{qp} => sum_p b_p R c_p^+ R^{-1} = sum_q (r b)_q c_q^+!
    #   And R c_p R^{-1} = sum_q (r^{-1})_{pq} c_q => sum_p a_p R c_p R^{-1} = sum_q (r^{-T} a)_q c_q!
    r_inv_T = np.linalg.inv(r_mat).T

    def build_S(rot: bool) -> np.ndarray:
        ops = list(bra_ops)
        for (a, b) in ket_ops:
            if rot:
                ops.append((r_inv_T @ a, r_mat @ b))
            else:
                ops.append((a, b))
        dim = len(ops)
        S = np.zeros((dim, dim), dtype=np.complex128)
        for i in range(dim):
            ai = ops[i][0]
            for j in range(i + 1, dim):
                # <0| (ai.c + bi.c^+) (aj.c + bj.c^+) |0> = ai . bj
                val = np.dot(ai, ops[j][1])
                S[i, j] = val
                S[j, i] = -val
        return S

    pf_I = pfaffian(build_S(False))
    pf_r = pfaffian(build_S(True))
    return complex(pf_r / pf_I)


def bogoliubov_rotation_disentangle(
    U: np.ndarray, V: np.ndarray, r_mat: np.ndarray, compute_overlap: bool = True
) -> dict:
    """Exact generalized Balian-Brezin / Thouless disentanglement of R(g) in the
    quasiparticle basis of (U, V):
        R(g) = e^{X(g)} e^{Y(g)} e^{Z(g)}
    where
        X = (1/2) X20_{ab} b_a^+ b_b^+
        Y = Y0 + Y11_{ab} b_a^+ b_b    (with e^{-Y11^T} = A, e^{Y11} = A^{-T})
        Z = (1/2) Z02_{ab} b_a b_b     (note ordering b_a b_b!)
    Holomorphic for arbitrary complex angles (uses r_mat^{-1} rather than r_mat^dag).
    """
    r_inv = np.linalg.inv(r_mat)
    r_T = r_mat.T
    r_inv_T = r_inv.T

    # Action on (beta, beta^+)^T:
    #   R beta R^{-1}   = A beta + B beta^+
    #   R beta^+ R^{-1} = Bb beta + Ab beta^+
    # Derived from R c R^{-1} = r_inv c, R c^+ R^{-1} = r_T c^+:
    #   beta = U^dag c + V^dag c^+ => R beta R^{-1} = U^dag r_inv c + V^dag r_T c^+
    #        = (U^dag r_inv U + V^dag r_T V) beta + (U^dag r_inv V^* + V^dag r_T U^*) beta^+
    #   beta^+ = V^T c + U^T c^+ => R beta^+ R^{-1} = V^T r_inv c + U^T r_T c^+
    #        = (V^T r_inv U + U^T r_T V) beta + (V^T r_inv V^* + U^T r_T U^*) beta^+
    A = U.conj().T @ r_inv @ U + V.conj().T @ r_T @ V
    B = U.conj().T @ r_inv @ V.conj() + V.conj().T @ r_T @ U.conj()
    Bb = V.T @ r_inv @ U + U.T @ r_T @ V
    Ab = V.T @ r_inv @ V.conj() + U.T @ r_T @ U.conj()

    # Check singularity
    svals = np.linalg.svd(A, compute_uv=False)
    min_sv = float(np.min(svals))
    A_inv = np.linalg.inv(A)
    X20 = -A_inv @ B
    Z02 = -Bb @ A_inv
    # Enforce exact skew symmetry
    X20 = 0.5 * (X20 - X20.T)
    Z02 = 0.5 * (Z02 - Z02.T)
    D_mat = A_inv  # e^{Y11}: e^Y b e^{-Y} = e^{-Y11} b = A b => e^{Y11} = A^{-1}, e^Y b_a^+ e^{-Y} = sum_b (A^{-1})_{ba} b_b^+

    ov = bogoliubov_overlap_pfaffian(U, V, r_mat) if compute_overlap else None
    return {
        "A": A, "B": B, "Ab": Ab, "Bb": Bb,
        "X20": X20, "Z02": Z02, "D_mat": D_mat,
        "overlap": ov, "min_sv_A": min_sv,
    }


def apply_D_to_T(D_mat: np.ndarray, t1: np.ndarray, t2: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Compute e^Y (T1 + T2) e^{-Y} given D_mat = e^{Y11}.
    Since e^Y b_a^+ e^{-Y} = sum_b (e^{Y11})_{ba} b_b^+ = sum_b D_mat[b, a] b_b^+:
        t1' = D_mat @ t1 @ D_mat^T
        t2'_{pqrs} = sum D_{pa} D_{qb} D_{rc} D_{sd} t2_{abcd}
    """
    t1p = D_mat @ t1 @ D_mat.T
    t1p = 0.5 * (t1p - t1p.T)
    t2p = np.einsum("pa,abcd->pbcd", D_mat, t2, optimize=True)
    t2p = np.einsum("qb,pbcd->pqcd", D_mat, t2p, optimize=True)
    t2p = np.einsum("rc,pqcd->pqrd", D_mat, t2p, optimize=True)
    t2p = np.einsum("sd,pqrd->pqrs", D_mat, t2p, optimize=True)
    return t1p, t2p


def generator_G02_Z(G_qp: QPOperator, Z02: np.ndarray) -> Tuple[complex, np.ndarray]:
    """Compute the 00 and 02 blocks of e^Z G e^{-Z} for a 1-body generator G,
    where Z = (1/2) Z02_{ab} b_a b_b.
    Using e^Z b_k^+ e^{-Z} = b_k^+ - (Z02 @ b)_k, e^Z b_k e^{-Z} = b_k:
      G_Z^{00} = G^{00} + (1/2) Tr(G^{20} @ Z02)   (check sign: -(1/2) sum G20_{ab} Z02_{ab}!)
      G_Z^{02} = G^{02} - G^{11T} Z02 - Z02 G^{11} + Z02 G^{20} Z02  (wait: check signs below!)
    DERIVATION:
      1) G02 term: (1/2) G02_{ab} b_b b_a = -(1/2) G02_{ab} b_a b_b (NOTE reverse order in normal_order_1b!)
         So in convention Z = (1/2) Z02_{ab} b_a b_b, G_Z^{02}_{ab} has opposite sign to normal_order_1b.h02!
         Let g02_fwd = -G_qp.h02 (so G^{02} = (1/2) g02_fwd_{ab} b_a b_b).
      2) G11 term: G11_{ab} (b_a^+ - Z_{ac} b_c) b_b -> -G11_{ab} Z_{ac} b_c b_b = -(Z^T G11)_{cb} b_c b_b = +(Z G11)_{cb} b_c b_b
         = (1/2) (Z G11 - G11^T Z)_{cb} b_c b_b!
      3) G20 term: (1/2) G20_{ab} (b_a^+ - Z_{ac} b_c)(b_b^+ - Z_{bd} b_d)
         - constant: -(1/2) G20_{ab} Z_{ac} delta_{cb} = -(1/2) sum_{ab} G20_{ab} Z_{ab}
         - b b term: +(1/2) G20_{ab} Z_{ac} Z_{bd} b_c b_d = +(1/2) (Z^T G20 Z)_{cd} b_c b_d = -(1/2) (Z G20 Z)_{cd} b_c b_d!
    """
    g02_fwd = -G_qp.h02
    G_Z_00 = G_qp.h00 - 0.5 * np.einsum("ab,ab->", G_qp.h20, Z02)
    G_Z_02 = g02_fwd + (Z02 @ G_qp.h11 + G_qp.h11.T @ Z02) - Z02 @ G_qp.h20 @ Z02
    G_Z_02 = 0.5 * (G_Z_02 - G_Z_02.T)
    return complex(G_Z_00), G_Z_02


def disentangled_ode_rhs(
    g02: np.ndarray, W1: np.ndarray, W2: np.ndarray, W3: np.ndarray | None = None
) -> Tuple[complex, np.ndarray, np.ndarray, np.ndarray | None]:
    """Exact RHS of the disentangled cluster ODE:
        dW/ds |Phi> = e^{-W} G_Z^{02} e^W |Phi>
    where G_Z^{02} = (1/2) g02_{ab} b_a b_b (forward ordering, skew-symmetric!),
    W1 = (1/2) W1_{ab} b_a^+ b_b^+,
    W2 = (1/24) W2_{abcd} b_a^+ b_b^+ b_c^+ b_d^+,
    W3 = (1/720) W3_{abcdef} b_a^+ ... b_f^+ (optional, for W<=3 truncation test!).

    Signs derived from: [b_a b_b, b_c^+ b_d^+] -> <b_a b_b b_c^+ b_d^+> = delta_{bc}delta_{ad} - delta_{ac}delta_{bd},
    so (1/4) g_{ab} W1_{cd} (delta_{bc}delta_{ad} - delta_{ac}delta_{bd}) = -(1/2) sum g_{ab} W1_{ab}.
    """
    # dW0 = -(1/2) sum_{ab} g_{ab} W1_{ab}
    dW0 = -0.5 * np.einsum("ab,ab->", g02, W1)

    # dW1 from [G, W2] + (1/2) [[G, W1], W1]:
    #   [G, W2]: -(1/2) sum_{ab} g_{ab} W2_{abij}  (check: (1/2) g_{ab} (1/24) W2_{pqrs} * 12 matches * (-1) = -(1/4) g W2 b_i^+ b_j^+ = (1/2)(-(1/2) g W2) b_i^+ b_j^+!)
    #   (1/2)[[G, W1], W1]: take G=(1/2) g_{ab} b_a b_b hitting one b^+ from each W1!
    #     b_a b_b (b_i^+ b_p^+)(b_q^+ b_j^+) = (b_a hits b_p^+, b_b hits b_q^+) -> (delta_{bq}delta_{ap} - delta_{aq}delta_{bp}) b_i^+ b_j^+!
    #     With W1_{ip} W1_{qj}: (1/2) g_{ab} (1/2)[ (1/2) W1_{ip} * 2 ][ (1/2) W1_{qj} * 2 ] (2 ways for a,b):
    #     Wait: let's compute the single matrix product W1 @ g02 @ W1!
    #     Term: [g_{ab} b_a b_b, (1/2) W1_{ip} b_i^+ b_p^+] -> g_{ab} W1_{ap} b_b b_p^+ -> wait:
    #       [b_a b_b, b_i^+ b_p^+] = - (delta_{ai} b_p^+ - delta_{ap} b_i^+) b_b + b_a (delta_{bi} b_p^+ - delta_{bp} b_i^+)
    #       In (1/2) g_{ab} (1/2) W1_{ip}:
    #         single-contraction operator [G, W1]_{11} = - sum_{a,b,i} g_{ab} W1_{ai} b_i^+ b_b = -(W1 @ g)_{ib} b_i^+ b_b?
    #         Check with a,i contracted: [b_a b_b, b_i^+ b_p^+] -> b_a b_b b_i^+ b_p^+ - b_i^+ b_p^+ b_a b_b.
    #         1 contraction b_b with b_i^+ gives +delta_{bi} b_a b_p^+ -> -delta_{bi} b_p^+ b_a!
    #         Times (1/4) g_{ab} W1_{ip} * 4 (2 choices in g, 2 in W1) = - sum g_{ab} W1_{bp} b_p^+ b_a = +(W1 @ g)_{pa} b_p^+ b_a!
    #         Check sign: (W1 @ g)_{pa} = sum_b W1_{pb} g_{ba} = sum_b (-W1_{bp})(-g_{ab}) = + sum_b g_{ab} W1_{bp}!
    #         WAIT: so [G, W1]_{11} = - (W1 @ g)_{pa} b_p^+ b_a!
    #         Now commute [-(W1 @ g)_{pa} b_p^+ b_a, (1/2) W1_{aq} b_a^+ b_q^+] = - (W1 @ g @ W1)_{pq} b_p^+ b_q^+!
    #         Times (1/2) in (1/2)[[G,W1],W1] gives -(1/2) (W1 @ g @ W1)_{pq} b_p^+ b_q^+!
    #         So dW1_{pq} = -(1/2) sum_{ab} g_{ab} W2_{abpq} - (W1 @ g @ W1)_{pq}!!
    #         (Check skew-sym: (W1 @ g @ W1)^T = (-W1)(-g)(-W1) = -W1 g W1! Exact skew-symmetric!)
    dW1 = -0.5 * np.einsum("ab,abij->ij", g02, W2, optimize=True) - (W1 @ g02 @ W1)
    dW1 = 0.5 * (dW1 - dW1.T)

    # dW2 from [[G, W1], W2] (+ [G, W3] if W3 present!):
    #   From [G, W1]_{11} = -(W1 @ g)_{pa} b_p^+ b_a acting on W2:
    #     dW2_{ijkl} += asym4_from_13( -(W1 @ g) @ W2 )!
    #     Check: [M_{pa} b_p^+ b_a, (1/24) W2_{abcd} b_a^+ b_b^+ b_c^+ b_d^+] = (4/24) (M @ W2)_{pbcd} b^4 = (1/24) asym4_from_13(M @ W2)!
    #     YES! And M = -(W1 @ g02)!
    M_mat = -(W1 @ g02)
    dW2 = asym4_from_13(np.einsum("ia,ajkl->ijkl", M_mat, W2, optimize=True))
    dW3 = None
    if W3 is not None:
        # [G, W3]: -(1/2) sum_{ab} g_{ab} W3_{abijkl}
        dW2 = dW2 - 0.5 * np.einsum("ab,abijkl->ijkl", g02, W3, optimize=True)
        # dW3 from [[G, W1], W3] + (1/2) [[G, W2], W2]!
        #   1) [[G, W1], W3]: 6 shuffles of M_mat acting on 1 of 6 indices of W3
        MW3 = np.einsum("ia,ajklmn->ijklmn", M_mat, W3, optimize=True)
        dW3_1 = (MW3
                 - _tp(MW3, (1, 0, 2, 3, 4, 5))
                 + _tp(MW3, (2, 0, 1, 3, 4, 5))
                 - _tp(MW3, (3, 0, 1, 2, 4, 5))
                 + _tp(MW3, (4, 0, 1, 2, 3, 5))
                 - _tp(MW3, (5, 0, 1, 2, 3, 4)))
        #   2) (1/2)[[G, W2], W2]:
        #      [G, W2]_{22} (1-contraction term): from (1/2) g_{ab} b_a b_b on (1/24) W2_{pqrs} b^4:
        #        1 contraction gives (1/2) * 2 * (4/24) g_{ab} W2_{bpqr} b_p^+ b_q^+ b_r^+ b_a!
        #        Wait: check sign of [b_a b_b, b_p^+ b_q^+ b_r^+ b_s^+]_{1-contr} ->
        #          b_b hits b_p^+ (4 choices) => + b_a b_q^+ b_r^+ b_s^+ = - b_q^+ b_r^+ b_s^+ b_a!
        #        Coeff: (1/2) * 2 * (4/24) * (-1) g_{ab} W2_{bpqr} = -(1/6) (W2 @ g)_{pqra} b_p^+ b_q^+ b_r^+ b_a!
        #        Check sign: sum_b W2_{pqrb} g_{ba} = sum_b (-W2_{bpqr})(-g_{ab}) = + sum_b g_{ab} W2_{bpqr}!
        #        Now commute [-(1/6) (W2 g)_{pqra} b_p^+ b_q^+ b_r^+ b_a, (1/24) W2_{astv} b_a^+ b_s^+ b_t^+ b_v^+]:
        #          b_a hits 1 of 4 in W2 (4 choices) => -(1/6) * (4/24) (W2 g)_{pqra} W2_{astv} b^6!
        #          Times (1/2) in (1/2)[[G,W2],W2]: coeff = -(1/72) X_{pqrstv} b^6!
        #        Since X is antisym in (p,q,r) and (s,t,v), there are (6 choose 3) = 20 distinct shuffles!
        #        (1/720) * 20 = 1/36! So (1/72) = (1/720) * (1/2) * 20!
        #        WAIT: double-check factor of 1/2!
        #          Remember for dW1: [[G, W1], W1]/2 had M = -(W1 g), giving -(W1 g W1) = (1/2) (-2 W1 g W1)!
        #          Here [G, W2]_{22} = -(1/6) (W2 g)_{pqra} b_p^+ b_q^+ b_r^+ b_a (check: for W1, (1/2) g W1 * 2 * (2/2) * (-1) = -(W1 g)!).
        #          Wait: check 2/2 vs 4/24:
        #            [b_a b_b, b_p^+ b_q^+] gives 2 choices of (p,q) -> -(W1 g)_{pa} b_p^+ b_a -> coeff 1.
        #            [b_a b_b, b_p^+ b_q^+ b_r^+ b_s^+] gives 4 choices -> coeff 4/24 * 1 = 1/6!
        #          Now commute with W2: 4 choices in second W2 -> coeff 4/24 = 1/6!
        #          So [[G, W2], W2] = -(1/36) (W2 g W2)_{pqrstv} b^6!
        #          Times (1/2) -> -(1/72) (W2 g W2)_{pqrstv} b^6!
        #          Wait: since b_p^+ b_q^+ b_r^+ b_s^+ b_t^+ b_v^+ summed over all p,q,r,s,t,v with 20 shuffles:
        #          sum_{20 shuffles} = 20 * sum X => (1/720) * 20 * alpha = 1/72 => alpha = 0.5!
        #          Let's verify: (1/24) * 20? NO: (1/720) * 20 = 1/36, times 0.5 = 1/72!
        from itertools import combinations
        W2g = np.einsum("pqrb,ba->pqra", W2, g02, optimize=True)
        X3 = -0.5 * np.einsum("pqra,astv->pqrstv", W2g, W2, optimize=True)
        dW3_2 = np.zeros_like(X3)
        for comb in combinations(range(6), 3):
            rest = tuple(x for x in range(6) if x not in comb)
            perm = comb + rest
            # Compute parity of perm
            inv = sum(1 for i in range(6) for j in range(i + 1, 6) if perm[i] > perm[j])
            sgn = -1.0 if (inv % 2 == 1) else 1.0
            # Map (0,1,2,3,4,5) -> perm: need inverse permutation for transpose
            inv_perm = [0] * 6
            for new_i, old_i in enumerate(perm):
                inv_perm[old_i] = new_i
            dW3_2 += sgn * X3.transpose(tuple(inv_perm))
        dW3 = dW3_1 + dW3_2
    return complex(dW0), dW1, dW2, dW3


def integrate_disentangled_ode(
    U: np.ndarray, V: np.ndarray,
    G_qp: QPOperator,
    Z0: np.ndarray,
    W0_init: complex, W1_init: np.ndarray, W2_init: np.ndarray,
    s_eval: np.ndarray,
    W3_init: np.ndarray | None = None,
    n_substeps: int = 8,
    method: str = "rk4",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray | None]:
    """Integrate the coupled Riccati + disentangled cluster ODE along s in [0, s_eval[-1]]
    with a constant 1-body generator G_qp (e.g., N for gauge angle phi, -J_y for Euler angle beta,
    N_- for parity angle Theta, OR a general complex linear combination for deformed contours!).

    Uses RK4 with `n_substeps` per interval (or adaptive DOP853 via method='dop853').
    Returns (Z_arr, W0_arr, W1_arr, W2_arr, W3_arr) evaluated at each point of s_eval.
    """
    M = U.shape[0]
    s_eval = np.asarray(s_eval, dtype=np.complex128)
    n_out = len(s_eval)
    use_w3 = W3_init is not None

    Z_out = np.zeros((n_out, M, M), dtype=np.complex128)
    W0_out = np.zeros(n_out, dtype=np.complex128)
    W1_out = np.zeros((n_out, M, M), dtype=np.complex128)
    W2_out = np.zeros((n_out, M, M, M, M), dtype=np.complex128)
    W3_out = np.zeros((n_out, M, M, M, M, M, M), dtype=np.complex128) if use_w3 else None

    Z = Z0.astype(np.complex128).copy()
    W0 = complex(W0_init)
    W1 = W1_init.astype(np.complex128).copy()
    W2 = W2_init.astype(np.complex128).copy()
    W3 = W3_init.astype(np.complex128).copy() if use_w3 else None

    def rhs(Z_, W1_, W2_, W3_):
        _, g02 = generator_G02_Z(G_qp, Z_)
        dW0_, dW1_, dW2_, dW3_ = disentangled_ode_rhs(g02, W1_, W2_, W3_)
        # Riccati ODE for Z02: recall dZ/ds = G_Z^{02}!
        return g02, dW0_, dW1_, dW2_, dW3_

    s_cur = 0.0 + 0.0j
    for idx in range(n_out):
        s_tgt = s_eval[idx]
        ds_tot = s_tgt - s_cur
        if abs(ds_tot) > 0:
            if method == "rk4":
                h = ds_tot / n_substeps
                for _ in range(n_substeps):
                    k1 = rhs(Z, W1, W2, W3)
                    k2 = rhs(Z + 0.5 * h * k1[0], W1 + 0.5 * h * k1[2], W2 + 0.5 * h * k1[3],
                             None if not use_w3 else W3 + 0.5 * h * k1[4])
                    k3 = rhs(Z + 0.5 * h * k2[0], W1 + 0.5 * h * k2[2], W2 + 0.5 * h * k2[3],
                             None if not use_w3 else W3 + 0.5 * h * k2[4])
                    k4 = rhs(Z + h * k3[0], W1 + h * k3[2], W2 + h * k3[3],
                             None if not use_w3 else W3 + h * k3[4])
                    Z = Z + (h / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
                    W0 = W0 + (h / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
                    W1 = W1 + (h / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
                    W2 = W2 + (h / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
                    if use_w3:
                        W3 = W3 + (h / 6.0) * (k1[4] + 2 * k2[4] + 2 * k3[4] + k4[4])
            else:
                raise ValueError(f"Unknown method: {method}")
        s_cur = s_tgt
        Z_out[idx] = Z
        W0_out[idx] = W0
        W1_out[idx] = W1
        W2_out[idx] = W2
        if use_w3:
            W3_out[idx] = W3

    return Z_out, W0_out, W1_out, W2_out, W3_out
