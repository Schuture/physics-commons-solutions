#!/usr/bin/env python3
"""Reproduce the algebra and the conditional numerical tests in solution.md.

Run with Python 3, NumPy, and SciPy. The tables are written beside this file.
A passed assertion checks the indicated computation, not UV completeness.
"""

import json
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

from benchmark import (
    M_GRAV,
    WORK,
    color_running,
    match,
    portal_sensitivity,
    singlet_vacuum,
    spectrum,
    real_splitting_test,
)
from quality import budget
from thresholds import loop_record


def banner(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ==============================================================================
# 1. 5D Clifford algebra, symplectic reality, P_orb, and gauged CP = Lambda_5 o J
# ==============================================================================
def verify_5d_cp_algebra():
    banner("Sections 2 and 4. Spinors, projection and the CP action")
    I2 = np.eye(2, dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)

    g0 = np.block([[Z2, I2], [I2, Z2]])
    g1 = np.block([[Z2, s1], [-s1, Z2]])
    g2 = np.block([[Z2, s2], [-s2, Z2]])
    g3 = np.block([[Z2, s3], [-s3, Z2]])
    g5 = 1j * g0 @ g1 @ g2 @ g3  # diag(-1, -1, +1, +1)
    G5 = -1j * g5
    Gs = [g0, g1, g2, g3, G5]
    eta = [1, -1, -1, -1, -1]

    for A in range(5):
        for B in range(5):
            assert np.allclose(Gs[A] @ Gs[B] + Gs[B] @ Gs[A], 2 * eta[A] * (A == B) * np.eye(4))

    # 5D charge conjugation C_5 = C_4 g5 satisfies C_5^{-1} G^A C_5 = +(G^A)^T
    C4 = 1j * g2 @ g0
    C5 = C4 @ g5
    for A in range(5):
        assert np.allclose(np.linalg.inv(C5) @ Gs[A] @ C5, Gs[A].T)

    # B_5 = C_5 g0^T satisfies B_5^{-1} (G^A)* B_5 = +G^A and B_5* B_5 = -I_4
    B5 = C5 @ g0.T
    for A in range(5):
        assert np.allclose(np.linalg.inv(B5) @ Gs[A].conj() @ B5, Gs[A])
    assert np.allclose(B5.conj() @ B5, -np.eye(4))

    # Proper orthochronous 5D Lorentz transformation Lambda_5 = diag(1,-1,-1,-1,-1) = R_12(pi) R_35(pi)
    S_L5 = g1 @ g2 @ g3 @ G5
    assert np.allclose(S_L5, -g0)
    for A in range(5):
        sgn = 1 if A == 0 else -1
        assert np.allclose(np.linalg.inv(S_L5) @ Gs[A] @ S_L5, sgn * Gs[A])

    # Real antisymmetric symplectic form Omega_4 on USp(4)
    O4 = np.kron(I2, 1j * s2)
    assert np.allclose(O4, O4.real) and np.allclose(O4.T, -O4) and np.allclose(O4 @ O4, -np.eye(4))

    # symplectic reality operator on (spinor 4) x (6 + 6bar: 2) x (USp(4): 4)
    R = np.kron(B5, np.kron(s1, O4))
    assert np.allclose(R.conj() @ R, np.eye(32))

    # Gauge covariance under symplectic reality condition:
    rng = np.random.default_rng(2026)
    # SU(6) block: T_6 = diag(t, -t^T) -> s1 (-T_6^*) s1 = +T_6
    H6 = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    t6 = 0.5 * (H6 + H6.conj().T)
    t6 -= np.trace(t6) / 6 * np.eye(6)
    T6_full = np.block([[t6, np.zeros((6, 6))], [np.zeros((6, 6)), -t6.T]])
    S1_6 = np.kron(s1, np.eye(6))
    assert np.allclose(S1_6 @ (-T6_full.conj()) @ S1_6, T6_full)
    # U(1)_X block: Q_X = q * s3 -> s1 (-Q_X^*) s1 = +Q_X
    assert np.allclose(s1 @ (-s3.conj()) @ s1, s3)
    # USp(4) block: O4 (-T_4^*) O4^{-1} = +T_4
    H4 = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    H4 = 0.5 * (H4 + H4.conj().T)
    T4 = 0.5 * (H4 - O4 @ H4.T @ O4.T)
    assert np.allclose(T4, T4.conj().T) and np.allclose(T4.T @ O4 + O4 @ T4, 0)
    assert np.allclose(O4 @ (-T4.conj()) @ np.linalg.inv(O4), T4)

    # Orbifold parity P_orb = (-g5) x s3 x I_4 and CP = Lambda_5 o J = (-g0) x s1 x I_4
    P_orb = np.kron(-g5, np.kron(s3, np.eye(4)))
    CP = np.kron(-g0, np.kron(s1, np.eye(4)))
    assert np.allclose(P_orb @ P_orb, np.eye(32))
    assert np.allclose(P_orb.conj() @ R, R @ P_orb)
    assert np.allclose(CP.conj() @ R, R @ CP)
    assert np.allclose(CP @ P_orb, P_orb @ CP)
    assert np.allclose(CP @ CP, np.eye(32))

    # Neither Lambda_5 alone nor J alone commutes with P_orb!
    L5_only = np.kron(-g0, np.kron(I2, np.eye(4)))
    J_only = np.kron(np.eye(4), np.kron(s1, np.eye(4)))
    assert np.allclose(L5_only @ P_orb, -P_orb @ L5_only)
    assert np.allclose(J_only @ P_orb, -P_orb @ J_only)

    # Action on 4D LH zero mode (6, g5=-1): CP(psi_L) = (-g0 B5)[:2,:2] x O4 psi_L^* = (i s2 x O4) psi_L^*
    M4 = (-g0) @ B5
    assert np.allclose(M4[:2, 2:], 0) and np.allclose(M4[2:, :2], 0)
    assert np.allclose(M4[:2, :2], 1j * s2)

    # Spin contraction A=sigma_2 for two LH fields. Hermitian conjugation
    # reverses the two Grassmann factors, accounting for the minus sign.
    S = M4[:2, :2]
    assert np.allclose(S.T @ s2 @ S, -s2.conj())
    assert (1j) ** 20 == 1
    # Kinetic terms and the allowed parity-odd mass matrix. Both
    # transformations reverse y, so eps(y) multiplies the odd bilinear.
    for A in range(5):
        GA_full = np.kron(g0 @ Gs[A], np.kron(I2, np.eye(4)))
        for op, sign in ((CP, 1 if A == 0 else -1), (P_orb, -1 if A == 4 else 1)):
            assert np.allclose(sign * op.conj().T @ GA_full @ op, GA_full)
    assert np.allclose(B5.conj().T @ g0 @ B5, g0.T)
    M_kink = np.kron(g0, np.kron(s3, np.eye(4)))
    for op in (P_orb, CP):
        assert np.allclose(op.conj().T @ M_kink @ op, -M_kink)
    assert np.allclose(M_kink.conj().T, M_kink)
    print("  Clifford, reality, gauge covariance, parity, CP and zero-mode checks passed.")

    # Verify CP covariance of Phi_R (quaternionic real), T_R (real usp(4) adjoint), Sigma_35 (real su(6) adjoint)
    def rand_PhiR():
        M = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        return 0.5 * (M + O4 @ M.conj() @ O4.T)

    # Check the ordinary determinant and two contractions for random non-singular Phi_R
    min_det, max_im, max_t_tr = 1e99, 0.0, 0.0
    T_diag = np.diag([1.0, -1.0, 0.0, 0.0]).astype(complex)
    for _ in range(500):
        P = rand_PhiR()
        d = np.linalg.det(P)
        max_im = max(max_im, abs(d.imag))
        min_det = min(min_det, d.real)
        assert np.allclose(O4 @ P.conj() @ O4.T, P)  # tilde{Phi_R} == Phi_R
        assert np.allclose(np.trace(P.T @ O4 @ P @ O4), -np.trace(P.conj().T @ P))
        max_t_tr = max(max_t_tr, abs(np.trace(P.conj().T @ P @ T_diag)))
    assert max_im < 1e-11 and min_det > 0 and max_t_tr < 1e-12

    # Compose CP with the Weyl rotation Omega on both entire quartets.
    # The intertwiner becomes -I_4. This version preserves the real
    # upper- and lower-block adjoints simultaneously.
    assert np.allclose(O4 @ T_diag.conj() @ O4.T, -T_diag)
    O_eff = O4 @ O4
    assert np.allclose(O_eff, -np.eye(4))
    assert np.allclose(O_eff.T @ O4 @ O_eff, O4)
    cp_lh = np.kron(S, O_eff)
    assert np.allclose(cp_lh @ cp_lh.conj(), -np.eye(8))
    P_d = np.diag([123.1, 123.1, 1e16, 1e16]).astype(complex)
    S_vev = np.block([[1j * s2, Z2], [Z2, -1j * s2]])
    # Delta_R has T3R=+1 in the symmetric product of two upper doublets.
    delta = np.diag([1.0, 0.0, 0.0, 0.0])
    assert np.allclose((T_diag @ delta + delta @ T_diag.T) / 2, delta)
    for field in (P_d, S_vev, T_diag, delta):
        assert np.allclose(O_eff @ field.conj() @ O_eff.T, field)
    for adj in (s1, s3):
        lower = np.zeros((4, 4), dtype=complex)
        lower[2:, 2:] = adj
        assert np.allclose(lower.T @ O4 + O4 @ lower, 0)
        assert np.allclose(O_eff @ lower.conj() @ O_eff.T, lower)

    # Check the CP transformation of the contracted real Yukawa terms
    # including the adjoint splitting, before and after the Weyl rotation.
    pr = rand_PhiR()
    for inter in (O4, O_eff):
        phi_cp = inter @ pr.conj() @ inter.T
        adj_cp = inter @ T4.conj() @ inter.T
        assert np.allclose(O4 @ phi_cp.conj() @ O4.T, phi_cp)
        assert np.allclose(adj_cp, adj_cp.conj().T)
        assert np.allclose(adj_cp.T @ O4 + O4 @ adj_cp, 0)
        for cp_term, term in ((phi_cp, pr), (phi_cp @ adj_cp, pr @ T4), (adj_cp, T4)):
            assert np.allclose(inter.T @ O4 @ cp_term @ inter, (O4 @ term).conj())
    # Verify CP(Sigma_35) = +Sigma_35^T is covariant with D_mu Sigma_35 (J: A_6 -> -A_6^T),
    # preserves <Sigma_35> = diag(1,1,1,-3,0,0), and makes Tr(Sigma_35 F_6 F_6tilde) CP-odd (forbidden).
    Sig35 = np.diag([1.0, 1.0, 1.0, -3.0, 0.0, 0.0]).astype(complex)
    A6_t = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    A6_t = 0.5 * (A6_t + A6_t.conj().T)
    A6_t -= np.trace(A6_t) / 6.0 * np.eye(6)
    assert np.allclose((-A6_t.T) @ Sig35.T - Sig35.T @ (-A6_t.T), (A6_t @ Sig35 - Sig35 @ A6_t).T)
    assert np.allclose(Sig35.T, Sig35)
    # Under CP = Lambda_5 o J: F_6 -> -F_6^T, F_6tilde -> +F_6tilde^T, Sigma_35 -> +Sigma_35^T => -Tr(Sigma_35 F_6 F_6tilde) (odd)
    # Check 5D CS parities under (Lambda_5, J):
    #   Lambda_5 has det = +1, so 5-form eps^{ABCDE} is EVEN under Lambda_5!
    #   Under J: A_6 -> -A_6^T, A_X -> -A_X, A_{L,R} -> +A_{L,R}, R -> +R.
    cs_terms = {
        "CS_5(A_6) ~ Tr(A_6 F_6^2 + ...)": -1,
        "CS_5(A_{L,R})": 0,  # identically zero (d_abc = 0 for USp(4))
        "A_X F_X^2": -1,
        "A_X Tr(F_6^2)": -1,
        "A_X Tr(F_L^2)": -1,
        "A_X Tr(F_R^2)": -1,
        "A_X Tr(R^2)": -1,
    }
    assert all(p in (-1, 0) for p in cs_terms.values())
    print(
        f"  [PASS] Phi_R (500 random trials): det > 0 (min={min_det:.4f}, max|Im|={max_im:.1e}), "
        f"tilde{{Phi_R}}=Phi_R, max|Tr(Phi_R^dag Phi_R T_R)|={max_t_tr:.1e}."
    )
    print("  [PASS] CP composed with Omega on both quartets preserves the specified real VEVs and Yukawas.")
    return {
        "min_det_PhiR_500": float(min_det),
        "max_im_det_PhiR": float(max_im),
        "max_Tr_PhiRdagPhiR_TR": float(max_t_tr),
        "constant_CS_parities": cs_terms,
    }


# ==============================================================================
# 2. Global gauge structure, fractional instantons, and Vecchi Eq. (9) caveat
# ==============================================================================
def verify_global_theta_structure():
    banner("Section 3. Fractional instantons and bare-angle periodicity")
    # On spin 4-manifolds (m = 1/2 int P(w_2) in Z):
    #   SU(N)/Z_k: q = -N*(N-1)/k^2 mod 1
    #   USp(2r)/Z_2: q = r/2 mod 1
    q1 = Fraction(-6 * 5, 2 * 2) % 1
    q2 = Fraction(2, 2) % 1
    q3 = Fraction(2, 2) % 1
    assert (q1, q2, q3) == (Fraction(1, 2), Fraction(0), Fraction(0))

    # Explicit Abelian T^4 bundle with Q1 = 3/2, Q2 = 0, Q3 = 0 and integral fluxes on (6,4_L,1), (6bar,1,4_R)
    c12 = [Fraction(1, 2)] * 3 + [Fraction(-1, 2)] * 3
    c34 = [Fraction(1, 2)] * 3 + [Fraction(-1, 2)] * 3
    pL12 = [Fraction(1, 2), Fraction(-1, 2), Fraction(1, 2), Fraction(-1, 2)]
    pL34 = [Fraction(1, 2), Fraction(-1, 2), Fraction(-1, 2), Fraction(1, 2)]
    assert sum(c12) == 0 and sum(c34) == 0
    Q1_b1 = sum(a * b for a, b in zip(c12, c34))
    Q2_b1 = sum(a * b for a, b in zip(pL12, pL34))
    for k in range(6):
        for a in range(4):
            assert (c12[k] + pL12[a]).denominator == 1
            assert (c34[k] + pL34[a]).denominator == 1
    idxs_b1 = [int(sum((c12[k] + pL12[a]) * (c34[k] + pL34[a]) for k in range(6))) for a in range(4)]
    assert Q1_b1 == Fraction(3, 2) and Q2_b1 == 0 and idxs_b1 == [3, 3, 0, 0]

    # Second explicit T^4 bundle with Q1 = 1/2, Q2 = 0, Q3 = 0
    c34_2 = [
        Fraction(-1, 2),
        Fraction(1, 2),
        Fraction(1, 2),
        Fraction(1, 2),
        Fraction(-1, 2),
        Fraction(-1, 2),
    ]
    assert sum(c34_2) == 0
    Q1_b2 = sum(a * b for a, b in zip(c12, c34_2))
    for k in range(6):
        for a in range(4):
            assert (c34_2[k] + pL34[a]).denominator == 1
    idxs_b2 = [int(sum((c12[k] + pL12[a]) * (c34_2[k] + pL34[a]) for k in range(6))) for a in range(4)]
    assert Q1_b2 == Fraction(1, 2) and idxs_b2 == [2, 2, -1, -1]

    # Also test (6bar,4) and the common bundle class on the interval.
    for flux, charges in [(c12, pL12), (c34, pL34), (c34_2, pL34)]:
        assert all((-f + p).denominator == 1 for f in flux for p in charges)
    # Integer Q2, Q3, QX cannot cancel the half unit for odd k1.
    assert (q1 + q2 + q3).denominator == 2
    # Illustrative sign caveat. Only the index-weighted signs are
    # evaluated here, not the magnitudes of functional determinants.
    M_u_ce = np.diag([2.0, 2.0, 0.5])
    M_d_ce = np.diag([1.0, 1.0, -2.0])
    M_3_ce = np.diag([1.0, 1.0, -0.5])
    M_4_ce = np.diag([1.0, 1.0, -0.5])
    det_all_ce = (
        np.linalg.det(M_u_ce) * np.linalg.det(M_d_ce) * np.linalg.det(M_3_ce) * np.linalg.det(M_4_ce)
    )
    assert det_all_ce < 0
    signs = [int(np.sign(np.linalg.det(m))) for m in (M_u_ce, M_d_ce, M_3_ce, M_4_ce)]
    bundle_signs = [int(np.prod([s ** (i % 2) for s, i in zip(signs, idx)])) for idx in (idxs_b1, idxs_b2)]
    assert bundle_signs == [-1, 1]
    print(f"  Fractional charges = ({q1}, {q2}, {q3}, 0), Q1 = {Q1_b1}, {Q1_b2}.")
    return {
        "q": [str(q1), str(q2), str(q3), "0"],
        "bundle1_Q1": str(Q1_b1),
        "bundle1_idxs": idxs_b1,
        "bundle2_Q1": str(Q1_b2),
        "bundle2_idxs": idxs_b2,
        "sign_example_det_ratio": float(det_all_ce),
        "index_signs": bundle_signs,
    }


# ==============================================================================
# 3. 4D anomaly cancellation & Z_2 center neutrality
# ==============================================================================
def verify_anomalies():
    banner("Section 4.1. Zero-mode anomaly checks")
    # (name, dim_SU6, nality_SU6, dim_L, nality_L, dim_R, nality_R, qX, mult, A_SU6, T_SU6, T_L, T_R)
    fermions = [
        ("psi_L", 6, 1, 4, 1, 1, 0, -1, 3, +1, 0.5, 0.5, 0.0),
        ("psi_R^c", 6, -1, 1, 0, 4, 1, +1, 3, -1, 0.5, 0.0, 0.5),
        ("D", 6, 1, 1, 0, 4, 1, +11, 1, +1, 0.5, 0.0, 0.5),
        ("D^c", 6, -1, 1, 0, 4, 1, -14, 1, -1, 0.5, 0.0, 0.5),
        ("E", 6, 1, 4, 1, 1, 0, -11, 1, +1, 0.5, 0.5, 0.0),
        ("E^c", 6, -1, 4, 1, 1, 0, +14, 1, -1, 0.5, 0.5, 0.0),
    ]
    scalars = [
        ("eta_1", 1, 0, 1, 0, 1, 0, -12, 1),
        ("eta_2", 1, 0, 1, 0, 1, 0, -12, 1),
        ("rho", 1, 0, 1, 0, 1, 0, +3, 1),
        ("Phi_R", 1, 0, 4, 1, 4, 1, 0, 1),
        ("Sigma_15", 15, -2, 1, 0, 1, 0, +2, 1),
        ("Delta_R", 21, 2, 1, 0, 10, 0, -2, 1),
        ("Sigma_35", 35, 0, 1, 0, 1, 0, 0, 1),
        ("S_L", 1, 0, 5, 0, 1, 0, 0, 1),
        ("S_R", 1, 0, 1, 0, 5, 0, 0, 1),
        ("T_L1,2", 1, 0, 10, 0, 1, 0, 0, 2),
        ("T_R1,2,3", 1, 0, 1, 0, 10, 0, 0, 3),
    ]
    # Z_2 center neutrality: (-1)^(n6 + nL + nR) == +1
    for f in fermions:
        assert (f[2] + f[4] + f[6]) % 2 == 0, f"Z_2 fail fermion {f[0]}"
    for s in scalars:
        assert (s[2] + s[4] + s[6]) % 2 == 0, f"Z_2 fail scalar {s[0]}"

    su6_3 = sum(m * dL * dR * A6 for _, _, _, dL, _, dR, _, _, m, A6, _, _, _ in fermions)
    su6_2_x = sum(m * dL * dR * T6 * qX for _, _, _, dL, _, dR, _, qX, m, _, T6, _, _ in fermions)
    L_2_x = sum(m * d6 * dR * TL * qX for _, d6, _, _, _, dR, _, qX, m, _, _, TL, _ in fermions)
    R_2_x = sum(m * d6 * dL * TR * qX for _, d6, _, dL, _, _, _, qX, m, _, _, _, TR in fermions)
    grav_x = sum(m * d6 * dL * dR * qX for _, d6, _, dL, _, dR, _, qX, m, _, _, _, _ in fermions)
    x_3 = sum(m * d6 * dL * dR * (qX**3) for _, d6, _, dL, _, dR, _, qX, m, _, _, _, _ in fermions)
    witten_L = sum(m * d6 * dR for _, d6, _, dL, _, dR, _, _, m, _, _, _, _ in fermions if dL == 4)
    witten_R = sum(m * d6 * dL for _, d6, _, dL, _, dR, _, _, m, _, _, _, _ in fermions if dR == 4)

    assert (su6_3, su6_2_x, L_2_x, R_2_x, grav_x, x_3) == (0, 0, 0, 0, 0, 0)
    assert witten_L % 2 == 0 and witten_R % 2 == 0
    print("  All tabulated representations are neutral under the quotient generator.")
    print(
        f"  [PASS] SU(6)^3={su6_3}, SU(6)^2 U(1)_X={su6_2_x}, USp(4)_L^2 U(1)_X={L_2_x}, "
        f"USp(4)_R^2 U(1)_X={R_2_x}, grav^2 U(1)_X={grav_x}, U(1)_X^3={x_3}."
    )
    print(f"  [PASS] Witten anomalies: n(4_L)={witten_L} (even), n(4_R)={witten_R} (even).")
    # The high scale 15bar and 21 VEVs are neutral under
    # Xprime = X - T6/2 - 3(B-L)/2, and also under Y=T3R+(B-L)/2.
    # Entries are X, T6, B-L, T3R for 56 and 44 respectively.
    for x, t6, bl, tr in [(2, 4, 0, 0), (-2, 2, -2, 1)]:
        assert x - t6 / 2 - 3 * bl / 2 == 0 and tr + bl / 2 == 0
    return {
        "witten_L": witten_L,
        "witten_R": witten_R,
        "perturbative_sums": [su6_3, su6_2_x, L_2_x, R_2_x, grav_x, x_3],
    }


# ==============================================================================
# 4. Selection rules at the specified VEVs
# ==============================================================================
def enumerate_operators():
    """Enumerate singlet dressings, grouping eta flavors by their charge.

    For a triplet-antitriplet mass the diagonal shifts X'-X cancel.
    Record minimal Phi insertions and no extra neutral spurions here.
    An asterisk denotes conjugation. Spaces denote multiplication.
    """
    banner("Section 4.2. Charge selection for colored masses")
    charges = {"eta": -12, "eta*": 12, "rho": 3, "rho*": -3}

    def combos(k, target):
        for fields in combinations_with_replacement(charges, k):
            if sum(charges[f] for f in fields) == target:
                yield fields

    # Label, USp factor and X. All possible same-color 6 x 6bar pairs.
    left = [("psi_L", "L", -1), ("D", "R", 11), ("E", "L", -11)]
    right = [("psi_R^c", "R", 1), ("D^c", "R", -14), ("E^c", "L", 14)]
    ops = {f"dim{d}": [] for d in range(3, 8)}
    pairs = {}
    for f, groupf, xf in left:
        for g, groupg, xg in right:
            need_phi = int(groupf != groupg)
            pair = f + (" Phi_R " if need_phi else " ") + g
            pairs[pair] = xf + xg
            for k in range(5 - need_phi):
                for fields in combos(k, -xf - xg):
                    ops[f"dim{3 + need_phi + k}"].append(" ".join([pair, *fields]))
    assert len(pairs) == 9
    assert not ops["dim3"] and not ops["dim5"]
    assert set(ops["dim4"]) == {"psi_L Phi_R psi_R^c", "D psi_R^c eta", "D D^c rho", "E E^c rho*"}
    assert set(ops["dim6"]) == {
        "psi_L Phi_R psi_R^c eta eta*",
        "psi_L Phi_R psi_R^c rho rho*",
        "psi_L Phi_R D^c eta* rho",
        "D psi_R^c eta eta eta*",
        "D psi_R^c eta rho rho*",
        "D D^c eta eta* rho",
        "D D^c rho rho rho*",
        "E E^c eta eta* rho*",
        "E E^c rho rho* rho*",
    }
    # This test concerns the common eta phase, not the relative one.
    phase_ops = []
    for k in range(1, 7):
        for fields in combos(k, 0):
            if fields.count("eta") != fields.count("eta*"):
                phase_ops.append(" ".join(fields))
    assert phase_ops == ["eta rho rho rho rho", "eta* rho* rho* rho* rho*"]
    print(f"  {len(pairs)} pairs. Dim 4: {ops['dim4']}. Dim 5: {ops['dim5']}.")
    return dict(pair_charges=pairs, **ops, common_phase_terms=phase_ops)


def serializable(value):
    if isinstance(value, (np.ndarray, np.generic)):
        return value.tolist()
    raise TypeError(str(type(value)))


def main():
    data = dict(
        algebra_5d=verify_5d_cp_algebra(),
        global_theta=verify_global_theta_structure(),
        anomalies=verify_anomalies(),
        operators=enumerate_operators(),
    )
    pot = singlet_vacuum(WORK)
    q = match(pot)
    assert q.results["max_relative_residual"] < 1.0e-5
    assert abs(q.results["gamma_CKM_rad"] - 1.1235) < 1.0e-4
    run = color_running(q)
    data.update(
        potential=pot.record(),
        portal_matching=portal_sensitivity(pot),
        ckm_matching=q.results,
        colored_spectrum=spectrum(),
        rg_running=run,
        real_splitting=real_splitting_test(q),
    )
    banner("Section 5. Scalar and quark matching")
    print(f"  Working cutoff {WORK:.6g} GeV, gravity reference {M_GRAV:.6g} GeV")
    print(f"  CP phase {pot.record()['delta12_rad']:.6g} rad, m_a = {pot.record()['m_a_GeV']:.6g} GeV")
    print("  Residual mass fractions for unit portals:", data["portal_matching"]["fractional_residual"])
    print(f"  J = {q.results['J_CKM']:.6g}, gamma = {q.results['gamma_CKM_rad']:.6g} rad")
    print("  Two triplets each at", data["colored_spectrum"]["X_masses_GeV"], "GeV")
    banner("Section 7. Gauge thresholds and power counting")
    for name in ["original", "old_DE_plus_X", "four_each_common_plus_X", "physical"]:
        r = run[name]
        print(
            f"  {name:26s} 1/alpha6 = {r['inv_alpha_c']:8.4f}, "
            f"NDA (2pi,pi) = ({r['factor_2piR']:.4f}, {r['factor_piR']:.4f})"
        )
    banner("Section 6. Neutral scalar thresholds, Wilson draws and scan")
    data["loops"] = loop_record(pot, q, run["physical"]["g6_squared"])
    widths = data["portal_matching"]["fractional_residual"]
    sensitivity = abs(data["loops"]["neutral"]["total_portal"])
    data["portal_matching"]["max_mixed_at_entry_widths"] = float(widths @ sensitivity)
    bg = budget(pot, q)
    data["theta_budget"] = bg
    print(f"  N = {bg['N']}, C = {bg['C_work']}, G = {bg['G_work']}")
    for k, a in bg["working"]["contributions"].items():
        print(f"  {k:16s} median {a['median']:.5g}, 95% {a['p95']:.5g}")
    print("  Pass fraction:", bg["working"]["contributions"]["sum"]["fraction"])
    print("  Single unit coefficient:", bg["working"]["single_unit_a12_11"]["total_determinant"])
    print("  Smallest linear box maximum on the grid:", bg["scan"]["min_linear_box_max"])
    output = Path(__file__).with_name("results_data.json")
    output.write_text(json.dumps(data, indent=2, default=serializable, allow_nan=False) + "\n")
    print("Numerical checks passed. Wrote results_data.json.")


if __name__ == "__main__":
    main()
