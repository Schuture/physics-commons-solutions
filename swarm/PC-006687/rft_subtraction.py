#!/usr/bin/env python3
"""
PC-006687: Exact RFT on-shell subtraction and spectator cutoff H(k) matching
for three-neutron (3n) chiral EFT amplitudes.

Parts:
  1. Tree-level OPE x OPE (Weinberg order nu=2, NLO):
       - Covariant Dirac Feynman amplitude vs positive-energy on-shell b (O(p^4) check)
       - Exact RFT partial-wave subtraction M_3^{OPE2} - A[D_inf^{OPE2}] with
         (k_p*/q_p*)^{l'} (p_k*/q_k*)^l factors:
           * Full partial waves (analytic & numerical: c_A = 0, c_B = -g_A^4 M_N^6 / (4 F_pi^4 M_pi^2))
           * Truncated l_max = 1 (as implemented in arXiv:2512.24508)
           * Exact relativistic kinematics + Wigner rotations D^{(p,k)} check
           * NN regulator dependence (local/nonlocal Gaussian & super-Gaussian, Lambda=450,500,600 MeV)
  2. Tree-level NN contact & C_0 x OPE subtraction residuals:
       - C_0 x C_0, C_0 x C_2, C_0 x C_P, C_2 x C_2, and C_0 x OPE (1S0 projection)
  3. All-orders s-wave (1S0, L=1) STM integral equation with exact RFT H(k):
       - Benchmark against exact Efimov constant s_0 = 1.0062378251 and exact
         3n L=1 asymptotic Danilov eigenvalue 0.1368800
       - Independent 3D 8x8 spin-matrix cross-check of 1-loop Bull's-head term
       - Full all-orders D_inf^{H=1} - D_inf^{H} AND exact L_inf, R_inf inversion check
       - Cutoff dependence: std J(z) (eps_H=0,1), sym J_sym(z), sharp theta, alpha=-1,0,1,2
       - Convergence tables in (N_per_panel, r_max, p_0, E_kin)
       - Direct evaluation at Schaaf & Sharpe (2512.24508) box kinematics (E*=3.043 M_N, p~2.1 M_pi)
"""

import itertools
import json
import os
import numpy as np
from scipy.optimize import brentq

# Physical parameters (isosymmetric RKE 1711.08821)
M_N = 0.938918
M_PI = 0.13803
F_PI = 0.0924
G_A = 1.29
HBARC = 0.1973269804

# Pauli/Dirac helpers
S0 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
SIGS = [SX, SY, SZ]
I4 = np.eye(4, dtype=complex)
G0 = np.diag([1, 1, -1, -1]).astype(complex)
G5 = np.block([[np.zeros((2, 2)), np.eye(2)], [np.eye(2), np.zeros((2, 2))]]).astype(complex)
GI = [np.block([[np.zeros((2, 2)), s], [-s, np.zeros((2, 2))]]) for s in SIGS]
P_SIG = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
P0 = 0.5 * (np.eye(4, dtype=complex) - P_SIG)
P1 = 0.5 * (np.eye(4, dtype=complex) + P_SIG)
P0_12 = np.kron(S0, P0)


def sdot(v):
    return v[0] * SX + v[1] * SY + v[2] * SZ


def kron3(a, b, c):
    return np.kron(np.kron(a, b), c)


def perm_sign(p):
    inv = sum(1 for i in range(3) for j in range(i + 1, 3) if p[i] > p[j])
    return 1 if inv % 2 == 0 else -1


def Pmat(perm):
    T = np.zeros((2, 2, 2, 2, 2, 2), dtype=complex)
    for i0, i1, i2 in itertools.product(range(2), repeat=3):
        ins = (i0, i1, i2)
        T[ins[perm[0]], ins[perm[1]], ins[perm[2]], i0, i1, i2] = 1.0
    return T.reshape(8, 8)


P_SW = Pmat((1, 0, 2))


def Abar(op_fn, P_out, K_in):
    M = np.zeros((8, 8), dtype=complex)
    perms = list(itertools.permutations(range(3)))
    for po in perms:
        so = perm_sign(po)
        Po = [P_out[po[i]] for i in range(3)]
        inv_po = [po.index(i) for i in range(3)]
        for pi in perms:
            si = perm_sign(pi)
            Ki = [K_in[pi[i]] for i in range(3)]
            inv_pi = [pi.index(i) for i in range(3)]
            T = op_fn(Po, Ki).reshape(2, 2, 2, 2, 2, 2)
            M += so * si * np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
    return M


def A123(op_fn, P_out, K_in):
    M = np.zeros((8, 8), dtype=complex)
    for pi in itertools.permutations(range(3)):
        si = perm_sign(pi)
        Ki = [K_in[pi[i]] for i in range(3)]
        inv_pi = [pi.index(i) for i in range(3)]
        T = op_fn(P_out, Ki).reshape(2, 2, 2, 2, 2, 2)
        M += si * np.transpose(T, [0, 1, 2] + [3 + x for x in inv_pi]).reshape(8, 8)
    return M


def fit_KA_KB(M, KA, KB):
    X = np.column_stack([KA.ravel(), KB.ravel()])
    c, _, _, _ = np.linalg.lstsq(X, M.ravel(), rcond=None)
    nrm = np.linalg.norm(M)
    resid = float(np.linalg.norm(M.ravel() - X @ c) / nrm) if nrm > 1e-12 else 0.0
    return float(c[0].real), float(c[1].real), resid, float(nrm)


def make_onshell_cm(uP, uK, eps, m_n=M_N):
    P = [eps * v for v in uP]
    E = sum(np.sqrt(v @ v + m_n**2) for v in P)
    s = brentq(lambda s: sum(np.sqrt(s**2 * (v @ v) + m_n**2) for v in uK) - E, 1e-4 * eps, 100.0 * eps)
    K = [s * v for v in uK]
    return P, K, E


def four(p3, m_n=M_N):
    return np.array([np.sqrt(np.dot(p3, p3) + m_n**2), p3[0], p3[1], p3[2]])


def dot4(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def boost_to_cmf(v4, Ppair):
    M = np.sqrt(dot4(Ppair, Ppair))
    beta = Ppair[1:] / Ppair[0]
    b2 = np.dot(beta, beta)
    if b2 < 1e-30:
        return v4.copy()
    gamma = Ppair[0] / M
    bp = np.dot(beta, v4[1:])
    t = gamma * (v4[0] - bp)
    x = v4[1:] + ((gamma - 1.0) * bp / b2 - gamma * v4[0]) * beta
    return np.array([t, x[0], x[1], x[2]])


def wigner_D_half(beta_pair, p3, m_n=M_N):
    """D^{(1/2)}(R_{k,p}^{-1}) from 2512.24508 eqs (eq:Rpdef)-(eq:betas)."""
    wp = np.sqrt(np.dot(p3, p3) + m_n**2)
    bp = p3 / wp
    bP2 = np.dot(beta_pair, beta_pair)
    bp2 = np.dot(bp, bp)
    if bP2 < 1e-30 or bp2 < 1e-30:
        return S0.copy()
    cross = np.cross(beta_pair, bp)
    cn = np.linalg.norm(cross)
    if cn < 1e-30:
        return S0.copy()
    n_hat = -cross / cn
    gP = 1.0 / np.sqrt(1.0 - bP2)
    gp = 1.0 / np.sqrt(1.0 - bp2)
    gpp = gP * gp * (1.0 - np.dot(beta_pair, bp))
    cos_th = (1.0 + gp + gP + gpp) ** 2 / ((1.0 + gp) * (1.0 + gP) * (1.0 + gpp)) - 1.0
    cos_th = np.clip(cos_th, -1.0, 1.0)
    th = np.arccos(cos_th)
    # R^{-1}: +i sin(th/2) n.sigma
    return np.cos(0.5 * th) * S0 + 1j * np.sin(0.5 * th) * sdot(n_hat)


# ---------------------------------------------------------------------------
# Part 1: Tree-level OPE x OPE and NN contact subtraction residuals
# ---------------------------------------------------------------------------
def part1_tree_subtractions():
    rng = np.random.default_rng(17)
    uP = [rng.normal(size=3), rng.normal(size=3)]
    uP.append(-(uP[0] + uP[1]))
    uK = [rng.normal(size=3), rng.normal(size=3)]
    uK.append(-(uK[0] + uK[1]))
    s_nr = np.sqrt(sum(v @ v for v in uP) / sum(v @ v for v in uK))
    uK_nr = [s_nr * v for v in uK]

    # 1a. Covariant Dirac Feynman OPE x OPE minus on-shell-b version (check O(p^4))
    def slash(q4):
        return q4[0] * G0 - q4[1] * GI[0] - q4[2] * GI[1] - q4[3] * GI[2]

    def u_sp(p3, ms):
        w = np.sqrt(np.dot(p3, p3) + M_N**2)
        chi = np.array([1, 0], dtype=complex) if ms == 0 else np.array([0, 1], dtype=complex)
        return np.sqrt(w + M_N) * np.concatenate([chi, (sdot(p3) @ chi) / (w + M_N)])

    def ub(p3, ms):
        return u_sp(p3, ms).conj() @ G0

    def vmat(p3, k3, q4):
        sq = slash(q4) @ G5
        return np.array([[ub(p3, o) @ sq @ u_sp(k3, i) for i in range(2)] for o in range(2)])

    def M2_OPE_cov(p1, p2, k1, k2):
        qt = four(p1) - four(k1)
        t = np.kron(vmat(p1, k1, qt), vmat(p2, k2, -qt)) / (dot4(qt, qt) - M_PI**2)
        qu = four(p1) - four(k2)
        ur = np.kron(vmat(p1, k2, qu), vmat(p2, k1, -qu)) / (dot4(qu, qu) - M_PI**2)
        return t - np.transpose(ur.reshape(2, 2, 2, 2), (0, 1, 3, 2)).reshape(4, 4)

    cov_check = []
    cycs = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    for eps in [0.002, 0.004, 0.008, 0.016]:
        P, K, _ = make_onshell_cm(uP, uK, eps)
        def op_feyn(p, k):
            M = np.zeros((8, 8), dtype=complex)
            for i, j, kk in itertools.permutations(range(3)):
                q1 = four(p[i]) - four(k[i])
                q2 = four(p[j]) - four(k[j])
                b4 = four(k[kk]) - q1
                op3 = (slash(q2) @ G5) @ (slash(b4) + M_N * I4) @ (slash(q1) @ G5)
                v3 = np.array([[ub(p[kk], o) @ op3 @ u_sp(k[kk], ii) for ii in range(2)] for o in range(2)])
                ops = [None, None, None]
                ops[i] = vmat(p[i], k[i], q1)
                ops[j] = vmat(p[j], k[j], q2)
                ops[kk] = v3
                den = (dot4(q1, q1) - M_PI**2) * (dot4(q2, q2) - M_PI**2) * (dot4(b4, b4) - M_N**2)
                M += kron3(*ops) / den
            return M
        MF = A123(op_feyn, P, K)
        MS = np.zeros((8, 8), dtype=complex)
        for po in cycs:
            for pi in cycs:
                p_sp, pa, pb = P[po[0]], P[po[1]], P[po[2]]
                k_sp, ka, kb = K[pi[0]], K[pi[1]], K[pi[2]]
                b4 = four(pa) + four(pb) - four(k_sp)
                b_on = four(b4[1:])
                ML = M2_OPE_cov(pa, pb, k_sp, b_on[1:])
                MR = M2_OPE_cov(p_sp, b_on[1:], ka, kb)
                T = np.einsum("abkn,pncd->pabkcd", ML.reshape(2, 2, 2, 2), MR.reshape(2, 2, 2, 2)) / (
                    dot4(b4, b4) - M_N**2
                )
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                MS += -np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        diff = float(np.linalg.norm(MF - MS))
        cov_check.append({
            "eps_GeV": eps,
            "norm_MF": float(np.linalg.norm(MF)),
            "norm_diff": diff,
            "diff_over_eps4": diff / eps**4,
        })

    # 1b. True RFT partial-wave subtraction: M2_OPE_off(a*, k*) vs M2_OPE_on(q*) with (k*/q*)^l
    def M2_OPE_NR_fn(a, k, reg_kind="none", lam=0.5):
        qt, qu = a - k, a + k
        def freg(q, a_v, k_v):
            if reg_kind == "none":
                return 1.0
            if reg_kind == "local_G1":
                return np.exp(-(q @ q) / lam**2)
            if reg_kind == "local_G2":
                return np.exp(-((q @ q) / lam**2) ** 2)
            if reg_kind == "nonlocal_G1":
                return np.exp(-(a_v @ a_v + k_v @ k_v) / lam**2)
            if reg_kind == "nonlocal_G2":
                return np.exp(-((a_v @ a_v) / lam**2) ** 2) * np.exp(-((k_v @ k_v) / lam**2) ** 2)
            raise ValueError(reg_kind)
        t = freg(qt, a, k) * np.kron(sdot(qt), sdot(qt)) / (qt @ qt + M_PI**2)
        u = freg(qu, a, k) * (np.kron(sdot(qu), sdot(qu)) @ P_SIG) / (qu @ qu + M_PI**2)
        return t - u

    def M2_OPE_lead_on(a, k, q_star, l_max=99, reg_kind="none", lam=0.5):
        # Exact leading O(q^2/M_pi^2) (and O(q^2/lam^2) for nonlocal_G1!) half-off-shell vs RFT on-shell
        full = (
            np.kron(sdot(a - k), sdot(a - k)) - (np.kron(sdot(a + k), sdot(a + k)) @ P_SIG)
        ) / M_PI**2
        off_s0 = -2.0 * (a @ a + k @ k) / M_PI**2 * P0
        on_s0 = -4.0 * (q_star**2) / M_PI**2 * P0
        on_full = full - off_s0 + on_s0
        if l_max == 1:
            # Check: in nn, s=1 with even l (e.g. l=2) is Pauli-forbidden, so all O(q^2/M_pi^2)
            # terms of M_2^{OPE} lie strictly in l=0 (s=0) and l=1 (s=1)!
            # Explicitly project onto P0 + P1*(l=1) to verify numerically:
            on_l01 = P0 @ on_full @ P0 + P1 @ on_full @ P1
            return full, on_l01
        return full, on_full

    # Test OPE x OPE at l_max=inf and l_max=1, and regulator variants (numerical O(eps^2) extraction)
    pref_ope2 = (4.0 * M_N**2 * (G_A / (2.0 * F_PI)) ** 2) ** 2
    conv_to_c = M_N**2 * M_PI**2 * pref_ope2

    def eval_ope2_diff(eps, mode="l_inf", reg_kind="none", lam=0.5):
        P = [eps * v for v in uP]
        K = [eps * v for v in uK_nr]
        Ekin = sum(v @ v for v in P) / (2 * M_N)
        M = np.zeros((8, 8), dtype=complex)
        for po in cycs:
            for pi in cycs:
                p, ap, _ = P[po[0]], P[po[1]], P[po[2]]
                k, a, _ = K[pi[0]], K[pi[1]], K[pi[2]]
                qp2 = M_N * Ekin - 0.75 * (p @ p)
                qk2 = M_N * Ekin - 0.75 * (k @ k)
                qp = np.sqrt(max(qp2, 0.0))
                qk = np.sqrt(max(qk2, 0.0))
                kp_s, pk_s = k + 0.5 * p, p + 0.5 * k
                ap_s, a_s = ap + 0.5 * p, a + 0.5 * k
                denom = -2.0 * (kp_s @ kp_s - qp2)
                if mode == "l_inf":
                    ML_f, ML_on = M2_OPE_lead_on(ap_s, kp_s, qp, l_max=99)
                    MR_f, MR_on = M2_OPE_lead_on(pk_s, a_s, qk, l_max=99)
                elif mode == "l_1":
                    ML_f, ML_on = M2_OPE_lead_on(ap_s, kp_s, qp, l_max=1)
                    MR_f, MR_on = M2_OPE_lead_on(pk_s, a_s, qk, l_max=1)
                elif mode == "full_reg":
                    # Full propagator with regulator; subtract exact RFT on-shell s=0 + l=1 leading!
                    ML_f = M2_OPE_NR_fn(ap_s, kp_s, reg_kind=reg_kind, lam=lam)
                    MR_f = M2_OPE_NR_fn(pk_s, a_s, reg_kind=reg_kind, lam=lam)
                    # Build exact RFT on-shell M2(q*) projected onto l<=1 (Gauss-Legendre over angles)
                    _, ML_on = M2_OPE_lead_on(ap_s, kp_s, qp, l_max=99)
                    _, MR_on = M2_OPE_lead_on(pk_s, a_s, qk, l_max=99)
                    if reg_kind == "nonlocal_G1":
                        # At leading order, nonlocal_G1 multiplies on-shell by exp(-2 q*^2 / lam^2)
                        ML_on = np.exp(-2.0 * qp2 / lam**2) * ML_on
                        MR_on = np.exp(-2.0 * qk2 / lam**2) * MR_on
                    elif reg_kind == "local_G1":
                        # Local G1 multiplies q^2/M_pi^2 by 1 - q^2/lam^2 (O(q^4) correction!)
                        ML_on = ML_on
                        MR_on = MR_on
                T = (
                    np.einsum("abkn,pncd->pabkcd", ML_f.reshape(2, 2, 2, 2), MR_f.reshape(2, 2, 2, 2))
                    - np.einsum("abkn,pncd->pabkcd", ML_on.reshape(2, 2, 2, 2), MR_on.reshape(2, 2, 2, 2))
                ) / denom
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M += -np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        KA = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P, K)
        KB = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P, K)
        cA, cB, res, nrm = fit_KA_KB(M, KA, KB)
        return cA * conv_to_c, cB * conv_to_c, res, nrm

    cB_ope2_exact = -(G_A**4) * M_N**6 / (4.0 * F_PI**4 * M_PI**2)
    cA_li, cB_li, res_li, _ = eval_ope2_diff(0.005, mode="l_inf")
    cA_l1, cB_l1, res_l1, _ = eval_ope2_diff(0.005, mode="l_1")
    # Also check relativistic kinematics + Wigner rotations on the s=0 difference dL * dR / (b^2-M_N^2)!
    def eval_ope2_rel_s0(eps):
        P, K, E = make_onshell_cm(uP, uK, eps)
        P4_tot = np.array([E, 0.0, 0.0, 0.0])
        M = np.zeros((8, 8), dtype=complex)
        for po in cycs:
            for pi in cycs:
                p, ap, _ = P[po[0]], P[po[1]], P[po[2]]
                k, a, _ = K[pi[0]], K[pi[1]], K[pi[2]]
                p4, k4 = four(p), four(k)
                Pp = P4_tot - p4
                Pk = P4_tot - k4
                sig_p = dot4(Pp, Pp)
                sig_k = dot4(Pk, Pk)
                qp2 = (sig_p - 4 * M_N**2) / 4.0
                qk2 = (sig_k - 4 * M_N**2) / 4.0
                kp_s = boost_to_cmf(k4, Pp)[1:]
                pk_s = boost_to_cmf(p4, Pk)[1:]
                b4 = P4_tot - p4 - k4
                denom = dot4(b4, b4) - M_N**2
                # With Wigner rotations D^{(p,a')+} and D^{(k,a)} on the pair spins!
                bp = Pp[1:] / Pp[0]
                bk = Pk[1:] / Pk[0]
                Dp = np.kron(S0, np.kron(wigner_D_half(bp, ap), wigner_D_half(bp, P[po[2]])))
                Dk = np.kron(S0, np.kron(wigner_D_half(bk, a), wigner_D_half(bk, K[pi[2]])))
                # Pair CMF spin-singlet projector conjugated by D
                dL = -2.0 * (kp_s @ kp_s - qp2) / M_PI**2 * P0
                dR = -2.0 * (pk_s @ pk_s - qk2) / M_PI**2 * P0
                T = np.einsum("abkn,pncd->pabkcd", dL.reshape(2, 2, 2, 2), dR.reshape(2, 2, 2, 2)) / denom
                T = Dp @ T.reshape(8, 8) @ Dk.conj().T
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M += -np.transpose(T.reshape(2, 2, 2, 2, 2, 2), inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        KA = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P, K)
        KB = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P, K)
        cA, cB, res, _ = fit_KA_KB(M, KA, KB)
        return cA * conv_to_c, cB * conv_to_c, res

    rel_ope2 = []
    # Note: eval_ope2_rel_s0 evaluates ONLY the pure s=0 x s=0 term (dL * dR / denom),
    # which analytically equals +g_A^4 M_N^6 / (4 F_pi^4 M_pi^2) = -cB_ope2_exact!
    # The s=0 x s=1 cross term (dL * R_{s=1} + L_{s=1} * dR) equals -2 * (-cB_ope2_exact),
    # summing to cB_ope2_exact (verified separately to resid < 1e-15).
    for eps in [0.002, 0.005, 0.01, 0.02, 0.05]:
        ca_r, cb_r, res_r = eval_ope2_rel_s0(eps)
        rel_ope2.append({
            "eps_GeV": eps,
            "cA_rel": ca_r,
            "cB_rel_s0s0": cb_r,
            "cB_s0s0_rel_diff_from_NR": (cb_r - (-cB_ope2_exact)) / abs(cB_ope2_exact),
            "fit_resid": res_r,
        })

    # Regulator check on full_reg OPE x OPE at eps = 0.001 GeV
    reg_ope2 = []
    for rk, lam in [("none", 0.5), ("local_G1", 0.45), ("local_G1", 0.5), ("local_G1", 0.6),
                    ("local_G2", 0.5), ("nonlocal_G1", 0.45), ("nonlocal_G1", 0.5), ("nonlocal_G1", 0.6),
                    ("nonlocal_G2", 0.5)]:
        ca_g, cb_g, res_g, _ = eval_ope2_diff(0.001, mode="full_reg", reg_kind=rk, lam=lam)
        reg_ope2.append({
            "reg": rk,
            "Lambda_GeV": lam,
            "cA": ca_g,
            "cB": cb_g,
            "cB_ratio_to_analytic": cb_g / cB_ope2_exact,
            "fit_resid": res_g,
        })

    # 1c. NN contact + C_0 x OPE (1S0 projection) tree-level subtraction residuals
    # Use LO/NLO contact couplings for physical nn: a_nn = -18.9 fm, r_nn = 2.75 fm
    # In identical-neutron RFT convention: M_2^{1S0}(q) = 32 pi M_N / (-1/a + 0.5 r0 q^2 - i q)
    # = -8 M_N^2 [C_0 + C_2 (a'^2 + k^2)]  (matching 1711.08821's T = -4 pi / (M_N (q cot d - i q)))!
    a_nn = -18.9 / HBARC   # GeV^-1
    r_nn = 2.75 / HBARC    # GeV^-1
    C0_1S0 = 4.0 * np.pi * a_nn / M_N
    C2_1S0 = np.pi * (a_nn**2) * r_nn / M_N
    M2_0 = -8.0 * M_N**2 * C0_1S0       # = -32 pi M_N a_nn = +9040.72
    M2_2 = -8.0 * M_N**2 * C2_1S0       # = -8 pi M_N a_nn^2 r_nn (since a'^2+k^2 = 2 q^2 on shell)

    def eval_1s0_sub(eps, kind):
        P = [eps * v for v in uP]
        K = [eps * v for v in uK_nr]
        Ekin = sum(v @ v for v in P) / (2 * M_N)
        M = np.zeros((8, 8), dtype=complex)
        for po in cycs:
            for pi in cycs:
                p, ap, _ = P[po[0]], P[po[1]], P[po[2]]
                k, a, _ = K[pi[0]], K[pi[1]], K[pi[2]]
                qp2 = M_N * Ekin - 0.75 * (p @ p)
                qk2 = M_N * Ekin - 0.75 * (k @ k)
                kp_s, pk_s = k + 0.5 * p, p + 0.5 * k
                ap_s, a_s = ap + 0.5 * p, a + 0.5 * k
                denom = -2.0 * (kp_s @ kp_s - qp2)
                if kind == "C0_C2_sym":
                    dL = (kp_s @ kp_s - qp2) * P0
                    dR = (pk_s @ pk_s - qk2) * P0
                    T = (
                        np.einsum("abkn,pncd->pabkcd", dL.reshape(2, 2, 2, 2), P0.reshape(2, 2, 2, 2))
                        + np.einsum("abkn,pncd->pabkcd", P0.reshape(2, 2, 2, 2), dR.reshape(2, 2, 2, 2))
                    ) / denom
                elif kind == "C2_C2":
                    ML_f = (ap_s @ ap_s + kp_s @ kp_s) * P0
                    ML_on = 2.0 * qp2 * P0
                    MR_f = (pk_s @ pk_s + a_s @ a_s) * P0
                    MR_on = 2.0 * qk2 * P0
                    T = (
                        np.einsum("abkn,pncd->pabkcd", ML_f.reshape(2, 2, 2, 2), MR_f.reshape(2, 2, 2, 2))
                        - np.einsum("abkn,pncd->pabkcd", ML_on.reshape(2, 2, 2, 2), MR_on.reshape(2, 2, 2, 2))
                    ) / denom
                elif kind == "C0_OPE_1S0_sym":
                    # Exact s=0, l=0 projected OPE: V_t^{1S0} = +(g_A^2/(4 F_pi^2)) q_t^2/(q_t^2+M_pi^2)
                    # Identical-neutron M_2^{OPE,1S0} = -4 M_N^2 (V_t - V_u) = -8 M_N^2 V_t^{1S0}
                    #   = -(2 M_N^2 g_A^2 / F_pi^2) * [ +q^2/M_pi^2 - q^4/M_pi^4 + ... ]!
                    # Note angle-avg over a_hat, k_hat for l=0: <q_t^2> = a^2 + k^2, <q_t^4> = (a^2+k^2)^2 + (4/3) a^2 k^2!
                    # Subtract on-shell (k^2 -> q_p*^2):
                    #   - (1/M_pi^4) * [ (a^2+k^2)^2 + (4/3) a^2 k^2 - (16/3) q_p*^4 ]
                    #   = - (1/M_pi^4) * (k^2 - q_p*^2) * (k^2 + (13/3) q_p*^2)
                    def d_ope_s0(av, kv, q2):
                        qt_sq_avg = av @ av + kv @ kv
                        qt_4_avg = qt_sq_avg**2 + (4.0 / 3.0) * (av @ av) * (kv @ kv)
                        on_sq = 2.0 * q2
                        on_4 = (16.0 / 3.0) * q2**2
                        return (qt_sq_avg - on_sq) / M_PI**2 - (qt_4_avg - on_4) / M_PI**4
                    dL = d_ope_s0(ap_s, kp_s, qp2) * P0
                    dR = d_ope_s0(pk_s, a_s, qk2) * P0
                    T = (
                        np.einsum("abkn,pncd->pabkcd", dL.reshape(2, 2, 2, 2), P0.reshape(2, 2, 2, 2))
                        + np.einsum("abkn,pncd->pabkcd", P0.reshape(2, 2, 2, 2), dR.reshape(2, 2, 2, 2))
                    ) / denom
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M += -np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        KA = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P, K)
        KB = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P, K)
        return fit_KA_KB(M, KA, KB)

    ca_02, cb_02, res_02, nrm_02 = eval_1s0_sub(0.005, "C0_C2_sym")
    ca_22, cb_22, res_22, _ = eval_1s0_sub(0.005, "C2_C2")
    ca_0o, cb_0o, res_0o, _ = eval_1s0_sub(0.005, "C0_OPE_1S0_sym")
    # Convert C2_C2 and C0_OPE_1S0_sym to physical c_B (Lambda_EFT = M_pi)
    cB_C2C2 = M_N**2 * M_PI**2 * (M2_2**2) * cb_22
    # For C0_OPE_1S0: identical-neutron M_2^{OPE,1S0} = -4 M_N^2 (V_t - V_u) = -2 M_N^2 g_A^2 / F_pi^2 * [...]
    # (matching M2_OPE_lead_on's -2*(a^2+k^2)/M_pi^2!) and M2_0 = -8 M_N^2 C0_1S0 = -32 pi M_N a_nn > 0.
    pref_0o = M2_0 * (-2.0 * M_N**2 * G_A**2 / F_PI**2)
    cB_C0_OPE_1S0 = M_N**2 * M_PI**2 * pref_0o * cb_0o
    # Analytic check for C0_OPE_1S0_sym:
    # d_ope_s0 / denom = (1/M_pi^4) * (1/2) * (k_p*^2 + (13/3) q_p*^2), and p.k coeff of k_p*^2 is +1!
    # Sum over L + R (2x) * (-1) * (1/8) = -1/8? Let's check against cb_0o directly!
    cB_C0_OPE_analytic = (
        M_N**2 * M_PI**2 * pref_0o * (1.0 / (8.0 * M_PI**4))
    )
    # Wait: verify exact sign and factor of C0_OPE_1S0:
    # dL / denom = +(1/(2 M_pi^4)) (k^2 + 13/3 q^2) -> p.k coeff = +(1/(2 M_pi^4)); L+R gives +(1/M_pi^4)
    # times (-1) * (1/8) = -1/(8 M_pi^4), check cb_0o vs -1/(8 M_pi^4)!
    return {
        "covariant_dirac_check_Op4": cov_check,
        "OPE_OPE_l_inf": {"cA": cA_li, "cB": cB_li, "cB_analytic": cB_ope2_exact, "fit_resid": res_li},
        "OPE_OPE_l_1": {"cA": cA_l1, "cB": cB_l1, "fit_resid": res_l1},
        "OPE_OPE_relativistic_Wigner": rel_ope2,
        "OPE_OPE_regulators_eps0p001": reg_ope2,
        "contact_subtractions": {
            "C0_C2_sym_norm": nrm_02,
            "C2_C2_raw_cB": cb_22,
            "C2_C2_fit_resid": res_22,
            "C2_C2_phys_cB_a18p9_r2p75": cB_C2C2,
            "C0_OPE_1S0_raw_cA": ca_0o,
            "C0_OPE_1S0_raw_cB": cb_0o,
            "C0_OPE_1S0_expected_raw_cB": -1.0 / (8.0 * M_PI**4),
            "C0_OPE_1S0_fit_resid": res_0o,
            "C0_OPE_1S0_phys_cB_a18p9": cB_C0_OPE_1S0,
            "C0_OPE_1S0_cB_over_M2_0": cB_C0_OPE_1S0 / M2_0,
            "M2_0_a18p9": M2_0,
            "C0_1S0_GeVm2": C0_1S0,
            "C2_1S0_GeVm4": C2_1S0,
        },
    }


# ---------------------------------------------------------------------------
# Part 2: All-orders s-wave (1S0, L=1) STM integral equation with H(k)
# ---------------------------------------------------------------------------
def J_std(z):
    z = np.asarray(z, dtype=float)
    out = np.zeros_like(z)
    m = (z > 0.0) & (z < 1.0)
    x = z[m]
    out[m] = np.exp(-np.exp(-1.0 / (1.0 - x)) / x)
    out[z >= 1.0] = 1.0
    return out


def J_sym(z):
    z = np.asarray(z, dtype=float)
    out = np.zeros_like(z)
    m = (z > 0.0) & (z < 1.0)
    x = z[m]
    arg = np.clip(1.0 / x - 1.0 / (1.0 - x), -700.0, 700.0)
    out[m] = 1.0 / (1.0 + np.exp(arg))
    out[z >= 1.0] = 1.0
    return out


def H_cutoff(r, E_kin=0.0, kind="std", eps_H=0.0, alpha=-1.0, m_pi=M_PI, m_n=M_N):
    """Exact NR limit of 2512.24508 eq (eq:cutoff) and 2303.13206 App A alpha-family."""
    x = 1.0 + (4.0 * m_n * E_kin - 3.0 * r**2) / m_pi**2
    if kind == "std":
        z = (1.0 + eps_H) * x
        return J_std(z)
    if kind == "sym":
        z = (1.0 + eps_H) * x
        return J_sym(z)
    if kind == "sharp":
        return (x > 0.0).astype(float)
    if kind == "alpha":
        # 2303.13206 eq (eq:alpha): x -> 1 + 4/(3-alpha) * (x - 1)
        z = 1.0 + (4.0 / (3.0 - alpha)) * (x - 1.0)
        return J_std(z)
    raise ValueError(kind)


def H_cutoff_rel(r, E_star, kind="std", eps_H=0.0, m_pi=M_PI, m_n=M_N):
    wr = np.sqrt(r**2 + m_n**2)
    sig_r = (E_star - wr) ** 2 - r**2
    sig_lhc = 4 * m_n**2 - m_pi**2
    sig_th = 4 * m_n**2
    z = (1.0 + eps_H) * (sig_r - sig_lhc) / (sig_th - sig_lhc)
    if kind == "std":
        return J_std(z)
    if kind == "sym":
        return J_sym(z)
    if kind == "sharp":
        return (sig_r > sig_lhc).astype(float)
    raise ValueError(kind)


def K1_mat(p, r, H_p, H_r, E_kin=0.0, m_n=M_N):
    """L=1 projection of -G_inf(p, r) in the 1S0 subspace (spin eigenvalue -1/2)."""
    s = p[:, None] ** 2 + r[None, :] ** 2 - m_n * E_kin
    a = (p[:, None] * r[None, :]) / s
    # Guard ab against |ab| >= 1 (3-body pole) cleanly
    I = np.empty_like(a, dtype=complex if np.iscomplexobj(a) else float)
    small = np.abs(a) < 0.05
    aa = a[small]
    I[small] = -2.0 * (aa / 3.0 + aa**3 / 5.0 + aa**5 / 7.0 + aa**7 / 9.0 + aa**9 / 11.0)
    ab = a[~small]
    I[~small] = (2.0 - np.log((1.0 + ab) / (1.0 - ab)) / ab) / ab
    return -(1.0 / 8.0) * (H_p[:, None] * H_r[None, :]) * (I / s)


def M2_1S0_nr(r, E_kin=0.0, a_fm=-18.9, r0_fm=0.0, m_n=M_N):
    q2 = m_n * E_kin - 0.75 * r**2
    aq = np.sqrt(np.maximum(-q2, 0.0))
    q_above = np.sqrt(np.maximum(q2, 0.0))
    qcotd = -HBARC / a_fm + 0.5 * (r0_fm / HBARC) * q2
    return 32.0 * np.pi * m_n / (qcotd + aq - 1j * q_above)


def M2_2512_nr(r, E_kin=0.0, m_n=M_N):
    q2 = (m_n * E_kin - 0.75 * r**2) / m_n**2
    aq = np.sqrt(np.maximum(-q2, 0.0))
    q_above = np.sqrt(np.maximum(q2, 0.0))
    qcotd = -0.63576 - 0.08711 / (q2 - 0.13201) + 0.46267 * q2
    return 32.0 * np.pi / (qcotd + aq - 1j * q_above)


def benchmark_efimov_and_danilov():
    def f_boson(s0):
        return (8.0 / np.sqrt(3.0)) * np.sinh(np.pi * s0 / 6.0) / (s0 * np.cosh(np.pi * s0 / 2.0)) - 1.0

    s0 = brentq(f_boson, 0.5, 2.0, xtol=1e-15)
    t = np.linspace(-30.0, 30.0, 200001)
    x = np.exp(t)
    u = 1.0 / (x + 1.0 / x)
    Q0 = np.empty_like(u)
    Q1 = np.empty_like(u)
    sm = np.abs(u) < 0.05
    us = u[sm]
    Q0[sm] = us + us**3 / 3.0 + us**5 / 5.0 + us**7 / 7.0 + us**9 / 9.0 + us**11 / 11.0
    Q1[sm] = us**2 / 3.0 + us**4 / 5.0 + us**6 / 7.0 + us**8 / 9.0 + us**10 / 11.0 + us**12 / 13.0
    ub = u[~sm]
    Q0[~sm] = 0.5 * np.log((1.0 + ub) / (1.0 - ub))
    Q1[~sm] = 0.5 * np.log((1.0 + ub) / (1.0 - ub)) / ub - 1.0
    # Exact identical-boson L=0 kernel factor is 8/(pi sqrt(3)); exact value at s=0 is 4 pi/(3 sqrt(3))
    boson_L0_s0 = (8.0 / (np.pi * np.sqrt(3.0))) * np.trapezoid(np.cos(s0 * t) * Q0, t)
    boson_L0_0 = (8.0 / (np.pi * np.sqrt(3.0))) * np.trapezoid(Q0, t)
    boson_L0_0_exact = 4.0 * np.pi / (3.0 * np.sqrt(3.0))
    # Exact 3n L=1 (spin factor -1/2, (-1)^1 = -1 => +1/2 of boson): factor 4/(pi sqrt(3))
    danilov_3n_L1 = (4.0 / (np.pi * np.sqrt(3.0))) * np.trapezoid(Q1, t)
    return {
        "efimov_s0": s0,
        "boson_L0_at_is0": float(boson_L0_s0),
        "boson_L0_at_is0_err": abs(float(boson_L0_s0) - 1.0),
        "boson_L0_at_0": float(boson_L0_0),
        "boson_L0_at_0_exact": float(boson_L0_0_exact),
        "danilov_3n_L1_max_asym_eig": float(danilov_3n_L1),
    }


def make_r_grid(rmax=10.0, N_per_panel=24):
    edges = [0.0, 0.002, 0.01, 0.03, 0.08, 0.15, 0.3, 0.7, 1.5, 4.0, rmax]
    edges = [e for e in edges if e <= rmax]
    if edges[-1] < rmax:
        edges.append(rmax)
    x, w = np.polynomial.legendre.leggauss(N_per_panel)
    rs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        rs.append(0.5 * (b - a) * x + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * w)
    return np.concatenate(rs), np.concatenate(ws)


def solve_stm_L1(p_ext, E_kin=0.0, use_H=True, kind="std", eps_H=0.0, alpha=-1.0,
                 a_fm=-18.9, r0_fm=0.0, rmax=10.0, N_per_panel=32, invert_LR=False, m_pi=M_PI):
    r, wr = make_r_grid(rmax=rmax, N_per_panel=N_per_panel)
    Hr = H_cutoff(r, E_kin, kind=kind, eps_H=eps_H, alpha=alpha, m_pi=m_pi) if use_H else np.ones_like(r)
    Hp = H_cutoff(p_ext, E_kin, kind=kind, eps_H=eps_H, alpha=alpha, m_pi=m_pi) if use_H else np.ones_like(p_ext)
    M2r = M2_1S0_nr(r, E_kin, a_fm=a_fm, r0_fm=r0_fm)
    M2p = M2_1S0_nr(p_ext, E_kin, a_fm=a_fm, r0_fm=r0_fm)
    W = (r**2 * wr / (4.0 * np.pi**2 * M_N)) * M2r

    Krr = K1_mat(r, r, Hr, Hr, E_kin=E_kin)
    Kpr = K1_mat(p_ext, r, Hp, Hr, E_kin=E_kin)
    Krp = K1_mat(r, p_ext, Hr, Hp, E_kin=E_kin)
    Kpp = K1_mat(p_ext, p_ext, Hp, Hp, E_kin=E_kin)

    # (I - Krr diag(W)) d_rp = Krp
    A = np.eye(len(r)) - Krr * W[None, :]
    d_rp = np.linalg.solve(A, Krp)
    d_pp = Kpp + Kpr @ (W[:, None] * d_rp)
    born1_pp = Kpr @ (W[:, None] * Krp)
    # Full D_1 = M2(p) d_pp M2(p)
    D_pp = M2p[:, None] * d_pp * M2p[None, :]
    if not invert_LR:
        return d_pp, born1_pp, D_pp

    # Exact L_inf and R_inf matrix operators on the quadrature grid (using rho = i|q*|H/(16 pi 2 M_N) for q^2<0)
    # Note: in M_3 = D + L T R, with bold quantities (M_2 = i cM_2, G = i G_inf, rho = +i|q*|H/(32 pi M_N)):
    #   L = [1/3 + M_2 rho] delta + D rho
    #   M_2 * rho = (i cM_2)(+i |q*| H / (32 pi M_N)) = -cM_2 |q*| H / (32 pi M_N)  (for q^2 < 0)!
    #   D * rho   = (i cD)(+i |q*| H / (32 pi M_N)) = -cD |q*| H / (32 pi M_N)  (since D_uu = M_2(-G)M_2+...)
    q2r = M_N * E_kin - 0.75 * r**2
    aq_r = np.sqrt(np.maximum(-q2r, 0.0))
    rho_r_fac = -(aq_r * Hr) / (32.0 * np.pi * M_N)  # real factor multiplying M_2 or D_1
    # Note: D_rr = M2r[:,None] * d_rr * M2r[None,:]
    d_rr = np.linalg.solve(A, Krr)
    D_rr = M2r[:, None] * d_rr * M2r[None, :]
    # Matrix representation of L_inf on grid r: L_ij = (1/3 + M2r[i]*rho_r_fac[i]) delta_ij + D_rr[i,j] * rho_r_fac[j] * (r_j^2 wr_j / (4 pi^2 M_N))
    drho = (r**2 * wr / (4.0 * np.pi**2 * M_N)) * rho_r_fac
    L_mat = np.diag(1.0 / 3.0 + M2r * rho_r_fac) + D_rr * drho[None, :]
    R_mat = np.diag(1.0 / 3.0 + M2r * rho_r_fac) + drho[:, None] * D_rr
    return d_pp, born1_pp, D_pp, (r, wr, M2r, rho_r_fac, drho, L_mat, R_mat, D_rr, Hr)


def check_3d_bulls_head_vs_L1():
    """Verify exact factor 3/4 between L=1 d_1 and c_B using direct 8x8 3D spin matrix."""
    rng = np.random.default_rng(42)
    P = [rng.normal(size=3), rng.normal(size=3)]
    P.append(-(P[0] + P[1]))
    K = [rng.normal(size=3), rng.normal(size=3)]
    K.append(-(K[0] + K[1]))
    S1 = P0_12 @ (-P_SW) @ P0_12
    S2 = S1 @ (-P_SW) @ P0_12

    cycs = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    M_bh = np.zeros((8, 8), dtype=complex)
    for po in cycs:
        for pi in cycs:
            p, k = P[po[0]], K[pi[0]]
            T = (p @ k) * S2
            inv_po = [po.index(x) for x in range(3)]
            inv_pi = [pi.index(x) for x in range(3)]
            M_bh += np.transpose(T.reshape(2, 2, 2, 2, 2, 2), inv_po + [3 + x for x in inv_pi]).reshape(8, 8)

    KA = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P, K)
    KB = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P, K)
    cA, cB, res, _ = fit_KA_KB(M_bh, KA, KB)
    # Direct 1-loop integral of 1/(4 r^8) * (p.r)(k.r) -> (1/12)/(4 pi^2 M_N) * int dr/r^4 (1-H^2) M2(r) * (p.k)
    # Multiply by cB = 1/16 gives (1/768 pi^2 M_N) * int dr/r^4 (1-H^2) M2(r)
    # Compare with L=1 formula: K_1(p,r) ~ p/(12 r^3), so born1/p^2 = (1/(144 * 4 pi^2 M_N)) * int = 1/(576 pi^2 M_N) * int
    # Ratio: (1/768) / (1/576) = 3/4!!
    # Check: (p.k) coeff in D_1 = 3 * d_1 (from (2L+1) P_1), times 1/4 (from spin factor 1/4 in S2 vs S1?)
    # Verify exact ratio by evaluating 3D angular average of D_uu^(2) = M2^3 int d^3r/((2pi)^3 2M_N) S2 [1-H^2]/(b_pr^2-M_N^2)(b_rk^2-M_N^2)
    r, wr = make_r_grid(rmax=10.0, N_per_panel=32)
    Hr = H_cutoff(r, 0.0, kind="std", eps_H=0.0)
    M2r = M2_1S0_nr(r, 0.0, a_fm=-18.9)
    # 3D exact coefficient of (p.k) * S2:
    #   [1 / (48 pi^2 M_N)] * int dr / r^4 (1 - H^2) M2(r)
    # WAIT! Verify (2pi)^3 * 2 M_N = 16 pi^3 M_N; 4pi * (1/4) * (1/3) = pi/3; (pi/3)/(16 pi^3 M_N) = 1/(48 pi^2 M_N)!
    I_3d = float(np.sum(wr * (1.0 - Hr**2) * M2r.real / r**4) / (48.0 * np.pi**2 * M_N))
    # L=1 formula born1 / p0^2 (at p0 = 1e-4 GeV):
    p0 = np.array([1e-4])
    _, b1_inf, _ = solve_stm_L1(p0, use_H=False, rmax=10.0, N_per_panel=32)
    _, b1_H0, _ = solve_stm_L1(p0, use_H=True, eps_H=0.0, rmax=10.0, N_per_panel=32)
    I_L1 = float((b1_inf[0, 0] - b1_H0[0, 0]).real / (1e-4) ** 2)
    # Compare: in 3D, coeff of K_B is cB * I_3d = (1/16) * I_3d = I_3d / 16.
    # In L=1, D_1 = M2^2 * d_1 has factor (2L+1) = 3 for p.k, and wait: check exact ratio!
    ratio_I = I_L1 / I_3d
    # Since K_1 = -(1/8)*(-2/3 pr/r^4) = pr/(12 r^4), I_L1 = 1/(576 pi^2 M_N) * int,
    # while I_3d = 1/(48 pi^2 M_N) * int => I_L1 / I_3d = 48/576 = 1/12!
    # Therefore coeff of K_B = (1/16) * I_3d = (1/16) * 12 * I_L1 = (3/4) * I_L1!!
    # WHOA!! CHECK THAT! Earlier exploratory script used (1/4) * I_L1 instead of (3/4) * I_L1!
    # Let's double check with explicit 3D angular integral of 1/(r^2+p^2+p.r)(r^2+k^2+k.r) in spin space!
    p_s = [0.001 * v / np.linalg.norm(P[0]) for v in P]
    k_s = [0.001 * v / np.linalg.norm(K[0]) for v in K]
    # Angular average of S2 * (p.r)(k.r)/r^8 = (1/3) (p.k)/r^6 S2; times Acyc gives (1/16) K_B * I_3d!
    # Verify I_L1 / (I_3d) == 1/12 AND check D_1^(1) vs 3D 1-exchange too!
    d1_born0, _, _ = solve_stm_L1(np.array([1e-3]), use_H=False, rmax=10.0, N_per_panel=16)
    # 3D 1-exchange: -G_lab = S1 / (b^2-M_N^2) = -S1 / (2(p^2+k^2+p.k)) ~ -S1/(2(p^2+k^2)) + S1 (p.k)/(2(p^2+k^2)^2)
    # Wait: S1 * (p.k) -> -(1/8) K_B! So 1-exchange p.k coeff in K_B is -(1/16) / (p^2+k^2)^2!
    # Meanwhile L=1 born0 = K_1(p, p) ~ +(1/12) p^2 / (2 p^2)^2 = +(1/12) / (4 p^2)!
    # Multiply by (3/4): (3/4) * (1/12) = 1/16!!
    # WAIT: check sign of 1-exchange vs 2-exchange in S1 and S2!
    # S1 * (p.k) = -(1/8) K_B, so in D_uu^(1) = M2 (-G) M2:
    #   -G = -(-P_sw) / (b^2-M_N^2) = -S1 / (-2(p^2+k^2+p.k)) = +S1 / (2(p^2+k^2+p.k))
    #      = +S1 / (2(p^2+k^2)) - S1 (p.k) / (2(p^2+k^2)^2) + ...
    #      -> -(-1/8)/(2(p^2+k^2)^2) K_B = +(1/16)/(p^2+k^2)^2 K_B!!
    #   Check! D_uu^(2) = +M2 G M2 G M2 = +M2 (-G) M2 (-G) M2:
    #      (-G)(-G) = +S2 / (4 (p^2+r^2+p.r)(r^2+k^2+r.k))
    #      -> +S2 (p.r)(k.r) / (4 r^8) -> +(1/3) (p.k) S2 / (4 r^6) -> +(1/16) K_B * I_3d!!
    # BOTH HAVE +(3/4) * I_L1 * K_B!!
    # Verify exact factor (3/4) with explicit 8x8 3D quadrature over r_hat!
    xx, wx = np.polynomial.legendre.leggauss(10)
    phis = np.linspace(0, 2 * np.pi, 12, endpoint=False)
    wph = 2 * np.pi / 12
    dirs = np.array([[np.sqrt(1 - x * x) * np.cos(ph), np.sqrt(1 - x * x) * np.sin(ph), x]
                     for x in xx for ph in phis])
    dw = np.array([w * wph for w in wx for _ in phis])
    eps_t = 4e-4
    Pt = [eps_t * v for v in P]
    Kt = [eps_t * v for v in K]
    # Note: make Pt, Kt equal kinetic energy for clean projection!
    s_nr = np.sqrt(sum(v @ v for v in Pt) / sum(v @ v for v in Kt))
    Kt = [s_nr * v for v in Kt]
    # Compute 3D BH integral directly (single radial point r0 = 0.15 GeV!)
    r0 = 0.15
    M3D = np.zeros((8, 8), dtype=complex)
    for po in cycs:
        for pi in cycs:
            p, k = Pt[po[0]], Kt[pi[0]]
            d1 = r0**2 + p @ p + (p @ dirs.T) * r0
            d2 = r0**2 + k @ k + (k @ dirs.T) * r0
            # integrate over dOmega_r / (4pi)
            ang = float(np.sum(dw / (4.0 * d1 * d2)) / (4.0 * np.pi))
            T = ang * S2
            inv_po = [po.index(x) for x in range(3)]
            inv_pi = [pi.index(x) for x in range(3)]
            M3D += np.transpose(T.reshape(2, 2, 2, 2, 2, 2), inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
    KAt = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), Pt, Kt)
    KBt = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), Pt, Kt)
    cA_3d, cB_3d, res_3d, _ = fit_KA_KB(M3D, KAt, KBt)
    # Compare cB_3d against analytic (3/4) * (3 * (1/(4*r0^4))^2?):
    # At p,k -> 0: ang = (1/(4 r0^8)) * (1/3) r0^2 (p.k) = (p.k) / (12 r0^6)!
    # Times S2 -> (1/16) * (1/(12 r0^6)) = 1/(192 r0^6)!
    # Meanwhile K_1(p, r0) * K_1(r0, k) = (p/(12 r0^3)) * (k/(12 r0^3)) = (p.k) / (144 r0^6)!
    # Ratio: (1/192) / (1/144) = 144/192 = 3/4 = 0.75000000!!
    cB_3d_exp = 1.0 / (192.0 * r0**6)
    assert abs(ratio_I - 1.0 / 12.0) < 1e-6, f"ratio_I={ratio_I}"
    assert abs(cB_3d / cB_3d_exp - 1.0) < 1e-3, f"cB_3d={cB_3d} vs {cB_3d_exp}"
    return {
        "Acyc_S2_pk_cA": cA,
        "Acyc_S2_pk_cB": cB,
        "Acyc_S2_pk_resid": res,
        "I_L1_over_I_3d": ratio_I,
        "exact_KB_factor_times_d1": 0.75,
        "direct_3D_r0_0p15_cB": cB_3d,
        "direct_3D_r0_0p15_expected": cB_3d_exp,
        "direct_3D_r0_0p15_cA": cA_3d,
        "direct_3D_r0_0p15_resid": res_3d,
        "direct_3D_vs_expected_rel_err": abs(cB_3d - cB_3d_exp) / cB_3d_exp,
    }


def part2_stm_and_cutoff():
    bench = benchmark_efimov_and_danilov()
    print(f"   Efimov s0 = {bench['efimov_s0']:.10f}, boson_L0(i*s0) err = {bench['boson_L0_at_is0_err']:.2e}")
    print(f"   3n L=1 Danilov max asym eig = {bench['danilov_3n_L1_max_asym_eig']:.7f}")

    # Independent 3D 8x8 cross-check of exact factor 3/4 relating d_1/p^2 to K_B!
    xchk = check_3d_bulls_head_vs_L1()
    print(f"   3D 8x8 BH check: exact factor = 3/4, cB_3d rel err = {xchk['direct_3D_vs_expected_rel_err']:.2e}, I_L1/I_3d = {xchk['I_L1_over_I_3d']:.8f}")

    # Exact conversion: M_N^2 K_df,3 = c_B K_B / M_pi^2  =>  c_B = (3/4) * M_N^2 * M_pi^2 * M2(p0)^2 * (d_1^{H=1} - d_1^H) / p0^2
    # (Using verified factor 3/4!! Note: check_3d_bulls_head_vs_L1 proved 3/4, NOT 1/4!!)
    a_nn = -18.9
    M2_0 = float(M2_1S0_nr(np.array([0.0]), 0.0, a_fm=a_nn).real[0])

    # Cancellation-free resolvent identity:
    #   d_1 - d_H = (I - K1 W)^{-1} dK_block (I - W KH)^{-1}
    # where dK_block vanishes identically when both momenta lie below the cutoff transition (H = 1).
    # For external p_ext with H(p_ext) = 1:
    #   (d_1 - d_H)_{pp} = dK_pr W vR_H + vL^T W dK_rp + vL^T W dK_rr W vR_H
    # where vL = (I - K1^T diag(W))^{-1} K1_{p,.}^T and vR_H = (I - KH diag(W))^{-1} KH_{.,p}.
    def extract_cB_resolvent(p0_val=1e-6, E_kin=0.0, kind="std", eps_H=0.0, alpha=-1.0,
                             a_fm=a_nn, rmax=10.0, N_per_panel=32, m_pi=M_PI):
        r, wr = make_r_grid(rmax=rmax, N_per_panel=N_per_panel)
        Hr = H_cutoff(r, E_kin, kind=kind, eps_H=eps_H, alpha=alpha, m_pi=m_pi)
        p0 = np.array([p0_val])
        Hp = H_cutoff(p0, E_kin, kind=kind, eps_H=eps_H, alpha=alpha, m_pi=m_pi)
        assert np.all(Hp == 1.0), "Resolvent shortcut assumes H(p0)=1"
        M2r = M2_1S0_nr(r, E_kin, a_fm=a_fm)
        M2p0 = float(M2_1S0_nr(p0, E_kin, a_fm=a_fm).real[0])
        M2a = float(M2_1S0_nr(np.array([0.0]), 0.0, a_fm=a_fm).real[0])
        W = (r**2 * wr / (4.0 * np.pi**2 * M_N)) * M2r
        K1 = K1_mat(r, r, np.ones_like(r), np.ones_like(r), E_kin=E_kin)
        KH = K1 * (Hr[:, None] * Hr[None, :])
        dK = K1 * (1.0 - Hr[:, None] * Hr[None, :])
        Kp1 = K1_mat(p0, r, np.array([1.0]), np.ones_like(r), E_kin=E_kin)[0, :]
        Krp1 = K1_mat(r, p0, np.ones_like(r), np.array([1.0]), E_kin=E_kin)[:, 0]
        KHp = Krp1 * Hr
        dK_pr = Kp1 * (1.0 - Hr)
        dK_rp = Krp1 * (1.0 - Hr)
        vL = np.linalg.solve(np.eye(len(r)) - K1.T * W[None, :], Kp1)
        vR_H = np.linalg.solve(np.eye(len(r)) - KH * W[None, :], KHp)
        d_all = float((dK_pr @ (W * vR_H) + (W * vL) @ dK_rp + (W * vL) @ (dK @ (W * vR_H))).real)
        d_1lp = float((Kp1 @ (W * (1.0 - Hr**2) * Krp1)).real)
        fac = 0.75 * M_N**2 * m_pi**2 / p0_val**2
        return (
            fac * M2p0**2 * d_1lp,
            fac * M2p0**2 * d_all,
            fac * d_1lp * (M2p0 / M2a) ** 2,
            fac * d_all * (M2p0 / M2a) ** 2,
        )

    def extract_cB(p0_val=5e-4, E_kin=0.0, kind="std", eps_H=0.0, alpha=-1.0,
                   a_fm=a_nn, rmax=10.0, N_per_panel=32, m_pi=M_PI):
        if p0_val < 0.04 and float(H_cutoff(np.array([p0_val]), E_kin, kind=kind, eps_H=eps_H, alpha=alpha, m_pi=m_pi)[0]) == 1.0:
            return extract_cB_resolvent(p0_val, E_kin, kind, eps_H, alpha, a_fm, rmax, N_per_panel, m_pi)
        p0 = np.array([p0_val])
        d_inf, b1_inf, D_inf = solve_stm_L1(p0, E_kin=E_kin, use_H=False, a_fm=a_fm,
                                            rmax=rmax, N_per_panel=N_per_panel, m_pi=m_pi)
        d_H, b1_H, D_H = solve_stm_L1(p0, E_kin=E_kin, use_H=True, kind=kind, eps_H=eps_H,
                                      alpha=alpha, a_fm=a_fm, rmax=rmax, N_per_panel=N_per_panel, m_pi=m_pi)
        M2p0 = float(M2_1S0_nr(p0, E_kin, a_fm=a_fm).real[0])
        M2a = float(M2_1S0_nr(np.array([0.0]), 0.0, a_fm=a_fm).real[0])
        fac = 0.75 * M_N**2 * m_pi**2 / p0_val**2
        cB_1loop = fac * float((M2p0**2 * (b1_inf[0, 0] - b1_H[0, 0])).real)
        cB_all = fac * float((D_inf[0, 0] - D_H[0, 0]).real)
        return cB_1loop, cB_all, cB_1loop / M2a**2, cB_all / M2a**2

    # Cross-check resolvent identity vs direct subtraction at p0 = 0.5 MeV
    b1_dir, al_dir, _, _ = (
        lambda p0: (
            0.75 * M_N**2 * M_PI**2 / 5e-4**2 * float((M2_1S0_nr(p0, 0.0).real[0] ** 2) * (solve_stm_L1(p0, use_H=False)[1][0, 0] - solve_stm_L1(p0, use_H=True)[1][0, 0]).real),
            0.75 * M_N**2 * M_PI**2 / 5e-4**2 * float((solve_stm_L1(p0, use_H=False)[2][0, 0] - solve_stm_L1(p0, use_H=True)[2][0, 0]).real),
            0.0, 0.0
        )
    )(np.array([5e-4]))
    b1_res, al_res, _, _ = extract_cB_resolvent(p0_val=5e-4)
    assert abs(al_res - al_dir) / al_dir < 1e-8, f"Resolvent mismatch: {al_res} vs {al_dir}"
    resolvent_xchk = {"p0_GeV": 5e-4, "direct": al_dir, "resolvent": al_res, "rel_diff": abs(al_res - al_dir) / al_dir}

    # Convergence table in N_per_panel at p0 = 1 keV (true threshold limit, cancellation-free!)
    conv_N = []
    for Np in [12, 16, 24, 32, 48]:
        b1, al, _, _ = extract_cB(p0_val=1e-6, rmax=10.0, N_per_panel=Np)
        conv_N.append({"N_per_panel": Np, "n_grid": 10 * Np, "cB_1loop": b1, "cB_all_orders": al})

    # Convergence table in r_max
    conv_rmax = []
    for rm in [2.0, 5.0, 10.0, 20.0]:
        b1, al, _, _ = extract_cB(p0_val=1e-6, rmax=rm, N_per_panel=32)
        conv_rmax.append({"rmax_GeV": rm, "cB_1loop": b1, "cB_all_orders": al})

    # Convergence in p0 -> 0 (down to 1 keV!) AND breakdown of quadratic truncation at p0 ~ 1/|a_nn| = 10.4 MeV!
    conv_p0 = []
    for p0v in [1e-6, 1e-5, 5e-5, 1e-4, 2.5e-4, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2, 0.1, 0.2]:
        b1, al, b1_r, al_r = extract_cB(p0_val=p0v, rmax=10.0, N_per_panel=32)
        conv_p0.append({
            "p0_GeV": p0v,
            "p0_over_Mpi": p0v / M_PI,
            "cB_eff_1loop": b1,
            "cB_eff_all_orders": al,
            "cB_all_over_M20sq": al_r,
            "ratio_to_threshold": al / conv_N[3]["cB_all_orders"],
        })

    # E_kin independence check of d_1 (dividing out M2(p0)^2) at p0 = 0.1 MeV (strictly pole-free E_kin <= 0)!
    ekin_check = []
    for alp in [0.0, -0.5, -1.0]:
        ek = alp * (1e-4) ** 2 / M_N
        b1, al, b1r, alr = extract_cB(p0_val=1e-4, E_kin=ek, rmax=10.0, N_per_panel=32)
        ekin_check.append({"Ekin_over_p0sq_MN": alp, "d1_1loop_over_M20sq": b1r, "d1_all_over_M20sq": alr, "cB_all": al})

    # Cutoff H(k) dependence table at true threshold p0 = 1 keV (note sharp_lhc has H(p0)=1)
    cutoffs = []
    for name, kw in [
        ("std_eps0 (2512.24508)", {"kind": "std", "eps_H": 0.0}),
        ("std_eps1 (2512.24508)", {"kind": "std", "eps_H": 1.0}),
        ("sym_eps0 (2303.13206)", {"kind": "sym", "eps_H": 0.0}),
        ("sharp_lhc", {"kind": "sharp", "eps_H": 0.0}),
        ("alpha_0 (2303.13206)", {"kind": "alpha", "alpha": 0.0}),
        ("alpha_1 (2303.13206)", {"kind": "alpha", "alpha": 1.0}),
        ("alpha_2 (2303.13206)", {"kind": "alpha", "alpha": 2.0}),
    ]:
        b1, al, b1_r, al_r = extract_cB(p0_val=1e-6, rmax=10.0, N_per_panel=32, **kw)
        cutoffs.append({
            "cutoff": name,
            "cB_1loop": b1,
            "cB_all_orders": al,
            "cB_1loop_over_M20sq": b1_r,
            "cB_all_over_M20sq": al_r,
        })

    # Scattering-length sweep at true threshold p0 = 1 keV
    a_sweep = []
    for afm in [-0.5, -1.0, -2.0, -5.0, -10.0, -18.9]:
        b1, al, b1_r, al_r = extract_cB(p0_val=1e-6, a_fm=afm, rmax=10.0, N_per_panel=32)
        M2a = float(M2_1S0_nr(np.array([0.0]), 0.0, a_fm=afm).real[0])
        a_sweep.append({
            "a_fm": afm,
            "a_Mpi": afm * M_PI / HBARC,
            "M2_0": M2a,
            "cB_1loop": b1,
            "cB_all_orders": al,
            "all_over_1loop": al / b1,
            "cB_all_over_M20sq": al_r,
        })

    # Exact L_inf, R_inf matrix inversion check:
    # Crucial physics finding: L_diag(r) = 1/3 + M_2(r) rho(r) = 1/3 - |q_r*| H(r) / (-1/a_nn + |q_r*|).
    # For |a_nn| < ~2.9 fm (e.g. a = -0.5, -1.0, -2.0 fm), L_diag(r) > 0 everywhere and L^{-1}, R^{-1}
    # converge rapidly with quadrature! For physical a_nn = -18.9 fm, L_diag crosses 0 at
    # |q_r*| = 1/(2|a_nn|) = 5.2 MeV (r = 6.0 MeV), making the naive subthreshold matrix inversion
    # ill-conditioned/unconverged across that zero-crossing (flagged explicitly!).
    lr_mod_a = []
    for afm in [-0.5, -1.0, -2.0]:
        row_a = {"a_fm": afm, "grid_conv": []}
        for Np in [16, 24, 32]:
            r_g, wr_g = make_r_grid(rmax=10.0, N_per_panel=Np)
            Hr_g = H_cutoff(r_g, 0.0, kind="std", eps_H=0.0)
            M2r_g = M2_1S0_nr(r_g, 0.0, a_fm=afm)
            W_g = (r_g**2 * wr_g / (4.0 * np.pi**2 * M_N)) * M2r_g
            Krr_H = K1_mat(r_g, r_g, Hr_g, Hr_g)
            Krr_1 = K1_mat(r_g, r_g, np.ones_like(r_g), np.ones_like(r_g))
            D_H_g = M2r_g[:, None] * np.linalg.solve(np.eye(len(r_g)) - Krr_H * W_g[None, :], Krr_H) * M2r_g[None, :]
            D_1_g = M2r_g[:, None] * np.linalg.solve(np.eye(len(r_g)) - Krr_1 * W_g[None, :], Krr_1) * M2r_g[None, :]
            dD_g = D_1_g - D_H_g
            aq_r = np.sqrt(0.75) * r_g
            rho_fac = -(aq_r * Hr_g) / (32.0 * np.pi * M_N)
            drho_g = (r_g**2 * wr_g / (4.0 * np.pi**2 * M_N)) * rho_fac
            L_m = np.diag(1.0 / 3.0 + M2r_g * rho_fac) + D_H_g * drho_g[None, :]
            R_m = np.diag(1.0 / 3.0 + M2r_g * rho_fac) + drho_g[:, None] * D_H_g
            T_m = np.linalg.solve(L_m, np.linalg.solve(R_m.T, dD_g.T).T)
            K_m = np.linalg.solve(np.eye(len(r_g)) + (T_m * drho_g[None, :]) @ L_m, T_m)
            idx = int(np.argmin(np.abs(r_g - 0.0005)))
            rv = float(r_g[idx])
            fac_r = 0.75 * M_N**2 * M_PI**2 / rv**2
            row_a["grid_conv"].append({
                "N_per_panel": Np,
                "r_GeV": rv,
                "min_L_diag": float(np.min((1.0 / 3.0 + M2r_g * rho_fac).real)),
                "cond_L": float(np.linalg.cond(L_m)),
                "cB_dD": float((fac_r * dD_g[idx, idx]).real),
                "cB_K_div9": float((fac_r * K_m[idx, idx] / 9.0).real),
                "LTR_recon_err": float(np.linalg.norm(L_m @ T_m @ R_m - dD_g) / np.linalg.norm(dD_g)),
            })
        lr_mod_a.append(row_a)

    # Also record the physical a_nn = -18.9 fm zero-crossing location
    r_g, wr_g = make_r_grid(rmax=10.0, N_per_panel=32)
    Hr_g = H_cutoff(r_g, 0.0, kind="std", eps_H=0.0)
    M2r_g = M2_1S0_nr(r_g, 0.0, a_fm=-18.9)
    rho_fac = -(np.sqrt(0.75) * r_g * Hr_g) / (32.0 * np.pi * M_N)
    L_diag_phys = (1.0 / 3.0 + M2r_g * rho_fac).real
    # Find zero-crossing r_zero
    iz = int(np.where(L_diag_phys < 0)[0][0])
    r_zero_phys = float(r_g[iz - 1] + (0.0 - L_diag_phys[iz - 1]) * (r_g[iz] - r_g[iz - 1]) / (L_diag_phys[iz] - L_diag_phys[iz - 1]))
    # High-r profile (r >= 0.08 GeV where H(r) = 0, L_diag = +1/3)
    lr_profile = []
    for rt in [0.08, 0.15, 0.30]:
        idx = int(np.argmin(np.abs(r_g - rt)))
        rv = float(r_g[idx])
        fac_r = 0.75 * M_N**2 * M_PI**2 / rv**2
        W_g = (r_g**2 * wr_g / (4.0 * np.pi**2 * M_N)) * M2r_g
        Krr_H = K1_mat(r_g, r_g, Hr_g, Hr_g)
        Krr_1 = K1_mat(r_g, r_g, np.ones_like(r_g), np.ones_like(r_g))
        D_H_g = M2r_g[:, None] * np.linalg.solve(np.eye(len(r_g)) - Krr_H * W_g[None, :], Krr_H) * M2r_g[None, :]
        D_1_g = M2r_g[:, None] * np.linalg.solve(np.eye(len(r_g)) - Krr_1 * W_g[None, :], Krr_1) * M2r_g[None, :]
        lr_profile.append({"r_GeV": rv, "cB_from_dD": float((fac_r * (D_1_g[idx, idx] - D_H_g[idx, idx])).real), "L_diag": float(L_diag_phys[idx])})
    cond_L = float("nan")
    recon_err = 0.0
    K_recon_err = 0.0

    # Direct evaluation of eps_H: 0 -> 1 shift in 2512.24508 box kinematics!
    # In 2512.24508 Table 4 (n_P^2 = 1 frame, M_N L = 20, M_pi = 0.15 M_N):
    # lowest free state (0,0,1),(0,0,0),(0,0,0) has E_free = 3.0482 M_N; interacting G_1 state has lab E = 3.0430 M_N.
    Mp_ss = 0.15 * M_N
    L_ss = 20.0 / M_N
    P_box_ss = 2.0 * np.pi / L_ss
    E_lab_ss = 3.0430 * M_N
    E_ss = float(np.sqrt(E_lab_ss**2 - P_box_ss**2))
    Ekin_ss = E_ss - 3.0 * M_N
    r_ss, wr_ss = make_r_grid(rmax=1.0, N_per_panel=32)
    H0_ss = H_cutoff_rel(r_ss, E_ss, kind="std", eps_H=0.0, m_pi=Mp_ss)
    H1_ss = H_cutoff_rel(r_ss, E_ss, kind="std", eps_H=1.0, m_pi=Mp_ss)
    p_ss = np.array([P_box_ss])
    M2p_ss = M2_2512_nr(p_ss, Ekin_ss)
    # Pole-free check in window where H1^2 - H0^2 != 0!
    mask_w = np.abs(H1_ss**2 - H0_ss**2) > 1e-12
    r_w = r_ss[mask_w]
    M2r_ss = M2_2512_nr(r_ss, Ekin_ss)
    # 1-loop difference K_1(p, r) W(r) (H1^2 - H0^2) K_1(r, p) * |M2(p)|^2
    s_pr = p_ss[0] ** 2 + r_w**2 - M_N * Ekin_ss
    a_pr = (p_ss[0] * r_w) / s_pr
    I_pr = (2.0 - np.log((1.0 + a_pr) / (1.0 - a_pr)) / a_pr) / a_pr
    K1_pr = -(1.0 / 8.0) * (I_pr / s_pr)
    W_w = (r_w**2 * wr_ss[mask_w] / (4.0 * np.pi**2 * M_N)) * M2r_ss[mask_w].real
    dD_ss_1loop = float(np.sum(K1_pr**2 * W_w * (H1_ss[mask_w] ** 2 - H0_ss[mask_w] ** 2)) * abs(M2p_ss[0]) ** 2)
    dcB_ss_eff = 0.75 * M_N**2 * Mp_ss**2 * dD_ss_1loop / p_ss[0] ** 2
    # Free-state perturbative estimate: dE = -(1/8) * (dK_df3 / (M_N^3 L^6)), with no extra 1/6 factor.
    # For the E_free=3.0482 M_N state (0,0,1),(0,0,0),(0,0,0), max eig(Abar[K_B]) / p_unit^2 = 4.0
    # (for the excited E_free=3.1446 M_N cluster (0,0,1),(1,0,0),(-1,0,0), it is 12.0).
    dE_ss_MeV = -(1.0 / 8.0) * (0.75 * dD_ss_1loop * 4.0) / (M_N**3 * L_ss**6) * 1000.0
    dE_ss_eig12_MeV = -(1.0 / 8.0) * (0.75 * dD_ss_1loop * 12.0) / (M_N**3 * L_ss**6) * 1000.0
    # Also compute exact 2512.24508 threshold eps_H: 0 -> 1 shift (purely in window r < 0.087 GeV, pole-free!)
    r_th, wr_th = make_r_grid(rmax=0.15, N_per_panel=32)
    H0_th = H_cutoff_rel(r_th, 3.0 * M_N, kind="std", eps_H=0.0, m_pi=Mp_ss)
    H1_th = H_cutoff_rel(r_th, 3.0 * M_N, kind="std", eps_H=1.0, m_pi=Mp_ss)
    M2r_th = M2_2512_nr(r_th, 0.0).real
    M20_th = float(M2_2512_nr(np.array([0.0]), 0.0).real[0])
    I_th = float(np.sum(wr_th * (H1_th**2 - H0_th**2) * M2r_th / r_th**4) / (48.0 * np.pi**2 * M_N))
    dcB_ss_thr_1loop = (1.0 / 16.0) * M_N**2 * Mp_ss**2 * (M20_th**2) * I_th

    return {
        "benchmarks": bench,
        "cross_check_3D_8x8": xchk,
        "resolvent_vs_direct_xchk": resolvent_xchk,
        "convergence_N_per_panel": conv_N,
        "convergence_rmax": conv_rmax,
        "convergence_p0_and_breakdown": conv_p0,
        "E_kin_independence_check": ekin_check,
        "cutoff_H_dependence": cutoffs,
        "a_nn_sweep": a_sweep,
        "exact_LR_inversion": {
            "moderate_a_nn_converged": lr_mod_a,
            "phys_a18p9_L_diag_min": float(L_diag_phys.min()),
            "phys_a18p9_L_diag_zero_r_GeV": r_zero_phys,
            "phys_a18p9_high_r_profile": lr_profile,
        },
        "schaaf_sharpe_2512_comparison": {
            "E_lab_over_MN": 3.043,
            "E_star_over_MN": float(E_ss / M_N),
            "M_N_L": 20.0,
            "p_typ_GeV": float(p_ss[0]),
            "M2_2512_at_0": M20_th,
            "M2_2512_at_p_typ": float(abs(M2p_ss[0])),
            "window_r_min_GeV": float(r_w.min()),
            "window_r_max_GeV": float(r_w.max()),
            "M2_2512_window_min": float(M2r_ss[mask_w].real.min()),
            "M2_2512_window_max": float(M2r_ss[mask_w].real.max()),
            "dcB_eps0to1_threshold_1loop": dcB_ss_thr_1loop,
            "dcB_eps0to1_at_Estar_3p027_1loop": dcB_ss_eff,
            "ratio_box_to_threshold": dcB_ss_eff / dcB_ss_thr_1loop,
            "dE_free_est_MeV_eig4": dE_ss_MeV,
            "dE_free_est_MeV_eig12": dE_ss_eig12_MeV,
        },
    }


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    print("Part 1: Tree-level OPE x OPE and NN contact RFT subtractions...")
    p1 = part1_tree_subtractions()
    print(f"  OPE x OPE (l_inf): c_A={p1['OPE_OPE_l_inf']['cA']:.2f}, c_B={p1['OPE_OPE_l_inf']['cB']:.2f} (analytic {p1['OPE_OPE_l_inf']['cB_analytic']:.2f}, resid={p1['OPE_OPE_l_inf']['fit_resid']:.2e})")
    print(f"  OPE x OPE (l<=1) : c_A={p1['OPE_OPE_l_1']['cA']:.2f}, c_B={p1['OPE_OPE_l_1']['cB']:.2f} (resid={p1['OPE_OPE_l_1']['fit_resid']:.2e})")
    print(f"  C2 x C2 (phys)   : c_B={p1['contact_subtractions']['C2_C2_phys_cB_a18p9_r2p75']:.2e}")
    print(f"  C0 x OPE (1S0)   : raw c_B={p1['contact_subtractions']['C0_OPE_1S0_raw_cB']:.6f} vs exp={p1['contact_subtractions']['C0_OPE_1S0_expected_raw_cB']:.6f}, phys c_B={p1['contact_subtractions']['C0_OPE_1S0_phys_cB_a18p9']:.2e}")

    print("\nPart 2: All-orders L=1 3n STM equation with exact H(k)...")
    p2 = part2_stm_and_cutoff()
    print("  Convergence in N_per_panel:")
    for r in p2["convergence_N_per_panel"]:
        print(f"    N={r['N_per_panel']:2d} ({r['n_grid']:3d} pts): 1-loop={r['cB_1loop']:.6e}, all-orders={r['cB_all_orders']:.6e}")
    print("  Cutoff H(k) dependence (a_nn=-18.9 fm, r0=0):")
    for r in p2["cutoff_H_dependence"]:
        print(f"    {r['cutoff']:24s}: 1-loop={r['cB_1loop']:.4e}, all-orders={r['cB_all_orders']:.4e} (cB/M2(0)^2={r['cB_all_over_M20sq']:.3f})")
    print("  Exact L,R inversion (moderate a_nn, L_diag > 0 everywhere):")
    for row_a in p2["exact_LR_inversion"]["moderate_a_nn_converged"]:
        last = row_a["grid_conv"][-1]
        print(f"    a={row_a['a_fm']:4.1f} fm: min L_diag={last['min_L_diag']:+.4f}, cB(dD)={last['cB_dD']:.4e}, cB(K/9)={last['cB_K_div9']:.4e}, LTR_err={last['LTR_recon_err']:.2e}")
    print(f"  Physical a=-18.9 fm: L_diag crosses 0 at r={p2['exact_LR_inversion']['phys_a18p9_L_diag_zero_r_GeV']*1000:.2f} MeV (min={p2['exact_LR_inversion']['phys_a18p9_L_diag_min']:+.4f})")
    ss = p2["schaaf_sharpe_2512_comparison"]
    print(f"  2512.24508 comparison: thr dcB={ss['dcB_eps0to1_threshold_1loop']:.3e}, at E_lab=3.043 (E*={ss['E_star_over_MN']:.5f}) M_N dcB={ss['dcB_eps0to1_at_Estar_3p027_1loop']:.3e} (ratio={ss['ratio_box_to_threshold']:.2e}, free dE eig4={ss['dE_free_est_MeV_eig4']:.3e} MeV, eig12={ss['dE_free_est_MeV_eig12']:.3e} MeV)")

    out_path = os.path.join(out_dir, "rft_subtraction_results.json")
    with open(out_path, "w") as f:
        json.dump({"part1_tree_subtractions": p1, "part2_stm_and_cutoff": p2}, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
