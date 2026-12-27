#!/usr/bin/env python3
"""
PC-006687: Exact RFT on-shell subtraction and spectator cutoff H(k) matching
for three-neutron (3n) chiral EFT amplitudes.

Parts:
  1. Tree-level LO 2N x 2N (Weinberg order nu=2): OPE x OPE and C_0 x OPE:
       - Exact 3-particle Hilbert-space QM (M_3 = -8 M_N^3 <Psi|H_2 G_0 H_2|Psi>_conn)
         and finite-volume QC3 (det[1 + K_{df,3} F_3] = 0) sign verification proving
         D_inf^{(u,u),(1)} = -M_2 G_inf^{lab} M_2 = +M_2 P_SW M_2 / (b^2 - M_N^2)
         (fixing the omitted Fermi-exchange minus sign in G^{lab} = -P_SW G^{scal})
       - Covariant Dirac Feynman OPE x OPE (including (i)^3/i = -1) vs on-shell-b (O(p^4) check)
       - Exact RFT partial-wave subtraction M_3 - A[D_inf] with (k_p*/q_p*)^{l'} (p_k*/q_k*)^l:
           * OPE x OPE: full partial waves & l_max = 1 (c_A = 0, c_B = +g_A^4 M_N^6 / (4 F_pi^4 M_pi^2)),
             relativistic Wigner rotations, and NN regulator dependence
           * C_0 x OPE: complete calculation including BOTH 1S0 (s=0, l=0) and spin-triplet
             P-wave (s=1, l=1) pairs, verified both analytically at O(q^4/M_pi^4) and with
             exact full-propagator spherical quadrature for all partial waves and l <= 1 truncation
             (c_A = 0, c_B = +M_N^4 g_A^2 M_{2,0} / (4 F_pi^2 M_pi^2) = -2 g_A^2 M_N^6 C_0 / (F_pi^2 M_pi^2)),
             regulator & relativistic Wigner checks, and C_0-fixing sensitivity (Born, natural,
             LO Weinberg LS equation, and RKE N4LO+ bare contacts)
  2. Tree-level higher-order NN contact residuals: C_0 x C_0 = 0, C_0 x C_2 = 0,
       C_2 x OPE = 0 (exact s=0 + s=1 cancellation), and C_2 x C_2 (c_B = -M_N^2 M_pi^2 M_{2,2}^2 / 16)
  3. All-orders s-wave (1S0, L=1) STM integral equation with exact RFT H(k):
       - Benchmark against exact Efimov constant s_0 = 1.0062378251 and exact
         3n L=1 asymptotic Danilov eigenvalue 0.1368800
       - Independent 3D 8x8 spin-matrix cross-check of 1-loop Bull's-head term
       - Full all-orders D_inf^{H=1} - D_inf^{H} AND exact L_inf, R_inf inversion check
       - Cutoff dependence: std J(z) (eps_H=0,1), sym J_sym(z), sharp theta, alpha=-1,0,1,2
       - Convergence tables in (N_per_panel, r_max, p_0, E_kin)
       - Direct evaluation at Schaaf & Sharpe (2512.24508) box kinematics (E*=3.043 M_N, p~2.1 M_pi)
  4. Two-body-resummed one-exchange and coupled 1S0 + 3P_J one-loop effects:
       - Exact analytic KSW (DR) 1-bubble dressed 1S0 OPE (c_B = -8 pi g_A^2 M_N^5 a_nn^2 / (5 F_pi^2 M_pi))
         and exact numerical half-off-shell LO Weinberg LS (Lambda = 350-1000 MeV)
       - Exact closed-form (sympy + 3D quadrature) 2-body 1-loop iterated 3P_J (OPE^2) x 1S0
         spin-orbit one-exchange residual (c_A = -g_A^4 M_N^5 M_{2,0}/(384 pi F_pi^4 M_pi), c_B/c_A = -16/5)
       - Exact 3-body 1-loop coupled 3P_J-3P_J-1S0 Bull's-head (verified against 3rd-order QM)
         and exact RFT on-shell eps_H: 0->1 cutoff shift in c_A
"""

import itertools
import json
import os
import numpy as np
import sympy as sp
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

    # Exact spherical quadrature for full-propagator partial-wave RFT subtraction (exact up to deg 15)
    nx_pw, nph_pw = 8, 16
    xx_pw, wx_pw = np.polynomial.legendre.leggauss(nx_pw)
    phis_pw = np.linspace(0.0, 2.0 * np.pi, nph_pw, endpoint=False)
    wph_pw = 2.0 * np.pi / nph_pw
    dirs_pw = np.array([
        [np.sqrt(1.0 - x * x) * np.cos(ph), np.sqrt(1.0 - x * x) * np.sin(ph), x]
        for x in xx_pw for ph in phis_pw
    ])
    dw_pw = np.array([w * wph_pw for w in wx_pw for _ in phis_pw]) / (4.0 * np.pi)

    def legP(l, x):
        if l == 0:
            return np.ones_like(x)
        if l == 1:
            return x
        if l == 2:
            return 0.5 * (3.0 * x**2 - 1.0)
        if l == 3:
            return 0.5 * (5.0 * x**3 - 3.0 * x)
        if l == 4:
            return (35.0 * x**4 - 30.0 * x**2 + 3.0) / 8.0
        if l == 5:
            return (63.0 * x**5 - 70.0 * x**3 + 15.0 * x) / 8.0
        raise ValueError(l)

    def precompute_M2_OPE_grid(na, nk, reg_kind="none", lam=0.5):
        A = na * dirs_pw[:, None, :]
        Kv = nk * dirs_pw[None, :, :]
        qt = A - Kv
        qu = A + Kv
        qt2 = np.sum(qt**2, axis=-1)
        qu2 = np.sum(qu**2, axis=-1)
        if reg_kind == "none":
            ft = np.ones_like(qt2)
            fu = np.ones_like(qu2)
        elif reg_kind == "local_G1":
            ft = np.exp(-qt2 / lam**2)
            fu = np.exp(-qu2 / lam**2)
        elif reg_kind == "local_G2":
            ft = np.exp(-((qt2 / lam**2) ** 2))
            fu = np.exp(-((qu2 / lam**2) ** 2))
        elif reg_kind == "nonlocal_G1":
            fv = np.exp(-(na**2 + nk**2) / lam**2)
            ft = np.full_like(qt2, fv)
            fu = np.full_like(qu2, fv)
        elif reg_kind == "nonlocal_G2":
            fv = np.exp(-((na**2 / lam**2) ** 2) - ((nk**2 / lam**2) ** 2))
            ft = np.full_like(qt2, fv)
            fu = np.full_like(qu2, fv)
        else:
            raise ValueError(reg_kind)

        def kron_sd(q):
            s = q[..., 0, None, None] * SX + q[..., 1, None, None] * SY + q[..., 2, None, None] * SZ
            return np.einsum("...ij,...kl->...ikjl", s, s).reshape(q.shape[:-1] + (4, 4))

        t = ft[..., None, None] * kron_sd(qt) / (qt2[..., None, None] + M_PI**2)
        u = fu[..., None, None] * np.einsum("...ab,bc->...ac", kron_sd(qu), P_SIG) / (qu2[..., None, None] + M_PI**2)
        return (M_N**2 * G_A**2 / F_PI**2) * (t - u)

    def proj_M2_from_grid(grid, a, k, l_max=5, barrier_q=None):
        na, nk = np.linalg.norm(a), np.linalg.norm(k)
        ah, kh = a / na, k / nk
        ca, ck = dirs_pw @ ah, dirs_pw @ kh
        wa = np.zeros(len(dirs_pw))
        wk = np.zeros(len(dirs_pw))
        for l in range(l_max + 1):
            fa = 1.0 if barrier_q is None else (na / barrier_q) ** l
            fk = 1.0 if barrier_q is None else (nk / barrier_q) ** l
            wa += fa * (2 * l + 1) * legP(l, ca) * dw_pw
            wk += fk * (2 * l + 1) * legP(l, ck) * dw_pw
        return np.einsum("i,j,ijab->ab", wa, wk, grid)

    def embed2(V4, sa, sb):
        sc = 3 - sa - sb
        V4r = V4.reshape(2, 2, 2, 2)
        T = np.zeros((2, 2, 2, 2, 2, 2), dtype=complex)
        for o0, o1, i0, i1 in itertools.product(range(2), repeat=4):
            val = V4r[o0, o1, i0, i1]
            if val == 0:
                continue
            for c in range(2):
                idx = [0] * 6
                idx[sa] = o0
                idx[sb] = o1
                idx[sc] = c
                idx[3 + sa] = i0
                idx[3 + sb] = i1
                idx[3 + sc] = c
                T[tuple(idx)] += val
        return T.reshape(8, 8)

    # 1a. Covariant Dirac Feynman OPE x OPE (including exact (i)^3/i = -1 from 3 propagators)
    #     minus on-shell-b version (check O(p^4)), and exact sign cross-check against 3-particle
    #     Hilbert-space 2nd-order perturbation theory M_3 = -8 M_N^3 <Psi_out|H_2 G_0 H_2|Psi_in>_conn
    #     and the Schaaf-Sharpe QC3 det[1 + K_{df,3} F_3] = 0!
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
                # Three propagators (i/(q1^2-m^2))(i/(q2^2-m^2))(i/(b^2-M^2)) / i = -1
                M += -kron3(*ops) / den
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
                # Exact RFT 1-exchange: D_inf^{(u,u),(1)} = -M_2 G_inf^{lab} M_2 = +M_2 P_SW M_2 / (b^2 - M_N^2)
                T = np.einsum("abkn,pncd->pabkcd", ML.reshape(2, 2, 2, 2), MR.reshape(2, 2, 2, 2)) / (
                    dot4(b4, b4) - M_N**2
                )
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                MS += np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        diff = float(np.linalg.norm(MF - MS))
        cov_check.append({
            "eps_GeV": eps,
            "norm_MF": float(np.linalg.norm(MF)),
            "norm_diff": diff,
            "diff_over_eps4": diff / eps**4,
        })

    # Direct 3-particle Hilbert-space QM + QC3 sign verification:
    # Verifies M_3^{(2)} = -8 M_N^3 <Psi_out|H_2 G_0 H_2|Psi_in>_conn == +A_cyc[M_2 P_SW M_2/(b^2-M_N^2)]
    a_nn = -18.9 / HBARC   # GeV^-1
    r_nn = 2.75 / HBARC    # GeV^-1
    C0_1S0 = 4.0 * np.pi * a_nn / M_N
    C2_1S0 = np.pi * (a_nn**2) * r_nn / M_N
    M2_0 = -8.0 * M_N**2 * C0_1S0       # = -32 pi M_N a_nn = +9040.72
    M2_2 = -8.0 * M_N**2 * C2_1S0

    def M3_hilbert_2nd(VL_fn, VR_fn, P_cfg, K_cfg, Ekin_v):
        T3 = np.zeros((8, 8), dtype=complex)
        for po in itertools.permutations(range(3)):
            so = perm_sign(po)
            Po = [P_cfg[po[i]] for i in range(3)]
            inv_po = [po.index(i) for i in range(3)]
            for pi in itertools.permutations(range(3)):
                si = perm_sign(pi)
                Ki = [K_cfg[pi[i]] for i in range(3)]
                inv_pi = [pi.index(i) for i in range(3)]
                Mp = np.zeros((8, 8), dtype=complex)
                for sL in range(3):
                    for sR in range(3):
                        if sL == sR:
                            continue
                        sM = 3 - sL - sR
                        p_sp, k_sp = Po[sL], Ki[sR]
                        b_vec = -(p_sp + k_sp)
                        G0_nr = 1.0 / (Ekin_v - (p_sp @ p_sp + k_sp @ k_sp + b_vec @ b_vec) / (2.0 * M_N))
                        VL = VL_fn(Po[sR], Po[sM], Ki[sR], b_vec)
                        VR = VR_fn(Po[sL], b_vec, Ki[sL], Ki[sM])
                        Mp += embed2(VL, sR, sM) @ embed2(VR, sL, sM) * G0_nr
                T3 += (1.0 / 6.0) * so * si * np.transpose(
                    Mp.reshape(2, 2, 2, 2, 2, 2), inv_po + [3 + x for x in inv_pi]
                ).reshape(8, 8)
        return -8.0 * M_N**3 * T3

    def V_C0_dist(p1, p2, k1, k2):
        return C0_1S0 * P0

    def V_OPE_dist(p1, p2, k1, k2):
        q = p1 - k1
        return -(G_A**2 / (4.0 * F_PI**2)) * np.kron(sdot(q), sdot(q)) / (q @ q + M_PI**2)

    P_sv = [0.0005 * v for v in uP]
    K_sv = [0.0005 * v for v in uK_nr]
    Ek_sv = sum(v @ v for v in P_sv) / (2.0 * M_N)
    M3_c0c0_hilb = M3_hilbert_2nd(V_C0_dist, V_C0_dist, P_sv, K_sv, Ek_sv)
    D_c0c0_plus = np.zeros((8, 8), dtype=complex)
    for po in cycs:
        for pi in cycs:
            p_v, k_v = P_sv[po[0]], K_sv[pi[0]]
            qp2_v = M_N * Ek_sv - 0.75 * (p_v @ p_v)
            kp_v = k_v + 0.5 * p_v
            den_v = -2.0 * (kp_v @ kp_v - qp2_v)
            T_v = np.einsum("abkn,pncd->pabkcd", (M2_0 * P0).reshape(2, 2, 2, 2), (M2_0 * P0).reshape(2, 2, 2, 2)) / den_v
            inv_po = [po.index(x) for x in range(3)]
            inv_pi = [pi.index(x) for x in range(3)]
            D_c0c0_plus += np.transpose(T_v, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
    c0c0_cancel_err = float(np.linalg.norm(M3_c0c0_hilb - D_c0c0_plus) / np.linalg.norm(M3_c0c0_hilb))
    assert c0c0_cancel_err < 1e-13, f"Sign mismatch in C0 x C0: {c0c0_cancel_err}"

    # Verify QFT Dirac M_3 = -(g_A/(2F))^4 A123(op_feyn) vs NR Hilbert space M_3^{OPE2}
    P_q, K_q, E_q = make_onshell_cm(uP, uK, 0.002)
    M3_qft_ope2 = ((G_A / (2.0 * F_PI)) ** 4) * A123(
        lambda p, k: sum(
            -kron3(
                *[
                    vmat(p[idx], k[idx], four(p[idx]) - four(k[idx]))
                    if idx != kk
                    else np.array([
                        [
                            ub(p[kk], o)
                            @ ((slash(four(p[j]) - four(k[j])) @ G5)
                               @ (slash(four(k[kk]) - (four(p[i]) - four(k[i]))) + M_N * I4)
                               @ (slash(four(p[i]) - four(k[i])) @ G5))
                            @ u_sp(k[kk], ii)
                            for ii in range(2)
                        ]
                        for o in range(2)
                    ])
                    for idx in range(3)
                ]
            )
            / (
                (dot4(four(p[i]) - four(k[i]), four(p[i]) - four(k[i])) - M_PI**2)
                * (dot4(four(p[j]) - four(k[j]), four(p[j]) - four(k[j])) - M_PI**2)
                * (
                    dot4(
                        four(k[kk]) - (four(p[i]) - four(k[i])),
                        four(k[kk]) - (four(p[i]) - four(k[i])),
                    )
                    - M_N**2
                )
            )
            for i, j, kk in itertools.permutations(range(3))
        ),
        P_q,
        K_q,
    )
    M3_nr_ope2 = M3_hilbert_2nd(V_OPE_dist, V_OPE_dist, P_q, K_q, E_q - 3.0 * M_N)
    qft_vs_hilb_rel_diff = float(np.linalg.norm(M3_qft_ope2 - M3_nr_ope2) / np.linalg.norm(M3_qft_ope2))
    assert qft_vs_hilb_rel_diff < 1e-4, f"QFT vs Hilbert-space sign mismatch: {qft_vs_hilb_rel_diff}"

    # Verify QC3 root equivalence det[1 + K_{df,3} F_3] = 0 for G^{lab} = -P_SW/(b^2-M_N^2)
    k2_qc, b2m2_qc = 1e-4, -2.0
    g_off_qc = -0.5 / b2m2_qc
    E_qc = -1.0 / (1.0 / k2_qc + g_off_qc)
    f_qc = 1.0 / E_qc
    f3_g0_qc = f_qc / 3.0 - f_qc**2 / (1.0 / k2_qc + f_qc)
    kdf_equiv_qc = -1.0 / f3_g0_qc
    qc3_sign_ratio = float(kdf_equiv_qc / (+k2_qc**2 * 0.5 / b2m2_qc))
    assert abs(qc3_sign_ratio - 1.0) < 1e-3, f"QC3 sign check failed: {qc3_sign_ratio}"

    # Verify Hilbert-space M_3 - D_inf directly for OPE x OPE and C0 x OPE at eps = 0.5 MeV
    M3_ope2_hilb_sv = M3_hilbert_2nd(V_OPE_dist, V_OPE_dist, P_sv, K_sv, Ek_sv)
    M3_c0ope_hilb_sv = (
        M3_hilbert_2nd(V_C0_dist, V_OPE_dist, P_sv, K_sv, Ek_sv)
        + M3_hilbert_2nd(V_OPE_dist, V_C0_dist, P_sv, K_sv, Ek_sv)
    )
    D_ope2_sv = np.zeros((8, 8), dtype=complex)
    D_c0ope_sv = np.zeros((8, 8), dtype=complex)
    for po in cycs:
        p_v, ap_v = P_sv[po[0]], P_sv[po[1]]
        qp2_v = M_N * Ek_sv - 0.75 * (p_v @ p_v)
        qp_v = np.sqrt(qp2_v)
        gp_v = precompute_M2_OPE_grid(qp_v, qp_v)
        for pi in cycs:
            k_v, a_v = K_sv[pi[0]], K_sv[pi[1]]
            qk2_v = M_N * Ek_sv - 0.75 * (k_v @ k_v)
            qk_v = np.sqrt(qk2_v)
            gk_v = precompute_M2_OPE_grid(qk_v, qk_v)
            kp_v, pk_v = k_v + 0.5 * p_v, p_v + 0.5 * k_v
            ap_sv, a_sv = ap_v + 0.5 * p_v, a_v + 0.5 * k_v
            den_v = -2.0 * (kp_v @ kp_v - qp2_v)
            ML_o = proj_M2_from_grid(gp_v, ap_sv, kp_v, l_max=5, barrier_q=qp_v)
            MR_o = proj_M2_from_grid(gk_v, pk_v, a_sv, l_max=5, barrier_q=qk_v)
            MC0 = M2_0 * P0
            inv_po = [po.index(x) for x in range(3)]
            inv_pi = [pi.index(x) for x in range(3)]
            T_oo = np.einsum("abkn,pncd->pabkcd", ML_o.reshape(2, 2, 2, 2), MR_o.reshape(2, 2, 2, 2)) / den_v
            T_co = (
                np.einsum("abkn,pncd->pabkcd", MC0.reshape(2, 2, 2, 2), MR_o.reshape(2, 2, 2, 2))
                + np.einsum("abkn,pncd->pabkcd", ML_o.reshape(2, 2, 2, 2), MC0.reshape(2, 2, 2, 2))
            ) / den_v
            D_ope2_sv += np.transpose(T_oo, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
            D_c0ope_sv += np.transpose(T_co, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
    KA_sv = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P_sv, K_sv)
    KB_sv = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P_sv, K_sv)
    _, cb_oo_hilb, res_oo_hilb, _ = fit_KA_KB(M3_ope2_hilb_sv - D_ope2_sv, KA_sv, KB_sv)
    _, cb_co_hilb, res_co_hilb, _ = fit_KA_KB(M3_c0ope_hilb_sv - D_c0ope_sv, KA_sv, KB_sv)
    sign_verification = {
        "C0_C0_hilb_vs_Dplus_rel_err": c0c0_cancel_err,
        "QFT_Dirac_vs_hilb_OPE2_rel_diff_eps2MeV": qft_vs_hilb_rel_diff,
        "QC3_root_equiv_ratio": qc3_sign_ratio,
        "hilb_OPE2_cB_eps0p5MeV": cb_oo_hilb * M_N**2 * M_PI**2,
        "hilb_OPE2_fit_resid": res_oo_hilb,
        "hilb_C0_OPE_cB_eps0p5MeV": cb_co_hilb * M_N**2 * M_PI**2,
        "hilb_C0_OPE_fit_resid": res_co_hilb,
    }

    # 1b. True RFT partial-wave subtraction for OPE x OPE:
    #     M_3 - A[D_inf] = +A_cyc[(M_2^{off} P_SW M_2^{off} - M_2^{on} P_SW M_2^{on}) / (b^2 - M_N^2)]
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

    def M2_OPE_lead_on(a, k, q_star, l_max=99):
        # Exact leading O(q^2/M_pi^2) half-off-shell vs RFT on-shell
        full = (
            np.kron(sdot(a - k), sdot(a - k)) - (np.kron(sdot(a + k), sdot(a + k)) @ P_SIG)
        ) / M_PI**2
        off_s0 = -2.0 * (a @ a + k @ k) / M_PI**2 * P0
        on_s0 = -4.0 * (q_star**2) / M_PI**2 * P0
        on_full = full - off_s0 + on_s0
        if l_max == 1:
            # In nn, s=1 with even l is Pauli-forbidden, so all O(q^2/M_pi^2)
            # terms of M_2^{OPE} lie strictly in l=0 (s=0) and l=1 (s=1).
            on_l01 = P0 @ on_full @ P0 + P1 @ on_full @ P1
            return full, on_l01
        return full, on_full

    pref_ope = M_N**2 * G_A**2 / F_PI**2
    pref_ope2 = pref_ope**2
    conv_to_c = M_N**2 * M_PI**2 * pref_ope2

    def eval_ope2_diff(eps, mode="l_inf", reg_kind="none", lam=0.5):
        P = [eps * v for v in uP]
        K = [eps * v for v in uK_nr]
        Ekin = sum(v @ v for v in P) / (2 * M_N)
        M = np.zeros((8, 8), dtype=complex)
        for po in cycs:
            p, ap, _ = P[po[0]], P[po[1]], P[po[2]]
            qp2 = M_N * Ekin - 0.75 * (p @ p)
            qp = np.sqrt(max(qp2, 0.0))
            gp_on = precompute_M2_OPE_grid(qp, qp, reg_kind=reg_kind, lam=lam) if mode == "full_reg" else None
            for pi in cycs:
                k, a, _ = K[pi[0]], K[pi[1]], K[pi[2]]
                qk2 = M_N * Ekin - 0.75 * (k @ k)
                qk = np.sqrt(max(qk2, 0.0))
                gk_on = precompute_M2_OPE_grid(qk, qk, reg_kind=reg_kind, lam=lam) if mode == "full_reg" else None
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
                    # Full propagator with regulator; exact RFT on-shell partial-wave subtraction up to l<=5
                    ML_f = pref_ope * M2_OPE_NR_fn(ap_s, kp_s, reg_kind=reg_kind, lam=lam)
                    MR_f = pref_ope * M2_OPE_NR_fn(pk_s, a_s, reg_kind=reg_kind, lam=lam)
                    ML_on = proj_M2_from_grid(gp_on, ap_s, kp_s, l_max=5, barrier_q=qp)
                    MR_on = proj_M2_from_grid(gk_on, pk_s, a_s, l_max=5, barrier_q=qk)
                T = (
                    np.einsum("abkn,pncd->pabkcd", ML_f.reshape(2, 2, 2, 2), MR_f.reshape(2, 2, 2, 2))
                    - np.einsum("abkn,pncd->pabkcd", ML_on.reshape(2, 2, 2, 2), MR_on.reshape(2, 2, 2, 2))
                ) / denom
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M += np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        KA = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P, K)
        KB = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P, K)
        cA, cB, res, nrm = fit_KA_KB(M, KA, KB)
        fac = M_N**2 * M_PI**2 if mode == "full_reg" else conv_to_c
        return cA * fac, cB * fac, res, nrm

    cB_ope2_exact = +(G_A**4) * M_N**6 / (4.0 * F_PI**4 * M_PI**2)
    cA_li, cB_li, res_li, _ = eval_ope2_diff(0.005, mode="l_inf")
    cA_l1, cB_l1, res_l1, _ = eval_ope2_diff(0.005, mode="l_1")
    assert abs(cB_li - cB_ope2_exact) / abs(cB_ope2_exact) < 1e-12
    assert abs(cB_l1 - cB_ope2_exact) / abs(cB_ope2_exact) < 1e-12

    # Relativistic kinematics + Wigner rotations on the s=0 x s=0 term (dL * dR / (b^2-M_N^2))
    # Analytically equals -g_A^4 M_N^6 / (4 F_pi^4 M_pi^2) = -cB_ope2_exact (while s=0 x s=1 gives +2 cB_ope2_exact)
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
                b3 = b4[1:]
                denom = dot4(b4, b4) - M_N**2
                bp = Pp[1:] / Pp[0]
                bk = Pk[1:] / Pk[0]
                DL_out = np.kron(wigner_D_half(bp, ap), wigner_D_half(bp, P[po[2]]))
                DL_in = np.kron(wigner_D_half(bp, k), wigner_D_half(bp, b3))
                DR_out = np.kron(wigner_D_half(bk, p), wigner_D_half(bk, b3))
                DR_in = np.kron(wigner_D_half(bk, a), wigner_D_half(bk, K[pi[2]]))
                dL = DL_out.conj().T @ (-2.0 * (kp_s @ kp_s - qp2) / M_PI**2 * P0) @ DL_in
                dR = DR_out.conj().T @ (-2.0 * (pk_s @ pk_s - qk2) / M_PI**2 * P0) @ DR_in
                T = np.einsum("abkn,pncd->pabkcd", dL.reshape(2, 2, 2, 2), dR.reshape(2, 2, 2, 2)) / denom
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M += np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        KA = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P, K)
        KB = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P, K)
        cA, cB, res, _ = fit_KA_KB(M, KA, KB)
        return cA * conv_to_c, cB * conv_to_c, res

    rel_ope2 = []
    for eps in [0.002, 0.005, 0.01, 0.02, 0.05]:
        ca_r, cb_r, res_r = eval_ope2_rel_s0(eps)
        rel_ope2.append({
            "eps_GeV": eps,
            "cA_rel": ca_r,
            "cB_rel_s0s0": cb_r,
            "cB_s0s0_rel_diff_from_NR": (cb_r - (-cB_ope2_exact)) / abs(cB_ope2_exact),
            "fit_resid": res_r,
        })

    # Regulator check on full_reg OPE x OPE at eps = 0.001 GeV (exact full partial-wave subtraction)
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

    # 1c. Complete C_0 x OPE (same leading Weinberg order nu=2 as OPE x OPE!)
    #     Analytic O(q^4/M_pi^4) decomposition into (s=0, l=0) and (s=1, l=1) channels,
    #     full-propagator verification for all partial waves vs l <= 1 vs l <= 0,
    #     regulator checks, relativistic Wigner check, and C_0-fixing sensitivity!
    cB_C0_OPE_exact = +0.25 * (M_N**4 * G_A**2 / (F_PI**2 * M_PI**2)) * M2_0
    scale_c0_ope = M_N**2 * M_PI**2 * M2_0 * pref_ope / M_PI**4

    def eval_c0_ope_analytic_piece(mode, eps=0.005):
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

                def dM_piece(av, kv, q2):
                    off = av @ av + kv @ kv - 2.0 * q2
                    O_mat = np.kron(sdot(av), sdot(kv)) + np.kron(sdot(kv), sdot(av))
                    s0_term = 2.0 * ((av @ av + kv @ kv) ** 2 + (4.0 / 3.0) * (av @ av) * (kv @ kv) - (16.0 / 3.0) * q2**2) * P0
                    s1_O = 2.0 * off * (P1 @ ((7.0 / 5.0) * O_mat) @ P1)
                    s1_ak = 2.0 * off * (P1 @ ((2.0 / 5.0) * (av @ kv) * np.eye(4)) @ P1)
                    if mode == "s0_l0":
                        return s0_term
                    if mode == "s1_l1_O":
                        return s1_O
                    if mode == "s1_l1_ak":
                        return s1_ak
                    if mode == "s1_l1_total":
                        return s1_O + s1_ak
                    if mode == "total":
                        return s0_term + s1_O + s1_ak
                    raise ValueError(mode)

                dL = dM_piece(ap_s, kp_s, qp2)
                dR = dM_piece(pk_s, a_s, qk2)
                T = (
                    np.einsum("abkn,pncd->pabkcd", dL.reshape(2, 2, 2, 2), P0.reshape(2, 2, 2, 2))
                    + np.einsum("abkn,pncd->pabkcd", P0.reshape(2, 2, 2, 2), dR.reshape(2, 2, 2, 2))
                ) / denom
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M += np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        KA = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P, K)
        KB = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P, K)
        ca, cb, res, _ = fit_KA_KB(M, KA, KB)
        return {
            "raw_cA": ca,
            "raw_cB": cb,
            "phys_cA_a18p9": ca * scale_c0_ope,
            "phys_cB_a18p9": cb * scale_c0_ope,
            "cB_over_M2_0": cb * scale_c0_ope / M2_0,
            "fit_resid": res,
        }

    c0_ope_decomp = {m: eval_c0_ope_analytic_piece(m) for m in ["s0_l0", "s1_l1_O", "s1_l1_ak", "s1_l1_total", "total"]}
    assert abs(c0_ope_decomp["s0_l0"]["raw_cB"] - (-0.25)) < 1e-12
    assert abs(c0_ope_decomp["s1_l1_O"]["raw_cB"] - (+0.35)) < 1e-12
    assert abs(c0_ope_decomp["s1_l1_ak"]["raw_cB"] - (+0.15)) < 1e-12
    assert abs(c0_ope_decomp["s1_l1_total"]["raw_cB"] - (+0.50)) < 1e-12
    assert abs(c0_ope_decomp["total"]["raw_cB"] - (+0.25)) < 1e-12

    # Full-propagator C_0 x OPE check for all partial waves, l <= 1 truncation, l <= 0, and regulators
    def eval_c0_ope_fullprop(eps=5e-4, trunc_both_lmax=None, sub_lmax=5, reg_ope="none", reg_c0="none", lam=0.5):
        P = [eps * v for v in uP]
        K = [eps * v for v in uK_nr]
        Ekin = sum(v @ v for v in P) / (2 * M_N)
        M = np.zeros((8, 8), dtype=complex)
        for po in cycs:
            p, ap, _ = P[po[0]], P[po[1]], P[po[2]]
            qp2 = M_N * Ekin - 0.75 * (p @ p)
            qp = np.sqrt(qp2)
            gp_on = precompute_M2_OPE_grid(qp, qp, reg_kind=reg_ope, lam=lam)
            for pi in cycs:
                k, a, _ = K[pi[0]], K[pi[1]], K[pi[2]]
                qk2 = M_N * Ekin - 0.75 * (k @ k)
                qk = np.sqrt(qk2)
                gk_on = precompute_M2_OPE_grid(qk, qk, reg_kind=reg_ope, lam=lam)
                kp_s, pk_s = k + 0.5 * p, p + 0.5 * k
                ap_s, a_s = ap + 0.5 * p, a + 0.5 * k
                denom = -2.0 * (kp_s @ kp_s - qp2)

                def M2_C0_fn(av, kv, q2, on=False):
                    if reg_c0 == "none":
                        return M2_0 * P0
                    if reg_c0 == "nonlocal_G1":
                        fac = np.exp(-2.0 * q2 / lam**2) if on else np.exp(-(av @ av + kv @ kv) / lam**2)
                        return M2_0 * fac * P0
                    if reg_c0 == "nonlocal_G2":
                        fac = np.exp(-2.0 * (q2 / lam**2) ** 2) if on else np.exp(-((av @ av) / lam**2) ** 2 - ((kv @ kv) / lam**2) ** 2)
                        return M2_0 * fac * P0
                    raise ValueError(reg_c0)

                if trunc_both_lmax is None:
                    ML_ope_f = pref_ope * M2_OPE_NR_fn(ap_s, kp_s, reg_kind=reg_ope, lam=lam)
                    MR_ope_f = pref_ope * M2_OPE_NR_fn(pk_s, a_s, reg_kind=reg_ope, lam=lam)
                    ML_ope_on = proj_M2_from_grid(gp_on, ap_s, kp_s, l_max=sub_lmax, barrier_q=qp)
                    MR_ope_on = proj_M2_from_grid(gk_on, pk_s, a_s, l_max=sub_lmax, barrier_q=qk)
                else:
                    gp_off = precompute_M2_OPE_grid(np.linalg.norm(ap_s), np.linalg.norm(kp_s), reg_kind=reg_ope, lam=lam)
                    gk_off = precompute_M2_OPE_grid(np.linalg.norm(pk_s), np.linalg.norm(a_s), reg_kind=reg_ope, lam=lam)
                    ML_ope_f = proj_M2_from_grid(gp_off, ap_s, kp_s, l_max=trunc_both_lmax, barrier_q=None)
                    MR_ope_f = proj_M2_from_grid(gk_off, pk_s, a_s, l_max=trunc_both_lmax, barrier_q=None)
                    ML_ope_on = proj_M2_from_grid(gp_on, ap_s, kp_s, l_max=trunc_both_lmax, barrier_q=qp)
                    MR_ope_on = proj_M2_from_grid(gk_on, pk_s, a_s, l_max=trunc_both_lmax, barrier_q=qk)

                ML_c0_f, ML_c0_on = M2_C0_fn(ap_s, kp_s, qp2, False), M2_C0_fn(ap_s, kp_s, qp2, True)
                MR_c0_f, MR_c0_on = M2_C0_fn(pk_s, a_s, qk2, False), M2_C0_fn(pk_s, a_s, qk2, True)
                T = (
                    np.einsum("abkn,pncd->pabkcd", ML_ope_f.reshape(2, 2, 2, 2), MR_c0_f.reshape(2, 2, 2, 2))
                    - np.einsum("abkn,pncd->pabkcd", ML_ope_on.reshape(2, 2, 2, 2), MR_c0_on.reshape(2, 2, 2, 2))
                    + np.einsum("abkn,pncd->pabkcd", ML_c0_f.reshape(2, 2, 2, 2), MR_ope_f.reshape(2, 2, 2, 2))
                    - np.einsum("abkn,pncd->pabkcd", ML_c0_on.reshape(2, 2, 2, 2), MR_ope_on.reshape(2, 2, 2, 2))
                ) / denom
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M += np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        KA = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P, K)
        KB = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P, K)
        ca, cb, res, _ = fit_KA_KB(M, KA, KB)
        return ca * M_N**2 * M_PI**2, cb * M_N**2 * M_PI**2, res

    c0_ope_fullprop_checks = []
    for lbl, eps_v, tl, sl in [
        ("all_waves_eps1MeV", 1e-3, None, 5),
        ("all_waves_eps0p5MeV", 5e-4, None, 5),
        ("l_le_1_both_eps1MeV", 1e-3, 1, 1),
        ("l_le_1_both_eps0p5MeV", 5e-4, 1, 1),
        ("l_le_0_1S0_only_eps0p5MeV", 5e-4, 0, 0),
        ("mismatched_fullM3_sub_l1_eps0p5MeV", 5e-4, None, 1),
    ]:
        ca_f, cb_f, res_f = eval_c0_ope_fullprop(eps=eps_v, trunc_both_lmax=tl, sub_lmax=sl)
        c0_ope_fullprop_checks.append({
            "case": lbl,
            "eps_GeV": eps_v,
            "cA": ca_f,
            "cB": cb_f,
            "cB_ratio_to_exact": cb_f / cB_C0_OPE_exact,
            "fit_resid": res_f,
        })

    c0_ope_regulators = []
    for lbl, ro, rc in [
        ("none / none", "none", "none"),
        ("local_G1 / none", "local_G1", "none"),
        ("local_G2 / none", "local_G2", "none"),
        ("nonlocal_G1 / none", "nonlocal_G1", "none"),
        ("nonlocal_G2 / none", "nonlocal_G2", "none"),
        ("none / nonlocal_G1", "none", "nonlocal_G1"),
        ("nonlocal_G1 / nonlocal_G1", "nonlocal_G1", "nonlocal_G1"),
        ("nonlocal_G2 / nonlocal_G2", "nonlocal_G2", "nonlocal_G2"),
    ]:
        ca_r, cb_r, res_r = eval_c0_ope_fullprop(eps=5e-4, trunc_both_lmax=None, sub_lmax=5, reg_ope=ro, reg_c0=rc, lam=0.5)
        c0_ope_regulators.append({
            "reg_ope_c0": lbl,
            "Lambda_GeV": 0.5,
            "cA": ca_r,
            "cB": cb_r,
            "cB_ratio_to_exact": cb_r / cB_C0_OPE_exact,
            "fit_resid": res_r,
        })

    # Exact 4-leg Lorentz-invariant Wigner rotations on the O(q^2/M_pi^2) piece of C_0 x OPE
    # (M_lab = W_out^dag M_cmf W_in, verified to 1.5e-15 against Dirac boosts)
    cA_rel_unit = +(G_A**2 * M_N**4 / F_PI**2) * C0_1S0  # same N3LO 1/m scale as rel5
    c0_ope_rel_wigner = []
    for eps_r in [0.002, 0.005, 0.01]:
        P_r, K_r, E_r = make_onshell_cm(uP, uK, eps_r)
        P4_tot = np.array([E_r, 0.0, 0.0, 0.0])
        M_r = np.zeros((8, 8), dtype=complex)
        for po in cycs:
            for pi in cycs:
                p, ap, bp_v = P_r[po[0]], P_r[po[1]], P_r[po[2]]
                k, a, b_v = K_r[pi[0]], K_r[pi[1]], K_r[pi[2]]
                p4, k4 = four(p), four(k)
                Pp, Pk = P4_tot - p4, P4_tot - k4
                qp2 = (dot4(Pp, Pp) - 4 * M_N**2) / 4.0
                qk2 = (dot4(Pk, Pk) - 4 * M_N**2) / 4.0
                kp_s = boost_to_cmf(k4, Pp)[1:]
                pk_s = boost_to_cmf(p4, Pk)[1:]
                b4 = P4_tot - p4 - k4
                b3 = b4[1:]
                denom = dot4(b4, b4) - M_N**2
                bet_p, bet_k = Pp[1:] / Pp[0], Pk[1:] / Pk[0]
                DL_out = np.kron(wigner_D_half(bet_p, ap), wigner_D_half(bet_p, bp_v))
                DL_in = np.kron(wigner_D_half(bet_p, k), wigner_D_half(bet_p, b3))
                DR_out = np.kron(wigner_D_half(bet_k, p), wigner_D_half(bet_k, b3))
                DR_in = np.kron(wigner_D_half(bet_k, a), wigner_D_half(bet_k, b_v))
                dL_lab = DL_out.conj().T @ (-2.0 * (kp_s @ kp_s - qp2) / M_PI**2 * P0) @ DL_in
                P0L_lab = DL_out.conj().T @ P0 @ DL_in
                dR_lab = DR_out.conj().T @ (-2.0 * (pk_s @ pk_s - qk2) / M_PI**2 * P0) @ DR_in
                P0R_lab = DR_out.conj().T @ P0 @ DR_in
                T = (
                    np.einsum("abkn,pncd->pabkcd", dL_lab.reshape(2, 2, 2, 2), P0R_lab.reshape(2, 2, 2, 2))
                    + np.einsum("abkn,pncd->pabkcd", P0L_lab.reshape(2, 2, 2, 2), dR_lab.reshape(2, 2, 2, 2))
                ) / denom
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M_r += np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        KA_r = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P_r, K_r)
        KB_r = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P_r, K_r)
        ca_w, cb_w, res_w, _ = fit_KA_KB(M_r, KA_r, KB_r)
        sc_w = M_N**2 * M_PI**2 * M2_0 * pref_ope
        c0_ope_rel_wigner.append({
            "eps_GeV": eps_r,
            "cA_rel": ca_w * sc_w,
            "cA_rel_over_unit": (ca_w * sc_w) / cA_rel_unit,
            "cB_rel_shift": cb_w * sc_w,
            "cB_rel_shift_frac": (cb_w * sc_w) / cB_C0_OPE_exact,
            "fit_resid": res_w,
        })

    # Full covariant Dirac 4-fermion contact (scalar or vector) x pseudovector OPE minus RFT D_inf
    # Confirms NR cB up to O(M_pi^2/M_N^2) and reveals completion-dependent N3LO 1/m c_A ~ g_A^2 M_N^4 C_0 / F_pi^2
    def eval_cov_dirac_c0_ope(kind, eps_d=0.001):
        GAMMA_d = [G0, GI[0], GI[1], GI[2]]
        glist = [(1.0, I4)] if kind == "scalar" else [(1.0, GAMMA_d[0]), (-1.0, GAMMA_d[1]), (-1.0, GAMMA_d[2]), (-1.0, GAMMA_d[3])]
        g2_d = (G_A / (2.0 * F_PI)) ** 2
        P_d, K_d, E_d = make_onshell_cm(uP, uK, eps_d)
        P4_d = np.array([E_d, 0.0, 0.0, 0.0])

        def u_m(p3):
            return np.column_stack([u_sp(p3, 0), u_sp(p3, 1)])

        def ub_m(p3):
            return u_m(p3).conj().T @ G0

        nx_d, nph_d = 5, 10
        xx_d, wx_d = np.polynomial.legendre.leggauss(nx_d)
        phis_d = np.linspace(0.0, 2.0 * np.pi, nph_d, endpoint=False)
        dirs_d = np.array([[np.sqrt(1 - x * x) * np.cos(ph), np.sqrt(1 - x * x) * np.sin(ph), x] for x in xx_d for ph in phis_d])
        dw_d = np.array([w * (2.0 * np.pi / nph_d) for w in wx_d for _ in phis_d]) / (4.0 * np.pi)
        G_sl_d = np.array([G0 @ G5, -GI[0] @ G5, -GI[1] @ G5, -GI[2] @ G5])

        def build_cov_grids(qs):
            nd = len(dirs_d)
            us = np.array([u_m(qs * d) for d in dirs_d])
            um = np.array([u_m(-qs * d) for d in dirs_d])
            ubs = np.array([ub_m(qs * d) for d in dirs_d])
            ubm = np.array([ub_m(-qs * d) for d in dirs_d])
            fp = np.array([four(qs * d) for d in dirs_d])
            fm = np.array([four(-qs * d) for d in dirs_d])
            gc0 = np.zeros((nd, nd, 4, 4), dtype=complex)
            for eta, G in glist:
                v11 = np.einsum("iax,xy,jyb->ijab", ubs, G, us)
                v22 = np.einsum("iax,xy,jyb->ijab", ubm, G, um)
                v12 = np.einsum("iax,xy,jyb->ijab", ubs, G, um)
                v21 = np.einsum("iax,xy,jyb->ijab", ubm, G, us)
                gc0 += -C0_1S0 * eta * (
                    np.einsum("ijac,ijbd->ijabcd", v11, v22).reshape(nd, nd, 4, 4)
                    - np.einsum("ijad,ijbc->ijabcd", v12, v21).reshape(nd, nd, 4, 4)
                )
            qt = fp[:, None, :] - fp[None, :, :]
            qu = fp[:, None, :] - fm[None, :, :]
            qt2 = qt[..., 0] ** 2 - np.sum(qt[..., 1:] ** 2, axis=-1)
            qu2 = qu[..., 0] ** 2 - np.sum(qu[..., 1:] ** 2, axis=-1)
            sqt = np.einsum("ijm,mxy->ijxy", qt, G_sl_d)
            squ = np.einsum("ijm,mxy->ijxy", qu, G_sl_d)
            vt1 = np.einsum("iax,ijxy,jyb->ijab", ubs, sqt, us)
            vt2 = np.einsum("iax,ijxy,jyb->ijab", ubm, -sqt, um)
            vu1 = np.einsum("iax,ijxy,jyb->ijab", ubs, squ, um)
            vu2 = np.einsum("iax,ijxy,jyb->ijab", ubm, -squ, us)
            gope = +g2_d * (
                np.einsum("ijac,ijbd->ijabcd", vt1, vt2).reshape(nd, nd, 4, 4) / (qt2[..., None, None] - M_PI**2)
                - np.einsum("ijad,ijbc->ijabcd", vu1, vu2).reshape(nd, nd, 4, 4) / (qu2[..., None, None] - M_PI**2)
            )
            return gope, gc0

        def proj_d(grid, ac, kc, qs):
            na, nk = np.linalg.norm(ac), np.linalg.norm(kc)
            ca, ck = dirs_d @ (ac / na), dirs_d @ (kc / nk)
            wa = sum((na / qs) ** l * (2 * l + 1) * legP(l, ca) * dw_d for l in range(5))
            wk = sum((nk / qs) ** l * (2 * l + 1) * legP(l, ck) * dw_d for l in range(5))
            return np.einsum("i,j,ijab->ab", wa, wk, grid)

        gp_d = {po: build_cov_grids(np.sqrt((dot4(P4_d - four(P_d[po[0]]), P4_d - four(P_d[po[0]])) - 4 * M_N**2) / 4.0)) for po in cycs}
        gk_d = {pi: build_cov_grids(np.sqrt((dot4(P4_d - four(K_d[pi[0]]), P4_d - four(K_d[pi[0]])) - 4 * M_N**2) / 4.0)) for pi in cycs}
        M3_d, D_d = np.zeros((8, 8), dtype=complex), np.zeros((8, 8), dtype=complex)
        for po in cycs:
            p_sp, pa, pb = P_d[po[0]], P_d[po[1]], P_d[po[2]]
            Pp = P4_d - four(p_sp)
            qp = np.sqrt((dot4(Pp, Pp) - 4 * M_N**2) / 4.0)
            bp = Pp[1:] / Pp[0]
            ap_c = boost_to_cmf(four(pa), Pp)[1:]
            for pi in cycs:
                k_sp, ka, kb = K_d[pi[0]], K_d[pi[1]], K_d[pi[2]]
                Pk = P4_d - four(k_sp)
                qk = np.sqrt((dot4(Pk, Pk) - 4 * M_N**2) / 4.0)
                bk = Pk[1:] / Pk[0]
                a_c = boost_to_cmf(four(ka), Pk)[1:]
                kp_c = boost_to_cmf(four(k_sp), Pp)[1:]
                pk_c = boost_to_cmf(four(p_sp), Pk)[1:]
                b4 = four(pa) + four(pb) - four(k_sp)
                b3 = b4[1:]
                den = dot4(b4, b4) - M_N**2
                Prop = slash(b4) + M_N * I4
                ub_a, ub_b, ub_p = ub_m(pa), ub_m(pb), ub_m(p_sp)
                u_k, u_a, u_b = u_m(k_sp), u_m(ka), u_m(kb)
                CL = np.zeros((2, 2, 2, 4), dtype=complex)
                CR = np.zeros((2, 4, 2, 2), dtype=complex)
                for eta, G in glist:
                    CL += -C0_1S0 * eta * (np.einsum("ak,bx->abkx", ub_a @ G @ u_k, ub_b @ G) - np.einsum("ax,bk->abkx", ub_a @ G, ub_b @ G @ u_k))
                    CR += -C0_1S0 * eta * (np.einsum("pa,xb->pxab", ub_p @ G @ u_a, G @ u_b) - np.einsum("pb,xa->pxab", ub_p @ G @ u_b, G @ u_a))
                qtL, quL = four(pa) - four(k_sp), four(pb) - four(k_sp)
                OL = +g2_d * (
                    np.einsum("ak,bx->abkx", vmat(pa, k_sp, qtL), ub_b @ (slash(-qtL) @ G5)) / (dot4(qtL, qtL) - M_PI**2)
                    - np.einsum("ax,bk->abkx", ub_a @ (slash(-quL) @ G5), vmat(pb, k_sp, quL)) / (dot4(quL, quL) - M_PI**2)
                )
                qtR, quR = four(p_sp) - four(ka), four(p_sp) - four(kb)
                OR = +g2_d * (
                    np.einsum("pa,xb->pxab", vmat(p_sp, ka, qtR), (slash(-qtR) @ G5) @ u_b) / (dot4(qtR, qtR) - M_PI**2)
                    - np.einsum("pb,xa->pxab", vmat(p_sp, kb, quR), (slash(-quR) @ G5) @ u_a) / (dot4(quR, quR) - M_PI**2)
                )
                T3 = (np.einsum("abkx,xy,pycd->pabkcd", CL, Prop, OR) + np.einsum("abkx,xy,pycd->pabkcd", OL, Prop, CR)) / den
                DL_out = np.kron(wigner_D_half(bp, pa), wigner_D_half(bp, pb))
                DL_in = np.kron(wigner_D_half(bp, k_sp), wigner_D_half(bp, b3))
                DR_out = np.kron(wigner_D_half(bk, p_sp), wigner_D_half(bk, b3))
                DR_in = np.kron(wigner_D_half(bk, ka), wigner_D_half(bk, kb))
                ML_o = DL_out.conj().T @ proj_d(gp_d[po][0], ap_c, kp_c, qp) @ DL_in
                ML_c = DL_out.conj().T @ proj_d(gp_d[po][1], ap_c, kp_c, qp) @ DL_in
                MR_o = DR_out.conj().T @ proj_d(gk_d[pi][0], pk_c, a_c, qk) @ DR_in
                MR_c = DR_out.conj().T @ proj_d(gk_d[pi][1], pk_c, a_c, qk) @ DR_in
                TD = (
                    np.einsum("abkn,pncd->pabkcd", ML_c.reshape(2, 2, 2, 2), MR_o.reshape(2, 2, 2, 2))
                    + np.einsum("abkn,pncd->pabkcd", ML_o.reshape(2, 2, 2, 2), MR_c.reshape(2, 2, 2, 2))
                ) / den
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M3_d += np.transpose(T3, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
                D_d += np.transpose(TD, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        KA_d = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P_d, K_d)
        KB_d = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P_d, K_d)
        ca_d, cb_d, res_d, _ = fit_KA_KB(M3_d - D_d, KA_d, KB_d)
        cA_v, cB_v = ca_d * M_N**2 * M_PI**2, cb_d * M_N**2 * M_PI**2
        return {
            "contact_completion": kind,
            "eps_GeV": eps_d,
            "cA": cA_v,
            "cA_over_unit": cA_v / cA_rel_unit,
            "cB": cB_v,
            "cB_ratio_to_NR": cB_v / cB_C0_OPE_exact,
            "cB_rel_shift_from_NR": (cB_v - cB_C0_OPE_exact) / cB_C0_OPE_exact,
            "fit_resid": res_d,
        }

    c0_ope_dirac_cov = [eval_cov_dirac_c0_ope("scalar", 0.001), eval_cov_dirac_c0_ope("vector", 0.001)]
    assert abs(c0_ope_dirac_cov[0]["cA_over_unit"] - (-3.0)) < 0.02
    assert abs(c0_ope_dirac_cov[1]["cA_over_unit"] - (+1.0)) < 0.02
    assert abs(c0_ope_dirac_cov[0]["cB_ratio_to_NR"] - 1.0) < 0.015
    assert abs(c0_ope_dirac_cov[1]["cB_ratio_to_NR"] - 1.0) < 0.03

    # LO Weinberg bare C_0(Lambda) tuned via the 1S0 Lippmann-Schwinger equation to a_nn = -18.9 fm
    def solve_LO_Weinberg_C0(lam_v=0.5):
        N_ls = 64
        x_ls, w_ls = np.polynomial.legendre.leggauss(N_ls)
        u_ls = 0.5 * (x_ls + 1.0)
        wu_ls = 0.5 * w_ls
        ks = lam_v * u_ls / (1.0 - u_ls)
        dks = lam_v * wu_ls / (1.0 - u_ls) ** 2
        k_all = np.concatenate([[0.0], ks])
        P_ls, K_ls = k_all[:, None], k_all[None, :]
        ct, wct = np.polynomial.legendre.leggauss(12)
        q2_ls = P_ls[:, :, None] ** 2 + K_ls[:, :, None] ** 2 - 2.0 * P_ls[:, :, None] * K_ls[:, :, None] * ct[None, None, :]
        f_mat = np.exp(-((P_ls / lam_v) ** 4) - ((K_ls / lam_v) ** 4))
        V_ope = (G_A**2 / (4.0 * F_PI**2)) * 0.5 * np.sum(wct[None, None, :] * (q2_ls / (q2_ls + M_PI**2)), axis=-1) * f_mat
        wg = -M_N * dks / (2.0 * np.pi**2)
        T_target = 4.0 * np.pi * a_nn / M_N

        def T0_of_C0(c0):
            V = c0 * f_mat + V_ope
            A_ls = np.eye(N_ls) - V[1:, 1:] * wg[None, :]
            Tk0 = np.linalg.solve(A_ls, V[1:, 0])
            return float(V[0, 0] + V[0, 1:] @ (wg * Tk0))

        c0_sol = brentq(lambda c: 1.0 / T0_of_C0(c) - 1.0 / T_target, -200.0, -20.0)
        assert abs(T0_of_C0(c0_sol) - T_target) / abs(T_target) < 1e-10
        return float(c0_sol)

    coef_per_C0 = -2.0 * G_A**2 * M_N**6 / (F_PI**2 * M_PI**2)
    c0_sensitivity = []
    c0_cases = [
        ("Born_phys_a18p9fm", C0_1S0),
        ("Born_natural_a1p0fm", 4.0 * np.pi * (-1.0 / HBARC) / M_N),
        ("Natural_chiral_m1_over_Fpi2", -1.0 / F_PI**2),
        ("OPE_delta_piece_mgA2_over_4Fpi2", -(G_A**2) / (4.0 * F_PI**2)),
    ]
    for lam_v in [0.35, 0.45, 0.50, 0.60]:
        c0_cases.append((f"LO_Weinberg_LS_Lam{int(lam_v*1000)}MeV", solve_LO_Weinberg_C0(lam_v)))
    for lam_mev, tc1s0 in [(350, -0.061), (450, 0.012), (550, 0.106)]:
        c0_cases.append((f"RKE_N4LOp_tab2_Lam{lam_mev}MeV", tc1s0 * 1e4 / (4.0 * np.pi)))
    for cname, c0_val in c0_cases:
        cb_c0 = coef_per_C0 * c0_val
        c0_sensitivity.append({
            "scheme": cname,
            "C0_GeVm2": float(c0_val),
            "cB_C0_OPE": float(cb_c0),
            "cB_OPE2": float(cB_ope2_exact),
            "cB_LO_2N_tree_sum": float(cb_c0 + cB_ope2_exact),
            "ratio_C0_OPE_to_OPE2": float(cb_c0 / cB_ope2_exact),
        })

    # Schaaf & Sharpe (2512.24508) parameter set (M_N=0.93956542, M_pi=0.15 M_N, g_A=1.276, F_pi=0.0924)
    MN_ss, MP_ss, GA_ss, FPI_ss = 0.93956542, 0.15 * 0.93956542, 1.276, 0.0924
    cB_ope2_ss = +(GA_ss**4) * MN_ss**6 / (4.0 * FPI_ss**4 * MP_ss**2)
    M2_0_ss_phys = -32.0 * np.pi * MN_ss * (-18.9 / HBARC)
    M2_0_ss_2512 = float(M2_2512_nr(np.array([0.0]), 0.0, m_n=MN_ss).real[0])
    cB_c0ope_ss_phys = +0.25 * (MN_ss**4 * GA_ss**2 / (FPI_ss**2 * MP_ss**2)) * M2_0_ss_phys
    cB_c0ope_ss_2512 = +0.25 * (MN_ss**4 * GA_ss**2 / (FPI_ss**2 * MP_ss**2)) * M2_0_ss_2512
    ss_tree_summary = {
        "cB_OPE2": cB_ope2_ss,
        "cB_C0_OPE_a18p9fm": cB_c0ope_ss_phys,
        "cB_LO_2N_sum_a18p9fm": cB_ope2_ss + cB_c0ope_ss_phys,
        "M2_2512_at_0": M2_0_ss_2512,
        "a_nn_2512_fm": float(-M2_0_ss_2512 / (32.0 * np.pi * MN_ss) * HBARC),
        "cB_C0_OPE_2512_M20": cB_c0ope_ss_2512,
        "cB_LO_2N_sum_2512_M20": cB_ope2_ss + cB_c0ope_ss_2512,
    }

    # 1d. Higher-order tree-level NN contact combinations: C_0 x C_2 = 0, C_2 x OPE = 0, C_2 x C_2
    def eval_contact_sub(eps, kind):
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
                elif kind in ("C2_OPE_s0", "C2_OPE_s1", "C2_OPE_full"):
                    def ope_n2(av, kv, q2, on=False):
                        s0_p = (-4.0 * q2 if on else -2.0 * (av @ av + kv @ kv)) * P0
                        O_m = np.kron(sdot(av), sdot(kv)) + np.kron(sdot(kv), sdot(av))
                        s1_p = -2.0 * (P1 @ O_m @ P1)
                        if kind == "C2_OPE_s0":
                            return s0_p
                        if kind == "C2_OPE_s1":
                            return s1_p
                        return s0_p + s1_p
                    ML_c2_f, ML_c2_on = (ap_s @ ap_s + kp_s @ kp_s) * P0, 2.0 * qp2 * P0
                    MR_c2_f, MR_c2_on = (pk_s @ pk_s + a_s @ a_s) * P0, 2.0 * qk2 * P0
                    ML_o_f, ML_o_on = ope_n2(ap_s, kp_s, qp2, False), ope_n2(ap_s, kp_s, qp2, True)
                    MR_o_f, MR_o_on = ope_n2(pk_s, a_s, qk2, False), ope_n2(pk_s, a_s, qk2, True)
                    T = (
                        np.einsum("abkn,pncd->pabkcd", ML_c2_f.reshape(2, 2, 2, 2), MR_o_f.reshape(2, 2, 2, 2))
                        - np.einsum("abkn,pncd->pabkcd", ML_c2_on.reshape(2, 2, 2, 2), MR_o_on.reshape(2, 2, 2, 2))
                        + np.einsum("abkn,pncd->pabkcd", ML_o_f.reshape(2, 2, 2, 2), MR_c2_f.reshape(2, 2, 2, 2))
                        - np.einsum("abkn,pncd->pabkcd", ML_o_on.reshape(2, 2, 2, 2), MR_c2_on.reshape(2, 2, 2, 2))
                    ) / denom
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M += np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        KA = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P, K)
        KB = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P, K)
        return fit_KA_KB(M, KA, KB)

    ca_02, cb_02, res_02, nrm_02 = eval_contact_sub(0.005, "C0_C2_sym")
    ca_22, cb_22, res_22, _ = eval_contact_sub(0.005, "C2_C2")
    _, cb_2o_s0, _, _ = eval_contact_sub(0.005, "C2_OPE_s0")
    _, cb_2o_s1, _, _ = eval_contact_sub(0.005, "C2_OPE_s1")
    _, cb_2o_full, _, nrm_2o_full = eval_contact_sub(0.005, "C2_OPE_full")
    assert nrm_02 < 1e-13 and nrm_2o_full < 1e-13
    assert abs(cb_22 - (-1.0 / 16.0)) < 1e-12
    cB_C2C2 = M_N**2 * M_PI**2 * (M2_2**2) * cb_22

    return {
        "sign_verification_hilbert_and_QC3": sign_verification,
        "covariant_dirac_check_Op4": cov_check,
        "OPE_OPE_l_inf": {"cA": cA_li, "cB": cB_li, "cB_analytic": cB_ope2_exact, "fit_resid": res_li},
        "OPE_OPE_l_1": {"cA": cA_l1, "cB": cB_l1, "fit_resid": res_l1},
        "OPE_OPE_relativistic_Wigner": rel_ope2,
        "OPE_OPE_regulators_eps0p001": reg_ope2,
        "C0_OPE_analytic_decomp": c0_ope_decomp,
        "C0_OPE_exact_cB_a18p9": cB_C0_OPE_exact,
        "C0_OPE_cB_over_M2_0": cB_C0_OPE_exact / M2_0,
        "C0_OPE_cB_over_C0_GeV2": coef_per_C0,
        "C0_OPE_fullprop_checks": c0_ope_fullprop_checks,
        "C0_OPE_regulators_eps0p5MeV": c0_ope_regulators,
        "C0_OPE_relativistic_Wigner": c0_ope_rel_wigner,
        "C0_OPE_covariant_Dirac": c0_ope_dirac_cov,
        "LO_2N_tree_C0_sensitivity": c0_sensitivity,
        "LO_2N_tree_SchaafSharpe_params": ss_tree_summary,
        "contact_subtractions": {
            "C0_C2_sym_norm": nrm_02,
            "C2_OPE_s0_raw_cB": cb_2o_s0,
            "C2_OPE_s1_raw_cB": cb_2o_s1,
            "C2_OPE_full_norm": nrm_2o_full,
            "C2_C2_raw_cB": cb_22,
            "C2_C2_fit_resid": res_22,
            "C2_C2_phys_cB_a18p9_r2p75": cB_C2C2,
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


def part3_resummed_and_coupled_1loop():
    """
    Two-body-resummed LO one-exchange (KSW analytic + LO Weinberg half-off-shell LS)
    and one-loop coupled 1S0 + 3P_J mechanisms generating nonzero c_A.
    """
    a_nn = -18.9 / HBARC
    M2_0 = -32.0 * np.pi * M_N * a_nn
    pref_ope = M_N**2 * G_A**2 / F_PI**2
    cycs = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    rng = np.random.default_rng(17)
    uP = [rng.normal(size=3), rng.normal(size=3)]
    uP.append(-(uP[0] + uP[1]))
    uK = [rng.normal(size=3), rng.normal(size=3)]
    uK.append(-(uK[0] + uK[1]))
    s_nr = np.sqrt(sum(v @ v for v in uP) / sum(v @ v for v in uK))
    uK_nr = [s_nr * v for v in uK]

    eps = 0.005
    P = [eps * v for v in uP]
    K = [eps * v for v in uK_nr]
    Ekin = sum(v @ v for v in P) / (2.0 * M_N)
    KA = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), P, K)
    KB = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), P, K)

    # 3a. Exact analytic KSW half-off-shell 1S0 pion-bubble + numerical LO Weinberg half-off-shell LS
    C_I = G_A**2 * M_N * M_PI**2 / (16.0 * np.pi * F_PI**2)
    xl, wl = np.polynomial.legendre.leggauss(64)
    ul = 0.5 * (xl + 1.0)
    ls_q = 0.5 * ul / (1.0 - ul)
    dls_q = 0.5 * (0.5 * wl) / (1.0 - ul) ** 2
    ct_q, wct_q = np.polynomial.legendre.leggauss(24)
    k_t = 0.05
    q2_lk = ls_q[:, None] ** 2 + k_t**2 - 2.0 * ls_q[:, None] * k_t * ct_q[None, :]
    I_pi_num = float((G_A**2 * M_N * M_PI**2 / (4.0 * F_PI**2)) * np.sum(dls_q[:, None] * wct_q[None, :] * 0.5 / (2.0 * np.pi**2 * (q2_lk + M_PI**2))))
    I_pi_ex = float((C_I / k_t) * np.arctan(k_t / M_PI))
    assert abs(I_pi_num - I_pi_ex) / I_pi_ex < 1e-13

    def eval_s0_1ex(fn_L, fn_R=None, sym=True):
        M = np.zeros((8, 8), dtype=complex)
        for po in cycs:
            for pi in cycs:
                p, k = P[po[0]], K[pi[0]]
                qp2 = M_N * Ekin - 0.75 * (p @ p)
                qk2 = M_N * Ekin - 0.75 * (k @ k)
                kp_s, pk_s = k + 0.5 * p, p + 0.5 * k
                den = -2.0 * (kp_s @ kp_s - qp2)
                if sym:
                    dL = fn_L(kp_s @ kp_s, qp2) * P0
                    dR = fn_L(pk_s @ pk_s, qk2) * P0
                    T = (
                        np.einsum("abkn,pncd->pabkcd", dL.reshape(2, 2, 2, 2), P0.reshape(2, 2, 2, 2))
                        + np.einsum("abkn,pncd->pabkcd", P0.reshape(2, 2, 2, 2), dR.reshape(2, 2, 2, 2))
                    ) / den
                else:
                    dL = fn_L(kp_s @ kp_s, qp2) * P0
                    dR = fn_R(pk_s @ pk_s, qk2) * P0
                    T = np.einsum("abkn,pncd->pabkcd", dL.reshape(2, 2, 2, 2), dR.reshape(2, 2, 2, 2)) / den
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                M += np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        return fit_KA_KB(M, KA, KB)

    _, cb_k4, res_k4, _ = eval_s0_1ex(lambda k2, q2: k2**2 - q2**2)
    _, _, _, nrm_q2k2 = eval_s0_1ex(lambda k2, q2: q2 * (k2 - q2))
    _, _, _, nrm_iq = eval_s0_1ex(lambda k2, q2: np.sqrt(q2) * (k2 - q2))
    _, cb_k2k2, res_k2k2, _ = eval_s0_1ex(lambda k2, q2: k2 - q2, lambda k2, q2: k2 - q2, sym=False)
    assert abs(cb_k4 - (-0.125)) < 1e-13 and abs(cb_k2k2 - (-0.0625)) < 1e-13
    assert nrm_q2k2 < 1e-15 and nrm_iq < 1e-15

    # Verify (k^2 - q*^2) P0 x (-2 O P1) / denom = -1/4 K_B and spin-orbit I_2 x P0 = +1/4 (K_A - K_B)
    M_a2_3P = np.zeros((8, 8), dtype=complex)
    M_so = np.zeros((8, 8), dtype=complex)
    for po in cycs:
        for pi in cycs:
            p, ap = P[po[0]], P[po[1]]
            k, a = K[pi[0]], K[pi[1]]
            qp2 = M_N * Ekin - 0.75 * (p @ p)
            qk2 = M_N * Ekin - 0.75 * (k @ k)
            kp_s, pk_s = k + 0.5 * p, p + 0.5 * k
            ap_s, a_s = ap + 0.5 * p, a + 0.5 * k
            den = -2.0 * (kp_s @ kp_s - qp2)
            O_L = -2.0 * (P1 @ (np.kron(sdot(ap_s), sdot(kp_s)) + np.kron(sdot(kp_s), sdot(ap_s))) @ P1)
            O_R = -2.0 * (P1 @ (np.kron(sdot(pk_s), sdot(a_s)) + np.kron(sdot(a_s), sdot(pk_s))) @ P1)
            T1 = (
                np.einsum("abkn,pncd->pabkcd", ((kp_s @ kp_s - qp2) * P0).reshape(2, 2, 2, 2), O_R.reshape(2, 2, 2, 2))
                + np.einsum("abkn,pncd->pabkcd", O_L.reshape(2, 2, 2, 2), ((pk_s @ pk_s - qk2) * P0).reshape(2, 2, 2, 2))
            ) / den
            cr_L, cr_R = np.cross(ap_s, kp_s), np.cross(pk_s, a_s)
            SO_L = 1j * (ap_s @ ap_s + kp_s @ kp_s - 2.0 * qp2) * (P1 @ (np.kron(sdot(cr_L), S0) + np.kron(S0, sdot(cr_L))) @ P1)
            SO_R = 1j * (pk_s @ pk_s + a_s @ a_s - 2.0 * qk2) * (P1 @ (np.kron(sdot(cr_R), S0) + np.kron(S0, sdot(cr_R))) @ P1)
            T2 = (
                np.einsum("abkn,pncd->pabkcd", SO_L.reshape(2, 2, 2, 2), P0.reshape(2, 2, 2, 2))
                + np.einsum("abkn,pncd->pabkcd", P0.reshape(2, 2, 2, 2), SO_R.reshape(2, 2, 2, 2))
            ) / den
            inv_po = [po.index(x) for x in range(3)]
            inv_pi = [pi.index(x) for x in range(3)]
            M_a2_3P += np.transpose(T1, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
            M_so += np.transpose(T2, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
    _, cb_a23p, res_a23p, _ = fit_KA_KB(M_a2_3P, KA, KB)
    ca_so, cb_so, res_so, _ = fit_KA_KB(M_so, KA, KB)
    assert abs(cb_a23p - (-0.25)) < 1e-13
    assert abs(ca_so - (+0.25)) < 1e-13 and abs(cb_so - (-0.25)) < 1e-13

    # Exact KSW NLO 1-exchange breakdown (DR, zero regulator, UV-finite)
    a2_tree = -2.0 * pref_ope / M_PI**2
    a2_1bub = M2_0 * (-C_I / (3.0 * M_PI**3))
    a4_tree = +2.0 * pref_ope / M_PI**4
    a4_1bub = M2_0 * (+C_I / (5.0 * M_PI**5))
    cB_ksw_1bub_k4 = M_N**2 * M_PI**2 * (-0.125) * M2_0 * a4_1bub
    cB_ksw_1bub_analytic = -(8.0 * np.pi * G_A**2 * M_N**5 * a_nn**2) / (5.0 * F_PI**2 * M_PI)
    assert abs(cB_ksw_1bub_k4 - cB_ksw_1bub_analytic) / abs(cB_ksw_1bub_analytic) < 1e-12
    cB_ksw_a0a4 = M_N**2 * M_PI**2 * (-0.125) * M2_0 * (a4_tree + a4_1bub)
    cB_ksw_a2sq = M_N**2 * M_PI**2 * (-0.0625) * (a2_tree + a2_1bub) ** 2
    cB_ksw_a23p = M_N**2 * M_PI**2 * (a2_tree + a2_1bub) * (pref_ope / M_PI**2) * (-0.25)
    cB_ksw_1s03p = +0.5 * (M_N**4 * G_A**2 / (F_PI**2 * M_PI**2)) * M2_0
    cB_ksw_total = cB_ksw_a0a4 + cB_ksw_a2sq + cB_ksw_a23p + cB_ksw_1s03p
    ksw_summary = {
        "I_pi_50MeV_rel_err": abs(I_pi_num - I_pi_ex) / I_pi_ex,
        "nonanalytic_iq_norm": nrm_iq,
        "cB_1bub_k4_only": float(cB_ksw_1bub_k4),
        "cB_1bub_over_Born_C0_OPE": float(a_nn * M_PI / 5.0),
        "cB_a0_a4_total": float(cB_ksw_a0a4),
        "cB_a2_sq_total": float(cB_ksw_a2sq),
        "cB_a2_x_3P_total": float(cB_ksw_a23p),
        "cB_1S0_x_3P": float(cB_ksw_1s03p),
        "cB_KSW_NLO_1exch_total": float(cB_ksw_total),
    }

    # Exact numerical half-off-shell LO Weinberg LS equation (tuned to physical a_nn = -18.9 fm)
    def solve_half_offshell_LS(lam_v=0.5, g_A_eff=G_A, reg_kind="nonlocal_n2"):
        N_ls = 80
        x_ls, w_ls = np.polynomial.legendre.leggauss(N_ls)
        u_ls = 0.5 * (x_ls + 1.0)
        wu_ls = 0.5 * w_ls
        ks = lam_v * u_ls / (1.0 - u_ls)
        dks = lam_v * wu_ls / (1.0 - u_ls) ** 2
        k_probes = np.array([0.0, 0.002, 0.004, 0.006, 0.008])
        k_all = np.concatenate([k_probes, ks])
        n_p = len(k_probes)
        P_ls, K_ls = k_all[:, None], k_all[None, :]
        ct, wct = np.polynomial.legendre.leggauss(16)
        q2_ls = P_ls[:, :, None] ** 2 + K_ls[:, :, None] ** 2 - 2.0 * P_ls[:, :, None] * K_ls[:, :, None] * ct[None, None, :]
        f_mat = np.exp(-((P_ls / lam_v) ** 4) - ((K_ls / lam_v) ** 4))
        if reg_kind == "nonlocal_n2":
            V_ope = (g_A_eff**2 / (4.0 * F_PI**2)) * 0.5 * np.sum(wct[None, None, :] * (q2_ls / (q2_ls + M_PI**2)), axis=-1) * f_mat
        elif reg_kind == "local_n2_ope_nl_c0":
            f_loc = np.exp(-((q2_ls / lam_v**2) ** 2))
            V_ope = (g_A_eff**2 / (4.0 * F_PI**2)) * 0.5 * np.sum(wct[None, None, :] * f_loc * (q2_ls / (q2_ls + M_PI**2)), axis=-1)
        elif reg_kind == "yukawa_only_nl_n2":
            V_ope = -(g_A_eff**2 * M_PI**2 / (4.0 * F_PI**2)) * 0.5 * np.sum(wct[None, None, :] / (q2_ls + M_PI**2), axis=-1) * f_mat
        wg = -M_N * dks / (2.0 * np.pi**2)
        T_target = 4.0 * np.pi * a_nn / M_N
        I0_pure = float(np.sum(wg * np.exp(-2.0 * (ks / lam_v) ** 4)))
        c0_guess = 1.0 / (1.0 / T_target + I0_pure)

        def solve_for_C0(c0):
            V = c0 * f_mat + V_ope
            A_ls = np.eye(N_ls) - V[n_p:, n_p:] * wg[None, :]
            T_kp = np.linalg.solve(A_ls, V[n_p:, :n_p])
            return V[0, :n_p] + V[0, n_p:] @ (wg[:, None] * T_kp)

        if reg_kind == "yukawa_only_nl_n2":
            c_lo, c_hi = c0_guess * 3.0, c0_guess * 0.1
        else:
            c_shift = -(g_A_eff**2 / (4.0 * F_PI**2))
            c_lo, c_hi = (c0_guess + c_shift) * 2.0, min((c0_guess + c_shift) * 0.2, -1e-6)
        c0_sol = brentq(lambda c: 1.0 / solve_for_C0(c)[0] - 1.0 / T_target, c_lo, c_hi)
        T_0p = solve_for_C0(c0_sol)
        assert abs(T_0p[0] - T_target) / abs(T_target) < 1e-10
        poly = np.polyfit(k_probes**2, T_0p, 3)
        return float(c0_sol), float(-8.0 * M_N**2 * poly[3]), float(-8.0 * M_N**2 * poly[2]), float(-8.0 * M_N**2 * poly[1])

    # Benchmark LS vs analytic KSW at small g_A = 0.01, Lambda = 50 GeV
    _, a0_bm, a2_bm, a4_bm = solve_half_offshell_LS(lam_v=50.0, g_A_eff=0.01, reg_kind="yukawa_only_nl_n2")
    C_I_bm = 0.01**2 * M_N * M_PI**2 / (16.0 * np.pi * F_PI**2)
    a2_bm_ex = -2.0 * M_N**2 * 0.01**2 / (F_PI**2 * M_PI**2) + a0_bm * (-C_I_bm / (3.0 * M_PI**3))
    a4_bm_ex = +2.0 * M_N**2 * 0.01**2 / (F_PI**2 * M_PI**4) + a0_bm * (+C_I_bm / (5.0 * M_PI**5))
    assert abs(a2_bm / a2_bm_ex - 1.0) < 2e-3 and abs(a4_bm / a4_bm_ex - 1.0) < 2e-3
    ls_ksw_benchmark = {"a2_ratio": float(a2_bm / a2_bm_ex), "a4_ratio": float(a4_bm / a4_bm_ex)}

    weinberg_resummed_1exch = []
    for rk, lams in [("nonlocal_n2", [0.35, 0.45, 0.50, 0.60, 1.00]), ("local_n2_ope_nl_c0", [0.35, 0.45, 0.50, 0.60])]:
        for lv in lams:
            c0_s, a0_s, a2_s, a4_s = solve_half_offshell_LS(lam_v=lv, reg_kind=rk)
            cb_a0a4 = M_N**2 * M_PI**2 * (-0.125) * a0_s * a4_s
            cb_a2sq = M_N**2 * M_PI**2 * (-0.0625) * a2_s**2
            cb_1s03p = +0.5 * (M_N**4 * G_A**2 / (F_PI**2 * M_PI**2)) * a0_s
            cb_a23p = M_N**2 * M_PI**2 * a2_s * (pref_ope / M_PI**2) * (-0.25)
            # Note: cb_a2sq + cb_a23p already includes the tree OPE x OPE piece (+3.415e5)
            weinberg_resummed_1exch.append({
                "regulator": rk,
                "Lambda_GeV": lv,
                "C0_GeVm2": c0_s,
                "cB_a0_a4": float(cb_a0a4),
                "cB_a2_sq": float(cb_a2sq),
                "cB_1S0_x_3P": float(cb_1s03p),
                "cB_a2_x_3P": float(cb_a23p),
                "cB_resummed_1exch_total": float(cb_a0a4 + cb_a2sq + cb_1s03p + cb_a23p),
            })

    # 3b. Exact closed-form (sympy) + 3D numerical verification of 2-body 1-loop 3P_J OPE^2 x 1S0
    lx, ly, lz, r_s, D_s, e_s = sp.symbols("lx ly lz r_s D_s e_s", real=True)
    kx_s, ky_s, kz_s = sp.symbols("kx_s ky_s kz_s", real=True)

    def dfact(n):
        res_df = 1
        while n > 1:
            res_df *= n
            n -= 2
        return res_df

    def iso_avg(expr, vs, rad_sym=None):
        poly_s = sp.Poly(sp.expand(expr), *vs)
        tot = sp.Integer(0)
        for exps, coeff in poly_s.terms():
            if any(p % 2 == 1 for p in exps):
                continue
            n = sum(exps)
            fac = sp.Rational(dfact(exps[0] - 1) * dfact(exps[1] - 1) * dfact(exps[2] - 1), dfact(n + 1))
            tot += coeff * fac * (rad_sym**n if rad_sym is not None else 1)
        return sp.simplify(tot)

    lv_s = [lx, ly, lz]
    ldk_s = lx * kx_s + ly * ky_s + lz * kz_s
    inv_den_s = (1 / D_s) * (1 + (2 * e_s * ldk_s - e_s**2) / D_s + (2 * e_s * ldk_s - e_s**2) ** 2 / D_s**2 + (2 * e_s * ldk_s - e_s**2) ** 3 / D_s**3)

    def M_k3_s(a_i, b_i):
        u_s = [lx - e_s * kx_s, ly - e_s * ky_s, lz - e_s * kz_s]
        u2_s = r_s**2 - 2 * e_s * ldk_s + e_s**2
        num_s = (u2_s if a_i == b_i else 0) - 2 * u_s[a_i] * u_s[b_i]
        return 2 * sp.expand(sp.expand(num_s * inv_den_s).coeff(e_s, 3))

    def L2_el_s(a_i, b_i):
        num0 = (r_s**2 if a_i == b_i else 0) - 2 * lv_s[a_i] * lv_s[b_i]
        dnum = (-2 * lz if a_i == b_i else 0) + 2 * ((lv_s[b_i] if a_i == 2 else 0) + (lv_s[a_i] if b_i == 2 else 0))
        return 2 * (dnum / D_s + 2 * lz * num0 / D_s**2)

    def exact_3p_proj(a_i, b_i, k_comp):
        s_acc = sum(L2_el_s(a_i, c_i) * M_k3_s(c_i, b_i) for c_i in range(3))
        num_s = sp.expand(sp.together(s_acc * D_s**5))
        avg_l = iso_avg(num_s, (lx, ly, lz), rad_sym=r_s)
        avg_lk = 3 * iso_avg(k_comp * avg_l, (kx_s, ky_s, kz_s))
        integrand = sp.simplify(avg_lk / D_s**5).subs(D_s, r_s**2 + 1)
        return sp.simplify(sp.integrate(integrand, (r_s, 0, sp.oo)) / (16 * sp.pi))

    R00 = exact_3p_proj(0, 0, kz_s)
    R22 = exact_3p_proj(2, 2, kz_s)
    R20 = exact_3p_proj(2, 0, kx_s)
    R02 = exact_3p_proj(0, 2, kx_s)
    B0_rat = sp.simplify((R00 + R22) / 2)
    B1_rat = sp.simplify((R00 - R22) / 4)
    B1_chk = sp.simplify(-(R20 + R02) / 4)
    B2_rat = sp.simplify((R20 - R02) / 4)
    assert B1_rat == B1_chk and B0_rat == sp.Rational(-79, 2400) and B1_rat == sp.Rational(17, 4800) and B2_rat == sp.Rational(-1, 96)
    cA_3p1l_rat = sp.simplify(sp.Rational(1, 4) * B2_rat)
    cB_3p1l_rat = sp.simplify(-sp.Rational(3, 16) * B0_rat - sp.Rational(1, 8) * B1_rat - sp.Rational(1, 4) * B2_rat)
    assert cA_3p1l_rat == sp.Rational(-1, 384) and cB_3p1l_rat == sp.Rational(1, 120)
    unit_3p1l = (G_A**4 * M_N**5 * M2_0) / (np.pi * F_PI**4 * M_PI)
    cA_3p1l_exact = float(cA_3p1l_rat) * unit_3p1l
    cB_3p1l_exact = float(cB_3p1l_rat) * unit_3p1l

    # Independent 3D numerical quadrature verification (unregulated & Lambda = 500 MeV)
    B0_t = np.zeros((3, 3, 4, 4), dtype=complex)
    B1_t = np.zeros((3, 3, 4, 4), dtype=complex)
    B2_t = np.zeros((3, 3, 4, 4), dtype=complex)
    for i_a in range(3):
        B0_t[i_a, i_a] = P1
        for j_a in range(3):
            B1_t[i_a, j_a] = P1 @ (np.kron(SIGS[i_a], SIGS[j_a]) + np.kron(SIGS[j_a], SIGS[i_a])) @ P1
            for k_a in range(3):
                e_ijk = np.linalg.det(np.eye(3)[[i_a, j_a, k_a]])
                if e_ijk != 0:
                    B2_t[i_a, j_a] += 1j * e_ijk * (P1 @ (np.kron(SIGS[k_a], S0) + np.kron(S0, SIGS[k_a])) @ P1)
    X2_3p = np.column_stack([B0_t[2].ravel(), B1_t[2].ravel(), B2_t[2].ravel()])

    xl_3, wl_3 = np.polynomial.legendre.leggauss(48)
    ul_3 = 0.5 * (xl_3 + 1.0)
    ls_3 = 0.4 * ul_3 / (1.0 - ul_3)
    dls_3 = 0.4 * (0.5 * wl_3) / (1.0 - ul_3) ** 2
    xx_l, wx_l = np.polynomial.legendre.leggauss(8)
    ph_l = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    dirs_l = np.array([[np.sqrt(1 - x * x) * np.cos(ph), np.sqrt(1 - x * x) * np.sin(ph), x] for x in xx_l for ph in ph_l])
    dw_l = np.array([w * (2 * np.pi / 16) for w in wx_l for _ in ph_l]) / (4.0 * np.pi)
    xx_k, wx_k = np.polynomial.legendre.leggauss(4)
    ph_k = np.linspace(0, 2 * np.pi, 8, endpoint=False)
    dirs_k = np.array([[np.sqrt(1 - x * x) * np.cos(ph), np.sqrt(1 - x * x) * np.sin(ph), x] for x in xx_k for ph in ph_k])
    dw_k = np.array([w * (2 * np.pi / 8) for w in wx_k for _ in ph_k]) / (4.0 * np.pi)

    def num_3p_1loop(lam_uv=1e9):
        nks_t = np.array([1e-3, 2e-3, 4e-3])
        cs = []
        for nk in nks_t:
            T2j = np.zeros((3, 4, 4), dtype=complex)
            for ik, dk in enumerate(dirs_k):
                kv = nk * dk
                Wk = np.zeros((4, 4), dtype=complex)
                for il, lv in enumerate(ls_3):
                    reg = 1.0 if lam_uv > 1e6 else np.exp(-2.0 * (lv / lam_uv) ** 4)
                    lvs = lv * dirs_l
                    Dl = lv**2 + M_PI**2
                    sl = lvs[:, 0, None, None] * SX + lvs[:, 1, None, None] * SY + lvs[:, 2, None, None] * SZ
                    s1s2_sl = np.einsum("nij,nkl->nikjl", sl, sl).reshape(-1, 4, 4)
                    sz_sl = np.einsum("ij,nkl->nikjl", SZ, sl).reshape(-1, 4, 4)
                    sl_sz = np.einsum("nij,kl->nikjl", sl, SZ).reshape(-1, 4, 4)
                    dM_a = np.einsum("ab,nbc,cd->nad", P1, 2.0 * pref_ope * (-(sz_sl + sl_sz) / Dl + (2.0 * lvs[:, 2, None, None] / Dl**2) * s1s2_sl), P1)
                    qt = lvs - kv[None, :]
                    qu = lvs + kv[None, :]
                    qt2 = np.sum(qt**2, axis=-1)
                    qu2 = np.sum(qu**2, axis=-1)
                    sqt = qt[:, 0, None, None] * SX + qt[:, 1, None, None] * SY + qt[:, 2, None, None] * SZ
                    squ = qu[:, 0, None, None] * SX + qu[:, 1, None, None] * SY + qu[:, 2, None, None] * SZ
                    Mt = np.einsum("nij,nkl->nikjl", sqt, sqt).reshape(-1, 4, 4) / (qt2[:, None, None] + M_PI**2)
                    Mu = np.einsum("nab,bc->nac", np.einsum("nij,nkl->nikjl", squ, squ).reshape(-1, 4, 4), P_SIG) / (qu2[:, None, None] + M_PI**2)
                    Mk = pref_ope * np.einsum("ab,nbc,cd->nad", P1, Mt - Mu, P1)
                    Wk += (dls_3[il] / (16.0 * np.pi**2 * M_N)) * reg * np.einsum("n,nab,nbc->ac", dw_l, dM_a, Mk)
                for j_a in range(3):
                    T2j[j_a] += 3.0 * dw_k[ik] * dk[j_a] * (Wk / nk)
            c, _, _, _ = np.linalg.lstsq(X2_3p, T2j.ravel(), rcond=None)
            cs.append(c.real)
        cs = np.array(cs)
        Bs = [np.polyfit(nks_t**2, cs[:, m], 2)[1] for m in range(3)]
        fac_1ex = M_N**2 * M_PI**2 * M2_0
        return float(fac_1ex * (+0.25 * Bs[2])), float(fac_1ex * (-0.1875 * Bs[0] - 0.125 * Bs[1] - 0.25 * Bs[2]))

    cA_3p_num_unreg, cB_3p_num_unreg = num_3p_1loop(1e9)
    cA_3p_num_500, cB_3p_num_500 = num_3p_1loop(0.5)
    assert abs(cA_3p_num_unreg - cA_3p1l_exact) / abs(cA_3p1l_exact) < 5e-4
    assert abs(cB_3p_num_unreg - cB_3p1l_exact) / abs(cB_3p1l_exact) < 5e-4

    # Independent (J, L, S) partial-wave Lippmann-Schwinger solver for 3P0, 3P1, and coupled 3P2-3F2:
    # verifies 2nd-order Born against exact sympy (-1/384, +1/120) to 1e-6 AND computes all-orders iteration!
    S1_vecs = {
        +1: np.array([1, 0, 0, 0], dtype=complex),
        0: np.array([0, 1, 1, 0], dtype=complex) / np.sqrt(2.0),
        -1: np.array([0, 0, 0, 1], dtype=complex),
    }

    def Y_lm_3p(l_v, m_v, th, ph):
        c_t, s_t = np.cos(th), np.sin(th)
        if l_v == 1:
            if m_v == 0:
                return np.sqrt(3.0 / (4 * np.pi)) * c_t
            return (-1 if m_v == 1 else 1) * np.sqrt(3.0 / (8 * np.pi)) * s_t * np.exp(1j * m_v * ph)
        if m_v == 0:
            return np.sqrt(7.0 / (16 * np.pi)) * (5 * c_t**3 - 3 * c_t)
        return (-1 if m_v == 1 else 1) * np.sqrt(21.0 / (64 * np.pi)) * s_t * (5 * c_t**2 - 1) * np.exp(1j * m_v * ph)

    CG_3p = {
        ("3P0", 1): {(+1, -1): 1 / np.sqrt(3), (0, 0): -1 / np.sqrt(3), (-1, +1): 1 / np.sqrt(3)},
        ("3P1", 1): {(+1, -1): 1 / np.sqrt(2), (-1, +1): -1 / np.sqrt(2)},
        ("3P2", 1): {(+1, -1): 1 / np.sqrt(6), (0, 0): np.sqrt(2 / 3), (-1, +1): 1 / np.sqrt(6)},
        ("3F2", 3): {(+1, -1): np.sqrt(2 / 7), (0, 0): -np.sqrt(3 / 7), (-1, +1): np.sqrt(2 / 7)},
    }

    def sa_state(ch_n, th, ph):
        lv_s = 3 if ch_n == "3F2" else 1
        return sum(cg * Y_lm_3p(lv_s, mL, th, ph) * S1_vecs[mS] for (mL, mS), cg in CG_3p[(ch_n, lv_s)].items())

    zp_3, wzp_3 = np.polynomial.legendre.leggauss(6)
    zk_3, wzk_3 = np.polynomial.legendre.leggauss(10)
    phs_3 = np.linspace(0, 2 * np.pi, 8, endpoint=False)
    thp_3, thk_3 = np.arccos(zp_3), np.arccos(zk_3)
    Yp_3 = {c_n: np.array([sa_state(c_n, th, 0.0) for th in thp_3]) for c_n in ["3P0", "3P1", "3P2", "3F2"]}
    Yk_3 = {c_n: np.array([[sa_state(c_n, th, ph) for ph in phs_3] for th in thk_3]) for c_n in ["3P0", "3P1", "3P2", "3F2"]}
    ph_vec = np.array([[np.sin(th), 0.0, np.cos(th)] for th in thp_3])
    kh_vec = np.array([[[np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)] for ph in phs_3] for th in thk_3])
    W_ang_3 = 0.5 * wzp_3[:, None, None] * wzk_3[None, :, None] * (2 * np.pi / 8)
    dots_3 = np.einsum("pa,kfa->pkf", ph_vec, kh_vec).ravel()

    ANG_3p = {}
    for co_n, ci_n in [("3P0", "3P0"), ("3P1", "3P1"), ("3P2", "3P2"), ("3P2", "3F2"), ("3F2", "3P2"), ("3F2", "3F2")]:
        a_pp = np.zeros((6, 10, 8), dtype=complex)
        a_kk = np.zeros((6, 10, 8), dtype=complex)
        a_pk = np.zeros((6, 10, 8), dtype=complex)
        for ip in range(6):
            sp_m = sdot(ph_vec[ip])
            Spp_m = np.kron(sp_m, sp_m)
            yo = Yp_3[co_n][ip]
            for ik in range(10):
                for iph in range(8):
                    sk_m = sdot(kh_vec[ik, iph])
                    yi = Yk_3[ci_n][ik, iph]
                    a_pp[ip, ik, iph] = np.vdot(yo, Spp_m @ yi)
                    a_kk[ip, ik, iph] = np.vdot(yo, np.kron(sk_m, sk_m) @ yi)
                    a_pk[ip, ik, iph] = np.vdot(yo, (np.kron(sp_m, sk_m) + np.kron(sk_m, sp_m)) @ yi)
        ANG_3p[(co_n, ci_n)] = ((W_ang_3 * a_pp).ravel(), (W_ang_3 * a_kk).ravel(), (W_ang_3 * a_pk).ravel())

    def V_pw_3p(p_a, k_a, co_n, ci_n, lam_v=None):
        a_pp, a_kk, a_pk = ANG_3p[(co_n, ci_n)]
        P2, K2, PK = p_a[:, None, None] ** 2, k_a[None, :, None] ** 2, p_a[:, None, None] * k_a[None, :, None]
        q2 = P2 + K2 - 2.0 * PK * dots_3[None, None, :]
        val = -(G_A**2 / (4.0 * F_PI**2)) * np.sum((P2 * a_pp + K2 * a_kk - PK * a_pk) / (q2 + M_PI**2), axis=-1).real
        if lam_v is not None:
            val *= np.exp(-((p_a[:, None] / lam_v) ** 4) - ((k_a[None, :] / lam_v) ** 4))
        return val

    N_3p = 64
    x3p, w3p = np.polynomial.legendre.leggauss(N_3p)
    u3p = 0.5 * (x3p + 1.0)
    k3p = 0.5 * u3p / (1.0 - u3p)
    wg3p = -M_N * (0.5 * (0.5 * w3p) / (1.0 - u3p) ** 2) / (2.0 * np.pi**2)
    k_pr3 = np.array([1e-4, 2e-3, 4e-3])
    Mat_3p = np.array([[1.0, -6.0, 4.0], [1.0, 4.0, 2.0], [1.0, 0.0, -2.0]])

    def solve_3PJ_LS(lam_v=None, born_only=False):
        sl_d = {}
        for ch_n in ["3P0", "3P1"]:
            V_pk = V_pw_3p(k_pr3[:1], k3p, ch_n, ch_n, lam_v)
            V_kp = V_pw_3p(k3p, k_pr3, ch_n, ch_n, lam_v)
            V_kk = V_pw_3p(k3p, k3p, ch_n, ch_n, lam_v)
            T_lp = (V_pk @ (wg3p[:, None] * V_kp)) if born_only else (V_pk @ (wg3p[:, None] * np.linalg.solve(np.eye(N_3p) - V_kk * wg3p[None, :], V_kp)))
            sl_d[ch_n] = float(np.polyfit(k_pr3**2, 3.0 * (-8.0 * M_N**2 * T_lp[0, :]) / (k_pr3[0] * k_pr3), 2)[1])
        V11_pk, V12_pk = V_pw_3p(k_pr3[:1], k3p, "3P2", "3P2", lam_v), V_pw_3p(k_pr3[:1], k3p, "3P2", "3F2", lam_v)
        V11_kp, V21_kp = V_pw_3p(k3p, k_pr3, "3P2", "3P2", lam_v), V_pw_3p(k3p, k_pr3, "3F2", "3P2", lam_v)
        V_blk_kk = np.block([
            [V_pw_3p(k3p, k3p, "3P2", "3P2", lam_v), V_pw_3p(k3p, k3p, "3P2", "3F2", lam_v)],
            [V_pw_3p(k3p, k3p, "3F2", "3P2", lam_v), V_pw_3p(k3p, k3p, "3F2", "3F2", lam_v)],
        ])
        V_blk_pk, V_blk_kp = np.hstack([V11_pk, V12_pk]), np.vstack([V11_kp, V21_kp])
        wg2 = np.concatenate([wg3p, wg3p])
        T_lp = (V_blk_pk @ (wg2[:, None] * V_blk_kp)) if born_only else (V_blk_pk @ (wg2[:, None] * np.linalg.solve(np.eye(2 * N_3p) - V_blk_kk * wg2[None, :], V_blk_kp)))
        sl_d["3P2"] = float(np.polyfit(k_pr3**2, 3.0 * (-8.0 * M_N**2 * T_lp[0, :]) / (k_pr3[0] * k_pr3), 2)[1])
        Bs_l = np.linalg.solve(Mat_3p, [sl_d["3P0"], sl_d["3P1"], sl_d["3P2"]])
        fac_1 = M_N**2 * M_PI**2 * M2_0
        return float(fac_1 * (+0.25 * Bs_l[2])), float(fac_1 * (-0.1875 * Bs_l[0] - 0.125 * Bs_l[1] - 0.25 * Bs_l[2]))

    cA_pw_b, cB_pw_b = solve_3PJ_LS(lam_v=None, born_only=True)
    assert abs(cA_pw_b - cA_3p1l_exact) / abs(cA_3p1l_exact) < 1e-5
    assert abs(cB_pw_b - cB_3p1l_exact) / abs(cB_3p1l_exact) < 1e-5
    all_orders_3pj = []
    for lv in [0.35, 0.45, 0.50, 0.60]:
        ca_l, cb_l = solve_3PJ_LS(lam_v=lv, born_only=False)
        all_orders_3pj.append({"Lambda_GeV": lv, "cA_loop": ca_l, "cB_loop": cb_l})

    twobody_3p1l = {
        "B0_exact_rat": str(B0_rat),
        "B1_exact_rat": str(B1_rat),
        "B2_exact_rat": str(B2_rat),
        "cA_exact_rat": str(cA_3p1l_rat),
        "cB_exact_rat": str(cB_3p1l_rat),
        "cA_exact_a18p9": cA_3p1l_exact,
        "cB_exact_a18p9": cB_3p1l_exact,
        "cA_num_unreg": cA_3p_num_unreg,
        "cB_num_unreg": cB_3p_num_unreg,
        "cA_pw_LS_born_xchk": cA_pw_b,
        "cB_pw_LS_born_xchk": cB_pw_b,
        "cA_num_Lam500MeV": cA_3p_num_500,
        "cB_num_Lam500MeV": cB_3p_num_500,
        "all_orders_3PJ_LS_x_1S0": all_orders_3pj,
    }

    # 3c. Three-body 1-loop coupled 3P_J-3P_J-1S0 Bull's-head: 3rd-order QM check + exact RFT eps_H: 0->1 shift in c_A
    def embed2_3(V4, sa, sb):
        sc = 3 - sa - sb
        V4r = V4.reshape(2, 2, 2, 2)
        T = np.zeros((2, 2, 2, 2, 2, 2), dtype=complex)
        for o0, o1, i0, i1 in itertools.product(range(2), repeat=4):
            val = V4r[o0, o1, i0, i1]
            if val == 0:
                continue
            for c_i in range(2):
                idx = [0] * 6
                idx[sa], idx[sb], idx[sc] = o0, o1, c_i
                idx[3 + sa], idx[3 + sb], idx[3 + sc] = i0, i1, c_i
                T[tuple(idx)] += val
        return T.reshape(8, 8)

    def M2_ope_off_3(av, kv):
        qt, qu = av - kv, av + kv
        return pref_ope * (np.kron(sdot(qt), sdot(qt)) / (qt @ qt + M_PI**2) - (np.kron(sdot(qu), sdot(qu)) @ P_SIG) / (qu @ qu + M_PI**2))

    # Verify 3rd-order Slater-determinant QM integrand matches D_inf^{(2)} integrand for (OPE, OPE, C0) to < 1e-12
    Pt3 = [0.002 * v for v in uP]
    Kt3 = [0.002 * v for v in uK_nr]
    Ek3 = sum(v @ v for v in Pt3) / (2.0 * M_N)
    rv_chk = np.array([0.08, -0.05, 0.06])
    V_c0_d = lambda p1, p2, k1, k2: (4.0 * np.pi * a_nn / M_N) * P0
    V_ope_d = lambda p1, p2, k1, k2: -(G_A**2 / (4.0 * F_PI**2)) * np.kron(sdot(p1 - k1), sdot(p1 - k1)) / ((p1 - k1) @ (p1 - k1) + M_PI**2)
    T3_qm = np.zeros((8, 8), dtype=complex)
    for po in itertools.permutations(range(3)):
        so = perm_sign(po)
        Po = [Pt3[po[i]] for i in range(3)]
        inv_po = [po.index(i) for i in range(3)]
        for pi in itertools.permutations(range(3)):
            si = perm_sign(pi)
            Ki = [Kt3[pi[i]] for i in range(3)]
            inv_pi = [pi.index(i) for i in range(3)]
            Mp = np.zeros((8, 8), dtype=complex)
            for sL in range(3):
                for sM in range(3):
                    if sM == sL:
                        continue
                    for sR in range(3):
                        if sR == sM:
                            continue
                        p_sp, k_sp = Po[sL], Ki[sR]
                        b1, b2 = -(p_sp + rv_chk), -(k_sp + rv_chk)
                        G1 = 1.0 / (Ek3 - (p_sp @ p_sp + rv_chk @ rv_chk + b1 @ b1) / (2.0 * M_N))
                        G2 = 1.0 / (Ek3 - (k_sp @ k_sp + rv_chk @ rv_chk + b2 @ b2) / (2.0 * M_N))
                        tL = 3 - sL - sM
                        VL = V_ope_d(Po[sM], Po[tL], rv_chk, b1)
                        if sL == sR:
                            VM = V_ope_d(p_sp, b1, k_sp, b2)
                            VR = V_c0_d(rv_chk, b2, Ki[sM], Ki[tL])
                            Mp += embed2_3(VL, sM, tL) @ embed2_3(VM, sL, tL) @ embed2_3(VR, sM, tL) * (G1 * G2)
                        else:
                            VM = V_ope_d(p_sp, b1, b2, k_sp)
                            VR = V_c0_d(rv_chk, b2, Ki[sM], Ki[sL])
                            Mp += embed2_3(VL, sM, sR) @ embed2_3(VM, sL, sR) @ embed2_3(VR, sM, sL) * (G1 * G2)
            T3_qm += (1.0 / 6.0) * so * si * np.transpose(Mp.reshape(2, 2, 2, 2, 2, 2), inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
    M3_qm_chk = -8.0 * M_N**3 * T3_qm
    D2_rft_chk = np.zeros((8, 8), dtype=complex)
    for po in cycs:
        for pi in cycs:
            p, ap = Pt3[po[0]], Pt3[po[1]]
            k, a = Kt3[pi[0]], Kt3[pi[1]]
            den1 = -2.0 * (rv_chk @ rv_chk + p @ p + p @ rv_chk - M_N * Ek3)
            den2 = -2.0 * (rv_chk @ rv_chk + k @ k + k @ rv_chk - M_N * Ek3)
            ML = M2_ope_off_3(ap + 0.5 * p, rv_chk + 0.5 * p).reshape(2, 2, 2, 2)
            MM = M2_ope_off_3(p + 0.5 * rv_chk, k + 0.5 * rv_chk).reshape(2, 2, 2, 2)
            MR = (M2_0 * P0).reshape(2, 2, 2, 2)
            T = np.einsum("abrx,pxky,rycd->pabkcd", ML, MM, MR) / (den1 * den2)
            inv_po = [po.index(x) for x in range(3)]
            inv_pi = [pi.index(x) for x in range(3)]
            D2_rft_chk += np.transpose(T, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
    D2_rft_chk /= 2.0 * M_N
    qm_3rd_rel_err = float(np.linalg.norm(M3_qm_chk - D2_rft_chk) / np.linalg.norm(D2_rft_chk))
    assert qm_3rd_rel_err < 1e-12

    # Exact 1D projection of on-shell subthreshold 3P_J OPE at s = -3/4 r^2 (pole-free for r < M_pi/sqrt(3))
    zs_1d, wzs_1d = np.polynomial.legendre.leggauss(48)
    phis_4 = np.array([0.0, 0.5 * np.pi, np.pi, 1.5 * np.pi])
    ah_z = np.array([0.0, 0.0, 1.0])

    def T3P_on_1D(s_val):
        T2j = np.zeros((3, 4, 4), dtype=complex)
        for iz, z in enumerate(zs_1d):
            st = np.sqrt(max(1.0 - z * z, 0.0))
            den_t = 2.0 * s_val * (1.0 - z) + M_PI**2
            den_u = 2.0 * s_val * (1.0 + z) + M_PI**2
            w_z = 3.0 * 0.5 * wzs_1d[iz] * 0.25
            for ph in phis_4:
                kh = np.array([st * np.cos(ph), st * np.sin(ph), z])
                qt, qu = ah_z - kh, ah_z + kh
                Mp1 = P1 @ (pref_ope * (np.kron(sdot(qt), sdot(qt)) / den_t - (np.kron(sdot(qu), sdot(qu)) @ P_SIG) / den_u)) @ P1
                for j_a in range(3):
                    T2j[j_a] += w_z * kh[j_a] * Mp1
        c, _, _, _ = np.linalg.lstsq(X2_3p, T2j.ravel(), rcond=None)
        return c[0] * B0_t + c[1] * B1_t + c[2] * B2_t

    T0_3p = T3P_on_1D(0.0)
    Pb = [0.0005 * v for v in uP]
    Kb = [0.0005 * v for v in uK_nr]
    Ekb = sum(v @ v for v in Pb) / (2.0 * M_N)
    KAb = Abar(lambda p, k: kron3(sdot(p[0]) @ sdot(k[0]), S0, S0), Pb, Kb)
    KBb = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), Pb, Kb)
    MR_c0_4 = (M2_0 * P0).reshape(2, 2, 2, 2)

    def bh_3p3p1s_at_r(r0, T_mid):
        M_on = np.zeros((8, 8), dtype=complex)
        M_of = np.zeros((8, 8), dtype=complex)
        for po in cycs:
            for pi in cycs:
                p, ap = Pb[po[0]], Pb[po[1]]
                k = Kb[pi[0]]
                ap_p = ap + 0.5 * p
                T_acc_on = np.zeros((2, 2, 2, 2, 2, 2), dtype=complex)
                T_acc_of = np.zeros((2, 2, 2, 2, 2, 2), dtype=complex)
                for idir, dvec in enumerate(dirs_l):
                    rv = r0 * dvec
                    den1 = -2.0 * (rv @ rv + p @ p + p @ rv - M_N * Ekb)
                    den2 = -2.0 * (rv @ rv + k @ k + k @ rv - M_N * Ekb)
                    rp, pr, kr = rv + 0.5 * p, p + 0.5 * rv, k + 0.5 * rv
                    if T_mid is not None:
                        ML_on = np.einsum("i,j,ijab->ab", ap_p, rp, T0_3p).reshape(2, 2, 2, 2)
                        MM_on = np.einsum("i,j,ijab->ab", pr, kr, T_mid).reshape(2, 2, 2, 2)
                        T_acc_on += dw_l[idir] * np.einsum("abrx,pxky,rycd->pabkcd", ML_on, MM_on, MR_c0_4) / (den1 * den2)
                    ML_of = (P1 @ M2_ope_off_3(ap_p, rp) @ P1).reshape(2, 2, 2, 2)
                    MM_of = (P1 @ M2_ope_off_3(pr, kr) @ P1).reshape(2, 2, 2, 2)
                    T_acc_of += dw_l[idir] * np.einsum("abrx,pxky,rycd->pabkcd", ML_of, MM_of, MR_c0_4) / (den1 * den2)
                inv_po = [po.index(x) for x in range(3)]
                inv_pi = [pi.index(x) for x in range(3)]
                if T_mid is not None:
                    M_on += np.transpose(T_acc_on, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
                M_of += np.transpose(T_acc_of, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
        ca_on, cb_on = (0.0, 0.0) if T_mid is None else fit_KA_KB(M_on, KAb, KBb)[:2]
        ca_of, cb_of = fit_KA_KB(M_of, KAb, KBb)[:2]
        return ca_on, cb_on, ca_of, cb_of

    r_lhc = M_PI / np.sqrt(3.0)
    win_conv = []
    for Nr in [16, 32]:
        xr_w, wr_w = np.polynomial.legendre.leggauss(Nr)
        r_w = 0.5 * r_lhc * (xr_w + 1.0)
        w_w = 0.5 * r_lhc * wr_w
        H0_w = H_cutoff(r_w, 0.0, kind="std", eps_H=0.0)
        H1_w = H_cutoff(r_w, 0.0, kind="std", eps_H=1.0)
        dcA, dcB, s0A, s0B, s1A, s1B = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        for i_r, r0 in enumerate(r_w):
            ca_on, cb_on, ca_of, cb_of = bh_3p3p1s_at_r(r0, T3P_on_1D(-0.75 * r0**2))
            fac = 2.0 * (r0**2 * w_w[i_r] / (4.0 * np.pi**2 * M_N)) * M_N**2 * M_PI**2
            dcA += fac * (-(H1_w[i_r] ** 2 - H0_w[i_r] ** 2)) * ca_on
            dcB += fac * (-(H1_w[i_r] ** 2 - H0_w[i_r] ** 2)) * cb_on
            s0A += fac * (ca_of - H0_w[i_r] ** 2 * ca_on)
            s0B += fac * (cb_of - H0_w[i_r] ** 2 * cb_on)
            s1A += fac * (ca_of - H1_w[i_r] ** 2 * ca_on)
            s1B += fac * (cb_of - H1_w[i_r] ** 2 * cb_on)
        win_conv.append({"Nr": Nr, "dcA_eps0to1": float(dcA), "dcB_eps0to1": float(dcB),
                         "win_M3_minus_DH0_cA": float(s0A), "win_M3_minus_DH0_cB": float(s0B),
                         "win_M3_minus_DH1_cA": float(s1A), "win_M3_minus_DH1_cB": float(s1B)})
    edges_hi = [r_lhc, 0.15, 0.35, 0.8, 2.0, 5.0]
    xr_h, wr_h = np.polynomial.legendre.leggauss(6)
    hi_A, hi_B = 0.0, 0.0
    for ae, be in zip(edges_hi[:-1], edges_hi[1:]):
        rg = 0.5 * (be - ae) * xr_h + 0.5 * (be + ae)
        wg_h = 0.5 * (be - ae) * wr_h
        for i_r, r0 in enumerate(rg):
            _, _, ca_of, cb_of = bh_3p3p1s_at_r(r0, None)
            fac = 2.0 * (r0**2 * wg_h[i_r] / (4.0 * np.pi**2 * M_N)) * M_N**2 * M_PI**2
            hi_A += fac * ca_of
            hi_B += fac * cb_of
    last_w = win_conv[-1]
    threebody_3p3p1s = {
        "qm_3rd_order_vs_D2_rel_err": qm_3rd_rel_err,
        "window_convergence": win_conv,
        "high_r_tail_cA": float(hi_A),
        "high_r_tail_cB": float(hi_B),
        "total_M3_minus_DH0_cA": float(last_w["win_M3_minus_DH0_cA"] + hi_A),
        "total_M3_minus_DH0_cB": float(last_w["win_M3_minus_DH0_cB"] + hi_B),
        "total_M3_minus_DH1_cA": float(last_w["win_M3_minus_DH1_cA"] + hi_A),
        "total_M3_minus_DH1_cB": float(last_w["win_M3_minus_DH1_cB"] + hi_B),
    }

    # 3d. Accuracy and momentum range of the quadratic truncation for tree-level LO 2N
    #     subtraction residuals (OPE x OPE and full C_0 x OPE), matching truncation_range.py p_rms
    nx_t, nph_t = 6, 12
    xx_t, wx_t = np.polynomial.legendre.leggauss(nx_t)
    phis_t = np.linspace(0.0, 2.0 * np.pi, nph_t, endpoint=False)
    dirs_t = np.array([[np.sqrt(1 - x * x) * np.cos(ph), np.sqrt(1 - x * x) * np.sin(ph), x] for x in xx_t for ph in phis_t])
    dw_t = np.array([w * (2.0 * np.pi / nph_t) for w in wx_t for _ in phis_t]) / (4.0 * np.pi)

    def legP_t(l_v, x):
        if l_v == 0:
            return np.ones_like(x)
        if l_v == 1:
            return x
        if l_v == 2:
            return 0.5 * (3 * x**2 - 1)
        if l_v == 3:
            return 0.5 * (5 * x**3 - 3 * x)
        if l_v == 4:
            return (35 * x**4 - 30 * x**2 + 3) / 8.0
        return (63 * x**5 - 70 * x**3 + 15 * x) / 8.0

    def precomp_ope_t(qs):
        A_t = qs * dirs_t[:, None, :]
        K_t = qs * dirs_t[None, :, :]
        qt, qu = A_t - K_t, A_t + K_t
        qt2, qu2 = np.sum(qt**2, axis=-1), np.sum(qu**2, axis=-1)

        def ksd(q):
            s = q[..., 0, None, None] * SX + q[..., 1, None, None] * SY + q[..., 2, None, None] * SZ
            return np.einsum("...ij,...kl->...ikjl", s, s).reshape(q.shape[:-1] + (4, 4))

        return pref_ope * (ksd(qt) / (qt2[..., None, None] + M_PI**2) - np.einsum("...ab,bc->...ac", ksd(qu), P_SIG) / (qu2[..., None, None] + M_PI**2))

    def proj_ope_t(grid, av, kv, qs):
        na, nk = np.linalg.norm(av), np.linalg.norm(kv)
        ca, ck = dirs_t @ (av / na), dirs_t @ (kv / nk)
        wa = sum((na / qs) ** l_v * (2 * l_v + 1) * legP_t(l_v, ca) * dw_t for l_v in range(6))
        wk = sum((nk / qs) ** l_v * (2 * l_v + 1) * legP_t(l_v, ck) * dw_t for l_v in range(6))
        return np.einsum("i,j,ijab->ab", wa, wk, grid)

    rng_tr = np.random.default_rng(2026)
    cB_oo_ex = +(G_A**4) * M_N**6 / (4.0 * F_PI**4 * M_PI**2)
    cB_co_ex = +0.25 * (M_N**4 * G_A**2 / (F_PI**2 * M_PI**2)) * M2_0
    prs_2n = [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30, 0.50]
    N_cfg_2n = 60
    MC0_4 = (M2_0 * P0).reshape(2, 2, 2, 2)
    tr_rows = []
    for pr_v in prs_2n:
        p_rms_v = pr_v * M_PI
        e_oo, e_co = [], []
        for _ in range(N_cfg_2n):
            while True:
                uPt = [rng_tr.normal(size=3), rng_tr.normal(size=3)]
                uPt.append(-(uPt[0] + uPt[1]))
                uKt = [rng_tr.normal(size=3), rng_tr.normal(size=3)]
                uKt.append(-(uKt[0] + uKt[1]))
                Pt_v = [v * (p_rms_v / np.sqrt(sum(w @ w for w in uPt) / 3.0)) for v in uPt]
                Kt_v = [v * (p_rms_v / np.sqrt(sum(w @ w for w in uKt) / 3.0)) for v in uKt]
                Ek_v = sum(v @ v for v in Pt_v) / (2.0 * M_N)
                ok = True
                for po in cycs:
                    qp2 = M_N * Ek_v - 0.75 * (Pt_v[po[0]] @ Pt_v[po[0]])
                    if qp2 < 1e-4 * p_rms_v**2:
                        ok = False
                    for pi in cycs:
                        kp = Kt_v[pi[0]] + 0.5 * Pt_v[po[0]]
                        if abs(kp @ kp - qp2) < 1e-3 * p_rms_v**2:
                            ok = False
                for pi in cycs:
                    if M_N * Ek_v - 0.75 * (Kt_v[pi[0]] @ Kt_v[pi[0]]) < 1e-4 * p_rms_v**2:
                        ok = False
                if ok:
                    break
            M_oo = np.zeros((8, 8), dtype=complex)
            M_co = np.zeros((8, 8), dtype=complex)
            gp_t = {po: (np.sqrt(M_N * Ek_v - 0.75 * (Pt_v[po[0]] @ Pt_v[po[0]])), precomp_ope_t(np.sqrt(M_N * Ek_v - 0.75 * (Pt_v[po[0]] @ Pt_v[po[0]])))) for po in cycs}
            gk_t = {pi: (np.sqrt(M_N * Ek_v - 0.75 * (Kt_v[pi[0]] @ Kt_v[pi[0]])), precomp_ope_t(np.sqrt(M_N * Ek_v - 0.75 * (Kt_v[pi[0]] @ Kt_v[pi[0]])))) for pi in cycs}
            for po in cycs:
                p_v, ap_v = Pt_v[po[0]], Pt_v[po[1]]
                qp_v, gpg = gp_t[po]
                for pi in cycs:
                    k_v, a_v = Kt_v[pi[0]], Kt_v[pi[1]]
                    qk_v, gkg = gk_t[pi]
                    kp_s, pk_s = k_v + 0.5 * p_v, p_v + 0.5 * k_v
                    ap_s, a_s = ap_v + 0.5 * p_v, a_v + 0.5 * k_v
                    den_v = -2.0 * (kp_s @ kp_s - qp_v**2)
                    ML_f = M2_ope_off_3(ap_s, kp_s).reshape(2, 2, 2, 2)
                    MR_f = M2_ope_off_3(pk_s, a_s).reshape(2, 2, 2, 2)
                    ML_on = proj_ope_t(gpg, ap_s, kp_s, qp_v).reshape(2, 2, 2, 2)
                    MR_on = proj_ope_t(gkg, pk_s, a_s, qk_v).reshape(2, 2, 2, 2)
                    T_oo = (np.einsum("abkn,pncd->pabkcd", ML_f, MR_f) - np.einsum("abkn,pncd->pabkcd", ML_on, MR_on)) / den_v
                    T_co = (np.einsum("abkn,pncd->pabkcd", ML_f - ML_on, MC0_4) + np.einsum("abkn,pncd->pabkcd", MC0_4, MR_f - MR_on)) / den_v
                    inv_po = [po.index(x) for x in range(3)]
                    inv_pi = [pi.index(x) for x in range(3)]
                    M_oo += np.transpose(T_oo, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
                    M_co += np.transpose(T_co, inv_po + [3 + x for x in inv_pi]).reshape(8, 8)
            KB_v = Abar(lambda p, k: (p[0] @ k[0]) * kron3(S0, S0, S0), Pt_v, Kt_v)
            e_oo.append(float(np.linalg.norm(M_oo - (cB_oo_ex / (M_N**2 * M_PI**2)) * KB_v) / np.linalg.norm(M_oo)))
            e_co.append(float(np.linalg.norm(M_co - (cB_co_ex / (M_N**2 * M_PI**2)) * KB_v) / np.linalg.norm(M_co)))
        tr_rows.append({
            "p_rms_over_Mpi": float(pr_v),
            "OPE2_mean_rel_err": float(np.mean(e_oo)),
            "C0_OPE_mean_rel_err": float(np.mean(e_co)),
        })
    xs_2n = np.array([row["p_rms_over_Mpi"] for row in tr_rows])
    bd_2n = {}
    for key_n, fld in [("OPE_OPE", "OPE2_mean_rel_err"), ("C0_OPE", "C0_OPE_mean_rel_err")]:
        ys_2n = np.array([row[fld] for row in tr_rows])
        bd_2n[key_n] = {lbl: round(float(np.interp(thr, ys_2n, xs_2n)), 4) for lbl, thr in [("1pct", 0.01), ("5pct", 0.05), ("10pct", 0.10), ("20pct", 0.20), ("50pct", 0.50)]}
    lo_2n_trunc = {"N_cfg": N_cfg_2n, "curve": tr_rows, "breakdown_p_rms_over_Mpi": bd_2n}

    return {
        "KSW_analytic_NLO_1exch": ksw_summary,
        "LS_vs_KSW_benchmark": ls_ksw_benchmark,
        "LO_Weinberg_resummed_1exch": weinberg_resummed_1exch,
        "twobody_1loop_3PJ_OPE2_x_1S0": twobody_3p1l,
        "threebody_1loop_2x_3P_3P_1S0_H_dep": threebody_3p3p1s,
        "LO_2N_tree_truncation_range": lo_2n_trunc,
    }


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    print("Part 1: Tree-level LO 2N (OPE x OPE, C_0 x OPE) and NN contact RFT subtractions...")
    p1 = part1_tree_subtractions()
    sv = p1["sign_verification_hilbert_and_QC3"]
    print(f"  Sign checks      : C0xC0 err={sv['C0_C0_hilb_vs_Dplus_rel_err']:.2e}, QFT vs Hilb={sv['QFT_Dirac_vs_hilb_OPE2_rel_diff_eps2MeV']:.2e}, QC3 ratio={sv['QC3_root_equiv_ratio']:.6f}")
    print(f"  OPE x OPE (l_inf): c_A={p1['OPE_OPE_l_inf']['cA']:+.2f}, c_B={p1['OPE_OPE_l_inf']['cB']:+.2f} (analytic {p1['OPE_OPE_l_inf']['cB_analytic']:+.2f}, resid={p1['OPE_OPE_l_inf']['fit_resid']:.2e})")
    print(f"  OPE x OPE (l<=1) : c_A={p1['OPE_OPE_l_1']['cA']:+.2f}, c_B={p1['OPE_OPE_l_1']['cB']:+.2f} (resid={p1['OPE_OPE_l_1']['fit_resid']:.2e})")
    dec = p1["C0_OPE_analytic_decomp"]
    print(f"  C0 x OPE decomp  : 1S0={dec['s0_l0']['phys_cB_a18p9']:+.2f}, 3P_J={dec['s1_l1_total']['phys_cB_a18p9']:+.2f}, total={dec['total']['phys_cB_a18p9']:+.2f} (c_B/M2(0)={p1['C0_OPE_cB_over_M2_0']:+.2f}, resid={dec['total']['fit_resid']:.2e})")
    for row in p1["C0_OPE_fullprop_checks"]:
        print(f"    fullprop {row['case']:34s}: c_A={row['cA']:+8.2f}, c_B={row['cB']:+13.2f} (ratio={row['cB_ratio_to_exact']:+.6f}, resid={row['fit_resid']:.2e})")
    print(f"  LO 2N tree C0 sensitivity (OPE^2 = {p1['OPE_OPE_l_inf']['cB']:+.1f}):")
    for row in p1["LO_2N_tree_C0_sensitivity"]:
        print(f"    {row['scheme']:34s}: C0={row['C0_GeVm2']:+8.2f} -> cB(C0xOPE)={row['cB_C0_OPE']:+13.1f}, sum={row['cB_LO_2N_tree_sum']:+13.1f} (ratio={row['ratio_C0_OPE_to_OPE2']:+.2f})")
    print(f"  C2 x OPE (full)  : norm={p1['contact_subtractions']['C2_OPE_full_norm']:.2e} (s0={p1['contact_subtractions']['C2_OPE_s0_raw_cB']:+.4f}, s1={p1['contact_subtractions']['C2_OPE_s1_raw_cB']:+.4f})")
    print(f"  C2 x C2 (phys)   : c_B={p1['contact_subtractions']['C2_C2_phys_cB_a18p9_r2p75']:+.2e}")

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

    print("\nPart 3: Two-body-resummed 1-exchange and coupled 1S0 + 3P_J 1-loop effects...")
    p3 = part3_resummed_and_coupled_1loop()
    ksw = p3["KSW_analytic_NLO_1exch"]
    print(f"  KSW NLO 1-exch   : 1-bub={ksw['cB_1bub_k4_only']:+.4e}, total c_B={ksw['cB_KSW_NLO_1exch_total']:+.4e} (c_A=0)")
    for row in p3["LO_Weinberg_resummed_1exch"]:
        print(f"    LO Weinberg LS {row['regulator']:18s} Lam={row['Lambda_GeV']*1000:4.0f} MeV: c_B={row['cB_resummed_1exch_total']:+.4e}")
    tb = p3["twobody_1loop_3PJ_OPE2_x_1S0"]
    print(f"  2-body 1-loop 3P_J OPE^2 x 1S0: exact c_A={tb['cA_exact_a18p9']:+.4e} ({tb['cA_exact_rat']}), c_B={tb['cB_exact_a18p9']:+.4e} ({tb['cB_exact_rat']}); Lam=500 c_A={tb['cA_num_Lam500MeV']:+.4e}")
    b3 = p3["threebody_1loop_2x_3P_3P_1S0_H_dep"]
    w3 = b3["window_convergence"][-1]
    print(f"  3-body 1-loop 2x(3P,3P,1S0): QM3 err={b3['qm_3rd_order_vs_D2_rel_err']:.2e}, eps_H 0->1 dc_A={w3['dcA_eps0to1']:+.4e}, dc_B={w3['dcB_eps0to1']:+.4e}; M3-DH0 c_A={b3['total_M3_minus_DH0_cA']:+.4e} -> DH1 {b3['total_M3_minus_DH1_cA']:+.4e}")
    tr2 = p3["LO_2N_tree_truncation_range"]["breakdown_p_rms_over_Mpi"]
    print(f"  LO 2N tree truncation breakdown (p_rms/M_pi): OPE^2={tr2['OPE_OPE']}, C0xOPE={tr2['C0_OPE']}")

    out_path = os.path.join(out_dir, "rft_subtraction_results.json")
    with open(out_path, "w") as f:
        json.dump({
            "part1_tree_subtractions": p1,
            "part2_stm_and_cutoff": p2,
            "part3_resummed_and_coupled_1loop": p3,
        }, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
