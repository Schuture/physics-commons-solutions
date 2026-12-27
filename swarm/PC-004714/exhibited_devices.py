#!/usr/bin/env python3
"""Construct and verify explicit lossless passive 1D multilayer and genuinely 2D
(y, z)-inhomogeneous subwavelength periodic dielectric spaceplates (eps_r in [1, 4],
n in [1, 2]) meeting every hypothesis of the revised Theorem 1 at NA < 1.

Saves exhibited_devices.json in this folder. Uses only NumPy and SciPy.
"""
import json
import math
from pathlib import Path
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq, minimize

OUTPUT = Path(__file__).resolve().parent


def antideriv_sqrt(h, p):
    """Exact integral of sqrt(h^2 - p^2) dp, clamped outside [-h, h]."""
    if h <= 0.0:
        return np.zeros_like(p, dtype=np.float64)
    pc = np.clip(p, -h, h)
    return 0.5 * (pc * np.sqrt(np.maximum(0.0, h * h - pc * pc)) + h * h * np.arcsin(pc / h))


def int_sqrt_k2_minus_q2_dk(q, k1, k2):
    """Exact integral of sqrt(k^2 - q^2) dk on [k1, k2] for 0 <= q <= k1."""
    def F(k):
        s = np.sqrt(np.maximum(0.0, k * k - q * q))
        return 0.5 * (k * s - np.where(q > 0.0, q * q * np.log(k + s), 0.0))
    return F(k2) - F(k1)


def box_integral_outward(h, qa_arr, qb, W, L, neumann=True):
    """Outward-rounded integral of N_N(h; q) (upper) or N_D^<(h; q) (lower) over [qa, qb]."""
    qa = np.asarray(qa_arr, dtype=np.float64)
    if h <= 0.0:
        return np.zeros_like(qa)
    if W == 0.0:
        ms = [0]
    else:
        m_lo = int(math.floor((-h - qb) * W / (2.0 * math.pi))) - 1
        m_hi = int(math.ceil((h - float(np.min(qa))) * W / (2.0 * math.pi))) + 1
        ms = range(m_lo, m_hi + 1)

    tot = np.zeros_like(qa)
    for m in ms:
        sh = 0.0 if W == 0.0 else 2.0 * math.pi * m / W
        a = np.maximum(-h, qa + sh)
        b = np.minimum(h, qb + sh)
        valid = b > a
        if not np.any(valid):
            continue
        if neumann:
            if math.isinf(L):
                tot += np.where(valid, (1.0 / math.pi) * (antideriv_sqrt(h, b) - antideriv_sqrt(h, a)), 0.0)
            else:
                tot += np.where(valid, (L / math.pi) * (antideriv_sqrt(h, b) - antideriv_sqrt(h, a)) + (b - a), 0.0)
        else:
            if math.isinf(L):
                tot += np.where(valid, (1.0 / math.pi) * (antideriv_sqrt(h, b) - antideriv_sqrt(h, a)), 0.0)
            elif h > math.pi / L:
                h_eff = math.sqrt(h * h - (math.pi / L) ** 2)
                a2 = np.maximum(-h_eff, a)
                b2 = np.minimum(h_eff, b)
                v2 = b2 > a2
                tot += np.where(v2, (L / math.pi) * (antideriv_sqrt(h, b2) - antideriv_sqrt(h, a2)) - (b2 - a2), 0.0)
    return tot


def theorem1_excess(b, R, NA, nmax=2.0, nmin=1.0, L_over_lamc=math.inf,
                    W_over_lamc=0.0, eta=1.0, eps=0.0, use_1d_dirichlet=False):
    """Supremum over qa in [0, k1*NA) of (LHS - RHS) in Theorem 1 (Eq. 16).

    Positive value excludes fractional bandwidth b. Uses the closed-form upper
    bound 2*(qb - qa)*log(k2*(k1 + qb)/(k1*(k2 + qb))) for the reflection boundary term.
    """
    delta_phi = math.asin(eps / (math.sqrt(eta) - eps)) if eps > 0.0 else 0.0
    k1, k2 = 1.0 - 0.5 * b, 1.0 + 0.5 * b
    if W_over_lamc > 0.0 and W_over_lamc > 1.0 / (k2 * (1.0 + NA)) + 1e-12:
        return -1e9
    qb = k1 * NA
    fracs = np.concatenate([np.linspace(0.0, 0.98, 80), np.linspace(0.982, 0.9999, 40)])
    qa = fracs * qb
    lhs_RL = 2.0 * R * (int_sqrt_k2_minus_q2_dk(qa, k1, k2) - int_sqrt_k2_minus_q2_dk(qb, k1, k2))

    if math.isinf(L_over_lamc):
        W = 2.0 * math.pi * W_over_lamc
        nn = box_integral_outward(nmax * k2, qa, qb, W, math.inf, neumann=True)
        nd = box_integral_outward(nmin * k1, qa, qb, W, math.inf, neumann=False)
        grid_max = float(np.max((0.5 * lhs_RL - math.pi * (nn - nd)) / (qb - qa)))
        lhs_lim = R * qb * math.log((k2 + math.sqrt(k2 * k2 - qb * qb)) / (k1 + math.sqrt(k1 * k1 - qb * qb)))
        if W_over_lamc == 0.0:
            rhs_lim = math.sqrt(max(0.0, (nmax * k2) ** 2 - qb * qb)) - math.sqrt(max(0.0, (nmin * k1) ** 2 - qb * qb))
        else:
            m_lo = int(math.floor((-nmax * k2 - qb) * W / (2.0 * math.pi))) - 1
            m_hi = int(math.ceil((nmax * k2 - qb) * W / (2.0 * math.pi))) + 1
            rhs_lim = sum(
                math.sqrt(max(0.0, (nmax * k2) ** 2 - (qb + 2.0 * math.pi * m / W) ** 2))
                - math.sqrt(max(0.0, (nmin * k1) ** 2 - (qb + 2.0 * math.pi * m / W) ** 2))
                for m in range(m_lo, m_hi + 1)
            )
        return max(grid_max, lhs_lim - rhs_lim)

    L = 2.0 * math.pi * L_over_lamc
    W = 2.0 * math.pi * W_over_lamc
    lhs = L * lhs_RL - 4.0 * delta_phi * b
    if use_1d_dirichlet and W_over_lamc == 0.0:
        i2 = antideriv_sqrt(nmax * k2, qb) - antideriv_sqrt(nmax * k2, qa)
        i1 = antideriv_sqrt(nmin * k1, qb) - antideriv_sqrt(nmin * k1, qa) if nmin > 0.0 else 0.0
        rhs_phase = 2.0 * L * (i2 - i1) + 6.0 * math.pi * (qb - qa)
    else:
        nn = box_integral_outward(nmax * k2, qa, qb, W, L, neumann=True)
        nd = box_integral_outward(nmin * k1, qa, qb, W, L, neumann=False)
        rhs_phase = 2.0 * math.pi * (nn - nd + 2.0 * (qb - qa))
    bdry = 2.0 * math.sqrt(1.0 - eta) * (qb - qa) * math.log((k2 * (k1 + qb)) / (k1 * (k2 + qb)))
    grid_best = float(np.max(lhs - rhs_phase - bdry))
    if eps == 0.0:
        # Exact qa -> qb^- limit per unit (qb - qa) (valid since delta_phi = 0)
        lhs_d = 2.0 * R * L * qb * math.log((k2 + math.sqrt(k2 * k2 - qb * qb)) / (k1 + math.sqrt(k1 * k1 - qb * qb)))
        if use_1d_dirichlet and W_over_lamc == 0.0:
            rhs_d = 2.0 * L * (
                math.sqrt(max(0.0, (nmax * k2) ** 2 - qb * qb))
                - math.sqrt(max(0.0, (nmin * k1) ** 2 - qb * qb))
            ) + 6.0 * math.pi
        else:
            ms = [0] if W == 0.0 else range(
                int(math.floor((-nmax * k2 - qb) * W / (2.0 * math.pi))) - 1,
                int(math.ceil((nmax * k2 - qb) * W / (2.0 * math.pi))) + 2,
            )
            nn_pt = sum((L / math.pi) * math.sqrt((nmax * k2) ** 2 - (qb + (0.0 if W == 0 else 2 * math.pi * m / W)) ** 2) + 1.0
                        for m in ms if abs(qb + (0.0 if W == 0 else 2 * math.pi * m / W)) <= nmax * k2)
            nd_pt = sum(max(0.0, (L / math.pi) * math.sqrt((nmin * k1) ** 2 - (qb + (0.0 if W == 0 else 2 * math.pi * m / W)) ** 2) - 1.0)
                        for m in ms if abs(qb + (0.0 if W == 0 else 2 * math.pi * m / W)) < nmin * k1)
            rhs_d = 2.0 * math.pi * (nn_pt - nd_pt + 2.0)
        bdry_d = 2.0 * math.sqrt(1.0 - eta) * math.log((k2 * (k1 + qb)) / (k1 * (k2 + qb)))
        return max(grid_best, (lhs_d - rhs_d - bdry_d) * qb)
    return grid_best


def bw_theorem1(R, NA, nmax=2.0, nmin=1.0, L_over_lamc=math.inf,
                W_over_lamc=0.0, eta=1.0, eps=0.0, use_1d_dirichlet=False):
    """Smallest sign-changing root of Theorem 1 (Eq. 16) in (0, b_hi).

    Returns None if no nontrivial cutoff exists in the non-diffracting range.
    """
    if not (0.0 < NA < 1.0 and R > 1.0 and nmax >= nmin >= 0.0
            and L_over_lamc > 0.0 and W_over_lamc >= 0.0
            and 0.0 < eta <= 1.0 and 0.0 <= eps < math.sqrt(eta) / 2.0):
        raise ValueError("Invalid parameters for Theorem 1")
    b_hi = 1.999
    if W_over_lamc > 0.0:
        b_nd = 2.0 * (1.0 / (W_over_lamc * (1.0 + NA)) - 1.0)
        b_hi = min(b_hi, b_nd)
        if b_hi <= 1e-6:
            return None
    bs = np.geomspace(1e-5, b_hi, 250)
    prev = 0.0
    for b in bs:
        ex = theorem1_excess(float(b), R, NA, nmax, nmin, L_over_lamc, W_over_lamc,
                             eta, eps, use_1d_dirichlet)
        if ex > 0.0:
            if prev == 0.0:
                return float(b)
            root = brentq(
                lambda x: theorem1_excess(x, R, NA, nmax, nmin, L_over_lamc, W_over_lamc,
                                          eta, eps, use_1d_dirichlet),
                prev, float(b), xtol=1e-13
            )
            return float(root)
        prev = float(b)
    return None


def tmm_1d_oblique(eps_list, d_list, w, p_arr, c=1.0):
    """Exact 1D transfer matrix for TE/E_x wave over array of transverse momenta p."""
    k0 = w / c
    p = np.asarray(p_arr, dtype=np.float64)
    kz0 = np.sqrt(k0 * k0 - p * p + 0j)
    N = len(p)
    M00 = np.ones(N, dtype=np.complex128)
    M01 = np.zeros(N, dtype=np.complex128)
    M10 = np.zeros(N, dtype=np.complex128)
    M11 = np.ones(N, dtype=np.complex128)
    for eps, d in zip(eps_list, d_list):
        kz = np.sqrt(k0 * k0 * eps - p * p + 0j)
        cs, sn = np.cos(kz * d), np.sin(kz * d)
        s_over_k = np.where(np.abs(kz * d) < 1e-10, d, sn / kz)
        ks = kz * sn
        M00, M01, M10, M11 = (
            cs * M00 + s_over_k * M10,
            cs * M01 + s_over_k * M11,
            -ks * M00 + cs * M10,
            -ks * M01 + cs * M11,
        )
    a0, b0 = M00 + 1j * kz0 * M01, M00 - 1j * kz0 * M01
    a1, b1 = M10 + 1j * kz0 * M11, M10 - 1j * kz0 * M11
    det = -1j * kz0 * b0 + b1
    t = (b1 * a0 - b0 * a1) / det
    r = (1j * kz0 * a0 - a1) / det
    return t, r


def rcwa_layered(layers, W, w, q, M_f=8, c=1.0):
    """2D scalar (E_x) RCWA for a stack of (eps_y_array, thickness) layers."""
    k0 = w / c
    ms = np.arange(-M_f, M_f + 1)
    nG = len(ms)
    ky = q + 2.0 * math.pi * ms / W
    kz_sq = k0 * k0 - ky * ky + 0j
    kz = np.sqrt(kz_sq)
    kz = np.where(np.imag(kz) < 0, -kz, kz)
    kz = np.where((np.abs(np.imag(kz)) < 1e-14) & (np.real(kz) < 0), -kz, kz)
    prop_idx = np.where(np.real(kz_sq) > 1e-14)[0]

    def redheffer(SA, SB):
        I = np.eye(nG, dtype=np.complex128)
        D1 = la.solve(I - SB[0] @ SA[3], I)
        D2 = la.solve(I - SA[3] @ SB[0], I)
        return (
            SA[0] + SA[1] @ D1 @ SB[0] @ SA[2],
            SA[1] @ D1 @ SB[1],
            SB[2] @ D2 @ SA[2],
            SB[3] + SB[2] @ D2 @ SA[3] @ SB[1],
        )

    Z = np.zeros((nG, nG), dtype=np.complex128)
    I = np.eye(nG, dtype=np.complex128)
    Kz_mat = np.diag(kz)
    cache = {}

    def layer_s(eps_y, dz):
        key = (id(eps_y), dz)
        if key in cache:
            return cache[key]
        Ny = len(eps_y)
        ehat = np.fft.fft(eps_y) / Ny
        E = ehat[(ms[:, None] - ms[None, :]) % Ny]
        evals, Wmat = la.eig(k0 * k0 * E - np.diag(ky * ky))
        qq = np.sqrt(evals + 0j)
        qq = np.where(np.imag(qq) < 0, -qq, qq)
        qq = np.where((np.abs(np.imag(qq)) < 1e-14) & (np.real(qq) < 0), -qq, qq)
        Pmat = np.diag(np.exp(1j * qq * dz))
        Am = Kz_mat @ Wmat + Wmat @ np.diag(qq)
        Bm = Kz_mat @ Wmat - Wmat @ np.diag(qq)
        M_sys = np.block([[Am, Bm @ Pmat], [Bm @ Pmat, Am]])
        sol = la.solve(M_sys, np.hstack([np.vstack([2 * Kz_mat, Z]), np.vstack([Z, 2 * Kz_mat])]))
        cPL, cML = sol[:nG, :nG], sol[nG:, :nG]
        cPR, cMR = sol[:nG, nG:], sol[nG:, nG:]
        S_lay = (
            Wmat @ (cPL + Pmat @ cML) - I,
            Wmat @ (cPR + Pmat @ cMR),
            Wmat @ (Pmat @ cPL + cML),
            Wmat @ (Pmat @ cPR + cMR) - I,
        )
        cache[key] = S_lay
        return S_lay

    Stot = (Z, I, I, Z)
    for eps_y, dz in layers:
        Stot = redheffer(Stot, layer_s(eps_y, dz))

    kzp = np.real(kz[prop_idx])
    sq = np.sqrt(kzp)
    S11 = (Stot[0][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    S12 = (Stot[1][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    S21 = (Stot[2][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    S22 = (Stot[3][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    return np.block([[S11, S12], [S21, S22]]), ms[prop_idx], kzp


def minimax_disk_radius(points):
    """Return (radius, center) enclosing the complex sample points."""
    pts = np.asarray(points, dtype=np.complex128)
    c0 = 0.5 * (pts[0] + pts[-1])
    res = minimize(lambda xy: float(np.max(np.abs(pts - (xy[0] + 1j * xy[1])))),
                   [c0.real, c0.imag], method="Nelder-Mead",
                   options={"xatol": 1e-12, "fatol": 1e-12, "maxiter": 1000})
    alpha = res.x[0] + 1j * res.x[1]
    return float(np.max(np.abs(pts - alpha))), alpha


def grid_lipschitz_margins(G, P):
    """Estimate half-cell variation margins on a uniform (w, s) grid for the
    explicit continuous amplitude alpha(w) = 0.5 * (G(w, 0) + G(w, NA))."""
    mid_s = G.shape[1] // 2
    alpha_mid = 0.5 * (G[:, mid_s] + G[:, -1])
    diff_mid = G - alpha_mid[:, None]
    eps_mid = float(np.max(np.abs(diff_mid)))
    lip_eps = float(0.5 * np.max(np.abs(np.diff(diff_mid, axis=0)))
                    + 0.5 * np.max(np.abs(np.diff(diff_mid, axis=1))))
    lip_eta = float(0.5 * np.max(np.abs(np.diff(P, axis=0)))
                    + 0.5 * np.max(np.abs(np.diff(P, axis=1))))
    return eps_mid, lip_eps, lip_eta


def build_coupled_fp_1d(n_cav, k_end, k_mid, d_cav=0.5, nH=2.0, nL=1.0):
    dH, dL = 0.25 / nH, 0.25 / nL
    def mirror(k):
        e = [nH ** 2 if i % 2 == 0 else nL ** 2 for i in range(2 * k + 1)]
        d = [dH if i % 2 == 0 else dL for i in range(2 * k + 1)]
        return e, d
    ee, de = mirror(k_end)
    em, dm = mirror(k_mid)
    eps_l, d_l = list(ee), list(de)
    for c_idx in range(n_cav):
        eps_l.append(nL ** 2); d_l.append(d_cav)
        if c_idx < n_cav - 1:
            eps_l.extend(em); d_l.extend(dm)
    eps_l.extend(ee); d_l.extend(de)
    return eps_l, d_l


def check_1d_devices():
    """Construct and verify two lossless 1D coupled-cavity dielectric spaceplates (n in [1, 2])."""
    wc = 2.0 * math.pi
    specs = [
        dict(name="1D-0", desc="3-cavity Bragg spaceplate (k_end=1, k_mid=3), wide NA and 0.5% band",
             n_cav=3, k_end=1, k_mid=3, R=3.8, NA=0.16, b=5.0e-3, w_op_over_wc=1.0083),
        dict(name="1D-A", desc="3-cavity Bragg spaceplate (k_end=4, k_mid=9), R~100 benchmark",
             n_cav=3, k_end=4, k_mid=9, R=103.0, NA=0.020, b=9.0e-5, w_op_over_wc=1.000125),
        dict(name="1D-B", desc="3-cavity Bragg spaceplate (k_end=7, k_mid=15), nontrivial finite-L bound",
             n_cav=3, k_end=7, k_mid=15, R=4185.0, NA=0.0026, b=1.4e-6, w_op_over_wc=1.0000020),
    ]
    out = []
    for sp in specs:
        eps_l, d_l = build_coupled_fp_1d(sp["n_cav"], sp["k_end"], sp["k_mid"])
        L = sum(d_l)
        w_op = sp["w_op_over_wc"] * wc
        b, NA, R = sp["b"], sp["NA"], sp["R"]
        nw, ns = 201, 201
        ws = np.linspace(w_op * (1.0 - 0.5 * b), w_op * (1.0 + 0.5 * b), nw)
        sins = np.linspace(-NA, NA, ns)
        cos_t = np.sqrt(1.0 - sins * sins)
        G = np.zeros((nw, ns), dtype=np.complex128)
        P = np.zeros((nw, ns), dtype=np.float64)
        max_eps, max_unit_err = 0.0, 0.0
        for i, w in enumerate(ws):
            ts, rs = tmm_1d_oblique(eps_l, d_l, w, w * sins)
            max_unit_err = max(max_unit_err, float(np.max(np.abs(np.abs(ts) ** 2 + np.abs(rs) ** 2 - 1.0))))
            G[i] = ts * np.exp(-1j * R * L * w * cos_t)
            P[i] = np.abs(ts) ** 2
            err, _ = minimax_disk_radius(G[i])
            max_eps = max(max_eps, err)
        min_eta = float(np.min(P))
        eps_mid, lip_eps, lip_eta = grid_lipschitz_margins(G, P)
        L_lam = L * w_op / wc
        assert max_unit_err < 1e-10
        assert max_eps < math.sqrt(min_eta) / 2.0
        assert (eps_mid + lip_eps) < math.sqrt(min_eta - lip_eta) / 2.0
        ex_ach = theorem1_excess(b, R, NA, 2.0, 1.0, L_lam, 0.0, min_eta, max_eps, use_1d_dirichlet=True)
        assert ex_ach <= 0.0
        b_max_1d = bw_theorem1(R, NA, 2.0, 1.0, L_lam, 0.0, min_eta, max_eps, use_1d_dirichlet=True)
        b_max_2d = bw_theorem1(R, NA, 2.0, 1.0, L_lam, 0.0, min_eta, max_eps, use_1d_dirichlet=False)
        b_max_inf = bw_theorem1(R, NA, 2.0, 1.0, math.inf, 0.0, 1.0, 0.0)
        if b_max_1d is not None:
            assert b < b_max_1d <= b_max_2d
        row = {
            "name": sp["name"], "description": sp["desc"],
            "n_layers": len(eps_l), "n_cav": sp["n_cav"],
            "k_end": sp["k_end"], "k_mid": sp["k_mid"],
            "n_min": 1.0, "n_max": 2.0,
            "L_over_lamc": float(L_lam), "w_op_over_2pi": float(sp["w_op_over_wc"]),
            "R": float(R), "NA": float(NA), "b_achieved": float(b),
            "eta_achieved": float(min_eta), "eps_achieved": float(max_eps),
            "eps_explicit_midpoint": eps_mid,
            "lipschitz_margin_eta": lip_eta, "lipschitz_margin_eps": lip_eps,
            "sqrt_eta_over_2": float(math.sqrt(min_eta) / 2.0),
            "max_unitarity_err": float(max_unit_err),
            "theorem1_excess_at_b_achieved": float(ex_ach),
            "theorem1_b_max_1d": b_max_1d, "theorem1_b_max_2d_box": b_max_2d,
            "theorem1_b_max_thick_limit": b_max_inf,
            "grid": [nw, ns],
        }
        print(f"  {row['name']}: {row['n_layers']} layers, L={L_lam:.3f} lam_c, R={R:.1f}, NA={NA:.4f}, "
              f"b={b:.2e}, eta={min_eta:.5f} (lip {lip_eta:.2e}), eps={max_eps:.5f} (mid {eps_mid:.5f}, lip {lip_eps:.2e}) "
              f"| b_max(1D)={b_max_1d}, b_max(2D)={b_max_2d}")
        out.append(row)
    return out


def p2_fem_bloch_scatter(layers, W, w, q, M_f=8, n_sub=4):
    """Independent 2D weak-form P2 (quadratic) finite-element Bloch Helmholtz solver
    in z coupled to Fourier Bloch harmonics in y, with exact DtN radiation BCs at
    z = 0, L. Shares no scattering-matrix code with rcwa_layered and converges as O(h^4)."""
    ms = np.arange(-M_f, M_f + 1)
    nG = len(ms)
    ky = q + 2.0 * math.pi * ms / W
    kz = np.sqrt(w * w - ky * ky + 0j)
    kz = np.where(np.imag(kz) < 0, -kz, kz)
    kz = np.where((np.abs(np.imag(kz)) < 1e-14) & (np.real(kz) < 0), -kz, kz)
    K_y2 = np.diag(ky * ky)
    idx0 = int(np.where(ms == 0)[0][0])

    E_cache = {}
    elems = []
    for eps_y, dz in layers:
        key = id(eps_y)
        if key not in E_cache:
            Ny = len(eps_y)
            ehat = np.fft.fft(eps_y) / Ny
            E_cache[key] = ehat[(ms[:, None] - ms[None, :]) % Ny]
        h = dz / n_sub
        E = E_cache[key]
        for _ in range(n_sub):
            elems.append((h, E))

    Ne = len(elems)
    Nnodes = 2 * Ne + 1
    Ntot = Nnodes * nG
    Ke_c = np.array([[7, -8, 1], [-8, 16, -8], [1, -8, 7]], dtype=np.float64) / 3.0
    Me_c = np.array([[4, 2, -1], [2, 16, 2], [-1, 2, 4]], dtype=np.float64) / 30.0
    I_nG = np.eye(nG, dtype=np.complex128)
    rr_full, cc_full = np.meshgrid(np.arange(nG), np.arange(nG), indexing="ij")
    rr_flat, cc_flat = rr_full.ravel(), cc_full.ravel()

    r_list, c_list, v_list = [], [], []
    for e, (h, E) in enumerate(elems):
        nodes = (2 * e, 2 * e + 1, 2 * e + 2)
        M_op = K_y2 - (w * w) * E
        for a in range(3):
            r0 = nodes[a] * nG
            for b in range(3):
                c0 = nodes[b] * nG
                blk = (Ke_c[a, b] / h) * I_nG + (Me_c[a, b] * h) * M_op
                r_list.append(r0 + rr_flat)
                c_list.append(c0 + cc_flat)
                v_list.append(blk.ravel())

    diag_idx = np.arange(nG)
    r_list.append(diag_idx); c_list.append(diag_idx); v_list.append(-1j * kz)
    last0 = (Nnodes - 1) * nG
    r_list.append(last0 + diag_idx); c_list.append(last0 + diag_idx); v_list.append(-1j * kz)

    A = sp.csc_matrix(
        (np.concatenate(v_list), (np.concatenate(r_list), np.concatenate(c_list))),
        shape=(Ntot, Ntot),
    )
    rhs = np.zeros(Ntot, dtype=np.complex128)
    rhs[idx0] = -2j * kz[idx0]
    sol = spla.spsolve(A, rhs)
    return complex(sol[last0 + idx0]), complex(sol[idx0] - 1.0)


def check_2d_devices():
    """Construct and verify three genuinely 2D asymmetric (y, z)-inhomogeneous
    subwavelength periodic dielectric spaceplates (eps_r in [1, 4]):
      - 2D-0 at W = 0.60 lam_c (wide NA and broadband, internal m = +/-1 modes; 23 layers)
      - 2D-A at W = 0.60 lam_c (high R ~ 53, moderately subwavelength with internal m = +/-1 modes; 59 layers)
      - 2D-B at W = 0.40 lam_c (deeply subwavelength: finite nontrivial Theorem 1 bound; 107 layers)."""
    wc = 2.0 * math.pi
    Ny = 64
    dH = 0.25 / math.sqrt(3.55)
    dL = 0.25
    d_cav = 0.50 / math.sqrt(1.15)

    configs = [
        dict(name="2D-0", desc="3-cavity 2D asymmetric slab (W=0.60 lam_c, wide NA & broadband, internal m=+/-1; k=1/3)",
             W=0.60, n_cav=3, k_end=1, k_mid=3, deep_subw=False, p2_subs=(3, 6, 12)),
        dict(name="2D-A", desc="3-cavity 2D asymmetric slab (W=0.60 lam_c, internal m=+/-1 modes; k=4/9)",
             W=0.60, n_cav=3, k_end=4, k_mid=9, deep_subw=False, p2_subs=(6, 12, 24)),
        dict(name="2D-B", desc="3-cavity 2D asymmetric slab (W=0.40 lam_c, nontrivial 2D bound; k=8/17)",
             W=0.40, n_cav=3, k_end=8, k_mid=17, deep_subw=True, p2_subs=None),
    ]
    out = []
    for cfg in configs:
        W = cfg["W"]
        ys = np.linspace(0.0, W, Ny, endpoint=False)
        eps_Ha = 3.55 + 0.30 * np.cos(2.0 * math.pi * ys / W) + 0.15 * np.sin(4.0 * math.pi * ys / W)
        eps_Hb = 3.55 + 0.30 * np.sin(2.0 * math.pi * ys / W) - 0.15 * np.cos(4.0 * math.pi * ys / W)
        eps_L = np.ones(Ny)
        eps_cav = 1.15 + 0.10 * np.cos(2.0 * math.pi * ys / W + 0.5) + 0.05 * np.sin(4.0 * math.pi * ys / W)
        assert min(eps_Ha.min(), eps_Hb.min(), eps_cav.min()) >= 1.0 - 1e-15
        assert max(eps_Ha.max(), eps_Hb.max(), eps_cav.max()) <= 4.0 + 1e-15

        def make_mirror_2d(k):
            lays = []
            for i in range(2 * k + 1):
                if i % 2 == 0:
                    dist = min(i // 2, k - i // 2)
                    lays.append((eps_Ha if dist % 2 == 0 else eps_Hb, dH))
                else:
                    lays.append((eps_L, dL))
            return lays

        def make_stack(n_cav, k_end, k_mid):
            m_end = make_mirror_2d(k_end)
            m_mid = make_mirror_2d(k_mid)
            layers = list(m_end)
            for c_idx in range(n_cav):
                layers.append((eps_cav, d_cav))
                if c_idx < n_cav - 1:
                    layers.extend(m_mid)
            layers.extend(m_end)
            return layers

        def find_center(k_end):
            w_c = 0.998 * wc
            steps = [(1, 2e-2 * wc)] if k_end <= 2 else [(3, 2e-2 * wc), (5, 2e-3 * wc), (7, 2e-4 * wc), (k_end, 2e-5 * wc)]
            for k_step, half_init in steps:
                if k_step > k_end:
                    continue
                sc = make_mirror_2d(k_step) + [(eps_cav, d_cav)] + make_mirror_2d(k_step)
                half = half_init
                for _ in range(5):
                    ws = np.linspace(w_c - half, w_c + half, 21)
                    ps = [abs(rcwa_layered(sc, W, w, 0.0, M_f=8)[0][1, 0]) ** 2 for w in ws]
                    w_c = float(ws[int(np.argmax(ps))])
                    half *= 0.15
            return w_c

        layers = make_stack(cfg["n_cav"], cfg["k_end"], cfg["k_mid"])
        L = sum(d for _, d in layers)
        w_c = find_center(cfg["k_end"])
        S0, m0, _ = rcwa_layered(layers, W, w_c, 0.0, M_f=8)
        assert len(m0) == 1
        dw = 1e-7 * wc if cfg["k_end"] <= 2 else (1e-8 * wc if cfg["k_end"] <= 5 else 1e-10 * wc)
        Sp, _, _ = rcwa_layered(layers, W, w_c + dw, 0.0, M_f=8)
        Sm, _, _ = rcwa_layered(layers, W, w_c - dw, 0.0, M_f=8)
        tau0 = np.angle(Sp[1, 0] / Sm[1, 0]) / (2.0 * dw)
        ds = 1e-4 if cfg["k_end"] <= 2 else (1e-5 if cfg["k_end"] <= 5 else 1e-6)
        S1, _, _ = rcwa_layered(layers, W, w_c, w_c * ds, M_f=8)
        R_eff = float(np.angle(S1[1, 0] / S0[1, 0]) / (L * w_c * (math.sqrt(1.0 - ds * ds) - 1.0)))

        span = 0.05 if cfg["k_end"] <= 2 else 3.5 * cfg["n_cav"] / max(1.0, tau0 * w_c / (2.0 * math.pi))
        ws_scan = np.linspace(w_c * (1.0 - span), w_c * (1.0 + span), 121 if cfg["k_end"] <= 2 else 81)
        pows = np.array([abs(rcwa_layered(layers, W, w, 0.0, M_f=8)[0][1, 0]) ** 2 for w in ws_scan])
        mask = pows >= (0.90 if cfg["k_end"] <= 2 else 0.85)
        runs, s = [], None
        for i, v in enumerate(mask):
            if v and s is None:
                s = i
            elif not v and s is not None:
                runs.append((s, i - 1)); s = None
        if s is not None:
            runs.append((s, len(mask) - 1))
        best = max(runs, key=lambda r: r[1] - r[0])
        w_lo, w_hi = ws_scan[best[0]], ws_scan[best[1]]
        bw_full = float((w_hi - w_lo) / w_c)

        b_op = 0.25 * bw_full
        NA_op = math.sqrt(2.0 * 0.60 * bw_full)
        w_op = float(w_hi - 0.175 * (w_hi - w_lo))
        W_lam = W * w_op / wc
        L_lam = L * w_op / wc
        lam2_over_lamc = 1.0 / (1.0 + 0.5 * b_op)
        assert W_lam <= lam2_over_lamc / (1.0 + NA_op)
        if cfg["deep_subw"]:
            assert W_lam <= lam2_over_lamc / (2.0 + NA_op)
        else:
            assert W_lam > lam2_over_lamc / (2.0 + NA_op)  # m = +/-1 propagate in high-index layers!

        nw, ns = 21, 25
        ws_g = np.linspace(w_op * (1.0 - 0.5 * b_op), w_op * (1.0 + 0.5 * b_op), nw)
        sins_g = np.linspace(-NA_op, NA_op, ns)
        cos_g = np.sqrt(1.0 - sins_g * sins_g)
        T_grid = np.zeros((nw, ns), dtype=np.complex128)
        max_unit_err = 0.0
        for iw, w in enumerate(ws_g):
            for isin, sv in enumerate(sins_g):
                S, mp, _ = rcwa_layered(layers, W, w, w * sv, M_f=8)
                assert len(mp) == 1 and mp[0] == 0
                T_grid[iw, isin] = S[1, 0]
                max_unit_err = max(max_unit_err, float(la.norm(S.conj().T @ S - np.eye(2))))
        S_p, _, _ = rcwa_layered(layers, W, ws_g[-1], ws_g[-1] * NA_op, M_f=8)
        S_m, _, _ = rcwa_layered(layers, W, ws_g[-1], -ws_g[-1] * NA_op, M_f=8)
        max_recip_err = float(abs(S_p[0, 1] - S_m[1, 0]))
        conv = {}
        t_ref = rcwa_layered(layers, W, ws_g[-1], ws_g[-1] * NA_op, M_f=12)[0][1, 0]
        for mf in (1, 2, 3, 4, 6, 8, 10):
            t_mf = rcwa_layered(layers, W, ws_g[-1], ws_g[-1] * NA_op, M_f=mf)[0][1, 0]
            conv[f"M{mf}_vs_M12"] = float(abs(t_mf - t_ref))
        # 5-point RCWA convergence (all 4 corners + center of continuous rectangle)
        five_pts = [
            (ws_g[0], -NA_op, T_grid[0, 0]),
            (ws_g[0], NA_op, T_grid[0, -1]),
            (ws_g[-1], -NA_op, T_grid[-1, 0]),
            (ws_g[-1], NA_op, T_grid[-1, -1]),
            (ws_g[nw // 2], 0.0, T_grid[nw // 2, ns // 2]),
        ]
        max_5pt_m8_vs_m12 = max(
            float(abs(t8 - rcwa_layered(layers, W, wp, wp * sp_v, M_f=12)[0][1, 0]))
            for wp, sp_v, t8 in five_pts
        )
        assert max_5pt_m8_vs_m12 < 1e-7
        conv["max_5pt_M8_vs_M12"] = max_5pt_m8_vs_m12

        # Full-stack independent O(h^4) P2-FEM Bloch Helmholtz PDE cross-check at band corner
        p2_check = None
        if cfg["p2_subs"] is not None:
            S_corner = rcwa_layered(layers, W, ws_g[-1], ws_g[-1] * NA_op, M_f=8)[0]
            p2_rows = []
            for n_sub in cfg["p2_subs"]:
                t_f, r_f = p2_fem_bloch_scatter(layers, W, ws_g[-1], ws_g[-1] * NA_op, M_f=8, n_sub=n_sub)
                p2_rows.append({
                    "n_sub_per_layer": n_sub,
                    "t_RL_err": float(abs(t_f - S_corner[1, 0])),
                    "r_L_err": float(abs(r_f - S_corner[0, 0])),
                })
            # Verify ~O(h^4) convergence on doubling mesh density (ratio > 10)
            assert p2_rows[1]["t_RL_err"] / p2_rows[2]["t_RL_err"] > 12.0
            assert p2_rows[2]["t_RL_err"] < 2e-3
            p2_check = p2_rows
        eps_avg = [float(np.mean(e)) for e, _ in layers]
        d_avg = [d for _, d in layers]
        t_1d_avg = tmm_1d_oblique(eps_avg, d_avg, w_op, [0.0])[0][0]
        diff_vs_1d_avg = float(abs(T_grid[nw // 2, ns // 2] - t_1d_avg))

        best_R, best_eps, best_eta = R_eff, 10.0, 0.0
        for R_c in np.linspace(0.95 * R_eff, 1.15 * R_eff, 21):
            me, mp = 0.0, 1.0
            for iw, w in enumerate(ws_g):
                us = np.exp(1j * R_c * L * w * cos_g)
                err, _ = minimax_disk_radius(T_grid[iw] * np.conj(us))
                me = max(me, err)
                mp = min(mp, float(np.min(np.abs(T_grid[iw]) ** 2)))
            if me < best_eps:
                best_R, best_eps, best_eta = float(R_c), me, mp

        G_grid = T_grid * np.exp(-1j * best_R * L * ws_g[:, None] * cos_g[None, :])
        P_grid = np.abs(T_grid) ** 2
        eps_mid, lip_eps, lip_eta = grid_lipschitz_margins(G_grid, P_grid)

        assert max_unit_err < 1e-7 and max_recip_err < 1e-7
        assert best_eps < math.sqrt(best_eta) / 2.0
        assert (eps_mid + lip_eps) < math.sqrt(best_eta - lip_eta) / 2.0
        ex_ach = theorem1_excess(b_op, best_R, NA_op, 2.0, 1.0, L_lam, W_lam, best_eta, best_eps)
        assert ex_ach <= 0.0
        b_max_2d = bw_theorem1(best_R, NA_op, 2.0, 1.0, L_lam, W_lam, best_eta, best_eps)
        b_max_inf = bw_theorem1(best_R, NA_op, 2.0, 1.0, math.inf, W_lam, 1.0, 0.0)
        if b_max_2d is not None:
            assert b_op < b_max_2d
        row = {
            "name": cfg["name"], "description": cfg["desc"],
            "n_layers": len(layers), "n_cav": cfg["n_cav"],
            "k_end": cfg["k_end"], "k_mid": cfg["k_mid"],
            "n_min": 1.0, "n_max": 2.0,
            "W_over_lamc": float(W_lam), "L_over_lamc": float(L_lam),
            "w_op_over_2pi": float(w_op / wc),
            "R": best_R, "NA": float(NA_op), "b_achieved": float(b_op),
            "eta_achieved": float(best_eta), "eps_achieved": float(best_eps),
            "eps_explicit_midpoint": eps_mid,
            "lipschitz_margin_eta": lip_eta, "lipschitz_margin_eps": lip_eps,
            "sqrt_eta_over_2": float(math.sqrt(best_eta) / 2.0),
            "max_unitarity_err": max_unit_err, "reciprocity_err": max_recip_err,
            "rcwa_convergence": conv,
            "full_stack_p2_fem_check": p2_check,
            "diff_vs_1d_y_average": diff_vs_1d_avg,
            "theorem1_excess_at_b_achieved": float(ex_ach),
            "theorem1_b_max_2d": b_max_2d,
            "theorem1_b_max_thick_limit": b_max_inf,
            "grid": [nw, ns], "M_fourier": 8,
        }
        print(f"  {row['name']}: {row['n_layers']} layers, W={W_lam:.3f} lam_c, L={L_lam:.3f} lam_c, "
              f"R={best_R:.2f}, NA={NA_op:.5f}, b={b_op:.3e}, eta={best_eta:.5f} (lip {lip_eta:.2e}), "
              f"eps={best_eps:.5f} (mid {eps_mid:.5f}, lip {lip_eps:.2e}), M8v12={conv['M8_vs_M12']:.2e} "
              f"| b_max(2D)={b_max_2d}")
        out.append(row)
    return out


def main():
    print("=== Exhibited Passive Lossless Dielectric Spaceplates (eps_r in [1, 4]) ===")
    d1 = check_1d_devices()
    d2 = check_2d_devices()
    for row in d2:
        if row["full_stack_p2_fem_check"] is not None:
            errs = [r["t_RL_err"] for r in row["full_stack_p2_fem_check"]]
            print(f"  Full {row['n_layers']}-layer {row['name']} P2-FEM vs RCWA: "
                  f"|dt| = {errs[0]:.3e} -> {errs[1]:.3e} -> {errs[2]:.3e} (O(h^4))")
    data = {"devices_1d": d1, "devices_2d": d2}
    with (OUTPUT / "exhibited_devices.json").open("w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Saved exhibited_devices.json")


if __name__ == "__main__":
    main()
