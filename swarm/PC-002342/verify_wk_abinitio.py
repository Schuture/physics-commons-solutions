#!/usr/bin/env python3
"""
Exact coordinate-space complex-scaled ODE evaluation of the Wichmann-Kroll
vacuum polarization potential (Eq. (11) of Zaytsev et al., PRD 114, 056006, 2026;
arXiv:2409.08121v2; Soff & Mohr, PRA 38, 5066, 1988; Persson et al., PRA 48, 2772, 1993).

Benchmarks at subcritical Z=92 (U91+ 1s1/2) and Z=170 (R_rms=7.60 fm), then evaluates
ab initio complex-scaled supercritical Delta E_WK^(ch) and Delta E_WK^(neut) for Model A
at Z=175 (theta=0.30, 0.40, |kappa|<=3) and Z=172 (theta=0.35, |kappa|=1).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 verify_wk_abinitio.py
"""
import json
import math
import os
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erf, ive, kve

import compute_pc002342 as mod

ALPHA = mod.ALPHA
LAMBDA_C_FM = mod.LAMBDA_C_FM
M_E_KEV = mod.M_E_KEV


def V_gauss_c(z, Z, R_rms):
    ag = math.sqrt(1.5) / R_rms
    az = ag * z
    out = -ALPHA * Z / z
    if np.ndim(z) == 0:
        return -ALPHA * Z / z * erf(az) if abs(az) <= 12.0 else out
    m = np.abs(az) <= 12.0
    out[m] = -ALPHA * Z / z[m] * erf(az[m])
    return out


def free_scaled(kap, w, z):
    """Exact exponentially scaled free radial Dirac solutions:
       (G0r, F0r) = e^{-cz} phi0_reg,  (G0i, F0i) = e^{+cz} phi0_irr,
       with constant Wronskian W0 = G0r*F0i - F0r*G0i = -c/(1+w)."""
    c = np.sqrt(1.0 - w * w + 0j)
    if (c * z[-1]).real < 0:
        c = -c
    x = c * z
    lG = kap if kap > 0 else -kap - 1
    lF = kap - 1 if kap > 0 else -kap
    ph = np.exp(-1j * x.imag)
    xi_G = np.sqrt(0.5 * math.pi * x) * ive(lG + 0.5, x) * ph
    xi_F = np.sqrt(0.5 * math.pi * x) * ive(lF + 0.5, x) * ph
    xk_G = np.sqrt(2.0 * x / math.pi) * kve(lG + 0.5, x)
    xk_F = np.sqrt(2.0 * x / math.pi) * kve(lF + 0.5, x)
    fac = c / (1.0 + w)
    return c, xi_G, fac * xi_F, xk_G, -fac * xk_F, -fac


def build_panel_ops(n_gl=10):
    gx, gw = np.polynomial.legendre.leggauss(n_gl)
    V = np.polynomial.legendre.legvander(gx, n_gl - 1)
    Vinv = np.linalg.inv(V)
    Ve = np.polynomial.legendre.legvander(gx, n_gl)
    IP = np.zeros((n_gl, n_gl))
    IP[:, 0] = gx + 1.0
    for k in range(1, n_gl):
        IP[:, k] = (Ve[:, k + 1] - Ve[:, k - 1]) / (2 * k + 1)
    S_lo = IP @ Vinv
    S_hi = gw[None, :] - S_lo
    eval_R = np.polynomial.legendre.legvander(np.array([1.0]), n_gl - 1)[0] @ Vinv
    eval_L = np.polynomial.legendre.legvander(np.array([-1.0]), n_gl - 1)[0] @ Vinv
    P_all_lo = np.polynomial.legendre.legvander(np.append(gx, 1.0), n_gl - 1)
    P_all_hi = np.polynomial.legendre.legvander(np.append(-gx, 1.0), n_gl - 1)
    signs = np.array([1.0 if (k % 2 == 0) else -1.0 for k in range(n_gl)])
    lx, lw = np.polynomial.laguerre.laggauss(12)
    return gx, gw, Vinv, S_lo, S_hi, eval_L, eval_R, P_all_lo, P_all_hi, signs, lx, lw


def panel_exp_integrals(edges, n_gl, ops, f_lo, f_hi, alpha_decay, cur_hi_init=0.0j):
    """Exact overflow-free spectral-panel integrals:
       I_lo(r) = int_{r_min}^r e^{-alpha*(r-x)} f_lo(x) dx,
       I_hi(r) = e^{-alpha*(r_max-r)} cur_hi_init + int_r^{r_max} e^{-alpha*(x-r)} f_hi(x) dx."""
    gx, gw, Vinv, S_lo, S_hi, eval_L, eval_R, P_all_lo, P_all_hi, signs, _, _ = ops
    npn = len(edges) - 1
    half = 0.5 * (edges[1:] - edges[:-1])
    I_n = np.eye(n_gl, dtype=complex)
    s_lo_p1 = np.append(gx, 1.0) + 1.0
    s_hi_p1 = np.append(-gx, 1.0) + 1.0

    I_lo = np.zeros((npn, n_gl), dtype=complex)
    fl = f_lo.reshape(npn, n_gl)
    cur = 0.0j
    for p in range(npn):
        h = half[p]
        ah = alpha_decay * h
        x_from_a = h * (gx + 1.0)
        if abs(ah) <= 2.5:
            y_p = np.linalg.solve(I_n + ah * S_lo, h * (S_lo @ fl[p]))
            I_lo[p] = cur * np.exp(-alpha_decay * x_from_a) + y_p
            cur = cur * np.exp(-2.0 * ah) + np.dot(eval_R, y_p)
        else:
            c_leg = Vinv @ fl[p]
            e_fac = np.exp(-ah * s_lo_p1)
            Q = np.zeros((n_gl + 1, n_gl), dtype=complex)
            Q_dsum = np.zeros((n_gl + 1, n_gl), dtype=complex)
            for k in range(n_gl):
                if k == 1:
                    Q_dsum[:, 1] = Q[:, 0]
                elif k >= 2:
                    Q_dsum[:, k] = (2 * k - 1) * Q[:, k - 1] + Q_dsum[:, k - 2]
                Q[:, k] = (P_all_lo[:, k] - e_fac * signs[k] - Q_dsum[:, k]) / ah
            y_all = h * (Q @ c_leg)
            I_lo[p] = cur * np.exp(-alpha_decay * x_from_a) + y_all[:-1]
            cur = cur * np.exp(-2.0 * ah) + y_all[-1]

    I_hi = np.zeros((npn, n_gl), dtype=complex)
    fh = f_hi.reshape(npn, n_gl)
    cur = cur_hi_init
    for p in range(npn - 1, -1, -1):
        h = half[p]
        ah = alpha_decay * h
        x_from_b = h * (1.0 - gx)
        if abs(ah) <= 2.5:
            y_p = np.linalg.solve(I_n + ah * S_hi, h * (S_hi @ fh[p]))
            I_hi[p] = cur * np.exp(-alpha_decay * x_from_b) + y_p
            cur = cur * np.exp(-2.0 * ah) + np.dot(eval_L, y_p)
        else:
            c_leg = Vinv @ fh[p]
            e_fac = np.exp(-ah * s_hi_p1)
            Q = np.zeros((n_gl + 1, n_gl), dtype=complex)
            Q_dsum = np.zeros((n_gl + 1, n_gl), dtype=complex)
            for k in range(n_gl):
                if k == 1:
                    Q_dsum[:, 1] = Q[:, 0]
                elif k >= 2:
                    Q_dsum[:, k] = (2 * k - 1) * Q[:, k - 1] + Q_dsum[:, k - 2]
                Q[:, k] = (P_all_hi[:, k] - e_fac * signs[k] - Q_dsum[:, k]) / ah
            y_all = h * (Q @ (c_leg * signs))
            I_hi[p] = cur * np.exp(-alpha_decay * x_from_b) + y_all[:-1]
            cur = cur * np.exp(-2.0 * ah) + y_all[-1]

    return I_lo.ravel(), I_hi.ravel()


def eval_tr_wk_cs(kap, w, Z, R_rms, edges, n_gl, ops, theta):
    """Exact complex-scaled Tr[G_kap(w; z,z) - G0_kap(w; z,z) - G1_kap(w; z,z)] along z = r e^{i theta}."""
    eith = np.exp(1j * theta)
    gx = ops[0]
    lx, lw = ops[10], ops[11]
    c = np.sqrt(1.0 - w * w + 0j)
    if (c * eith).real < 0:
        c = -c
    if abs(c) > 25.0:
        r_need = min(edges[-1], max(0.06 if abs(c) > 1000.0 else 0.30, 30.0 / abs(c)))
    else:
        r_need = edges[-1]
    p_end = max(10, min(len(edges) - 1, int(np.searchsorted(edges, r_need))))
    edges_use = edges[:p_end + 1]
    r_use = np.concatenate([0.5 * (b - a) * gx + 0.5 * (a + b) for a, b in zip(edges_use[:-1], edges_use[1:])])
    z_use = r_use * eith
    c, G0r, F0r, G0i, F0i, W0 = free_scaled(kap, w, z_use)

    ag = math.sqrt(1.5) / R_rms
    V0 = -ALPHA * Z * (2.0 / math.sqrt(math.pi)) * ag
    z0 = z_use[0]
    w0 = w - V0
    L = abs(kap)
    if kap < 0:
        Gr0, Fr0 = 1.0 + 0j, (1.0 - w0) / (2 * L + 1) * z0
    else:
        Fr0, Gr0 = 1.0 + 0j, (1.0 + w0) / (2 * L + 1) * z0

    def rhs_reg(r, y):
        z = r * eith
        az = ag * z
        V = -ALPHA * Z / z * erf(az) if abs(az) <= 12.0 else -ALPHA * Z / z
        return [eith * ((-kap / z - c) * y[0] + (1.0 + w - V) * y[1]),
                eith * ((1.0 - w + V) * y[0] + (kap / z - c) * y[1])]

    sol_r = solve_ivp(rhs_reg, (r_use[0], r_use[-1]), [Gr0, Fr0], t_eval=r_use,
                      method="DOP853", rtol=1e-10, atol=1e-13)
    Gr, Fr = sol_r.y[0], sol_r.y[1]

    rM = edges_use[-1]
    zM = rM * eith
    aZ = ALPHA * Z
    nu = aZ * w / c
    gk, fk = 1.0 + 0j, -c / (1.0 + w)
    GiM, FiM = gk, fk
    zpow = 1.0 + 0j
    for k in range(16):
        R1 = (nu - k + kap) * gk - aZ * fk
        M = np.array([[c, 1.0 + w],
                      [c * (nu - k - 1 + kap) - (1.0 + w) * aZ,
                       -c * aZ - (1.0 + w) * (nu - k - 1 - kap)]], dtype=complex)
        sk = np.linalg.solve(M, np.array([R1, 0.0j]))
        gk, fk = sk[0], sk[1]
        zpow /= zM
        tg, tf = gk * zpow, fk * zpow
        GiM += tg
        FiM += tf
        if abs(tg) + abs(tf) < 1e-14 * (abs(GiM) + abs(FiM)):
            break

    def rhs_irr(r, y):
        z = r * eith
        az = ag * z
        V = -ALPHA * Z / z * erf(az) if abs(az) <= 12.0 else -ALPHA * Z / z
        return [eith * ((-kap / z + c) * y[0] + (1.0 + w - V) * y[1]),
                eith * ((1.0 - w + V) * y[0] + (kap / z + c) * y[1])]

    sol_i = solve_ivp(rhs_irr, (rM, r_use[0]), [GiM, FiM], t_eval=r_use[::-1],
                      method="DOP853", rtol=1e-10, atol=1e-13)
    Gi, Fi = sol_i.y[0][::-1], sol_i.y[1][::-1]
    Wm = np.mean(Gr * Fi - Fr * Gi)

    a_dec = 2.0 * c * eith
    a_r = a_dec.real
    x_tail = rM + lx / a_r
    z_tail = x_tail * eith
    _, _, _, G0i_t, F0i_t, _ = free_scaled(kap, w, z_tail)
    V_tail = V_gauss_c(z_tail, Z, R_rms)
    tail_phase = np.exp(-1j * (a_dec.imag / a_r) * lx)
    cur_hi = np.sum(lw * tail_phase * V_tail * (G0i_t ** 2 + F0i_t ** 2)) * (eith / a_r)

    V_use = V_gauss_c(z_use, Z, R_rms)
    dot0_r = G0r * G0r + F0r * F0r
    dot0_i = G0i * G0i + F0i * F0i
    I0_lo, I0_hi = panel_exp_integrals(
        edges_use, n_gl, ops, eith * V_use * dot0_r, eith * V_use * dot0_i, a_dec, cur_hi_init=cur_hi
    )
    tr_diff = (Gr * Gi + Fr * Fi) / Wm - (G0r * G0i + F0r * F0i) / W0
    tr_1 = (dot0_i / (W0 * W0)) * I0_lo + (dot0_r / (W0 * W0)) * I0_hi

    out = np.zeros((len(edges) - 1) * n_gl, dtype=complex)
    out[:len(r_use)] = tr_diff - tr_1
    return out


def make_y_grid():
    ys, dys = [], []
    x, w = np.polynomial.legendre.leggauss(10)
    ys.append(1.0 * (x + 1.0))
    dys.append(1.0 * w)
    for a, b, n in [(2.0, 16.0, 8), (16.0, 150.0, 8), (150.0, 1500.0, 6), (1500.0, 12000.0, 4)]:
        x, w = np.polynomial.legendre.leggauss(n)
        la, lb = math.log(a), math.log(b)
        yv = np.exp(0.5 * (lb - la) * x + 0.5 * (lb + la))
        ys.append(yv)
        dys.append(yv * 0.5 * (lb - la) * w)
    return np.concatenate(ys), np.concatenate(dys)


def get_cs_wf_on_rq(r_q, w_q, Z, R_rms, kap, E_val, theta, bound=False):
    eith = np.exp(1j * theta)
    ag = math.sqrt(1.5) / R_rms
    V0 = -ALPHA * Z * (2.0 / math.sqrt(math.pi)) * ag
    z0 = r_q[0] * eith
    w0 = E_val - V0
    L = abs(kap)
    y0 = [1.0 + 0j, (1.0 - w0) / (2 * L + 1) * z0] if kap < 0 else [(1.0 + w0) / (2 * L + 1) * z0, 1.0 + 0j]

    def rhs(r, y):
        z = r * eith
        az = ag * z
        V = -ALPHA * Z / z * erf(az) if abs(az) <= 12.0 else -ALPHA * Z / z
        return [eith * ((-kap / z) * y[0] + (1.0 + E_val - V) * y[1]),
                eith * ((1.0 - E_val + V) * y[0] + (kap / z) * y[1])]

    r_m = 0.25
    m_lo = r_q <= r_m
    m_hi = r_q > r_m
    s_lo = solve_ivp(rhs, (r_q[0], r_m), y0, t_eval=np.append(r_q[m_lo], r_m), method="DOP853", rtol=1e-12, atol=1e-15)
    Gm_lo, Fm_lo = s_lo.y[0, -1], s_lo.y[1, -1]
    G_end, F_end = mod.exact_coulomb_out_cs(r_q[-1] * eith, E_val, Z, kap, bound=bound)
    s_hi = solve_ivp(rhs, (r_q[-1], r_m), [G_end, F_end], t_eval=np.append(r_q[m_hi][::-1], r_m),
                     method="DOP853", rtol=1e-12, atol=1e-15)
    Gm_hi, Fm_hi = s_hi.y[0, -1], s_hi.y[1, -1]
    scale = Gm_lo / Gm_hi
    w_err = abs(Gm_lo * Fm_hi - Fm_lo * Gm_hi) / (abs(Gm_lo * Fm_hi) + abs(Fm_lo * Gm_hi))
    G = np.concatenate([s_lo.y[0, :-1], s_hi.y[0, :-1][::-1] * scale])
    F = np.concatenate([s_lo.y[1, :-1], s_hi.y[1, :-1][::-1] * scale])
    norm = np.sqrt(eith * np.sum(w_q * (G ** 2 + F ** 2)))
    return G / norm, F / norm, float(w_err)


def run_subcritical(Z, R_fm, E1s_guess, E2p_guess=None, kmax=4):
    R_rms = R_fm / LAMBDA_C_FM
    edges = np.concatenate([[1e-5], np.geomspace(1e-5, 0.05, 10)[1:],
                            np.geomspace(0.05, 1.0, 12)[1:], np.geomspace(1.0, 16.0, 12)[1:]])
    n_gl = 10
    ops = build_panel_ops(n_gl)
    gx, gw = ops[0], ops[1]
    r_q = np.concatenate([0.5 * (b - a) * gx + 0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])])
    w_q = np.concatenate([0.5 * (b - a) * gw for a, b in zip(edges[:-1], edges[1:])])
    m15 = r_q <= 15.0
    E1s, G1, F1 = mod.get_core_or_bound(Z, -1, E1s_guess, R_rms, r_q[m15], bound=True)
    rho_1s = np.zeros_like(r_q)
    rho_1s[m15] = G1 ** 2 + F1 ** 2
    rho_2p = np.zeros_like(r_q)
    E2p = None
    if E2p_guess is not None:
        E2p, G2, F2 = mod.get_core_or_bound(Z, +1, E2p_guess, R_rms, r_q[m15], bound=True)
        rho_2p[m15] = G2 ** 2 + F2 ** 2

    y_a, dy_a = make_y_grid()
    shells = []
    tot = 0.0
    for lk in range(1, kmax + 1):
        rho_lk = np.zeros_like(r_q)
        for yv, dyv in zip(y_a, dy_a):
            w = 1j * yv
            tr_p = eval_tr_wk_cs(-lk, w, Z, R_rms, edges, n_gl, ops, 0.0) + eval_tr_wk_cs(+lk, w, Z, R_rms, edges, n_gl, ops, 0.0)
            rho_lk += (dyv / math.pi) * (2 * lk) * tr_p.real
        if lk == 1:
            if E1s < 0:
                rho_lk -= 2.0 * rho_1s
            if E2p is not None and E2p < 0:
                rho_lk -= 2.0 * rho_2p
        Q = float(np.sum(w_q * rho_lk))
        _, Ihi_rho = panel_exp_integrals(edges, n_gl, ops, np.zeros_like(rho_lk), rho_lk, 0.0j)
        _, Ihi_rhor = panel_exp_integrals(edges, n_gl, ops, np.zeros_like(rho_lk), rho_lk / r_q, 0.0j)
        V_wk_sub = (ALPHA * (Ihi_rhor - Ihi_rho / r_q)).real
        val = float(np.sum(w_q * rho_1s * V_wk_sub))
        tot += val
        shells.append({"abs_kappa": lk, "dE_mc2": val, "dE_eV": val * M_E_KEV * 1e3, "Q_int": Q})
        print(f"  Z={Z:.0f} |k|={lk}: dE={val:+.6e} mc^2 ({val*M_E_KEV*1e3:+.3f} eV), Q={Q:+.2e}", flush=True)
    F_wk = tot / ((ALPHA / math.pi) * (ALPHA * Z) ** 4)
    print(f"  Z={Z:.0f} TOTAL |k|<={kmax}: dE={tot:+.6e} mc^2 ({tot*M_E_KEV*1e3:+.3f} eV, F_WK={F_wk:.4f})", flush=True)
    return {"Z": Z, "R_rms_fm": R_fm, "E1s": E1s, "E2p": E2p, "shells": shells,
            "total_mc2": tot, "total_eV": tot * M_E_KEV * 1e3, "F_WK": F_wk}


def run_supercritical(Z, theta, E1s_guess, E2p_guess, kmax=3):
    t0 = time.time()
    R_rms = mod.MODELS["A_zaytsev"](Z)
    eith = np.exp(1j * theta)
    edges = np.concatenate([[1e-5], np.geomspace(1e-5, 0.05, 10)[1:],
                            np.geomspace(0.05, 1.0, 12)[1:], np.geomspace(1.0, 16.0, 12)[1:]])
    n_gl = 10
    ops = build_panel_ops(n_gl)
    gx, gw = ops[0], ops[1]
    r_q = np.concatenate([0.5 * (b - a) * gx + 0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])])
    w_q = np.concatenate([0.5 * (b - a) * gw for a, b in zip(edges[:-1], edges[1:])])

    E1s = mod.find_res(Z, -1, R_rms, E1s_guess)
    rb = np.geomspace(1e-5, 15.0, 2000)
    E2p_r, _, _ = mod.get_core_or_bound(Z, +1, E2p_guess, R_rms, rb, bound=True)
    G1s, F1s, w1 = get_cs_wf_on_rq(r_q, w_q, Z, R_rms, -1, E1s, theta, bound=False)
    G2p, F2p, w2 = get_cs_wf_on_rq(r_q, w_q, Z, R_rms, +1, complex(E2p_r, 0.0), theta, bound=True)
    rho_1s = G1s ** 2 + F1s ** 2
    rho_2p = G2p ** 2 + F2p ** 2

    Il1, Ih1 = panel_exp_integrals(edges, n_gl, ops, rho_1s, rho_1s / r_q, 0.0j)
    V_1s = ALPHA * (Il1 / r_q + Ih1)
    aIC = eith * np.sum(w_q * rho_1s * V_1s)
    print(f"\nSupercritical Z={Z:.0f} (theta={theta:.2f}): E1s={E1s.real:.6f}{E1s.imag:+.4e}j, E2p={E2p_r:.5f}, "
          f"aIC={aIC.real:+.6f}{aIC.imag:+.4e}j, w_err=({w1:.1e},{w2:.1e})", flush=True)

    y_a, dy_a = make_y_grid()
    shells = []
    tot_ch = 0j
    tot_neut = 0j
    for lk in range(1, kmax + 1):
        rho_lk = np.zeros_like(r_q, dtype=complex)
        for yv, dyv in zip(y_a, dy_a):
            tr_sum = (eval_tr_wk_cs(-lk, +1j * yv, Z, R_rms, edges, n_gl, ops, theta)
                      + eval_tr_wk_cs(+lk, +1j * yv, Z, R_rms, edges, n_gl, ops, theta)
                      + eval_tr_wk_cs(-lk, -1j * yv, Z, R_rms, edges, n_gl, ops, theta)
                      + eval_tr_wk_cs(+lk, -1j * yv, Z, R_rms, edges, n_gl, ops, theta))
            rho_lk += (dyv / (2.0 * math.pi)) * (2 * lk) * tr_sum
        rho_ch = rho_lk - (2.0 * rho_2p if lk == 1 else 0.0)
        rho_neut = rho_ch - (2.0 * rho_1s if lk == 1 else 0.0)
        Q_ch = eith * np.sum(w_q * rho_ch)
        Q_neut = eith * np.sum(w_q * rho_neut)

        _, Ihi_rho = panel_exp_integrals(edges, n_gl, ops, np.zeros_like(rho_neut), rho_neut, 0.0j)
        _, Ihi_rhor = panel_exp_integrals(edges, n_gl, ops, np.zeros_like(rho_neut), rho_neut / r_q, 0.0j)
        V_wk_neut_sub = ALPHA * (Ihi_rhor - Ihi_rho / r_q)
        dE_neut = eith * np.sum(w_q * rho_1s * V_wk_neut_sub)
        dE_neut_naive = eith * np.sum(w_q * V_1s * rho_neut)
        dE_ch = dE_neut + (2.0 * aIC if lk == 1 else 0.0j)
        tot_neut += dE_neut
        tot_ch += dE_ch
        shells.append({
            "abs_kappa": lk,
            "Q_ch_Re": float(Q_ch.real), "Q_ch_Im": float(Q_ch.imag),
            "Q_neut_Re": float(Q_neut.real), "Q_neut_Im": float(Q_neut.imag),
            "dE_neut_Re": float(dE_neut.real), "dE_neut_Im": float(dE_neut.imag),
            "dE_neut_naive_Re": float(dE_neut_naive.real), "dE_neut_naive_Im": float(dE_neut_naive.imag),
            "dE_ch_Re": float(dE_ch.real), "dE_ch_Im": float(dE_ch.imag),
        })
        print(f"  |k|={lk}: Q_ch={Q_ch.real:+.5f}{Q_ch.imag:+.1e}j, Q_neut={Q_neut.real:+.1e}{Q_neut.imag:+.1e}j | "
              f"dE_neut={dE_neut.real:+.6f}{dE_neut.imag:+.4e}j (naive={dE_neut_naive.real:+.6f}{dE_neut_naive.imag:+.4e}j)", flush=True)

    R_wk_neut = float(tot_neut.imag / (ALPHA * E1s.imag))
    print(f"  TOTAL |k|<={kmax} ({time.time()-t0:.1f}s): "
          f"dE_WK^(ch)={tot_ch.real:+.6f}{tot_ch.imag:+.5e}j ({tot_ch.imag/E1s.imag:+.1%}), "
          f"dE_WK^(neut)={tot_neut.real:+.6f}{tot_neut.imag:+.5e}j ({tot_neut.imag/E1s.imag:+.1%}, R_WK={R_wk_neut:+.2f})",
          flush=True)
    return {
        "Z": Z, "theta": theta, "E1s_Re": float(E1s.real), "E1s_Im": float(E1s.imag),
        "E2p_Re": float(E2p_r), "aIC_Re": float(aIC.real), "aIC_Im": float(aIC.imag),
        "w_err_1s": w1, "w_err_2p": w2, "kmax": kmax, "shells": shells,
        "dE_ch_Re": float(tot_ch.real), "dE_ch_Im": float(tot_ch.imag),
        "dE_ch_rel_ImED": float(tot_ch.imag / E1s.imag),
        "dE_neut_Re": float(tot_neut.real), "dE_neut_Im": float(tot_neut.imag),
        "dE_neut_rel_ImED": float(tot_neut.imag / E1s.imag),
        "R_WK_neut": R_wk_neut,
    }


def main():
    t0 = time.time()
    out = {}
    print("=== 1. Subcritical Wichmann-Kroll benchmarks (Eq. (11) coordinate-space ODE) ===")
    out["bench_Z92"] = run_subcritical(92.0, 5.857, 0.7415, kmax=4)
    out["bench_Z170"] = run_subcritical(170.0, 7.60, -0.972, E2p_guess=-0.092, kmax=3)

    print("\n=== 2. Supercritical complex-scaled ab initio Wichmann-Kroll (Model A) ===")
    out["supercrit_Z175_th030"] = run_supercritical(175.0, 0.30, -1.3743 + 4.14e-4j, -0.466, kmax=3)
    out["supercrit_Z175_th040"] = run_supercritical(175.0, 0.40, -1.3743 + 4.14e-4j, -0.466, kmax=3)
    out["supercrit_Z172_th035"] = run_supercritical(172.0, 0.35, -1.1672 + 7.97e-6j, -0.254, kmax=1)

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "wk_abinitio.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
