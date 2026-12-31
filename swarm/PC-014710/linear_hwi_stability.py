#!/usr/bin/env python3
"""
Exp 5c: Exact hot-plasma Vlasov-Maxwell local linear oblique-whistler stability
audit of uniform-field vs bounce-averaged mirrored electron distributions f_e(y, xi; s).

Solves the full 3x3 magnetized Maxwellian-electron + warm-unmagnetized-ion dispersion
relation (Stix 1992 Eq. 10-57) for the real whistler frequency omega_r(k_||, theta),
polarization eigenvector e, and wave-energy derivative d(e^* D^H e)/domega, then
evaluates the exact weak-growth linear growth rate gamma(k_||, theta; b_loc) on the
numerical distributions f_e = f_M [1 + h_phys(y, xi_0(xi, b))] from ce_operator_solver.py
using piecewise Gauss-Legendre quadrature split at the exact trapped-passing boundary
|xi| = sqrt(1 - b/R).

Produces data/exp5c_linear_hwi.json.
"""
from __future__ import annotations
import json, os, time
import numpy as np
from scipy.special import wofz, ive, jv
from scipy.optimize import brentq, root

import ce_operator_solver as cos
from ce_operator_solver import OperatorConfig, solve_ce_2d, mirror_geometry_stats

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


# ---------------------------------------------------------------------------
# 1. Exact 3x3 hot-plasma Vlasov-Maxwell dielectric tensor (Stix Eq. 10-57)
# ---------------------------------------------------------------------------

def Z_func(zeta):
    return 1j * np.sqrt(np.pi) * wofz(zeta)


def hot_maxwellian_chi_e(kpar: float, kperp: float, omega: float, m_max: int = 8) -> np.ndarray:
    """(omega / omega_pe)^2 * chi_e in units Omega_e = 1, v_the = 1 (rho_e = 1)."""
    lam = 0.5 * kperp**2
    M = np.zeros((3, 3), dtype=np.complex128)
    for m in range(-m_max, m_max + 1):
        zeta = (omega - m) / kpar
        Zm = Z_func(zeta)
        Zp = -2.0 * (1.0 + zeta * Zm)
        am = abs(m)
        Lm = ive(am, lam)
        Lmp = 0.5 * (ive(abs(m - 1), lam) + ive(abs(m + 1), lam)) - Lm
        if lam < 1e-12:
            m2_over_lam = 0.5 if am == 1 else 0.0
            m_over_kperp_Lm = 0.0
            sq_lam_half_Lmp = 0.0
        else:
            m2_over_lam = (m * m / lam) * Lm
            m_over_kperp_Lm = (m / np.sqrt(2.0 * lam)) * Lm
            sq_lam_half_Lmp = np.sqrt(0.5 * lam) * Lmp
        M[0, 0] += m2_over_lam * Zm
        M[1, 1] += (m2_over_lam - 2.0 * lam * Lmp) * Zm
        M[0, 1] += (-1j * m * Lmp) * Zm
        M[1, 0] += (+1j * m * Lmp) * Zm
        M[0, 2] += m_over_kperp_Lm * (-Zp)
        M[2, 0] += m_over_kperp_Lm * (-Zp)
        M[1, 2] += (+1j * sq_lam_half_Lmp) * (-Zp)
        M[2, 1] += (-1j * sq_lam_half_Lmp) * (-Zp)
        M[2, 2] += Lm * (-zeta * Zp)
    return (omega / kpar) * M


def hot_maxwellian_chi_i(kpar: float, kperp: float, omega: float, mi_me: float = 1836.0, Ti_Te: float = 1.0) -> np.ndarray:
    """Unmagnetized warm Maxwellian ion contribution (omega/omega_pe)^2 * chi_i."""
    k = np.hypot(kpar, kperp)
    vthi = np.sqrt(Ti_Te / mi_me)
    zeta_i = omega / (k * vthi)
    Zip = -2.0 * (1.0 + zeta_i * Z_func(zeta_i))
    kh = np.array([kperp / k, 0.0, kpar / k])
    return (omega**2 / (k**2 * Ti_Te)) * (-Zip) * np.outer(kh, kh)


def dispersion_matrix(kpar: float, kperp: float, omega: float, beta_loc: float,
                      include_ions: bool = True, m_max: int = 8) -> np.ndarray:
    k2 = kpar**2 + kperp**2
    D = np.array([
        [-kpar**2 / beta_loc, 0.0, kperp * kpar / beta_loc],
        [0.0, -k2 / beta_loc, 0.0],
        [kperp * kpar / beta_loc, 0.0, -kperp**2 / beta_loc],
    ], dtype=np.complex128)
    D += hot_maxwellian_chi_e(kpar, kperp, omega, m_max=m_max)
    if include_ions:
        D += hot_maxwellian_chi_i(kpar, kperp, omega)
    return D


def find_whistler_mode(kpar: float, kperp: float, beta_loc: float,
                       include_ions: bool = True, m_max: int = 8):
    """Find the real-frequency whistler root of det(D^H(k, wr)) / wr^2 = 0."""
    k = np.hypot(kpar, kperp)
    w_cold = k * kpar / beta_loc / (1.0 + k**2 / beta_loc)

    def f_herm(w):
        D = dispersion_matrix(kpar, kperp, w, beta_loc, include_ions, m_max)
        DH = 0.5 * (D + D.conj().T)
        return float(np.real(np.linalg.det(DH))) / (w**2)

    ws = np.geomspace(max(1e-6, 0.05 * w_cold), min(0.85, 5.0 * w_cold), 40)
    vals = [f_herm(w) for w in ws]
    wr = None
    best_dist = np.inf
    for i in range(len(ws) - 1):
        if vals[i] * vals[i + 1] <= 0.0:
            rc = brentq(f_herm, ws[i], ws[i + 1], rtol=1e-10)
            dist = abs(np.log(rc / w_cold))
            if dist < best_dist:
                best_dist = dist
                wr = rc
    if wr is None:
        return None

    D_r = dispersion_matrix(kpar, kperp, wr, beta_loc, include_ions, m_max)
    D_H = 0.5 * (D_r + D_r.conj().T)
    D_A = (D_r - D_r.conj().T) / (2j)
    evals, evecs = np.linalg.eigh(D_H)
    idx = int(np.argmin(np.abs(evals)))
    if abs(evals[idx]) > 1e-6 * np.max(np.abs(evals)):
        return None
    e = evecs[:, idx]
    e = e / np.linalg.norm(e)

    dw = max(1e-5 * wr, 1e-10)
    Dp = dispersion_matrix(kpar, kperp, wr + dw, beta_loc, include_ions, m_max)
    Dm = dispersion_matrix(kpar, kperp, wr - dw, beta_loc, include_ions, m_max)
    dDH_dw = float(np.real(np.vdot(e, (0.5 * (Dp + Dp.conj().T) - 0.5 * (Dm + Dm.conj().T)) @ e) / (2.0 * dw)))
    if dDH_dw <= 0.0:
        return None

    gamma_stix_tot = float(-np.real(np.vdot(e, D_A @ e)) / dDH_dw)
    De_r = hot_maxwellian_chi_e(kpar, kperp, wr, m_max=m_max)
    De_A = (De_r - De_r.conj().T) / (2j)
    gamma_stix_e = float(-np.real(np.vdot(e, De_A @ e)) / dDH_dw)
    return {
        "kpar": float(kpar), "kperp": float(kperp), "wr": float(wr), "w_cold": float(w_cold),
        "e": e, "dDH_dw": dDH_dw,
        "gamma_stix_tot": gamma_stix_tot,
        "gamma_stix_e": gamma_stix_e,
        "gamma_stix_i": gamma_stix_tot - gamma_stix_e,
    }


def precompute_modes(beta_loc: float, kpars=None, thetas=None, include_ions: bool = True):
    if kpars is None:
        kpars = np.geomspace(0.25, 1.8, 22)
    if thetas is None:
        thetas = np.linspace(0.0, 75.0, 16)
    modes = []
    for kp in kpars:
        for th_deg in thetas:
            kperp = kp * np.tan(np.deg2rad(th_deg))
            m = find_whistler_mode(float(kp), float(kperp), beta_loc, include_ions=include_ions, m_max=8)
            if m is not None:
                m["theta_deg"] = float(th_deg)
                modes.append(m)
    return modes


# ---------------------------------------------------------------------------
# 2. Exact piecewise growth-rate evaluation on bounce-averaged f_e(y, xi; s)
# ---------------------------------------------------------------------------

def prepare_branches(res: dict, field_key: str = "h_tot", part: str = "total") -> dict:
    """Precompute passing branches of h_phys and their exact derivatives."""
    cfg = res["cfg"]
    R = float(cfg["R_mirror"])
    y = res["y"]
    xi0_pass = res["xi"]
    xi_c = float(res["xi_c"])
    vth_over_nu0L = (4.0 * cfg["Z"] / (3.0 * np.sqrt(np.pi))) * cfg["Lambda_c"]
    h_phys = vth_over_nu0L * res[field_key]
    Nh = len(xi0_pass) // 2
    if R > 1.0 + 1e-12:
        xi0_pos = np.concatenate([[xi_c], xi0_pass[Nh:], [1.0]])
        hp = np.hstack([np.zeros((len(y), 1)), h_phys[:, Nh:], h_phys[:, -1:]])
        xi0_neg = np.concatenate([[-1.0], xi0_pass[:Nh], [-xi_c]])
        hn = np.hstack([h_phys[:, :1], h_phys[:, :Nh], np.zeros((len(y), 1))])
    else:
        xi0_pos = np.concatenate([[0.0], xi0_pass[Nh:], [1.0]])
        h0 = 0.5 * (h_phys[:, Nh - 1:Nh] + h_phys[:, Nh:Nh + 1])
        hp = np.hstack([h0, h_phys[:, Nh:], h_phys[:, -1:]])
        xi0_neg = np.concatenate([[-1.0], xi0_pass[:Nh], [0.0]])
        hn = np.hstack([h_phys[:, :1], h_phys[:, :Nh], h0])

    if part == "odd":
        hp_o = 0.5 * (hp - hn[:, ::-1])
        hp, hn = hp_o, -hp_o[:, ::-1]
    elif part == "even":
        hp_e = 0.5 * (hp + hn[:, ::-1])
        hp, hn = hp_e, hp_e[:, ::-1]

    return {
        "y": y, "xi0_pos": xi0_pos, "xi0_neg": xi0_neg,
        "hp": hp, "hn": hn,
        "dhp_dy": np.gradient(hp, y, axis=0),
        "dhp_dx0": np.gradient(hp, xi0_pos, axis=1),
        "dhn_dy": np.gradient(hn, y, axis=0),
        "dhn_dx0": np.gradient(hn, xi0_neg, axis=1),
        "xi_c": xi_c, "R": R,
        "inv_b_avg": float(res["inv_b_avg"]),
        "bq_avg": float(res["beta_q_over_qfs"]),
    }


def _interp2(yg, xg, Z, yq, xq):
    iy = np.clip(np.searchsorted(yg, yq) - 1, 0, len(yg) - 2)
    ix = np.clip(np.searchsorted(xg, xq) - 1, 0, len(xg) - 2)
    ty = np.clip((yq - yg[iy]) / (yg[iy + 1] - yg[iy]), 0.0, 1.0)
    tx = np.clip((xq - xg[ix]) / (xg[ix + 1] - xg[ix]), 0.0, 1.0)
    return ((1.0 - ty) * (1.0 - tx) * Z[iy, ix] + (1.0 - ty) * tx * Z[iy, ix + 1]
            + ty * (1.0 - tx) * Z[iy + 1, ix] + ty * tx * Z[iy + 1, ix + 1])


def eval_local_h_derivs(br: dict, b_loc: float, yy: np.ndarray, xi_loc: np.ndarray):
    R, xi_c, y_g = br["R"], br["xi_c"], br["y"]
    xi_pass = float(np.sqrt(max(0.0, 1.0 - b_loc / R))) if R > 1.0 + 1e-12 else 0.0
    h_v = np.zeros_like(yy)
    dhy = np.zeros_like(yy)
    dhx = np.zeros_like(yy)
    mp = xi_loc > xi_pass + 1e-14
    if np.any(mp):
        xl = xi_loc[mp]
        x0 = np.sqrt(np.maximum(1.0 - (1.0 - xl**2) / b_loc, xi_c**2))
        dx0 = xl / (b_loc * np.maximum(x0, 1e-12))
        h_v[mp] = _interp2(y_g, br["xi0_pos"], br["hp"], yy[mp], x0)
        dhy[mp] = _interp2(y_g, br["xi0_pos"], br["dhp_dy"], yy[mp], x0)
        dhx[mp] = _interp2(y_g, br["xi0_pos"], br["dhp_dx0"], yy[mp], x0) * dx0
    mn = xi_loc < -xi_pass - 1e-14
    if np.any(mn):
        xl = xi_loc[mn]
        x0 = -np.sqrt(np.maximum(1.0 - (1.0 - xl**2) / b_loc, xi_c**2))
        dx0 = np.abs(xl) / (b_loc * np.maximum(np.abs(x0), 1e-12))
        h_v[mn] = _interp2(y_g, br["xi0_neg"], br["hn"], yy[mn], x0)
        dhy[mn] = _interp2(y_g, br["xi0_neg"], br["dhn_dy"], yy[mn], x0)
        dhx[mn] = _interp2(y_g, br["xi0_neg"], br["dhn_dx0"], yy[mn], x0) * dx0
    return h_v, dhy, dhx


_GL_CACHE = {}
def _gl_nodes(n: int):
    if n not in _GL_CACHE:
        _GL_CACHE[n] = np.polynomial.legendre.leggauss(n)
    return _GL_CACHE[n]


def gamma_exact(mode: dict, br: dict, b_loc: float = 1.0,
                m_list=(-2, -1, 0, 1, 2), n_quad: int = 100):
    """Exact gamma / Omega_{e,loc} split into (gamma_tot, gamma_M, gamma_drive, by_m)."""
    kpar, kperp, wr, e_vec, dDH_dw = mode["kpar"], mode["kperp"], mode["wr"], mode["e"], mode["dDH_dw"]
    ex, ey, ez = e_vec
    y_max = float(br["y"][-1])
    R = br["R"]
    xi_pass = float(np.sqrt(max(0.0, 1.0 - b_loc / R))) if R > 1.0 + 1e-12 else 0.0
    tg_h, wg_h = _gl_nodes(n_quad // 2)
    tg_f, wg_f = _gl_nodes(n_quad)

    def seg(m, y_a, y_b, v_res, tg, wg):
        if y_b <= y_a + 1e-12:
            return 0.0, 0.0
        yy = 0.5 * (y_b - y_a) * tg + 0.5 * (y_b + y_a)
        wy = 0.5 * (y_b - y_a) * wg
        xi = np.clip(v_res / np.maximum(yy, 1e-12), -1.0, 1.0)
        v_perp = np.sqrt(np.maximum(yy**2 - v_res**2, 0.0))
        z = kperp * v_perp
        ep = 0.5 * v_perp * ((ex - 1j * ey) * jv(m - 1, z) + (ex + 1j * ey) * jv(m + 1, z)) + ez * v_res * jv(m, z)
        ep2 = np.abs(ep)**2
        fM = np.pi**(-1.5) * np.exp(-yy**2)
        h_v, dhy, dhx = eval_local_h_derivs(br, b_loc, yy, xi)
        br_M = -2.0 * wr * fM
        br_1 = fM * ((wr / np.maximum(yy, 1e-12)) * dhy - 2.0 * wr * h_v
                     + ((kpar * yy - wr * xi) / np.maximum(yy**2, 1e-12)) * dhx)
        pref = -(2.0 * np.pi**2 / kpar)
        return pref * float(np.sum(wy * yy * br_M * ep2)), pref * float(np.sum(wy * yy * br_1 * ep2))

    eM, e1 = 0.0, 0.0
    by_m = {}
    for m in m_list:
        v_res = (wr - m) / kpar
        y_lo = abs(v_res)
        if y_lo >= y_max:
            by_m[m] = 0.0
            continue
        if xi_pass > 1e-12 and y_lo > 1e-12:
            y_sp = y_lo / xi_pass
            if y_lo < y_sp < y_max:
                aM, a1 = seg(m, y_lo, y_sp, v_res, tg_h, wg_h)
                bM, b1 = seg(m, y_sp, y_max, v_res, tg_h, wg_h)
                vM, v1 = aM + bM, a1 + b1
            else:
                vM, v1 = seg(m, y_lo, y_max, v_res, tg_f, wg_f)
        else:
            vM, v1 = seg(m, y_lo, y_max, v_res, tg_f, wg_f)
        eM += vM; e1 += v1
        by_m[m] = -(vM + v1) / dDH_dw
    gam_M = -eM / dDH_dw + mode["gamma_stix_i"]
    gam_1 = -e1 / dDH_dw
    return gam_M + gam_1, gam_M, gam_1, by_m


def full_3x3_DA_split(kpar: float, kperp: float, wr: float, br: dict,
                      b_loc: float = 1.0, m_list=(-2, -1, 0, 1, 2), n_quad: int = 100):
    """Exact full 3x3 anti-Hermitian electron tensor D_bar^A_{ij} split into (DA_M, DA_1)."""
    y_max = float(br["y"][-1])
    R = br["R"]
    xi_pass = float(np.sqrt(max(0.0, 1.0 - b_loc / R))) if R > 1.0 + 1e-12 else 0.0
    tg_h, wg_h = _gl_nodes(n_quad // 2)
    tg_f, wg_f = _gl_nodes(n_quad)
    DA_M = np.zeros((3, 3), dtype=np.complex128)
    DA_1 = np.zeros((3, 3), dtype=np.complex128)

    def seg(m, y_a, y_b, v_res, tg, wg):
        if y_b <= y_a + 1e-12:
            z3 = np.zeros((3, 3), dtype=np.complex128)
            return z3, z3
        yy = 0.5 * (y_b - y_a) * tg + 0.5 * (y_b + y_a)
        wy = 0.5 * (y_b - y_a) * wg
        xi = np.clip(v_res / np.maximum(yy, 1e-12), -1.0, 1.0)
        v_perp = np.sqrt(np.maximum(yy**2 - v_res**2, 0.0))
        z = kperp * v_perp
        Jm1 = jv(m - 1, z); Jp1 = jv(m + 1, z); Jm = jv(m, z)
        P = np.vstack([0.5 * v_perp * (Jm1 + Jp1), -0.5j * v_perp * (Jm1 - Jp1), v_res * Jm])
        fM = np.pi**(-1.5) * np.exp(-yy**2)
        h_v, dhy, dhx = eval_local_h_derivs(br, b_loc, yy, xi)
        br_M = -2.0 * wr * fM
        br_1 = fM * ((wr / np.maximum(yy, 1e-12)) * dhy - 2.0 * wr * h_v
                     + ((kpar * yy - wr * xi) / np.maximum(yy**2, 1e-12)) * dhx)
        pref = -(2.0 * np.pi**2 / kpar) * wy * yy
        return (P.conj() * (pref * br_M)[None, :]) @ P.T, (P.conj() * (pref * br_1)[None, :]) @ P.T

    for m in m_list:
        v_res = (wr - m) / kpar
        y_lo = abs(v_res)
        if y_lo >= y_max:
            continue
        if xi_pass > 1e-12 and y_lo > 1e-12:
            y_sp = y_lo / xi_pass
            if y_lo < y_sp < y_max:
                aM, a1 = seg(m, y_lo, y_sp, v_res, tg_h, wg_h)
                bM, b1 = seg(m, y_sp, y_max, v_res, tg_h, wg_h)
                DA_M += aM + bM; DA_1 += a1 + b1
            else:
                aM, a1 = seg(m, y_lo, y_max, v_res, tg_f, wg_f)
                DA_M += aM; DA_1 += a1
        else:
            aM, a1 = seg(m, y_lo, y_max, v_res, tg_f, wg_f)
            DA_M += aM; DA_1 += a1
    return DA_M, DA_1


def exact_full_3x3_marginal_scale(kpar: float, theta_deg: float, beta_e: float,
                                  br_d: dict, br_a: dict = None, b_loc: float = 1.0):
    """
    Solve exact full 3x3 real-frequency marginality det(D^H(wr) + i D^A_full(wr; s)) = 0
    for (wr, s) with zero weak-growth polarization approximation (exact at gamma = 0).
    """
    kperp = kpar * np.tan(np.deg2rad(theta_deg))
    mode = find_whistler_mode(kpar, kperp, beta_e, include_ions=True, m_max=8)
    if mode is None:
        return None
    _, gM, gd, _ = gamma_exact(mode, br_d, b_loc=b_loc, n_quad=100)
    ga = 0.0
    if br_a is not None:
        _, _, ga, _ = gamma_exact(mode, br_a, b_loc=b_loc, n_quad=100)
    if gd <= 1e-12:
        return None
    s0 = (-gM - ga) / gd
    if s0 <= 0.0 or s0 > 1e3:
        return None

    def res(x):
        wr, s = x[0], x[1]
        if wr <= 1e-6 or wr >= 0.8:
            return [1e6, 1e6]
        Dm = dispersion_matrix(kpar, kperp, wr, beta_e, include_ions=True, m_max=8)
        D_H = 0.5 * (Dm + Dm.conj().T)
        DA_tot = (Dm - Dm.conj().T) / (2j)
        _, DA_d = full_3x3_DA_split(kpar, kperp, wr, br_d, b_loc=b_loc, n_quad=100)
        DA_tot = DA_tot + s * DA_d
        if br_a is not None:
            _, DA_a = full_3x3_DA_split(kpar, kperp, wr, br_a, b_loc=b_loc, n_quad=100)
            DA_tot = DA_tot + DA_a
        dv = np.linalg.det(D_H + 1j * DA_tot) / (wr**2)
        return [dv.real, dv.imag]

    sol = root(res, [mode["wr"], s0], method="hybr", tol=1e-11)
    if (not sol.success) or sol.x[0] <= 0.0 or sol.x[1] <= 0.0:
        return None
    return {"wr_full": float(sol.x[0]), "s_full": float(sol.x[1]),
            "wr_pert": mode["wr"], "s_pert": float(s0)}


def full3x3_complex_gamma(kpar: float, theta_deg: float, beta_loc: float, br: dict, b_loc: float = 1.0):
    """Solve full 3x3 complex det(D^H(w) + i D^A_full(wr)) = 0 (with 1 self-consistent wr update)."""
    kperp = kpar * np.tan(np.deg2rad(theta_deg))
    mode = find_whistler_mode(kpar, kperp, beta_loc, include_ions=True, m_max=8)
    if mode is None:
        return None
    gam_p, _, _, _ = gamma_exact(mode, br, b_loc=b_loc, n_quad=100)
    wr_cur = float(mode["wr"])
    gam_cur = float(gam_p)
    for _ in range(2):
        if wr_cur <= 1e-6 or wr_cur >= 0.8:
            return None
        Dm = dispersion_matrix(kpar, kperp, wr_cur, beta_loc, include_ions=True, m_max=8)
        D_H = 0.5 * (Dm + Dm.conj().T)
        dw = max(1e-5 * wr_cur, 1e-10)
        Dp = dispersion_matrix(kpar, kperp, wr_cur + dw, beta_loc, include_ions=True, m_max=8)
        Dm2 = dispersion_matrix(kpar, kperp, wr_cur - dw, beta_loc, include_ions=True, m_max=8)
        dDH = (0.5 * (Dp + Dp.conj().T) - 0.5 * (Dm2 + Dm2.conj().T)) / (2.0 * dw)
        DA_tot = (Dm - Dm.conj().T) / (2j) + full_3x3_DA_split(kpar, kperp, wr_cur, br, b_loc=b_loc, n_quad=100)[1]

        def f(x):
            w = x[0] + 1j * x[1]
            dv = np.linalg.det(D_H + (w - wr_cur) * dDH + 1j * DA_tot) / (wr_cur**2)
            return [dv.real, dv.imag]

        sol = root(f, [wr_cur, gam_cur], method="hybr", tol=1e-12)
        if not sol.success:
            return None
        wr_cur, gam_cur = float(sol.x[0]), float(sol.x[1])
    return gam_cur, wr_cur, float(gam_p)


def summarize_spectrum(modes, br, b_loc: float = 1.0, kp_min: float = 0.25):
    sub = [m for m in modes if m["kpar"] >= kp_min - 1e-9]
    vals = [(gamma_exact(m, br, b_loc=b_loc, n_quad=100), m) for m in sub]
    def best_in(pred):
        cand = [v for v in vals if pred(v[1])]
        (gt, gM, g1, bm), m = max(cand, key=lambda x: x[0][0])
        return {
            "gamma_over_Om": float(gt), "kpar": m["kpar"], "theta_deg": m["theta_deg"], "wr": m["wr"],
            "m1": float(bm[1]), "m0": float(bm[0]), "m_1": float(bm[-1]),
        }
    return {
        "max_all": best_in(lambda m: True),
        "par_0": best_in(lambda m: m["theta_deg"] < 1.0),
        "obl_40": best_in(lambda m: m["theta_deg"] >= 40.0 - 1e-9),
        "obl_45": best_in(lambda m: m["theta_deg"] >= 45.0 - 1e-9),
        "obl_50": best_in(lambda m: m["theta_deg"] >= 50.0 - 1e-9),
        "obl_55": best_in(lambda m: m["theta_deg"] >= 55.0 - 1e-9),
    }


def main():
    t0 = time.time()
    out = {}
    beta_e = 100.0

    # ------------------------------------------------------------------
    # 1. Exact Stix Maxwellian damping verification (0 deg to 70 deg)
    # ------------------------------------------------------------------
    print("=== Exp 5c-1: Hot-plasma Stix Maxwellian damping verification ===")
    # Use a zero-perturbation dummy branch
    r_dummy = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=32, Ns=1, R_mirror=1.0, beta_e=beta_e, Lambda_c=1e-6), return_fields=True)
    r_dummy["h_tot"] = np.zeros_like(r_dummy["h_tot"])
    br_zero = prepare_branches(r_dummy)
    maxw_rows = []
    for kp, th in [(0.50, 0.0), (0.50, 30.0), (0.50, 55.0), (0.50, 70.0), (0.80, 60.0), (0.30, 60.0)]:
        m = find_whistler_mode(kp, kp * np.tan(np.deg2rad(th)), beta_e, include_ions=True, m_max=8)
        _, gM_tot, _, _ = gamma_exact(m, br_zero, b_loc=1.0, m_list=range(-5, 6), n_quad=140)
        gM_e = gM_tot - m["gamma_stix_i"]
        rel = (gM_e - m["gamma_stix_e"]) / abs(m["gamma_stix_e"])
        De_e = hot_maxwellian_chi_e(kp, kp * np.tan(np.deg2rad(th)), m["wr"], m_max=8)
        De_A = (De_e - De_e.conj().T) / (2j)
        DA_M, _ = full_3x3_DA_split(kp, kp * np.tan(np.deg2rad(th)), m["wr"], br_zero, m_list=range(-5, 6), n_quad=140)
        tensor_rel = float(np.max(np.abs(DA_M - De_A)) / np.max(np.abs(De_A)))
        maxw_rows.append({
            "kpar": kp, "theta_deg": th, "wr": m["wr"], "w_cold": m["w_cold"],
            "gamma_stix_e": m["gamma_stix_e"], "gamma_num_e": float(gM_e),
            "rel_err": float(rel), "tensor_3x3_max_rel_err": tensor_rel,
        })
        print(f"  kp={kp:.2f} th={th:4.1f}deg: stix={m['gamma_stix_e']:+.4e} num={gM_e:+.4e} (rel={rel:+.2e}, 3x3={tensor_rel:.2e})")
    out["maxwellian_verification"] = maxw_rows

    # Precompute modes at beta_e = 100
    modes_100 = precompute_modes(beta_e, kpars=np.geomspace(0.25, 1.8, 22), thetas=np.linspace(0.0, 75.0, 16))
    print(f"  Precomputed {len(modes_100)} hot whistler modes at beta_e=100 in {time.time()-t0:.1f}s")

    # ------------------------------------------------------------------
    # 2. Local trough growth rates: Uniform vs Mirrored (trough vs flux_avg)
    # ------------------------------------------------------------------
    print("\n=== Exp 5c-2: Local trough (b=1) linear growth rates ===")
    # Get exact reference amplitudes from solve_self_consistent_hwi
    q_crit_beta = float(solve_ce_2d(OperatorConfig(
        Ny=64, Nxi_half=64, Ns=1, R_mirror=1.0, beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=1.0, include_Coulomb=False
    ))["beta_q_over_qfs"])

    def _sc_amp(shape, R, hm, tmode):
        return float(cos.solve_self_consistent_hwi(OperatorConfig(
            Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
            beta_e=beta_e, Lambda_c=100.0, hwi_mode=hm, include_Coulomb=False, kmax_hwi=15.0
        ), q_crit_beta=q_crit_beta, threshold_mode=tmode)["c_B_sat"])

    cB_map = {
        ("sin2", "SE", "trough"): _sc_amp("sin2", 2.57, "SE", "trough"),
        ("sin2", "SE", "flux_avg"): _sc_amp("sin2", 2.57, "SE", "flux_avg"),
        ("sin2", "QL", "trough"): _sc_amp("sin2", 2.57, "QL", "trough"),
        ("sin2", "QL", "flux_avg"): _sc_amp("sin2", 2.57, "QL", "flux_avg"),
        ("sin4", "SE", "trough"): _sc_amp("secular_trough", 2.87, "SE", "trough"),
        ("sin4", "SE", "flux_avg"): _sc_amp("secular_trough", 2.87, "SE", "flux_avg"),
        ("sin4", "QL", "trough"): _sc_amp("secular_trough", 2.87, "QL", "trough"),
        ("sin4", "QL", "flux_avg"): _sc_amp("secular_trough", 2.87, "QL", "flux_avg"),
    }

    comp_specs = [
        ("uniform_SE_cB1", OperatorConfig(Ny=64, Nxi_half=64, Ns=1, R_mirror=1.0, beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=1.0, include_Coulomb=False)),
        ("uniform_Coulomb_bq2.12", OperatorConfig(Ny=64, Nxi_half=64, Ns=1, R_mirror=1.0, beta_e=beta_e, Lambda_c=1.325/beta_e, hwi_mode="none", include_Coulomb=True)),
        ("uniform_Coulomb_bq1.32", OperatorConfig(Ny=64, Nxi_half=64, Ns=1, R_mirror=1.0, beta_e=beta_e, Lambda_c=0.827/beta_e, hwi_mode="none", include_Coulomb=True)),
        ("sin2_SE_trough", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2", beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=cB_map[("sin2", "SE", "trough")], include_Coulomb=False, kmax_hwi=15.0)),
        ("sin2_SE_flux_avg", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2", beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=cB_map[("sin2", "SE", "flux_avg")], include_Coulomb=False, kmax_hwi=15.0)),
        ("sin2_SE_imposed_cB1", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2", beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=1.0, include_Coulomb=False, kmax_hwi=15.0)),
        ("sin2_QL_trough", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2", beta_e=beta_e, Lambda_c=100.0, hwi_mode="QL", c_B=cB_map[("sin2", "QL", "trough")], include_Coulomb=False, kmax_hwi=15.0)),
        ("sin2_QL_flux_avg", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2", beta_e=beta_e, Lambda_c=100.0, hwi_mode="QL", c_B=cB_map[("sin2", "QL", "flux_avg")], include_Coulomb=False, kmax_hwi=15.0)),
        ("sin4_SE_trough", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.87, mirror_shape="secular_trough", beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=cB_map[("sin4", "SE", "trough")], include_Coulomb=False, kmax_hwi=15.0)),
        ("sin4_SE_flux_avg", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.87, mirror_shape="secular_trough", beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=cB_map[("sin4", "SE", "flux_avg")], include_Coulomb=False, kmax_hwi=15.0)),
        ("sin4_SE_imposed_cB1", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.87, mirror_shape="secular_trough", beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=1.0, include_Coulomb=False, kmax_hwi=15.0)),
        ("sin4_QL_trough", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.87, mirror_shape="secular_trough", beta_e=beta_e, Lambda_c=100.0, hwi_mode="QL", c_B=cB_map[("sin4", "QL", "trough")], include_Coulomb=False, kmax_hwi=15.0)),
        ("sin4_QL_flux_avg", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.87, mirror_shape="secular_trough", beta_e=beta_e, Lambda_c=100.0, hwi_mode="QL", c_B=cB_map[("sin4", "QL", "flux_avg")], include_Coulomb=False, kmax_hwi=15.0)),
        ("sin2_Coulomb_trough_onset", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2", beta_e=beta_e, Lambda_c=6.127/beta_e, hwi_mode="none", include_Coulomb=True)),
        ("sin2_Coulomb_fluxavg_onset", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2", beta_e=beta_e, Lambda_c=3.822/beta_e, hwi_mode="none", include_Coulomb=True)),
        ("sin4_Coulomb_trough_onset", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.87, mirror_shape="secular_trough", beta_e=beta_e, Lambda_c=8.735/beta_e, hwi_mode="none", include_Coulomb=True)),
        ("sin4_Coulomb_fluxavg_onset", OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.87, mirror_shape="secular_trough", beta_e=beta_e, Lambda_c=5.984/beta_e, hwi_mode="none", include_Coulomb=True)),
    ]
    trough_comp = []
    for name, cfg in comp_specs:
        res = solve_ce_2d(cfg, return_fields=True)
        br = prepare_branches(res)
        sp = summarize_spectrum(modes_100, br, b_loc=1.0, kp_min=0.25)
        row = {
            "case": name, "R": cfg.R_mirror, "c_B": cfg.c_B if cfg.hwi_mode != "none" else 0.0,
            "bq_V": float(res["beta_q_over_qfs"]),
            "bq_trough": float(res["beta_min_q_min_over_qfs"]),
            **sp,
        }
        trough_comp.append(row)
        print(f"  {name:28s} (bqV={row['bq_V']:4.2f}, bqTr={row['bq_trough']:4.2f}): "
              f"par={sp['par_0']['gamma_over_Om']:+.2e} | obl45={sp['obl_45']['gamma_over_Om']:+.2e} | obl50={sp['obl_50']['gamma_over_Om']:+.2e} | obl55={sp['obl_55']['gamma_over_Om']:+.2e}")
    out["trough_growth_comparison"] = trough_comp

    # ------------------------------------------------------------------
    # 3. Exact collisionless linear oblique marginality (max gamma = 0)
    # ------------------------------------------------------------------
    print("\n=== Exp 5c-3: Exact collisionless linear oblique marginality (gamma=0, b=1) ===")
    lin_marg = []
    for name, shape, R, hm in [
        ("uniform_SE", "sin2", 1.0, "SE"),
        ("sin2_R2.57_SE", "sin2", 2.57, "SE"),
        ("sin2_R2.57_QL", "sin2", 2.57, "QL"),
        ("sin4_R2.87_SE", "secular_trough", 2.87, "SE"),
        ("sin4_R2.87_QL", "secular_trough", 2.87, "QL"),
    ]:
        res1 = solve_ce_2d(OperatorConfig(
            Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
            beta_e=beta_e, Lambda_c=100.0, hwi_mode=hm, c_B=1.0, include_Coulomb=False, kmax_hwi=15.0
        ), return_fields=True)
        br_d = prepare_branches(res1, "h_diff")
        br_a = prepare_branches(res1, "h_adv")
        inv_b = float(res1["inv_b_avg"])
        qd1 = float(res1["beta_q_diff_over_qfs"])
        qa1 = float(res1["beta_q_adv_over_qfs"])
        g_list = []
        for m in modes_100:
            _, gM, gd, _ = gamma_exact(m, br_d, b_loc=1.0, n_quad=100)
            _, _, ga, _ = gamma_exact(m, br_a, b_loc=1.0, n_quad=100)
            g_list.append((m, gM, gd, ga))
        for th_min in (40.0, 45.0, 50.0, 55.0, 60.0):
            sub = [x for x in g_list if x[0]["theta_deg"] >= th_min - 1e-9]
            cB_req = 0.0
            cm = None
            for m, gM, gd, ga in sub:
                if gd > 1e-12:
                    denom = -gM - ga
                    if denom > 0:
                        cb = gd / denom
                        if cb > cB_req:
                            cB_req = cb; cm = m
            bq_V = qd1 / cB_req + qa1
            lin_marg.append({
                "case": name, "shape": shape, "R": R, "hwi_mode": hm, "theta_min": th_min,
                "cB_lin": float(cB_req), "bq_V_lin": float(bq_V), "bq_trough_lin": float(inv_b * bq_V),
                "crit_kpar": cm["kpar"], "crit_theta": cm["theta_deg"], "crit_wr": cm["wr"],
            })
        r45 = [r for r in lin_marg if r["case"] == name and r["theta_min"] == 45.0][0]
        r55 = [r for r in lin_marg if r["case"] == name and r["theta_min"] == 55.0][0]
        print(f"  {name:15s}: th>=45 cB={r45['cB_lin']:.4f} (bqV={r45['bq_V_lin']:.2f}, tr={r45['bq_trough_lin']:.2f}) | "
              f"th>=55 cB={r55['cB_lin']:.4f} (bqV={r55['bq_V_lin']:.2f}, tr={r55['bq_trough_lin']:.2f})")
    out["collisionless_linear_marginality"] = lin_marg

    # Exact full 3x3 complex-determinant marginality (eliminating high-beta oblique
    # Barnes-damping polarization shift of weak-growth perturbation theory!)
    print("\n=== Exp 5c-3b: Exact full 3x3 complex-det marginality (no weak-growth polarization approx) ===")
    full3_hwi = []
    for name, shape, R, hm in [
        ("sin2_R2.57_SE", "sin2", 2.57, "SE"),
        ("sin2_R2.57_QL", "sin2", 2.57, "QL"),
        ("sin4_R2.87_SE", "secular_trough", 2.87, "SE"),
        ("sin4_R2.87_QL", "secular_trough", 2.87, "QL"),
    ]:
        res1 = solve_ce_2d(OperatorConfig(
            Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
            beta_e=beta_e, Lambda_c=100.0, hwi_mode=hm, c_B=1.0, include_Coulomb=False, kmax_hwi=15.0
        ), return_fields=True)
        br_d = prepare_branches(res1, "h_diff")
        br_a = prepare_branches(res1, "h_adv")
        inv_b = float(res1["inv_b_avg"])
        qd1 = float(res1["beta_q_diff_over_qfs"]); qa1 = float(res1["beta_q_adv_over_qfs"])
        for th in (40.0, 45.0, 50.0):
            best = None
            for kp in (0.40, 0.45, 0.48, 0.52, 0.56):
                r3 = exact_full_3x3_marginal_scale(kp, th, beta_e, br_d, br_a)
                if r3 is not None and (best is None or r3["s_full"] < best["s_full"]):
                    best = dict(r3, kpar=kp)
            if best is not None:
                cbf = 1.0 / best["s_full"]
                bqv = qd1 / cbf + qa1
                full3_hwi.append({
                    "case": name, "shape": shape, "R": R, "hwi_mode": hm, "theta_deg": th,
                    "kpar": best["kpar"], "wr_full": best["wr_full"],
                    "cB_full3x3": float(cbf), "bq_V_full3x3": float(bqv), "bq_trough_full3x3": float(inv_b * bqv),
                })
                print(f"  {name:14s} th={th:4.1f}deg: cB_full3x3={cbf:.4f} (bqV={bqv:5.2f}, tr={inv_b*bqv:5.2f}, kp={best['kpar']:.2f})")
    out["collisionless_full3x3_marginality"] = full3_hwi

    full3_coul = []
    for name, shape, R in [("uniform", "sin2", 1.0), ("sin2_R2.57", "sin2", 2.57), ("sin4_R2.87", "secular_trough", 2.87)]:
        rc = solve_ce_2d(OperatorConfig(
            Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
            beta_e=beta_e, Lambda_c=1.0/beta_e, hwi_mode="none", include_Coulomb=True
        ), return_fields=True)
        brc = prepare_branches(rc)
        S_mir = float(rc["S_kappa_SH"]); bqv0 = float(rc["beta_q_over_qfs"]); bqt0 = float(rc["beta_min_q_min_over_qfs"])
        for th in (40.0, 45.0, 50.0, 55.0):
            best = None
            for kp in (0.38, 0.44, 0.48, 0.52):
                r3 = exact_full_3x3_marginal_scale(kp, th, beta_e, brc)
                if r3 is not None and (best is None or r3["s_full"] < best["s_full"]):
                    best = dict(r3, kpar=kp)
            if best is not None:
                sf = best["s_full"]
                full3_coul.append({
                    "case": name, "R": R, "theta_deg": th, "kpar": best["kpar"],
                    "bq_V_onset": float(sf * bqv0), "bq_trough_onset": float(sf * bqt0),
                    "beta_Lambda_c_onset": float(2.0 * sf * bqv0 / (3.2028 * S_mir)),
                })
        r45 = [r for r in full3_coul if r["case"] == name and r["theta_deg"] == 45.0][0]
        r50 = [r for r in full3_coul if r["case"] == name and r["theta_deg"] == 50.0][0]
        print(f"  Coulomb {name:10s} full3x3: th=45 bqTr={r45['bq_trough_onset']:.2f} bL={r45['beta_Lambda_c_onset']:.2f} | "
              f"th=50 bqTr={r50['bq_trough_onset']:.2f} bL={r50['beta_Lambda_c_onset']:.2f}")
    out["coulomb_full3x3_onset"] = full3_coul

    # Exp 5c-3c: Asymptotic beta_e-invariance (40..400) & trough-only spatial self-consistency of full-3x3
    print("\n=== Exp 5c-3c: Full-3x3 beta_e-invariance (40..400) & trough-only self-consistency ===")
    def _best_full3(shape, R, hm, beta_v, th, kmax_v, trough_only=False):
        orig = cos.nu_hat_hwi
        if trough_only:
            bc = 1.0 + 0.35 * (R - 1.0)
            def _fn(y, xi, beta_loc, mode="QL", alpha_w=0.23, eta_HWI=0.16, c_B=1.0, broad_factor=1.0, kmax_hwi=None, cold_dispersion=False):
                if float(np.sqrt(beta_v / beta_loc)) > bc + 1e-9:
                    return np.zeros((len(y), len(xi)))
                return orig(y, xi, beta_loc, mode, alpha_w, eta_HWI, c_B, broad_factor, kmax_hwi, cold_dispersion)
            cos.nu_hat_hwi = _fn
        try:
            res1 = solve_ce_2d(OperatorConfig(
                Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                beta_e=beta_v, Lambda_c=100.0, hwi_mode=hm, c_B=1.0, include_Coulomb=False, kmax_hwi=kmax_v
            ), return_fields=True)
        finally:
            cos.nu_hat_hwi = orig
        br_d = prepare_branches(res1, "h_diff"); br_a = prepare_branches(res1, "h_adv")
        inv_b = float(res1["inv_b_avg"]); qd1 = float(res1["beta_q_diff_over_qfs"]); qa1 = float(res1["beta_q_adv_over_qfs"])
        best = None
        for kp in (0.42, 0.45, 0.48, 0.52):
            r3 = exact_full_3x3_marginal_scale(kp, th, beta_v, br_d, br_a)
            if r3 is not None and (best is None or r3["s_full"] < best["s_full"]):
                best = dict(r3, kpar=kp)
        cb = 1.0 / best["s_full"]
        bqv = qd1 / cb + qa1
        return float(cb), float(bqv), float(inv_b * bqv)

    full3_beta = []
    for bv in [40.0, 100.0, 200.0, 400.0]:
        km = float(np.sqrt(bv))
        s2_se = _best_full3("sin2", 2.57, "SE", bv, 45.0, km)
        s2_ql = _best_full3("sin2", 2.57, "QL", bv, 40.0, km)
        s4_se = _best_full3("secular_trough", 2.87, "SE", bv, 45.0, km)
        s4_ql = _best_full3("secular_trough", 2.87, "QL", bv, 40.0, km)
        full3_beta.append({
            "beta_e": bv, "kmax": km,
            "sin2_SE_45_cB": s2_se[0], "sin2_SE_45_bqTr": s2_se[2],
            "sin2_QL_40_cB": s2_ql[0], "sin2_QL_40_bqTr": s2_ql[2],
            "sin4_SE_45_cB": s4_se[0], "sin4_SE_45_bqTr": s4_se[2],
            "sin4_QL_40_cB": s4_ql[0], "sin4_QL_40_bqTr": s4_ql[2],
        })
        print(f"  beta={bv:5.1f}: sin2 SE(45)={s2_se[0]:.4f} QL(40)={s2_ql[0]:.4f} | sin4 SE(45)={s4_se[0]:.4f} QL(40)={s4_ql[0]:.4f}")
    out["full3x3_beta_invariance"] = full3_beta

    full3_trough_only = []
    for lab, shape, R in [("sin2_R2.57", "sin2", 2.57), ("sin4_R2.87", "secular_trough", 2.87)]:
        for th in (40.0, 45.0):
            cb_to, bqv_to, bqt_to = _best_full3(shape, R, "SE", 100.0, th, 15.0, trough_only=True)
            full3_trough_only.append({
                "mirror": lab, "theta_deg": th, "cB_trough_only": cb_to,
                "bq_V_trough_only": bqv_to, "bq_trough_trough_only": bqt_to,
            })
            print(f"  trough_only {lab} SE th={th:.0f}: cB={cb_to:.4f} (bqV={bqv_to:.2f}, tr={bqt_to:.2f})")
    out["full3x3_trough_only"] = full3_trough_only

    # Direct PDE re-solve verification at cB_lin (sin2 SE th>=45)
    cB_chk = [r for r in lin_marg if r["case"] == "sin2_R2.57_SE" and r["theta_min"] == 45.0][0]["cB_lin"]
    res_chk = solve_ce_2d(OperatorConfig(
        Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2",
        beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=cB_chk, include_Coulomb=False, kmax_hwi=15.0
    ), return_fields=True)
    br_chk = prepare_branches(res_chk)
    g_chk = max(gamma_exact(m, br_chk, b_loc=1.0, n_quad=100)[0] for m in modes_100 if m["theta_deg"] >= 45.0 - 1e-9)

    # ------------------------------------------------------------------
    # 4. Pure Coulomb (+ mirror) linear onset & beta_e invariance check
    # ------------------------------------------------------------------
    print("\n=== Exp 5c-4: Pure Coulomb (+ mirror) linear oblique onset & beta_e invariance ===")
    coul_onset = []
    for name, shape, R in [("uniform", "sin2", 1.0), ("sin2_R2.57", "sin2", 2.57), ("sin4_R2.87", "secular_trough", 2.87)]:
        res_c = solve_ce_2d(OperatorConfig(
            Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
            beta_e=beta_e, Lambda_c=1.0/beta_e, hwi_mode="none", include_Coulomb=True
        ), return_fields=True)
        br_c = prepare_branches(res_c)
        gl = [(m, *gamma_exact(m, br_c, b_loc=1.0, n_quad=100)[:3]) for m in modes_100]
        S_mir = float(res_c["S_kappa_SH"])
        bq_v = float(res_c["beta_q_over_qfs"]); bq_tr = float(res_c["beta_min_q_min_over_qfs"])
        for th_min in (40.0, 45.0, 50.0, 55.0, 60.0):
            s_c = min((-gM / g1 for m, gt, gM, g1 in gl if m["theta_deg"] >= th_min - 1e-9 and g1 > 1e-12 and gM < 0), default=np.inf)
            bqv_c = s_c * bq_v; bqt_c = s_c * bq_tr
            bL_c = 2.0 * bqv_c / (3.2028 * S_mir)
            coul_onset.append({
                "case": name, "R": R, "theta_min": th_min,
                "bq_V_onset": float(bqv_c), "bq_trough_onset": float(bqt_c), "beta_Lambda_c_onset": float(bL_c),
            })
        r45 = [r for r in coul_onset if r["case"] == name and r["theta_min"] == 45.0][0]
        r50 = [r for r in coul_onset if r["case"] == name and r["theta_min"] == 50.0][0]
        print(f"  {name:12s}: th>=45 bqV={r45['bq_V_onset']:.2f} bqTr={r45['bq_trough_onset']:.2f} bL={r45['beta_Lambda_c_onset']:.2f} | "
              f"th>=50 bqV={r50['bq_V_onset']:.2f} bqTr={r50['bq_trough_onset']:.2f} bL={r50['beta_Lambda_c_onset']:.2f}")
    out["coulomb_linear_onset"] = coul_onset

    beta_inv = []
    for beta in [40.0, 100.0, 200.0]:
        mb = precompute_modes(beta, kpars=np.geomspace(0.25, 1.8, 18), thetas=np.linspace(45.0, 75.0, 7))
        for name, shape, R in [("uniform", "sin2", 1.0), ("sin2_R2.57", "sin2", 2.57), ("sin4_R2.87", "secular_trough", 2.87)]:
            rb = solve_ce_2d(OperatorConfig(
                Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
                beta_e=beta, Lambda_c=1.0/beta, hwi_mode="none", include_Coulomb=True
            ), return_fields=True)
            brb = prepare_branches(rb)
            gl = [(m, *gamma_exact(m, brb, b_loc=1.0, n_quad=100)[:3]) for m in mb]
            s_c = min((-gM / g1 for m, gt, gM, g1 in gl if g1 > 1e-12 and gM < 0), default=np.inf)
            bqv = s_c * rb["beta_q_over_qfs"]; bqt = rb["inv_b_avg"] * bqv
            beta_inv.append({"beta_e": beta, "case": name, "bq_V_onset_45": float(bqv), "bq_trough_onset_45": float(bqt)})
    out["beta_scaling_invariance"] = beta_inv

    # ------------------------------------------------------------------
    # 5. Spatial profile along mirror b(s) in [1, R] (sin2 & sin4)
    # ------------------------------------------------------------------
    print("\n=== Exp 5c-5: Spatial profile of local oblique growth rate along b(s) in [1, R] ===")
    spatial_prof = []
    for mlab, shape, R, b_vals in [
        ("sin2_R2.57", "sin2", 2.57, [1.0, 1.15, 1.40, 1.80, 2.20, 2.57]),
        ("sin4_R2.87", "secular_trough", 2.87, [1.0, 1.15, 1.40, 1.80, 2.30, 2.87]),
    ]:
        tag_k = "sin2" if mlab.startswith("sin2") else "sin4"
        r_tr = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                                          beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=cB_map[(tag_k, "SE", "trough")],
                                          include_Coulomb=False, kmax_hwi=15.0), return_fields=True)
        r_fa = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                                          beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=cB_map[(tag_k, "SE", "flux_avg")],
                                          include_Coulomb=False, kmax_hwi=15.0), return_fields=True)
        br_tr, br_fa = prepare_branches(r_tr), prepare_branches(r_fa)
        for b_loc in b_vals:
            beta_loc = beta_e / b_loc**2
            mb = precompute_modes(beta_loc, kpars=np.geomspace(0.25, 1.8, 16), thetas=np.linspace(0.0, 70.0, 15))
            sp_tr = summarize_spectrum(mb, br_tr, b_loc=b_loc, kp_min=0.25)
            sp_fa = summarize_spectrum(mb, br_fa, b_loc=b_loc, kp_min=0.25)
            # Also compute exact full-3x3 complex growth rate at theta = 45 deg, kpar = 0.45
            f3_tr = full3x3_complex_gamma(0.45, 45.0, beta_loc, br_tr, b_loc=b_loc)
            f3_fa = full3x3_complex_gamma(0.45, 45.0, beta_loc, br_fa, b_loc=b_loc)
            spatial_prof.append({
                "mirror": mlab, "b_loc": b_loc, "beta_loc": beta_loc,
                "bq_loc_trough_crit": float((r_tr["inv_b_avg"] / b_loc) * r_tr["beta_q_over_qfs"]),
                "bq_loc_fluxavg_crit": float((r_fa["inv_b_avg"] / b_loc) * r_fa["beta_q_over_qfs"]),
                "trough_crit_max_all": sp_tr["max_all"]["gamma_over_Om"],
                "trough_crit_obl45": sp_tr["obl_45"]["gamma_over_Om"],
                "fluxavg_crit_max_all": sp_fa["max_all"]["gamma_over_Om"],
                "fluxavg_crit_obl45": sp_fa["obl_45"]["gamma_over_Om"],
                "trough_crit_full3x3_th45": None if f3_tr is None else float(f3_tr[0]),
                "fluxavg_crit_full3x3_th45": None if f3_fa is None else float(f3_fa[0]),
            })
            print(f"  {mlab} b={b_loc:4.2f} (beta={beta_loc:5.1f}): "
                  f"full3x3(45) tr={f3_tr[0]:+.2e} fa={f3_fa[0]:+.2e} | pert(>=45) tr={sp_tr['obl_45']['gamma_over_Om']:+.2e} fa={sp_fa['obl_45']['gamma_over_Om']:+.2e}")
    out["spatial_profile"] = spatial_prof

    # ------------------------------------------------------------------
    # 6. Diagnostics: grid convergence, odd/even, edge smoothing, firehose/LR quenching
    # ------------------------------------------------------------------
    print("\n=== Exp 5c-6: Diagnostics (convergence, odd/even, edge sensitivity, FH/LR quenching) ===")
    r_64 = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2",
                                      beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=cB_map[("sin2", "SE", "flux_avg")],
                                      include_Coulomb=False, kmax_hwi=15.0), return_fields=True)
    r_96 = solve_ce_2d(OperatorConfig(Ny=96, Nxi_half=96, Ns=96, R_mirror=2.57, mirror_shape="sin2",
                                      beta_e=beta_e, Lambda_c=100.0, hwi_mode="SE", c_B=cB_map[("sin2", "SE", "flux_avg")],
                                      include_Coulomb=False, kmax_hwi=15.0), return_fields=True)
    sp_64 = summarize_spectrum(modes_100, prepare_branches(r_64, part="total"))
    sp_96 = summarize_spectrum(modes_100, prepare_branches(r_96, part="total"))
    sp_odd = summarize_spectrum(modes_100, prepare_branches(r_64, part="odd"))
    sp_even = summarize_spectrum(modes_100, prepare_branches(r_64, part="even"))

    # Edge-sensitivity check at kp ~ 0.48, th = 45 deg
    m_diag = min([m for m in modes_100 if abs(m["theta_deg"] - 45.0) < 1.0], key=lambda m: abs(m["kpar"] - 0.48))
    br_64 = prepare_branches(r_64)
    edge_sens = []
    for eps_xi in [0.0, 0.01, 0.03, 0.05]:
        br_c = dict(br_64)
        dhp = br_64["dhp_dx0"].copy(); dhn = br_64["dhn_dx0"].copy()
        dhp[:, br_64["xi0_pos"] < br_64["xi_c"] + eps_xi] = 0.0
        dhn[:, br_64["xi0_neg"] > -(br_64["xi_c"] + eps_xi)] = 0.0
        br_c["dhp_dx0"] = dhp; br_c["dhn_dx0"] = dhn
        gt, gM, g1, _ = gamma_exact(m_diag, br_c, b_loc=1.0, n_quad=120)
        edge_sens.append({"eps_xi": eps_xi, "gamma_over_Om": float(gt), "drive": float(g1), "damp": float(gM)})

    # Firehose / Lion-roar linear oblique stability check (Lambda_c = 1.0)
    fh_lr_check = []
    modes_45_50 = [m for m in modes_100 if m["theta_deg"] >= 45.0 - 1e-9]
    for mlab, shape, R in [("saturated", "sin2", 2.57), ("secular", "secular_trough", 2.87)]:
        for Q, alr in [(0.3, 0.0), (0.9, 0.0), (0.0, 0.5), (0.0, 2.0)]:
            rc = solve_ce_2d(OperatorConfig(
                Ny=64, Nxi_half=48, Ns=64, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=beta_e, Lambda_c=1.0, hwi_mode="none",
                Q_firehose=Q, fh_mode="oblique_resonant", alpha_LR=alr, b_crit_frac=0.35
            ), return_fields=True)
            brc = prepare_branches(rc)
            g45 = max(gamma_exact(m, brc, b_loc=1.0, n_quad=90)[0] for m in modes_45_50)
            g50 = max(gamma_exact(m, brc, b_loc=1.0, n_quad=90)[0] for m in modes_45_50 if m["theta_deg"] >= 50.0 - 1e-9)
            f3_q = full3x3_complex_gamma(0.45, 45.0, beta_e, brc, b_loc=1.0)
            fh_lr_check.append({
                "mirror": mlab, "Q": Q, "alpha_LR": alr,
                "bq_V": float(rc["beta_q_over_qfs"]), "bq_trough": float(rc["beta_min_q_min_over_qfs"]),
                "max_gamma_obl45": float(g45), "max_gamma_obl50": float(g50),
                "full3x3_gamma_th45": None if f3_q is None else float(f3_q[0]),
                "linearly_stable_45": bool(g45 <= 0.0 and (f3_q is None or f3_q[0] <= 0.0)),
            })
            print(f"  FH/LR {mlab:9s} Q={Q:.1f} aLR={alr:.1f}: bqTr={rc['beta_min_q_min_over_qfs']:.2f} | "
                  f"full3x3(45)={f3_q[0]:+.2e}, pert45={g45:+.2e}, pert50={g50:+.2e}")

    out["diagnostics"] = {
        "grid_64_obl45": sp_64["obl_45"]["gamma_over_Om"],
        "grid_96_obl45": sp_96["obl_45"]["gamma_over_Om"],
        "grid_rel_diff": float((sp_96["obl_45"]["gamma_over_Om"] - sp_64["obl_45"]["gamma_over_Om"]) / abs(sp_64["obl_45"]["gamma_over_Om"])),
        "odd_max_all": sp_odd["max_all"]["gamma_over_Om"],
        "even_max_all": sp_even["max_all"]["gamma_over_Om"],
        "direct_pde_resolve_cB_lin": float(cB_chk),
        "direct_pde_resolve_max_gamma_obl45": float(g_chk),
        "edge_sensitivity_kp0p48_th45": edge_sens,
        "firehose_lionroar_quench_check": fh_lr_check,
    }

    # ------------------------------------------------------------------
    # 7. WKB single-pass trough convective amplification & mirror-ratio R scaling (full 3x3)
    # ------------------------------------------------------------------
    print("\n=== Exp 5c-7: WKB trough convective amplification (l_B=10 rho_i) & R scaling ===")
    s_grid = np.linspace(0.0, 0.5, 25)
    lB_over_rhoe = 10.0 * np.sqrt(1836.0)
    dkp = 0.005
    wkb_rows = []
    for th0, kp0, hm_list in [(45.0, 0.45, ["SE"]), (40.0, 0.48, ["QL"])]:
        kperp0 = kp0 * np.tan(np.deg2rad(th0))
        for mlab, sh, R in [("sin2_R2.57", "sin2", 2.57), ("sin4_R2.87", "secular_trough", 2.87)]:
            tag_k = "sin2" if mlab.startswith("sin2") else "sin4"
            b_grid = (1.0 + (R - 1.0) * np.sin(np.pi * s_grid) ** 2) if sh == "sin2" else (1.0 + (R - 1.0) * np.sin(np.pi * s_grid) ** 4)
            vgs = np.zeros_like(s_grid)
            for i, b_loc in enumerate(b_grid):
                bl = beta_e / (b_loc ** 2)
                mp = find_whistler_mode(kp0 + dkp, kperp0, bl)
                mm = find_whistler_mode(kp0 - dkp, kperp0, bl)
                vgs[i] = (mp["wr"] - mm["wr"]) / (2.0 * dkp)
            for hm in hm_list:
                for tmode in ["trough", "flux_avg"]:
                    cB = cB_map[(tag_k, hm, tmode)]
                    res = solve_ce_2d(OperatorConfig(
                        Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=sh,
                        beta_e=beta_e, Lambda_c=100.0, hwi_mode=hm, c_B=cB,
                        include_Coulomb=False, kmax_hwi=15.0
                    ), return_fields=True)
                    br = prepare_branches(res)
                    gammas = np.array([
                        (lambda gv: gv[0] if gv is not None else np.nan)(full3x3_complex_gamma(kp0, th0, beta_e / (b_loc ** 2), br, b_loc=b_loc))
                        for b_loc in b_grid
                    ])
                    integrand = (gammas / np.maximum(vgs, 1e-12)) * b_grid
                    g_pos = float(2.0 * np.trapezoid(np.maximum(integrand, 0.0), s_grid))
                    g_net = float(2.0 * np.trapezoid(integrand, s_grid))
                    f_inst = float(2.0 * np.trapezoid((gammas > 0).astype(float), s_grid))
                    wkb_rows.append({
                        "mirror": mlab, "hwi_mode": hm, "threshold_mode": tmode,
                        "theta_deg": th0, "kpar": kp0, "c_B": float(cB),
                        "gamma_trough": float(gammas[0]), "vg_trough": float(vgs[0]),
                        "unstable_cell_frac": f_inst,
                        "N_efold_trough_10rhoi": float(g_pos * lB_over_rhoe),
                        "N_efold_cell_10rhoi": float(g_net * lB_over_rhoe),
                    })
                    print(f"  WKB {mlab} {hm}_{tmode:8s} th={th0:.0f}: f_inst={f_inst:.3f} | "
                          f"N_efold_trough={g_pos*lB_over_rhoe:5.2f} N_efold_cell={g_net*lB_over_rhoe:+6.1f}")
    out["wkb_convective_gain"] = wkb_rows

    full3_R = []
    for R in [2.0, 2.57, 3.5]:
        for hm in ["SE", "QL"]:
            c_tr = _sc_amp("sin2", R, hm, "trough")
            c_fa = _sc_amp("sin2", R, hm, "flux_avg")
            c40, _, _ = _best_full3("sin2", R, hm, beta_e, 40.0, 15.0)
            c45, _, _ = _best_full3("sin2", R, hm, beta_e, 45.0, 15.0)
            full3_R.append({
                "R": R, "hwi_mode": hm, "cB_trough": float(c_tr), "cB_fluxavg": float(c_fa),
                "cB_full3x3_40": float(c40), "cB_full3x3_45": float(c45),
            })
            print(f"  R-scan sin2 R={R:.2f} {hm}: tr={c_tr:.4f} fa={c_fa:.4f} | full3x3(40)={c40:.4f} full3x3(45)={c45:.4f}")
    out["full3x3_R_scaling"] = full3_R

    path = os.path.join(OUT_DIR, "exp5c_linear_hwi.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nExp 5c COMPLETE in {time.time()-t0:.1f}s -> {path}")


if __name__ == "__main__":
    main()
