#!/usr/bin/env python3
"""
PC-007890 Pillar 1: Exact Analytical Theory & Converged 1D Space-Momentum
Parker-Fokker-Planck PDE Solver with Machine-Precision-Conserving Regional
Energy-Gain Attribution, Coulomb Losses, and Magnetic-Bottle Trapping.

Produces (in the script's directory):
  - pillar1_results.json  (limiting cases, convergence table,
    regime boundaries, Coulomb sweeps, and 2021-2026 literature benchmark placements)
  - regime_map_1d.csv     (full 2D regime grid)
"""

import os
import csv
import json
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

# Physical constants (CGS)
ME_C2_KEV = 510.99895   # m_e c^2 in keV
C_CGS = 2.99792458e10   # cm/s
E_CGS = 4.80320425e-10  # statC
ME_CGS = 9.1093837e-28  # g
MP_CGS = 1.67262192e-24 # g
LN_LAMBDA = 20.0


def p_to_E_keV(p_over_mc):
    return ME_C2_KEV * (np.sqrt(1.0 + p_over_mc**2) - 1.0)


def E_keV_to_p(E_keV):
    gamma = 1.0 + E_keV / ME_C2_KEV
    return np.sqrt(np.maximum(gamma**2 - 1.0, 0.0))


def p_to_beta_v(p_over_mc):
    return p_over_mc / np.sqrt(1.0 + p_over_mc**2)


def coulomb_udot_loss_cgs(p_over_mc, n_e_cgs):
    """Exact relativistic |dp/dt|_coll / p [s^-1]."""
    beta_v = p_to_beta_v(p_over_mc)
    pref = 4.0 * np.pi * (E_CGS**4) * LN_LAMBDA / (ME_CGS**2 * C_CGS**3)
    return pref * n_e_cgs / (p_over_mc * beta_v**2)


def qlt_kappa_par_cgs(p_over_mc, B_G, Lc_cm, sigma2=1.0):
    """QLT parallel diffusion coeff [cm^2/s] matching 2508.12990 & 2609.02151."""
    v = p_to_beta_v(p_over_mc) * C_CGS
    Omega0 = E_CGS * B_G / (ME_CGS * C_CGS)
    return 1.622 * (v**(4.0 / 3.0)) * (Lc_cm**(2.0 / 3.0)) / ((Omega0**(1.0 / 3.0)) * sigma2)


# =============================================================================
# PART 1: EXACT ANALYTICAL EIGENVALUE & FEYNMAN-HELLMANN ATTRIBUTION THEORY
# =============================================================================

def _T_func(Pe, G, g):
    if Pe <= 1e-12:
        return 0.5 * Pe
    arg = 1.0 - 4.0 * G * g / (3.0 * Pe)
    if arg > 1e-12:
        q = np.sqrt(arg)
        x = 0.5 * Pe * q
        return np.tanh(x) / q if x < 50.0 else 1.0 / q
    elif arg < -1e-12:
        qt = np.sqrt(-arg)
        x = 0.5 * Pe * qt
        return np.tan(x) / qt
    else:
        return 0.5 * Pe


def Y1_admittance(Pe1, G1, g, upper_bc='ref'):
    T1 = _T_func(Pe1, G1, g)
    if upper_bc == 'ref':
        return (2.0 * G1 * g / (3.0 * Pe1)) * T1 / (1.0 + T1)
    elif upper_bc == 'open':
        return 0.5 - 0.5 / T1
    raise ValueError(f"Unknown upper_bc: {upper_bc}")


def Y2_admittance(Pe2, G2, beta_esc, g):
    T2 = _T_func(Pe2, G2, g)
    q2sq = 1.0 - 4.0 * G2 * g / (3.0 * Pe2)
    num = beta_esc * (1.0 + T2) + 0.5 * (q2sq - 1.0) * T2
    den = (2.0 * beta_esc - 1.0) * T2 + 1.0
    return num / den


def _eigen_profile_CS(xi, Pe1, G1, g, upper_bc='ref'):
    arg = 1.0 - 4.0 * G1 * g / (3.0 * Pe1)
    if arg > 1e-12:
        q = np.sqrt(arg)
        x = 0.5 * Pe1 * q
        if upper_bc == 'open':
            num = np.exp(-0.5 * Pe1 * (1.0 + q) * xi) * (1.0 - np.exp(-2.0 * x * (1.0 - xi)))
            den = 1.0 - np.exp(-2.0 * x)
            return num / den
        else:
            rAB = -((1.0 - q) / (1.0 + q)) * np.exp(-2.0 * x)
            term1 = -((1.0 - q) / (1.0 + q)) * np.exp(-0.5 * Pe1 * xi - x * (2.0 - xi))
            term2 = np.exp(-0.5 * Pe1 * (1.0 + q) * xi)
            return (term1 + term2) / (1.0 + rAB)
    elif arg < -1e-12:
        qt = np.sqrt(-arg)
        x = 0.5 * Pe1 * qt
        if upper_bc == 'open':
            return np.exp(-0.5 * Pe1 * xi) * np.sin(x * (1.0 - xi)) / np.sin(x)
        else:
            c = (qt * np.sin(x) - np.cos(x)) / (qt * np.cos(x) + np.sin(x))
            return np.exp(-0.5 * Pe1 * xi) * (np.cos(x * xi) + c * np.sin(x * xi))
    else:
        if upper_bc == 'open':
            return np.exp(-0.5 * Pe1 * xi) * (1.0 - xi)
        else:
            c = -1.0 / (1.0 + 0.5 * Pe1)
            return np.exp(-0.5 * Pe1 * xi) * (1.0 + c * xi)


def _eigen_profile_ALT(xi, Pe2, G2, beta_esc, g):
    arg = 1.0 - 4.0 * G2 * g / (3.0 * Pe2)
    if arg > 1e-12:
        q = np.sqrt(arg)
        x = 0.5 * Pe2 * q
        c = (2.0 * beta_esc - 1.0) / q
        num = (1.0 + c) * np.exp(0.5 * Pe2 * (1.0 - xi) - x * (1.0 - xi)) + \
              (1.0 - c) * np.exp(0.5 * Pe2 * (1.0 - xi) - x * (1.0 + xi))
        den = (1.0 + c) + (1.0 - c) * np.exp(-2.0 * x)
        return num / den
    elif arg < -1e-12:
        qt = np.sqrt(-arg)
        x = 0.5 * Pe2 * qt
        c = (2.0 * beta_esc - 1.0) / qt
        raw = np.exp(-0.5 * Pe2 * xi) * (np.cos(x * xi) + c * np.sin(x * xi))
        return raw / raw[-1]
    else:
        c = (2.0 * beta_esc - 1.0) * 0.5 * Pe2
        raw = np.exp(-0.5 * Pe2 * xi) * (1.0 + c * xi)
        return raw / raw[-1]


def analytical_eigenvalue_and_attribution(Pe1, G1, r_s, Pe2, G2, beta_esc, upper_bc='ref'):
    """Exact dispersion relation D(g)=0 and Feynman-Hellmann gain attribution."""
    def D(g):
        return Y2_admittance(Pe2, G2, beta_esc, g) - r_s * Y1_admittance(Pe1, G1, g, upper_bc) - ((r_s - 1.0) / 3.0) * g

    gs = np.concatenate([
        np.geomspace(1e-5, 1.0, 1500),
        np.linspace(1.001, 50.0, 4000),
        np.geomspace(50.1, 500.0, 500)
    ])
    vals = np.array([D(g) for g in gs])
    g0 = np.nan
    for i in range(len(gs) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i+1]):
            if vals[i] > 0.0 and vals[i+1] < 0.0 and abs(vals[i] - vals[i+1]) < 1e3:
                mid = 0.5 * (gs[i] + gs[i+1])
                vm = D(mid)
                if np.isfinite(vm) and min(vals[i], vals[i+1]) - 10.0 <= vm <= max(vals[i], vals[i+1]) + 10.0:
                    g0 = brentq(D, gs[i], gs[i+1], xtol=1e-13, rtol=1e-13)
                    break

    if np.isnan(g0):
        return {'gamma': np.nan, 'F_CS': np.nan, 'F_TS': np.nan, 'F_ALT_dist': np.nan, 'F_base': np.nan,
                'R_n_mean': np.nan, 'R_n_base_to_midCS': np.nan}

    eps = 1e-6
    dY1 = (Y1_admittance(Pe1, G1 * (1.0 + eps), g0, upper_bc) -
           Y1_admittance(Pe1, G1 * (1.0 - eps), g0, upper_bc)) / (2.0 * eps) if G1 > 0 else 0.0
    dY2 = (Y2_admittance(Pe2, G2 * (1.0 + eps), beta_esc, g0) -
           Y2_admittance(Pe2, G2 * (1.0 - eps), beta_esc, g0)) / (2.0 * eps) if G2 > 0 else 0.0

    term_CS = r_s * dY1
    term_TS = ((r_s - 1.0) / 3.0) * g0
    term_ALT = -dY2
    tot = term_CS + term_TS + term_ALT

    xi_grid = np.linspace(0.0, 1.0, 401)
    F1_prof = _eigen_profile_CS(xi_grid, Pe1, G1, g0, upper_bc)
    F2_prof = _eigen_profile_ALT(xi_grid, Pe2, G2, beta_esc, g0)
    mean_ALT = float(np.trapezoid(F2_prof, xi_grid))
    mean_CS = float(np.trapezoid(F1_prof, xi_grid))
    mid_CS = float(F1_prof[len(xi_grid) // 2])

    return {
        'gamma': float(g0),
        'F_CS': float(term_CS / tot),
        'F_TS': float(term_TS / tot),
        'F_ALT_dist': float(term_ALT / tot),
        'F_base': float((term_TS + term_ALT) / tot),
        'R_n_mean': float(mean_ALT / max(mean_CS, 1e-30)),
        'R_n_base_to_midCS': float(F2_prof[0] / max(mid_CS, 1e-30)),
    }


# =============================================================================
# PART 2: EXACT MACHINE-PRECISION-CONSERVING FINITE-VOLUME 1D (y, u) PDE SOLVER
# =============================================================================

def _bernoulli(z):
    z = np.asarray(z, dtype=np.float64)
    out = np.empty_like(z)
    small = np.abs(z) < 1e-4
    zs = z[small]
    out[small] = 1.0 - 0.5 * zs + (zs**2) / 12.0 - (zs**4) / 720.0
    pos = (~small) & (z > 0.0)
    zp = z[pos]
    out[pos] = np.where(zp > 500.0, 0.0, zp / np.expm1(np.minimum(zp, 500.0)))
    neg = (~small) & (z < 0.0)
    zn = z[neg]
    out[neg] = (-zn) / (-np.expm1(np.maximum(zn, -500.0)))
    return out


def solve_1d_parker_pde(
    Ny=400,
    Nu=320,
    L_alt_cm=1.5e9,
    L_cs_cm=6.0e9,
    u1_cgs=1.5e8,
    r_s=2.5,
    Gamma_cs=1.5,
    Gamma_alt=0.2,
    beta_esc=0.3,
    kappa_mode='qlt',
    kappa1_0_cgs=None,
    Pe1_0=30.0,
    kappa_ratio_21=1.0,
    E0_keV=10.0,
    u_min=-1.0,
    u_max=3.8,
    n_cs_cgs=0.0,
    n_alt_cgs=0.0,
    inj_mode='cs_uniform',
    upper_bc='open',
    ts_width_cm=0.0,     # If > 0, smooth linear shock ramp of physical width ts_width_cm (for exact PDE-vs-SDE match)
):
    """
    Solve coupled (y, u) Parker-Fokker-Planck PDE with split positive/negative
    upwind fluxes and exact discrete telescoping regional energy-gain attribution.
    """
    L_tot = L_alt_cm + L_cs_cm
    Ny_alt = max(4, int(round(Ny * L_alt_cm / L_tot)))
    Ny_cs = max(4, Ny - Ny_alt)
    Ny = Ny_alt + Ny_cs
    dy = L_tot / Ny
    y_ts = Ny_alt * dy
    L_alt_eff = y_ts
    L_cs_eff = L_tot - y_ts
    y_faces = np.arange(Ny + 1) * dy
    y_centers = (np.arange(Ny) + 0.5) * dy

    u_edges = np.linspace(u_min, u_max, Nu + 1)
    du = u_edges[1] - u_edges[0]
    u_c = 0.5 * (u_edges[:-1] + u_edges[1:])
    p0 = E_keV_to_p(E0_keV)
    p_c = p0 * np.exp(u_c)
    E_c = p_to_E_keV(p_c)
    p_e = p0 * np.exp(u_edges)

    u2_cgs = u1_cgs / r_s
    if ts_width_cm <= 0.0:
        u_face = np.empty(Ny + 1)
        u_face[:Ny_alt] = u2_cgs
        u_face[Ny_alt:] = u1_cgs
    else:
        # Smooth linear transition centered below y_ts: [y_ts - ts_width_cm, y_ts]
        # so the entire shock compression lies strictly inside ALT+TS (y <= y_ts)
        y_lo = y_ts - ts_width_cm
        frac = np.clip((y_faces - y_lo) / ts_width_cm, 0.0, 1.0)
        u_face = u2_cgs + (u1_cgs - u2_cgs) * frac

    C_ts = (u_face[1:] - u_face[:-1]) / dy
    C_cs = np.zeros(Ny)
    C_cs[Ny_alt:] = Gamma_cs * u1_cgs / L_cs_eff
    C_alt = np.zeros(Ny)
    C_alt[:Ny_alt] = Gamma_alt * u2_cgs / L_alt_eff

    kappa1_0 = (u1_cgs * L_cs_eff / Pe1_0) if kappa1_0_cgs is None else kappa1_0_cgs
    v0_beta = p_to_beta_v(p0)
    k_scale = np.ones(Nu) if kappa_mode == 'const' else (p_to_beta_v(p_c) / v0_beta) ** (4.0 / 3.0)

    n_cell = np.empty(Ny)
    n_cell[:Ny_alt] = n_alt_cgs
    n_cell[Ny_alt:] = n_cs_cgs

    loss_e = np.zeros((Ny, Nu + 1))
    if n_cs_cgs > 0.0 or n_alt_cgs > 0.0:
        loss_e = n_cell[:, None] * coulomb_udot_loss_cgs(p_e, 1.0)[None, :]

    ud_cs = (C_cs[:, None] / 3.0) * np.ones((1, Nu + 1))
    ud_ts = (C_ts[:, None] / 3.0) * np.ones((1, Nu + 1))
    ud_alt = (C_alt[:, None] / 3.0) * np.ones((1, Nu + 1))
    ud_acc = ud_cs + ud_ts + ud_alt  # >= 0
    ud_col = -loss_e                 # <= 0

    N = Ny * Nu
    rows, cols, vals = [], [], []

    def add(r, c, v):
        rows.append(r)
        cols.append(c)
        vals.append(v)

    kappa_cell_base = np.empty(Ny)
    kappa_cell_base[:Ny_alt] = kappa1_0 * kappa_ratio_21
    kappa_cell_base[Ny_alt:] = kappa1_0
    kappa_face_base = np.empty(Ny + 1)
    kappa_face_base[0] = kappa_cell_base[0]
    kappa_face_base[Ny] = kappa_cell_base[Ny - 1]
    kappa_face_base[1:Ny] = 2.0 * kappa_cell_base[:-1] * kappa_cell_base[1:] / (
        kappa_cell_base[:-1] + kappa_cell_base[1:]
    )

    # Spatial operator (Scharfetter-Gummel)
    kf = kappa_face_base[1:Ny, None] * k_scale[None, :]
    zf = u_face[1:Ny, None] * dy / kf
    a_plus = (kf / dy**2) * _bernoulli(-zf)
    a_minus = (kf / dy**2) * _bernoulli(zf)
    f_idx = np.arange(1, Ny)[:, None]
    m_idx = np.arange(Nu)[None, :]
    id_l = (m_idx * Ny + (f_idx - 1)).ravel()
    id_r = (m_idx * Ny + f_idx).ravel()
    add(id_l, id_l, a_minus.ravel())
    add(id_l, id_r, (-a_plus).ravel())
    add(id_r, id_r, a_plus.ravel())
    add(id_r, id_l, (-a_minus).ravel())

    # Bottom Robin BC at y = 0 (ALT magnetic bottle escape)
    k0 = kappa_face_base[0] * k_scale
    z0h = u_face[0] * (0.5 * dy) / k0
    v_esc = beta_esc * u2_cgs
    c0d = 2.0 * k0 / dy
    bot_c = (v_esc / dy) * (c0d * _bernoulli(-z0h)) / (v_esc + c0d * _bernoulli(z0h))
    id_b = np.arange(Nu) * Ny
    add(id_b, id_b, bot_c)

    # Top BC at y = L
    if upper_bc == 'open':
        kN = kappa_face_base[Ny] * k_scale
        zNh = u_face[Ny] * (0.5 * dy) / kN
        id_t = np.arange(Nu) * Ny + (Ny - 1)
        add(id_t, id_t, (2.0 * kN / dy**2) * _bernoulli(zNh))

    # Split-upwind momentum operator
    j_i = np.arange(Ny)[:, None]
    mf_i = np.arange(1, Nu)[None, :]
    id_lo = ((mf_i - 1) * Ny + j_i).ravel()
    id_hi = (mf_i * Ny + j_i).ravel()
    up_acc = (ud_acc[:, 1:Nu] / du).ravel()
    dn_col = (ud_col[:, 1:Nu] / du).ravel()
    add(id_lo, id_lo, up_acc)
    add(id_lo, id_hi, dn_col)
    add(id_hi, id_lo, -up_acc)
    add(id_hi, id_hi, -dn_col)

    add((Nu - 1) * Ny + np.arange(Ny), (Nu - 1) * Ny + np.arange(Ny), ud_acc[:, Nu] / du)
    add(np.arange(Ny), np.arange(Ny), -ud_col[:, 0] / du)

    A = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N)).tocsc()

    m_inj = int(np.argmin(np.abs(u_c - 0.0)))
    E0_eff = float(E_c[m_inj])
    u0_eff = float(u_c[m_inj])
    S = np.zeros((Ny, Nu))
    if inj_mode == 'cs_uniform':
        S[Ny_alt:, m_inj] = 1.0 / (L_cs_eff * du)
    elif inj_mode == 'xpoint':
        S[Ny - 1, m_inj] = 1.0 / (dy * du)
    elif inj_mode == 'ts':
        S[Ny_alt - 1, m_inj] = 1.0 / (dy * du)
    elif inj_mode == 'all_uniform':
        S[:, m_inj] = 1.0 / (L_tot * du)
    else:
        raise ValueError(f"Unknown inj_mode: {inj_mode}")

    lu = spla.splu(A)
    F = np.maximum(lu.solve(S.T.ravel()).reshape((Nu, Ny)).T, 0.0)

    # Exact discrete telescoping attribution for BOTH kinetic energy E and log-momentum u
    dE = np.diff(E_c)
    R_E = {k: np.zeros((Ny, Nu)) for k in ('CS', 'TS', 'ALT', 'coll')}
    R_E['CS'][:, 1:] = (dE[None, :] / du) * ud_cs[:, 1:Nu] * F[:, :-1]
    R_E['TS'][:, 1:] = (dE[None, :] / du) * ud_ts[:, 1:Nu] * F[:, :-1]
    R_E['ALT'][:, 1:] = (dE[None, :] / du) * ud_alt[:, 1:Nu] * F[:, :-1]
    R_E['coll'][:, :-1] = (dE[None, :] / du) * ud_col[:, 1:Nu] * F[:, 1:]

    R_u = {k: np.zeros((Ny, Nu)) for k in ('CS', 'TS', 'ALT', 'coll')}
    R_u['CS'][:, 1:] = ud_cs[:, 1:Nu] * F[:, :-1]
    R_u['TS'][:, 1:] = ud_ts[:, 1:Nu] * F[:, :-1]
    R_u['ALT'][:, 1:] = ud_alt[:, 1:Nu] * F[:, :-1]
    R_u['coll'][:, :-1] = ud_col[:, 1:Nu] * F[:, 1:]

    W_E = {k: lu.solve(R_E[k].T.ravel()).reshape((Nu, Ny)).T for k in R_E}
    W_u = {k: lu.solve(R_u[k].T.ravel()).reshape((Nu, Ny)).T for k in R_u}

    # Check exact sum-rule residuals
    W_sum_E = W_E['CS'] + W_E['TS'] + W_E['ALT'] + W_E['coll']
    exact_E = (E_c[None, :] - E0_eff) * F
    mask_hi = (E_c > 2.0 * E0_eff)[None, :] & (F > 1e-12 * np.max(F))
    sum_rule_err_E = float(np.max(np.abs(W_sum_E[mask_hi] - exact_E[mask_hi]) / np.maximum(np.abs(exact_E[mask_hi]), 1e-300))) if np.any(mask_hi) else 0.0

    W_sum_u = W_u['CS'] + W_u['TS'] + W_u['ALT'] + W_u['coll']
    exact_u = (u_c[None, :] - u0_eff) * F
    sum_rule_err_u = float(np.max(np.abs(W_sum_u[mask_hi] - exact_u[mask_hi]) / np.maximum(np.abs(exact_u[mask_hi]), 1e-300))) if np.any(mask_hi) else 0.0

    F_alt_mean = F[:Ny_alt, :].mean(axis=0)
    F_cs_mean = F[Ny_alt:, :].mean(axis=0)
    R_n = F_alt_mean / np.maximum(F_cs_mean, 1e-300)

    W_alt_reg_E = {k: W_E[k][:Ny_alt, :].mean(axis=0) for k in W_E}
    W_alt_reg_u = {k: W_u[k][:Ny_alt, :].mean(axis=0) for k in W_u}
    tot_pos_E = W_alt_reg_E['CS'] + W_alt_reg_E['TS'] + W_alt_reg_E['ALT']
    tot_pos_u = W_alt_reg_u['CS'] + W_alt_reg_u['TS'] + W_alt_reg_u['ALT']

    return {
        'y_centers': y_centers, 'y_ts': y_ts, 'Ny_alt': Ny_alt, 'Ny_cs': Ny_cs,
        'u_centers': u_c, 'p_c': p_c, 'E_c': E_c, 'E0_eff': E0_eff, 'u0_eff': u0_eff,
        'F': F, 'F_alt_mean': F_alt_mean, 'F_cs_mean': F_cs_mean, 'R_n': R_n,
        'W_E': W_E, 'W_u': W_u, 'W_alt_reg_E': W_alt_reg_E, 'W_alt_reg_u': W_alt_reg_u,
        'f_CS_gross_E': W_alt_reg_E['CS'] / np.maximum(tot_pos_E, 1e-300),
        'f_TS_gross_E': W_alt_reg_E['TS'] / np.maximum(tot_pos_E, 1e-300),
        'f_ALTd_gross_E': W_alt_reg_E['ALT'] / np.maximum(tot_pos_E, 1e-300),
        'f_base_gross_E': (W_alt_reg_E['TS'] + W_alt_reg_E['ALT']) / np.maximum(tot_pos_E, 1e-300),
        'f_CS_gross_u': W_alt_reg_u['CS'] / np.maximum(tot_pos_u, 1e-300),
        'f_base_gross_u': (W_alt_reg_u['TS'] + W_alt_reg_u['ALT']) / np.maximum(tot_pos_u, 1e-300),
        'coll_loss_ratio': (-W_alt_reg_E['coll']) / np.maximum(tot_pos_E, 1e-300),
        'sum_rule_err_E': sum_rule_err_E,
        'sum_rule_err_u': sum_rule_err_u,
        'Pe1_0_eff': float(u1_cgs * L_cs_eff / kappa1_0),
        'Pe2_0_eff': float(u2_cgs * L_alt_eff / (kappa1_0 * kappa_ratio_21)),
    }


def fit_powerlaw_index_u(u_c, F_prof, u_lo, u_hi):
    m = (u_c >= u_lo) & (u_c <= u_hi) & (F_prof > 0)
    slope, _ = np.polyfit(u_c[m], np.log(F_prof[m]), 1)
    return float(-slope)


def fit_energy_index(E_c, F_prof, p_c, E_lo, E_hi):
    dEdu = ME_C2_KEV * (p_c**2) / np.sqrt(1.0 + p_c**2)
    N_E = F_prof / dEdu
    m = (E_c >= E_lo) & (E_c <= E_hi) & (N_E > 0)
    if np.sum(m) < 3:
        return np.nan
    slope, _ = np.polyfit(np.log(E_c[m]), np.log(N_E[m]), 1)
    return float(-slope)


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(out_dir, exist_ok=True)
    t_start = time.time()
    out = {
        'limiting_cases': {},
        'convergence_1d': [],
        'coulomb_sweep': [],
        'benchmarks_2021_2026': {},
    }

    print("=== 1. LIMITING-CASE VERIFICATIONS ===")
    # 1A. Classical 1D planar DSA (Nu=640)
    for r_s in [2.0, 2.5, 3.0, 4.0]:
        exact_g = 3.0 / (r_s - 1.0)
        sol = solve_1d_parker_pde(
            Ny=400, Nu=640, r_s=r_s, Gamma_cs=0.0, Gamma_alt=0.0, beta_esc=1.0,
            kappa_mode='const', Pe1_0=40.0, u_min=-0.1, u_max=4.0, inj_mode='ts', upper_bc='ref'
        )
        g_num = fit_powerlaw_index_u(sol['u_centers'], sol['F_alt_mean'], 0.8, 3.2)
        rel_err = abs(g_num - exact_g) / exact_g
        print(f"  DSA r_s={r_s:.1f}: exact={exact_g:.5f}, PDE={g_num:.5f}, rel_err={rel_err:.3%}, sum_err={sol['sum_rule_err_E']:.2e}")
        out['limiting_cases'][f'DSA_rs_{r_s}'] = {
            'exact_gamma': exact_g, 'pde_gamma': g_num, 'rel_err': rel_err,
            'F_TS_gross': float(sol['f_TS_gross_E'][-20]), 'sum_rule_err_E': sol['sum_rule_err_E']
        }

    # 1B. Coupled Analytical Eigenvalue & Feynman-Hellmann vs PDE
    print("\n=== 2. COUPLED ANALYTICAL FEYNMAN-HELLMANN vs 1D PDE (const kappa) ===")
    coupled_tests = [
        ('HighPe_TS_dom',    20.0, 1.5, 2.5, 0.2, 0.3, 'ref'),
        ('MidPe_Synergy',     5.0, 1.5, 2.5, 0.2, 0.3, 'ref'),
        ('LowPe_CS_dom',      1.5, 1.5, 2.5, 0.2, 0.3, 'ref'),
        ('OpenUpper_MidPe',   3.0, 1.5, 2.5, 0.2, 0.3, 'open'),
        ('NoShock_TurbCS',    5.0, 2.0, 1.0, 0.5, 0.2, 'ref'),
        ('TrappingIllusion',  3.0, 2.5, 1.1, 0.1, 0.1, 'ref'),
    ]
    for name, Pe1, G1, r_s, G2, beta, ubc in coupled_tests:
        Pe2 = Pe1 * (1.5 / 6.0) / r_s
        ana = analytical_eigenvalue_and_attribution(Pe1, G1, r_s, Pe2, G2, beta, ubc)
        sol = solve_1d_parker_pde(
            Ny=400, Nu=640, r_s=r_s, Gamma_cs=G1, Gamma_alt=G2, beta_esc=beta,
            kappa_mode='const', Pe1_0=Pe1, u_min=-0.1, u_max=7.0, inj_mode='cs_uniform', upper_bc=ubc
        )
        g_pde = fit_powerlaw_index_u(sol['u_centers'], sol['F_alt_mean'], 3.5, 6.2)
        u_c = sol['u_centers']
        m_hi = (u_c >= 4.0) & (u_c <= 6.2)
        mean_u_base = (sol['W_alt_reg_u']['TS'] + sol['W_alt_reg_u']['ALT']) / np.maximum(sol['F_alt_mean'], 1e-300)
        F_base_slope = float(np.polyfit(u_c[m_hi], mean_u_base[m_hi], 1)[0])
        Rn_pde = float(np.mean(sol['R_n'][m_hi]))
        print(f"  {name:16s}: g ana={ana['gamma']:.5f} pde={g_pde:.5f} ({abs(g_pde-ana['gamma'])/ana['gamma']:.2%}) | "
              f"F_base ana={ana['F_base']:.4f} pde={F_base_slope:.4f} (d={abs(F_base_slope-ana['F_base']):.4f}) | "
              f"Rn ana={ana['R_n_mean']:.2f} pde={Rn_pde:.2f} | sum_err={sol['sum_rule_err_u']:.2e}")
        out['limiting_cases'][name] = {
            'gamma_ana': ana['gamma'], 'gamma_pde': g_pde,
            'gamma_rel_err': abs(g_pde - ana['gamma']) / ana['gamma'],
            'F_base_ana': ana['F_base'], 'F_base_pde_slope': F_base_slope,
            'F_base_abs_diff': abs(F_base_slope - ana['F_base']),
            'R_n_ana': ana['R_n_mean'], 'R_n_pde': Rn_pde,
            'sum_rule_err_u': sol['sum_rule_err_u'],
        }

    # 1C. Pure Coulomb homogeneous slowing-down limit
    sol_coll = solve_1d_parker_pde(
        Ny=40, Nu=640, r_s=1.0, Gamma_cs=0.0, Gamma_alt=0.0, beta_esc=0.0,
        kappa_mode='const', Pe1_0=1.0, E0_keV=20.0, u_min=-1.0, u_max=0.2,
        n_cs_cgs=5e10, n_alt_cgs=5e10, inj_mode='all_uniform', upper_bc='ref'
    )
    m_c = (sol_coll['E_c'] >= 4.0) & (sol_coll['E_c'] <= 17.0)
    exact_c = 1.0 / coulomb_udot_loss_cgs(sol_coll['p_c'][m_c], 5e10)
    ratio_c = (sol_coll['F_alt_mean'][m_c] / sol_coll['F_alt_mean'][m_c][-1]) / (exact_c / exact_c[-1])
    coll_err = float(np.max(np.abs(ratio_c - 1.0)))
    print(f"  Pure Coulomb homogeneous limit (Nu=640): max rel err = {coll_err:.3%}")
    out['limiting_cases']['pure_coulomb'] = {'max_rel_err': coll_err}

    # 3. GRID CONVERGENCE TABLE (+ one size beyond production 400x320 -> 800x640)
    print("\n=== 3. 1D PDE GRID CONVERGENCE TABLE (QLT + Coulomb n=3e9, r_s=2.5, G_cs=1.5) ===")
    for Ny, Nu in [(100, 80), (200, 160), (400, 320), (800, 640)]:
        t0 = time.time()
        sol = solve_1d_parker_pde(
            Ny=Ny, Nu=Nu, L_alt_cm=1.5e9, L_cs_cm=6.0e9, u1_cgs=1.5e8,
            r_s=2.5, Gamma_cs=1.5, Gamma_alt=0.2, beta_esc=0.3,
            kappa_mode='qlt', Pe1_0=30.0, E0_keV=10.0, u_min=-1.0, u_max=3.8,
            n_cs_cgs=3.0e9, n_alt_cgs=3.0e9, inj_mode='cs_uniform', upper_bc='open'
        )
        dt_s = time.time() - t0
        row = {
            'Ny': Ny, 'Nu': Nu, 'wall_s': round(dt_s, 3),
            'f_base_30keV': float(np.interp(30.0, sol['E_c'], sol['f_base_gross_E'])),
            'f_base_100keV': float(np.interp(100.0, sol['E_c'], sol['f_base_gross_E'])),
            'f_base_300keV': float(np.interp(300.0, sol['E_c'], sol['f_base_gross_E'])),
            'Rn_100keV': float(np.interp(100.0, sol['E_c'], sol['R_n'])),
            'delta_ALT_40_300': fit_energy_index(sol['E_c'], sol['F_alt_mean'], sol['p_c'], 40.0, 300.0),
            'delta_CS_40_300': fit_energy_index(sol['E_c'], sol['F_cs_mean'], sol['p_c'], 40.0, 300.0),
            'sum_rule_err_E': sol['sum_rule_err_E'],
        }
        out['convergence_1d'].append(row)
        print(f"  {Ny:4d}x{Nu:3d} ({dt_s:5.2f}s): F_base(30,100,300)=({row['f_base_30keV']:.4f},{row['f_base_100keV']:.4f},{row['f_base_300keV']:.4f}), "
              f"Rn(100)={row['Rn_100keV']:.3f}, dALT={row['delta_ALT_40_300']:.4f}, dCS={row['delta_CS_40_300']:.4f}, sum_err={row['sum_rule_err_E']:.2e}")

    # 4. SYSTEMATIC REGIME DIAGRAM (csv)
    print("\n=== 4. COMPUTING DIMENSIONLESS REGIME MAP (r_s x Gamma_cs x Pe1_0 x beta_esc) ===")
    csv_rows = []
    for r_s in [1.0, 1.3, 1.8, 2.5, 3.2]:
        for G_cs in [0.5, 1.5, 3.0]:
            for Pe1_0 in [2.0, 5.0, 15.0, 50.0]:
                for beta_esc in [0.1, 0.3, 1.0]:
                    sol = solve_1d_parker_pde(
                        Ny=240, Nu=200, r_s=r_s, Gamma_cs=G_cs, Gamma_alt=0.2, beta_esc=beta_esc,
                        kappa_mode='qlt', Pe1_0=Pe1_0, E0_keV=10.0, u_min=-0.5, u_max=3.5,
                        n_cs_cgs=0.0, n_alt_cgs=0.0, inj_mode='cs_uniform', upper_bc='open'
                    )
                    Pe2_100 = (Pe1_0 / (p_to_beta_v(E_keV_to_p(100.0))/p_to_beta_v(E_keV_to_p(10.0)))**(4/3)) * 0.25 / r_s
                    Pe1_100 = Pe1_0 / (p_to_beta_v(E_keV_to_p(100.0))/p_to_beta_v(E_keV_to_p(10.0)))**(4/3)
                    ana = analytical_eigenvalue_and_attribution(Pe1_100, G_cs, r_s, Pe2_100, 0.2, beta_esc, 'open')
                    f30 = float(np.interp(30.0, sol['E_c'], sol['f_base_gross_E']))
                    f100 = float(np.interp(100.0, sol['E_c'], sol['f_base_gross_E']))
                    f300 = float(np.interp(300.0, sol['E_c'], sol['f_base_gross_E']))
                    Rn30 = float(np.interp(30.0, sol['E_c'], sol['R_n']))
                    Rn100 = float(np.interp(100.0, sol['E_c'], sol['R_n']))
                    dALT = fit_energy_index(sol['E_c'], sol['F_alt_mean'], sol['p_c'], 30.0, 300.0)
                    dCS = fit_energy_index(sol['E_c'], sol['F_cs_mean'], sol['p_c'], 30.0, 300.0)
                    csv_rows.append({
                        'r_s': r_s, 'Gamma_cs': G_cs, 'Pe1_0': Pe1_0, 'beta_esc': beta_esc,
                        'Pe1_100keV': round(Pe1_100, 3),
                        'f_base_30keV': round(f30, 4), 'f_base_100keV': round(f100, 4), 'f_base_300keV': round(f300, 4),
                        'F_base_ana_100keV': round(ana['F_base'], 4) if np.isfinite(ana['F_base']) else None,
                        'Rn_30keV': round(Rn30, 3), 'Rn_100keV': round(Rn100, 3),
                        'delta_ALT': round(dALT, 3) if np.isfinite(dALT) else None,
                        'delta_CS': round(dCS, 3) if np.isfinite(dCS) else None,
                        'Delta_delta_CS_minus_ALT': round(dCS - dALT, 3) if (np.isfinite(dCS) and np.isfinite(dALT)) else None,
                        'trapping_illusion_100keV': bool((f100 < 0.5) and (Rn100 > 3.0)),
                    })

    csv_path = os.path.join(out_dir, 'regime_map_1d.csv')
    with open(csv_path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)
    n_ill = sum(1 for r in csv_rows if r['trapping_illusion_100keV'])
    print(f"  Wrote {len(csv_rows)} regime points to {csv_path} ({n_ill} in Trapping-Illusion zone: F_base<0.5 yet Rn>3)")

    # 5. COULOMB COLLISIONALITY SWEEP (n_e from 0 to 3e10 cm^-3)
    print("\n=== 5. COULOMB LOSS EFFECT ON CS vs ALT/TS DOMINANCE ===")
    p30 = E_keV_to_p(30.0)
    rel_fac_30 = 1.0 + 1.0 / np.sqrt(1.0 + p30 * p30)  # exact relativistic |dE/dt|/E / (L(p)/p) = 1 + 1/gamma
    for regime_name, r_s, G_cs, G_alt in [
        ('Coherent_TS_r2.5', 2.5, 1.5, 0.2),
        ('Weak_TS_r1.4',     1.4, 2.0, 0.4),
        ('No_TS_TurbCS',     1.0, 2.5, 0.6),   # C_ALT / C_CS = (0.6/15)/(2.5/60) = 0.96 < 1
        ('No_TS_StrongALT',  1.0, 0.8, 1.2),   # C_ALT / C_CS = (1.2/15)/(0.8/60) = 6.00 > 1
    ]:
        c_ratio = (G_alt / 1.5e9) / max(G_cs / 6.0e9, 1e-30) / r_s
        for n_e in [0.0, 1e9, 3e9, 1e10, 3e10]:
            sol = solve_1d_parker_pde(
                Ny=400, Nu=320, L_alt_cm=1.5e9, L_cs_cm=6.0e9, u1_cgs=1.5e8,
                r_s=r_s, Gamma_cs=G_cs, Gamma_alt=G_alt, beta_esc=0.3,
                kappa_mode='qlt', Pe1_0=30.0, E0_keV=10.0, u_min=-1.2, u_max=3.8,
                n_cs_cgs=n_e, n_alt_cgs=n_e, inj_mode='cs_uniform', upper_bc='open'
            )
            # Exact relativistic collisionality number Lambda_coll(30 keV) = (L_cs/u1) * |dE/dt|/E
            Lam30 = (6.0e9 / 1.5e8) * rel_fac_30 * coulomb_udot_loss_cgs(p30, n_e)
            dALT_v = fit_energy_index(sol['E_c'], sol['F_alt_mean'], sol['p_c'], 40.0, 200.0)
            dCS_v = fit_energy_index(sol['E_c'], sol['F_cs_mean'], sol['p_c'], 40.0, 200.0)
            row = {
                'regime': regime_name, 'C_alt_over_C_cs': round(float(c_ratio), 3),
                'n_e_cgs': n_e, 'Lambda_coll_30keV': round(float(Lam30), 3),
                'f_base_25keV': round(float(np.interp(25.0, sol['E_c'], sol['f_base_gross_E'])), 4),
                'f_base_50keV': round(float(np.interp(50.0, sol['E_c'], sol['f_base_gross_E'])), 4),
                'f_base_100keV': round(float(np.interp(100.0, sol['E_c'], sol['f_base_gross_E'])), 4),
                'f_base_300keV': round(float(np.interp(300.0, sol['E_c'], sol['f_base_gross_E'])), 4),
                'Rn_50keV': round(float(np.interp(50.0, sol['E_c'], sol['R_n'])), 3),
                'Rn_100keV': round(float(np.interp(100.0, sol['E_c'], sol['R_n'])), 3),
                'coll_loss_ratio_50keV': round(float(np.interp(50.0, sol['E_c'], sol['coll_loss_ratio'])), 4),
                'delta_ALT_40_200': round(dALT_v, 3) if np.isfinite(dALT_v) else None,
                'delta_CS_40_200': round(dCS_v, 3) if np.isfinite(dCS_v) else None,
            }
            out['coulomb_sweep'].append(row)
            print(f"  {regime_name:16s} n={n_e:7.1e} (Lam30={Lam30:5.2f}): "
                  f"F_base(25,50,100,300)=({row['f_base_25keV']:.3f},{row['f_base_50keV']:.3f},{row['f_base_100keV']:.3f},{row['f_base_300keV']:.3f}), "
                  f"Rn(50)={row['Rn_50keV']:.2f}, dALT={row['delta_ALT_40_200']}, dCS={row['delta_CS_40_200']}")

    # 6. PLACEMENT OF PUBLISHED 2021-2026 BENCHMARK STUDIES ONTO THE REGIME MAP
    # Uses exact published (B_0, n_0, kappa_par(10 keV)) where stated in the opened papers;
    # 1D effective transport parameters (L_alt, L_cs, r_s, Gamma_cs, Gamma_alt, beta_esc) are explicitly documented.
    print("\n=== 6. QUANTITATIVE BENCHMARK PLACEMENT (Chen+21, Li+25, Ren+26, Seo+26) ===")
    benchmarks = [
        # (name, L_alt, L_cs, u1, k10_explicit_or_None, B_G, Lc_cm, sigma2, r_s, G_cs, G_alt, beta_esc, n_col_model, n_real_corona)
        ('Li_2025_2508.12990',   2.0e9, 7.0e9, 0.8e8, None,     9.9, 1.0e8, 1.0, 2.3, 0.7, 0.25, 0.25, 0.0,    2.5e8),
        ('Ren_2026_2609.02151',  2.0e9, 6.0e9, 0.8e8, None,    20.0, 0.5e8, 1.0, 1.0, 1.2, 1.20, 0.25, 0.0,    1.0e9),
        # Seo+2026 (2611.06763 Sec. II.2): L0=300 Mm, B0=50 G, n0=2.5e9 cm^-3, VA0=2181 km/s, kappa_par(10 keV)=6.1e-5*L0*VA0=3.991e14 cm^2/s
        ('Seo_2026_2611.06763',  1.2e9, 5.0e9, 1.5e8, 3.991e14,50.0, 1.0e8, 1.0, 2.6, 1.4, 0.20, 0.15, 0.0,    2.5e9),
        # Chen+2021 (2102.05173 Sec. IV): B=845 G, n_th=2.4e10 cm^-3, v_A~1e4 km/s (1D-effective outflow u1=3e8 cm/s, Lc=0.5 Mm)
        ('Chen_2021_SOL20170910',1.5e9, 4.0e9, 3.0e8, None,   845.0, 0.5e8, 1.0, 2.5, 1.2, 0.40, 0.20, 2.4e10, 2.4e10),
        ('HighBg_Confined_CSdom',1.5e9, 6.0e9, 1.0e8, None,    30.0, 1.0e8, 0.5, 1.1, 2.2, 0.15, 0.15, 5.0e8,  5.0e8),
    ]
    for bname, La, Lc_cs, u1, k10_exp, B_G, Lc_turb, sig2, r_s, G_cs, G_alt, beta, n_mod, n_real in benchmarks:
        k10 = float(k10_exp) if k10_exp is not None else float(qlt_kappa_par_cgs(E_keV_to_p(10.0), B_G, Lc_turb, sig2))
        Pe10 = u1 * Lc_cs / k10
        res_b = {'Pe1_10keV': round(float(Pe10), 2), 'kappa1_10keV_cgs': float(k10),
                 'B_G': B_G, 'u1_cgs': u1, 'r_s': r_s, 'Gamma_cs': G_cs, 'Gamma_alt': G_alt, 'beta_esc': beta}
        for tag, n_use in [('as_modeled', n_mod), ('with_real_Coulomb', n_real)]:
            sol = solve_1d_parker_pde(
                Ny=400, Nu=320, L_alt_cm=La, L_cs_cm=Lc_cs, u1_cgs=u1,
                r_s=r_s, Gamma_cs=G_cs, Gamma_alt=G_alt, beta_esc=beta,
                kappa_mode='qlt', kappa1_0_cgs=k10, E0_keV=10.0, u_min=-1.2, u_max=3.8,
                n_cs_cgs=n_use, n_alt_cgs=n_use, inj_mode='cs_uniform', upper_bc='open'
            )
            dA_b = fit_energy_index(sol['E_c'], sol['F_alt_mean'], sol['p_c'], 30.0, 300.0)
            dC_b = fit_energy_index(sol['E_c'], sol['F_cs_mean'], sol['p_c'], 30.0, 300.0)
            res_b[tag] = {
                'n_e_cgs': n_use,
                'f_base_30keV': round(float(np.interp(30.0, sol['E_c'], sol['f_base_gross_E'])), 4),
                'f_base_100keV': round(float(np.interp(100.0, sol['E_c'], sol['f_base_gross_E'])), 4),
                'f_base_300keV': round(float(np.interp(300.0, sol['E_c'], sol['f_base_gross_E'])), 4),
                'Rn_100keV': round(float(np.interp(100.0, sol['E_c'], sol['R_n'])), 2),
                'delta_ALT_30_300': round(dA_b, 2) if np.isfinite(dA_b) else None,
                'delta_CS_30_300': round(dC_b, 2) if np.isfinite(dC_b) else None,
            }
        out['benchmarks_2021_2026'][bname] = res_b
        am = res_b['as_modeled']; rc = res_b['with_real_Coulomb']
        print(f"  {bname:22s} (Pe10={Pe10:7.1f}, r_s={r_s}):")
        print(f"    as_modeled  (n={n_mod:6.1e}): F_base(30,100,300)=({am['f_base_30keV']:.3f},{am['f_base_100keV']:.3f},{am['f_base_300keV']:.3f}), Rn100={am['Rn_100keV']:.1f}, dALT={am['delta_ALT_30_300']}, dCS={am['delta_CS_30_300']}")
        print(f"    real_Coulomb(n={n_real:6.1e}): F_base(30,100,300)=({rc['f_base_30keV']:.3f},{rc['f_base_100keV']:.3f},{rc['f_base_300keV']:.3f}), Rn100={rc['Rn_100keV']:.1f}, dALT={rc['delta_ALT_30_300']}, dCS={rc['delta_CS_30_300']}")

    out['wall_time_s'] = round(time.time() - t_start, 2)
    json_path = os.path.join(out_dir, 'pillar1_results.json')
    with open(json_path, 'w') as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nDone in {out['wall_time_s']}s. Saved {json_path}")


if __name__ == '__main__':
    main()
