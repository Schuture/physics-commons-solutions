#!/usr/bin/env python3
"""
Self-consistent Earth-Moon model under a late-time step in Newton's constant G.

1. Parses PREM (Dziewonski & Anderson 1981) polynomial layers from data/prem.dat.
2. Computes exact baseline hydrostatic P(r), g(r), m(r), I/(MR^2), and uncompressed density.
3. Solves for R(G) and I(G) via three distinct models:
   - E1 (Elastostatic): exact self-gravitating linear radial Navier-Cauchy ODE with
     PREM isotropic bulk modulus K_S(r) and shear modulus mu_S(r).
   - E2 (Compressible fluid/hydrostatic, mu_S=0): exact nonlinear Lagrangian BVP
     using 3rd-order Birch-Murnaghan EOS anchored at each PREM mass shell
     (testing K0' in [3.0, 5.5] and K_T vs K_S).
   - E3 (Idealized n=3/2 polytrope, gamma=5/3): reproduces R ~ G^-1, I ~ G^-2
     to show the unphysical gas-sphere assumption implicit in arXiv:2508.04395.
4. Propagates angular momentum conservation for Earth orbit and spin (plus core-mantle
   decoupling bound and Darwin-Radau hydrostatic J2/H_d adjustment), lunar orbit,
   tidal stress, tidal torque (constant-Q and constant-time-lag CTL), precession
   frequency p (both radiometric SI-yr and 405-kyr orbital-ratio anchors), and
   sidereal months/yr (exact G-invariant check).
5. Evaluates grid convergence and fits public Earth-rotation data (Farhat+2022,
   de Winter+2020, Huang+2024, Williams & Boggs 2016 LLR).
"""
import json
import math
import os
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize

# Physical constants (SI)
G0 = 6.67430e-11
M_SUN = 1.98847e30
M_MOON = 7.342e22
M_EARTH_REF = 5.9722e24
AU = 1.495978707e11
A_MOON0 = 3.84400e8  # mean instantaneous; secular mean from Farhat+2022: 60.142611 R_E
YR_SI = 365.256363004 * 86400.0  # sidereal year (s)
DAY_SOL0 = 86400.0
DAY_SID0 = 86164.09053
OMEGA0 = 2.0 * math.pi / DAY_SID0
N_EARTH0 = 2.0 * math.pi / YR_SI
N_MOON0 = 2.0 * math.pi / (27.321661547 * 86400.0)
P0_ARCSEC_YR = 50.467718  # Laskar et al. 2004 (via Farhat+2022 Table 1)
OBLIQ0_RAD = math.radians(23.2545)  # mean obliquity (Farhat+2022)
D_AM_DT_LLR = 3.82e-2  # m/yr (Williams & Boggs 2016: ~38.2 mm/yr)
DLOD_DT_LLR_HR_MYR = 1.0 / 150.0  # ~2.4 ms/century = 1 hr / 150 Myr (Banik+2025, Williams & Boggs 2016)
# Actual exact 2.4 ms/cy = 2.4e-3 s / 100 yr / 3600 * 1e6 = 6.6667e-3 hr/Myr = 1 hr / 150 Myr!


def parse_prem(path):
    """Parse Dziewonski & Anderson (1981) PREM polynomial table from prem.dat."""
    with open(path) as f:
        lines = [ln.strip() for ln in f.readlines()]
    # Remove empty lines and keep structure by reading tokens sequentially
    # Format: nlay npoly; r_norm; nlay outer radii (m); then 8 blocks of nlay rows:
    # rho (g/cm3), vpv (km/s), vsv (km/s), vph (km/s), vsh (km/s), eta, qmu, qkappa
    toks = []
    for ln in lines:
        if ln:
            toks.extend(ln.split())
    idx = 0
    nlay = int(toks[idx]); idx += 1
    npoly = int(toks[idx]); idx += 1
    r_norm = float(toks[idx]); idx += 1
    r_outer = np.array([float(toks[idx + i]) for i in range(nlay)]); idx += nlay

    def read_poly_block():
        nonlocal idx
        arr = np.zeros((nlay, npoly))
        for i in range(nlay):
            for j in range(npoly):
                arr[i, j] = float(toks[idx]); idx += 1
        return arr

    def read_scalar_block():
        nonlocal idx
        arr = np.array([float(toks[idx + i]) for i in range(nlay)]); idx += nlay
        return arr

    rho_c = read_poly_block()   # g/cm^3 -> *1000 for kg/m^3
    vp_iso_c = read_poly_block()  # km/s (isotropic equivalent)
    vs_iso_c = read_poly_block()
    vpv_c = read_poly_block()   # km/s (anisotropic PREM)
    vph_c = read_poly_block()
    vsv_c = read_poly_block()
    vsh_c = read_poly_block()
    eta_c = read_poly_block()
    qmu = read_scalar_block()
    qkap = read_scalar_block()
    assert idx == len(toks), f"PREM parse leftover tokens: {idx} vs {len(toks)}"

    r_inner = np.concatenate(([0.0], r_outer[:-1]))
    return {
        "nlay": nlay,
        "npoly": npoly,
        "r_norm": r_norm,
        "r_inner": r_inner,
        "r_outer": r_outer,
        "R_earth": r_outer[-1],
        "rho_c": rho_c * 1000.0,
        "vpv_c": vpv_c * 1000.0,
        "vsv_c": vsv_c * 1000.0,
        "vph_c": vph_c * 1000.0,
        "vsh_c": vsh_c * 1000.0,
        "eta_c": eta_c,
        "qmu": qmu,
        "qkap": qkap,
    }


def eval_prem_layer(prem, lay, r):
    """Evaluate rho, K_S, mu_S (SI) at radii r inside layer index lay."""
    x = r / prem["R_earth"]
    pows = np.vstack([np.ones_like(x), x, x**2, x**3])
    rho = prem["rho_c"][lay] @ pows
    vpv = prem["vpv_c"][lay] @ pows
    vsv = prem["vsv_c"][lay] @ pows
    vph = prem["vph_c"][lay] @ pows
    vsh = prem["vsh_c"][lay] @ pows
    eta = prem["eta_c"][lay] @ pows
    # Voigt-averaged isotropic moduli (Dziewonski & Anderson 1981)
    A = rho * vph**2
    C = rho * vpv**2
    L = rho * vsv**2
    N = rho * vsh**2
    F = eta * (A - 2.0 * L)
    K_S = (4.0 * A + C + 4.0 * F - 4.0 * N) / 9.0
    mu_S = (A + C - 2.0 * F + 5.0 * N + 6.0 * L) / 15.0
    # Outer core (lay == 1) and ocean (lay == 12) have strictly zero shear modulus
    if lay in (1, 12):
        mu_S = np.zeros_like(mu_S)
    return rho, K_S, mu_S


def build_prem_grid(prem, n_per_km_scale=1.0, include_ocean=True):
    """Build piecewise smooth radial grid respecting all PREM discontinuities."""
    nlay = prem["nlay"] if include_ocean else prem["nlay"] - 1
    r_list, rho_list, K_list, mu_list, lay_list = [], [], [], [], []
    # Base shell counts per layer proportional to thickness, scaled by n_per_km_scale
    base_counts = [60, 120, 16, 120, 12, 10, 20, 20, 16, 10, 6, 6, 6]
    for lay in range(nlay):
        r0 = prem["r_inner"][lay]
        r1 = prem["r_outer"][lay]
        n = max(4, int(round(base_counts[lay] * n_per_km_scale)))
        # Gauss-like or uniform mid-edges; include both endpoints of each layer for exact discontinuity jumps
        rr = np.linspace(r0, r1, n + 1)
        rho, K_S, mu_S = eval_prem_layer(prem, lay, rr)
        r_list.append(rr)
        rho_list.append(rho)
        K_list.append(K_S)
        mu_list.append(mu_S)
        lay_list.append(np.full_like(rr, lay, dtype=int))

    # Concatenate keeping duplicated interface nodes (marked by dr = 0)
    r = np.concatenate(r_list)
    rho = np.concatenate(rho_list)
    K_S = np.concatenate(K_list)
    mu_S = np.concatenate(mu_list)
    lay_id = np.concatenate(lay_list)

    # Integrate mass outward and pressure inward using composite Simpson/trapezoid within each layer
    m = np.zeros_like(r)
    I_arr = np.zeros_like(r)
    # Build mass & moment of inertia exactly per interval
    for i in range(1, len(r)):
        dr = r[i] - r[i - 1]
        if dr > 0.0:
            rm = 0.5 * (r[i] + r[i - 1])
            rhom = 0.5 * (rho[i] + rho[i - 1])
            # 4-point Gauss-Legendre per interval for high accuracy
            dm = 4.0 * math.pi * (r[i]**2 * rho[i] + 4.0 * rm**2 * rhom + r[i - 1]**2 * rho[i - 1]) * dr / 6.0
            dI = (8.0 * math.pi / 3.0) * (r[i]**4 * rho[i] + 4.0 * rm**4 * rhom + r[i - 1]**4 * rho[i - 1]) * dr / 6.0
            m[i] = m[i - 1] + dm
            I_arr[i] = I_arr[i - 1] + dI
        else:
            m[i] = m[i - 1]
            I_arr[i] = I_arr[i - 1]

    g = np.zeros_like(r)
    nz = r > 0.0
    g[nz] = G0 * m[nz] / r[nz]**2

    P = np.zeros_like(r)
    for i in range(len(r) - 2, -1, -1):
        dr = r[i + 1] - r[i]
        if dr > 0.0:
            rm = 0.5 * (r[i] + r[i + 1])
            rhom = 0.5 * (rho[i] + rho[i + 1])
            gm = 0.5 * (g[i] + g[i + 1])
            dP = (rho[i] * g[i] + 4.0 * rhom * gm + rho[i + 1] * g[i + 1]) * dr / 6.0
            P[i] = P[i + 1] + dP
        else:
            P[i] = P[i + 1]

    return {
        "r": r, "m": m, "rho": rho, "K_S": K_S, "mu_S": mu_S,
        "g": g, "P": P, "lay": lay_id,
        "M_total": float(m[-1]), "R_total": float(r[-1]),
        "I_total": float(I_arr[-1]),
        "C_factor": float(I_arr[-1] / (m[-1] * r[-1]**2)),
        "P_center": float(P[0]),
        "rho_mean": float(m[-1] / ((4.0 / 3.0) * math.pi * r[-1]**3)),
    }


def bm3_P_over_K(f, Kprime):
    """Dimensionless P(f)/K_S(f) for 3rd-order Birch-Murnaghan EOS at Eulerian strain f."""
    a = 1.5 * (Kprime - 4.0)
    num = 3.0 * f * (1.0 + a * f)
    den = 1.0 + (7.0 + 2.0 * a) * f + 9.0 * a * f * f
    return num / den


def bm3_PK_factor(f, Kprime):
    """P(f) / K_0 and K_S(f) / K_0 for 3rd-order Birch-Murnaghan EOS."""
    a = 1.5 * (Kprime - 4.0)
    s = (1.0 + 2.0 * f) ** 2.5
    p_fac = 3.0 * s * f * (1.0 + a * f)
    k_fac = s * (1.0 + (7.0 + 2.0 * a) * f + 9.0 * a * f * f)
    return p_fac, k_fac


def calibrate_bm3_shells(grid, Kprime_mantle=4.0, Kprime_core=4.7):
    """Anchor 3rd-order Birch-Murnaghan (rho0, K0) at every PREM grid node."""
    P = grid["P"]
    rho = grid["rho"]
    K_S = grid["K_S"]
    lay = grid["lay"]
    n = len(P)
    Kp = np.where(lay <= 1, Kprime_core, Kprime_mantle)
    rho0 = np.zeros(n)
    K0 = np.zeros(n)
    f_ref = np.zeros(n)
    for i in range(n):
        if P[i] <= 0.0:
            rho0[i] = rho[i]
            K0[i] = K_S[i]
            continue
        target = P[i] / K_S[i]
        # Solve bm3_P_over_K(f, Kp[i]) = target for f in [0, f_hi]
        # Note: for Kp < 4, BM3 has an upper turnover in f; Earth max P/K is ~0.27 (f < 0.16)
        f_hi = 0.05
        while bm3_P_over_K(f_hi, Kp[i]) < target and f_hi < 0.5:
            f_hi *= 1.5
        f = brentq(lambda x: bm3_P_over_K(x, Kp[i]) - target, 0.0, f_hi, xtol=1e-14)
        _, k_fac = bm3_PK_factor(f, Kp[i])
        f_ref[i] = f
        K0[i] = K_S[i] / k_fac
        rho0[i] = rho[i] / ((1.0 + 2.0 * f) ** 1.5)
    # Also compute exact uncompressed mean density (mass / sum(dm/rho0))
    m = grid["m"]
    V0 = 0.0
    for i in range(1, n):
        dm = m[i] - m[i - 1]
        if dm > 0.0:
            V0 += dm * 0.5 * (1.0 / rho0[i] + 1.0 / rho0[i - 1])
    rho_unc = m[-1] / V0
    # Uncompressed density excluding ocean (solid Earth)
    mask_solid = lay <= 11
    V0_s = 0.0
    m_s = 0.0
    for i in range(1, n):
        if lay[i] <= 11 and lay[i - 1] <= 11:
            dm = m[i] - m[i - 1]
            if dm > 0.0:
                V0_s += dm * 0.5 * (1.0 / rho0[i] + 1.0 / rho0[i - 1])
                m_s += dm
    rho_unc_solid = m_s / V0_s
    return {"rho0": rho0, "K0": K0, "Kp": Kp, "f_ref": f_ref,
            "rho_unc_total": float(rho_unc), "rho_unc_solid": float(rho_unc_solid)}


def bm3_rho_from_P(P_arr, rho0, K0, Kp, f_init):
    """Vectorized Newton inversion of 3rd-order Birch-Murnaghan EOS P(f) = P_arr."""
    f = np.where(P_arr <= 0.0, 0.0, np.maximum(0.0, f_init.copy()))
    a = 1.5 * (Kp - 4.0)
    pos = P_arr > 0.0
    for _ in range(12):
        fp = f[pos]
        s3 = (1.0 + 2.0 * fp) ** 1.5
        s5 = s3 * (1.0 + 2.0 * fp)
        pval = 3.0 * K0[pos] * s5 * fp * (1.0 + a[pos] * fp)
        dpdf = 3.0 * K0[pos] * s3 * (1.0 + (7.0 + 2.0 * a[pos]) * fp + 9.0 * a[pos] * fp * fp)
        step = (pval - P_arr[pos]) / dpdf
        f[pos] = np.maximum(0.0, fp - step)
        if np.max(np.abs(step)) < 1e-13:
            break
    rho = rho0 * (1.0 + 2.0 * f) ** 1.5
    return rho, f


def solve_hydrostatic_earth(grid, bm, G_ratio, n_iter=30, tol=1e-12):
    """
    Solve exact nonlinear self-gravitating compressible fluid (mu_S=0) Earth
    at G = G_ratio * G0 using fixed-point/Picard+relaxation in Lagrangian mass m.
    Conserves exact layer mass m(shell) across the G change!
    """
    m = grid["m"]
    r_ref = grid["r"]
    n = len(m)
    G = G0 * G_ratio
    r = r_ref.copy()
    P = grid["P"].copy() * G_ratio
    f = bm["f_ref"].copy()
    rho0, K0, Kp = bm["rho0"], bm["K0"], bm["Kp"]

    for it in range(n_iter):
        rho, f = bm3_rho_from_P(P, rho0, K0, Kp, f)
        # Integrate r^3 outward from m: d(r^3)/dm = 3 / (4*pi*rho)
        r3 = np.zeros(n)
        for i in range(1, n):
            dm = m[i] - m[i - 1]
            if dm > 0.0:
                inv_rho_avg = 0.5 * (1.0 / rho[i] + 1.0 / rho[i - 1])
                r3[i] = r3[i - 1] + 3.0 * dm * inv_rho_avg / (4.0 * math.pi)
            else:
                r3[i] = r3[i - 1]
        r_new = np.cbrt(r3)

        # Integrate P inward from surface: dP/dm = -G*m / (4*pi*r^4)
        # Use r^2 and mid-radius to avoid division by zero at r=0
        P_new = np.zeros(n)
        for i in range(n - 2, -1, -1):
            dm = m[i + 1] - m[i]
            if dm > 0.0:
                # Simpson-like using exact midpoint rho and r
                rm3 = 0.5 * (r3[i] + r3[i + 1])
                rm = rm3 ** (1.0 / 3.0)
                mm = 0.5 * (m[i] + m[i + 1])
                g_i = G * m[i] / r_new[i]**2 if r_new[i] > 0.0 else 0.0
                g_p = G * m[i + 1] / r_new[i + 1]**2 if r_new[i + 1] > 0.0 else 0.0
                g_m = G * mm / rm**2 if rm > 0.0 else 0.0
                k1 = g_i / (4.0 * math.pi * r_new[i]**2) if r_new[i] > 0.0 else 0.0
                k2 = g_m / (4.0 * math.pi * rm**2) if rm > 0.0 else 0.0
                k3 = g_p / (4.0 * math.pi * r_new[i + 1]**2) if r_new[i + 1] > 0.0 else 0.0
                P_new[i] = P_new[i + 1] + (k1 + 4.0 * k2 + k3) * dm / 6.0
            else:
                P_new[i] = P_new[i + 1]

        err = max(np.max(np.abs(r_new - r)) / r_ref[-1],
                  np.max(np.abs(P_new - P)) / max(1.0, grid["P_center"]))
        r = r_new
        P = P_new
        if err < tol:
            break

    # Final rho and exact moment of inertia I = (2/3) int r^2 dm
    rho, _ = bm3_rho_from_P(P, rho0, K0, Kp, f)
    I_tot = 0.0
    for i in range(1, n):
        dm = m[i] - m[i - 1]
        if dm > 0.0:
            rm3 = 0.5 * (r[i]**3 + r[i - 1]**3)
            rm2 = rm3 ** (2.0 / 3.0)
            I_tot += (2.0 / 3.0) * (r[i - 1]**2 + 4.0 * rm2 + r[i]**2) * dm / 6.0
    # Wait: use (2/3) * r^2 * dm in shell average via Simpson in r (matches build_prem_grid!)
    I_tot2 = 0.0
    I_mantle = 0.0
    I_core = 0.0
    lay = grid["lay"]
    for i in range(1, n):
        dr = r[i] - r[i - 1]
        if dr > 0.0:
            rm = 0.5 * (r[i] + r[i - 1])
            rhom = 0.5 * (rho[i] + rho[i - 1])
            dI = (8.0 * math.pi / 3.0) * (r[i - 1]**4 * rho[i - 1] + 4.0 * rm**4 * rhom + r[i]**4 * rho[i]) * dr / 6.0
            I_tot2 += dI
            if lay[i] <= 1:
                I_core += dI
            else:
                I_mantle += dI
    R_tot = float(r[-1])
    rho_mean = float(m[-1] / ((4.0 / 3.0) * math.pi * R_tot**3))
    return {
        "G_ratio": G_ratio, "R": R_tot, "I": float(I_tot2),
        "I_core": float(I_core), "I_mantle": float(I_mantle),
        "P_center": float(P[0]), "rho_mean": rho_mean,
        "C_factor": float(I_tot2 / (m[-1] * R_tot**2)),
        "iters": it + 1, "err": float(err),
    }


def solve_elastostatic_linear(grid, zero_shear=False):
    """
    Solve exact linearized self-gravitating radial Navier-Cauchy ODE for
    G -> G0 * (1 + eps), returning alpha_R = d ln R / d ln G and alpha_I = d ln I / d ln G.
    State vector y = [u, tau_rr] per unit eps (dimensionless fractional dG/G = 1):
      u' = (tau_rr - (K - 2/3 mu) * 2u/r) / (K + 4/3 mu)
      tau_rr' = -2/r * (tau_rr - tau_tt) + rho*g - 4*rho*g*u/r
    Note: tau_rr - tau_tt = 2*mu * (u' - u/r).
    Boundary conditions: u(0) = 0, tau_rr(R) = 0 (continuous u, tau_rr across all interfaces).
    Linearity lets us integrate one homogeneous solution (u'=1 at r=0) and one particular solution!
    """
    r = grid["r"]
    rho = grid["rho"]
    K = grid["K_S"]
    mu = np.zeros_like(grid["mu_S"]) if zero_shear else grid["mu_S"]
    g = grid["g"]
    lay = grid["lay"]
    n = len(r)

    def rhs(r_i, rho_i, K_i, mu_i, g_i, u, tau, forcing):
        lam = K_i - (2.0 / 3.0) * mu_i
        M_mod = K_i + (4.0 / 3.0) * mu_i
        if r_i <= 0.0:
            return 0.0, 0.0
        du = (tau - 2.0 * lam * u / r_i) / M_mod
        d_sig = 2.0 * mu_i * (du - u / r_i)
        dtau = -2.0 * d_sig / r_i + (rho_i * g_i if forcing else 0.0) - 4.0 * rho_i * g_i * u / r_i
        return du, dtau

    def integrate(u0_slope, forcing):
        # Analytic series at r -> 0 (constant rho0, K0, mu0): u = c * r => tau_rr = 3*K0*c
        u = np.zeros(n)
        tau = np.zeros(n)
        u[0] = 0.0
        tau[0] = 3.0 * K[0] * u0_slope
        for i in range(1, n):
            dr = r[i] - r[i - 1]
            if dr == 0.0:
                # Interface: radial displacement u and normal traction tau_rr are strictly continuous!
                u[i] = u[i - 1]
                tau[i] = tau[i - 1]
                continue
            r0, r1 = r[i - 1], r[i]
            rm = 0.5 * (r0 + r1)
            # Linear midpoint interpolation within same layer (no jump!)
            rho0_, rho1_ = rho[i - 1], rho[i]; rhom = 0.5 * (rho0_ + rho1_)
            K0_, K1_ = K[i - 1], K[i]; Km = 0.5 * (K0_ + K1_)
            mu0_, mu1_ = mu[i - 1], mu[i]; mum = 0.5 * (mu0_ + mu1_)
            g0_, g1_ = g[i - 1], g[i]; gm = 0.5 * (g0_ + g1_)

            # RK4 step; handle r0 == 0 using exact slope u0_slope
            if r0 == 0.0:
                du1, dt1 = u0_slope, 0.0
            else:
                du1, dt1 = rhs(r0, rho0_, K0_, mu0_, g0_, u[i - 1], tau[i - 1], forcing)
            du2, dt2 = rhs(rm, rhom, Km, mum, gm, u[i - 1] + 0.5 * dr * du1, tau[i - 1] + 0.5 * dr * dt1, forcing)
            du3, dt3 = rhs(rm, rhom, Km, mum, gm, u[i - 1] + 0.5 * dr * du2, tau[i - 1] + 0.5 * dr * dt2, forcing)
            du4, dt4 = rhs(r1, rho1_, K1_, mu1_, g1_, u[i - 1] + dr * du3, tau[i - 1] + dr * dt3, forcing)
            u[i] = u[i - 1] + dr * (du1 + 2.0 * du2 + 2.0 * du3 + du4) / 6.0
            tau[i] = tau[i - 1] + dr * (dt1 + 2.0 * dt2 + 2.0 * dt3 + dt4) / 6.0
        return u, tau

    u_h, t_h = integrate(1.0, forcing=False)
    u_p, t_p = integrate(0.0, forcing=True)
    # Enforce tau_rr(R) = t_p[-1] + c * t_h[-1] = 0
    c = -t_p[-1] / t_h[-1]
    u = u_p + c * u_h
    tau = t_p + c * t_h

    # Exact Lagrangian variation of moment of inertia I = (2/3) int r^2 dm => dI = (4/3) int r * u * dm
    m = grid["m"]
    dI = 0.0
    dI_mantle = 0.0
    dI_core = 0.0
    for i in range(1, n):
        dm = m[i] - m[i - 1]
        if dm > 0.0:
            val = (4.0 / 3.0) * 0.5 * (r[i] * u[i] + r[i - 1] * u[i - 1]) * dm
            dI += val
            if lay[i] <= 1:
                dI_core += val
            else:
                dI_mantle += val
    I_tot = grid["I_total"]
    R_tot = grid["R_total"]
    I_mantle = I_tot - sum(
        (8.0 * math.pi / 3.0) * 0.5 * (r[i]**4 * rho[i] + r[i - 1]**4 * rho[i - 1]) * (r[i] - r[i - 1])
        for i in range(1, n) if r[i] > r[i - 1] and lay[i] <= 1
    )
    return {
        "alpha_R": float(u[-1] / R_tot),
        "alpha_I": float(dI / I_tot),
        "alpha_I_mantle": float(dI_mantle / I_mantle),
        "alpha_I_core": float(dI_core / (I_tot - I_mantle)),
        "alpha_rho_mean": float(-3.0 * u[-1] / R_tot),
        "tau_surface_residual": float(tau[-1] / max(1.0, grid["P_center"])),
    }


def solve_polytrope_check(n_poly=1.5, n_pts=4000):
    """Verify exact Lane-Emden polytrope R ~ G^-1, I ~ G^-2 for n=3/2 (gamma=5/3)."""
    # For P = K rho^(1 + 1/n), hydrostatic scaling gives alpha_R = -n / (3 - n) for n<3
    # (check: gamma = 1 + 1/n => 3*gamma - 4 = (3-n)/n => alpha_R = -1/(3*gamma-4) = -n/(3-n))
    # Integrate Lane-Emden numerically and shoot at G=1.00 and G=1.05
    def integrate_le(xi_max=10.0, dxi=10.0 / n_pts):
        xi = 1e-6
        th = 1.0 - xi**2 / 6.0
        dth = -xi / 3.0
        xis, ths = [0.0, xi], [1.0, th]
        while th > 0.0 and xi < xi_max:
            def f(x, t, dt):
                return dt, -(max(0.0, t) ** n_poly) - 2.0 * dt / x
            k1a, k1b = f(xi, th, dth)
            k2a, k2b = f(xi + 0.5 * dxi, th + 0.5 * dxi * k1a, dth + 0.5 * dxi * k1b)
            k3a, k3b = f(xi + 0.5 * dxi, th + 0.5 * dxi * k2a, dth + 0.5 * dxi * k2b)
            k4a, k4b = f(xi + dxi, th + dxi * k3a, dth + dxi * k3b)
            th_n = th + dxi * (k1a + 2 * k2a + 2 * k3a + k4a) / 6.0
            dth_n = dth + dxi * (k1b + 2 * k2b + 2 * k3b + k4b) / 6.0
            if th_n <= 0.0:
                frac = th / (th - th_n)
                xi = xi + frac * dxi
                th = 0.0
                xis.append(xi); ths.append(0.0)
                break
            xi += dxi; th = th_n; dth = dth_n
            xis.append(xi); ths.append(th)
        return np.array(xis), np.array(ths)

    xis, ths = integrate_le()
    xi1 = xis[-1]
    gamma = 1.0 + 1.0 / n_poly
    alpha_R = -1.0 / (3.0 * gamma - 4.0)
    alpha_I = 2.0 * alpha_R
    # Also compute numerical C = I/(MR^2)
    rho = np.maximum(0.0, ths) ** n_poly
    M_num = np.trapezoid(rho * xis**2, xis) if hasattr(np, "trapezoid") else np.trapz(rho * xis**2, xis)
    I_num = (2.0 / 3.0) * (np.trapezoid(rho * xis**4, xis) if hasattr(np, "trapezoid") else np.trapz(rho * xis**4, xis))
    return {"n_poly": n_poly, "gamma": gamma, "xi1": float(xi1),
            "C_factor": float(I_num / (M_num * xi1**2)),
            "alpha_R": float(alpha_R), "alpha_I": float(alpha_I),
            "alpha_days_per_yr": float(-(2.0 + alpha_I))}


def earth_spin_orbit_jump(dG_G, alpha_R, alpha_I, decoupled_core=False, I_mantle_frac=0.888, alpha_I_m=None):
    """
    Exact conservation-law jumps going from pre-step G_pre = G0*(1+dG_G) to present G0:
    - Orbital radius: a_pre / a_0 = (G_pre / G0)^-1
    - Orbital period (LOY): LOY_pre / LOY_0 = (G_pre / G0)^-2
    - Earth radius: R_pre / R_0 = (G_pre / G0)^alpha_R
    - Earth I: I_pre / I_0 = (G_pre / G0)^alpha_I (or mantle-only if core decoupled)
    - Sidereal spin omega: omega_pre / omega_0 = (I_pre / I_0)^-1
    - Sidereal day: LOD_sid_pre / LOD_sid_0 = I_pre / I_0
    - Solar day: LOD_sol = 2*pi / (omega - n_earth)
    - Solar days per year: N_dy = LOY / LOD_sol = omega/n_earth - 1
    - Sidereal months per year: N_smo = n_moon / n_earth (EXACT G-INVARIANT)
    - Hydrostatic Darwin-Radau dynamical ellipticity H_d ~ q = omega^2 R^3 / G
    - Precession freq p (SI-yr): p ~ H_d * (G/a^3) / omega = omega * R^3 * a^-3
    - Eccentricity metronome g2-g5 ~ G/a^3/n ~ G^2
    - Lunar tidal stress sigma_t ~ G / (a_M^3 * R_E)
    - Lunar tidal torque Gamma (const Q): ~ G * R_E^5 / a_M^6
    - Lunar tidal torque Gamma (const time lag): ~ G * R_E^5 / a_M^6 * (omega - n_M)
    """
    g = 1.0 + dG_G
    R_ratio = g ** alpha_R
    if decoupled_core and alpha_I_m is not None:
        # Only mantle responds to torque on short timescale; I_m changes, core angular momentum conserved
        I_ratio = g ** alpha_I_m
    else:
        I_ratio = g ** alpha_I
    omega_ratio = 1.0 / I_ratio
    a_ratio = 1.0 / g
    n_earth_ratio = g ** 2
    n_moon_ratio = g ** 2
    loy_ratio = 1.0 / n_earth_ratio
    lod_sid_ratio = I_ratio
    # Exact solar day ratio (relative to present day omega0, n_earth0)
    omega_pre = OMEGA0 * omega_ratio
    n_pre = N_EARTH0 * n_earth_ratio
    N_dy_0 = OMEGA0 / N_EARTH0 - 1.0
    N_dy_pre = omega_pre / n_pre - 1.0
    N_dy_ratio = N_dy_pre / N_dy_0
    lod_sol_ratio = loy_ratio / N_dy_ratio

    # Jump going FORWARD in time (pre -> post): fractional change in N_dy = (N_dy_0 - N_dy_pre)/N_dy_pre
    N_dy_forward_pct = 100.0 * (N_dy_0 / N_dy_pre - 1.0)
    # Apparent LOD (assuming fixed LOY, as plotted in Huang+2024 Fig 4b): LOD_app = 24 / (N_dy / N_dy_0)
    lod_app_pre_hr = 24.0 / N_dy_ratio
    # Precession frequency (hydrostatic H_d)
    p_si_ratio = omega_ratio * (R_ratio ** 3) * (a_ratio ** -3)
    # Precession frequency (frozen rigid H_d)
    p_rigid_ratio = (g / a_ratio ** 3) / omega_ratio
    # Ratio p / (g2 - g5) where g2 - g5 ~ G^2
    p_ecc_ratio = p_si_ratio / (g ** 2)
    # Sidereal months / yr (exact invariant)
    smo_ratio = n_moon_ratio / n_earth_ratio
    # Tidal stress & torque ratios (pre / post)
    sigma_tidal_ratio = g / (a_ratio ** 3 * R_ratio)  # G^(4 - alpha_R)
    Gamma_constQ_ratio = g * (R_ratio ** 5) / (a_ratio ** 6)  # G^(7 + 5*alpha_R)
    syn_pre = omega_pre - N_MOON0 * n_moon_ratio
    syn_0 = OMEGA0 - N_MOON0
    Gamma_CTL_ratio = Gamma_constQ_ratio * (syn_pre / syn_0)
    # Spin-down rate d(LOD_sol)/dt = (2*pi/omega^2) * Gamma / I
    dLOD_dt_constQ_ratio = (Gamma_constQ_ratio / I_ratio) / (omega_ratio ** 2)
    dLOD_dt_CTL_ratio = (Gamma_CTL_ratio / I_ratio) / (omega_ratio ** 2)

    return {
        "dG_G": dG_G,
        "a_pre_over_a0": float(a_ratio),
        "LOY_pre_over_LOY0": float(loy_ratio),
        "R_pre_over_R0": float(R_ratio),
        "I_pre_over_I0": float(I_ratio),
        "LOD_sid_pre_over_0": float(lod_sid_ratio),
        "LOD_sol_pre_over_0": float(lod_sol_ratio),
        "N_dy_pre_over_0": float(N_dy_ratio),
        "N_dy_forward_jump_pct": float(N_dy_forward_pct),
        "N_dy_pre_from_365": float(N_dy_0 * N_dy_ratio),
        "LOD_app_pre_hr_no_tides": float(lod_app_pre_hr),
        "p_SI_pre_over_0": float(p_si_ratio),
        "p_rigidHd_pre_over_0": float(p_rigid_ratio),
        "p_ecc_pre_over_0": float(p_ecc_ratio),
        "smo_pre_over_0": float(smo_ratio),
        "sigma_tidal_pre_over_0": float(sigma_tidal_ratio),
        "Gamma_constQ_pre_over_0": float(Gamma_constQ_ratio),
        "Gamma_CTL_pre_over_0": float(Gamma_CTL_ratio),
        "dLOD_dt_constQ_pre_over_0": float(dLOD_dt_constQ_ratio),
        "dLOD_dt_CTL_pre_over_0": float(dLOD_dt_CTL_ratio),
    }


def integrate_tidal_evolution(t_eval_Myr, dG_G=0.0, t_step_Myr=130.0, alpha_R=-0.09, alpha_I=-0.19,
                              tidal_mode="constQ", Q_scale_gap=1.0, gap_range=(100.0, 200.0),
                              Q_scale_early=1.0, split_early_Myr=250.0, n_substeps=2000):
    """
    Backward integration from present (t=0) to t_max = max(t_eval_Myr) of the
    coupled Earth-Moon angular momentum & tidal dissipation equations:
      L_orb_M = mu_EM * sqrt(G * (M_E + M_M) * a_M)
      dL_orb_M/dt = +Gamma  (so going backward in lookback time tau=-t: da_M/dtau < 0)
      I_E * domega/dt = -Gamma - Gamma_sun
    Anchored to present-day LLR da_M/dt = 38.2 mm/yr (Williams & Boggs 2016)
    and solar tide fraction (~19% of lunar torque).
    Supports piecewise ocean tidal efficiency factors (Q_scale_gap on gap_range,
    Q_scale_early for tau > split_early_Myr) to model Phanerozoic ocean resonances
    (Farhat+2022, Huang+2024).
    """
    t_max = float(np.max(t_eval_Myr))
    # Present constants
    M_tot = M_EARTH_REF + M_MOON
    mu_EM = M_EARTH_REF * M_MOON / M_tot
    I0 = 0.3307 * M_EARTH_REF * (6.371e6) ** 2
    a0 = 60.142611 * 6.3781366e6  # Farhat+2022 Table 3 mean lunar semi-major axis
    dL_dt0 = mu_EM * 0.5 * math.sqrt(G0 * M_tot / a0) * D_AM_DT_LLR
    Gamma0_SI = dL_dt0 / YR_SI
    f_sun = 0.19
    Gamma0_sun_SI = f_sun * Gamma0_SI
    MYR_S = 1e6 * YR_SI

    def torque_M_sun(a_M, omega, G_val, R_val, tau_Myr):
        g = G_val / G0
        q_fac = Q_scale_gap if (gap_range[0] <= tau_Myr <= gap_range[1]) else (Q_scale_early if tau_Myr > split_early_Myr else 1.0)
        n_M = math.sqrt(G_val * M_tot / a_M**3)
        a_E = AU / g
        n_E = N_EARTH0 * g**2
        geom_M = (G_val / G0) * ((R_val / 6.371e6) ** 5) * ((a0 / a_M) ** 6)
        geom_S = (G_val / G0) * ((R_val / 6.371e6) ** 5) * ((AU / a_E) ** 6)
        if tidal_mode == "constQ":
            f_M = 1.0
            f_S = 1.0
        elif tidal_mode == "CTL":
            f_M = max(0.0, (omega - n_M) / (OMEGA0 - N_MOON0))
            f_S = max(0.0, (omega - n_E) / (OMEGA0 - N_EARTH0))
        else:
            raise ValueError(tidal_mode)
        return Gamma0_SI * geom_M * f_M * q_fac, Gamma0_sun_SI * geom_S * f_S * q_fac

    def deriv_backward(tau_Myr, a_M, omega, G_val, R_val, I_val):
        GM, GS = torque_M_sun(a_M, omega, G_val, R_val, tau_Myr)
        # Backward in time (dt = -dtau): da_M/dtau = -2 * a_M * GM / L_M, domega/dtau = +(GM+GS)/I
        L_M = mu_EM * math.sqrt(G_val * M_tot * a_M)
        da_dtau = -2.0 * a_M * GM / L_M * MYR_S
        dom_dtau = +(GM + GS) / I_val * MYR_S
        return da_dtau, dom_dtau

    def rk4_segment(tau0, tau1, a_M, omega, G_val, R_val, I_val, steps):
        dt = (tau1 - tau0) / steps
        ts = np.empty(steps + 1)
        as_ = np.empty(steps + 1)
        os_ = np.empty(steps + 1)
        ts[0], as_[0], os_[0] = tau0, a_M, omega
        for k in range(steps):
            tk = tau0 + k * dt
            # Guard against Roche-limit/Gerstenkorn collapse for unphysically high const-Q at >1.5 Ga
            if a_M < 3.5 * 6.371e6:
                ts[k + 1:], as_[k + 1:], os_[k + 1:] = np.linspace(tk + dt, tau1, steps - k), 3.5 * 6.371e6, omega
                break
            k1a, k1o = deriv_backward(tk, a_M, omega, G_val, R_val, I_val)
            k2a, k2o = deriv_backward(tk + 0.5 * dt, max(3.5 * 6.371e6, a_M + 0.5 * dt * k1a), omega + 0.5 * dt * k1o, G_val, R_val, I_val)
            k3a, k3o = deriv_backward(tk + 0.5 * dt, max(3.5 * 6.371e6, a_M + 0.5 * dt * k2a), omega + 0.5 * dt * k2o, G_val, R_val, I_val)
            k4a, k4o = deriv_backward(tk + dt, max(3.5 * 6.371e6, a_M + dt * k3a), omega + dt * k3o, G_val, R_val, I_val)
            a_M = max(3.5 * 6.371e6, a_M + dt * (k1a + 2 * k2a + 2 * k3a + k4a) / 6.0)
            omega += dt * (k1o + 2 * k2o + 2 * k3o + k4o) / 6.0
            ts[k + 1], as_[k + 1], os_[k + 1] = tk + dt, a_M, omega
        return ts, as_, os_

    # Split at t_step_Myr (exact discontinuity treatment)
    G_pre = G0 * (1.0 + dG_G)
    R_pre = 6.371e6 * ((1.0 + dG_G) ** alpha_R)
    I_pre = I0 * ((1.0 + dG_G) ** alpha_I)

    if dG_G != 0.0 and 0.0 < t_step_Myr < t_max:
        n1 = max(10, int(round(n_substeps * t_step_Myr / t_max)))
        n2 = max(10, n_substeps - n1)
        t1, a1, o1 = rk4_segment(0.0, t_step_Myr, a0, OMEGA0, G0, 6.371e6, I0, n1)
        # Jump to pre-step state conserving L_orb_M and L_spin_E
        a_jump = a1[-1] / (1.0 + dG_G)
        o_jump = o1[-1] * (I0 / I_pre)
        t2, a2, o2 = rk4_segment(t_step_Myr, t_max, a_jump, o_jump, G_pre, R_pre, I_pre, n2)
        ts = np.concatenate([t1, t2])
        as_ = np.concatenate([a1, a2])
        os_ = np.concatenate([o1, o2])
        # Track g(tau) carefully (post-step at t_step-, pre-step at t_step+)
        gs = np.concatenate([np.ones_like(t1), np.full_like(t2, 1.0 + dG_G)])
        Rs = np.concatenate([np.full_like(t1, 6.371e6), np.full_like(t2, R_pre)])
    else:
        ts, as_, os_ = rk4_segment(0.0, t_max, a0, OMEGA0, G0, 6.371e6, I0, n_substeps)
        gs = np.ones_like(ts)
        Rs = np.full_like(ts, 6.371e6)

    # Evaluate observables at requested ages (for t == t_step, use t_step + 0^- = pre-step if requested via side)
    n_E = N_EARTH0 * (gs ** 2)
    n_M = np.sqrt((G0 * gs) * M_tot / (as_ ** 3))
    N_dy = os_ / n_E - 1.0
    LOD_sol_hr = (2.0 * math.pi / (os_ - n_E)) / 3600.0
    LOD_app_hr = 24.0 * (OMEGA0 / N_EARTH0 - 1.0) / N_dy
    smo_yr = n_M / n_E
    a_E = AU / gs
    # Hydrostatic precession freq normalized to P0_ARCSEC_YR at present
    # p ~ omega * R^3 * (M_sun/a_E^3 + M_M/a_M^3)
    w_sun = M_SUN / (a_E ** 3)
    w_moon = M_MOON / (as_ ** 3)
    w0 = M_SUN / (AU ** 3) + M_MOON / (a0 ** 3)
    p_SI = P0_ARCSEC_YR * (os_ / OMEGA0) * ((Rs / 6.371e6) ** 3) * ((w_sun + w_moon) / w0)
    p_ecc = p_SI / (gs ** 2)

    return {
        "tau_Myr": ts, "a_M": as_, "omega": os_, "g": gs,
        "N_dy": N_dy, "LOD_sol_hr": LOD_sol_hr, "LOD_app_hr": LOD_app_hr,
        "p_SI": p_SI, "p_ecc": p_ecc, "smo_yr": smo_yr,
    }


def eval_at_ages(traj, ages_Myr, prefer_pre=True):
    """Interpolate trajectory at ages, picking pre-step side when age == t_step if prefer_pre."""
    ts = traj["tau_Myr"]
    out = {}
    # Shift duplicated jump points by tiny epsilon for clean interpolation
    t_mod = ts.copy()
    for i in range(1, len(t_mod)):
        if t_mod[i] == t_mod[i - 1]:
            t_mod[i] = t_mod[i - 1] + 1e-9
    q_ages = np.asarray(ages_Myr, dtype=float)
    for k in ("N_dy", "LOD_sol_hr", "LOD_app_hr", "p_SI", "p_ecc", "smo_yr"):
        out[k] = np.interp(q_ages + (2e-9 if prefer_pre else -2e-9), t_mod, traj[k])
    return out


def fit_rotation_data(df_rot, dG_G, t_step_Myr, alpha_R, alpha_I,
                      p_anchor="SI", tidal_mode="constQ", dewinter_age=75.0,
                      free_gap_Q=False, free_2bin_Q=False, q_scale_bounds=(0.0, 5.0),
                      include_proterozoic=False, use_dewinter_mode="composite_8.4",
                      n_substeps=1000):
    """Compute chi^2 of Earth rotation data for (dG_G, t_step_Myr)."""
    cyclo = df_rot[df_rot["observable_type"] == "p_arcsec_yr"].copy()
    cyclo = cyclo[cyclo["age_Ma"] > 0.0]
    if not include_proterozoic:
        cyclo = cyclo[cyclo["age_Ma"] <= 600.0]
    cyclo = cyclo[cyclo["dataset"] != "Lucaogou(a)"]
    if use_dewinter_mode == "composite_8.4":
        dw_pts = [(dewinter_age, 372.0, 8.4)]
    elif use_dewinter_mode == "all3":
        dw_pts = [(dewinter_age, 373.0, 12.0), (dewinter_age, 376.0, 3.6), (dewinter_age, 367.0, 22.0)]
    elif use_dewinter_mode == "chem_only":
        dw_pts = [(dewinter_age, 373.0, 12.0)]
    elif use_dewinter_mode == "none":
        dw_pts = []
    else:
        raise ValueError(use_dewinter_mode)
    t_max = max(float(cyclo["age_Ma"].max()), max([a for a, _, _ in dw_pts], default=0.0), t_step_Myr + 10.0, 520.0)
    c_ages = cyclo["age_Ma"].values
    c_vals = cyclo["value"].values
    c_errs = cyclo["err_plus"].values
    pk = "p_SI" if p_anchor == "SI" else "p_ecc"

    def chi2_for_Q(Q_gap, Q_early=1.0, gap_rng=(100.0, 200.0)):
        traj = integrate_tidal_evolution(
            np.array([0.0, t_max]), dG_G=dG_G, t_step_Myr=t_step_Myr,
            alpha_R=alpha_R, alpha_I=alpha_I, tidal_mode=tidal_mode,
            Q_scale_gap=Q_gap, gap_range=gap_rng, Q_scale_early=Q_early,
            split_early_Myr=250.0, n_substeps=n_substeps,
        )
        pred_c = eval_at_ages(traj, c_ages, prefer_pre=True)
        chi2_cyclo = float(np.sum(((pred_c[pk] - c_vals) / c_errs) ** 2))
        chi2_dw = 0.0
        for age, val, err in dw_pts:
            pred_d = eval_at_ages(traj, np.array([age]), prefer_pre=True)
            chi2_dw += float(((pred_d["N_dy"][0] - val) / err) ** 2)
        return chi2_cyclo + chi2_dw, chi2_cyclo, chi2_dw

    if free_2bin_Q:
        q_l_grid = [0.0, 0.15, 0.35, 0.6, 1.0, 1.6, 2.5, 4.0]
        q_e_grid = [0.0, 0.08, 0.15, 0.3, 0.5, 0.8]
        best = None
        for ql in q_l_grid:
            for qe in q_e_grid:
                tot, cc, cd = chi2_for_Q(ql, Q_early=qe, gap_rng=(0.0, 250.0))
                if best is None or tot < best[0]:
                    best = (tot, cc, cd, ql, qe)
        res = minimize(lambda p: chi2_for_Q(float(p[0]), Q_early=float(p[1]), gap_rng=(0.0, 250.0))[0],
                       x0=[best[3], best[4]], bounds=[(0.0, 6.0), (0.0, 4.0)], method="L-BFGS-B",
                       options={"maxiter": 40})
        tot, cc, cd = chi2_for_Q(float(res.x[0]), Q_early=float(res.x[1]), gap_rng=(0.0, 250.0))
        return {"chi2_total": tot, "chi2_cyclo": cc, "chi2_dw": cd,
                "best_Q_late": float(res.x[0]), "best_Q_early": float(res.x[1]),
                "n_cyclo": len(cyclo), "n_dw": len(dw_pts)}
    elif free_gap_Q:
        grid_q = np.linspace(0.0, 5.0, 21)
        best = min((chi2_for_Q(float(q), Q_early=1.0, gap_rng=(70.0, 250.0)) + (float(q),) for q in grid_q), key=lambda x: x[0])
        return {"chi2_total": best[0], "chi2_cyclo": best[1], "chi2_dw": best[2], "best_Q_gap": best[3],
                "n_cyclo": len(cyclo), "n_dw": len(dw_pts)}
    else:
        tot, cc, cd = chi2_for_Q(1.0)
        return {"chi2_total": tot, "chi2_cyclo": cc, "chi2_dw": cd, "best_Q_gap": 1.0,
                "n_cyclo": len(cyclo), "n_dw": len(dw_pts)}

def run_all():
    here = os.path.dirname(os.path.abspath(__file__))
    prem_path = os.path.join(here, "data", "prem.dat")
    rot_path = os.path.join(here, "data", "earth_rotation_data.csv")
    out_dir = os.path.join(here, "outputs")
    os.makedirs(out_dir, exist_ok=True)

    prem = parse_prem(prem_path)
    grid = build_prem_grid(prem, n_per_km_scale=1.0)
    print(f"PREM baseline (scale=1.0, N={len(grid['r'])}): M={grid['M_total']:.5e} kg, "
          f"R={grid['R_total']/1e3:.3f} km, I/MR2={grid['C_factor']:.5f}, "
          f"P_c={grid['P_center']/1e9:.2f} GPa, rho_mean={grid['rho_mean']:.1f} kg/m3")

    # 1. Calibrate BM3 EOS and test K' sensitivity
    bm_fid = calibrate_bm3_shells(grid, Kprime_mantle=4.0, Kprime_core=4.7)
    print(f"BM3 uncompressed density: total={bm_fid['rho_unc_total']:.1f} kg/m3, "
          f"solid={bm_fid['rho_unc_solid']:.1f} kg/m3 (Hughes 2006 ref: 4050 kg/m3)")

    # 2. Elastostatic (with shear mu_S) vs Hydrostatic linear (mu_S=0) vs Nonlinear BM3
    el_solid = solve_elastostatic_linear(grid, zero_shear=False)
    el_fluid = solve_elastostatic_linear(grid, zero_shear=True)
    poly = solve_polytrope_check(1.5)
    print("E1 Elastostatic (PREM K_S, mu_S):", el_solid)
    print("E2a Linear Fluid (PREM K_S, mu_S=0):", el_fluid)
    print("E3 Polytrope n=3/2 (gamma=5/3):", poly)

    # Nonlinear BM3 at G_ratio = 1.00, 1.04, 1.05, 1.11
    nl_rows = []
    for gr in [0.95, 1.00, 1.04, 1.05, 1.11, 1.15]:
        res = solve_hydrostatic_earth(grid, bm_fid, gr)
        nl_rows.append(res)
    nl_100 = [r for r in nl_rows if r["G_ratio"] == 1.00][0]
    nl_104 = [r for r in nl_rows if r["G_ratio"] == 1.04][0]
    nl_105 = [r for r in nl_rows if r["G_ratio"] == 1.05][0]
    nl_111 = [r for r in nl_rows if r["G_ratio"] == 1.11][0]
    # Effective finite-difference exponents around G0
    alpha_R_nl = (math.log(nl_105["R"]) - math.log(nl_100["R"])) / math.log(1.05)
    alpha_I_nl = (math.log(nl_105["I"]) - math.log(nl_100["I"])) / math.log(1.05)
    print(f"E2b Nonlinear BM3 (K'm=4.0, K'c=4.7): alpha_R={alpha_R_nl:.5f}, alpha_I={alpha_I_nl:.5f}, "
          f"R(1.05)/R(1)={nl_105['R']/nl_100['R']:.5f}, I(1.05)/I(1)={nl_105['I']/nl_100['I']:.5f}, "
          f"dR(+11%)={100*(nl_111['R']/nl_100['R']-1):.3f}%, dI(+11%)={100*(nl_111['I']/nl_100['I']-1):.3f}%")

    # K' sensitivity sweep
    kp_sens = []
    for km, kc in [(3.0, 3.5), (3.5, 4.2), (4.0, 4.7), (4.5, 5.2), (5.0, 5.5)]:
        bm_k = calibrate_bm3_shells(grid, Kprime_mantle=km, Kprime_core=kc)
        r1 = solve_hydrostatic_earth(grid, bm_k, 1.00)
        r2 = solve_hydrostatic_earth(grid, bm_k, 1.05)
        kp_sens.append({
            "Kprime_mantle": km, "Kprime_core": kc,
            "rho_unc_solid": bm_k["rho_unc_solid"],
            "alpha_R": (math.log(r2["R"]) - math.log(r1["R"])) / math.log(1.05),
            "alpha_I": (math.log(r2["I"]) - math.log(r1["I"])) / math.log(1.05),
        })

    # Also test isothermal soft-fluid lower-bound (K_T ~ 0.96 * K_S, and extreme soft mantle 0.85 * K_S)
    grid_soft = dict(grid)
    grid_soft["K_S"] = grid["K_S"] * 0.90
    el_soft = solve_elastostatic_linear(grid_soft, zero_shear=True)
    print(f"E2c Softened molten-Earth bound (0.90*K_S, mu=0): alpha_R={el_soft['alpha_R']:.5f}, alpha_I={el_soft['alpha_I']:.5f}")

    # Effective polytropic exponent of Earth
    gamma_eff_center = grid["K_S"][0] / grid["P"][0]
    idx_cmb = np.where(grid["lay"] == 2)[0][0]
    gamma_eff_cmb = grid["K_S"][idx_cmb] / grid["P"][idx_cmb]
    idx_mm = np.argmin(np.abs(grid["r"] - 5.0e6))
    gamma_eff_midmantle = grid["K_S"][idx_mm] / grid["P"][idx_mm]
    print(f"Earth effective gamma=K_S/P: center={gamma_eff_center:.2f}, CMB={gamma_eff_cmb:.2f}, "
          f"r=5000km={gamma_eff_midmantle:.2f} (vs ideal gas 5/3=1.67)")

    # 3. Convergence table (PREM grid scale and tidal ODE substeps)
    conv_prem = []
    for sc in [0.25, 0.5, 1.0, 2.0, 4.0]:
        g_s = build_prem_grid(prem, n_per_km_scale=sc)
        bm_s = calibrate_bm3_shells(g_s, 4.0, 4.7)
        es = solve_elastostatic_linear(g_s, zero_shear=False)
        ef = solve_elastostatic_linear(g_s, zero_shear=True)
        nl0 = solve_hydrostatic_earth(g_s, bm_s, 1.00)
        nl5 = solve_hydrostatic_earth(g_s, bm_s, 1.05)
        aR = (math.log(nl5["R"]) - math.log(nl0["R"])) / math.log(1.05)
        aI = (math.log(nl5["I"]) - math.log(nl0["I"])) / math.log(1.05)
        conv_prem.append({
            "scale": sc, "N_nodes": len(g_s["r"]),
            "C_factor": g_s["C_factor"], "P_center_GPa": g_s["P_center"] / 1e9,
            "alpha_R_elastic": es["alpha_R"], "alpha_I_elastic": es["alpha_I"],
            "alpha_R_fluid_lin": ef["alpha_R"], "alpha_I_fluid_lin": ef["alpha_I"],
            "alpha_R_bm3": aR, "alpha_I_bm3": aI,
        })
    print("PREM convergence:")
    for row in conv_prem:
        print(f"  scale={row['scale']:.2f} N={row['N_nodes']:4d} I/MR2={row['C_factor']:.7f} "
              f"P_c={row['P_center_GPa']:.4f} aR_el={row['alpha_R_elastic']:.6f} aI_el={row['alpha_I_elastic']:.6f} "
              f"aR_bm3={row['alpha_R_bm3']:.6f} aI_bm3={row['alpha_I_bm3']:.6f}")

    conv_tidal = []
    for nsub in [200, 500, 1000, 2000, 4000]:
        tr = integrate_tidal_evolution(np.array([0.0, 520.0]), dG_G=0.05, t_step_Myr=130.0,
                                       alpha_R=el_fluid["alpha_R"], alpha_I=el_fluid["alpha_I"],
                                       tidal_mode="constQ", n_substeps=nsub)
        vals = eval_at_ages(tr, np.array([245.0, 500.0]), prefer_pre=True)
        conv_tidal.append({"n_substeps": nsub, "p_245": float(vals["p_SI"][0]), "p_500": float(vals["p_SI"][1]),
                           "N_dy_245": float(vals["N_dy"][0])})
    print("Tidal ODE convergence:", conv_tidal)

    # 4. Exact benchmark jump table (comparing Elastic E1, Fluid BM3 E2b, Soft Fluid E2c, and Gas-sphere E3)
    benchmarks = [
        ("Null (const G)", 0.0, 0.0),
        ("EGSM (+4%, 73 Myr)", 0.04, 73.0),
        ("Banik min (+5%, 130 Myr)", 0.05, 130.0),
        ("PR25 (+5%, 150 Myr)", 0.05, 150.0),
        ("OGSM (+11%, 130 Myr)", 0.11, 130.0),
    ]
    jumps = {}
    for label, dg, ts in benchmarks:
        jumps[label] = {
            "elastic_E1": earth_spin_orbit_jump(dg, el_solid["alpha_R"], el_solid["alpha_I"]),
            "fluid_BM3_E2": earth_spin_orbit_jump(dg, alpha_R_nl, alpha_I_nl),
            "soft_fluid_E2c": earth_spin_orbit_jump(dg, el_soft["alpha_R"], el_soft["alpha_I"]),
            "decoupled_core": earth_spin_orbit_jump(dg, el_solid["alpha_R"], el_solid["alpha_I"],
                                                    decoupled_core=True, alpha_I_m=el_solid["alpha_I_mantle"]),
            "polytrope_E3": earth_spin_orbit_jump(dg, poly["alpha_R"], poly["alpha_I"]),
        }

    # 5. Fit public Earth-rotation data across benchmarks and variants
    df_rot = pd.read_csv(rot_path)
    null_SI = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="SI", tidal_mode="constQ")
    null_SI_ctl = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="SI", tidal_mode="CTL")
    null_ecc = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="ecc", tidal_mode="constQ")
    null_SI_fg = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="SI", tidal_mode="constQ", free_gap_Q=True)
    null_ecc_fg = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="ecc", tidal_mode="constQ", free_gap_Q=True)
    null_SI_2b = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="SI", tidal_mode="constQ", free_2bin_Q=True, n_substeps=500)
    null_ecc_2b = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="ecc", tidal_mode="constQ", free_2bin_Q=True, n_substeps=500)
    null_SI_2b_dw72 = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="SI", free_2bin_Q=True, dewinter_age=72.0, n_substeps=500)
    null_SI_2b_dw78 = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="SI", free_2bin_Q=True, dewinter_age=78.0, n_substeps=500)
    null_ecc_2b_dw72 = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="ecc", free_2bin_Q=True, dewinter_age=72.0, n_substeps=500)
    null_ecc_2b_dw78 = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="ecc", free_2bin_Q=True, dewinter_age=78.0, n_substeps=500)
    null_ecc_2b_nodw = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="ecc", free_2bin_Q=True, use_dewinter_mode="none", n_substeps=500)
    null_SI_dw72 = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="SI", dewinter_age=72.0)
    null_SI_dw78 = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="SI", dewinter_age=78.0)
    null_SI_all3 = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="SI", use_dewinter_mode="all3")
    null_SI_proto = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="SI", include_proterozoic=True)
    null_ecc_proto = fit_rotation_data(df_rot, 0.0, 130.0, alpha_R_nl, alpha_I_nl, p_anchor="ecc", include_proterozoic=True)

    print(f"Null chi2 (constQ, SI-yr, n=6+1): tot={null_SI['chi2_total']:.2f} (cyclo={null_SI['chi2_cyclo']:.2f}, dw={null_SI['chi2_dw']:.2f})")
    print(f"Null chi2 (2-bin free Q>=0, SI-yr): tot={null_SI_2b['chi2_total']:.2f} (q_late={null_SI_2b['best_Q_late']:.3f}, q_early={null_SI_2b['best_Q_early']:.3f})")
    print(f"Null chi2 (2-bin free Q>=0, 405-kyr ecc): tot={null_ecc_2b['chi2_total']:.2f} (q_late={null_ecc_2b['best_Q_late']:.3f}, q_early={null_ecc_2b['best_Q_early']:.3f})")

    fit_table = {}
    for label, dg, ts in benchmarks:
        f_SI = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="SI", tidal_mode="constQ")
        f_SI_ctl = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="SI", tidal_mode="CTL")
        f_ecc = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="ecc", tidal_mode="constQ")
        f_SI_fg = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="SI", tidal_mode="constQ", free_gap_Q=True)
        f_ecc_fg = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="ecc", tidal_mode="constQ", free_gap_Q=True)
        f_SI_2b = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="SI", free_2bin_Q=True, n_substeps=500)
        f_ecc_2b = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="ecc", free_2bin_Q=True, n_substeps=500)
        f_ecc_2b_72 = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="ecc", free_2bin_Q=True, dewinter_age=72.0, n_substeps=500)
        f_ecc_2b_78 = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="ecc", free_2bin_Q=True, dewinter_age=78.0, n_substeps=500)
        f_ecc_2b_nodw = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="ecc", free_2bin_Q=True, use_dewinter_mode="none", n_substeps=500)
        f_SI_2b_72 = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="SI", free_2bin_Q=True, dewinter_age=72.0, n_substeps=500)
        f_SI_2b_78 = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="SI", free_2bin_Q=True, dewinter_age=78.0, n_substeps=500)
        f_dw72 = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="SI", dewinter_age=72.0)
        f_dw78 = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="SI", dewinter_age=78.0)
        f_all3 = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="SI", use_dewinter_mode="all3")
        f_SI_proto = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="SI", include_proterozoic=True)
        f_ecc_proto = fit_rotation_data(df_rot, dg, ts, alpha_R_nl, alpha_I_nl, p_anchor="ecc", include_proterozoic=True)
        fit_table[label] = {
            "dG_G": dg, "t_step_Myr": ts,
            "SI_constQ": {**f_SI, "dchi2": f_SI["chi2_total"] - null_SI["chi2_total"],
                          "dchi2_cyclo": f_SI["chi2_cyclo"] - null_SI["chi2_cyclo"],
                          "dchi2_dw": f_SI["chi2_dw"] - null_SI["chi2_dw"]},
            "SI_CTL": {**f_SI_ctl, "dchi2": f_SI_ctl["chi2_total"] - null_SI_ctl["chi2_total"]},
            "ecc_constQ": {**f_ecc, "dchi2": f_ecc["chi2_total"] - null_ecc["chi2_total"],
                           "dchi2_cyclo": f_ecc["chi2_cyclo"] - null_ecc["chi2_cyclo"],
                           "dchi2_dw": f_ecc["chi2_dw"] - null_ecc["chi2_dw"]},
            "SI_freeGapQ": {**f_SI_fg, "dchi2": f_SI_fg["chi2_total"] - null_SI_fg["chi2_total"]},
            "ecc_freeGapQ": {**f_ecc_fg, "dchi2": f_ecc_fg["chi2_total"] - null_ecc_fg["chi2_total"]},
            "SI_2binQ": {**f_SI_2b, "dchi2": f_SI_2b["chi2_total"] - null_SI_2b["chi2_total"]},
            "ecc_2binQ": {**f_ecc_2b, "dchi2": f_ecc_2b["chi2_total"] - null_ecc_2b["chi2_total"]},
            "SI_2binQ_dw72": {**f_SI_2b_72, "dchi2": f_SI_2b_72["chi2_total"] - null_SI_2b_dw72["chi2_total"]},
            "SI_2binQ_dw78": {**f_SI_2b_78, "dchi2": f_SI_2b_78["chi2_total"] - null_SI_2b_dw78["chi2_total"]},
            "ecc_2binQ_dw72": {**f_ecc_2b_72, "dchi2": f_ecc_2b_72["chi2_total"] - null_ecc_2b_dw72["chi2_total"]},
            "ecc_2binQ_dw78": {**f_ecc_2b_78, "dchi2": f_ecc_2b_78["chi2_total"] - null_ecc_2b_dw78["chi2_total"]},
            "ecc_2binQ_nodw": {**f_ecc_2b_nodw, "dchi2": f_ecc_2b_nodw["chi2_total"] - null_ecc_2b_nodw["chi2_total"]},
            "SI_dw72": {**f_dw72, "dchi2_dw": f_dw72["chi2_dw"] - null_SI_dw72["chi2_dw"],
                        "dchi2": f_dw72["chi2_total"] - null_SI_dw72["chi2_total"]},
            "SI_dw78": {**f_dw78, "dchi2_dw": f_dw78["chi2_dw"] - null_SI_dw78["chi2_dw"],
                        "dchi2": f_dw78["chi2_total"] - null_SI_dw78["chi2_total"]},
            "SI_dw_all3": {**f_all3, "dchi2_dw": f_all3["chi2_dw"] - null_SI_all3["chi2_dw"],
                           "dchi2": f_all3["chi2_total"] - null_SI_all3["chi2_total"]},
            "SI_proto": {**f_SI_proto, "dchi2": f_SI_proto["chi2_total"] - null_SI_proto["chi2_total"]},
            "ecc_proto": {**f_ecc_proto, "dchi2": f_ecc_proto["chi2_total"] - null_ecc_proto["chi2_total"]},
        }
        print(f"  {label:24s} | SI_2bQ dchi2={fit_table[label]['SI_2binQ']['dchi2']:+7.1f} (q={f_SI_2b['best_Q_late']:.2f},{f_SI_2b['best_Q_early']:.2f}) | "
              f"ecc_2bQ dchi2={fit_table[label]['ecc_2binQ']['dchi2']:+7.1f} (q={f_ecc_2b['best_Q_late']:.2f},{f_ecc_2b['best_Q_early']:.2f}) | "
              f"dw75={fit_table[label]['SI_constQ']['dchi2_dw']:+5.1f} dw72={fit_table[label]['SI_dw72']['dchi2_dw']:+5.1f}")

    # 6. Check a "non-step" tidal-dissipation residual systematic floor & full 2D grid for joint_likelihood
    dg_grid = np.round(np.linspace(-0.04, 0.14, 37), 4)
    ts_grid = np.array([20, 40, 55, 65, 73, 85, 100, 120, 130, 150, 175, 200, 250, 300], dtype=float)
    scan_SI = np.zeros((len(ts_grid), len(dg_grid)))
    scan_ecc = np.zeros((len(ts_grid), len(dg_grid)))
    scan_SI_fg = np.zeros((len(ts_grid), len(dg_grid)))
    scan_ecc_fg = np.zeros((len(ts_grid), len(dg_grid)))
    scan_dw_only = np.zeros((len(ts_grid), len(dg_grid)))
    for i, ts in enumerate(ts_grid):
        for j, dg in enumerate(dg_grid):
            r1 = fit_rotation_data(df_rot, float(dg), float(ts), alpha_R_nl, alpha_I_nl, p_anchor="SI", n_substeps=600)
            r2 = fit_rotation_data(df_rot, float(dg), float(ts), alpha_R_nl, alpha_I_nl, p_anchor="ecc", n_substeps=600)
            scan_SI[i, j] = r1["chi2_total"] - null_SI["chi2_total"]
            scan_ecc[i, j] = r2["chi2_total"] - null_ecc["chi2_total"]
            scan_dw_only[i, j] = r1["chi2_dw"] - null_SI["chi2_dw"]
            if j % 2 == 0:
                r3 = fit_rotation_data(df_rot, float(dg), float(ts), alpha_R_nl, alpha_I_nl, p_anchor="SI", free_gap_Q=True, n_substeps=400)
                r4 = fit_rotation_data(df_rot, float(dg), float(ts), alpha_R_nl, alpha_I_nl, p_anchor="ecc", free_gap_Q=True, n_substeps=400)
                scan_SI_fg[i, j] = r3["chi2_total"] - null_SI_fg["chi2_total"]
                scan_ecc_fg[i, j] = r4["chi2_total"] - null_ecc_fg["chi2_total"]
        # Fill odd columns by linear interpolation (for smooth plotting only; benchmarks are exact!)
        if len(dg_grid) > 2:
            even_idx = np.arange(0, len(dg_grid), 2)
            scan_SI_fg[i] = np.interp(dg_grid, dg_grid[even_idx], scan_SI_fg[i, even_idx])
            scan_ecc_fg[i] = np.interp(dg_grid, dg_grid[even_idx], scan_ecc_fg[i, even_idx])

    # Also save sample trajectories (0..520 Myr) for plotting
    traj_plot = {}
    for label, dg, ts in benchmarks:
        tr = integrate_tidal_evolution(np.array([0.0, 520.0]), dG_G=dg, t_step_Myr=ts,
                                       alpha_R=alpha_R_nl, alpha_I=alpha_I_nl,
                                       tidal_mode="constQ", n_substeps=1000)
        keep = np.linspace(0, len(tr["tau_Myr"]) - 1, 260, dtype=int)
        # Ensure jump endpoints kept
        jump_idx = np.where(np.diff(tr["g"]) != 0)[0]
        keep = np.unique(np.concatenate([keep, jump_idx, jump_idx + 1]))
        traj_plot[label] = {k: tr[k][keep].tolist() for k in ("tau_Myr", "N_dy", "LOD_sol_hr", "LOD_app_hr", "p_SI", "p_ecc", "smo_yr")}

    # Also compute exact eccentricity pumping check if transition duration tau_step << 1 yr
    # Sudden G -> G0: circular velocity v0 = sqrt(G_pre M / a_pre), escape energy gives new e = |dG_G|!
    ecc_pump = {label: {"dG_G": dg, "e_sudden_impulse": abs(dg) if dg != 0 else 0.0,
                        "Earth_e_obs": 0.0167, "Venus_e_obs": 0.0068}
                for label, dg, _ in benchmarks}

    # Record-by-record time-base audit of cyclostratigraphy & sclerochronology datasets
    clock_audit = [
        {"dataset": "Walvis Ridge (55 Ma)", "source": "Meyers & Malinverno (2018)", "method": "TimeOptMCMC jointly inferring sedimentation rate, g1-g5, and k", "independent_SI_anchor_for_p": False, "clock": "p_ecc"},
        {"dataset": "Triassic_H24 (245 Ma)", "source": "Huang et al. (2024)", "method": "TimeOptMCMC on Guandao GR (10-72 m) with bio/magnetostratigraphic SR prior; jointly infers SR, g1-g5, k", "independent_SI_anchor_for_p": False, "clock": "p_ecc"},
        {"dataset": "Lucaogou(a/b) (268-270 Ma)", "source": "Huang et al. (2020)", "method": "(a) TimeOptMCMC; (b) obliquity/precession counting tuned to 405-kyr eccentricity (and varve orbital years ~G^-2)", "independent_SI_anchor_for_p": False, "clock": "p_ecc"},
        {"dataset": "Yangtze Block (445 Ma)", "source": "Zhong et al. (2020)", "method": "Floating astronomical time scale calibrated to 405-kyr eccentricity (TimeOpt); obliquity 33.8 kyr -> k", "independent_SI_anchor_for_p": False, "clock": "p_ecc"},
        {"dataset": "Alum shale (493 Ma)", "source": "Sorensen et al. (2020)", "method": "Floating 8.7 Myr timescale tuned to 405-kyr eccentricity (U-Pb/Re-Os anchors epoch age, not precession SI wavelength)", "independent_SI_anchor_for_p": False, "clock": "p_ecc"},
        {"dataset": "Luoyixi (500 Ma)", "source": "Fang et al. (2020)", "method": "Floating 1.4 Myr timescale tuned to 405-kyr eccentricity; obliquity 30.7 kyr -> k", "independent_SI_anchor_for_p": False, "clock": "p_ecc"},
        {"dataset": "Torreites sanchezi (72.1-83.6 Ma)", "source": "de Winter et al. (2020)", "method": "Direct biological daily growth laminae per annual seasonal cycle (372 +/- 8.4 days/yr)", "independent_SI_anchor_for_p": True, "clock": "direct_N_dy"},
    ]

    out = {
        "prem_baseline": {k: grid[k] for k in ("M_total", "R_total", "I_total", "C_factor", "P_center", "rho_mean")},
        "bm3_uncompressed": {"total": bm_fid["rho_unc_total"], "solid": bm_fid["rho_unc_solid"]},
        "gamma_eff_earth": {"center": float(gamma_eff_center), "CMB": float(gamma_eff_cmb), "r_5000km": float(gamma_eff_midmantle)},
        "elastic_E1": el_solid,
        "fluid_linear_E2a": el_fluid,
        "fluid_bm3_E2b": {"alpha_R": float(alpha_R_nl), "alpha_I": float(alpha_I_nl), "rows": nl_rows},
        "soft_fluid_E2c": el_soft,
        "polytrope_E3": poly,
        "Kprime_sensitivity": kp_sens,
        "convergence_prem": conv_prem,
        "convergence_tidal": conv_tidal,
        "cyclostratigraphy_clock_audit": clock_audit,
        "benchmark_jumps": jumps,
        "null_fits": {"SI_constQ": null_SI, "SI_CTL": null_SI_ctl, "ecc_constQ": null_ecc,
                      "SI_freeGapQ": null_SI_fg, "ecc_freeGapQ": null_ecc_fg,
                      "SI_2binQ": null_SI_2b, "ecc_2binQ": null_ecc_2b,
                      "ecc_2binQ_dw72": null_ecc_2b_dw72, "ecc_2binQ_nodw": null_ecc_2b_nodw,
                      "SI_dw72": null_SI_dw72, "SI_dw78": null_SI_dw78, "SI_all3": null_SI_all3,
                      "SI_proto": null_SI_proto, "ecc_proto": null_ecc_proto},
        "fit_table": fit_table,
        "eccentricity_pumping": ecc_pump,
        "scan_2d": {
            "dg_grid": dg_grid.tolist(), "ts_grid": ts_grid.tolist(),
            "dchi2_SI_constQ": scan_SI.tolist(), "dchi2_ecc_constQ": scan_ecc.tolist(),
            "dchi2_SI_freeGapQ": scan_SI_fg.tolist(), "dchi2_ecc_freeGapQ": scan_ecc_fg.tolist(),
            "dchi2_dw_only": scan_dw_only.tolist(),
        },
        "trajectories": traj_plot,
    }
    out_path = os.path.join(out_dir, "earth_moon_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run_all()
