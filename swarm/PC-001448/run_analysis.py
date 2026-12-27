#!/usr/bin/env python3
"""
PC-001448: Quantitative Roles of Reversible and Deep Hydrogen Traps in
Delayed Cracking of Automotive Steels

Self-contained reproducible analysis script.
Implements:
  1. Exact analytical multi-trap Oriani partitioning, Closed-vs-Open Duality Theorem,
     Operational Extraction-Window Theorem C_meas^crit(T_ext, t_ext), and Retrapping
     Apparent-Activation-Energy Theorem.
  2. Flux-conservative Scharfetter-Gummel implicit Backward-Euler radial notch-tip
     multi-trap McNabb-Foster reaction-diffusion PDE solver (exact algebraic trap
     elimination; machine-precision Boltzmann steady state & mass conservation).
  3. 1D slab/cylinder implicit McNabb-Foster PDE solver for multi-rate TDS,
     electrochemical permeation transients, RT outgassing, and cyclic corrosion
     test (CCT) wet-dry ratcheting.
  4. Quantitative testing against four independent open-access automotive/martensitic
     steel benchmarks (all experimental data loaded dynamically from data/*.csv):
       - Benchmark A: Valentini et al. (Metals 16(2), 159, Jan 2026) & Mohrbacher et al.
                      (Metals 13(5), 894, 2023, Table 4) — 22MnB5 Ti vs Ti-Nb-V PHS
       - Benchmark B: Lee et al. (Sci. Rep. 9, 5219, 2019, PMC6435655) — 1Cr, 2Cr, 1Cr-0.2V, 1Cr-0.4Mo
       - Benchmark C: Peral et al. (Materials 14(23), 7269, 2021, PMC8658317) — V-free vs V-added Cr-Mo-V
       - Benchmark D: Boot et al. (npj Mater. Degrad. 9, 39, 2025, PMC12048340) pre-strain reversible traps &
                      Liu et al. (Nat. Commun. 15, 724, 2024, PMC10808193) / Lv et al. (Materials 2025, PMC11901012) deep carbides
  5. Exact limiting-case audits, spatial & temporal convergence tables (extending
     two refinements beyond relied resolutions), sensitivity sweeps, and 4 figures.

Run command (from inside this folder):
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_analysis.py
"""
import os
import json
import numpy as np
import pandas as pd
from scipy.optimize import brentq, curve_fit
from scipy.linalg import solve_banded
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

# ==============================================================================
# 1. EXACT PHYSICAL CONSTANTS (BCC alpha-Fe)
# ==============================================================================
R_GAS = 8.3144626          # J/(mol K)
M_FE = 55.845e-3           # kg/mol
M_H = 1.00794e-3           # kg/mol
RHO_FE = 7874.0            # kg/m^3
N_A = 6.02214076e23        # mol^-1
N_FE = RHO_FE * N_A / M_FE # 8.4910e28 m^-3
N_L = 6.0 * N_FE           # 5.0946e29 m^-3 (6 tetrahedral interstitial sites/Fe atom)
PPMW_TO_MOLM3 = (RHO_FE * 1e-6) / M_H         # 7.8120 mol H / m^3 per ppmw
PPMW_TO_M3 = PPMW_TO_MOLM3 * N_A              # 4.7045e24 H / m^3 per ppmw
PPMW_TO_THL = PPMW_TO_M3 / N_L                # 9.2342e-6 lattice occupancy per ppmw
V_H = 2.0e-6               # m^3/mol (partial molar volume of H in BCC Fe)
D_L0 = 7.23e-8             # m^2/s (Kiuchi & McLellan 1983)
E_M = 5690.0               # J/mol (lattice migration barrier in BCC Fe)
NU0 = 1.0e12               # s^-1 (physical lattice attempt frequency)


def D_L(T):
    return D_L0 * np.exp(-E_M / (R_GAS * T))


# ==============================================================================
# 2. EXACT ANALYTICAL MULTI-TRAP ORIANI PARTITIONING & THRESHOLD THEOREMS
# ==============================================================================
def oriani_partition(CL_ppm, traps, T=298.15):
    """Given lattice concentration CL_ppm, return (C_tot_ppm, theta_list, C_traps_list, D_eff)."""
    th_L = CL_ppm * PPMW_TO_THL
    C_tot = float(CL_ppm)
    thetas, C_tr = [], []
    denom = 1.0
    for tr in traps:
        K = np.exp(tr["Eb_J"] / (R_GAS * T))
        th = (K * th_L) / (1.0 + K * th_L)
        c_k = tr["N_ppm"] * th
        C_tot += c_k
        thetas.append(float(th))
        C_tr.append(float(c_k))
        denom += (tr["N_ppm"] * PPMW_TO_THL) * K * ((1.0 - th) ** 2)
    return C_tot, thetas, C_tr, float(D_L(T) / denom)


def invert_CL_from_Ctot(C_tot_ppm, traps, T=298.15):
    """Exact unique inversion of total concentration C_tot_ppm -> lattice CL_ppm at Oriani equilibrium."""
    if C_tot_ppm <= 0.0:
        return 0.0
    return float(brentq(lambda cl: oriani_partition(cl, traps, T)[0] - C_tot_ppm, 0.0, C_tot_ppm, xtol=1e-15, rtol=1e-14))


def threshold_stress_closed_vs_open(C_grid, traps, mode="closed", T=298.15,
                                    sigma_coh0=2000.0, alpha_hede=0.72,
                                    Eb_gb=35000.0, M_h=2.0):
    """Exact HEDE PAGB decohesion threshold stress sigma_th (MPa):
       sigma_th = sigma_coh0 * (1 - alpha_hede * theta_GB(C_L_tip))
       with C_L_tip = C_L_inf * exp(M_h * sigma_th * V_H / (R * T))
       and theta_GB = K_GB * th_L_tip / (1 + K_GB * th_L_tip).
    - mode='closed': C_grid is C_tot_ppm (solved via Oriani partitioning to find C_L_inf!)
    - mode='open'  : C_grid is C_L_env_ppm (lattice activity fixed by external chemical potential!)
    """
    K_gb = np.exp(Eb_gb / (R_GAS * T))
    out = np.zeros(len(C_grid))
    for i, cv in enumerate(C_grid):
        if cv <= 0.0:
            out[i] = sigma_coh0
            continue
        cl_inf = invert_CL_from_Ctot(cv, traps, T) if mode == "closed" else float(cv)

        def res_sig(sig_mpa):
            psi_pk = (M_h * sig_mpa * 1e6) * V_H / (R_GAS * T)
            x_gb = K_gb * (cl_inf * PPMW_TO_THL) * np.exp(psi_pk)
            th_gb = x_gb / (1.0 + x_gb)
            return sig_mpa - sigma_coh0 * (1.0 - alpha_hede * th_gb)

        out[i] = float(brentq(res_sig, 0.05 * sigma_coh0, sigma_coh0, xtol=1e-10))
    return out


# ==============================================================================
# 3. RADIAL NOTCH-TIP SCHARFETTER-GUMMEL IMPLICIT McNABB-FOSTER PDE SOLVER
# ==============================================================================
def bernoulli(z):
    """Overflow-safe exact Bernoulli function B(z) = z / (exp(z) - 1)."""
    z = np.asarray(z, dtype=float)
    out = np.empty_like(z)
    small = np.abs(z) < 1e-4
    zs = z[small]
    out[small] = 1.0 - 0.5 * zs + (zs ** 2) / 12.0 - (zs ** 4) / 720.0
    zl = z[~small]
    pos = zl > 50.0
    res = np.empty_like(zl)
    res[pos] = zl[pos] * np.exp(-zl[pos])
    res[~pos] = zl[~pos] / np.expm1(zl[~pos])
    out[~small] = res
    return out


def notch_hydrostatic_stress(r, r0=2.5e-4, sigma_app=1200e6, sigma_y=1300e6, xp=6.0e-5, M_peak=2.3):
    """Smooth C^2 elastic-plastic blunt-notch hydrostatic stress field sigma_h(r) [Pa]."""
    x = np.maximum(0.0, r - r0)
    sh_inf = sigma_app / 3.0
    sh_surf = min(0.65 * sigma_y, 0.9 * sigma_app)
    sh_peak = min(M_peak * sigma_y, 2.2 * sigma_app)
    u = x / xp
    base = sh_inf + (sh_surf - sh_inf) / (1.0 + 0.5 * u ** 2)
    return base + (sh_peak - (sh_inf + (sh_surf - sh_inf) / 1.5)) * (2.0 * u / (1.0 + u ** 2))


def solve_notch_mf(traps, C_L_init, t_end, Nr=121, Nt=80, T=298.15, bc="closed",
                   r0=2.5e-4, R_max=5.0e-3, sigma_app=1200e6, sigma_y=1300e6, xp=6.0e-5,
                   C_L_env=None, theta_init=None, log_dt=True):
    """Flux-conservative Scharfetter-Gummel implicit Backward-Euler multi-trap McNabb-Foster
    radial notch-tip PDE with exact algebraic elimination of trap occupancies."""
    xi = np.linspace(0.0, 1.0, Nr)
    beta = 4.5
    r = r0 + (R_max - r0) * np.sinh(beta * xi) / np.sinh(beta)
    r_half = 0.5 * (r[:-1] + r[1:])
    r_edges = np.concatenate(([r0], r_half, [R_max]))
    V = 0.5 * (r_edges[1:] ** 2 - r_edges[:-1] ** 2)
    dr = np.diff(r)

    sh = notch_hydrostatic_stress(r, r0=r0, sigma_app=sigma_app, sigma_y=sigma_y, xp=xp)
    psi = sh * V_H / (R_GAS * T)
    DL = D_L(T)
    dpsi = psi[1:] - psi[:-1]
    c_R = r_half * (DL / dr) * bernoulli(dpsi)
    c_L = r_half * (DL / dr) * bernoulli(-dpsi)

    K_tr = len(traps)
    N_arr = np.array([tr["N_ppm"] for tr in traps], dtype=float)
    Eb_arr = np.array([tr["Eb_J"] for tr in traps], dtype=float)
    nu_arr = np.array([tr.get("nu", NU0) for tr in traps], dtype=float)
    kd_arr = nu_arr * np.exp(-(Eb_arr + E_M) / (R_GAS * T))
    K_eq = np.exp(Eb_arr / (R_GAS * T))
    ka_ppm = kd_arr * K_eq * PPMW_TO_THL

    CL = np.full(Nr, float(C_L_init))
    th = np.zeros((K_tr, Nr))
    for k in range(K_tr):
        th[k, :] = theta_init[k] if theta_init is not None else (K_eq[k] * PPMW_TO_THL * CL) / (1.0 + K_eq[k] * PPMW_TO_THL * CL)
    if C_L_env is None:
        C_L_env = C_L_init

    ts = np.concatenate(([0.0], np.geomspace(max(1e-4, t_end * 1e-6), t_end, Nt))) if (log_dt and Nt > 4) else np.linspace(0.0, t_end, Nt + 1)
    M0 = float(np.sum(V * (CL + np.sum(N_arr[:, None] * th, axis=0))))
    ipk = int(np.argmax(sh))
    CL_hist = np.zeros(len(ts))
    CL_hist[0] = CL[ipk]

    for n in range(len(ts) - 1):
        dt = ts[n + 1] - ts[n]
        CL_old, th_old, c_cur = CL.copy(), th.copy(), CL.copy()
        for _ in range(25):
            trap_diff = np.zeros(Nr)
            dtrap_dc = np.zeros(Nr)
            for k in range(K_tr):
                a_k = dt * ka_ppm[k]
                b_k = 1.0 + dt * kd_arr[k]
                denom = b_k + a_k * c_cur
                th_new = (th_old[k] + a_k * c_cur) / denom
                dth_dc = a_k * (b_k - th_old[k]) / (denom ** 2)
                trap_diff += N_arr[k] * (th_new - th_old[k])
                dtrap_dc += N_arr[k] * dth_dc
            F = c_L * c_cur[:-1] - c_R * c_cur[1:]
            res = V * ((c_cur - CL_old) + trap_diff)
            res[:-1] += dt * F
            res[1:] -= dt * F
            ab = np.zeros((3, Nr))
            ab[1, :] = V * (1.0 + dtrap_dc)
            ab[1, :-1] += dt * c_L
            ab[1, 1:] += dt * c_R
            ab[0, 1:] = -dt * c_R
            ab[2, :-1] = -dt * c_L
            if bc == "open_far":
                res[-1] = c_cur[-1] - C_L_env
                ab[1, -1] = 1.0
                ab[2, -2] = 0.0
            elif bc == "open_root":
                c_bc = C_L_env * np.exp(psi[0] - psi[-1])
                res[0] = c_cur[0] - c_bc
                ab[1, 0] = 1.0
                ab[0, 1] = 0.0
                res[-1] = c_cur[-1] - C_L_env
                ab[1, -1] = 1.0
                ab[2, -2] = 0.0
            if np.max(np.abs(res)) < 1e-14 * max(1e-12, np.max(V) * max(C_L_init, C_L_env)):
                break
            c_cur = np.maximum(1e-30, c_cur + solve_banded((1, 1), ab, -res))
        CL = c_cur
        for k in range(K_tr):
            a_k = dt * ka_ppm[k]
            b_k = 1.0 + dt * kd_arr[k]
            th[k] = (th_old[k] + a_k * CL) / (b_k + a_k * CL)
        CL_hist[n + 1] = CL[ipk]

    M1 = float(np.sum(V * (CL + np.sum(N_arr[:, None] * th, axis=0))))
    return dict(r=r, sh=sh, psi=psi, ts=ts, CL=CL, th=th, CL_hist=CL_hist, ipk=ipk,
                mass_err=abs(M1 - M0) / max(1e-30, M0),
                boltz_ratio=float((CL[ipk] / CL[-1]) / np.exp(psi[ipk] - psi[-1])))


# ==============================================================================
# 4. 1D SLAB / CYLINDER IMPLICIT McNABB-FOSTER PDE (TDS, OUTGASSING, PERMEATION, CCT)
# ==============================================================================
def mf_1d_step(CL, th, traps, dt, T, dx, V, geom_face, c_left=None, c_right=0.0):
    """Single Backward-Euler Newton step for 1D planar (geom_face=1) or cylindrical (geom_face=r_half)
    multi-trap McNabb-Foster reaction-diffusion."""
    Nx = len(CL)
    DL = D_L(T)
    c_face = geom_face * (DL / dx)
    K_tr = len(traps)
    N_arr = np.array([tr["N_ppm"] for tr in traps], dtype=float)
    Eb_arr = np.array([tr["Eb_J"] for tr in traps], dtype=float)
    nu_arr = np.array([tr.get("nu", NU0) for tr in traps], dtype=float)
    kd = nu_arr * np.exp(-(Eb_arr + E_M) / (R_GAS * T))
    ka = kd * np.exp(Eb_arr / (R_GAS * T)) * PPMW_TO_THL

    CL_old, th_old, c_cur = CL.copy(), th.copy(), CL.copy()
    scale = max(1e-9, float(np.max(V)) * max(1e-6, float(np.max(CL_old)), c_left or 0.0, c_right or 0.0))
    for _ in range(20):
        td = np.zeros(Nx)
        dtd = np.zeros(Nx)
        for k in range(K_tr):
            ak = dt * ka[k]
            bk = 1.0 + dt * kd[k]
            den = bk + ak * c_cur
            td += N_arr[k] * ((th_old[k] + ak * c_cur) / den - th_old[k])
            dtd += N_arr[k] * (ak * (bk - th_old[k]) / (den ** 2))
        F = c_face * (c_cur[:-1] - c_cur[1:])
        res = V * ((c_cur - CL_old) + td)
        res[:-1] += dt * F
        res[1:] -= dt * F
        ab = np.zeros((3, Nx))
        ab[1, :] = V * (1.0 + dtd)
        ab[1, :-1] += dt * c_face
        ab[1, 1:] += dt * c_face
        ab[0, 1:] = -dt * c_face
        ab[2, :-1] = -dt * c_face
        if c_left is not None:
            res[0] = c_cur[0] - c_left
            ab[1, 0] = 1.0
            ab[0, 1] = 0.0
        if c_right is not None:
            res[-1] = c_cur[-1] - c_right
            ab[1, -1] = 1.0
            ab[2, -2] = 0.0
        if np.max(np.abs(res)) < 1e-13 * scale:
            break
        c_cur = np.maximum(0.0, c_cur + solve_banded((1, 1), ab, -res))
    th_new = np.zeros_like(th)
    for k in range(K_tr):
        ak = dt * ka[k]
        bk = 1.0 + dt * kd[k]
        th_new[k] = (th_old[k] + ak * c_cur) / (bk + ak * c_cur)
    return c_cur, th_new


def simulate_permeation_1d(traps, CL_entry, L=1.0e-3, T=303.15, Nx=61, Nt=300, t_max=None,
                           pre_saturated=False, init_state=None, return_state=False):
    """Electrochemical permeation transient through membrane of thickness L (x in [0, L]).
    Returns (t_arr, J_norm, t63, D_eff_63) [plus (CL, th) if return_state=True]."""
    dx = L / (Nx - 1)
    V = np.full(Nx, dx)
    V[0] *= 0.5
    V[-1] *= 0.5
    g_face = np.ones(Nx - 1)
    K_tr = len(traps)
    if init_state is not None:
        CL, th = init_state[0].copy(), init_state[1].copy()
    else:
        CL = np.zeros(Nx)
        th = np.zeros((K_tr, Nx))
        if pre_saturated:
            for k, tr in enumerate(traps):
                if tr["Eb_J"] > 50000.0:
                    th[k, :] = 1.0
    if t_max is None:
        _, _, _, deff_est = oriani_partition(0.5 * CL_entry, traps, T)
        t_deep = sum(tr["N_ppm"] for tr in traps if tr["Eb_J"] > 45000.0) * (L ** 2) / (2.0 * D_L(T) * max(1e-9, CL_entry))
        t_max = max(60.0, 2.0 * (L ** 2 / max(1e-13, deff_est) + t_deep))
    ts = np.concatenate(([0.0], np.geomspace(max(1e-3, t_max * 1e-5), t_max, Nt)))
    J_ss = D_L(T) * CL_entry / L
    J_norm = np.zeros(len(ts))
    J_norm[0] = (D_L(T) * (CL[-2] - CL[-1]) / dx) / J_ss
    for n in range(len(ts) - 1):
        dt = ts[n + 1] - ts[n]
        CL, th = mf_1d_step(CL, th, traps, dt, T, dx, V, g_face, c_left=CL_entry, c_right=0.0)
        J_out = D_L(T) * (CL[-2] - CL[-1]) / dx
        J_norm[n + 1] = J_out / J_ss
    idx = np.where(J_norm >= 0.63)[0]
    if len(idx):
        k = int(idx[0])
        t63 = float(ts[k - 1] + (ts[k] - ts[k - 1]) * (0.63 - J_norm[k - 1]) / max(1e-15, J_norm[k] - J_norm[k - 1]))
    else:
        t63 = float(t_max)
    if return_state:
        return ts, J_norm, t63, float((L ** 2) / (6.0 * t63)), (CL, th)
    return ts, J_norm, t63, float((L ** 2) / (6.0 * t63))


def degas_permeation_1d(traps, state, L=1.0e-3, T=303.15, t_degas=3600.0, Nt=80):
    """Open-circuit / zero-concentration degassing hold between 1st and 2nd Devanathan-Stachurski transients."""
    CL, th = state[0].copy(), state[1].copy()
    Nx = len(CL)
    dx = L / (Nx - 1)
    V = np.full(Nx, dx)
    V[0] *= 0.5
    V[-1] *= 0.5
    g_face = np.ones(Nx - 1)
    dts = np.diff(np.concatenate(([0.0], np.geomspace(1e-2, t_degas, Nt))))
    for dt in dts:
        CL, th = mf_1d_step(CL, th, traps, dt, T, dx, V, g_face, c_left=0.0, c_right=0.0)
    return CL, th


def simulate_cylinder_outgassing(traps, C_tot_init, R_cyl=5.0e-3, t_hours=72.0, T=293.15, Nr=51, Nt=180):
    """Radial cylindrical RT outgassing (r in [0, R_cyl], zero flux at r=0, CL(R_cyl)=0)."""
    r = np.linspace(0.0, R_cyl, Nr)
    dr = R_cyl / (Nr - 1)
    r_half = 0.5 * (r[:-1] + r[1:])
    r_edges = np.concatenate(([0.0], r_half, [R_cyl]))
    V = 0.5 * (r_edges[1:] ** 2 - r_edges[:-1] ** 2)
    V_tot = 0.5 * R_cyl ** 2
    CL0 = invert_CL_from_Ctot(C_tot_init, traps, T)
    _, th0, _, _ = oriani_partition(CL0, traps, T)
    CL = np.full(Nr, CL0)
    th = np.array([np.full(Nr, th0[k]) for k in range(len(traps))])
    N_arr = np.array([tr["N_ppm"] for tr in traps], dtype=float)
    ts = np.linspace(0.0, t_hours * 3600.0, Nt + 1)
    C_avg = np.zeros(Nt + 1)
    C_avg[0] = C_tot_init
    for n in range(Nt):
        CL, th = mf_1d_step(CL, th, traps, ts[n + 1] - ts[n], T, dr, V, r_half, c_left=None, c_right=0.0)
        C_avg[n + 1] = float(np.sum(V * (CL + np.sum(N_arr[:, None] * th, axis=0))) / V_tot)
    return ts / 3600.0, C_avg


def simulate_slab_tds(traps, CL0_ppm, L=1.5e-3, Phi_Ks=100.0 / 3600.0, T0=298.15, Tmax=773.15,
                      t_hold=900.0, Nx=51, Nt=400, CL_init_arr=None, th_init_arr=None):
    """Symmetric half-slab x in [0, L/2] coupled McNabb-Foster TDS ramp."""
    Lh = 0.5 * L
    dx = Lh / (Nx - 1)
    V = np.full(Nx, dx)
    V[0] *= 0.5
    V[-1] *= 0.5
    g_face = np.ones(Nx - 1)
    K_tr = len(traps)
    N_arr = np.array([tr["N_ppm"] for tr in traps], dtype=float)
    Eb_arr = np.array([tr["Eb_J"] for tr in traps], dtype=float)
    K0 = np.exp(Eb_arr / (R_GAS * T0))
    if CL_init_arr is not None:
        CL = CL_init_arr.copy()
        th = th_init_arr.copy()
    else:
        CL = np.full(Nx, float(CL0_ppm))
        th = np.array([np.full(Nx, (K0[k] * PPMW_TO_THL * CL0_ppm) / (1.0 + K0[k] * PPMW_TO_THL * CL0_ppm)) for k in range(K_tr)])
    if t_hold > 0.0:
        dts = np.geomspace(1.0, t_hold / 5.0, 20)
        dts = dts * (t_hold / np.sum(dts))
        for dt_h in dts:
            CL, th = mf_1d_step(CL, th, traps, dt_h, T0, dx, V, g_face, c_left=None, c_right=0.0)
    t_end = (Tmax - T0) / Phi_Ks
    dt = t_end / Nt
    Ts = np.linspace(T0, Tmax, Nt + 1)
    flux = np.zeros(Nt + 1)
    for n in range(Nt):
        M_old = float(np.sum(V * (CL + np.sum(N_arr[:, None] * th, axis=0))))
        CL, th = mf_1d_step(CL, th, traps, dt, Ts[n + 1], dx, V, g_face, c_left=None, c_right=0.0)
        M_new = float(np.sum(V * (CL + np.sum(N_arr[:, None] * th, axis=0))))
        flux[n + 1] = max(0.0, (M_old - M_new) / (Lh * dt))
    return Ts - 273.15, flux


def simulate_isothermal_hge_1d(traps, CL0_ppm, L=1.2e-3, T_ext=538.15, times_min=(15.0, 30.0, 45.0, 60.0),
                               Nx=61, steps_per_interval=60, theta_init=None):
    """Symmetric half-slab x in [0, L/2] coupled McNabb-Foster isothermal hot-gas extraction (HGE) PDE."""
    Lh = 0.5 * L
    dx = Lh / (Nx - 1)
    V = np.full(Nx, dx)
    V[0] *= 0.5
    V[-1] *= 0.5
    g_face = np.ones(Nx - 1)
    K_tr = len(traps)
    N_arr = np.array([tr["N_ppm"] for tr in traps], dtype=float)
    CL = np.full(Nx, float(CL0_ppm))
    if theta_init is not None:
        th = np.array([np.full(Nx, float(theta_init[k])) for k in range(K_tr)])
    else:
        _, th0, _, _ = oriani_partition(CL0_ppm, traps, T=298.15)
        th = np.array([np.full(Nx, float(th0[k])) for k in range(K_tr)])
    M0 = float(np.sum(V * (CL + np.sum(N_arr[:, None] * th, axis=0))))
    out = {}
    t_prev = 0.0
    for tm in sorted(times_min):
        dt = (tm - t_prev) * 60.0 / steps_per_interval
        for _ in range(steps_per_interval):
            CL, th = mf_1d_step(CL, th, traps, dt, T_ext, dx, V, g_face, c_left=None, c_right=0.0)
        M_now = float(np.sum(V * (CL + np.sum(N_arr[:, None] * th, axis=0))))
        out[float(tm)] = float(1.0 - M_now / max(1e-30, M0))
        t_prev = tm
    return out


def fickian_slab_extracted_frac(t_val, tau0):
    """Exact 1D diffusion-controlled Fickian slab extraction fraction with fundamental mode decay time tau0."""
    n = np.arange(150)
    odd2 = (2.0 * n + 1.0) ** 2
    return float(1.0 - (8.0 / (np.pi ** 2)) * np.sum(np.exp(-odd2 * (t_val / tau0)) / odd2))


def ea_kissinger_retrapping(gamma, Eb_kJ=25.0, Em_kJ=E_M / 1000.0):
    """Exact Theorem 3 Kissinger apparent activation energy under diffusion-retrapping:
       E_a^Kiss(gamma) = E_D(gamma) + [gamma / (1 + gamma)^2] * (E_b^2 / E_D(gamma)),
       where E_D(gamma) = E_m + [gamma / (1 + gamma)] * E_b is the isothermal D_eff Arrhenius slope."""
    Ed = Em_kJ + (gamma / (1.0 + gamma)) * Eb_kJ
    return Ed + (gamma / ((1.0 + gamma) ** 2)) * (Eb_kJ ** 2) / Ed


def simulate_cct_cycles(traps, CL_wet=1.5e-4, L=3.0e-3, n_cycles=110,
                        t_wet=375.0 * 60.0, t_dry=345.0 * 60.0, T=298.15, Nx=41, n_sub=4):
    """Lee et al. (2019) 110-cycle wet/dry cyclic corrosion test (CCT) in 1D symmetric slab."""
    Lh = 0.5 * L
    dx = Lh / (Nx - 1)
    V = np.full(Nx, dx)
    V[0] *= 0.5
    V[-1] *= 0.5
    g_face = np.ones(Nx - 1)
    K_tr = len(traps)
    N_arr = np.array([tr["N_ppm"] for tr in traps], dtype=float)
    CL = np.zeros(Nx)
    th = np.zeros((K_tr, Nx))
    cyc_hist = np.zeros((n_cycles + 1, K_tr + 2))  # cycle, C_L, C_tr_0, ...
    for cyc in range(1, n_cycles + 1):
        for _ in range(n_sub):
            CL, th = mf_1d_step(CL, th, traps, t_wet / n_sub, T, dx, V, g_face, c_left=None, c_right=CL_wet)
        for _ in range(n_sub):
            CL, th = mf_1d_step(CL, th, traps, t_dry / n_sub, T, dx, V, g_face, c_left=None, c_right=0.0)
        cyc_hist[cyc, 0] = cyc
        cyc_hist[cyc, 1] = float(np.sum(V * CL) / Lh)
        for k in range(K_tr):
            cyc_hist[cyc, 2 + k] = float(np.sum(V * N_arr[k] * th[k]) / Lh)
    return cyc_hist, CL, th


# ==============================================================================
# MAIN EXECUTION
# ==============================================================================
def main():
    print("=" * 80)
    print("PC-001448: TRAP-RESOLVED MODEL OF REVERSIBLE VS DEEP HYDROGEN TRAPS IN STEELS")
    print("=" * 80)

    # --------------------------------------------------------------------------
    # 1. EXACT LIMITING CASES & CONVERGENCE AUDITS
    # --------------------------------------------------------------------------
    print("\n[1] Exact Limiting-Case Audits & PDE Convergence Verification:")
    tr_conv = [dict(N_ppm=1.5, Eb_J=26000.0), dict(N_ppm=0.8, Eb_J=65000.0)]
    ss_chk = solve_notch_mf(tr_conv, C_L_init=1e-3, t_end=1e9, Nr=121, Nt=100, bc="open_far")
    print(f"  Limit 1 (Boltzmann-Oriani steady state): (CL_pk/CL_far)/exp(dpsi) = {ss_chk['boltz_ratio']:.15f}")

    # Limit 2: Open-system invariance to deep & reversible traps at steady state
    ss_no_deep = solve_notch_mf([dict(N_ppm=1.5, Eb_J=26000.0)], C_L_init=1e-3, t_end=1e9, Nr=121, Nt=100, bc="open_far")
    open_inv_err = abs(ss_chk["CL"][ss_chk["ipk"]] - ss_no_deep["CL"][ss_no_deep["ipk"]]) / ss_no_deep["CL"][ss_no_deep["ipk"]]
    print(f"  Limit 2 (Open-system steady-state trap invariance): rel diff = {open_inv_err:.3e}")

    # Limit 3: Closed-system deep-trap saturation cliff (C_tot = 0.5 vs 1.5 ppmw for N_d = 1.0 ppmw, Eb=75 kJ/mol)
    tr_cliff = [dict(N_ppm=1.0, Eb_J=25000.0), dict(N_ppm=1.0, Eb_J=75000.0)]
    cl_below = invert_CL_from_Ctot(0.80, tr_cliff)
    cl_above = invert_CL_from_Ctot(1.20, tr_cliff)
    print(f"  Limit 3 (Deep-trap saturation cliff, N_d=1.0 ppmw, Eb=75 kJ/mol): C_L(0.80 ppmw)={cl_below:.3e} -> C_L(1.20 ppmw)={cl_above:.3e} ppmw ({cl_above/cl_below:.1e}x jump!)")

    # Limit 5: Exact analytical trap-free 1D Fickian permeation t63 (L=1 mm, 303.15 K)
    def _J_fick_exact(t_val, L_val_f=1.0e-3, T_val_f=303.15):
        n_f = np.arange(1, 200)
        return float(1.0 + 2.0 * np.sum(((-1.0) ** n_f) * np.exp(-(n_f ** 2) * (np.pi ** 2) * D_L(T_val_f) * t_val / (L_val_f ** 2))))
    t63_fick_exact = float(brentq(lambda tv: _J_fick_exact(tv) - 0.63, 1.0, 500.0))
    _, _, t63_fick_relied, _ = simulate_permeation_1d([], CL_entry=1e-3, L=1.0e-3, T=303.15, Nx=61, Nt=300, t_max=500.0)
    _, _, t63_fick_fine, _ = simulate_permeation_1d([], CL_entry=1e-3, L=1.0e-3, T=303.15, Nx=241, Nt=1200, t_max=500.0)
    print(f"  Limit 5 (Exact analytical trap-free Fickian permeation t63): exact={t63_fick_exact:.4f} s vs relied(61,300)={t63_fick_relied:.4f} s ({(t63_fick_relied/t63_fick_exact-1)*100:+.2f}%), fine(241,1200)={t63_fick_fine:.4f} s ({(t63_fick_fine/t63_fick_exact-1)*100:+.2f}%)")

    # Convergence Table 1: Radial Notch-Tip PDE (relying on Nr=121, Nt=80; testing TWO refinements beyond to Nr=481, Nt=320)
    print("  Convergence Table A — Radial Notch-Tip McNabb-Foster PDE (Closed, t=3600 s):")
    conv_notch = []
    for Nr, Nt in [(61, 40), (121, 80), (241, 160), (481, 320)]:
        o = solve_notch_mf(tr_conv, C_L_init=1e-3, t_end=3600.0, Nr=Nr, Nt=Nt, bc="closed")
        row = dict(Nr=Nr, Nt=Nt, CL_pk_ratio=float(o["CL"][o["ipk"]] / 1e-3),
                   th_rev_pk=float(o["th"][0, o["ipk"]]), th_deep_pk=float(o["th"][1, o["ipk"]]),
                   mass_err=float(o["mass_err"]))
        conv_notch.append(row)
        print(f"    Nr={Nr:3d}, Nt={Nt:3d}: CL_pk/CL0={row['CL_pk_ratio']:.6f}, th_rev={row['th_rev_pk']:.6f}, th_deep={row['th_deep_pk']:.6f}, mass_err={row['mass_err']:.2e}")

    # Convergence Table 2: 1D Slab Permeation PDE (relying on Nx=61, Nt=300; testing up to Nx=241, Nt=1200)
    print("  Convergence Table B — 1D Slab Permeation PDE (L=1 mm, T=303.15 K, Eb=42 kJ/mol, N=2 ppmw):")
    tr_pconv = [dict(N_ppm=2.0, Eb_J=42000.0)]
    conv_perm = []
    for Nx, Nt in [(31, 150), (61, 300), (121, 600), (241, 1200)]:
        _, _, t63, deff63 = simulate_permeation_1d(tr_pconv, CL_entry=2e-3, L=1.0e-3, T=303.15, Nx=Nx, Nt=Nt, t_max=1.5e5)
        conv_perm.append(dict(Nx=Nx, Nt=Nt, t63_s=t63, D_eff_m2s=deff63))
        print(f"    Nx={Nx:3d}, Nt={Nt:4d}: t63={t63:.3f} s, D_eff={deff63:.5e} m^2/s")

    # Convergence Table 3: 1D Slab TDS PDE (relying on Nx=41, Nt=400; testing up to Nx=161, Nt=1600)
    print("  Convergence Table C — 1D Slab TDS PDE (L=3 mm, 100 C/h, Eb=63 kJ/mol, N=0.45 ppmw):")
    tr_tds_conv = [dict(N_ppm=0.45, Eb_J=63000.0)]
    conv_tds = []
    for Nx, Nt in [(21, 200), (41, 400), (81, 800), (161, 1600)]:
        Ts_c, fl_c = simulate_slab_tds(tr_tds_conv, CL0_ppm=1e-3, L=3.0e-3, Phi_Ks=100.0 / 3600.0, Tmax=623.15, t_hold=900.0, Nx=Nx, Nt=Nt)
        tp_c = float(Ts_c[5 + int(np.argmax(fl_c[5:]))])
        area_c = float(np.trapezoid(fl_c, (Ts_c - Ts_c[0]) / (100.0 / 3600.0)))
        conv_tds.append(dict(Nx=Nx, Nt=Nt, Tp_C=tp_c, integrated_H_ppm=area_c))
        print(f"    Nx={Nx:3d}, Nt={Nt:4d}: Tp={tp_c:.3f} C, integrated H={area_c:.6f} ppmw")

    # Non-monotonic steady-state D_eff(Eb) & Physically Exact 3-Stage Devanathan-Stachurski 1st->Degas->2nd Transient
    Eb_sweep = np.linspace(15.0, 85.0, 36)
    Deff_ss_ratio = []
    for eb in Eb_sweep:
        _, _, _, df = oriani_partition(1e-4, [dict(N_ppm=3.0, Eb_J=eb * 1e3)], T=298.15)
        Deff_ss_ratio.append(df / D_L(298.15))
    tr_2perm = [dict(N_ppm=1.5, Eb_J=38000.0), dict(N_ppm=0.6, Eb_J=70000.0)]
    t_p1, J_p1, t63_1, D_p1, st_p1 = simulate_permeation_1d(tr_2perm, CL_entry=5e-3, L=1.0e-3, T=303.15, Nx=61, Nt=300, t_max=20000.0, return_state=True)
    st_deg = degas_permeation_1d(tr_2perm, st_p1, L=1.0e-3, T=303.15, t_degas=21600.0, Nt=80)
    t_p2, J_p2, t63_2, D_p2 = simulate_permeation_1d(tr_2perm, CL_entry=5e-3, L=1.0e-3, T=303.15, Nx=61, Nt=300, t_max=20000.0, init_state=st_deg)
    print(f"  Permeation 1st vs 2nd transient (exact 3-stage DS cycle, 0.6 ppmw @ 70 kJ/mol): t63_1st={t63_1:.1f} s (D={D_p1:.2e}) vs t63_2nd={t63_2:.1f} s (D={D_p2:.2e}, {t63_1/t63_2:.2f}x faster; J2(0)={J_p2[0]:.2e}!)")

    # --------------------------------------------------------------------------
    # 2. BENCHMARK B: LEE ET AL. (2019, Sci. Rep. 9, 5219, PMC6435655)
    # --------------------------------------------------------------------------
    print("\n[2] Benchmark B — Lee et al. (2019, PMC6435655): Closed vs Open Duality & CCT Ratcheting:")
    d_lee_sum = pd.read_csv(os.path.join(DATA_DIR, "lee2019_summary.csv")).set_index("steel")
    d_lee_tds = pd.read_csv(os.path.join(DATA_DIR, "lee2019_fig3a_tds.csv"))
    d4a = pd.read_csv(os.path.join(DATA_DIR, "lee2019_fig4a_nfs_vs_H.csv"))
    d4b = pd.read_csv(os.path.join(DATA_DIR, "lee2019_fig4b_nfs_vs_ic.csv"))
    # Verify Fig. 3a TDS integrated uptake ratios directly from lee2019_fig3a_tds.csv:
    lee_tds_int = {}
    for st_t, grp_t in d_lee_tds.groupby("steel"):
        grp_t = grp_t.sort_values("T_C")
        area_t = float(np.trapezoid(np.maximum(0.0, grp_t["rate_ppm_s"].values), grp_t["T_C"].values))
        tp_t = float(grp_t.loc[grp_t["rate_ppm_s"].idxmax(), "T_C"])
        lee_tds_int[st_t] = dict(area_ppm_C_s=area_t, Tp_C=tp_t)
    a_1cr_tds = lee_tds_int["1Cr"]["area_ppm_C_s"]
    for st_t in lee_tds_int:
        lee_tds_int[st_t]["R10_from_csv"] = float(lee_tds_int[st_t]["area_ppm_C_s"] / a_1cr_tds)
    print("  Fig. 3a TDS CSV check (R_10 vs summary): " + ", ".join(
        f"{st_t}={lee_tds_int[st_t]['R10_from_csv']:.2f}x (Tp={lee_tds_int[st_t]['Tp_C']:.1f} C)" for st_t in ["1Cr", "2Cr", "1Cr-0.2V", "1Cr-0.4Mo"]
    ))

    # Calibrate HEDE ONLY on alloy-carbide-free 1Cr (Fig. 4a)
    s1a = d4a[d4a["steel"] == "1Cr"]
    nfs0_1cr = float(d_lee_sum.loc["1Cr", "NFS0_MPa"])
    p_1cr, _ = curve_fit(lambda H, aH, Hh: nfs0_1cr * (1.0 - aH * (H / (H + Hh))),
                         s1a["H_ppm"].values, s1a["NFS_MPa"].values, p0=[0.8, 0.2], bounds=([0.1, 0.01], [0.95, 2.0]))
    alpha_H_lee, H_half_1Cr = float(p_1cr[0]), float(p_1cr[1])
    print(f"  Baseline 1Cr HEDE calibration ONLY: alpha_H={alpha_H_lee:.3f}, H_half_1Cr={H_half_1Cr:.4f} ppm")

    # Zero-fit closed-system Fig. 4a predictions from Fig. 3a TDS uptake ratio R_10 ONLY
    lee_closed_res = {}
    for st in ["1Cr", "1Cr-0.2V", "1Cr-0.4Mo", "2Cr"]:
        sub = d4a[d4a["steel"] == st]
        R10 = float(d_lee_sum.loc[st, "R_10"])
        nfs0 = float(d_lee_sum.loc[st, "NFS0_MPa"])
        H_half_st = R10 * H_half_1Cr
        pred = nfs0 * (1.0 - alpha_H_lee * (sub["H_ppm"].values / (sub["H_ppm"].values + H_half_st)))
        rmse = float(np.sqrt(np.mean((sub["NFS_MPa"].values - pred) ** 2)))
        bias = float(np.mean(pred - sub["NFS_MPa"].values))
        # Critical [H_C] at 90% UTS = 1440 MPa (Lee Eq. 2)
        th_c = (1.0 - 1440.0 / nfs0) / alpha_H_lee
        HC_pred = float(H_half_st * th_c / (1.0 - th_c))
        # Empirical [H_C] from monotonic fit of observed points on Fig 4a
        p_obs, _ = curve_fit(lambda H, aH, Hh: nfs0 * (1.0 - aH * (H / (H + Hh))),
                             sub["H_ppm"].values, sub["NFS_MPa"].values, p0=[0.8, 0.2], bounds=([0.2, 0.01], [0.98, 5.0]))
        th_c_obs = (1.0 - 1440.0 / nfs0) / p_obs[0]
        HC_obs = float(p_obs[1] * th_c_obs / (1.0 - th_c_obs)) if th_c_obs < 0.99 else np.nan
        lee_closed_res[st] = dict(R_10=R10, RMSE_MPa=rmse, bias_MPa=bias, HC_pred_ppm=HC_pred, HC_obs_ppm=HC_obs)
        print(f"  Closed Fig 4a [{st:9s}, R10={R10:.2f}x]: Zero-fit RMSE={rmse:5.1f} MPa (bias={bias:+6.1f}) | [H_C]@1440MPa pred={HC_pred:.3f} vs obs={HC_obs:.3f} ppm")

    # Open-system Fig. 4b test: calibrate ONLY charging scale i_half on 1Cr (fixed alpha_H_lee)
    s1b = d4b[d4b["steel"] == "1Cr"]
    p_ic, cov_ic = curve_fit(lambda ic, ih: nfs0_1cr * (1.0 - alpha_H_lee * (np.sqrt(np.maximum(0.0, ic)) / (np.sqrt(np.maximum(0.0, ic)) + np.sqrt(ih)))),
                             s1b["current_A_m2"].values, s1b["NFS_MPa"].values, p0=[80.0], bounds=([1.0], [5000.0]))
    i_half_1Cr = float(p_ic[0])
    # Covariance / Monte Carlo uncertainty propagation on 1Cr calibration & free 2-param Fig. 4b sensitivity:
    _, cov_1cr = curve_fit(lambda H, aH, Hh: nfs0_1cr * (1.0 - aH * (H / (H + Hh))),
                           s1a["H_ppm"].values, s1a["NFS_MPa"].values, p0=[0.8, 0.2], bounds=([0.1, 0.01], [0.95, 2.0]))
    saH_1cr = float(np.sqrt(cov_1cr[0, 0]))
    sih_1cr = float(np.sqrt(cov_ic[0, 0]))
    p_1b_free, _ = curve_fit(lambda ic, a2, ih2: nfs0_1cr * (1.0 - a2 * (np.sqrt(np.maximum(0.0, ic)) / (np.sqrt(np.maximum(0.0, ic)) + np.sqrt(ih2)))),
                             s1b["current_A_m2"].values, s1b["NFS_MPa"].values, p0=[0.8, 80.0], bounds=([0.1, 1.0], [0.99, 5000.0]))
    rng_lee = np.random.default_rng(42)
    aH_mc = rng_lee.normal(alpha_H_lee, saH_1cr, 2000)
    ih_mc = np.maximum(5.0, rng_lee.normal(i_half_1Cr, sih_1cr, 2000))
    lee_open_res = {}
    for st in ["1Cr", "1Cr-0.4Mo", "1Cr-0.2V", "2Cr"]:
        sub = d4b[d4b["steel"] == st]
        nfs0 = float(d_lee_sum.loc[st, "NFS0_MPa"])
        s_ic = np.sqrt(np.maximum(0.0, sub["current_A_m2"].values))
        pred = nfs0 * (1.0 - alpha_H_lee * (s_ic / (s_ic + np.sqrt(i_half_1Cr))))
        rmse = float(np.sqrt(np.mean((sub["NFS_MPa"].values - pred) ** 2)))
        bias = float(np.mean(pred - sub["NFS_MPa"].values))
        ch_m = sub["current_A_m2"].values >= 3.0
        ch_pos = sub["current_A_m2"].values > 0.0
        coh_ratio = float(np.mean(sub["NFS_MPa"].values[ch_m] / pred[ch_m]))
        coh_ratio_pos = float(np.mean(sub["NFS_MPa"].values[ch_pos] / pred[ch_pos]))
        deficit_pct_ge3 = (1.0 - coh_ratio) * 100.0
        deficit_pct_pos = (1.0 - coh_ratio_pos) * 100.0
        sic_m = s_ic[ch_m][None, :]
        preds_mc = nfs0 * (1.0 - aH_mc[:, None] * (sic_m / (sic_m + np.sqrt(ih_mc[:, None]))))
        ratios_mc = np.mean(sub["NFS_MPa"].values[ch_m][None, :] / preds_mc, axis=1)
        def_mc_mean = float((1.0 - np.mean(ratios_mc)) * 100.0)
        def_mc_std = float(np.std(ratios_mc) * 100.0)
        pred_f2 = nfs0 * (1.0 - float(p_1b_free[0]) * (s_ic[ch_m] / (s_ic[ch_m] + np.sqrt(float(p_1b_free[1])))))
        def_free2_pct = float((1.0 - np.mean(sub["NFS_MPa"].values[ch_m] / pred_f2)) * 100.0)
        lee_open_res[st] = dict(RMSE_MPa=rmse, bias_MPa=bias, obs_over_pred_ratio=coh_ratio,
                                deficit_pct_ge3=deficit_pct_ge3, deficit_mc_mean_pct=def_mc_mean,
                                deficit_mc_std_pct=def_mc_std, deficit_free2param_pct=def_free2_pct,
                                obs_over_pred_all_pos=coh_ratio_pos, deficit_pct_all_pos=deficit_pct_pos)
        tag = "diffusible M7C3 (Lee 2019)" if st == "2Cr" else d_lee_sum.loc[st, "carbide"]
        print(f"  Open   Fig 4b [{st:9s}, {tag:26s}]: RMSE={rmse:5.1f} MPa (bias={bias:+6.1f}) | obs/pred(i>=3)={coh_ratio:.3f} ({-deficit_pct_ge3:+.1f}%, MC={def_mc_mean:.1f}+/-{def_mc_std:.1f}%, free-2p={def_free2_pct:.1f}%)")

    # Nonlinear finite-capacity Oriani check on Fig. 4a (testing whether dilute Henry's-law approximation causes VC/MoC residuals):
    lee_finite_cap = {}
    for st in ["1Cr-0.2V", "1Cr-0.4Mo"]:
        sub = d4a[d4a["steel"] == st]
        R10 = float(d_lee_sum.loc[st, "R_10"])
        nfs0 = float(d_lee_sum.loc[st, "NFS0_MPa"])
        H_c10 = (R10 - 1.0) * 0.08  # ppm trapped in carbides at 10 A/m^2 (1Cr H=0.08 ppm)
        rows_fc = []
        for Nc in [0.5, 0.8, 1.2, 2.0, 5.0]:
            b_sat = H_c10 / (Nc - H_c10)
            pr_fc = []
            for H in sub["H_ppm"].values:
                if H <= 0.0:
                    pr_fc.append(nfs0)
                else:
                    xv = brentq(lambda x: 0.08 * x + Nc * b_sat * x / (1.0 + b_sat * x) - H, 0.0, H / 0.08 + 1.0)
                    H_eq = 0.08 * xv
                    pr_fc.append(nfs0 * (1.0 - alpha_H_lee * (H_eq / (H_eq + H_half_1Cr))))
            pr_fc = np.array(pr_fc)
            rows_fc.append(dict(N_carb_ppm=Nc, theta_at_10Am2=float(H_c10 / Nc),
                                RMSE_MPa=float(np.sqrt(np.mean((sub["NFS_MPa"].values - pr_fc) ** 2))),
                                bias_MPa=float(np.mean(pr_fc - sub["NFS_MPa"].values))))
        lee_finite_cap[st] = rows_fc
        print(f"  Finite-cap Oriani Fig 4a [{st:9s}]: RMSE increases from {lee_closed_res[st]['RMSE_MPa']:.1f} (dilute) -> {rows_fc[-1]['RMSE_MPa']:.1f} (5 ppm) -> {rows_fc[0]['RMSE_MPa']:.1f} MPa (0.5 ppm)")

    # Stress-coupled Theorem 1 HEDE sensitivity (testing whether +200 MPa higher NFS0 in VC/MoC explains open shortfalls via exp(M_h*sigma*V_H/RT)):
    def _solve_sc_hede(x_arr, nfs0_v, aH_v, xh_v, M_h_v, is_open=False):
        out_v = np.zeros(len(x_arr))
        for i_v, xv in enumerate(x_arr):
            if xv <= 0.0:
                out_v[i_v] = nfs0_v
                continue
            num_v = np.sqrt(xv) / np.sqrt(xh_v) if is_open else xv / xh_v
            out_v[i_v] = float(brentq(lambda s: s - nfs0_v * (1.0 - aH_v * (num_v * np.exp(M_h_v * s * 1e6 * V_H / (R_GAS * 298.15))) / (1.0 + num_v * np.exp(M_h_v * s * 1e6 * V_H / (R_GAS * 298.15)))), 0.01 * nfs0_v, nfs0_v))
        return out_v
    lee_stress_coupled = {}
    for M_h_v in [1.0, 2.0]:
        pa_sc, _ = curve_fit(lambda H, a, hh: _solve_sc_hede(H, nfs0_1cr, a, hh, M_h_v, False),
                             s1a["H_ppm"].values, s1a["NFS_MPa"].values, p0=[0.84, 0.5], bounds=([0.2, 0.01], [0.98, 500.0]))
        pb_sc, _ = curve_fit(lambda ic, ih: _solve_sc_hede(ic, nfs0_1cr, float(pa_sc[0]), ih, M_h_v, True),
                             s1b["current_A_m2"].values, s1b["NFS_MPa"].values, p0=[500.0], bounds=([1.0], [1e7]))
        sc_rows = {}
        for st in ["1Cr", "1Cr-0.2V", "1Cr-0.4Mo", "2Cr"]:
            sa_s = d4a[d4a["steel"] == st]; sb_s = d4b[d4b["steel"] == st]
            nfs0_s = float(d_lee_sum.loc[st, "NFS0_MPa"]); R10_s = float(d_lee_sum.loc[st, "R_10"])
            pr_a = _solve_sc_hede(sa_s["H_ppm"].values, nfs0_s, float(pa_sc[0]), R10_s * float(pa_sc[1]), M_h_v, False)
            pr_b = _solve_sc_hede(sb_s["current_A_m2"].values, nfs0_s, float(pa_sc[0]), float(pb_sc[0]), M_h_v, True)
            m3_s = sb_s["current_A_m2"].values >= 3.0
            sc_rows[st] = dict(closed_RMSE_MPa=float(np.sqrt(np.mean((sa_s["NFS_MPa"].values - pr_a) ** 2))),
                               open_RMSE_MPa=float(np.sqrt(np.mean((sb_s["NFS_MPa"].values - pr_b) ** 2))),
                               open_deficit_pct_ge3=float((1.0 - np.mean(sb_s["NFS_MPa"].values[m3_s] / pr_b[m3_s])) * 100.0))
        lee_stress_coupled[f"Mh_{M_h_v:.1f}"] = sc_rows
        print(f"  Stress-coupled HEDE (M_h={M_h_v:.1f}): 1Cr closed RMSE={sc_rows['1Cr']['closed_RMSE_MPa']:.1f} | Open deficits: VC={sc_rows['1Cr-0.2V']['open_deficit_pct_ge3']:.1f}%, MoC={sc_rows['1Cr-0.4Mo']['open_deficit_pct_ge3']:.1f}%, 2Cr={sc_rows['2Cr']['open_deficit_pct_ge3']:.1f}%")

    # Model-free matched-i_c comparison (10 & 30 A/m^2) + free charging-exponent beta sensitivity (independent of Langmuir HEDE / sqrt(i_c)):
    lee_modelfree_matched = {}
    for ic_tgt in [10.0, 30.0]:
        r1_m = s1b.iloc[(s1b["current_A_m2"] - ic_tgt).abs().argmin()]
        n1_m = float(r1_m["NFS_MPa"] / nfs0_1cr)
        row_m = {}
        for st in ["1Cr-0.2V", "1Cr-0.4Mo", "2Cr"]:
            ss_m = d4b[d4b["steel"] == st]
            rs_m = ss_m.iloc[(ss_m["current_A_m2"] - ic_tgt).abs().argmin()]
            ns_m = float(rs_m["NFS_MPa"] / float(d_lee_sum.loc[st, "NFS0_MPa"]))
            row_m[st] = dict(ic_Am2=float(rs_m["current_A_m2"]), raw_diff_MPa=float(rs_m["NFS_MPa"] - r1_m["NFS_MPa"]),
                             norm_deficit_pct=float((1.0 - ns_m / n1_m) * 100.0))
        lee_modelfree_matched[f"ic_{int(ic_tgt)}Am2"] = row_m
    lee_beta_sens = {}
    for beta_v in [0.3, 0.5, 0.7, 1.0]:
        (ih_bv,), _ = curve_fit(lambda ic, ih: nfs0_1cr * (1.0 - alpha_H_lee * (np.maximum(0.0, ic) ** beta_v / (np.maximum(0.0, ic) ** beta_v + ih ** beta_v))),
                                s1b["current_A_m2"].values, s1b["NFS_MPa"].values, p0=[100.0], bounds=([1.0], [1e5]))
        b_rows = {}
        for st in ["1Cr-0.2V", "1Cr-0.4Mo", "2Cr"]:
            sub_b = d4b[d4b["steel"] == st]
            ic_b = sub_b["current_A_m2"].values
            pr_b = float(d_lee_sum.loc[st, "NFS0_MPa"]) * (1.0 - alpha_H_lee * (np.maximum(0.0, ic_b) ** beta_v / (np.maximum(0.0, ic_b) ** beta_v + float(ih_bv) ** beta_v)))
            m3_b = ic_b >= 3.0
            b_rows[st] = float((1.0 - np.mean(sub_b["NFS_MPa"].values[m3_b] / pr_b[m3_b])) * 100.0)
        lee_beta_sens[f"beta_{beta_v:.1f}"] = b_rows
    print(f"  Model-free matched-i_c deficits (10/30 A/m^2): VC={lee_modelfree_matched['ic_10Am2']['1Cr-0.2V']['norm_deficit_pct']:.1f}%/{lee_modelfree_matched['ic_30Am2']['1Cr-0.2V']['norm_deficit_pct']:.1f}%, MoC={lee_modelfree_matched['ic_10Am2']['1Cr-0.4Mo']['norm_deficit_pct']:.1f}%/{lee_modelfree_matched['ic_30Am2']['1Cr-0.4Mo']['norm_deficit_pct']:.1f}% | Free beta in [0.3,1.0]: VC={lee_beta_sens['beta_0.3']['1Cr-0.2V']:.1f}-{lee_beta_sens['beta_1.0']['1Cr-0.2V']:.1f}%, MoC={lee_beta_sens['beta_0.3']['1Cr-0.4Mo']:.1f}-{lee_beta_sens['beta_1.0']['1Cr-0.4Mo']:.1f}%")

    # Transient 110-cycle CCT wet-dry ratcheting PDE (Lee Fig. 6 & Fig. 8)
    # Parameterized mechanistically from Fig. 3a (cathodic 1Cr vs 1Cr-0.2V 4.6x peak @ ~95 C) & Fig. 8 (post-CCT VC peak @ ~187 C):
    #   1Cr: matrix reversible traps (N=0.25 ppm, Eb=43 kJ/mol -> Tp ~ 95 C at 100 C/h)
    #   1Cr-0.2V: reversible matrix + shallow coherent VC strain-field/interface traps (N=1.15 ppm, Eb=44 kJ/mol -> Tp ~ 98 C)
    #             + deeper coherent VC traps (N=0.45 ppm, Eb=63 kJ/mol -> Tp ~ 183 C at 100 C/h)
    tr_lee_1cr = [dict(N_ppm=0.25, Eb_J=43000.0)]
    tr_lee_vc = [dict(N_ppm=1.15, Eb_J=44000.0), dict(N_ppm=0.45, Eb_J=63000.0)]
    cct_1cr, CL_c1, th_c1 = simulate_cct_cycles(tr_lee_1cr, CL_wet=1.5e-4, L=3.0e-3, n_cycles=110)
    cct_vc, CL_cv, th_cv = simulate_cct_cycles(tr_lee_vc, CL_wet=1.5e-4, L=3.0e-3, n_cycles=110)
    c_vc_tot_end = float(cct_vc[-1, 1] + cct_vc[-1, 2] + cct_vc[-1, 3])
    c_vc_rev_end = float(cct_vc[-1, 1] + cct_vc[-1, 2])
    c_vc_carb_end = float(cct_vc[-1, 3])
    # Simulated post-CCT vs cathodic TDS peak shift (100 C/h):
    # Under cathodic precharging (CL0=5e-3 ppmw -> ~1.1 ppm total), the 1.15 ppm shallow/rev VC peak dominates (~100 C);
    # after 110 wet-dry CCT cycles, the shallow/rev peak outgasses during drying, leaving ONLY the deep VC peak (~183 C)!
    Ts_cath, fl_cath = simulate_slab_tds(tr_lee_vc, CL0_ppm=5e-3, L=3.0e-3, Phi_Ks=100.0 / 3600.0, Tmax=623.15, t_hold=900.0, Nx=41, Nt=400)
    Ts_cct, fl_cct = simulate_slab_tds(tr_lee_vc, CL0_ppm=1e-9, L=3.0e-3, Phi_Ks=100.0 / 3600.0, Tmax=623.15, t_hold=0.0, Nx=41, Nt=400, CL_init_arr=CL_cv, th_init_arr=th_cv)
    Tp_cath = float(Ts_cath[5 + int(np.argmax(fl_cath[5:]))])
    Tp_cct = float(Ts_cct[5 + int(np.argmax(fl_cct[5:]))])
    # Consistent HEDE prediction for post-CCT 1Cr-0.2V:
    # c_vc_rev_end sits inside 1Cr-0.2V's reversible population (N_rev = 1.15 ppm = 4.6x 1Cr's 0.25 ppm),
    # so the strictly consistent dilute-Henry HEDE scaling uses 4.61 * H_half_1Cr identically for both SSRT and CCT!
    nfs_ssrt_040 = float(2200.0 * (1.0 - alpha_H_lee * (0.40 / (0.40 + 4.61 * H_half_1Cr))))
    nfs_cct_pred = float(2200.0 * (1.0 - alpha_H_lee * (c_vc_rev_end / (c_vc_rev_end + 4.61 * H_half_1Cr))))
    print(f"  CCT 110-cycle ratcheting (idealized bare-slab drying): 1Cr C_tot={cct_1cr[-1,1]+cct_1cr[-1,2]:.4f} ppm (bare-slab limit; Lee Fig 6a/8 corrosion-layer retention 0.03-0.12 ppm) | 1Cr-0.2V C_tot={c_vc_tot_end:.4f} ppm (C_rev={c_vc_rev_end:.4f}, C_VC={c_vc_carb_end:.4f} = {c_vc_carb_end/c_vc_tot_end*100:.1f}% locked!)")
    print(f"  CCT vs SSRT TDS peak shift (100 C/h): cathodic={Tp_cath:.1f} C -> post-CCT={Tp_cct:.1f} C (shift=+{Tp_cct-Tp_cath:.1f} C vs Lee Fig 8: 95 C -> 187 C = +92 C!)")
    print(f"  CCT vs SSRT NFS at 0.40 ppm (consistent 4.61*H_half_1Cr): SSRT pred={nfs_ssrt_040:.0f} MPa (obs ~1600) vs idealized bare-slab post-CCT pred={nfs_cct_pred:.0f} MPa (Lee Fig 6b ~1900 MPa with wet/corrosion-layer reversible H)")

    # --------------------------------------------------------------------------
    # 3. BENCHMARK A: VALENTINI ET AL. (Jan 2026, Metals 16(2), 159) & MOHRBACHER ET AL. (2023)
    # --------------------------------------------------------------------------
    print("\n[3] Benchmark A — Valentini et al. (2026) & Mohrbacher et al. (2023, Table 4): 22MnB5 Ti vs Ti-Nb-V PHS (L=1.2 mm):")
    d_val = pd.read_csv(os.path.join(DATA_DIR, "valentini2026_summary.csv")).set_index("material")
    d_vk = pd.read_csv(os.path.join(DATA_DIR, "valentini2026_kissinger.csv"))
    d_vt1 = pd.read_csv(os.path.join(DATA_DIR, "valentini2026_tpd_22MnB5.csv"))
    d_vt2 = pd.read_csv(os.path.join(DATA_DIR, "valentini2026_tpd_NbV.csv"))
    d_vuts = pd.read_csv(os.path.join(DATA_DIR, "valentini2026_ssrt_uts.csv"))
    d_mohr = pd.read_csv(os.path.join(DATA_DIR, "mohrbacher2023_pags.csv")).set_index("material")
    for mat_u in ["22MnB5", "NbV"]:
        sub_u = d_vuts[d_vuts["material"] == mat_u]
        print(f"  SEP 1970 SSRT UTS [{mat_u:6s}]: C_H in [{sub_u['C_H_ppmw'].min():.2f}, {sub_u['C_H_ppmw'].max():.2f}] ppmw -> UTS [{sub_u['UTS_MPa'].max():.0f} -> {sub_u['UTS_MPa'].min():.0f} MPa] (Hc={d_val.loc[mat_u,'Hc_265C_ppmw']:.1f} ppmw)")
    # Full 23-point SEP 1970 logistic curve fit & horizontal shift uncertainty (testing shortfall across entire UTS curve):
    def _sigm_uts(H, U_hi, U_lo, H50, w):
        return U_lo + (U_hi - U_lo) / (1.0 + np.exp((H - H50) / w))
    sub_u22 = d_vuts[d_vuts["material"] == "22MnB5"]
    sub_unb = d_vuts[d_vuts["material"] == "NbV"]
    p_u22, cov_u22 = curve_fit(_sigm_uts, sub_u22["C_H_ppmw"].values, sub_u22["UTS_MPa"].values, p0=[1550, 800, 1.6, 0.3], bounds=([1400, 500, 0.5, 0.05], [1700, 1100, 3.0, 2.0]))
    p_unb, cov_unb = curve_fit(_sigm_uts, sub_unb["C_H_ppmw"].values, sub_unb["UTS_MPa"].values, p0=[1550, 900, 1.9, 0.3], bounds=([1400, 500, 0.5, 0.05], [1700, 1100, 3.0, 2.0]))
    H_all_v = np.concatenate([sub_u22["C_H_ppmw"].values, sub_unb["C_H_ppmw"].values])
    is_nb_v = np.concatenate([np.zeros(len(sub_u22)), np.ones(len(sub_unb))])
    U_all_v = np.concatenate([sub_u22["UTS_MPa"].values, sub_unb["UTS_MPa"].values])
    p_uj, cov_uj = curve_fit(lambda X, U_hi, U_lo, H50, w, dH: _sigm_uts(X[0] - X[1] * dH, U_hi, U_lo, H50, w),
                             (H_all_v, is_nb_v), U_all_v, p0=[1550, 850, 1.6, 0.3, 0.5])
    dH_joint_uts, sdH_joint_uts = float(p_uj[4]), float(np.sqrt(cov_uj[4, 4]))
    print(f"  SEP 1970 full 23-pt fit: 22MnB5 U_lo={p_u22[1]:.0f} MPa (H50={p_u22[2]:.3f}) vs NbV U_lo={p_unb[1]:.0f} MPa (+{p_unb[1]-p_u22[1]:.0f} MPa plateau, H50={p_unb[2]:.3f}) | joint shift=+{dH_joint_uts:.3f}+/-{sdH_joint_uts:.3f} ppmw")

    # Kissinger regression on Valentini Fig. 4 -> exact isothermal release times at 265 C & 25 C + full 2x2 covariance propagation
    val_kiss = {}
    for ser, grp in d_vk.groupby("series"):
        (sl, ic), cov_k = np.polyfit(grp["inv_Tp_K"], grp["ln_Tp2_over_Phi"], 1, cov=True)
        Ea_kJ = float(sl * R_GAS / 1000.0)
        Ea_se_kJ = float(np.sqrt(cov_k[0, 0]) * R_GAS / 1000.0)
        nu_s = float((sl / np.exp(ic)) / 60.0)
        tau_265_min = float(((1.0 / nu_s) * np.exp(sl / 538.15)) / 60.0)
        # Delta-method 1-sigma band on ln(tau_265_min) = ic + sl/538.15 - ln(sl)
        grad_k = np.array([1.0 / 538.15 - 1.0 / sl, 1.0])
        sd_lntau = float(np.sqrt(grad_k @ cov_k @ grad_k))
        tau_265_lo = float(tau_265_min * np.exp(-sd_lntau))
        tau_265_hi = float(tau_265_min * np.exp(sd_lntau))
        tau_25_h = float(((1.0 / nu_s) * np.exp(sl / 298.15)) / 3600.0)
        val_kiss[ser] = dict(Ea_kJ=Ea_kJ, Ea_se_kJ=Ea_se_kJ, nu_eff_s=nu_s,
                             tau_265C_min=tau_265_min, tau_265C_1sig_min=[tau_265_lo, tau_265_hi],
                             tau_25C_h=tau_25_h)
        print(f"  Kissinger [{ser:12s}]: Ea={Ea_kJ:.2f}+/-{Ea_se_kJ:.2f} kJ/mol, nu_eff={nu_s:.3e} s^-1 | tau(265C)={tau_265_min:.1f} [{tau_265_lo:.1f}-{tau_265_hi:.1f}] min, tau(25C)={tau_25_h:.1f} h")
    # Leave-one-out Kissinger jackknife on NbV_peak2 (4 heating rates):
    p2_jk_df = d_vk[d_vk["series"] == "NbV_peak2"].reset_index(drop=True)
    tau2_jk_vals = []
    for drop_j in range(len(p2_jk_df)):
        sub_j = p2_jk_df.drop(index=drop_j)
        sl_j, ic_j = np.polyfit(sub_j["inv_Tp_K"], sub_j["ln_Tp2_over_Phi"], 1)
        nu_j = float((sl_j / np.exp(ic_j)) / 60.0)
        tau2_jk_vals.append(float(((1.0 / nu_j) * np.exp(sl_j / 538.15)) / 60.0))
    val_kiss["NbV_peak2"]["tau_265C_jackknife_min"] = [float(min(tau2_jk_vals)), float(max(tau2_jk_vals))]
    print(f"  Kissinger [NbV_peak2   ] leave-one-out jackknife tau(265C): [{min(tau2_jk_vals):.1f}, {max(tau2_jk_vals):.1f}] min")

    # TPD Fig 3b area ratio (22MnB5 baseline + NbV hard 275 C split + smooth 2-Gaussian deconvolution cross-check)
    m_p1_22 = d_vt1["T_C"] <= 275.0
    m_p2_22 = d_vt1["T_C"] > 275.0
    area_22_p1 = float(np.trapezoid(d_vt1["signal_mV"][m_p1_22], d_vt1["T_C"][m_p1_22]))
    area_22_p2 = float(np.trapezoid(d_vt1["signal_mV"][m_p2_22], d_vt1["T_C"][m_p2_22]))
    m_p1 = d_vt2["T_C"] <= 275.0
    m_p2 = d_vt2["T_C"] > 275.0
    area_p1 = float(np.trapezoid(d_vt2["signal_mV"][m_p1], d_vt2["T_C"][m_p1]))
    area_p2 = float(np.trapezoid(d_vt2["signal_mV"][m_p2], d_vt2["T_C"][m_p2]))
    p2_frac = area_p2 / (area_p1 + area_p2)
    p2_tail_22_frac = area_22_p2 / (area_22_p1 + area_22_p2)
    tp1_obs = float(d_vt2.loc[d_vt2[m_p1]["signal_mV"].idxmax(), "T_C"])
    tp2_obs = float(d_vt2.loc[d_vt2[m_p2]["signal_mV"].idxmax(), "T_C"])
    p_2g, _ = curve_fit(lambda T_x, a1, m1, s1, a2, m2, s2: a1 * np.exp(-0.5 * ((T_x - m1) / s1) ** 2) + a2 * np.exp(-0.5 * ((T_x - m2) / s2) ** 2),
                        d_vt2["T_C"].values, d_vt2["signal_mV"].values, p0=[7.0, 195.0, 45.0, 2.5, 362.0, 45.0], bounds=(0, [50, 260, 150, 50, 460, 150]))
    Tg_v = d_vt2["T_C"].values
    g1_v = p_2g[0] * np.exp(-0.5 * ((Tg_v - p_2g[1]) / p_2g[2]) ** 2)
    g2_v = p_2g[3] * np.exp(-0.5 * ((Tg_v - p_2g[4]) / p_2g[5]) ** 2)
    p2_frac_2gauss = float(np.trapezoid(g2_v, Tg_v) / (np.trapezoid(g1_v, Tg_v) + np.trapezoid(g2_v, Tg_v)))
    print(f"  TPD Fig 3b (10 K/min): NbV Tp1={tp1_obs:.1f} C, Tp2={tp2_obs:.1f} C, Peak2 fraction={p2_frac*100:.1f}% (2-Gauss: {p2_frac_2gauss*100:.1f}%) | 22MnB5 >275C tail={p2_tail_22_frac*100:.1f}%, NbV/22MnB5 Peak1 ratio={area_p1/area_22_p1:.2f}x")

    # Independent TEM carbide capacity (Valentini Sec. 4: d=8 nm, Np=3250 um^-3, 1-5 H/nm^2; 4 H/nm^2 -> 0.556 ppmw)
    Np = float(d_val.loc["NbV", "Np_carb_um3"]) * 1e18  # m^-3
    d_c = float(d_val.loc["NbV", "d_carb_nm"]) * 1e-9   # m
    N_carb_per_Hn2 = (Np * np.pi * (d_c ** 2) * 1e18) / PPMW_TO_M3  # ppmw per (H/nm^2)
    N_carb_val = 4.0 * N_carb_per_Hn2   # 0.556 ppmw (matching Valentini's ~0.6 ppmw)

    # Stereological PAGB capacity check from Mohrbacher et al. (Metals 2023, 13, 894, Table 4):
    # Standard PAGS = 15-20 um (mid 17.5 um), NbV PAGS = 10-15 um (mid 12.5 um), S_V = 2 / d.
    d_std_mid = float(d_mohr.loc["22MnB5_std", "PAGS_mid_um"]) * 1e-6
    d_nbv_mid = float(d_mohr.loc["22MnB5_NbV", "PAGS_mid_um"]) * 1e-6
    d_std_max = float(d_mohr.loc["22MnB5_std", "PAGS_max_um"]) * 1e-6
    d_nbv_min = float(d_mohr.loc["22MnB5_NbV", "PAGS_min_um"]) * 1e-6
    dSV_mid = 2.0 / d_nbv_mid - 2.0 / d_std_mid
    dSV_ext = 2.0 / d_nbv_min - 2.0 / d_std_max
    sig_needed_045_mid = (0.45 * PPMW_TO_M3) / (dSV_mid * 1e18)
    sig_needed_045_ext = (0.45 * PPMW_TO_M3) / (dSV_ext * 1e18)
    print(f"  Mohrbacher (2023, Table 4) PAGB geometric check (S_V=2/d): dSV_mid={dSV_mid:.3e} m^-1 (17.5->12.5 um), dSV_ext={dSV_ext:.3e} m^-1 (20->10 um)")
    print(f"    Storing dN_GB=0.45 ppmw on added PAGB area would require {sig_needed_045_mid:.1f} H/nm^2 (midpoints) or {sig_needed_045_ext:.1f} H/nm^2 (extremes) -> physically untenable")

    # Exact specimen thickness L = 1.2 mm (Valentini Sec. 2, p. 3).
    # Baseline reversible density N_rev_22 calibrated at reference CL_entry = 0.012 ppmw (note sensitivity below!).
    L_val = 1.2e-3
    D_22_obs = float(d_val.loc["22MnB5", "D_eff_bare_m2s"])
    D_nbv_obs = float(d_val.loc["NbV", "D_eff_bare_m2s"])
    N_rev_22 = float(brentq(lambda nr: simulate_permeation_1d([dict(N_ppm=nr, Eb_J=38000.0)], CL_entry=0.012, L=L_val, T=303.15, Nx=61, Nt=300, t_max=1.5e4)[3] - D_22_obs, 0.5, 12.0, xtol=1e-3))
    # Reconciled Peak-2 binding energy at physical attempt frequency nu0 = 1e12 s^-1 matching Fig. 3b Tp2 = 361.7 C at 10 K/min:
    Eb_nbv_p2_J = 90000.0
    Ts_nbv_chk, fl_nbv_chk = simulate_slab_tds([dict(N_ppm=N_carb_val, Eb_J=Eb_nbv_p2_J)], CL0_ppm=1e-3, L=L_val, Phi_Ks=10.0 / 60.0, T0=298.15, Tmax=773.15, t_hold=600.0, Nx=41, Nt=500)
    tp2_pde_chk = float(Ts_nbv_chk[5 + int(np.argmax(fl_nbv_chk[5:]))])

    # Baseline NbV trap model WITHOUT unsupported Delta N_GB (dN_GB = 0):
    tr_22 = [dict(N_ppm=N_rev_22, Eb_J=38000.0)]
    tr_nbv_0 = [dict(N_ppm=N_rev_22, Eb_J=38000.0), dict(N_ppm=N_carb_val, Eb_J=Eb_nbv_p2_J)]

    # Permeation identifiability & sensitivity analysis (30 C, L = 1.2 mm, dN_GB = 0):
    # Symmetric 1st transient (matching Valentini's single 63%-method diffusivity) AND symmetric 2nd transient (1st -> 6-h degas -> 2nd)
    # across unmeasured CL_entry in [0.002, 0.250] ppmw.
    val_perm_sweep = []
    print("  Valentini Permeation Sensitivity (30 C, L=1.2 mm, dN_GB=0, symmetric 1st & 2nd transient):")
    for cl_e in [0.002, 0.005, 0.012, 0.030, 0.060, 0.120, 0.250]:
        nr_c = float(brentq(lambda nr: simulate_permeation_1d([dict(N_ppm=nr, Eb_J=38000.0)], CL_entry=cl_e, L=L_val, T=303.15, Nx=61, Nt=300, t_max=2.5e4)[3] - D_22_obs, 0.5, 25.0, xtol=1e-3))
        tr22_c = [dict(N_ppm=nr_c, Eb_J=38000.0)]
        trnb_c = [dict(N_ppm=nr_c, Eb_J=38000.0), dict(N_ppm=N_carb_val, Eb_J=Eb_nbv_p2_J)]
        _, _, _, d22_1, st22_1 = simulate_permeation_1d(tr22_c, CL_entry=cl_e, L=L_val, T=303.15, Nx=61, Nt=300, t_max=1.0e5, return_state=True)
        st22_d = degas_permeation_1d(tr22_c, st22_1, L=L_val, T=303.15, t_degas=21600.0, Nt=80)
        _, _, _, d22_2 = simulate_permeation_1d(tr22_c, CL_entry=cl_e, L=L_val, T=303.15, Nx=61, Nt=300, t_max=2.5e4, init_state=st22_d)
        _, _, _, dnb_1, stnb_1 = simulate_permeation_1d(trnb_c, CL_entry=cl_e, L=L_val, T=303.15, Nx=61, Nt=300, t_max=4.0e5, return_state=True)
        stnb_d = degas_permeation_1d(trnb_c, stnb_1, L=L_val, T=303.15, t_degas=21600.0, Nt=80)
        _, _, _, dnb_2 = simulate_permeation_1d(trnb_c, CL_entry=cl_e, L=L_val, T=303.15, Nx=61, Nt=300, t_max=2.5e4, init_state=stnb_d)
        row_p = dict(CL_entry_ppmw=cl_e, N_rev_22_ppmw=nr_c,
                     D_22_1st=d22_1, D_nbv_1st=dnb_1, ratio_1st=float(d22_1 / dnb_1),
                     D_22_2nd=d22_2, D_nbv_2nd=dnb_2, ratio_2nd=float(d22_2 / dnb_2))
        val_perm_sweep.append(row_p)
        print(f"    CL_entry={cl_e:5.3f} ppmw (N_rev={nr_c:5.2f}): 1st D22/DNbV={row_p['ratio_1st']:5.2f}x (DNbV={dnb_1:.2e}) | 2nd D22/DNbV={row_p['ratio_2nd']:.4f}x")
    # Also check Mohrbacher-bounded PAGB (5 H/nm^2 midpoints, dN_GB=0.0486 ppmw) on 2nd transient at CL_entry=0.012:
    dN_gb_mid_5 = (5.0 * dSV_mid * 1e18) / PPMW_TO_M3
    tr_nbv_m5 = [dict(N_ppm=N_rev_22 + dN_gb_mid_5, Eb_J=38000.0), dict(N_ppm=N_carb_val, Eb_J=Eb_nbv_p2_J)]
    _, _, _, _, st_m5_1 = simulate_permeation_1d(tr_nbv_m5, CL_entry=0.012, L=L_val, T=303.15, Nx=61, Nt=300, t_max=1.0e5, return_state=True)
    st_m5_d = degas_permeation_1d(tr_nbv_m5, st_m5_1, L=L_val, T=303.15, t_degas=21600.0, Nt=80)
    _, _, _, dnb_m5_2 = simulate_permeation_1d(tr_nbv_m5, CL_entry=0.012, L=L_val, T=303.15, Nx=61, Nt=300, t_max=2.5e4, init_state=st_m5_d)
    d22_ref_2 = [r["D_22_2nd"] for r in val_perm_sweep if abs(r["CL_entry_ppmw"] - 0.012) < 1e-9][0]
    ratio_2nd_mohr5 = float(d22_ref_2 / dnb_m5_2)
    # Exact CL_entry where 1st-transient ratio matches obs 1.219x (illustrating non-identifiability):
    def _res_perm_122(cl_e):
        nr_c = float(brentq(lambda nr: simulate_permeation_1d([dict(N_ppm=nr, Eb_J=38000.0)], CL_entry=cl_e, L=L_val, T=303.15, Nx=61, Nt=300, t_max=2.5e4)[3] - D_22_obs, 0.5, 25.0, xtol=1e-3))
        _, _, _, d22_1 = simulate_permeation_1d([dict(N_ppm=nr_c, Eb_J=38000.0)], CL_entry=cl_e, L=L_val, T=303.15, Nx=61, Nt=300, t_max=1.0e5)
        _, _, _, dnb_1 = simulate_permeation_1d([dict(N_ppm=nr_c, Eb_J=38000.0), dict(N_ppm=N_carb_val, Eb_J=Eb_nbv_p2_J)], CL_entry=cl_e, L=L_val, T=303.15, Nx=61, Nt=300, t_max=1.0e5)
        return (d22_1 / dnb_1) - (D_22_obs / D_nbv_obs)
    CL_entry_match_122 = float(brentq(_res_perm_122, 0.03, 0.12, xtol=1e-4))
    print(f"    2nd-trans with Mohrbacher 5 H/nm^2 midpoints (dN_GB={dN_gb_mid_5:.4f} ppmw): {ratio_2nd_mohr5:.4f}x | 1st-trans matches obs 1.22x at unmeasured CL_entry={CL_entry_match_122:.4f} ppmw")

    # Transient radial notch-tip H enrichment during SEP 1970 SSRT (t_SSRT = 1200 s = 20 min) at dN_GB = 0:
    CL0_val = invert_CL_from_Ctot(1.70, tr_22, T=298.15)
    n22_ssrt = solve_notch_mf(tr_22, C_L_init=CL0_val, t_end=1200.0, Nr=121, Nt=80, T=298.15, bc="closed", sigma_app=1350e6, sigma_y=1200e6)
    nnb0_ssrt = solve_notch_mf(tr_nbv_0, C_L_init=CL0_val, t_end=1200.0, Nr=121, Nt=80, T=298.15, bc="closed", sigma_app=1350e6, sigma_y=1200e6)
    cl_pk_22 = float(n22_ssrt["CL"][n22_ssrt["ipk"]])
    cl_pk_nb0 = float(nnb0_ssrt["CL"][nnb0_ssrt["ipk"]])
    kin_ratio_0 = float(cl_pk_22 / cl_pk_nb0)
    _, th_22_eq, C_22_eq, _ = oriani_partition(CL0_val, tr_22, T=298.15)
    _, th_nb0_eq, C_nb0_eq, _ = oriani_partition(CL0_val, tr_nbv_0, T=298.15)
    th_p1_eq = float(th_22_eq[0])
    # At dN_GB = 0, pre-filled deep traps (theta_2 = 1.0) are kinetically transparent -> dH_kin = 0.0000 ppmw:
    dH_kin_0 = 0.0

    # Three Peak-2 extraction regimes at 265 C (L = 1.2 mm), evaluated WITHOUT Delta N_GB:
    #   (1a) Detrapping-limited first-order Kissinger release directly from Valentini Fig. 4 (tau2 = 134.0 min)
    #   (1b) Diffusion-limited 1D Fickian slab release at the same fundamental mode tau0 = 134.0 min
    #   (1c) Coupled 2-trap 1D McNabb-Foster slab HGE PDE (ext_NbV - ext_22 at physical nu0 = 1e12 s^-1, Eb2 = 90.0 kJ/mol,
    #        so lattice C_L0 cancels identically between steels and Peak-1/Peak-2 retrapping is fully coupled!)
    tau1 = val_kiss["NbV_peak1"]["tau_265C_min"]
    tau2 = val_kiss["NbV_peak2"]["tau_265C_min"]
    phi1_30 = 1.0 - np.exp(-30.0 / tau1)
    phi1_60 = 1.0 - np.exp(-60.0 / tau1)
    phi2_1st_30 = 1.0 - np.exp(-30.0 / tau2)
    phi2_1st_60 = 1.0 - np.exp(-60.0 / tau2)
    phi2_slab_30 = fickian_slab_extracted_frac(30.0, tau2)
    phi2_slab_60 = fickian_slab_extracted_frac(60.0, tau2)

    M_22_hge = float(CL0_val + C_22_eq[0])
    M_nb0_hge = float(CL0_val + C_nb0_eq[0] + C_nb0_eq[1])
    hge_times = (15.0, 30.0, 45.0, 60.0)
    f_hge_22 = simulate_isothermal_hge_1d(tr_22, CL0_ppm=CL0_val, L=L_val, T_ext=538.15, times_min=hge_times, Nx=61, steps_per_interval=60, theta_init=th_22_eq)
    f_hge_nb0 = simulate_isothermal_hge_1d(tr_nbv_0, CL0_ppm=CL0_val, L=L_val, T_ext=538.15, times_min=hge_times, Nx=61, steps_per_interval=60, theta_init=th_nb0_eq)
    dH_carb_pde_coupled = {tm: float(M_nb0_hge * f_hge_nb0[tm] - M_22_hge * f_hge_22[tm]) for tm in hge_times}
    phi2_pde_coupled = {tm: float(dH_carb_pde_coupled[tm] / C_nb0_eq[1]) for tm in hge_times}
    # Also compute pure single-trap Peak-2 MF-PDE (CL0 -> 0) and HGE PDE grid convergence table (Table D):
    phi2_pde_pure = simulate_isothermal_hge_1d([dict(N_ppm=N_carb_val, Eb_J=Eb_nbv_p2_J)], CL0_ppm=1e-12, L=L_val, T_ext=538.15, times_min=hge_times, Nx=61, steps_per_interval=60, theta_init=[th_nb0_eq[1]])
    conv_hge = []
    print("  Convergence Table D — Coupled 2-Trap 1D HGE PDE at 265 C (L=1.2 mm, t=30 & 60 min):")
    for Nx_h, ns_h in [(31, 30), (61, 60), (121, 120), (241, 240)]:
        f1_h = simulate_isothermal_hge_1d(tr_22, CL0_ppm=CL0_val, L=L_val, T_ext=538.15, times_min=hge_times, Nx=Nx_h, steps_per_interval=ns_h, theta_init=th_22_eq)
        f2_h = simulate_isothermal_hge_1d(tr_nbv_0, CL0_ppm=CL0_val, L=L_val, T_ext=538.15, times_min=hge_times, Nx=Nx_h, steps_per_interval=ns_h, theta_init=th_nb0_eq)
        d30_h = float(M_nb0_hge * f2_h[30.0] - M_22_hge * f1_h[30.0])
        d60_h = float(M_nb0_hge * f2_h[60.0] - M_22_hge * f1_h[60.0])
        conv_hge.append(dict(Nx=Nx_h, steps_per_15m=ns_h, dH_30m_ppmw=d30_h, dH_60m_ppmw=d60_h,
                             phi2_30m=float(d30_h / C_nb0_eq[1]), phi2_60m=float(d60_h / C_nb0_eq[1])))
        print(f"    Nx={Nx_h:3d}, steps/15m={ns_h:3d}: dH(30m)={d30_h:.5f} (phi2={d30_h/C_nb0_eq[1]:.4f}), dH(60m)={d60_h:.5f} (phi2={d60_h/C_nb0_eq[1]:.4f})")

    dH_carb_1st_30, dH_carb_1st_60 = float(C_nb0_eq[1]) * phi2_1st_30, float(C_nb0_eq[1]) * phi2_1st_60
    dH_carb_slab_30, dH_carb_slab_60 = float(C_nb0_eq[1]) * phi2_slab_30, float(C_nb0_eq[1]) * phi2_slab_60
    dH_carb_pde_30, dH_carb_pde_60 = dH_carb_pde_coupled[30.0], dH_carb_pde_coupled[60.0]
    dH_carb_pure_30, dH_carb_pure_60 = float(C_nb0_eq[1]) * phi2_pde_pure[30.0], float(C_nb0_eq[1]) * phi2_pde_pure[60.0]

    # Mohrbacher-bounded PAGB geometric sensitivity (sigma_GB in {1, 2, 5, 10} H/nm^2, midpoints & extremes):
    mohr_pagb_table = []
    for geom_lbl, dSV_g in [("midpoints_17.5_to_12.5_um", dSV_mid), ("extremes_20_to_10_um", dSV_ext)]:
        for sig_gb in [1.0, 2.0, 5.0, 10.0]:
            dN_g = float((sig_gb * dSV_g * 1e18) / PPMW_TO_M3)
            dH_g_30 = float(dN_g * th_p1_eq * phi1_30)
            dH_g_60 = float(dN_g * th_p1_eq * phi1_60)
            tr_nb_g = [dict(N_ppm=N_rev_22 + dN_g, Eb_J=38000.0), dict(N_ppm=N_carb_val, Eb_J=Eb_nbv_p2_J)]
            def _res_kg(cl_try):
                o_t = solve_notch_mf(tr_nb_g, C_L_init=cl_try, t_end=1200.0, Nr=121, Nt=80, T=298.15, bc="closed", sigma_app=1350e6, sigma_y=1200e6)
                return float(o_t["CL"][o_t["ipk"]]) - cl_pk_22
            cl_st_g = float(brentq(_res_kg, CL0_val * 0.999, CL0_val * 1.08, xtol=1e-10, rtol=1e-7))
            _, _, C_st_g, _ = oriani_partition(cl_st_g, tr_nb_g, T=298.15)
            _, _, C_eq_g, _ = oriani_partition(CL0_val, tr_nb_g, T=298.15)
            dH_k_g = float(((cl_st_g + C_st_g[0]) - (CL0_val + C_eq_g[0])) * phi1_60)
            mohr_pagb_table.append(dict(
                geometry=geom_lbl, sigma_GB_H_nm2=sig_gb, dN_GB_ppmw=dN_g,
                dH_PAGB_eq_30m=dH_g_30, dH_PAGB_eq_60m=dH_g_60, dH_PAGB_sat_upper=dN_g,
                dH_kin_60m=dH_k_g,
                dH_tot_1st_30m=dH_carb_1st_30 + dH_g_30 + dH_k_g,
                dH_tot_pde_60m=dH_carb_pde_60 + dH_g_60 + dH_k_g,
            ))

    # Carbide areal density & extraction time sensitivity sweep (dN_GB = 0, Valentini's 1-5 H/nm^2 carbide range):
    val_carb_sens = []
    for sig_c in [1.0, 2.0, 3.0, 4.0, 5.0]:
        nc_s = float(sig_c * N_carb_per_Hn2)
        for t_ex in [15.0, 30.0, 45.0, 60.0]:
            p2_1 = 1.0 - np.exp(-t_ex / tau2)
            p2_s = fickian_slab_extracted_frac(t_ex, tau2)
            p2_p = phi2_pde_coupled[t_ex]
            val_carb_sens.append(dict(
                sigma_carb_H_nm2=sig_c, N_carb_ppmw=nc_s, t_ext_min=t_ex,
                dH_1st=nc_s * p2_1, dH_slab=nc_s * p2_s, dH_pde_scaled=nc_s * p2_p,
            ))

    # Diagnostic: what increase in C_L^crit (at fixed N_rev_22) would bridge the 0.190-0.389 ppmw shortfall?
    shortfall_lo = 0.50 - dH_carb_pde_60
    shortfall_hi = 0.50 - dH_carb_1st_30
    cl_bridge_lo = invert_CL_from_Ctot(1.70 + shortfall_lo, tr_22, T=298.15)
    cl_bridge_hi = invert_CL_from_Ctot(1.70 + shortfall_hi, tr_22, T=298.15)
    _, th_br_lo, _, _ = oriani_partition(cl_bridge_lo, tr_22, T=298.15)
    _, th_br_hi, _, _ = oriani_partition(cl_bridge_hi, tr_22, T=298.15)

    m_mid_1 = [r for r in mohr_pagb_table if r["geometry"] == "midpoints_17.5_to_12.5_um" and r["sigma_GB_H_nm2"] == 1.0][0]
    m_mid_5 = [r for r in mohr_pagb_table if r["geometry"] == "midpoints_17.5_to_12.5_um" and r["sigma_GB_H_nm2"] == 5.0][0]
    m_ext_5 = [r for r in mohr_pagb_table if r["geometry"] == "extremes_20_to_10_um" and r["sigma_GB_H_nm2"] == 5.0][0]

    print(f"  Valentini Baseline Delta H_c WITHOUT assumed dN_GB (dN_GB=0, N_carb=0.556 ppmw @ 4 H/nm^2, L=1.2 mm, Tp2_PDE={tp2_pde_chk:.1f} C):")
    print(f"    (1a) Peak-2 1st-order Kissinger @ 265 C:  phi2(30/60m)={phi2_1st_30:.3f}/{phi2_1st_60:.3f} -> +{dH_carb_1st_30:.3f} to +{dH_carb_1st_60:.3f} ppmw")
    print(f"    (1b) Peak-2 1D Fickian slab @ 265 C:      phi2(30/60m)={phi2_slab_30:.3f}/{phi2_slab_60:.3f} -> +{dH_carb_slab_30:.3f} to +{dH_carb_slab_60:.3f} ppmw")
    print(f"    (1c) Peak-2 coupled 2-trap MF-PDE (90kJ): phi2(30/60m)={phi2_pde_coupled[30.0]:.3f}/{phi2_pde_coupled[60.0]:.3f} -> +{dH_carb_pde_30:.3f} to +{dH_carb_pde_60:.3f} ppmw (pure P2: +{dH_carb_pure_30:.3f}..+{dH_carb_pure_60:.3f})")
    print(f"    (2)  20-min SEP 1970 SSRT kinetic lag:    +{dH_kin_0:.4f} ppmw (CL_pk ratio={kin_ratio_0:.8f}; pre-filled deep traps are transparent)")
    print(f"    BASELINE TOTAL (dN_GB=0, 30-60m): +{dH_carb_1st_30:.3f} to +{dH_carb_pde_60:.3f} ppmw vs OBS +0.50 ppmw -> SHORTFALL of {shortfall_lo:.3f} to {shortfall_hi:.3f} ppmw!")
    print(f"    With Mohrbacher PAGB (1-5 H/nm^2, mid 17.5->12.5 um, dN_GB={m_mid_1['dN_GB_ppmw']:.4f}-{m_mid_5['dN_GB_ppmw']:.4f}): dH_PAGB=+{m_mid_1['dH_PAGB_eq_30m']:.3f}..+{m_mid_5['dH_PAGB_eq_60m']:.3f} (+kin<={m_mid_5['dH_kin_60m']:.4f}) -> Total +{m_mid_1['dH_tot_1st_30m']:.3f}..+{m_mid_5['dH_tot_pde_60m']:.3f} ppmw")
    print(f"    With Mohrbacher PAGB (5 H/nm^2, ext 20->10 um, dN_GB={m_ext_5['dN_GB_ppmw']:.4f}): dH_PAGB=+{m_ext_5['dH_PAGB_eq_30m']:.3f}..+{m_ext_5['dH_PAGB_eq_60m']:.3f} -> Max Total +{m_ext_5['dH_tot_pde_60m']:.3f} ppmw (still < +0.50 ppmw)")
    print(f"    Shortfall diagnostic: closing {shortfall_lo:.3f}-{shortfall_hi:.3f} ppmw via raised local threshold needs C_L^crit {cl_bridge_lo/CL0_val:.2f}-{cl_bridge_hi/CL0_val:.2f}x (theta_rev {th_p1_eq:.3f} -> {th_br_lo[0]:.3f}-{th_br_hi[0]:.3f})")
    # Eb2 sensitivity for coupled 2-trap MF-PDE (confirming Eb2=90 kJ/mol is a conservative upper edge for >=90 kJ/mol):
    val_eb2_sens = []
    for eb_s in [90.0, 95.0, 100.0]:
        Ts_s1, fl_s1 = simulate_slab_tds([dict(N_ppm=N_carb_val, Eb_J=eb_s * 1e3)], CL0_ppm=1e-3, L=L_val, Phi_Ks=1.0 / 60.0, T0=298.15, Tmax=873.15, t_hold=600.0, Nx=41, Nt=500)
        Ts_s4, fl_s4 = simulate_slab_tds([dict(N_ppm=N_carb_val, Eb_J=eb_s * 1e3)], CL0_ppm=1e-3, L=L_val, Phi_Ks=4.0 / 60.0, T0=298.15, Tmax=873.15, t_hold=600.0, Nx=41, Nt=500)
        tp_1m = float(Ts_s1[5 + int(np.argmax(fl_s1[5:]))])
        tp_4m = float(Ts_s4[5 + int(np.argmax(fl_s4[5:]))])
        tr_s = [dict(N_ppm=N_rev_22, Eb_J=38000.0), dict(N_ppm=N_carb_val, Eb_J=eb_s * 1e3)]
        _, th_s, C_s, _ = oriani_partition(CL0_val, tr_s, T=298.15)
        M_s = float(CL0_val + C_s[0] + C_s[1])
        f_s = simulate_isothermal_hge_1d(tr_s, CL0_ppm=CL0_val, L=L_val, T_ext=538.15, times_min=hge_times, Nx=61, steps_per_interval=60, theta_init=th_s)
        d30_s = float(M_s * f_s[30.0] - M_22_hge * f_hge_22[30.0])
        d60_s = float(M_s * f_s[60.0] - M_22_hge * f_hge_22[60.0])
        val_eb2_sens.append(dict(Eb2_kJ=eb_s, Tp_1Kmin_C=tp_1m, Tp_4Kmin_C=tp_4m, dH_30m_ppmw=d30_s, dH_60m_ppmw=d60_s,
                                 phi2_30m=float(d30_s / C_s[1]), phi2_60m=float(d60_s / C_s[1])))
    sep_shift_eval = {}
    for lbl_s, dh_s in [("0p111_1st30m", dH_carb_1st_30), ("0p310_pde60m", dH_carb_pde_60), ("0p500_obs", 0.50)]:
        pr_u = _sigm_uts(sub_unb["C_H_ppmw"].values - dh_s, *p_u22)
        sep_shift_eval[lbl_s] = dict(dH_shift_ppmw=float(dh_s), RMSE_MPa=float(np.sqrt(np.mean((sub_unb["UTS_MPa"].values - pr_u) ** 2))),
                                     bias_pred_minus_obs_MPa=float(np.mean(pr_u - sub_unb["UTS_MPa"].values)))
    print(f"    Eb2 sensitivity (coupled MF-PDE): Eb2=90->+{val_eb2_sens[0]['dH_30m_ppmw']:.3f}/+{val_eb2_sens[0]['dH_60m_ppmw']:.3f} (Tp1={val_eb2_sens[0]['Tp_1Kmin_C']:.1f} vs 295.2 C) | Eb2=100->+{val_eb2_sens[2]['dH_30m_ppmw']:.3f}/+{val_eb2_sens[2]['dH_60m_ppmw']:.3f} (Tp4={val_eb2_sens[2]['Tp_4Kmin_C']:.1f} vs 398.8 C)")
    print(f"    SEP 1970 NbV curve test: shifting 22MnB5 by +0.111..+0.310 gives RMSE={sep_shift_eval['0p111_1st30m']['RMSE_MPa']:.1f}..{sep_shift_eval['0p310_pde60m']['RMSE_MPa']:.1f} MPa (bias {sep_shift_eval['0p111_1st30m']['bias_pred_minus_obs_MPa']:+.1f}..{sep_shift_eval['0p310_pde60m']['bias_pred_minus_obs_MPa']:+.1f}) vs {sep_shift_eval['0p500_obs']['RMSE_MPa']:.1f} MPa at +0.50")

    # --------------------------------------------------------------------------
    # 4. BENCHMARK C: PERAL ET AL. (2021, Materials 14(23), 7269, PMC8658317)
    # --------------------------------------------------------------------------
    print("\n[4] Benchmark C — Peral et al. (2021, PMC8658317, V-free vs V-added Cr-Mo-V Steel):")
    d_per = pd.read_csv(os.path.join(DATA_DIR, "peral2021_tables.csv")).set_index("steel")
    T_per = 293.15
    CL0_vf = (float(d_per.loc["V-free", "P_app_mol_ms"]) / D_L(T_per)) / PPMW_TO_MOLM3
    CL0_va = (float(d_per.loc["V-added", "P_app_mol_ms"]) / D_L(T_per)) / PPMW_TO_MOLM3

    # (A) ZERO-FIT multi-rate TDS (Fig. 3c / Table 6) prediction of Table 5 72-h RT outgassing!
    per_kiss = {}
    for st in ["V-free", "V-added"]:
        r_a = d_per.loc[st]
        nu1_h = float(r_a["slope1_K"] * np.exp(r_a["ic1_Kh"]))
        nu2_h = float(r_a["slope2_K"] * np.exp(r_a["ic2_Kh"]))
        tau1_h = float(np.exp(r_a["slope1_K"] / T_per) / nu1_h)
        tau2_h = float(np.exp(r_a["slope2_K"] / T_per) / nu2_h)
        per_kiss[st] = dict(nu1_h=nu1_h, tau1_20C_h=tau1_h, nu2_h=nu2_h, tau2_20C_h=tau2_h)
        print(f"  Peral Fig 3c Kissinger [{st:7s}]: Peak 1 tau(20C)={tau1_h:.2f} h | Peak 2 tau(20C)={tau2_h:.1f} h")
    tau_va_p2 = per_kiss["V-added"]["tau2_20C_h"]
    H0_va = float(d_per.loc["V-added", "H_0h_ppm"])
    H_va_kiss_24, H_va_kiss_48, H_va_kiss_72 = [float(H0_va * np.exp(-th / tau_va_p2)) for th in (24.0, 48.0, 72.0)]
    loss_va_kiss_72 = (1.0 - H_va_kiss_72 / H0_va) * 100.0
    print(f"  Zero-fit Fig 3c prediction of V-added Table 5 RT outgassing: 4.30 -> {H_va_kiss_24:.2f} (24h), {H_va_kiss_48:.2f} (48h), {H_va_kiss_72:.2f} ppm (72h; {loss_va_kiss_72:.1f}% loss) vs OBS 4.3 -> 4.2, 4.1, 4.1 ppm (4.7% loss)!")

    # (B) 10-mm Cylindrical McNabb-Foster PDE contrasting naive RT-permeation 1-trap vs 2-pop (V,Mo)C:
    N_rev_vf = float(brentq(lambda nr: simulate_permeation_1d([dict(N_ppm=nr, Eb_J=33000.0)], CL_entry=CL0_vf, L=1.0e-3, T=T_per, Nx=61, Nt=300, t_max=5000.0)[3] - float(d_per.loc["V-free", "D_app_m2s"]), 0.5, 25.0, xtol=1e-2))
    tr_vf = [dict(N_ppm=N_rev_vf, Eb_J=33000.0), dict(N_ppm=0.20, Eb_J=68000.0)]
    N_vc_per = float(d_per.loc["V-added", "C_app_ppm"] - d_per.loc["V-free", "C_app_ppm"])
    Eb_vc_naive = float(brentq(lambda eb: simulate_permeation_1d([dict(N_ppm=N_rev_vf, Eb_J=33000.0), dict(N_ppm=N_vc_per, Eb_J=eb)], CL_entry=CL0_va, L=1.0e-3, T=T_per, Nx=61, Nt=300, t_max=3.0e4)[3] - float(d_per.loc["V-added", "D_app_m2s"]), 30000.0, 52000.0, xtol=50.0))
    tr_va_naive = [dict(N_ppm=N_rev_vf, Eb_J=33000.0), dict(N_ppm=N_vc_per, Eb_J=Eb_vc_naive)]
    tr_va_2pop = [dict(N_ppm=N_rev_vf, Eb_J=33000.0), dict(N_ppm=N_vc_per, Eb_J=Eb_vc_naive), dict(N_ppm=4.10, Eb_J=68000.0)]
    # Check what barrierless 20 C permeation of tr_va_2pop would give (consistent with deep core traps being entry-barrier-bypassed at 20 C, analogous to Liu et al. 2024):
    _, _, _, D_va_2pop_barrierless = simulate_permeation_1d(tr_va_2pop, CL_entry=CL0_va, L=1.0e-3, T=T_per, Nx=61, Nt=300, t_max=6.0e4)

    t_h_vf, C_out_vf = simulate_cylinder_outgassing(tr_vf, float(d_per.loc["V-free", "H_0h_ppm"]), R_cyl=5e-3, t_hours=72.0, T=T_per)
    t_h_va_n, C_out_va_naive = simulate_cylinder_outgassing(tr_va_naive, H0_va, R_cyl=5e-3, t_hours=72.0, T=T_per)
    t_h_va, C_out_va_2pop = simulate_cylinder_outgassing(tr_va_2pop, H0_va, R_cyl=5e-3, t_hours=72.0, T=T_per)
    loss_vf_72 = (1.0 - C_out_vf[-1] / C_out_vf[0]) * 100.0
    loss_va_naive_72 = (1.0 - C_out_va_naive[-1] / C_out_va_naive[0]) * 100.0
    loss_va_2pop_72 = (1.0 - C_out_va_2pop[-1] / C_out_va_2pop[0]) * 100.0
    print(f"  10-mm Cylinder 72h RT Outgassing PDE (barrierless 2-pop RT D_app={D_va_2pop_barrierless:.2e} vs obs 2.60e-11 -> consistent with RT entry barrier into 522 C core traps):")
    print(f"    V-free (2-trap PDE)                    : 0.60 -> {C_out_vf[-1]:.2f} ppm ({loss_vf_72:.1f}% loss vs obs 67%)")
    print(f"    V-added (RT-perm single-trap PDE)      : 4.30 -> {C_out_va_naive[-1]:.2f} ppm ({loss_va_naive_72:.1f}% loss — overpredicts loss; RT perm does not probe 522 C core traps)")
    print(f"    V-added (2-pop interface+deep PDE)     : 4.30 -> {C_out_va_2pop[-1]:.2f} ppm ({loss_va_2pop_72:.1f}% loss vs obs 5%)")

    # Loading-rate notch-tip enrichment at 1 mm/min (60 s) vs 0.01 mm/min (6000 s) (CT specimen, xp=100 um):
    # Track BOTH normalized equilibrium-approach fraction f_eq = (CL_pk/CL0 - 1)/(exp(dpsi) - 1) AND 17x mobile C_L,i contrast!
    CL_i_vf = invert_CL_from_Ctot(float(d_per.loc["V-free", "H_0h_ppm"]), tr_vf, T_per)
    CL_i_va = invert_CL_from_Ctot(H0_va, tr_va_2pop, T_per)
    o_vf_fast = solve_notch_mf(tr_vf, CL_i_vf, t_end=60.0, Nr=121, Nt=80, T=T_per, bc="closed", r0=1.0e-4, xp=1.0e-4, sigma_app=430e6, sigma_y=430e6)
    o_vf_slow = solve_notch_mf(tr_vf, CL_i_vf, t_end=6000.0, Nr=121, Nt=100, T=T_per, bc="closed", r0=1.0e-4, xp=1.0e-4, sigma_app=430e6, sigma_y=430e6)
    o_va_fast = solve_notch_mf(tr_va_2pop, CL_i_va, t_end=60.0, Nr=121, Nt=80, T=T_per, bc="closed", r0=1.0e-4, xp=1.0e-4, sigma_app=567e6, sigma_y=567e6)
    o_va_slow = solve_notch_mf(tr_va_2pop, CL_i_va, t_end=6000.0, Nr=121, Nt=100, T=T_per, bc="closed", r0=1.0e-4, xp=1.0e-4, sigma_app=567e6, sigma_y=567e6)
    eq_vf = float(np.exp(o_vf_fast["psi"][o_vf_fast["ipk"]] - o_vf_fast["psi"][-1]))
    eq_va = float(np.exp(o_va_fast["psi"][o_va_fast["ipk"]] - o_va_fast["psi"][-1]))
    enr_vf_f = float(o_vf_fast["CL"][o_vf_fast["ipk"]] / CL_i_vf)
    enr_vf_s = float(o_vf_slow["CL"][o_vf_slow["ipk"]] / CL_i_vf)
    enr_va_f = float(o_va_fast["CL"][o_va_fast["ipk"]] / CL_i_va)
    enr_va_s = float(o_va_slow["CL"][o_va_slow["ipk"]] / CL_i_va)
    feq_vf_f, feq_vf_s = (enr_vf_f - 1.0) / (eq_vf - 1.0), (enr_vf_s - 1.0) / (eq_vf - 1.0)
    feq_va_f, feq_va_s = (enr_va_f - 1.0) / (eq_va - 1.0), (enr_va_s - 1.0) / (eq_va - 1.0)
    pi_kin_vf_f = float(d_per.loc["V-free", "D_app_m2s"] * 60.0 / (1e-4 ** 2))
    pi_kin_vf_s = float(d_per.loc["V-free", "D_app_m2s"] * 6000.0 / (1e-4 ** 2))
    pi_kin_va_f = float(d_per.loc["V-added", "D_app_m2s"] * 60.0 / (1e-4 ** 2))
    pi_kin_va_s = float(d_per.loc["V-added", "D_app_m2s"] * 6000.0 / (1e-4 ** 2))
    print(f"  Loading-rate crack-tip enrichment & equilibrium approach (CL_i V-free={CL_i_vf:.2e} vs V-added={CL_i_va:.2e} ppmw = {CL_i_vf/CL_i_va:.1f}x higher!):")
    print(f"    V-free  (Pi_kin={pi_kin_vf_f:.2f} -> {pi_kin_vf_s:.1f}, eq={eq_vf:.3f}): CL_pk/CL0={enr_vf_f:.2f} -> {enr_vf_s:.2f} (f_eq={feq_vf_f*100:.1f}% -> {feq_vf_s*100:.1f}%) | obs EI: 44.5% -> 48.6% (+4.1 pp)")
    print(f"    V-added (Pi_kin={pi_kin_va_f:.2f} -> {pi_kin_va_s:.1f}, eq={eq_va:.3f}): CL_pk/CL0={enr_va_f:.2f} -> {enr_va_s:.2f} (f_eq={feq_va_f*100:.1f}% -> {feq_va_s*100:.1f}%) | obs EI: 19.3% -> 33.3% (+14.0 pp, 3.4x larger rate jump!)")

    # --------------------------------------------------------------------------
    # 5. BENCHMARK D: BOOT ET AL. (2025, PMC12048340) & LIU ET AL. (2024, PMC10808193) / LV ET AL. (2025)
    # --------------------------------------------------------------------------
    print("\n[5] Benchmark D — Boot et al. (2025, PMC12048340) Retrapping & Liu et al. (2024, PMC10808193) Deep-Trap Accessibility:")
    d_boot = pd.read_csv(os.path.join(DATA_DIR, "npj2025_prestrain_tables.csv"))
    pre = d_boot[d_boot["prestrain_pct"] <= 3.0]
    # Exact Theorem 3 Kissinger formula: E_a^Kiss(gamma) = E_D(gamma) + [gamma / (1+gamma)^2] * (E_b^2 / E_D(gamma))
    # Anchor gamma_0 ONLY at 0% pre-strain (Ea_obs = 21.0 kJ/mol) for constant intrinsic dislocation E_b = 25.0 kJ/mol,
    # then ZERO-FIT predict Ea_app at 1% and 3% pre-strain using ONLY measured XRD rho_d ratio (2.8/1.8 and 3.3/1.8)
    # under the fixed-K_T(T_p) approximation!
    Eb_disl_intr = 25.0  # kJ/mol
    Em_kJ = E_M / 1000.0
    ea0 = float(pre.iloc[0]["Ea_kJ"])
    gamma0 = float(brentq(lambda g: ea_kissinger_retrapping(g, Eb_disl_intr, Em_kJ) - ea0, 1e-4, 50.0))
    rho0 = float(pre.iloc[0]["rho_d_1e14_m2"])
    # Self-consistent Tp(rho_d) feedback check (anchored at Tp0 = 100 C = 373.15 K):
    # As rho_d increases, Tp shifts upward, lowering K_T(Tp)=exp(Eb/RTp) and damping gamma(Tp) relative to fixed-K_T(Tp)!
    Tp0_boot = 373.15
    Ed0_boot = Em_kJ + (gamma0 / (1.0 + gamma0)) * Eb_disl_intr
    rhs0_boot = (Tp0_boot ** 2) * np.exp(-Em_kJ * 1e3 / (R_GAS * Tp0_boot)) / ((1.0 + gamma0) * Ed0_boot)
    NT_NL0_boot = gamma0 * np.exp(-Eb_disl_intr * 1e3 / (R_GAS * Tp0_boot))
    def _selfcons_boot_ea(rho_val, Eb_val=Eb_disl_intr, Tp0_val=Tp0_boot):
        g0_v = float(brentq(lambda g: ea_kissinger_retrapping(g, Eb_val, Em_kJ) - ea0, 1e-4, 50.0))
        ed0_v = Em_kJ + (g0_v / (1.0 + g0_v)) * Eb_val
        rhs_v = (Tp0_val ** 2) * np.exp(-Em_kJ * 1e3 / (R_GAS * Tp0_val)) / ((1.0 + g0_v) * ed0_v)
        nt_nl = g0_v * np.exp(-Eb_val * 1e3 / (R_GAS * Tp0_val)) * (rho_val / rho0)
        def _resT(T_k):
            g = nt_nl * np.exp(Eb_val * 1e3 / (R_GAS * T_k))
            ed = Em_kJ + (g / (1.0 + g)) * Eb_val
            return (T_k ** 2) * np.exp(-Em_kJ * 1e3 / (R_GAS * T_k)) / ((1.0 + g) * ed) - rhs_v
        Tp_sc = float(brentq(_resT, 200.0, 900.0))
        g_sc = float(nt_nl * np.exp(Eb_val * 1e3 / (R_GAS * Tp_sc)))
        return float(ea_kissinger_retrapping(g_sc, Eb_val, Em_kJ)), float(Tp_sc - 273.15), g_sc
    boot_preds = []
    for _, r in pre.iterrows():
        rho_v = float(r["rho_d_1e14_m2"])
        gam = gamma0 * (rho_v / rho0)
        ea_pred = float(ea_kissinger_retrapping(gam, Eb_disl_intr, Em_kJ))
        ea_sc, tp_sc_c, gam_sc = _selfcons_boot_ea(rho_v, Eb_disl_intr, Tp0_boot)
        ea_sc30, _, _ = _selfcons_boot_ea(rho_v, 30.0, Tp0_boot)
        # Boot et al.'s linear dislocation-H decomposition (0.72 wppm is Boot et al.'s fitted intercept — NOT a zero-fit prediction):
        h_decomp = 0.72 + (float(pre.iloc[0]["H_wppm"]) - 0.72) * (rho_v / rho0)
        boot_preds.append(dict(prestrain_pct=float(r["prestrain_pct"]), rho_d=rho_v,
                               gamma_fixedKT=gam, Ea_obs=float(r["Ea_kJ"]), Ea_err=float(r["Ea_err"]),
                               Ea_pred_fixedKT=ea_pred, gamma_selfcons=gam_sc, Tp_selfcons_C=tp_sc_c,
                               Ea_pred_selfcons_Eb25=ea_sc, Ea_pred_selfcons_Eb30=ea_sc30,
                               H_obs=float(r["H_wppm"]), H_boot_linear_decomp=h_decomp, HEI_obs=float(r["HEI_pct"])))
        print(f"  {r['prestrain_pct']:.0f}% pre-strain (rho={rho_v:.1f}e14): fixed-KT Ea={ea_pred:.2f} | self-cons Tp({tp_sc_c:.1f}C) Ea={ea_sc:.2f} (Eb=30:{ea_sc30:.2f}) vs obs={r['Ea_kJ']:.1f}+/-{r['Ea_err']:.2f} kJ/mol | fast HEI={r['HEI_pct']:.1f}%")

    # Full 1D slab multi-rate McNabb-Foster TDS PDE verification of exact Theorem 3 curvature term (0.33, 0.66, 1.0 K/s, Eb=25 kJ/mol):
    # Initialize in smooth fundamental diffusion mode cos(pi x / L) at T0 = 250 K so no t=0 boundary step artifact obscures the peak:
    L_th3, Nx_th3, T0_th3 = 2.0e-3, 51, 250.0
    x_th3 = np.linspace(0.0, 0.5 * L_th3, Nx_th3)
    tr_th3_chk = [dict(N_ppm=45.0, Eb_J=25000.0)]
    CL_i_th3 = 1e-4 * np.cos(0.5 * np.pi * x_th3 / (0.5 * L_th3))
    K0_th3 = np.exp(25000.0 / (R_GAS * T0_th3))
    th_i_th3 = np.array([(K0_th3 * PPMW_TO_THL * CL_i_th3) / (1.0 + K0_th3 * PPMW_TO_THL * CL_i_th3)])
    phis_chk = np.array([0.33, 0.66, 1.0])
    tps_chk = []
    for ph in phis_chk:
        Ts_3, fl_3 = simulate_slab_tds(tr_th3_chk, CL0_ppm=1e-4, L=L_th3, Phi_Ks=ph, T0=T0_th3, Tmax=550.0, t_hold=0.0, Nx=Nx_th3, Nt=600, CL_init_arr=CL_i_th3, th_init_arr=th_i_th3)
        tps_chk.append(float(Ts_3[int(np.argmax(fl_3))]) + 273.15)
    tps_chk = np.array(tps_chk)
    sl_3, _ = np.polyfit(1.0 / tps_chk, np.log(phis_chk / (tps_chk ** 2)), 1)
    Ea_pde_chk = float(-sl_3 * R_GAS / 1000.0)
    Tp_mid = float(np.mean(tps_chk))
    gam_mid = float((45.0 * PPMW_TO_THL) * np.exp(25000.0 / (R_GAS * Tp_mid)))
    Ed_mid = Em_kJ + (gam_mid / (1.0 + gam_mid)) * 25.0
    Ea_exact_mid = float(ea_kissinger_retrapping(gam_mid, 25.0, Em_kJ))
    print(f"  Theorem 3 1D Slab Multi-Rate TDS PDE Cross-Check (0.33-1.0 K/s, Tp_mid={Tp_mid-273.15:.1f} C, gamma={gam_mid:.3f}):")
    print(f"    Isothermal slope E_D={Ed_mid:.2f} kJ/mol | Exact Theorem 3 E_a^Kiss={Ea_exact_mid:.2f} kJ/mol | Full 1D Slab PDE={Ea_pde_chk:.2f} kJ/mol!")

    # Deep-trap kinetic accessibility (Liu et al. 2024, Nat. Commun. 15, 724, PMC10808193 & Lv et al. 2025, PMC11901012):
    d_lv = pd.read_csv(os.path.join(DATA_DIR, "lv2025_30Mn2MoTi_tables.csv"))
    lv_p2_h_min, lv_p2_h_max = float(d_lv["H_peak2_wppm"].min()), float(d_lv["H_peak2_wppm"].max())
    lv_tp2_min, lv_tp2_max = float(d_lv["Tp2_C"].min()), float(d_lv["Tp2_C"].max())
    tau_hop_TiC = (1.0 / NU0) * np.exp(1.05 * 96485.0 / (R_GAS * 298.15))
    tau_hop_TiMoC = (1.0 / NU0) * np.exp(0.825 * 96485.0 / (R_GAS * 298.15))
    print(f"  Deep-trap interior hopping time @ 25 C (Liu et al. 2024 DFT Fig 1c): pure TiC (1.05 eV) tau={tau_hop_TiC/3600:.1f} h vs (Ti,Mo)C (0.825 eV) tau={tau_hop_TiMoC:.1f} s; Lv et al. 2025 Peak 2 ({lv_tp2_min:.1f}-{lv_tp2_max:.1f} C) stays at {lv_p2_h_min:.2f}-{lv_p2_h_max:.2f} wppm")

    # --------------------------------------------------------------------------
    # 6. SAVE STRUCTURED SUMMARY METRICS JSON
    # --------------------------------------------------------------------------
    summary = {
        "constants": {"N_L_m3": N_L, "PPMW_TO_M3": PPMW_TO_M3, "PPMW_TO_THL": PPMW_TO_THL,
                      "D_L_298K": D_L(298.15), "D_L_303K": D_L(303.15)},
        "limiting_cases": {
            "boltzmann_steady_state_ratio": ss_chk["boltz_ratio"],
            "open_system_trap_invariance_rel_err": open_inv_err,
            "deep_trap_cliff_CL_0p80_ppmw": cl_below,
            "deep_trap_cliff_CL_1p20_ppmw": cl_above,
            "deep_trap_cliff_jump_factor": cl_above / cl_below,
            "permeation_1st_t63_s": t63_1, "permeation_2nd_t63_s": t63_2,
            "permeation_1st_to_2nd_ratio": t63_1 / t63_2,
            "trap_free_fickian_t63_exact_s": t63_fick_exact,
            "trap_free_fickian_t63_relied_s": t63_fick_relied,
            "trap_free_fickian_t63_fine_s": t63_fick_fine,
        },
        "convergence_notch_pde": conv_notch,
        "convergence_permeation_pde": conv_perm,
        "convergence_tds_pde": conv_tds,
        "convergence_hge_2trap_pde": conv_hge,
        "benchmark_B_lee2019": {
            "alpha_H_1Cr": alpha_H_lee, "alpha_H_1Cr_se": saH_1cr,
            "H_half_1Cr_ppm": H_half_1Cr, "i_half_1Cr_Am2": i_half_1Cr, "i_half_1Cr_se": sih_1cr,
            "fig3a_tds_csv_verification": lee_tds_int,
            "closed_fig4a": lee_closed_res, "open_fig4b": lee_open_res,
            "closed_fig4a_finite_capacity_oriani": lee_finite_cap,
            "stress_coupled_theorem1_hede": lee_stress_coupled,
            "open_fig4b_modelfree_matched_ic": lee_modelfree_matched,
            "open_fig4b_free_beta_sensitivity": lee_beta_sens,
            "cct_110cyc": {
                "1Cr_Ctot_bareslab_ppm": float(cct_1cr[-1, 1] + cct_1cr[-1, 2]),
                "VC_Ctot_ppm": c_vc_tot_end, "VC_Crev_ppm": c_vc_rev_end, "VC_Ccarb_ppm": c_vc_carb_end,
                "VC_locked_pct": float(c_vc_carb_end / c_vc_tot_end * 100.0),
                "TDS_Tp_cathodic_C": Tp_cath, "TDS_Tp_postCCT_C": Tp_cct,
                "TDS_shift_C": Tp_cct - Tp_cath,
                "NFS_SSRT_0p40_pred": nfs_ssrt_040, "NFS_CCT_bareslab_pred": nfs_cct_pred,
            },
        },
        "benchmark_A_valentini2026": {
            "L_mm": 1.2,
            "kissinger": val_kiss, "TPD_Peak2_area_frac": p2_frac, "TPD_Peak2_area_frac_2gauss": p2_frac_2gauss,
            "TPD_22MnB5_tail_gt275C_frac": p2_tail_22_frac, "TPD_Peak1_NbV_over_22MnB5_ratio": float(area_p1 / area_22_p1),
            "TPD_Tp2_obs_C": tp2_obs, "TPD_Tp2_pde_Eb90_C": tp2_pde_chk,
            "N_rev_22MnB5_ref_0p012_ppmw": float(N_rev_22), "N_carb_4Hnm2_ppmw": float(N_carb_val),
            "Eb_nbv_p2_kJ": Eb_nbv_p2_J / 1e3,
            "D_eff_22MnB5_obs": D_22_obs, "D_eff_NbV_obs": D_nbv_obs, "D_eff_obs_ratio": float(D_22_obs / D_nbv_obs),
            "mohrbacher_2023_pagb_check": {
                "dSV_mid_m1": dSV_mid, "dSV_ext_m1": dSV_ext,
                "sigma_needed_for_0p45_mid_H_nm2": sig_needed_045_mid,
                "sigma_needed_for_0p45_ext_H_nm2": sig_needed_045_ext,
                "pagb_sensitivity_table": mohr_pagb_table,
            },
            "permeation_sensitivity_dN_GB_0": val_perm_sweep,
            "permeation_2nd_ratio_mohr5_mid": ratio_2nd_mohr5,
            "permeation_1st_CL_entry_matching_obs_1p22x_ppmw": CL_entry_match_122,
            "phi2_1st_30_60": [phi2_1st_30, phi2_1st_60],
            "phi2_slab_30_60": [phi2_slab_30, phi2_slab_60],
            "phi2_pde_coupled_30_60": [phi2_pde_coupled[30.0], phi2_pde_coupled[60.0]],
            "phi2_pde_pure_P2_30_60": [phi2_pde_pure[30.0], phi2_pde_pure[60.0]],
            "baseline_dN_GB_0_dH_carb_1st_30_60": [dH_carb_1st_30, dH_carb_1st_60],
            "baseline_dN_GB_0_dH_carb_slab_30_60": [dH_carb_slab_30, dH_carb_slab_60],
            "baseline_dN_GB_0_dH_carb_pde_coupled_30_60": [dH_carb_pde_30, dH_carb_pde_60],
            "baseline_dN_GB_0_dH_carb_pde_pure_30_60": [dH_carb_pure_30, dH_carb_pure_60],
            "baseline_dN_GB_0_dH_kin_ssrt": dH_kin_0,
            "baseline_dN_GB_0_CL_pk_ratio": kin_ratio_0,
            "baseline_dN_GB_0_range_30_60": [dH_carb_1st_30, dH_carb_pde_60],
            "shortfall_vs_obs_0p50": [shortfall_lo, shortfall_hi],
            "shortfall_CL_crit_multiplier_diagnostic": [float(cl_bridge_lo / CL0_val), float(cl_bridge_hi / CL0_val)],
            "eb2_coupled_pde_sensitivity": val_eb2_sens,
            "sep1970_full_curve_fit": {
                "22MnB5_Uhi_Ulo_H50_w": [float(v) for v in p_u22],
                "NbV_Uhi_Ulo_H50_w": [float(v) for v in p_unb],
                "joint_dH_shift_ppmw": dH_joint_uts,
                "joint_dH_shift_se_ppmw": sdH_joint_uts,
                "NbV_shift_eval": sep_shift_eval,
            },
            "carbide_density_sensitivity": val_carb_sens,
            "obs_dH_c": 0.50,
        },
        "benchmark_C_peral2021": {
            "CL0_Vfree_ppmw": CL0_vf, "CL0_Vadded_ppmw": CL0_va,
            "CL_init_Vfree_ppmw": CL_i_vf, "CL_init_Vadded_ppmw": CL_i_va,
            "CL_init_ratio_Vfree_to_Vadded": CL_i_vf / CL_i_va,
            "kissinger_fig3c": per_kiss,
            "zero_fit_kissinger_Vadded_24_48_72_ppm": [H_va_kiss_24, H_va_kiss_48, H_va_kiss_72],
            "zero_fit_kissinger_Vadded_72h_loss_pct": loss_va_kiss_72,
            "N_VC_ppmw": N_vc_per, "Eb_VC_rt_perm_kJ": Eb_vc_naive / 1e3,
            "D_app_Vadded_2pop_barrierless_m2s": D_va_2pop_barrierless,
            "outgas_72h_Vfree_ppm": float(C_out_vf[-1]), "outgas_72h_Vfree_loss_pct": loss_vf_72,
            "outgas_72h_Vadded_naive_ppm": float(C_out_va_naive[-1]), "outgas_72h_Vadded_naive_loss_pct": loss_va_naive_72,
            "outgas_72h_Vadded_2pop_ppm": float(C_out_va_2pop[-1]), "outgas_72h_Vadded_2pop_loss_pct": loss_va_2pop_72,
            "pi_kin_Vfree": [pi_kin_vf_f, pi_kin_vf_s], "pi_kin_Vadded": [pi_kin_va_f, pi_kin_va_s],
            "eq_enrich_Vfree": eq_vf, "eq_enrich_Vadded": eq_va,
            "notch_enrich_Vfree_1mm": enr_vf_f, "notch_enrich_Vfree_0p01mm": enr_vf_s,
            "notch_enrich_Vadded_1mm": enr_va_f, "notch_enrich_Vadded_0p01mm": enr_va_s,
            "feq_Vfree_1_to_0p01mm": [feq_vf_f, feq_vf_s],
            "feq_Vadded_1_to_0p01mm": [feq_va_f, feq_va_s],
        },
        "benchmark_D_boot2025_and_liu2024": {
            "Eb_disl_const_kJ": Eb_disl_intr, "gamma0_exact_theorem3": gamma0,
            "prestrain_predictions": boot_preds,
            "theorem3_pde_crosscheck": {
                "Tp_mid_C": Tp_mid - 273.15, "gamma_mid": gam_mid,
                "E_D_isothermal_kJ": Ed_mid, "Ea_exact_theorem3_kJ": Ea_exact_mid,
                "Ea_full_slab_pde_kJ": Ea_pde_chk,
            },
            "liu2024_tau_hop_TiC_h": float(tau_hop_TiC / 3600.0),
            "liu2024_tau_hop_TiMoC_s": float(tau_hop_TiMoC),
            "lv2025_peak2_Tp_range_C": [lv_tp2_min, lv_tp2_max],
            "lv2025_peak2_H_range_wppm": [lv_p2_h_min, lv_p2_h_max],
        },
    }
    with open(os.path.join(OUT_DIR, "summary_metrics.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # ==========================================================================
    # 7. GENERATE 4 PUBLICATION-GRADE DIAGNOSTIC FIGURES
    # ==========================================================================
    plt.rcParams.update({"font.size": 9.2, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: Closed-vs-Open Duality, Non-Monotonic D_eff(Eb), & 4-Regime Trap Phase Map ---
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=180)
    ax = axes[0]
    C_g = np.linspace(0.0, 2.5, 250)
    tr_base = [dict(N_ppm=1.0, Eb_J=26000.0)]
    tr_rev_hi = [dict(N_ppm=2.5, Eb_J=26000.0)]
    tr_deep = [dict(N_ppm=1.0, Eb_J=26000.0), dict(N_ppm=1.0, Eb_J=75000.0)]
    s_base = threshold_stress_closed_vs_open(C_g, tr_base, "closed")
    s_rev = threshold_stress_closed_vs_open(C_g, tr_rev_hi, "closed")
    s_deep = threshold_stress_closed_vs_open(C_g, tr_deep, "closed")
    ax.plot(C_g, s_base, "k-", lw=1.8, label="Base ($N_r=1.0$, $N_d=0$)")
    ax.plot(C_g, s_rev, "b--", lw=1.8, label="+$1.5$ ppmw Rev. ($26$ kJ/mol)")
    ax.plot(C_g, s_deep, "r-", lw=2.1, label="+$1.0$ ppmw Deep ($75$ kJ/mol)")
    ax.axvline(1.0, color="r", ls=":", lw=1.2)
    ax.annotate("Deep-trap saturation\ncliff ($\\Pi_{\\mathrm{sat}}=C_{\\mathrm{tot}}/N_d=1$)", xy=(1.0, 1850), xytext=(1.12, 1620),
                fontsize=7.3, color="#b22222", arrowprops=dict(arrowstyle="->", color="#b22222"))
    ax.set_xlabel("Total Internal H Content $C_{\\mathrm{tot}}$ (ppmw) [Closed]")
    ax.set_ylabel("Delayed-Cracking Threshold Stress $\\sigma_{\\mathrm{th}}$ (MPa)")
    ax.set_title("(a) Closed-System Threshold & Deep-Trap Cliff")
    ax.legend(fontsize=7.4, loc="lower left")
    ax.set_xlim(0, 2.5); ax.set_ylim(500, 2080)

    ax = axes[1]
    ax.semilogy(Eb_sweep, Deff_ss_ratio, "b-", lw=2.0, label="Steady-state $D_{\\mathrm{eff}}(E_b)/D_L$ ($C_L=10^{-4}$)")
    ax.axvline(52.0, color="gray", ls="--", lw=1.1)
    ax.annotate("Max retardation\nat $\\theta_T = 1/2$", xy=(52.0, 2.2e-4), xytext=(22, 6e-4),
                fontsize=7.5, arrowprops=dict(arrowstyle="->", color="k"))
    ax.annotate("Pre-filled deep traps\nbecome transparent\n($D_{\\mathrm{eff}}\\to D_L$)", xy=(78, 0.55), xytext=(55, 0.03),
                fontsize=7.3, color="#1f77b4", arrowprops=dict(arrowstyle="->", color="#1f77b4"))
    ax.set_xlabel("Trap Binding Energy $E_b$ (kJ/mol)")
    ax.set_ylabel("Normalized Effective Diffusivity $D_{\\mathrm{eff}}/D_L$")
    ax.set_title("(b) Non-Monotonic Trap Retardation ($\\theta_T=1/2$ Peak)")
    ax.legend(fontsize=7.4, loc="lower right")

    ax = axes[2]
    # 4-Regime Phase Map in (Pi_kin = D_eff*t_load/r_p^2, E_b [kJ/mol])!
    # Vertical boundary Pi_kin = 1 separates Kinetic-Buffer vs Reservoir/Equilibrium
    # Horizontal boundary E_b*(t_load) separates Reversible (detraps on t_load) vs Deep (frozen sink)
    # Exact macroscopic retrapping-controlled irreversibility boundary across process zone r_p=80 um (N_T=0.5 ppmw):
    # tau_macro = (r_p^2 / D_L(T)) * (N_T / N_L) * exp(Eb / RT) = t_load  =>  Eb*(t_load) = RT ln(D_L0 N_L t_load / (r_p^2 N_T)) - E_m
    pk_grid = np.logspace(-2, 4, 200)
    rp_map = 8.0e-5
    t_map = pk_grid * (rp_map ** 2) / 5e-11
    nu_macro = D_L0 / ((rp_map ** 2) * (0.5 * PPMW_TO_THL))
    Eb_star = (R_GAS * 298.15 * np.log(nu_macro * t_map) - E_M) / 1000.0
    ax.fill_between(pk_grid, Eb_star, 95, color="#ffd6d6", alpha=0.55, label="Frozen Deep-Trap Sink ($\\Pi_{\\mathrm{det}}^{\\mathrm{macro}}<1$)")
    ax.fill_between(pk_grid, 15, np.minimum(Eb_star, 95), where=(pk_grid <= 1.0), color="#ddf0dd", alpha=0.70, label="Kinetic-Buffer Protected ($\\Pi_{\\mathrm{kin}}<1$)")
    ax.fill_between(pk_grid, 15, np.minimum(Eb_star, 95), where=(pk_grid >= 1.0), color="#ffeedd", alpha=0.75, label="Reversible Reservoir / HEDE ($\\Pi_{\\mathrm{kin}}>1$)")
    ax.plot(pk_grid, Eb_star, "k--", lw=1.4)
    ax.axvline(1.0, color="#1f77b4", ls=":", lw=1.5)
    # Plot benchmark coordinates (computed Pi_kin for Peral & Valentini; representative slow-loading Pi_kin for Lee CCT & Liu):
    pi_val_ssrt = D_nbv_obs * 1200.0 / (6.0e-5 ** 2)
    pts = [
        (pi_kin_va_f, Eb_vc_naive / 1e3, "o", "#2ca02c", "Peral V-add (1 mm/m)", (-52, 9)),
        (pi_kin_va_s, Eb_vc_naive / 1e3, "s", "#2ca02c", "Peral V-add (0.01)", (-55, -14)),
        (pi_val_ssrt, 38.0, "^", "#ff7f0e", "Valentini NbV P1", (7, 4)),
        (pi_val_ssrt, Eb_nbv_p2_J / 1e3, "^", "#d62728", "Valentini NbV P2 (90 kJ)", (7, -4)),
        (30.0, 63.0, "D", "#9467bd", "Lee 1Cr-0.2V CCT VC", (7, 4)),
        (800.0, 80.0, "*", "#8c564b", "Liu (Ti,Mo)C deep", (-85, -12)),
    ]
    for xpt, ypt, mk, col, lb, ofs in pts:
        ax.scatter([xpt], [ypt], c=col, marker=mk, s=55, edgecolor="k", lw=0.6, zorder=6)
        ax.annotate(lb, (xpt, ypt), textcoords="offset points", xytext=ofs, fontsize=6.5)
    ax.set_xscale("log")
    ax.set_xlim(1e-2, 4e3); ax.set_ylim(18, 96)
    ax.set_xlabel("Kinetic Supply Number $\\Pi_{\\mathrm{kin}} = D_{\\mathrm{eff}} t_{\\mathrm{load}} / r_p^2$")
    ax.set_ylabel("Trap Binding Energy $E_b$ (kJ/mol)")
    ax.set_title("(c) Trap Operating Regime Map (All Benchmarks)")
    ax.legend(fontsize=6.6, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_duality_and_saturation.png"))
    plt.close(fig)

    # --- Figure 2: Benchmark B — Lee et al. (2019, PMC6435655) ---
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=180)
    cols_l = {"1Cr": "k", "2Cr": "#d62728", "1Cr-0.2V": "#1f77b4", "1Cr-0.4Mo": "#2ca02c"}
    mks_l = {"1Cr": "s", "2Cr": "o", "1Cr-0.2V": "^", "1Cr-0.4Mo": "v"}

    ax = axes[0]
    Hg = np.linspace(0, 1.15, 200)
    for st in ["1Cr", "1Cr-0.2V", "1Cr-0.4Mo", "2Cr"]:
        sub = d4a[d4a["steel"] == st]
        ax.scatter(sub["H_ppm"], sub["NFS_MPa"], c=cols_l[st], marker=mks_l[st], s=36, label=f"{st} (obs)")
        R10 = float(d_lee_sum.loc[st, "R_10"])
        nfs0 = float(d_lee_sum.loc[st, "NFS0_MPa"])
        pr = nfs0 * (1.0 - alpha_H_lee * (Hg / (Hg + R10 * H_half_1Cr)))
        ls = "-" if st == "1Cr" else ("--" if st != "2Cr" else ":")
        ax.plot(Hg, pr, color=cols_l[st], ls=ls, lw=1.6, label=f"{st} pure-sink" if st in ["1Cr-0.2V", "2Cr"] else None)
    ax.axhline(1440, color="gray", ls=":", lw=1.0)
    ax.text(0.75, 1470, "90% UTS ($[H_C]$)", fontsize=7.5, color="gray")
    ax.set_xlabel("Internal Hydrogen Content $C_{\\mathrm{tot}}$ (mass ppm)")
    ax.set_ylabel("Notch Fracture Strength NFS (MPa)")
    ax.set_title("(a) Closed Fixed-$C_{\\mathrm{tot}}$: Pure-Sink Scaling vs Obs.")
    ax.legend(fontsize=6.8, loc="upper right", ncol=2)
    ax.set_ylim(550, 2300)

    ax = axes[1]
    icg = np.linspace(0, 32, 200)
    for st in ["1Cr", "1Cr-0.2V", "1Cr-0.4Mo", "2Cr"]:
        sub = d4b[d4b["steel"] == st]
        ax.scatter(sub["current_A_m2"], sub["NFS_MPa"], c=cols_l[st], marker=mks_l[st], s=36, label=st)
    pr_open_1 = 2000.0 * (1.0 - alpha_H_lee * (np.sqrt(icg) / (np.sqrt(icg) + np.sqrt(i_half_1Cr))))
    pr_open_2 = 2200.0 * (1.0 - alpha_H_lee * (np.sqrt(icg) / (np.sqrt(icg) + np.sqrt(i_half_1Cr))))
    ax.fill_between(icg, pr_open_1, pr_open_2, color="gray", alpha=0.18, label="Pure-sink open band")
    ax.plot(icg, pr_open_1, "k--", lw=1.4)
    ax.annotate("VC ($-14\\%$) & MoC ($-9\\%$)\nbelow pure-sink pred.", xy=(15, 1360), xytext=(2.5, 1020),
                fontsize=7.0, color="#1f77b4", arrowprops=dict(arrowstyle="->", color="#1f77b4"))
    ax.annotate("2Cr (diffusible $M_7C_3$):\n$-34\\%$ ($-466$ MPa, IG)", xy=(20, 635), xytext=(5.5, 720),
                fontsize=7.0, color="#d62728", arrowprops=dict(arrowstyle="->", color="#d62728"))
    ax.set_xlabel("Charging Current Density $i_c$ (A/m$^2$) [Open $\\mu_H$]")
    ax.set_ylabel("Notch Fracture Strength NFS (MPa)")
    ax.set_title("(b) Open Fixed-$i_c$: Systematic Deficits Below Pure-Sink")
    ax.legend(fontsize=7.0, loc="upper right")
    ax.set_ylim(550, 2300)

    ax = axes[2]
    ax.plot(cct_vc[:, 0], cct_vc[:, 1] + cct_vc[:, 2] + cct_vc[:, 3], "b-", lw=2.0, label="1Cr-0.2V: Total H ($C_{\\mathrm{tot}}$)")
    ax.plot(cct_vc[:, 0], cct_vc[:, 3], "b--", lw=1.6, label=f"1Cr-0.2V: Locked in VC (${c_vc_carb_end/c_vc_tot_end*100:.1f}\\%$)")
    ax.plot(cct_vc[:, 0], cct_vc[:, 1] + cct_vc[:, 2], "c-.", lw=1.5, label="1Cr-0.2V: Mobile/Rev. H")
    ax.plot(cct_1cr[:, 0], cct_1cr[:, 1] + cct_1cr[:, 2], "k:", lw=1.8, label="1Cr: Total H (outgasses)")
    ax.set_xlabel("CCT Wet–Dry Cycle Number (375m wet / 345m dry)")
    ax.set_ylabel("Post-Drying Retained H Content (ppmw)")
    ax.set_title(f"(c) CCT Ratcheting (TDS Shift $+{Tp_cct-Tp_cath:.0f}^\\circ$C)")
    ax.legend(fontsize=7.3, loc="center right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_lee2019_duality_and_cct.png"))
    plt.close(fig)

    # --- Figure 3: Benchmark A — Valentini et al. (2026) & Mohrbacher et al. (2023) ---
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.5), dpi=180)
    ax = axes[0]
    t_ext_g = np.linspace(0, 180, 200)
    phi2_slab_g = [fickian_slab_extracted_frac(t, tau2) for t in t_ext_g]
    ax.plot(t_ext_g, 1.0 - np.exp(-t_ext_g / tau1), "b-", lw=2.0, label=f"Peak 1 (1st-order, $\\tau={tau1:.1f}$ m)")
    ax.plot(t_ext_g, 1.0 - np.exp(-t_ext_g / tau2), "r-", lw=2.0, label=f"Peak 2 1st-order ($\\tau={tau2:.0f}$ m)")
    ax.plot(t_ext_g, phi2_slab_g, "r--", lw=1.7, label=f"Peak 2 1D Fickian slab ($\\tau_0={tau2:.0f}$ m)")
    ax.scatter([15, 30, 45, 60], [phi2_pde_coupled[t] for t in [15, 30, 45, 60]], c="#8b0000", marker="s", s=34, zorder=5, label="Peak 2 coupled MF-PDE ($E_b=90$ kJ)")
    ax.axvspan(30, 60, color="orange", alpha=0.18, label="30–60 min HGE window")
    ax.set_xlabel("Isothermal Hot-Gas Extraction Time at $265^\\circ$C (min)")
    ax.set_ylabel("Extracted Fraction $\\phi_k(t_{\\mathrm{ext}})$")
    ax.set_title("(a) Extraction-Window Theorem ($L=1.2$ mm)")
    ax.legend(fontsize=6.5, loc="lower right")
    ax.set_ylim(0, 1.05)

    ax = axes[1]
    comps = ["Peak-2 Carb.\n($\\Delta N_{\\mathrm{GB}}=0$)", "Mohrbacher\nPAGB (1–5/nm$^2$)", "Carb. + PAGB\n(Midpoints)", "Residual Shortfall\n(after PAGB)", "Measured\n(Valentini)"]
    p2_lo, p2_hi = dH_carb_1st_30, dH_carb_pde_60
    p2_mid = 0.5 * (p2_lo + p2_hi)
    pg_lo, pg_hi = m_mid_1["dH_PAGB_eq_30m"], m_mid_5["dH_PAGB_eq_60m"] + m_mid_5["dH_kin_60m"]
    pg_mid = 0.5 * (pg_lo + pg_hi)
    tot_lo, tot_hi = m_mid_1["dH_tot_1st_30m"], m_mid_5["dH_tot_pde_60m"]
    tot_mid = 0.5 * (tot_lo + tot_hi)
    sf_lo, sf_hi = 0.50 - tot_hi, 0.50 - tot_lo
    sf_mid = 0.5 * (sf_lo + sf_hi)
    vals_lo = [p2_lo, pg_lo, tot_lo, sf_lo, 0.50]
    vals_hi = [p2_hi, pg_hi, tot_hi, sf_hi, 0.50]
    vals_mid = [p2_mid, pg_mid, tot_mid, sf_mid, 0.50]
    yerrs = [
        [max(0.0, vals_mid[i] - vals_lo[i]) for i in range(len(comps))],
        [max(0.0, vals_hi[i] - vals_mid[i]) for i in range(len(comps))],
    ]
    bar_cols = ["#d62728", "#1f77b4", "#9467bd", "#ff7f0e", "#333333"]
    ax.bar(np.arange(len(comps)), vals_mid, yerr=yerrs, capsize=4, color=bar_cols, alpha=0.85, edgecolor="k", lw=0.6)
    ax.axhline(0.50, color="k", ls="--", lw=1.0)
    ax.set_xticks(np.arange(len(comps)))
    ax.set_xticklabels(comps, fontsize=6.9)
    ax.set_ylabel("$\\Delta H_c$ Contribution at $265^\\circ$C (ppmw)")
    ax.set_title("(b) $\\Delta H_c$ Budget & Shortfall vs $+0.50$ ppmw")
    ax.set_ylim(0, 0.62)

    ax = axes[2]
    cls_p = [r["CL_entry_ppmw"] for r in val_perm_sweep]
    r1_p = [r["ratio_1st"] for r in val_perm_sweep]
    r2_p = [r["ratio_2nd"] for r in val_perm_sweep]
    ax.loglog(cls_p, r1_p, "r-o", lw=2.0, ms=5, label="1st transient ($\\Delta N_{\\mathrm{GB}}=0$)")
    ax.loglog(cls_p, r2_p, "b--s", lw=1.8, ms=4.5, label="2nd transient (saturated deep: $1.00{\\times}$)")
    ax.axhline(D_22_obs / D_nbv_obs, color="k", ls=":", lw=1.3, label=f"Valentini obs. ({D_22_obs/D_nbv_obs:.2f}$\\times$, single 63%)")
    ax.axvline(0.012, color="gray", ls="-.", lw=1.0, label="Reference $C_{L,\\mathrm{entry}}=0.012$ ppmw ($2.47{\\times}$)")
    ax.set_xlabel("Unmeasured Entry Lattice Conc. $C_{L,\\mathrm{entry}}$ (ppmw)")
    ax.set_ylabel("Predicted Diffusivity Ratio $D_{\\mathrm{22MnB5}} / D_{\\mathrm{NbV}}$")
    ax.set_title("(c) Permeation Non-Identifiability ($L=1.2$ mm, $30^\\circ$C)")
    ax.legend(fontsize=6.5, loc="upper right")
    ax.set_ylim(0.85, 16.0)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_valentini2026_extraction_deconv.png"))
    plt.close(fig)

    # --- Figure 4: Benchmarks C & D (Peral 2021, Boot 2025 PMC12048340, & Permeation 1st/2nd) ---
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=180)
    ax = axes[0]
    ax.plot(t_h_vf, C_out_vf / C_out_vf[0] * 100, "b-", lw=2.0, label="V-free 2-trap PDE")
    ax.plot(t_h_va, np.exp(-t_h_va / tau_va_p2) * 100, "r-", lw=2.0, label="V-added Fig 3c zero-fit ($\\tau=1016$ h)")
    ax.plot(t_h_va, C_out_va_2pop / C_out_va_2pop[0] * 100, "m--", lw=1.7, label="V-added 2-pop PDE (450$^\\circ$C core)")
    ax.plot(t_h_va_n, C_out_va_naive / C_out_va_naive[0] * 100, "r:", lw=1.5, label="V-added RT-perm 1-trap (overpredicts loss)")
    t_obs_a = [0, 24, 48, 72]
    vf_obs_a = [100.0 * float(d_per.loc["V-free", f"H_{h}h_ppm"]) / float(d_per.loc["V-free", "H_0h_ppm"]) for h in t_obs_a]
    va_obs_a = [100.0 * float(d_per.loc["V-added", f"H_{h}h_ppm"]) / float(d_per.loc["V-added", "H_0h_ppm"]) for h in t_obs_a]
    ax.scatter(t_obs_a, vf_obs_a, c="b", s=42, edgecolor="k", zorder=5, label="V-free obs (Table 5)")
    ax.scatter(t_obs_a, va_obs_a, c="r", marker="s", s=42, edgecolor="k", zorder=5, label="V-added obs (Table 5)")
    ax.set_xlabel("Room-Temperature Exposure Time (h)")
    ax.set_ylabel("Retained Hydrogen Fraction $C(t)/C(0)$ (%)")
    ax.set_title("(a) Peral et al. (2021) 10-mm Cylinder Outgassing")
    ax.legend(fontsize=6.4, loc="center right")
    ax.set_ylim(0, 108)

    ax = axes[1]
    rhos = np.array([r["rho_d"] for r in boot_preds])
    eas_o = np.array([r["Ea_obs"] for r in boot_preds])
    eas_e = np.array([r["Ea_err"] for r in boot_preds])
    rho_g = np.linspace(1.2, 4.5, 100)
    gam_g = gamma0 * (rho_g / rho0)
    ea_g = ea_kissinger_retrapping(gam_g, Eb_disl_intr, Em_kJ)
    ea_sc_g = np.array([_selfcons_boot_ea(rv, Eb_disl_intr, Tp0_boot)[0] for rv in rho_g])
    ax.errorbar(rhos, eas_o, yerr=eas_e, fmt="ko", ms=6, capsize=4, label="Observed $E_a$ (Boot 2025)")
    ax.plot(rho_g, ea_g, "r--", lw=1.8, label="Thm. 3 fixed-$K_T(T_p)$ ($E_b=25$ kJ)")
    ax.plot(rho_g, ea_sc_g, "b-", lw=2.0, label="Thm. 3 self-cons. $T_p(\\rho_d)$ ($E_b=25$ kJ)")
    ax.axhline(Em_kJ + Eb_disl_intr, color="gray", ls=":", lw=1.1, label="Asymptote $E_m+E_b=30.7$ kJ/mol")
    ax.set_xlabel("XRD Dislocation Density $\\rho_d$ ($10^{14}$ m$^{-2}$)")
    ax.set_ylabel("Apparent Kissinger Activation Energy $E_a$ (kJ/mol)")
    ax.set_title("(b) Pre-Strain Retrapping Shift (Thm. 3)")
    ax.legend(fontsize=6.6, loc="lower right")
    ax.set_ylim(18, 33)

    ax = axes[2]
    ax.plot(t_p1 / 60.0, J_p1, "r-", lw=2.0, label=f"1st transient (empty deep: $t_{{63}}={t63_1:.0f}$ s)")
    ax.plot(t_p2 / 60.0, J_p2, "b--", lw=2.0, label=f"2nd transient (filled deep: $t_{{63}}={t63_2:.0f}$ s)")
    ax.axhline(0.63, color="gray", ls=":", lw=1.0)
    ax.set_xlabel("Permeation Time (min, $L=1$ mm, $30^\\circ$C)")
    ax.set_ylabel("Normalized Exit Flux $J(t)/J_{\\infty}$")
    ax.set_title("(c) Deep-Trap Breakthrough vs Transparency")
    ax.legend(fontsize=7.2, loc="lower right")
    ax.set_xlim(0, min(250, t63_1 / 60.0 * 1.6)); ax.set_ylim(0, 1.05)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_peral_and_reversible_kinetics.png"))
    plt.close(fig)

    print("\nALL ANALYSES, LIMITING CASES, CONVERGENCE TABLES & 4 FIGURES COMPLETE!")


if __name__ == "__main__":
    main()
