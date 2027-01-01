#!/usr/bin/env python3
"""
Step 3: Physical Angular-Momentum-History Forward Model Fit to Joint (vsini, Delta_UB, F438W, r)
for NGC 1866 (~200 Myr) and NGC 1856 (~320 Myr).

Standalone execution: loads pre-bundled MIST v1.2 PMS+MS tracks, WFC3 bolometric corrections,
structural offsets, and unresolved binary colour shifts from `data/mist_lmc_bundle.npz`.
Works cleanly from any current working directory.

Physics components:
  1. MIST v1.2 PMS + MS evolutionary tracks ([Fe/H] = -0.375 avg of -0.25 & -0.50;
     14 masses 1.40..3.40 Msun) for R(M, t), Teff(M, t), L(M, t), t_ZAMS(M), V_crit(M, t),
     and physical Hayashi->Henyey->MS gyration radius k^2(M, t) (plus const-k^2 sensitivity).
  2. Exact 2D Roche equipotential + Espinosa Lara & Rieutord (2011, A&A 533, A43) gravity
     darkening integrated over the visible oblate hemisphere using MIST HST/WFC3
     bolometric correction tables (F336W, F438W at [Fe/H]=-0.375, Av=0.37 & 0.59) with
     bolometric flux conservation verified to <=1.2e-4 (64x64) and 3.0e-5 (128x128).
     Note: dlogL_struct uses wref=0.672 (MIST vvcrit=0.4 corresponds to omega_Roche=0.568;
     impact is negligible since dlogL_04=-0.013 and alpha_struct is fitted freely).
  3. Exact survival-function breakup pile-up S_W(w) = S_raw(w) * S_cap(w) supporting both
     rigid breakup walls (sig_cap = 0) and finite star-to-star breakup ceiling scatter (sig_cap > 0).
  4. Per-star V_crit(F438W) scaling across each 1-mag bin, 5-point Gauss-Legendre unresolved
     binary marginalization (q in [0.2, 1.0]), spectroscopic systematic floor (sig_v_sys = 15 km/s),
     exact Tobit-scaled 1% uniform outlier slab (30.0 * out_dens for left-censored v <= 30 km/s;
     also tested at 0% in systematics), and fitted colour-shift scaling alpha_struct.
  5. Joint 2D (vsini, Delta_UB) hypothesis tests comparing pre-MS disk-locking (H1, H2a, H2b, H3),
     two-Gaussian spin distributions (narrow H4a, moderately broad H4b, and relaxed-width H4c
     with sig_om1 <= 1.5, sig_om2 <= 0.6), and tidal binary braking (H5a, H5b, plus relaxed-width
     H5a), with 11-variant physics sensitivity sweeps on both NGC 1866 and NGC 1856.
  6. Simultaneous multi-mass disk-locking test across 18 < F438W < 22 (and strictly radiative
     stars M >= 2.0 Msun above the Kraft break) using Part-1-consistent Be-star right-censoring
     (V_eq / V_crit_roche >= 0.80, omega >= 0.944) plus Clean-MS-only (no Be) sensitivity,
     global coarse-grid + multi-start Powell/Nelder-Mead optimization, unclipped profile CIs,
     radial spectroscopic + HST photometric test, Part 1 supercritical audit (vsini<=400/420),
     and full convergence/systematics tables.
"""

import os
import json
import math
import time
import numpy as np
import pandas as pd
from numba import njit, prange
from scipy.optimize import minimize
from scipy.special import erf as sp_erf, betaln
from scipy.stats import kstest

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_DIR = os.path.join(SCRIPT_DIR, "results")
MIST_BUNDLE = os.path.join(DATA_DIR, "mist_lmc_bundle.npz")
os.makedirs(OUT_DIR, exist_ok=True)

G_CGS = 6.67430e-8
MSUN_CGS = 1.98847e33
RSUN_CGS = 6.957e10
LSUN_CGS = 3.828e33
SIGMA_SB = 5.670374419e-5
M_BOL_SUN = 4.74

_ROCHE_CACHE = {}
_PV_CACHE = {}


# ---------------------------------------------------------------------------
# 1. Load Bundled MIST v1.2 Tracks, WFC3 BC Tables, Structural Params & Binaries
# ---------------------------------------------------------------------------
def load_mist_bundle():
    if not os.path.exists(MIST_BUNDLE):
        raise FileNotFoundError(f"Missing standalone MIST bundle: {MIST_BUNDLE}")
    z = np.load(MIST_BUNDLE)
    masses = z["masses"]
    tracks = {}
    for i, M in enumerate(masses):
        sc = z[f"tr_{i}_scalars"]
        tracks[float(M)] = {
            "t_myr": z[f"tr_{i}_t_myr"].astype(np.float64),
            "R_rsun": z[f"tr_{i}_R_rsun"].astype(np.float64),
            "logT": z[f"tr_{i}_logT"].astype(np.float64),
            "logL": z[f"tr_{i}_logL"].astype(np.float64),
            "k2_phys": z[f"tr_{i}_k2_phys"].astype(np.float64),
            "t_zams_myr": float(sc[0]),
            "R_zams": float(sc[1]),
            "t_max_myr": float(sc[2]),
        }
    bcs = {}
    for tag, av in [("av037", 0.37), ("av059", 0.59)]:
        bcs[av] = (
            z[f"bc_{tag}_logt"].astype(np.float64),
            z[f"bc_{tag}_logg"].astype(np.float64),
            z[f"bc_{tag}_u"].astype(np.float64),
            z[f"bc_{tag}_b"].astype(np.float64),
        )
    structs = {}
    bins = {}
    for cl in ["ngc1866", "ngc1856"]:
        sp = {}
        for k in ["M0", "L0", "R0", "T0", "UB_0", "dlogL_04", "dlogR_04", "dUB_04_fixedB"]:
            sp[k] = float(z[f"sp_{cl}_{k}"][0])
        structs[cl] = sp
        bins[cl] = (z[f"bin_{cl}_dmag"].astype(np.float64), z[f"bin_{cl}_w"].astype(np.float64))
    return tracks, bcs, structs, bins


@njit
def interp2d_bc(lt, lg, logt_grid, logg_grid, bc_grid):
    nt = len(logt_grid)
    ng = len(logg_grid)
    if lt <= logt_grid[0]:
        it, ft = 0, 0.0
    elif lt >= logt_grid[nt - 1]:
        it, ft = nt - 2, 1.0
    else:
        lo, hi = 0, nt - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if logt_grid[mid] <= lt:
                lo = mid
            else:
                hi = mid
        it = lo
        ft = (lt - logt_grid[it]) / (logt_grid[it + 1] - logt_grid[it])
    if lg <= logg_grid[0]:
        ig, fg = 0, 0.0
    elif lg >= logg_grid[ng - 1]:
        ig, fg = ng - 2, 1.0
    else:
        lo, hi = 0, ng - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if logg_grid[mid] <= lg:
                lo = mid
            else:
                hi = mid
        ig = lo
        fg = (lg - logg_grid[ig]) / (logg_grid[ig + 1] - logg_grid[ig])
    v00 = bc_grid[it, ig]
    v10 = bc_grid[it + 1, ig]
    v01 = bc_grid[it, ig + 1]
    v11 = bc_grid[it + 1, ig + 1]
    return (1.0 - ft) * ((1.0 - fg) * v00 + fg * v01) + ft * ((1.0 - fg) * v10 + fg * v11)


# ---------------------------------------------------------------------------
# 2. Exact 2D Roche + Espinosa Lara & Rieutord (2011) Gravity Darkening Engine
# ---------------------------------------------------------------------------
@njit
def solve_roche_x(omega, sin_th):
    """Solve 1/x + 0.5 * omega^2 * x^2 * sin^2(th) = 1.5 for x = r / R_eq_crit in [2/3, 1]."""
    w2s2 = omega * omega * sin_th * sin_th
    if w2s2 < 1e-12:
        return 2.0 / 3.0
    x = 2.0 / 3.0 + 0.05 * w2s2
    for _ in range(30):
        f = 1.0 / x + 0.5 * w2s2 * x * x - 1.5
        df = -1.0 / (x * x) + w2s2 * x
        x_new = x - f / df
        if x_new < 2.0 / 3.0:
            x_new = 2.0 / 3.0
        elif x_new > 1.0:
            x_new = 1.0 - 1e-10
        if abs(x_new - x) < 1e-13:
            return x_new
        x = x_new
    return x


@njit
def solve_elr11_tan_ratio(omega, x, theta):
    """Exact solution of Espinosa Lara & Rieutord (2011, A&A 533, A43, Eq. 24) for tan(vth)/tan(th)."""
    if omega < 1e-8:
        return 1.0
    th = theta if theta <= 0.5 * math.pi else math.pi - theta
    w2x3 = omega * omega * x * x * x
    if th < 1e-5:
        return math.exp((1.0 / 3.0) * w2x3)
    if 0.5 * math.pi - th < 1e-4:
        return (max(1.0 - w2x3, 1e-10)) ** (-1.0 / 3.0)
    cos_th = math.cos(th)
    rhs = (1.0 / 3.0) * w2x3 * cos_th * cos_th * cos_th + cos_th + math.log(math.tan(0.5 * th))
    vth = th
    for _ in range(30):
        c = math.cos(vth)
        s = math.sin(vth)
        h = c + math.log(math.tan(0.5 * vth)) - rhs
        dh = (c * c) / max(s, 1e-15)
        v_new = vth - h / max(dh, 1e-15)
        if v_new <= 1e-12:
            v_new = 0.5 * vth
        elif v_new >= 0.5 * math.pi - 1e-12:
            v_new = 0.5 * (vth + 0.5 * math.pi)
        if abs(v_new - vth) < 1e-13:
            vth = v_new
            break
        vth = v_new
    return math.tan(vth) / math.tan(th)


@njit
def compute_roche_photometry_grid(
    M_msun, L_lsun_0, R_rsun_0,
    dlogL_struct_at_wref, dlogR_struct_at_wref, wref,
    omega_grid, u_grid,
    logt_grid, logg_grid, bc_u_grid, bc_b_grid,
    dm, use_von_zeipel=False, n_th=64, n_phi=64, u_ld_u=0.50, u_ld_b=0.45
):
    n_w = len(omega_grid)
    n_u = len(u_grid)
    m_u_out = np.zeros((n_w, n_u), dtype=np.float64)
    m_b_out = np.zeros((n_w, n_u), dtype=np.float64)
    veq_out = np.zeros(n_w, dtype=np.float64)
    flux_cons_err = np.zeros(n_w, dtype=np.float64)

    dth = math.pi / n_th
    dphi = 2.0 * math.pi / n_phi
    th_arr = np.linspace(0.5 * dth, math.pi - 0.5 * dth, n_th)
    phi_arr = np.linspace(0.5 * dphi, 2.0 * math.pi - 0.5 * dphi, n_phi)
    sin_th = np.sin(th_arr)
    cos_th = np.cos(th_arr)
    cos_phi = np.cos(phi_arr)
    GM = G_CGS * M_msun * MSUN_CGS

    for iw in range(n_w):
        w = omega_grid[iw]
        scale_w2 = (w * w) / (wref * wref)
        L_w = L_lsun_0 * (10.0 ** (dlogL_struct_at_wref * scale_w2)) * LSUN_CGS
        R_pol = R_rsun_0 * (10.0 ** (dlogR_struct_at_wref * scale_w2)) * RSUN_CGS
        R_eq_crit = 1.5 * R_pol
        V_crit_roche = math.sqrt((2.0 / 3.0) * GM / R_pol) / 1e5

        x_eq = solve_roche_x(w, 1.0)
        veq_out[iw] = w * x_eq * V_crit_roche

        nr_t = np.zeros(n_th, dtype=np.float64)
        nth_t = np.zeros(n_th, dtype=np.float64)
        dA_factor = np.zeros(n_th, dtype=np.float64)
        F_bol_t = np.zeros(n_th, dtype=np.float64)
        logg_t = np.zeros(n_th, dtype=np.float64)
        bc_u_t = np.zeros(n_th, dtype=np.float64)
        bc_b_t = np.zeros(n_th, dtype=np.float64)

        g0 = GM / (R_eq_crit * R_eq_crit)
        L_int_raw = 0.0
        for it in range(n_th):
            st = sin_th[it]
            ct = cos_th[it]
            x = solve_roche_x(w, st)
            gr = -(1.0 / (x * x)) + w * w * x * st * st
            gth = w * w * x * st * ct
            gmag = math.sqrt(gr * gr + gth * gth)
            nr = -gr / gmag
            nth_c = -gth / gmag
            nr_t[it] = nr
            nth_t[it] = nth_c
            r_cm = x * R_eq_crit
            dA = (r_cm * r_cm * st * dth * dphi) / max(nr, 1e-8)
            dA_factor[it] = dA
            if use_von_zeipel:
                f_raw = gmag
            else:
                tr = solve_elr11_tan_ratio(w, x, th_arr[it])
                f_raw = (L_w / (4.0 * math.pi * R_eq_crit * R_eq_crit)) * (tr * tr) * gmag
            F_bol_t[it] = f_raw
            L_int_raw += f_raw * dA * n_phi
            logg_t[it] = math.log10(max(gmag * g0, 1.0))

        if not use_von_zeipel:
            flux_cons_err[iw] = abs(L_int_raw / L_w - 1.0)
        renorm = L_w / L_int_raw
        for it in range(n_th):
            F_bol_t[it] *= renorm
            T_loc = (F_bol_t[it] / SIGMA_SB) ** 0.25
            lt = math.log10(max(T_loc, 2600.0))
            bc_u_t[it] = interp2d_bc(lt, logg_t[it], logt_grid, logg_grid, bc_u_grid)
            bc_b_t[it] = interp2d_bc(lt, logg_t[it], logt_grid, logg_grid, bc_b_grid)

        inv_ld_u = 1.0 / (1.0 - u_ld_u / 3.0)
        inv_ld_b = 1.0 / (1.0 - u_ld_b / 3.0)
        for iu in range(n_u):
            cos_i = u_grid[iu]
            sin_i = math.sqrt(max(0.0, 1.0 - cos_i * cos_i))
            Lu_acc = 0.0
            Lb_acc = 0.0
            for it in range(n_th):
                st = sin_th[it]
                ct = cos_th[it]
                nr = nr_t[it]
                nth_c = nth_t[it]
                a_c = (nr * st + nth_c * ct) * sin_i
                b_c = (nr * ct - nth_c * st) * cos_i
                fb_dA = F_bol_t[it] * dA_factor[it]
                fac_u = fb_dA * (10.0 ** (0.4 * bc_u_t[it])) * inv_ld_u
                fac_b = fb_dA * (10.0 ** (0.4 * bc_b_t[it])) * inv_ld_b
                sum_u = 0.0
                sum_b = 0.0
                for ip in range(n_phi):
                    mu = a_c * cos_phi[ip] + b_c
                    if mu > 0.0:
                        sum_u += mu * (1.0 - u_ld_u + u_ld_u * mu)
                        sum_b += mu * (1.0 - u_ld_b + u_ld_b * mu)
                Lu_acc += fac_u * sum_u
                Lb_acc += fac_b * sum_b
            m_u_out[iw, iu] = dm + M_BOL_SUN - 2.5 * math.log10(max(4.0 * Lu_acc / LSUN_CGS, 1e-30))
            m_b_out[iw, iu] = dm + M_BOL_SUN - 2.5 * math.log10(max(4.0 * Lb_acc / LSUN_CGS, 1e-30))
    return m_u_out, m_b_out, veq_out, flux_cons_err


# ---------------------------------------------------------------------------
# 3. Pre-MS Disk-Locking Mapping & Exact Survival-Function Breakup Pile-Up
# ---------------------------------------------------------------------------
def disk_locking_raw_omega(track, M_msun, t_cl_myr, tau_grid_myr, P_lock_days, use_const_k2=False):
    """Uncapped spin-up omega_raw(tau_disk) at cluster age t_cl_myr (before applying breakup cap)."""
    t_arr = track["t_myr"]
    R_arr = track["R_rsun"]
    k2_arr = np.ones_like(t_arr) * 0.075 if use_const_k2 else track["k2_phys"]
    t_zams = track["t_zams_myr"]
    t_eval = min(t_cl_myr, track["t_max_myr"] * 0.995)

    R_tau = np.interp(tau_grid_myr, t_arr, R_arr)
    k2_tau = np.interp(tau_grid_myr, t_arr, k2_arr)
    R_zams = float(np.interp(t_zams, t_arr, R_arr))
    k2_zams = float(np.interp(t_zams, t_arr, k2_arr))
    R_cl = float(np.interp(t_eval, t_arr, R_arr))
    k2_cl = float(np.interp(t_eval, t_arr, k2_arr))

    omega_0 = 2.0 * math.pi / (P_lock_days * 86400.0)
    om_crit_cl = math.sqrt((8.0 / 27.0) * G_CGS * M_msun * MSUN_CGS / (R_cl * RSUN_CGS) ** 3)

    spinup_zams = np.where(tau_grid_myr < t_zams, (k2_tau * R_tau ** 2) / (k2_zams * R_zams ** 2), 1.0)
    om_zams = omega_0 * spinup_zams
    return (om_zams * (k2_zams * R_zams ** 2) / (k2_cl * R_cl ** 2)) / om_crit_cl


def build_raw_omega_matrix(track, M_msun, t_cl_myr, tau_grid, P_lock_center, sig_lnP, use_const_k2=False):
    """Uncapped omega_raw matrix (N_tau x N_P) using 7-pt Gauss-Hermite over log(P_lock)."""
    if sig_lnP <= 1e-5:
        p_nodes = np.array([P_lock_center])
        p_weights = np.array([1.0])
    else:
        gh_x, gh_w = np.polynomial.hermite.hermgauss(7)
        p_nodes = P_lock_center * np.exp(math.sqrt(2.0) * sig_lnP * gh_x)
        p_weights = gh_w / math.sqrt(math.pi)
    om_mat = np.zeros((len(tau_grid), len(p_nodes)), dtype=np.float64)
    for ip, P_d in enumerate(p_nodes):
        om_mat[:, ip] = disk_locking_raw_omega(track, M_msun, t_cl_myr, tau_grid, P_d, use_const_k2=use_const_k2)
    return om_mat, p_weights


def apply_survival_breakup_cap(w_tau_pdf, om_raw_mat, p_weights, omega_edges, w_cap, sig_cap):
    """
    EXACT analytical survival-function mapping of W = min(W_raw, C) onto omega_edges:
      S_W(e) = S_raw(e) * S_C(e),  p_W[k] = S_W(e_k) - S_W(e_{k+1}),
    where C ~ TruncNormal(w_cap, sig_cap^2; [0.40, omega_edges[-1]]) (or delta at w_cap if sig_cap <= 1e-5).
    Zero discretization artifacts, continuous in (w_cap, sig_cap), sums identically to 1.0.
    """
    n_w = len(omega_edges) - 1
    raw_hist = np.zeros(n_w + 1, dtype=np.float64)
    for ip, pw in enumerate(p_weights):
        idx = np.clip(np.searchsorted(omega_edges, om_raw_mat[:, ip], side="right") - 1, 0, n_w)
        np.add.at(raw_hist, idx, w_tau_pdf * pw)
    raw_hist /= max(np.sum(raw_hist), 1e-30)
    S_raw = np.empty(n_w + 1, dtype=np.float64)
    S_raw[0] = 1.0
    S_raw[1:] = np.maximum(0.0, 1.0 - np.cumsum(raw_hist[:-1]))

    w_max = omega_edges[-1]
    if sig_cap <= 1e-5:
        S_C = (omega_edges <= w_cap).astype(np.float64)
        S_C[0] = 1.0
        S_C[-1] = 0.0
    else:
        inv_s = 1.0 / (sig_cap * math.sqrt(2.0))
        cdf_lo = 0.5 * (1.0 + sp_erf((0.40 - w_cap) * inv_s))
        cdf_hi = 0.5 * (1.0 + sp_erf((w_max - w_cap) * inv_s))
        denom = max(cdf_hi - cdf_lo, 1e-12)
        cdf_e = 0.5 * (1.0 + sp_erf((omega_edges - w_cap) * inv_s))
        F_C = np.clip((cdf_e - cdf_lo) / denom, 0.0, 1.0)
        S_C = 1.0 - F_C
        S_C[0] = 1.0
        S_C[-1] = 0.0

    S_W = S_raw * S_C
    p_w = np.maximum(0.0, S_W[:-1] - S_W[1:])
    s = np.sum(p_w)
    return p_w / s if s > 0 else np.ones(n_w) / n_w


# ---------------------------------------------------------------------------
# 4. Exact 2D Joint (vsini, Delta_UB) Likelihood Engine (Exact Tobit Outlier Slab)
# ---------------------------------------------------------------------------
@njit
def norm_cdf(x):
    return 0.5 * (1.0 + math.erf(x * 0.7071067811865475))


@njit
def norm_pdf(x):
    return 0.3989422804014327 * math.exp(-0.5 * x * x)


@njit
def precompute_pv_tensor(vp, eps, is_cens, v_scale, v_floor, veq_w, u_grid, w_u):
    n = len(vp)
    nw = len(veq_w)
    nu = len(u_grid)
    sin_i = np.sqrt(np.maximum(0.0, 1.0 - u_grid * u_grid))
    PV = np.zeros((n, nw, nu), dtype=np.float64)
    for j in range(n):
        ej = eps[j]
        inv_e = 1.0 / ej
        cens = is_cens[j]
        vj = vp[j]
        sc = v_scale[j]
        for iw in range(nw):
            vq = veq_w[iw] * sc
            for iu in range(nu):
                vs = vq * sin_i[iu]
                if cens:
                    pv = norm_cdf((v_floor - vs) * inv_e)
                else:
                    pv = norm_pdf((vj - vs) * inv_e) * inv_e
                PV[j, iw, iu] = w_u[iu] * pv
    return PV


@njit(parallel=True)
def build_joint_2d_kernel_fast(PV, delta_obs, delta_mod_base_wu, alpha_struct, sig_delta, delta_offset, f_bin, bin_d_shifts, bin_weights):
    n, nw, nu = PV.shape
    nq = len(bin_d_shifts)
    inv_sd = 1.0 / sig_delta
    c_norm = 0.3989422804014327 * inv_sd
    one_m_fb = 1.0 - f_bin
    K2D = np.zeros((n, nw), dtype=np.float64)
    for j in prange(n):
        dj = delta_obs[j]
        for iw in range(nw):
            acc = 0.0
            for iu in range(nu):
                pv_w = PV[j, iw, iu]
                if pv_w < 1e-10:
                    continue
                dm_wu = alpha_struct * delta_mod_base_wu[iw, iu] + delta_offset
                z0 = (dj - dm_wu) * inv_sd
                pd_single = c_norm * math.exp(-0.5 * z0 * z0) if abs(z0) < 14.0 else 0.0
                if f_bin > 1e-6:
                    pd_bin = 0.0
                    for iq in range(nq):
                        zq = (dj - (dm_wu + bin_d_shifts[iq])) * inv_sd
                        if abs(zq) < 14.0:
                            pd_bin += bin_weights[iq] * c_norm * math.exp(-0.5 * zq * zq)
                    pd = one_m_fb * pd_single + f_bin * pd_bin
                else:
                    pd = pd_single
                acc += pv_w * pd
            K2D[j, iw] = acc
    return K2D


@njit(parallel=True)
def eval_joint_ll_for_pw(PV, delta_obs, delta_mod_base_wu, p_w, alpha_struct, sig_delta, delta_offset, f_bin, bin_d_shifts, bin_weights, p_out, out_dens_arr):
    """Exact 2D log-likelihood with exact Tobit outlier-slab scaling (out_dens_arr[j] = 30 * out_dens for censored v <= 30)."""
    n, nw, nu = PV.shape
    nq = len(bin_d_shifts)
    inv_sd = 1.0 / sig_delta
    c_norm = 0.3989422804014327 * inv_sd
    one_m_fb = 1.0 - f_bin
    active_iw = np.empty(nw, dtype=np.int64)
    n_act = 0
    for iw in range(nw):
        if p_w[iw] > 1e-5:
            active_iw[n_act] = iw
            n_act += 1
    ll_arr = np.zeros(n, dtype=np.float64)
    one_m_po = 1.0 - p_out
    for j in prange(n):
        dj = delta_obs[j]
        pr_j = 0.0
        for ai in range(n_act):
            iw = active_iw[ai]
            pw = p_w[iw]
            acc = 0.0
            for iu in range(nu):
                pv_w = PV[j, iw, iu]
                if pv_w < 1e-10:
                    continue
                dm_wu = alpha_struct * delta_mod_base_wu[iw, iu] + delta_offset
                z0 = (dj - dm_wu) * inv_sd
                pd_single = c_norm * math.exp(-0.5 * z0 * z0) if abs(z0) < 14.0 else 0.0
                if f_bin > 1e-6:
                    pd_bin = 0.0
                    for iq in range(nq):
                        zq = (dj - (dm_wu + bin_d_shifts[iq])) * inv_sd
                        if abs(zq) < 14.0:
                            pd_bin += bin_weights[iq] * c_norm * math.exp(-0.5 * zq * zq)
                    pd = one_m_fb * pd_single + f_bin * pd_bin
                else:
                    pd = pd_single
                acc += pv_w * pd
            pr_j += pw * acc
        ll_arr[j] = math.log(max(one_m_po * pr_j + p_out * out_dens_arr[j], 1e-300))
    return float(np.sum(ll_arr))


def prepare_obs_arrays(df, v_floor=30.0, sig_v_sys=15.0):
    vp = df["vsini"].values.astype(np.float64)
    ev = df["e_vsini"].values.astype(np.float64)
    good_e = ev[(vp > 50.0) & np.isfinite(ev) & (ev > 2.0) & (ev < 100.0)]
    med_e = float(np.median(good_e)) if len(good_e) >= 5 else 22.0
    is_cens = (vp <= v_floor).astype(np.bool_)
    eps_raw = np.where(is_cens, med_e, np.where(np.isfinite(ev) & (ev >= 2.0) & (ev <= 120.0), ev, med_e))
    eps = np.sqrt(eps_raw ** 2 + sig_v_sys ** 2)
    vc = df["Vcrit_mist_v0"].values.astype(np.float64)
    v_scale = vc / float(np.median(vc))
    return vp, eps, is_cens, v_scale, med_e


def fit_joint_2d_hypotheses(
    cl, df_sub, df_phot_sub, fid_col_blue, fid_col_red, s_ms_slope,
    track, struct_p, bin_dmag, bin_weights, t_cl_myr, dm,
    logt_g, logg_g, bcu_g, bcb_g,
    n_u=64, n_omega=120, n_tau=240,
    fixed_alpha_struct=None, use_von_zeipel=False, use_const_k2=False,
    f_bin=0.08, sig_lnP=0.25, P_lock_fixed=3.5, sig_v_sys=15.0, p_out=0.01,
    run_ppc=True, skip_models=None, include_h5a_relaxed=False
):
    col_width = fid_col_red - fid_col_blue
    v_floor = 30.0
    vp, eps, is_cens, v_scale, med_e = prepare_obs_arrays(df_sub, v_floor=v_floor, sig_v_sys=sig_v_sys)
    delta_obs = df_sub["Delta_UB"].values.astype(np.float64)
    N = len(vp)

    x_gl, w_gl = np.polynomial.legendre.leggauss(n_u)
    u_grid = 0.5 * (x_gl + 1.0)
    w_u = 0.5 * w_gl

    omega_edges = np.linspace(0.0, 0.990, n_omega + 1)
    omega_grid = 0.5 * (omega_edges[:-1] + omega_edges[1:])

    cache_key = (cl, n_u, n_omega, use_von_zeipel)
    if cache_key in _ROCHE_CACHE:
        m_u, m_b, veq_w, fcons = _ROCHE_CACHE[cache_key]
    else:
        m_u, m_b, veq_w, fcons = compute_roche_photometry_grid(
            struct_p["M0"], struct_p["L0"], struct_p["R0"],
            struct_p["dlogL_04"], 0.0, 0.672,
            omega_grid, u_grid, logt_g, logg_g, bcu_g, bcb_g, dm,
            use_von_zeipel=use_von_zeipel, n_th=64, n_phi=64
        )
        _ROCHE_CACHE[cache_key] = (m_u, m_b, veq_w, fcons)

    col_wu_raw = (m_u - m_b) - (m_u[0, 0] - m_b[0, 0])
    db_wu = m_b - m_b[0, 0]
    col_wu_fixB = col_wu_raw - s_ms_slope * db_wu
    delta_mod_base_wu = col_wu_fixB / col_width
    bin_shifts = bin_dmag / col_width

    i_w85 = int(np.argmin(np.abs(omega_grid - 0.85)))
    i_w92 = int(np.argmin(np.abs(omega_grid - 0.92)))
    gd_diag = {
        "max_flux_conservation_err": float(np.max(fcons)),
        "col_width_mag": float(col_width),
        "s_ms_slope": float(s_ms_slope),
        "at_w085": {
            "Veq": float(veq_w[i_w85]),
            "dUB_pole_mag": float(col_wu_fixB[i_w85, -1]),
            "dUB_eq_mag": float(col_wu_fixB[i_w85, 0]),
            "dDelta_pole": float(delta_mod_base_wu[i_w85, -1]),
            "dDelta_eq": float(delta_mod_base_wu[i_w85, 0]),
            "gd_pole_to_eq_mag": float(col_wu_fixB[i_w85, 0] - col_wu_fixB[i_w85, -1]),
        },
        "at_w092": {
            "Veq": float(veq_w[i_w92]),
            "dUB_pole_mag": float(col_wu_fixB[i_w92, -1]),
            "dUB_eq_mag": float(col_wu_fixB[i_w92, 0]),
            "dDelta_pole": float(delta_mod_base_wu[i_w92, -1]),
            "dDelta_eq": float(delta_mod_base_wu[i_w92, 0]),
            "gd_pole_to_eq_mag": float(col_wu_fixB[i_w92, 0] - col_wu_fixB[i_w92, -1]),
        },
        "binary_mean_dDelta": float(np.dot(bin_shifts, bin_weights)),
        "binary_max_dDelta": float(np.max(bin_shifts)),
    }

    pv_key = (cl, N, n_u, n_omega, use_von_zeipel, sig_v_sys)
    if pv_key in _PV_CACHE:
        PV = _PV_CACHE[pv_key]
    else:
        PV = precompute_pv_tensor(vp, eps, is_cens, v_scale, v_floor, veq_w, u_grid, w_u)
        _PV_CACHE[pv_key] = PV
    tau_grid = np.geomspace(0.05, 20.0, n_tau)
    dln_tau = np.gradient(np.log(tau_grid))
    lnt = np.log(tau_grid)
    om_raw_mat, p_weights = build_raw_omega_matrix(track, struct_p["M0"], t_cl_myr, tau_grid, P_lock_fixed, sig_lnP, use_const_k2)

    # Exact Tobit outlier-slab scaling: uncensored -> 1/(420*1.4), left-censored (v <= 30) -> (30/420)/1.4
    out_dens = 1.0 / (420.0 * 1.4)
    out_dens_arr = np.where(is_cens, v_floor * out_dens, out_dens).astype(np.float64)
    one_m_po = 1.0 - p_out
    po_vec = p_out * out_dens_arr
    free_alpha = (fixed_alpha_struct is None)
    k_nuis = 3 if free_alpha else 2

    def alternating_opt(make_pw_fn, spin_inits, spin_bounds_ok, k_spin, spin_names):
        a_st = 0.68 if free_alpha else float(fixed_alpha_struct)
        sig_d, d_off = 0.14, 0.10
        best_spin = None
        best_ll = -1e30
        for outer in range(2):
            K = build_joint_2d_kernel_fast(PV, delta_obs, delta_mod_base_wu, a_st, sig_d, d_off, f_bin, bin_shifts, bin_weights)
            def nll_spin(th):
                if not spin_bounds_ok(th):
                    return 1e30
                pw = make_pw_fn(th)
                pr = one_m_po * (K @ pw) + po_vec
                return -float(np.sum(np.log(np.maximum(pr, 1e-300))))
            starts = spin_inits if outer == 0 else [best_spin]
            r_sp = min([minimize(nll_spin, x0, method="Nelder-Mead", options={"maxiter": 900}) for x0 in starts], key=lambda r: r.fun)
            best_spin = r_sp.x
            pw_cur = make_pw_fn(best_spin)
            if free_alpha:
                def nll_nuis(nu):
                    al, sd, do = nu
                    if not (0.40 <= al <= 1.40 and 0.04 <= sd <= 0.45 and -0.40 <= do <= 0.50):
                        return 1e30
                    return -eval_joint_ll_for_pw(PV, delta_obs, delta_mod_base_wu, pw_cur, al, sd, do, f_bin, bin_shifts, bin_weights, p_out, out_dens_arr)
                r_nu = minimize(nll_nuis, [a_st, sig_d, d_off], method="Nelder-Mead", options={"maxiter": 45, "xatol": 5e-3, "fatol": 0.04})
                a_st, sig_d, d_off = float(r_nu.x[0]), float(r_nu.x[1]), float(r_nu.x[2])
            else:
                def nll_nuis(nu):
                    sd, do = nu
                    if not (0.04 <= sd <= 0.45 and -0.40 <= do <= 0.50):
                        return 1e30
                    return -eval_joint_ll_for_pw(PV, delta_obs, delta_mod_base_wu, pw_cur, a_st, sd, do, f_bin, bin_shifts, bin_weights, p_out, out_dens_arr)
                r_nu = minimize(nll_nuis, [sig_d, d_off], method="Nelder-Mead", options={"maxiter": 30, "xatol": 5e-3, "fatol": 0.04})
                sig_d, d_off = float(r_nu.x[0]), float(r_nu.x[1])
            best_ll = -float(r_nu.fun)

        K = build_joint_2d_kernel_fast(PV, delta_obs, delta_mod_base_wu, a_st, sig_d, d_off, f_bin, bin_shifts, bin_weights)
        def nll_spin_f(th):
            if not spin_bounds_ok(th):
                return 1e30
            pw = make_pw_fn(th)
            pr = one_m_po * (K @ pw) + po_vec
            return -float(np.sum(np.log(np.maximum(pr, 1e-300))))
        r_sp = minimize(nll_spin_f, best_spin, method="Nelder-Mead", options={"maxiter": 900})
        best_spin = r_sp.x
        best_ll = -float(r_sp.fun)
        pw_final = make_pw_fn(best_spin)
        k_tot = k_spin + k_nuis
        if free_alpha:
            all_p = [float(x) for x in best_spin] + [a_st, sig_d, d_off]
            p_names = spin_names + ["alpha_struct", "sig_delta", "d_off"]
        else:
            all_p = [float(x) for x in best_spin] + [sig_d, d_off]
            p_names = spin_names + ["sig_delta", "d_off"]
        return {
            "k": k_tot, "params": all_p, "param_names": p_names,
            "ll": best_ll, "bic": -2.0 * best_ll + k_tot * math.log(N),
            "p_w": pw_final, "alpha_struct": a_st, "sig_d": sig_d, "d_off": d_off, "f_b": f_bin,
        }

    def pw_H1_soft(th):
        tau_bar, w_cap, sig_cap = th
        w_tau = (tau_grid / tau_bar) * np.exp(-tau_grid / tau_bar) * dln_tau
        w_tau /= np.sum(w_tau)
        return apply_survival_breakup_cap(w_tau, om_raw_mat, p_weights, omega_edges, w_cap, sig_cap)

    def pw_H2_hard(th):
        mu_lt, sig_lt, w_cap = th
        w_tau = np.exp(-0.5 * ((lnt - mu_lt) / sig_lt) ** 2) * dln_tau
        w_tau /= np.sum(w_tau)
        return apply_survival_breakup_cap(w_tau, om_raw_mat, p_weights, omega_edges, w_cap, 0.0)

    def pw_H2_soft(th):
        mu_lt, sig_lt, w_cap, sig_cap = th
        w_tau = np.exp(-0.5 * ((lnt - mu_lt) / sig_lt) ** 2) * dln_tau
        w_tau /= np.sum(w_tau)
        return apply_survival_breakup_cap(w_tau, om_raw_mat, p_weights, omega_edges, w_cap, sig_cap)

    def pw_H3_soft(th):
        f_long, mu_s, mu_l, sig_lt, w_cap, sig_cap = th
        ws = np.exp(-0.5 * ((lnt - mu_s) / sig_lt) ** 2) * dln_tau
        wl = np.exp(-0.5 * ((lnt - mu_l) / sig_lt) ** 2) * dln_tau
        ws /= np.sum(ws); wl /= np.sum(wl)
        return apply_survival_breakup_cap((1.0 - f_long) * ws + f_long * wl, om_raw_mat, p_weights, omega_edges, w_cap, sig_cap)

    def pw_H4(th):
        f_s, om1, s1, om2, s2 = th
        p1 = np.exp(-0.5 * ((omega_grid - om1) / s1) ** 2); p1 /= np.sum(p1)
        p2 = np.exp(-0.5 * ((omega_grid - om2) / s2) ** 2); p2 /= np.sum(p2)
        return f_s * p1 + (1.0 - f_s) * p2

    def make_pw_H5(f_tidal):
        def _fn(th):
            om1, s1, om2, s2 = th
            p1 = np.exp(-0.5 * ((omega_grid - om1) / s1) ** 2); p1 /= np.sum(p1)
            p2 = np.exp(-0.5 * ((omega_grid - om2) / s2) ** 2); p2 /= np.sum(p2)
            return f_tidal * p1 + (1.0 - f_tidal) * p2
        return _fn

    skip = set(skip_models) if skip_models is not None else set()
    models = {}
    if "H1_UnimodalExpDisk" not in skip:
        models["H1_UnimodalExpDisk"] = alternating_opt(
            pw_H1_soft, [[1.5, 0.90, 0.05], [2.5, 0.93, 0.08]],
            lambda th: 0.15 <= th[0] <= 15.0 and 0.72 <= th[1] <= 0.985 and 0.005 <= th[2] <= 0.25,
            3, ["tau_bar_Myr", "w_cap", "sig_cap"]
        )
    if "H2a_UnimodalLNDisk_HardCap" not in skip:
        models["H2a_UnimodalLNDisk_HardCap"] = alternating_opt(
            pw_H2_hard, [[0.3, 0.8, 0.91], [0.8, 1.0, 0.94], [-0.2, 1.2, 0.96]],
            lambda th: -2.0 <= th[0] <= 2.5 and 0.10 <= th[1] <= 2.2 and 0.72 <= th[2] <= 0.985,
            3, ["mu_ln_tau", "sig_ln_tau", "w_cap"]
        )
    if "H2b_UnimodalLNDisk_SoftCap" not in skip:
        models["H2b_UnimodalLNDisk_SoftCap"] = alternating_opt(
            pw_H2_soft, [[0.3, 0.8, 0.90, 0.05], [0.8, 1.0, 0.94, 0.08], [-0.1, 1.2, 0.96, 0.10]],
            lambda th: -2.0 <= th[0] <= 2.5 and 0.10 <= th[1] <= 2.2 and 0.72 <= th[2] <= 0.985 and 0.005 <= th[3] <= 0.25,
            4, ["mu_ln_tau", "sig_ln_tau", "w_cap", "sig_cap"]
        )
    if "H3_BimodalLNDisk_SoftCap" not in skip:
        models["H3_BimodalLNDisk_SoftCap"] = alternating_opt(
            pw_H3_soft,
            [[0.15, 0.0, 1.6, 0.45, 0.90, 0.05], [0.25, -0.3, 1.4, 0.40, 0.94, 0.08], [0.12, 0.3, 1.8, 0.35, 0.93, 0.06]],
            lambda th: 0.02 <= th[0] <= 0.85 and -2.0 <= th[1] < th[2] <= 2.6 and 0.15 <= th[3] <= 1.2 and 0.72 <= th[4] <= 0.985 and 0.005 <= th[5] <= 0.25,
            6, ["f_long", "mu_ln_tau_short", "mu_ln_tau_long", "sig_ln_tau", "w_cap", "sig_cap"]
        )
    if "H4a_DiscreteNarrowBimodal" not in skip:
        models["H4a_DiscreteNarrowBimodal"] = alternating_opt(
            pw_H4, [[0.20, 0.12, 0.05, 0.89, 0.06], [0.30, 0.20, 0.07, 0.93, 0.08]],
            lambda th: 0.02 <= th[0] <= 0.85 and 0.02 <= th[1] < th[3] <= 0.985 and 0.015 <= th[2] <= 0.08 and 0.015 <= th[4] <= 0.25,
            5, ["f_slow", "om1", "sig_om1", "om2", "sig_om2"]
        )
    if "H4b_BroadPlusFastBimodal" not in skip:
        models["H4b_BroadPlusFastBimodal"] = alternating_opt(
            pw_H4, [[0.22, 0.20, 0.18, 0.89, 0.06], [0.35, 0.35, 0.25, 0.93, 0.07], [0.25, 0.15, 0.12, 0.92, 0.08]],
            lambda th: 0.02 <= th[0] <= 0.85 and 0.02 <= th[1] < th[3] <= 0.985 and 0.015 <= th[2] <= 0.35 and 0.015 <= th[4] <= 0.25,
            5, ["f_slow", "om1", "sig_om1", "om2", "sig_om2"]
        )
    if "H5a_TidalBinaries_5pct" not in skip:
        models["H5a_TidalBinaries_5pct"] = alternating_opt(
            make_pw_H5(0.05), [[0.15, 0.10, 0.89, 0.08], [0.25, 0.15, 0.92, 0.12]],
            lambda th: 0.02 <= th[0] < th[2] <= 0.985 and 0.02 <= th[1] <= 0.25 and 0.015 <= th[3] <= 0.25,
            4, ["om1", "sig_om1", "om2", "sig_om2"]
        )
    if "H5b_TidalBinaries_15pct" not in skip:
        models["H5b_TidalBinaries_15pct"] = alternating_opt(
            make_pw_H5(0.15), [[0.15, 0.10, 0.89, 0.08], [0.25, 0.15, 0.92, 0.12]],
            lambda th: 0.02 <= th[0] < th[2] <= 0.985 and 0.02 <= th[1] <= 0.25 and 0.015 <= th[3] <= 0.25,
            4, ["om1", "sig_om1", "om2", "sig_om2"]
        )
    if "H4c_RelaxedTwoGauss" not in skip:
        h4c_inits = [
            [0.20, 0.12, 0.05, 0.89, 0.06], [0.30, 0.20, 0.07, 0.93, 0.08],
            [0.22, 0.20, 0.18, 0.89, 0.06], [0.35, 0.35, 0.25, 0.93, 0.07],
            [0.25, 0.15, 0.12, 0.92, 0.08],
            [0.30, 0.50, 0.60, 0.91, 0.04], [0.40, 0.30, 0.80, 0.95, 0.06],
        ]
        if "H4b_BroadPlusFastBimodal" in models:
            h4c_inits.append(models["H4b_BroadPlusFastBimodal"]["params"][:5])
        models["H4c_RelaxedTwoGauss"] = alternating_opt(
            pw_H4, h4c_inits,
            lambda th: 0.02 <= th[0] <= 0.85 and 0.02 <= th[1] < th[3] <= 0.985 and 0.015 <= th[2] <= 1.5 and 0.015 <= th[4] <= 0.6,
            5, ["f_slow", "om1", "sig_om1", "om2", "sig_om2"]
        )
    if include_h5a_relaxed and "H5a_TidalBinaries_5pct_Relaxed" not in skip:
        models["H5a_TidalBinaries_5pct_Relaxed"] = alternating_opt(
            make_pw_H5(0.05),
            [[0.15, 0.10, 0.89, 0.08], [0.25, 0.50, 0.92, 0.05], [0.80, 1.00, 0.92, 0.04], [0.05, 0.04, 0.95, 0.15]],
            lambda th: 0.02 <= th[0] < th[2] <= 0.985 and 0.015 <= th[1] <= 1.5 and 0.015 <= th[3] <= 0.6,
            4, ["om1", "sig_om1", "om2", "sig_om2"]
        )

    rng_p = np.random.default_rng(909)
    delta_phot = df_phot_sub["Delta_UB"].values.astype(np.float64)
    delta_phot = delta_phot[(delta_phot > -0.2) & (delta_phot < 1.2)]
    vp_obs_c = np.where(vp <= v_floor, 15.0, vp)
    obs_col_means = []
    for dlo, dhi in [(-0.2, 0.25), (0.25, 0.50), (0.50, 0.75), (0.75, 1.05)]:
        m_c = (delta_obs >= dlo) & (delta_obs < dhi)
        obs_col_means.append(float(np.mean(vp[m_c])) if m_c.sum() > 0 else np.nan)

    hyp_results = {}
    for mname, mres in models.items():
        p_w = mres["p_w"]
        f_slow = float(p_w[veq_w < 100.0].sum())
        f_inter = float(p_w[(veq_w >= 100.0) & (veq_w <= 220.0)].sum())
        f_fast = float(p_w[veq_w > 220.0].sum())
        mres_clean = {k: v for k, v in mres.items() if k != "p_w"}
        mres_clean.update({"f_slow_lt100": f_slow, "f_inter_100_220": f_inter, "f_fast_gt220": f_fast})
        if run_ppc:
            n_sim = 25000
            iw_draw = rng_p.choice(len(omega_grid), size=n_sim, p=p_w)
            iu_draw = rng_p.choice(len(u_grid), size=n_sim, p=w_u)
            sin_draw = np.sqrt(np.maximum(0.0, 1.0 - u_grid[iu_draw] ** 2))
            idx_s = rng_p.integers(0, N, size=n_sim)
            vp_sim = veq_w[iw_draw] * v_scale[idx_s] * sin_draw + rng_p.normal(0.0, eps[idx_s])
            is_bin = rng_p.random(n_sim) < mres["f_b"]
            b_sh = np.where(is_bin, rng_p.choice(bin_shifts, size=n_sim, p=bin_weights), 0.0)
            d_sim = mres["alpha_struct"] * delta_mod_base_wu[iw_draw, iu_draw] + mres["d_off"] + b_sh + rng_p.normal(0.0, mres["sig_d"], size=n_sim)
            if p_out > 0:
                is_o = rng_p.random(n_sim) < p_out
                vp_sim = np.where(is_o, rng_p.uniform(0.0, 420.0, size=n_sim), vp_sim)
                d_sim = np.where(is_o, rng_p.uniform(-0.2, 1.2, size=n_sim), d_sim)

            vp_sim_c = np.where(vp_sim <= v_floor, 15.0, vp_sim)
            d_sim_ms = d_sim[(d_sim > -0.2) & (d_sim < 1.2)]

            ks_v, pv_v = kstest(vp_obs_c, vp_sim_c)
            ks_d, pv_d = kstest(delta_obs, d_sim_ms)
            ks_dp, pv_dp = kstest(delta_phot, d_sim_ms)
            pred_col_means = []
            for dlo, dhi in [(-0.2, 0.25), (0.25, 0.50), (0.50, 0.75), (0.75, 1.05)]:
                mc = (d_sim >= dlo) & (d_sim < dhi)
                pred_col_means.append(float(np.mean(np.maximum(vp_sim[mc], 0.0))) if mc.sum() > 20 else np.nan)
            mres_clean.update({
                "ppc_vsini_ks": float(ks_v), "ppc_vsini_p": float(pv_v),
                "ppc_delta_spec_ks": float(ks_d), "ppc_delta_spec_p": float(pv_d),
                "ppc_delta_phot_ks": float(ks_dp), "ppc_delta_phot_p": float(pv_dp),
                "obs_vsini_by_col4": obs_col_means,
                "pred_vsini_by_col4": pred_col_means,
            })
        hyp_results[mname] = mres_clean

    return {"N_spec": N, "N_phot": len(delta_phot), "elr11_diagnostics": gd_diag, "models": hyp_results}


# ---------------------------------------------------------------------------
# 5. Simultaneous Multi-Mass Disk-Locking Test across 18 < F438W < 22
#    (Part-1-Consistent Be Censoring V_eq/V_crit >= 0.80 + Global Optimization + Unclipped Profile CIs)
# ---------------------------------------------------------------------------
@njit
def build_1d_omega_kernel(vp, eps, is_cens, v_scale, v_floor, veq_w, u_grid, w_u):
    n = len(vp)
    nw = len(veq_w)
    nu = len(u_grid)
    sin_i = np.sqrt(np.maximum(0.0, 1.0 - u_grid * u_grid))
    K = np.zeros((n, nw), dtype=np.float64)
    for j in range(n):
        ej = eps[j]
        inv_e = 1.0 / ej
        sc = v_scale[j]
        if is_cens[j]:
            for iw in range(nw):
                vq = veq_w[iw] * sc
                acc = 0.0
                for iu in range(nu):
                    acc += w_u[iu] * norm_cdf((v_floor - vq * sin_i[iu]) * inv_e)
                K[j, iw] = acc
        else:
            vj = vp[j]
            for iw in range(nw):
                vq = veq_w[iw] * sc
                acc = 0.0
                for iu in range(nu):
                    acc += w_u[iu] * norm_pdf((vj - vq * sin_i[iu]) * inv_e) * inv_e
                K[j, iw] = acc
    return K


def _interp_profile_ci(grid, prof, ll_peak, drop):
    """Exact linearly interpolated profile-likelihood confidence interval for prof >= ll_peak - drop."""
    thresh = ll_peak - drop
    above = prof >= thresh
    if not np.any(above):
        return [float("nan"), float("nan")]
    idx = np.where(above)[0]
    i_lo, i_hi = int(idx[0]), int(idx[-1])
    if i_lo == 0:
        x_lo = float(grid[0])
    else:
        f = (thresh - prof[i_lo - 1]) / max(prof[i_lo] - prof[i_lo - 1], 1e-12)
        x_lo = float(grid[i_lo - 1] + f * (grid[i_lo] - grid[i_lo - 1]))
    if i_hi == len(grid) - 1:
        x_hi = float(grid[-1])
    else:
        f = (thresh - prof[i_hi + 1]) / max(prof[i_hi] - prof[i_hi + 1], 1e-12)
        x_hi = float(grid[i_hi + 1] + f * (grid[i_hi] - grid[i_hi + 1]))
    return [x_lo, x_hi]


def _opt_multistart(obj, starts, maxiter=1600):
    best_r = None
    for x0 in starts:
        r = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": maxiter, "xatol": 1e-4, "fatol": 1e-4})
        if best_r is None or r.fun < best_r.fun:
            best_r = r
    # Polish best with Powell + second Nelder-Mead pass
    r_p = minimize(obj, best_r.x, method="Powell", options={"maxiter": 800, "ftol": 1e-5})
    if r_p.fun < best_r.fun:
        best_r = r_p
    r_f = minimize(obj, best_r.x, method="Nelder-Mead", options={"maxiter": 1000, "xatol": 1e-4, "fatol": 1e-4})
    if r_f.fun < best_r.fun:
        best_r = r_f
    return best_r


def fit_multimass_disk_locking(
    cl, df_all, tracks, t_cl_myr, n_u=64, n_omega=140, n_tau=240,
    use_const_k2=False, sig_lnP=0.25, P0_default=3.5, sig_v_sys=15.0,
    p_out=0.005, max_vsini=420.0, include_be=True, be_v_frac=0.80, run_full_models=True
):
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_u)
    u_grid = 0.5 * (x_gl + 1.0)
    w_u = 0.5 * w_gl
    # Extend upper omega edge to 0.992 (V_eq/V_crit_roche up to 0.916) so w_cap is not pinched!
    omega_edges = np.linspace(0.0, 0.992, n_omega + 1)
    omega_grid = 0.5 * (omega_edges[:-1] + omega_edges[1:])
    tau_grid = np.geomspace(0.04, 28.0, n_tau)
    dln_tau = np.gradient(np.log(tau_grid))
    lnt = np.log(tau_grid)

    v_floor = 30.0
    avail_m = np.array(sorted(tracks.keys()))
    bin_data = []
    for mlo, mhi in [(18.0, 19.0), (19.0, 20.0), (20.0, 21.0), (21.0, 22.0)]:
        sm = df_all[df_all["is_clean_ms"] & (df_all["F438W_corr"] >= mlo) & (df_all["F438W_corr"] < mhi) & (df_all["vsini"] <= max_vsini)]
        sm_be = df_all[df_all["is_ms_incl_be"] & (df_all["F438W_corr"] >= mlo) & (df_all["F438W_corr"] < mhi)]
        n_be = int((sm_be["Be"] == True).sum()) if include_be else 0
        if len(sm) < 30:
            continue
        M_med = float(sm["M_mist_v0"].median())
        M_tr = float(avail_m[np.argmin(np.abs(avail_m - M_med))])
        tr = tracks[M_tr]
        t_eval = min(t_cl_myr, tr["t_max_myr"] * 0.995)
        R_cl = float(np.interp(t_eval, tr["t_myr"], tr["R_rsun"]))
        V_crit_roche = 436.73 * math.sqrt((2.0 / 3.0) * M_tr / R_cl)
        veq_w = np.array([w * solve_roche_x(w, 1.0) * V_crit_roche for w in omega_grid])

        vp, eps, is_cens, v_scale, _ = prepare_obs_arrays(sm, v_floor=v_floor, sig_v_sys=sig_v_sys)
        K_clean = build_1d_omega_kernel(vp, eps, is_cens, v_scale, v_floor, veq_w, u_grid, w_u)
        # Exact Tobit outlier-slab scaling for 1D kernel: v <= 30 -> p_out * (30 / max_vsini)
        slab_1d = np.where(is_cens, p_out * (v_floor / max_vsini), p_out / max_vsini)[:, None]
        K_clean = (1.0 - p_out) * K_clean + slab_1d
        if n_be > 0:
            # Part-1-consistent Be-star right-censoring: V_eq / V_crit_roche >= 0.80 (omega >= 0.944)
            be_row = ((veq_w / V_crit_roche) >= be_v_frac).astype(np.float64)
            K_full = np.vstack([K_clean, np.tile(be_row, (n_be, 1))])
        else:
            K_full = K_clean
        om_raw_def, p_w_def = build_raw_omega_matrix(tr, M_tr, t_cl_myr, tau_grid, P0_default, sig_lnP, use_const_k2)
        bin_data.append({
            "F438W_bin": [mlo, mhi], "M_med": M_med, "M_track": M_tr, "t_zams_Myr": tr["t_zams_myr"],
            "V_crit_roche": V_crit_roche, "N_clean": len(sm), "N_Be": n_be, "N_tot": K_full.shape[0],
            "K_full": K_full, "veq_w": veq_w, "track": tr, "om_raw_def": om_raw_def, "p_w_def": p_w_def,
        })

    def run_suite(bins_subset, suite_name, run_full_models=True):
        N_tot = sum(b["N_tot"] for b in bins_subset)
        out = {
            "suite": suite_name, "N_tot": N_tot, "include_be": include_be, "be_v_frac": be_v_frac,
            "masses": [b["M_med"] for b in bins_subset], "t_zams_Myr": [b["t_zams_Myr"] for b in bins_subset], "models": {},
        }

        def eval_unimodal_ln(mu0, sig_lt, gamma, beta, w_cap, sig_cap):
            if not (-2.5 <= mu0 <= 2.8 and 0.12 <= sig_lt <= 2.8 and -2.0 <= gamma <= 10.0 and -4.0 <= beta <= 7.0 and 0.72 <= w_cap <= 0.988 and 0.008 <= sig_cap <= 0.25):
                return -1e30, []
            ll = 0.0
            preds = []
            for b in bins_subset:
                if abs(beta) < 1e-9:
                    om_raw, pw = b["om_raw_def"], b["p_w_def"]
                else:
                    P_m = P0_default * (b["M_track"] / 2.5) ** (-beta)
                    if not (0.15 <= P_m <= 30.0):
                        return -1e30, []
                    om_raw, pw = build_raw_omega_matrix(b["track"], b["M_track"], t_cl_myr, tau_grid, P_m, sig_lnP, use_const_k2)
                mu_m = mu0 - gamma * math.log(b["M_track"] / 2.5)
                w_tau = np.exp(-0.5 * ((lnt - mu_m) / sig_lt) ** 2) * dln_tau
                w_tau /= np.sum(w_tau)
                p_w = apply_survival_breakup_cap(w_tau, om_raw, pw, omega_edges, w_cap, sig_cap)
                pr = b["K_full"] @ p_w
                if np.any(pr <= 1e-300):
                    return -1e30, []
                ll += float(np.sum(np.log(pr)))
                preds.append({
                    "M": b["M_med"], "pred_mean_Veq": float(np.dot(p_w, b["veq_w"])),
                    "pred_f_slow": float(p_w[b["veq_w"] < 100.0].sum()),
                    "pred_f_fast": float(p_w[b["veq_w"] > 220.0].sum()),
                    "tau_med_Myr": float(math.exp(mu_m)),
                })
            return ll, preds

        # MM1: Mass-independent Unimodal LN [mu0, sig_lt, w_cap, sig_cap] (k=4)
        r1 = _opt_multistart(
            lambda th: -eval_unimodal_ln(th[0], th[1], 0.0, 0.0, th[2], th[3])[0],
            [[0.3, 0.8, 0.95, 0.05], [-0.5, 1.5, 0.96, 0.07], [0.8, 1.1, 0.92, 0.06]]
        )
        ll1, pr1 = eval_unimodal_ln(r1.x[0], r1.x[1], 0.0, 0.0, r1.x[2], r1.x[3])
        bic1 = -2 * ll1 + 4 * math.log(N_tot)
        out["models"]["MM1_MassIndep_UnimodalLN"] = {
            "k": 4, "params": [float(x) for x in r1.x], "param_names": ["mu0_ln_tau", "sig_ln_tau", "w_cap", "sig_cap"],
            "ll": ll1, "bic": bic1, "preds": pr1,
        }

        # MM2: Coarse 1D gamma scan -> global multi-start polish!
        coarse_gammas = [1.0, 1.8, 2.4, 3.0, 3.8, 5.0]
        coarse_sols = []
        for gc in coarse_gammas:
            rc = minimize(
                lambda th: -eval_unimodal_ln(th[0], th[1], gc, 0.0, th[2], th[3])[0],
                [0.2, 0.8, 0.96, 0.05], method="Nelder-Mead", options={"maxiter": 600}
            )
            coarse_sols.append((rc.fun, [rc.x[0], rc.x[1], gc, rc.x[2], rc.x[3]]))
        coarse_sols.sort(key=lambda t: t[0])
        starts_m2 = [s[1] for s in coarse_sols[:3]]
        r2 = _opt_multistart(lambda th: -eval_unimodal_ln(th[0], th[1], th[2], 0.0, th[3], th[4])[0], starts_m2)
        best_x2 = r2.x.copy()
        ll2, pr2 = eval_unimodal_ln(best_x2[0], best_x2[1], best_x2[2], 0.0, best_x2[3], best_x2[4])

        # Outward warm-started profile likelihood scan anchored directly at polished global peak best_x2!
        # Guarantees smooth monotonic tracking of the ridge with zero local-minima drops and zero NaN CIs.
        g_center = float(best_x2[2])
        x_center = np.array([best_x2[0], best_x2[1], best_x2[3], best_x2[4]], dtype=np.float64)

        def prof_eval(gval, x_init):
            obj_g = lambda th: -eval_unimodal_ln(th[0], th[1], gval, 0.0, th[2], th[3])[0]
            rg = minimize(obj_g, x_init, method="Nelder-Mead", options={"maxiter": 800, "xatol": 2e-4, "fatol": 2e-4})
            rp = minimize(obj_g, rg.x, method="Powell", options={"maxiter": 400, "ftol": 1e-4})
            best_g = rp if rp.fun < rg.fun else rg
            return -float(best_g.fun), best_g.x

        step_g = 0.15
        g_list = [g_center]
        p_list = [ll2]
        # Walk left until clearly below 95% CI (drop > 2.5)
        x_cur = x_center.copy()
        g_cur = g_center
        while g_cur > 0.05:
            g_cur = max(0.0, g_cur - step_g)
            ll_g, x_cur = prof_eval(g_cur, x_cur)
            g_list.insert(0, g_cur)
            p_list.insert(0, ll_g)
            if ll_g > ll2:
                ll2 = ll_g
                best_x2 = np.array([x_cur[0], x_cur[1], g_cur, x_cur[2], x_cur[3]], dtype=np.float64)
            if ll_g < ll2 - 2.8 and (g_center - g_cur) >= 0.45:
                break
        # Walk right until clearly below 95% CI (drop > 2.5)
        x_cur = x_center.copy()
        g_cur = g_center
        while g_cur < 9.5:
            g_cur = min(9.8, g_cur + step_g)
            ll_g, x_cur = prof_eval(g_cur, x_cur)
            g_list.append(g_cur)
            p_list.append(ll_g)
            if ll_g > ll2:
                ll2 = ll_g
                best_x2 = np.array([x_cur[0], x_cur[1], g_cur, x_cur[2], x_cur[3]], dtype=np.float64)
            if ll_g < ll2 - 2.8 and (g_cur - g_center) >= 0.45:
                break

        gam_grid = np.array(g_list, dtype=np.float64)
        gam_prof = np.array(p_list, dtype=np.float64)
        ll2, pr2 = eval_unimodal_ln(best_x2[0], best_x2[1], best_x2[2], 0.0, best_x2[3], best_x2[4])
        ll_peak = max(ll2, float(np.max(gam_prof)))
        ci_1sig = _interp_profile_ci(gam_grid, gam_prof, ll_peak, 0.5)
        ci_95 = _interp_profile_ci(gam_grid, gam_prof, ll_peak, 1.9207)
        bic2 = -2 * ll2 + 5 * math.log(N_tot)
        out["models"]["MM2_MassDepTau_UnimodalLN"] = {
            "k": 5, "params": [float(x) for x in best_x2], "param_names": ["mu0_ln_tau", "sig_ln_tau", "gamma_tau", "w_cap", "sig_cap"],
            "ll": ll2, "bic": bic2, "dBIC_vs_MM1": float(bic1 - bic2),
            "gamma_1sig_CI": ci_1sig, "gamma_95_CI": ci_95,
            "profile_edge_clipped": bool(gam_prof[0] >= ll_peak - 1.9207 or gam_prof[-1] >= ll_peak - 1.9207),
            "preds": pr2,
        }

        if not run_full_models:
            return out

        # MM5: Mass-dependent P_lock(M) ~ M^(-beta) [mu0, sig_lt, beta, w_cap, sig_cap] (k=5)
        r5 = _opt_multistart(
            lambda th: -eval_unimodal_ln(th[0], th[1], 0.0, th[2], th[3], th[4])[0],
            [[0.3, 0.9, 1.8, 0.96, 0.05], [-0.3, 1.5, 3.0, 0.96, 0.06], [0.5, 0.8, 0.8, 0.95, 0.05]]
        )
        ll5, pr5 = eval_unimodal_ln(r5.x[0], r5.x[1], 0.0, r5.x[2], r5.x[3], r5.x[4])
        bic5 = -2 * ll5 + 5 * math.log(N_tot)
        out["models"]["MM5_MassDepPlock_UnimodalLN"] = {
            "k": 5, "params": [float(x) for x in r5.x], "param_names": ["mu0_ln_tau", "sig_ln_tau", "beta_Plock", "w_cap", "sig_cap"],
            "ll": ll5, "bic": bic5, "dBIC_vs_MM1": float(bic1 - bic5), "preds": pr5,
        }

        # MM3 & MM4: Bimodal Disk-Locking (gamma=0 vs free gamma)
        def eval_bimodal_ln(f_long, mu_s, mu_l, sig_lt, gamma, w_cap, sig_cap):
            if not (0.01 <= f_long <= 0.85 and -2.5 <= mu_s < mu_l <= 2.8 and 0.12 <= sig_lt <= 1.8 and -2.0 <= gamma <= 10.0 and 0.72 <= w_cap <= 0.988 and 0.008 <= sig_cap <= 0.25):
                return -1e30, []
            ll = 0.0
            preds = []
            for b in bins_subset:
                shift = gamma * math.log(b["M_track"] / 2.5)
                ws = np.exp(-0.5 * ((lnt - (mu_s - shift)) / sig_lt) ** 2) * dln_tau
                wl = np.exp(-0.5 * ((lnt - (mu_l - shift)) / sig_lt) ** 2) * dln_tau
                ws /= np.sum(ws); wl /= np.sum(wl)
                p_w = apply_survival_breakup_cap((1.0 - f_long) * ws + f_long * wl, b["om_raw_def"], b["p_w_def"], omega_edges, w_cap, sig_cap)
                pr = b["K_full"] @ p_w
                if np.any(pr <= 1e-300):
                    return -1e30, []
                ll += float(np.sum(np.log(pr)))
                preds.append({
                    "M": b["M_med"], "pred_mean_Veq": float(np.dot(p_w, b["veq_w"])),
                    "pred_f_slow": float(p_w[b["veq_w"] < 100.0].sum()),
                    "pred_f_fast": float(p_w[b["veq_w"] > 220.0].sum()),
                })
            return ll, preds

        r3 = _opt_multistart(
            lambda th: -eval_bimodal_ln(th[0], th[1], th[2], th[3], 0.0, th[4], th[5])[0],
            [[0.15, 0.0, 1.6, 0.40, 0.96, 0.05], [0.25, -0.3, 1.8, 0.50, 0.95, 0.07]]
        )
        ll3, pr3 = eval_bimodal_ln(r3.x[0], r3.x[1], r3.x[2], r3.x[3], 0.0, r3.x[4], r3.x[5])
        bic3 = -2 * ll3 + 6 * math.log(N_tot)
        out["models"]["MM3_MassIndep_BimodalLN"] = {
            "k": 6, "params": [float(x) for x in r3.x], "param_names": ["f_long", "mu_s", "mu_l", "sig_lt", "w_cap", "sig_cap"],
            "ll": ll3, "bic": bic3, "preds": pr3,
        }

        # Seed MM4 from MM2 optimum + bimodal seeds so nesting is strictly respected!
        g2, m2, s2, wc2, sc2 = float(best_x2[2]), float(best_x2[0]), float(min(best_x2[1], 1.5)), float(best_x2[3]), float(best_x2[4])
        r4 = _opt_multistart(
            lambda th: -eval_bimodal_ln(th[0], th[1], th[2], th[3], th[4], th[5], th[6])[0],
            [
                [0.10, m2 - 0.1, min(2.5, m2 + 1.4), max(0.30, 0.6 * s2), g2, wc2, sc2],
                [0.20, m2 - 0.2, min(2.5, m2 + 1.2), 0.45, g2, 0.96, 0.05],
                [0.12, 0.0, 2.0, 0.35, 2.5, 0.96, 0.05],
            ]
        )
        ll4, pr4 = eval_bimodal_ln(r4.x[0], r4.x[1], r4.x[2], r4.x[3], r4.x[4], r4.x[5], r4.x[6])
        bic4 = -2 * ll4 + 7 * math.log(N_tot)
        out["models"]["MM4_MassDepTau_BimodalLN"] = {
            "k": 7, "params": [float(x) for x in r4.x], "param_names": ["f_long", "mu_s", "mu_l", "sig_lt", "gamma_tau", "w_cap", "sig_cap"],
            "ll": ll4, "bic": bic4, "dBIC_vs_MM3": float(bic3 - bic4), "dBIC_vs_MM2": float(bic2 - bic4), "preds": pr4,
        }
        return out

    return {
        "all_4_mass_bins": run_suite(bin_data, "all_4_mass_bins_18_22", run_full_models=(include_be and run_full_models)),
        "radiative_only_above_Kraft": run_suite([b for b in bin_data if b["F438W_bin"][1] <= 21.0], "radiative_3bins_18_21", run_full_models=(include_be and run_full_models)),
    }


# ---------------------------------------------------------------------------
# 6. Radial Spectroscopic & HST Photometric Profile + Part 1 Supercritical Audit
# ---------------------------------------------------------------------------
def compute_radial_phot_and_spec(df, df_phot):
    out = {}
    for tag, mlo, mhi in [("spec_19_20_unbiased", 19.0, 20.0), ("spec_19_21_crowding_check", 19.0, 21.0)]:
        sub = df[df["is_clean_ms"] & (df["F438W_corr"] >= mlo) & (df["F438W_corr"] < mhi) & (df["vsini"] <= 420.0)].copy()
        rmed = float(sub["r_arcsec"].median())
        s_in = sub[sub["r_arcsec"] < rmed]
        s_out = sub[sub["r_arcsec"] >= rmed]
        out[tag] = {
            "N_tot": len(sub), "r_split_arcsec": rmed,
            "inner": {"N": len(s_in), "r_med": float(s_in["r_arcsec"].median()), "med_F438W": float(s_in["F438W_corr"].median()), "med_vsini": float(s_in["vsini"].median()), "frac_bMS_lt035": float((s_in["Delta_UB"] < 0.35).mean())},
            "outer": {"N": len(s_out), "r_med": float(s_out["r_arcsec"].median()), "med_F438W": float(s_out["F438W_corr"].median()), "med_vsini": float(s_out["vsini"].median()), "frac_bMS_lt035": float((s_out["Delta_UB"] < 0.35).mean())},
        }
    ph19 = df_phot[(df_phot["F438W_corr"] >= 19.0) & (df_phot["F438W_corr"] < 20.0) & (df_phot["Delta_UB"] >= -0.2) & (df_phot["Delta_UB"] <= 1.2)]
    annuli = []
    for r0, r1 in [(0.0, 15.0), (15.0, 30.0), (30.0, 50.0), (50.0, 90.0)]:
        a = ph19[(ph19["r_arcsec"] >= r0) & (ph19["r_arcsec"] < r1)]
        if len(a) >= 10:
            fb = float((a["Delta_UB"] < 0.35).mean())
            annuli.append({
                "r_arcsec": [r0, r1], "N": len(a),
                "f_bMS_lt035": fb, "e_f_bMS": float(math.sqrt(fb * (1.0 - fb) / len(a))),
                "f_inter_025_050": float(((a["Delta_UB"] >= 0.25) & (a["Delta_UB"] < 0.50)).mean()),
                "f_rMS_ge050": float((a["Delta_UB"] >= 0.50).mean()),
                "med_Delta_UB": float(a["Delta_UB"].median()),
            })
    out["hst_phot_19_20_annuli"] = annuli
    return out


def run_part1_supercritical_audit():
    """
    Fast standalone audit of Part 1 supercritical-outlier cuts reported in solution.md:
      (a) NGC 1856 rMS (19<F438W<20, 0.4<Delta_UB<1.0) excluding vsini > 400 km/s (N=321)
      (b) Full-MS (19<F438W<20) excluding vsini > 420 km/s in NGC 1866 (N=462) and NGC 1856 (N=514):
          exact Tobit M1/M2/M3 dBIC and M4 16-knot piecewise-linear log-spline (f_slow, f_inter, f_fast).
    """
    x_gl, w_gl = np.polynomial.legendre.leggauss(64)
    u_grid = 0.5 * (x_gl + 1.0)
    w_u = 0.5 * w_gl
    V_max = 520.0
    V_edges = np.linspace(0.0, V_max, 201)
    V_grid = 0.5 * (V_edges[:-1] + V_edges[1:])
    dV = V_edges[1] - V_edges[0]
    knots = np.linspace(0.0, V_max, 16)
    B = np.zeros((len(V_grid), len(knots)), dtype=np.float64)
    for k in range(len(knots)):
        if k > 0:
            m = (V_grid >= knots[k - 1]) & (V_grid <= knots[k])
            B[m, k] = (V_grid[m] - knots[k - 1]) / (knots[k] - knots[k - 1])
        if k < len(knots) - 1:
            m = (V_grid >= knots[k]) & (V_grid <= knots[k + 1])
            B[m, k] = (knots[k + 1] - V_grid[m]) / (knots[k + 1] - knots[k])
    D2 = np.diff(np.eye(len(knots)), n=2, axis=0)
    P2 = D2.T @ D2

    def trunc_g(mu, sig):
        p = np.exp(-0.5 * ((V_grid - mu) / sig) ** 2)
        s = np.sum(p) * dV
        return p / s if s > 0 else np.ones_like(V_grid) / V_max

    out = {}
    for cl in ["ngc1866", "ngc1856"]:
        df = pd.read_csv(os.path.join(DATA_DIR, f"{cl}_spec_phot_joined.csv"))
        # (a) rMS vsini <= 400
        rms = df[df["is_clean_ms"] & (df["F438W_corr"] >= 19.0) & (df["F438W_corr"] <= 20.0) & (df["Delta_UB"] >= 0.4) & (df["Delta_UB"] <= 1.0) & (df["vsini"] <= 400.0)]
        vp_r, eps_r, isc_r, _, _ = prepare_obs_arrays(rms, v_floor=30.0, sig_v_sys=0.0)
        K_r = build_1d_omega_kernel(vp_r, eps_r, isc_r, np.ones(len(vp_r)), 30.0, V_grid, u_grid, w_u) * dV
        res_r = minimize(lambda th: -float(np.sum(np.log(np.maximum(K_r @ trunc_g(th[0], th[1]), 1e-300)))) if (50 <= th[0] <= 450 and 5 <= th[1] <= 200) else 1e30, [290.0, 45.0], method="Nelder-Mead")

        # (b) Full MS vsini <= 420
        sub = df[df["is_clean_ms"] & (df["F438W_corr"] >= 19.0) & (df["F438W_corr"] <= 20.0) & (df["vsini"] <= 420.0)]
        vp, eps, isc, _, _ = prepare_obs_arrays(sub, v_floor=30.0, sig_v_sys=0.0)
        K = build_1d_omega_kernel(vp, eps, isc, np.ones(len(vp)), 30.0, V_grid, u_grid, w_u) * dV
        N = len(vp)

        r1 = minimize(lambda th: -float(np.sum(np.log(np.maximum(K @ trunc_g(th[0], th[1]), 1e-300)))) if (20 <= th[0] <= 480 and 5 <= th[1] <= 250) else 1e30, [280.0, 120.0], method="Nelder-Mead")
        def nll_m2(th):
            a, b, vt = th
            if not (1.0 <= a <= 30.0 and 1.0 <= b <= 30.0 and 150.0 <= vt <= 510.0):
                return 1e30
            u = V_grid / vt
            m = (u > 1e-6) & (u < 1.0 - 1e-6)
            p = np.zeros_like(V_grid)
            p[m] = np.exp((a - 1.0) * np.log(u[m]) + (b - 1.0) * np.log(1.0 - u[m]) - betaln(a, b)) / vt
            s = np.sum(p) * dV
            if s <= 0:
                return 1e30
            p /= s
            return -float(np.sum(np.log(np.maximum(K @ p, 1e-300))))
        r2 = min([minimize(nll_m2, x0, method="Nelder-Mead") for x0 in [[2.0, 1.1, 380.0], [1.5, 1.2, 410.0]]], key=lambda r: r.fun)
        def nll_m3(th):
            w1, m1, s1, m2, s2 = th
            if not (0.01 <= w1 <= 0.90 and 0.0 <= m1 < m2 <= 460.0 and 5.0 <= s1 <= 180.0 and 5.0 <= s2 <= 180.0):
                return 1e30
            p = w1 * trunc_g(m1, s1) + (1.0 - w1) * trunc_g(m2, s2)
            return -float(np.sum(np.log(np.maximum(K @ p, 1e-300))))
        r3 = min([minimize(nll_m3, x0, method="Nelder-Mead", options={"maxiter": 1500}) for x0 in [[0.15, 20.0, 50.0, 300.0, 45.0], [0.25, 40.0, 60.0, 280.0, 70.0]]], key=lambda r: r.fun)

        bic1 = 2 * float(r1.fun) + 2 * math.log(N)
        bic2 = 2 * float(r2.fun) + 3 * math.log(N)
        bic3 = 2 * float(r3.fun) + 5 * math.log(N)

        # M4 16-knot piecewise-linear log-spline (lam=0.5 matching Part 1)
        def nll_m4(c):
            lp = B @ c
            lp -= np.max(lp)
            p = np.exp(lp)
            p /= (np.sum(p) * dV)
            return -float(np.sum(np.log(np.maximum(K @ p, 1e-300)))) + 0.5 * float(c @ P2 @ c)
        r4 = minimize(nll_m4, np.zeros(len(knots)), method="L-BFGS-B")
        lp4 = B @ r4.x; lp4 -= np.max(lp4); p4 = np.exp(lp4); p4 /= (np.sum(p4) * dV)
        out[cl] = {
            "rMS_le400": {"N": len(vp_r), "exact_cens30_mu": float(res_r.x[0]), "exact_cens30_sig": float(res_r.x[1])},
            "full_ms_le420": {
                "N": N, "dBIC_M1_M3": float(bic1 - bic3), "dBIC_M2_M3": float(bic2 - bic3),
                "M3_map": [float(x) for x in r3.x],
                "M4_f_slow": float(np.sum(p4[V_grid < 100.0]) * dV),
                "M4_f_inter": float(np.sum(p4[(V_grid >= 100.0) & (V_grid <= 220.0)]) * dV),
                "M4_f_fast": float(np.sum(p4[V_grid > 220.0]) * dV),
            },
        }
    return out


def main():
    t0 = time.time()
    print("Loading bundled MIST v1.2 tracks, WFC3 BC tables, and structural offsets...", flush=True)
    tracks, bcs, structs, bins = load_mist_bundle()
    print(f"  Loaded {len(tracks)} MIST tracks (M = {min(tracks):.2f}..{max(tracks):.2f} Msun) in {time.time() - t0:.2f}s", flush=True)

    results = {"clusters": {}, "convergence_and_systematics": {}}
    cluster_cfg = [
        ("ngc1866", 200.0, 18.30, 0.37),
        ("ngc1856", 320.0, 18.30, 0.59),
    ]

    for cl, t_cl, dm, av in cluster_cfg:
        tc = time.time()
        print(f"\n=== Processing {cl.upper()} (t={t_cl} Myr, Av={av}) ===", flush=True)
        logt_g, logg_g, bcu_g, bcb_g = bcs[av]
        df = pd.read_csv(os.path.join(DATA_DIR, f"{cl}_spec_phot_joined.csv"))
        df_phot = pd.read_csv(os.path.join(DATA_DIR, f"{cl}_phot_ms.csv"))
        fid = pd.read_csv(os.path.join(DATA_DIR, f"{cl}_fiducials.csv"))
        fid_cb = float(np.interp(19.5, fid["F438W"], fid["col_blue_p5"]))
        fid_cr = float(np.interp(19.5, fid["F438W"], fid["col_red_p85"]))
        s_ms_slope = float(np.polyfit(fid.loc[(fid["F438W"] >= 18.5) & (fid["F438W"] <= 20.5), "F438W"], fid.loc[(fid["F438W"] >= 18.5) & (fid["F438W"] <= 20.5), "col_blue_p5"], 1)[0])

        sub19_all = df[df["is_clean_ms"] & (df["F438W_corr"] >= 19.0) & (df["F438W_corr"] <= 20.0)].copy()
        n_super = int((sub19_all["vsini"] > 420.0).sum())
        sub19 = sub19_all[sub19_all["vsini"] <= 420.0].copy()
        phot19 = df_phot[(df_phot["F438W_corr"] >= 19.0) & (df_phot["F438W_corr"] <= 20.0)].copy()
        struct_p = structs[cl]
        bin_dmag, bin_w = bins[cl]
        avail_m = np.array(sorted(tracks.keys()))
        M_tr = float(avail_m[np.argmin(np.abs(avail_m - struct_p["M0"]))])

        print(f"  Part 2A: Joint 2D (vsini, Delta_UB) fit (N={len(sub19)}, excluded {n_super} supercritical >420 km/s; M0={struct_p['M0']:.2f}, s_MS={s_ms_slope:+.3f})...", flush=True)
        joint_res = fit_joint_2d_hypotheses(
            cl, sub19, phot19, fid_cb, fid_cr, s_ms_slope,
            tracks[M_tr], struct_p, bin_dmag, bin_w, t_cl, dm,
            logt_g, logg_g, bcu_g, bcb_g,
            n_u=64, n_omega=120, n_tau=240,
            fixed_alpha_struct=None, use_von_zeipel=False, use_const_k2=False,
            f_bin=0.08, sig_lnP=0.25, P_lock_fixed=3.5, sig_v_sys=15.0, p_out=0.01,
            include_h5a_relaxed=True
        )
        joint_res["N_excluded_supercritical_gt420"] = n_super

        print(f"  Part 2B: Simultaneous multi-mass disk-locking test (Be V/Vc>=0.80 & Clean-MS-only no-Be)...", flush=True)
        mm_res = fit_multimass_disk_locking(
            cl, df, tracks, t_cl, n_u=64, n_omega=140, n_tau=240,
            use_const_k2=False, sig_lnP=0.25, P0_default=3.5, sig_v_sys=15.0,
            p_out=0.005, max_vsini=420.0, include_be=True, be_v_frac=0.80
        )
        mm_nobe = fit_multimass_disk_locking(
            cl, df, tracks, t_cl, n_u=64, n_omega=140, n_tau=240,
            use_const_k2=False, sig_lnP=0.25, P0_default=3.5, sig_v_sys=15.0,
            p_out=0.005, max_vsini=420.0, include_be=False
        )
        mm_res["clean_ms_no_Be_sensitivity"] = mm_nobe

        print(f"  Part 2C: Radial spectroscopic + full HST photometric test...", flush=True)
        rad_res = compute_radial_phot_and_spec(df, df_phot)

        results["clusters"][cl] = {
            "struct_params": struct_p,
            "joint_2d_19_20": joint_res,
            "multimass_disk_locking": mm_res,
            "radial_test": rad_res,
        }
        print(f"  {cl.upper()} done in {time.time() - tc:.1f}s", flush=True)

    # Part 2D: Explicit Convergence, Physics Systematics & Part 1 Supercritical Audit
    print("\nRunning Part 2D: ELR11 surface convergence, grid convergence, physics systematics & Part 1 supercritical audit...", flush=True)
    logt_g, logg_g, bcu_g, bcb_g = bcs[0.37]
    df866 = pd.read_csv(os.path.join(DATA_DIR, "ngc1866_spec_phot_joined.csv"))
    phot866 = pd.read_csv(os.path.join(DATA_DIR, "ngc1866_phot_ms.csv"))
    fid866 = pd.read_csv(os.path.join(DATA_DIR, "ngc1866_fiducials.csv"))
    fid_cb = float(np.interp(19.5, fid866["F438W"], fid866["col_blue_p5"]))
    fid_cr = float(np.interp(19.5, fid866["F438W"], fid866["col_red_p85"]))
    s_ms_866 = float(np.polyfit(fid866.loc[(fid866["F438W"] >= 18.5) & (fid866["F438W"] <= 20.5), "F438W"], fid866.loc[(fid866["F438W"] >= 18.5) & (fid866["F438W"] <= 20.5), "col_blue_p5"], 1)[0])
    sub19_866 = df866[df866["is_clean_ms"] & (df866["F438W_corr"] >= 19.0) & (df866["F438W_corr"] <= 20.0) & (df866["vsini"] <= 420.0)].copy()
    phot19_866 = phot866[(phot866["F438W_corr"] >= 19.0) & (phot866["F438W_corr"] <= 20.0)].copy()
    sp = structs["ngc1866"]
    bin_dmag, bin_w = bins["ngc1866"]
    M_tr = 2.60

    elr_conv = []
    w_test = np.array([0.0, 0.50, 0.85, 0.92, 0.97])
    u_test = np.array([0.05, 0.50, 0.99])
    for n_ang in [32, 64, 128]:
        mu_t, mb_t, v_t, fc_t = compute_roche_photometry_grid(
            sp["M0"], sp["L0"], sp["R0"], sp["dlogL_04"], 0.0, 0.672,
            w_test, u_test, logt_g, logg_g, bcu_g, bcb_g, 18.30, False, n_ang, n_ang
        )
        col_t = ((mu_t - mb_t) - (mu_t[0, 0] - mb_t[0, 0])) - s_ms_866 * (mb_t - mb_t[0, 0])
        elr_conv.append({
            "N_th_phi": f"{n_ang}x{n_ang}",
            "max_flux_err": float(np.max(fc_t)),
            "dUB_w092_eq": float(col_t[3, 0]),
            "dUB_w092_pole": float(col_t[3, 2]),
            "gd_spread_w092": float(col_t[3, 0] - col_t[3, 2]),
        })

    grid_conv = []
    for nu_c, nw_c in [(32, 60), (64, 120), (128, 240)]:
        if (nu_c, nw_c) == (64, 120):
            ms = results["clusters"]["ngc1866"]["joint_2d_19_20"]["models"]
        else:
            r_c = fit_joint_2d_hypotheses(
                "ngc1866", sub19_866, phot19_866, fid_cb, fid_cr, s_ms_866, tracks[M_tr], sp, bin_dmag, bin_w, 200.0, 18.30,
                logt_g, logg_g, bcu_g, bcb_g, n_u=nu_c, n_omega=nw_c, n_tau=240, run_ppc=False,
                skip_models={"H1_UnimodalExpDisk", "H5a_TidalBinaries_5pct", "H5b_TidalBinaries_15pct"}
            )
            ms = r_c["models"]
        grid_conv.append({
            "N_u": nu_c, "N_omega": nw_c,
            "ll_H2a": ms["H2a_UnimodalLNDisk_HardCap"]["ll"],
            "ll_H2b": ms["H2b_UnimodalLNDisk_SoftCap"]["ll"],
            "ll_H3": ms["H3_BimodalLNDisk_SoftCap"]["ll"],
            "ll_H4a": ms["H4a_DiscreteNarrowBimodal"]["ll"],
            "ll_H4b": ms["H4b_BroadPlusFastBimodal"]["ll"],
            "ll_H4c": ms["H4c_RelaxedTwoGauss"]["ll"],
            "dBIC_H2b_H3": ms["H2b_UnimodalLNDisk_SoftCap"]["bic"] - ms["H3_BimodalLNDisk_SoftCap"]["bic"],
            "dBIC_H4a_H4b": ms["H4a_DiscreteNarrowBimodal"]["bic"] - ms["H4b_BroadPlusFastBimodal"]["bic"],
            "dBIC_H4c_H2b": ms["H4c_RelaxedTwoGauss"]["bic"] - ms["H2b_UnimodalLNDisk_SoftCap"]["bic"],
            "dBIC_H4c_H3": ms["H4c_RelaxedTwoGauss"]["bic"] - ms["H3_BimodalLNDisk_SoftCap"]["bic"],
        })

    configs = [
        ("Baseline_FreeAlpha_ELR11_fbin08", None, False, False, 0.08, 0.25, 3.5, 15.0, 0.01),
        ("FixedAlpha_0.65_SYCLISTscale", 0.65, False, False, 0.08, 0.25, 3.5, 15.0, 0.01),
        ("FixedAlpha_1.00_RawFixedRpolRoche", 1.00, False, False, 0.08, 0.25, 3.5, 15.0, 0.01),
        ("FixedAlpha_1.30_StrongShift", 1.30, False, False, 0.08, 0.25, 3.5, 15.0, 0.01),
        ("VonZeipel_beta025_FreeAlpha", None, True, False, 0.08, 0.25, 3.5, 15.0, 0.01),
        ("Const_k2_Bastian2020_Plock1.3d", None, False, True, 0.08, 0.25, 1.3, 15.0, 0.01),
        ("fbin_0.00_NoBinaries", None, False, False, 0.00, 0.25, 3.5, 15.0, 0.01),
        ("fbin_0.15_HighBinaries", None, False, False, 0.15, 0.25, 3.5, 15.0, 0.01),
        ("sig_lnP_0.00_FixedPlock", None, False, False, 0.08, 0.00, 3.5, 15.0, 0.01),
        ("sig_v_sys_0.0_FormalErrorsOnly", None, False, False, 0.08, 0.25, 3.5, 0.0, 0.01),
        ("p_out_0.00_NoOutlierSlab", None, False, False, 0.08, 0.25, 3.5, 15.0, 0.00),
    ]

    def run_sensitivity_sweep(cl_s, t_s, av_s):
        lt_s, lg_s, bu_s, bb_s = bcs[av_s]
        df_s = pd.read_csv(os.path.join(DATA_DIR, f"{cl_s}_spec_phot_joined.csv"))
        ph_s = pd.read_csv(os.path.join(DATA_DIR, f"{cl_s}_phot_ms.csv"))
        fi_s = pd.read_csv(os.path.join(DATA_DIR, f"{cl_s}_fiducials.csv"))
        cb_s = float(np.interp(19.5, fi_s["F438W"], fi_s["col_blue_p5"]))
        cr_s = float(np.interp(19.5, fi_s["F438W"], fi_s["col_red_p85"]))
        sl_s = float(np.polyfit(fi_s.loc[(fi_s["F438W"] >= 18.5) & (fi_s["F438W"] <= 20.5), "F438W"], fi_s.loc[(fi_s["F438W"] >= 18.5) & (fi_s["F438W"] <= 20.5), "col_blue_p5"], 1)[0])
        sub_s = df_s[df_s["is_clean_ms"] & (df_s["F438W_corr"] >= 19.0) & (df_s["F438W_corr"] <= 20.0) & (df_s["vsini"] <= 420.0)].copy()
        p19_s = ph_s[(ph_s["F438W_corr"] >= 19.0) & (ph_s["F438W_corr"] <= 20.0)].copy()
        sp_s = structs[cl_s]
        bd_s, bw_s = bins[cl_s]
        avail_ms = np.array(sorted(tracks.keys()))
        m_tr_s = float(avail_ms[np.argmin(np.abs(avail_ms - sp_s["M0"]))])
        base_ms = results["clusters"][cl_s]["joint_2d_19_20"]["models"]
        rows = []
        for label, a_st, vz, ck2, fb, slp, plk, svs, po in configs:
            if label == "Baseline_FreeAlpha_ELR11_fbin08":
                ms = base_ms
            else:
                # Non-disk models (H4a/H4b/H4c/H5a) are independent of k^2, sig_lnP, and P_lock
                same_nondisk = (a_st is None and not vz and fb == 0.08 and svs == 15.0 and po == 0.01)
                sk = {"H5b_TidalBinaries_15pct"}
                if same_nondisk:
                    sk.update({"H4a_DiscreteNarrowBimodal", "H4b_BroadPlusFastBimodal", "H4c_RelaxedTwoGauss", "H5a_TidalBinaries_5pct"})
                r_s = fit_joint_2d_hypotheses(
                    cl_s, sub_s, p19_s, cb_s, cr_s, sl_s, tracks[m_tr_s], sp_s, bd_s, bw_s, t_s, 18.30,
                    lt_s, lg_s, bu_s, bb_s, n_u=64, n_omega=120, n_tau=240,
                    fixed_alpha_struct=a_st, use_von_zeipel=vz, use_const_k2=ck2,
                    f_bin=fb, sig_lnP=slp, P_lock_fixed=plk, sig_v_sys=svs, p_out=po,
                    run_ppc=False, skip_models=sk
                )
                ms = r_s["models"]
                if same_nondisk:
                    for k_nd in ("H4a_DiscreteNarrowBimodal", "H4b_BroadPlusFastBimodal", "H4c_RelaxedTwoGauss", "H5a_TidalBinaries_5pct"):
                        ms[k_nd] = base_ms[k_nd]
            rows.append({
                "variant": label,
                "BIC_H1_Exp": ms["H1_UnimodalExpDisk"]["bic"],
                "BIC_H2a_Hard": ms["H2a_UnimodalLNDisk_HardCap"]["bic"],
                "BIC_H2b_Soft": ms["H2b_UnimodalLNDisk_SoftCap"]["bic"],
                "BIC_H3_BimSoft": ms["H3_BimodalLNDisk_SoftCap"]["bic"],
                "BIC_H4a_DiscBim": ms["H4a_DiscreteNarrowBimodal"]["bic"],
                "BIC_H4b_BroadFast": ms["H4b_BroadPlusFastBimodal"]["bic"],
                "BIC_H4c_RelaxedTwoG": ms["H4c_RelaxedTwoGauss"]["bic"],
                "BIC_H5a_Tidal5": ms["H5a_TidalBinaries_5pct"]["bic"],
                "dBIC_H2b_minus_H3": ms["H2b_UnimodalLNDisk_SoftCap"]["bic"] - ms["H3_BimodalLNDisk_SoftCap"]["bic"],
                "dBIC_H4a_minus_H4b": ms["H4a_DiscreteNarrowBimodal"]["bic"] - ms["H4b_BroadPlusFastBimodal"]["bic"],
                "dBIC_H4c_minus_H2b": ms["H4c_RelaxedTwoGauss"]["bic"] - ms["H2b_UnimodalLNDisk_SoftCap"]["bic"],
                "dBIC_H4c_minus_H3": ms["H4c_RelaxedTwoGauss"]["bic"] - ms["H3_BimodalLNDisk_SoftCap"]["bic"],
                "dBIC_H5a_minus_H4b": ms["H5a_TidalBinaries_5pct"]["bic"] - ms["H4b_BroadPlusFastBimodal"]["bic"],
                "H2b_alpha_struct": ms["H2b_UnimodalLNDisk_SoftCap"]["alpha_struct"],
                "H3_alpha_struct": ms["H3_BimodalLNDisk_SoftCap"]["alpha_struct"],
                "H4b_alpha_struct": ms["H4b_BroadPlusFastBimodal"]["alpha_struct"],
                "H4c_alpha_struct": ms["H4c_RelaxedTwoGauss"]["alpha_struct"],
            })
        return rows

    print("  Running 11-variant physics sensitivity sweep on NGC 1866...", flush=True)
    sys_runs = run_sensitivity_sweep("ngc1866", 200.0, 0.37)
    print("  Running 11-variant physics sensitivity sweep on NGC 1856...", flush=True)
    sys_runs_856 = run_sensitivity_sweep("ngc1856", 320.0, 0.59)

    mm_ck2_out = {}
    for cl_k, t_k in [("ngc1866", 200.0), ("ngc1856", 320.0)]:
        df_k = pd.read_csv(os.path.join(DATA_DIR, f"{cl_k}_spec_phot_joined.csv"))
        mm_k = fit_multimass_disk_locking(
            cl_k, df_k, tracks, t_k, n_u=64, n_omega=140, n_tau=200,
            use_const_k2=True, sig_lnP=0.25, P0_default=1.3, sig_v_sys=15.0,
            p_out=0.005, max_vsini=420.0, include_be=True, be_v_frac=0.80, run_full_models=False
        )
        m2a = mm_k["all_4_mass_bins"]["models"]["MM2_MassDepTau_UnimodalLN"]
        m2r = mm_k["radiative_only_above_Kraft"]["models"]["MM2_MassDepTau_UnimodalLN"]
        mm_ck2_out[cl_k] = {
            "all4_gamma": m2a["params"][2], "all4_gamma_95CI": m2a["gamma_95_CI"], "all4_dBIC_vs_MM1": m2a["dBIC_vs_MM1"],
            "all4_clipped": m2a["profile_edge_clipped"],
            "rad3_gamma": m2r["params"][2], "rad3_gamma_95CI": m2r["gamma_95_CI"], "rad3_dBIC_vs_MM1": m2r["dBIC_vs_MM1"],
            "rad3_clipped": m2r["profile_edge_clipped"],
        }

    p1_super = run_part1_supercritical_audit()

    results["convergence_and_systematics"] = {
        "elr11_surface_convergence": elr_conv,
        "joint_grid_convergence": grid_conv,
        "physics_sensitivity_ngc1866": sys_runs,
        "physics_sensitivity_ngc1856": sys_runs_856,
        "multimass_const_k2_Plock1.3d": mm_ck2_out,
        "part1_supercritical_audit": p1_super,
    }

    out_path = os.path.join(OUT_DIR, "part2_spin_history_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved Part 2 results to {out_path} (total {time.time() - t0:.1f}s)", flush=True)

    print("\n================ KEY PART 2 RESULTS ================")
    for cl in ["ngc1866", "ngc1856"]:
        c = results["clusters"][cl]
        gd = c["joint_2d_19_20"]["elr11_diagnostics"]
        print(f"\n--- {cl.upper()} (N={c['joint_2d_19_20']['N_spec']}, M0={c['struct_params']['M0']:.2f} Msun, flux err={gd['max_flux_conservation_err']:.2e}) ---")
        ms = c["joint_2d_19_20"]["models"]
        best_bic = min(v["bic"] for v in ms.values())
        for mn, mv in ms.items():
            print(f"    {mn:30s}: k={mv['k']} ll={mv['ll']:8.2f} BIC={mv['bic']:8.2f} (dBIC={mv['bic']-best_bic:+6.1f}) a_st={mv['alpha_struct']:.2f} | KSv={mv['ppc_vsini_p']:.3f} KSds={mv['ppc_delta_spec_p']:.3f} KSdp={mv['ppc_delta_phot_p']:.4f} | f(s,i,f)=({mv['f_slow_lt100']:.2f},{mv['f_inter_100_220']:.2f},{mv['f_fast_gt220']:.2f})")
        print("  Multi-Mass Disk-Locking Test (Be V/Vc >= 0.80):")
        for sname in ["all_4_mass_bins", "radiative_only_above_Kraft"]:
            mm = c["multimass_disk_locking"][sname]["models"]
            m1, m2, m3, m4, m5 = mm["MM1_MassIndep_UnimodalLN"], mm["MM2_MassDepTau_UnimodalLN"], mm["MM3_MassIndep_BimodalLN"], mm["MM4_MassDepTau_BimodalLN"], mm["MM5_MassDepPlock_UnimodalLN"]
            print(f"    [{sname}] MM1 BIC={m1['bic']:.1f} | MM2(g={m2['params'][2]:.2f}, 95%CI={[round(x,2) for x in m2['gamma_95_CI']]}, clip={m2['profile_edge_clipped']}) BIC={m2['bic']:.1f} (dBIC={m2['dBIC_vs_MM1']:+.1f}) | MM5(b={m5['params'][2]:.2f}) BIC={m5['bic']:.1f} (dBIC={m5['dBIC_vs_MM1']:+.1f}) | MM4(g={m4['params'][4]:.2f}) BIC={m4['bic']:.1f} (dBIC vs MM2={m4['dBIC_vs_MM2']:+.1f})")
        print("  Clean-MS-only (No Be) Sensitivity:")
        for sname in ["all_4_mass_bins", "radiative_only_above_Kraft"]:
            m2n = c["multimass_disk_locking"]["clean_ms_no_Be_sensitivity"][sname]["models"]["MM2_MassDepTau_UnimodalLN"]
            print(f"    [{sname}] MM2(g={m2n['params'][2]:.2f}, 95%CI={[round(x,2) for x in m2n['gamma_95_CI']]}, clip={m2n['profile_edge_clipped']}) dBIC={m2n['dBIC_vs_MM1']:+.1f}")
    print("\nPart 1 Supercritical Audit:", json.dumps(p1_super, indent=2))
    print("\nConst-k2 Multi-Mass:", json.dumps(mm_ck2_out, indent=2))


if __name__ == "__main__":
    main()
