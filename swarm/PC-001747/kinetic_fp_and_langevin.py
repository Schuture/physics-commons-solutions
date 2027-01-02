#!/usr/bin/env python3
"""
Part B: Converged 1D-Radial x 2D-Velocity-Space Inhomogeneous Gyrotropic Fokker-Planck PDE
Solver, Independent 1D-3V Guiding-Center Langevin Monte Carlo Solver, and Full Cranmer et al.
(2008) Line-of-Sight (LOS) Radiative-Transfer Forward Model for Coronal-Hole Minor Ions
(O5+, Mg9+, He2+) Confronted Against All 14 SOHO/UVCS O VI Observations (PC-001747).

Key updates (Review Round 1):
  1. Extended stretched-grid kinetic domain r in [1.6, 10.0] R_sun (capturing >=99.5% of LOS
     O VI emission even at the outermost UVCS height z = 3.63 R_sun without outer extrapolation),
     dense (dr ~ 0.056 R_sun) in the critical 1.6-3.8 R_sun heating/decoupling zone.
  2. Full Cranmer, Panasyuk & Kohl (2008, ApJ 678, 1480) LOS forward modelling for O VI 1032
     and 1037 A: exact collisional excitation (Eq. 4) + exact bivariate-Gaussian Doppler-dimmed
     radiative resonant scattering (Eq. 3, including C II 1037.02 & 1036.34 A pumping of 1037 A)
     integrated along x in [-12, +12] R_sun, with C99 super-radial tilt delta(r, theta) and
     Gaussian refitting of the LOS-integrated 1032 A line profile (plus independent doublet ratio
     R = I_1032 / I_1037 comparison, radial-field & simple emissivity weight sensitivity matrix,
     and exact non-Maxwellian kinetic VDF G(r, v_par, v_perp) collisional LOS verification).
  3. Re-optimized wave amplitudes P_ref, fit quality chi2/13, T_perp, R_T, outflow ratios u/u_p,
     causal ablations, nonlinear-Coulomb fixed-point fits, exact CGL term-by-term momentum budget,
     14-point (f_P, eta) O5+/Mg9+ phase diagram, and energetic cascade audit under LOS forward
     modelling.

Key updates (Review Round 2):
  4. Parameterized stochastic-heating closure in both FP-PDE and 1D-3V Langevin MC solvers
     over basal correlation scale L_perp_b (30 Mm supergranular vs. 5e3 km Chandran 2010
     photospheric flux-tube spacing), inertial-range velocity scaling exponent a = (sigma-1)/2
     (1/3 Goldreich-Sridhar vs. 1/4 Boldyrev/Chandran 2010), heating constants (c1, c2)
     (Johnston+25 global/O5+/balanced F-Bal & Chandran 2010), outer-scale amplitude scaling
     stoch_du_scale, nonlinear Coulomb, Model R background, and Chandran (2010) Eq. (5)
     reflection-damped delta_v0(r) driving.

Run:
    OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 kinetic_fp_and_langevin.py
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.optimize import brentq, curve_fit
from numba import njit, prange, set_num_threads

set_num_threads(2)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
if OUT_DIR not in sys.path:
    sys.path.insert(0, OUT_DIR)

from theory_minor_ion_bounds import (
    CRANMER2008_TABLE1, EPS0, GMSUN, KB, MP, MU0, QE, RSUN, SPECIES,
    coronal_hole_background, coulomb_collision_rates,
)

# Atomic & solar-disk constants for O VI 1031.93 / 1037.62 A (Cranmer+08 §3.1; Noci+87; Gabriel+03)
E_CGS = 4.80320425e-10
ME_CGS = 9.1093837e-28
C_CGS = 2.99792458e10
C_KMS = 2.99792458e5
PREF_ATOM = np.pi * E_CGS**2 / (ME_CGS * C_CGS)   # cm^2 Hz
I_DISK_1032 = 1.94e13                              # phot cm^-2 s^-1 sr^-1 (Cranmer+08 p. 4)
F12_1032 = 0.1325
F12_1037 = 0.0660
THETA0_CH = np.deg2rad(28.0)                       # Cranmer+99 / Cranmer+08 p. 6 basal colatitude
C0_CH = 1.0 - np.cos(THETA0_CH)


# ======================================================================
# STRETCHED RADIAL GRID HELPER (CONSERVATIVE FINITE VOLUME)
# ======================================================================
def make_stretched_r_grid(r_min=1.6, r_mid=3.8, r_max=10.0, n_inner=40, n_outer=20):
    """
    Construct a smooth finite-volume radial grid: uniform with n_inner cells in [r_min, r_mid],
    then geometrically stretched over n_outer cells out to r_max.
    Returns (r_centers_Rs, dr_cells_m).
    """
    if n_outer <= 0 or r_max <= r_mid + 1e-6:
        r_arr = np.linspace(r_min, r_max, n_inner)
        dr_arr = np.full(n_inner, (r_arr[1] - r_arr[0]) * RSUN)
        return r_arr, dr_arr
    r_in = np.linspace(r_min, r_mid, n_inner)
    dr0 = r_in[1] - r_in[0]
    target = r_max - r_mid
    lo, hi = 1.0, 1.8
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        s = dr0 * mid * (mid**n_outer - 1.0) / (mid - 1.0) if mid > 1.0 + 1e-12 else dr0 * n_outer
        if s < target:
            lo = mid
        else:
            hi = mid
    q = 0.5 * (lo + hi)
    r_out = r_mid + np.cumsum(dr0 * (q ** np.arange(1, n_outer + 1)))
    r_out[-1] = r_max
    r_arr = np.concatenate([r_in, r_out])
    faces = np.empty(len(r_arr) + 1)
    faces[1:-1] = 0.5 * (r_arr[:-1] + r_arr[1:])
    faces[0] = r_arr[0] - 0.5 * (r_arr[1] - r_arr[0])
    faces[-1] = r_arr[-1] + 0.5 * (r_arr[-1] - r_arr[-2])
    dr_arr = np.diff(faces) * RSUN
    return r_arr, dr_arr


# ======================================================================
# EXACT DISPERSIVE QUASILINEAR DIFFUSION COEFFICIENT LOOKUP (NUMBA-FAST)
# ======================================================================
@njit(cache=False)
def _solve_kres_and_disp(x_i, wpar_vA, is_parallel):
    """
    Solve exact cold-plasma cyclotron resonance omega(k) - k * wpar = x_i * Omega_p
    for dimensionless k = k_par * d_p > 0 (anti-sunward wave, omega > 0, k > 0).
    Returns (valid, k_res, vph_vA, vg_vA).
    """
    if wpar_vA <= 0.0:
        k_lo = 1e-5
        k_hi = 200.0
        for _ in range(45):
            km = 0.5 * (k_lo + k_hi)
            if is_parallel:
                wm = 0.5 * km * km * (np.sqrt(1.0 + 4.0 / (km * km)) - 1.0)
            else:
                wm = km / np.sqrt(1.0 + km * km)
            if wm - km * wpar_vA - x_i < 0.0:
                k_lo = km
            else:
                k_hi = km
        kr = 0.5 * (k_lo + k_hi)
    else:
        if wpar_vA >= 1.0:
            return 0, 0.0, 1.0, 1.0
        if not is_parallel:
            k_pk = np.sqrt(wpar_vA**(-2.0 / 3.0) - 1.0)
            w_pk = k_pk / np.sqrt(1.0 + k_pk * k_pk)
        else:
            a, b = 1e-5, 200.0
            for _ in range(40):
                m = 0.5 * (a + b)
                sq = np.sqrt(1.0 + 4.0 / (m * m))
                vgm = m * (sq - 1.0) - 2.0 / (m * sq)
                if vgm > wpar_vA:
                    a = m
                else:
                    b = m
            k_pk = 0.5 * (a + b)
            w_pk = 0.5 * k_pk * k_pk * (np.sqrt(1.0 + 4.0 / (k_pk * k_pk)) - 1.0)
        if w_pk - k_pk * wpar_vA <= x_i:
            return 0, 0.0, 1.0, 1.0
        k_lo, k_hi = 1e-5, k_pk
        for _ in range(45):
            km = 0.5 * (k_lo + k_hi)
            if is_parallel:
                wm = 0.5 * km * km * (np.sqrt(1.0 + 4.0 / (km * km)) - 1.0)
            else:
                wm = km / np.sqrt(1.0 + km * km)
            if wm - km * wpar_vA - x_i < 0.0:
                k_lo = km
            else:
                k_hi = km
        kr = 0.5 * (k_lo + k_hi)

    if is_parallel:
        sq = np.sqrt(1.0 + 4.0 / (kr * kr))
        w = 0.5 * kr * kr * (sq - 1.0)
        vph = w / kr
        vg = kr * (sq - 1.0) - 2.0 / (kr * sq)
    else:
        sq = np.sqrt(1.0 + kr * kr)
        w = kr / sq
        vph = 1.0 / sq
        vg = 1.0 / (sq * sq * sq)
    return 1, kr, vph, vg


@njit(cache=False)
def eval_ql_diffusion_at_wpar(
    x_i, wpar_ms, vA_ms, Omega_p, amp_O, eta_O, amp_P, eta_P, kstar_P,
    is_stochastic, stoch_xi_pref, vth_i_ms,
    stoch_alpha=1.0 / 3.0, stoch_c1=2.09, stoch_c2=0.13,
):
    wpar_vA = wpar_ms / vA_ms
    D_O = 0.0
    vph_O_ms = vA_ms
    if amp_O > 0.0:
        ok, kr, vph, vg = _solve_kres_and_disp(x_i, wpar_vA, 0)
        if ok == 1 and kr > 1e-4 and kr < 50.0:
            denom = abs(vg - wpar_vA)
            if denom < 0.08:
                denom = 0.08
            spec = (kr / 0.35)**(-eta_O)
            D_O = amp_O * (x_i * x_i) * spec / denom
            vph_O_ms = vph * vA_ms

    D_P = 0.0
    vph_P_ms = vA_ms
    if amp_P > 0.0:
        ok, kr, vph, vg = _solve_kres_and_disp(x_i, wpar_vA, 1)
        if ok == 1 and kr > 1e-4 and kr < 50.0:
            denom = abs(vg - wpar_vA)
            if denom < 0.08:
                denom = 0.08
            if kr <= kstar_P:
                spec = (kr / 0.35)**(-eta_P)
            else:
                spec = ((kstar_P / 0.35)**(-eta_P)) * np.exp(-3.0 * (kr - kstar_P) / kstar_P)
            D_P = amp_P * (x_i * x_i) * spec / denom
            vph_P_ms = vph * vA_ms

    D_SH = 0.0
    if is_stochastic == 1:
        vth = max(vth_i_ms, 20.0e3)
        xi = stoch_xi_pref / (vth**(1.0 - stoch_alpha))
        if xi > 0.005:
            Om_i = x_i * Omega_p
            D_SH = 0.5 * Om_i * (vth * vth) * stoch_c1 * (xi**3) * np.exp(-stoch_c2 / xi)
    return D_O, vph_O_ms, D_P, vph_P_ms, D_SH


def chandran2010_dv0_ms(r_Rs, delta_va_kms=155.0):
    """
    Reflection-driven damped outer-scale Alfven-wave rms velocity delta_v0(r) [m/s] from
    Chandran & Hollweg (2009) / Chandran (2010, ApJ 720, 548, arXiv:1006.3473, Eqs. 5, 7-10),
    anchored to delta_va = 155 km/s at the Alfven critical point r_a = 11.1 R_sun.
    """
    r = np.asarray(r_Rs, dtype=np.float64)
    ra = 11.1
    n_cgs = 3.23e8 / (r**15.6) + 2.51e6 / (r**3.76) + 1.85e5 / (r**2)
    B_G = 6.0 / (r**6) + 1.5 / (r**2)
    vA_cgs = B_G / np.sqrt(4.0 * np.pi * n_cgs * 1.6726219e-24)
    n_a = 3.23e8 / (ra**15.6) + 2.51e6 / (ra**3.76) + 1.85e5 / (ra**2)
    B_a = 6.0 / (ra**6) + 1.5 / (ra**2)
    vAa = B_a / np.sqrt(4.0 * np.pi * n_a * 1.6726219e-24)
    eta = n_cgs / n_a
    return (2.0 * (eta**0.25) / (1.0 + np.sqrt(eta))) * np.sqrt(vA_cgs / vAa) * (delta_va_kms * 1e3)


def build_wave_amplitude_profiles(bg, P_ref_ms3, model="C", eta_O=3.5, f_P=0.0, eta_P=1.5, kstar_P=0.8):
    """
    Prescribed radial wave-diffusion amplitude profile P(r) ~ v_wave^3 * sqrt(B), normalized
    strictly to P_ref_ms3 at exact r = 2.5 R_sun (grid-independent).
    """
    raw = (bg["v_wave_los_ms"]**3) * np.sqrt(bg["B_T"])
    bg25 = coronal_hole_background(np.array([2.5]), model=model)
    raw25 = float((bg25["v_wave_los_ms"][0]**3) * np.sqrt(bg25["B_T"][0]))
    prof = raw / max(raw25, 1e-30)
    amp_tot = P_ref_ms3 * prof
    return (1.0 - f_P) * amp_tot, f_P * amp_tot


# ======================================================================
# SOLVER 1: CONSERVATIVE FINITE-VOLUME 1D-r x 2V-(v_par, v_perp) FOKKER-PLANCK PDE
# ======================================================================
@njit(cache=False)
def _bernoulli(w):
    if abs(w) < 1e-4:
        return 1.0 - 0.5 * w + (w * w) / 12.0
    elif w > 40.0:
        return 0.0
    elif w < -40.0:
        return -w
    else:
        return w / (np.exp(w) - 1.0)


@njit(cache=False)
def _thomas_solve_inplace(l, d, u, rhs, x, cp, dp, n):
    inv = 1.0 / d[0]
    cp[0] = u[0] * inv
    dp[0] = rhs[0] * inv
    for j in range(1, n):
        inv = 1.0 / (d[j] - l[j] * cp[j - 1])
        cp[j] = u[j] * inv if j < n - 1 else 0.0
        dp[j] = (rhs[j] - l[j] * dp[j - 1]) * inv
    x[n - 1] = dp[n - 1]
    for j in range(n - 2, -1, -1):
        x[j] = dp[j] - cp[j] * x[j + 1]


@njit(parallel=True, cache=False)
def _step_fp_pde_numba(
    G, dr_arr, vpar_arr, dvpar, vperp_arr, dvperp,
    a_ext, dlnB_abs, up_arr, Tp_K, nu_c, vA_arr, Om_arr,
    amp_O_arr, eta_O, amp_P_arr, eta_P, kstar_P,
    is_stochastic, stoch_xi_arr, stoch_alpha, stoch_c1, stoch_c2,
    x_i, mi, dt, n_steps, G_inlet,
):
    """
    Conservative operator-split finite-volume solver on arbitrary non-uniform radial cell widths
    dr_arr[ir] for G(r, v_par, v_perp) = 2*pi*v_perp * A(r) * f_i(r, v_par, v_perp).
    """
    Nr, Nvp, Nvt = G.shape
    G_new = np.empty_like(G)

    DO_tab = np.zeros((Nr, Nvp))
    vphO_tab = np.ones((Nr, Nvp))
    DP_tab = np.zeros((Nr, Nvp))
    vphP_tab = np.ones((Nr, Nvp))
    for ir in range(Nr):
        for ip in range(Nvp):
            wpar = vpar_arr[ip] - up_arr[ir]
            dO, vpO, dP, vpP, _ = eval_ql_diffusion_at_wpar(
                x_i, wpar, vA_arr[ir], Om_arr[ir],
                amp_O_arr[ir], eta_O, amp_P_arr[ir], eta_P, kstar_P,
                0, 0.0, 1e5,
            )
            DO_tab[ir, ip] = dO
            vphO_tab[ir, ip] = vpO
            DP_tab[ir, ip] = dP
            vphP_tab[ir, ip] = vpP

    Ap = np.zeros((Nr, Nvp - 1, Nvt))
    Bp = np.zeros((Nr, Nvp - 1, Nvt))
    Dpt_p = np.zeros((Nr, Nvp - 1, Nvt))
    n_sub_arr = np.ones(Nr, dtype=np.int64)
    has_ql = np.zeros(Nr, dtype=np.int64)

    for ir in range(Nr):
        vth_c2 = KB * Tp_K[ir] / mi
        nuc = nu_c[ir]
        up = up_arr[ir]
        ae = a_ext[ir]
        db = dlnB_abs[ir]
        dpt_max = 0.0
        for ip in range(Nvp - 1):
            vp_f = 0.5 * (vpar_arr[ip] + vpar_arr[ip + 1])
            wpar_f = vp_f - up
            dO_f = 0.5 * (DO_tab[ir, ip] + DO_tab[ir, ip + 1])
            dP_f = 0.5 * (DP_tab[ir, ip] + DP_tab[ir, ip + 1])
            sO = 1.0 / max(vphO_tab[ir, ip] - wpar_f, 0.15 * vA_arr[ir])
            sP = 1.0 / max(vphP_tab[ir, ip] - wpar_f, 0.15 * vA_arr[ir])
            for it in range(Nvt):
                vt = vperp_arr[it]
                drift_p = ae + 0.5 * vt * vt * db - nuc * wpar_f
                D_pp = max(nuc * vth_c2 + dO_f * (vt * sO)**2 + dP_f * (vt * sP)**2, 1e-12)
                w_cc = drift_p * dvpar / D_pp
                Ap[ir, ip, it] = (D_pp / dvpar) * _bernoulli(-w_cc)
                Bp[ir, ip, it] = (D_pp / dvpar) * _bernoulli(w_cc)
                dpt = dO_f * (vt * sO) + dP_f * (vt * sP)
                Dpt_p[ir, ip, it] = dpt
                if dpt > dpt_max:
                    dpt_max = dpt
        if dpt_max > 0.0:
            has_ql[ir] = 1
            ns = int(np.ceil(dt * dpt_max / (0.28 * dvpar * dvperp)))
            if ns < 1:
                ns = 1
            if ns > 12:
                ns = 12
            n_sub_arr[ir] = ns

    At = np.zeros((Nr, Nvp, Nvt - 1))
    Bt = np.zeros((Nr, Nvp, Nvt - 1))
    Dtp_t = np.zeros((Nr, Nvp, Nvt - 1))
    for ir in range(Nr):
        vth_c2 = KB * Tp_K[ir] / mi
        nuc = nu_c[ir]
        up = up_arr[ir]
        db = dlnB_abs[ir]
        for ip in range(Nvp):
            vp = vpar_arr[ip]
            wpar = vp - up
            dO = DO_tab[ir, ip]
            dP = DP_tab[ir, ip]
            sO = 1.0 / max(vphO_tab[ir, ip] - wpar, 0.15 * vA_arr[ir])
            sP = 1.0 / max(vphP_tab[ir, ip] - wpar, 0.15 * vA_arr[ir])
            D_tt = max(nuc * vth_c2 + dO + dP, 1e-12)
            for it in range(Nvt - 1):
                vt_f = 0.5 * (vperp_arr[it] + vperp_arr[it + 1])
                drift_t = -(0.5 * vp * db + nuc) * vt_f
                w_cc = drift_t * dvperp / D_tt
                At[ir, ip, it] = (vt_f / vperp_arr[it]) * (D_tt / dvperp) * _bernoulli(-w_cc)
                Bt[ir, ip, it] = (vt_f / vperp_arr[it + 1]) * (D_tt / dvperp) * _bernoulli(w_cc)
                Dtp_t[ir, ip, it] = dO * (vt_f * sO) + dP * (vt_f * sP)

    lp_all = np.zeros((Nr, Nvp)); dp_all = np.zeros((Nr, Nvp)); up_all = np.zeros((Nr, Nvp))
    rhsp_all = np.zeros((Nr, Nvp)); xp_all = np.zeros((Nr, Nvp)); cpp_all = np.zeros((Nr, Nvp)); dpp_all = np.zeros((Nr, Nvp))
    lt_all = np.zeros((Nr, Nvt)); dt_all = np.zeros((Nr, Nvt)); ut_all = np.zeros((Nr, Nvt))
    rhst_all = np.zeros((Nr, Nvt)); xt_all = np.zeros((Nr, Nvt)); cpt_all = np.zeros((Nr, Nvt)); dpt_all = np.zeros((Nr, Nvt))
    cross_all = np.zeros((Nr, Nvp, Nvt))

    for step in range(n_steps):
        if is_stochastic == 1:
            for ir in prange(Nr):
                num = 0.0; den = 0.0
                for ip in range(Nvp):
                    for it in range(Nvt):
                        gv = G[ir, ip, it]
                        den += gv
                        num += gv * vperp_arr[it] * vperp_arr[it]
                vth_loc = np.sqrt(num / max(den, 1e-30))
                _, _, _, _, dsh = eval_ql_diffusion_at_wpar(
                    x_i, 0.0, vA_arr[ir], Om_arr[ir], 0.0, 3.0, 0.0, 1.5, 0.8,
                    1, stoch_xi_arr[ir], vth_loc, stoch_alpha, stoch_c1, stoch_c2,
                )
                vth_c2 = KB * Tp_K[ir] / mi
                nuc = nu_c[ir]; db = dlnB_abs[ir]
                for ip in range(Nvp):
                    vp = vpar_arr[ip]
                    D_tt = max(nuc * vth_c2 + dsh, 1e-12)
                    for it in range(Nvt - 1):
                        vt_f = 0.5 * (vperp_arr[it] + vperp_arr[it + 1])
                        drift_t = -(0.5 * vp * db + nuc) * vt_f
                        w_cc = drift_t * dvperp / D_tt
                        At[ir, ip, it] = (vt_f / vperp_arr[it]) * (D_tt / dvperp) * _bernoulli(-w_cc)
                        Bt[ir, ip, it] = (vt_f / vperp_arr[it + 1]) * (D_tt / dvperp) * _bernoulli(w_cc)

        for ir in prange(Nr):
            inv_dr = dt / dr_arr[ir]
            for ip in range(Nvp):
                vp = vpar_arr[ip]
                c_r = vp * inv_dr
                for it in range(Nvt):
                    if vp >= 0.0:
                        g_up = G_inlet[ip, it] if ir == 0 else G[ir - 1, ip, it]
                        G_new[ir, ip, it] = G[ir, ip, it] - c_r * (G[ir, ip, it] - g_up)
                    else:
                        g_dn = 0.0 if ir == Nr - 1 else G[ir + 1, ip, it]
                        G_new[ir, ip, it] = G[ir, ip, it] - c_r * (g_dn - G[ir, ip, it])
        for ir in prange(Nr):
            for ip in range(Nvp):
                for it in range(Nvt):
                    G[ir, ip, it] = G_new[ir, ip, it]

        for ir in prange(Nr):
            ns = n_sub_arr[ir]
            dt_s = dt / ns
            cp_fac = dt_s / dvpar
            ct_fac = dt_s / dvperp
            do_ql = has_ql[ir]
            lp = lp_all[ir]; dp = dp_all[ir]; up_b = up_all[ir]
            rhsp = rhsp_all[ir]; xp = xp_all[ir]; cpp = cpp_all[ir]; dpp = dpp_all[ir]
            lt = lt_all[ir]; dt_b = dt_all[ir]; ut = ut_all[ir]
            rhst = rhst_all[ir]; xt = xt_all[ir]; cpt = cpt_all[ir]; dpt_b = dpt_all[ir]
            cross_buf = cross_all[ir]

            for _ in range(ns):
                for it in range(Nvt):
                    for ip in range(Nvp):
                        a_R = Ap[ir, ip, it] if ip < Nvp - 1 else 0.0
                        b_R = Bp[ir, ip, it] if ip < Nvp - 1 else 0.0
                        a_L = Ap[ir, ip - 1, it] if ip > 0 else 0.0
                        b_L = Bp[ir, ip - 1, it] if ip > 0 else 0.0
                        lp[ip] = -cp_fac * a_L
                        up_b[ip] = -cp_fac * b_R
                        dp[ip] = 1.0 + cp_fac * (a_R + b_L)
                        rhsp[ip] = G[ir, ip, it]
                    _thomas_solve_inplace(lp, dp, up_b, rhsp, xp, cpp, dpp, Nvp)
                    for ip in range(Nvp):
                        G[ir, ip, it] = xp[ip]

                if do_ql == 1:
                    for ip in range(Nvp):
                        for it in range(Nvt):
                            cross_buf[ip, it] = G[ir, ip, it]
                    for ip in range(Nvp - 1):
                        for it in range(1, Nvt - 1):
                            dpt = Dpt_p[ir, ip, it]
                            if dpt > 0.0:
                                df_dt = 0.5 * ((G[ir, ip, it + 1] / vperp_arr[it + 1] - G[ir, ip, it - 1] / vperp_arr[it - 1])
                                               + (G[ir, ip + 1, it + 1] / vperp_arr[it + 1] - G[ir, ip + 1, it - 1] / vperp_arr[it - 1])) / (2.0 * dvperp)
                                c_fl = -cp_fac * dpt * vperp_arr[it] * df_dt
                                cross_buf[ip, it] -= c_fl
                                cross_buf[ip + 1, it] += c_fl
                    for ip in range(1, Nvp - 1):
                        for it in range(Nvt - 1):
                            dtp = Dtp_t[ir, ip, it]
                            if dtp > 0.0:
                                vt_f = 0.5 * (vperp_arr[it] + vperp_arr[it + 1])
                                df_dp = 0.5 * ((G[ir, ip + 1, it] / vperp_arr[it] - G[ir, ip - 1, it] / vperp_arr[it])
                                               + (G[ir, ip + 1, it + 1] / vperp_arr[it + 1] - G[ir, ip - 1, it + 1] / vperp_arr[it + 1])) / (2.0 * dvpar)
                                c_fl = -ct_fac * vt_f * dtp * df_dp
                                cross_buf[ip, it] -= c_fl
                                cross_buf[ip, it + 1] += c_fl
                    for ip in range(Nvp):
                        for it in range(Nvt):
                            G[ir, ip, it] = max(0.0, cross_buf[ip, it])

                for ip in range(Nvp):
                    for it in range(Nvt):
                        a_R = At[ir, ip, it] if it < Nvt - 1 else 0.0
                        b_R = Bt[ir, ip, it] if it < Nvt - 1 else 0.0
                        a_L = At[ir, ip, it - 1] if it > 0 else 0.0
                        b_L = Bt[ir, ip, it - 1] if it > 0 else 0.0
                        lt[it] = -ct_fac * a_L
                        ut[it] = -ct_fac * b_R
                        dt_b[it] = 1.0 + ct_fac * (a_R + b_L)
                        rhst[it] = G[ir, ip, it]
                    _thomas_solve_inplace(lt, dt_b, ut, rhst, xt, cpt, dpt_b, Nvt)
                    for it in range(Nvt):
                        G[ir, ip, it] = xt[it]
    return G


def solve_fp_radial_2v(
    sp_name="O5+", model="C",
    P_ref_ms3=4.0e8, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
    is_stochastic=0, stoch_du_scale=1.0,
    stoch_Lperp_b_m=3.0e7, stoch_alpha=1.0 / 3.0, stoch_c1=2.09, stoch_c2=0.13,
    stoch_dv0_mode="wkb",
    coulomb_on=True, mirror_on=True,
    r_min=1.6, r_mid=3.8, r_max=10.0, n_inner=40, n_outer=20, Nvp=48, Nvt=44,
    vp_min=-300.0e3, vp_max=1500.0e3, vt_max=2200.0e3,
    t_total_s=22000.0, nu_c_override=None,
):
    A, Z = SPECIES[sp_name]["A"], SPECIES[sp_name]["Z"]
    mi = A * MP
    x_i = Z / A

    r_arr, dr_arr = make_stretched_r_grid(r_min, r_mid, r_max, n_inner=n_inner, n_outer=n_outer)
    Nr = len(r_arr)
    vpar_arr = np.linspace(vp_min, vp_max, Nvp)
    dvpar = vpar_arr[1] - vpar_arr[0]
    vperp_arr = np.linspace(0.5 * vt_max / Nvt, vt_max - 0.5 * vt_max / Nvt, Nvt)
    dvperp = vperp_arr[1] - vperp_arr[0]

    bg = coronal_hole_background(r_arr, model=model)
    a_ext = -bg["g_ms2"] + (Z * QE / mi) * bg["Epar_Vm"]
    dlnB_abs = (np.abs(bg["dlnB_dr_Rs"]) / RSUN) if mirror_on else np.zeros(Nr)
    if nu_c_override is not None:
        nu_c = nu_c_override if coulomb_on else np.zeros(Nr)
    else:
        nu_u, _, _, _ = coulomb_collision_rates(r_arr, sp_name, bg)
        nu_c = nu_u if coulomb_on else np.zeros(Nr)
    amp_O, amp_P = build_wave_amplitude_profiles(bg, P_ref_ms3, model=model, eta_O=eta_O, f_P=f_P, eta_P=eta_P, kstar_P=kstar_P)

    L_perp = stoch_Lperp_b_m * np.sqrt((r_arr**2) * bg["f_r"])
    Om_i = x_i * bg["Omega_p"]
    if stoch_dv0_mode == "chandran2010":
        du_L = chandran2010_dv0_ms(r_arr) * stoch_du_scale
    else:
        du_L = bg["v_wave_los_ms"] * np.sqrt(2.0) * stoch_du_scale
    stoch_xi_arr = (du_L / (L_perp**stoch_alpha)) / (Om_i**stoch_alpha)

    vth0 = np.sqrt(KB * bg["Tp_K"][0] / mi)
    u0 = bg["up_ms"][0]
    VP, VT = np.meshgrid(vpar_arr, vperp_arr, indexing="ij")
    G_inlet = VT * np.exp(-0.5 * (((VP - u0) / vth0)**2 + (VT / vth0)**2))
    G_inlet /= max(np.sum(G_inlet) * dvpar * dvperp, 1e-30)

    G = np.zeros((Nr, Nvp, Nvt), dtype=np.float64)
    for ir in range(Nr):
        vth_r = np.sqrt(KB * bg["Tp_K"][ir] / mi)
        u_r = bg["up_ms"][ir]
        gi = VT * np.exp(-0.5 * (((VP - u_r) / vth_r)**2 + (VT / vth_r)**2))
        gi /= max(np.sum(gi) * dvpar * dvperp, 1e-30)
        G[ir] = gi * (u0 / max(u_r, 1e3))

    dt = 0.85 * np.min(dr_arr) / max(abs(vp_max), abs(vp_min))
    n_steps = int(np.ceil(t_total_s / dt))
    G = _step_fp_pde_numba(
        G, dr_arr, vpar_arr, dvpar, vperp_arr, dvperp,
        a_ext, dlnB_abs, bg["up_ms"], bg["Tp_K"], nu_c, bg["vA_ms"], bg["Omega_p"],
        amp_O, eta_O, amp_P, eta_P, kstar_P,
        is_stochastic, stoch_xi_arr, stoch_alpha, stoch_c1, stoch_c2,
        x_i, mi, dt, n_steps, G_inlet,
    )

    n_lin = np.sum(G, axis=(1, 2)) * dvpar * dvperp
    u_i = np.sum(G * vpar_arr[None, :, None], axis=(1, 2)) * dvpar * dvperp / np.maximum(n_lin, 1e-30)
    vp2 = np.sum(G * ((vpar_arr[None, :, None] - u_i[:, None, None])**2), axis=(1, 2)) * dvpar * dvperp / np.maximum(n_lin, 1e-30)
    vt2 = np.sum(G * (vperp_arr[None, None, :]**2), axis=(1, 2)) * dvpar * dvperp / np.maximum(n_lin, 1e-30)
    Tpar_MK = (mi * vp2 / KB) / 1e6
    Tperp_MK = (0.5 * mi * vt2 / KB) / 1e6
    wperp_kms = np.sqrt(vt2) / 1e3
    V1e_pos_kms = np.sqrt(vt2 + bg["v_wave_los_ms"]**2) / 1e3

    return {
        "r_Rs": r_arr, "u_kms": u_i / 1e3, "up_kms": bg["up_ms"] / 1e3,
        "Tpar_MK": Tpar_MK, "Tperp_MK": Tperp_MK,
        "anisotropy": Tperp_MK / np.maximum(Tpar_MK, 1e-6),
        "wperp_kms": wperp_kms, "V1e_kms": V1e_pos_kms,
        "B_T": bg["B_T"], "n_lin": n_lin, "flux": n_lin * u_i,
        "G": G, "vpar_arr": vpar_arr, "vperp_arr": vperp_arr, "bg": bg, "model": model,
    }


# ======================================================================
# SOLVER 2: INDEPENDENT LAGRANGIAN 1D-3V GUIDING-CENTER LANGEVIN MONTE CARLO
# ======================================================================
@njit(cache=False)
def _build_ql_1d_tables(x_i, eta_O, eta_P, kstar_P, u_min, u_max, Nu):
    fO = np.zeros(Nu); gO = np.ones(Nu)
    fP = np.zeros(Nu); gP = np.ones(Nu)
    du = (u_max - u_min) / (Nu - 1)
    for j in range(Nu):
        u = u_min + j * du
        dO, vpO, dP, vpP, _ = eval_ql_diffusion_at_wpar(
            x_i, u, 1.0, 1.0, 1.0, eta_O, 1.0, eta_P, kstar_P, 0, 0.0, 1.0,
        )
        fO[j] = dO; gO[j] = vpO; fP[j] = dP; gP[j] = vpP
    return fO, gO, fP, gP


@njit(cache=False)
def _run_langevin_mc_numba(
    n_particles, seed,
    r_grid, a_ext_g, dlnB_g, up_g, Tp_g, nu_c_g, vA_g, Om_g,
    ampO_g, eta_O, ampP_g, eta_P, kstar_P,
    is_stochastic, stoch_xi_g, vth_profile_g, stoch_alpha, stoch_c1, stoch_c2,
    x_i, mi, dt, r_min, r_max, n_bins,
):
    np.random.seed(seed)
    dr_g = (r_grid[1] - r_grid[0]) * RSUN
    r0_m = r_min * RSUN
    rmax_m = r_max * RSUN
    bin_w = (rmax_m - r0_m) / n_bins

    u_min = -1.5; u_max = 1.5; Nu = 2001
    inv_du = (Nu - 1) / (u_max - u_min)
    fO_tab, gO_tab, fP_tab, gP_tab = _build_ql_1d_tables(x_i, eta_O, eta_P, kstar_P, u_min, u_max, Nu)

    sum_t = np.zeros(n_bins); sum_vp = np.zeros(n_bins); sum_vp2 = np.zeros(n_bins)
    sum_vt2 = np.zeros(n_bins); sum_vp_vt2 = np.zeros(n_bins); sum_vp_E = np.zeros(n_bins)
    n_escaped = 0

    vth0 = np.sqrt(KB * Tp_g[0] / mi)
    u0 = up_g[0]
    Ng = len(r_grid)

    for p in range(n_particles):
        while True:
            vp = u0 + vth0 * np.random.standard_normal()
            if vp > 5.0e3 and np.random.random() < min(1.0, vp / (u0 + 4.0 * vth0)):
                break
        vx = vth0 * np.random.standard_normal()
        vy = vth0 * np.random.standard_normal()
        r_m = r0_m + 1e-4 * bin_w

        max_steps = 50000
        for st in range(max_steps):
            f_idx = (r_m - r0_m) / dr_g
            idx = int(f_idx)
            if idx < 0:
                idx = 0; w = 0.0
            elif idx >= Ng - 1:
                idx = Ng - 2; w = 1.0
            else:
                w = f_idx - idx
            ae = (1.0 - w) * a_ext_g[idx] + w * a_ext_g[idx + 1]
            db = (1.0 - w) * dlnB_g[idx] + w * dlnB_g[idx + 1]
            up = (1.0 - w) * up_g[idx] + w * up_g[idx + 1]
            Tp = (1.0 - w) * Tp_g[idx] + w * Tp_g[idx + 1]
            nuc = (1.0 - w) * nu_c_g[idx] + w * nu_c_g[idx + 1]
            vA = (1.0 - w) * vA_g[idx] + w * vA_g[idx + 1]
            Om = (1.0 - w) * Om_g[idx] + w * Om_g[idx + 1]
            ampO = (1.0 - w) * ampO_g[idx] + w * ampO_g[idx + 1]
            ampP = (1.0 - w) * ampP_g[idx] + w * ampP_g[idx + 1]
            sxi = (1.0 - w) * stoch_xi_g[idx] + w * stoch_xi_g[idx + 1]
            vth_loc = (1.0 - w) * vth_profile_g[idx] + w * vth_profile_g[idx + 1]

            ib = int((r_m - r0_m) / bin_w)
            if 0 <= ib < n_bins:
                vt2_c = vx * vx + vy * vy
                sum_t[ib] += dt
                sum_vp[ib] += vp * dt
                sum_vp2[ib] += vp * vp * dt
                sum_vt2[ib] += vt2_c * dt
                sum_vp_vt2[ib] += vp * vt2_c * dt
                sum_vp_E[ib] += vp * 0.5 * (vp * vp + vt2_c) * dt

            u_norm = (vp - up) / vA
            dO = 0.0; vpO = vA; dP = 0.0; vpP = vA
            if (ampO > 0.0 or ampP > 0.0) and u_norm >= u_min and u_norm <= u_max:
                fu = (u_norm - u_min) * inv_du
                iu = int(fu)
                if iu >= Nu - 1:
                    iu = Nu - 2; wu = 1.0
                else:
                    wu = fu - iu
                if ampO > 0.0:
                    dO = ampO * ((1.0 - wu) * fO_tab[iu] + wu * fO_tab[iu + 1])
                    vpO = vA * ((1.0 - wu) * gO_tab[iu] + wu * gO_tab[iu + 1])
                if ampP > 0.0:
                    dP = ampP * ((1.0 - wu) * fP_tab[iu] + wu * fP_tab[iu + 1])
                    vpP = vA * ((1.0 - wu) * gP_tab[iu] + wu * gP_tab[iu + 1])
            dSH = 0.0
            if is_stochastic == 1:
                vth = max(vth_loc, 20.0e3)
                xi = sxi / (vth**(1.0 - stoch_alpha))
                if xi > 0.005:
                    dSH = 0.5 * (x_i * Om) * (vth * vth) * stoch_c1 * (xi**3) * np.exp(-stoch_c2 / xi)

            vt2_0 = vx * vx + vy * vy
            a_p0 = ae + 0.5 * vt2_0 * db
            vp_mid = vp + 0.5 * a_p0 * dt
            fac_m = np.exp(-0.5 * vp_mid * db * dt)
            vx_d = vx * fac_m; vy_d = vy * fac_m
            vt2_mid = 0.5 * (vt2_0 + vx_d * vx_d + vy_d * vy_d)
            vp_d = vp + (ae + 0.5 * vt2_mid * db) * dt
            r_new = r_m + 0.5 * (vp + vp_d) * dt

            if nuc > 0.0:
                vth_c = np.sqrt(KB * Tp / mi)
                e_c = np.exp(-nuc * dt)
                sig_c = vth_c * np.sqrt(max(0.0, 1.0 - e_c * e_c))
                vp_d = up + (vp_d - up) * e_c + sig_c * np.random.standard_normal()
                vx_d = vx_d * e_c + sig_c * np.random.standard_normal()
                vy_d = vy_d * e_c + sig_c * np.random.standard_normal()

            if dO > 0.0:
                sigO = np.sqrt(2.0 * dO * dt)
                dvx = sigO * np.random.standard_normal(); dvy = sigO * np.random.standard_normal()
                vt2_old = vx_d * vx_d + vy_d * vy_d
                vx_d += dvx; vy_d += dvy
                vt2_new = vx_d * vx_d + vy_d * vy_d
                vp_d += (vt2_new - vt2_old) / (2.0 * max(vpO - (vp_d - up), 0.15 * vA))
            if dP > 0.0:
                sigP = np.sqrt(2.0 * dP * dt)
                dvx = sigP * np.random.standard_normal(); dvy = sigP * np.random.standard_normal()
                vt2_old = vx_d * vx_d + vy_d * vy_d
                vx_d += dvx; vy_d += dvy
                vt2_new = vx_d * vx_d + vy_d * vy_d
                vp_d += (vt2_new - vt2_old) / (2.0 * max(vpP - (vp_d - up), 0.15 * vA))
            if dSH > 0.0:
                sigS = np.sqrt(2.0 * dSH * dt)
                vx_d += sigS * np.random.standard_normal(); vy_d += sigS * np.random.standard_normal()

            r_m, vp, vx, vy = r_new, vp_d, vx_d, vy_d
            if r_m >= rmax_m:
                n_escaped += 1
                break
            if r_m < r0_m:
                break

    return sum_t, sum_vp, sum_vp2, sum_vt2, sum_vp_vt2, sum_vp_E, n_escaped


@njit(parallel=True, cache=False)
def _run_langevin_mc_parallel(
    n_particles, seed,
    r_grid, a_ext_g, dlnB_g, up_g, Tp_g, nu_c_g, vA_g, Om_g,
    ampO_g, eta_O, ampP_g, eta_P, kstar_P,
    is_stochastic, stoch_xi_g, vth_profile_g, stoch_alpha, stoch_c1, stoch_c2,
    x_i, mi, dt, r_min, r_max, n_bins,
):
    n_threads = 2
    st_arr = np.zeros((n_threads, n_bins)); vp_arr = np.zeros((n_threads, n_bins))
    vp2_arr = np.zeros((n_threads, n_bins)); vt2_arr = np.zeros((n_threads, n_bins))
    vpvt2_arr = np.zeros((n_threads, n_bins)); vpE_arr = np.zeros((n_threads, n_bins))
    esc_arr = np.zeros(n_threads, dtype=np.int64)
    half = n_particles // 2
    for tid in prange(n_threads):
        np_loc = half if tid == 0 else (n_particles - half)
        st, svp, svp2, svt2, svpvt2, svpE, nesc = _run_langevin_mc_numba(
            np_loc, seed + tid * 10007,
            r_grid, a_ext_g, dlnB_g, up_g, Tp_g, nu_c_g, vA_g, Om_g,
            ampO_g, eta_O, ampP_g, eta_P, kstar_P,
            is_stochastic, stoch_xi_g, vth_profile_g, stoch_alpha, stoch_c1, stoch_c2,
            x_i, mi, dt, r_min, r_max, n_bins,
        )
        st_arr[tid] = st; vp_arr[tid] = svp; vp2_arr[tid] = svp2; vt2_arr[tid] = svt2
        vpvt2_arr[tid] = svpvt2; vpE_arr[tid] = svpE; esc_arr[tid] = nesc
    return (st_arr[0] + st_arr[1], vp_arr[0] + vp_arr[1], vp2_arr[0] + vp2_arr[1],
            vt2_arr[0] + vt2_arr[1], vpvt2_arr[0] + vpvt2_arr[1], vpE_arr[0] + vpE_arr[1],
            int(esc_arr[0] + esc_arr[1]))


def solve_langevin_1d3v(
    sp_name="O5+", model="C",
    P_ref_ms3=4.0e8, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
    is_stochastic=0, stoch_du_scale=1.0,
    stoch_Lperp_b_m=3.0e7, stoch_alpha=1.0 / 3.0, stoch_c1=2.09, stoch_c2=0.13,
    stoch_dv0_mode="wkb",
    coulomb_on=True, mirror_on=True,
    r_min=1.6, r_max=10.0, n_particles=25000, dt=3.0, n_bins=84, seed=42,
    vth_profile_r_Rs=None, vth_profile_ms=None,
):
    A, Z = SPECIES[sp_name]["A"], SPECIES[sp_name]["Z"]
    mi = A * MP
    x_i = Z / A
    r_grid = np.linspace(r_min, r_max, 256)
    bg = coronal_hole_background(r_grid, model=model)
    a_ext = -bg["g_ms2"] + (Z * QE / mi) * bg["Epar_Vm"]
    dlnB_abs = (np.abs(bg["dlnB_dr_Rs"]) / RSUN) if mirror_on else np.zeros_like(r_grid)
    nu_u, _, _, _ = coulomb_collision_rates(r_grid, sp_name, bg)
    nu_c = nu_u if coulomb_on else np.zeros_like(r_grid)
    ampO, ampP = build_wave_amplitude_profiles(bg, P_ref_ms3, model=model, eta_O=eta_O, f_P=f_P, eta_P=eta_P, kstar_P=kstar_P)
    L_perp = stoch_Lperp_b_m * np.sqrt((r_grid**2) * bg["f_r"])
    if stoch_dv0_mode == "chandran2010":
        du_L = chandran2010_dv0_ms(r_grid) * stoch_du_scale
    else:
        du_L = bg["v_wave_los_ms"] * np.sqrt(2.0) * stoch_du_scale
    stoch_xi = (du_L / (L_perp**stoch_alpha)) / ((x_i * bg["Omega_p"])**stoch_alpha)
    if vth_profile_r_Rs is not None and vth_profile_ms is not None:
        vth_g = np.interp(r_grid, vth_profile_r_Rs, vth_profile_ms)
    else:
        vth_g = np.sqrt(2.0 * KB * bg["Tp_K"] / mi)

    sum_t, sum_vp, sum_vp2, sum_vt2, _, _, n_esc = _run_langevin_mc_parallel(
        n_particles, seed, r_grid, a_ext, dlnB_abs, bg["up_ms"], bg["Tp_K"], nu_c, bg["vA_ms"], bg["Omega_p"],
        ampO, eta_O, ampP, eta_P, kstar_P, is_stochastic, stoch_xi, vth_g, stoch_alpha, stoch_c1, stoch_c2,
        x_i, mi, dt, r_min, r_max, n_bins,
    )
    r_bin = np.linspace(r_min + 0.5 * (r_max - r_min) / n_bins, r_max - 0.5 * (r_max - r_min) / n_bins, n_bins)
    bg_b = coronal_hole_background(r_bin, model=model)
    u_i = sum_vp / np.maximum(sum_t, 1e-30)
    vp2 = sum_vp2 / np.maximum(sum_t, 1e-30) - u_i**2
    vt2 = sum_vt2 / np.maximum(sum_t, 1e-30)
    Tpar_MK = (mi * np.maximum(vp2, 0.0) / KB) / 1e6
    Tperp_MK = (0.5 * mi * np.maximum(vt2, 0.0) / KB) / 1e6
    V1e_pos_kms = np.sqrt(np.maximum(vt2, 0.0) + bg_b["v_wave_los_ms"]**2) / 1e3
    return {
        "r_Rs": r_bin, "u_kms": u_i / 1e3, "up_kms": bg_b["up_ms"] / 1e3,
        "Tpar_MK": Tpar_MK, "Tperp_MK": Tperp_MK,
        "anisotropy": Tperp_MK / np.maximum(Tpar_MK, 1e-6),
        "wperp_kms": np.sqrt(np.maximum(vt2, 0.0)) / 1e3, "V1e_kms": V1e_pos_kms,
        "B_T": bg_b["B_T"], "esc_frac": n_esc / n_particles, "model": model,
    }


# ======================================================================
# FULL CRANMER ET AL. (2008) UVCS LINE-OF-SIGHT FORWARD MODEL (NUMBA)
# ======================================================================
@njit(cache=False)
def _c99_superradial_delta(r_Rs, theta_rad, fmax):
    """Exact self-similar Kopp-Holzer coronal-hole tilt angle delta(r, theta) (Cranmer+99, Cranmer+08 Fig. 2c)."""
    R1 = 1.5; sig1 = 0.6
    e_num = np.exp((1.0 - r_Rs) / sig1)
    e_den = np.exp((R1 - r_Rs) / sig1)
    f_r = 1.0 + (fmax - 1.0) * (1.0 - e_num) / (1.0 + e_den)
    df_dr = (fmax - 1.0) * (e_num * (1.0 + e_den) + (1.0 - e_num) * e_den) / (sig1 * (1.0 + e_den)**2)
    cT = max(-0.999999, min(0.999999, 1.0 - C0_CH * f_r))
    Theta_ch = np.arccos(cT)
    dTheta_dr = C0_CH * df_dr / max(np.sin(Theta_ch), 1e-12)
    return np.arctan(r_Rs * theta_rad * (dTheta_dr / Theta_ch))


@njit(parallel=True, cache=False)
def _los_profiles_numba(
    z_arr, x_grid, v_grid, r_m, u_m, wp_m, wa_m,
    ne2d, Te2d, vw2d, f2d, fmax,
    geom_flag, dens_flag, em_mode, mu_nodes, mu_w, phi_nodes,
):
    """
    Synthesize LOS-integrated O VI 1032 A line profiles (and 1032/1037 intensity ratio R):
      geom_flag: 0 = radial field (delta = 0), 1 = C99 super-radial tilt delta(r, theta)
      dens_flag: 0 = constant frozen-in ion fraction (n_1 ~ n_e), 1 = 1D flux-conserving n_1 ~ 1/(u*r^2*f)
      em_mode:   0 = full Cranmer+08 (collisional Eq. 4 + bivariate-Gaussian Doppler-dimmed radiative Eq. 3
                     for 1032 & 1037 incl. C II 1037.02/1036.34 pumping),
                 1 = simple ne^2, 2 = simple ne^2*q12(Te), 3 = simple ne*ni_flux*q12(Te), 4 = simple ne/r^2
    """
    Nz = len(z_arr); Nx = len(x_grid); Nv = len(v_grid)
    dx = x_grid[1] - x_grid[0]
    dphi = 2.0 * np.pi / len(phi_nodes)
    profs = np.zeros((Nz, Nv))
    R_arr = np.zeros(Nz)
    fcoll32 = np.zeros(Nz)
    fcoll37 = np.zeros(Nz)

    for iz in prange(Nz):
        z0 = z_arr[iz]
        Ic32 = 0.0; Ir32 = 0.0; Ic37 = 0.0; Ir37 = 0.0
        ic0 = Nx // 2
        u0_ref = max(np.interp(z0, r_m, u_m), 10.0)
        ne0_ref = ne2d[iz, ic0]; f0_ref = f2d[iz, ic0]

        for ix in range(Nx):
            xv = x_grid[ix]
            r = np.sqrt(z0 * z0 + xv * xv)
            u_loc = np.interp(r, r_m, u_m)
            wp_loc = np.interp(r, r_m, wp_m)
            wa_loc = np.interp(r, r_m, wa_m)
            ne_loc = ne2d[iz, ix]; Te_loc = Te2d[iz, ix]; vw_loc = vw2d[iz, ix]; f_loc = f2d[iz, ix]
            tlog = np.log10(max(Te_loc, 1e4))
            q12 = 10.0**(-0.22117 * tlog * tlog + 2.4565 * tlog - 14.695)

            th = np.arctan2(xv, z0)
            psi = th + (_c99_superradial_delta(r, th, fmax) if geom_flag == 1 else 0.0)
            bx = np.sin(psi); bz = np.cos(psi)
            wperp_tot2 = wp_loc * wp_loc + vw_loc * vw_loc
            wpar2 = wa_loc * wa_loc
            Wxx = max(wpar2 * bx * bx + wperp_tot2 * bz * bz, 100.0)
            v0 = u_loc * bx

            if em_mode > 0:
                if em_mode == 1:
                    wt = ne_loc * ne_loc
                elif em_mode == 2:
                    wt = ne_loc * ne_loc * q12
                elif em_mode == 3:
                    wt = ne_loc * q12 / (max(u_loc, 10.0) * r * r * f_loc)
                else:
                    wt = ne_loc / (r * r)
                inv_s = 1.0 / np.sqrt(np.pi * Wxx)
                for iv in range(Nv):
                    dv = v_grid[iv] - v0
                    profs[iz, iv] += wt * dx * inv_s * np.exp(-(dv * dv) / Wxx)
                continue

            if dens_flag == 0:
                n1 = ne_loc
            else:
                n1 = ne0_ref * (u0_ref * z0 * z0 * f0_ref) / (max(u_loc, 10.0) * r * r * f_loc)

            jc32 = (1.0 / (4.0 * np.pi)) * q12 * ne_loc * n1
            Ic32 += jc32 * dx
            Ic37 += 0.5 * jc32 * dx
            inv_s = 1.0 / np.sqrt(np.pi * Wxx)
            for iv in range(Nv):
                dv = v_grid[iv] - v0
                profs[iz, iv] += jc32 * dx * inv_s * np.exp(-(dv * dv) / Wxx)

            sth = np.sin(th); cth = np.cos(th)
            mu_min = np.sqrt(max(0.0, 1.0 - 1.0 / (r * r)))
            half_m = 0.5 * (1.0 - mu_min); mid_m = 0.5 * (1.0 + mu_min)
            for jm in range(len(mu_nodes)):
                mu = half_m * mu_nodes[jm] + mid_m
                dmu = half_m * mu_w[jm]
                st = np.sqrt(max(0.0, 1.0 - mu * mu))
                for jp in range(len(phi_nodes)):
                    cph = np.cos(phi_nodes[jp])
                    nx_i = mu * sth + st * cph * cth
                    nz_i = mu * cth - st * cph * sth
                    bn = bx * nx_i + bz * nz_i
                    xn = nx_i
                    mu_n = u_loc * bn
                    Wnn = wpar2 * bn * bn + wperp_tot2 * (1.0 - bn * bn)
                    Wxn = wpar2 * bx * bn + wperp_tot2 * (xn - bx * bn)
                    wt_om = dmu * dphi

                    # O VI 1031.93 A resonant scattering
                    p32 = ((11.0 + 3.0 * xn * xn) / 12.0) / (4.0 * np.pi)
                    Wtot = Wnn + 29.3 * 29.3
                    D32 = (1031.93e-8 * I_DISK_1032 / (np.sqrt(np.pi * Wtot) * 1e5)) * np.exp(-(mu_n * mu_n) / Wtot)
                    jr32 = n1 * PREF_ATOM * F12_1032 * wt_om * p32 * D32 * dx
                    Ir32 += jr32
                    if jr32 > 1e-25 * max(jc32 * dx, 1e-30):
                        v0_r = v0 - (Wxn / Wtot) * mu_n
                        Wxx_r = max(Wxx - (Wxn * Wxn) / Wtot, 100.0)
                        inv_sr = 1.0 / np.sqrt(np.pi * Wxx_r)
                        for iv in range(Nv):
                            dv = v_grid[iv] - v0_r
                            profs[iz, iv] += jr32 * inv_sr * np.exp(-(dv * dv) / Wxx_r)

                    # O VI 1037.62 A self + C II 1037.02 & 1036.34 A Doppler pumping
                    p37 = 1.0 / (4.0 * np.pi)
                    Wt0 = Wnn + 29.3 * 29.3
                    val37 = (1037.62e-8 * (0.500 * I_DISK_1032) / (np.sqrt(np.pi * Wt0) * 1e5)) * np.exp(-(mu_n * mu_n) / Wt0)
                    Wt1 = Wnn + 20.8 * 20.8
                    vo1 = C_KMS * (1037.62 - 1037.02) / 1037.62
                    val37 += (1037.62e-8 * (0.214 * I_DISK_1032) / (np.sqrt(np.pi * Wt1) * 1e5)) * np.exp(-((mu_n - vo1)**2) / Wt1)
                    vo2 = C_KMS * (1037.62 - 1036.34) / 1037.62
                    val37 += (1037.62e-8 * (0.171 * I_DISK_1032) / (np.sqrt(np.pi * Wt1) * 1e5)) * np.exp(-((mu_n - vo2)**2) / Wt1)
                    Ir37 += n1 * PREF_ATOM * F12_1037 * wt_om * p37 * val37 * dx

        if em_mode == 0:
            R_arr[iz] = (Ic32 + Ir32) / max(Ic37 + Ir37, 1e-30)
            fcoll32[iz] = Ic32 / max(Ic32 + Ir32, 1e-30)
            fcoll37[iz] = Ic37 / max(Ic37 + Ir37, 1e-30)
    return profs, R_arr, fcoll32, fcoll37


@njit(parallel=True, cache=False)
def _los_exact_vdf_coll_numba(z_arr, x_grid, v_grid, r_m, G_norm, vp_kms, vt_kms, ne2d, Te2d, vw2d, fmax, geom_flag):
    """Exact non-Maxwellian kinetic VDF G(r, v_par, v_perp) collisional LOS projection (convolved with wave Gaussian)."""
    Nz = len(z_arr); Nx = len(x_grid); Nv = len(v_grid)
    Nr, Nvp, Nvt = G_norm.shape
    dx = x_grid[1] - x_grid[0]
    profs = np.zeros((Nz, Nv))
    Nphi = 12
    cphis = np.cos((np.arange(Nphi) + 0.5) * np.pi / Nphi)
    for iz in prange(Nz):
        z0 = z_arr[iz]
        for ix in range(Nx):
            xv = x_grid[ix]; r = np.sqrt(z0 * z0 + xv * xv)
            ne_loc = ne2d[iz, ix]; Te_loc = Te2d[iz, ix]; vw_loc = vw2d[iz, ix]
            tlog = np.log10(max(Te_loc, 1e4))
            q12 = 10.0**(-0.22117 * tlog * tlog + 2.4565 * tlog - 14.695)
            wt_x = ne_loc * ne_loc * q12 * dx
            th = np.arctan2(xv, z0)
            psi = th + (_c99_superradial_delta(r, th, fmax) if geom_flag == 1 else 0.0)
            bx = np.sin(psi); bz = np.cos(psi)
            W_w = max((vw_loc * bz)**2, 400.0)
            inv_sw = 1.0 / np.sqrt(np.pi * W_w)
            ir = 0; wr = 0.0
            if r >= r_m[Nr - 1]:
                ir = Nr - 2; wr = 1.0
            elif r > r_m[0]:
                for k in range(Nr - 1):
                    if r_m[k] <= r <= r_m[k + 1]:
                        ir = k; wr = (r - r_m[k]) / (r_m[k + 1] - r_m[k]); break
            for ip in range(Nvp):
                vp = vp_kms[ip]
                for it in range(Nvt):
                    gval = (1.0 - wr) * G_norm[ir, ip, it] + wr * G_norm[ir + 1, ip, it]
                    if gval < 1e-9:
                        continue
                    vt = vt_kms[it]
                    wcell = wt_x * gval / Nphi
                    for jf in range(Nphi):
                        v0 = vp * bx + vt * cphis[jf] * bz
                        for iv in range(Nv):
                            dv = v_grid[iv] - v0
                            if abs(dv) < 4.0 * np.sqrt(W_w):
                                profs[iz, iv] += wcell * inv_sw * np.exp(-(dv * dv) / W_w)
    return profs


# Precomputed LOS grids & background caches for fast evaluation across all 14 Table 1 heights
_LOS_CACHE = {}

def _get_los_grid_cache(model_bg="C", x_max=12.0, nx=241):
    key = (model_bg, float(x_max), int(nx))
    if key in _LOS_CACHE:
        return _LOS_CACHE[key]
    r_obs = np.array([row[0] for row in CRANMER2008_TABLE1])
    x_grid = np.linspace(-x_max, x_max, nx)
    v_grid = np.linspace(-2000.0, 2000.0, 251)
    mu_nodes, mu_w = np.polynomial.legendre.leggauss(6)
    phi_nodes = np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False)
    ne2d = np.zeros((len(r_obs), nx)); Te2d = np.zeros_like(ne2d)
    vw2d = np.zeros_like(ne2d); f2d = np.zeros_like(ne2d)
    for iz, z0 in enumerate(r_obs):
        bg = coronal_hole_background(np.hypot(z0, x_grid), model=model_bg)
        ne2d[iz] = bg["ne_m3"] * 1e-6
        Te2d[iz] = bg["Te_K"]
        vw2d[iz] = bg["v_wave_los_ms"] / 1e3
        f2d[iz] = bg["f_r"]
    val = (r_obs, x_grid, v_grid, mu_nodes, mu_w, phi_nodes, ne2d, Te2d, vw2d, f2d)
    _LOS_CACHE[key] = val
    return val


def _fit_gauss_widths(profs, v_grid):
    Nz = profs.shape[0]
    Vf = np.zeros(Nz); Vrms = np.zeros(Nz); gres = np.zeros(Nz)
    for iz in range(Nz):
        p = profs[iz] / max(np.max(profs[iz]), 1e-30)
        v2 = np.sum(p * v_grid**2) / max(np.sum(p), 1e-30)
        v_guess = max(50.0, min(1500.0, float(np.sqrt(2.0 * v2))))
        try:
            popt, _ = curve_fit(lambda v, A, V: A * np.exp(-(v / V)**2), v_grid, p, p0=[1.0, v_guess], maxfev=4000)
            Vf[iz] = abs(float(popt[1]))
            gres[iz] = float(np.sqrt(np.mean((p - popt[0] * np.exp(-(v_grid / popt[1])**2))**2)))
        except Exception:
            Vf[iz] = v_guess
            gres[iz] = 0.0
        Vrms[iz] = float(np.sqrt(2.0 * v2))
    return Vf, Vrms, gres


def evaluate_los_single_mode(sol_o5, model_bg="C", geom_flag=1, dens_flag=0, em_mode=0, x_max=12.0, nx=241):
    r_obs, x_grid, v_grid, mu_nodes, mu_w, phi_nodes, ne2d, Te2d, vw2d, f2d = _get_los_grid_cache(model_bg, x_max, nx)
    v_obs = np.array([row[1] for row in CRANMER2008_TABLE1])
    dv_obs = np.array([row[2] for row in CRANMER2008_TABLE1])
    R_obs = np.array([row[3] for row in CRANMER2008_TABLE1])
    dR_obs = np.array([row[4] for row in CRANMER2008_TABLE1])

    mO = 16.0 * MP
    wa_m = np.sqrt(2.0 * KB * np.maximum(sol_o5["Tpar_MK"], 1e-4) * 1e6 / mO) / 1e3
    fmax = 6.5 if model_bg == "C" else 5.0
    profs, R_mod, fcoll32, fcoll37 = _los_profiles_numba(
        r_obs, x_grid, v_grid, sol_o5["r_Rs"], sol_o5["u_kms"], sol_o5["wperp_kms"], wa_m,
        ne2d, Te2d, vw2d, f2d, fmax, geom_flag, dens_flag, em_mode, mu_nodes, mu_w, phi_nodes,
    )
    Vf, Vrms, gres = _fit_gauss_widths(profs, v_grid)
    chi2_V = float(np.sum(((Vf - v_obs) / dv_obs)**2))
    chi2_Vrms = float(np.sum(((Vrms - v_obs) / dv_obs)**2))
    rms_V = float(np.sqrt(np.mean((Vf - v_obs)**2)))
    chi2_R = float(np.sum(((R_mod - R_obs) / dR_obs)**2)) if em_mode == 0 else None
    return {
        "chi2_V_14pts": round(chi2_V, 2),
        "chi2_V_red_13dof": round(chi2_V / 13.0, 2),
        "chi2_Vrms_red_13dof": round(chi2_Vrms / 13.0, 2),
        "rms_V1e_kms": round(rms_V, 1),
        "max_gauss_shape_rms": round(float(np.max(gres)), 4),
        "chi2_R_14pts": round(chi2_R, 2) if chi2_R is not None else None,
        "chi2_R_red_14dof": round(chi2_R / 14.0, 2) if chi2_R is not None else None,
        "V1e_fit_14pts_kms": [round(float(x), 1) for x in Vf],
        "R_mod_14pts": [round(float(x), 3) for x in R_mod] if em_mode == 0 else None,
        "fcoll32_14pts": [round(float(x), 3) for x in fcoll32] if em_mode == 0 else None,
    }


def uvcs_los_metrics(sol_o5, model_bg="C", include_sensitivity=True, x_max=12.0, nx=241):
    """
    Complete UVCS evaluation: headline full Cranmer+08 C99 LOS forward model + optional sensitivity
    matrix across radial geometry, flux-conserving density, four simple emissivity weights, and
    single-radius plane-of-sky comparison, plus radial physical snapshots.
    """
    headline = evaluate_los_single_mode(sol_o5, model_bg, geom_flag=1, dens_flag=0, em_mode=0, x_max=x_max, nx=nx)

    r_obs = np.array([row[0] for row in CRANMER2008_TABLE1])
    v_obs = np.array([row[1] for row in CRANMER2008_TABLE1])
    dv_obs = np.array([row[2] for row in CRANMER2008_TABLE1])
    v_pos = np.interp(r_obs, sol_o5["r_Rs"], sol_o5["V1e_kms"])
    chi2_pos = float(np.sum(((v_pos - v_obs) / dv_obs)**2))

    sens = None
    if include_sensitivity:
        sens = {
            "C99_full_constfrac": headline["chi2_V_red_13dof"],
            "radial_full_constfrac": evaluate_los_single_mode(sol_o5, model_bg, 0, 0, 0, x_max, nx)["chi2_V_red_13dof"],
            "C99_full_fluxcons": evaluate_los_single_mode(sol_o5, model_bg, 1, 1, 0, x_max, nx)["chi2_V_red_13dof"],
            "radial_ne2": evaluate_los_single_mode(sol_o5, model_bg, 0, 0, 1, x_max, nx)["chi2_V_red_13dof"],
            "radial_ne2_q12": evaluate_los_single_mode(sol_o5, model_bg, 0, 0, 2, x_max, nx)["chi2_V_red_13dof"],
            "radial_ne_ni_flux": evaluate_los_single_mode(sol_o5, model_bg, 0, 0, 3, x_max, nx)["chi2_V_red_13dof"],
            "radial_ne_over_r2": evaluate_los_single_mode(sol_o5, model_bg, 0, 0, 4, x_max, nx)["chi2_V_red_13dof"],
            "plane_of_sky_single_r": round(chi2_pos / 13.0, 2),
        }

    # Physical snapshots at r = 1.80, 2.10, 2.56, 3.07, 3.63 Rs (and corresponding LOS V_1/e at nearest Table 1 heights)
    snap = {}
    z_idx_map = {2.10: 1, 2.56: 4, 3.07: 9, 3.63: 13}
    for rr in [1.8, 2.1, 2.56, 3.07, 3.63]:
        u_r = float(np.interp(rr, sol_o5["r_Rs"], sol_o5["u_kms"]))
        up_r = float(np.interp(rr, sol_o5["r_Rs"], sol_o5["up_kms"]))
        d = {
            "u_kms": round(u_r, 1),
            "up_kms": round(up_r, 1),
            "u_over_up": round(u_r / max(up_r, 1e-6), 3),
            "Tperp_MK": round(float(np.interp(rr, sol_o5["r_Rs"], sol_o5["Tperp_MK"])), 1),
            "Tpar_MK": round(float(np.interp(rr, sol_o5["r_Rs"], sol_o5["Tpar_MK"])), 1),
            "RT_perp_par": round(float(np.interp(rr, sol_o5["r_Rs"], sol_o5["anisotropy"])), 2),
            "V1e_pos_kms": round(float(np.interp(rr, sol_o5["r_Rs"], sol_o5["V1e_kms"])), 1),
        }
        if rr in z_idx_map:
            d["V1e_los_C99_kms"] = headline["V1e_fit_14pts_kms"][z_idx_map[rr]]
            d["R_los_C99"] = headline["R_mod_14pts"][z_idx_map[rr]]
        snap[f"{rr:.2f}Rs"] = d

    return {
        "los_C99_full": headline,
        "los_sensitivity_chi2_red_13dof": sens,
        "plane_of_sky_chi2_red_13dof": round(chi2_pos / 13.0, 2),
        "snapshots": snap,
    }


# ======================================================================
# VALIDATION, LOS BENCHMARK, & CONVERGENCE SUITE
# ======================================================================
def run_validation_and_convergence():
    res = {}

    # --- 1. Exact Adiabatic CGL Magnetic-Moment & Energy Conservation Test (Langevin MC) ---
    r_ad = np.linspace(1.5, 3.5, 64)
    bg_ad = coronal_hole_background(r_ad, model="C")
    A, Z = 16.0, 5.0; mi = A * MP
    zero_arr = np.zeros_like(r_ad)
    dlnB_ad = np.abs(bg_ad["dlnB_dr_Rs"]) / RSUN
    up_ad = np.full_like(r_ad, 350.0e3)
    Tp_ad = np.full_like(r_ad, 60.0e6)
    st, svp, svp2, svt2, svp_vt2, svp_E, _ = _run_langevin_mc_numba(
        60000, 101, r_ad, zero_arr, dlnB_ad, up_ad, Tp_ad, zero_arr, bg_ad["vA_ms"], bg_ad["Omega_p"],
        zero_arr, 3.0, zero_arr, 1.5, 0.8, 0, zero_arr, np.full_like(r_ad, 2e5), 1.0 / 3.0, 2.09, 0.13,
        Z / A, mi, 0.4, 1.5, 3.5, 40,
    )
    r_b = np.linspace(1.525, 3.475, 40)
    B_b = coronal_hole_background(r_b, model="C")["B_T"]
    vt2_b = svt2 / st
    mu_flux_b = (svp_vt2 / svp) / B_b
    E_flux_b = svp_E / svp
    mu_drift = float(abs(mu_flux_b[-4] - mu_flux_b[3]) / mu_flux_b[3])
    E_drift = float(abs(E_flux_b[-4] - E_flux_b[3]) / E_flux_b[3])
    res["limit1_adiabatic_cgl_langevin"] = {
        "B_ratio_1p7_to_3p3Rs": round(float(B_b[3] / B_b[-4]), 2),
        "Tperp_ratio_1p7_to_3p3Rs": round(float(vt2_b[3] / vt2_b[-4]), 2),
        "mu_flux_rel_drift": round(mu_drift, 6),
        "energy_flux_rel_drift": round(E_drift, 6),
        "status": "PASS" if (mu_drift < 1.5e-3 and E_drift < 1.5e-3) else "FAIL",
    }
    print(f"  Limit 1 (Adiabatic CGL mirror): mu drift={mu_drift:.2e}, E drift={E_drift:.2e} -> {res['limit1_adiabatic_cgl_langevin']['status']}", flush=True)

    # --- 2. Exact Homogeneous Coulomb Relaxation (FP-PDE) ---
    nu_test = 0.02; Tp_test = 2.0e6; u_test = 100.0e3; t_rel = 40.0
    u_ex = u_test + (200e3 - u_test) * np.exp(-nu_test * t_rel)
    Tpar_ex = 2.0 + (20.0 - 2.0) * np.exp(-2.0 * nu_test * t_rel)
    Tperp_ex = 2.0 + (80.0 - 2.0) * np.exp(-2.0 * nu_test * t_rel)
    ou_conv = []
    for Nvp_t, Nvt_t, dt_t in [(64, 48, 0.25), (128, 96, 0.125), (256, 192, 0.10)]:
        vp_t = np.linspace(-250e3, 650e3, Nvp_t); dvp_t = vp_t[1] - vp_t[0]
        vt_t = np.linspace(0.5 * 800e3 / Nvt_t, 800e3 - 0.5 * 800e3 / Nvt_t, Nvt_t); dvt_t = vt_t[1] - vt_t[0]
        VP, VT = np.meshgrid(vp_t, vt_t, indexing="ij")
        vth_p0 = np.sqrt(KB * 20e6 / mi); vth_t0 = np.sqrt(KB * 80e6 / mi)
        G0 = np.zeros((2, Nvp_t, Nvt_t))
        g_init = VT * np.exp(-0.5 * (((VP - 200e3) / vth_p0)**2 + (VT / vth_t0)**2))
        g_init /= np.sum(g_init) * dvp_t * dvt_t
        G0[0] = g_init; G0[1] = g_init
        G_out = _step_fp_pde_numba(
            G0.copy(), np.full(2, 1e6 * RSUN), vp_t, dvp_t, vt_t, dvt_t,
            np.zeros(2), np.zeros(2), np.full(2, u_test), np.full(2, Tp_test), np.full(2, nu_test),
            np.full(2, 2e6), np.full(2, 3e3), np.zeros(2), 3.0, np.zeros(2), 1.5, 0.8, 0, np.zeros(2),
            1.0 / 3.0, 2.09, 0.13,
            Z / A, mi, dt_t, int(round(t_rel / dt_t)), g_init,
        )
        g1 = G_out[1]
        n1 = np.sum(g1) * dvp_t * dvt_t
        u1 = np.sum(g1 * vp_t[:, None]) * dvp_t * dvt_t / n1
        Tpar1 = (mi * np.sum(g1 * (vp_t[:, None] - u1)**2) * dvp_t * dvt_t / n1) / KB / 1e6
        Tperp1 = (0.5 * mi * np.sum(g1 * vt_t[None, :]**2) * dvp_t * dvt_t / n1) / KB / 1e6
        ou_conv.append({
            "grid": f"{Nvp_t}x{Nvt_t}",
            "mass_err": float(abs(n1 - 1.0)),
            "u_kms": round(u1 / 1e3, 3), "Tpar_MK": round(Tpar1, 3), "Tperp_MK": round(Tperp1, 3),
            "rel_errs": [round(abs(u1 - u_ex) / u_ex, 5), round(abs(Tpar1 - Tpar_ex) / Tpar_ex, 5), round(abs(Tperp1 - Tperp_ex) / Tperp_ex, 5)],
        })
    res["limit2_coulomb_relaxation_fp"] = {
        "exact": {"u_kms": round(u_ex / 1e3, 3), "Tpar_MK": round(Tpar_ex, 3), "Tperp_MK": round(Tperp_ex, 3)},
        "grid_convergence": ou_conv,
        "status": "PASS" if max(ou_conv[-1]["rel_errs"]) < 0.015 else "FAIL",
    }
    print(f"  Limit 2 (Coulomb OU relaxation, FP-PDE 256x192): rel_errs={ou_conv[-1]['rel_errs']} -> {res['limit2_coulomb_relaxation_fp']['status']}", flush=True)

    # --- 2b. LOS Forward-Model Benchmark against Cranmer+08 §4.4 (Model CCC at z=3.09 Rs) & Fig. 2c ---
    r_chk = np.linspace(1.5, 15.0, 200)
    bg_chk = coronal_hole_background(r_chk, "C")
    bg_309 = coronal_hole_background(np.array([3.09]), "C")
    x_b = np.linspace(-15.0, 15.0, 301)
    v_b = np.linspace(-2000.0, 2000.0, 251)
    mu_n, mu_w = np.polynomial.legendre.leggauss(6)
    phi_n = np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False)
    bg_los = coronal_hole_background(np.hypot(3.09, x_b), "C")
    ccc_bench = []
    for RT_b in [5.0, 7.0, 10.0]:
        u_b = 508.0 * (bg_chk["up_ms"] / bg_309["up_ms"][0])
        wp_b = np.full_like(r_chk, 541.0)
        wa_b = wp_b / np.sqrt(RT_b)
        pr_b, R_b, fc32_b, fc37_b = _los_profiles_numba(
            np.array([3.09]), x_b, v_b, r_chk, u_b, wp_b, wa_b,
            (bg_los["ne_m3"] * 1e-6)[None, :], bg_los["Te_K"][None, :],
            np.zeros((1, len(x_b))), bg_los["f_r"][None, :], 6.5, 1, 0, 0, mu_n, mu_w, phi_n,
        )
        Vf_b, _, _ = _fit_gauss_widths(pr_b, v_b)
        ccc_bench.append({
            "RT": RT_b,
            "fcoll_1032_pct": round(float(100.0 * fc32_b[0]), 1),
            "fcoll_1037_pct": round(float(100.0 * fc37_b[0]), 1),
            "R_1032_1037": round(float(R_b[0]), 3),
            "V1e_fit_kms": round(float(Vf_b[0]), 1),
        })
    delta_peak_25 = max(float(np.rad2deg(_c99_superradial_delta(np.hypot(2.5, xx), np.arctan2(xx, 2.5), 6.5))) for xx in np.linspace(0.0, 6.0, 61))
    res["los_forward_model_cranmer2008_benchmark"] = {
        "c99_peak_tilt_deg_at_z2p5Rs": round(delta_peak_25, 2),
        "cranmer2008_modelCCC_z3p09_ref": {"fcoll_1032_pct": 90.7, "fcoll_1037_pct": 47.0, "obs_R": 0.957, "obs_V1e_kms": 690.0},
        "reproduced_vs_RT": ccc_bench,
    }
    print(f"  LOS Benchmark (C99 delta_peak={delta_peak_25:.2f} deg; Model CCC @ 3.09 Rs):", ccc_bench, flush=True)

    # --- 3. Full Inhomogeneous Cross-Code Verification at LOS-Fitted Operating Point (P_ref = 4.0e8) ---
    P_bench = 4.0e8
    t0 = time.time()
    fp_bench = solve_fp_radial_2v("O5+", "C", P_ref_ms3=P_bench, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
                                  n_inner=40, n_outer=20, Nvp=48, Nvt=44, t_total_s=22000.0)
    t_fp = time.time() - t0
    t0 = time.time()
    mc_bench = solve_langevin_1d3v("O5+", "C", P_ref_ms3=P_bench, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
                                   r_min=1.6, r_max=10.0, n_particles=40000, dt=2.5, n_bins=84, seed=7)
    t_mc = time.time() - t0
    los_fp_b = evaluate_los_single_mode(fp_bench, "C", 1, 0, 0)
    los_mc_b = evaluate_los_single_mode(mc_bench, "C", 1, 0, 0)
    cmp_rows = []
    for rr in [2.1, 2.5, 3.0, 3.5, 5.0]:
        u_fp = float(np.interp(rr, fp_bench["r_Rs"], fp_bench["u_kms"]))
        u_mc = float(np.interp(rr, mc_bench["r_Rs"], mc_bench["u_kms"]))
        Tp_fp = float(np.interp(rr, fp_bench["r_Rs"], fp_bench["Tperp_MK"]))
        Tp_mc = float(np.interp(rr, mc_bench["r_Rs"], mc_bench["Tperp_MK"]))
        Ta_fp = float(np.interp(rr, fp_bench["r_Rs"], fp_bench["Tpar_MK"]))
        Ta_mc = float(np.interp(rr, mc_bench["r_Rs"], mc_bench["Tpar_MK"]))
        cmp_rows.append({
            "r_Rs": rr,
            "u_FP_vs_MC_kms": [round(u_fp, 1), round(u_mc, 1)],
            "Tperp_FP_vs_MC_MK": [round(Tp_fp, 1), round(Tp_mc, 1)],
            "Tpar_FP_vs_MC_MK": [round(Ta_fp, 1), round(Ta_mc, 1)],
            "u_rel_diff_pct": round(abs(u_fp - u_mc) / max(u_mc, 1.0) * 100.0, 2),
            "Tperp_rel_diff_pct": round(abs(Tp_fp - Tp_mc) / max(Tp_mc, 1.0) * 100.0, 2),
        })
    res["limit3_cross_code_FP_vs_LangevinMC"] = {
        "P_ref_ms3": P_bench, "r_domain_Rs": [1.6, 10.0],
        "runtime_FP_s": round(t_fp, 2), "runtime_MC_40k_s": round(t_mc, 2),
        "mc_escape_frac": round(float(mc_bench["esc_frac"]), 4),
        "los_chi2_V_red_FP_vs_MC": [los_fp_b["chi2_V_red_13dof"], los_mc_b["chi2_V_red_13dof"]],
        "los_chi2_R_red_FP_vs_MC": [los_fp_b["chi2_R_red_14dof"], los_mc_b["chi2_R_red_14dof"]],
        "comparison": cmp_rows,
    }
    print(f"  Limit 3 (Cross-code FP [{t_fp:.1f}s] vs MC 40k [{t_mc:.1f}s], esc={mc_bench['esc_frac']:.3f}): LOS chi2/13={los_fp_b['chi2_V_red_13dof']}/{los_mc_b['chi2_V_red_13dof']}", flush=True)
    for c in cmp_rows:
        print("   ", c, flush=True)

    # --- 3b. Exact Non-Maxwellian Kinetic VDF vs Bi-Maxwellian Collisional LOS Check ---
    r_obs, x_grid, v_grid, mu_nodes, mu_w, phi_nodes, ne2d, Te2d, vw2d, f2d = _get_los_grid_cache("C", 12.0, 241)
    v_obs = np.array([row[1] for row in CRANMER2008_TABLE1]); dv_obs = np.array([row[2] for row in CRANMER2008_TABLE1])
    wa_b = np.sqrt(2.0 * KB * fp_bench["Tpar_MK"] * 1e6 / (16.0 * MP)) / 1e3
    profs_bm_coll, _, _, _ = _los_profiles_numba(
        r_obs, x_grid, v_grid, fp_bench["r_Rs"], fp_bench["u_kms"], fp_bench["wperp_kms"], wa_b,
        ne2d, Te2d, vw2d, f2d, 6.5, 1, 0, 2, mu_nodes, mu_w, phi_nodes,
    )
    G_norm = fp_bench["G"] / np.maximum(np.sum(fp_bench["G"], axis=(1, 2), keepdims=True), 1e-30)
    profs_vdf_coll = _los_exact_vdf_coll_numba(
        r_obs, x_grid, v_grid, fp_bench["r_Rs"], G_norm, fp_bench["vpar_arr"] / 1e3, fp_bench["vperp_arr"] / 1e3,
        ne2d, Te2d, vw2d, 6.5, 1,
    )
    Vf_bm, _, _ = _fit_gauss_widths(profs_bm_coll, v_grid)
    Vf_vdf, _, _ = _fit_gauss_widths(profs_vdf_coll, v_grid)
    res["exact_vdf_vs_bimaxwellian_collisional_los"] = {
        "chi2_red_bimax_coll": round(float(np.sum(((Vf_bm - v_obs) / dv_obs)**2) / 13.0), 2),
        "chi2_red_exact_vdf_coll": round(float(np.sum(((Vf_vdf - v_obs) / dv_obs)**2) / 13.0), 2),
        "max_rel_V1e_diff_pct": round(float(np.max(np.abs(Vf_vdf - Vf_bm) / Vf_bm) * 100.0), 2),
        "mean_rel_V1e_diff_pct": round(float(np.mean(np.abs(Vf_vdf - Vf_bm) / Vf_bm) * 100.0), 2),
        "sample_z_2p07_2p56_3p07_3p63_bimax": [round(float(Vf_bm[i]), 1) for i in (0, 4, 9, 13)],
        "sample_z_2p07_2p56_3p07_3p63_exact_vdf": [round(float(Vf_vdf[i]), 1) for i in (0, 4, 9, 13)],
    }
    print("  Exact VDF vs bi-Max collisional LOS:", res["exact_vdf_vs_bimaxwellian_collisional_los"], flush=True)

    # --- 3c. Steady-State, Inlet, Outer-Domain, & LOS x_max Sensitivity ---
    fp_30ks = solve_fp_radial_2v("O5+", "C", P_ref_ms3=P_bench, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
                                 n_inner=40, n_outer=20, Nvp=48, Nvt=44, t_total_s=30000.0)
    fp_r145 = solve_fp_radial_2v("O5+", "C", P_ref_ms3=P_bench, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
                                 r_min=1.45, n_inner=44, n_outer=20, Nvp=48, Nvt=44, t_total_s=24000.0)
    fp_rmax12 = solve_fp_radial_2v("O5+", "C", P_ref_ms3=P_bench, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
                                   r_max=12.0, n_inner=40, n_outer=24, Nvp=48, Nvt=44, t_total_s=26000.0)
    los_x10 = evaluate_los_single_mode(fp_bench, "C", 1, 0, 0, x_max=10.0, nx=201)
    los_x15 = evaluate_los_single_mode(fp_rmax12, "C", 1, 0, 0, x_max=15.0, nx=301)
    los_30ks = evaluate_los_single_mode(fp_30ks, "C", 1, 0, 0)
    los_r145 = evaluate_los_single_mode(fp_r145, "C", 1, 0, 0)
    res["steady_state_domain_and_los_cutoff_sensitivity"] = {
        "u_3Rs_22ks_vs_30ks_vs_r145_kms": [
            round(float(np.interp(3.0, fp_bench["r_Rs"], fp_bench["u_kms"])), 2),
            round(float(np.interp(3.0, fp_30ks["r_Rs"], fp_30ks["u_kms"])), 2),
            round(float(np.interp(3.0, fp_r145["r_Rs"], fp_r145["u_kms"])), 2),
        ],
        "Tperp_3Rs_22ks_vs_30ks_vs_r145_MK": [
            round(float(np.interp(3.0, fp_bench["r_Rs"], fp_bench["Tperp_MK"])), 2),
            round(float(np.interp(3.0, fp_30ks["r_Rs"], fp_30ks["Tperp_MK"])), 2),
            round(float(np.interp(3.0, fp_r145["r_Rs"], fp_r145["Tperp_MK"])), 2),
        ],
        "los_chi2_red_22ks_vs_30ks_vs_r145": [los_fp_b["chi2_V_red_13dof"], los_30ks["chi2_V_red_13dof"], los_r145["chi2_V_red_13dof"]],
        "los_chi2_red_xmax10_vs_12_vs_15_rmax12": [los_x10["chi2_V_red_13dof"], los_fp_b["chi2_V_red_13dof"], los_x15["chi2_V_red_13dof"]],
        "V1e_3p63Rs_xmax10_vs_12_vs_15_rmax12": [los_x10["V1e_fit_14pts_kms"][13], los_fp_b["V1e_fit_14pts_kms"][13], los_x15["V1e_fit_14pts_kms"][13]],
    }
    print("  Domain/LOS cutoff sensitivity:", res["steady_state_domain_and_los_cutoff_sensitivity"], flush=True)

    # --- 4. FP Grid & MC Particle/Timestep Convergence Tables (including 1 finer beyond headline) ---
    fp_conv = []
    for n_in, n_out, Nvp, Nvt in [(32, 16, 36, 32), (36, 18, 42, 38), (40, 20, 48, 44), (52, 28, 60, 54)]:
        if (n_in, n_out, Nvp, Nvt) == (40, 20, 48, 44):
            s = fp_bench
            lm = los_fp_b
        else:
            s = solve_fp_radial_2v("O5+", "C", P_ref_ms3=P_bench, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
                                   n_inner=n_in, n_outer=n_out, Nvp=Nvp, Nvt=Nvt, t_total_s=22000.0)
            lm = evaluate_los_single_mode(s, "C", 1, 0, 0)
        edge_frac = float((np.sum(s["G"][-1, :, -1]) + np.sum(s["G"][-1, -1, :])) / max(np.sum(s["G"][-1]), 1e-30))
        fp_conv.append({
            "grid": f"({n_in}+{n_out})x{Nvp}x{Nvt}",
            "u_3Rs_kms": round(float(np.interp(3.0, s["r_Rs"], s["u_kms"])), 2),
            "Tperp_2p5Rs_MK": round(float(np.interp(2.5, s["r_Rs"], s["Tperp_MK"])), 2),
            "Tperp_3Rs_MK": round(float(np.interp(3.0, s["r_Rs"], s["Tperp_MK"])), 2),
            "RT_3Rs": round(float(np.interp(3.0, s["r_Rs"], s["anisotropy"])), 2),
            "V1e_los_3p07Rs_kms": lm["V1e_fit_14pts_kms"][9],
            "los_chi2_red": lm["chi2_V_red_13dof"],
            "box_edge_frac": round(edge_frac, 6),
        })
    res["convergence_fp_grid"] = fp_conv

    mc_conv = []
    for Np, dt_mc in [(10000, 5.0), (20000, 3.5), (40000, 2.5), (60000, 2.0)]:
        if Np == 40000 and dt_mc == 2.5:
            s = mc_bench
            lm = los_mc_b
        else:
            s = solve_langevin_1d3v("O5+", "C", P_ref_ms3=P_bench, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
                                    r_min=1.6, r_max=10.0, n_particles=Np, dt=dt_mc, n_bins=84, seed=19)
            lm = evaluate_los_single_mode(s, "C", 1, 0, 0)
        mc_conv.append({
            "Np": Np, "dt_s": dt_mc,
            "u_3Rs_kms": round(float(np.interp(3.0, s["r_Rs"], s["u_kms"])), 2),
            "Tperp_2p5Rs_MK": round(float(np.interp(2.5, s["r_Rs"], s["Tperp_MK"])), 2),
            "Tperp_3Rs_MK": round(float(np.interp(3.0, s["r_Rs"], s["Tperp_MK"])), 2),
            "RT_3Rs": round(float(np.interp(3.0, s["r_Rs"], s["anisotropy"])), 2),
            "V1e_los_3p07Rs_kms": lm["V1e_fit_14pts_kms"][9],
            "los_chi2_red": lm["chi2_V_red_13dof"],
        })
    res["convergence_mc_Np_dt"] = mc_conv
    print("  FP Grid convergence:", fp_conv, flush=True)
    print("  MC Np/dt convergence:", mc_conv, flush=True)
    return res


# ======================================================================
# FOUR-MODEL UVCS LOS CONFRONTATION, ABLATIONS, MOMENTUM BUDGET, & PHASE DIAGRAM
# ======================================================================
def compute_cgl_momentum_budget(sol_o5, sp_name="O5+", model="C"):
    """Exact steady CGL parallel momentum balance term-by-term audit from converged FP-PDE."""
    A, Z = SPECIES[sp_name]["A"], SPECIES[sp_name]["Z"]; mi = A * MP
    r = sol_o5["r_Rs"]; bg = sol_o5["bg"]
    u = sol_o5["u_kms"] * 1e3; Tp = sol_o5["Tperp_MK"] * 1e6; Ta = sol_o5["Tpar_MK"] * 1e6
    ni = sol_o5["n_lin"] / ((r**2) * bg["f_r"])
    p_par = ni * KB * Ta
    du_dr = np.gradient(u, r * RSUN)
    dp_dr = np.gradient(p_par, r * RSUN)
    a_inert = u * du_dr
    a_grav = -bg["g_ms2"]
    a_elec = (Z * QE / mi) * bg["Epar_Vm"]
    a_mirror = (KB * (Tp - Ta) / mi) * (np.abs(bg["dlnB_dr_Rs"]) / RSUN)
    a_pgrad = -(1.0 / (np.maximum(ni, 1e-30) * mi)) * dp_dr
    nu_u, _, _, _ = coulomb_collision_rates(r, sp_name, bg)
    a_coul = -nu_u * (u - bg["up_ms"])
    a_ql_resid = a_inert - (a_grav + a_elec + a_mirror + a_pgrad + a_coul)
    rows = []
    for rr in [2.0, 2.5, 3.0, 3.5]:
        k = int(np.argmin(np.abs(r - rr)))
        rows.append({
            "r_Rs": round(float(r[k]), 2),
            "u_dudr_ms2": round(float(a_inert[k]), 1),
            "a_grav_ms2": round(float(a_grav[k]), 1),
            "a_elec_ms2": round(float(a_elec[k]), 1),
            "a_mirror_ms2": round(float(a_mirror[k]), 1),
            "a_pgrad_ms2": round(float(a_pgrad[k]), 1),
            "a_coul_ms2": round(float(a_coul[k]), 1),
            "a_QL_par_ms2": round(float(a_ql_resid[k]), 1),
        })
    return rows


def run_uvcs_four_model_confrontation():
    models_spec = [
        dict(name="ModelA_steep_oblique_eta3p5", eta_O=3.5, f_P=0.0, eta_P=1.5, kstar_P=0.85, is_stoch=0, model_bg="C"),
        dict(name="ModelB_pure_parallel_eta1p5", eta_O=3.5, f_P=1.0, eta_P=1.5, kstar_P=0.85, is_stoch=0, model_bg="C"),
        dict(name="ModelC1_hybrid_fP0p25", eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85, is_stoch=0, model_bg="C"),
        dict(name="ModelC2_hybrid_fP0p50", eta_O=3.2, f_P=0.50, eta_P=1.5, kstar_P=0.85, is_stoch=0, model_bg="C"),
        dict(name="ModelC1_bg_ModelR", eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85, is_stoch=0, model_bg="R"),
        dict(name="ModelD1_stochastic_nom", eta_O=3.5, f_P=0.0, eta_P=1.5, kstar_P=0.85, is_stoch=1, stoch_du=1.0,
             stoch_Lperp_b_m=3.0e7, stoch_alpha=1.0 / 3.0, stoch_c1=2.09, stoch_c2=0.13, stoch_dv0_mode="wkb", model_bg="C"),
        dict(name="ModelD2_stochastic_2x", eta_O=3.5, f_P=0.0, eta_P=1.5, kstar_P=0.85, is_stoch=1, stoch_du=2.0,
             stoch_Lperp_b_m=3.0e7, stoch_alpha=1.0 / 3.0, stoch_c1=2.09, stoch_c2=0.13, stoch_dv0_mode="wkb", model_bg="C"),
        dict(name="ModelD3_stoch_C10_5Mm_nom", eta_O=3.5, f_P=0.0, eta_P=1.5, kstar_P=0.85, is_stoch=1, stoch_du=1.0,
             stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13, stoch_dv0_mode="wkb", model_bg="C"),
        dict(name="ModelD4_stoch_C10_5Mm_du1p20", eta_O=3.5, f_P=0.0, eta_P=1.5, kstar_P=0.85, is_stoch=1, stoch_du=1.2,
             stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13, stoch_dv0_mode="wkb", model_bg="C"),
        dict(name="ModelD5_stoch_C10_5Mm_du1p35", eta_O=3.5, f_P=0.0, eta_P=1.5, kstar_P=0.85, is_stoch=1, stoch_du=1.35,
             stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13, stoch_dv0_mode="wkb", model_bg="C"),
        dict(name="ModelD6_stoch_C10_damped_dv0", eta_O=3.5, f_P=0.0, eta_P=1.5, kstar_P=0.85, is_stoch=1, stoch_du=1.10,
             stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13, stoch_dv0_mode="chandran2010", model_bg="C"),
    ]

    results = []
    profile_rows = []
    c1_opt_sol = None
    c1_P_opt = 4.0e8
    d4_sol = None
    d6_sol = None

    for spec in models_spec:
        name = spec["name"]
        mbg = spec["model_bg"]
        if spec["is_stoch"] == 1:
            best_P = 0.0
            scan_curve = None
            s_kw = dict(
                is_stochastic=1,
                stoch_du_scale=spec["stoch_du"],
                stoch_Lperp_b_m=spec.get("stoch_Lperp_b_m", 3.0e7),
                stoch_alpha=spec.get("stoch_alpha", 1.0 / 3.0),
                stoch_c1=spec.get("stoch_c1", 2.09),
                stoch_c2=spec.get("stoch_c2", 0.13),
                stoch_dv0_mode=spec.get("stoch_dv0_mode", "wkb"),
            )
            sol_o5 = solve_fp_radial_2v("O5+", mbg, P_ref_ms3=0.0, **s_kw)
            sol_mg9 = solve_fp_radial_2v("Mg9+", mbg, P_ref_ms3=0.0, **s_kw)
            sol_he2 = solve_fp_radial_2v("He2+", mbg, P_ref_ms3=0.0, **s_kw)
            sol_o5_mc = solve_langevin_1d3v(
                "O5+", mbg, P_ref_ms3=0.0, **s_kw,
                r_min=1.6, r_max=10.0, n_particles=20000, dt=3.0, n_bins=84, seed=42,
                vth_profile_r_Rs=sol_o5["r_Rs"], vth_profile_ms=sol_o5["wperp_kms"] * 1e3,
            )
            if name == "ModelD4_stoch_C10_5Mm_du1p20":
                d4_sol = sol_o5
            if name == "ModelD6_stoch_C10_damped_dv0":
                d6_sol = sol_o5
        else:
            # Fine LOS-based optimization of P_ref using fast stretched FP-PDE (32+16 x 40 x 36)
            P_grid = [2.8e8, 3.4e8, 3.8e8, 4.2e8, 4.6e8, 5.2e8]
            scan_curve = []
            best_c2 = 1e18; best_P = 4.0e8
            for P_try in P_grid:
                s_try = solve_fp_radial_2v(
                    "O5+", mbg, P_ref_ms3=float(P_try),
                    eta_O=spec["eta_O"], f_P=spec["f_P"], eta_P=spec["eta_P"], kstar_P=spec["kstar_P"],
                    n_inner=32, n_outer=16, Nvp=40, Nvt=36, t_total_s=18000.0,
                )
                lm = evaluate_los_single_mode(s_try, mbg, 1, 0, 0)
                scan_curve.append({"P_ref_ms3": P_try, "chi2_V_red": lm["chi2_V_red_13dof"], "chi2_R_red": lm["chi2_R_red_14dof"]})
                if lm["chi2_V_red_13dof"] < best_c2:
                    best_c2 = lm["chi2_V_red_13dof"]
                    best_P = float(P_try)
            # Local refinement (+/- 0.2e8 around best_P if not already tested)
            tested_P = {round(d["P_ref_ms3"], -6) for d in scan_curve}
            for P_try in [best_P - 0.2e8, best_P + 0.2e8]:
                if P_try > 1.5e8 and round(P_try, -6) not in tested_P:
                    s_try = solve_fp_radial_2v(
                        "O5+", mbg, P_ref_ms3=float(P_try),
                        eta_O=spec["eta_O"], f_P=spec["f_P"], eta_P=spec["eta_P"], kstar_P=spec["kstar_P"],
                        n_inner=32, n_outer=16, Nvp=40, Nvt=36, t_total_s=18000.0,
                    )
                    lm = evaluate_los_single_mode(s_try, mbg, 1, 0, 0)
                    scan_curve.append({"P_ref_ms3": P_try, "chi2_V_red": lm["chi2_V_red_13dof"], "chi2_R_red": lm["chi2_R_red_14dof"]})
                    if lm["chi2_V_red_13dof"] < best_c2:
                        best_c2 = lm["chi2_V_red_13dof"]
                        best_P = float(P_try)
            scan_curve.sort(key=lambda d: d["P_ref_ms3"])

            # Converged headline FP-PDE (40+20 x 48 x 44) for O5+, Mg9+, He2+ & 20k MC cross-check on O5+
            sol_o5 = solve_fp_radial_2v("O5+", mbg, P_ref_ms3=best_P, eta_O=spec["eta_O"], f_P=spec["f_P"], eta_P=spec["eta_P"], kstar_P=spec["kstar_P"])
            sol_mg9 = solve_fp_radial_2v("Mg9+", mbg, P_ref_ms3=best_P, eta_O=spec["eta_O"], f_P=spec["f_P"], eta_P=spec["eta_P"], kstar_P=spec["kstar_P"])
            sol_he2 = solve_fp_radial_2v("He2+", mbg, P_ref_ms3=best_P, eta_O=spec["eta_O"], f_P=spec["f_P"], eta_P=spec["eta_P"], kstar_P=spec["kstar_P"])
            sol_o5_mc = solve_langevin_1d3v(
                "O5+", mbg, P_ref_ms3=best_P, eta_O=spec["eta_O"], f_P=spec["f_P"], eta_P=spec["eta_P"], kstar_P=spec["kstar_P"],
                r_min=1.6, r_max=10.0, n_particles=20000, dt=3.0, n_bins=84, seed=42,
            )

        if name == "ModelC1_hybrid_fP0p25":
            c1_opt_sol = sol_o5
            c1_P_opt = best_P

        m_o5 = uvcs_los_metrics(sol_o5, model_bg=mbg, include_sensitivity=True)
        m_o5_mc = uvcs_los_metrics(sol_o5_mc, model_bg=mbg, include_sensitivity=False)

        multi = {}
        for rr in [2.10, 2.56, 3.07, 3.50]:
            w_o5 = float(np.interp(rr, sol_o5["r_Rs"], sol_o5["wperp_kms"]))
            w_mg9 = float(np.interp(rr, sol_mg9["r_Rs"], sol_mg9["wperp_kms"]))
            w_he2 = float(np.interp(rr, sol_he2["r_Rs"], sol_he2["wperp_kms"]))
            To5 = float(np.interp(rr, sol_o5["r_Rs"], sol_o5["Tperp_MK"]))
            Tmg9 = float(np.interp(rr, sol_mg9["r_Rs"], sol_mg9["Tperp_MK"]))
            The2 = float(np.interp(rr, sol_he2["r_Rs"], sol_he2["Tperp_MK"]))
            uo5 = float(np.interp(rr, sol_o5["r_Rs"], sol_o5["u_kms"]))
            umg9 = float(np.interp(rr, sol_mg9["r_Rs"], sol_mg9["u_kms"]))
            uhe2 = float(np.interp(rr, sol_he2["r_Rs"], sol_he2["u_kms"]))
            multi[f"{rr:.2f}Rs"] = {
                "Tperp_O5_Mg9_He2_MK": [round(To5, 1), round(Tmg9, 1), round(The2, 1)],
                "wperp_O5_Mg9_He2_kms": [round(w_o5, 1), round(w_mg9, 1), round(w_he2, 1)],
                "wperp_O5_over_Mg9": round(w_o5 / max(w_mg9, 1.0), 3),
                "T_per_nuc_O5_over_Mg9": round((To5 / 16.0) / max(Tmg9 / 24.0, 1e-6), 3),
                "wperp_He2_over_O5": round(w_he2 / max(w_o5, 1.0), 3),
                "u_O5_Mg9_He2_kms": [round(uo5, 1), round(umg9, 1), round(uhe2, 1)],
                "u_He2_over_O5": round(uhe2 / max(uo5, 1.0), 3),
                "RT_O5_Mg9": [round(float(np.interp(rr, sol_o5["r_Rs"], sol_o5["anisotropy"])), 2),
                              round(float(np.interp(rr, sol_mg9["r_Rs"], sol_mg9["anisotropy"])), 2)],
            }

        row = {
            "name": name, "spec": spec, "P_ref_opt_ms3": round(best_P, 1),
            "P_scan_curve": scan_curve,
            "O5_uvcs_FP": m_o5,
            "O5_uvcs_MC_crosscheck": {
                "los_chi2_V_red_13dof": m_o5_mc["los_C99_full"]["chi2_V_red_13dof"],
                "los_chi2_R_red_14dof": m_o5_mc["los_C99_full"]["chi2_R_red_14dof"],
                "rms_V1e_kms": m_o5_mc["los_C99_full"]["rms_V1e_kms"],
                "mc_escape_frac": round(float(sol_o5_mc["esc_frac"]), 4),
                "3.07Rs": m_o5_mc["snapshots"]["3.07Rs"],
            },
            "multi_species_O5_Mg9_He2": multi,
        }
        results.append(row)
        lf = m_o5["los_C99_full"]
        s25 = m_o5["snapshots"]["2.56Rs"]; s3 = m_o5["snapshots"]["3.07Rs"]
        print(f"  {name:30s}: P={best_P:.2e} | LOS chi2/13={lf['chi2_V_red_13dof']:6.2f} (MC:{m_o5_mc['los_C99_full']['chi2_V_red_13dof']:6.2f}) "
              f"chi2R/14={lf['chi2_R_red_14dof']:5.2f} rms={lf['rms_V1e_kms']:5.1f} | "
              f"2.56Rs: T={s25['Tperp_MK']:5.1f}MK u/up={s25['u_over_up']:.2f} | "
              f"3.07Rs: T={s3['Tperp_MK']:5.1f}MK u={s3['u_kms']:5.1f}({s3['u_over_up']:.2f}x)", flush=True)

        # Save radial profiles out to 8.0 Rs for CSV reproducibility
        for r_save in [1.6, 1.8, 2.0, 2.1, 2.2, 2.4, 2.5, 2.56, 2.7, 2.9, 3.0, 3.07, 3.2, 3.4, 3.5, 3.63, 4.0, 5.0, 6.0, 8.0]:
            profile_rows.append({
                "model": name, "r_Rs": round(float(r_save), 2),
                "up_kms": round(float(np.interp(r_save, sol_o5["r_Rs"], sol_o5["up_kms"])), 1),
                "u_O5_kms": round(float(np.interp(r_save, sol_o5["r_Rs"], sol_o5["u_kms"])), 1),
                "Tperp_O5_MK": round(float(np.interp(r_save, sol_o5["r_Rs"], sol_o5["Tperp_MK"])), 1),
                "Tpar_O5_MK": round(float(np.interp(r_save, sol_o5["r_Rs"], sol_o5["Tpar_MK"])), 1),
                "RT_O5": round(float(np.interp(r_save, sol_o5["r_Rs"], sol_o5["anisotropy"])), 2),
                "V1e_pos_O5_kms": round(float(np.interp(r_save, sol_o5["r_Rs"], sol_o5["V1e_kms"])), 1),
                "Tperp_Mg9_MK": round(float(np.interp(r_save, sol_mg9["r_Rs"], sol_mg9["Tperp_MK"])), 1),
                "u_Mg9_kms": round(float(np.interp(r_save, sol_mg9["r_Rs"], sol_mg9["u_kms"])), 1),
                "Tperp_He2_MK": round(float(np.interp(r_save, sol_he2["r_Rs"], sol_he2["Tperp_MK"])), 1),
            })

    # Explicitly record Model C1 at the OLD plane-of-sky best-fit amplitude (P = 8.70e8) under LOS forward modelling
    sol_c1_oldP = solve_fp_radial_2v("O5+", "C", P_ref_ms3=870455808.3, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85)
    oldP_diag = uvcs_los_metrics(sol_c1_oldP, model_bg="C", include_sensitivity=True)
    print("  Old-amplitude check (Model C1 @ P=8.70e8):", oldP_diag["los_sensitivity_chi2_red_13dof"], flush=True)

    # Exact CGL momentum budget of LOS-fitted Model C1
    mom_budget = compute_cgl_momentum_budget(c1_opt_sol, "O5+", "C")
    print("  CGL Momentum Budget (Model C1 @ P_opt):", mom_budget, flush=True)

    # Causal ablations on LOS-fitted Model C1 at P_opt
    ablations = {}
    for ab_name, c_on, m_on in [("no_mirror", True, False), ("no_coulomb", False, True)]:
        sO_ab = solve_fp_radial_2v("O5+", "C", P_ref_ms3=c1_P_opt, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
                                   coulomb_on=c_on, mirror_on=m_on)
        sM_ab = solve_fp_radial_2v("Mg9+", "C", P_ref_ms3=c1_P_opt, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
                                   coulomb_on=c_on, mirror_on=m_on)
        m_ab = uvcs_los_metrics(sO_ab, model_bg="C", include_sensitivity=False)
        ablations[ab_name] = {
            "P_ref_ms3": round(c1_P_opt, 1),
            "O5_uvcs_FP": m_ab,
            "O5_vs_Mg9_at_2p56Rs": {
                "Tperp_O5_Mg9_MK": [round(float(np.interp(2.56, sO_ab["r_Rs"], sO_ab["Tperp_MK"])), 1),
                                    round(float(np.interp(2.56, sM_ab["r_Rs"], sM_ab["Tperp_MK"])), 1)],
                "T_per_nuc_O5_over_Mg9": round(float((np.interp(2.56, sO_ab["r_Rs"], sO_ab["Tperp_MK"]) / 16.0) /
                                                     max(np.interp(2.56, sM_ab["r_Rs"], sM_ab["Tperp_MK"]) / 24.0, 1e-6)), 3),
                "u_O5_Mg9_kms": [round(float(np.interp(2.56, sO_ab["r_Rs"], sO_ab["u_kms"])), 1),
                                 round(float(np.interp(2.56, sM_ab["r_Rs"], sM_ab["u_kms"])), 1)],
            },
            "O5_vs_Mg9_at_3p07Rs": {
                "Tperp_O5_Mg9_MK": [round(float(np.interp(3.07, sO_ab["r_Rs"], sO_ab["Tperp_MK"])), 1),
                                    round(float(np.interp(3.07, sM_ab["r_Rs"], sM_ab["Tperp_MK"])), 1)],
                "T_per_nuc_O5_over_Mg9": round(float((np.interp(3.07, sO_ab["r_Rs"], sO_ab["Tperp_MK"]) / 16.0) /
                                                     max(np.interp(3.07, sM_ab["r_Rs"], sM_ab["Tperp_MK"]) / 24.0, 1e-6)), 3),
                "u_O5_Mg9_kms": [round(float(np.interp(3.07, sO_ab["r_Rs"], sO_ab["u_kms"])), 1),
                                 round(float(np.interp(3.07, sM_ab["r_Rs"], sM_ab["u_kms"])), 1)],
            },
        }
        print(f"  Ablation {ab_name:12s} (@ P={c1_P_opt:.2e}): LOS chi2/13={m_ab['los_C99_full']['chi2_V_red_13dof']}, chi2R/14={m_ab['los_C99_full']['chi2_R_red_14dof']} | 3.07Rs T={m_ab['snapshots']['3.07Rs']['Tperp_MK']}MK u={m_ab['snapshots']['3.07Rs']['u_kms']} ({m_ab['snapshots']['3.07Rs']['u_over_up']}x)", flush=True)

    # 14-point inhomogeneous (f_P, eta) O5+/Mg9+ phase diagram at LOS-consistent amplitude P_ref = 4.0e8
    phase_rows = []
    for f_P_val in [0.0, 0.25, 0.50, 1.0]:
        for eta_val in [1.2, 1.8, 2.5, 3.5]:
            eO = eta_val if f_P_val == 0.0 else 3.2
            eP = eta_val if f_P_val > 0.0 else 1.5
            if 0.0 < f_P_val < 1.0 and eta_val > 2.5:
                continue
            sO = solve_fp_radial_2v("O5+", "C", P_ref_ms3=4.0e8, eta_O=eO, f_P=f_P_val, eta_P=eP, kstar_P=0.85,
                                    n_inner=32, n_outer=16, Nvp=40, Nvt=36, t_total_s=18000.0)
            sM = solve_fp_radial_2v("Mg9+", "C", P_ref_ms3=4.0e8, eta_O=eO, f_P=f_P_val, eta_P=eP, kstar_P=0.85,
                                    n_inner=32, n_outer=16, Nvp=40, Nvt=36, t_total_s=18000.0)
            To25, Tm25 = float(np.interp(2.5, sO["r_Rs"], sO["Tperp_MK"])), float(np.interp(2.5, sM["r_Rs"], sM["Tperp_MK"]))
            To35, Tm35 = float(np.interp(3.5, sO["r_Rs"], sO["Tperp_MK"])), float(np.interp(3.5, sM["r_Rs"], sM["Tperp_MK"]))
            phase_rows.append({
                "f_P": f_P_val, "eta_O": eO, "eta_P": eP,
                "T_per_nuc_O5_over_Mg9_at_2p5Rs": round((To25 / 16.0) / max(Tm25 / 24.0, 1e-6), 3),
                "T_per_nuc_O5_over_Mg9_at_3p5Rs": round((To35 / 16.0) / max(Tm35 / 24.0, 1e-6), 3),
                "u_O5_over_u_Mg9_at_3p0Rs": round(float(np.interp(3.0, sO["r_Rs"], sO["u_kms"]) / np.interp(3.0, sM["r_Rs"], sM["u_kms"])), 3),
            })

    return results, oldP_diag, mom_budget, phase_rows, ablations, pd.DataFrame(profile_rows), c1_P_opt, d4_sol, d6_sol


def solve_fp_radial_2v_nonlinear_coulomb(
    sp_name, model="C", P_ref_ms3=3.0e8, eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85,
    is_stochastic=0, stoch_du_scale=1.0,
    stoch_Lperp_b_m=3.0e7, stoch_alpha=1.0 / 3.0, stoch_c1=2.09, stoch_c2=0.13,
    stoch_dv0_mode="wkb",
    n_inner=36, n_outer=18, Nvp=44, Nvt=40, n_iter=3,
):
    r_arr, _ = make_stretched_r_grid(1.6, 3.8, 10.0, n_inner=n_inner, n_outer=n_outer)
    bg = coronal_hole_background(r_arr, model=model)
    nu_c = None
    prev_u3 = None
    max_rel_shift = 1.0
    for _ in range(n_iter):
        sol = solve_fp_radial_2v(
            sp_name=sp_name, model=model, P_ref_ms3=P_ref_ms3,
            eta_O=eta_O, f_P=f_P, eta_P=eta_P, kstar_P=kstar_P,
            is_stochastic=is_stochastic, stoch_du_scale=stoch_du_scale,
            stoch_Lperp_b_m=stoch_Lperp_b_m, stoch_alpha=stoch_alpha,
            stoch_c1=stoch_c1, stoch_c2=stoch_c2, stoch_dv0_mode=stoch_dv0_mode,
            n_inner=n_inner, n_outer=n_outer, Nvp=Nvp, Nvt=Nvt, nu_c_override=nu_c,
        )
        u3 = float(np.interp(3.07, sol["r_Rs"], sol["u_kms"]))
        if prev_u3 is not None:
            max_rel_shift = abs(u3 - prev_u3) / max(abs(u3), 1.0)
        prev_u3 = u3
        Ti_eff_K = ((2.0 * sol["Tperp_MK"] + sol["Tpar_MK"]) / 3.0) * 1e6
        du_ms = np.abs(sol["u_kms"] - sol["up_kms"]) * 1e3
        nu_u_nl, _, _, _ = coulomb_collision_rates(r_arr, sp_name, bg, Ti_K=Ti_eff_K, du_ms=du_ms)
        nu_c = nu_u_nl
    sol["fp_last_iter_rel_shift"] = round(float(max_rel_shift), 5)
    return sol


def run_stochastic_closure_sweep(d4_sol=None, d6_sol=None):
    """
    Systematic Model D closure sensitivity sweep addressing Chandran (2010, arXiv:1006.3473)
    and Johnston, Squire & Meyrand (2025, arXiv:2409.07015):
      1. Factorized isolation of L_perp_b (30 Mm vs 5 Mm) and exponent a (1/3 vs 1/4) at du_scale=1.0
      2. Fine stoch_du_scale scan for Chandran (2010) closure (5 Mm, a=1/4) with baseline J25 (2.09, 0.13)
      3. Heating-constant (c1, c2) sensitivity (Chandran 2010 Eq.2/c1=0.75, J25 R-O5+, J25 balanced F-Bal)
      4. Self-consistent nonlinear Coulomb sensitivity on (5 Mm, a=1/4, J25)
      5. Model R background sensitivity on (5 Mm, a=1/4, J25)
      6. Chandran (2010) Eq. (5) reflection-damped delta_v0(r) sensitivity (incl. consistent LOS v_wave)
      7. CGL momentum budget of ModelD4 (confirming a_QL,par ~ 0) and velocity-box convergence check
    """
    def _summarize(sol, mbg="C"):
        m = uvcs_los_metrics(sol, model_bg=mbg, include_sensitivity=False)
        lf = m["los_C99_full"]
        return {
            "chi2_V_red_13dof": lf["chi2_V_red_13dof"],
            "chi2_R_red_14dof": lf["chi2_R_red_14dof"],
            "rms_V1e_kms": lf["rms_V1e_kms"],
            "2.10Rs": m["snapshots"]["2.10Rs"],
            "2.56Rs": m["snapshots"]["2.56Rs"],
            "3.07Rs": m["snapshots"]["3.07Rs"],
            "3.63Rs": m["snapshots"]["3.63Rs"],
        }

    # 1. Factorized closure isolation at du_scale = 1.0, J25 (2.09, 0.13), Model C WKB
    iso = []
    for lbl, Lb, alp in [
        ("L30Mm_a1o3_GS95", 3.0e7, 1.0 / 3.0),
        ("L5Mm_a1o3", 5.0e6, 1.0 / 3.0),
        ("L30Mm_a1o4", 3.0e7, 0.25),
        ("L5Mm_a1o4_C10", 5.0e6, 0.25),
    ]:
        s = solve_fp_radial_2v("O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=1.0,
                               stoch_Lperp_b_m=Lb, stoch_alpha=alp, stoch_c1=2.09, stoch_c2=0.13)
        row = {"label": lbl, "Lperp_b_m": Lb, "alpha": round(alp, 4), "c1": 2.09, "c2": 0.13, "du_scale": 1.0}
        row.update(_summarize(s, "C"))
        iso.append(row)
        print(f"  [Iso] {lbl:18s}: chi2V/13={row['chi2_V_red_13dof']:6.2f}, chi2R/14={row['chi2_R_red_14dof']:6.2f}, T(3.07)={row['3.07Rs']['Tperp_MK']}MK", flush=True)

    # 2. Fine stoch_du_scale scan for (5 Mm, a=1/4, J25 2.09/0.13) on Model C WKB
    du_scan = []
    for dus in [1.00, 1.05, 1.10, 1.15, 1.18, 1.20, 1.25, 1.30, 1.35]:
        s = solve_fp_radial_2v("O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=dus,
                               stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13)
        row = {"du_scale": dus}
        row.update(_summarize(s, "C"))
        du_scan.append(row)
        print(f"  [du_scan 5Mm,1/4,J25] du={dus:4.2f}: chi2V/13={row['chi2_V_red_13dof']:6.2f}, chi2R/14={row['chi2_R_red_14dof']:5.2f}, T(3.07)={row['3.07Rs']['Tperp_MK']}MK, u(3.07)={row['3.07Rs']['u_kms']}", flush=True)

    # 3. Heating-constant (c1, c2) sensitivity at (5 Mm, a=1/4) Model C WKB
    c_sens = {}
    for cname, c1, c2, dus_list in [
        ("Chandran2010_Eq2_c1_0p50_c2_0p15", 0.50, 0.15, [1.00, 1.50, 1.60, 1.70]),
        ("Chandran2010_c1_0p75_c2_0p15", 0.75, 0.15, [1.00, 1.20, 1.45, 1.65]),
        ("Johnston2025_RO5_c1_2p42_c2_0p18", 2.42, 0.18, [1.00, 1.45, 1.65]),
        ("Johnston2025_FBal_c1_3p46_c2_0p21", 3.46, 0.21, [1.00, 1.55, 1.75]),
    ]:
        rows_c = []
        for dus in dus_list:
            s = solve_fp_radial_2v("O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=dus,
                                   stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=c1, stoch_c2=c2)
            row = {"c1": c1, "c2": c2, "du_scale": dus}
            row.update(_summarize(s, "C"))
            rows_c.append(row)
        c_sens[cname] = rows_c
        best_r = min(rows_c, key=lambda d: d["chi2_V_red_13dof"])
        print(f"  [c1,c2] {cname}: du=1.0 -> {rows_c[0]['chi2_V_red_13dof']}/{rows_c[0]['chi2_R_red_14dof']} | best du={best_r['du_scale']} -> {best_r['chi2_V_red_13dof']}/{best_r['chi2_R_red_14dof']}", flush=True)

    # 4. Nonlinear Coulomb sensitivity on (5 Mm, a=1/4, J25) Model C WKB (headline 40+20 x 48 x 44 grid)
    nl_stoch = []
    for dus in [1.00, 1.15, 1.20, 1.25]:
        s = solve_fp_radial_2v_nonlinear_coulomb(
            "O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=dus,
            stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13,
            n_inner=40, n_outer=20, Nvp=48, Nvt=44, n_iter=3,
        )
        row = {"du_scale": dus, "fp_last_iter_rel_shift": s["fp_last_iter_rel_shift"]}
        row.update(_summarize(s, "C"))
        nl_stoch.append(row)
        print(f"  [NL-Coulomb 5Mm,1/4,J25] du={dus:4.2f}: chi2V/13={row['chi2_V_red_13dof']:6.2f}, chi2R/14={row['chi2_R_red_14dof']:5.2f}, T(3.07)={row['3.07Rs']['Tperp_MK']}MK, u(3.07)={row['3.07Rs']['u_kms']}", flush=True)

    # 5. Model R background sensitivity on (5 Mm, a=1/4, J25)
    modR_stoch = []
    for dus in [1.00, 1.10, 1.20, 1.30]:
        s = solve_fp_radial_2v("O5+", "R", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=dus,
                               stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13)
        row = {"du_scale": dus}
        row.update(_summarize(s, "R"))
        modR_stoch.append(row)
        print(f"  [ModelR 5Mm,1/4,J25] du={dus:4.2f}: chi2V/13={row['chi2_V_red_13dof']:6.2f}, chi2R/14={row['chi2_R_red_14dof']:5.2f}", flush=True)

    # 6. Chandran (2010) Eq. (5) reflection-damped delta_v0(r) sensitivity on Model C (5 Mm, a=1/4)
    damped_rows = []
    for lbl, c1, c2, dus in [
        ("J25_2p09_0p13_du1p00", 2.09, 0.13, 1.00),
        ("J25_2p09_0p13_du1p10", 2.09, 0.13, 1.10),
        ("J25_2p09_0p13_du1p20", 2.09, 0.13, 1.20),
        ("C10_0p75_0p15_du1p00", 0.75, 0.15, 1.00),
        ("C10_0p75_0p15_du1p35", 0.75, 0.15, 1.35),
        ("FBal_3p46_0p21_du1p40", 3.46, 0.21, 1.40),
    ]:
        s = solve_fp_radial_2v("O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=dus,
                               stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=c1, stoch_c2=c2,
                               stoch_dv0_mode="chandran2010")
        row = {"label": lbl, "c1": c1, "c2": c2, "du_scale": dus}
        row.update(_summarize(s, "C"))
        if lbl == "J25_2p09_0p13_du1p10":
            # Also verify consistent LOS nonthermal broadening v_wave = delta_v0(r) * du_scale / sqrt(2)
            r_obs, x_grid, v_grid, mu_nodes, mu_w, phi_nodes, ne2d, Te2d, _, f2d = _get_los_grid_cache("C", 12.0, 241)
            vw2d_c10 = np.zeros_like(ne2d)
            for iz, z0 in enumerate(r_obs):
                vw2d_c10[iz] = (chandran2010_dv0_ms(np.hypot(z0, x_grid)) * dus / np.sqrt(2.0)) / 1e3
            wa_m = np.sqrt(2.0 * KB * np.maximum(s["Tpar_MK"], 1e-4) * 1e6 / (16.0 * MP)) / 1e3
            profs, R_mod, _, _ = _los_profiles_numba(
                r_obs, x_grid, v_grid, s["r_Rs"], s["u_kms"], s["wperp_kms"], wa_m,
                ne2d, Te2d, vw2d_c10, f2d, 6.5, 1, 0, 0, mu_nodes, mu_w, phi_nodes,
            )
            Vf, _, _ = _fit_gauss_widths(profs, v_grid)
            v_obs = np.array([r[1] for r in CRANMER2008_TABLE1]); dv_obs = np.array([r[2] for r in CRANMER2008_TABLE1])
            R_obs = np.array([r[3] for r in CRANMER2008_TABLE1]); dR_obs = np.array([r[4] for r in CRANMER2008_TABLE1])
            row["consistent_los_vw_chi2_V_red_13dof"] = round(float(np.sum(((Vf - v_obs) / dv_obs)**2) / 13.0), 2)
            row["consistent_los_vw_chi2_R_red_14dof"] = round(float(np.sum(((R_mod - R_obs) / dR_obs)**2) / 14.0), 2)
        damped_rows.append(row)
        print(f"  [C10 damped dv0] {lbl:22s}: chi2V/13={row['chi2_V_red_13dof']:5.2f}, chi2R/14={row['chi2_R_red_14dof']:5.2f}, T(3.07)={row['3.07Rs']['Tperp_MK']}MK, u(3.07)={row['3.07Rs']['u_kms']}", flush=True)

    # 7. CGL momentum budget of ModelD4 (proving a_QL,par ~ 0) & velocity-box convergence check
    if d4_sol is None:
        d4_sol = solve_fp_radial_2v("O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=1.2,
                                    stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13)
    if d6_sol is None:
        d6_sol = solve_fp_radial_2v("O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=1.1,
                                    stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13,
                                    stoch_dv0_mode="chandran2010")
    mom_d4 = compute_cgl_momentum_budget(d4_sol, "O5+", "C")
    d4_wide = solve_fp_radial_2v("O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=1.2,
                                 stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13,
                                 vp_max=2500.0e3, vt_max=3400.0e3, Nvp=64, Nvt=60)
    d6_wide = solve_fp_radial_2v("O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=1.1,
                                 stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13,
                                 stoch_dv0_mode="chandran2010",
                                 vp_max=2500.0e3, vt_max=3400.0e3, Nvp=64, Nvt=60)
    m_d4_std = evaluate_los_single_mode(d4_sol, "C", 1, 0, 0)
    m_d4_wide = evaluate_los_single_mode(d4_wide, "C", 1, 0, 0)
    m_d6_std = evaluate_los_single_mode(d6_sol, "C", 1, 0, 0)
    m_d6_wide = evaluate_los_single_mode(d6_wide, "C", 1, 0, 0)
    k36 = int(np.argmin(np.abs(d4_sol["r_Rs"] - 3.63)))
    box_chk = {
        "ModelD4_std_vs_wide_chi2_V_red": [m_d4_std["chi2_V_red_13dof"], m_d4_wide["chi2_V_red_13dof"]],
        "ModelD4_std_vs_wide_chi2_R_red": [m_d4_std["chi2_R_red_14dof"], m_d4_wide["chi2_R_red_14dof"]],
        "ModelD4_std_edge_frac_3p63Rs": round(float((np.sum(d4_sol["G"][k36, :, -1]) + np.sum(d4_sol["G"][k36, -1, :])) / max(np.sum(d4_sol["G"][k36]), 1e-30)), 7),
        "ModelD4_wide_edge_frac_10Rs": round(float((np.sum(d4_wide["G"][-1, :, -1]) + np.sum(d4_wide["G"][-1, -1, :])) / max(np.sum(d4_wide["G"][-1]), 1e-30)), 6),
        "ModelD6_std_vs_wide_chi2_V_red": [m_d6_std["chi2_V_red_13dof"], m_d6_wide["chi2_V_red_13dof"]],
        "ModelD6_std_vs_wide_chi2_R_red": [m_d6_std["chi2_R_red_14dof"], m_d6_wide["chi2_R_red_14dof"]],
    }
    print("  [Box check D4/D6]:", box_chk, flush=True)

    deep_ver = run_stochastic_deep_verification(d4_sol=d4_sol, d6_sol=d6_sol)

    return {
        "factorized_closure_isolation_du1p0": iso,
        "chandran2010_closure_du_scan_ModelC_WKB": du_scan,
        "heating_constants_sensitivity_5Mm_a14_ModelC_WKB": c_sens,
        "nonlinear_coulomb_5Mm_a14_J25_ModelC_WKB": nl_stoch,
        "modelR_background_5Mm_a14_J25": modR_stoch,
        "chandran2010_damped_dv0_sensitivity_ModelC": damped_rows,
        "cgl_momentum_budget_ModelD4_C10_du1p20": mom_d4,
        "velocity_box_sensitivity_ModelD4_and_D6": box_chk,
        "deep_verification_chandran2010_vdf_drift_grid": deep_ver,
    }


def run_stochastic_deep_verification(d4_sol=None, d6_sol=None):
    """
    Four targeted stochastic-heating verification diagnostics:
      (a) Exact Chandran (2010, Eqs. 19-20) algebraic t_h = r/U_i benchmark vs. 1D-2V kinetic FP-PDE
      (b) Exact non-Maxwellian kinetic VDF G(r, v_par, v_perp) collisional LOS check for ModelD4/D6
      (c) Differential-drift (1 - Delta u_i / v_A) wave-frame electric-field suppression check (Chandran 2010 §4)
      (d) 3-level FP grid convergence for ModelD4 and ModelD6
    """
    if d4_sol is None:
        d4_sol = solve_fp_radial_2v("O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=1.2,
                                    stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13)
    if d6_sol is None:
        d6_sol = solve_fp_radial_2v("O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=1.1,
                                    stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13,
                                    stoch_dv0_mode="chandran2010")

    # (a) Algebraic Chandran (2010) Eqs. (19)-(20)
    def _alg_T(r_Rs, B_T, Lperp_m, dv0_ms, Ui_ms, c1=0.50, c2=0.15):
        mi = 16.0 * MP; Om_i = (5.0 * QE / mi) * B_T
        T_MK = []; eps_l = []
        for idx in range(len(r_Rs)):
            rhs = (2.0 * c1) * Om_i[idx] * (r_Rs[idx] * RSUN) / max(Ui_ms[idx], 1e3)
            eps = brentq(lambda e: -3.0 * np.log(e) + c2 / e - np.log(rhs), 1e-4, 2.0)
            vperp = (dv0_ms[idx] / (eps * (Lperp_m[idx] * Om_i[idx])**0.25))**(4.0 / 3.0)
            T_MK.append(round(float((0.5 * mi * vperp**2 / KB) / 1e6), 1))
            eps_l.append(round(float(eps), 4))
        return T_MK, eps_l

    r_chk = np.array([2.0, 2.1, 2.5, 2.56, 3.0, 3.07])
    n_cgs = 3.23e8 / r_chk**15.6 + 2.51e6 / r_chk**3.76 + 1.85e5 / r_chk**2
    B_G = 6.0 / r_chk**6 + 1.5 / r_chk**2
    U_c10 = (9.25e12 * B_G / n_cgs) * 1e-2
    L_c10 = 5.0e6 * np.sqrt(7.5 / B_G)
    dv0_c10 = chandran2010_dv0_ms(r_chk, 155.0)
    T_c10_eq2, eps_c10 = _alg_T(r_chk, B_G * 1e-4, L_c10, dv0_c10, 1.75 * U_c10, c1=0.50, c2=0.15)
    bgC = coronal_hole_background(r_chk, "C")
    L_modC = 5.0e6 * np.sqrt(r_chk**2 * bgC["f_r"])
    T_modC_wkb12, _ = _alg_T(r_chk, bgC["B_T"], L_modC, bgC["v_wave_los_ms"] * np.sqrt(2.0) * 1.2, 1.75 * bgC["up_ms"], c1=2.09, c2=0.13)
    T_modC_dmp11, _ = _alg_T(r_chk, bgC["B_T"], L_modC, dv0_c10 * 1.1, 1.75 * bgC["up_ms"], c1=2.09, c2=0.13)
    alg_cmp = {
        "r_Rs": [float(x) for x in r_chk],
        "chandran2010_bg_Eq2_c2_0p15_Tperp_MK": T_c10_eq2,
        "chandran2010_bg_Eq2_eps": eps_c10,
        "ModelC_WKB1p2_algebraic_Tperp_MK": T_modC_wkb12,
        "ModelD4_kinetic_Tperp_MK": [round(float(np.interp(rr, d4_sol["r_Rs"], d4_sol["Tperp_MK"])), 1) for rr in r_chk],
        "ModelC_C10dv0_1p1_algebraic_Tperp_MK": T_modC_dmp11,
        "ModelD6_kinetic_Tperp_MK": [round(float(np.interp(rr, d6_sol["r_Rs"], d6_sol["Tperp_MK"])), 1) for rr in r_chk],
    }

    # (b) Exact kinetic VDF collisional LOS projection for ModelD4 & ModelD6
    r_obs, x_grid, v_grid, mu_nodes, mu_w, phi_nodes, ne2d, Te2d, vw2d, f2d = _get_los_grid_cache("C", 12.0, 241)
    v_obs = np.array([row[1] for row in CRANMER2008_TABLE1]); dv_obs = np.array([row[2] for row in CRANMER2008_TABLE1])
    vdf_chk = {}
    for lbl, s in [("ModelD4_WKB1p2", d4_sol), ("ModelD6_C10dv0_1p1", d6_sol)]:
        wa = np.sqrt(2.0 * KB * s["Tpar_MK"] * 1e6 / (16.0 * MP)) / 1e3
        pr_bm, _, _, _ = _los_profiles_numba(r_obs, x_grid, v_grid, s["r_Rs"], s["u_kms"], s["wperp_kms"], wa,
                                             ne2d, Te2d, vw2d, f2d, 6.5, 1, 0, 2, mu_nodes, mu_w, phi_nodes)
        G_norm = s["G"] / np.maximum(np.sum(s["G"], axis=(1, 2), keepdims=True), 1e-30)
        pr_vdf = _los_exact_vdf_coll_numba(r_obs, x_grid, v_grid, s["r_Rs"], G_norm,
                                           s["vpar_arr"] / 1e3, s["vperp_arr"] / 1e3, ne2d, Te2d, vw2d, 6.5, 1)
        Vf_bm, _, _ = _fit_gauss_widths(pr_bm, v_grid)
        Vf_vdf, _, _ = _fit_gauss_widths(pr_vdf, v_grid)
        rel_d = np.abs(Vf_vdf - Vf_bm) / Vf_bm * 100.0
        vdf_chk[lbl] = {
            "chi2_coll_bimax": round(float(np.sum(((Vf_bm - v_obs) / dv_obs)**2) / 13.0), 2),
            "chi2_coll_exact_vdf": round(float(np.sum(((Vf_vdf - v_obs) / dv_obs)**2) / 13.0), 2),
            "max_rel_V1e_diff_pct": round(float(np.max(rel_d)), 2),
            "mean_rel_V1e_diff_pct": round(float(np.mean(rel_d)), 2),
        }

    # (c) Differential-drift (1 - Delta u_i / v_A) wave-frame electric-field suppression check (3 fixed-point iters)
    drift_chk = {}
    for lbl, mode, dus, s_base in [("ModelD4_WKB1p2", "wkb", 1.20, d4_sol), ("ModelD6_C10dv0_1p1", "chandran2010", 1.10, d6_sol)]:
        r_arr, dr_arr = make_stretched_r_grid(1.6, 3.8, 10.0, 40, 20)
        bg = coronal_hole_background(r_arr, "C")
        mi = 16.0 * MP; x_i = 5.0 / 16.0
        vpar_arr = s_base["vpar_arr"]; dvpar = vpar_arr[1] - vpar_arr[0]
        vperp_arr = s_base["vperp_arr"]; dvperp = vperp_arr[1] - vperp_arr[0]
        a_ext = -bg["g_ms2"] + (5.0 * QE / mi) * bg["Epar_Vm"]
        dlnB_abs = np.abs(bg["dlnB_dr_Rs"]) / RSUN
        nu_u, _, _, _ = coulomb_collision_rates(r_arr, "O5+", bg)
        L_perp = 5.0e6 * np.sqrt((r_arr**2) * bg["f_r"])
        Om_i = x_i * bg["Omega_p"]
        du_L_base = (chandran2010_dv0_ms(r_arr) if mode == "chandran2010" else bg["v_wave_los_ms"] * np.sqrt(2.0)) * dus
        vth0 = np.sqrt(KB * bg["Tp_K"][0] / mi); u0 = bg["up_ms"][0]
        VP, VT = np.meshgrid(vpar_arr, vperp_arr, indexing="ij")
        G_inlet = VT * np.exp(-0.5 * (((VP - u0) / vth0)**2 + (VT / vth0)**2))
        G_inlet /= max(np.sum(G_inlet) * dvpar * dvperp, 1e-30)
        dt = 0.85 * np.min(dr_arr) / 1500.0e3; n_steps = int(np.ceil(22000.0 / dt))
        du_vA_base = {f"{rr:.2f}Rs": round(float(np.interp(rr, r_arr, np.maximum(0.0, (s_base["u_kms"] - s_base["up_kms"]) * 1e3) / bg["vA_ms"])), 3)
                      for rr in [2.10, 2.56, 3.07, 3.63, 5.00]}
        s_curr = s_base
        for _ in range(3):
            drift_fac = np.maximum(0.05, 1.0 - np.maximum(0.0, (s_curr["u_kms"] - s_curr["up_kms"]) * 1e3) / bg["vA_ms"])
            sxi = ((du_L_base * drift_fac) / (L_perp**0.25)) / (Om_i**0.25)
            G = np.zeros_like(s_base["G"])
            for ir in range(len(r_arr)):
                vth_r = np.sqrt(KB * bg["Tp_K"][ir] / mi); u_r = bg["up_ms"][ir]
                gi = VT * np.exp(-0.5 * (((VP - u_r) / vth_r)**2 + (VT / vth_r)**2))
                gi /= max(np.sum(gi) * dvpar * dvperp, 1e-30)
                G[ir] = gi * (u0 / max(u_r, 1e3))
            G = _step_fp_pde_numba(G, dr_arr, vpar_arr, dvpar, vperp_arr, dvperp,
                                   a_ext, dlnB_abs, bg["up_ms"], bg["Tp_K"], nu_u, bg["vA_ms"], bg["Omega_p"],
                                   np.zeros(len(r_arr)), 3.5, np.zeros(len(r_arr)), 1.5, 0.85,
                                   1, sxi, 0.25, 2.09, 0.13, x_i, mi, dt, n_steps, G_inlet)
            n_lin = np.sum(G, axis=(1, 2)) * dvpar * dvperp
            u_i = np.sum(G * vpar_arr[None, :, None], axis=(1, 2)) * dvpar * dvperp / np.maximum(n_lin, 1e-30)
            vp2 = np.sum(G * ((vpar_arr[None, :, None] - u_i[:, None, None])**2), axis=(1, 2)) * dvpar * dvperp / np.maximum(n_lin, 1e-30)
            vt2 = np.sum(G * (vperp_arr[None, None, :]**2), axis=(1, 2)) * dvpar * dvperp / np.maximum(n_lin, 1e-30)
            s_curr = {"r_Rs": r_arr, "u_kms": u_i / 1e3, "up_kms": bg["up_ms"] / 1e3,
                      "Tpar_MK": (mi * vp2 / KB) / 1e6, "Tperp_MK": (0.5 * mi * vt2 / KB) / 1e6,
                      "anisotropy": (0.5 * vt2) / np.maximum(vp2, 1e-6), "wperp_kms": np.sqrt(vt2) / 1e3,
                      "V1e_kms": np.sqrt(vt2 + bg["v_wave_los_ms"]**2) / 1e3, "B_T": bg["B_T"], "model": "C"}
        m_dr = uvcs_los_metrics(s_curr, "C", include_sensitivity=False)
        lf = m_dr["los_C99_full"]
        drift_chk[lbl] = {
            "base_du_over_vA": du_vA_base,
            "chi2_V_red_13dof": lf["chi2_V_red_13dof"],
            "chi2_R_red_14dof": lf["chi2_R_red_14dof"],
            "rms_V1e_kms": lf["rms_V1e_kms"],
            "2.56Rs": m_dr["snapshots"]["2.56Rs"],
            "3.07Rs": m_dr["snapshots"]["3.07Rs"],
            "3.63Rs": m_dr["snapshots"]["3.63Rs"],
        }

    # (d) 3-level FP grid convergence for ModelD4 & ModelD6
    grid_conv = {}
    for lbl, mode, dus, s_mid in [("ModelD4_WKB1p2", "wkb", 1.20, d4_sol), ("ModelD6_C10dv0_1p1", "chandran2010", 1.10, d6_sol)]:
        rows_g = []
        for nin, nout, nvp, nvt in [(32, 16, 36, 32), (40, 20, 48, 44), (52, 28, 60, 54)]:
            s = s_mid if (nin, nout, nvp, nvt) == (40, 20, 48, 44) else solve_fp_radial_2v(
                "O5+", "C", P_ref_ms3=0.0, is_stochastic=1, stoch_du_scale=dus,
                stoch_Lperp_b_m=5.0e6, stoch_alpha=0.25, stoch_c1=2.09, stoch_c2=0.13,
                stoch_dv0_mode=mode, n_inner=nin, n_outer=nout, Nvp=nvp, Nvt=nvt,
            )
            lm = evaluate_los_single_mode(s, "C", 1, 0, 0)
            rows_g.append({
                "grid": f"({nin}+{nout})x{nvp}x{nvt}",
                "chi2_V_red_13dof": lm["chi2_V_red_13dof"],
                "chi2_R_red_14dof": lm["chi2_R_red_14dof"],
                "Tperp_3p07Rs_MK": round(float(np.interp(3.07, s["r_Rs"], s["Tperp_MK"])), 2),
                "u_3p07Rs_kms": round(float(np.interp(3.07, s["r_Rs"], s["u_kms"])), 2),
            })
        grid_conv[lbl] = rows_g

    flattop_chk = run_stochastic_vperp_flattop_check()

    print("  [Deep verification D4/D6] VDF:", vdf_chk, "| Drift:", {k: (v["chi2_V_red_13dof"], v["chi2_R_red_14dof"]) for k, v in drift_chk.items()}, "| FlatTop:", {k: (v["chi2_V_red_13dof"], v["kappa_perp_3p07Rs"]) for k, v in flattop_chk.items()}, flush=True)
    return {
        "chandran2010_algebraic_vs_kinetic": alg_cmp,
        "exact_vdf_vs_bimaxwellian_collisional_los_stochastic": vdf_chk,
        "differential_drift_wave_frame_suppression": drift_chk,
        "fp_grid_convergence_stochastic": grid_conv,
        "vperp_dependent_flattop_check_KleinChandran2016": flattop_chk,
    }


@njit(parallel=True, cache=False)
def _step_fp_vperp_dep_stoch_numba(
    G, dr_arr, vpar_arr, dvpar, vperp_arr, dvperp,
    a_ext, dlnB_abs, up_arr, Tp_K, nu_c, Om_arr,
    stoch_xi_arr, stoch_alpha, stoch_c1, stoch_c2,
    x_i, mi, dt, n_steps, G_inlet,
):
    """Conservative FP-PDE with single-ion velocity-dependent D_SH(v_perp) (Klein & Chandran 2016)."""
    Nr, Nvp, Nvt = G.shape
    G_new = np.empty_like(G)
    Ap = np.zeros((Nr, Nvp - 1, Nvt))
    Bp = np.zeros((Nr, Nvp - 1, Nvt))
    At = np.zeros((Nr, Nvp, Nvt - 1))
    Bt = np.zeros((Nr, Nvp, Nvt - 1))
    one_m_a = 1.0 - stoch_alpha
    for ir in range(Nr):
        vth_c2 = KB * Tp_K[ir] / mi
        nuc = nu_c[ir]; up = up_arr[ir]; ae = a_ext[ir]; db = dlnB_abs[ir]
        Om_i = x_i * Om_arr[ir]; sxi = stoch_xi_arr[ir]
        for ip in range(Nvp - 1):
            vp_f = 0.5 * (vpar_arr[ip] + vpar_arr[ip + 1])
            wpar_f = vp_f - up
            for it in range(Nvt):
                vt = vperp_arr[it]
                drift_p = ae + 0.5 * vt * vt * db - nuc * wpar_f
                D_pp = max(nuc * vth_c2, 1e-12)
                w_cc = drift_p * dvpar / D_pp
                Ap[ir, ip, it] = (D_pp / dvpar) * _bernoulli(-w_cc)
                Bp[ir, ip, it] = (D_pp / dvpar) * _bernoulli(w_cc)
        Dsh_f = np.zeros(Nvt - 1)
        for it in range(Nvt - 1):
            vt_f = max(0.5 * (vperp_arr[it] + vperp_arr[it + 1]), 20.0e3)
            xi = sxi / (vt_f**one_m_a)
            if xi > 0.005:
                Dsh_f[it] = 0.5 * Om_i * (vt_f * vt_f) * stoch_c1 * (xi**3) * np.exp(-stoch_c2 / xi)
        for ip in range(Nvp):
            vp = vpar_arr[ip]
            for it in range(Nvt - 1):
                vt_f = 0.5 * (vperp_arr[it] + vperp_arr[it + 1])
                D_tt = max(nuc * vth_c2 + Dsh_f[it], 1e-12)
                drift_t = -(0.5 * vp * db + nuc) * vt_f
                w_cc = drift_t * dvperp / D_tt
                At[ir, ip, it] = (vt_f / vperp_arr[it]) * (D_tt / dvperp) * _bernoulli(-w_cc)
                Bt[ir, ip, it] = (vt_f / vperp_arr[it + 1]) * (D_tt / dvperp) * _bernoulli(w_cc)

    lp_all = np.zeros((Nr, Nvp)); dp_all = np.zeros((Nr, Nvp)); up_all = np.zeros((Nr, Nvp))
    rhsp_all = np.zeros((Nr, Nvp)); xp_all = np.zeros((Nr, Nvp)); cpp_all = np.zeros((Nr, Nvp)); dpp_all = np.zeros((Nr, Nvp))
    lt_all = np.zeros((Nr, Nvt)); dt_all = np.zeros((Nr, Nvt)); ut_all = np.zeros((Nr, Nvt))
    rhst_all = np.zeros((Nr, Nvt)); xt_all = np.zeros((Nr, Nvt)); cpt_all = np.zeros((Nr, Nvt)); dpt_all = np.zeros((Nr, Nvt))
    cp_fac = dt / dvpar; ct_fac = dt / dvperp
    for _ in range(n_steps):
        for ir in prange(Nr):
            inv_dr = dt / dr_arr[ir]
            for ip in range(Nvp):
                vp = vpar_arr[ip]; c_r = vp * inv_dr
                for it in range(Nvt):
                    if vp >= 0.0:
                        g_up = G_inlet[ip, it] if ir == 0 else G[ir - 1, ip, it]
                        G_new[ir, ip, it] = G[ir, ip, it] - c_r * (G[ir, ip, it] - g_up)
                    else:
                        g_dn = 0.0 if ir == Nr - 1 else G[ir + 1, ip, it]
                        G_new[ir, ip, it] = G[ir, ip, it] - c_r * (g_dn - G[ir, ip, it])
        for ir in prange(Nr):
            for ip in range(Nvp):
                for it in range(Nvt):
                    G[ir, ip, it] = G_new[ir, ip, it]
        for ir in prange(Nr):
            lp = lp_all[ir]; dp = dp_all[ir]; up_b = up_all[ir]
            rhsp = rhsp_all[ir]; xp = xp_all[ir]; cpp = cpp_all[ir]; dpp = dpp_all[ir]
            lt = lt_all[ir]; dt_b = dt_all[ir]; ut = ut_all[ir]
            rhst = rhst_all[ir]; xt = xt_all[ir]; cpt = cpt_all[ir]; dpt_b = dpt_all[ir]
            for it in range(Nvt):
                for ip in range(Nvp):
                    a_R = Ap[ir, ip, it] if ip < Nvp - 1 else 0.0
                    b_R = Bp[ir, ip, it] if ip < Nvp - 1 else 0.0
                    a_L = Ap[ir, ip - 1, it] if ip > 0 else 0.0
                    b_L = Bp[ir, ip - 1, it] if ip > 0 else 0.0
                    lp[ip] = -cp_fac * a_L; up_b[ip] = -cp_fac * b_R
                    dp[ip] = 1.0 + cp_fac * (a_R + b_L); rhsp[ip] = G[ir, ip, it]
                _thomas_solve_inplace(lp, dp, up_b, rhsp, xp, cpp, dpp, Nvp)
                for ip in range(Nvp): G[ir, ip, it] = xp[ip]
            for ip in range(Nvp):
                for it in range(Nvt):
                    a_R = At[ir, ip, it] if it < Nvt - 1 else 0.0
                    b_R = Bt[ir, ip, it] if it < Nvt - 1 else 0.0
                    a_L = At[ir, ip, it - 1] if it > 0 else 0.0
                    b_L = Bt[ir, ip, it - 1] if it > 0 else 0.0
                    lt[it] = -ct_fac * a_L; ut[it] = -ct_fac * b_R
                    dt_b[it] = 1.0 + ct_fac * (a_R + b_L); rhst[it] = G[ir, ip, it]
                _thomas_solve_inplace(lt, dt_b, ut, rhst, xt, cpt, dpt_b, Nvt)
                for it in range(Nvt): G[ir, ip, it] = xt[it]
    return G


def run_stochastic_vperp_flattop_check():
    """Verify thermal-moment D_SH(v_th) against Klein & Chandran (2016) v_perp-dependent D_SH(v_perp)."""
    r_arr, dr_arr = make_stretched_r_grid(1.6, 3.8, 10.0, 40, 20)
    bg = coronal_hole_background(r_arr, "C")
    mi = 16.0 * MP; x_i = 5.0 / 16.0
    a_ext = -bg["g_ms2"] + (5.0 * QE / mi) * bg["Epar_Vm"]
    dlnB_abs = np.abs(bg["dlnB_dr_Rs"]) / RSUN
    nu_u, _, _, _ = coulomb_collision_rates(r_arr, "O5+", bg)
    L_perp = 5.0e6 * np.sqrt((r_arr**2) * bg["f_r"])
    Om_i = x_i * bg["Omega_p"]
    Nvp, Nvt = 48, 44
    vpar_arr = np.linspace(-300.0e3, 1500.0e3, Nvp); dvpar = vpar_arr[1] - vpar_arr[0]
    vperp_arr = np.linspace(0.5 * 2200.0e3 / Nvt, 2200.0e3 - 0.5 * 2200.0e3 / Nvt, Nvt); dvperp = vperp_arr[1] - vperp_arr[0]
    VP, VT = np.meshgrid(vpar_arr, vperp_arr, indexing="ij")
    vth0 = np.sqrt(KB * bg["Tp_K"][0] / mi); u0 = bg["up_ms"][0]
    G_inlet = VT * np.exp(-0.5 * (((VP - u0) / vth0)**2 + (VT / vth0)**2))
    G_inlet /= max(np.sum(G_inlet) * dvpar * dvperp, 1e-30)
    dt = 0.85 * np.min(dr_arr) / 1500.0e3; n_steps = int(np.ceil(22000.0 / dt))
    r_obs, x_grid, v_grid, mu_nodes, mu_w, phi_nodes, ne2d, Te2d, vw2d, f2d = _get_los_grid_cache("C", 12.0, 241)

    out = {}
    for lbl, mode, dus in [("ModelD4_vperp_dep_1p20", "wkb", 1.20), ("ModelD6_vperp_dep_1p10", "chandran2010", 1.10)]:
        du_L = (chandran2010_dv0_ms(r_arr) if mode == "chandran2010" else bg["v_wave_los_ms"] * np.sqrt(2.0)) * dus
        sxi = (du_L / (L_perp**0.25)) / (Om_i**0.25)
        G = np.zeros((len(r_arr), Nvp, Nvt), dtype=np.float64)
        for ir in range(len(r_arr)):
            vr = np.sqrt(KB * bg["Tp_K"][ir] / mi); ur = bg["up_ms"][ir]
            gi = VT * np.exp(-0.5 * (((VP - ur) / vr)**2 + (VT / vr)**2))
            gi /= max(np.sum(gi) * dvpar * dvperp, 1e-30)
            G[ir] = gi * (u0 / max(ur, 1e3))
        G = _step_fp_vperp_dep_stoch_numba(G, dr_arr, vpar_arr, dvpar, vperp_arr, dvperp,
                                           a_ext, dlnB_abs, bg["up_ms"], bg["Tp_K"], nu_u, bg["Omega_p"],
                                           sxi, 0.25, 2.09, 0.13, x_i, mi, dt, n_steps, G_inlet)
        nl = np.sum(G, axis=(1, 2)) * dvpar * dvperp
        ui = np.sum(G * vpar_arr[None, :, None], axis=(1, 2)) * dvpar * dvperp / np.maximum(nl, 1e-30)
        vp2 = np.sum(G * ((vpar_arr[None, :, None] - ui[:, None, None])**2), axis=(1, 2)) * dvpar * dvperp / np.maximum(nl, 1e-30)
        vt2 = np.sum(G * (vperp_arr[None, None, :]**2), axis=(1, 2)) * dvpar * dvperp / np.maximum(nl, 1e-30)
        sol = {"r_Rs": r_arr, "u_kms": ui / 1e3, "up_kms": bg["up_ms"] / 1e3, "Tpar_MK": (mi * vp2 / KB) / 1e6,
               "Tperp_MK": (0.5 * mi * vt2 / KB) / 1e6, "anisotropy": (0.5 * vt2) / np.maximum(vp2, 1e-6),
               "wperp_kms": np.sqrt(vt2) / 1e3, "V1e_kms": np.sqrt(vt2 + bg["v_wave_los_ms"]**2) / 1e3,
               "B_T": bg["B_T"], "model": "C"}
        m = uvcs_los_metrics(sol, "C", include_sensitivity=False)
        lf = m["los_C99_full"]
        wa = np.sqrt(2.0 * KB * sol["Tpar_MK"] * 1e6 / mi) / 1e3
        pr_bm, _, _, _ = _los_profiles_numba(r_obs, x_grid, v_grid, r_arr, sol["u_kms"], sol["wperp_kms"], wa, ne2d, Te2d, vw2d, f2d, 6.5, 1, 0, 2, mu_nodes, mu_w, phi_nodes)
        G_norm = G / np.maximum(np.sum(G, axis=(1, 2), keepdims=True), 1e-30)
        pr_vdf = _los_exact_vdf_coll_numba(r_obs, x_grid, v_grid, r_arr, G_norm, vpar_arr / 1e3, vperp_arr / 1e3, ne2d, Te2d, vw2d, 6.5, 1)
        Vf_bm, _, _ = _fit_gauss_widths(pr_bm, v_grid); Vf_vdf, _, _ = _fit_gauss_widths(pr_vdf, v_grid)
        rel_d = np.abs(Vf_vdf - Vf_bm) / Vf_bm * 100.0
        k3 = int(np.argmin(np.abs(r_arr - 3.07)))
        gk = G[k3]; nk = np.sum(gk) * dvpar * dvperp
        vt2k = np.sum(gk * vperp_arr[None, :]**2) * dvpar * dvperp / nk
        vt4k = np.sum(gk * vperp_arr[None, :]**4) * dvpar * dvperp / nk
        out[lbl] = {
            "chi2_V_red_13dof": lf["chi2_V_red_13dof"],
            "chi2_R_red_14dof": lf["chi2_R_red_14dof"],
            "rms_V1e_kms": lf["rms_V1e_kms"],
            "Tperp_2p56_3p07_MK": [m["snapshots"]["2.56Rs"]["Tperp_MK"], m["snapshots"]["3.07Rs"]["Tperp_MK"]],
            "u_2p56_3p07_kms": [m["snapshots"]["2.56Rs"]["u_kms"], m["snapshots"]["3.07Rs"]["u_kms"]],
            "kappa_perp_3p07Rs": round(float(vt4k / (2.0 * vt2k**2)), 3),
            "exact_vdf_max_mean_V1e_diff_pct": [round(float(np.max(rel_d)), 2), round(float(np.mean(rel_d)), 2)],
        }
    return out


def run_nonlinear_coulomb_sensitivity():
    """Re-optimize P_ref under LOS forward modelling with self-consistent nonlinear nu_u(T_i, |u_i-u_p|)."""
    out = {}
    for label, eO, fP, eP in [
        ("ModelB_pure_parallel_eta1p5_nlCoulomb", 3.5, 1.0, 1.5),
        ("ModelC1_hybrid_fP0p25_nlCoulomb", 3.2, 0.25, 1.5),
    ]:
        best_c2 = 1e18; best_P = 3.0e8
        scan = []
        for P_try in [2.4e8, 2.8e8, 3.2e8, 3.6e8]:
            s_try = solve_fp_radial_2v_nonlinear_coulomb("O5+", "C", P_try, eO, fP, eP, 0.85,
                                                         n_inner=32, n_outer=16, Nvp=40, Nvt=36, n_iter=3)
            lm = evaluate_los_single_mode(s_try, "C", 1, 0, 0)
            scan.append({"P_ref_ms3": P_try, "chi2_V_red": lm["chi2_V_red_13dof"], "chi2_R_red": lm["chi2_R_red_14dof"]})
            if lm["chi2_V_red_13dof"] < best_c2:
                best_c2 = lm["chi2_V_red_13dof"]
                best_P = float(P_try)
        sO = solve_fp_radial_2v_nonlinear_coulomb("O5+", "C", best_P, eO, fP, eP, 0.85)
        sM = solve_fp_radial_2v_nonlinear_coulomb("Mg9+", "C", best_P, eO, fP, eP, 0.85)
        sH = solve_fp_radial_2v_nonlinear_coulomb("He2+", "C", best_P, eO, fP, eP, 0.85)
        mO = uvcs_los_metrics(sO, model_bg="C", include_sensitivity=True)
        multi = {}
        for rr in [2.10, 2.56, 3.07, 3.50]:
            wO = float(np.interp(rr, sO["r_Rs"], sO["wperp_kms"]))
            wM = float(np.interp(rr, sM["r_Rs"], sM["wperp_kms"]))
            wH = float(np.interp(rr, sH["r_Rs"], sH["wperp_kms"]))
            TO = float(np.interp(rr, sO["r_Rs"], sO["Tperp_MK"]))
            TM = float(np.interp(rr, sM["r_Rs"], sM["Tperp_MK"]))
            TH = float(np.interp(rr, sH["r_Rs"], sH["Tperp_MK"]))
            uO = float(np.interp(rr, sO["r_Rs"], sO["u_kms"]))
            uM = float(np.interp(rr, sM["r_Rs"], sM["u_kms"]))
            uH = float(np.interp(rr, sH["r_Rs"], sH["u_kms"]))
            multi[f"{rr:.2f}Rs"] = {
                "Tperp_O5_Mg9_He2_MK": [round(TO, 1), round(TM, 1), round(TH, 1)],
                "wperp_O5_Mg9_He2_kms": [round(wO, 1), round(wM, 1), round(wH, 1)],
                "T_per_nuc_O5_over_Mg9": round((TO / 16.0) / max(TM / 24.0, 1e-6), 3),
                "wperp_He2_over_O5": round(wH / max(wO, 1.0), 3),
                "u_O5_Mg9_He2_kms": [round(uO, 1), round(uM, 1), round(uH, 1)],
                "u_He2_over_O5": round(uH / max(uO, 1.0), 3),
            }
        out[label] = {
            "P_ref_opt_ms3": round(best_P, 1),
            "P_scan_curve": scan,
            "O5_uvcs_FP": mO,
            "fixed_point_last_rel_shift_O5_Mg9_He2": [
                sO["fp_last_iter_rel_shift"], sM["fp_last_iter_rel_shift"], sH["fp_last_iter_rel_shift"]
            ],
            "multi_species_O5_Mg9_He2": multi,
        }
        lf = mO["los_C99_full"]
        print(f"  NL-Coulomb {label}: P_opt={best_P:.2e} LOS chi2/13={lf['chi2_V_red_13dof']} chi2R/14={lf['chi2_R_red_14dof']} | "
              f"(T/A)_O5/Mg9={multi['2.10Rs']['T_per_nuc_O5_over_Mg9']}/{multi['2.56Rs']['T_per_nuc_O5_over_Mg9']}/"
              f"{multi['3.07Rs']['T_per_nuc_O5_over_Mg9']}/{multi['3.50Rs']['T_per_nuc_O5_over_Mg9']} | "
              f"2.10Rs w_He/w_O5={multi['2.10Rs']['wperp_He2_over_O5']}", flush=True)
    return out


def compute_energetic_and_empirical_audit(P_los_opt=4.0e8, P_nl_opt=3.0e8):
    ro = np.array([x[0] for x in CRANMER2008_TABLE1])
    vo = np.array([x[1] for x in CRANMER2008_TABLE1])
    dv = np.array([x[2] for x in CRANMER2008_TABLE1])
    poly_floor = {}
    for deg in [1, 2, 3]:
        p = np.polyfit(ro, vo, deg, w=1.0 / dv)
        c2 = float(np.sum(((np.polyval(p, ro) - vo) / dv)**2))
        poly_floor[f"deg{deg}"] = {"chi2": round(c2, 2), "chi2_red": round(c2 / (14 - deg - 1), 2)}

    ab_O5 = SPECIES["O5+"]["abun"]
    r_chk = np.array([2.1, 2.5, 3.0])
    bg = coronal_hole_background(r_chk, "C")
    L_perp = 3.0e7 * np.sqrt((r_chk**2) * bg["f_r"])
    eps_over_rhop = (bg["v_wave_los_ms"]**3) / L_perp
    en_rows = []
    for label, Pref in [("P_los_nl_opt", P_nl_opt), ("P_los_lin_opt", P_los_opt)]:
        ampO, ampP = build_wave_amplitude_profiles(bg, Pref, model="C", eta_O=3.2, f_P=0.25, eta_P=1.5, kstar_P=0.85)
        for i, rr in enumerate(r_chk):
            dO, _, dP, _, _ = eval_ql_diffusion_at_wpar(5.0 / 16.0, 0.0, bg["vA_ms"][i], bg["Omega_p"][i],
                                                        ampO[i], 3.2, ampP[i], 1.5, 0.85, 0, 0.0, 1e5)
            q_per_mass_O5 = 2.0 * (dO + dP)
            frac_all_O = (16.0 * 5.4e-4) * q_per_mass_O5 / eps_over_rhop[i]
            frac_O5_ion = (16.0 * ab_O5) * q_per_mass_O5 / eps_over_rhop[i]
            en_rows.append({
                "case": label, "P_ref_ms3": round(float(Pref), 1), "r_Rs": float(rr),
                "n_O5_over_np": ab_O5,
                "eps_turb_over_rhop_m2s3": round(float(eps_over_rhop[i]), 1),
                "Q_O5_over_mO5_m2s3": round(float(q_per_mass_O5), 1),
                "mass_specific_heating_ratio_vs_cascade": round(float(q_per_mass_O5 / eps_over_rhop[i]), 2),
                "volumetric_power_frac_O5_ion_pct": round(float(100.0 * frac_O5_ion), 2),
                "volumetric_power_frac_all_O_pct": round(float(100.0 * frac_all_O), 2),
            })
    return {"uvcs_table1_empirical_scatter_floor": poly_floor, "coronal_cascade_energetic_audit": en_rows}


def main():
    t_start = time.time()
    print("1. Running analytical limit validations, Cranmer+08 LOS benchmark, FP-vs-MC check, and convergence tables...", flush=True)
    val = run_validation_and_convergence()
    with open(os.path.join(OUT_DIR, "kinetic_validation_and_convergence.json"), "w") as f:
        json.dump(val, f, indent=2)

    print("\n2. Confronting 4 collisionless wave/turbulence models against ALL 14 Cranmer+08 UVCS O VI + Mg9+ + He2+ with full LOS forward modelling...", flush=True)
    models_res, oldP_diag, mom_budget, phase_res, ablations, prof_df, c1_P_opt, d4_sol, d6_sol = run_uvcs_four_model_confrontation()
    print("\n3. Running self-consistent nonlinear-Coulomb LOS re-optimization...", flush=True)
    nl_coul = run_nonlinear_coulomb_sensitivity()
    print("\n4. Running Model D stochastic-heating closure sensitivity sweep (Chandran 2010 & Johnston+25)...", flush=True)
    stoch_sweep = run_stochastic_closure_sweep(d4_sol=d4_sol, d6_sol=d6_sol)
    P_nl_c1 = nl_coul["ModelC1_hybrid_fP0p25_nlCoulomb"]["P_ref_opt_ms3"]
    audit = compute_energetic_and_empirical_audit(P_los_opt=c1_P_opt, P_nl_opt=P_nl_c1)

    prof_df.to_csv(os.path.join(OUT_DIR, "uvcs_radial_profiles.csv"), index=False)
    with open(os.path.join(OUT_DIR, "uvcs_confrontation_results.json"), "w") as f:
        json.dump({
            "four_model_confrontation": models_res,
            "stochastic_heating_closure_sweep": stoch_sweep,
            "old_plane_of_sky_amplitude_los_check_ModelC1": oldP_diag,
            "cgl_momentum_budget_ModelC1": mom_budget,
            "causal_ablations_ModelC1": ablations,
            "nonlinear_coulomb_sensitivity": nl_coul,
            "inhomogeneous_O5_Mg9_phase_diagram_P4e8": phase_res,
            "energetic_and_empirical_audit": audit,
        }, f, indent=2)
    print(f"\nDone in {(time.time() - t_start)/60.0:.1f} min. Saved all JSON/CSV artifacts to {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
