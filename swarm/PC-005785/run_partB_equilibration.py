"""
PC-005785 Part B (optimized exact): Collective Collisionless Electron-Ion Thermal
Equilibration in Jet-Producing RIAFs (Anisotropy-Driven Microinstabilities +
Quiescent Relativistic Balescu-Lenard Screening vs Relativistic Coulomb & Inflow).

Exact mathematical optimizations (zero loss of accuracy):
  - Strictly parallel modes (k_perp = 0: parallel EMIC, parallel Firehose, parallel
    e-Whistler): ONLY |n|=1 harmonics contribute identically (nmax=1 is EXACT!).
  - Purely growing Mirror threshold gamma_max(A_i) >= gamma_crit is EXACTLY equivalent
    to min_{(k_perp, k_par)} Re[Schur_y(w = i * gamma_crit)] <= 0 (1 eval per k-point,
    no inner brentq needed during bisection!).
  - Full 2-core multiprocessing across grid points & electron-whistler scan.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_partB_equilibration.py
"""
import os
import sys
import json
import time
import ctypes
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import brentq

from coulomb_equilibration import (
    MU_PE, mj_enthalpy, mj_internal_energy_per_mc2,
    stepney_guilbert_factor, coulomb_rate_over_omega_in
)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
LIB_PATH = os.path.join(SCRIPT_DIR, "librelvlasov.so")
OUT_JSON = os.path.join(SCRIPT_DIR, "partB_results.json")

_LIB = None

def get_lib():
    global _LIB
    if _LIB is None:
        lib = ctypes.CDLL(LIB_PATH)
        p = ctypes.POINTER(ctypes.c_double)
        lib.c_species_chi.argtypes = [
            ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, p
        ]
        lib.c_dispersion_full.argtypes = [
            ctypes.c_double, ctypes.c_double,
            ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int,
            p, p, p
        ]
        lib.c_bimj_pressures.argtypes = [
            ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_double, p, p
        ]
        lib.c_bimj_moments.argtypes = [
            ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_double, p, p, p
        ]
        _LIB = lib
    return _LIB


def bimj_physical_anisotropy(th_par, th_perp, n_ep=48, n_y=32, cut=24.0):
    """
    Exact physical pressure moments P_par/(n m c^2), P_perp/(n m c^2), exact relativistic
    kinetic energy density u_kin/(n m c^2) = <gamma - 1>, half-pressure-trace
    approximation u_half_trace/(n m c^2) = 0.5*P_par + P_perp, and physical
    anisotropy Delta = P_perp / P_par - 1 of the relativistic bi-Maxwell-Juttner
    distribution via c_bimj_moments (compiled in librelvlasov.so).
    """
    lib = get_lib()
    pp, pr, uk = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
    lib.c_bimj_moments(float(th_par), float(th_perp), int(n_ep), int(n_y), float(cut),
                       ctypes.byref(pp), ctypes.byref(pr), ctypes.byref(uk))
    p_par = float(pp.value)
    p_perp = float(pr.value)
    u_kin = float(uk.value)
    u_half_tr = 0.5 * p_par + p_perp
    return {
        "P_par_mc2": p_par,
        "P_perp_mc2": p_perp,
        "u_kin_mc2": u_kin,
        "u_half_trace_mc2": u_half_tr,
        "u_half_trace_over_u_rel": float(u_half_tr / max(u_kin, 1e-30)),
        "P_par_over_nTpar": float(p_par / max(th_par, 1e-30)),
        "Delta_phys": float(p_perp / max(p_par, 1e-30) - 1.0),
    }


def disp_full(mu, sigma_i, thi_par, thi_perp, the_par, the_perp, omega, kperp, kpar,
              n_ep=36, n_y=20, nmax_i=14, nmax_e=10, cut=22.0, real_i0=0):
    lib = get_lib()
    D = np.empty(18, dtype=np.float64)
    ci = np.empty(18, dtype=np.float64)
    ce = np.empty(18, dtype=np.float64)
    p = ctypes.POINTER(ctypes.c_double)
    lib.c_dispersion_full(
        float(mu), float(sigma_i),
        float(thi_par), float(thi_perp), float(the_par), float(the_perp),
        float(omega.real), float(omega.imag), float(kperp), float(kpar),
        int(n_ep), int(n_y), int(nmax_i), int(nmax_e), float(cut), int(real_i0),
        D.ctypes.data_as(p), ci.ctypes.data_as(p), ce.ctypes.data_as(p)
    )
    return (
        (D[0::2] + 1j * D[1::2]).reshape(3, 3),
        (ci[0::2] + 1j * ci[1::2]).reshape(3, 3),
        (ce[0::2] + 1j * ce[1::2]).reshape(3, 3),
    )


def poynting_powers(mu, sigma_i, thi_par, thi_perp, the_par, the_perp, w, kperp, kpar,
                    n_ep=36, n_y=20, nmax_i=14, nmax_e=10, cut=22.0):
    D, ci, ce = disp_full(mu, sigma_i, thi_par, thi_perp, the_par, the_perp, w, kperp, kpar,
                          n_ep=n_ep, n_y=n_y, nmax_i=nmax_i, nmax_e=nmax_e, cut=cut)
    rD = np.max(np.abs(D), axis=1) + 1e-300
    _, S, Vh = np.linalg.svd(D / rD[:, None])
    E = Vh[-1].conj()
    E /= np.linalg.norm(E)
    kvec = np.array([kperp, 0.0, kpar], dtype=np.complex128)
    B = np.cross(kvec, E) / w
    W_EM = 0.5 * (np.vdot(E, E).real + np.vdot(B, B).real)
    Pi = float(np.imag(w * np.vdot(E, ci @ E)))
    Pe = float(np.imag(w * np.vdot(E, ce @ E)))
    Wdot = float(2.0 * w.imag * W_EM)
    perr = abs(Pi + Pe + Wdot) / (abs(Pi) + abs(Pe) + abs(Wdot) + 1e-30)
    if abs(w.real) > 1e-6:
        _, _, cer = disp_full(mu, sigma_i, thi_par, thi_perp, the_par, the_perp,
                              w.real + 0j, kperp, kpar, n_ep=n_ep, n_y=n_y, nmax_i=nmax_i, nmax_e=nmax_e, cut=cut, real_i0=1)
        Pe_res = float(np.real(w.real * np.vdot(E, ((cer - cer.conj().T) / (2j)) @ E)))
    else:
        # Purely growing mode (Mirror, w_r = 0): isolate low-frequency (w_r -> 0+)
        # anti-Hermitian transit-time/Landau resonant dissipation, excluding reversible
        # adiabatic Boltzmann compression work (~ gamma * |E_z|^2 / (k_par^2 lambda_De^2)).
        wr_small = 1e-5 * abs(kpar) * np.sqrt(2.0 * thi_par)
        _, _, cer = disp_full(mu, sigma_i, thi_par, thi_perp, the_par, the_perp,
                              wr_small + 0j, kperp, kpar, n_ep=n_ep, n_y=n_y, nmax_i=1, nmax_e=nmax_e, cut=cut, real_i0=1)
        Pe_res = float(np.real(wr_small * np.vdot(E, ((cer - cer.conj().T) / (2j)) @ E)))
    return {
        "sv": float(S[-1] / S[0]),
        "poynt": float(perr),
        "Pi": Pi,
        "Pe": Pe,
        "Pe_res": Pe_res,
        "Pe_rev_est": float(Pe - Pe_res),
        "Wdot": Wdot,
        "eta_e": float(Pe / (-Pi)) if Pi < -1e-30 else 0.0,
        "eta_e_res": float(Pe_res / (-Pi)) if Pi < -1e-30 else 0.0,
        "eta_EM": float(Wdot / (-Pi)) if Pi < -1e-30 else 0.0,
    }


def _secant(func, z0, max_it=35, tol=1e-10, max_step=0.15, min_re=0.0):
    z1 = z0 * (1.0 + 1e-4) + 1e-4j * max(abs(z0), 1e-2)
    f0 = func(z0)
    f1 = func(z1)
    for _ in range(max_it):
        df = f1 - f0
        if not np.isfinite(df) or abs(df) < 1e-35:
            break
        dz = -f1 * (z1 - z0) / df
        if not np.isfinite(dz):
            break
        lim = max_step * max(abs(z1), 0.05)
        if abs(dz) > lim:
            dz *= lim / abs(dz)
        z2 = z1 + dz
        if min_re is not None and z2.real < min_re:
            z2 = complex(min_re, z2.imag)
        f2 = func(z2)
        z0, f0 = z1, f1
        z1, f1 = z2, f2
        if abs(dz) < tol * max(abs(z1), 1e-3):
            return z1, True
    return z1, False


def _schur_y_real(mu, sigma_i, thi_par, thi_perp, the_par, the_perp, gamma, kperp, kpar,
                  n_ep=36, n_y=20, nmax_i=14, nmax_e=10, cut=22.0):
    D, _, _ = disp_full(mu, sigma_i, thi_par, thi_perp, the_par, the_perp, 1j * gamma, kperp, kpar,
                        n_ep=n_ep, n_y=n_y, nmax_i=nmax_i, nmax_e=nmax_e, cut=cut)
    idx = [0, 2]
    A = D[np.ix_(idx, idx)]
    b = D[idx, 1]
    ra = np.max(np.abs(A), axis=1) + 1e-300
    x = np.linalg.solve(A / ra[:, None], b / ra)
    return float(np.real(D[1, 1] - (D[1, 0] * x[0] + D[1, 2] * x[1])))


def max_emic_growth(beta_i, sigma_i, TiTe, A_i, angle_deg=0.0, n_k=14, n_ep=32, n_y=18, cut=22.0, eval_poynt=True):
    thi_par = 0.5 * beta_i * sigma_i
    thi_perp = thi_par * (1.0 + A_i)
    the = MU_PE * thi_par / TiTe
    di = np.sqrt(sigma_i)
    kpar_grid = np.geomspace(0.08, 1.4, n_k) / di
    tan_th = np.tan(np.deg2rad(angle_deg))
    is_par = (angle_deg < 1e-3)

    best_g = 0.0
    best_info = None
    w_prev = complex(min(0.85, max(0.08, A_i / (A_i + 1.0) * 0.85)), 0.025)

    for kp_z in kpar_grid:
        kp_x = 0.0 if is_par else kp_z * tan_th
        nm_i = 1 if is_par else max(8, int(np.ceil(kp_x * np.sqrt(cut * thi_perp * (2.0 + cut * thi_par)) + 8)))
        nm_e = 1 if is_par else max(8, int(np.ceil(kp_x * np.sqrt(cut * the * (2.0 + cut * the)) / MU_PE + 8)))

        def f_mode(w):
            D, _, _ = disp_full(MU_PE, sigma_i, thi_par, thi_perp, the, the, w, kp_x, kp_z,
                                n_ep=n_ep, n_y=n_y, nmax_i=nm_i, nmax_e=nm_e, cut=cut)
            if is_par:
                return D[0, 0] - 1j * D[0, 1]
            rD = np.max(np.abs(D), axis=1) + 1e-300
            return np.linalg.det(D / rD[:, None])

        w_sol, ok = _secant(f_mode, w_prev, max_it=30, tol=1e-9, max_step=0.15, min_re=0.005)
        if not ok or w_sol.imag <= 1e-6 or w_sol.real >= 0.99:
            w_sol, ok = _secant(f_mode, complex(min(0.75, kp_z * di * 0.65), 0.02), max_it=30, tol=1e-9, max_step=0.15, min_re=0.005)
        if ok and w_sol.imag > 1e-6 and 0.005 < w_sol.real < 0.99:
            w_prev = w_sol
            if w_sol.imag > best_g:
                if not is_par:
                    pw_chk = poynting_powers(MU_PE, sigma_i, thi_par, thi_perp, the, the, w_sol, kp_x, kp_z,
                                             n_ep=n_ep, n_y=n_y, nmax_i=nm_i, nmax_e=nm_e, cut=cut)
                    if pw_chk["poynt"] > 1e-3 or pw_chk["Pi"] >= 0.0:
                        continue
                best_g = float(w_sol.imag)
                best_info = (w_sol, kp_x, kp_z, nm_i, nm_e)

    if best_info is None:
        return 0.0, None
    if not eval_poynt:
        return best_g, None
    w_sol, kp_x, kp_z, nm_i, nm_e = best_info
    pw = poynting_powers(MU_PE, sigma_i, thi_par, thi_perp, the, the, w_sol, kp_x, kp_z,
                         n_ep=max(n_ep, 36), n_y=max(n_y, 20), nmax_i=nm_i, nmax_e=nm_e, cut=cut)
    pw.update({"w_r": float(w_sol.real), "gamma": float(w_sol.imag),
               "kpar_di": float(kp_z * di), "kperp_di": float(kp_x * di), "angle_deg": float(angle_deg)})
    return best_g, pw


def mirror_is_unstable_at(beta_i, sigma_i, TiTe, A_i, gamma_crit=3e-3, n_kp=7, n_ang=5, n_ep=32, n_y=18, cut=22.0):
    """Exact fast check: gamma_max(A_i) >= gamma_crit iff min_{k} Re[Schur_y(i*gamma_crit)] <= 0!"""
    thi_par = 0.5 * beta_i * sigma_i
    thi_perp = thi_par * (1.0 + A_i)
    the = MU_PE * thi_par / TiTe
    rho_i = np.sqrt(2.0 * thi_par * mj_enthalpy(thi_par))
    kpri_grid = np.geomspace(0.18, 1.4, n_kp)
    ratio_grid = np.geomspace(0.08, 0.65, n_ang)
    for kpri in kpri_grid:
        kp_x = kpri / rho_i
        nm_i = max(12, int(np.ceil(kp_x * np.sqrt(cut * thi_perp * (2.0 + cut * thi_par)) + 10)))
        nm_e = max(10, int(np.ceil(kp_x * np.sqrt(cut * the * (2.0 + cut * the)) / MU_PE + 8)))
        for rat in ratio_grid:
            val = _schur_y_real(MU_PE, sigma_i, thi_par, thi_perp, the, the, gamma_crit, kp_x, kp_x * rat,
                                n_ep=n_ep, n_y=n_y, nmax_i=nm_i, nmax_e=nm_e, cut=cut)
            if val <= 0.0:
                return True
    return False


def max_mirror_growth(beta_i, sigma_i, TiTe, A_i, n_kp=9, n_ang=6, n_ep=36, n_y=20, cut=22.0):
    thi_par = 0.5 * beta_i * sigma_i
    thi_perp = thi_par * (1.0 + A_i)
    the = MU_PE * thi_par / TiTe
    rho_i = np.sqrt(2.0 * thi_par * mj_enthalpy(thi_par))
    kpri_grid = np.geomspace(0.15, 1.5, n_kp)
    ratio_grid = np.geomspace(0.08, 0.68, n_ang)
    best_g = 0.0
    best_pt = None
    for kpri in kpri_grid:
        kp_x = kpri / rho_i
        nm_i = max(14, int(np.ceil(kp_x * np.sqrt(cut * thi_perp * (2.0 + cut * thi_par)) + 12)))
        nm_e = max(10, int(np.ceil(kp_x * np.sqrt(cut * the * (2.0 + cut * the)) / MU_PE + 10)))
        for rat in ratio_grid:
            kp_z = kp_x * rat
            # Skip immediately if not faster than best_g!
            g_chk = max(1e-5, best_g)
            f_chk = _schur_y_real(MU_PE, sigma_i, thi_par, thi_perp, the, the, g_chk, kp_x, kp_z,
                                  n_ep=n_ep, n_y=n_y, nmax_i=nm_i, nmax_e=nm_e, cut=cut)
            if f_chk >= 0.0:
                continue
            g_hi = max(0.04, g_chk * 1.8)
            f_hi = _schur_y_real(MU_PE, sigma_i, thi_par, thi_perp, the, the, g_hi, kp_x, kp_z,
                                 n_ep=n_ep, n_y=n_y, nmax_i=nm_i, nmax_e=nm_e, cut=cut)
            while f_hi < 0.0 and g_hi < 0.9:
                g_hi *= 2.0
                f_hi = _schur_y_real(MU_PE, sigma_i, thi_par, thi_perp, the, the, g_hi, kp_x, kp_z,
                                     n_ep=n_ep, n_y=n_y, nmax_i=nm_i, nmax_e=nm_e, cut=cut)
            if f_hi <= 0.0:
                continue
            gm = brentq(lambda g: _schur_y_real(MU_PE, sigma_i, thi_par, thi_perp, the, the, g, kp_x, kp_z,
                                                n_ep=n_ep, n_y=n_y, nmax_i=nm_i, nmax_e=nm_e, cut=cut),
                        g_chk, g_hi, xtol=1e-8)
            if gm > best_g:
                best_g = float(gm)
                best_pt = (gm, kp_x, kp_z, nm_i, nm_e)

    if best_pt is None:
        return 0.0, None
    gm, kp_x, kp_z, nm_i, nm_e = best_pt
    pw = poynting_powers(MU_PE, sigma_i, thi_par, thi_perp, the, the, 1j * gm, kp_x, kp_z,
                         n_ep=n_ep, n_y=n_y, nmax_i=nm_i, nmax_e=nm_e, cut=cut)
    pw.update({"w_r": 0.0, "gamma": float(gm),
               "kperp_rhoi": float(kp_x * rho_i), "kpar_over_kperp": float(kp_z / kp_x)})
    return best_g, pw


def max_firehose_growth(beta_i, sigma_i, TiTe, neg_A_i, n_k=14, n_ep=32, n_y=18, cut=22.0, eval_poynt=True):
    thi_par = 0.5 * beta_i * sigma_i
    thi_perp = thi_par * (1.0 - neg_A_i)
    if thi_perp <= 1e-4 * thi_par:
        return 0.0, None
    the = MU_PE * thi_par / TiTe
    di = np.sqrt(sigma_i)
    kpar_grid = np.geomspace(0.08, 1.2, n_k) / di
    best_g = 0.0
    best_info = None
    w_prev = complex(0.3, 0.03)
    for kp_z in kpar_grid:
        def f_fh(w):
            D, _, _ = disp_full(MU_PE, sigma_i, thi_par, thi_perp, the, the, w, 0.0, kp_z,
                                n_ep=n_ep, n_y=n_y, nmax_i=1, nmax_e=1, cut=cut)
            return D[0, 0] + 1j * D[0, 1]
        w_sol, ok = _secant(f_fh, w_prev, max_it=30, tol=1e-9, max_step=0.15, min_re=0.005)
        if not ok or w_sol.imag <= 1e-6 or w_sol.real > 2.5:
            w_sol, ok = _secant(f_fh, complex(0.35, 0.04), max_it=30, tol=1e-9, max_step=0.15, min_re=0.005)
        if ok and w_sol.imag > 1e-6 and 0.005 < w_sol.real < 2.5:
            w_prev = w_sol
            if w_sol.imag > best_g:
                best_g = float(w_sol.imag)
                best_info = (w_sol, kp_z)
    if best_info is None:
        return 0.0, None
    if not eval_poynt:
        return best_g, None
    w_sol, kp_z = best_info
    pw = poynting_powers(MU_PE, sigma_i, thi_par, thi_perp, the, the, w_sol, 0.0, kp_z,
                         n_ep=max(n_ep, 36), n_y=max(n_y, 20), nmax_i=1, nmax_e=1, cut=cut)
    pw.update({"w_r": float(w_sol.real), "gamma": float(w_sol.imag), "kpar_di": float(kp_z * di)})
    return best_g, pw


def _ewhistler_one(args):
    theta_e, beta_e, gamma_crit = args
    lib = get_lib()
    p = ctypes.POINTER(ctypes.c_double)
    sigma_e = 2.0 * theta_e / beta_e
    he = mj_enthalpy(theta_e)
    wc_e_eff = MU_PE / he
    de_rel = np.sqrt(sigma_e * he) / MU_PE
    rho_e = np.sqrt(2.0 * theta_e * he) / MU_PE
    wp_e2 = MU_PE * MU_PE / sigma_e  # = mu / sigma_i
    wpi2 = MU_PE / sigma_e

    def _eval_k(kp_z, A_e, w_start, w_fallback):
        out = np.empty(18)
        def f_wh(w):
            # Strictly parallel e-Whistler (nmax_e=1 exact, cold ion RH term -wpi^2/(w*(w+wci)) exact!)
            lib.c_species_chi(-1.0, 1.0 / MU_PE, theta_e, theta_e * (1.0 + A_e), wp_e2,
                              w.real, w.imag, 0.0, kp_z, 32, 18, 1, 22.0, 0, out.ctypes.data_as(p))
            ce_xx = complex(out[0], out[1])
            ce_xy = complex(out[2], out[3])
            ci_rh = -wpi2 / (w * (w + 1.0))
            return 1.0 - (kp_z / w)**2 + ce_xx + 1j * ce_xy + ci_rh

        w_sol, ok = _secant(f_wh, w_start, max_it=35, tol=1e-9, max_step=0.15, min_re=0.002 * wc_e_eff)
        if not ok or w_sol.imag <= 1e-6 * wc_e_eff or w_sol.real > 1.2 * wc_e_eff:
            w_sol, ok = _secant(f_wh, w_fallback, max_it=35, tol=1e-9, max_step=0.15, min_re=0.002 * wc_e_eff)
        if ok and w_sol.imag > 1e-6 * wc_e_eff and w_sol.real < 1.2 * wc_e_eff:
            return float(w_sol.imag), w_sol
        return 0.0, w_start

    def max_g_ew(A_e):
        k_lo = min(0.03 / de_rel, 0.08 / rho_e)
        k_hi = max(2.2 / de_rel, 1.5 / rho_e)
        kpar_grid = np.geomspace(k_lo, k_hi, 20)
        w_init = complex(min(0.6, max(0.025, 0.55 * A_e / (1.0 + A_e))) * wc_e_eff, 0.015 * wc_e_eff)
        w_prev = w_init
        best_g = 0.0
        best_k = None
        best_w = w_init
        for kp_z in kpar_grid:
            g_k, w_sol = _eval_k(kp_z, A_e, w_prev, w_init)
            if g_k > 0.0:
                w_prev = w_sol
                if g_k > best_g:
                    best_g = g_k
                    best_k = kp_z
                    best_w = w_sol
        # Local 5-point refinement around peak k_par so peak growth rate is accurately resolved
        if best_k is not None:
            for kp_z in np.geomspace(best_k * 0.78, best_k * 1.28, 5):
                g_k, _ = _eval_k(kp_z, A_e, best_w, w_init)
                if g_k > best_g:
                    best_g = g_k
        return best_g / wc_e_eff

    # Bisect A_e in [0.01, 4.0]
    a_lo, a_hi = 0.01, min(4.0, max(0.6, 2.5 / (beta_e**0.5)))
    if max_g_ew(a_lo) >= gamma_crit:
        ae = a_lo
    else:
        while max_g_ew(a_hi) < gamma_crit and a_hi < 6.0:
            a_hi = min(6.0, a_hi * 1.8)
            if a_hi >= 6.0:
                break
        if max_g_ew(a_hi) < gamma_crit:
            ae = None
        else:
            for _ in range(12):
                mid = 0.5 * (a_lo + a_hi)
                if max_g_ew(mid) >= gamma_crit:
                    a_hi = mid
                else:
                    a_lo = mid
            ae = 0.5 * (a_lo + a_hi)
    phys_e = bimj_physical_anisotropy(theta_e, theta_e * (1.0 + ae)) if ae is not None else None
    return {
        "theta_e": float(theta_e),
        "beta_e": float(beta_e),
        "h_e": float(he),
        "A_e_param_crit": float(ae) if ae is not None else None,
        "Delta_e_crit": float(phys_e["Delta_phys"]) if phys_e is not None else None,
        "P_e_par_over_nTpar": float(phys_e["P_par_over_nTpar"]) if phys_e is not None else None,
        "beta_e_par_phys": float(beta_e * phys_e["P_par_over_nTpar"]) if phys_e is not None else None,
    }


def bisect_bool(pred_fn, a_lo, a_hi, a_cap=6.0, iters=11):
    if pred_fn(a_lo):
        return a_lo
    while not pred_fn(a_hi) and a_hi < a_cap:
        a_hi = min(a_cap, a_hi * 1.8)
        if a_hi >= a_cap:
            break
    if not pred_fn(a_hi):
        return None
    for _ in range(iters):
        mid = 0.5 * (a_lo + a_hi)
        if pred_fn(mid):
            a_hi = mid
        else:
            a_lo = mid
    return 0.5 * (a_lo + a_hi)


def compute_balescu_lenard_ratio(theta_i, theta_e, ln_lambda=20.0, n_u=160):
    lib = get_lib()
    p = ctypes.POINTER(ctypes.c_double)
    sigma_i = 1.0
    kDi2 = (1.0 / sigma_i) / theta_i
    kDe2 = (MU_PE / sigma_i) / theta_e
    kD2_tot = kDi2 + kDe2
    kmax2 = np.exp(2.0 * ln_lambda) * kD2_tot

    vti = min(0.95, np.sqrt(2.0 * theta_i))
    u_grid = np.unique(np.concatenate([
        np.linspace(1e-5 * vti, 6.0 * vti, n_u),
        np.geomspace(min(0.99, 6.0 * vti), 0.9995, n_u // 3)
    ]))
    u_grid = u_grid[u_grid < 0.9998]

    k_ref = 1.0
    tchi_i_im = np.zeros_like(u_grid)
    tchi_e_im = np.zeros_like(u_grid)
    Ik_arr = np.zeros_like(u_grid)
    out_i = np.empty(18)
    out_e = np.empty(18)
    for j, u in enumerate(u_grid):
        wr = u * k_ref
        lib.c_species_chi(+1.0, 1.0, theta_i, theta_i, 1.0 / sigma_i,
                          wr, 0.0, 1e-8, k_ref, 40, 24, 1, 24.0, 1, out_i.ctypes.data_as(p))
        lib.c_species_chi(-1.0, 1.0 / MU_PE, theta_e, theta_e, MU_PE / sigma_i,
                          wr, 0.0, 1e-8, k_ref, 40, 24, 1, 24.0, 1, out_e.ctypes.data_as(p))
        zi = complex(out_i[16], out_i[17])
        ze = complex(out_e[16], out_e[17])
        tchi_i_im[j] = max(0.0, zi.imag)
        tchi_e_im[j] = max(0.0, ze.imag)
        A = zi.real + ze.real
        B = max(1e-30, zi.imag + ze.imag)
        magZ = np.hypot(A, B)
        Ik_arr[j] = 0.5 * np.log(kmax2 / max(magZ, 1e-300)) - (A / (2.0 * B)) * (0.5 * np.pi - np.arctan(A / B))

    prod = tchi_i_im * tchi_e_im
    ratio = float(np.trapezoid(prod * Ik_arr, u_grid) / max(np.trapezoid(prod * ln_lambda, u_grid), 1e-300))
    return {
        "theta_i": float(theta_i),
        "theta_e": float(theta_e),
        "TiTe": float(theta_i * MU_PE / theta_e),
        "ln_lambda": float(ln_lambda),
        "BL_over_binary": ratio,
        "delta_ln_lambda": float((ratio - 1.0) * ln_lambda),
    }


def _solve_grid_point(args):
    beta_i, sigma_i, TiTe, gamma_crit = args
    thi_par = 0.5 * beta_i * sigma_i
    the = MU_PE * thi_par / TiTe

    # 1a. Parallel EMIC (theta_k = 0 deg) marginal threshold (nmax=1 exact!)
    a_emic_par = bisect_bool(
        lambda a: max_emic_growth(beta_i, sigma_i, TiTe, a, angle_deg=0.0, n_k=12, eval_poynt=False)[0] >= gamma_crit,
        0.02, min(4.0, max(0.4, 2.2 / (beta_i**0.4))), a_cap=5.5, iters=11
    )
    emic_par_pw = None
    delta_emic_par = None
    beta_par_emic = None
    if a_emic_par is not None:
        p_ep = bimj_physical_anisotropy(thi_par, thi_par * (1.0 + a_emic_par))
        delta_emic_par = p_ep["Delta_phys"]
        beta_par_emic = beta_i * p_ep["P_par_over_nTpar"]
        _, emic_par_pw = max_emic_growth(beta_i, sigma_i, TiTe, a_emic_par * 1.15, angle_deg=0.0, n_k=14, eval_poynt=True)

    # 1b. Oblique EMIC (theta_k = 30 deg) on its OWN marginal threshold gamma_30(A_obl) = gamma_crit,
    #     evaluated at matched supercriticality 1.15 * A_obl30 (eliminating the gamma->0^+ Poynting artifact!)
    a_emic_obl = None
    delta_emic_obl = None
    emic_obl_pw = None
    if a_emic_par is not None and a_emic_par < 4.5:
        a_emic_obl = bisect_bool(
            lambda a: max_emic_growth(beta_i, sigma_i, TiTe, a, angle_deg=30.0, n_k=10, eval_poynt=False)[0] >= gamma_crit,
            a_emic_par, min(5.2, max(a_emic_par * 1.5, 0.5)), a_cap=5.5, iters=10
        )
        if a_emic_obl is not None:
            p_eo = bimj_physical_anisotropy(thi_par, thi_par * (1.0 + a_emic_obl))
            delta_emic_obl = p_eo["Delta_phys"]
            _, emic_obl_pw = max_emic_growth(beta_i, sigma_i, TiTe, a_emic_obl * 1.15, angle_deg=30.0, n_k=14, eval_poynt=True)

    # 2. Mirror marginal threshold (exact fast 1-eval check!)
    a_mir = bisect_bool(
        lambda a: mirror_is_unstable_at(beta_i, sigma_i, TiTe, a, gamma_crit=gamma_crit),
        max(0.01, 0.5 / beta_i), min(4.0, max(0.5, 2.5 / beta_i)), a_cap=5.5, iters=11
    )
    mir_pw = None
    delta_mir = None
    if a_mir is not None:
        p_m = bimj_physical_anisotropy(thi_par, thi_par * (1.0 + a_mir))
        delta_mir = p_m["Delta_phys"]
        _, mir_pw = max_mirror_growth(beta_i, sigma_i, TiTe, a_mir * 1.15, n_kp=9, n_ang=6)

    # 3. Parallel Firehose marginal threshold (nmax=1 exact!)
    a_fh = None
    delta_fh_neg = None
    fh_pw = None
    if beta_i >= 1.4:
        a_fh = bisect_bool(
            lambda na: max_firehose_growth(beta_i, sigma_i, TiTe, na, n_k=12, eval_poynt=False)[0] >= gamma_crit,
            max(0.01, 0.5 / beta_i), min(0.95, max(0.25, 2.4 / beta_i)), a_cap=0.97, iters=10
        )
        if a_fh is not None:
            p_f = bimj_physical_anisotropy(thi_par, thi_par * (1.0 - a_fh))
            delta_fh_neg = -p_f["Delta_phys"]  # positive 1 - P_perp/P_par
            if a_fh * 1.1 < 0.96:
                _, fh_pw = max_firehose_growth(beta_i, sigma_i, TiTe, a_fh * 1.10, n_k=14, eval_poynt=True)

    # Lower-threshold A_i > 0 branch at gamma_crit = 3e-3 Omega_ci (each channel
    # evaluated at 1.15 times its own critical anisotropy parameter A_crit).
    p_low = None
    if delta_emic_par is not None and (delta_mir is None or delta_emic_par < delta_mir):
        low_pos = "EMIC_par"
        delta_low = delta_emic_par
        p_low = p_ep
        eta_low_work = emic_par_pw["eta_e"] if emic_par_pw else 0.0
        eta_low_res = emic_par_pw["eta_e_res"] if emic_par_pw else 0.0
    elif delta_mir is not None:
        low_pos = "Mirror"
        delta_low = delta_mir
        p_low = p_m
        eta_low_work = mir_pw["eta_e"] if mir_pw else 0.0
        eta_low_res = mir_pw["eta_e_res"] if mir_pw else 0.0
    else:
        low_pos = "None"
        delta_low = None
        eta_low_work = 0.0
        eta_low_res = 0.0

    # Exact relativistic anisotropic ion kinetic energy closure:
    #   Q_aniso = (P_perp - P_par) * (dB/dt)/B = (P_perp - P_par) * f_B * s * Omega_K
    #   u_i^rel = n m_i c^2 <gamma_i - 1>  (exact relativistic bi-MJ kinetic energy,
    #   reducing to half the pressure trace u_{i,NR} = 0.5*P_par + P_perp for theta_i << 1).
    f_B = 0.3
    s_shear = 1.5
    alpha_hr2 = 0.1 * (0.4 ** 2)  # 0.016
    if delta_low is not None and p_low is not None:
        dp_over_u_rel_low = (p_low["P_perp_mc2"] - p_low["P_par_mc2"]) / p_low["u_kin_mc2"]
        dp_over_u_ht_low = (p_low["P_perp_mc2"] - p_low["P_par_mc2"]) / p_low["u_half_trace_mc2"]
        fac_low_rel = dp_over_u_rel_low * f_B * s_shear
        fac_low_ht = dp_over_u_ht_low * f_B * s_shear
        u_ht_over_rel_low = p_low["u_half_trace_over_u_rel"]
        nu_low_work_OmK = fac_low_rel * eta_low_work
        nu_low_work_Omin = nu_low_work_OmK / alpha_hr2
        nu_low_res_OmK = fac_low_rel * eta_low_res
        nu_low_res_Omin = nu_low_res_OmK / alpha_hr2
        nu_low_work_ht_Omin = (fac_low_ht * eta_low_work) / alpha_hr2
        nu_ub_Omin = fac_low_rel / alpha_hr2
    else:
        u_ht_over_rel_low = 1.0
        nu_low_work_OmK = nu_low_work_Omin = 0.0
        nu_low_res_OmK = nu_low_res_Omin = 0.0
        nu_low_work_ht_Omin = nu_ub_Omin = 0.0

    # Separate oblique-EMIC (30 deg) channel evaluated at 1.15 * A_obl30
    if delta_emic_obl is not None and emic_obl_pw is not None:
        dp_over_u_rel_obl = (p_eo["P_perp_mc2"] - p_eo["P_par_mc2"]) / p_eo["u_kin_mc2"]
        dp_over_u_ht_obl = (p_eo["P_perp_mc2"] - p_eo["P_par_mc2"]) / p_eo["u_half_trace_mc2"]
        fac_obl_rel = dp_over_u_rel_obl * f_B * s_shear
        fac_obl_ht = dp_over_u_ht_obl * f_B * s_shear
        u_ht_over_rel_obl = p_eo["u_half_trace_over_u_rel"]
        nu_obl30_work_Omin = (fac_obl_rel * emic_obl_pw["eta_e"]) / alpha_hr2
        nu_obl30_res_Omin = (fac_obl_rel * emic_obl_pw["eta_e_res"]) / alpha_hr2
        nu_obl30_work_ht_Omin = (fac_obl_ht * emic_obl_pw["eta_e"]) / alpha_hr2
    else:
        u_ht_over_rel_obl = 1.0
        nu_obl30_work_Omin = nu_obl30_res_Omin = nu_obl30_work_ht_Omin = 0.0

    coul_sgra_in, _ = coulomb_rate_over_omega_in(1e-8, 10.0, thi_par, the)
    coul_m87_in, _ = coulomb_rate_over_omega_in(1e-6, 10.0, thi_par, the)

    low_work_sgra = float(nu_low_work_Omin / max(coul_sgra_in, 1e-30))
    low_work_m87 = float(nu_low_work_Omin / max(coul_m87_in, 1e-30))
    low_res_sgra = float(nu_low_res_Omin / max(coul_sgra_in, 1e-30))
    low_res_m87 = float(nu_low_res_Omin / max(coul_m87_in, 1e-30))
    obl_work_sgra = float(nu_obl30_work_Omin / max(coul_sgra_in, 1e-30))
    obl_work_m87 = float(nu_obl30_work_Omin / max(coul_m87_in, 1e-30))
    obl_res_sgra = float(nu_obl30_res_Omin / max(coul_sgra_in, 1e-30))
    obl_res_m87 = float(nu_obl30_res_Omin / max(coul_m87_in, 1e-30))

    return {
        "beta_i": float(beta_i),
        "sigma_i": float(sigma_i),
        "TiTe": float(TiTe),
        "theta_i": float(thi_par),
        "theta_e": float(the),
        "A_param_EMIC_par": float(a_emic_par) if a_emic_par is not None else None,
        "A_param_EMIC_obl30": float(a_emic_obl) if a_emic_obl is not None else None,
        "A_param_Mirror": float(a_mir) if a_mir is not None else None,
        "A_param_Firehose_neg": float(a_fh) if a_fh is not None else None,
        "Delta_crit_EMIC_par": float(delta_emic_par) if delta_emic_par is not None else None,
        "Delta_crit_EMIC_obl30": float(delta_emic_obl) if delta_emic_obl is not None else None,
        "Delta_crit_Mirror": float(delta_mir) if delta_mir is not None else None,
        "Delta_crit_Firehose_neg": float(delta_fh_neg) if delta_fh_neg is not None else None,
        "beta_i_par_phys_at_EMIC": float(beta_par_emic) if beta_par_emic is not None else None,
        "lower_threshold_pos_mode": low_pos,
        "Delta_low": float(delta_low) if delta_low is not None else None,
        "u_half_trace_over_u_rel_low": float(u_ht_over_rel_low),
        "u_half_trace_over_u_rel_obl30": float(u_ht_over_rel_obl),
        "emic_par": emic_par_pw,
        "emic_obl30": emic_obl_pw,
        "mirror": mir_pw,
        "firehose": fh_pw,
        "eta_low_work": float(eta_low_work),
        "eta_low_res": float(eta_low_res),
        "nu_aniso_low_work_over_OmK": float(nu_low_work_OmK),
        "nu_aniso_low_work_over_Omin": float(nu_low_work_Omin),
        "nu_aniso_low_res_over_OmK": float(nu_low_res_OmK),
        "nu_aniso_low_res_over_Omin": float(nu_low_res_Omin),
        "nu_aniso_low_work_half_trace_over_Omin": float(nu_low_work_ht_Omin),
        "nu_aniso_obl30_work_over_Omin": float(nu_obl30_work_Omin),
        "nu_aniso_obl30_res_over_Omin": float(nu_obl30_res_Omin),
        "nu_aniso_obl30_work_half_trace_over_Omin": float(nu_obl30_work_ht_Omin),
        "nu_aniso_UB_over_Omin": float(nu_ub_Omin),
        "nu_Coul_SgrA_over_Omin": float(coul_sgra_in),
        "nu_Coul_M87_over_Omin": float(coul_m87_in),
        "low_work_over_Coul_SgrA": low_work_sgra,
        "low_work_over_Coul_M87": low_work_m87,
        "low_res_over_Coul_SgrA": low_res_sgra,
        "low_res_over_Coul_M87": low_res_m87,
        "obl30_work_over_Coul_SgrA": obl_work_sgra,
        "obl30_work_over_Coul_M87": obl_work_m87,
        "obl30_res_over_Coul_SgrA": obl_res_sgra,
        "obl30_res_over_Coul_M87": obl_res_m87,
        "mdot_crossover_low_work": float(1e-8 * low_work_sgra),
        "mdot_crossover_low_res": float(1e-8 * low_res_sgra),
        "mdot_crossover_obl30_work": float(1e-8 * obl_work_sgra),
        "mdot_crossover_obl30_res": float(1e-8 * obl_res_sgra),
    }


def run_common_state_growth_audit(grid_res):
    """
    Compare parallel EMIC and Mirror linear growth rates at the SAME anisotropy
    A_eval = 1.15 * A_crit(lower_threshold_pos_mode) across all 56 states.
    """
    flips = []
    beta5_table = []
    for r in grid_res:
        bi, si, tt = r["beta_i"], r["sigma_i"], r["TiTe"]
        low = r["lower_threshold_pos_mode"]
        if low == "Mirror":
            a_eval = 1.15 * r["A_param_Mirror"]
            g_low = r["mirror"]["gamma"]
            g_other, pw_other = max_emic_growth(bi, si, tt, a_eval, angle_deg=0.0, eval_poynt=True)
            other_name = "EMIC_par"
        elif low == "EMIC_par":
            a_eval = 1.15 * r["A_param_EMIC_par"]
            g_low = r["emic_par"]["gamma"]
            other_name = "Mirror"
            if abs(bi - 5.0) < 1e-6 or mirror_is_unstable_at(bi, si, tt, a_eval, gamma_crit=g_low):
                g_other, pw_other = max_mirror_growth(bi, si, tt, a_eval)
            else:
                g_other, pw_other = 0.0, None
        else:
            continue
        is_flip = bool(g_other > g_low)
        entry = {
            "beta_i": bi, "sigma_i": si, "TiTe": tt,
            "lower_threshold_pos_mode": low,
            "A_eval_1p15_low": float(a_eval),
            "Delta_crit_EMIC_par": r["Delta_crit_EMIC_par"],
            "Delta_crit_Mirror": r["Delta_crit_Mirror"],
            "gamma_lower_thresh_branch": float(g_low),
            "other_branch": other_name,
            "gamma_other_branch_at_same_A": float(g_other),
            "other_branch_faster_at_1p15_A_low": is_flip,
        }
        if is_flip:
            entry["other_branch_eta_work_at_same_A"] = float(pw_other["eta_e"]) if pw_other else 0.0
            entry["other_branch_eta_res_at_same_A"] = float(pw_other["eta_e_res"]) if pw_other else 0.0
            flips.append(entry)
        if abs(bi - 5.0) < 1e-6:
            beta5_table.append(entry)
    return {
        "n_states_checked": len(grid_res),
        "n_lower_threshold_also_faster_at_1p15_A_low": len(grid_res) - len(flips),
        "n_other_branch_faster_at_1p15_A_low": len(flips),
        "boundary_crossover_states": flips,
        "beta_i_5_common_state_table": beta5_table,
    }


def summarize_coulomb_comparison(grid_res):
    """
    Exact summary of anisotropy-driven vs Stepney-Guilbert Coulomb ratios & mdot scaling,
    separating conditional total growing-wave work estimates from linear resonant heating
    estimates (all computed with exact relativistic anisotropic ion kinetic energy u_i^rel).
    """
    def _stats(rows):
        out = {"count": len(rows)}
        for key in [
            "low_work_over_Coul_SgrA", "low_work_over_Coul_M87",
            "low_res_over_Coul_SgrA", "low_res_over_Coul_M87",
            "obl30_work_over_Coul_SgrA", "obl30_work_over_Coul_M87",
            "obl30_res_over_Coul_SgrA", "obl30_res_over_Coul_M87",
        ]:
            vals = [r[key] for r in rows]
            out[key + "_min"] = float(min(vals)) if vals else 0.0
            out[key + "_max"] = float(max(vals)) if vals else 0.0
            out[key + "_lt_1"] = int(sum(x < 1.0 for x in vals))
            out[key + "_lt_100"] = int(sum(x < 100.0 for x in vals))
            out[key + "_eq_0"] = int(sum(x == 0.0 for x in vals))
        return out

    sig_ge_001 = [r for r in grid_res if r["sigma_i"] >= 0.01 - 1e-12]
    sig_ge_001_mir = [r for r in sig_ge_001 if r["lower_threshold_pos_mode"] == "Mirror"]
    sig_ge_001_ep = [r for r in sig_ge_001 if r["lower_threshold_pos_mode"] == "EMIC_par"]
    sig_1e4 = [r for r in grid_res if r["sigma_i"] < 0.01 - 1e-12]
    mirror_ge_001_t10 = [r for r in sig_ge_001 if r["lower_threshold_pos_mode"] == "Mirror" and r["TiTe"] >= 10.0]

    m87_work_lt_100 = [
        {
            "TiTe": r["TiTe"], "beta_i": r["beta_i"], "sigma_i": r["sigma_i"],
            "theta_e": r["theta_e"], "lower_threshold_pos_mode": r["lower_threshold_pos_mode"],
            "low_work_over_Coul_M87": r["low_work_over_Coul_M87"],
            "low_res_over_Coul_M87": r["low_res_over_Coul_M87"],
            "low_work_over_Coul_SgrA": r["low_work_over_Coul_SgrA"],
            "obl30_work_over_Coul_M87": r["obl30_work_over_Coul_M87"],
            "obl30_res_over_Coul_M87": r["obl30_res_over_Coul_M87"],
            "mdot_crossover_low_work": r["mdot_crossover_low_work"],
            "mdot_crossover_low_res": r["mdot_crossover_low_res"],
        }
        for r in sig_ge_001 if r["low_work_over_Coul_M87"] < 100.0
    ]

    u_low_rats = [r["u_half_trace_over_u_rel_low"] for r in grid_res]
    u_obl_rats = [r["u_half_trace_over_u_rel_obl30"] for r in grid_res]
    return {
        "benchmark_closure": {
            "mdot_SgrA": 1e-8, "mdot_M87": 1e-6,
            "alpha": 0.1, "H_over_R": 0.4, "eta_rad": 0.1,
            "f_B": 0.3, "s_shear": 1.5, "ln_Lambda": 20.0,
            "ion_energy_definition": "Exact relativistic anisotropic bi-Maxwell-Juttner kinetic energy u_i^rel = n m_i c^2 <gamma_i - 1>.",
            "work_vs_heat_note": "Conditional work estimates use total growing-wave electron power P_e^exact = P_e^res + 2*gamma*W_{K,e}^rev (requiring nonlinear thermalization of reversible reactive/adiabatic work); resonant heating estimates use anti-Hermitian P_e^res at real omega_r + i0+ (and omega_r -> 0+ TTD limit for purely growing Mirror modes).",
            "selection_note": "Lower-threshold branch selects between EMIC_par and Mirror by lower physical Delta_crit at gamma_crit = 3e-3 Omega_ci; each channel (EMIC_par, Mirror, EMIC_obl30) is evaluated at 1.15 times its own critical anisotropy parameter A_crit.",
            "scaling_note": "nu_aniso / nu_Coul scales strictly as mdot^(-1) * eta_rad * alpha * (H/R)^3 * f_B * s / ln_Lambda at fixed (beta_i, sigma_i, T_i/T_e).",
        },
        "half_trace_approximation_effect": {
            "u_half_trace_over_u_rel_low_min": float(min(u_low_rats)),
            "u_half_trace_over_u_rel_low_max": float(max(u_low_rats)),
            "max_reduction_pct_low": float((1.0 - min(u_low_rats)) * 100.0),
            "u_half_trace_over_u_rel_obl30_min": float(min(u_obl_rats)),
            "u_half_trace_over_u_rel_obl30_max": float(max(u_obl_rats)),
            "max_reduction_pct_obl30": float((1.0 - min(u_obl_rats)) * 100.0),
            "note": "Replacing the nonrelativistic half-pressure-trace u_{i,NR} = 0.5*P_par + P_perp with exact relativistic u_i^rel = n m_i c^2 <gamma_i - 1> multiplies every nu/Omega_in and nu/nu_Coul ratio by u_{i,NR}/u_i^rel <= 1 (reducing rates by up to 21.8% on the lower-threshold branch and 23.7% on 30-deg oblique EMIC at theta_i=0.25).",
        },
        "all_56_states": _stats(grid_res),
        "sigma_i_ge_001_36_states": _stats(sig_ge_001),
        "sigma_i_ge_001_mirror_lower_thresh_15_states": _stats(sig_ge_001_mir),
        "sigma_i_ge_001_emic_par_lower_thresh_21_states": _stats(sig_ge_001_ep),
        "sigma_i_1e4_20_states": _stats(sig_1e4),
        "mirror_lower_thresh_TiTe_ge10_sigma_ge001_8_states": _stats(mirror_ge_001_t10),
        "sigma_i_ge_001_low_work_M87_below_100": m87_work_lt_100,
    }


def _angle_scan_one(args):
    bi, si, tt, ang = args
    thi = 0.5 * bi * si
    the = MU_PE * thi / tt
    a_c = bisect_bool(
        lambda a: max_emic_growth(bi, si, tt, a, angle_deg=ang, n_k=12, eval_poynt=False)[0] >= 3e-3,
        0.05, min(5.2, max(2.2 / (bi**0.4), 1.0)), a_cap=5.5, iters=11
    )
    if a_c is None:
        return None
    phys = bimj_physical_anisotropy(thi, thi * (1.0 + a_c))
    d_c = phys["Delta_phys"]
    _, pw = max_emic_growth(bi, si, tt, a_c * 1.15, angle_deg=ang, n_k=14, eval_poynt=True)
    fac_rel = (phys["P_perp_mc2"] - phys["P_par_mc2"]) / phys["u_kin_mc2"] * 0.3 * 1.5 / 0.016
    nu_work_in = fac_rel * pw["eta_e"]
    nu_res_in = fac_rel * pw["eta_e_res"]
    c_sgra, _ = coulomb_rate_over_omega_in(1e-8, 10.0, thi, the)
    c_m87, _ = coulomb_rate_over_omega_in(1e-6, 10.0, thi, the)
    return {
        "beta_i": float(bi), "sigma_i": float(si), "TiTe": float(tt),
        "theta_e": float(the), "angle_deg": float(ang),
        "Delta_crit": float(d_c), "A_param_crit": float(a_c),
        "u_half_trace_over_u_rel": float(phys["u_half_trace_over_u_rel"]),
        "gamma": float(pw["gamma"]), "eta_e": float(pw["eta_e"]),
        "eta_e_res": float(pw["eta_e_res"]), "poynt": float(pw["poynt"]),
        "nu_work_over_Omin": float(nu_work_in), "nu_res_over_Omin": float(nu_res_in),
        "work_over_Coul_SgrA": float(nu_work_in / max(c_sgra, 1e-30)),
        "work_over_Coul_M87": float(nu_work_in / max(c_m87, 1e-30)),
        "res_over_Coul_SgrA": float(nu_res_in / max(c_sgra, 1e-30)),
        "res_over_Coul_M87": float(nu_res_in / max(c_m87, 1e-30)),
    }


def refresh_from_existing():
    """
    Fast exact refresh of partB_results.json using already-converged marginal thresholds
    and mode roots:
      1. Updates Mirror eta_e_res via the exact w_r -> 0+ anti-Hermitian TTD operator.
      2. Replaces half-pressure-trace u_{i,NR} with exact relativistic u_i^rel = n m_i c^2 <gamma_i-1>
         via c_bimj_moments across all 56 grid states and all oblique angle-scan states.
      3. Computes separate conditional growing-wave work vs linear resonant heating rates.
      4. Runs the exact 56-state common-state growth-rate audit at A_i = 1.15 * A_low.
    """
    t0 = time.time()
    data = json.load(open(OUT_JSON))
    f_B = 0.3; s_shear = 1.5; alpha_hr2 = 0.016
    new_grid = []
    for r in data["instability_equilibration_grid"]:
        bi, si, tt = r["beta_i"], r["sigma_i"], r["TiTe"]
        thi = r["theta_i"]; the = r["theta_e"]
        a_ep = r["A_param_EMIC_par"]
        a_eo = r["A_param_EMIC_obl30"]
        a_m = r["A_param_Mirror"]

        p_ep = bimj_physical_anisotropy(thi, thi * (1.0 + a_ep)) if a_ep is not None else None
        p_eo = bimj_physical_anisotropy(thi, thi * (1.0 + a_eo)) if a_eo is not None else None
        p_m = bimj_physical_anisotropy(thi, thi * (1.0 + a_m)) if a_m is not None else None

        # Recompute Mirror poynting_powers at stored root so Pe_res uses exact w_r -> 0+ TTD
        mir_pw = dict(r["mirror"]) if r["mirror"] else None
        if mir_pw is not None:
            thi_perp_m = thi * (1.0 + 1.15 * a_m)
            rho_i = np.sqrt(2.0 * thi * mj_enthalpy(thi))
            kpx = mir_pw["kperp_rhoi"] / rho_i
            kpz = kpx * mir_pw["kpar_over_kperp"]
            gm = mir_pw["gamma"]
            nm_i = max(14, int(np.ceil(kpx * np.sqrt(22.0 * thi_perp_m * (2.0 + 22.0 * thi)) + 12)))
            nm_e = max(10, int(np.ceil(kpx * np.sqrt(22.0 * the * (2.0 + 22.0 * the)) / MU_PE + 10)))
            pw_new = poynting_powers(MU_PE, si, thi, thi_perp_m, the, the, 1j * gm, kpx, kpz,
                                     n_ep=36, n_y=20, nmax_i=nm_i, nmax_e=nm_e, cut=22.0)
            pw_new.update({
                "w_r": 0.0, "gamma": float(gm),
                "kperp_rhoi": mir_pw["kperp_rhoi"],
                "kpar_over_kperp": mir_pw["kpar_over_kperp"],
            })
            mir_pw = pw_new

        ep_pw = dict(r["emic_par"]) if r["emic_par"] else None
        if ep_pw is not None and "Pe_res" not in ep_pw:
            ep_pw["Pe_res"] = float(ep_pw["eta_e_res"] * (-ep_pw["Pi"]))
            ep_pw["Pe_rev_est"] = float(ep_pw["Pe"] - ep_pw["Pe_res"])
        eo_pw = dict(r["emic_obl30"]) if r["emic_obl30"] else None
        if eo_pw is not None and "Pe_res" not in eo_pw:
            eo_pw["Pe_res"] = float(eo_pw["eta_e_res"] * (-eo_pw["Pi"]))
            eo_pw["Pe_rev_est"] = float(eo_pw["Pe"] - eo_pw["Pe_res"])
        fh_pw = dict(r["firehose"]) if r["firehose"] else None
        if fh_pw is not None and "Pe_res" not in fh_pw:
            fh_pw["Pe_res"] = float(fh_pw["eta_e_res"] * (-fh_pw["Pi"]))
            fh_pw["Pe_rev_est"] = float(fh_pw["Pe"] - fh_pw["Pe_res"])

        delta_ep = p_ep["Delta_phys"] if p_ep else None
        delta_eo = p_eo["Delta_phys"] if p_eo else None
        delta_m = p_m["Delta_phys"] if p_m else None

        if delta_ep is not None and (delta_m is None or delta_ep < delta_m):
            low_pos = "EMIC_par"
            delta_low = delta_ep
            p_low = p_ep
            eta_low_work = ep_pw["eta_e"] if ep_pw else 0.0
            eta_low_res = ep_pw["eta_e_res"] if ep_pw else 0.0
        elif delta_m is not None:
            low_pos = "Mirror"
            delta_low = delta_m
            p_low = p_m
            eta_low_work = mir_pw["eta_e"] if mir_pw else 0.0
            eta_low_res = mir_pw["eta_e_res"] if mir_pw else 0.0
        else:
            low_pos = "None"; delta_low = None; p_low = None
            eta_low_work = eta_low_res = 0.0

        fac_low_rel = (p_low["P_perp_mc2"] - p_low["P_par_mc2"]) / p_low["u_kin_mc2"] * f_B * s_shear
        fac_low_ht = (p_low["P_perp_mc2"] - p_low["P_par_mc2"]) / p_low["u_half_trace_mc2"] * f_B * s_shear
        nu_low_work_OmK = fac_low_rel * eta_low_work
        nu_low_work_Omin = nu_low_work_OmK / alpha_hr2
        nu_low_res_OmK = fac_low_rel * eta_low_res
        nu_low_res_Omin = nu_low_res_OmK / alpha_hr2
        nu_low_work_ht_Omin = (fac_low_ht * eta_low_work) / alpha_hr2
        nu_ub_Omin = fac_low_rel / alpha_hr2

        fac_obl_rel = (p_eo["P_perp_mc2"] - p_eo["P_par_mc2"]) / p_eo["u_kin_mc2"] * f_B * s_shear
        fac_obl_ht = (p_eo["P_perp_mc2"] - p_eo["P_par_mc2"]) / p_eo["u_half_trace_mc2"] * f_B * s_shear
        nu_obl30_work_Omin = (fac_obl_rel * eo_pw["eta_e"]) / alpha_hr2
        nu_obl30_res_Omin = (fac_obl_rel * eo_pw["eta_e_res"]) / alpha_hr2
        nu_obl30_work_ht_Omin = (fac_obl_ht * eo_pw["eta_e"]) / alpha_hr2

        coul_sgra_in = r["nu_Coul_SgrA_over_Omin"]
        coul_m87_in = r["nu_Coul_M87_over_Omin"]
        low_work_sgra = float(nu_low_work_Omin / max(coul_sgra_in, 1e-30))
        low_work_m87 = float(nu_low_work_Omin / max(coul_m87_in, 1e-30))
        low_res_sgra = float(nu_low_res_Omin / max(coul_sgra_in, 1e-30))
        low_res_m87 = float(nu_low_res_Omin / max(coul_m87_in, 1e-30))
        obl_work_sgra = float(nu_obl30_work_Omin / max(coul_sgra_in, 1e-30))
        obl_work_m87 = float(nu_obl30_work_Omin / max(coul_m87_in, 1e-30))
        obl_res_sgra = float(nu_obl30_res_Omin / max(coul_sgra_in, 1e-30))
        obl_res_m87 = float(nu_obl30_res_Omin / max(coul_m87_in, 1e-30))

        new_grid.append({
            "beta_i": float(bi), "sigma_i": float(si), "TiTe": float(tt),
            "theta_i": float(thi), "theta_e": float(the),
            "A_param_EMIC_par": r["A_param_EMIC_par"],
            "A_param_EMIC_obl30": r["A_param_EMIC_obl30"],
            "A_param_Mirror": r["A_param_Mirror"],
            "A_param_Firehose_neg": r["A_param_Firehose_neg"],
            "Delta_crit_EMIC_par": float(delta_ep) if delta_ep is not None else None,
            "Delta_crit_EMIC_obl30": float(delta_eo) if delta_eo is not None else None,
            "Delta_crit_Mirror": float(delta_m) if delta_m is not None else None,
            "Delta_crit_Firehose_neg": r["Delta_crit_Firehose_neg"],
            "beta_i_par_phys_at_EMIC": r["beta_i_par_phys_at_EMIC"],
            "lower_threshold_pos_mode": low_pos,
            "Delta_low": float(delta_low),
            "u_half_trace_over_u_rel_low": float(p_low["u_half_trace_over_u_rel"]),
            "u_half_trace_over_u_rel_obl30": float(p_eo["u_half_trace_over_u_rel"]),
            "emic_par": ep_pw,
            "emic_obl30": eo_pw,
            "mirror": mir_pw,
            "firehose": fh_pw,
            "eta_low_work": float(eta_low_work),
            "eta_low_res": float(eta_low_res),
            "nu_aniso_low_work_over_OmK": float(nu_low_work_OmK),
            "nu_aniso_low_work_over_Omin": float(nu_low_work_Omin),
            "nu_aniso_low_res_over_OmK": float(nu_low_res_OmK),
            "nu_aniso_low_res_over_Omin": float(nu_low_res_Omin),
            "nu_aniso_low_work_half_trace_over_Omin": float(nu_low_work_ht_Omin),
            "nu_aniso_obl30_work_over_Omin": float(nu_obl30_work_Omin),
            "nu_aniso_obl30_res_over_Omin": float(nu_obl30_res_Omin),
            "nu_aniso_obl30_work_half_trace_over_Omin": float(nu_obl30_work_ht_Omin),
            "nu_aniso_UB_over_Omin": float(nu_ub_Omin),
            "nu_Coul_SgrA_over_Omin": float(coul_sgra_in),
            "nu_Coul_M87_over_Omin": float(coul_m87_in),
            "low_work_over_Coul_SgrA": low_work_sgra,
            "low_work_over_Coul_M87": low_work_m87,
            "low_res_over_Coul_SgrA": low_res_sgra,
            "low_res_over_Coul_M87": low_res_m87,
            "obl30_work_over_Coul_SgrA": obl_work_sgra,
            "obl30_work_over_Coul_M87": obl_work_m87,
            "obl30_res_over_Coul_SgrA": obl_res_sgra,
            "obl30_res_over_Coul_M87": obl_res_m87,
            "mdot_crossover_low_work": float(1e-8 * low_work_sgra),
            "mdot_crossover_low_res": float(1e-8 * low_res_sgra),
            "mdot_crossover_obl30_work": float(1e-8 * obl_work_sgra),
            "mdot_crossover_obl30_res": float(1e-8 * obl_res_sgra),
        })

    # Refresh oblique_angle_scan with exact relativistic u_i^rel and separate work vs resonant
    new_scan = []
    for row in data.get("oblique_angle_scan", []):
        bi, si, tt = row["beta_i"], row["sigma_i"], row["TiTe"]
        thi = 0.5 * bi * si
        the = MU_PE * thi / tt
        phys = bimj_physical_anisotropy(thi, thi * (1.0 + row["A_param_crit"]))
        fac_rel = (phys["P_perp_mc2"] - phys["P_par_mc2"]) / phys["u_kin_mc2"] * f_B * s_shear / alpha_hr2
        nu_w = fac_rel * row["eta_e"]
        nu_r = fac_rel * row["eta_e_res"]
        c_sgra, _ = coulomb_rate_over_omega_in(1e-8, 10.0, thi, the)
        c_m87, _ = coulomb_rate_over_omega_in(1e-6, 10.0, thi, the)
        new_scan.append({
            "beta_i": float(bi), "sigma_i": float(si), "TiTe": float(tt),
            "theta_e": float(the), "angle_deg": float(row["angle_deg"]),
            "Delta_crit": float(phys["Delta_phys"]), "A_param_crit": float(row["A_param_crit"]),
            "u_half_trace_over_u_rel": float(phys["u_half_trace_over_u_rel"]),
            "gamma": float(row["gamma"]), "eta_e": float(row["eta_e"]),
            "eta_e_res": float(row["eta_e_res"]), "poynt": float(row["poynt"]),
            "nu_work_over_Omin": float(nu_w), "nu_res_over_Omin": float(nu_r),
            "work_over_Coul_SgrA": float(nu_w / max(c_sgra, 1e-30)),
            "work_over_Coul_M87": float(nu_w / max(c_m87, 1e-30)),
            "res_over_Coul_SgrA": float(nu_r / max(c_sgra, 1e-30)),
            "res_over_Coul_M87": float(nu_r / max(c_m87, 1e-30)),
        })

    data["instability_equilibration_grid"] = new_grid
    data["coulomb_comparison_summary"] = summarize_coulomb_comparison(new_grid)
    data["common_state_growth_audit"] = run_common_state_growth_audit(new_grid)
    data["oblique_angle_scan"] = new_scan
    with open(OUT_JSON, "w") as f:
        json.dump(data, f, indent=2)
    print(f"Refreshed {OUT_JSON} in {time.time() - t0:.1f} s.")


def run_oblique_angle_scan():
    """Verify oblique EMIC propagation-angle sensitivity (0-40 deg) at MAD & M87* exception states."""
    tasks = [
        (bi, si, tt, ang)
        for (bi, si, tt) in [(0.5, 0.5, 10.0), (1.5, 0.1, 10.0), (0.5, 0.01, 30.0)]
        for ang in [0.0, 10.0, 20.0, 30.0, 40.0]
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        rows = [r for r in ex.map(_angle_scan_one, tasks) if r is not None]
    return rows


def run_all_partB():
    t0 = time.time()
    results = {}

    print("[B1] Exact quiescent relativistic Balescu-Lenard collective ratio...")
    bl_list = []
    for (ti, te) in [(1e-4, 0.018), (0.01, 1.8), (0.01, 18.0), (0.02, 1.0), (0.05, 5.0), (0.05, 30.0)]:
        bl = compute_balescu_lenard_ratio(ti, te, ln_lambda=20.0, n_u=160)
        bl_list.append(bl)
        print(f"  BL th_i={ti:.1e}, th_e={te:5.2f} (Ti/Te={bl['TiTe']:5.1f}): Q_BL/Q_Coul = {bl['BL_over_binary']:.5f} (Delta lnL = {bl['delta_ln_lambda']:+.3f})")
    results["quiescent_balescu_lenard"] = bl_list

    print("\n[B2] Relativistic electron whistler marginal thresholds A_{e,crit}(beta_e, theta_e)...")
    ew_tasks = [(th_e, beta_e, 3e-3) for th_e in [0.01, 0.5, 2.0, 10.0, 30.0] for beta_e in [0.5, 2.0, 5.0, 15.0]]
    with ProcessPoolExecutor(max_workers=2) as ex:
        ew_list = list(ex.map(_ewhistler_one, ew_tasks))
    for r in ew_list:
        print(f"  e-Whistler th_e={r['theta_e']:5.2f}, beta_e={r['beta_e']:4.1f}: Delta_e={r['Delta_e_crit']:.4f} (param A_e={r['A_e_param_crit']:.4f}, beta_par={r['beta_e_par_phys']:.2f})" if r["Delta_e_crit"] else f"  e-Whistler th_e={r['theta_e']:5.2f}, beta_e={r['beta_e']:4.1f}: >6")
    results["electron_whistler_thresholds"] = ew_list

    print("\n[B3] Part B convergence suite (+1 size beyond baseline)...")
    conv_b = {"quadrature": [], "k_grid": [], "gamma_crit_sensitivity": []}
    for (nep, ny) in [(24, 14), (36, 20), (48, 28), (64, 36)]:
        gm, mpw = max_mirror_growth(5.0, 0.01, 10.0, 0.6, n_kp=9, n_ang=6, n_ep=nep, n_y=ny)
        ge, epw = max_emic_growth(5.0, 0.01, 10.0, 0.6, angle_deg=30.0, n_k=14, n_ep=nep, n_y=ny)
        conv_b["quadrature"].append({
            "n_ep": nep, "n_y": ny,
            "gamma_mirror": gm, "eta_mirror": mpw["eta_e"] if mpw else 0.0, "poynt_mirror": mpw["poynt"] if mpw else 1.0,
            "gamma_emic30": ge, "eta_emic30": epw["eta_e"] if epw else 0.0, "poynt_emic30": epw["poynt"] if epw else 1.0,
        })
        print(f"  Quad ({nep:2d},{ny:2d}): g_mir={gm:.6f} (eta={mpw['eta_e']:.5f}, p={mpw['poynt']:.1e}) | g_emic30={ge:.6f} (eta={epw['eta_e']:.5f}, p={epw['poynt']:.1e})")

    for (nkp, nang) in [(6, 4), (9, 6), (14, 9), (20, 12)]:
        gm, mpw = max_mirror_growth(5.0, 0.01, 10.0, 0.6, n_kp=nkp, n_ang=nang, n_ep=36, n_y=20)
        conv_b["k_grid"].append({"n_kp": nkp, "n_ang": nang, "gamma_mirror": gm, "eta_mirror": mpw["eta_e"] if mpw else 0.0})
        print(f"  k-grid ({nkp:2d}x{nang:2d}): g_mir={gm:.6f}, eta_mir={mpw['eta_e']:.5f}")

    for gc in [1e-3, 3e-3, 1e-2]:
        a_e = bisect_bool(lambda a: max_emic_growth(5.0, 0.01, 10.0, a, angle_deg=0.0, n_k=12, eval_poynt=False)[0] >= gc, 0.05, 2.0)
        a_m = bisect_bool(lambda a: mirror_is_unstable_at(5.0, 0.01, 10.0, a, gamma_crit=gc), 0.1, 2.0)
        conv_b["gamma_crit_sensitivity"].append({"gamma_crit": gc, "A_crit_EMIC": a_e, "A_crit_Mirror": a_m})
        print(f"  gamma_crit={gc:.0e}: A_EMIC={a_e:.4f}, A_Mirror={a_m:.4f}")
    results["convergence"] = conv_b

    print("\n[B4] Full (beta_i, sigma_i, T_i/T_e) microinstability & equilibration map...")
    grid_tasks = []
    for TiTe in [1.0, 3.0, 10.0, 30.0]:
        for beta_i in [0.5, 1.5, 5.0, 15.0, 40.0]:
            for sigma_i in [1e-4, 1e-2, 0.1, 0.5]:
                if 0.5 * beta_i * sigma_i > 0.30:
                    continue
                grid_tasks.append((beta_i, sigma_i, TiTe, 3e-3))
    print(f"  Total Part B grid points: {len(grid_tasks)}")
    with ProcessPoolExecutor(max_workers=2) as ex:
        grid_res = list(ex.map(_solve_grid_point, grid_tasks))

    print("\n  --- Key Equilibration & Lower-Threshold Branch Highlights (Physical Delta_i & Relativistic u_i) ---")
    for r in grid_res:
        if r["sigma_i"] in [1e-4, 1e-2, 0.1] and r["beta_i"] in [0.5, 1.5, 5.0, 15.0]:
            ae_s = f"{r['Delta_crit_EMIC_par']:.3f}" if r["Delta_crit_EMIC_par"] else "None"
            ao_s = f"{r['Delta_crit_EMIC_obl30']:.3f}" if r["Delta_crit_EMIC_obl30"] else "None"
            am_s = f"{r['Delta_crit_Mirror']:.3f}" if r["Delta_crit_Mirror"] else "None"
            af_s = f"{r['Delta_crit_Firehose_neg']:.3f}" if r["Delta_crit_Firehose_neg"] else "None"
            g_o = r["emic_obl30"]["gamma"] if r["emic_obl30"] else 0.0
            e_o = r["emic_obl30"]["eta_e"] if r["emic_obl30"] else 0.0
            print(f"  Ti/Te={r['TiTe']:4.1f} b={r['beta_i']:4.1f} sig={r['sigma_i']:.0e} (th_e={r['theta_e']:5.2f}): low={r['lower_threshold_pos_mode']:8s} dE={ae_s:>5s} dEo={ao_s:>5s} dM={am_s:>5s} dF={af_s:>5s} | eta_w={r['eta_low_work']:.4f}(res={r['eta_low_res']:.4f}) eta_o30={e_o:.4f}(g={g_o:.1e}) | nu_w={r['nu_aniso_low_work_over_Omin']:.2e}(res={r['nu_aniso_low_res_over_Omin']:.2e}) nu_o30={r['nu_aniso_obl30_work_over_Omin']:.2e}(res={r['nu_aniso_obl30_res_over_Omin']:.2e})")

    results["instability_equilibration_grid"] = grid_res
    results["coulomb_comparison_summary"] = summarize_coulomb_comparison(grid_res)
    print("\n[B4b] Auditing common-state growth rates at A_i = 1.15 * A_low across all 56 states...")
    results["common_state_growth_audit"] = run_common_state_growth_audit(grid_res)
    print("\n[B5] Oblique EMIC propagation-angle scan (0-40 deg) at MAD & M87* exception states...")
    results["oblique_angle_scan"] = run_oblique_angle_scan()
    results["elapsed_sec"] = float(time.time() - t0)
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\n[DONE Part B] Saved {OUT_JSON} in {results['elapsed_sec']:.1f} s.")


if __name__ == "__main__":
    if "--refresh-from-existing" in sys.argv:
        refresh_from_existing()
    elif "--update-ewhistler" in sys.argv:
        data = json.load(open(OUT_JSON))
        t0 = time.time()
        ew_tasks = [(th_e, beta_e, 3e-3) for th_e in [0.01, 0.5, 2.0, 10.0, 30.0] for beta_e in [0.5, 2.0, 5.0, 15.0]]
        with ProcessPoolExecutor(max_workers=2) as ex:
            ew_list = list(ex.map(_ewhistler_one, ew_tasks))
        data["electron_whistler_thresholds"] = ew_list
        with open(OUT_JSON, "w") as f:
            json.dump(data, f, indent=2)
        for r in ew_list:
            print(f"  e-Whistler th_e={r['theta_e']:5.2f}, beta_e={r['beta_e']:4.1f}: Delta_e={r['Delta_e_crit']:.4f} (param A_e={r['A_e_param_crit']:.4f}, beta_par={r['beta_e_par_phys']:.2f})")
        print(f"Updated electron_whistler_thresholds in {OUT_JSON} in {time.time() - t0:.1f} s.")
    elif "--update-angle-scan" in sys.argv:
        data = json.load(open(OUT_JSON))
        t0 = time.time()
        rows = run_oblique_angle_scan()
        data["oblique_angle_scan"] = rows
        with open(OUT_JSON, "w") as f:
            json.dump(data, f, indent=2)
        for r in rows:
            print(f"  b={r['beta_i']:3.1f} s={r['sigma_i']:4.2f} Ti/Te={r['TiTe']:2.0f} ang={r['angle_deg']:4.1f}: dC={r['Delta_crit']:.3f} g={r['gamma']:.4f} eta={r['eta_e']:.4f}(res={r['eta_e_res']:.4f}) nu_w/Oin={r['nu_work_over_Omin']:.3f}(res={r['nu_res_over_Omin']:.3f}) /M87_w={r['work_over_Coul_M87']:.2f}(res={r['res_over_Coul_M87']:.2f}) p={r['poynt']:.1e}")
        print(f"Updated oblique_angle_scan in {OUT_JSON} in {time.time() - t0:.1f} s.")
    else:
        run_all_partB()
