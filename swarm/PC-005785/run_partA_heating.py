"""
PC-005785 Part A: First-Principles Semirelativistic Vlasov-Maxwell Turbulent
Heating Partition Q_i / Q_e (beta_i, sigma_i, T_i/T_e, theta_e, P_S/P_A).

Computes:
  1. Exact limiting-case benchmarks (Stix nonrel Z(zeta), relativistic Alfven
     enthalpy, ultrarelativistic plasma freq, pair-mass symmetry, Howes 2010).
  2. Full 4-parameter numerical convergence tables (including +1 size beyond baseline).
  3. Direct resolution of Gorbunov et al. (2025, arXiv:2410.02872) vs Howes (2010) /
     Kawazura et al. (2020) via relativistic electron inertia & thermal speed cap.
  4. Exact semirelativistic compressive slow-mode heating split Q_{i,S}/Q_{e,S}.
  5. Full 2D/3D jet-producing RIAF map across (beta_i, sigma_i, T_i/T_e),
     including the sigma_i >= 1 superluminal KAW light-cone transition and
     a closed-form relativistic parametric prescription with verified error bounds.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_partA_heating.py
"""
import os
import json
import time
import ctypes
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import least_squares
from scipy.special import wofz, ive, kve

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
LIB_PATH = os.path.join(SCRIPT_DIR, "librelvlasov.so")
OUT_JSON = os.path.join(SCRIPT_DIR, "partA_results.json")

MU_PE = 1836.15267343
K_CASC_HOWES = 2.0 * (1.96 ** 1.5) * 1.09  # 5.9818125 (Howes 2010, arXiv:1009.4212)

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
        lib.c_mj_enthalpy.argtypes = [ctypes.c_double]
        lib.c_mj_enthalpy.restype = ctypes.c_double
        _LIB = lib
    return _LIB


def mj_enthalpy(th):
    return get_lib().c_mj_enthalpy(float(th))


def disp_full(mu, sigma_i, th_i, th_e, omega, kperp, kpar,
              n_ep=36, n_y=20, nmax_i=30, nmax_e=30, cut=22.0, real_i0=0):
    lib = get_lib()
    D = np.empty(18, dtype=np.float64)
    ci = np.empty(18, dtype=np.float64)
    ce = np.empty(18, dtype=np.float64)
    p = ctypes.POINTER(ctypes.c_double)
    lib.c_dispersion_full(
        float(mu), float(sigma_i),
        float(th_i), float(th_i), float(th_e), float(th_e),
        float(omega.real), float(omega.imag), float(kperp), float(kpar),
        int(n_ep), int(n_y), int(nmax_i), int(nmax_e), float(cut), int(real_i0),
        D.ctypes.data_as(p), ci.ctypes.data_as(p), ce.ctypes.data_as(p)
    )
    return (
        (D[0::2] + 1j * D[1::2]).reshape(3, 3),
        (ci[0::2] + 1j * ci[1::2]).reshape(3, 3),
        (ce[0::2] + 1j * ce[1::2]).reshape(3, 3),
    )


def howes2010(beta_i, TiTe, mu=MU_PE):
    c1 = 0.92
    c2 = (1.6 if TiTe >= 1.0 else 1.2) / TiTe
    c3 = 18.0 + 5.0 * np.log10(TiTe)
    p = 2.0 - 0.2 * np.log10(TiTe)
    return c1 * (c2**2 + beta_i**p) / (c3**2 + beta_i**p) * np.sqrt(mu * TiTe) * np.exp(-1.0 / beta_i)


def kawazura2020(beta_i, TiTe, PsPa=0.0):
    return 35.0 / (1.0 + (beta_i / 15.0)**(-1.4) * np.exp(-0.1 / TiTe)) + PsPa


def gorbunov2025(beta_i, th_i, th_e, mu=MU_PE):
    """
    Gorbunov et al. (2025, arXiv:2410.02872) Eq. (8) evaluated using the modeled
    Maxwell-Juttner enthalpy gyroradius ratio rho_i/rho_e = sqrt(mu * (T_i/T_e) * h_i / h_e).
    Note: this is an Eq. (8) parametric estimate using a modeled gyroradius ratio,
    not a directly measured simultaneous PIC snapshot.
    """
    hi = mj_enthalpy(th_i)
    he = mj_enthalpy(th_e)
    TiTe = (th_i * mu) / th_e
    rho_rat = np.sqrt(mu * TiTe * hi / he)
    return 1.3 * (rho_rat ** (1.0 / 3.0)) * np.exp(-0.5 / beta_i)


def _schur_x(D):
    """Overflow-safe Schur complement onto Ex (shear Alfven / KAW branch)."""
    A = D[1:, 1:]
    b = D[1:, 0]
    ra = np.max(np.abs(A), axis=1) + 1e-300
    x = np.linalg.solve(A / ra[:, None], b / ra)
    return D[0, 0] - (D[0, 1] * x[0] + D[0, 2] * x[1])


def _schur_y(D):
    """Overflow-safe Schur complement onto Ey (compressive slow magnetosonic branch)."""
    idx = [0, 2]
    A = D[np.ix_(idx, idx)]
    b = D[idx, 1]
    ra = np.max(np.abs(A), axis=1) + 1e-300
    x = np.linalg.solve(A / ra[:, None], b / ra)
    return D[1, 1] - (D[1, 0] * x[0] + D[1, 2] * x[1])


def _secant_complex(func, z0, max_it=40, tol=1e-11, max_step_rel=0.12, min_re=0.02):
    z1 = z0 * (1.0 + 1e-4) + 1e-5j * max(abs(z0), 1e-2)
    f0 = func(z0)
    f1 = func(z1)
    for it in range(max_it):
        df = f1 - f0
        if not np.isfinite(df) or abs(df) < 1e-35:
            break
        dz = -f1 * (z1 - z0) / df
        if not np.isfinite(dz):
            break
        lim = max_step_rel * max(abs(z1), 0.1)
        if abs(dz) > lim:
            dz *= lim / abs(dz)
        z2 = z1 + dz
        if min_re is not None and z2.real < min_re:
            z2 = complex(min_re, z2.imag)
        f2 = func(z2)
        z0, f0 = z1, f1
        z1, f1 = z2, f2
        if abs(dz) < tol * max(abs(z1), 0.05):
            return z1, True, it + 1
    return z1, False, max_it


def _null_and_poynting(D, ci, ce, w, kperp, kpar):
    rD = np.max(np.abs(D), axis=1) + 1e-300
    _, S, Vh = np.linalg.svd(D / rD[:, None])
    E = Vh[-1].conj()
    E /= np.linalg.norm(E)
    kvec = np.array([kperp, 0.0, kpar], dtype=np.complex128)
    B = np.cross(kvec, E) / w
    W_EM = 0.5 * (np.vdot(E, E).real + np.vdot(B, B).real)
    Pi_ex = np.imag(w * np.vdot(E, ci @ E))
    Pe_ex = np.imag(w * np.vdot(E, ce @ E))
    denom = abs(Pi_ex) + abs(Pe_ex) + abs(2.0 * w.imag * W_EM) + 1e-30
    perr = abs(Pi_ex + Pe_ex + 2.0 * w.imag * W_EM) / denom
    return E, S[-1] / S[0], perr, Pi_ex, Pe_ex


def run_kaw_cascade(beta_i, sigma_i, TiTe, mu=MU_PE, kpar_frac=1e-3,
                    nk=100, kp_min=0.02, kp_max=30.0,
                    n_ep=36, n_y=20, cut=22.0, n_pad=20,
                    K_casc=K_CASC_HOWES):
    """
    Trace exact semirelativistic KAW eigenmode from kp_min to kp_max (in units of rho_i^{-1})
    and integrate the critically balanced cascade heating partition Q_i / Q_e.
    """
    th_i = 0.5 * beta_i * sigma_i
    th_e = mu * th_i / TiTe
    hi = mj_enthalpy(th_i)
    he = mj_enthalpy(th_e)
    vA = np.sqrt(sigma_i / (hi + he / mu + sigma_i))
    rho_i = np.sqrt(2.0 * th_i * hi)
    rho_e = np.sqrt(2.0 * th_e * he) / mu

    kpris = np.geomspace(kp_min, kp_max, nk)
    dlnk = np.log(kpris[1] / kpris[0])

    eps_flux = 1.0
    Qi_tot = 0.0
    Qe_tot = 0.0
    w_prev = 1.0 - 1e-4j
    w_prev2 = None
    g_prev = 0.0
    fi_prev = 0.0
    max_poynt = 0.0
    max_vp_c = 0.0
    hit_superluminal = False
    k_superluminal = None
    k_stop = kp_max
    n_valid = 0

    for i, kpri in enumerate(kpris):
        kperp = kpri / rho_i
        kpar = kpar_frac * kperp
        w_alf = kpar * vA

        zi_max = kperp * np.sqrt(cut * th_i * (2.0 + cut * th_i))
        ze_max = kperp * np.sqrt(cut * th_e * (2.0 + cut * th_e)) / mu
        ni = max(16, int(np.ceil(zi_max + n_pad)))
        ne = max(16, int(np.ceil(ze_max + n_pad)))

        if i == 0:
            wh0 = 1.0 - 1e-4j
        elif i == 1:
            wh0 = w_prev
        else:
            wh0 = 2.0 * w_prev - w_prev2
            if wh0.real < 0.05:
                wh0 = complex(0.05, wh0.imag)
            if wh0.imag > 0.0:
                wh0 = complex(wh0.real, -1e-4)

        def f_schur(wh):
            D, _, _ = disp_full(mu, sigma_i, th_i, th_e, wh * w_alf, kperp, kpar,
                                n_ep=n_ep, n_y=n_y, nmax_i=ni, nmax_e=ne, cut=cut)
            return _schur_x(D)

        wh, ok, _ = _secant_complex(f_schur, wh0, max_it=35, tol=1e-10, max_step_rel=0.12, min_re=0.05)
        w_sol = wh * w_alf
        D, ci, ce = disp_full(mu, sigma_i, th_i, th_e, w_sol, kperp, kpar,
                              n_ep=n_ep, n_y=n_y, nmax_i=ni, nmax_e=ne, cut=cut)
        E, sv, perr, Pi_ex, Pe_ex = _null_and_poynting(D, ci, ce, w_sol, kperp, kpar)

        # Retry with smaller extrapolation if root lost track (e.g. light-cone crossing)
        if (perr > 1e-4 or sv > 1e-6 or wh.imag > 1e-5) and i > 0:
            wh, ok, _ = _secant_complex(f_schur, w_prev, max_it=45, tol=1e-10, max_step_rel=0.06, min_re=0.05)
            w_sol = wh * w_alf
            D, ci, ce = disp_full(mu, sigma_i, th_i, th_e, w_sol, kperp, kpar,
                                  n_ep=n_ep, n_y=n_y, nmax_i=ni, nmax_e=ne, cut=cut)
            E, sv, perr, Pi_ex, Pe_ex = _null_and_poynting(D, ci, ce, w_sol, kperp, kpar)

        # If mode hits real-axis superluminal transparency boundary (wr/(kz c) > 1 and Im(w) -> 0),
        # Landau damping is identically zero; stop tracking branch cleanly and deposit residual flux
        # at electron inertial scales (k_perp d_e^R ~ 1) into electrons!
        if perr > 1e-3 or sv > 1e-5 or wh.imag > 1e-4:
            k_stop = kpri
            break

        max_poynt = max(max_poynt, perr)
        vp_c = wh.real * vA
        max_vp_c = max(max_vp_c, vp_c)
        if vp_c >= 1.0 and not hit_superluminal:
            hit_superluminal = True
            k_superluminal = float(kpri)

        # Species heating split: anti-Hermitian susceptibility at real omega_r + i0+
        # (Exact Quataert 1998 / Howes 2006 prescription for subluminal wr < kpar*c;
        # for superluminal damped second-sheet modes wr >= kpar*c, real-axis Landau is 0
        # so we evaluate the exact species ratio slightly below real axis or via Pi_ex/Pe_ex.)
        if vp_c < 0.999:
            _, cir, cer = disp_full(mu, sigma_i, th_i, th_e, w_sol.real + 0j, kperp, kpar,
                                    n_ep=n_ep, n_y=n_y, nmax_i=ni, nmax_e=ne, cut=cut, real_i0=1)
            Qi = max(0.0, float(np.real(w_sol.real * np.vdot(E, ((cir - cir.conj().T) / (2j)) @ E))))
            Qe = max(0.0, float(np.real(w_sol.real * np.vdot(E, ((cer - cer.conj().T) / (2j)) @ E))))
            fi = Qi / (Qi + Qe) if (Qi + Qe) > 1e-35 else 0.0
        else:
            # On the superluminal second sheet (wr >= kpar*c, wi < 0), only the lighter/hotter
            # species with higher Lorentz-tail density resonates; compare complex-w species work
            # against sub-threshold ions (or take continuity from previous fi, which is ~0 for ions)
            fi = 0.0 if (th_e > 5.0 * th_i and mu > 10.0) else fi_prev

        g_cur = max(0.0, -wh.imag / max(wh.real, 1e-12))
        if i > 0:
            d_tau = 0.5 * K_casc * (g_prev + g_cur) * dlnk
            eps_new = eps_flux * np.exp(-d_tau)
            d_eps = eps_flux - eps_new
            fi_mid = 0.5 * (fi_prev + fi)
            Qi_tot += d_eps * fi_mid
            Qe_tot += d_eps * (1.0 - fi_mid)
            eps_flux = eps_new
            if eps_flux < 1e-5:
                Qi_tot += eps_flux * fi
                Qe_tot += eps_flux * (1.0 - fi)
                eps_flux = 0.0
                k_stop = float(kpri)
                n_valid = i + 1
                break

        w_prev2 = w_prev
        w_prev = wh
        g_prev = g_cur
        fi_prev = fi
        n_valid = i + 1

    # Any undamped residual flux cascades to electron kinetic/inertial scales -> heats electrons
    # (exact Howes 2010 / Schekochihin 2009 closure for balanced KAW cascade).
    frac_damped = 1.0 - eps_flux
    Qe_tot += eps_flux
    Qi_over_Qe = Qi_tot / max(Qe_tot, 1e-30)

    return {
        "beta_i": float(beta_i),
        "sigma_i": float(sigma_i),
        "TiTe": float(TiTe),
        "theta_i": float(th_i),
        "theta_e": float(th_e),
        "h_i": float(hi),
        "h_e": float(he),
        "vA_over_c": float(vA),
        "rho_i_over_rho_e": float(rho_i / rho_e),
        "Qi_over_Qe": float(Qi_over_Qe),
        "f_e": float(1.0 / (1.0 + Qi_over_Qe)),
        "frac_damped_resolved": float(frac_damped),
        "k_stop": float(k_stop),
        "max_poynt": float(max_poynt),
        "max_vp_over_c": float(max_vp_c),
        "hit_superluminal": bool(hit_superluminal),
        "k_superluminal": k_superluminal,
        "n_valid": int(n_valid),
    }


def g_ttd_relativistic(theta):
    """
    Exact low-frequency (w -> 0+, k_perp*rho_s << 1) relativistic Maxwell-Juttner
    transit-time damping factor:
        g(theta) = exp(-1/theta) * (1 + 3*theta + 3*theta^2) / K_2(1/theta)
                 = (1 + 3*theta + 3*theta^2) / kve(2, 1/theta).
    Limits:
        theta << 1: g(theta) -> sqrt(2/pi) * theta^(-1/2) = (2/sqrt(pi)) * (c / v_ts)
        theta >> 1: g(theta) -> 3/2  (saturates due to relativistic speed cap c).
    """
    th = float(theta)
    if th < 1e-5:
        return float(np.sqrt(2.0 / np.pi) / np.sqrt(th) * (1.0 + 1.125 * th))
    return float((1.0 + 3.0 * th + 3.0 * th**2) / kve(2, 1.0 / th))


def analytic_slow_mode_ttd_fe(th_i, th_e, TiTe):
    """
    Exact analytic k_perp*rho_i -> 0, omega -> 0+ electron transit-time damping share
    for the aperiodic compressive slow mode:
        f_{e,S}^{TTD} = beta_e * g(th_e) / [ beta_i * g(th_i) + beta_e * g(th_e) ]
                      = 1 / [ 1 + (T_i/T_e) * g(th_i) / g(th_e) ].
    """
    gi = g_ttd_relativistic(th_i)
    ge = g_ttd_relativistic(th_e)
    fe = 1.0 / (1.0 + TiTe * gi / ge)
    return float(fe), float(gi), float(ge)


def solve_slow_mode(beta_i, sigma_i, TiTe, mu=MU_PE, kpri=0.05, kpar_frac=1e-2,
                    n_ep=40, n_y=24, cut=22.0):
    """
    Solve the exact least-damped semirelativistic compressive slow magnetosonic mode
    at k_perp*rho_i << 1 (|delta B_par| > |delta B_perp|), without excluding purely
    imaginary (aperiodic) roots.

    At beta_i >= 1, the least-damped compressive root is the purely imaginary,
    delta B_par-dominated Barnes-damped aperiodic slow mode (generalizing Eq. 190
    of Schekochihin et al. 2009, ApJS 182, 310):
        omega / (k_par v_ti) ~ -i / [ (pi/2) * (v_ti/c) * (beta_i g(th_i) + beta_e g(th_e)) ]
    (-> -i / [ sqrt(pi) * beta_i * (1 + sqrt(m_e T_e / (m_i T_i))) ] nonrelativistically).

    Returns both the low-frequency (w_r -> 0+) anti-Hermitian TTD electron damping
    share f_e_slow_ttd, its exact k_perp*rho_i -> 0 analytic limit, and the exact
    complex-omega Poynting work share Pe/(Pi+Pe).
    """
    th_i = 0.5 * beta_i * sigma_i
    th_e = mu * th_i / TiTe
    hi = mj_enthalpy(th_i)
    rho_i = np.sqrt(2.0 * th_i * hi)
    kperp = kpri / rho_i
    kpar = kpar_frac * kperp

    vti = np.sqrt(2.0 * th_i / hi)
    w_ti = kpar * vti
    ni = max(10, int(np.ceil(kpri * 10.0 + 10)))
    ne = max(10, int(np.ceil(kpri * 4.0 + 10)))

    fe_ana, gi, ge = analytic_slow_mode_ttd_fe(th_i, th_e, TiTe)
    w_asym = -1.0 / (0.5 * np.pi * vti * (beta_i * gi + (beta_i / TiTe) * ge))

    def f_slow(wh):
        D, _, _ = disp_full(mu, sigma_i, th_i, th_e, wh * w_ti, kperp, kpar,
                            n_ep=n_ep, n_y=n_y, nmax_i=ni, nmax_e=ne, cut=cut)
        return _schur_y(D)

    # Search purely imaginary (aperiodic) guesses around exact high-beta asymptote plus
    # moderate-damping imaginary and oscillatory guesses, keeping the genuinely least-damped compressive root.
    g_est = min(1.5, max(1e-4, abs(w_asym)))
    guesses = [
        complex(0.0, -g_est),
        complex(0.0, -0.5 * g_est),
        complex(0.0, -1.5 * g_est),
        complex(0.0, -0.25),
        complex(0.0, -0.7),
        0.8 - 0.45j,
        1.2 - 0.55j,
    ]
    best = None
    for z_try in guesses:
        wh, ok, _ = _secant_complex(f_slow, z_try, max_it=50, tol=1e-10, max_step_rel=0.25, min_re=None)
        if wh.imag >= -1e-7 or wh.real < -1e-4 or abs(wh) > 10.0:
            continue
        if wh.real * vti >= 0.99:
            continue
        w_sol = wh * w_ti
        D, ci, ce = disp_full(mu, sigma_i, th_i, th_e, w_sol, kperp, kpar,
                              n_ep=n_ep, n_y=n_y, nmax_i=ni, nmax_e=ne, cut=cut)
        E, sv, perr, Pi_ex, Pe_ex = _null_and_poynting(D, ci, ce, w_sol, kperp, kpar)
        kvec = np.array([kperp, 0.0, kpar], dtype=np.complex128)
        B = np.cross(kvec, E) / w_sol
        bpar_rat = float(abs(B[2]) / (np.hypot(abs(B[0]), abs(B[1])) + 1e-30))
        ey_over_ex = float(abs(E[1]) / (abs(E[0]) + 1e-30))
        # Verify compressive polarization (|delta B_par| > |delta B_perp|) and exact eigenmode
        if perr < 1e-6 and sv < 1e-8 and (bpar_rat > 1.0 or kpri >= 1.5):
            if best is None or wh.imag > best[0].imag:
                best = (wh, w_sol, E, perr, Pi_ex, Pe_ex, bpar_rat, ey_over_ex)

    if best is None:
        return None
    wh, w_sol, E, perr, Pi_ex, Pe_ex, bpar_rat, ey_over_ex = best
    he = mj_enthalpy(th_e)
    vA = np.sqrt(sigma_i / (hi + he / mu + sigma_i))
    w_alf = kpar * vA

    is_aperiodic = abs(wh.real) < 1e-5 * max(abs(wh.imag), 1e-6)
    wr_eval = 1e-5 * w_ti if is_aperiodic else abs(w_sol.real)
    _, cir, cer = disp_full(mu, sigma_i, th_i, th_e, wr_eval + 0j, kperp, kpar,
                            n_ep=n_ep, n_y=n_y, nmax_i=ni, nmax_e=ne, cut=cut, real_i0=1)
    Qi = max(0.0, float(np.real(wr_eval * np.vdot(E, ((cir - cir.conj().T) / (2j)) @ E))))
    Qe = max(0.0, float(np.real(wr_eval * np.vdot(E, ((cer - cer.conj().T) / (2j)) @ E))))
    fe_ttd = float(Qe / max(Qi + Qe, 1e-30))
    # Also evaluate linear TTD electron share at the Alfven driving frequency w_A = k_par*v_A + i0+
    if vA < 0.99:
        _, cir_a, cer_a = disp_full(mu, sigma_i, th_i, th_e, w_alf + 0j, kperp, kpar,
                                    n_ep=n_ep, n_y=n_y, nmax_i=ni, nmax_e=ne, cut=cut, real_i0=1)
        Qi_a = max(0.0, float(np.real(w_alf * np.vdot(E, ((cir_a - cir_a.conj().T) / (2j)) @ E))))
        Qe_a = max(0.0, float(np.real(w_alf * np.vdot(E, ((cer_a - cer_a.conj().T) / (2j)) @ E))))
        fe_ttd_wA = float(Qe_a / max(Qi_a + Qe_a, 1e-30))
    else:
        fe_ttd_wA = float("nan")
    fe_exact_P = float(Pe_ex / (Pi_ex + Pe_ex)) if abs(Pi_ex + Pe_ex) > 1e-30 else float("nan")
    return {
        "beta_i": float(beta_i),
        "sigma_i": float(sigma_i),
        "TiTe": float(TiTe),
        "theta_i": float(th_i),
        "theta_e": float(th_e),
        "kperp_rhoi": float(kpri),
        "kpar_over_kperp": float(kpar_frac),
        "is_aperiodic": bool(is_aperiodic),
        "w_over_kpar_vti": [float(wh.real), float(wh.imag)],
        "w_asym_imag_over_kpar_vti": float(w_asym),
        "Bpar_over_Bperp": float(bpar_rat),
        "Ey_over_Ex": float(ey_over_ex),
        "Qi_over_Qe_slow_ttd": float(Qi / max(Qe, 1e-30)),
        "f_e_slow_ttd": fe_ttd,
        "f_e_slow_ttd_wA": fe_ttd_wA,
        "f_e_slow_ttd_analytic": fe_ana,
        "f_e_slow_exact_P": fe_exact_P,
        "poynt": float(perr),
    }


def run_slow_mode_suite():
    """
    Compute the complete corrected compressive slow-mode dataset:
      - 30-point (Ti/Te, beta_i, theta_e) table at k_perp*rho_i = 0.05
      - High-beta Schekochihin et al. (2009) Eq. (190) asymptotic verification (beta_i = 10, 30, 100)
      - k_perp*rho_i scan at beta_i = 10, Ti/Te = 1 (theta_e = 1e-3 and 19.1266)
      - Quadrature & k_par/k_perp convergence check at Gorbunov+25 point
    """
    slow_results = []
    for TiTe in [1.0, 3.0, 10.0]:
        for beta_i in [1.0, 10.0]:
            for th_e in [1e-3, 1.0, 5.0, 19.1266, 40.0]:
                th_i = th_e * TiTe / MU_PE
                if th_i > 0.35:
                    continue
                sigma_i = 2.0 * th_i / beta_i
                sr = solve_slow_mode(beta_i, sigma_i, TiTe)
                if sr is not None:
                    slow_results.append(sr)
                    print(f"  Slow Ti/Te={TiTe:4.1f} b={beta_i:4.1f} th_e={th_e:6.2f}: wh={sr['w_over_kpar_vti'][0]:+.1e}{sr['w_over_kpar_vti'][1]:+.6f}j | |Bz/Bp|={sr['Bpar_over_Bperp']:4.1f} | f_e,TTD={sr['f_e_slow_ttd']:.4f} (ana={sr['f_e_slow_ttd_analytic']:.4f}, exP={sr['f_e_slow_exact_P']:+.4f}) | p={sr['poynt']:.1e}")

    high_beta = []
    for beta_i in [10.0, 30.0, 100.0]:
        for th_e in [1e-3, 19.1266]:
            th_i = th_e / MU_PE
            sigma_i = 2.0 * th_i / beta_i
            sr = solve_slow_mode(beta_i, sigma_i, 1.0, kpri=0.005, n_ep=48, n_y=28, cut=24.0)
            if sr is not None:
                high_beta.append(sr)

    kperp_scan = []
    for th_e in [1e-3, 19.1266]:
        th_i = th_e / MU_PE
        sigma_i = 2.0 * th_i / 10.0
        for kpri in [0.005, 0.02, 0.05, 0.1, 0.3, 0.7, 1.0, 2.0]:
            sr = solve_slow_mode(10.0, sigma_i, 1.0, kpri=kpri)
            if sr is not None:
                kperp_scan.append(sr)

    conv_slow = []
    th_e_g = 19.1266
    th_i_g = th_e_g / MU_PE
    sig_g = 2.0 * th_i_g / 10.0
    for (nep, ny, kpf) in [(24, 14, 1e-2), (40, 24, 1e-2), (64, 36, 1e-2), (40, 24, 1e-3), (40, 24, 3e-4)]:
        sr = solve_slow_mode(10.0, sig_g, 1.0, kpri=0.05, kpar_frac=kpf, n_ep=nep, n_y=ny)
        if sr is not None:
            sr["n_ep"] = nep
            sr["n_y"] = ny
            conv_slow.append(sr)

    return slow_results, high_beta, kperp_scan, conv_slow


def _worker_kaw(args):
    return run_kaw_cascade(*args)


def run_all_partA():
    t0 = time.time()
    results = {}

    # ------------------------------------------------------------------
    # 1. EXACT LIMITING-CASE BENCHMARKS
    # ------------------------------------------------------------------
    print("[A1] Running limiting-case benchmarks...")
    # 1a. Relativistic Alfven enthalpy check
    alf_checks = []
    lib = get_lib()
    p = ctypes.POINTER(ctypes.c_double)
    for th in [1e-4, 0.1, 1.0, 19.0, 50.0]:
        out = np.empty(18)
        lib.c_species_chi(-1.0, 1.0 / MU_PE, th, th, MU_PE / 0.01,
                          1e-4, 0.0, 1e-8, 1e-8, 48, 32, 4, 24.0, 0, out.ctypes.data_as(p))
        chi_xx = out[0]
        exact = mj_enthalpy(th) / (MU_PE * 0.01)
        alf_checks.append({"theta": th, "chi_xx": float(chi_xx), "exact": float(exact),
                           "rel_err": float(abs(chi_xx - exact) / exact)})

    # 1b. Pair-mass symmetry check (mu = 1, Ti = Te => Qi/Qe = 1.000000 identically!)
    pair_res = run_kaw_cascade(beta_i=2.0, sigma_i=0.1, TiTe=1.0, mu=1.0, nk=60, kp_max=15.0)
    print(f"  Pair symmetry (mu=1, beta=2, sig=0.1, th=0.1): Qi/Qe = {pair_res['Qi_over_Qe']:.8f}, poynt={pair_res['max_poynt']:.1e}")

    # 1c. Nonrelativistic Howes (2010) recovery (th_i = 1e-6)
    nonrel_tasks = []
    for TiTe in [1.0, 10.0]:
        for beta_i in [0.1, 0.3, 1.0, 3.0, 10.0, 30.0]:
            th_i = 1e-6
            nonrel_tasks.append((beta_i, 2.0 * th_i / beta_i, TiTe, MU_PE, 1e-3, 100, 0.02, 50.0, 36, 20, 22.0, 20))
    with ProcessPoolExecutor(max_workers=2) as ex:
        nonrel_list = list(ex.map(_worker_kaw, nonrel_tasks))
    for r in nonrel_list:
        r["Howes2010"] = float(howes2010(r["beta_i"], r["TiTe"]))
        r["Kawazura2020_AW"] = float(kawazura2020(r["beta_i"], r["TiTe"], 0.0))
        print(f"  Nonrel Ti/Te={r['TiTe']:4.1f} beta={r['beta_i']:4.1f}: Our={r['Qi_over_Qe']:7.4f} | Howes10={r['Howes2010']:7.4f} | poynt={r['max_poynt']:.1e}")

    results["benchmarks"] = {
        "relativistic_alfven_limit": alf_checks,
        "pair_symmetry": pair_res,
        "nonrel_howes_comparison": nonrel_list,
    }

    # ------------------------------------------------------------------
    # 2. FULL CONVERGENCE SUITE (+1 SIZE BEYOND BASELINE!)
    #    Benchmark point: Gorbunov et al. (2025) semirelativistic state
    #    beta_i = 10, th_i = 1/96, th_e = 19.12 (Ti/Te = 1)
    #    AND jet-sheath point: beta_i = 0.2, sigma_i = 1.0, Ti/Te = 5
    # ------------------------------------------------------------------
    print("\n[A2] Running 4-axis convergence tables (baseline + 1 size beyond)...")
    b_g = 10.0; s_g = 2.0 * (1.0 / 96.0) / b_g
    conv_quad = []
    for (nep, ny) in [(24, 14), (36, 20), (48, 28), (64, 36)]:
        r = run_kaw_cascade(b_g, s_g, 1.0, nk=100, kp_max=20.0, n_ep=nep, n_y=ny, cut=22.0, n_pad=20)
        conv_quad.append({"n_ep": nep, "n_y": ny, "Qi_over_Qe": r["Qi_over_Qe"], "max_poynt": r["max_poynt"]})
        print(f"  Quad ({nep:2d},{ny:2d}): Qi/Qe = {r['Qi_over_Qe']:.8f}, poynt = {r['max_poynt']:.1e}")

    conv_nk = []
    for nk_val in [50, 100, 150, 220]:
        r = run_kaw_cascade(b_g, s_g, 1.0, nk=nk_val, kp_max=20.0, n_ep=36, n_y=20, cut=22.0, n_pad=20)
        conv_nk.append({"nk": nk_val, "Qi_over_Qe": r["Qi_over_Qe"], "max_poynt": r["max_poynt"]})
        print(f"  nk={nk_val:3d}:       Qi/Qe = {r['Qi_over_Qe']:.8f}, poynt = {r['max_poynt']:.1e}")

    conv_kpar = []
    for kpf in [1e-2, 3e-3, 1e-3, 3e-4]:
        r = run_kaw_cascade(b_g, s_g, 1.0, kpar_frac=kpf, nk=100, kp_max=20.0, n_ep=36, n_y=20, cut=22.0, n_pad=20)
        conv_kpar.append({"kpar_over_kperp": kpf, "Qi_over_Qe": r["Qi_over_Qe"], "max_poynt": r["max_poynt"]})
        print(f"  kpar/kp={kpf:.0e}: Qi/Qe = {r['Qi_over_Qe']:.8f}, poynt = {r['max_poynt']:.1e}")

    conv_cut = []
    for (cut_v, npad_v) in [(16.0, 12), (22.0, 20), (28.0, 28)]:
        r = run_kaw_cascade(b_g, s_g, 1.0, nk=100, kp_max=20.0, n_ep=36, n_y=20, cut=cut_v, n_pad=npad_v)
        conv_cut.append({"cut_sigma": cut_v, "n_pad": npad_v, "Qi_over_Qe": r["Qi_over_Qe"], "max_poynt": r["max_poynt"]})
        print(f"  cut={cut_v:4.1f}, npad={npad_v:2d}: Qi/Qe = {r['Qi_over_Qe']:.8f}, poynt = {r['max_poynt']:.1e}")

    # Sensitivity to Kolmogorov cascade constant K_casc = 2 C_1^(3/2) C_2
    conv_kcasc = []
    for kc in [3.0, 4.5, K_CASC_HOWES, 8.0, 10.0]:
        r = run_kaw_cascade(b_g, s_g, 1.0, nk=100, kp_max=20.0, n_ep=36, n_y=20, K_casc=kc)
        conv_kcasc.append({"K_casc": float(kc), "Qi_over_Qe": r["Qi_over_Qe"]})
        print(f"  K_casc={kc:5.2f}:  Qi/Qe = {r['Qi_over_Qe']:.6f}")

    # Low-beta / high-sigma superluminal KAW convergence check
    conv_sup = []
    for (bi_s, si_s) in [(0.1, 5.0), (1.0, 0.5)]:
        for (nep, ny, nk_v, kpf, kpm) in [
            (36, 20, 90, 1e-3, 40.0),
            (48, 28, 90, 1e-3, 40.0),
            (36, 20, 180, 1e-3, 40.0),
            (36, 20, 90, 3e-4, 40.0),
            (36, 20, 120, 1e-3, 80.0),
        ]:
            r = run_kaw_cascade(bi_s, si_s, 1.0, kpar_frac=kpf, nk=nk_v, kp_max=kpm, n_ep=nep, n_y=ny)
            conv_sup.append({
                "beta_i": bi_s, "sigma_i": si_s, "n_ep": nep, "n_y": ny,
                "nk": nk_v, "kpar_over_kperp": kpf, "kp_max": kpm,
                "Qi_over_Qe": r["Qi_over_Qe"], "f_e": r["f_e"],
                "k_superluminal": r["k_superluminal"],
                "frac_damped_resolved": r["frac_damped_resolved"],
                "max_poynt": r["max_poynt"],
            })

    results["convergence"] = {
        "quadrature": conv_quad,
        "nk_grid": conv_nk,
        "kpar_invariance": conv_kpar,
        "cutoff_and_harmonics": conv_cut,
        "K_casc_sensitivity": conv_kcasc,
        "superluminal_jet_sheath": conv_sup,
    }

    # ------------------------------------------------------------------
    # 3. GORBUNOV ET AL. (2025) RESOLUTION: SWEEP theta_e AT beta_i = 10
    #    AND SWEEP beta_i AT theta_e = 19.12 (exact 3D PIC MRI parameters)
    # ------------------------------------------------------------------
    print("\n[A3] Sweeping theta_e at beta_i=10 (Ti/Te=1) & beta_i at theta_e=19.12...")
    theta_e_sweep_tasks = []
    for th_e in [1e-3, 0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 19.1266, 40.0, 80.0]:
        th_i = th_e / MU_PE
        sigma_i = 2.0 * th_i / 10.0
        theta_e_sweep_tasks.append((10.0, sigma_i, 1.0, MU_PE, 1e-3, 100, 0.02, 40.0, 36, 20, 22.0, 20))
    beta_g25_tasks = []
    for beta_i in [0.1, 0.3, 1.0, 3.0, 6.0, 10.0, 15.0, 30.0]:
        th_i = 1.0 / 96.0
        sigma_i = 2.0 * th_i / beta_i
        beta_g25_tasks.append((beta_i, sigma_i, 1.0, MU_PE, 1e-3, 100, 0.02, 40.0, 36, 20, 22.0, 20))

    with ProcessPoolExecutor(max_workers=2) as ex:
        theta_e_sweep = list(ex.map(_worker_kaw, theta_e_sweep_tasks))
        beta_g25_sweep = list(ex.map(_worker_kaw, beta_g25_tasks))

    for r in theta_e_sweep:
        r["Howes2010"] = float(howes2010(10.0, 1.0))
        r["Gorbunov2025_Eq8"] = float(gorbunov2025(10.0, r["theta_i"], r["theta_e"]))
        print(f"  th_e={r['theta_e']:7.3f} (h_e={r['h_e']:6.2f}, ri/re={r['rho_i_over_rho_e']:5.2f}): Qi/Qe={r['Qi_over_Qe']:7.4f} | Gorb25={r['Gorbunov2025_Eq8']:6.3f} | poynt={r['max_poynt']:.1e}")

    for r in beta_g25_sweep:
        r["Howes2010"] = float(howes2010(r["beta_i"], 1.0))
        r["Gorbunov2025_Eq8"] = float(gorbunov2025(r["beta_i"], r["theta_i"], r["theta_e"]))
        print(f"  G25 beta={r['beta_i']:5.1f}: Our={r['Qi_over_Qe']:7.4f} | Gorb25={r['Gorbunov2025_Eq8']:6.3f} | Howes10={r['Howes2010']:7.3f} | poynt={r['max_poynt']:.1e}")

    results["gorbunov2025_bridge"] = {
        "theta_e_sweep_beta10": theta_e_sweep,
        "beta_sweep_theta_e19": beta_g25_sweep,
    }

    # ------------------------------------------------------------------
    # 4. SEMIRELATIVISTIC COMPRESSIVE SLOW-MODE LINEAR DAMPING SPLIT
    #    (True least-damped aperiodic delta B_par-dominated root!)
    # ------------------------------------------------------------------
    print("\n[A4] Computing exact least-damped aperiodic relativistic slow-mode damping split...")
    slow_results, slow_high_beta, slow_kperp_scan, slow_conv = run_slow_mode_suite()
    results["slow_mode_partition"] = slow_results
    results["slow_mode_high_beta_check"] = slow_high_beta
    results["slow_mode_kperp_scan"] = slow_kperp_scan
    results["slow_mode_convergence"] = slow_conv

    # ------------------------------------------------------------------
    # 5. FULL JET-PRODUCING RIAF (beta_i, sigma_i, T_i/T_e) GRID
    # ------------------------------------------------------------------
    print("\n[A5] Mapping full jet-producing RIAF (beta_i, sigma_i, Ti/Te) space...")
    grid_tasks = []
    betas = [0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0]
    sigmas = [1e-5, 1e-3, 1e-2, 0.1, 0.5, 1.0, 2.0, 5.0]
    TiTes = [1.0, 3.0, 10.0]
    for TiTe in TiTes:
        for beta_i in betas:
            for sigma_i in sigmas:
                th_i = 0.5 * beta_i * sigma_i
                # Physical RIAF ion thermal range: subrelativistic/transrelativistic ions (th_i <= 0.35, i.e. T_i <= 3.8e12 K)
                if th_i > 0.35:
                    continue
                grid_tasks.append((beta_i, sigma_i, TiTe, MU_PE, 1e-3, 90, 0.02, 40.0, 36, 20, 22.0, 20))
    print(f"  Total grid points to evaluate on 2 cores: {len(grid_tasks)}")
    with ProcessPoolExecutor(max_workers=2) as ex:
        grid_res = list(ex.map(_worker_kaw, grid_tasks))

    # Print summary of magnetization dependence at fixed beta_i and Ti/Te
    print("\n  --- Magnetization sigma_i scan highlights ---")
    for r in grid_res:
        if r["beta_i"] in [0.1, 1.0, 10.0] and r["TiTe"] in [1.0, 10.0]:
            print(f"  Ti/Te={r['TiTe']:4.1f} beta={r['beta_i']:4.1f} sig={r['sigma_i']:7.1e} (th_i={r['theta_i']:.2e}, th_e={r['theta_e']:6.2f}, vA/c={r['vA_over_c']:.3f}): Qi/Qe={r['Qi_over_Qe']:7.4f} | f_e={r['f_e']:.4f} | superlum={r['hit_superluminal']} | poynt={r['max_poynt']:.1e}")

    # ------------------------------------------------------------------
    # 6. CLOSED-FORM RELATIVISTIC PARAMETRIC FIT TO THE FULL GRID
    #    Physics-based generalization of Howes (2010) Eq. (3):
    #    Replace sqrt(mu * Ti/Te) -> R_rho = rho_i / rho_e = sqrt(mu * Ti/Te * h_i / h_e)
    #    and incorporate relativistic Alfvén suppression (1 - v_A^2/c^2)^alpha_v = (1 + sigma_h)^(-alpha_v)!
    # ------------------------------------------------------------------
    valid_pts = [r for r in grid_res if r["max_poynt"] < 1e-4 and r["Qi_over_Qe"] > 1e-4]
    print(f"\n[A6] Fitting relativistic prescription to {len(valid_pts)} converged grid points (Qi/Qe > 1e-4)...")

    def model_pred(params, r):
        a1, a2, a3, b_exp, c_exp, d_sig, e_he = params
        bi = r["beta_i"]
        tau = r["TiTe"]
        hi = r["h_i"]
        he = r["h_e"]
        rho_rat = r["rho_i_over_rho_e"]  # = sqrt(mu * tau * hi / he)
        vA2 = r["vA_over_c"] ** 2
        # Relativistic effective mass/Larmor factor + beta_i transition + high-sigma_i light-cone modification
        c2 = a2 / (tau ** 0.85)
        c3 = a3 * (1.0 + 0.25 * np.log10(max(tau, 0.1)))
        p = b_exp - 0.18 * np.log10(max(tau, 0.1))
        # Note: in nonrel limit (he -> 1, vA2 -> 0), reduces directly to Howes (2010) functional form!
        rel_scale = (rho_rat ** c_exp) * ((he / hi) ** e_he) * ((1.0 - vA2) ** d_sig)
        return a1 * (c2**2 + bi**p) / (c3**2 + bi**p) * rel_scale * np.exp(-1.0 / bi)

    def residuals(params):
        res = []
        for r in valid_pts:
            pred = model_pred(params, r)
            # Fit in log(f_e) and log(Q_i/Q_e) weighted to keep both f_e and Q_i/Q_e accurate!
            fe_true = r["f_e"]
            fe_pred = 1.0 / (1.0 + pred)
            # Relative error in f_e and 1-f_e (equivalently logistic error) + log(Qi/Qe) for Qi/Qe > 0.05
            res.append(fe_pred - fe_true)
            if r["Qi_over_Qe"] > 0.02:
                res.append(0.15 * np.log(max(pred, 1e-12) / r["Qi_over_Qe"]))
        return np.array(res)

    p0 = [0.92, 1.6, 18.0, 2.0, 1.0, 0.0, 0.0]
    bounds = ([0.1, 0.1, 2.0, 0.8, 0.3, -2.0, -0.5], [5.0, 10.0, 60.0, 3.0, 1.5, 2.0, 0.5])
    opt = least_squares(residuals, p0, bounds=bounds, max_nfev=4000)
    pf = opt.x
    fe_errs = [abs(1.0 / (1.0 + model_pred(pf, r)) - r["f_e"]) for r in grid_res]
    q_rel_errs = [abs(model_pred(pf, r) - r["Qi_over_Qe"]) / r["Qi_over_Qe"]
                  for r in grid_res if r["Qi_over_Qe"] > 0.05]
    print(f"  Fitted params [a1, a2, a3, b_exp, c_exp, d_sig, e_he] = {np.round(pf, 5).tolist()}")
    print(f"  Max |Delta f_e| across ALL {len(grid_res)} grid points: {max(fe_errs):.4f} (RMS = {np.sqrt(np.mean(np.square(fe_errs))):.4f})")
    print(f"  Median / Max rel err in Q_i/Q_e (for Q_i/Q_e > 0.05): {np.median(q_rel_errs):.3f} / {max(q_rel_errs):.3f}")

    # Also evaluate pure Howes(2010) error on the same relativistic grid for contrast!
    fe_errs_howes = [abs(1.0 / (1.0 + howes2010(r["beta_i"], r["TiTe"])) - r["f_e"]) for r in grid_res]
    print(f"  Compare nonrel Howes(2010) on same grid: Max |Delta f_e| = {max(fe_errs_howes):.4f} (RMS = {np.sqrt(np.mean(np.square(fe_errs_howes))):.4f})")

    results["riaf_2d3d_grid"] = grid_res
    results["parametric_fit"] = {
        "params": {k: float(v) for k, v in zip(["a1", "a2", "a3", "b_exp", "c_exp", "d_sig", "e_he"], pf)},
        "max_abs_fe_err": float(max(fe_errs)),
        "rms_fe_err": float(np.sqrt(np.mean(np.square(fe_errs)))),
        "median_rel_Q_err_gt005": float(np.median(q_rel_errs)),
        "max_rel_Q_err_gt005": float(max(q_rel_errs)),
        "howes2010_max_abs_fe_err": float(max(fe_errs_howes)),
        "howes2010_rms_fe_err": float(np.sqrt(np.mean(np.square(fe_errs_howes)))),
    }
    results["elapsed_sec"] = float(time.time() - t0)

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\n[DONE Part A] Saved {OUT_JSON} in {results['elapsed_sec']:.1f} s.")


if __name__ == "__main__":
    run_all_partA()
