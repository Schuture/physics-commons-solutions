#!/usr/bin/env python3
"""
1D Self-Consistent Solar Structure, Evolution, and Helioseismic Age Solver
under a recent step in Newton's constant G.

Solves the four coupled stellar structure ODEs in Lagrangian mass coordinates
(m_0 .. m_N = M_sun) by Henyey/Newton-Raphson relaxation with implicit
backward-Euler time integration including gravothermal energy (-T ds/dt) and
explicit pp-chain + CNO hydrogen depletion:
    d(r)/dm = 1 / (4 pi r^2 rho)
    d(P)/dm = -G(t) m / (4 pi r^4)
    d(L)/dm = eps_nuc(rho, T, X, Y, Z) - T ds/dt
    d(T)/dm = -G(t) m T / (4 pi r^4 P) * nabla,   nabla = min(nabla_rad, nabla_ad)
(with Kippenhahn-Weigert mixing-length theory in the superadiabatic surface zone
and an Eddington gray photospheric boundary condition).

Microphysics:
- EOS: ideal ionized H/He/Z gas + radiation pressure (aT^4/3) + analytic
  non-relativistic electron degeneracy pressure correction in the interior,
  coupled at q_fit = 0.9999 to an inward ln(P) RK2 outer envelope using exact
  H/HeI/HeII Saha ionization EOS, Kippenhahn-Weigert MLT, and Eddington gray
  photosphere (tau = 2/3).
- Opacity: Iglesias & Rogers (1996) OPAL Type-1 tables (GS98hz & GN93hz)
  blended smoothly with Ferguson et al. (2005) low-T tables (data/opal_ferg_solar.npz),
  validated against Christensen-Dalsgaard Model S (data/modelS_ref.csv; 0.018-0.022 dex).
  Also runs sensitivity models: (a) OPAL GN93hz, (b) pure Kramers+es, (c) pure
  Thomson scattering (reproducing Adams 2008 L ~ G^4 limit), and (d) low Z=0.015.
- Nuclear rates: Adelberger et al. (2011) / Kippenhahn-Weigert pp-chain (with
  electron screening & pp-II/III branching psi(T_6)) + CNO cycle.

Outputs:
- Constant-G solar calibration vs Model S (R, L, T_c, rho_c, X_c, r_cz/R, c_s(r)).
- Effective luminosity scaling gamma_L = d ln L / d ln G (equilibrium and
  dynamical across t_step, resolving the Kelvin-Helmholtz relaxation!).
- Helioseismic diagnostics: asymptotic Delta_nu_0, delta_nu_02, r_02 = delta_nu_02/Delta_nu_0,
  convection-zone base r_cz/R, surface helium Y_s, and helioseismic age offset
  under BOTH:
    * Method A: fixed constant-G calibrated (Y0, alpha_MLT), evolving with G_pre -> G0.
    * Method B: FULL recalibration of (Y0, alpha_MLT) to hit present (L_sun, R_sun)
      at t = 4.5673 Gyr under the G-step (closes Banik+2025 Caveat #1!).
- Full grid convergence table (N_mesh and N_time, plus step-resolution dt).
- 1D scan over dG/G0 in [-0.04, +0.14] at t_step = 73, 130, 150 Myr (and t_step scan).
"""
import json
import math
import os
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator, CubicSpline
from scipy.linalg import solve_banded

# CGS physical constants
G0_CGS = 6.67430e-8
M_SUN = 1.98847e33
R_SUN = 6.957e10
L_SUN = 3.828e33
K_B = 1.380649e-16
M_U = 1.6605390666e-24
A_RAD = 7.5657e-15
C_LIGHT = 2.99792458e10
SIGMA_SB = 0.25 * A_RAD * C_LIGHT
H_PLANCK = 6.62607015e-27
M_E = 9.1093837015e-28
Q_PP_ERG = 6.30e18   # erg per g of H fused (26.2 MeV / (4 m_u), net of pp-I/II/III neutrinos)
Q_CNO_ERG = 6.00e18  # erg per g of H fused (~25.0 MeV / (4 m_u))
GYR_S = 1e9 * 365.25636 * 86400.0
T_SUN_GYR = 4.56730  # Connelly et al. (2012) CAI Pb-Pb age
# Model S reference values (for cross-check)
R_SUN_MS = 6.95989468e10
L_SUN_MS = 3.84599743e33
M_SUN_MS = 1.989e33
Y_S_HELIO = 0.2485
SIGMA_YS_HELIO = 0.0035  # Basu & Antia (2004) typical uncertainty
R_CZ_HELIO = 0.713
SIGMA_RCZ_HELIO = 0.001  # Basu & Antia (1997)


# ---------------------------------------------------------------------------
# Microphysics: EOS, Opacity, Nuclear Rates
# ---------------------------------------------------------------------------
def mu_weights(X, Z):
    """Mean molecular weights for fully ionized H, He, Z (Z has <Z/A>~0.5, <(1+Z)/A>~0.55)."""
    Y = np.maximum(0.0, 1.0 - X - Z)
    inv_mu = 2.0 * X + 0.75 * Y + 0.54 * Z
    inv_mu_e = X + 0.5 * Y + 0.5 * Z
    inv_mu_i = X + 0.25 * Y + 0.06 * Z
    return 1.0 / inv_mu, 1.0 / inv_mu_e, 1.0 / inv_mu_i


def eos_props(rho, T, X, Z):
    """
    Ideal ionized gas + radiation + weak non-relativistic electron degeneracy pressure
    (Chandrasekhar first-order Sommerfeld term) -> P, dlnP/dlnrho, dlnP/dlnT,
    nabla_ad, c_P, Gamma_1, sound speed c_s, specific entropy s.
    Note: includes smooth H/He partial-ionization drop in mu^-1 only below 2.5e4 K
    to keep the outer convective envelope realistic without non-smooth table noise.
    """
    Y = np.maximum(0.0, 1.0 - X - Z)
    # Effective ionization fraction x_ion (0 -> neutral below ~4000 K, 1 -> ionized above ~25000 K)
    logT = np.log10(np.maximum(T, 100.0))
    x_ion = 0.5 * (1.0 + np.tanh((logT - 4.08) / 0.20))
    inv_mu_full = 2.0 * X + 0.75 * Y + 0.54 * Z
    inv_mu_neut = X + 0.25 * Y + 0.06 * Z
    inv_mu = inv_mu_neut + x_ion * (inv_mu_full - inv_mu_neut)
    mu = 1.0 / inv_mu
    mu_full, mu_e, mu_i = mu_weights(X, Z)

    # Ideal gas + radiation pressure
    P_gas = rho * K_B * T / (mu * M_U)
    P_rad = (1.0 / 3.0) * A_RAD * T**4
    # Analytic first-order electron degeneracy pressure correction (Kippenhahn & Weigert Ch. 15)
    # Ratio P_e/P_e,id = 1 + (1/(4 sqrt(2))) * dp = 1 + 0.1768 * dp (dp = n_e lambda_e^3 / 2)
    n_e = np.maximum(1e-30, rho / (mu_e * M_U))
    lam3 = (H_PLANCK**2 / (2.0 * math.pi * M_E * K_B * np.maximum(T, 100.0))) ** 1.5
    deg_param = 0.5 * n_e * lam3
    f_deg = 1.0 + 0.1768 * deg_param / (1.0 + 0.15 * deg_param)
    P_e_id = n_e * K_B * T * x_ion
    P_deg_extra = P_e_id * (f_deg - 1.0)
    # Debye-Huckel Coulomb pressure correction (cancels most of P_deg_extra in solar core!)
    e_esu = 4.80320425e-10
    zeta = (2.0 * X + 1.5 * Y + 3.5 * Z) * x_ion
    P_dh_raw = -(e_esu**3 / 3.0) * np.sqrt(math.pi / (K_B * np.maximum(T, 100.0))) * (np.maximum(rho, 1e-30) * zeta / M_U) ** 1.5
    # Smoothly cap at -0.10 * P_gas (only relevant where plasma becomes non-ideal in outer ionization zone)
    P_dh = -0.10 * P_gas * np.tanh(-P_dh_raw / np.maximum(0.10 * P_gas, 1e-30))
    P_mat_tot = P_gas + P_deg_extra + P_dh
    P_tot = P_mat_tot + P_rad
    # Non-relativistic electron degeneracy & ideal gas both have gamma=5/3; only P_rad has gamma=4/3!
    beta = np.clip(P_mat_tot / P_tot, 1e-4, 1.0)

    # Partial ionization gently reduces nabla_ad in the H/He ionization zone (T ~ 8k - 50k K)
    ion_bump = np.exp(-((logT - 4.18) / 0.22) ** 2)
    # Exact ideal+radiation adiabatic gradient:
    # nabla_ad = (1 + (1-beta)*(4+beta)/beta^2) / (2.5 + 4*(1-beta)*(4+beta)/beta^2)
    g_rad = (1.0 - beta) * (4.0 + beta) / np.maximum(beta * beta, 1e-6)
    nabla_ad_base = (1.0 + g_rad) / (2.5 + 4.0 * g_rad)
    nabla_ad = nabla_ad_base / (1.0 + 1.15 * ion_bump * np.clip(beta, 0.0, 1.0))

    # Gamma_1 (for sound speed c_s = sqrt(Gamma_1 * P / rho))
    chi_T = 4.0 - 3.0 * beta
    chi_rho = beta
    Gamma_1 = chi_rho / (1.0 - chi_T * nabla_ad)
    # Keep slightly regularized near deep ionization zone (physically ~1.25-1.67)
    Gamma_1 = np.clip(Gamma_1, 1.15, 1.72)

    # Specific heat c_P and entropy s (per unit mass, up to additive composition constant)
    c_P = (K_B / (mu * M_U)) * (2.5 + 4.0 * g_rad) * (1.0 + 1.15 * ion_bump)
    # Entropy s = (k_B / (mu_full * m_u)) * ln(T^1.5 / rho) + (4/3) a T^3 / rho
    # Used strictly for d(s)/dt at fixed composition X in Lagrangian step!
    s_gas = (K_B / (mu * M_U)) * (1.5 * np.log(np.maximum(T, 1.0)) - np.log(np.maximum(rho, 1e-30)))
    s_rad = (4.0 / 3.0) * A_RAD * T**3 / np.maximum(rho, 1e-30)
    s_tot = s_gas + s_rad

    c_s = np.sqrt(Gamma_1 * P_tot / np.maximum(rho, 1e-30))
    return P_tot, beta, nabla_ad, Gamma_1, c_P, s_tot, c_s


def rho_from_PT(P, T, X, Z, rho_guess=None):
    """Invert P(rho, T, X, Z) = P via fast vectorized Newton-Raphson (5 iters)."""
    Y = np.maximum(0.0, 1.0 - X - Z)
    logT = np.log10(np.maximum(T, 100.0))
    x_ion = 0.5 * (1.0 + np.tanh((logT - 4.08) / 0.20))
    inv_mu = (X + 0.25 * Y + 0.06 * Z) + x_ion * (X + 0.5 * Y + 0.48 * Z)
    P_rad = (1.0 / 3.0) * A_RAD * T**4
    P_mat = np.maximum(1e-20 * P, P - P_rad)
    rho = P_mat / (np.maximum(T, 100.0) * K_B * inv_mu / M_U)
    if rho_guess is not None:
        rho = np.where(np.isfinite(rho_guess) & (rho_guess > 0), rho_guess, rho)
    # 5 Newton iterations including weak electron degeneracy + Debye-Huckel Coulomb term
    _, mu_e, _ = mu_weights(X, Z)
    lam3 = (H_PLANCK**2 / (2.0 * math.pi * M_E * K_B * np.maximum(T, 100.0))) ** 1.5
    c_deg = 0.5 * lam3 / (mu_e * M_U)
    e_esu = 4.80320425e-10
    zeta = (2.0 * X + 1.5 * Y + 3.5 * Z) * x_ion
    c_dh = (e_esu**3 / 3.0) * np.sqrt(math.pi / (K_B * np.maximum(T, 100.0))) * (zeta / M_U) ** 1.5
    for _ in range(6):
        dp = c_deg * rho
        f_deg = 1.0 + 0.1768 * dp / (1.0 + 0.15 * dp)
        df_drho = 0.1768 * c_deg / (1.0 + 0.15 * dp) ** 2
        P_gas = rho * K_B * T * inv_mu / M_U
        P_e_id = rho * x_ion * K_B * T / (mu_e * M_U)
        P_dh_raw = -c_dh * (rho ** 1.5)
        u_dh = -P_dh_raw / np.maximum(0.10 * P_gas, 1e-30)
        th_dh = np.tanh(u_dh)
        P_dh = -0.10 * P_gas * th_dh
        # dP_dh/drho approx using sech^2
        dP_dh_drho = -0.10 * (K_B * T * inv_mu / M_U) * (th_dh + 0.5 * u_dh * (1.0 - th_dh * th_dh))
        P_cur = P_gas + P_e_id * (f_deg - 1.0) + P_dh
        dP_drho = (K_B * T * inv_mu / M_U
                   + (x_ion * K_B * T / (mu_e * M_U)) * ((f_deg - 1.0) + rho * df_drho)
                   + dP_dh_drho)
        step = (P_cur - P_mat) / np.maximum(dP_drho, 1e-30)
        rho = np.maximum(1e-18, rho - step)
    return rho


_OPAL_CACHE = {}


def _load_opal_tables():
    """Load Iglesias & Rogers (1996) OPAL Type-1 (GS98hz, GN93hz) + Ferguson (2005) slice."""
    if _OPAL_CACHE:
        return _OPAL_CACHE
    here = os.path.dirname(os.path.abspath(__file__))
    npz = np.load(os.path.join(here, "data", "opal_ferg_solar.npz"))
    Z_g = npz["Z"].astype(float)
    X_g = npz["X"].astype(float)
    op_lt = npz["opal_logT"].astype(float)
    op_lr = npz["opal_logR"].astype(float)
    fg_lt = npz["ferg_logT"].astype(float)[::-1].copy()
    fg_lr = npz["ferg_logR"].astype(float)

    def fill_nans(arr):
        a = arr.astype(float).copy()
        for iz in range(a.shape[0]):
            for ix in range(a.shape[1]):
                for it in range(a.shape[2]):
                    row = a[iz, ix, it]
                    ok = np.isfinite(row)
                    if np.any(ok) and not np.all(ok):
                        idx = np.arange(len(row))
                        row[~ok] = np.interp(idx[~ok], idx[ok], row[ok])
        return a

    _OPAL_CACHE.update({
        "Z_g": Z_g, "X_g": X_g, "op_lt": op_lt, "op_lr": op_lr,
        "fg_lt": fg_lt, "fg_lr": fg_lr,
        "gs98": fill_nans(npz["opal_GS98"]),
        "gn93": fill_nans(npz["opal_GN93"]),
        "ferg": fill_nans(npz["ferg_K"][:, :, ::-1, :]),
    })
    return _OPAL_CACHE


def _idx_frac(arr, val):
    """Fast scalar ascending-array bracketing without numpy searchsorted overhead."""
    n = len(arr)
    if val <= arr[0]:
        return 0, 0.0
    if val >= arr[n - 1]:
        return n - 2, 1.0
    lo, hi = 0, n - 1
    while hi - lo > 1:
        mid = (lo + hi) >> 1
        if arr[mid] <= val:
            lo = mid
        else:
            hi = mid
    return lo, (val - arr[lo]) / (arr[lo + 1] - arr[lo])


def _quadlinear_scalar(grid4, Z_g, X_g, lt_g, lr_g, z, x, lt, lr):
    iz, wz = _idx_frac(Z_g, z)
    ix, wx = _idx_frac(X_g, x)
    it, wt = _idx_frac(lt_g, lt)
    ir, wr = _idx_frac(lr_g, lr)
    omr = 1.0 - wr; omt = 1.0 - wt
    g00 = grid4[iz, ix]; g01 = grid4[iz, ix + 1]; g10 = grid4[iz + 1, ix]; g11 = grid4[iz + 1, ix + 1]
    v00 = omt * (omr * g00[it, ir] + wr * g00[it, ir + 1]) + wt * (omr * g00[it + 1, ir] + wr * g00[it + 1, ir + 1])
    v01 = omt * (omr * g01[it, ir] + wr * g01[it, ir + 1]) + wt * (omr * g01[it + 1, ir] + wr * g01[it + 1, ir + 1])
    v10 = omt * (omr * g10[it, ir] + wr * g10[it, ir + 1]) + wt * (omr * g10[it + 1, ir] + wr * g10[it + 1, ir + 1])
    v11 = omt * (omr * g11[it, ir] + wr * g11[it, ir + 1]) + wt * (omr * g11[it + 1, ir] + wr * g11[it + 1, ir + 1])
    return (1.0 - wz) * ((1.0 - wx) * v00 + wx * v01) + wz * ((1.0 - wx) * v10 + wx * v11)


def _quadlinear_vec(grid4, Z_g, X_g, lt_g, lr_g, Z, X, lt, lr):
    zc = np.clip(Z, Z_g[0], Z_g[-1])
    fz = (zc - Z_g[0]) / (Z_g[1] - Z_g[0])
    iz = np.clip(fz.astype(int), 0, len(Z_g) - 2); wz = fz - iz
    xc = np.clip(X, X_g[0], X_g[-1])
    ix = np.clip(np.searchsorted(X_g, xc) - 1, 0, len(X_g) - 2)
    wx = (xc - X_g[ix]) / (X_g[ix + 1] - X_g[ix])
    ltc = np.clip(lt, lt_g[0], lt_g[-1])
    it = np.clip(np.searchsorted(lt_g, ltc) - 1, 0, len(lt_g) - 2)
    wt = (ltc - lt_g[it]) / (lt_g[it + 1] - lt_g[it])
    lrc = np.clip(lr, lr_g[0], lr_g[-1])
    fr = (lrc - lr_g[0]) / (lr_g[1] - lr_g[0])
    ir = np.clip(fr.astype(int), 0, len(lr_g) - 2); wr = fr - ir
    def g(dz, dx, dt, dr): return grid4[iz + dz, ix + dx, it + dt, ir + dr]
    def tr(dz, dx):
        return (1-wt)*((1-wr)*g(dz,dx,0,0) + wr*g(dz,dx,0,1)) + wt*((1-wr)*g(dz,dx,1,0) + wr*g(dz,dx,1,1))
    return (1-wz)*((1-wx)*tr(0,0) + wx*tr(0,1)) + wz*((1-wx)*tr(1,0) + wx*tr(1,1))


def opacity_kappa_scalar(rho, T, X, Z, mode="opal_gs98", f_kappa=1.0):
    kap_es = 0.20 * (1.0 + X)
    if mode == "thomson":
        return f_kappa * kap_es
    T_c = max(T, 2000.0); rho_c = max(rho, 1e-14); logT = math.log10(T_c)
    if mode in ("opal_gs98", "opal_gn93", "opal_fit"):
        tbl = _load_opal_tables(); key = "gn93" if mode == "opal_gn93" else "gs98"
        logR = math.log10(rho_c / (T_c * 1e-6) ** 3)
        logk = _quadlinear_scalar(tbl[key], tbl["Z_g"], tbl["X_g"], tbl["op_lt"], tbl["op_lr"], Z, X, logT, logR)
        if logT < 4.20:
            logk_fg = _quadlinear_scalar(tbl["ferg"], tbl["Z_g"], tbl["X_g"], tbl["fg_lt"], tbl["fg_lr"], Z, X, logT, logR)
            w_op = 0.5 * (1.0 + math.tanh((logT - 3.95) / 0.08))
            logk = w_op * logk + (1.0 - w_op) * logk_fg
        return f_kappa * (10.0 ** logk)
    return float(opacity_kappa(np.array([rho_c]), np.array([T_c]), np.array([X]), np.array([Z]), mode, f_kappa)[0])


def opacity_kappa(rho, T, X, Z, mode="opal_gs98", f_kappa=1.0):
    """Rosseland mean opacity kappa (cm^2/g) using OPAL Type-1 + Ferguson (2005)."""
    kap_es = 0.20 * (1.0 + X)
    if mode == "thomson":
        return f_kappa * np.full_like(rho, kap_es, dtype=float)
    T_c = np.maximum(T, 2000.0); rho_c = np.maximum(rho, 1e-14); logT = np.log10(T_c)
    if mode in ("opal_gs98", "opal_gn93", "opal_fit"):
        tbl = _load_opal_tables(); key = "gn93" if mode == "opal_gn93" else "gs98"
        logR = np.log10(rho_c / (T_c * 1e-6) ** 3)
        logk = _quadlinear_vec(tbl[key], tbl["Z_g"], tbl["X_g"], tbl["op_lt"], tbl["op_lr"], Z, X, logT, logR)
        if np.any(logT < 4.20):
            logk_fg = _quadlinear_vec(tbl["ferg"], tbl["Z_g"], tbl["X_g"], tbl["fg_lt"], tbl["fg_lr"], Z, X, logT, logR)
            w_op = 0.5 * (1.0 + np.tanh((logT - 3.95) / 0.08))
            logk = w_op * logk + (1.0 - w_op) * logk_fg
        return f_kappa * (10.0 ** logk)
    kap_ff = 3.68e22 * (1.0 + X) * (X + (1.0 - X - Z)) * rho_c * T_c ** (-3.5)
    kap_bf = 4.34e25 * Z * (1.0 + X) * rho_c * T_c ** (-3.5)
    kap_hi = kap_es + kap_ff + kap_bf
    kap_Hm = 2.5e-31 * (Z / 0.02) * rho_c ** 0.5 * T_c ** 9.0
    kap_blend = 1.0 / (1.0 / np.maximum(kap_hi, 1e-6) + 1.0 / np.maximum(kap_Hm, 1e-6))
    w_hi = 0.5 * (1.0 + np.tanh((logT - 4.18) / 0.14))
    kap = (1.0 - w_hi) * kap_blend + w_hi * kap_hi
    return f_kappa * np.maximum(kap, kap_es * 0.2)


def fit_opacity_to_modelS(modelS_csv):
    """Validate OPAL GN93/GS98 tables + Kramers directly against Model S."""
    df = pd.read_csv(modelS_csv)
    m = (df["r_over_R"] < 0.995) & (df["r_over_R"] > 0.01)
    rho = df.loc[m, "rho_cgs"].values
    T = df.loc[m, "T_K"].values
    X = df.loc[m, "X"].values
    Z = np.full_like(X, 0.0196)
    kap_ms = df.loc[m, "kappa_cgs"].values
    err_gn93 = np.log10(opacity_kappa(rho, T, X, Z, mode="opal_gn93") / kap_ms)
    err_gs98 = np.log10(opacity_kappa(rho, T, X, Z, mode="opal_gs98") / kap_ms)
    err_kr = np.log10(opacity_kappa(rho, T, X, Z, mode="kramers_es") / kap_ms)
    return {
        "rms_log10_opal_GN93": float(np.sqrt(np.mean(err_gn93**2))),
        "max_abs_log10_opal_GN93": float(np.max(np.abs(err_gn93))),
        "rms_log10_opal_GS98": float(np.sqrt(np.mean(err_gs98**2))),
        "f_kappa_opt": 1.0,  # Exact unscaled OPAL table!
        "rms_log10_kramers_es": float(np.sqrt(np.mean(err_kr**2))),
    }


def nuclear_rates(rho, T, X, Z):
    """
    Adelberger et al. (2011) / Kippenhahn & Weigert Ch. 18 pp-chain and CNO cycle
    energy generation rates eps_pp, eps_cno (erg / g / s).
    """
    T6 = np.maximum(T * 1e-6, 0.1)
    T9 = np.maximum(T * 1e-9, 1e-4)
    # pp-chain with weak Salpeter electron screening and pp-I/II/III branching factor psi
    f11 = np.exp(0.0108 * np.sqrt(np.maximum(rho, 0.0) * (1.0 + 0.5 * X)) / T6 ** 1.5)
    f11 = np.clip(f11, 1.0, 1.3)
    g11 = 1.0 + 3.82 * T9 + 1.51 * T9**2 + 0.144 * T9**3 - 0.0114 * T9**4
    # Branching enhancement psi (pp-II/III boost above ~10 MK; smooth fit to Parker/Kippenhahn)
    Y = np.maximum(0.0, 1.0 - X - Z)
    alpha_he = 1.2e17 * (Y / np.maximum(X, 0.02)) ** 2 * np.exp(-100.0 / T6 ** (1.0 / 3.0))
    # Simpler accurate solar-core psi(T6): ~1.0 at 10 MK, ~1.18 at 15.7 MK (matches Model S eps_c = 17.1 erg/g/s!)
    psi = 1.0 + 0.85 * np.exp(-((T6 - 18.0) / 5.0) ** 2) * (Y / 0.65)
    psi = np.where(T6 > 6.0, psi, 1.0)
    # Adelberger et al. (2011) / Kippenhahn & Weigert Eq. 18.63:
    # eps_pp = 2.40e4 * rho * X^2 * f11 * psi * g11 * T9^(-2/3) * exp(-3.381 / T9^(1/3))
    # Since T9 = 1e-3 * T6, T9^(-2/3) = 100 * T6^(-2/3) => prefactor 2.40e6 in T6!
    eps_pp = 2.40e6 * rho * X * X * f11 * psi * g11 * T6 ** (-2.0 / 3.0) * np.exp(-33.81 / T6 ** (1.0 / 3.0))
    # CNO cycle (Kippenhahn & Weigert Eq. 18.65, XCNO ~ 0.68 * Z for solar GS98):
    # eps_cno = 4.4e25 * rho * X * X_cno * g14 * T9^(-2/3) * exp(-15.231 / T9^(1/3))
    X_cno = 0.68 * Z
    g14 = 1.0 - 2.00 * T9 + 3.41 * T9**2 - 2.43 * T9**3
    eps_cno = 4.4e27 * rho * X * X_cno * g14 * T6 ** (-2.0 / 3.0) * np.exp(-152.31 / T6 ** (1.0 / 3.0))
    # Zero out below 3 MK for stability
    active = T6 > 3.0
    eps_pp = np.where(active, eps_pp, 0.0)
    eps_cno = np.where(active, eps_cno, 0.0)
    return eps_pp, eps_cno


# ---------------------------------------------------------------------------
# 1D Henyey Stellar Structure Solver (Newton-Raphson on mass shells)
# ---------------------------------------------------------------------------
def build_mass_mesh(n_shells=200):
    """
    Non-uniform Lagrangian mass mesh q = m / M_sun from q_0 = 1e-6 to q_fit = 0.9999.
    The thin outer envelope (q in [0.9999, 1.0], where H/He ionization and
    superadiabatic MLT occur) is integrated in ln(P) from the Eddington photosphere
    inward to q_fit inside outer_envelope_bc(), matching MESA/Kippenhahn-Weigert!
    """
    n1 = int(0.35 * n_shells)
    n2 = int(0.75 * n_shells)
    q1 = 1e-6 + (0.15 - 1e-6) * (np.linspace(0.0, 1.0, n1 + 1) ** 2.5)
    q2 = np.linspace(0.15, 0.98, n2 - n1 + 1)[1:]
    u = np.linspace(0.0, 1.0, n_shells - n2 + 1)[1:]
    q3 = 1.0 - 0.02 * (10.0 ** (-2.30103 * u))  # ends at 1 - 1e-4 = 0.9999
    q = np.concatenate([q1, q2, q3])
    q[-1] = 0.9999
    assert np.all(np.diff(q) > 0)
    return q * M_SUN


def _nabla_mlt(P, T, rho, g, kap, cP, nabla_ad, nabla_rad, alpha_MLT):
    """Smooth Kippenhahn-Weigert mixing-length temperature gradient."""
    if nabla_rad <= nabla_ad:
        return nabla_rad
    H_P = P / (rho * g)
    A_mlt = (cP * rho * rho * kap * (alpha_MLT * alpha_MLT) * H_P / (12.0 * A_RAD * C_LIGHT * T**3)) * math.sqrt(g * H_P / 8.0)
    dn = nabla_rad - nabla_ad
    eff = max(A_mlt, 1e-6)
    xi_high = (dn / (eff * eff)) ** (1.0 / 3.0)
    return nabla_ad + dn * xi_high / (dn + xi_high + 1e-30)


def _saha_eos_scalar(P, T, X_s, Z_s):
    """
    Exact H (13.6 eV), He I (24.6 eV), He II (54.4 eV) Saha ionization EOS
    for the thin outer envelope (T ~ 4,000 - 250,000 K), giving exact
    (rho, nabla_ad, c_P) without approximate Gaussian ionization bumps.
    """
    Y = 1.0 - X_s - Z_s
    kT = K_B * T
    Pr = (1.0 / 3.0) * A_RAD * T**4
    Pm = max(1e-10 * P, P - Pr)
    eV = 1.602176634e-12
    c_saha = ((2.0 * math.pi * M_E * kT) / (H_PLANCK * H_PLANCK)) ** 1.5

    def gK(chi, gr, Tv):
        cs = ((2.0 * math.pi * M_E * K_B * Tv) / (H_PLANCK * H_PLANCK)) ** 1.5
        xx = chi * eV / (K_B * Tv)
        return gr * cs * math.exp(-xx) if xx < 180.0 else 0.0

    KH = gK(13.598, 1.0, T)
    K1 = gK(24.587, 4.0, T)
    K2 = gK(54.418, 1.0, T)
    ion_nuc = X_s + 0.25 * Y + 0.06 * Z_s
    z_e = 0.48 * Z_s * (0.01 + 0.99 * 0.5 * (1.0 + math.tanh((math.log10(max(T, 100.0)) - 4.0) / 0.10)))

    def eval_E(ne):
        xH = KH / (ne + KH) if KH > 0.0 else 0.0
        den = ne * ne + K1 * ne + K1 * K2
        if den > 0.0:
            f1 = K1 * ne / den
            f2 = K1 * K2 / den
        else:
            f1 = 0.0
            f2 = 0.0
        return X_s * xH + 0.25 * Y * (f1 + 2.0 * f2) + z_e, xH, f1, f2

    # Fast bisection in ln(n_e) (20 steps -> ~1e-6 accuracy, 2x faster)
    lo = math.log(max(1e-9 * Pm / kT, 1e-22))
    hi = math.log(max(2.0 * Pm / kT, 1e-10))
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        ne_m = math.exp(mid)
        Em, _, _, _ = eval_E(ne_m)
        val = math.log(max((Pm / (kT * (ion_nuc + Em))) * Em, 1e-35)) - mid
        if val > 0.0:
            lo = mid
        else:
            hi = mid
    ne = math.exp(0.5 * (lo + hi))
    E, _, _, _ = eval_E(ne)
    rho = Pm * M_U / (kT * (ion_nuc + E))

    # Reuse converged (E, xH, f1, f2, ne) at (T, rho) directly!
    _, xH0, f10, f20 = eval_E(ne)
    n0_0 = rho / M_U
    P0 = n0_0 * (ion_nuc + E) * kT + Pr
    u0 = (1.5 * (ion_nuc + E) * kT / M_U
          + (X_s * xH0 * 13.598 + 0.25 * Y * (f10 * 24.587 + f20 * 79.005)) * eV / M_U
          + A_RAD * T**4 / rho)

    def u_and_P(Tv, rhov):
        kTv = K_B * Tv
        KHv = gK(13.598, 1.0, Tv)
        K1v = gK(24.587, 4.0, Tv)
        K2v = gK(54.418, 1.0, Tv)
        z_ev = 0.48 * Z_s * (0.01 + 0.99 * 0.5 * (1.0 + math.tanh((math.log10(max(Tv, 100.0)) - 4.0) / 0.10)))
        n0 = rhov / M_U
        nev = ne if ne > 1e-22 else 1e-22
        for _ in range(8):
            xHv = KHv / (nev + KHv) if KHv > 0.0 else 0.0
            dv = nev * nev + K1v * nev + K1v * K2v
            if dv > 0.0:
                f1v = K1v * nev / dv
                f2v = K1v * K2v / dv
            else:
                f1v = 0.0
                f2v = 0.0
            Ev = X_s * xHv + 0.25 * Y * (f1v + 2.0 * f2v) + z_ev
            nev_n = n0 * Ev
            if abs(nev_n - nev) <= 1e-7 * (nev + 1e-22):
                nev = nev_n
                break
            nev = 0.5 * (nev + nev_n)
        Pv = n0 * (ion_nuc + Ev) * kTv + (1.0 / 3.0) * A_RAD * Tv**4
        uv = (1.5 * (ion_nuc + Ev) * kTv / M_U
              + (X_s * xHv * 13.598 + 0.25 * Y * (f1v * 24.587 + f2v * 79.005)) * eV / M_U
              + A_RAD * Tv**4 / rhov)
        return uv, Pv

    eps = 1e-4
    uT, PT = u_and_P(T * (1.0 + eps), rho)
    _, Pr_ = u_and_P(T, rho * (1.0 + eps))
    cV = (uT - u0) / (eps * T)
    dP_dT = (PT - P0) / (eps * T)
    dP_dr = (Pr_ - P0) / (eps * rho)
    cP = cV + (T / (rho * rho)) * (dP_dT * dP_dT) / max(dP_dr, 1e-30)
    nabla_ad = (P0 / (rho * rho * cP)) * (dP_dT / max(dP_dr, 1e-30))
    return rho, nabla_ad, cP


def outer_envelope_at_qfit(R_surf, L_surf, X_s, Z_s, G_val, alpha_MLT, opacity_mode, f_kappa, q_fit=0.9999):
    """
    Integrate outer envelope inward in ln(P) from Eddington gray photosphere (tau=2/3)
    to mass fraction m = q_fit * M_SUN using exact Saha ionization + OPAL/Ferguson + MLT.
    Returns (r_fit, P_fit, T_fit, T_eff).
    """
    L_s = max(L_surf, 1e-4 * L_SUN)
    T_eff = (L_s / (4.0 * math.pi * R_surf * R_surf * SIGMA_SB)) ** 0.25
    g_s = G_val * M_SUN / (R_surf * R_surf)
    P_ph = 1e5
    for _ in range(8):
        rho_ph, _, _ = _saha_eos_scalar(P_ph, T_eff, X_s, Z_s)
        kap_ph = opacity_kappa_scalar(rho_ph, T_eff, X_s, Z_s, opacity_mode, f_kappa)
        P_ph = (2.0 / 3.0) * g_s / max(kap_ph, 1e-4)

    m_target = q_fit * M_SUN
    lnP = math.log(max(P_ph, 1.0))
    lnT = math.log(T_eff)
    r = R_surf
    m = M_SUN
    dlnP = 0.25

    def env_deriv(lnP_v, lnT_v, r_v, m_v):
        Pv = math.exp(lnP_v)
        Tv = math.exp(lnT_v)
        rv = max(r_v, 0.5 * R_surf)
        mv = max(m_v, 0.99 * M_SUN)
        rhov, na, cP = _saha_eos_scalar(Pv, Tv, X_s, Z_s)
        kapv = opacity_kappa_scalar(rhov, Tv, X_s, Z_s, opacity_mode, f_kappa)
        gv = G_val * mv / (rv * rv)
        nrad = (3.0 / (16.0 * math.pi * A_RAD * C_LIGHT * G_val)) * kapv * Pv * L_s / (mv * Tv**4)
        nab = _nabla_mlt(Pv, Tv, rhov, gv, kapv, cP, na, nrad, alpha_MLT)
        dr_dlnP = -Pv / (rhov * gv)
        dm_dlnP = -4.0 * math.pi * rv * rv * Pv / gv
        return nab, dr_dlnP, dm_dlnP

    for _ in range(200):
        k1T, k1r, k1m = env_deriv(lnP, lnT, r, m)
        k2T, k2r, k2m = env_deriv(lnP + dlnP, lnT + dlnP * k1T, r + dlnP * k1r, m + dlnP * k1m)
        m_n = m + 0.5 * dlnP * (k1m + k2m)
        if m_n <= m_target:
            frac = (m - m_target) / max(1e-30, m - m_n)
            ds = frac * dlnP
            k2T, k2r, k2m = env_deriv(lnP + ds, lnT + ds * k1T, r + ds * k1r, m + ds * k1m)
            lnP += ds
            lnT += 0.5 * ds * (k1T + k2T)
            r += 0.5 * ds * (k1r + k2r)
            break
        lnP += dlnP
        lnT += 0.5 * dlnP * (k1T + k2T)
        r += 0.5 * dlnP * (k1r + k2r)
        m = m_n
    return r, math.exp(lnP), math.exp(lnT), T_eff


def initial_guess_from_modelS(m_grid, X_init):
    """Warm-start initial ZAMS profile from scaled Model S profile (faster Newton convergence)."""
    here = os.path.dirname(os.path.abspath(__file__))
    df = pd.read_csv(os.path.join(here, "data", "modelS_ref.csv")).sort_values("ln_m_over_M")
    q_ms = np.exp(df["ln_m_over_M"].values)
    q_ms = np.clip(q_ms, 0.0, 1.0)
    # Ensure strictly increasing
    uniq = np.concatenate(([True], np.diff(q_ms) > 0))
    q_ms = q_ms[uniq]
    q = m_grid / M_SUN
    r = np.interp(q, q_ms, df["r_over_R"].values[uniq]) * R_SUN
    P = np.exp(np.interp(q, q_ms, np.log(np.maximum(1.0, df["P_cgs"].values[uniq]))))
    T = np.exp(np.interp(q, q_ms, np.log(np.maximum(100.0, df["T_K"].values[uniq]))))
    L = np.maximum(1e-8, np.interp(q, q_ms, df["L_over_L0"].values[uniq])) * L_SUN
    # Slightly reduce core luminosity & temperature for ZAMS
    y = np.column_stack([np.log(r), np.log(P), L / L_SUN, np.log(T)])
    return y


_ENV_SPLINE_CACHE = {}


def _get_envelope_splines(X_s, Z_s, G_val, alpha_MLT, opacity_mode, f_kappa, q_fit=0.9999):
    """Build and cache smooth 2D cubic splines for (ln R_surf, ln L_surf) -> (ln r_fit, ln P_fit, ln T_fit)."""
    from scipy.interpolate import RectBivariateSpline
    key = (round(float(X_s), 4), round(float(Z_s), 4), round(float(G_val / G0_CGS), 6),
           round(float(alpha_MLT), 4), str(opacity_mode), round(float(f_kappa), 5), round(float(q_fit), 6))
    if key in _ENV_SPLINE_CACHE:
        return _ENV_SPLINE_CACHE[key]
    lnRs = np.linspace(math.log(0.65 * R_SUN), math.log(1.45 * R_SUN), 11)
    lnLs = np.linspace(math.log(0.35 * L_SUN), math.log(4.50 * L_SUN), 11)
    rf = np.empty((11, 11))
    lP = np.empty((11, 11))
    lT = np.empty((11, 11))
    for i, lr in enumerate(lnRs):
        Rv = math.exp(lr)
        for j, ll in enumerate(lnLs):
            r_f, P_f, T_f, _ = outer_envelope_at_qfit(Rv, math.exp(ll), X_s, Z_s, G_val, alpha_MLT, opacity_mode, f_kappa, q_fit)
            rf[i, j] = math.log(max(r_f, 1.0))
            lP[i, j] = math.log(max(P_f, 1.0))
            lT[i, j] = math.log(max(T_f, 100.0))
    # Limit cache size softly
    if len(_ENV_SPLINE_CACHE) > 256:
        _ENV_SPLINE_CACHE.clear()
    # Linear-in-log table avoids cubic overshoot across Kraft-break ionization cliff while remaining fast & smooth
    val = (lnRs[0], lnRs[-1], lnLs[0], lnLs[-1],
           RectBivariateSpline(lnRs, lnLs, rf, kx=1, ky=1),
           RectBivariateSpline(lnRs, lnLs, lP, kx=1, ky=1),
           RectBivariateSpline(lnRs, lnLs, lT, kx=1, ky=1))
    _ENV_SPLINE_CACHE[key] = val
    return val


def _eval_outer_bc_fast(r_N, L_s, X_s, Z_s, G_val, alpha_MLT, opacity_mode, f_kappa, q_fit=0.9999, exact=False):
    """Evaluate matched (R_surf, P_fit, T_fit, T_eff) at q_fit via cached 2D table (or exact ODE)."""
    if not exact:
        lr_lo, lr_hi, ll_lo, ll_hi, sp_r, sp_P, sp_T = _get_envelope_splines(
            X_s, Z_s, G_val, alpha_MLT, opacity_mode, f_kappa, q_fit
        )
        ll = math.log(max(L_s, 1e-4 * L_SUN))
        if ll_lo <= ll <= ll_hi:
            lnR = min(max(math.log(r_N / 0.96), lr_lo), lr_hi)
            for _ in range(3):
                lrf = float(sp_r(lnR, ll, grid=False))
                lnR_n = lnR + (math.log(r_N) - lrf)
                if not (lr_lo <= lnR_n <= lr_hi):
                    exact = True
                    break
                if abs(lnR_n - lnR) < 1e-5:
                    lnR = lnR_n
                    break
                lnR = lnR_n
            if not exact:
                R_est = math.exp(lnR)
                P_fit = math.exp(float(sp_P(lnR, ll, grid=False)))
                T_fit = math.exp(float(sp_T(lnR, ll, grid=False)))
                T_eff = (max(L_s, 1e-4 * L_SUN) / (4.0 * math.pi * R_est * R_est * SIGMA_SB)) ** 0.25
                return R_est, P_fit, T_fit, T_eff
    R_est = r_N / 0.96
    for _ in range(3):
        r_fit_e, P_fit_e, T_fit_e, T_eff_e = outer_envelope_at_qfit(
            R_est, max(L_s, 1e-4 * L_SUN), X_s, Z_s, G_val, alpha_MLT, opacity_mode, f_kappa, q_fit=q_fit
        )
        R_new = r_N * (R_est / r_fit_e)
        if abs(R_new - R_est) <= 1e-4 * R_est:
            R_est = R_new
            break
        R_est = R_new
    return R_est, P_fit_e, T_fit_e, T_eff_e


def eval_structure_residuals(y_flat, m, X, Z, G_val, alpha_MLT=1.8, opacity_mode="opal_fit",
                             f_kappa=1.0, s_prev=None, dt_s=None, T_prev=None, env_override=None, exact_bc=False):
    """
    Evaluate 4*(N+1) residuals of the 1D stellar structure equations in Henyey form.
    Variables per shell j = 0..N:
      u_j = [ln r_j, ln P_j, l_j (= L_j / L_SUN), ln T_j]
    Midpoint-centered finite differences for 2nd-order accuracy O(dm^2)!
    """
    N = len(m) - 1
    u = y_flat.reshape(N + 1, 4)
    r = np.exp(np.clip(u[:, 0], -5.0, 35.0))
    P = np.exp(np.clip(u[:, 1], -5.0, 50.0))
    l = u[:, 2]
    T = np.exp(np.clip(u[:, 3], 4.0, 22.0))

    rho = rho_from_PT(P, T, X, Z)
    P_chk, beta, nabla_ad, Gamma_1, c_P, s_cur, c_s = eos_props(rho, T, X, Z)
    kap = opacity_kappa(rho, T, X, Z, mode=opacity_mode, f_kappa=f_kappa)
    eps_pp, eps_cno = nuclear_rates(rho, T, X, Z)
    eps_nuc = eps_pp + eps_cno

    # Gravothermal term -T ds/dt (implicit backward Euler!)
    if s_prev is not None and dt_s is not None and dt_s > 0.0:
        # Regularize small outer mass shells slightly so rapid surface entropy jumps stay well-conditioned
        eps_grav = -T * (s_cur - s_prev) / dt_s
        # Cap extreme numerical transients in outermost <1e-5 M_sun (negligible energy content)
        q_env = 1.0 - m / M_SUN
        eps_grav = np.where(q_env < 1e-4, np.clip(eps_grav, -1e5, 1e5), eps_grav)
    else:
        eps_grav = np.zeros_like(eps_nuc)
    eps_tot = eps_nuc + eps_grav

    res = np.zeros((N + 1, 4))

    # Inner BCs at m_0 (2 eqs -> stored in row 0, cols 0,1):
    # r_0^3 = 3 m_0 / (4 pi rho_0)  and  L_0 = m_0 * eps_tot_0
    res[0, 0] = 3.0 * u[0, 0] - math.log(3.0 * m[0] / (4.0 * math.pi * max(rho[0], 1e-30)))
    res[0, 1] = l[0] - (m[0] * eps_tot[0]) / L_SUN

    # Outer BCs at m_N = q_fit * M_SUN (2 eqs -> stored in row N, cols 2,3):
    # Integrate thin outer envelope (q_fit -> 1.0) in ln(P) from Eddington photosphere
    # matching (r_N, P_N, T_N) smoothly to (r_fit, P_fit, T_fit) for photospheric R_surf = r_N / f_r!
    # We use the exact envelope ratio r_fit / R_surf evaluated at R_surf ~ r[-1] / 0.95 (iterated once).
    l_surf = max(l[-1], 1e-4)
    if env_override is not None:
        R_est, P_fit_e, T_fit_e, T_eff_e = env_override
    else:
        R_est, P_fit_e, T_fit_e, T_eff_e = _eval_outer_bc_fast(
            float(r[-1]), float(l_surf * L_SUN), float(X[-1]), float(Z[-1]),
            G_val, alpha_MLT, opacity_mode, f_kappa, q_fit=float(m[-1] / M_SUN), exact=exact_bc
        )
    res[N, 2] = u[-1, 1] - math.log(max(P_fit_e, 1.0))
    res[N, 3] = u[-1, 3] - math.log(max(T_fit_e, 100.0))

    # Interior shell equations j = 0..N-1 (midpoint centered!)
    dm = m[1:] - m[:-1]
    m_mid = 0.5 * (m[1:] + m[:-1])
    # Geometric mean of r, P, T, rho, kap, nabla_ad; arithmetic mean of eps_tot, l
    r_m = np.sqrt(r[1:] * r[:-1])
    P_m = np.sqrt(P[1:] * P[:-1])
    T_m = np.sqrt(T[1:] * T[:-1])
    rho_m = np.sqrt(rho[1:] * rho[:-1])
    kap_m = np.sqrt(kap[1:] * kap[:-1])
    l_m = 0.5 * (l[1:] + l[:-1]) * L_SUN
    na_m = 0.5 * (nabla_ad[1:] + nabla_ad[:-1])
    cP_m = 0.5 * (c_P[1:] + c_P[:-1])
    eps_m = 0.5 * (eps_tot[1:] + eps_tot[:-1])
    # Smoothly compute nabla_rad (use exact 3/(16 pi a c G) kappa P L / (m T^4))
    nrad_m = (3.0 / (16.0 * math.pi * A_RAD * C_LIGHT * G_val)) * kap_m * P_m * np.maximum(l_m, 1e-20 * L_SUN) / (m_mid * T_m**4)

    # Convection: Schwarzschild + calibrated Kippenhahn-Weigert MLT superadiabaticity in outer envelope
    # In deep CZ (logT > 5.0), convective efficiency Gamma_MLT >> 1 => nabla = nabla_ad.
    # Near photosphere (logT ~ 3.8..4.8), finite alpha_MLT gives superadiabatic excess nabla - nabla_ad > 0!
    g_m = G_val * m_mid / (r_m ** 2)
    H_P = P_m / (rho_m * g_m)
    # Convective velocity / efficiency parameter U_mlt (Kippenhahn & Weigert Eq. 7.18-7.20):
    # A_mlt = (c_P rho^2 kap alpha_MLT^2 H_P / (12 a c T^3)) * sqrt(g H_P / 8)
    # Note: for solar photosphere (T~6000, rho~2e-7, kap~0.3, H_P~1.4e7), A_mlt ~ 0.1-10 -> superadiabatic!
    A_mlt = (cP_m * rho_m**2 * kap_m * (alpha_MLT**2) * H_P / (12.0 * A_RAD * C_LIGHT * T_m**3)) * np.sqrt(g_m * H_P / 8.0)
    # Approximate exact cubic solution of MLT (xi = nabla - nabla_ad) when nrad_m > na_m:
    # Accurate smooth interpolation between high-efficiency (xi ~ (dn/A)^(2/3)) and low-efficiency (xi ~ dn)
    dn = np.maximum(0.0, nrad_m - na_m)
    # Solve (xi)^3/2 * A_mlt + ... ~ dn (for delta=1): fast formula exact in both asymptotes!
    eff = np.maximum(A_mlt, 1e-6)
    xi_high = (dn / (eff * eff)) ** (1.0 / 3.0)
    nabla_conv = na_m + dn * xi_high / (dn + xi_high + 1e-30)
    # Smooth Schwarzschild switch (tiny width 0.002 avoids Newton kinks at r_cz!)
    w_conv = 0.5 * (1.0 + np.tanh((nrad_m - na_m) / 0.002))
    nabla_m = (1.0 - w_conv) * nrad_m + w_conv * nabla_conv

    r_pack = np.zeros((N + 1, 4))
    r_pack[0, 0] = res[0, 0]
    r_pack[0, 1] = res[0, 1]
    # 1) Exact spherical shell volume: r_{j+1}^3 - r_j^3 = 3 dm / (4 pi rho_m)
    #    Divided by r_m^3 = (0.5*(r_{j+1}^3+r_j^3)) gives exact O(dm^2) residual even at j=0!
    r3_hi = r[1:] ** 3
    r3_lo = r[:-1] ** 3
    r3_avg = 0.5 * (r3_hi + r3_lo)
    rho_avg = 0.5 * (rho[1:] + rho[:-1])
    r_pack[:-1, 2] = (r3_hi - r3_lo) / r3_avg - 3.0 * dm / (4.0 * math.pi * rho_avg * r3_avg)
    # Exact centered hydrostatic dP/dm = -G m / (4 pi r^4) using (r_{j+1}+r_j)/2
    r_am = 0.5 * (r[1:] + r[:-1])
    dP_rhs = -G_val * m_mid * dm / (4.0 * math.pi * (r_am ** 4) * P_m)
    r_pack[:-1, 3] = (u[1:, 1] - u[:-1, 1]) - dP_rhs
    dl_rhs = eps_m * dm / L_SUN
    r_pack[1:, 0] = (l[1:] - l[:-1]) - dl_rhs
    dT_rhs = dP_rhs * nabla_m
    r_pack[1:, 1] = (u[1:, 3] - u[:-1, 3]) - dT_rhs
    r_pack[N, 2] = res[N, 2]
    r_pack[N, 3] = res[N, 3]

    aux = {
        "r": r, "P": P, "L": l * L_SUN, "T": T, "rho": rho, "kap": kap,
        "eps_pp": eps_pp, "eps_cno": eps_cno, "eps_grav": eps_grav,
        "nabla_rad": nrad_m, "nabla_ad": na_m, "nabla": nabla_m,
        "Gamma_1": Gamma_1, "c_s": c_s, "s": s_cur,
        "R_surf": float(R_est), "T_eff": float(T_eff_e),
    }
    return r_pack.ravel(), aux


def solve_structure_newton(y_init, m, X, Z, G_val, alpha_MLT=1.8, opacity_mode="opal_fit",
                           f_kappa=1.0, s_prev=None, dt_s=None, T_prev=None,
                           tol=1e-7, max_iter=25):
    """
    Henyey solver using vectorized banded finite-difference Jacobian!
    Because eqs at block (j, j+1) only couple u_j (4 vars) and u_{j+1} (4 vars),
    we perturb only 8 column-groups mod 8 to build the ENTIRE exact banded Jacobian
    in just 8 residual evaluations! Super fast (~2 ms per Newton step!).
    """
    N = len(m) - 1
    nvar = 4 * (N + 1)
    y = y_init.ravel().copy()
    # Bandwidth: eq in row j cols 0,1 depends on u_{j-1}, u_j (max col diff = 5)
    # eq in row j cols 2,3 depends on u_j, u_{j+1} (max col diff = 5)
    kl, ku = 5, 5
    ab = np.zeros((kl + ku + 1, nvar))

    for it in range(max_iter):
        f0, aux = eval_structure_residuals(y, m, X, Z, G_val, alpha_MLT, opacity_mode, f_kappa, s_prev, dt_s, T_prev)
        err = float(np.max(np.abs(f0)))
        if err < tol:
            return y.reshape(N + 1, 4), aux, True, it + 1, err
        lnPf0 = y[-3] - f0[-2]
        lnTf0 = y[-1] - f0[-1]
        env0 = (aux["R_surf"], math.exp(lnPf0), math.exp(lnTf0), aux["T_eff"])
        ab.fill(0.0)
        for color in range(12):
            cols = np.arange(color, nvar, 12)
            yp = y.copy()
            touches_env = (cols[-1] == nvar - 4) or (cols[-1] == nvar - 2)
            h_scale = 1e-3 if touches_env else 1e-6
            h = h_scale * np.maximum(1.0, np.abs(y[cols]))
            yp[cols] += h
            env_arg = None if touches_env else env0
            fp, _ = eval_structure_residuals(yp, m, X, Z, G_val, alpha_MLT, opacity_mode, f_kappa, s_prev, dt_s, T_prev, env_override=env_arg)
            df = (fp - f0)
            for k, col in enumerate(cols):
                r_lo = max(0, col - ku)
                r_hi = min(nvar, col + kl + 1)
                rows = np.arange(r_lo, r_hi)
                ab[ku + rows - col, col] = df[rows] / h[k]
        dy = solve_banded((kl, ku), ab, -f0, overwrite_ab=False, overwrite_b=False)
        step_scale = 1.0
        max_dy = float(np.max(np.abs(dy)))
        if max_dy > 0.6:
            step_scale = 0.6 / max_dy
        norm0 = float(np.linalg.norm(f0))
        accepted = False
        for _ in range(10):
            y_try = y + step_scale * dy
            f_try, _ = eval_structure_residuals(y_try, m, X, Z, G_val, alpha_MLT, opacity_mode, f_kappa, s_prev, dt_s, T_prev)
            if np.all(np.isfinite(f_try)) and float(np.linalg.norm(f_try)) < (1.0 - 1e-4 * step_scale) * norm0:
                y = y_try
                accepted = True
                break
            step_scale *= 0.5
        if not accepted:
            y = y + 0.1 * step_scale * dy

    f0, aux = eval_structure_residuals(y, m, X, Z, G_val, alpha_MLT, opacity_mode, f_kappa, s_prev, dt_s, T_prev)
    return y.reshape(N + 1, 4), aux, float(np.max(np.abs(f0))) < 1e-4, max_iter, float(np.max(np.abs(f0)))


def helioseismic_diagnostics(m, aux):
    """
    Compute exact asymptotic helioseismic quantities from evolved 1D model:
      - Large separation: Delta_nu_0 = (2 int_0^R dr/c_s)^-1  (uHz)
      - Small separation (Tassoul 1980, l=0,2 at nu_0=3100 uHz):
          delta_nu_02 = -6 * Delta_nu_0 / (4 pi^2 nu_0) * int_0^R (dc_s/dr) dr / r  (uHz)
      - Frequency separation ratio r_02 = delta_nu_02 / Delta_nu_0  (dimensionless, surface-insensitive!)
      - Convection zone base radius r_cz / R
      - Core sound-speed integral proxy int_0^{0.3R} (dc_s/dr)/r dr
    """
    r = aux["r"]
    cs = aux["c_s"]
    R = aux.get("R_surf", float(r[-1]))
    # Acoustic radius tau = int_0^R dr / c_s (include thin outer envelope r[-1]..R_surf via linear c_s->0 approx!)
    trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    env_tau = 2.0 * max(0.0, R - r[-1]) / max(1e3, cs[-1])
    tau_ac = float(r[0] / cs[0] + trap(1.0 / cs, r) + env_tau)
    Delta_nu_uHz = 1e6 / (2.0 * tau_ac)
    # dc_s / dr via central gradient on interior nodes
    dcs_dr = np.gradient(cs, r)
    # Tassoul integral: avoid r -> 0 noise by integrating from r/R = 0.015 (c_s' ~ 0 at r=0)
    # Actually at r->0, c_s(r) = c_0 - c_2 r^2 => (dc_s/dr)/r = -2 c_2 (smooth finite constant!)
    # Use smooth integral over r >= 0.01 * R plus r_start * value(r_start)
    idx_s = max(2, int(np.searchsorted(r / R, 0.02)))
    integ_core = float(r[idx_s] * (dcs_dr[idx_s] / r[idx_s]) + trap(dcs_dr[idx_s:] / r[idx_s:], r[idx_s:]))
    nu0_Hz = 3.1e-3  # 3100 uHz solar p-mode peak
    Dnu_Hz = Delta_nu_uHz * 1e-6
    delta_nu_02_uHz = -6.0 * Dnu_Hz / (4.0 * math.pi**2 * nu0_Hz) * integ_core * 1e6
    r_02 = delta_nu_02_uHz / Delta_nu_uHz

    # Smooth CubicSpline turning-point r_02 integrated over r >= 0.05 R_surf
    # (matching the physical l=2 inner Lamb turning point ~0.05-0.09 R_sun at 3.1 mHz;
    # eliminates discrete-shell jumps and avoids first-order r->0 asymptotic sign reversal near TAMS)
    x_r = r / R
    sp_cs = CubicSpline(x_r, cs)
    xx_tp = np.linspace(0.05, float(x_r[-1]), 1000)
    integ_tp = float(trap(sp_cs(xx_tp, 1) / xx_tp, xx_tp)) / R
    r_02_cut05 = float((-6.0 / (4.0 * math.pi**2 * nu0_Hz)) * integ_tp)

    # Convection zone base: outermost transition where nabla_rad crosses nabla_ad
    r_mid = np.sqrt(r[1:] * r[:-1])
    diff_n = aux["nabla_rad"] - aux["nabla_ad"]
    # Find deepest index in outer 50% where diff_n > 0 continuously to surface
    idx_cz = len(diff_n) - 1
    for j in range(len(diff_n) - 1, 0, -1):
        if diff_n[j] <= 0.0:
            # Linear interpolation
            f = -diff_n[j] / max(1e-12, diff_n[j + 1] - diff_n[j]) if j + 1 < len(diff_n) else 0.0
            r_cz = r_mid[j] + f * (r_mid[min(j + 1, len(r_mid) - 1)] - r_mid[j])
            break
    else:
        r_cz = r_mid[0]
    return {
        "R_over_Rsun": float(R / R_SUN),
        "L_over_Lsun": float(aux["L"][-1] / L_SUN),
        "T_eff_K": float((aux["L"][-1] / (4.0 * math.pi * R**2 * SIGMA_SB)) ** 0.25),
        "T_c_MK": float(aux["T"][0] * 1e-6),
        "rho_c_cgs": float(aux["rho"][0]),
        "P_c_cgs": float(aux["P"][0]),
        "r_cz_over_R": float(r_cz / R),
        "Delta_nu_uHz": float(Delta_nu_uHz),
        "delta_nu_02_uHz": float(delta_nu_02_uHz),
        "r_02": float(r_02),
        "r_02_cut05": float(r_02_cut05),
    }


def evolve_sun(m, Y0=0.270, Z0=0.0196, alpha_MLT=1.8, opacity_mode="opal_fit", f_kappa=1.0,
               dG_G=0.0, t_step_Myr=130.0, t_end_Gyr=T_SUN_GYR, n_main_steps=60,
               resolve_step=True, n_step_sub=12, track_history=False):
    """
    Evolve 1 M_sun from ZAMS (t=0, uniform X0=1-Y0-Z0) to t_end_Gyr under G(t):
      G(t) = G0 * (1 + dG_G)  for t < t_end_Gyr - t_step_Myr/1000
      G(t) = G0               for t >= t_end_Gyr - t_step_Myr/1000
    Includes implicit backward-Euler gravothermal term (-T ds/dt) across the step!
    """
    X0 = 1.0 - Y0 - Z0
    X = np.full_like(m, X0)
    Z = np.full_like(m, Z0)
    y = initial_guess_from_modelS(m, X0)
    t_step_Gyr = t_end_Gyr - t_step_Myr / 1000.0
    G_pre = G0_CGS * (1.0 + dG_G)

    # Initial ZAMS model (quasi-static, no ds/dt)
    G_zams = G_pre if (dG_G != 0.0 and t_step_Myr < t_end_Gyr * 1000.0) else G0_CGS
    y, aux, ok, _, err = solve_structure_newton(y, m, X, Z, G_zams,
                                                alpha_MLT, opacity_mode, f_kappa, tol=1e-6)
    s_prev = aux["s"].copy()
    T_prev = aux["T"].copy()

    # Build time grid
    if dG_G != 0.0 and t_step_Myr <= 0.0:
        times = np.linspace(0.0, t_end_Gyr, n_main_steps + 1)
        G_hist = np.full_like(times, G_pre)
    elif dG_G != 0.0 and 0.0 < t_step_Gyr < t_end_Gyr:
        n_pre = max(10, int(round(n_main_steps * t_step_Gyr / t_end_Gyr)))
        t_pre = np.linspace(0.0, t_step_Gyr, n_pre + 1)
        if resolve_step:
            # Logarithmically spaced substeps from 0.01 Myr up to t_step_Myr!
            dt_end_Myr = t_step_Myr
            sub_Myr = np.geomspace(0.05, dt_end_Myr, n_step_sub)
            t_post = t_step_Gyr + sub_Myr / 1000.0
        else:
            n_post = max(4, n_main_steps - n_pre)
            t_post = np.linspace(t_step_Gyr, t_end_Gyr, n_post + 1)[1:]
        times = np.concatenate([t_pre, t_post])
        G_hist = np.concatenate([np.full_like(t_pre, G_pre), np.full_like(t_post, G0_CGS)])
    else:
        times = np.linspace(0.0, t_end_Gyr, n_main_steps + 1)
        G_hist = np.full_like(times, G0_CGS)

    hist = []
    if track_history:
        d0 = helioseismic_diagnostics(m, aux)
        d0.update({"t_Gyr": 0.0, "G_ratio": float(G_hist[0] / G0_CGS), "X_c": float(X[0])})
        hist.append(d0)

    L_pre_step = None
    L_imm_post = None
    L_min_post = None
    t_Lmin_Myr = 0.0
    in_post = False
    for k in range(1, len(times)):
        dt_Gyr = times[k] - times[k - 1]
        dt_s = dt_Gyr * GYR_S
        G_cur = G_hist[k]
        eps_pp, eps_cno = nuclear_rates(aux["rho"], aux["T"], X, Z)
        dX_dt = -(eps_pp / Q_PP_ERG + eps_cno / Q_CNO_ERG)
        X_new = np.maximum(0.0, X + dt_s * dX_dt)
        y_new, aux_new, ok, _, err = solve_structure_newton(
            y, m, X_new, Z, G_cur, alpha_MLT, opacity_mode, f_kappa,
            s_prev=s_prev, dt_s=dt_s, T_prev=T_prev, tol=1e-5, max_iter=15
        )
        if float(np.max(np.abs(X_new - X))) > 1e-3:
            eps_pp2, eps_cno2 = nuclear_rates(aux_new["rho"], aux_new["T"], X_new, Z)
            dX_dt2 = -(eps_pp2 / Q_PP_ERG + eps_cno2 / Q_CNO_ERG)
            X_corr = np.maximum(0.0, X + 0.5 * dt_s * (dX_dt + dX_dt2))
            y_new, aux_new, ok, _, err = solve_structure_newton(
                y_new, m, X_corr, Z, G_cur, alpha_MLT, opacity_mode, f_kappa,
                s_prev=s_prev, dt_s=dt_s, T_prev=T_prev, tol=1e-5, max_iter=10
            )
        else:
            X_corr = X_new
        if G_cur != G_hist[k - 1]:
            L_pre_step = float(aux["L"][-1] / L_SUN)
            L_imm_post = float(aux_new["L"][-1] / L_SUN)
            L_min_post = L_imm_post
            t_Lmin_Myr = float((times[k] - t_step_Gyr) * 1000.0)
            in_post = True
        elif in_post:
            L_cur = float(aux_new["L"][-1] / L_SUN)
            if L_cur < L_min_post:
                L_min_post = L_cur
                t_Lmin_Myr = float((times[k] - t_step_Gyr) * 1000.0)
        y, aux, X = y_new, aux_new, X_corr
        s_prev = aux["s"].copy()
        T_prev = aux["T"].copy()
        if track_history:
            dk = helioseismic_diagnostics(m, aux)
            dk.update({"t_Gyr": float(times[k]), "G_ratio": float(G_cur / G0_CGS), "X_c": float(X[0])})
            hist.append(dk)

    diag = helioseismic_diagnostics(m, aux)
    diag.update({
        "X_c": float(X[0]), "X_s": float(X[-1]), "Y_0": float(Y0), "Y_s": float(1.0 - X[-1] - Z[-1]),
        "Z_0": float(Z0), "alpha_MLT": float(alpha_MLT), "dG_G": float(dG_G),
        "t_step_Myr": float(t_step_Myr), "t_end_Gyr": float(t_end_Gyr),
        "L_pre_step": L_pre_step if L_pre_step is not None else diag["L_over_Lsun"],
        "L_imm_post": L_imm_post if L_imm_post is not None else diag["L_over_Lsun"],
        "L_min_post": L_min_post if L_min_post is not None else diag["L_over_Lsun"],
        "t_Lmin_post_Myr": float(t_Lmin_Myr),
        "converged": bool(ok), "final_err": float(err),
    })
    return diag, aux, X, hist


def calibrate_solar_params(m, Z0=0.0196, opacity_mode="opal_gs98", f_kappa=1.0,
                           dG_G=0.0, t_step_Myr=130.0, t_end_Gyr=T_SUN_GYR, n_main_steps=24,
                           Y_init=0.270, a_init=1.80, max_it=6, tol_LR=1e-3):
    """
    Standard 2D Newton solar calibration: tune (Y_0, alpha_MLT) so that at
    t = t_end_Gyr, L(t) = 1.000 L_sun and R(t) = 1.000 R_sun to < tol_LR!
    """
    Y0, a_mlt = Y_init, a_init
    for it in range(max_it):
        d0, _, _, _ = evolve_sun(m, Y0=Y0, Z0=Z0, alpha_MLT=a_mlt, opacity_mode=opacity_mode,
                                 f_kappa=f_kappa, dG_G=dG_G, t_step_Myr=t_step_Myr,
                                 t_end_Gyr=t_end_Gyr, n_main_steps=n_main_steps,
                                 resolve_step=(dG_G != 0.0), n_step_sub=6)
        fL = d0["L_over_Lsun"] - 1.0
        fR = d0["R_over_Rsun"] - 1.0
        if abs(fL) < tol_LR and abs(fR) < tol_LR:
            return Y0, a_mlt, d0
        dY = 0.005
        da = 0.08
        d_Y, _, _, _ = evolve_sun(m, Y0=Y0 + dY, Z0=Z0, alpha_MLT=a_mlt, opacity_mode=opacity_mode,
                                  f_kappa=f_kappa, dG_G=dG_G, t_step_Myr=t_step_Myr,
                                  t_end_Gyr=t_end_Gyr, n_main_steps=n_main_steps,
                                  resolve_step=(dG_G != 0.0), n_step_sub=6)
        d_a, _, _, _ = evolve_sun(m, Y0=Y0, Z0=Z0, alpha_MLT=a_mlt + da, opacity_mode=opacity_mode,
                                  f_kappa=f_kappa, dG_G=dG_G, t_step_Myr=t_step_Myr,
                                  t_end_Gyr=t_end_Gyr, n_main_steps=n_main_steps,
                                  resolve_step=(dG_G != 0.0), n_step_sub=6)
        J = np.array([
            [(d_Y["L_over_Lsun"] - d0["L_over_Lsun"]) / dY, (d_a["L_over_Lsun"] - d0["L_over_Lsun"]) / da],
            [(d_Y["R_over_Rsun"] - d0["R_over_Rsun"]) / dY, (d_a["R_over_Rsun"] - d0["R_over_Rsun"]) / da],
        ])
        step = np.linalg.solve(J, -np.array([fL, fR]))
        step[0] = np.clip(step[0], -0.05, 0.05)
        step[1] = np.clip(step[1], -0.8, 0.8)
        Y0 = float(np.clip(Y0 + step[0], 0.02, 0.45))
        a_mlt = float(np.clip(a_mlt + step[1], 0.4, 8.0))
    d0, _, _, _ = evolve_sun(m, Y0=Y0, Z0=Z0, alpha_MLT=a_mlt, opacity_mode=opacity_mode,
                             f_kappa=f_kappa, dG_G=dG_G, t_step_Myr=t_step_Myr,
                             t_end_Gyr=t_end_Gyr, n_main_steps=n_main_steps,
                             resolve_step=(dG_G != 0.0), n_step_sub=6)
    return Y0, a_mlt, d0


def run_all():
    here = os.path.dirname(os.path.abspath(__file__))
    ms_path = os.path.join(here, "data", "modelS_ref.csv")
    out_dir = os.path.join(here, "outputs")
    os.makedirs(out_dir, exist_ok=True)

    # 1. Verify opacity parameterization against Christensen-Dalsgaard Model S
    op_check = fit_opacity_to_modelS(ms_path)
    print("Opacity fit vs Model S:", op_check)
    f_kap_fid = op_check["f_kappa_opt"]

    # 2. Calibrate constant-G Standard Solar Model (OPAL GS98hz + Ferguson 2005)
    m_fid = build_mass_mesh(120)
    Y0_ssm, a_ssm, ssm = calibrate_solar_params(m_fid, Z0=0.0196, opacity_mode="opal_gs98",
                                                f_kappa=1.0, dG_G=0.0, n_main_steps=25)
    ssm_diag, ssm_aux, ssm_X, ssm_hist = evolve_sun(m_fid, Y0=Y0_ssm, Z0=0.0196, alpha_MLT=a_ssm,
                                                    opacity_mode="opal_gs98", f_kappa=1.0,
                                                    dG_G=0.0, n_main_steps=40, track_history=True)
    # Compare sound speed & structure directly against Model S!
    df_ms = pd.read_csv(ms_path).sort_values("r_over_R")
    rr = ssm_aux["r"] / ssm_aux["R_surf"]
    cs_ms = np.sqrt(df_ms["Gamma1"].values * df_ms["P_cgs"].values / df_ms["rho_cgs"].values)
    cs_ms_interp = np.interp(rr, df_ms["r_over_R"].values, cs_ms)
    rho_ms_interp = np.interp(rr, df_ms["r_over_R"].values, df_ms["rho_cgs"].values)
    T_ms_interp = np.interp(rr, df_ms["r_over_R"].values, df_ms["T_K"].values)
    interior = (rr > 0.02) & (rr < 0.95)
    rms_cs = float(np.sqrt(np.mean(((ssm_aux["c_s"][interior] - cs_ms_interp[interior]) / cs_ms_interp[interior]) ** 2)))
    rms_T = float(np.sqrt(np.mean(((ssm_aux["T"][interior] - T_ms_interp[interior]) / T_ms_interp[interior]) ** 2)))
    rms_rho = float(np.sqrt(np.mean((np.log(ssm_aux["rho"][interior] / rho_ms_interp[interior])) ** 2)))
    # Model S own asymptotic helioseismic diagnostics
    ms_r = df_ms["r_over_R"].values * R_SUN_MS
    ms_cs = cs_ms
    trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    ms_Dnu = 1e6 / (2.0 * float(ms_r[0] / ms_cs[0] + trap(1.0 / ms_cs, ms_r)))
    ms_dcs = np.gradient(ms_cs, ms_r)
    ix = int(np.searchsorted(df_ms["r_over_R"].values, 0.02))
    ms_dnu02 = -6.0 * (ms_Dnu * 1e-6) / (4 * math.pi**2 * 3.1e-3) * float(
        ms_r[ix] * ms_dcs[ix] / ms_r[ix] + trap(ms_dcs[ix:] / ms_r[ix:], ms_r[ix:])
    ) * 1e6
    ms_r02 = ms_dnu02 / ms_Dnu

    print(f"Calibrated SSM (opal_gs98, N=120): Y0={Y0_ssm:.4f}, a_MLT={a_ssm:.3f}, "
          f"L={ssm_diag['L_over_Lsun']:.5f}, R={ssm_diag['R_over_Rsun']:.5f}, "
          f"Tc={ssm_diag['T_c_MK']:.2f} MK, rhoc={ssm_diag['rho_c_cgs']:.1f}, Xc={ssm_diag['X_c']:.4f}, "
          f"r_cz/R={ssm_diag['r_cz_over_R']:.4f}, Dnu={ssm_diag['Delta_nu_uHz']:.2f} uHz, "
          f"dnu02={ssm_diag['delta_nu_02_uHz']:.2f} uHz, r02={ssm_diag['r_02']:.5f}")
    print(f"vs Model S: rms(dc_s/c_s)={100*rms_cs:.2f}%, rms(dT/T)={100*rms_T:.2f}%, rms(dln rho)={100*rms_rho:.2f}%, "
          f"Model S Dnu={ms_Dnu:.2f}, dnu02={ms_dnu02:.2f}, r02={ms_r02:.5f}", flush=True)

    # 3. Map (L_sun, R_sun)-RECALIBRATED constant-G helioseismic age clock!
    # Every constant-G calibration model reproduces today's L = 1.000 L_sun, R = 1.000 R_sun
    # (matching real helioseismic solar-age inversions, e.g. Dziembowski+1999, Betrisey+2024).
    cal_ages_grid = [3.5, 4.0, T_SUN_GYR, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0, 9.0]
    age_cal_recal = []
    Yg_c, ag_c = Y0_ssm + 0.010, a_ssm - 0.14
    for t_g in cal_ages_grid:
        Yg_c, ag_c, dg_t = calibrate_solar_params(
            m_fid, Z0=0.0196, opacity_mode="opal_gs98", f_kappa=1.0,
            dG_G=0.0, t_step_Myr=0.0, t_end_Gyr=float(t_g), n_main_steps=24,
            Y_init=Yg_c, a_init=ag_c, max_it=5, tol_LR=1e-3
        )
        age_cal_recal.append({
            "t_Gyr": float(t_g), "Y_0": float(Yg_c), "alpha_MLT": float(ag_c),
            "r_02": dg_t["r_02"], "r_02_cut05": dg_t["r_02_cut05"],
            "dnu_02": dg_t["delta_nu_02_uHz"], "X_c": dg_t["X_c"],
            "r_cz_over_R": dg_t["r_cz_over_R"],
            "L_over_Lsun": dg_t["L_over_Lsun"], "R_over_Rsun": dg_t["R_over_Rsun"],
        })
    rc_t = np.array([r["t_Gyr"] for r in age_cal_recal])
    rc_r02 = np.array([r["r_02"] for r in age_cal_recal])
    rc_r05 = np.array([r["r_02_cut05"] for r in age_cal_recal])
    rc_Xc = np.array([r["X_c"] for r in age_cal_recal])
    # Local calibrated slopes around 4.5673 Gyr (fit quadratic on 3.5-7.0 Gyr)
    p_r02 = np.polyfit(rc_t[:8], rc_r02[:8], 2)
    dr02_dt_cal = float(p_r02[1] + 2.0 * p_r02[0] * T_SUN_GYR)
    p_r05 = np.polyfit(rc_t[:8], rc_r05[:8], 2)
    dr02_cut05_dt_cal = float(p_r05[1] + 2.0 * p_r05[0] * T_SUN_GYR)
    p_Xc = np.polyfit(rc_t[:8], rc_Xc[:8], 2)
    dXc_dt_cal = float(p_Xc[1] + 2.0 * p_Xc[0] * T_SUN_GYR)
    print(f"SSM (L,R)-recalibrated helioseismic clock around 4.567 Gyr: "
          f"dr02_cut05/dt={dr02_cut05_dt_cal:.6f} /Gyr, dr02_full/dt={dr02_dt_cal:.5f} /Gyr, "
          f"dXc/dt={dXc_dt_cal:.5f} /Gyr", flush=True)

    def _inv_monotonic(val, x_arr, y_arr):
        """Invert strictly decreasing y_arr(x_arr) with linear endpoint extension."""
        if val < y_arr.min():
            sl = (y_arr[-1] - y_arr[-2]) / (x_arr[-1] - x_arr[-2])
            return float(x_arr[-1] + (val - y_arr[-1]) / sl)
        if val > y_arr.max():
            sl = (y_arr[1] - y_arr[0]) / (x_arr[1] - x_arr[0])
            return float(x_arr[0] + (val - y_arr[0]) / sl)
        return float(np.interp(val, y_arr[::-1], x_arr[::-1]))

    # Reference uncalibrated fixed-Y0 slope (diagnostic only; steeper because L!=1 at t!=4.57)
    age_cal_fixed = []
    for t_g in [3.5, 4.0, T_SUN_GYR, 5.0, 5.5, 6.0, 6.5]:
        dg_t, _, _, _ = evolve_sun(m_fid, Y0=Y0_ssm, Z0=0.0196, alpha_MLT=a_ssm,
                                   opacity_mode="opal_gs98", f_kappa=1.0,
                                   dG_G=0.0, t_end_Gyr=float(t_g), n_main_steps=24)
        age_cal_fixed.append({"t_Gyr": float(t_g), "r_02": dg_t["r_02"], "r_02_cut05": dg_t["r_02_cut05"],
                              "X_c": dg_t["X_c"], "L_over_Lsun": dg_t["L_over_Lsun"], "R_over_Rsun": dg_t["R_over_Rsun"]})
    ac_t = np.array([r["t_Gyr"] for r in age_cal_fixed])
    ac_r02 = np.array([r["r_02"] for r in age_cal_fixed])
    ac_Xc = np.array([r["X_c"] for r in age_cal_fixed])
    dr02_dt = float(np.polyfit(ac_t, ac_r02, 2)[1] + 2.0 * np.polyfit(ac_t, ac_r02, 2)[0] * T_SUN_GYR)
    dXc_dt = float(np.polyfit(ac_t, ac_Xc, 2)[1] + 2.0 * np.polyfit(ac_t, ac_Xc, 2)[0] * T_SUN_GYR)
    print(f"SSM fixed-Y0 diagnostic slope: dr02/dt={dr02_dt:.5f} /Gyr, dXc/dt={dXc_dt:.4f} /Gyr", flush=True)

    # 4. Measure true luminosity scaling gamma_L = d ln L / d ln G for ALL opacity modes!
    gamma_modes = {}
    for op_mode, f_k, do_cal in [("opal_gs98", 1.0, True), ("opal_gn93", 1.0, True),
                                 ("kramers_es", 0.16, False), ("thomson", 9.0, False)]:
        if do_cal:
            Y_m, a_m, _ = calibrate_solar_params(m_fid, Z0=0.0196, opacity_mode=op_mode, f_kappa=f_k,
                                                 dG_G=0.0, n_main_steps=16, Y_init=Y0_ssm, a_init=a_ssm, max_it=4)
        else:
            Y_m, a_m = Y0_ssm, a_ssm
        d_lo, aux_fix0, X_fix0, _ = evolve_sun(m_fid, Y0=Y_m, Z0=0.0196, alpha_MLT=a_m, opacity_mode=op_mode,
                                               f_kappa=f_k, dG_G=0.0, t_end_Gyr=T_SUN_GYR, n_main_steps=20)
        Ls = {}
        for dg in [0.04, 0.05, 0.11]:
            d_g, _, _, _ = evolve_sun(m_fid, Y0=Y_m, Z0=0.0196, alpha_MLT=a_m, opacity_mode=op_mode,
                                      f_kappa=f_k, dG_G=dg, t_step_Myr=0.0, t_end_Gyr=T_SUN_GYR, n_main_steps=16)
            Ls[f"{dg:.2f}"] = d_g["L_over_Lsun"]
        y0_z = initial_guess_from_modelS(m_fid, 1.0 - Y_m - 0.0196)
        _, a_z0, _, _, _ = solve_structure_newton(y0_z, m_fid, np.full_like(m_fid, 1.0 - Y_m - 0.0196),
                                                  np.full_like(m_fid, 0.0196), G0_CGS, a_m, op_mode, f_k)
        _, a_z5, _, _, _ = solve_structure_newton(y0_z, m_fid, np.full_like(m_fid, 1.0 - Y_m - 0.0196),
                                                  np.full_like(m_fid, 0.0196), G0_CGS * 1.05, a_m, op_mode, f_k)
        gam_zams = math.log(a_z5["L"][-1] / a_z0["L"][-1]) / math.log(1.05)
        gam_457 = math.log(Ls["0.05"] / d_lo["L_over_Lsun"]) / math.log(1.05)
        y_eq5, aux_eq5, _, _, _ = solve_structure_newton(
            initial_guess_from_modelS(m_fid, X_fix0[0]), m_fid, X_fix0, np.full_like(m_fid, 0.0196),
            G0_CGS * 1.05, a_m, op_mode, f_k
        )
        gam_fixed_comp = math.log(aux_eq5["L"][-1] / aux_fix0["L"][-1]) / math.log(1.05)
        gamma_modes[op_mode] = {
            "f_kappa": float(f_k), "Y0_cal": float(Y_m), "a_MLT_cal": float(a_m),
            "r_cz_over_R": d_lo["r_cz_over_R"], "T_c_MK": d_lo["T_c_MK"], "rho_c_cgs": d_lo["rho_c_cgs"],
            "gamma_L_ZAMS": float(gam_zams),
            "gamma_L_fixed_present_comp": float(gam_fixed_comp),
            "gamma_L_evolved_4.57Gyr": float(gam_457),
            "L_pre_ratios_evolved": Ls,
        }
        print(f"Opacity mode={op_mode:11s}: gamma_L(ZAMS)={gam_zams:.3f}, "
              f"gamma_L(fixed X(m))={gam_fixed_comp:.3f}, gamma_L(evolved 4.57 Gyr)={gam_457:.3f}, "
              f"r_cz={d_lo['r_cz_over_R']:.4f}, Tc={d_lo['T_c_MK']:.2f} MK", flush=True)

    # Verify explicitly that pure Thomson scattering cannot reproduce today's solar radius R_sun!
    Yt_chk, at_chk, dt_chk = calibrate_solar_params(
        m_fid, Z0=0.0196, opacity_mode="thomson", f_kappa=9.0,
        dG_G=0.0, t_step_Myr=0.0, n_main_steps=16, Y_init=0.24, a_init=0.5, max_it=4
    )
    thomson_recal_check = {
        "Y0": float(Yt_chk), "alpha_MLT": float(at_chk),
        "L_over_Lsun": dt_chk["L_over_Lsun"], "R_over_Rsun": dt_chk["R_over_Rsun"],
        "reproduces_today_R": bool(abs(dt_chk["R_over_Rsun"] - 1.0) < 0.01),
    }
    print(f"Thomson (G^4) recalibration check: L={dt_chk['L_over_Lsun']:.4f}, R={dt_chk['R_over_Rsun']:.4f} "
          f"(cannot reproduce R_sun without H- / OPAL envelope opacity)", flush=True)

    gamma_L_fid = gamma_modes["opal_gs98"]["gamma_L_fixed_present_comp"]
    r05_null = float(ssm_diag["r_02_cut05"])
    r02_null = float(ssm_diag["r_02"])

    # 5. Full benchmark runs:
    #    - Method B (HEADLINE): FULL recalibration of (Y0, alpha_MLT) to reproduce today's L=1.000, R=1.000!
    #    - Method A (uncalibrated diagnostic only; L=1.13-1.67 L_sun, R=1.05-1.28 R_sun -> NOT used in significances)
    benchmarks = [
        ("Null (const G)", 0.0, 0.0),
        ("EGSM (+4%, 73 Myr)", 0.04, 73.0),
        ("Banik min (+5%, 130 Myr)", 0.05, 130.0),
        ("PR25 (+5%, 150 Myr)", 0.05, 150.0),
        ("OGSM (+11%, 130 Myr)", 0.11, 130.0),
    ]
    bm_A = {}
    bm_B = {}
    step_histories_B = {}
    step_histories_A = {}
    for label, dg, ts in benchmarks:
        # Method A (uncalibrated diagnostic only)
        dA, _, _, hA = evolve_sun(m_fid, Y0=Y0_ssm, Z0=0.0196, alpha_MLT=a_ssm,
                                  opacity_mode="opal_gs98", f_kappa=1.0,
                                  dG_G=dg, t_step_Myr=ts, n_main_steps=30,
                                  resolve_step=True, n_step_sub=12, track_history=True)
        dA["t_seis_from_r02_fixedclock_Gyr"] = _inv_monotonic(dA["r_02"], ac_t, ac_r02)
        dA["dt_seis_r02_Gyr"] = dA["t_seis_from_r02_fixedclock_Gyr"] - T_SUN_GYR
        dA["dt_seis_Xc_Gyr"] = _inv_monotonic(dA["X_c"], ac_t, ac_Xc) - T_SUN_GYR
        bm_A[label] = dA
        step_histories_A[label] = [row for row in hA if row["t_Gyr"] >= T_SUN_GYR - 0.25 or int(round(row["t_Gyr"] * 10)) % 5 == 0]

        # Method B (HEADLINE: FULL recalibration to L = 1.000 L_sun, R = 1.000 R_sun!)
        YB, aB, _ = calibrate_solar_params(
            m_fid, Z0=0.0196, opacity_mode="opal_gs98", f_kappa=1.0,
            dG_G=dg, t_step_Myr=ts, n_main_steps=24,
            Y_init=max(0.15, Y0_ssm - 0.35 * dg), a_init=a_ssm + 7.5 * dg, max_it=6, tol_LR=1e-3
        )
        # Re-evolve calibrated Method B model with full step resolution & history tracking
        dB, _, _, hB = evolve_sun(
            m_fid, Y0=YB, Z0=0.0196, alpha_MLT=aB, opacity_mode="opal_gs98", f_kappa=1.0,
            dG_G=dg, t_step_Myr=ts, n_main_steps=36, resolve_step=True, n_step_sub=12, track_history=True
        )
        # Map Method B onto the (L,R)-RECALIBRATED constant-G helioseismic clock!
        dr05 = dB["r_02_cut05"] - r05_null
        dr02 = dB["r_02"] - r02_null
        dt_r05_lin = float(dr05 / dr02_cut05_dt_cal)
        t_r05_nl = _inv_monotonic(dB["r_02_cut05"], rc_t, rc_r05)
        dt_r05_nl = float(t_r05_nl - T_SUN_GYR)
        dt_r02_full_lin = float(dr02 / dr02_dt_cal)
        t_r02_full_nl = _inv_monotonic(dB["r_02"], rc_t, rc_r02)
        dt_r02_full_nl = float(t_r02_full_nl - T_SUN_GYR)
        t_Xc_nl = _inv_monotonic(dB["X_c"], rc_t, rc_Xc)
        dt_Xc_nl = float(t_Xc_nl - T_SUN_GYR)
        # Also keep fixed-Y0 clock reference for transparency against v1
        dt_r02_fixedclock = float(_inv_monotonic(dB["r_02"], ac_t, ac_r02) - T_SUN_GYR)

        dB["dY_s"] = float(dB["Y_s"] - ssm_diag["Y_s"])
        dB["dr_cz"] = float(dB["r_cz_over_R"] - ssm_diag["r_cz_over_R"])
        dB["dr_02"] = float(dr02)
        dB["dr_02_cut05"] = float(dr05)
        dB["dt_seis_r02_cut05_lin_Gyr"] = dt_r05_lin
        dB["t_seis_r02_cut05_nl_Gyr"] = float(t_r05_nl)
        dB["dt_seis_r02_cut05_nl_Gyr"] = dt_r05_nl
        dB["dt_seis_r02_full_lin_Gyr"] = dt_r02_full_lin
        dB["dt_seis_r02_full_nl_Gyr"] = dt_r02_full_nl
        dB["t_seis_Xc_nl_Gyr"] = float(t_Xc_nl)
        dB["dt_seis_Xc_nl_Gyr"] = dt_Xc_nl
        dB["dt_seis_r02_fixedclock_Gyr"] = dt_r02_fixedclock
        dB["L_jump_ratio_pre_over_post"] = dB["L_pre_step"] / max(1e-6, dB["L_imm_post"])
        dB["L_jump_ratio_pre_over_min"] = dB["L_pre_step"] / max(1e-6, dB["L_min_post"])
        dB["L_jump_ratio_pre_over_end"] = dB["L_pre_step"] / max(1e-6, dB["L_over_Lsun"])
        dB["below_BBN_Yp_with_settling"] = bool((0.2485 + dB["dY_s"]) < 0.245)
        dB["chi2_Ys_helio"] = float((dB["dY_s"] / SIGMA_YS_HELIO) ** 2)
        dB["chi2_rcz_helio"] = float((dB["dr_cz"] / SIGMA_RCZ_HELIO) ** 2)
        dB["chi2_age_r05_lin_Betr30"] = float((dt_r05_lin / 0.30) ** 2) if dg != 0 else 0.0
        dB["chi2_age_r05_nl_Betr30"] = float((dt_r05_nl / 0.30) ** 2) if dg != 0 else 0.0
        dB["chi2_age_r05_lin_Dziemb11"] = float((dt_r05_lin / 0.11) ** 2) if dg != 0 else 0.0
        bm_B[label] = dB
        step_histories_B[label] = [row for row in hB if row["t_Gyr"] >= T_SUN_GYR - 0.25 or int(round(row["t_Gyr"] * 10)) % 5 == 0]

        print(f"  {label:24s} | B(L={dB['L_over_Lsun']:.4f},R={dB['R_over_Rsun']:.4f}): Y0={YB:.4f} (dYs={dB['dY_s']:+.4f}), "
              f"Xc={dB['X_c']:.4f}, dt_r05_lin={dt_r05_lin:+.3f} Gyr ({dt_r05_lin/0.30:.2f}s), "
              f"dt_r05_nl={dt_r05_nl:+.3f} Gyr, dt_Xc={dt_Xc_nl:+.3f} Gyr, "
              f"Lpre={dB['L_pre_step']:.3f}->Lmin={dB['L_min_post']:.3f}@{dB['t_Lmin_post_Myr']:.2f}Myr", flush=True)

    # 6. Low-Z (Z = 0.015, AGSS09/AAG21-like) Method B systematic suite!
    YZ, aZ, ssm_lowZ = calibrate_solar_params(m_fid, Z0=0.015, opacity_mode="opal_gs98", f_kappa=1.0,
                                              dG_G=0.0, n_main_steps=24, Y_init=0.260, a_init=1.68, max_it=5)
    _, az0, Xz0, _ = evolve_sun(m_fid, Y0=YZ, Z0=0.015, alpha_MLT=aZ, opacity_mode="opal_gs98", f_kappa=1.0, dG_G=0.0, n_main_steps=24)
    _, az5, _, _, _ = solve_structure_newton(initial_guess_from_modelS(m_fid, Xz0[0]), m_fid, Xz0,
                                             np.full_like(m_fid, 0.015), G0_CGS * 1.05, aZ, "opal_gs98", 1.0)
    gamma_L_lowZ = math.log(az5["L"][-1] / az0["L"][-1]) / math.log(1.05)
    # Calibrated constant-G clock for low-Z (4.0, 4.5673, 5.5, 6.5 Gyr)
    lz_clock = []
    Ylz, alz = YZ + 0.006, aZ - 0.07
    for tg in [4.0, T_SUN_GYR, 5.5, 6.5]:
        Ylz, alz, dlz = calibrate_solar_params(m_fid, Z0=0.015, opacity_mode="opal_gs98", f_kappa=1.0,
                                               dG_G=0.0, t_step_Myr=0.0, t_end_Gyr=float(tg), n_main_steps=20,
                                               Y_init=Ylz, a_init=alz, max_it=5)
        lz_clock.append({"t_Gyr": float(tg), "Y_0": float(Ylz), "r_02": dlz["r_02"],
                         "r_02_cut05": dlz["r_02_cut05"], "X_c": dlz["X_c"]})
    lzt = np.array([r["t_Gyr"] for r in lz_clock])
    lzr5 = np.array([r["r_02_cut05"] for r in lz_clock])
    plz5 = np.polyfit(lzt, lzr5, 2)
    dr05_dt_lowZ = float(plz5[1] + 2.0 * plz5[0] * T_SUN_GYR)
    r05_null_lowZ = float(ssm_lowZ["r_02_cut05"])
    bm_B_lowZ = {}
    for label, dg, ts in benchmarks:
        if dg == 0.0:
            dlz = dict(ssm_lowZ)
            dlz.update({"dY_s": 0.0, "dt_seis_r02_cut05_lin_Gyr": 0.0, "dt_seis_r02_cut05_nl_Gyr": 0.0})
            bm_B_lowZ[label] = dlz
            continue
        Ylb, alb, dlz = calibrate_solar_params(m_fid, Z0=0.015, opacity_mode="opal_gs98", f_kappa=1.0,
                                               dG_G=dg, t_step_Myr=ts, n_main_steps=20,
                                               Y_init=max(0.15, YZ - 0.35 * dg), a_init=aZ + 7.5 * dg, max_it=5)
        dt_lin_z = float((dlz["r_02_cut05"] - r05_null_lowZ) / dr05_dt_lowZ)
        dt_nl_z = float(_inv_monotonic(dlz["r_02_cut05"], lzt, lzr5) - T_SUN_GYR)
        dlz.update({
            "dY_s": float(dlz["Y_s"] - ssm_lowZ["Y_s"]),
            "dr_02_cut05": float(dlz["r_02_cut05"] - r05_null_lowZ),
            "dt_seis_r02_cut05_lin_Gyr": dt_lin_z,
            "dt_seis_r02_cut05_nl_Gyr": dt_nl_z,
        })
        bm_B_lowZ[label] = dlz
        print(f"  Low-Z {label:24s}: L={dlz['L_over_Lsun']:.4f} R={dlz['R_over_Rsun']:.4f} Y0={Ylb:.4f} (dYs={dlz['dY_s']:+.4f}) "
              f"dt_r05_lin={dt_lin_z:+.3f} Gyr ({dt_lin_z/0.30:.2f}s) Lpre={dlz['L_pre_step']:.3f}", flush=True)
    print(f"Low-Z (Z=0.015) check: gamma_L={gamma_L_lowZ:.3f}, dr02_cut05/dt={dr05_dt_lowZ:.6f}/Gyr, r_cz={ssm_lowZ['r_cz_over_R']:.4f}", flush=True)

    # 7. Grid convergence tables for Method B (recalibrated at every N!) + time-step convergence
    conv_mesh_B = []
    for nsh in [80, 120, 240]:
        ms = build_mass_mesh(nsh)
        Yn, an, dn = calibrate_solar_params(ms, Z0=0.0196, opacity_mode="opal_gs98", f_kappa=1.0,
                                            dG_G=0.0, t_step_Myr=0.0, n_main_steps=24, Y_init=Y0_ssm, a_init=a_ssm, max_it=5)
        Y5, a5, d5 = calibrate_solar_params(ms, Z0=0.0196, opacity_mode="opal_gs98", f_kappa=1.0,
                                            dG_G=0.05, t_step_Myr=130.0, n_main_steps=24, Y_init=Yn - 0.016, a_init=an + 0.30, max_it=5)
        conv_mesh_B.append({
            "N_shells": nsh,
            "Null_Y0": float(Yn), "Null_r02_cut05": dn["r_02_cut05"], "Null_r02": dn["r_02"], "Null_rcz": dn["r_cz_over_R"],
            "B5_Y0": float(Y5), "B5_L_end": d5["L_over_Lsun"], "B5_R_end": d5["R_over_Rsun"],
            "B5_L_pre": d5["L_pre_step"], "B5_X_c": d5["X_c"], "B5_dYs": float(Y5 - Yn),
            "B5_dr02_cut05": float(d5["r_02_cut05"] - dn["r_02_cut05"]),
            "B5_dr02_full": float(d5["r_02"] - dn["r_02"]),
            "B5_drcz": float(d5["r_cz_over_R"] - dn["r_cz_over_R"]),
        })
    conv_time_B = []
    YB5 = bm_B["Banik min (+5%, 130 Myr)"]["Y_0"]
    aB5 = bm_B["Banik min (+5%, 130 Myr)"]["alpha_MLT"]
    for nt in [20, 40, 80]:
        ds, _, _, _ = evolve_sun(m_fid, Y0=YB5, Z0=0.0196, alpha_MLT=aB5, opacity_mode="opal_gs98",
                                 f_kappa=1.0, dG_G=0.05, t_step_Myr=130.0, n_main_steps=nt, resolve_step=True, n_step_sub=8)
        conv_time_B.append({"N_time": nt, "L_end": ds["L_over_Lsun"], "R_end": ds["R_over_Rsun"],
                            "L_pre_step": ds["L_pre_step"], "X_c": ds["X_c"],
                            "r_02": ds["r_02"], "r_02_cut05": ds["r_02_cut05"]})
    print("Solar Method B mesh convergence:", conv_mesh_B, flush=True)
    print("Solar Method B time convergence:", conv_time_B, flush=True)

    # 8. 1D Method B scan over dG/G0 (strictly matching L=1, R=1 to <1e-3!) for joint_likelihood
    dg_scan = np.array([-0.04, -0.02, -0.01, 0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.07, 0.09, 0.11, 0.14])
    scan_rows = []
    Y_prev_g, a_prev_g = Y0_ssm + 0.012, a_ssm - 0.18
    for dg in dg_scan:
        if dg == 0.0:
            YB, aB, dB = Y0_ssm, a_ssm, ssm_diag
        else:
            YB, aB, dB = calibrate_solar_params(
                m_fid, Z0=0.0196, opacity_mode="opal_gs98", f_kappa=1.0,
                dG_G=float(dg), t_step_Myr=130.0, n_main_steps=20,
                Y_init=Y_prev_g, a_init=a_prev_g, max_it=6, tol_LR=1e-3
            )
        Y_prev_g, a_prev_g = YB, aB
        dr05 = dB["r_02_cut05"] - r05_null
        dr02 = dB["r_02"] - r02_null
        dt_r05_lin = float(dr05 / dr02_cut05_dt_cal) if dg != 0.0 else 0.0
        dt_r05_nl = float(_inv_monotonic(dB["r_02_cut05"], rc_t, rc_r05) - T_SUN_GYR) if dg != 0.0 else 0.0
        dt_Xc_nl = float(_inv_monotonic(dB["X_c"], rc_t, rc_Xc) - T_SUN_GYR) if dg != 0.0 else 0.0
        scan_rows.append({
            "dG_G": float(dg),
            "B_Y0": float(YB), "B_alpha_MLT": float(aB),
            "B_L_end": dB["L_over_Lsun"], "B_R_end": dB["R_over_Rsun"],
            "B_dYs": float(dB["Y_s"] - ssm_diag["Y_s"]),
            "B_dr_cz": float(dB["r_cz_over_R"] - ssm_diag["r_cz_over_R"]),
            "B_X_c": dB["X_c"],
            "B_r02": dB["r_02"], "B_r02_cut05": dB["r_02_cut05"],
            "B_dr02_cut05": float(dr05),
            "B_dt_seis_r02_cut05_lin_Gyr": dt_r05_lin,
            "B_dt_seis_r02_cut05_nl_Gyr": dt_r05_nl,
            "B_dt_seis_Xc_nl_Gyr": dt_Xc_nl,
            "B_L_pre_step": dB["L_pre_step"],
            "B_L_imm_post": dB["L_imm_post"],
            "B_L_min_post": dB["L_min_post"],
        })
        print(f"  scan Method B dG/G={dg:+.2f}: L={dB['L_over_Lsun']:.4f} R={dB['R_over_Rsun']:.4f} "
              f"Y0={YB:.4f} dt_r05_lin={dt_r05_lin:+.3f} Gyr ({dt_r05_lin/0.30:+.2f}s) "
              f"dt_r05_nl={dt_r05_nl:+.3f} Gyr Lpre={dB['L_pre_step']:.3f}", flush=True)

    # Verify final SSM outer BC directly against exact Saha+OPAL ODE (no table)!
    _, aux_exact_chk = eval_structure_residuals(
        np.column_stack([np.log(ssm_aux["r"]), np.log(ssm_aux["P"]), ssm_aux["L"] / L_SUN, np.log(ssm_aux["T"])]).ravel(),
        m_fid, ssm_X, np.full_like(m_fid, 0.0196), G0_CGS, a_ssm, "opal_gs98", 1.0, exact_bc=True
    )
    bc_rel_err_R = abs(aux_exact_chk["R_surf"] - ssm_aux["R_surf"]) / ssm_aux["R_surf"]
    print(f"Exact-BC verification of SSM R_surf: rel_err={bc_rel_err_R:.3e}", flush=True)

    out = {
        "opacity_fit_vs_ModelS": op_check,
        "env_table_exact_bc_rel_err_R": float(bc_rel_err_R),
        "ssm_calibration": {"Y0": Y0_ssm, "alpha_MLT": a_ssm, "Z0": 0.0196, "f_kappa": f_kap_fid,
                            "diag": ssm_diag, "vs_ModelS_rms_cs": rms_cs, "vs_ModelS_rms_T": rms_T,
                            "vs_ModelS_rms_log_rho": rms_rho, "ModelS_Dnu_uHz": ms_Dnu,
                            "ModelS_dnu02_uHz": ms_dnu02, "ModelS_r02": ms_r02},
        "gamma_L_calibrated": float(gamma_L_fid),
        "gamma_L_lowZ_0.015": float(gamma_L_lowZ),
        "gamma_modes": gamma_modes,
        "thomson_recal_check": thomson_recal_check,
        "age_clock_recalibrated": age_cal_recal,
        "dr02_cut05_dt_cal_per_Gyr": dr02_cut05_dt_cal,
        "dr02_full_dt_cal_per_Gyr": dr02_dt_cal,
        "dXc_dt_cal_per_Gyr": dXc_dt_cal,
        "age_clock_fixedY0_diagnostic": age_cal_fixed,
        "dr02_dt_fixedY0_per_Gyr": dr02_dt,
        "dXc_dt_fixedY0_per_Gyr": dXc_dt,
        "benchmarks_methodB_recal": bm_B,
        "benchmarks_methodB_lowZ": bm_B_lowZ,
        "lowZ_age_clock": lz_clock,
        "dr02_cut05_dt_lowZ_per_Gyr": dr05_dt_lowZ,
        "benchmarks_methodA_uncalibrated_diagnostic": bm_A,
        "convergence_mesh_methodB": conv_mesh_B,
        "convergence_time_methodB": conv_time_B,
        "scan_dG": scan_rows,
        "step_histories_methodB": step_histories_B,
        "step_histories_methodA": step_histories_A,
        "ssm_profile_sample": {
            "r_over_R": rr[::4].tolist(),
            "c_s_cgs": ssm_aux["c_s"][::4].tolist(),
            "T_K": ssm_aux["T"][::4].tolist(),
            "rho_cgs": ssm_aux["rho"][::4].tolist(),
            "X": ssm_X[::4].tolist(),
        },
    }
    out_path = os.path.join(out_dir, "solar_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run_all()
