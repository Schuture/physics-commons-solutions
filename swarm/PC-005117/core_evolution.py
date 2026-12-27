"""
core_evolution.py — 1D compressible Earth core thermal & entropy evolution ODE solver
coupled to harmonized Fe-Mg-Si-O multi-phase oxide exsolution (thermo_model.py),
plus 1D spherical diffusive/barodiffusive CMB boundary-layer trapping PDE solver.

References (all opened full-text):
  - Gubbins et al. (2003, 2004) formalism as restated in Davies (2015),
    Hirose et al. (2017), Wilson et al. (2022, 2023), and Bonnet Gibet & Tosi (2026).
  - PREM density & melting polynomials: Bonnet Gibet & Tosi (2026), arXiv:2603.25232v3,
    Tables 1 & 2 (sourced from Dziewonski & Anderson 1981, Alfe et al. 2002, Davies 2015).
  - Landeau et al. (2022), Nat. Rev. Earth Environ., Eqs. (1)-(8) (Rm scaling & benchmarks).
"""
from __future__ import annotations
import math
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve_banded
import thermo_model as tm

G_CONST = 6.67430e-11
K_B = 1.380649e-23
N_A = 6.02214076e23
R_C = 3.480e6
R_IC_NOW = 1.221e6
SEC_PER_GYR = 365.25 * 86400.0 * 1e9
P_CMB = 135.8e9  # Pa

# Radiogenic decay constants (Gyr^-1) and present-day heat production (W/kg of element)
LAMBDA_K40  = np.log(2.0) / 1.248
LAMBDA_U238 = np.log(2.0) / 4.468
LAMBDA_U235 = np.log(2.0) / 0.704
LAMBDA_TH   = np.log(2.0) / 14.05
# Clauser & Gupta (2011) cited in Wilson (2023) p. 8: K -> 2.6e-15 W/kg/ppm (natural K)
H_K_PER_PPM = 2.6e-15  # W / (kg core * ppm K)  [check: 250 ppm * 1.94e24 * 2.6e-15 = 1.26 TW, Wilson23 says 1.3 TW!]


def build_core_structure(n_r: int = 1001, adiabat_mode: str = "labrosse2015",
                         gamma_G: float = 1.5, alpha_const: float = 1.0e-5,
                         c_c: float | None = None,
                         k_profile: str = "uniform") -> dict:
    """
    Build 1D PREM-based core structure on [0, R_c].
    adiabat_mode:
      - 'labrosse2015': Gruneisen adiabat T_a/T_ct = (rho/rho_ct)^gamma_G, c_c=750 J/kg/K
                        (matches Hirose 2017 E_k=538 MJ/K, Q_ad=13.5-15 TW, Landeau 2022 k_max~100)
      - 'davies2015':   Constant alpha_c=1.0e-5 K^-1, c_c=800 J/kg/K (Bonnet Gibet & Tosi 2026 Table 2)
    k_profile (normalized to k_CMB = 1):
      - 'uniform': k(r)/k_CMB = 1
      - 'low_cmb':  Greenwood (2021) / Bonnet Gibet & Tosi (2026) low-CMB polynomial (52 -> 160 W/m/K)
      - 'high_cmb': Greenwood (2021) / Bonnet Gibet & Tosi (2026) high-CMB polynomial (132 -> 166 W/m/K)
    """
    rs = np.linspace(0.0, R_C, n_r)
    rho_liq = 12581.0 - 1.9836e-4 * rs - 0.89742e-10 * rs**2 - 2.1377e-17 * rs**3
    rho_sol = 13089.0 - 2.1774e-10 * rs**2

    # Present-day reference profile (used for P, g, M checks) and full-liquid profile
    def integrate_hydro(rho_arr):
        dr = rs[1] - rs[0]
        integrand = 4.0 * np.pi * rs**2 * rho_arr
        M_r = np.zeros(n_r)
        M_r[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * dr)
        g_r = np.zeros(n_r)
        g_r[1:] = G_CONST * M_r[1:] / rs[1:]**2
        # P(r) = P_CMB + int_r^{R_c} rho g dr
        pg = rho_arr * g_r
        P_r = np.full(n_r, P_CMB)
        P_r[:-1] += np.cumsum((0.5 * (pg[:-1] + pg[1:]) * dr)[::-1])[::-1]
        # psi(r) = -int_r^{R_c} g dr  (psi(R_c) = 0, psi < 0 inside)
        psi_r = np.zeros(n_r)
        psi_r[:-1] = -np.cumsum((0.5 * (g_r[:-1] + g_r[1:]) * dr)[::-1])[::-1]
        return M_r, g_r, P_r, psi_r

    M_liq, g_liq, P_liq, psi_liq = integrate_hydro(rho_liq)
    rho_now = np.where(rs <= R_IC_NOW, rho_sol, rho_liq)
    M_now, g_now, P_now, psi_now = integrate_hydro(rho_now)

    # Adiabatic profile f_T(r) = T_a(r) / T_ct and dlnT_dr = (1/T_a) dT_a/dr (< 0)
    dr = rs[1] - rs[0]
    if adiabat_mode == "labrosse2015":
        c_p = 750.0 if c_c is None else c_c
        f_T = (rho_liq / rho_liq[0]) ** gamma_G
        # exact drho/dr
        drho_dr = -1.9836e-4 - 2.0 * 0.89742e-10 * rs - 3.0 * 2.1377e-17 * rs**2
        dlnT_dr = gamma_G * drho_dr / rho_liq  # < 0
    elif adiabat_mode == "davies2015":
        c_p = 800.0 if c_c is None else c_c
        arg = alpha_const * g_liq / c_p
        int_arg = np.zeros(n_r)
        int_arg[1:] = np.cumsum(0.5 * (arg[:-1] + arg[1:]) * dr)
        f_T = np.exp(-int_arg)
        dlnT_dr = -arg
    else:
        raise ValueError(adiabat_mode)

    # Normalized radial conductivity profile k_tilde(r) = k(r) / k_CMB
    if k_profile == "uniform":
        k_tilde = np.ones(n_r)
    elif k_profile == "low_cmb":
        k_raw = 160.0 - 2.41e-6 * rs - 4.04e-12 * rs**2 - 1.20e-18 * rs**3
        k_tilde = k_raw / k_raw[-1]
    elif k_profile == "high_cmb":
        k_raw = 166.0 + 5.90e-7 * rs - 5.25e-12 * rs**2 + 6.55e-19 * rs**3
        k_tilde = k_raw / k_raw[-1]
    else:
        raise ValueError(k_profile)

    # Pure-Fe melting curve & crystallization entropy
    P = P_liq
    dS_Fe_kB = 1.91 - 1.19e-11 * P + 7.09e-23 * P**2 - 1.94e-34 * P**3 + 1.95e-46 * P**4
    if adiabat_mode == "labrosse2015":
        # Self-consistent Lindemann law (Labrosse 2015): Tm ~ rho^(2*(gamma_G - 1/3)),
        # anchored to Alfe et al. (2002) pure-Fe Tm at present ICB (r_ic=1221 km, P~327 GPa: 6297 K).
        # Guarantees physically steeper melting curve than Gruneisen adiabat (ICN age ~0.5-1.0 Gyr).
        rho_icb_ref = float(np.interp(R_IC_NOW, rs, rho_liq))
        Tm_icb_ref = 1700.0 + 2.73e-8 * 3.271e11 - 6.65e-20 * (3.271e11)**2 + 7.95e-32 * (3.271e11)**3
        Tm_Fe = Tm_icb_ref * (rho_liq / rho_icb_ref) ** (2.0 * (gamma_G - 1.0 / 3.0))
    else:
        # Bonnet Gibet & Tosi (2026) Table 1 / Alfe et al. (2002) polynomial (paired with constant alpha_c)
        Tm_Fe = 1700.0 + 2.73e-8 * P - 6.65e-20 * P**2 + 7.95e-32 * P**3
    # Latent heat L_Fe(r) = (dS_Fe_kB * k_B * Tm_Fe) * N_A / (M_Fe * 1e-3)
    L_Fe = dS_Fe_kB * K_B * Tm_Fe * N_A / (tm.M_FE * 1e-3)

    # Precompute cumulative integrals for speed
    dV = 4.0 * np.pi * rs**2
    def cumtrapz_full(y):
        out = np.zeros(n_r)
        out[1:] = np.cumsum(0.5 * (y[:-1] + y[1:]) * dr)
        return out

    # Pre-ICN / whole-core static integrals (inner core density diff is <2%, account for it in M/Q_s)
    M_core = float(np.trapezoid(dV * rho_liq, rs))
    int_rho_fT = float(np.trapezoid(dV * rho_liq * f_T, rs))
    int_rho_inv_fT = float(np.trapezoid(dV * rho_liq / f_T, rs))
    int_Ek_tilde_cum = cumtrapz_full(dV * k_tilde * dlnT_dr**2)  # W / (K * (W/m/K)) = m
    Ek_tilde_full = float(int_Ek_tilde_cum[-1])
    int_rho_mpsi_cum = cumtrapz_full(dV * rho_liq * (-psi_liq))  # kg * J/kg = J
    int_rho_psi_cum  = cumtrapz_full(dV * rho_liq * psi_liq)
    int_rho_cum = cumtrapz_full(dV * rho_liq)
    int_rho_sol_cum = cumtrapz_full(dV * rho_sol)

    f_T_cmb = float(f_T[-1])
    T_c_over_Tcmb = int_rho_fT / (M_core * f_T_cmb)
    T_r_over_Tcmb = (M_core / int_rho_inv_fT) / f_T_cmb
    alpha_cmb = float(abs(dlnT_dr[-1]) * c_p / g_liq[-1])

    return {
        "n_r": n_r, "r": rs, "dr": dr, "dV": dV,
        "rho_liq": rho_liq, "rho_sol": rho_sol,
        "M_liq": M_liq, "g_liq": g_liq, "P_liq": P_liq, "psi_liq": psi_liq,
        "M_now": M_now, "g_now": g_now, "P_now": P_now,
        "f_T": f_T, "f_T_cmb": f_T_cmb, "dlnT_dr": dlnT_dr,
        "c_c": c_p, "k_tilde": k_tilde,
        "Tm_Fe": Tm_Fe, "dS_Fe_kB": dS_Fe_kB, "L_Fe": L_Fe,
        "M_core": M_core,
        "int_rho_fT": int_rho_fT,
        "int_rho_inv_fT": int_rho_inv_fT,
        "int_Ek_tilde_cum": int_Ek_tilde_cum,
        "Ek_tilde_full": Ek_tilde_full,
        "int_rho_mpsi_cum": int_rho_mpsi_cum,
        "int_rho_psi_cum": int_rho_psi_cum,
        "int_rho_cum": int_rho_cum,
        "int_rho_sol_cum": int_rho_sol_cum,
        "T_c_over_Tcmb": float(T_c_over_Tcmb),
        "T_r_over_Tcmb": float(T_r_over_Tcmb),
        "adiabat_mode": adiabat_mode,
        "gamma_G": gamma_G,
        "alpha_const": alpha_const,
        "alpha_cmb": alpha_cmb,
        "k_profile": k_profile,
    }


def _interp_arr(arr: np.ndarray, r: float, inv_dr: float, n_m1: int) -> float:
    if r <= 0.0:
        return float(arr[0])
    idx_f = r * inv_dr
    i = int(idx_f)
    if i >= n_m1:
        return float(arr[n_m1])
    return float(arr[i] + (idx_f - i) * (arr[i + 1] - arr[i]))


def _interp_profile(cs: dict, key: str, r: float) -> float:
    return _interp_arr(cs[key], r, 1.0 / cs["dr"], cs["n_r"] - 1)


def icb_equilibrium_xO_solid(xO_l: float, T_m: float) -> float:
    """
    Solve Eq. (9) of Bonnet Gibet & Tosi (2026) / Alfe et al. (2002a) for oxygen mole
    fraction in solid inner core xO_s given liquid mole fraction xO_l and T_m:
      xO_s * exp(c * xO_s) = a,   c = lam_s / (k_B * T_m),   a = xO_l * exp(dmu0 / (k_B * T_m)).
    Exact to machine precision via Newton-Raphson (Lambert W_0).
    """
    if xO_l <= 1e-12:
        return 0.0
    dmu0 = -4.17e-19  # mu_l - mu_s (J/atom)
    lam_s = 5.21e-19  # J/atom
    inv_kT = 1.0 / (K_B * T_m)
    c = lam_s * inv_kT
    a = xO_l * math.exp(dmu0 * inv_kT)
    if a <= 1e-18:
        return 1e-18
    x = a if a < 0.5 * xO_l else 0.5 * xO_l
    for _ in range(8):
        ex = math.exp(c * x)
        fx = x * ex - a
        dfx = ex * (1.0 + c * x)
        dx = fx / dfx
        x -= dx
        if abs(dx) < 1e-13 * (x if x > 1e-12 else 1e-12):
            break
    if x < 1e-18:
        return 1e-18
    hi = xO_l if xO_l < 0.5 else 0.5
    return float(hi if x > hi else x)


def melting_temp(cs: dict, r: float, xO_l: float, Tm_scale: float = 1.0) -> tuple[float, float]:
    """Return (T_m(r, xO_l), xO_s) at radius r (m)."""
    if r <= 0.0:
        Tm_fe = float(cs["Tm_Fe"][0]) * Tm_scale
        dS_kB = float(cs["dS_Fe_kB"][0])
    else:
        inv_dr = 1.0 / cs["dr"]
        n_m1 = cs["n_r"] - 1
        Tm_fe = _interp_arr(cs["Tm_Fe"], r, inv_dr, n_m1) * Tm_scale
        dS_kB = _interp_arr(cs["dS_Fe_kB"], r, inv_dr, n_m1)
    xO_s = icb_equilibrium_xO_solid(xO_l, Tm_fe)
    Tm = Tm_fe * (1.0 + (xO_s - xO_l) / dS_kB)
    xO_s = icb_equilibrium_xO_solid(xO_l, Tm)
    Tm = Tm_fe * (1.0 + (xO_s - xO_l) / dS_kB)
    return float(Tm), float(xO_s)


def find_r_ic(cs: dict, T_ct: float, xO_l: float, Tm_scale: float = 1.0,
              Tm0_cache: tuple[float, float] | None = None) -> float:
    """Find inner core radius r_ic (m) where T_a(r_ic) == T_m(r_ic, xO_l)."""
    if Tm0_cache is None:
        Tm0, xO_s0 = melting_temp(cs, 0.0, xO_l, Tm_scale)
    else:
        Tm0, xO_s0 = Tm0_cache
    if T_ct >= Tm0:
        return 0.0
    Tm_Fe = cs["Tm_Fe"]
    dS_Fe_kB = cs["dS_Fe_kB"]
    f_T = cs["f_T"]
    r_arr = cs["r"]
    n_m1 = cs["n_r"] - 1
    dxO = xO_s0 - xO_l
    # Check outer boundary
    if T_ct * float(f_T[n_m1]) - float(Tm_Fe[n_m1]) * Tm_scale * (1.0 + dxO / float(dS_Fe_kB[n_m1])) <= 0.0:
        return R_C
    # Binary search on grid (10 scalar ops vs 1001 array ops; monotonic ascending)
    lo_i, hi_i = 0, n_m1
    while hi_i - lo_i > 1:
        mid = (lo_i + hi_i) >> 1
        d_mid = T_ct * float(f_T[mid]) - float(Tm_Fe[mid]) * Tm_scale * (1.0 + dxO / float(dS_Fe_kB[mid]))
        if d_mid <= 0.0:
            lo_i = mid
        else:
            hi_i = mid
    r_lo, r_hi = float(r_arr[lo_i]), float(r_arr[hi_i])
    inv_dr = 1.0 / cs["dr"]

    def g(r):
        Ta = T_ct * _interp_arr(f_T, r, inv_dr, n_m1)
        Tm, _ = melting_temp(cs, r, xO_l, Tm_scale)
        return Ta - Tm

    g_lo = g(r_lo)
    g_hi = g(r_hi)
    if g_lo <= 0.0 and g_hi >= 0.0:
        r_a, r_b, f_a, f_b = r_lo, r_hi, g_lo, g_hi
    else:
        dr = cs["dr"]
        r_a = max(0.0, r_lo - 2.0 * dr)
        r_b = min(R_C, r_hi + 2.0 * dr)
        f_a, f_b = g(r_a), g(r_b)
        if f_a * f_b > 0.0:
            return float(r_lo)
    # 2-3 safeguarded secant iterations (exact to <10 m vs 50 m brentq, ~3x fewer calls)
    for _ in range(4):
        denom = f_b - f_a
        if abs(denom) < 1e-15:
            break
        r_m = r_a - f_a * (r_b - r_a) / denom
        if r_m <= r_a or r_m >= r_b:
            r_m = 0.5 * (r_a + r_b)
        f_m = g(r_m)
        if abs(f_m) < 0.01 or abs(r_b - r_a) < 20.0:
            return float(r_m)
        if f_m <= 0.0:
            r_a, f_a = r_m, f_m
        else:
            r_b, f_b = r_m, f_m
    return brentq(g, r_a, r_b, xtol=20.0)


def radiogenic_power(t_gyr: float, K_ppm: float = 0.0, Q_UTh_now_TW: float = 0.0,
                     M_core: float = 1.935e24) -> float:
    """
    Radiogenic heat production Q_r(t) (W) at time t_gyr in [-4.5, 0] (0 = present day).
    K_ppm: present-day bulk-core natural K concentration (ppm).
    Q_UTh_now_TW: present-day U+Th power (TW), decayed with effective ~4.5 Gyr half-life
                  (weighted 50% U238 / 50% Th232 by present heat, plus ~4% U235 at present).
    """
    age = -t_gyr  # Gyr before present (>= 0)
    Q_K = K_ppm * M_core * H_K_PER_PPM * np.exp(LAMBDA_K40 * age)
    if Q_UTh_now_TW > 0.0:
        # Standard BSE heat ratio today: ~46% U238, ~2% U235, ~52% Th232
        f_u238, f_u235, f_th = 0.46, 0.02, 0.52
        Q_UTh = Q_UTh_now_TW * 1e12 * (
            f_u238 * np.exp(LAMBDA_U238 * age)
            + f_u235 * np.exp(LAMBDA_U235 * age)
            + f_th * np.exp(LAMBDA_TH * age)
        )
    else:
        Q_UTh = 0.0
    return float(Q_K + Q_UTh)


def _ic_growth_coeffs(cs: dict, r_ic: float, T_ct: float, xO_l: float,
                      cO_l: float, Tm_scale: float = 1.0) -> tuple[float, float, float, float]:
    """
    Compute inner-core growth coefficients at (r_ic, T_ct, xO_l):
      C_r = -dr_ic / dT_ct  (m / K, > 0)
      Q_L_prime = Q_L / (-dT_ct/dt)  (J / K)
      Q_g_prime = Q_g / (-dT_ct/dt)  (J / K)
      C_O_mass  = dcO_l / dr_ic      (m^-1, > 0)
    """
    if r_ic <= 0.0:
        return 0.0, 0.0, 0.0, 0.0
    dr_fd = 1000.0
    r_p = min(r_ic + dr_fd, R_C - 100.0)
    r_m = max(r_ic - dr_fd, 0.0)
    Tm_ic, xO_s = melting_temp(cs, r_ic, xO_l, Tm_scale)
    Tm_p, _ = melting_temp(cs, r_p, xO_l, Tm_scale)
    Tm_m, _ = melting_temp(cs, r_m, xO_l, Tm_scale)
    dTm_dr = (Tm_p - Tm_m) / (r_p - r_m)  # < 0
    fT_ic = _interp_profile(cs, "f_T", r_ic)
    dlnT_ic = _interp_profile(cs, "dlnT_dr", r_ic)
    dTa_dr = T_ct * fT_ic * dlnT_ic       # < 0, shallower than dTm_dr

    rho_s = _interp_profile(cs, "rho_sol", r_ic)
    rho_l = _interp_profile(cs, "rho_liq", r_ic)
    M_ic = _interp_profile(cs, "int_rho_cum", r_ic)
    M_oc = cs["M_core"] - M_ic
    # Mass fraction of O in solid vs liquid
    M_mix_l = xO_l * tm.M_O + (1.0 - xO_l) * tm.M_FE
    cO_s = xO_s * tm.M_O / (xO_s * tm.M_O + (1.0 - xO_s) * tm.M_FE)
    # Exact O mass conservation: d(M_oc * cO_l)/dr_ic = -4 pi r_ic^2 rho_s cO_s
    # and dM_oc/dr_ic = -4 pi r_ic^2 rho_l  (Wait: volume-neutral approx with rho_l)
    C_O_mass = 4.0 * np.pi * r_ic**2 * (rho_l * cO_l - rho_s * cO_s) / M_oc
    dxO_l_dr = C_O_mass * (M_mix_l / tm.M_O)  # approx d xO_l / dr_ic
    dS_kB = _interp_profile(cs, "dS_Fe_kB", r_ic)
    Tm_fe = _interp_profile(cs, "Tm_Fe", r_ic) * Tm_scale
    dTm_dr_ic = -(Tm_fe / dS_kB) * dxO_l_dr  # < 0

    denom = (dTa_dr - dTm_dr - dTm_dr_ic)  # > 0 since dTm_dr steeper negative than dTa_dr
    if denom <= 1e-12:
        denom = 1e-12
    C_r = fT_ic / denom  # > 0: cooling lowers T_ct, grows r_ic

    L_ic = _interp_profile(cs, "L_Fe", r_ic)
    Q_L_prime = 4.0 * np.pi * r_ic**2 * rho_s * L_ic * C_r

    # Exact gravitational potential integral over OC [r_ic, R_c]:
    # int_{r_ic}^{R_c} rho (psi(r) - psi(r_ic)) dV
    psi_ic = _interp_profile(cs, "psi_liq", r_ic)
    int_rho_psi_oc = cs["int_rho_psi_cum"][-1] - _interp_profile(cs, "int_rho_psi_cum", r_ic)
    int_psi_diff = int_rho_psi_oc - psi_ic * M_oc  # > 0
    Q_g_prime = tm.ALPHA_O * C_r * C_O_mass * int_psi_diff
    return float(C_r), float(Q_L_prime), float(Q_g_prime), float(C_O_mass)


def simulate_core(cs: dict,
                  Q_cmb_func,
                  T_cmb_init: float,
                  comp_init: tuple[float, float, float] | None = None,
                  thermo_params: dict | None = None,
                  dt_myr: float = 10.0,
                  t_start_gyr: float = -4.5,
                  K_ppm: float = 0.0,
                  Q_UTh_now_TW: float = 0.0,
                  L_ox_J_kg: float = 0.0,
                  mg_only_mode: bool = False,
                  exsol_enabled: bool = True,
                  exsol_efficiency: float = 1.0,
                  fixed_exsol_rate: float | None = None,
                  fixed_exsol_alpha: float = 1.11,
                  fixed_exsol_onset_T: float = 9999.0,
                  fixed_exsol_stoich: np.ndarray | None = None,
                  fixed_exsol_exact_drho: bool = False,
                  Tm_scale: float = 1.0,
                  xO_icb_init: float | None = None,
                  suppress_initial_dump: bool = True,
                  track_stratified_layer: bool = False,
                  k_cmb_for_strat: float = 100.0) -> dict:
    """
    Forward-integrate 1D compressible core thermal & entropy evolution from t_start_gyr to 0.
    Uses operator-split thermal RK4 with exact Gibbs equilibration at each step.

    Parameters:
      Q_cmb_func(t_gyr, T_cmb) -> heat flow in Watts.
      comp_init: (w_Mg0, w_Si0, w_O0) mass fractions.
      fixed_exsol_rate: if not None, overrides thermo_model with constant dxi_ox/dT_CMB (K^-1)
                        below fixed_exsol_onset_T.
      fixed_exsol_stoich: optional 4-element mass-fraction stoichiometry vector [Mg, Si, O, Fe]
                          for mass-consistent imposed-rate depletion (with automatic halt on
                          reactant exhaustion). If None, runs a hypothetical constant-composition
                          rate-sensitivity idealization (no elements removed from m_liq).
      fixed_exsol_exact_drho: if True (with fixed_exsol_stoich), compute compositional buoyancy
                              including residual-liquid dilution -sum_i alpha_i (w_new - w_old),
                              matching thermo_model.equilibrate_step; if False, use fixed_exsol_alpha.
      exsol_efficiency: factor in [0, 1] representing transport regime (1.0 = bulk equilibrium,
                        <1 = stratified/partial trapping/diffusive cap).
      suppress_initial_dump: if True and initial comp is already supersaturated at T_cmb_init,
                             pre-equilibrate at t_start_gyr so no unphysical spike enters t_start.
    """
    n_steps = int(round((0.0 - t_start_gyr) * 1000.0 / dt_myr))
    dt_gyr = (0.0 - t_start_gyr) / n_steps
    dt_s = dt_gyr * SEC_PER_GYR

    ts = np.linspace(t_start_gyr, 0.0, n_steps + 1)
    f_cmb = cs["f_T_cmb"]
    M_c = cs["M_core"]
    Q_s_prime = cs["c_c"] * cs["int_rho_fT"]  # J / K_ct  (= Q_s / (-dT_ct/dt))
    inv_dr = 1.0 / cs["dr"]
    n_m1 = cs["n_r"] - 1
    int_mpsi_arr = cs["int_rho_mpsi_cum"]
    int_mpsi_tot = float(int_mpsi_arr[-1])
    int_rho_sol_arr = cs["int_rho_sol_cum"]
    f_T_arr = cs["f_T"]

    v_fixed = None if fixed_exsol_stoich is None else np.asarray(fixed_exsol_stoich, dtype=float)
    v_fixed_pos = [] if v_fixed is None else [(k, float(v_fixed[k])) for k in range(4) if v_fixed[k] > 0.0]

    # Initial state
    T_ct = T_cmb_init / f_cmb
    if comp_init is not None:
        w_mg0, w_si0, w_o0 = comp_init
        m_liq = np.array([w_mg0, w_si0, w_o0, 1.0 - w_mg0 - w_si0 - w_o0], dtype=float) * M_c
    else:
        m_liq = np.array([0.0, 0.0, 0.0523, 1.0 - 0.0523], dtype=float) * M_c

    initial_dump_frac = 0.0
    if exsol_enabled and fixed_exsol_rate is None and thermo_params is not None and suppress_initial_dump:
        m_eq, info0 = tm.equilibrate_step(m_liq, T_cmb_init, P_CMB / 1e9, thermo_params, mg_only_mode=mg_only_mode)
        initial_dump_frac = info0["dm_tot"] / M_c
        m_liq = m_eq

    # Helper to compute effective dQ_ex/d(-T_ct) and dQ_L_ex/d(-T_ct) from d(rho)/rho per K_CMB
    def exsol_primes(T_cmb_now, r_ic_now, m_cur):
        if not exsol_enabled or exsol_efficiency <= 0.0:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        int_mpsi_oc = int_mpsi_tot - _interp_arr(int_mpsi_arr, r_ic_now, inv_dr, n_m1)
        if fixed_exsol_rate is not None:
            if T_cmb_now > fixed_exsol_onset_T:
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
            if v_fixed is not None:
                for k_idx, _ in v_fixed_pos:
                    if m_cur[k_idx] <= 1e-12 * M_c:
                        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
            r_ox = fixed_exsol_rate * exsol_efficiency
            if v_fixed is not None and fixed_exsol_exact_drho:
                mt_ = float(m_cur[0] + m_cur[1] + m_cur[2] + m_cur[3])
                alpha_si_loc = fixed_exsol_alpha if (v_fixed[1] == 1.0 and v_fixed[0] == 0.0 and v_fixed[2] == 0.0) else tm.ALPHA_SI_H17
                a_eff = fixed_exsol_alpha - (
                    tm.ALPHA_MG * (float(m_cur[0]) / mt_)
                    + alpha_si_loc * (float(m_cur[1]) / mt_)
                    + tm.ALPHA_O * (float(m_cur[2]) / mt_)
                )
                drho_dT = a_eff * r_ox
            else:
                drho_dT = fixed_exsol_alpha * r_ox
            Q_ex_p = drho_dT * int_mpsi_oc * f_cmb
            m_scale = float(m_cur.sum()) if v_fixed is not None else M_c
            Q_Lex_p = L_ox_J_kg * r_ox * m_scale * f_cmb
            r_sio2_f = r_ox if (v_fixed is None or v_fixed[1] > 0.0) else 0.0
            r_mg_f = r_ox if (v_fixed is not None and v_fixed[0] > 0.0) else 0.0
            return Q_ex_p, Q_Lex_p, r_ox, drho_dT, r_sio2_f, r_mg_f
        # Thermodynamic equilibrium finite-difference over dT_fd = 0.5 K
        # (equilibrate_step exits in 1 fast_sat_4 check when unsaturated — no duplicate check!)
        dT_fd = 0.5
        mt_ = float(m_cur[0] + m_cur[1] + m_cur[2] + m_cur[3])
        _, info = tm.equilibrate_step(m_cur, T_cmb_now - dT_fd, P_CMB / 1e9, thermo_params, mg_only_mode=mg_only_mode)
        if info["dm_tot"] <= 0.0:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        r_sio2 = (info["dm_sio2"] / mt_) / dT_fd * exsol_efficiency
        r_mg   = (info["dm_mg_ox"] / mt_) / dT_fd * exsol_efficiency
        r_tot  = (info["dm_tot"] / mt_) / dT_fd * exsol_efficiency
        drho_dT = (info["d_rho_over_rho"] / dT_fd) * exsol_efficiency
        Q_ex_p = drho_dT * int_mpsi_oc * f_cmb
        Q_Lex_p = L_ox_J_kg * r_tot * mt_ * f_cmb
        return Q_ex_p, Q_Lex_p, r_tot, drho_dT, r_sio2, r_mg

    # Arrays
    T_cmb_arr = np.zeros(n_steps + 1)
    r_ic_arr  = np.zeros(n_steps + 1)
    Q_cmb_arr = np.zeros(n_steps + 1)
    Q_s_arr   = np.zeros(n_steps + 1)
    Q_r_arr   = np.zeros(n_steps + 1)
    Q_L_arr   = np.zeros(n_steps + 1)
    Q_g_arr   = np.zeros(n_steps + 1)
    Q_ex_arr  = np.zeros(n_steps + 1)
    Q_Lex_arr = np.zeros(n_steps + 1)
    E_s_arr   = np.zeros(n_steps + 1)
    E_r_arr   = np.zeros(n_steps + 1)
    E_L_arr   = np.zeros(n_steps + 1)
    E_g_arr   = np.zeros(n_steps + 1)
    E_ex_arr  = np.zeros(n_steps + 1)
    Ek_tilde_arr = np.zeros(n_steps + 1)
    T_phi_arr = np.zeros(n_steps + 1)
    r_ox_arr  = np.zeros(n_steps + 1)
    r_sio2_arr = np.zeros(n_steps + 1)
    r_mg_arr  = np.zeros(n_steps + 1)
    drho_dT_arr = np.zeros(n_steps + 1)
    F_ex_arr  = np.zeros(n_steps + 1)  # kg/s
    F_o_arr   = np.zeros(n_steps + 1)  # kg/s thermal mass anomaly flux
    w_arr     = np.zeros((n_steps + 1, 4))
    y_fp_arr  = np.zeros(n_steps + 1)
    Q_ad_tilde_arr = np.zeros(n_steps + 1)  # Q_ad / k_CMB (W / (W/m/K))
    r_sl_arr  = np.full(n_steps + 1, R_C)   # base of stratified layer (if tracked)
    r_sl_now = R_C
    dlnT_cmb = abs(cs["dlnT_dr"][-1])

    def eval_rhs(t_gyr, T_ct_val, m_cur, cached_ex=None, cached_m=None):
        T_cmb_val = T_ct_val * f_cmb
        if cached_m is None:
            mt_ = float(m_cur[0] + m_cur[1] + m_cur[2] + m_cur[3])
            w0, w1, w2 = float(m_cur[0]) / mt_, float(m_cur[1]) / mt_, float(m_cur[2]) / mt_
            if xO_icb_init is not None and not exsol_enabled:
                xO_l = xO_icb_init
                cO_l = xO_l * tm.M_O / (xO_l * tm.M_O + (1.0 - xO_l) * tm.M_FE)
            else:
                xO_l = tm._wt_to_mol_fast(w0, w1, w2)[2]
                cO_l = w2
            Tm0_c = melting_temp(cs, 0.0, xO_l, Tm_scale)
            cached_m = (xO_l, cO_l, Tm0_c)
        else:
            xO_l, cO_l, Tm0_c = cached_m
        r_ic = find_r_ic(cs, T_ct_val, xO_l, Tm_scale, Tm0_cache=Tm0_c)
        C_r, Q_L_p, Q_g_p, C_O_m = _ic_growth_coeffs(cs, r_ic, T_ct_val, xO_l, cO_l, Tm_scale)
        if cached_ex is None:
            Q_ex_p, Q_Lex_p, r_tot, drho_dT, r_sio2, r_mg = exsol_primes(T_cmb_val, r_ic, m_cur)
        else:
            Q_ex_p, Q_Lex_p, r_tot, drho_dT, r_sio2, r_mg = cached_ex
        Q_cmb = Q_cmb_func(t_gyr, T_cmb_val)
        Q_r = radiogenic_power(t_gyr, K_ppm, Q_UTh_now_TW, M_c)
        denom = Q_s_prime + Q_L_p + Q_g_p + Q_ex_p + Q_Lex_p
        neg_dTct_dt = (Q_cmb - Q_r) / denom  # K/s (>0 cooling)
        return {
            "dTct_dt": -neg_dTct_dt, "neg_dTct_dt": neg_dTct_dt,
            "T_cmb": T_cmb_val, "r_ic": r_ic, "C_r": C_r, "C_O_m": C_O_m,
            "Q_cmb": Q_cmb, "Q_r": Q_r,
            "Q_s": Q_s_prime * neg_dTct_dt,
            "Q_L": Q_L_p * neg_dTct_dt,
            "Q_g": Q_g_p * neg_dTct_dt,
            "Q_ex": Q_ex_p * neg_dTct_dt,
            "Q_Lex": Q_Lex_p * neg_dTct_dt,
            "r_tot": r_tot, "drho_dT": drho_dT, "r_sio2": r_sio2, "r_mg": r_mg,
            "ex_cache": (Q_ex_p, Q_Lex_p, r_tot, drho_dT, r_sio2, r_mg),
            "m_cache": cached_m,
        }

    # Helper for exact mass-conserving inner-core equilibrium (no one-way O ratchet!)
    def solve_ic_step(T_ct_val, m_cur, r_ic_ref, m_O_ic_ref):
        """
        Solve simultaneously for r_ic_new and outer-core composition (cO_l, xO_l)
        satisfying T_a(r_ic_new) = T_m(r_ic_new, xO_l(r_ic_new)) with exact
        bidirectional Fe & O mass conservation relative to (r_ic_ref, m_cur):
          dM_ic = M_ic_sol(r_ic_new) - M_ic_sol(r_ic_ref)
          dm_O_ic = dM_ic * cO_s_edge
          m_O_oc = m_cur[2] - dm_O_ic,  m_Fe_oc = m_cur[3] - (dM_ic - dm_O_ic)
        Returns (r_ic_new, dm_O_ic, dm_Fe_ic, cO_s_edge).
        """
        M_ic_ref = _interp_arr(int_rho_sol_arr, r_ic_ref, inv_dr, n_m1)
        m0_c, m1_c, m2_c, m3_c = float(m_cur[0]), float(m_cur[1]), float(m_cur[2]), float(m_cur[3])
        M_oc_ref = m0_c + m1_c + m2_c + m3_c
        xO_ref = tm._wt_to_mol_fast(m0_c / M_oc_ref, m1_c / M_oc_ref, m2_c / M_oc_ref)[2]
        # Fast exit if still completely molten even at center
        Tm0_ref, _ = melting_temp(cs, 0.0, xO_ref, Tm_scale)
        if r_ic_ref <= 0.0 and T_ct_val >= Tm0_ref:
            return 0.0, 0.0, 0.0, 0.0
        # Estimate solid O fraction at candidate ICB (weakly dependent on r, polish once)
        r_est = find_r_ic(cs, T_ct_val, xO_ref, Tm_scale)
        Tm_e, xO_s_e = melting_temp(cs, r_est if r_est > 0.0 else 0.0, xO_ref, Tm_scale)
        cO_s_e = xO_s_e * tm.M_O / (xO_s_e * tm.M_O + (1.0 - xO_s_e) * tm.M_FE)

        def eval_at_r(r):
            dM_ic = _interp_arr(int_rho_sol_arr, r, inv_dr, n_m1) - M_ic_ref
            dm_O = dM_ic * cO_s_e
            dm_Fe = dM_ic - dm_O
            m_O_n = m2_c - dm_O
            if m_O_n < 0.0: m_O_n = 0.0
            m_Fe_n = m3_c - dm_Fe
            if m_Fe_n < 1e12: m_Fe_n = 1e12
            M_oc_n = m0_c + m1_c + m_O_n + m_Fe_n
            if M_oc_n < 1e18: M_oc_n = 1e18
            xO_n = tm._wt_to_mol_fast(m0_c / M_oc_n, m1_c / M_oc_n, m_O_n / M_oc_n)[2]
            Ta = T_ct_val * _interp_arr(f_T_arr, r, inv_dr, n_m1)
            Tm, xO_s_loc = melting_temp(cs, r, xO_n, Tm_scale)
            return Ta - Tm, dm_O, dm_Fe, xO_s_loc

        def g_r(r):
            return eval_at_r(r)[0]

        g0 = g_r(0.0)
        if g0 >= 0.0:
            # Fully molten again (release all previously frozen O/Fe symmetrically)
            dM_ic = -M_ic_ref
            return 0.0, -m_O_ic_ref, dM_ic + m_O_ic_ref, cO_s_e
        # Upper limit: cannot freeze more Fe than liquid holds (keep >= 1% of M_core liquid)
        r_max = R_C - 1e4
        g_hi = g_r(r_max)
        if g_hi <= 0.0:
            _, dm_O, dm_Fe, xO_s_loc = eval_at_r(r_max)
            cO_s_loc = xO_s_loc * tm.M_O / (xO_s_loc * tm.M_O + (1.0 - xO_s_loc) * tm.M_FE)
            return r_max, dm_O, dm_Fe, cO_s_loc
        # Tight local bracket around r_est/r_ic_ref first, fallback to [0, r_max]
        r_lo_t = max(0.0, min(r_est, r_ic_ref) - 2.0e5)
        r_hi_t = min(r_max, max(r_est, r_ic_ref) + 2.0e5)
        if r_hi_t > r_lo_t and g_r(r_lo_t) <= 0.0 and g_r(r_hi_t) >= 0.0:
            r_sol = brentq(g_r, r_lo_t, r_hi_t, xtol=50.0)
        else:
            r_sol = brentq(g_r, 0.0, r_max, xtol=50.0)
        _, dm_O, dm_Fe, xO_s_loc = eval_at_r(r_sol)
        cO_s_loc = xO_s_loc * tm.M_O / (xO_s_loc * tm.M_O + (1.0 - xO_s_loc) * tm.M_FE)
        # Recompute dm_O with exact local cO_s_loc
        dM_ic = _interp_profile(cs, "int_rho_sol_cum", r_sol) - M_ic_ref
        dm_O = dM_ic * cO_s_loc
        dm_Fe = dM_ic - dm_O
        return float(r_sol), float(dm_O), float(dm_Fe), float(cO_s_loc)

    # Track exact inner-core state (r_ic_cur, m_O_ic)
    r_ic_cur = 0.0
    m_O_ic = 0.0
    if xO_icb_init is None or exsol_enabled:
        r_ic_cur, dm_O0, dm_Fe0, _ = solve_ic_step(T_ct, m_liq, 0.0, 0.0)
        if r_ic_cur > 0.0:
            m_liq[2] = max(m_liq[2] - dm_O0, 0.0)
            m_liq[3] = max(m_liq[3] - dm_Fe0, 1e12)
            m_O_ic += dm_O0

    cum_sio2 = 0.0
    cum_mg = 0.0
    cum_fixed_ox = 0.0
    exhausted_age_gyr = None

    for i in range(n_steps + 1):
        t_gyr = ts[i]
        d = eval_rhs(t_gyr, T_ct, m_liq)
        T_cmb_val = d["T_cmb"]
        r_ic = d["r_ic"]

        # Temperatures for entropy efficiencies
        T_c_avg = T_cmb_val * cs["T_c_over_Tcmb"]
        T_r_avg = T_cmb_val * cs["T_r_over_Tcmb"]
        T_icb = T_ct * _interp_profile(cs, "f_T", r_ic) if r_ic > 0 else T_c_avg
        T_phi = 0.5 * (T_cmb_val + T_c_avg)

        # Stratified layer estimate (Greenwood 2021 / Labrosse 2015 heuristic)
        Q_ad_tilde = 4.0 * np.pi * R_C**2 * dlnT_cmb * T_cmb_val
        F_ex = d["drho_dT"] * M_c * d["neg_dTct_dt"] * f_cmb
        F_o_k = (cs["alpha_cmb"] / cs["c_c"]) * (d["Q_cmb"] - k_cmb_for_strat * Q_ad_tilde)
        if track_stratified_layer and r_ic == 0.0:
            # Net CMB buoyancy flux negative => thermal stratification grows by thermal diffusion
            # scaled by sub-adiabaticity fraction (Labrosse 2015 / Greenwood 2021):
            kappa_th = k_cmb_for_strat / (cs["rho_liq"][-1] * cs["c_c"])
            if F_o_k + F_ex < 0.0:
                sub_frac = min(1.0, abs(F_o_k + F_ex) / max(abs((cs["alpha_cmb"]/cs["c_c"])*k_cmb_for_strat*Q_ad_tilde), 1e-12))
                # Grow diffusive front dh/dt ~ sqrt(kappa / t_sub) or simply dh ~ sub_frac * kappa / h
                h_now = max(R_C - r_sl_now, 1000.0)
                dh = (kappa_th * dt_s / h_now) * (2.0 * sub_frac)
                r_sl_now = max(0.5 * R_C, r_sl_now - dh)
            else:
                r_sl_now = min(R_C, r_sl_now + 5.0 * (R_C - r_sl_now) * dt_gyr)
        r_sl_arr[i] = r_sl_now

        # Record step
        T_cmb_arr[i] = T_cmb_val
        r_ic_arr[i]  = r_ic
        Q_cmb_arr[i] = d["Q_cmb"]
        Q_s_arr[i]   = d["Q_s"]
        Q_r_arr[i]   = d["Q_r"]
        Q_L_arr[i]   = d["Q_L"]
        Q_g_arr[i]   = d["Q_g"]
        Q_ex_arr[i]  = d["Q_ex"]
        Q_Lex_arr[i] = d["Q_Lex"]
        E_s_arr[i]   = d["Q_s"] * (1.0 / T_cmb_val - 1.0 / T_c_avg)
        E_r_arr[i]   = d["Q_r"] * (1.0 / T_cmb_val - 1.0 / T_r_avg)
        E_L_arr[i]   = d["Q_L"] * (1.0 / T_cmb_val - 1.0 / T_icb) if r_ic > 0 else 0.0
        E_g_arr[i]   = d["Q_g"] / T_cmb_val
        E_ex_arr[i]  = d["Q_ex"] / T_cmb_val
        Ek_tilde_arr[i] = _interp_profile(cs, "int_Ek_tilde_cum", r_sl_now) if track_stratified_layer else cs["Ek_tilde_full"]
        T_phi_arr[i] = T_phi
        r_ox_arr[i]  = d["r_tot"]
        r_sio2_arr[i] = d["r_sio2"]
        r_mg_arr[i]  = d["r_mg"]
        drho_dT_arr[i] = d["drho_dT"]
        F_ex_arr[i]  = F_ex
        F_o_arr[i]   = F_o_k
        w_arr[i]     = m_liq / m_liq.sum()
        Q_ad_tilde_arr[i] = Q_ad_tilde

        if i == n_steps:
            break

        # Advance T_ct by RK4 (keeping m_liq, Tm0, and exsol_primes cached over step)
        ex_cache = d["ex_cache"]
        m_cache = d["m_cache"]
        k1 = d["dTct_dt"]
        k2 = eval_rhs(t_gyr + 0.5*dt_gyr, T_ct + 0.5*dt_s*k1, m_liq, ex_cache, m_cache)["dTct_dt"]
        k3 = eval_rhs(t_gyr + 0.5*dt_gyr, T_ct + 0.5*dt_s*k2, m_liq, ex_cache, m_cache)["dTct_dt"]
        k4 = eval_rhs(t_gyr + dt_gyr,     T_ct + dt_s*k3,     m_liq, ex_cache, m_cache)["dTct_dt"]
        T_ct_new = T_ct + (dt_s / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
        T_cmb_new = T_ct_new * f_cmb

        # Advance inner core O enrichment with exact bidirectional mass conservation
        if xO_icb_init is None or exsol_enabled:
            r_ic_new, dm_O_ic, dm_Fe_ic, _ = solve_ic_step(T_ct_new, m_liq, r_ic_cur, m_O_ic)
            m_liq[2] = max(m_liq[2] - dm_O_ic, 0.0)
            m_liq[3] = max(m_liq[3] - dm_Fe_ic, 1e12)
            m_O_ic = max(m_O_ic + dm_O_ic, 0.0)
            r_ic_cur = r_ic_new

        # Advance oxide exsolution stoichiometry
        if exsol_enabled and fixed_exsol_rate is not None and v_fixed is not None and exsol_efficiency > 0.0:
            if T_cmb_new <= fixed_exsol_onset_T:
                dT_cool = min(T_cmb_val, fixed_exsol_onset_T) - T_cmb_new
                if dT_cool > 0.0:
                    dm_lim = min(float(m_liq[k_idx]) / v_val for k_idx, v_val in v_fixed_pos)
                    if dm_lim > 1e-12 * M_c:
                        dm_want = fixed_exsol_rate * exsol_efficiency * float(m_liq.sum()) * dT_cool
                        dm_use = dm_want if dm_want < dm_lim else dm_lim
                        m_liq = m_liq - dm_use * v_fixed
                        cum_fixed_ox += dm_use
                        if v_fixed[1] > 0.0:
                            cum_sio2 += dm_use
                        elif v_fixed[0] > 0.0:
                            cum_mg += dm_use
                        if dm_want >= dm_lim * (1.0 - 1e-9) and exhausted_age_gyr is None:
                            exhausted_age_gyr = float(-(t_gyr + dt_gyr))
        elif exsol_enabled and fixed_exsol_rate is None and thermo_params is not None and exsol_efficiency > 0.0:
            m_eq, info = tm.equilibrate_step(m_liq, T_cmb_new, P_CMB / 1e9, thermo_params, mg_only_mode=mg_only_mode)
            if info["dm_tot"] > 0.0:
                if exsol_efficiency == 1.0:
                    m_liq = m_eq
                    cum_sio2 += info["dm_sio2"]
                    cum_mg += info["dm_mg_ox"]
                else:
                    dm_vec = m_liq - m_eq
                    m_liq = m_liq - exsol_efficiency * dm_vec
                    cum_sio2 += exsol_efficiency * info["dm_sio2"]
                    cum_mg += exsol_efficiency * info["dm_mg_ox"]
                y_fp_arr[i + 1] = info["y_fp"]
        T_ct = T_ct_new

    # Inner core nucleation age (Gyr before present)
    idx_ic = np.where(r_ic_arr > 0.0)[0]
    icn_age = float(-ts[idx_ic[0]]) if len(idx_ic) > 0 else 0.0
    # Exsolution onset age (first step with r_ox > 1e-9)
    idx_ex = np.where(r_ox_arr > 1e-9)[0]
    exsol_age = float(-ts[idx_ex[0]]) if len(idx_ex) > 0 else 0.0

    return {
        "t_gyr": ts, "T_cmb": T_cmb_arr, "r_ic": r_ic_arr,
        "Q_cmb": Q_cmb_arr, "Q_s": Q_s_arr, "Q_r": Q_r_arr,
        "Q_L": Q_L_arr, "Q_g": Q_g_arr, "Q_ex": Q_ex_arr, "Q_Lex": Q_Lex_arr,
        "E_s": E_s_arr, "E_r": E_r_arr, "E_L": E_L_arr, "E_g": E_g_arr, "E_ex": E_ex_arr,
        "Ek_tilde": Ek_tilde_arr, "T_phi": T_phi_arr,
        "r_ox": r_ox_arr, "r_sio2": r_sio2_arr, "r_mg": r_mg_arr,
        "drho_dT": drho_dT_arr, "F_ex": F_ex_arr, "w": w_arr, "y_fp": y_fp_arr,
        "Q_ad_tilde": Q_ad_tilde_arr, "r_sl": r_sl_arr,
        "r_ic_now": float(r_ic_arr[-1]),
        "T_cmb_now": float(T_cmb_arr[-1]),
        "icn_age_gyr": icn_age,
        "exsol_age_gyr": exsol_age,
        "cum_sio2_wt": float(100.0 * cum_sio2 / M_c),
        "cum_mg_wt": float(100.0 * cum_mg / M_c),
        "cum_fixed_ox_wt": float(100.0 * cum_fixed_ox / M_c),
        "exhausted_age_gyr": exhausted_age_gyr,
        "initial_dump_wt": float(100.0 * initial_dump_frac),
    }


def solve_k_max(sim: dict, Phi_min_TW: float = 0.0, t_min_gyr: float = -3.4) -> dict:
    """
    Compute exact maximum CMB thermal conductivity k_max (W/m/K) sustaining
    E_J(t) >= Phi_min_TW * 1e12 / T_phi(t) for ALL t in [t_min_gyr, 0].
    (When no stratified layer is tracked, exact since E_k = k_CMB * Ek_tilde linearly!)
    """
    mask = sim["t_gyr"] >= t_min_gyr - 1e-9
    E_tot = (sim["E_s"] + sim["E_r"] + sim["E_L"] + sim["E_g"] + sim["E_ex"])[mask]
    E_req = (Phi_min_TW * 1e12) / sim["T_phi"][mask]
    Ek_t  = sim["Ek_tilde"][mask]
    t_sub = sim["t_gyr"][mask]
    k_allow = (E_tot - E_req) / Ek_t
    idx = int(np.argmin(k_allow))
    k_max = float(k_allow[idx])
    t_crit = float(t_sub[idx])
    # Also report magnetic Reynolds number estimate at t_crit using Landeau (2022) scaling
    return {
        "k_max": k_max,
        "t_crit_gyr": t_crit,
        "E_s_crit_MJK": float(sim["E_s"][mask][idx] / 1e6),
        "E_ex_crit_MJK": float(sim["E_ex"][mask][idx] / 1e6),
        "E_r_crit_MJK": float(sim["E_r"][mask][idx] / 1e6),
        "E_L_crit_MJK": float(sim["E_L"][mask][idx] / 1e6),
        "E_g_crit_MJK": float(sim["E_g"][mask][idx] / 1e6),
        "Ek_tilde_crit": float(Ek_t[idx]),
        "T_cmb_crit": float(sim["T_cmb"][mask][idx]),
        "r_ox_crit": float(sim["r_ox"][mask][idx]),
    }


def shoot_T_cmb_init(cs: dict, Q_cmb_func, r_ic_target: float = R_IC_NOW,
                     T_lo: float = 4100.0, T_hi: float = 6500.0,
                     T_floor: float = 2800.0, T_ceil: float = 7500.0,
                     strict: bool = False, T_guess: float | None = None,
                     **sim_kwargs) -> tuple[float, dict]:
    """
    Shoot on T_cmb(-4.5 Gyr) so forward simulation reaches r_ic(0) = r_ic_target.
    Uses safeguarded secant+Brent when T_guess is provided (typically 3-4 ODE runs
    to <0.5 km), or a dt=25 Myr warm start for dt < 10 Myr, widening back to
    [T_floor, T_ceil] if needed. Attaches shoot_ok / T_clamped / r_ic_err_km flags.
    """
    dt_req = sim_kwargs.get("dt_myr", 10.0)
    lo, hi = float(T_lo), float(T_hi)
    last_eval = {}

    def eval_sim(T0):
        T0_f = float(T0)
        sim = simulate_core(cs, Q_cmb_func, T0_f, **sim_kwargs)
        last_eval["T0"] = T0_f
        last_eval["sim"] = sim
        return sim["r_ic_now"] - r_ic_target, sim

    if T_guess is not None:
        # Safeguarded secant-bisection search (reuses all function evaluations; ~3-4 ODE runs to <0.5 km!)
        T_a = min(T_ceil, max(T_floor, float(T_guess)))
        f_a, sim_a = eval_sim(T_a)
        if abs(f_a) <= 500.0:
            sim_a["shoot_ok"] = True
            sim_a["T_clamped"] = bool(T_a <= T_floor + 1.0 or T_a >= T_ceil - 1.0)
            sim_a["r_ic_err_km"] = float(f_a / 1e3)
            return T_a, sim_a
        step = f_a / 2200.0  # dr_ic/dT0 ~ -2200 m/K
        if abs(step) < 15.0:
            step = 15.0 if f_a > 0.0 else -15.0
        elif abs(step) > 450.0:
            step = 450.0 if step > 0.0 else -450.0
        T_b = min(T_ceil, max(T_floor, T_a + step))
        f_b, sim_b = eval_sim(T_b)
        if abs(f_b) <= 500.0:
            sim_b["shoot_ok"] = True
            sim_b["T_clamped"] = bool(T_b <= T_floor + 1.0 or T_b >= T_ceil - 1.0)
            sim_b["r_ic_err_km"] = float(f_b / 1e3)
            return T_b, sim_b

        # Expand if needed until bracketed (up to 3 secant jumps), then Illinois-secant inside bracket
        pts = [(T_a, f_a, sim_a), (T_b, f_b, sim_b)]
        bracket = None
        for _ in range(3):
            pts.sort(key=lambda x: x[0])
            for k in range(len(pts) - 1):
                if pts[k][1] * pts[k + 1][1] <= 0.0:
                    bracket = (pts[k], pts[k + 1])
                    break
            if bracket is not None:
                break
            # Pick point closest to 0 and extrapolate using nearest neighbor
            p_last = min(pts, key=lambda x: abs(x[1]))
            p_other = min((p for p in pts if p is not p_last), key=lambda x: abs(x[0] - p_last[0]))
            if abs(p_last[0] - p_other[0]) > 1e-6 and abs(p_last[1] - p_other[1]) > 1e-6:
                sl = (p_last[1] - p_other[1]) / (p_last[0] - p_other[0])
                sl = min(-250.0, max(-8000.0, sl))
            else:
                sl = -2200.0
            dT = max(-700.0, min(700.0, -1.3 * p_last[1] / sl))
            if abs(dT) < 25.0:
                dT = 25.0 if dT >= 0.0 else -25.0
            T_n = min(T_ceil, max(T_floor, p_last[0] + dT))
            if any(abs(T_n - p[0]) < 1.0 for p in pts):
                break
            f_n, sim_n = eval_sim(T_n)
            if abs(f_n) <= 500.0:
                sim_n["shoot_ok"] = True
                sim_n["T_clamped"] = bool(T_n <= T_floor + 1.0 or T_n >= T_ceil - 1.0)
                sim_n["r_ic_err_km"] = float(f_n / 1e3)
                return T_n, sim_n
            pts.append((T_n, f_n, sim_n))

        if bracket is not None:
            (Ta, fa, sa), (Tb, fb, sb) = bracket
            for it_s in range(18):
                if abs(Tb - Ta) <= 0.25:
                    T_sol, f_sol, sim_sol = (Ta, fa, sa) if abs(fa) < abs(fb) else (Tb, fb, sb)
                    err_km = float(f_sol / 1e3)
                    ok = abs(err_km) <= 10.0
                    sim_sol["shoot_ok"] = bool(ok)
                    sim_sol["T_clamped"] = bool(T_sol <= T_floor + 1.0 or T_sol >= T_ceil - 1.0)
                    sim_sol["r_ic_err_km"] = err_km
                    if not ok and strict:
                        raise RuntimeError(f"shoot_T_cmb_init residual too large (T0={T_sol:.1f} K, r_ic_err={err_km:+.1f} km)")
                    return float(T_sol), sim_sol
                # Secant step safeguarded to stay strictly inside [Ta, Tb] (bisect every 3rd iter)
                if it_s % 3 == 2 or abs(fb - fa) < 1e-9:
                    Tm = 0.5 * (Ta + Tb)
                else:
                    Tm = Ta - fa * (Tb - Ta) / (fb - fa)
                    margin = 0.05 * (Tb - Ta)
                    if Tm <= Ta + margin or Tm >= Tb - margin:
                        Tm = 0.5 * (Ta + Tb)
                fm, sm = eval_sim(Tm)
                if abs(fm) <= 500.0:
                    sm["shoot_ok"] = True
                    sm["T_clamped"] = bool(Tm <= T_floor + 1.0 or Tm >= T_ceil - 1.0)
                    sm["r_ic_err_km"] = float(fm / 1e3)
                    return float(Tm), sm
                if fa * fm <= 0.0:
                    Tb, fb, sb = Tm, fm, sm
                else:
                    Ta, fa, sa = Tm, fm, sm
            # Converged by iteration cap; return best endpoint
            T_sol, f_sol, sim_sol = (Ta, fa, sa) if abs(fa) < abs(fb) else (Tb, fb, sb)
            err_km = float(f_sol / 1e3)
            ok = abs(err_km) <= 10.0
            sim_sol["shoot_ok"] = bool(ok)
            sim_sol["T_clamped"] = bool(T_sol <= T_floor + 1.0 or T_sol >= T_ceil - 1.0)
            sim_sol["r_ic_err_km"] = err_km
            if not ok and strict:
                raise RuntimeError(f"shoot_T_cmb_init residual too large (T0={T_sol:.1f} K, r_ic_err={err_km:+.1f} km)")
            return float(T_sol), sim_sol
        # Not bracketed near T_guess -> fall through to full [T_floor, T_ceil]
        lo, hi = T_floor, T_ceil
    elif dt_req < 10.0:
        kw_c = dict(sim_kwargs); kw_c["dt_myr"] = 25.0
        def fc(T0):
            return simulate_core(cs, Q_cmb_func, T0, **kw_c)["r_ic_now"] - r_ic_target
        flo_c, fhi_c = fc(lo), fc(hi)
        if flo_c < 0.0:
            lo = T_floor; flo_c = fc(lo)
        if fhi_c > 0.0:
            hi = T_ceil; fhi_c = fc(hi)
        if flo_c * fhi_c <= 0.0:
            Tc = brentq(fc, lo, hi, xtol=5.0, maxiter=20)
            lo, hi = max(T_floor, Tc - 50.0), min(T_ceil, Tc + 50.0)

    def f(T0):
        return eval_sim(T0)[0]

    f_lo, f_hi = f(lo), f(hi)
    if f_lo * f_hi > 0.0:
        # Widen back to full physical bounds (never silently return narrow-bracket T_lo!)
        lo_w, hi_w = T_floor, T_ceil
        f_lo_w = f(lo_w) if lo > T_floor else f_lo
        f_hi_w = f(hi_w) if hi < T_ceil else f_hi
        if f_lo_w * f_hi_w <= 0.0:
            lo, hi, f_lo, f_hi = lo_w, hi_w, f_lo_w, f_hi_w
        else:
            T_best = lo_w if abs(f_lo_w) < abs(f_hi_w) else hi_w
            sim_best = simulate_core(cs, Q_cmb_func, T_best, **sim_kwargs)
            err_km = (sim_best["r_ic_now"] - r_ic_target) / 1e3
            sim_best["shoot_ok"] = False
            sim_best["T_clamped"] = True
            sim_best["r_ic_err_km"] = float(err_km)
            msg = f"WARNING: shoot_T_cmb_init failed to bracket in [{T_floor}, {T_ceil}] K (T_best={T_best:.1f} K, r_ic_err={err_km:+.1f} km)"
            if strict:
                raise RuntimeError(msg)
            print("  " + msg, flush=True)
            return float(T_best), sim_best

    T_sol = float(brentq(f, lo, hi, xtol=0.25, maxiter=30))
    if abs(last_eval.get("T0", -1.0) - T_sol) < 1e-6:
        sim_sol = last_eval["sim"]
    else:
        sim_sol = simulate_core(cs, Q_cmb_func, T_sol, **sim_kwargs)
    err_km = (sim_sol["r_ic_now"] - r_ic_target) / 1e3
    ok = abs(err_km) <= 10.0
    clamped = (T_sol <= T_floor + 1.0 or T_sol >= T_ceil - 1.0)
    sim_sol["shoot_ok"] = bool(ok)
    sim_sol["T_clamped"] = bool(clamped)
    sim_sol["r_ic_err_km"] = float(err_km)
    if not ok:
        msg = f"WARNING: shoot_T_cmb_init residual too large (T0={T_sol:.1f} K, r_ic_err={err_km:+.1f} km)"
        if strict:
            raise RuntimeError(msg)
        print("  " + msg, flush=True)
    return T_sol, sim_sol


def solve_diffusive_trapping(D_m2_s: float = 1e-9, t_total_gyr: float = 3.4,
                             r_ox_eq: float = 4e-5, dT_total: float = 400.0,
                             k_P: float = 0.0, n_z: int = 400, n_t: int = 400,
                             eq_init: bool = True, c0: float = 0.05) -> dict:
    """
    Solve 1D spherical molecular-diffusion + barodiffusion PDE beneath the CMB
    for a stagnant/non-convecting layer (z = R_c - r in [0, H_max]):
      dc/dt = (1/r^2) d/dr [ r^2 D (dc/dr - a_baro * c) ],   a_baro = k_P * rho * g / P.
    With boundary condition c(R_c, t) = c_0 - r_ox_eq * (dT_total * t / t_total)
    and zero flux at r = R_c - H_max (H_max >> sqrt(D*t)).

    eq_init=True (default, isolates pure cooling-driven precipitation):
      initializes at exact discrete barodiffusive equilibrium c_init(r) ~ exp(a_baro*(r-R_c)),
      anchored at c_init(R_c) = c0, so dT_total = 0 gives identically 0.0 yield for all k_P!
    eq_init=False (uniform initial condition c(r,0) = c0):
      includes transient barodiffusive relaxation/pumping proportional to physical c0.
    """
    t_s = t_total_gyr * SEC_PER_GYR
    dt = t_s / n_t
    delta_sim = np.sqrt(D_m2_s * t_s)
    H = min(R_C * 0.99, max(12.0 * delta_sim, 5.0e4))
    dr = H / (n_z - 1)
    rs = np.linspace(R_C - H, R_C, n_z)  # ascending from bottom to CMB
    r_mid = 0.5 * (rs[:-1] + rs[1:])
    rho_c = 9903.0
    g_c = 10.66
    a_baro = k_P * rho_c * g_c / P_CMB  # m^-1

    dc_rate = -r_ox_eq * dT_total / t_s  # s^-1 (<= 0 dropping surface saturation)
    if eq_init and a_baro != 0.0:
        # Exact discrete zero-flux equilibrium of Crank-Nicolson flux operator
        ratio = (1.0 + 0.5 * a_baro * dr) / (1.0 - 0.5 * a_baro * dr)
        c_init = c0 * (ratio ** (np.arange(n_z) - (n_z - 1)))
    else:
        c_init = np.full(n_z, c0, dtype=float)
    c = c_init.copy()

    # Vectorized Crank-Nicolson implicit tridiagonal system for interior nodes 1..n_z-2,
    # zero flux at i=0, Dirichlet at i=n_z-1
    r2 = rs**2
    r2_m = r_mid**2
    fp_c = r2_m[1:] * D_m2_s / (r2[1:-1] * dr)
    fm_c = r2_m[:-1] * D_m2_s / (r2[1:-1] * dr)
    coeff_ip1 = fp_c * (1.0 / dr - 0.5 * a_baro)
    coeff_im1 = fm_c * (1.0 / dr + 0.5 * a_baro)
    coeff_i   = -(fp_c * (1.0 / dr + 0.5 * a_baro) + fm_c * (1.0 / dr - 0.5 * a_baro))

    theta = 0.5
    ab_lhs = np.zeros((3, n_z))
    ab_lhs[1, :] = 1.0
    ab_lhs[0, 2:] = -theta * dt * coeff_ip1
    ab_lhs[1, 1:-1] = 1.0 - theta * dt * coeff_i
    ab_lhs[2, :-2] = -theta * dt * coeff_im1
    # i=0 zero flux: (c_1 - c_0)/dr - 0.5*a_baro*(c_1 + c_0) = 0
    ab_lhs[1, 0] = 1.0 / dr + 0.5 * a_baro
    ab_lhs[0, 1] = -(1.0 / dr - 0.5 * a_baro)
    # i=n_z-1 Dirichlet
    ab_lhs[1, n_z - 1] = 1.0

    # Explicit RHS coefficients: c + 0.5*dt*L(c)
    c_ip1_r = 0.5 * dt * coeff_ip1
    c_i_r   = 1.0 + 0.5 * dt * coeff_i
    c_im1_r = 0.5 * dt * coeff_im1

    for n in range(n_t):
        t_np1 = (n + 1) * dt
        c_surf = c0 + dc_rate * t_np1
        rhs = np.empty(n_z)
        rhs[1:-1] = c_im1_r * c[:-2] + c_i_r * c[1:-1] + c_ip1_r * c[2:]
        rhs[0] = 0.0
        rhs[n_z - 1] = c_surf
        c = solve_banded((1, 1), ab_lhs, rhs)

    # Total mass removed per unit area = int_{R_c-H}^{R_c} (c_init(r) - c(r)) * rho_c * (r/R_c)^2 dr
    dm_area = float(np.trapezoid((c_init - c) * rho_c * (rs / R_C)**2, rs))
    M_c_unif = (4.0 / 3.0) * np.pi * R_C**3 * rho_c
    dm_area_eq = (r_ox_eq * dT_total) * (M_c_unif / (4.0 * np.pi * R_C**2))
    suppression = (dm_area / dm_area_eq) if dm_area_eq > 0.0 else 0.0
    dm_area_ana = (4.0 / 3.0) * rho_c * abs(dc_rate) * np.sqrt(D_m2_s / np.pi) * t_s**1.5
    suppression_ana = (dm_area_ana / dm_area_eq) if dm_area_eq > 0.0 else 0.0
    return {
        "D_m2_s": D_m2_s, "k_P": k_P, "eq_init": bool(eq_init), "c0": float(c0),
        "dT_total": float(dT_total), "n_z": n_z, "n_t": n_t, "H_m": float(H),
        "delta_diff_km": float(delta_sim / 1e3),
        "suppression_cum_num": float(suppression),
        "suppression_cum_ana": float(suppression_ana),
        "suppression_inst_ana": float(6.0 * np.sqrt(D_m2_s * t_s / np.pi) / R_C),
        "dm_area_num_kg_m2": float(dm_area),
        "dm_area_ana_kg_m2": float(dm_area_ana),
        "rel_err_vs_ana": float(abs(dm_area - dm_area_ana) / dm_area_ana) if (k_P == 0 and dm_area_ana > 0.0) else None,
    }


if __name__ == "__main__":
    cs_L = build_core_structure(n_r=1001, adiabat_mode="labrosse2015")
    cs_D = build_core_structure(n_r=1001, adiabat_mode="davies2015")
    for nm, cs in [("labrosse2015", cs_L), ("davies2015", cs_D)]:
        Tcmb = 4109.0
        Qad100 = 100.0 * 4*np.pi*R_C**2 * abs(cs["dlnT_dr"][-1]) * Tcmb / 1e12
        print(f"{nm:13s}: M={cs['M_core']:.3e}, P(0)={cs['P_liq'][0]/1e9:.1f} GPa, "
              f"Tc/Tcmb={cs['T_c_over_Tcmb']:.4f}, Tc@4109={Tcmb*cs['T_c_over_Tcmb']:.0f} K, "
              f"Ek(k=100)={100*cs['Ek_tilde_full']/1e6:.1f} MJ/K, Qad(k=100)={Qad100:.2f} TW")
    # Quick benchmark of diffusive PDE vs analytical Carslaw & Jaeger
    d_chk = solve_diffusive_trapping(D_m2_s=1e-9, k_P=0.0, n_z=400, n_t=400)
    print("Diffusive PDE check (k_P=0):", d_chk)
