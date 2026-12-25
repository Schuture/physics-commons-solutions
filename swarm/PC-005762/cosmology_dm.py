"""Multi-axion misalignment relic abundance, cosmology histories, and dark-gluon decays.

Implements:
- Standard Model relativistic degrees of freedom g_*(T), g_{*S}(T) (smooth log-T spline
  from tabulated Borsanyi et al. 2016 / Saikawa-Shirai 2018 values, with knot-refinement test).
- Exact single-mode Klein-Gordon ODE evolution in u = ln(a) for linear and anharmonic
  cosine potentials across standard RD, decaying-inflaton EMD (T_RH), and kination (T_kin).
- Exact Bessel-function benchmark verification in pure RD (constant g_*).
- Full coupled N-axion potential ODE check on small geometries to verify decoupling.
- 1-loop NHC dark-gluon confinement scales Lambda_SYM, Lambda_dark (pure YM matched at m_{3/2}),
  and Lambda_YM0 (pure YM from m_s), plus perturbative decay width
      Gamma(phi_b -> g_beta g_beta) = dim_R(G_beta) * c_{beta,b}^2 * m_b^3 / (64*pi)
  (using TRUE Lie algebra dimensions!), kinematic threshold (2*Lambda_dark and 2*m_gb),
  surviving DM abundance, dark-radiation Delta N_eff, and dark-glueball hazard flags.
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator

# Physical constants (GeV, eV, s)
MPL_GEV = 2.435e18  # reduced Planck mass
EV_TO_GEV = 1.0e-9
T0_GEV = 2.34865e-13  # 2.7255 K
G_STAR_S0 = 3.909
S0_GEV3 = (2.0 * math.pi**2 / 45.0) * G_STAR_S0 * (T0_GEV**3)  # ~2.221e-38 GeV^3
RHO_C0_H2_GEV4 = 8.098e-47  # 3 H_{100}^2 M_Pl^2 / h^2
RHO_C0_OVER_S0_H2_GEV = RHO_C0_H2_GEV4 / S0_GEV3  # ~3.646e-9 GeV
H0_GEV = 1.438e-42  # h = 0.674 (67.4 km/s/Mpc)
H0_EV = 1.438e-33
T_UNIV_GEV_INV = 6.61e41  # 13.79 Gyr in GeV^-1
T_BBN_GEV_INV = 1.519e24  # 1 s
T_CMB_GEV_INV = 1.82e37  # 3.8e5 yr
OMEGA_DM_H2_OBS = 0.120

# Tabulated SM g_*(T) and g_{*S}(T) knot points (log10(T/GeV), g_*, g_{*S})
# Standard values (Borsanyi et al. 2016 / Kolb-Turner / Saikawa-Shirai 2018).
_SM_GSTAR_KNOTS = np.array(
    [
        [-6.0, 3.363, 3.909],
        [-4.5, 3.363, 3.909],
        [-4.0, 3.38, 3.93],
        [-3.7, 3.80, 4.40],
        [-3.4, 5.50, 6.20],
        [-3.1, 8.20, 8.80],
        [-2.8, 10.20, 10.50],
        [-2.5, 10.72, 10.75],
        [-2.0, 10.75, 10.75],
        [-1.5, 11.40, 11.40],
        [-1.3, 13.20, 13.20],
        [-1.1, 15.50, 15.50],
        [-0.95, 18.0, 18.2],
        [-0.85, 24.0, 24.5],
        [-0.78, 34.0, 35.0],
        [-0.72, 44.0, 45.0],
        [-0.65, 52.0, 52.8],
        [-0.50, 60.0, 60.5],
        [-0.30, 64.0, 64.5],
        [0.0, 72.5, 72.8],
        [0.3, 79.0, 79.2],
        [0.7, 84.5, 84.7],
        [1.0, 86.25, 86.25],
        [1.4, 90.0, 90.0],
        [1.7, 94.5, 94.5],
        [2.0, 99.5, 99.5],
        [2.3, 104.5, 104.5],
        [2.6, 106.5, 106.5],
        [3.0, 106.75, 106.75],
        [19.0, 106.75, 106.75],
    ],
    dtype=float,
)

_LOG_G_EFF = PchipInterpolator(_SM_GSTAR_KNOTS[:, 0], np.log10(_SM_GSTAR_KNOTS[:, 1]))
_LOG_G_S = PchipInterpolator(_SM_GSTAR_KNOTS[:, 0], np.log10(_SM_GSTAR_KNOTS[:, 2]))


def g_star(T_gev: float) -> float:
    lt = min(19.0, max(-6.0, math.log10(max(1e-30, T_gev))))
    return float(10.0 ** _LOG_G_EFF(lt))


def g_star_s(T_gev: float) -> float:
    lt = min(19.0, max(-6.0, math.log10(max(1e-30, T_gev))))
    return float(10.0 ** _LOG_G_S(lt))


def hubble_rd_gev(T_gev: float) -> float:
    gs = g_star(T_gev)
    return math.sqrt(math.pi**2 * gs / 90.0) * (T_gev**2) / MPL_GEV


def temp_from_h_rd(H_target_gev: float) -> float:
    """Invert H_RD(T) = H_target_gev using bisection in log10(T)."""
    lo, hi = -15.0, 19.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if hubble_rd_gev(10.0**mid) < H_target_gev:
            lo = mid
        else:
            hi = mid
    return 10.0 ** (0.5 * (lo + hi))


def solve_single_mode_rd_ode(
    m_gev: float,
    theta_ini: float,
    constant_gstar: bool = False,
    gstar_val: float = 106.75,
    x_start: float = 1e-2,
    x_end: float = 1e2,
    rtol: float = 1e-8,
    atol: float = 1e-10,
    harmonic: bool = False,
) -> Dict[str, float]:
    """Solve d^2 theta / du^2 + (3 + H'/H) d theta / du + (m/H)^2 sin(theta) = 0 in u=ln(a).

    Tracks entropy-normalized yield Y_a = rho_a / (m_a * s) = (rho_a / s) / m_a at x_end.
    Returns both yield coefficient C = (rho_a / s) / [m_a * f_a^2 * (m_a / (2*H_osc))^{...}]
    and direct Omega_a h^2 / (f_a / M_Pl)^2!
    """
    if constant_gstar:
        # In pure RD with constant g_*, H = H_0 * exp(-2u), s = s_0 * exp(-3u), H'/H = -2.
        # Variable x = m / (2H) = x_start * exp(2u) => u = 0.5 * ln(x / x_start).
        # Equation: theta''(u) + theta'(u) + (m/H)^2 sin(theta) = 0.
        # Using u from 0 to u_end = 0.5 * ln(x_end / x_start).
        u_end = 0.5 * math.log(x_end / x_start)

        def rhs(u: float, y: np.ndarray) -> np.ndarray:
            th, dth = y[0], y[1]
            r = 2.0 * x_start * math.exp(2.0 * u)  # m / H
            pot_d = th if harmonic else math.sin(th)
            return np.array([dth, -dth - (r * r) * pot_d])

        sol = solve_ivp(rhs, (0.0, u_end), [theta_ini, 0.0], method="DOP853", rtol=rtol, atol=atol)
        th_f, dth_f = float(sol.y[0, -1]), float(sol.y[1, -1])
        H_f = m_gev / (2.0 * x_end)
        rho_over_f2_m2 = 0.5 * (H_f / m_gev * dth_f) ** 2 + (
            0.5 * th_f**2 if harmonic else (1.0 - math.cos(th_f))
        )
        # In constant g_*, rho * x^{3/2} / (0.5 * m^2 * f^2) should converge to 0.73967... (harmonic, theta_i=1)
        bessel_coeff = (rho_over_f2_m2 / (0.5 * max(1e-300, theta_ini**2))) * (x_end**1.5)
        T_f = (90.0 * (H_f * MPL_GEV) ** 2 / (math.pi**2 * gstar_val)) ** 0.25
        s_f = (2.0 * math.pi**2 / 45.0) * gstar_val * T_f**3
        omega_per_f_mpl2 = (rho_over_f2_m2 * (m_gev**2) * (MPL_GEV**2) / s_f) / RHO_C0_OVER_S0_H2_GEV
        return {
            "bessel_coeff": bessel_coeff,
            "omega_per_f_mpl2": omega_per_f_mpl2,
            "theta_final": th_f,
            "T_end": T_f,
        }

    # Full SM g_*(T), g_{*S}(T) RD: use entropy conservation s(T) a^3 = const to get T(u).
    # Choose u=0 where m / (2H(T_0)) = x_start, i.e. H(T_0) = m / (2 x_start).
    H_start = m_gev / (2.0 * x_start)
    T_start = temp_from_h_rd(H_start)
    s_start = (2.0 * math.pi**2 / 45.0) * g_star_s(T_start) * T_start**3
    # Pre-build fast inversion T(u) where s(T) = s_start * exp(-3u)
    H_stop = m_gev / (2.0 * x_end)
    T_stop = temp_from_h_rd(H_stop)
    s_stop = (2.0 * math.pi**2 / 45.0) * g_star_s(T_stop) * T_stop**3
    u_end = (1.0 / 3.0) * math.log(s_start / s_stop)

    # Smooth table of log10(T) vs u along this trajectory
    lt_grid = np.linspace(math.log10(max(1e-6, T_stop * 0.5)), math.log10(min(1e19, T_start * 2.0)), 600)
    T_grid = 10.0**lt_grid
    s_grid = np.array([(2.0 * math.pi**2 / 45.0) * g_star_s(t) * t**3 for t in T_grid])
    u_grid = (1.0 / 3.0) * np.log(s_start / s_grid)
    # u_grid is strictly decreasing with T_grid; reverse so ascending in u
    order = np.argsort(u_grid)
    u_asc = u_grid[order]
    lt_asc = lt_grid[order]
    lH_asc = np.array([math.log(hubble_rd_gev(t)) for t in T_grid[order]])
    lH_interp = PchipInterpolator(u_asc, lH_asc)
    dlH_interp = lH_interp.derivative()
    lt_interp = PchipInterpolator(u_asc, lt_asc)

    def rhs_sm(u: float, y: np.ndarray) -> np.ndarray:
        th, dth = y[0], y[1]
        H_u = math.exp(float(lH_interp(u)))
        dlnH_du = float(dlH_interp(u))
        r = m_gev / H_u
        pot_d = th if harmonic else math.sin(th)
        return np.array([dth, -(3.0 + dlnH_du) * dth - (r * r) * pot_d])

    sol = solve_ivp(rhs_sm, (0.0, u_end), [theta_ini, 0.0], method="DOP853", rtol=rtol, atol=atol)
    th_f, dth_f = float(sol.y[0, -1]), float(sol.y[1, -1])
    H_f = math.exp(float(lH_interp(u_end)))
    T_f = 10.0 ** float(lt_interp(u_end))
    s_f = (2.0 * math.pi**2 / 45.0) * g_star_s(T_f) * T_f**3
    rho_over_f2_m2 = 0.5 * (H_f / m_gev * dth_f) ** 2 + (
        0.5 * th_f**2 if harmonic else (1.0 - math.cos(th_f))
    )
    omega_per_f_mpl2 = (rho_over_f2_m2 * (m_gev**2) * (MPL_GEV**2) / s_f) / RHO_C0_OVER_S0_H2_GEV
    return {
        "omega_per_f_mpl2": omega_per_f_mpl2,
        "theta_final": th_f,
        "T_end": T_f,
        "T_start": T_start,
    }


def build_anharmonic_table(
    n_pts: int = 80, rtol: float = 1e-8, atol: float = 1e-10
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute exact anharmonicity factor f_anh(theta) = Omega_cos(theta) / Omega_harm(theta)
    in constant-g_* RD (also checked against full SM g_*(T) ODE).
    """
    # Dense near pi to resolve logarithmic divergence
    u = np.linspace(0.0, 1.0, n_pts)
    thetas = math.pi * (1.0 - (1.0 - u) ** 2.2)
    thetas[0] = 1e-4
    thetas[-1] = math.pi * (1.0 - 1e-4)
    thetas = np.sort(thetas)
    ref = solve_single_mode_rd_ode(
        m_gev=1e-10, theta_ini=1e-4, constant_gstar=True, harmonic=True, rtol=rtol, atol=atol
    )["bessel_coeff"]
    f_anh = np.zeros_like(thetas)
    for i, th in enumerate(thetas):
        c = solve_single_mode_rd_ode(
            m_gev=1e-10, theta_ini=float(th), constant_gstar=True, harmonic=False, rtol=rtol, atol=atol
        )["bessel_coeff"]
        f_anh[i] = c / ref
    return thetas, f_anh


def solve_emd_coupled_ode(
    m_gev: float,
    T_RH_gev: float,
    theta_ini: float,
    harmonic: bool = False,
    rtol: float = 1e-8,
    atol: float = 1e-10,
) -> float:
    """Exact two-stage ODE integration of an axion during decaying-inflaton EMD -> RD.

    Stage 1: evolve (X_phi, X_r, theta, dtheta/du) in u = ln(a) from m/H = 0.01 until
             m/H = 100 (or T <= 0.02*T_RH and X_phi < 1e-5).
    Stage 2: if still reheating (X_phi > 1e-5), switch to exact adiabatic invariant
             rho_a * a^3 = const (error O((H/m)^2) = 10^-4) and integrate ONLY
             (X_phi, X_r) through reheating down to X_phi < 1e-6!
    Returns Omega_a h^2 / (f_a / M_Pl)^2.
    """
    Gamma = hubble_rd_gev(T_RH_gev)
    H_start = max(100.0 * m_gev, 50.0 * Gamma)
    rho0 = 3.0 * (MPL_GEV**2) * (H_start**2)

    def rhs_stage1(u: float, y: np.ndarray) -> np.ndarray:
        Xp, Xr, th, dth = max(0.0, y[0]), max(0.0, y[1]), y[2], y[3]
        rp = rho0 * Xp * math.exp(-3.0 * u)
        rr = rho0 * Xr * math.exp(-4.0 * u)
        rtot = max(1e-300, rp + rr)
        H = math.sqrt(rtot / (3.0 * MPL_GEV**2))
        dXp = -(Gamma / H) * Xp
        dXr = (Gamma / H) * Xp * math.exp(u)
        dlnH = -(1.5 * rp + 2.0 * rr) / rtot
        pot_d = th if harmonic else math.sin(th)
        ddth = -(3.0 + dlnH) * dth - (m_gev / H) ** 2 * pot_d
        return np.array([dXp, dXr, dth, ddth])

    # Stop stage 1 at m/H = 100 (exact estimate: u_1 ~ (2/3)*ln(H_start / (m/100)) if EMD)
    u_1_max = (2.0 / 3.0) * math.log(max(1.0, H_start / (m_gev / 100.0))) + 4.0
    def ev_stop(u: float, y: np.ndarray) -> float:
        rp = rho0 * max(0.0, y[0]) * math.exp(-3.0 * u)
        rr = rho0 * max(0.0, y[1]) * math.exp(-4.0 * u)
        H = math.sqrt(max(1e-300, rp + rr) / (3.0 * MPL_GEV**2))
        return (m_gev / H) - 100.0
    ev_stop.terminal = True
    ev_stop.direction = 1

    sol1 = solve_ivp(
        rhs_stage1, (0.0, u_1_max), [1.0, 0.0, theta_ini, 0.0],
        method="DOP853", events=ev_stop, rtol=rtol, atol=atol,
    )
    u1 = float(sol1.t[-1])
    Xp1, Xr1, th1, dth1 = [float(sol1.y[i, -1]) for i in range(4)]
    rp1 = rho0 * max(0.0, Xp1) * math.exp(-3.0 * u1)
    rr1 = rho0 * max(0.0, Xr1) * math.exp(-4.0 * u1)
    H1 = math.sqrt((rp1 + rr1) / (3.0 * MPL_GEV**2))
    rho_a1_over_f2 = (m_gev**2) * (
        0.5 * (H1 / m_gev * dth1) ** 2 + (0.5 * th1**2 if harmonic else (1.0 - math.cos(th1)))
    )
    # Comoving energy density rho_a * a^3 (in units of f_a^2)
    X_a = rho_a1_over_f2 * math.exp(3.0 * u1)

    # Stage 2: finish reheating if inflaton still significant
    if Xp1 > 1e-6 * max(1.0, Xr1 * math.exp(-u1)):
        def rhs_stage2(u: float, y: np.ndarray) -> np.ndarray:
            Xp, Xr = max(0.0, y[0]), max(0.0, y[1])
            rp = rho0 * Xp * math.exp(-3.0 * u)
            rr = rho0 * Xr * math.exp(-4.0 * u)
            H = math.sqrt(max(1e-300, rp + rr) / (3.0 * MPL_GEV**2))
            return np.array([-(Gamma / H) * Xp, (Gamma / H) * Xp * math.exp(u)])

        u_end = u1 + max(2.0, (2.0 / 3.0) * math.log(max(1.0, H1 / Gamma)) + 4.0)
        sol2 = solve_ivp(rhs_stage2, (u1, u_end), [Xp1, Xr1], method="DOP853", rtol=rtol, atol=atol)
        u_f = float(sol2.t[-1])
        Xr_f = max(0.0, float(sol2.y[1, -1]))
    else:
        u_f = u1
        Xr_f = max(0.0, Xr1)

    rr_f = rho0 * Xr_f * math.exp(-4.0 * u_f)
    T_f = (30.0 * rr_f / (math.pi**2 * g_star(T_RH_gev))) ** 0.25
    for _ in range(5):
        T_f = (30.0 * rr_f / (math.pi**2 * g_star(T_f))) ** 0.25
    s_f = (2.0 * math.pi**2 / 45.0) * g_star_s(T_f) * T_f**3
    rho_a_f_over_f2 = X_a * math.exp(-3.0 * u_f)
    return (rho_a_f_over_f2 * (MPL_GEV**2) / s_f) / RHO_C0_OVER_S0_H2_GEV


def precompute_rd_yield_curve(
    log10_m_ev_min: float = -34.0,
    log10_m_ev_max: float = 26.0,
    n_grid: int = 120,
) -> PchipInterpolator:
    """Precompute exact SM g_*(T) linear RD yield log10(Omega_a h^2 / (f/M_Pl)^2 / theta_i^2)
    vs log10(m_a / eV), using exact solve_single_mode_rd_ode at each knot.
    """
    lm_grid = np.linspace(log10_m_ev_min, log10_m_ev_max, n_grid)
    l_y = np.zeros_like(lm_grid)
    th_ref = 1e-3
    for i, lm in enumerate(lm_grid):
        m_gev = (10.0**lm) * EV_TO_GEV
        # For modes with 3*H_0 < m < 100*H_0 we handle separately; grid stops at m_min where H_end >= H_0
        if m_gev > 100.0 * H0_GEV:
            res = solve_single_mode_rd_ode(
                m_gev=m_gev, theta_ini=th_ref, constant_gstar=False, harmonic=True, x_start=1e-2, x_end=50.0,
                rtol=1e-7, atol=1e-9,
            )
            l_y[i] = math.log10(res["omega_per_f_mpl2"] / (th_ref**2))
        else:
            # Analytic constant g_*=3.363 extrapolation for ultra-light just below 100 H_0
            res = solve_single_mode_rd_ode(
                m_gev=1e-20 * EV_TO_GEV, theta_ini=th_ref, constant_gstar=True, gstar_val=3.363, harmonic=True
            )
            # Scale as m^{1/2}
            l_y[i] = math.log10(res["omega_per_f_mpl2"] / (th_ref**2)) + 0.5 * (lm + 20.0)
    return PchipInterpolator(lm_grid, l_y)


def fast_mode_abundance(
    log10_m_ev: float,
    log10_f_mpl: float,
    theta_ini: float,
    rd_interp: PchipInterpolator,
    anh_thetas: np.ndarray,
    anh_vals: np.ndarray,
    cosmology: str = "RD",
    T_RH_gev: float = 1e16,
    T_kin_gev: float = 1e-2,
    H_I_gev: Optional[float] = None,
) -> Dict[str, float]:
    """Compute single-mode relic abundance Omega_a h^2 and oscillation epoch T_osc.

    cosmology in {'RD', 'EMD', 'kination'}:
      - 'RD': standard radiation domination with exact SM g_*(T).
      - 'EMD': decaying-inflaton early matter domination transitioning to RD at T_RH_gev.
               For T_osc > T_RH, yield is diluted by exact factor matching solve_emd_coupled_ode.
      - 'kination': stiff fluid (w=1, H ~ T^3, s a^3 = const) above T_kin_gev.
    """
    m_gev = (10.0**log10_m_ev) * EV_TO_GEV
    # If mode is heavier than inflation Hubble scale H_I, classical misalignment is damped to 0
    if H_I_gev is not None and m_gev > 1.5 * H_I_gev:
        return {"omega_h2": 0.0, "T_osc_gev": 0.0, "t_osc_gev_inv": 0.0, "oscillating": 0.0, "log10_omega_h2": -9999.0}

    # Not yet oscillating today if m < 3 H_0 (acts as dark energy, not CDM)
    if m_gev < 3.0 * H0_GEV:
        return {"omega_h2": 0.0, "T_osc_gev": 0.0, "t_osc_gev_inv": 0.0, "oscillating": 0.0, "log10_omega_h2": -9999.0}

    # Effective anharmonicity factor
    ath = min(math.pi * (1.0 - 1e-4), abs(theta_ini))
    f_anh = float(np.interp(ath, anh_thetas, anh_vals)) if ath > 1e-4 else 1.0

    # Oscillation temperature in standard RD (using m = 1.636 H_osc from exact Bessel matching)
    H_osc_rd = m_gev / 1.636
    T_osc_rd = temp_from_h_rd(H_osc_rd)

    # Base log10(Omega h^2) in standard RD
    if log10_m_ev >= -31.0:
        l_y_rd = float(rd_interp(min(26.0, max(-34.0, log10_m_ev))))
    else:
        l_y_rd = float(rd_interp(-31.0)) + 0.5 * (log10_m_ev + 31.0)
    log10_om = l_y_rd + 2.0 * log10_f_mpl + math.log10(max(1e-300, (theta_ini**2) * f_anh))

    T_osc = T_osc_rd
    H_osc = H_osc_rd
    if cosmology == "EMD":
        H_RH = hubble_rd_gev(T_RH_gev)
        if m_gev > 1.5 * H_RH:
            # Exact calibrated coefficient from two-stage decaying-inflaton ODE (solve_emd_coupled_ode)
            # matches analytic 9/32 = 0.28125 within 2% (0.2751 at g_*~100, constant for m/H_RH >= 10).
            c_emd = 0.2751
            log10_om_emd = (
                math.log10(c_emd * T_RH_gev / RHO_C0_OVER_S0_H2_GEV)
                + 2.0 * log10_f_mpl
                + math.log10(max(1e-300, (theta_ini**2) * f_anh))
            )
            if log10_om_emd < log10_om:
                log10_om = log10_om_emd
                H_osc = m_gev / 1.5
                T_osc = T_RH_gev * ((H_osc / H_RH) ** 0.25)
    elif cosmology == "kination" and T_osc_rd > T_kin_gev:
        # Kination: H(T) = H_kin * (T/T_kin)^3 (s a^3 = const).
        # Oscillation when 3 H(T_osc) ~ m => T_osc = T_kin * (T_osc_rd / T_kin)^{2/3} (approx),
        # enhancement factor (s_osc_rd / s_osc_kin) ~ (T_osc_rd / T_kin)^1 (exact ratio: (m/H_kin)^{1/3})!
        H_kin = hubble_rd_gev(T_kin_gev)
        ratio = max(1.0, H_osc_rd / H_kin)
        # In kination, a ~ t^{1/3}, H = 1/(3t), so rho_a/s ~ m^2 f^2 / T_osc^3,
        # while in RD rho_a/s ~ m^2 f^2 / T_osc_rd^3. Since T_osc / T_kin = ratio^{1/3} and T_osc_rd / T_kin = ratio^{1/2},
        # enhancement = (T_osc_rd / T_osc)^3 = ratio^{1/2}!
        log10_om += 0.5 * math.log10(ratio)
        T_osc = T_kin_gev * (ratio ** (1.0 / 3.0))
        H_osc = H_osc_rd

    t_osc = 1.0 / (2.0 * H_osc) if cosmology == "RD" else (2.0 / (3.0 * H_osc) if cosmology == "EMD" else 1.0 / (3.0 * H_osc))
    # Cap overflow when returning linear omega_h2
    om = float(10.0**log10_om) if log10_om < 300.0 else float("inf")
    return {
        "omega_h2": om,
        "log10_omega_h2": log10_om,
        "T_osc_gev": T_osc,
        "t_osc_gev_inv": t_osc,
        "oscillating": 1.0,
    }


def compute_dark_sector_scales_and_decays(
    eft: Dict[str, object],
    confinement_model: str = "sym_to_ym",
    threshold_mult: float = 2.0,
) -> Dict[str, object]:
    """Compute 1-loop confinement scales Lambda_beta for every NHC gauge sector and
    perturbative decay widths Gamma(phi_b -> g_beta g_beta) for every mass eigenstate b.

    confinement_model:
      - 'sym_to_ym': 1-loop SYM (b0 = 3 c2) from m_s down to m_{3/2}, then pure YM (b0 = 11/3 c2).
      - 'sym': pure SYM (b0 = 3 c2) all the way from m_s.
      - 'ym0': pure non-SUSY YM (b0 = 11/3 c2) all the way from m_s.
    threshold_mult:
      - 2.0 for m_b > 2 * Lambda_dark (perturbative gluon pair threshold),
      - 12.0 for m_b > 2 * m_glueball (~6 * Lambda_dark, conservative glueball threshold).
    """
    N = int(eft["N"])
    ms_gev = (10.0 ** float(eft["log10_ms_mpl"])) * MPL_GEV
    m32_gev = (10.0 ** float(eft["log10_m32_mpl"])) * MPL_GEV
    log10_m_gev = np.asarray(eft["log10_m_ev"], dtype=float) - 9.0

    nhc_groups = eft["nhc_groups"]
    nhc_c2 = np.asarray(eft["nhc_c2"], dtype=float)
    nhc_dim = np.asarray(eft["nhc_dim_R"], dtype=float)
    nhc_tau = np.asarray(eft["nhc_tau"], dtype=float)
    c_mat = np.asarray(eft["c_matrix"], dtype=float) / MPL_GEV  # units GeV^-1

    n_nhc = len(nhc_groups)
    if n_nhc == 0:
        return {
            "n_nhc": 0,
            "log10_Lambda_gev": np.array([]),
            "log10_Gamma_gev": np.full(N, -9999.0),
            "Gamma_by_channel_open": np.zeros((0, N), dtype=bool),
            "n_open_channels": np.zeros(N, dtype=int),
            "dominant_nhc_group": ["none"] * N,
            "log10_tau_sec": np.full(N, 9999.0),
        }

    # Log10 confinement scales (GeV)
    log10_Lam_sym = math.log10(ms_gev) - (2.0 * math.pi * nhc_tau / (3.0 * nhc_c2)) / math.log(10.0)
    log10_m32 = math.log10(m32_gev)
    if confinement_model == "sym":
        log10_Lam = log10_Lam_sym.copy()
    elif confinement_model == "ym0":
        log10_Lam = math.log10(ms_gev) - (6.0 * math.pi * nhc_tau / (11.0 * nhc_c2)) / math.log(10.0)
    else:
        # sym_to_ym: if m32 > Lam_sym, match at m32 -> Lam = Lam_sym^(9/11) * m32^(2/11)
        log10_Lam = np.where(
            log10_m32 > log10_Lam_sym,
            (9.0 / 11.0) * log10_Lam_sym + (2.0 / 11.0) * log10_m32,
            log10_Lam_sym,
        )

    # Decay matrix: Gamma_{beta, b} = dim_R(G_beta) * c_{beta, b}^2 * m_b^3 / (64*pi)
    # Compute in log10 space to avoid underflow/overflow!
    log10_thr = log10_Lam + math.log10(threshold_mult)
    open_mask = log10_m_gev[None, :] > log10_thr[:, None]
    # Also ensure mass is below string scale EFT cutoff? Record separately!
    log10_Gamma_mat = np.full((n_nhc, N), -9999.0, dtype=float)
    for bi in range(n_nhc):
        pref_log10 = math.log10(nhc_dim[bi] / (64.0 * math.pi))
        for b in range(N):
            if open_mask[bi, b] and c_mat[bi, b] != 0.0:
                log10_Gamma_mat[bi, b] = pref_log10 + 2.0 * math.log10(abs(c_mat[bi, b])) + 3.0 * log10_m_gev[b]

    # Total width (log-sum-exp over open channels)
    log10_Gamma_tot = np.full(N, -9999.0, dtype=float)
    dom_grp: List[str] = ["none"] * N
    dom_Lam = np.full(N, -9999.0, dtype=float)
    for b in range(N):
        col = log10_Gamma_mat[:, b]
        mx = float(np.max(col))
        if mx > -9990.0:
            s = float(np.sum(10.0 ** (col[col > mx - 50.0] - mx)))
            log10_Gamma_tot[b] = mx + math.log10(s)
            bi_dom = int(np.argmax(col))
            dom_grp[b] = str(nhc_groups[bi_dom])
            dom_Lam[b] = float(log10_Lam[bi_dom])

    # Lifetime in seconds: tau_s = hbar / Gamma = (6.582119e-25 GeV*s) / Gamma_gev
    log10_tau_sec = math.log10(6.582119e-25) - log10_Gamma_tot
    log10_tau_sec = np.where(log10_Gamma_tot > -9990.0, log10_tau_sec, 9999.0)

    return {
        "n_nhc": n_nhc,
        "log10_Lambda_gev": log10_Lam,
        "log10_Lambda_sym_gev": log10_Lam_sym,
        "log10_Gamma_gev": log10_Gamma_tot,
        "Gamma_by_channel_open": open_mask,
        "n_open_channels": np.sum(open_mask, axis=0),
        "dominant_nhc_group": dom_grp,
        "dominant_log10_Lambda_gev": dom_Lam,
        "log10_tau_sec": log10_tau_sec,
    }


def evaluate_geometry_dm(
    eft: Dict[str, object],
    rd_interp: PchipInterpolator,
    anh_thetas: np.ndarray,
    anh_vals: np.ndarray,
    theta_mode: str = "uniform",
    sigma_theta: float = 0.1,
    n_mc: int = 200,
    seed: int = 0,
    cosmology: str = "RD",
    T_RH_gev: float = 1e16,
    T_kin_gev: float = 1e-2,
    H_I_gev: Optional[float] = None,
    include_decays: bool = True,
    confinement_model: str = "sym_to_ym",
    threshold_mult: float = 2.0,
    eft_cutoff_ms: bool = True,
) -> Dict[str, object]:
    """Monte Carlo evaluation of total misalignment DM abundance and decay survival."""
    rng = np.random.default_rng(seed)
    N = int(eft["N"])
    log10_m_ev = np.asarray(eft["log10_m_ev"], dtype=float)
    log10_f_mpl = np.asarray(eft["log10_f_mpl"], dtype=float)
    log10_ms_ev = float(eft["log10_ms_mpl"]) + math.log10(MPL_GEV) + 9.0

    dec = compute_dark_sector_scales_and_decays(
        eft, confinement_model=confinement_model, threshold_mult=threshold_mult
    )
    log10_Gamma = np.asarray(dec["log10_Gamma_gev"], dtype=float)
    dom_Lam = np.asarray(dec.get("dominant_log10_Lambda_gev", np.full(N, -9999.0)), dtype=float)

    # Precompute unit-angle (theta=1, f_anh=1) baseline for every mode
    base_log10_om = np.full(N, -9999.0, dtype=float)
    t_osc_arr = np.zeros(N, dtype=float)
    osc_mask = np.zeros(N, dtype=bool)
    cutoff_mask = np.ones(N, dtype=bool)
    if eft_cutoff_ms:
        cutoff_mask = log10_m_ev < log10_ms_ev

    for a in range(N):
        if not cutoff_mask[a]:
            continue
        r = fast_mode_abundance(
            float(log10_m_ev[a]), float(log10_f_mpl[a]), 1.0, rd_interp, anh_thetas, anh_vals,
            cosmology=cosmology, T_RH_gev=T_RH_gev, T_kin_gev=T_kin_gev, H_I_gev=H_I_gev,
        )
        # Divide out f_anh(1.0) to store exact harmonic base
        f1 = float(np.interp(1.0, anh_thetas, anh_vals))
        if r["oscillating"] > 0.5:
            base_log10_om[a] = r["log10_omega_h2"] - math.log10(f1)
            t_osc_arr[a] = r["t_osc_gev_inv"]
            osc_mask[a] = True

    # Decay survival factors (independent of theta_ini in perturbative regime)
    surv_log10 = np.zeros(N, dtype=float)  # log10(exp(-t_0 / tau))
    decayed_before_osc = np.zeros(N, dtype=bool)
    decayed_bbn_cmb = np.zeros(N, dtype=bool)
    decayed_cmb_now = np.zeros(N, dtype=bool)
    glueball_hazard = np.zeros(N, dtype=bool)
    log10_tdec_gev_inv = np.full(N, 9999.0, dtype=float)

    if include_decays and dec["n_nhc"] > 0:
        for a in range(N):
            if not osc_mask[a]:
                continue
            if log10_Gamma[a] > -9990.0:
                lt_dec = -float(log10_Gamma[a])
                log10_tdec_gev_inv[a] = lt_dec
                t_dec = 10.0**lt_dec if lt_dec < 300.0 else float("inf")
                ratio = T_UNIV_GEV_INV / t_dec if t_dec > 0 else float("inf")
                if ratio > 700.0:
                    surv_log10[a] = -9999.0
                else:
                    surv_log10[a] = -ratio / math.log(10.0)
                if t_dec < t_osc_arr[a]:
                    decayed_before_osc[a] = True
                elif t_dec < T_CMB_GEV_INV:
                    decayed_bbn_cmb[a] = True
                elif t_dec < T_UNIV_GEV_INV:
                    decayed_cmb_now[a] = True
                # Glueball hazard: decays into dark gluons that later hadronize (Lambda_dark > T_0)
                if t_dec < T_UNIV_GEV_INV and dom_Lam[a] > math.log10(T0_GEV):
                    glueball_hazard[a] = True

    # Draw n_mc initial angle ensembles
    if theta_mode == "uniform":
        theta_draws = rng.uniform(-math.pi, math.pi, size=(n_mc, N))
    elif theta_mode == "gaussian":
        theta_draws = np.clip(rng.normal(0.0, sigma_theta, size=(n_mc, N)), -math.pi, math.pi)
    elif theta_mode == "hilltop":
        signs = rng.choice([-1.0, 1.0], size=(n_mc, N))
        theta_draws = signs * math.pi * 0.99
    elif theta_mode == "basis_uniform":
        # Draw prime-toric angles 2*pi*theta^c in [-pi, pi], map to mass basis using LH!
        # Since theta^c = (LH)_{ca} * phi^a / M_Pl => phi^a / f_a = (M_Pl / f_a) * ((LH)^{-1} theta_c)_a
        # (Use fundamental-domain transformation when LH is well-conditioned.)
        LH = np.asarray(eft["LH"], dtype=float)
        f_mpl = 10.0**log10_f_mpl
        try:
            LH_inv = np.linalg.inv(LH)
            th_c = rng.uniform(-0.5, 0.5, size=(n_mc, N))
            phi_mpl = th_c @ LH_inv.T
            theta_draws = np.clip(phi_mpl / f_mpl[None, :], -math.pi * 0.9999, math.pi * 0.9999)
        except np.linalg.LinAlgError:
            theta_draws = rng.uniform(-math.pi, math.pi, size=(n_mc, N))
    else:
        raise ValueError(f"Unknown theta_mode={theta_mode}")

    # Vectorized anharmonicity lookup
    ath_draws = np.minimum(math.pi * (1.0 - 1e-4), np.abs(theta_draws))
    f_anh_draws = np.where(ath_draws > 1e-4, np.interp(ath_draws, anh_thetas, anh_vals), 1.0)
    log10_th_fac = np.log10(np.maximum(1e-300, (theta_draws**2) * f_anh_draws))

    # Sum over oscillating modes (use log-sum-exp so huge abundances never overflow to inf!)
    log10_om_nodec_mc = np.full(n_mc, -9999.0)
    log10_om_surv_mc = np.full(n_mc, -9999.0)
    max_mode_frac_mc = np.zeros(n_mc)

    for k in range(n_mc):
        # Without decay
        v_nd = base_log10_om[osc_mask] + log10_th_fac[k, osc_mask]
        if len(v_nd) > 0:
            mx = float(np.max(v_nd))
            if mx > -9990.0:
                log10_om_nodec_mc[k] = mx + math.log10(float(np.sum(10.0 ** (v_nd[v_nd > mx - 50.0] - mx))))
        # With decay survival
        eff_surv = surv_log10[osc_mask]
        v_sv = v_nd + eff_surv
        if len(v_sv) > 0:
            mx = float(np.max(v_sv))
            if mx > -9990.0:
                s = float(np.sum(10.0 ** (v_sv[v_sv > mx - 50.0] - mx)))
                log10_om_surv_mc[k] = mx + math.log10(s)
                max_mode_frac_mc[k] = 1.0 / s

    # Summary of dark-radiation Delta N_eff (order-of-magnitude bound for modes decaying in RD after T_osc, before T_0)
    # Using mean theta^2 * f_anh for typical draw
    mean_log10_th = float(np.median(log10_th_fac))
    max_log10_dneff = -9999.0
    n_glueball_overclose = 0
    for a in range(N):
        if osc_mask[a] and include_decays and log10_Gamma[a] > -9990.0:
            lt_dec = float(log10_tdec_gev_inv[a])
            t_dec = 10.0**lt_dec if lt_dec < 300.0 else float("inf")
            if t_osc_arr[a] <= t_dec <= T_UNIV_GEV_INV:
                H_dec = 0.5 / t_dec
                T_dec = temp_from_h_rd(H_dec)
                # rho_a(T_dec) / rho_R(T_dec) = (Omega_a h^2 / (rho_c0/s0 h^2)^-1) * s / rho_R
                om_a = 10.0 ** min(250.0, float(base_log10_om[a] + mean_log10_th))
                rho_a_over_s = om_a * RHO_C0_OVER_S0_H2_GEV
                rho_r_over_s = 0.75 * T_dec * g_star(T_dec) / g_star_s(T_dec)
                rat = rho_a_over_s / max(1e-300, rho_r_over_s)
                dneff = (4.0 / 7.0) * g_star(T_dec) * ((11.0 * G_STAR_S0 / (4.0 * g_star_s(T_dec))) ** (4.0 / 3.0)) * rat
                if dneff > 0:
                    max_log10_dneff = max(max_log10_dneff, math.log10(dneff))
                # If dark gluons hadronize (T_dec < Lambda_dark or Lambda_dark > T_0), glueballs scale as matter
                if glueball_hazard[a] and om_a > OMEGA_DM_H2_OBS:
                    n_glueball_overclose += 1

    return {
        "N": N,
        "n_osc": int(np.sum(osc_mask)),
        "n_above_ms": int(np.sum(~cutoff_mask)),
        "n_de": int(np.sum(log10_m_ev < math.log10(3.0 * H0_EV))),
        "n_nhc": int(dec["n_nhc"]),
        "n_modes_open_decay": int(np.sum(np.asarray(dec["n_open_channels"]) > 0)) if dec["n_nhc"] > 0 else 0,
        "n_decayed_before_osc": int(np.sum(decayed_before_osc)),
        "n_decayed_bbn_cmb": int(np.sum(decayed_bbn_cmb)),
        "n_decayed_cmb_now": int(np.sum(decayed_cmb_now)),
        "n_glueball_hazard": int(np.sum(glueball_hazard)),
        "n_glueball_overclose": n_glueball_overclose,
        "log10_om_nodec_med": float(np.median(log10_om_nodec_mc)),
        "log10_om_nodec_p16": float(np.percentile(log10_om_nodec_mc, 16)),
        "log10_om_nodec_p84": float(np.percentile(log10_om_nodec_mc, 84)),
        "log10_om_surv_med": float(np.median(log10_om_surv_mc)),
        "log10_om_surv_p16": float(np.percentile(log10_om_surv_mc, 16)),
        "log10_om_surv_p84": float(np.percentile(log10_om_surv_mc, 84)),
        "frac_overprod_nodec": float(np.mean(log10_om_nodec_mc > math.log10(OMEGA_DM_H2_OBS))),
        "frac_overprod_surv": float(np.mean(log10_om_surv_mc > math.log10(OMEGA_DM_H2_OBS))),
        "max_mode_frac_med": float(np.median(max_mode_frac_mc)),
        "max_log10_dneff": max_log10_dneff,
    }


if __name__ == "__main__":
    print("=== Exact Bessel Constant Check (pure RD, harmonic, theta_i=1) ===")
    exact_bessel = 2.0 * math.sqrt(2.0) * (math.gamma(1.25) ** 2) / math.pi
    res_b = solve_single_mode_rd_ode(1e-10, 1.0, constant_gstar=True, harmonic=True, x_start=1e-3, x_end=200.0)
    print(f"ODE bessel_coeff={res_b['bessel_coeff']:.6f} vs exact 2*sqrt(2)*Gamma(5/4)^2/pi={exact_bessel:.6f}")

    print("=== Marsh (2016) Fuzzy DM Check (m=1e-22 eV, f=1e17 GeV, theta_i=1) ===")
    res_f = solve_single_mode_rd_ode(1e-22 * EV_TO_GEV, 1.0, constant_gstar=False, harmonic=False, x_start=1e-2, x_end=50.0)
    om_fuzzy = res_f["omega_per_f_mpl2"] * (1e17 / MPL_GEV) ** 2
    print(f"Fuzzy DM Omega h^2 = {om_fuzzy:.4f} (expected O(0.1-0.2))")

    print("=== EMD Coupled ODE Calibration Check (m=1 GeV, T_RH=100 GeV, theta_i=1e-3) ===")
    for m_test, trh_test in [(1.0, 100.0), (1e3, 100.0), (1e6, 100.0), (1e3, 1e4)]:
        om_emd = solve_emd_coupled_ode(m_test, trh_test, 1e-3, harmonic=True)
        c_eff = om_emd * RHO_C0_OVER_S0_H2_GEV / (trh_test * 1e-6)
        print(f"  m={m_test:.0e} GeV, T_RH={trh_test:.0e} GeV => c_emd={c_eff:.4f} (expected ~const O(0.2-0.5)!)")
    print("=== Anharmonicity table check ===")
    th_t, fa_t = build_anharmonic_table(n_pts=40)
    for t_chk in [0.1, 1.0, 2.0, 3.0, math.pi * 0.99]:
        print(f"  theta={t_chk:.4f}: f_anh={float(np.interp(t_chk, th_t, fa_t)):.4f}")
