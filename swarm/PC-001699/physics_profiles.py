"""Compact-star interior profiles, energy loss, precession, and consumption times
for PC-001699 (PBH capture and survival in NSs and WDs).

Self-contained; uses only numpy and scipy.
Units internally: SI (kg, m, s, J), with helper converters to CGS/astro units.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import interp1d

# Physical constants (SI)
G = 6.67430e-11          # m^3 kg^-1 s^-2
C = 2.99792458e8         # m s^-1
M_SUN = 1.98847e30       # kg
PC = 3.085677581e16      # m
AU = 1.495978707e11      # m
YR = 3.15576e7           # s (Julian year)
GYR = 1.0e9 * YR         # s
GEV_CM3_TO_KG_M3 = 1.78266192e-21  # 1 GeV/c^2 cm^-3 in kg m^-3
GRAM = 1.0e-3            # kg

# Holst, Genolini & Serpico (2025, arXiv:2505.04709) Eq. (52) constant:
# sqrt(2/3) + sqrt(3)*arctan(1/sqrt(2))
C_HGS25_DE = math.sqrt(2.0 / 3.0) + math.sqrt(3.0) * math.atan(1.0 / math.sqrt(2.0))


@dataclass
class StarModel:
    name: str
    kind: str                 # 'NS_uniform', 'NS_poly', 'WD_poly'
    mass: float               # kg
    radius: float             # m
    rho_c: float              # kg m^-3
    cs_c: float               # m s^-1
    ln_lambda_eff: float      # effective Coulomb + accretion log (for uniform/baseline)
    f_bind: float = 1.0       # neutron binding-energy suppression factor (0.1..1.0)
    f_drag_mult: float = 1.0  # collisional/resonant multiplier (e.g. 1.0 collisionless, 2.0 enhanced)
    gamma_eos: float = 2.0    # effective polytropic index Gamma = 1 + 1/n
    ln_lambda_dyn: float = 10.0  # base dynamical friction ln(Lambda) when evaluated locally
    # Interpolators filled in __post_init__ (not serialized)
    _rho_of_r: object = None
    _m_of_r: object = None
    _phi_of_r: object = None
    _cs_of_r: object = None
    _tables: dict | None = None

    def build_profiles(self, n_grid: int = 2000) -> None:
        r_norm = np.linspace(0.0, 1.0, n_grid)
        r = r_norm * self.radius
        if self.kind == "NS_uniform":
            rho0 = 3.0 * self.mass / (4.0 * math.pi * self.radius ** 3)
            self.rho_c = rho0
            rho = np.full_like(r, rho0)
            m_enc = (4.0 / 3.0) * math.pi * rho0 * r ** 3
            phi = -G * self.mass / (2.0 * self.radius) * (3.0 - r_norm ** 2)
            cs = np.full_like(r, self.cs_c)
        else:
            # Solve Newtonian Lane-Emden ODE for polytropic index n = 1/(Gamma - 1)
            # Matched accurately to (M, R) so density profile captures central concentration.
            n_poly = 1.0 / (self.gamma_eos - 1.0)
            xi_1, theta, dtheta = _solve_lane_emden(n_poly)
            xi_grid = r_norm * xi_1
            th = np.interp(xi_grid, theta[0], np.maximum(theta[1], 0.0))
            dth = np.interp(xi_grid, theta[0], dtheta)
            rho_mean = 3.0 * self.mass / (4.0 * math.pi * self.radius ** 3)
            # From Lane-Emden: rho_c / rho_mean = -xi_1 / (3 * dtheta(xi_1))
            dth1 = float(dtheta[-1])
            rho_c_le = rho_mean * (-xi_1 / (3.0 * dth1))
            self.rho_c = rho_c_le
            rho = rho_c_le * np.power(np.maximum(th, 0.0), n_poly)
            # Enclosed mass M(r) = M * (xi^2 dtheta) / (xi_1^2 dtheta_1)
            m_enc = self.mass * np.where(xi_grid > 0, (xi_grid ** 2 * dth) / (xi_1 ** 2 * dth1), 0.0)
            m_enc[0] = 0.0
            m_enc[-1] = self.mass
            # Gravitational potential: Phi(R) = -GM/R, dPhi/dr = G M(r) / r^2
            g_acc = np.where(r > 0, G * m_enc / np.maximum(r, 1e-30) ** 2, 0.0)
            # Integrate inward from R
            phi = np.zeros_like(r)
            phi[-1] = -G * self.mass / self.radius
            dr = np.diff(r)
            phi[:-1] = phi[-1] - np.cumsum((0.5 * (g_acc[:-1] + g_acc[1:]) * dr)[::-1])[::-1]
            # Local polytropic sound speed cs^2 = cs_c^2 * theta
            cs = self.cs_c * np.sqrt(np.maximum(th, 1e-12))

        self._rho_of_r = interp1d(r, rho, kind="linear", bounds_error=False, fill_value=(rho[0], 0.0))
        self._m_of_r = interp1d(r, m_enc, kind="linear", bounds_error=False, fill_value=(0.0, self.mass))
        self._phi_of_r = interp1d(r, phi, kind="linear", bounds_error=False, fill_value=(phi[0], 0.0))
        self._cs_of_r = interp1d(r, cs, kind="linear", bounds_error=False, fill_value=(cs[0], 0.0))
        self._tables = {
            "r": r, "rho": rho, "m_enc": m_enc, "phi": phi, "cs": cs,
            "phi_c": float(phi[0]), "phi_s": float(phi[-1]),
        }

    def rho(self, r: float) -> float:
        return float(self._rho_of_r(r))

    def m_enc(self, r: float) -> float:
        if r >= self.radius:
            return self.mass
        return float(self._m_of_r(r))

    def phi(self, r: float) -> float:
        if r >= self.radius:
            return -G * self.mass / r
        return float(self._phi_of_r(r))

    def cs(self, r: float) -> float:
        return float(self._cs_of_r(r))

    def v_max_escape(self) -> float:
        return math.sqrt(-2.0 * self._tables["phi_c"])


def _solve_lane_emden(n_poly: float, xi_max: float = 12.0, n_pts: int = 4000):
    # Start slightly off origin using series expansion: theta = 1 - xi^2/6 + n xi^4/120
    eps = 1e-4
    y0 = [1.0 - eps ** 2 / 6.0 + n_poly * eps ** 4 / 120.0, -eps / 3.0 + n_poly * eps ** 3 / 30.0]

    def rhs(xi, y):
        th, dth = y
        if th <= 0.0:
            return [dth, -2.0 * dth / xi]
        return [dth, -2.0 * dth / xi - (th ** n_poly)]

    def hit_zero(xi, y):
        return y[0]

    hit_zero.terminal = True
    hit_zero.direction = -1

    sol = solve_ivp(rhs, (eps, xi_max), y0, events=hit_zero, rtol=1e-11, atol=1e-13, max_step=0.02)
    xi_1 = float(sol.t[-1])
    xi_arr = np.linspace(0.0, xi_1, n_pts)
    # Use dense interpolation
    xi_raw = np.concatenate(([0.0], sol.t))
    th_raw = np.concatenate(([1.0], np.maximum(sol.y[0], 0.0)))
    dth_raw = np.concatenate(([0.0], sol.y[1]))
    th_i = np.interp(xi_arr, xi_raw, th_raw)
    dth_i = np.interp(xi_arr, xi_raw, dth_raw)
    return xi_1, (xi_arr, th_i), dth_i


def solve_tov_polytrope(target_mass_msun: float = 1.52, target_radius_km: float = 11.7,
                        gamma: float = 2.0) -> dict:
    """Solve GR TOV equations for a polytrope P = K rho_b^Gamma (with e = rho_b c^2 + P/(Gamma-1))
    tuned to match BSk-20 Table 2 of Caiozzo, Bertone & Kuhnel (2024, arXiv:2404.08057):
    M = 1.52 Msun, R = 11.7 km, rho_c ~ 1.0e18 kg/m^3, P_c ~ 1.57e34 N/m^2, c_s(0) ~ 0.680 c.
    Uses a fixed Gamma=2.5 (stiff nuclear EOS) or Gamma=2.0 calibration.
    """
    # Calibrate K and rho_c by simple 2D scan/bisection in dimensionless units
    def integrate_tov(rho_c_kgm3: float, K_si: float):
        # y = [m (kg), P (Pa), Phi (dimensionless)]
        def p_of_rho(rh):
            return K_si * rh ** gamma

        def rho_of_p(p):
            return (p / K_si) ** (1.0 / gamma)

        def eps_of_p(p):
            rh = rho_of_p(p)
            return rh + p / ((gamma - 1.0) * C ** 2)

        p_c = p_of_rho(rho_c_kgm3)
        e_c = eps_of_p(p_c)
        r0 = 1.0  # m
        m0 = (4.0 / 3.0) * math.pi * r0 ** 3 * e_c
        p0 = p_c - (2.0 * math.pi / 3.0) * G * (e_c + p_c / C ** 2) * (e_c + 3.0 * p_c / C ** 2) * r0 ** 2

        def rhs(r, y):
            m, p, nu = y
            if p <= 0.0:
                return [0.0, 0.0, 0.0]
            e = eps_of_p(p)
            dm = 4.0 * math.pi * r ** 2 * e
            denom = r * (r - 2.0 * G * m / C ** 2)
            num = G * (m + 4.0 * math.pi * r ** 3 * p / C ** 2)
            dp = -(e + p / C ** 2) * num / denom
            dnu = 2.0 * num / (C ** 2 * denom)
            return [dm, dp, dnu]

        def surf(r, y):
            return y[1] - 1e-12 * p_c

        surf.terminal = True
        surf.direction = -1
        sol = solve_ivp(rhs, (r0, 30e3), [m0, p0, 0.0], events=surf, rtol=1e-9, atol=1e-12, max_step=100.0)
        R_out = float(sol.t[-1])
        M_out = float(sol.y[0, -1])
        nu_surf = math.log(max(1.0 - 2.0 * G * M_out / (R_out * C ** 2), 1e-12))
        nu_arr = sol.y[2] - sol.y[2, -1] + nu_surf
        p_arr = np.maximum(sol.y[1], 0.0)
        rho_arr = np.array([rho_of_p(p) if p > 0 else 0.0 for p in p_arr])
        eps_arr = rho_arr + p_arr / ((gamma - 1.0) * C ** 2)
        cs_c = math.sqrt(gamma * p_c / ((e_c + p_c / C ** 2)))
        return R_out, M_out, p_c, cs_c, sol.t, sol.y[0], rho_arr, eps_arr, p_arr, nu_arr

    # Use scaling: for fixed Gamma, K_0 sets length/mass scale; refine with Nelder-Mead
    from scipy.optimize import minimize
    rho_c_init = 1.0e18
    P_c_init = 1.57e34
    K_init = P_c_init / (rho_c_init ** gamma)
    # Match M = 1.52 Msun, R = 11.7 km
    def loss(x):
        rc = math.exp(x[0]) * 1e18
        K = math.exp(x[1]) * K_init
        try:
            Ro, Mo, _, _, *_ = integrate_tov(rc, K)
        except Exception:
            return 1e6
        return ((Mo / M_SUN - target_mass_msun) / 0.01) ** 2 + ((Ro / 1e3 - target_radius_km) / 0.05) ** 2

    res = minimize(loss, [0.0, 0.0], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 200})
    rc_opt = math.exp(res.x[0]) * 1e18
    K_opt = math.exp(res.x[1]) * K_init
    Ro, Mo, p_c, cs_c, r_arr, m_arr, rho_arr, eps_arr, p_arr, nu_arr = integrate_tov(rc_opt, K_opt)
    return {
        "gamma": gamma, "K_si": K_opt, "rho_c": rc_opt, "P_c": p_c, "cs_c_over_c": cs_c / C,
        "M_msun": Mo / M_SUN, "R_km": Ro / 1e3, "lapse_c": math.exp(0.5 * nu_arr[0]),
        "r": r_arr, "m": m_arr, "rho": rho_arr, "eps": eps_arr, "P": p_arr, "nu": nu_arr,
    }


def make_star_models() -> dict[str, StarModel]:
    """Create standard star models used across PC-001699."""
    models = {}
    # 1. Holst+2025 benchmark uniform NS (M=1.52 Msun, R=11.6 km, lnLambda_eff=16)
    ns_uni = StarModel(
        name="NS_uniform_HGS25", kind="NS_uniform",
        mass=1.52 * M_SUN, radius=11.6e3, rho_c=0.0, cs_c=0.680 * C,
        ln_lambda_eff=16.0, f_bind=1.0, f_drag_mult=1.0, gamma_eos=2.0,
    )
    ns_uni.build_profiles()
    models[ns_uni.name] = ns_uni

    # 2. TOV-calibrated BSk-20 proxy (M=1.52 Msun, R=11.7 km, Gamma~2.45 matching Table 2 of 2404.08057)
    tov20 = solve_tov_polytrope(1.52, 11.7, gamma=2.45)
    # Build polytropic StarModel directly from TOV mass-energy profile eps(r)
    ns_tov = StarModel(
        name="NS_BSk20_TOV_152", kind="NS_poly",
        mass=tov20["M_msun"] * M_SUN, radius=tov20["R_km"] * 1e3,
        rho_c=tov20["rho_c"], cs_c=tov20["cs_c_over_c"] * C,
        ln_lambda_eff=16.0, f_bind=1.0, f_drag_mult=1.0, gamma_eos=2.45,
    )
    # Override interpolators with exact TOV profile (using Newtonian-equivalent potential Phi = 0.5 c^2 nu or exact dPhi/dr=Gm/r^2)
    r_t = np.concatenate(([0.0], tov20["r"]))
    rho_t = np.concatenate(([tov20["rho_c"]], tov20["eps"]))
    m_t = np.concatenate(([0.0], tov20["m"]))
    p_t = np.concatenate(([tov20["P_c"]], tov20["P"]))
    cs_t = np.sqrt(2.45 * np.maximum(p_t, 0.0) / np.maximum(rho_t + p_t / C ** 2, 1e-30))
    g_t = np.where(r_t > 0, G * m_t / np.maximum(r_t, 1e-30) ** 2, 0.0)
    phi_t = np.zeros_like(r_t)
    phi_t[-1] = -G * ns_tov.mass / ns_tov.radius
    dr_t = np.diff(r_t)
    phi_t[:-1] = phi_t[-1] - np.cumsum((0.5 * (g_t[:-1] + g_t[1:]) * dr_t)[::-1])[::-1]
    ns_tov._rho_of_r = interp1d(r_t, rho_t, kind="linear", bounds_error=False, fill_value=(rho_t[0], 0.0))
    ns_tov._m_of_r = interp1d(r_t, m_t, kind="linear", bounds_error=False, fill_value=(0.0, ns_tov.mass))
    ns_tov._phi_of_r = interp1d(r_t, phi_t, kind="linear", bounds_error=False, fill_value=(phi_t[0], 0.0))
    ns_tov._cs_of_r = interp1d(r_t, cs_t, kind="linear", bounds_error=False, fill_value=(cs_t[0], 0.0))
    ns_tov._tables = {
        "r": r_t, "rho": rho_t, "m_enc": m_t, "phi": phi_t, "cs": cs_t,
        "phi_c": float(phi_t[0]), "phi_s": float(phi_t[-1]),
        "P_c": float(tov20["P_c"]), "lapse_c": float(tov20["lapse_c"]),
        "cs_c_over_c": float(tov20["cs_c_over_c"]),
    }
    models[ns_tov.name] = ns_tov

    # 3. Heavy NS (Table 2 of 2404.08057: M=2.12 Msun, R=10.7 km)
    tov_hv = solve_tov_polytrope(2.12, 10.7, gamma=2.8)
    ns_hv = StarModel(
        name="NS_heavy_TOV_212", kind="NS_poly",
        mass=tov_hv["M_msun"] * M_SUN, radius=tov_hv["R_km"] * 1e3,
        rho_c=tov_hv["rho_c"], cs_c=tov_hv["cs_c_over_c"] * C,
        ln_lambda_eff=16.0, f_bind=1.0, f_drag_mult=1.0, gamma_eos=2.8,
    )
    r_h = np.concatenate(([0.0], tov_hv["r"]))
    rho_h = np.concatenate(([tov_hv["rho_c"]], tov_hv["eps"]))
    m_h = np.concatenate(([0.0], tov_hv["m"]))
    p_h = np.concatenate(([tov_hv["P_c"]], tov_hv["P"]))
    cs_h = np.minimum(np.sqrt(2.8 * np.maximum(p_h, 0.0) / np.maximum(rho_h + p_h / C ** 2, 1e-30)), C)
    g_h = np.where(r_h > 0, G * m_h / np.maximum(r_h, 1e-30) ** 2, 0.0)
    phi_h = np.zeros_like(r_h)
    phi_h[-1] = -G * ns_hv.mass / ns_hv.radius
    dr_h = np.diff(r_h)
    phi_h[:-1] = phi_h[-1] - np.cumsum((0.5 * (g_h[:-1] + g_h[1:]) * dr_h)[::-1])[::-1]
    ns_hv._rho_of_r = interp1d(r_h, rho_h, kind="linear", bounds_error=False, fill_value=(rho_h[0], 0.0))
    ns_hv._m_of_r = interp1d(r_h, m_h, kind="linear", bounds_error=False, fill_value=(0.0, ns_hv.mass))
    ns_hv._phi_of_r = interp1d(r_h, phi_h, kind="linear", bounds_error=False, fill_value=(phi_h[0], 0.0))
    ns_hv._cs_of_r = interp1d(r_h, cs_h, kind="linear", bounds_error=False, fill_value=(cs_h[0], 0.0))
    ns_hv._tables = {
        "r": r_h, "rho": rho_h, "m_enc": m_h, "phi": phi_h, "cs": cs_h,
        "phi_c": float(phi_h[0]), "phi_s": float(phi_h[-1]),
        "P_c": float(tov_hv["P_c"]), "lapse_c": float(tov_hv["lapse_c"]),
        "cs_c_over_c": float(tov_hv["cs_c_over_c"]),
    }
    models[ns_hv.name] = ns_hv

    # 4. Old White Dwarf (1.0 Msun CO WD, R = 5500 km, relativistic-degenerate polytrope n=2.2 / Gamma=1.45)
    # Sound speed in degenerate WD core: P ~ K rho^(4/3..5/3), cs_c ~ sqrt(Gamma G M / R) * ~0.4 -> ~5e6 m/s (0.017 c)
    wd_10 = StarModel(
        name="WD_CO_100", kind="WD_poly",
        mass=1.0 * M_SUN, radius=5.5e6, rho_c=0.0, cs_c=0.017 * C,
        ln_lambda_eff=16.0, f_bind=1.0, f_drag_mult=1.0, gamma_eos=1.45,
        ln_lambda_dyn=15.0,
    )
    wd_10.build_profiles()
    models[wd_10.name] = wd_10

    # 5. Typical old WD (0.6 Msun CO WD, R = 8700 km, non-rel degenerate Gamma=5/3, n=1.5)
    wd_06 = StarModel(
        name="WD_CO_060", kind="WD_poly",
        mass=0.6 * M_SUN, radius=8.7e6, rho_c=0.0, cs_c=0.009 * C,
        ln_lambda_eff=16.0, f_bind=1.0, f_drag_mult=1.0, gamma_eos=5.0 / 3.0,
        ln_lambda_dyn=15.0,
    )
    wd_06.build_profiles()
    models[wd_06.name] = wd_06

    return models


def delta_E_gw(m: float, M: float, b0: float, v0: float) -> float:
    """Peters / Holst+2025 Eq. (45) quadrupole GW energy loss (positive magnitude, J)."""
    return (170.0 * math.pi * G ** 7 * M ** 6 * m ** 2) / (3.0 * C ** 5 * b0 ** 7 * v0 ** 7)


def delta_E_hgs25_analytic(m: float, R: float, ln_lam_eff: float = 16.0) -> float:
    """Holst+2025 Eq. (52) analytic contact energy loss for b0 << b_c (J)."""
    return C_HGS25_DE * ln_lam_eff * G * m ** 2 / R


def interior_crossing_table(star: StarModel, n_rp: int = 120) -> dict[str, np.ndarray]:
    """Compute dimensionless interior crossing energy loss and apsidal precession
    for parabolic entry (E0 ~ 0) as a function of x_p = r_p / R in (0, 1].

    For any bound/parabolic pass with periapsis r_p < R:
      |Delta E| = C_dE(x_p) * ln_lambda_eff * G * m^2 / R * f_bind * f_drag_mult
    Wait: for NS_uniform, use exact F = -4 pi G^2 m^2 rho lnLambda_eff / v^2, matching HGS25 Eqs (41-42, 50-52).
    For NS_poly / TOV, integrate exact local rho(r), local Mach number M = v/cs(r),
    plus 1PN GR precession delta_omega_GR(r_p).
    Returns arrays keyed by x_p = r_p / R (or equivalently y = l^2 / (2 G M R) in [0, 1]).
    """
    # Parametrize by entry angular-momentum parameter y = L^2 / (2 G M m^2 R) = r_p_kep / R in (0, 1]
    y_grid = np.linspace(1e-4, 1.0, n_rp)
    c_de_const_v = np.zeros(n_rp)   # HGS25 Eq. (50) constant-v_max approximation
    c_de_local_v = np.zeros(n_rp)   # Exact 1/v^2 Chandrasekhar dynamical friction
    c_de_coll = np.zeros(n_rp)      # Ostriker/Barausse collisional Mach-dependent DF
    r_p_true = np.zeros(n_rp)       # True periapsis inside star (m)
    domega_int = np.zeros(n_rp)     # Newtonian interior apsidal shift relative to Keplerian 2*pi (rad)
    domega_gr = np.zeros(n_rp)      # 1PN GR apsidal shift per orbit (rad)
    t_cross = np.zeros(n_rp)        # Crossing duration inside star (s)

    M = star.mass
    R = star.radius
    v_max_u = math.sqrt(3.0 * G * M / R)
    norm_E = star.ln_lambda_eff * G / R  # multiply by m^2 to get J

    for i, y in enumerate(y_grid):
        # Angular momentum per unit mass for parabolic orbit with Keplerian r_p = y * R
        l_spec = math.sqrt(2.0 * G * M * R * y)
        # Find true turning point r_min inside (0, R] solving 2*(0 - Phi(r)) - l^2/r^2 = 0
        # Use radial coordinate u = r/R
        def f_vr2(r_m):
            return -2.0 * star.phi(r_m) - (l_spec / max(r_m, 1e-30)) ** 2

        if y >= 1.0 - 1e-12:
            r_min = R
            c_de_const_v[i] = 0.0
            c_de_local_v[i] = 0.0
            c_de_coll[i] = 0.0
            r_p_true[i] = R
            domega_int[i] = 0.0
            domega_gr[i] = 3.0 * math.pi * G * M / (C ** 2 * R)
            continue

        # Bisection for r_min in (1e-6 R, R)
        lo, hi = 1e-6 * R, R
        if f_vr2(lo) >= 0:
            r_min = lo
        else:
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if f_vr2(mid) > 0:
                    hi = mid
                else:
                    lo = mid
            r_min = 0.5 * (lo + hi)
        r_p_true[i] = r_min

        # Integrate from r_min to R using substitution r = r_min + (R - r_min) * s^2 to remove 1/sqrt(r-r_min) singularity
        s_nodes, w_nodes = np.polynomial.legendre.leggauss(96)
        s = 0.5 * (s_nodes + 1.0)
        ws = 0.5 * w_nodes
        r_pts = r_min + (R - r_min) * s ** 2
        dr_ds = 2.0 * (R - r_min) * s
        vr2 = np.array([max(f_vr2(rp), 0.0) for rp in r_pts])
        vr = np.sqrt(np.maximum(vr2, 1e-30))
        v_tot = np.array([math.sqrt(max(-2.0 * star.phi(rp), 1e-30)) for rp in r_pts])
        rho_pts = np.array([star.rho(rp) for rp in r_pts])
        cs_pts = np.array([max(star.cs(rp), 1.0) for rp in r_pts])
        # Factor of 2 for inbound + outbound legs; dt = dr / vr
        # Avoid exact endpoint s=0 singularity safely (gauss nodes avoid s=0)
        dt_ds = dr_ds / vr
        t_cross[i] = 2.0 * float(np.sum(ws * dt_ds))

        # 1. HGS25 Eq. (50) constant-v_max approximation: F = -4 pi G^2 m^2 rho lnL_eff v / v_max^3
        # dE = integral F * v dt = 2 * int (4 pi G^2 rho lnL_eff v^2 / v_max^3) dt
        dE_u = 2.0 * float(np.sum(ws * dt_ds * (4.0 * math.pi * G ** 2 * rho_pts * star.ln_lambda_eff * v_tot ** 2 / v_max_u ** 3)))
        c_de_const_v[i] = dE_u / norm_E

        # 2. Local-v Chandrasekhar DF: F = -4 pi G^2 m^2 rho lnL_eff / v^2, work F * v dt = 4 pi G^2 rho lnL_eff / v dt
        dE_loc = 2.0 * float(np.sum(ws * dt_ds * (4.0 * math.pi * G ** 2 * rho_pts * star.ln_lambda_eff / v_tot)))
        c_de_local_v[i] = dE_loc / norm_E

        # 3. Collisional Mach-dependent DF (Ostriker 1999 / Barausse 2007 / Genolini+2020 Eq. 5):
        #    M < 1: lnLambda_coll = 0.5 ln((1+M)/(1-M)) - M
        #    1 < M < 2: resonant cap lnLambda_coll = 0.5 ln((M+1)/(M-1)) capped smoothly at lnLambda_eff
        #    M >= 2: collisionless lnLambda_eff
        mach = v_tot / cs_pts
        lnL_coll = np.zeros_like(mach)
        sub = mach < 0.99
        lnL_coll[sub] = 0.5 * np.log((1.0 + mach[sub]) / (1.0 - mach[sub])) - mach[sub]
        res = (mach >= 0.99) & (mach < 2.0)
        lnL_coll[res] = np.minimum(0.5 * np.log((mach[res] + 1.0) / np.maximum(mach[res] - 1.0, 1e-3)) + 2.0,
                                   star.ln_lambda_eff * 1.5)
        sup = mach >= 2.0
        lnL_coll[sup] = star.ln_lambda_eff
        # Include smooth Coulomb + accretion base: here add resonant enhancement only where M>1,
        # and use collisional suppression where M<1 (for WD/NS interior)
        # Note: for NS (cs~0.68c, v~0.8c), M~1.1-1.6 (resonant!), whereas for WD (cs~0.017c, v~0.025c), M~1.5!
        dE_col = 2.0 * float(np.sum(ws * dt_ds * (4.0 * math.pi * G ** 2 * rho_pts * np.maximum(lnL_coll, 0.0) / v_tot)))
        c_de_coll[i] = dE_col / norm_E

        # Interior apsidal sweep delta_phi_in = 2 * int (l / r^2) dt
        dphi_in = 2.0 * float(np.sum(ws * dt_ds * (l_spec / r_pts ** 2)))
        # Outside r=R, a parabolic orbit covers 2 * arccos( (l^2/(GMR) - 1) ) = 2 * arccos(2y - 1)
        # Total Keplerian orbit with same l has phi_out_kep = 2 * (pi - arccos(2y - 1))
        phi_in_kep = 2.0 * math.acos(max(-1.0, min(1.0, 2.0 * y - 1.0)))
        domega_int[i] = dphi_in - phi_in_kep  # negative (retrograde) relative to Keplerian ellipse
        # 1PN GR apsidal shift per orbit for e -> 1: 6 pi G M / (c^2 r_p (1+e)) = 3 pi G M / (c^2 r_p)
        domega_gr[i] = 3.0 * math.pi * G * M / (C ** 2 * max(r_min, 100.0))

    return {
        "y": y_grid,
        "r_p_over_R": r_p_true / R,
        "c_de_const_v": c_de_const_v,
        "c_de_local_v": c_de_local_v,
        "c_de_coll": c_de_coll,
        "domega_int": domega_int,
        "domega_gr": domega_gr,
        "t_cross": t_cross,
    }


def t_consumption_ns_max_sec(m_kg: float) -> float:
    """Baumgarte & Shapiro (2021, arXiv:2101.12220) Eq. (17) maximum relativistic Bondi survival time:
    t_max ~ 2e7 s * (1e22 g / M_0) = 2e7 s * (1e19 kg / m_kg).
    Valid for polytropic EOS with Gamma >= 5/3 and M_max ~ 2.2 Msun.
    """
    return 2.0e7 * (1.0e19 / m_kg)


def t_sink_subsonic_sec(star: StarModel, m_kg: float, collisional: bool = True) -> float:
    """Time for a PBH already fully inside the star (r_apo = R) to sink to r_Bondi = G m / cs_c^2
    via subsonic dynamical friction (Genolini, Serpico & Tinyakov 2020 Eq. 5: lnL_coll ~ M^3/3).

    In a nearly uniform core Phi ~ -0.5 Omega^2 (R^2 - r^2), Omega = sqrt(4 pi G rho_c / 3),
    orbit velocity v ~ Omega r, so Mach M = Omega r / cs_c.
    Subsonic drag F = 4 pi G^2 m^2 rho_c (M^3 / 3) / v^2 = (4 pi / 3) G^2 m^2 rho_c v / cs_c^3.
    Energy E = 1/2 m v^2 + 1/2 m Omega^2 r^2 => dE/dt = -F v = -(4 pi / 3) G^2 m^2 rho_c v^2 / cs_c^3.
    Orbit-averaged <v^2> = E/m, so dE/dt = -(4 pi / 3) (G^2 m rho_c / cs_c^3) E,
    giving exponential decay with timescale tau_sink = 3 cs_c^3 / (4 pi G^2 m rho_c)!
    Wait: integrate down to r_B = G m / cs_c^2 (so ln(E_i/E_f) = 2 ln(R / r_B)).
    For collisionless (lnL_dyn ~ 10), dE/dt ~ -4 pi G^2 m^2 rho_c lnL_dyn / v, much faster!
    """
    r_B = max(G * m_kg / star.cs_c ** 2, 2.0 * G * m_kg / C ** 2)
    n_efold = max(2.0 * math.log(max(star.radius / r_B, 1.0)), 1.0)
    if collisional:
        tau = 3.0 * star.cs_c ** 3 / (4.0 * math.pi * G ** 2 * m_kg * star.rho_c)
        return tau * n_efold
    else:
        # Collisionless supersonic/transonic scaling at v ~ sqrt(GM/R)
        v_typ = math.sqrt(G * star.mass / star.radius)
        t_cl = (v_typ ** 3) / (4.0 * math.pi * G ** 2 * m_kg * star.rho_c * star.ln_lambda_dyn)
        return t_cl


def t_consumption_wd_bondi_sec(star: StarModel, m_kg: float, lam: float = 0.5) -> float:
    """Spherical Bondi consumption time for a PBH at the center of a WD:
    dM/dt = 4 pi lambda G^2 M^2 rho_c / cs_c^3  =>  t_cons = cs_c^3 / (4 pi lambda G^2 rho_c m_0).
    Note: for WD, lambda = 0.25 (Gamma=5/3) to 0.707 (Gamma=4/3); 0.5 is representative for Gamma=1.45.
    """
    return (star.cs_c ** 3) / (4.0 * math.pi * lam * G ** 2 * star.rho_c * m_kg)


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    out_dir.mkdir(parents=True, exist_ok=True)
    models = make_star_models()
    summary = {}
    for name, st in models.items():
        tab = interior_crossing_table(st, n_rp=120)
        summary[name] = {
            "kind": st.kind,
            "M_msun": st.mass / M_SUN,
            "R_km": st.radius / 1e3,
            "rho_c_kgm3": st.rho_c,
            "cs_c_over_c": st.cs_c / C,
            "gamma_eos": st.gamma_eos,
            "c_de_const_v_y0": float(tab["c_de_const_v"][0]),
            "c_de_local_v_y0": float(tab["c_de_local_v"][0]),
            "c_de_coll_y0": float(tab["c_de_coll"][0]),
            "c_de_hgs25_exact": C_HGS25_DE,
            "c_de_const_v_mean_y": float(np.mean(tab["c_de_const_v"])),
            "c_de_local_v_mean_y": float(np.mean(tab["c_de_local_v"])),
            "c_de_coll_mean_y": float(np.mean(tab["c_de_coll"])),
            "domega_int_rad_y05": float(np.interp(0.5, tab["y"], tab["domega_int"])),
            "domega_gr_rad_y05": float(np.interp(0.5, tab["y"], tab["domega_gr"])),
            "t_cross_s_y05": float(np.interp(0.5, tab["y"], tab["t_cross"])),
        }
        if "NS" in name:
            summary[name]["t_cons_1e18g_yr"] = t_consumption_ns_max_sec(1e15) / YR
            summary[name]["t_cons_1e21g_yr"] = t_consumption_ns_max_sec(1e18) / YR
            summary[name]["t_sink_coll_1e18g_yr"] = t_sink_subsonic_sec(st, 1e15, True) / YR
            summary[name]["t_sink_cl_1e18g_yr"] = t_sink_subsonic_sec(st, 1e15, False) / YR
            summary[name]["t_sink_coll_1e21g_yr"] = t_sink_subsonic_sec(st, 1e18, True) / YR
        else:
            lam = 0.25 if st.gamma_eos > 1.6 else 0.55
            summary[name]["t_cons_1e18g_yr"] = t_consumption_wd_bondi_sec(st, 1e15, lam) / YR
            summary[name]["t_cons_1e19g_yr"] = t_consumption_wd_bondi_sec(st, 1e16, lam) / YR
            summary[name]["t_cons_1e21g_yr"] = t_consumption_wd_bondi_sec(st, 1e18, lam) / YR
            summary[name]["t_cons_1e22g_yr"] = t_consumption_wd_bondi_sec(st, 1e19, lam) / YR
            summary[name]["t_sink_coll_1e18g_yr"] = t_sink_subsonic_sec(st, 1e15, True) / YR
            summary[name]["t_sink_coll_1e21g_yr"] = t_sink_subsonic_sec(st, 1e18, True) / YR
        if st._tables and "P_c" in st._tables:
            summary[name]["P_c_1e34"] = st._tables["P_c"] / 1e34
            summary[name]["lapse_c"] = st._tables["lapse_c"]
        # Save crossing table CSV for primary models
        np.savetxt(
            out_dir / f"crossing_{name}.csv",
            np.column_stack([
                tab["y"], tab["r_p_over_R"], tab["c_de_const_v"], tab["c_de_local_v"],
                tab["c_de_coll"], tab["domega_int"], tab["domega_gr"], tab["t_cross"],
            ]),
            delimiter=",",
            header="y,r_p_over_R,c_de_const_v,c_de_local_v,c_de_coll,domega_int_rad,domega_gr_rad,t_cross_s",
            comments="",
        )

    with open(out_dir / "profiles_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
