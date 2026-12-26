"""PC-002282: Coupled semi-analytic jet-head + lateral cocoon + cooling + gravity ODE model
(extending Bromberg et al. 2011, arXiv:1107.1326) + episodic duty-cycle & z=15->6 BH growth
with Huško et al. (2025, arXiv:2410.09450v2) / Ricarte et al. (2023) MAD BZ jet efficiency & spin evolution.

All physical constants in cgs; normalized hydro comparison units match jet2d_hllc.cpp:
  r_0 = 1, rho_eq(r_0) = 1, GM = 1 => v_K(r_0) = 1, t_ff(r_0) = 1.
"""
from __future__ import annotations

import csv
import json
import math
import os
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))

# Physical & cosmological constants (cgs)
G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
M_SUN = 1.98847e33
M_P = 1.67262192e-24
SIGMA_T = 6.6524587e-25
PC_CM = 3.08567758e18
SEC_YR = 365.25 * 86400.0
SEC_MYR = 1e6 * SEC_YR
# Pure-H Eddington luminosity (matches Huško+2025 Eq. 1): L_Edd = 1.257e38 (M/M_sun) erg/s
L_EDD_PER_MSUN = 4.0 * math.pi * G_CGS * M_SUN * M_P * C_CGS / SIGMA_T
MDOT_EDD_10_PER_MSUN = L_EDD_PER_MSUN / (0.1 * C_CGS**2)
T_SAL_MYR = (0.1 * C_CGS**2 * M_SUN) / L_EDD_PER_MSUN / SEC_MYR  # 45.06 Myr

# Planck18 flat LCDM (H0=67.4 km/s/Mpc, Om=0.315, Ol=0.685)
H0_S = 67.4e5 / (1e6 * PC_CM)
OM_M, OM_L = 0.315, 0.685


def cosmic_time_myr(z: float) -> float:
    a = 1.0 / (1.0 + z)
    arg = math.sqrt(OM_L / OM_M) * a**1.5
    return (2.0 / (3.0 * H0_S * math.sqrt(OM_L))) * math.asinh(arg) / SEC_MYR


def redshift_from_time_myr(t_myr: float) -> float:
    x = 1.5 * H0_S * math.sqrt(OM_L) * t_myr * SEC_MYR
    a = (math.sqrt(OM_M / OM_L) * math.sinh(x)) ** (2.0 / 3.0)
    return 1.0 / a - 1.0


def rho_ambient_norm(r: float, theta: float, beta: float, hr: float, delta_p: float) -> float:
    ct = math.cos(theta)
    return (r ** (-beta)) * (delta_p + (1.0 - delta_p) * math.exp(-(ct * ct) / (2.0 * hr * hr)))


def integrate_cocoon_ode(
    L_j: float,
    theta_j_deg: float,
    v_j: float = 10.0,
    hr: float = 0.25,
    beta: float = 1.5,
    delta_p: float = 0.1,
    chi_cool: float = 1e9,
    v_in_frac: float = 0.5,
    gam_c: float = 5.0 / 3.0,
    r_in: float = 1.0,
    r_out: float = 30.0,
    t_max: float = 12.0,
    gravity_on: bool = True,
    uniform_static: bool = False,
    pure_b11_limit: bool = False,
    c_col: float = 0.70,
    eta_inj: float = 1.0,
    n_out: int = 200,
    rtol: float = 1e-7,
    atol: float = 1e-9,
) -> dict:
    """Coupled 3-ODE model for (z_h, r_c, E_c) of a collimated jet + pressurized cocoon
    propagating through a stratified, flattened, gravitating, radiatively cooling nucleus.

    Matches jet2d_hllc.cpp cooling law: t_cool(r, rho) = chi_cool * t_ff(r_in) / rho.
    When pure_b11_limit=True (uniform static, Ltilde_N << 1, gam_c=4/3), recovers exact
    Bromberg et al. (2011, arXiv:1107.1326) Table 1 scaling: z_h ~ t^0.60, r_c ~ t^0.60, P_c ~ t^-0.80.
    """
    th0 = math.radians(theta_j_deg)
    L1 = 0.5 * L_j
    F1 = L_j / v_j  # one-sided Newtonian thrust = Mdot_j * v_j = 2 L1 / v_j
    t_ff0 = r_in**1.5

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        z_h = max(y[0], 1e-4 if pure_b11_limit else r_in)
        r_c = max(y[1], (1e-4 * math.sin(th0)) if pure_b11_limit else (r_in * math.sin(th0)))
        E_c = max(y[2], 1e-18)

        if uniform_static:
            rho_h = 1.0
            rho_lat = 1.0
            rho_bar = 1.0
            P_ram_eq = 0.0
            g_h = 0.0
        else:
            rho_h = rho_ambient_norm(z_h, 0.0, beta, hr, delta_p)
            th_eff = math.atan2(r_c, 0.5 * z_h)
            rho_lat = rho_ambient_norm(max(r_c, r_in), th_eff, beta, hr, delta_p)
            rho_bar = math.sqrt(rho_h * rho_lat)
            P_amb_lat = rho_lat / (gam_c * (beta + 1.0) * max(r_c, r_in))
            v_in = v_in_frac / math.sqrt(max(r_c, r_in))
            P_ram_eq = rho_lat * v_in * v_in + P_amb_lat
            g_h = (1.0 / (z_h * z_h)) if gravity_on else 0.0

        V_c = (2.0 * math.pi / 3.0) * r_c * r_c * z_h
        P_c = (gam_c - 1.0) * E_c / V_c

        A_uncol = math.pi * (z_h * math.sin(th0)) ** 2
        A_col = math.pi * (c_col * th0) ** 2 * (F1 / (math.pi * max(P_c, 1e-24)))
        if pure_b11_limit:
            A_j = A_col
            Ltilde_N = F1 / max(A_j * rho_h * v_j * v_j, 1e-30)
            v_h = v_j * math.sqrt(max(Ltilde_N, 1e-30))
        else:
            A_j = min(A_uncol, max(A_col, 1e-6 * A_uncol))
            Ltilde_N = F1 / max(A_j * rho_h * v_j * v_j, 1e-30)
            v_h = v_j / (1.0 + 1.0 / math.sqrt(max(Ltilde_N, 1e-30)))
            if gravity_on and not uniform_static:
                v_h = max(0.0, v_h - 0.1 * g_h * min(t, 1.0))

        dP = P_c - P_ram_eq
        r_floor = max(r_in * math.sin(th0) * 1.01, math.sqrt(A_j / math.pi))
        if dP > 0.0:
            v_c = math.sqrt(dP / max(rho_lat, 1e-30))
        else:
            # Smoothly taper compression toward zero as r_c approaches nozzle/jet radius (avoids ODE stiffness)
            ramp = min(max((r_c - r_floor) / max(0.1 * r_floor, 1e-6), 0.0), 1.0)
            v_c = -0.25 * ramp * math.sqrt(-dP / max(rho_lat, 1e-30))

        dVc_dt = (2.0 * math.pi / 3.0) * (2.0 * r_c * v_c * z_h + r_c * r_c * v_h)
        if pure_b11_limit:
            dE_dt = eta_inj * L1
        elif uniform_static:
            dE_dt = eta_inj * L1 * max(1.0 - v_h / v_j, 0.05) - P_c * max(dVc_dt, 0.0)
        else:
            t_cool_loc = chi_cool * t_ff0 / max(rho_bar, 1e-4)
            L_cool = (E_c / t_cool_loc) if chi_cool < 1e5 else 0.0
            dE_dt = eta_inj * L1 * max(1.0 - v_h / v_j, 0.05) - P_c * max(dVc_dt, 0.0) - L_cool

        return np.array([v_h, v_c, dE_dt])

    if pure_b11_limit:
        y0 = np.array([1e-3, 1e-3 * math.sin(th0), 1e-8 * L1])
    else:
        y0 = np.array([r_in * 1.05, r_in * math.sin(th0) * 1.05, 1e-4 * L1 + 1e-8])
    t_eval = np.linspace(0.0, t_max, n_out)
    # Adaptive RK45 (no rtol clamp; avoids adaptive stall via smooth r_floor ramp above)
    sol = solve_ivp(rhs, (0.0, t_max), y0, method="RK45", t_eval=t_eval, rtol=rtol, atol=atol, max_step=0.25)

    zh, rc, Ec = sol.y[0], sol.y[1], sol.y[2]
    idx_b = np.where(zh >= 0.85 * r_out)[0]
    if idx_b.size > 0:
        ib = int(idx_b[0])
        if ib > 0 and zh[ib] > zh[ib - 1]:
            frac = (0.85 * r_out - zh[ib - 1]) / (zh[ib] - zh[ib - 1])
            t_break = float(sol.t[ib - 1] + frac * (sol.t[ib] - sol.t[ib - 1]))
        else:
            t_break = float(sol.t[ib])
    else:
        t_break = np.inf
    i_end = int(idx_b[0]) if idx_b.size > 0 else (len(sol.t) - 1)
    th_c_deg = np.degrees(np.arctan2(rc, zh))
    th_c_max_deg = float(np.max(th_c_deg[: i_end + 1]))

    th_grid = np.linspace(0.0, 0.5 * math.pi, 400)
    w_disk = np.sin(th_grid) * np.exp(-(np.cos(th_grid) ** 2) / (2.0 * hr * hr))
    w_tot = float(np.trapezoid(w_disk, th_grid))
    mask_open = th_grid > math.radians(min(th_c_max_deg, 90.0))
    f_in_geom = float(np.trapezoid(w_disk[mask_open], th_grid[mask_open]) / max(w_tot, 1e-30))

    Vc_end = (2.0 * math.pi / 3.0) * rc[i_end] ** 2 * zh[i_end]
    Pc_end = (gam_c - 1.0) * Ec[i_end] / max(Vc_end, 1e-30)
    rho_eq_3 = rho_ambient_norm(3.0, 0.5 * math.pi, beta, hr, delta_p)
    P_ram_3 = rho_eq_3 * (v_in_frac**2 / 3.0 + 1.0 / (gam_c * (beta + 1.0) * 3.0))

    # Characteristic equatorial inflow momentum flux at r_in (two-sided)
    Mdot_eq0 = 4.0 * math.pi * (r_in**2) * w_tot * v_in_frac
    Pdot_eq0 = Mdot_eq0 * v_in_frac
    Pi_j = F1 / max(Pdot_eq0, 1e-30)
    choked = bool(Pc_end > P_ram_3 and th_c_max_deg > (90.0 - math.degrees(2.0 * hr)))

    return {
        "L_j": L_j, "theta_j_deg": theta_j_deg, "hr": hr, "beta": beta,
        "chi_cool": chi_cool, "delta_p": delta_p, "Pi_j": float(Pi_j),
        "t_break": t_break, "broken_out": bool(np.isfinite(t_break)),
        "theta_c_max_deg": th_c_max_deg,
        "Pc_over_Pram3": float(Pc_end / max(P_ram_3, 1e-30)),
        "f_in_geom": f_in_geom,
        "choked": choked,
        "t": sol.t, "z_h": zh, "r_c": rc, "E_c": Ec, "theta_c_deg": th_c_deg,
    }


def husko2025_jet_efficiency(a: float, f_edd: float, kappa: float = 0.05, phi_override: float | None = None) -> float:
    """Exact Huško et al. (2025, arXiv:2410.09450v2) Eqs. (3)-(5) MAD BZ jet efficiency."""
    a_abs = abs(a)
    r_H = 1.0 + math.sqrt(max(1.0 - a_abs * a_abs, 0.0))
    Om_H = a_abs / (2.0 * r_H)
    if phi_override is not None:
        phi_bh = phi_override
    else:
        phi_mad = -20.2 * a_abs**3 - 14.9 * a_abs**2 + 34.0 * a_abs + 52.6
        x = max(f_edd, 0.0) / 1.88
        xp = x**1.29
        phi_bh = (xp / (1.0 + xp)) * phi_mad
    eps = (kappa / (4.0 * math.pi)) * (phi_bh**2) * (Om_H**2) * (1.0 + 1.38 * Om_H**2 - 9.2 * Om_H**4)
    return float(max(eps, 0.0))


def isco_le(a: float) -> tuple[float, float, float]:
    """Exact Bardeen, Press & Teukolsky (1972) r_ISCO, l_ISCO, e_ISCO."""
    a = max(min(a, 0.998), -0.998)
    z1 = 1.0 + (1.0 - a * a) ** (1.0 / 3.0) * ((1.0 + a) ** (1.0 / 3.0) + (1.0 - a) ** (1.0 / 3.0))
    z2 = math.sqrt(3.0 * a * a + z1 * z1)
    sgn = 1.0 if a >= 0.0 else -1.0
    r_isco = 3.0 + z2 - sgn * math.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2))
    e_isco = math.sqrt(1.0 - 2.0 / (3.0 * r_isco))
    l_isco = (2.0 / (3.0 * math.sqrt(3.0))) * (1.0 + 2.0 * math.sqrt(3.0 * r_isco - 2.0))
    return r_isco, l_isco, e_isco


def husko2025_dadt(a: float, f_edd: float, eps_jet: float, eps_wind_frac: float = 0.0) -> float:
    """Exact Huško et al. (2025, arXiv:2410.09450v2) Eqs. (9)-(12) spin evolution da/(dM_acc/M).
    Note: inside Eq. (11) bracket, |a| and |Omega_H| = |a|/(2 r_H) ensure EM torques always spin down
    toward a=0 for both prograde and retrograde spins (sign carried by -sgn(a)).
    """
    _, l_isco, e_isco = isco_le(a)
    s_thin = l_isco - 2.0 * a * e_isco
    s_min = 0.86 - 1.94 * a
    xi = 0.017 * max(f_edd, 0.0)
    s_hd = (s_thin + s_min * xi) / (1.0 + xi)
    a_abs = max(abs(a), 1e-6)
    r_H = 1.0 + math.sqrt(max(1.0 - a_abs * a_abs, 0.0))
    Om_H = a_abs / (2.0 * r_H)
    k = 0.23 if a < 0.0 else min(0.35, 0.1 + 0.5 * a)
    sgn = 1.0 if a >= 0.0 else -1.0
    eps_em = eps_jet + eps_wind_frac
    s_em = -sgn * eps_em * (1.0 / (k * Om_H) - 2.0 * a_abs)
    return float(s_hd + s_em)


def pi_eff_from_params(
    eps_j: float,
    v_j_over_c: float,
    hr: float,
    theta_j_deg: float,
    chi_cool: float,
    alpha_hr: float = 1.0,
    alpha_th: float = 0.5,
    alpha_cool: float = 0.35,
) -> float:
    """Dimensionless effective cocoon-choking parameter mapped from HLLC/ODE threshold."""
    return (
        (eps_j / 0.01)
        * (0.1 / v_j_over_c)
        * (0.25 / hr) ** alpha_hr
        * (theta_j_deg / 15.0) ** alpha_th
        * (min(chi_cool, 2.0) / 0.5) ** alpha_cool
    )


def fit_hydro_logistic() -> dict:
    """Fit 2D HLLC hydro inflow survival f_in_supp(L_j, theta_j, H/R, chi_cool) directly
    via log-odds regression: ln((1-f)/f) = c0 + a*ln(Pi_j) + b*ln(sin th_j) + c*ln(H/R) + d*log10(1+1/chi).
    """
    hpath = os.path.join(HERE, "hydro_grid_summary.csv")
    if not os.path.exists(hpath):
        return {"available": False}
    rows = [r for r in csv.DictReader(open(hpath)) if float(r["L_j"]) > 0.0]
    X, y_r0, y_3r0 = [], [], []
    for r in rows:
        Pi = float(r["Pi_j"])
        sth = math.sin(math.radians(float(r["theta_j_deg"])))
        hr = float(r["hr"])
        chi = 1e9 if r["chi_cool"] in ("inf", "1e9") else float(r["chi_cool"])
        cf = math.log10(1.0 + 1.0 / chi) if chi < 1e5 else 0.0
        fr = min(max(float(r["f_in_supp_r0"]), 1e-4), 1.0 - 1e-4)
        f3 = min(max(float(r["f_in_supp_3r0"]), 1e-4), 1.0 - 1e-4)
        X.append([1.0, math.log(Pi), math.log(sth), math.log(hr), cf])
        y_r0.append(math.log((1.0 - fr) / fr))
        y_3r0.append(math.log((1.0 - f3) / f3))
    X = np.array(X)
    t_crit_95 = 2.570581836  # Student-t (df = 10 - 5 = 5, two-sided 95%)
    out = {"available": True, "n_runs": len(rows), "dof": len(rows) - X.shape[1]}
    # Hat matrix diagonals (leverage)
    XtX_inv = np.linalg.inv(X.T @ X)
    H_diag = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    out["max_leverage"] = round(float(np.max(H_diag)), 3)
    out["max_leverage_run"] = rows[int(np.argmax(H_diag))]["run_id"]
    for key, y in [("r0", np.array(y_r0)), ("3r0", np.array(y_3r0))]:
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - (X @ coef)
        dof = len(y) - X.shape[1]
        s2 = float(np.sum(resid ** 2) / dof)
        cov = s2 * XtX_inv
        f_pred = 1.0 / (1.0 + np.exp(X @ coef))
        f_true = 1.0 / (1.0 + np.exp(y))
        rms = float(np.sqrt(np.mean((f_pred - f_true) ** 2)))
        # Leave-one-out RMSE on f_in
        loo_errs = []
        for k in range(len(y)):
            mask = np.arange(len(y)) != k
            ck, *_ = np.linalg.lstsq(X[mask], y[mask], rcond=None)
            fp_k = 1.0 / (1.0 + math.exp(float(X[k] @ ck)))
            loo_errs.append((fp_k - float(f_true[k])) ** 2)
        loo_rms = float(np.sqrt(np.mean(loo_errs)))

        def pi_crit_and_ci(th_deg: float, hr_val: float, chi_val: float) -> tuple[float, list[float]]:
            cf = math.log10(1.0 + 1.0 / chi_val) if chi_val < 1e5 else 0.0
            v = np.array([1.0, 0.0, math.log(math.sin(math.radians(th_deg))), math.log(hr_val), cf])
            g = -float(v @ coef) / float(coef[1])  # ln(Pi_crit)
            # Delta method gradient dg / dcoef
            grad = -v / float(coef[1])
            grad[1] = float(v @ coef) / (float(coef[1]) ** 2)
            se_g = math.sqrt(max(float(grad @ cov @ grad), 0.0))
            return float(math.exp(g)), [round(float(math.exp(g - t_crit_95 * se_g)), 1), round(float(math.exp(g + t_crit_95 * se_g)), 1)]

        pc_15, ci_15 = pi_crit_and_ci(15.0, 0.25, 1e9)
        pc_30, ci_30 = pi_crit_and_ci(30.0, 0.25, 1e9)
        pc_45, ci_45 = pi_crit_and_ci(45.0, 0.25, 1e9)
        pc_h15, ci_h15 = pi_crit_and_ci(30.0, 0.15, 1e9)
        pc_h40, ci_h40 = pi_crit_and_ci(30.0, 0.40, 1e9)
        pc_c01, ci_c01 = pi_crit_and_ci(30.0, 0.25, 0.1)
        out[key] = {
            "c0": round(float(coef[0]), 4),
            "a_Pi": round(float(coef[1]), 4),
            "b_sinth": round(float(coef[2]), 4),
            "c_hr": round(float(coef[3]), 4),
            "d_cool": round(float(coef[4]), 4),
            "rms_f_in": round(rms, 4),
            "loo_rms_f_in": round(loo_rms, 4),
            "Pi_crit_t15_hr25_ad": round(pc_15, 2), "ci95_t15_hr25_ad": ci_15,
            "Pi_crit_t30_hr25_ad": round(pc_30, 2), "ci95_t30_hr25_ad": ci_30,
            "Pi_crit_t45_hr25_ad": round(pc_45, 2), "ci95_t45_hr25_ad": ci_45,
            "Pi_crit_t30_hr15_ad": round(pc_h15, 2), "ci95_t30_hr15_ad": ci_h15,
            "Pi_crit_t30_hr40_ad": round(pc_h40, 2), "ci95_t30_hr40_ad": ci_h40,
            "Pi_crit_t30_hr25_c01": round(pc_c01, 2), "ci95_t30_hr25_c01": ci_c01,
        }
    return out


def hydro_pi_crit(fit: dict, theta_j_deg: float, hr: float, chi_cool: float, radius: str = "r0") -> float:
    """Critical Pi_j where HLLC-calibrated equatorial inflow survival drops to 0.5."""
    c = fit[radius]
    cf = math.log10(1.0 + 1.0 / chi_cool) if chi_cool < 1e5 else 0.0
    rhs = -c["c0"] - c["b_sinth"] * math.log(math.sin(math.radians(theta_j_deg))) - c["c_hr"] * math.log(hr) - c["d_cool"] * cf
    return float(math.exp(rhs / c["a_Pi"]))


def evolve_bh_growth(
    M0_msun: float = 1e4,
    a0: float = 0.7,
    f_edd_supply: float = 10.0,
    z_start: float = 15.0,
    z_end: float = 6.0,
    hr: float = 0.25,
    theta_j_deg: float = 30.0,
    chi_cool: float = 0.5,
    v_j_over_c: float = 0.1,
    v_in_over_c: float = 0.003,
    t_fb_over_t_ep: float = 3.0,
    jet_on: bool = True,
    kappa_bz: float = 0.05,
    phi_override: float | None = None,
    hydro_fit: dict | None = None,
    f_sup_choked: float = 0.1,
    dt_myr: float = 0.05,
    spin_mode: str = "husko2025",
    phi_uses_feff: bool = False,
    M_cap_msun: float = math.inf,
) -> dict:
    """4th-order RK4 integration of (ln M, a) from z_start to z_end using
    Pi_j = eps_jet / ((v_j/c) * (v_in/c)) compared against the 2D HLLC-calibrated threshold
    Pi_crit(theta_j, H/R, chi_cool).
    Default dt_myr=0.05 ensures explicit RK4 stability even for stiff f_sup=30 spin-down.
    If phi_uses_feff=False (default), Eqs. 4 & 10 use f_edd_supply (pure on/off burst model);
    if phi_uses_feff=True, Eqs. 4 & 10 self-consistently use the time-averaged f_eff.
    """
    t0 = cosmic_time_myr(z_start)
    t1 = cosmic_time_myr(z_end)
    n_steps = max(int(math.ceil((t1 - t0) / dt_myr)), 1)
    dt = (t1 - t0) / n_steps

    # Compute exact HLLC-calibrated critical Pi_j(theta_j, H/R, chi_cool) at r_0
    if hydro_fit and hydro_fit.get("available"):
        c_fit = hydro_fit["r0"]
        Pi_crit = hydro_pi_crit(hydro_fit, theta_j_deg, hr, chi_cool, "r0")
        a_pi = c_fit["a_Pi"]
    else:
        Pi_crit = 69.6
        a_pi = 0.425

    def duty_from_eps(eps_j: float) -> tuple[float, float]:
        Pi_j = eps_j / max(v_j_over_c * v_in_over_c, 1e-12)
        ratio = max(Pi_j / max(Pi_crit, 1e-12), 1e-12)
        f_active = 1.0 / (1.0 + ratio ** a_pi)
        # Note: abrupt 1.79x step at Pi_j == Pi_crit models onset of cocoon-choked fallback cycle
        if Pi_j > Pi_crit:
            f_duty = f_sup_choked + (1.0 - f_sup_choked) * f_active / (1.0 + t_fb_over_t_ep * (1.0 - f_active) * math.sqrt(ratio))
        else:
            f_duty = f_active
        return f_duty, Pi_j

    def rates(lnM: float, a_val: float) -> tuple[float, float, float, float, float, float]:
        if math.exp(lnM) >= M_cap_msun:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        if not jet_on:
            eps_j = 0.0
            f_duty = 1.0
            f_eff = f_edd_supply
            f_husko = f_edd_supply
            eps_loss = 0.10 if f_edd_supply <= 1.0 else min(0.10 / math.sqrt(f_edd_supply), 0.10)
            Pi_j = 0.0
        else:
            if phi_uses_feff:
                f_husko = f_edd_supply
                for _ in range(12):
                    ej_t = husko2025_jet_efficiency(a_val, f_husko, kappa=kappa_bz, phi_override=phi_override)
                    fd_t, _ = duty_from_eps(ej_t)
                    f_new = max(fd_t * f_edd_supply, 1e-6)
                    if abs(f_new - f_husko) < 1e-8 * f_husko:
                        f_husko = f_new
                        break
                    f_husko = 0.5 * f_husko + 0.5 * f_new
                eps_j = husko2025_jet_efficiency(a_val, f_husko, kappa=kappa_bz, phi_override=phi_override)
                f_duty, Pi_j = duty_from_eps(eps_j)
                f_eff = f_duty * f_edd_supply
            else:
                f_husko = f_edd_supply
                eps_j = husko2025_jet_efficiency(a_val, f_edd_supply, kappa=kappa_bz, phi_override=phi_override)
                f_duty, Pi_j = duty_from_eps(eps_j)
                f_eff = f_duty * f_edd_supply
            eps_loss = min(eps_j + (0.05 if f_edd_supply > 1.0 else 0.10), 0.90)
        dlnM_acc_dt = f_eff / T_SAL_MYR
        dlnM_dt = dlnM_acc_dt * (1.0 - eps_loss)
        da_dt = (husko2025_dadt(a_val, f_husko, eps_j) * dlnM_acc_dt) if spin_mode == "husko2025" else 0.0
        return dlnM_dt, da_dt, f_eff, f_duty, eps_j, Pi_j

    lnM = math.log(M0_msun)
    a = a0
    t_hist, M_hist, a_hist = [t0], [M0_msun], [a]
    f_eff_hist, fduty_hist, eps_hist, Pi_hist = [], [], [], []
    t_to_1e9 = 0.0 if lnM >= math.log(1e9) else math.inf
    ln_target = math.log(1e9)

    for s in range(n_steps):
        t_cur = t0 + s * dt
        lnM_prev = lnM
        k1_M, k1_a, fe, fd, ej, pij = rates(lnM, a)
        k2_M, k2_a, _, _, _, _ = rates(lnM + 0.5 * dt * k1_M, max(min(a + 0.5 * dt * k1_a, 0.998), -0.998))
        k3_M, k3_a, _, _, _, _ = rates(lnM + 0.5 * dt * k2_M, max(min(a + 0.5 * dt * k2_a, 0.998), -0.998))
        k4_M, k4_a, _, _, _, _ = rates(lnM + dt * k3_M, max(min(a + dt * k3_a, 0.998), -0.998))

        lnM = lnM + (dt / 6.0) * (k1_M + 2.0 * k2_M + 2.0 * k3_M + k4_M)
        if math.isfinite(M_cap_msun):
            lnM = min(lnM, math.log(M_cap_msun))
        a = max(min(a + (dt / 6.0) * (k1_a + 2.0 * k2_a + 2.0 * k3_a + k4_a), 0.998), -0.998)

        if not math.isfinite(t_to_1e9) and lnM >= ln_target and lnM > lnM_prev:
            frac = (ln_target - lnM_prev) / (lnM - lnM_prev)
            t_to_1e9 = (t_cur - t0) + frac * dt

        t_hist.append(t_cur + dt)
        M_hist.append(math.exp(min(lnM, 700.0)))
        a_hist.append(a)
        f_eff_hist.append(fe)
        fduty_hist.append(fd)
        eps_hist.append(ej)
        Pi_hist.append(pij)

    t_arr = np.array(t_hist) - t0
    lnM_arr = np.log(np.maximum(M_hist, 1e-300))
    gf_100 = float(math.exp(min(np.interp(100.0, t_arr, lnM_arr) - math.log(M0_msun), 700.0)))
    gf_500 = float(math.exp(min(np.interp(500.0, t_arr, lnM_arr) - math.log(M0_msun), 700.0)))
    z_at_1e9 = float(redshift_from_time_myr(t0 + t_to_1e9)) if math.isfinite(t_to_1e9) else -1.0
    n_tail = max(int(0.2 * len(f_eff_hist)), 1)
    return {
        "M0_msun": M0_msun,
        "M_end_msun": M_hist[-1],
        "log10_M_end": round(lnM / math.log(10.0), 3),
        "log10_growth_z15_z6": round((lnM - math.log(M0_msun)) / math.log(10.0), 3),
        "growth_100myr": gf_100,
        "growth_500myr": gf_500,
        "t_to_1e9_myr": round(t_to_1e9, 2) if math.isfinite(t_to_1e9) else -1.0,
        "z_at_1e9": round(z_at_1e9, 2),
        "Pi_crit_used": round(Pi_crit, 2),
        "Pi_j_init": round(Pi_hist[0], 2),
        "Pi_j_end": round(Pi_hist[-1], 2),
        "a0": a0, "a_end": a, "dt_myr": dt, "t_span_myr": t1 - t0,
        "f_edd_supply": f_edd_supply,
        "f_eff_mean": float(np.mean(f_eff_hist)),
        "f_eff_eq": float(np.mean(f_eff_hist[-n_tail:])),
        "f_duty_mean": float(np.mean(fduty_hist)),
        "f_duty_eq": float(np.mean(fduty_hist[-n_tail:])),
        "eps_jet_mean": float(np.mean(eps_hist)),
        "eps_jet_end": float(eps_hist[-1]),
        "t_myr": t_hist, "M_hist": M_hist, "a_hist": a_hist,
    }


def calibrate_against_hydro() -> dict:
    """Calibrate ODE (c_col, eta_inj) against 2D HLLC hydro_grid_summary.csv if present."""
    hpath = os.path.join(HERE, "hydro_grid_summary.csv")
    if not os.path.exists(hpath):
        return {"available": False, "Pi_crit_cal": 1.5}
    rows = []
    with open(hpath) as f:
        for r in csv.DictReader(f):
            if float(r["L_j"]) > 0.0 and r.get("use_for_cal", "1") == "1":
                rows.append(r)
    if not rows:
        return {"available": False, "Pi_crit_cal": 1.5}

    def loss(params):
        c_col, eta_inj = params
        if not (0.1 <= c_col <= 3.0 and 0.1 <= eta_inj <= 2.0):
            return 1e6
        errs = []
        for r in rows:
            chi = 1e9 if r["chi_cool"] in ("inf", "1e9") else float(r["chi_cool"])
            s = integrate_cocoon_ode(
                L_j=float(r["L_j"]), theta_j_deg=float(r["theta_j_deg"]),
                v_j=float(r["v_j"]), hr=float(r["hr"]), beta=float(r["beta"]),
                delta_p=float(r["delta_p"]), chi_cool=chi, v_in_frac=float(r["v_in_frac"]),
                r_in=float(r["r_in"]), r_out=float(r["r_out"]), t_max=float(r["t_end"]),
                c_col=c_col, eta_inj=eta_inj, n_out=120,
            )
            f_hyd = float(r["f_in_supp_r0"])
            errs.append((s["f_in_geom"] - f_hyd) ** 2)
        return float(np.sqrt(np.mean(errs)))

    res = minimize(loss, x0=[0.7, 0.8], method="Nelder-Mead", options={"maxiter": 60})
    c_best, eta_best = float(res.x[0]), float(res.x[1])
    comp = []
    tb_errs = []
    for r in rows:
        chi = 1e9 if r["chi_cool"] in ("inf", "1e9") else float(r["chi_cool"])
        s = integrate_cocoon_ode(
            L_j=float(r["L_j"]), theta_j_deg=float(r["theta_j_deg"]),
            v_j=float(r["v_j"]), hr=float(r["hr"]), beta=float(r["beta"]),
            delta_p=float(r["delta_p"]), chi_cool=chi, v_in_frac=float(r["v_in_frac"]),
            r_in=float(r["r_in"]), r_out=float(r["r_out"]), t_max=float(r["t_end"]),
            c_col=c_best, eta_inj=eta_best, n_out=160,
        )
        tb_hyd = float(r["t_break"])
        if tb_hyd > 0 and np.isfinite(s["t_break"]):
            tb_errs.append(abs(s["t_break"] - tb_hyd) / tb_hyd)
        comp.append({
            "run_id": r["run_id"],
            "Pi_j": round(s["Pi_j"], 3),
            "f_in_hydro": round(float(r["f_in_supp_r0"]), 3),
            "f_in_ode": round(s["f_in_geom"], 3),
            "t_break_hydro": tb_hyd,
            "t_break_ode": round(s["t_break"], 3) if np.isfinite(s["t_break"]) else -1.0,
            "theta_c_hydro_deg": float(r["theta_c_tr_max_deg"]),
            "theta_c_ode_deg": round(s["theta_c_max_deg"], 1),
        })
    # Estimate empirical Pi_j threshold where f_in_hydro crosses 0.5
    pis = sorted([(c["Pi_j"], c["f_in_hydro"]) for c in comp])
    pi_crit = 1.5
    for k in range(len(pis) - 1):
        if (pis[k][1] - 0.5) * (pis[k + 1][1] - 0.5) <= 0 and pis[k + 1][1] != pis[k][1]:
            frac = (0.5 - pis[k][1]) / (pis[k + 1][1] - pis[k][1])
            pi_crit = pis[k][0] + frac * (pis[k + 1][0] - pis[k][0])
            break
    return {
        "available": True,
        "c_col_best": round(c_best, 4),
        "eta_inj_best": round(eta_best, 4),
        "f_in_rms_residual": round(float(res.fun), 4),
        "t_break_median_rel_err": round(float(np.median(tb_errs)), 3) if tb_errs else -1.0,
        "Pi_crit_hydro_interp": round(float(pi_crit), 3),
        "comparison": comp,
    }


def main():
    t0 = time.time()
    # 1. Exact Bromberg+2011 static uniform adiabatic collimated scaling check
    b11 = integrate_cocoon_ode(
        L_j=2.0, theta_j_deg=15.0, v_j=50.0, uniform_static=True, pure_b11_limit=True,
        gravity_on=False, gam_c=4.0 / 3.0, t_max=10.0, r_out=100.0, n_out=400, c_col=1.0,
    )
    m = (b11["t"] >= 1.0) & (b11["t"] <= 9.0)
    slope_zh = float(np.polyfit(np.log(b11["t"][m]), np.log(b11["z_h"][m]), 1)[0])
    slope_rc = float(np.polyfit(np.log(b11["t"][m]), np.log(b11["r_c"][m]), 1)[0])
    Vc = (2.0 * math.pi / 3.0) * b11["r_c"][m] ** 2 * b11["z_h"][m]
    Pc = (1.0 / 3.0) * b11["E_c"][m] / Vc
    slope_Pc = float(np.polyfit(np.log(b11["t"][m]), np.log(Pc), 1)[0])
    print(f"Bromberg+2011 pure limit: z_h~t^{slope_zh:.4f} (0.6000), r_c~t^{slope_rc:.4f} (0.6000), P_c~t^{slope_Pc:.4f} (-0.8000)")

    # ODE tolerance convergence check on representative nucleus case
    tol_conv = []
    for rtol in [1e-5, 1e-7, 1e-9]:
        s = integrate_cocoon_ode(L_j=10.0, theta_j_deg=15.0, hr=0.25, chi_cool=0.5, rtol=rtol, atol=rtol * 1e-2)
        tol_conv.append({"rtol": rtol, "t_break": float(s["t_break"]) if np.isfinite(s["t_break"]) else -1.0,
                         "f_in_geom": float(s["f_in_geom"]), "theta_c_max_deg": float(s["theta_c_max_deg"])})
    ref_t = tol_conv[-1]
    for tc in tol_conv:
        tc["rel_err_f_in"] = abs(tc["f_in_geom"] - ref_t["f_in_geom"]) / max(ref_t["f_in_geom"], 1e-12)
    print("ODE rtol convergence:", [(d["rtol"], round(d["rel_err_f_in"], 8)) for d in tol_conv])

    # 2. Calibrate ODE + fit empirical HLLC logistic law
    cal = calibrate_against_hydro()
    hfit = fit_hydro_logistic()
    c_col_use = cal.get("c_col_best", 0.70) if cal["available"] else 0.70
    eta_use = cal.get("eta_inj_best", 1.0) if cal["available"] else 1.0
    if cal["available"]:
        print(f"ODE-vs-Hydro calibration: c_col={c_col_use}, eta_inj={eta_use}, RMS(f_in)={cal['f_in_rms_residual']}, med_err(t_break)={cal['t_break_median_rel_err']}")
    if hfit.get("available"):
        print(f"Hydro log-odds fit (r0): a_Pi={hfit['r0']['a_Pi']}, b_sinth={hfit['r0']['b_sinth']}, c_hr={hfit['r0']['c_hr']}, d_cool={hfit['r0']['d_cool']}, RMS={hfit['r0']['rms_f_in']}")
        print(f"  Pi_crit(r0): 15°={hfit['r0']['Pi_crit_t15_hr25_ad']}, 30°={hfit['r0']['Pi_crit_t30_hr25_ad']}, 45°={hfit['r0']['Pi_crit_t45_hr25_ad']}, hr0.15={hfit['r0']['Pi_crit_t30_hr15_ad']}, hr0.40={hfit['r0']['Pi_crit_t30_hr40_ad']}, c0.1={hfit['r0']['Pi_crit_t30_hr25_c01']}")

    # 3. Semi-analytic phase diagram across (theta_j, L_j, H/R, chi_cool)
    phase_rows = []
    for hr in [0.15, 0.25, 0.40]:
        for th_j in [8.0, 15.0, 30.0]:
            for chi in [0.1, 0.5, 2.0, 1e9]:
                for L_j in [0.5, 2.0, 5.0, 15.0, 50.0, 200.0]:
                    s = integrate_cocoon_ode(
                        L_j=L_j, theta_j_deg=th_j, v_j=10.0, hr=hr, beta=1.5,
                        delta_p=0.1, chi_cool=chi, v_in_frac=0.5, r_out=30.0, t_max=15.0,
                        c_col=c_col_use, eta_inj=eta_use,
                    )
                    phase_rows.append({
                        "hr": hr, "theta_j_deg": th_j, "chi_cool": chi if chi < 1e5 else "inf",
                        "L_j": L_j, "Pi_j": round(s["Pi_j"], 3),
                        "broken_out": s["broken_out"],
                        "t_break": round(s["t_break"], 3) if np.isfinite(s["t_break"]) else -1,
                        "theta_c_max_deg": round(s["theta_c_max_deg"], 1),
                        "Pc_over_Pram3": round(s["Pc_over_Pram3"], 3),
                        "f_in_geom": round(s["f_in_geom"], 3),
                        "choked": s["choked"],
                    })
    with open(os.path.join(HERE, "ode_phase_grid.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(phase_rows[0].keys()))
        w.writeheader(); w.writerows(phase_rows)

    # 4. Critical Pi_j(theta_j, H/R, chi_cool) table where f_in_geom drops to 0.5
    pi_crit_rows = []
    for hr in [0.15, 0.25, 0.40]:
        for th_j in [8.0, 15.0, 30.0]:
            for chi in [0.1, 0.5, 2.0, 1e9]:
                L_scan = np.geomspace(0.05, 500.0, 20)
                f_prev, pi_prev = None, None
                pi_50 = -1.0
                for Lj in L_scan:
                    s = integrate_cocoon_ode(
                        L_j=float(Lj), theta_j_deg=th_j, v_j=10.0, hr=hr, beta=1.5,
                        delta_p=0.1, chi_cool=chi, v_in_frac=0.5, r_out=30.0, t_max=15.0,
                        c_col=c_col_use, eta_inj=eta_use, n_out=100,
                    )
                    if f_prev is not None and f_prev >= 0.5 and s["f_in_geom"] < 0.5:
                        frac = (0.5 - f_prev) / (s["f_in_geom"] - f_prev)
                        pi_50 = pi_prev + frac * (s["Pi_j"] - pi_prev)
                        break
                    f_prev, pi_prev = s["f_in_geom"], s["Pi_j"]
                pi_crit_rows.append({
                    "hr": hr, "theta_j_deg": th_j, "chi_cool": chi if chi < 1e5 else "inf",
                    "Pi_j_crit_f50": round(float(pi_50), 3),
                })

    # 5. Sub-question 2: RK4 BH growth from z=15 -> 6 + benchmarks
    t_z15, t_z6 = cosmic_time_myr(15), cosmic_time_myr(6)
    print(f"Cosmic ages: z=15 -> {t_z15:.1f} Myr, z=6 -> {t_z6:.1f} Myr, dt = {t_z6 - t_z15:.1f} Myr; t_Sal={T_SAL_MYR:.2f} Myr")
    g_edd = evolve_bh_growth(1e4, a0=0.0, f_edd_supply=1.0, jet_on=False, dt_myr=0.5)
    g_edd_exact = math.exp((1.0 - 0.1) * g_edd["t_span_myr"] / T_SAL_MYR)
    edd_err = abs(g_edd["M_end_msun"] / 1e4 - g_edd_exact) / g_edd_exact
    reg_01 = math.exp(0.9 * 0.1 * 500.0 / T_SAL_MYR)
    reg_05 = math.exp(0.9 * 0.5 * 500.0 / T_SAL_MYR)
    print(f"RK4 zero-jet Eddington rel err: {edd_err:.2e}")
    print(f"Regan+2019 check (0.1-0.5 Mdot_Edd, 500 Myr, eps_r=0.1): {reg_01:.2f} - {reg_05:.1f} (pub: 3 - 300; eps_r=0 gives {math.exp(0.1*500/T_SAL_MYR):.2f}-{math.exp(0.5*500/T_SAL_MYR):.1f})")

    # RK4 dt convergence on MAD jet growth (both f_sup=10 and stiff f_sup=30!)
    dt_conv = []
    for dt in [2.0, 1.0, 0.5, 0.25, 0.1]:
        ev = evolve_bh_growth(1e4, a0=0.9, f_edd_supply=10.0, jet_on=True, dt_myr=dt, hydro_fit=hfit)
        dt_conv.append({"f_sup": 10.0, "dt_myr": dt, "log10_M_end": ev["log10_M_end"], "M_end_msun": ev["M_end_msun"],
                        "a_end": round(ev["a_end"], 6), "f_eff_mean": round(ev["f_eff_mean"], 6), "t_to_1e9_myr": ev["t_to_1e9_myr"]})
    ref_M10 = dt_conv[-1]["M_end_msun"]
    for d in dt_conv:
        d["rel_err_M_vs_finest"] = abs(d["M_end_msun"] - ref_M10) / ref_M10
    dt_conv_30 = []
    for dt in [0.5, 0.25, 0.1, 0.05, 0.02]:
        ev = evolve_bh_growth(1e4, a0=0.9, f_edd_supply=30.0, jet_on=True, dt_myr=dt, hydro_fit=hfit)
        dt_conv_30.append({"f_sup": 30.0, "dt_myr": dt, "log10_M_end": ev["log10_M_end"], "M_end_msun": ev["M_end_msun"],
                           "a_end": round(ev["a_end"], 6), "f_eff_eq": round(ev["f_eff_eq"], 6), "t_to_1e9_myr": ev["t_to_1e9_myr"]})
    ref_M30 = dt_conv_30[-1]["M_end_msun"]
    for d in dt_conv_30:
        d["rel_err_M_vs_finest"] = abs(d["M_end_msun"] - ref_M30) / ref_M30
    print("RK4 dt conv (f_sup=10):", [(d["dt_myr"], round(d["a_end"], 4), f"{d['rel_err_M_vs_finest']:.2e}") for d in dt_conv])
    print("RK4 dt conv (f_sup=30):", [(d["dt_myr"], round(d["a_end"], 4), f"{d['rel_err_M_vs_finest']:.2e}") for d in dt_conv_30])

    # Growth grid (z=15 -> 6, dt_myr=0.05 for stability across f_sup=30)
    growth_rows = []
    for M0 in [1e2, 1e4]:
        for f_sup in [1.0, 3.0, 10.0, 30.0]:
            for th_j in [15.0, 30.0, 45.0]:
                for hr in [0.15, 0.25, 0.40]:
                    ev = evolve_bh_growth(M0, a0=0.9, f_edd_supply=f_sup, hr=hr, theta_j_deg=th_j,
                                          chi_cool=0.5, jet_on=True, dt_myr=0.05, hydro_fit=hfit)
                    growth_rows.append({
                        "M0_msun": M0, "f_edd_supply": f_sup, "theta_j_deg": th_j, "hr": hr,
                        "Pi_crit_r0": ev["Pi_crit_used"], "Pi_j_init": ev["Pi_j_init"], "Pi_j_end": ev["Pi_j_end"],
                        "log10_M_end": ev["log10_M_end"],
                        "t_to_1e9_myr": ev["t_to_1e9_myr"],
                        "z_at_1e9": ev["z_at_1e9"],
                        "growth_100myr": round(ev["growth_100myr"], 3) if ev["growth_100myr"] < 1e12 else -1,
                        "a_end": round(ev["a_end"], 4),
                        "f_duty_eq": round(ev["f_duty_eq"], 4),
                        "f_eff_eq": round(ev["f_eff_eq"], 4),
                        "eps_jet_end": round(ev["eps_jet_end"], 4),
                        "reaches_1e9_by_z6": bool(ev["t_to_1e9_myr"] > 0),
                    })
    with open(os.path.join(HERE, "growth_grid.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(growth_rows[0].keys()))
        w.writeheader(); w.writerows(growth_rows)

    # Special comparison tracks (dt_myr=0.05; downsample ::400 to match ~20 Myr cadence in JSON)
    special = {}
    for label, kw in [
        ("Edd_nojet_M1e4",      dict(M0_msun=1e4, a0=0.7, f_edd_supply=1.0, jet_on=False)),
        ("SE3_nojet_M1e4",      dict(M0_msun=1e4, a0=0.7, f_edd_supply=3.0, jet_on=False)),
        ("SE10_MAD_t15_hr25",   dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=15.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05)),
        ("SE10_MAD_t30_hr25",   dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05)),
        ("SE10_MAD_t45_hr25",   dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=45.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05)),
        ("SE10_MAD_t30_M1e2",   dict(M0_msun=1e2, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05)),
        ("SE10_MAD_t30_cool01", dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.25, chi_cool=0.1, kappa_bz=0.05)),
        ("SE10_SANE_k005_t30",  dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.25, chi_cool=1e9, kappa_bz=0.005)),
        ("SE10_SANE_phi10_t30", dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05, phi_override=10.0)),
        ("SE10_MAD_a01_t30",    dict(M0_msun=1e4, a0=0.1, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05)),
        ("SE10_MAD_t30_hr15",   dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.15, chi_cool=1e9, kappa_bz=0.05)),
        ("SE10_MAD_t30_hr40",   dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.40, chi_cool=1e9, kappa_bz=0.05)),
        ("SE30_MAD_t30_hr25",   dict(M0_msun=1e4, a0=0.9, f_edd_supply=30.0, theta_j_deg=30.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05)),
    ]:
        ev = evolve_bh_growth(**kw, dt_myr=0.05, hydro_fit=hfit)
        ev_cap = evolve_bh_growth(**kw, dt_myr=0.05, M_cap_msun=1e10, hydro_fit=hfit)
        entry = {k: v for k, v in ev.items() if k not in ("t_myr", "M_hist", "a_hist")}
        entry["t_hist_ds"] = [round(x, 2) for x in ev_cap["t_myr"][::400]]
        entry["M_hist_cap1e10_ds"] = [round(x, 2) for x in ev_cap["M_hist"][::400]]
        entry["a_hist_ds"] = [round(x, 4) for x in ev["a_hist"][::400]]
        special[label] = entry
        print(f"  {label:22s}: Pi_0={ev['Pi_j_init']:6.1f}->{ev['Pi_j_end']:5.1f} (crit={ev['Pi_crit_used']:5.1f}) t_1e9={ev['t_to_1e9_myr']:6.1f} (z={ev['z_at_1e9']:4.1f}) a_end={ev['a_end']:.4f} f_duty={ev['f_duty_eq']:.3f} f_eff={ev['f_eff_eq']:.2f}")

    # Alternative phi_uses_feff=True sensitivity (literal Huško+2025 Eq. 4 f_Edd = Mdot_BH,acc / Mdot_Edd)
    feff_sens = {}
    for label, kw in [
        ("MAD_t30_feff",        dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05)),
        ("MAD_t45_feff",        dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=45.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05)),
        ("MAD_t15_feff",        dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=15.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05)),
        ("SANE_k005_t30_feff",  dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.25, chi_cool=1e9, kappa_bz=0.005)),
        ("SANE_phi10_t30_feff", dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.25, chi_cool=1e9, kappa_bz=0.05, phi_override=10.0)),
    ]:
        ev = evolve_bh_growth(**kw, dt_myr=0.05, hydro_fit=hfit, phi_uses_feff=True)
        feff_sens[label] = {
            "a_end": round(ev["a_end"], 4), "Pi_j_end": ev["Pi_j_end"],
            "f_duty_eq": round(ev["f_duty_eq"], 4), "f_eff_eq": round(ev["f_eff_eq"], 4),
            "t_to_1e9_myr": ev["t_to_1e9_myr"], "z_at_1e9": ev["z_at_1e9"],
        }
        print(f"  [f_eff mode] {label:20s}: a_end={ev['a_end']:.4f} Pi={ev['Pi_j_end']:5.1f} f_eff={ev['f_eff_eq']:.2f} t_1e9={ev['t_to_1e9_myr']:.1f}")

    # Sensitivity sweeps around baseline SE10_MAD_t30_hr25
    sens = []
    for name, vals in [
        ("v_j_over_c", [0.03, 0.1, 0.3]),
        ("v_in_over_c", [0.001, 0.003, 0.01]),
        ("t_fb_over_t_ep", [1.0, 3.0, 10.0]),
        ("f_sup_choked", [0.0, 0.1, 0.3]),
        ("kappa_bz", [0.005, 0.02, 0.05]),
    ]:
        for val in vals:
            kw = dict(M0_msun=1e4, a0=0.9, f_edd_supply=10.0, theta_j_deg=30.0, hr=0.25, chi_cool=1e9, dt_myr=0.05, hydro_fit=hfit)
            kw[name] = val
            ev = evolve_bh_growth(**kw)
            sens.append({
                "param": name, "value": val, "f_eff_eq": round(ev["f_eff_eq"], 3),
                "f_duty_eq": round(ev["f_duty_eq"], 3), "a_end": round(ev["a_end"], 3),
                "t_to_1e9_myr": ev["t_to_1e9_myr"], "z_at_1e9": ev["z_at_1e9"],
            })

    out = {
        "runtime_sec": round(time.time() - t0, 2),
        "bromberg2011_scaling": {"slope_zh": round(slope_zh, 4), "slope_rc": round(slope_rc, 4), "slope_Pc": round(slope_Pc, 4)},
        "ode_rtol_convergence": tol_conv,
        "hydro_calibration": cal,
        "hydro_logistic_fit": hfit,
        "pi_crit_table": pi_crit_rows,
        "cosmology": {"t_z15_myr": round(t_z15, 2), "t_z6_myr": round(t_z6, 2), "dt_span_myr": round(t_z6 - t_z15, 2), "T_Sal_myr": round(T_SAL_MYR, 3)},
        "benchmarks": {
            "zero_jet_edd_rk4_rel_err": edd_err,
            "regan2019_500myr_growth_eps01": [round(reg_01, 2), round(reg_05, 1)],
            "regan2019_500myr_growth_eps0": [round(math.exp(0.1 * 500.0 / T_SAL_MYR), 2), round(math.exp(0.5 * 500.0 / T_SAL_MYR), 1)],
        },
        "growth_rk4_dt_convergence": dt_conv,
        "growth_rk4_dt_convergence_fsup30": dt_conv_30,
        "special_growth_cases": special,
        "feff_sensitivity_cases": feff_sens,
        "sensitivity_sweeps": sens,
    }
    with open(os.path.join(HERE, "ode_and_growth_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {out['runtime_sec']:.2f} s.")


if __name__ == "__main__":
    main()
