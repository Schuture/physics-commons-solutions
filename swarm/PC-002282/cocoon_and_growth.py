"""PC-002282 (Revised): Coupled semi-analytic 3-ODE cocoon check (Bromberg+2011),
direct bracketed 50%-suppression analysis and simulated limits from the 51-run 2D HLLC
grid (same-solid-angle theta > theta_j primary metric across v_j = 25, 50, 100),
in-sample light-jet descriptive scaling, and recomputed illustrative spin-regulated
BH growth ODE (Huško+2025 Eqs. 3-5, 9-12) using direct simulation interpolation
(zero extrapolation past simulated limits).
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
L_EDD_PER_MSUN = 4.0 * math.pi * G_CGS * M_SUN * M_P * C_CGS / SIGMA_T
T_SAL_MYR = (0.1 * C_CGS**2 * M_SUN) / L_EDD_PER_MSUN / SEC_MYR  # 45.055 Myr

# Planck18 flat LCDM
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
    th0 = math.radians(theta_j_deg)
    L1 = 0.5 * L_j
    F1 = L_j / v_j
    t_ff0 = r_in**1.5

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        z_h = max(y[0], 1e-4 if pure_b11_limit else r_in)
        r_c = max(y[1], (1e-4 * math.sin(th0)) if pure_b11_limit else (r_in * math.sin(th0)))
        E_c = max(y[2], 1e-18)

        if uniform_static:
            rho_h = rho_lat = rho_bar = 1.0
            P_ram_eq = g_h = 0.0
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

    y0 = np.array([1e-3, 1e-3 * math.sin(th0), 1e-8 * L1]) if pure_b11_limit else np.array([r_in * 1.05, r_in * math.sin(th0) * 1.05, 1e-4 * L1 + 1e-8])
    t_eval = np.linspace(0.0, t_max, n_out)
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

    Mdot_eq0 = 4.0 * math.pi * (r_in**2) * w_tot * v_in_frac
    Pdot_eq0 = Mdot_eq0 * v_in_frac
    Pi_j = F1 / max(Pdot_eq0, 1e-30)
    return {
        "L_j": L_j, "theta_j_deg": theta_j_deg, "hr": hr, "beta": beta,
        "chi_cool": chi_cool, "delta_p": delta_p, "Pi_j": float(Pi_j),
        "t_break": t_break, "broken_out": bool(np.isfinite(t_break)),
        "theta_c_max_deg": th_c_max_deg,
        "Pc_over_Pram3": float(Pc_end / max(P_ram_3, 1e-30)),
        "f_in_geom": f_in_geom,
        "t": sol.t, "z_h": zh, "r_c": rc, "E_c": Ec, "theta_c_deg": th_c_deg,
    }


def husko2025_jet_efficiency(a: float, f_edd: float, kappa: float = 0.05, phi_override: float | None = None) -> float:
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
    a = max(min(a, 0.998), -0.998)
    z1 = 1.0 + (1.0 - a * a) ** (1.0 / 3.0) * ((1.0 + a) ** (1.0 / 3.0) + (1.0 - a) ** (1.0 / 3.0))
    z2 = math.sqrt(3.0 * a * a + z1 * z1)
    sgn = 1.0 if a >= 0.0 else -1.0
    r_isco = 3.0 + z2 - sgn * math.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2))
    e_isco = math.sqrt(1.0 - 2.0 / (3.0 * r_isco))
    l_isco = (2.0 / (3.0 * math.sqrt(3.0))) * (1.0 + 2.0 * math.sqrt(3.0 * r_isco - 2.0))
    return r_isco, l_isco, e_isco


def husko2025_dadt(a: float, f_edd: float, eps_jet: float, eps_wind_frac: float = 0.0) -> float:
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


def load_hydro_rows() -> list[dict]:
    hpath = os.path.join(HERE, "hydro_grid_summary.csv")
    with open(hpath) as f:
        return [r for r in csv.DictReader(f) if float(r["L_j"]) > 0.0]


def compute_bracketed_thresholds(rows: list[dict]) -> dict:
    """Strictly report 50%-suppression thresholds ONLY where adjacent simulations
    bracket f_in = 0.50; otherwise report the direct simulated limits.
    """
    groups: dict[tuple, list[dict]] = {}
    for r in rows:
        key = (float(r["v_j"]), float(r["theta_j_deg"]), float(r["hr"]), r["chi_cool"])
        groups.setdefault(key, []).append(r)

    out = {}
    for metric in ["f_in_same_r0", "f_in_supp_r0", "f_in_same_3r0"]:
        entries = []
        for (vj, th, hr, chi), grp in sorted(groups.items()):
            grp = sorted(grp, key=lambda x: float(x["Pi_j"]))
            pis = [float(x["Pi_j"]) for x in grp]
            fs = [float(x[metric]) for x in grp]
            rhos = [float(x["rho_j_over_polar"]) for x in grp]
            v_ratio = float(grp[0]["v_j_over_v_in"])
            bracket = None
            for k in range(len(grp) - 1):
                if fs[k] >= 0.50 > fs[k + 1]:
                    # Log-linear interpolation in ln(Pi_j)
                    frac = (0.50 - fs[k]) / (fs[k + 1] - fs[k])
                    ln_pi50 = math.log(pis[k]) + frac * (math.log(pis[k + 1]) - math.log(pis[k]))
                    pi50 = math.exp(ln_pi50)
                    bracket = {
                        "Pi_lo": pis[k], "Pi_hi": pis[k + 1],
                        "f_lo": fs[k], "f_hi": fs[k + 1],
                        "rho_lo": rhos[k], "rho_hi": rhos[k + 1],
                        "Pi_50_interp": round(pi50, 2),
                        "Lambda_E_50_interp": round(2.0 * pi50 * v_ratio, 0),
                    }
                    break
            entry = {
                "v_j": vj, "v_j_over_v_in": v_ratio, "theta_j_deg": th, "hr": hr, "chi_cool": chi,
                "n_runs": len(grp),
                "Pi_min": pis[0], "Pi_max": pis[-1],
                "f_at_Pi_min": fs[0], "f_at_Pi_max": fs[-1],
                "min_f_observed": min(fs),
                "rho_at_Pi_max": rhos[-1],
                "bracketed_50pct": bracket is not None,
                "already_below_50_at_Pi_min": bool(fs[0] < 0.50),
                "bracket": bracket,
            }
            entries.append(entry)
        out[metric] = entries
    return out


def fit_hydro_descriptive(rows: list[dict]) -> dict:
    """In-sample descriptive scaling check strictly on light jets (rho_j/rho_polar < 1.0)
    comparing Pi_j-only vs (Pi_j, v_j/v_in), plus diagnostic legacy 10-run same-angle refit.
    Explicitly NOT used for out-of-range threshold extrapolation.
    """
    light = [r for r in rows if float(r["rho_j_over_polar"]) < 1.0]

    def run_ols(subset: list[dict], metric: str, include_vj: bool) -> dict:
        X, y = [], []
        for r in subset:
            Pi = float(r["Pi_j"])
            vr = float(r["v_j_over_v_in"])
            sth = math.sin(math.radians(float(r["theta_j_deg"])))
            hr = float(r["hr"])
            chi = 1e9 if r["chi_cool"] in ("inf", "1e9") else float(r["chi_cool"])
            cf = math.log10(1.0 + 1.0 / chi) if chi < 1e5 else 0.0
            fval = min(max(float(r[metric]), 1e-4), 1.0 - 1e-4)
            row_x = [1.0, math.log(Pi), math.log(sth), math.log(hr), cf]
            if include_vj:
                row_x.append(math.log(vr / 50.0))
            X.append(row_x)
            y.append(math.log((1.0 - fval) / fval))
        X = np.array(X)
        y = np.array(y)
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        f_pred = 1.0 / (1.0 + np.exp(X @ coef))
        f_true = 1.0 / (1.0 + np.exp(y))
        rms = float(np.sqrt(np.mean((f_pred - f_true) ** 2)))
        loo_errs = []
        for k in range(len(y)):
            mask = np.arange(len(y)) != k
            ck, *_ = np.linalg.lstsq(X[mask], y[mask], rcond=None)
            fp_k = 1.0 / (1.0 + math.exp(float(X[k] @ ck)))
            loo_errs.append((fp_k - float(f_true[k])) ** 2)
        names = ["c0", "a_Pi", "b_sinth", "c_hr", "d_cool"] + (["e_vj"] if include_vj else [])
        res = {n: round(float(c), 4) for n, c in zip(names, coef)}
        res["n_runs"] = len(subset)
        res["dof"] = int(len(y) - X.shape[1])
        res["rms_f_in"] = round(rms, 4)
        res["loo_rms_f_in"] = round(float(np.sqrt(np.mean(loo_errs))), 4)
        return res

    # Legacy 10-run subset (for reviewer Point 2 & 3 diagnostic verification)
    orig10_ids = {
        "L10_t15_hr25", "L50_t15_hr25", "L300_t15_hr25", "L50_t30_hr25", "L300_t30_hr25",
        "L800_t45_hr25", "L300_t30_hr15", "L300_t30_hr40", "L300_t30_cool05", "L300_t30_cool01",
    }
    orig10 = [r for r in rows if r["run_id"] in orig10_ids]
    leg_same = run_ols(orig10, "f_in_same_r0", include_vj=False)
    for th in [15.0, 30.0, 45.0]:
        rhs = -leg_same["c0"] - leg_same["b_sinth"] * math.log(math.sin(math.radians(th))) - leg_same["c_hr"] * math.log(0.25)
        leg_same[f"Pi_crit_extrap_t{int(th)}"] = round(math.exp(rhs / leg_same["a_Pi"]), 2)

    return {
        "light_jets_Pi_only_same_r0": run_ols(light, "f_in_same_r0", include_vj=False),
        "light_jets_Pi_and_vj_same_r0": run_ols(light, "f_in_same_r0", include_vj=True),
        "light_jets_Pi_and_vj_same_3r0": run_ols(light, "f_in_same_3r0", include_vj=True),
        "legacy_10run_same_r0_diagnostic_only": leg_same,
    }


def build_direct_hydro_interpolator(rows: list[dict], v_j: float, theta_j_deg: float, hr: float = 0.25,
                                    chi_cool_str: str = "inf", metric: str = "f_in_same_r0"):
    """Return a piecewise log-linear interpolator f_in(Pi_j) built directly from simulated
    runs at (v_j, theta_j_deg, hr, chi_cool_str). Clamps to [f_at_Pi_max] for Pi_j > Pi_max
    (zero out-of-range extrapolation) and smoothly approaches 1.0 as Pi_j -> 0.
    """
    pts = [
        (float(r["Pi_j"]), float(r[metric]))
        for r in rows
        if abs(float(r["v_j"]) - v_j) < 0.1
        and abs(float(r["theta_j_deg"]) - theta_j_deg) < 0.1
        and abs(float(r["hr"]) - hr) < 0.01
        and r["chi_cool"] == chi_cool_str
    ]
    pts.sort(key=lambda x: x[0])
    pis = np.array([p[0] for p in pts])
    fs = np.array([p[1] for p in pts])
    # Anchor Pi=0 -> f=1.0 via a very small Pi_anchor = 0.05 * min(Pi)
    pi_lo = pis[0]
    f_lo = fs[0]

    # Check if bracketed 50% crossing exists
    pi_50 = None
    for k in range(len(pts) - 1):
        if fs[k] >= 0.50 > fs[k + 1]:
            frac = (0.50 - fs[k]) / (fs[k + 1] - fs[k])
            pi_50 = math.exp(math.log(pis[k]) + frac * (math.log(pis[k + 1]) - math.log(pis[k])))
            break

    def eval_f(Pi_j: float) -> float:
        if Pi_j <= 0.0:
            return 1.0
        if Pi_j <= pi_lo:
            # Smooth linear interpolation in Pi_j between (0, 1.0) and (pi_lo, f_lo)
            return float(1.0 - (1.0 - f_lo) * (Pi_j / pi_lo))
        if Pi_j >= pis[-1]:
            # Conservative clamp to highest directly simulated run (no extrapolation!)
            return float(fs[-1])
        return float(np.interp(math.log(Pi_j), np.log(pis), fs))

    return eval_f, pi_50, float(pis[-1]), float(fs[-1])


def evolve_bh_growth_direct(
    eval_f_in,
    Pi_50: float | None,
    M0_msun: float = 1e4,
    a0: float = 0.9,
    f_edd_supply: float = 10.0,
    z_start: float = 15.0,
    z_end: float = 6.0,
    v_j_over_c: float = 0.1,
    v_in_over_c: float = 0.003,
    t_fb_over_t_ep: float = 3.0,
    f_sup_choked: float = 0.1,
    duty_mode: str = "direct_hydro",  # "direct_hydro" or "episodic_fallback"
    jet_on: bool = True,
    kappa_bz: float = 0.05,
    phi_override: float | None = None,
    dt_myr: float = 0.05,
    phi_uses_feff: bool = False,
    M_cap_msun: float = math.inf,
) -> dict:
    """RK4 integration of (ln M, a) from z_start to z_end using directly simulated
    same-solid-angle inflow survival f_in(Pi_j) (clamped at simulated limits).
    In 'direct_hydro' mode, f_duty = f_in(Pi_j).
    In 'episodic_fallback' mode, fallback throttling (t_fb/t_ep, f_sup_choked) is
    applied ONLY when directly simulated f_in(Pi_j) < 0.50 (with ratio = Pi_j / Pi_50).
    """
    t0 = cosmic_time_myr(z_start)
    t1 = cosmic_time_myr(z_end)
    n_steps = max(int(math.ceil((t1 - t0) / dt_myr)), 1)
    dt = (t1 - t0) / n_steps

    def duty_from_eps(eps_j: float) -> tuple[float, float]:
        Pi_j = eps_j / max(v_j_over_c * v_in_over_c, 1e-12)
        f_act = eval_f_in(Pi_j)
        if duty_mode == "episodic_fallback" and Pi_50 is not None and f_act < 0.50:
            ratio = max(Pi_j / Pi_50, 1.0)
            f_duty = f_sup_choked + (1.0 - f_sup_choked) * f_act / (1.0 + t_fb_over_t_ep * (1.0 - f_act) * math.sqrt(ratio))
        else:
            f_duty = f_act
        return f_duty, Pi_j

    def rates(lnM: float, a_val: float):
        if math.exp(lnM) >= M_cap_msun:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        if not jet_on:
            eps_j, f_duty, f_eff, f_husko, Pi_j = 0.0, 1.0, f_edd_supply, f_edd_supply, 0.0
            eps_loss = 0.10 if f_edd_supply <= 1.0 else min(0.10 / math.sqrt(f_edd_supply), 0.10)
        else:
            if phi_uses_feff:
                f_husko = f_edd_supply
                for _ in range(16):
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
        da_dt = husko2025_dadt(a_val, f_husko, eps_j) * dlnM_acc_dt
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
    z_at_1e9 = float(redshift_from_time_myr(t0 + t_to_1e9)) if math.isfinite(t_to_1e9) else -1.0
    n_tail = max(int(0.2 * len(f_eff_hist)), 1)
    return {
        "M0_msun": M0_msun,
        "log10_M_end": round(lnM / math.log(10.0), 3),
        "growth_100myr": gf_100 if gf_100 < 1e12 else -1.0,
        "t_to_1e9_myr": round(t_to_1e9, 2) if math.isfinite(t_to_1e9) else -1.0,
        "z_at_1e9": round(z_at_1e9, 2),
        "Pi_50_used": round(Pi_50, 2) if Pi_50 is not None else None,
        "Pi_j_init": round(Pi_hist[0], 2),
        "Pi_j_end": round(Pi_hist[-1], 2),
        "a0": a0, "a_end": round(a, 4), "dt_myr": dt, "t_span_myr": t1 - t0,
        "f_edd_supply": f_edd_supply,
        "f_eff_mean": round(float(np.mean(f_eff_hist)), 4),
        "f_eff_eq": round(float(np.mean(f_eff_hist[-n_tail:])), 4),
        "f_duty_eq": round(float(np.mean(fduty_hist[-n_tail:])), 4),
        "eps_jet_end": round(float(eps_hist[-1]), 4),
        "t_myr": t_hist, "M_hist": M_hist, "a_hist": a_hist,
    }


def calibrate_against_hydro(rows: list[dict]) -> dict:
    orig10_ids = {
        "L10_t15_hr25", "L50_t15_hr25", "L300_t15_hr25", "L50_t30_hr25", "L300_t30_hr25",
        "L800_t45_hr25", "L300_t30_hr15", "L300_t30_hr40", "L300_t30_cool05", "L300_t30_cool01",
    }
    sub = [r for r in rows if r["run_id"] in orig10_ids]
    c_best, eta_best = 0.70, 0.80
    comp, tb_errs, f_errs = [], [], []
    for r in sub:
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
        f_same = float(r["f_in_same_r0"])
        f_errs.append((s["f_in_geom"] - f_same) ** 2)
        comp.append({
            "run_id": r["run_id"], "Pi_j": round(s["Pi_j"], 3),
            "f_in_same_hydro": round(f_same, 3), "f_in_ode": round(s["f_in_geom"], 3),
            "t_break_hydro": tb_hyd, "t_break_ode": round(s["t_break"], 3) if np.isfinite(s["t_break"]) else -1.0,
            "theta_c_hydro_deg": float(r["theta_c_tr_max_deg"]), "theta_c_ode_deg": round(s["theta_c_max_deg"], 1),
        })
    return {
        "c_col": c_best, "eta_inj": eta_best,
        "f_in_same_rms_residual": round(float(np.sqrt(np.mean(f_errs))), 4),
        "t_break_median_rel_err": round(float(np.median(tb_errs)), 3),
        "comparison": comp,
    }


def main():
    t0 = time.time()
    # 1. Pure Bromberg+2011 3-ODE check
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
    print(f"Bromberg+2011 pure limit: z_h~t^{slope_zh:.4f}, r_c~t^{slope_rc:.4f}, P_c~t^{slope_Pc:.4f}")

    tol_conv = []
    for rtol in [1e-5, 1e-7, 1e-9]:
        s = integrate_cocoon_ode(L_j=10.0, theta_j_deg=15.0, hr=0.25, chi_cool=0.5, rtol=rtol, atol=rtol * 1e-2)
        tol_conv.append({"rtol": rtol, "t_break": float(s["t_break"]), "f_in_geom": float(s["f_in_geom"])})

    # 2. Load 51-run hydro summary -> strict brackets, descriptive light-jet scaling, 3-ODE check
    hrows = load_hydro_rows()
    brackets = compute_bracketed_thresholds(hrows)
    desc_fit = fit_hydro_descriptive(hrows)
    cal = calibrate_against_hydro(hrows)

    # 3-ODE semi-analytic phase grid (reproduces ode_phase_grid.csv)
    phase_rows = []
    for hr in [0.15, 0.25, 0.40]:
        for th_j in [8.0, 15.0, 30.0]:
            for chi in [0.1, 0.5, 2.0, 1e9]:
                for L_j in [0.5, 2.0, 5.0, 15.0, 50.0, 200.0]:
                    s = integrate_cocoon_ode(
                        L_j=L_j, theta_j_deg=th_j, v_j=10.0, hr=hr, beta=1.5,
                        delta_p=0.1, chi_cool=chi, v_in_frac=0.5, r_out=30.0, t_max=15.0,
                        c_col=cal["c_col"], eta_inj=cal["eta_inj"],
                    )
                    phase_rows.append({
                        "hr": hr, "theta_j_deg": th_j, "chi_cool": chi if chi < 1e5 else "inf",
                        "L_j": L_j, "Pi_j": round(s["Pi_j"], 3), "broken_out": s["broken_out"],
                        "t_break": round(s["t_break"], 3) if np.isfinite(s["t_break"]) else -1,
                        "theta_c_max_deg": round(s["theta_c_max_deg"], 1),
                        "Pc_over_Pram3": round(s["Pc_over_Pram3"], 3),
                        "f_in_geom": round(s["f_in_geom"], 3),
                    })
    with open(os.path.join(HERE, "ode_phase_grid.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(phase_rows[0].keys()))
        w.writeheader()
        w.writerows(phase_rows)

    print("\n=== STRICT BRACKETED 50% THRESHOLDS & SIMULATED LIMITS (same-angle r0) ===")
    for e in brackets["f_in_same_r0"]:
        if e["bracketed_50pct"]:
            b = e["bracket"]
            print(f"  v={e['v_j']:5.1f} th={e['theta_j_deg']:4.1f} hr={e['hr']:.2f} chi={e['chi_cool']:>3s}: "
                  f"BRACKET Pi in [{b['Pi_lo']:.2f}, {b['Pi_hi']:.2f}] -> Pi_50={b['Pi_50_interp']:.2f} (f: {b['f_lo']:.3f}->{b['f_hi']:.3f})")
        else:
            print(f"  v={e['v_j']:5.1f} th={e['theta_j_deg']:4.1f} hr={e['hr']:.2f} chi={e['chi_cool']:>3s}: "
                  f"LIMIT (no 50% crossing up to Pi={e['Pi_max']:.1f}, rho/p={e['rho_at_Pi_max']:.2f}): f_in={e['f_at_Pi_max']:.4f}")

    print("\n=== IN-SAMPLE LIGHT-JET DESCRIPTIVE SCALING (rho_j/rho_p < 1) ===")
    print("  Pi_j only:     ", desc_fit["light_jets_Pi_only_same_r0"])
    print("  Pi_j + v_j/vin:", desc_fit["light_jets_Pi_and_vj_same_r0"])
    print("  Legacy 10-run same-angle diagnostic:", desc_fit["legacy_10run_same_r0_diagnostic_only"])

    # 3. Diagnostic check of Reviewer Point 3's exact legacy same-angle refit numbers
    leg = desc_fit["legacy_10run_same_r0_diagnostic_only"]
    legacy_growth_check = {}
    for th in [15.0, 30.0, 45.0]:
        pi_c = leg[f"Pi_crit_extrap_t{int(th)}"]
        a_pi = leg["a_Pi"]
        def make_leg_fn(pc, ap):
            return lambda pij: 1.0 / (1.0 + max(pij / pc, 1e-12) ** ap) if pij > 0 else 1.0
        ev = evolve_bh_growth_direct(
            make_leg_fn(pi_c, a_pi), pi_c,
            M0_msun=1e4, a0=0.9, f_edd_supply=10.0,
            v_j_over_c=0.1, v_in_over_c=0.003, duty_mode="episodic_fallback",
        )
        legacy_growth_check[f"t{int(th)}"] = {"Pi_crit_extrap": pi_c, "f_eff_eq": ev["f_eff_eq"], "t_to_1e9_myr": ev["t_to_1e9_myr"]}
    print("\n=== LEGACY 10-RUN SAME-ANGLE REFIT GROWTH CHECK (Reviewer Point 3) ===")
    print(" ", legacy_growth_check)

    # 4. Recomputed illustrative BH growth using DIRECT simulated same-angle curves (no extrapolation!)
    t_z15, t_z6 = cosmic_time_myr(15), cosmic_time_myr(6)
    dummy_fn = lambda pij: 1.0
    g_edd = evolve_bh_growth_direct(dummy_fn, None, M0_msun=1e4, a0=0.0, f_edd_supply=1.0, jet_on=False, dt_myr=0.5)
    g_edd_exact = math.exp(0.9 * g_edd["t_span_myr"] / T_SAL_MYR)
    edd_err = abs(math.exp(g_edd["log10_M_end"] * math.log(10.0)) / 1e4 - g_edd_exact) / g_edd_exact

    # Build direct interpolators
    interp = {}
    for vj in [25.0, 50.0, 100.0]:
        for th in [15.0, 30.0, 45.0]:
            if vj == 100.0 and th == 45.0:
                continue
            interp[(vj, th, "r0")] = build_direct_hydro_interpolator(hrows, vj, th, 0.25, "inf", "f_in_same_r0")
            interp[(vj, th, "3r0")] = build_direct_hydro_interpolator(hrows, vj, th, 0.25, "inf", "f_in_same_3r0")

    special_specs = [
        # No-jet references
        ("Edd_nojet",                 None,          dict(M0_msun=1e4, a0=0.7, f_edd_supply=1.0, jet_on=False)),
        ("SE3_nojet",                 None,          dict(M0_msun=1e4, a0=0.7, f_edd_supply=3.0, jet_on=False)),
        # Regime A: v_j=25 (v_j/v_in=50) at original (0.10, 0.003) -> Pi_eq=75.5 (direct hydro; never crosses 50% at r0!)
        ("v25_origVel_t15_r0",        (25.0, 15.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        ("v25_origVel_t30_r0",        (25.0, 30.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        ("v25_origVel_t45_r0",        (25.0, 45.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        # Velocity-matched v_j=25 (v_j/v_in=50 -> 0.15, 0.003, Pi_eq=50.3)
        ("v25_matched_t15_r0",        (25.0, 15.0, "r0"), dict(v_j_over_c=0.15, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        ("v25_matched_t30_r0",        (25.0, 30.0, "r0"), dict(v_j_over_c=0.15, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        ("v25_matched_t45_r0",        (25.0, 45.0, "r0"), dict(v_j_over_c=0.15, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        # Radius sensitivity: v_j=25 at 3r0 (0.10, 0.003) -> 30° & 45° bracket 50% at 3r0!
        ("v25_origVel_t30_3r0_fb",    (25.0, 30.0, "3r0"), dict(v_j_over_c=0.10, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        ("v25_origVel_t45_3r0_fb",    (25.0, 45.0, "3r0"), dict(v_j_over_c=0.10, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        # Regime B1: Light jet v_j=50 (v_j/v_in=100), fast jet / deep nucleus (0.30, 0.003) -> Pi_eq=25.2 (below thresholds)
        ("v50_deep_t15_r0",           (50.0, 15.0, "r0"), dict(v_j_over_c=0.30, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        ("v50_deep_t30_r0",           (50.0, 30.0, "r0"), dict(v_j_over_c=0.30, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        ("v50_deep_t45_r0",           (50.0, 45.0, "r0"), dict(v_j_over_c=0.30, v_in_over_c=0.003, duty_mode="episodic_fallback")),
        # Regime B2: Light jet v_j=50 (v_j/v_in=100), lower v_in (0.10, 0.001) -> Pi_eq=226.5 (30° & 45° genuinely choked!)
        ("v50_lowvin_t15_r0_direct",  (50.0, 15.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.001, duty_mode="direct_hydro")),
        ("v50_lowvin_t30_r0_direct",  (50.0, 30.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.001, duty_mode="direct_hydro")),
        ("v50_lowvin_t45_r0_direct",  (50.0, 45.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.001, duty_mode="direct_hydro")),
        ("v50_lowvin_t30_r0_fb",      (50.0, 30.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.001, duty_mode="episodic_fallback")),
        ("v50_lowvin_t45_r0_fb",      (50.0, 45.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.001, duty_mode="episodic_fallback")),
        # Continuous f_eff throttling sensitivity & SANE in choked v50_lowvin regime
        ("v50_lowvin_t30_r0_feff_fb", (50.0, 30.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.001, duty_mode="episodic_fallback", phi_uses_feff=True)),
        ("v50_lowvin_SANE_phi10_fb",  (50.0, 30.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.001, duty_mode="episodic_fallback", phi_override=10.0)),
        ("v50_lowvin_SANE_k005_fb",   (50.0, 30.0, "r0"), dict(v_j_over_c=0.10, v_in_over_c=0.001, duty_mode="episodic_fallback", kappa_bz=0.005)),
        ("v50_lowvin_t30_PopIII_fb",  (50.0, 30.0, "r0"), dict(M0_msun=1e2, v_j_over_c=0.10, v_in_over_c=0.001, duty_mode="episodic_fallback")),
        ("v50_lowvin_t30_fsup30_fb",  (50.0, 30.0, "r0"), dict(f_edd_supply=30.0, v_j_over_c=0.10, v_in_over_c=0.001, duty_mode="episodic_fallback")),
        # Regime C: Very light jet v_j=100 (v_j/v_in=200) at (0.20, 0.001) -> Pi_eq=113.2 (even 15° choked!)
        ("v100_lowvin_t15_r0_direct", (100.0, 15.0, "r0"), dict(v_j_over_c=0.20, v_in_over_c=0.001, duty_mode="direct_hydro")),
        ("v100_lowvin_t15_r0_fb",     (100.0, 15.0, "r0"), dict(v_j_over_c=0.20, v_in_over_c=0.001, duty_mode="episodic_fallback")),
        ("v100_lowvin_t30_r0_fb",     (100.0, 30.0, "r0"), dict(v_j_over_c=0.20, v_in_over_c=0.001, duty_mode="episodic_fallback")),
    ]

    print("\n=== RECOMPUTED ILLUSTRATIVE BH GROWTH (DIRECT SAME-ANGLE HYDRO INTERPOLATION) ===")
    special = {}
    for label, ikey, kw in special_specs:
        fn, pi50 = (dummy_fn, None) if ikey is None else (interp[ikey][0], interp[ikey][1])
        ev = evolve_bh_growth_direct(fn, pi50, dt_myr=0.05, **kw)
        ev_cap = evolve_bh_growth_direct(fn, pi50, dt_myr=0.05, M_cap_msun=1e10, **kw)
        entry = {k: v for k, v in ev.items() if k not in ("t_myr", "M_hist", "a_hist")}
        entry["t_hist_ds"] = [round(x, 2) for x in ev_cap["t_myr"][::400]]
        entry["M_hist_cap1e10_ds"] = [round(x, 2) for x in ev_cap["M_hist"][::400]]
        entry["a_hist_ds"] = [round(x, 4) for x in ev["a_hist"][::400]]
        special[label] = entry
        p50s = f"{pi50:5.1f}" if pi50 is not None else " none"
        print(f"  {label:27s}: Pi_eq={ev['Pi_j_end']:6.1f} (Pi50={p50s}) a={ev['a_end']:.4f} f_eff={ev['f_eff_eq']:5.2f} t_1e9={ev['t_to_1e9_myr']:6.1f} (z={ev['z_at_1e9']:4.1f})")

    # Compact growth_grid.csv covering direct-hydro & episodic-fallback across velocity regimes
    grid_rows = []
    for M0 in [1e2, 1e4]:
        for f_sup in [3.0, 10.0, 30.0]:
            for reg_name, vj, vj_c, vin_c in [
                ("v25_matched", 25.0, 0.15, 0.003),
                ("v50_deep",    50.0, 0.30, 0.003),
                ("v50_lowvin",  50.0, 0.10, 0.001),
            ]:
                for th in [15.0, 30.0, 45.0]:
                    fn, pi50, _, _ = interp[(vj, th, "r0")]
                    for mode in ["direct_hydro", "episodic_fallback"]:
                        ev = evolve_bh_growth_direct(
                            fn, pi50, M0_msun=M0, a0=0.9, f_edd_supply=f_sup,
                            v_j_over_c=vj_c, v_in_over_c=vin_c, duty_mode=mode, dt_myr=0.05,
                        )
                        grid_rows.append({
                            "regime": reg_name, "v_j_hydro": vj, "v_j_over_c": vj_c, "v_in_over_c": vin_c,
                            "duty_mode": mode, "M0_msun": M0, "f_edd_supply": f_sup, "theta_j_deg": th,
                            "Pi_50_bracketed": round(pi50, 2) if pi50 is not None else -1.0,
                            "Pi_j_end": ev["Pi_j_end"], "a_end": ev["a_end"],
                            "f_duty_eq": ev["f_duty_eq"], "f_eff_eq": ev["f_eff_eq"],
                            "t_to_1e9_myr": ev["t_to_1e9_myr"], "z_at_1e9": ev["z_at_1e9"],
                            "reaches_1e9_by_z6": bool(ev["t_to_1e9_myr"] > 0),
                        })
    with open(os.path.join(HERE, "growth_grid.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(grid_rows[0].keys()))
        w.writeheader()
        w.writerows(grid_rows)

    out = {
        "runtime_sec": round(time.time() - t0, 2),
        "bromberg2011_scaling": {"slope_zh": round(slope_zh, 4), "slope_rc": round(slope_rc, 4), "slope_Pc": round(slope_Pc, 4)},
        "ode_rtol_convergence": tol_conv,
        "hydro_calibration": cal,
        "bracketed_thresholds_and_limits": brackets,
        "hydro_descriptive_scaling_light_jets": desc_fit,
        "legacy_10run_same_angle_growth_check": legacy_growth_check,
        "cosmology": {"t_z15_myr": round(t_z15, 2), "t_z6_myr": round(t_z6, 2), "dt_span_myr": round(t_z6 - t_z15, 2), "T_Sal_myr": round(T_SAL_MYR, 3)},
        "benchmarks": {"zero_jet_edd_rk4_rel_err": edd_err},
        "special_growth_cases": special,
    }
    with open(os.path.join(HERE, "ode_and_growth_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['runtime_sec']:.2f} s.")


if __name__ == "__main__":
    main()
