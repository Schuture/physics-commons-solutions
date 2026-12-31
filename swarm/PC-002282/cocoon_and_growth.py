"""PC-002282 (Round-2 Revised):
  1. Pure Bromberg+2011 3-ODE cocoon benchmark & 3-ODE comparison against the
     revised 2.5D rotating-disk hydro suite.
  2. Strict multi-window (t in [2,6], [6,12], [12,20], [6,20], and [20,30]/[30,40]
     for t_end=40 runs) bracketed 50%-suppression analysis and simulated limits
     using same-solid-angle inflow survival f_in(r_0, theta > theta_j).
  3. Disk-structure equilibrium audit and late-time non-stationarity audit across
     all t_end=40 t_ff runs.
  4. In-sample descriptive light-jet log-odds scaling (strictly descriptive, zero
     extrapolation).
  5. Instantaneous MAD/SANE thrust-ratio mapping (Husko+2025 Eqs. 3-5 & 9-12) into
     the hydro (Pi_j, v_j/v_in) plane -- WITHOUT extrapolating short-window hydro
     survival fractions into 660 Myr cosmological BH mass growth rates.
"""
from __future__ import annotations

import csv
import json
import math
import os
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))


def rho_ambient_rot(r: float, theta: float, beta: float, hr: float, delta_p: float, v_in_frac: float = 0.25) -> float:
    f_infall = 1.0 - 0.5 * v_in_frac * v_in_frac
    n_exp = f_infall / (hr * hr) - (beta + 1.0)
    sth = max(math.sin(theta), 0.0)
    return (r ** (-beta)) * (delta_p + (1.0 - delta_p) * (sth ** n_exp))


def integrate_cocoon_ode(
    L_j: float,
    theta_j_deg: float,
    v_j: float = 12.5,
    hr: float = 0.25,
    beta: float = 1.5,
    delta_p: float = 0.1,
    chi_cool: float = 1e9,
    v_in_frac: float = 0.25,
    gam_c: float = 5.0 / 3.0,
    r_in: float = 1.0,
    r_out: float = 25.0,
    t_max: float = 20.0,
    gravity_on: bool = True,
    uniform_static: bool = False,
    pure_b11_limit: bool = False,
    c_col: float = 0.70,
    eta_inj: float = 0.80,
    n_out: int = 200,
    rtol: float = 1e-7,
    atol: float = 1e-9,
) -> dict:
    th0 = math.radians(theta_j_deg)
    L1 = 0.5 * L_j
    F1 = L_j / v_j
    t_ff0 = r_in ** 1.5
    f_infall = 1.0 - 0.5 * v_in_frac * v_in_frac
    n_exp = f_infall / (hr * hr) - (beta + 1.0)

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        z_h = max(y[0], 1e-4 if pure_b11_limit else r_in)
        r_c = max(y[1], (1e-4 * math.sin(th0)) if pure_b11_limit else (r_in * math.sin(th0)))
        E_c = max(y[2], 1e-18)

        if uniform_static:
            rho_h = rho_lat = rho_bar = 1.0
            P_ram_eq = g_h = 0.0
        else:
            rho_h = rho_ambient_rot(z_h, 0.0, beta, hr, delta_p, v_in_frac)
            th_eff = math.atan2(r_c, 0.5 * z_h)
            r_lat = max(r_c, r_in)
            rho_lat = rho_ambient_rot(r_lat, th_eff, beta, hr, delta_p, v_in_frac)
            rho_bar = math.sqrt(rho_h * rho_lat)
            r_fac = r_lat ** (-beta)
            rho_cor = r_fac * delta_p
            rho_d = r_fac * (1.0 - delta_p) * (max(math.sin(th_eff), 0.0) ** n_exp)
            P_amb_lat = (1.0 / r_lat) * (rho_cor * f_infall / (beta + 1.0) + rho_d * hr * hr)
            v_in = v_in_frac / math.sqrt(r_lat)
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

    th_grid = np.linspace(0.0, 0.5 * math.pi, 1000)
    w_ang = np.sin(th_grid) * (delta_p + (1.0 - delta_p) * (np.sin(th_grid) ** n_exp))
    mask_gt_thj = th_grid > th0
    mask_open = th_grid > math.radians(min(max(th_c_max_deg, theta_j_deg), 90.0))
    f_in_geom_same = float(np.trapezoid(w_ang[mask_open], th_grid[mask_open]) / max(np.trapezoid(w_ang[mask_gt_thj], th_grid[mask_gt_thj]), 1e-30))
    w_tot = float(np.trapezoid(w_ang, th_grid))
    Pdot_in0 = 4.0 * math.pi * (r_in ** 2) * w_tot * (v_in_frac ** 2)
    Pi_j = F1 / max(Pdot_in0, 1e-30)

    return {
        "L_j": L_j, "theta_j_deg": theta_j_deg, "hr": hr, "chi_cool": chi_cool,
        "Pi_j": float(Pi_j), "t_break": t_break, "broken_out": bool(np.isfinite(t_break)),
        "theta_c_max_deg": th_c_max_deg, "f_in_geom_same": f_in_geom_same,
        "t": sol.t, "z_h": zh, "r_c": rc, "E_c": Ec,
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


def husko2025_dadt(a: float, f_edd: float, eps_jet: float) -> float:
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
    s_em = -sgn * eps_jet * (1.0 / (k * Om_H) - 2.0 * a_abs)
    return float(s_hd + s_em)


def husko2025_eq_spin(f_edd: float, kappa: float = 0.05, phi_override: float | None = None) -> tuple[float, float]:
    """Solve da/d(ln M) = 0 for equilibrium BH spin a_eq and jet efficiency eps_j(a_eq, f_edd)."""
    def f(a):
        return husko2025_dadt(a, f_edd, husko2025_jet_efficiency(a, f_edd, kappa=kappa, phi_override=phi_override))
    if f(0.997) > 0:
        a_eq = 0.998
    else:
        a_eq = brentq(f, 0.001, 0.997)
    return float(a_eq), husko2025_jet_efficiency(a_eq, f_edd, kappa=kappa, phi_override=phi_override)


def load_hydro_rows() -> list[dict]:
    with open(os.path.join(HERE, "hydro_grid_summary.csv")) as f:
        return [r for r in csv.DictReader(f) if float(r["L_j"]) > 0.0]


def compute_multiwindow_brackets(rows: list[dict]) -> dict:
    groups: dict[tuple, list[dict]] = {}
    for r in rows:
        key = (float(r["v_j_over_v_in"]), float(r["theta_j_deg"]), float(r["hr"]), r["chi_cool"])
        groups.setdefault(key, []).append(r)

    metrics = ["f_same_r0_2_6", "f_same_r0_6_12", "f_same_r0_12_20", "f_same_r0_6_20", "f_same_3r0_12_20"]
    out = {}
    for metric in metrics:
        entries = []
        for (vr, th, hr, chi), grp in sorted(groups.items()):
            grp = sorted(grp, key=lambda x: float(x["Pi_j"]))
            pis = [float(x["Pi_j"]) for x in grp]
            fs = [float(x[metric]) for x in grp]
            rhos = [float(x["rho_j_over_polar"]) for x in grp]
            bracket = None
            for k in range(len(grp) - 1):
                if fs[k] >= 0.50 > fs[k + 1]:
                    frac = (0.50 - fs[k]) / (fs[k + 1] - fs[k])
                    pi50 = math.exp(math.log(pis[k]) + frac * (math.log(pis[k + 1]) - math.log(pis[k])))
                    bracket = {
                        "Pi_lo": pis[k], "Pi_hi": pis[k + 1],
                        "f_lo": fs[k], "f_hi": fs[k + 1],
                        "rho_lo": rhos[k], "rho_hi": rhos[k + 1],
                        "Pi_50_interp": round(pi50, 2),
                        "Lambda_E_50_interp": round(2.0 * pi50 * vr, 0),
                    }
                    break
            entries.append({
                "v_j_over_v_in": vr, "theta_j_deg": th, "hr": hr, "chi_cool": chi,
                "n_runs": len(grp),
                "Pi_min": pis[0], "Pi_max": pis[-1],
                "f_at_Pi_min": fs[0], "f_at_Pi_max": fs[-1],
                "min_f_observed": min(fs), "max_f_observed": max(fs),
                "rho_at_Pi_max": rhos[-1],
                "bracketed_50pct": bracket is not None,
                "already_below_50_at_Pi_min": bool(fs[0] < 0.50),
                "bracket": bracket,
            })
        out[metric] = entries
    return out


def audit_long_time_stationarity(rows: list[dict]) -> list[dict]:
    """Audit all t_end = 40 t_ff runs across [2,6], [6,12], [12,20], [20,30], [30,40]."""
    out = []
    for r in rows:
        if float(r["t_end"]) < 39.0:
            continue
        w26 = float(r["f_same_r0_2_6"])
        w612 = float(r["f_same_r0_6_12"])
        w1220 = float(r["f_same_r0_12_20"])
        w2030 = float(r["f_same_r0_20_30"])
        w3040 = float(r["f_same_r0_30_40"])
        late_wins = [w612, w1220, w2030, w3040]
        spread = max(late_wins) - min(late_wins)
        if min(late_wins) >= 0.50:
            regime = "stays_above_0.50_all_windows"
        elif max(late_wins) < 0.50:
            regime = "stays_below_0.50_all_windows"
        else:
            regime = "crosses_0.50_across_windows"
        out.append({
            "run_id": r["run_id"],
            "v_j_over_v_in": float(r["v_j_over_v_in"]),
            "theta_j_deg": float(r["theta_j_deg"]),
            "hr": float(r["hr"]),
            "chi_cool": r["chi_cool"],
            "Pi_j": float(r["Pi_j"]),
            "rho_j_over_polar": float(r["rho_j_over_polar"]),
            "f_2_6": w26, "f_6_12": w612, "f_12_20": w1220,
            "f_20_30": w2030, "f_30_40": w3040,
            "f_20_40": float(r["f_same_r0_20_40"]),
            "std_20_40": float(r["std_same_r0_20_40"]),
            "late_window_spread": round(spread, 4),
            "late_regime": regime,
        })
    return out


def fit_hydro_descriptive(rows: list[dict]) -> dict:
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

    return {
        "light_jets_Pi_only_12_20": run_ols(light, "f_same_r0_12_20", include_vj=False),
        "light_jets_Pi_and_vj_12_20": run_ols(light, "f_same_r0_12_20", include_vj=True),
        "light_jets_Pi_only_6_20": run_ols(light, "f_same_r0_6_20", include_vj=False),
        "light_jets_Pi_and_vj_6_20": run_ols(light, "f_same_r0_6_20", include_vj=True),
    }


def compare_3ode_vs_hydro(rows: list[dict]) -> dict:
    sub = [r for r in rows if abs(float(r["v_j_over_v_in"]) - 50.0) < 0.1]
    tb_errs, f_errs = [], []
    comp = []
    for r in sub:
        chi = 1e9 if r["chi_cool"] in ("inf", "1e9") else float(r["chi_cool"])
        s = integrate_cocoon_ode(
            L_j=float(r["L_j"]), theta_j_deg=float(r["theta_j_deg"]),
            v_j=float(r["v_j"]), hr=float(r["hr"]), beta=float(r["beta"]),
            delta_p=float(r["delta_p"]), chi_cool=chi, v_in_frac=float(r["v_in_frac"]),
            r_in=float(r["r_in"]), r_out=float(r["r_out"]), t_max=20.0,
        )
        tb_h = float(r["t_break"])
        if tb_h > 0 and np.isfinite(s["t_break"]):
            tb_errs.append(abs(s["t_break"] - tb_h) / tb_h)
        f_h = float(r["f_same_r0_12_20"])
        f_errs.append((s["f_in_geom_same"] - f_h) ** 2)
        comp.append({
            "run_id": r["run_id"], "Pi_j": float(r["Pi_j"]),
            "t_break_hydro": tb_h, "t_break_ode": round(s["t_break"], 3) if np.isfinite(s["t_break"]) else -1.0,
            "f_same_12_20_hydro": f_h, "f_same_ode": round(s["f_in_geom_same"], 3),
        })
    return {
        "n_runs": len(sub),
        "t_break_median_rel_err": round(float(np.median(tb_errs)), 3) if tb_errs else -1.0,
        "f_same_rms_residual": round(float(np.sqrt(np.mean(f_errs))), 4) if f_errs else -1.0,
        "comparison": comp,
    }


def compute_highz_parameter_mapping() -> list[dict]:
    """Map instantaneous high-z super-Eddington MAD/SANE BZ jet efficiencies
    (Husko+2025 Eqs. 3-5, 9-12) into the dimensionless (Pi_j, v_j/v_in) plane
    of our 2.5D hydro grid WITHOUT extrapolating short-window survival fractions
    over 660 Myr cosmological timescales.
    """
    entries = []
    for label, f_edd, kappa, phi_ov in [
        ("MAD_f3",          3.0,  0.05,  None),
        ("MAD_f10",         10.0, 0.05,  None),
        ("MAD_f30",         30.0, 0.05,  None),
        ("SANE_phi10_f10",  10.0, 0.05,  10.0),
        ("MAD_a09_init_f10",10.0, 0.05,  None),
    ]:
        if label == "MAD_a09_init_f10":
            a_val = 0.9
            eps_j = husko2025_jet_efficiency(a_val, f_edd, kappa=kappa, phi_override=phi_ov)
        else:
            a_val, eps_j = husko2025_eq_spin(f_edd, kappa=kappa, phi_override=phi_ov)
        row = {"state": label, "f_edd": f_edd, "a_spin": round(a_val, 4), "eps_jet": round(eps_j, 5)}
        for vtag, vj_c, vin_c in [
            ("vr50_deep_0p15_0p003",   0.15, 0.003),
            ("vr100_deep_0p30_0p003",  0.30, 0.003),
            ("vr100_lowv_0p10_0p001",  0.10, 0.001),
            ("vr200_lowv_0p20_0p001",  0.20, 0.001),
        ]:
            row["Pi_" + vtag] = round(eps_j / (vj_c * vin_c), 2)
        entries.append(row)
    return entries


def main():
    t0 = time.time()
    # 1. Pure Bromberg+2011 3-ODE check
    b11 = integrate_cocoon_ode(
        L_j=2.0, theta_j_deg=15.0, v_j=50.0, uniform_static=True, pure_b11_limit=True,
        gravity_on=False, gam_c=4.0 / 3.0, t_max=10.0, r_out=100.0, n_out=400, c_col=1.0, eta_inj=1.0,
    )
    m = (b11["t"] >= 1.0) & (b11["t"] <= 9.0)
    slope_zh = float(np.polyfit(np.log(b11["t"][m]), np.log(b11["z_h"][m]), 1)[0])
    slope_rc = float(np.polyfit(np.log(b11["t"][m]), np.log(b11["r_c"][m]), 1)[0])
    Vc = (2.0 * math.pi / 3.0) * b11["r_c"][m] ** 2 * b11["z_h"][m]
    Pc = (1.0 / 3.0) * b11["E_c"][m] / Vc
    slope_Pc = float(np.polyfit(np.log(b11["t"][m]), np.log(Pc), 1)[0])
    print(f"Bromberg+2011 pure limit: z_h~t^{slope_zh:.4f}, r_c~t^{slope_rc:.4f}, P_c~t^{slope_Pc:.4f}")

    # 2. Semi-analytic 3-ODE phase grid for rotating-disk profile
    phase_rows = []
    for hr in [0.15, 0.25, 0.40]:
        for th_j in [15.0, 30.0, 45.0]:
            for chi in [0.1, 0.5, 1e9]:
                for L_j in [5.0, 25.0, 100.0, 400.0]:
                    s = integrate_cocoon_ode(
                        L_j=L_j, theta_j_deg=th_j, v_j=12.5, hr=hr, beta=1.5,
                        delta_p=0.1, chi_cool=chi, v_in_frac=0.25, r_out=25.0, t_max=20.0,
                    )
                    phase_rows.append({
                        "hr": hr, "theta_j_deg": th_j, "chi_cool": chi if chi < 1e5 else "inf",
                        "L_j": L_j, "Pi_j": round(s["Pi_j"], 2), "broken_out": s["broken_out"],
                        "t_break": round(s["t_break"], 3) if np.isfinite(s["t_break"]) else -1.0,
                        "theta_c_max_deg": round(s["theta_c_max_deg"], 1),
                        "f_in_geom_same": round(s["f_in_geom_same"], 3),
                    })
    with open(os.path.join(HERE, "ode_phase_grid.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(phase_rows[0].keys()))
        w.writeheader()
        w.writerows(phase_rows)

    # 3. Load rotating-disk hydro summary and run all audits
    hrows = load_hydro_rows()
    brackets = compute_multiwindow_brackets(hrows)
    long_audit = audit_long_time_stationarity(hrows)
    desc_fit = fit_hydro_descriptive(hrows)
    ode_cmp = compare_3ode_vs_hydro(hrows)
    highz_map = compute_highz_parameter_mapping()

    print("\n=== MULTI-WINDOW BRACKETED 50% THRESHOLDS & LIMITS (same-angle r0) ===")
    for metric in ["f_same_r0_2_6", "f_same_r0_6_12", "f_same_r0_12_20", "f_same_r0_6_20"]:
        print(f"--- {metric} ---")
        for e in brackets[metric]:
            if e["bracketed_50pct"]:
                b = e["bracket"]
                print(f"  vr={e['v_j_over_v_in']:5.0f} th={e['theta_j_deg']:4.0f} hr={e['hr']:.2f} chi={e['chi_cool']:>3s}: "
                      f"BRACKET [{b['Pi_lo']:.1f}, {b['Pi_hi']:.1f}] -> Pi50={b['Pi_50_interp']:.1f} (f: {b['f_lo']:.3f}->{b['f_hi']:.3f})")
            else:
                tag = "ALREADY<0.5" if e["already_below_50_at_Pi_min"] else "LIMIT>0.5"
                print(f"  vr={e['v_j_over_v_in']:5.0f} th={e['theta_j_deg']:4.0f} hr={e['hr']:.2f} chi={e['chi_cool']:>3s}: "
                      f"{tag:11s} Pi=[{e['Pi_min']:.1f},{e['Pi_max']:.1f}] f=[{e['f_at_Pi_min']:.3f}..{e['f_at_Pi_max']:.3f}] min={e['min_f_observed']:.3f}")

    print("\n=== t_end = 40 t_ff STATIONARITY AUDIT ===")
    for a in long_audit:
        print(f"  {a['run_id']:26s}: [2,6]={a['f_2_6']:.3f} [6,12]={a['f_6_12']:.3f} [12,20]={a['f_12_20']:.3f} "
              f"[20,30]={a['f_20_30']:.3f} [30,40]={a['f_30_40']:.3f} | spread={a['late_window_spread']:.3f} ({a['late_regime']})")

    print("\n=== IN-SAMPLE LIGHT-JET DESCRIPTIVE SCALING (rho_j/rho_p < 1) ===")
    for k, v in desc_fit.items():
        print(f"  {k}: {v}")

    print("\n=== INSTANTANEOUS HIGH-Z MAD/SANE THRUST MAPPING (NO 660 Myr EXTRAPOLATION) ===")
    for row in highz_map:
        print(" ", row)

    out = {
        "runtime_sec": round(time.time() - t0, 2),
        "bromberg2011_scaling": {"slope_zh": round(slope_zh, 4), "slope_rc": round(slope_rc, 4), "slope_Pc": round(slope_Pc, 4)},
        "ode_vs_rotating_hydro": ode_cmp,
        "multiwindow_brackets_and_limits": brackets,
        "long_time_t40_stationarity_audit": long_audit,
        "hydro_descriptive_scaling_light_jets": desc_fit,
        "highz_instantaneous_thrust_mapping": highz_map,
        "growth_ode_660myr_status": "withdrawn: t <= 40 t_ff rotating-disk hydro runs show multi-orbital cocoon-disk oscillations and outer-disk erosion in strongly coupled regimes without a stationary asymptotic duty cycle; applying short-window survival values over 660 Myr is not supported.",
    }
    with open(os.path.join(HERE, "ode_and_growth_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['runtime_sec']:.2f} s.")


if __name__ == "__main__":
    main()
