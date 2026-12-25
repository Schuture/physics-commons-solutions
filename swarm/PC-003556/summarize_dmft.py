#!/usr/bin/env python3
"""Summarize completed exact-tilt GD DMFT runs against exact static RS state-following
predictions and the exact shifted-Marchenko-Pastur TTI kernels R^inf(tau), M_R^inf(tau).

Usage:
    python3 submission/PC-003556/summarize_dmft.py [dmft_dir] [out_json]
"""
import csv
import json
import os
import sys
import numpy as np
from scipy import special

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import static_state_following as ssf


def load_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def exact_MR_R(k_inf, c_inf, taus):
    """Exact steady-state retarded kernels for lambda_R >= 0, c_inf >= 1."""
    taus = np.asarray(taus, dtype=float)
    MR = np.empty_like(taus)
    m = taus == 0.0
    MR[m] = c_inf
    if np.any(~m):
        tm = taus[~m]
        MR[~m] = (
            np.sqrt(c_inf) / tm
            * np.exp(-(1.0 + k_inf - 2.0 * np.sqrt(c_inf)) * tm)
            * special.ive(1, 2.0 * np.sqrt(c_inf) * tm)
        )
    lam_m = 1.0 + k_inf - 2.0 * np.sqrt(c_inf)
    lam_p = 1.0 + k_inf + 2.0 * np.sqrt(c_inf)
    p_inf = c_inf - k_inf
    if lam_m < -1e-12:
        return MR, np.full_like(taus, np.nan)
    lam_m = max(0.0, lam_m)
    x, wt = np.polynomial.legendre.leggauss(128)
    th = 0.5 * np.pi * (x + 1.0)
    dth = 0.5 * np.pi
    rad = 0.5 * (lam_p - lam_m)
    lam = 0.5 * (lam_p + lam_m) + rad * np.cos(th)
    rho_jac = (rad * np.sin(th)) ** 2 / (2.0 * np.pi * (p_inf + lam)) * dth
    R = 0.5 * np.sum(wt[None, :] * rho_jac[None, :] * np.exp(-taus[:, None] * lam[None, :]), axis=1)
    return MR, R


def fit_slope(t, y, t0, t1, loglog=True):
    m = (t >= t0) & (t <= t1) & (y > 0.0) & np.isfinite(y)
    if np.sum(m) < 4:
        return None
    xx = np.log(t[m]) if loglog else t[m]
    yy = np.log(y[m])
    return float(np.polyfit(xx, yy, 1)[0])


def tti_ratio_bounds(row_path, rs, tau_lo=0.2, tau_hi=8.0, R_floor=1e-4):
    if not os.path.exists(row_path) or rs is None or not np.isfinite(rs["lam_R"]) or rs["lam_R"] < 0:
        return None
    rd = load_csv(row_path)
    tau = rd["tau"]
    MR_ex, R_ex = exact_MR_R(rs["k_inf"], rs["c_inf"], tau)
    mm = (tau >= tau_lo) & (tau <= tau_hi) & (R_ex > R_floor) & (rd["R"] > 0) & (rd["MR"] > 0)
    if not np.any(mm):
        return None
    r_rat = rd["R"][mm] / R_ex[mm]
    mr_rat = rd["MR"][mm] / MR_ex[mm]
    mc_mid = float(rd["MC"][np.argmin(np.abs(tau - 0.5 * np.max(tau)))])
    return dict(
        tau_lo=float(tau[mm].min()),
        tau_hi=float(tau[mm].max()),
        R_ratio_min=float(r_rat.min()),
        R_ratio_max=float(r_rat.max()),
        MR_ratio_min=float(mr_rat.min()),
        MR_ratio_max=float(mr_rat.max()),
        MC_mid=mc_mid,
        MC_exact=float(2.0 * rs["e_inf"]),
        MC_mid_rel_err=float((mc_mid - 2.0 * rs["e_inf"]) / (2.0 * rs["e_inf"])),
    )


def summarize_one(dmft_dir, fn, phi, Tg, windows, rs=None, tti_args=None):
    path = os.path.join(dmft_dir, fn)
    if not os.path.exists(path):
        return None
    d = load_csv(path)
    t = d["t"]
    if rs is None and phi > 0.5:
        br = ssf.solve_branches(phi, Tg, n_gl=64)
        rs = br[0] if br else None
    out = dict(
        file=fn,
        phi=float(phi),
        T_g=float(Tg),
        t_end=float(t[-1]),
        N=int(len(t)),
        e_end=float(d["e"][-1]),
        p_end=float(d["p"][-1]),
        c_end=float(d["c"][-1]),
        kappa_end=float(d["kappa"][-1]),
        Dr_end=float(d["Dr"][-1]),
        chi_rep_end=float(2.0 * d["chi_int"][-1]),
        R_end=float(d["R_t0"][-1]),
        MC_tt_end=float(d["MC_tt"][-1]),
        e0=float(d["e"][0]),
        c0=float(d["c"][0]),
        p0=float(d["p"][0]),
        kappa0=float(d["kappa"][0]),
        ibp_rel_err=float(abs(d["kappa"][0] - d["MC_tt"][0] / Tg) / d["kappa"][0]) if (np.isfinite(Tg) and Tg > 0) else None,
        slopes={},
    )
    for label, (t0, t1) in windows.items():
        out["slopes"][label] = dict(
            pR=fit_slope(t, d["R_t0"], t0, t1, True),
            eR=fit_slope(t, d["R_t0"], t0, t1, False),
            pe=fit_slope(t, d["e"], t0, t1, True),
            pDr=fit_slope(t, d["Dr"], t0, t1, True),
        )
    # Tail average over last 1/6 of run for convergence tables
    m_tail = t >= (5.0 / 6.0) * t[-1]
    out["tail_mean"] = dict(
        t_lo=float(t[m_tail][0]),
        e=float(d["e"][m_tail].mean()), e_std=float(d["e"][m_tail].std()),
        c=float(d["c"][m_tail].mean()), c_std=float(d["c"][m_tail].std()),
        Dr=float(d["Dr"][m_tail].mean()), Dr_std=float(d["Dr"][m_tail].std()),
    )
    if rs is not None:
        out["rs"] = dict(
            e_inf=float(rs["e_inf"]), p_inf=float(rs["p_inf"]),
            c_inf=float(rs["c_inf"]), k_inf=float(rs["k_inf"]),
            Dr_inf=float(0.5 * rs["A"]), chi_rep=float(rs["chi"]) if np.isfinite(rs["chi"]) else None,
            lam_R=float(rs["lam_R"]) if np.isfinite(rs["lam_R"]) else None,
            lam_minus=float(rs["lam_minus"]) if np.isfinite(rs["lam_minus"]) else None,
        )
        if rs["e_inf"] > 0:
            out["rel_err_vs_rs"] = dict(
                e=float((d["e"][-1] - rs["e_inf"]) / rs["e_inf"]),
                p=float((d["p"][-1] - rs["p_inf"]) / rs["p_inf"]),
                c=float((d["c"][-1] - rs["c_inf"]) / rs["c_inf"]),
                Dr=float((d["Dr"][-1] - 0.5 * rs["A"]) / (0.5 * rs["A"])),
                chi_rep=float((2.0 * d["chi_int"][-1] - rs["chi"]) / rs["chi"]) if np.isfinite(rs["chi"]) else None,
            )
    else:
        out["rs"] = None
    if tti_args is not None:
        out["tti"] = tti_ratio_bounds(path + ".row.csv", rs, **tti_args)
    return out


def dilute_check(dmft_dir, fn="dilute_phi001_Tinf.csv"):
    """Exact dilute-limit check: phi_hat=0.01, T_g=inf, pair-independent relaxation.
    For an isolated pair starting at h_0 < 0 with density e^{h_0}:
      dh/dt = -2 R(t,t) h = -h -> h(t) = h_0 e^{-t}.
      c(t) = phi_hat/2, p(t) = (phi_hat/2) e^{-t}, e(t) = (phi_hat/2) e^{-2t},
      MC(t, 0) = phi_hat e^{-t}, MR(t, 0) = (phi_hat/2) e^{-t} (leading O(phi_hat)).
    """
    path = os.path.join(dmft_dir, fn)
    if not os.path.exists(path):
        return None
    d = load_csv(path)
    t = d["t"]
    phi = 0.01
    e_ex = 0.5 * phi * np.exp(-2.0 * t)
    p_ex = 0.5 * phi * np.exp(-t)
    c_ex = np.full_like(t, 0.5 * phi)
    # Wait: single-pair h(t) = h_0 e^{-t}, <h_0^2>_{e^{h_0}} = int_{-inf}^0 h^2 e^h dh = 2,
    # so e(t) = (phi/4) * 2 * e^{-2t} = (phi/2) e^{-2t}, p(t) = (phi/2) * 1 * e^{-t},
    # MC(t, 0) = (phi/2) * 2 * e^{-t} = phi e^{-t}, exact to O(phi^2)!
    mc_ex = phi * np.exp(-t)
    return dict(
        file=fn,
        phi=phi,
        t_end=float(t[-1]),
        max_abs_err_e=float(np.max(np.abs(d["e"] - e_ex))),
        max_abs_err_p=float(np.max(np.abs(d["p"] - p_ex))),
        max_abs_err_c=float(np.max(np.abs(d["c"] - c_ex))),
        max_abs_err_MC_t0=float(np.max(np.abs(d["MC_t0"] - mc_ex))),
        e_end=float(d["e"][-1]), e_ex_end=float(e_ex[-1]),
    )


def main():
    dmft_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "data", "dmft")
    out_json = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "data", "dmft_summary.json")

    rs25_050 = ssf.solve_branches(25.0, 0.50, n_gl=64)[0]
    rs50_200 = ssf.solve_branches(50.0, 2.00, n_gl=64)[0]

    summary = {
        "dilute": dilute_check(dmft_dir),
        "conv_phi25_Tg050": [
            summarize_one(dmft_dir, fn, 25.0, 0.50, {"6_12": (6.0, 12.0), "8_12": (8.0, 12.0)}, rs25_050, dict(tau_lo=0.2, tau_hi=8.0, R_floor=1e-4))
            for fn in ["v2_dt010.csv", "v2_dt005_s42.csv", "v2_dt005_s43.csv", "v2_dt005_mc16k.csv", "v2_dt0025_phi25_Tg050.csv", "test_geom.csv"]
        ],
        "conv_phi50_Tg200_t6": [
            summarize_one(dmft_dir, fn, 50.0, 2.00, {"3_6": (3.0, 6.0)}, rs50_200, dict(tau_lo=0.1, tau_hi=4.0, R_floor=1e-4))
            for fn in ["check_dt004_phi50_Tg200.csv", "check_dt002_phi50_Tg200.csv", "check_mc16k_phi50_Tg200.csv", "check_nc2_phi50_Tg200.csv"]
        ],
        "nc_diag_phi50_Tg200_t25": [
            summarize_one(dmft_dir, f"diag_dt{dt}_nc{nc}.csv", 50.0, 2.00, {"1_25": (1.0, 2.5)}, rs50_200)
            for dt, nc in [("004", 1), ("004", 2), ("004", 3), ("004", 4), ("002", 1), ("002", 2)]
        ],
        "dt_diag_phi50_Tg200_t12": [
            summarize_one(dmft_dir, f"o_dt{dt}_nc{nc}.csv", 50.0, 2.00, {"05_12": (0.5, 1.2)}, rs50_200)
            for nc in [1, 2] for dt in ["0.04", "0.02", "0.01"]
        ],
        "hpad_check_phi50_Tg315": [
            summarize_one(dmft_dir, fn, 50.0, 3.15, {"35_75": (3.5, 7.5)})
            for fn in ["exp2_phi50_Tg3.15.csv", "check_hpad2_phi50_Tg315.csv"]
        ],
        "phi25_upper_t12": [
            summarize_one(dmft_dir, fn, 25.0, Tg, {"3_6": (3.0, 6.0), "6_12": (6.0, 12.0), "8_12": (8.0, 12.0)})
            for fn, Tg in [
                ("v2_dt005_s42.csv", 0.50), ("exp1_phi25_Tg0.90.csv", 0.90), ("exp1_phi25_Tg1.05.csv", 1.05),
                ("exp1_phi25_Tg1.12.csv", 1.12), ("exp1_phi25_Tg1.18.csv", 1.18), ("exp1_phi25_Tg1.25.csv", 1.25),
                ("exp1_phi25_Tg1.35.csv", 1.35), ("exp1_phi25_Tg1.50.csv", 1.50),
            ]
        ],
        "phi50_upper_t75": [
            summarize_one(dmft_dir, f"exp2_phi50_Tg{Tg_s}.csv", 50.0, float(Tg_s), {"35_75": (3.5, 7.5)})
            for Tg_s in ["1.0", "2.0", "2.5", "2.70", "2.83", "2.95", "3.15"]
        ],
        "phi50_upper_dt004_t12": [
            summarize_one(dmft_dir, f"exp6_phi50_Tg{Tg_s}_dt004_t12.csv", 50.0, float(Tg_s), {"4_8": (4.0, 8.0), "8_12": (8.0, 12.0), "6_12": (6.0, 12.0)}, None, dict(tau_lo=0.2, tau_hi=8.0, R_floor=2e-4))
            for Tg_s in ["2.50", "2.70", "2.83", "2.95", "3.15"]
        ],
        "phi25_lower_t20": [
            summarize_one(dmft_dir, f"exp3_phi25_Tg{Tg_s}.csv", 25.0, float(Tg_s), {"10_20": (10.0, 20.0)})
            for Tg_s in ["0.001", "0.002", "0.00268", "0.0033", "0.005", "0.015", "0.05"]
        ],
        "phi25_lower_t45": [
            summarize_one(dmft_dir, f"exp5_phi25_Tg{Tg_s}_t45.csv", 25.0, float(Tg_s), {"22_45": (22.0, 45.0)})
            for Tg_s in ["0.002", "0.00268", "0.0033", "0.005"]
        ],
        "phi15_sweep_t20": [
            summarize_one(dmft_dir, f"exp6_phi15_Tg{Tg_s}.csv", 15.0, float(Tg_s), {"10_20": (10.0, 20.0)})
            for Tg_s in ["0.005", "0.015", "0.15", "0.50"]
        ],
        "phi10_below_phic_t25": [
            summarize_one(dmft_dir, f"exp4_phi10_Tg{Tg_s}.csv", 10.0, float(Tg_s), {"12_25": (12.0, 25.0)})
            for Tg_s in ["0.010", "0.020", "0.0282", "0.040", "0.080", "0.150", "0.250"]
        ],
    }

    # Drop any missing entries cleanly
    for k, v in list(summary.items()):
        if isinstance(v, list):
            summary[k] = [x for x in v if x is not None]

    os.makedirs(os.path.dirname(os.path.abspath(out_json)), exist_ok=True)
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {out_json}")


if __name__ == "__main__":
    main()
