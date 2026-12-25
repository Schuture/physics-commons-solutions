#!/usr/bin/env python3
"""Analysis and plotting helpers for PC-004967 TEP simulation outputs."""
import json
import math
import sys
from collections import defaultdict
import numpy as np


def load_jsonl(path):
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or not line.startswith("{"):
                continue
            rows.append(json.loads(line))
    return rows


def group_stats(rows, group_keys, metrics):
    groups = defaultdict(list)
    for r in rows:
        key = tuple(r[k] for k in group_keys)
        groups[key].append(r)
    out = []
    for key in sorted(groups.keys()):
        rs = groups[key]
        rec = dict(zip(group_keys, key))
        rec["n_seeds"] = len(rs)
        for m in metrics:
            vals = [r[m] for r in rs if m in r and r[m] is not None and math.isfinite(r[m]) and not (m.startswith(("tau_", "D_")) and r[m] <= 0)]
            if vals:
                arr = np.asarray(vals, dtype=float)
                rec[m + "_mean"] = float(arr.mean())
                rec[m + "_se"] = float(arr.std(ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
            else:
                rec[m + "_mean"] = float("nan")
                rec[m + "_se"] = float("nan")
        out.append(rec)
    return out


def fit_se_metrics(stats_rows, T_min=None, T_max=None):
    rs = [r for r in stats_rows if math.isfinite(r["tau_alpha_mean"]) and r["tau_alpha_mean"] > 0]
    if T_min is not None:
        rs = [r for r in rs if r["T"] >= T_min - 1e-12]
    if T_max is not None:
        rs = [r for r in rs if r["T"] <= T_max + 1e-12]
    rs.sort(key=lambda r: r["tau_alpha_mean"])
    if len(rs) < 2:
        return {}
    res = {
        "n_T": len(rs),
        "T_hi": rs[0]["T"],
        "T_lo": rs[-1]["T"],
        "decades_tau": math.log10(rs[-1]["tau_alpha_mean"] / rs[0]["tau_alpha_mean"]),
        "tau_hi": rs[0]["tau_alpha_mean"],
        "tau_lo": rs[-1]["tau_alpha_mean"],
        "beta_hi": rs[0]["beta_10_90_mean"],
        "beta_lo": rs[-1]["beta_10_90_mean"],
    }
    tau = np.array([r["tau_alpha_mean"] for r in rs])
    invT = np.array([1.0 / r["T"] for r in rs])
    ltau = np.log(tau)
    # Arrhenius fit: ln(tau) = a + E_a / T
    A = np.vstack([np.ones_like(invT), invT]).T
    coef_arr = np.linalg.lstsq(A, ltau, rcond=None)[0]
    pred_arr = A @ coef_arr
    res["E_a_eff"] = float(coef_arr[1])
    res["rmse_arr_lntau"] = float(np.sqrt(np.mean((ltau - pred_arr) ** 2)))
    # Parabolic (Bassler) fit: ln(tau) = a + b/T + c/T^2
    if len(rs) >= 3:
        Ap = np.vstack([np.ones_like(invT), invT, invT ** 2]).T
        cp = np.linalg.lstsq(Ap, ltau, rcond=None)[0]
        res["parabolic_c"] = float(cp[2])
        res["rmse_parab_lntau"] = float(np.sqrt(np.mean((ltau - Ap @ cp) ** 2)))
        # Curvature metric: ratio of effective activation energy at T_lo vs T_hi
        if len(rs) >= 4:
            e_hi = (ltau[1] - ltau[0]) / (invT[1] - invT[0])
            e_lo = (ltau[-1] - ltau[-2]) / (invT[-1] - invT[-2])
            res["Ea_ratio_lo_hi"] = float(e_lo / e_hi) if e_hi > 0 else float("nan")
    for dk in ["D_hop", "D_onsite", "D_tot", "D_el"]:
        mk = dk + "_tau_mean"
        if all(math.isfinite(r.get(mk, float("nan"))) and r[mk] > 0 for r in rs):
            dt = np.array([r[mk] for r in rs])
            D = dt / tau
            res[f"{dk}_tau_growth"] = float(dt[-1] / dt[0])
            res[f"{dk}_tau_lo"] = float(dt[-1])
            res[f"{dk}_tau_hi"] = float(dt[0])
            # Fractional SE: ln D = a - xi * ln tau
            sl = np.linalg.lstsq(np.vstack([np.ones_like(ltau), ltau]).T, np.log(D), rcond=None)[0][1]
            res[f"xi_{dk}"] = float(-sl)
            # Power-law in T: ln(D*tau) = a - h * ln T
            slT = np.linalg.lstsq(np.vstack([np.ones_like(invT), np.log(1.0 / invT)]).T, np.log(dt), rcond=None)[0][1]
            res[f"h_{dk}"] = float(-slT)
    return res


def print_table(stats_rows):
    hdr = f"{'T':>7} {'n':>2} {'tau_a':>10} {'beta':>6} {'rmse':>7} {'b_fr':>6} {'chi4*':>7} {'a2*':>6} {'Dhop*t':>8} {'Dons*t':>8} {'Dtot*t':>8} {'sl_h':>5} {'ev/s/t':>7} {'|dP|':>6}"
    print(hdr)
    print("-" * len(hdr))
    for r in sorted(stats_rows, key=lambda x: -x["T"]):
        print(
            f"{r['T']:7.4f} {r['n_seeds']:2d} {r['tau_alpha_mean']:10.3e} "
            f"{r['beta_10_90_mean']:6.3f} {r['rmse_10_90_mean']:7.4f} {r['beta_free_mean']:6.3f} "
            f"{r['chi4_peak_mean']:7.2f} {r['alpha2_peak_mean']:6.2f} "
            f"{r['D_hop_tau_mean']:8.4f} {r['D_onsite_tau_mean']:8.4f} {r['D_tot_tau_mean']:8.4f} "
            f"{r['slope_hop_mean']:5.2f} {r['ev_per_site_tau_mean']:7.2f} {r['max_dP_halves_mean']:6.3f}"
        )


if __name__ == "__main__":
    rows = load_jsonl(sys.argv[1])
    metrics = [
        "tau_alpha", "tau_half", "beta_10_90", "beta_05_95", "beta_10_80",
        "beta_free", "rmse_10_90", "maxerr_10_90", "chi4_peak", "alpha2_peak",
        "D_hop_tau", "D_onsite_tau", "D_el_tau", "D_tot_tau",
        "slope_hop", "slope_el", "slope_tot", "ev_per_site_tau",
        "mean_E_eq", "mean_Emin", "std_sig", "max_sig_drift", "max_dP_halves",
    ]
    gkeys = ["model", "coupling", "disorder", "L", "p1", "p2", "p3", "alpha", "z0", "p_renew", "T"]
    stats = group_stats(rows, gkeys, metrics)
    series = defaultdict(list)
    for s in stats:
        series[tuple(s[k] for k in gkeys[:-1])].append(s)
    for sk, srows in series.items():
        print("\n=== SERIES:", dict(zip(gkeys[:-1], sk)), "===")
        print_table(srows)
        fit = fit_se_metrics(srows)
        if fit:
            print("FIT:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in fit.items()})
