#!/usr/bin/env python3
"""Programmatically aggregate PC-004967 production JSONL outputs into summary.json
and formatted markdown tables with multi-seed SE, KWW window sensitivity,
Arrhenius/parabolic fits, fractional SE xi_SE, and FSS checks.
"""
import glob
import json
import math
import os
from collections import defaultdict
import numpy as np

DATA_DIR = "submission/PC-004967/data"


def load_rows():
    rows = []
    for p in sorted(glob.glob(os.path.join(DATA_DIR, "prod_batch*.jsonl"))):
        with open(p) as f:
            for ln in f:
                ln = ln.strip()
                if ln.startswith("{"):
                    rows.append(json.loads(ln))
    return rows


def agg_series_L(rows, series, L):
    by_T = defaultdict(list)
    for r in rows:
        if r["series"] == series and r["L"] == L:
            by_T[r["T"]].append(r)
    out = []
    metrics = [
        "tau_alpha", "tau_half", "ev_per_site_tau",
        "beta_10_90", "beta_05_95", "beta_10_80", "beta_free",
        "rmse_10_90", "maxerr_10_90", "rmsll_10_90", "rmse_free",
        "chi4_peak", "alpha2_peak",
        "D_hop_tau", "D_onsite_tau", "D_el_tau", "D_tot_tau",
        "slope_hop", "slope_el", "slope_tot",
        "mean_E_eq", "mean_Emin", "std_sig", "max_sig_drift",
        "max_dP_halves", "el_var_per_ds2",
    ]
    for T in sorted(by_T.keys(), reverse=True):
        rs = by_T[T]
        rec = {"series": series, "L": L, "T": T, "n_seeds": len(rs)}
        for m in metrics:
            vals = [x[m] for x in rs if m in x and x[m] is not None and math.isfinite(x[m])
                    and not (m.startswith(("tau_", "D_")) and x[m] <= 0)
                    and not (m == "max_dP_halves" and x[m] < 0)]
            if vals:
                a = np.array(vals, float)
                rec[m] = float(a.mean())
                rec[m + "_se"] = float(a.std(ddof=1) / math.sqrt(len(a))) if len(a) > 1 else 0.0
            else:
                rec[m] = None
                rec[m + "_se"] = None
        out.append(rec)
    return out


def series_fit(pts, T_min=None):
    rs = [x for x in pts if x["tau_alpha"] is not None and x["tau_alpha"] > 0]
    if T_min is not None:
        rs = [x for x in rs if x["T"] >= T_min - 1e-12]
    rs.sort(key=lambda x: -x["T"])
    if len(rs) < 2:
        return {}
    invT = np.array([1.0 / x["T"] for x in rs])
    Tarr = np.array([x["T"] for x in rs])
    lt = np.log([x["tau_alpha"] for x in rs])
    A_arr = np.vstack([np.ones_like(invT), invT]).T
    c_arr = np.linalg.lstsq(A_arr, lt, rcond=None)[0]
    rmse_arr = float(np.sqrt(np.mean((lt - A_arr @ c_arr) ** 2)))
    out = {
        "n_T": len(rs), "T_hi": float(Tarr[0]), "T_lo": float(Tarr[-1]),
        "tau_hi": float(rs[0]["tau_alpha"]), "tau_lo": float(rs[-1]["tau_alpha"]),
        "decades_tau": float((lt[-1] - lt[0]) / math.log(10)),
        "beta_hi": float(rs[0]["beta_10_90"]), "beta_lo": float(rs[-1]["beta_10_90"]),
        "beta_min": float(min(x["beta_10_90"] for x in rs)),
        "beta_max": float(max(x["beta_10_90"] for x in rs)),
        "chi4_hi": float(rs[0]["chi4_peak"]), "chi4_lo": float(rs[-1]["chi4_peak"]),
        "Ea_eff": float(c_arr[1]), "rmse_arr_lntau": rmse_arr,
        "std_sig_hi": float(rs[0]["std_sig"]), "std_sig_lo": float(rs[-1]["std_sig"]),
    }
    if len(rs) >= 3:
        A_p = np.vstack([np.ones_like(invT), invT, invT ** 2]).T
        c_p = np.linalg.lstsq(A_p, lt, rcond=None)[0]
        out["parab_c"] = float(c_p[2])
        out["rmse_parab_lntau"] = float(np.sqrt(np.mean((lt - A_p @ c_p) ** 2)))
        e_hi = (lt[1] - lt[0]) / (invT[1] - invT[0])
        e_lo = (lt[-1] - lt[-2]) / (invT[-1] - invT[-2])
        out["Ea_first"] = float(e_hi)
        out["Ea_last"] = float(e_lo)
        out["Ea_ratio"] = float(e_lo / e_hi) if e_hi > 0 else None
    for dk in ["D_hop_tau", "D_onsite_tau", "D_el_tau", "D_tot_tau"]:
        if all(x[dk] is not None and x[dk] > 0 for x in rs):
            dt = np.array([x[dk] for x in rs])
            D = dt / np.exp(lt)
            xi = -float(np.polyfit(lt, np.log(D), 1)[0])
            h = -float(np.polyfit(np.log(Tarr), np.log(dt), 1)[0])
            # Propagate growth ratio SE approximately from hi/lo seed SEs
            r_g = float(dt[-1] / dt[0])
            se_hi = rs[0][dk + "_se"] or 0.0
            se_lo = rs[-1][dk + "_se"] or 0.0
            r_se = r_g * math.sqrt((se_hi / dt[0]) ** 2 + (se_lo / dt[-1]) ** 2)
            out[dk + "_hi"] = float(dt[0])
            out[dk + "_lo"] = float(dt[-1])
            out[dk + "_growth"] = r_g
            out[dk + "_growth_se"] = float(r_se)
            out["xi_" + dk.replace("_tau", "")] = xi
            out["h_" + dk.replace("_tau", "")] = h
    return out


def main():
    rows = load_rows()
    series_list = sorted(set(r["series"] for r in rows))
    summary = {"total_runs": len(rows), "series": {}, "fits": {}, "fss": {}}

    print(f"Loaded {len(rows)} total production runs across {len(series_list)} series.\n")
    for ser in series_list:
        if ser.startswith("FSS_"):
            Ls = sorted(set(r["L"] for r in rows if r["series"] == ser))
            summary["fss"][ser] = []
            print(f"=== {ser} (FSS) ===")
            for L in Ls:
                pts = agg_series_L(rows, ser, L)
                if pts:
                    r = pts[0]
                    summary["fss"][ser].append(r)
                    print(f"  L={L:3d} n={r['n_seeds']} tau={r['tau_alpha']:.3e}±{r['tau_alpha_se']:.1e} "
                          f"b={r['beta_10_90']:.3f}±{r['beta_10_90_se']:.3f} "
                          f"chi4={r['chi4_peak']:.1f} Dh*t={r['D_hop_tau']:.3f}±{r['D_hop_tau_se']:.3f} "
                          f"Do*t={r['D_onsite_tau']:.3f}±{r['D_onsite_tau_se']:.3f} "
                          f"Dt*t={r['D_tot_tau']:.3f} stdS={r['std_sig']:.3f} sl={r['slope_hop']:.2f}")
        else:
            Ls = sorted(set(r["L"] for r in rows if r["series"] == ser))
            for L in Ls:
                pts = agg_series_L(rows, ser, L)
                key = f"{ser}_L{L}"
                summary["series"][key] = pts
                fit = series_fit(pts)
                summary["fits"][key] = fit
                print(f"=== {key} ===")
                for r in pts:
                    dP = f"{r['max_dP_halves']:.3f}" if r["max_dP_halves"] is not None else "  n/a"
                    print(f"  T={r['T']:.3f} n={r['n_seeds']} tau={r['tau_alpha']:.3e} "
                          f"b={r['beta_10_90']:.3f}±{r['beta_10_90_se']:.3f} "
                          f"[05-95:{r['beta_05_95']:.3f} fr:{r['beta_free']:.3f} rm:{r['rmse_10_90']:.4f}] "
                          f"chi4={r['chi4_peak']:.1f} Dh*t={r['D_hop_tau']:.3f}±{r['D_hop_tau_se']:.3f} "
                          f"Do*t={r['D_onsite_tau']:.3f}±{r['D_onsite_tau_se']:.3f} "
                          f"Dt*t={r['D_tot_tau']:.3f} sl={r['slope_hop']:.2f} stdS={r['std_sig']:.2f} dP={dP}")
                if fit:
                    print("  FIT:", {k: (round(v, 4) if isinstance(v, float) else v)
                                     for k, v in fit.items() if k in ("decades_tau", "beta_hi", "beta_lo", "Ea_eff", "Ea_ratio", "D_hop_tau_growth", "xi_D_hop", "D_onsite_tau_growth", "xi_D_onsite", "D_tot_tau_growth", "xi_D_tot", "h_D_hop", "h_D_onsite")})

    # Extra restricted-range fit for S2_wsig05_z1_esh (T >= 0.05, well-converged window!)
    if "S2_wsig05_z1_esh_L64" in summary["series"]:
        summary["fits"]["S2_wsig05_z1_esh_L64_Tge005"] = series_fit(summary["series"]["S2_wsig05_z1_esh_L64"], T_min=0.05)
        print("\n=== S2_wsig05_z1_esh_L64 (T >= 0.05) ===")
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in summary["fits"]["S2_wsig05_z1_esh_L64_Tge005"].items()})

    out_path = os.path.join(DATA_DIR, "summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
