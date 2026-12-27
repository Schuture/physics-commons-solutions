#!/usr/bin/env python3
"""Programmatically aggregate PC-004967 production & equilibrated JSONL outputs
into data/summary.json and data/summary_tables.txt with multi-seed SE,
burn-in doubling checks (1x vs 2x), endpoint MSD/(4t)*tau checks, KWW window
sensitivity, Arrhenius/parabolic fits, fractional SE xi_SE, and FSS tables.
"""
import glob
import json
import math
import os
from collections import defaultdict
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")


def load_jsonl_glob(pattern):
    rows = []
    for p in sorted(glob.glob(os.path.join(DATA_DIR, pattern))):
        with open(p) as f:
            for ln in f:
                ln = ln.strip()
                if ln.startswith("{"):
                    rows.append(json.loads(ln))
    return rows


def agg_series_L(rows, series, L, burnin_mult=None):
    by_T = defaultdict(list)
    for r in rows:
        if r["series"] == series and r["L"] == L:
            if burnin_mult is not None and r.get("burnin_mult", 1) != burnin_mult:
                continue
            by_T[round(r["T"], 6)].append(r)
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
    for Tkey in sorted(by_T.keys(), reverse=True):
        rs = by_T[Tkey]
        rec = {
            "series": series, "L": L, "T": float(rs[0]["T"]), "n_seeds": len(rs),
            "eq_events": int(round(np.mean([x["eq_events"] for x in rs]))) if "eq_events" in rs[0] else None,
            "prod_events": int(round(np.mean([x["prod_events"] for x in rs]))) if "prod_events" in rs[0] else None,
        }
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
    rs = [x for x in pts if x.get("tau_alpha") is not None and x["tau_alpha"] > 0]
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
        if all(x.get(dk) is not None and x[dk] > 0 for x in rs):
            dt = np.array([x[dk] for x in rs])
            D = dt / np.exp(lt)
            xi = -float(np.polyfit(lt, np.log(D), 1)[0])
            h = -float(np.polyfit(np.log(Tarr), np.log(dt), 1)[0])
            r_g = float(dt[-1] / dt[0])
            se_hi = rs[0].get(dk + "_se") or 0.0
            se_lo = rs[-1].get(dk + "_se") or 0.0
            r_se = r_g * math.sqrt((se_hi / dt[0]) ** 2 + (se_lo / dt[-1]) ** 2)
            out[dk + "_hi"] = float(dt[0])
            out[dk + "_lo"] = float(dt[-1])
            out[dk + "_growth"] = r_g
            out[dk + "_growth_se"] = float(r_se)
            out["xi_" + dk.replace("_tau", "")] = xi
            out["h_" + dk.replace("_tau", "")] = h
    return out


def compute_endpoint_msd(eq_rows):
    """Compute direct endpoint MSD/(4t)*tau_alpha from curves/*_MSD.csv for seed 1."""
    by_ser_mult = defaultdict(list)
    for r in eq_rows:
        if r["seed"] == 1:
            by_ser_mult[(r["series"], r["L"], r.get("burnin_mult", 1))].append(r)
    out = {}
    for (ser, L, mult), rs in sorted(by_ser_mult.items()):
        rs.sort(key=lambda x: -x["T"])
        suf = "_2x" if mult == 2 else ""
        pts = []
        for r in rs:
            fp = os.path.join(DATA_DIR, "curves", f"{ser}_L{L}_T{r['T']}{suf}_MSD.csv")
            if not os.path.exists(fp):
                continue
            arr = np.loadtxt(fp, delimiter=",", skiprows=1)
            t_end, mh_end, mt_end = float(arr[-1, 0]), float(arr[-1, 1]), float(arr[-1, 3])
            tau = float(r["tau_alpha"])
            pts.append({
                "T": float(r["T"]), "tau_alpha_s1": tau, "tmax_over_tau": t_end / tau,
                "ep_D_hop_tau": mh_end / (4.0 * t_end) * tau,
                "ep_D_tot_tau": mt_end / (4.0 * t_end) * tau,
                "slope_hop_s1": float(r["slope_hop"]),
            })
        if len(pts) >= 2:
            key = f"{ser}_L{L}" + ("_2x" if mult == 2 else "")
            out[key] = {
                "points": pts,
                "ep_D_hop_tau_growth": pts[-1]["ep_D_hop_tau"] / pts[0]["ep_D_hop_tau"],
                "ep_D_tot_tau_growth": pts[-1]["ep_D_tot_tau"] / pts[0]["ep_D_tot_tau"],
            }
    return out


def main():
    prod_rows = load_jsonl_glob("prod_batch*.jsonl")
    eq_rows = load_jsonl_glob("equilibrated_*.jsonl")

    orig_path = os.path.join(DATA_DIR, "summary_original.json")
    if prod_rows:
        summary = {"total_runs": len(prod_rows), "series": {}, "fits": {}, "fss": {}}
        for ser in sorted(set(r["series"] for r in prod_rows)):
            if ser.startswith("FSS_"):
                Ls = sorted(set(r["L"] for r in prod_rows if r["series"] == ser))
                summary["fss"][ser] = [agg_series_L(prod_rows, ser, L)[0] for L in Ls if agg_series_L(prod_rows, ser, L)]
            else:
                for L in sorted(set(r["L"] for r in prod_rows if r["series"] == ser)):
                    pts = agg_series_L(prod_rows, ser, L)
                    key = f"{ser}_L{L}"
                    summary["series"][key] = pts
                    summary["fits"][key] = series_fit(pts)
    elif os.path.exists(orig_path):
        with open(orig_path) as f:
            summary = json.load(f)
    else:
        summary = {"total_runs": 0, "series": {}, "fits": {}, "fss": {}}

    summary["equilibrated_runs_count"] = len(eq_rows)
    summary["burnin_2x"] = {}
    summary["burnin_doubling_comparison"] = {}

    # Merge burnin_mult=1 into primary series (preserving any non-updated lower-T points like S2 T<=0.032)
    eq_series_Ls = sorted(set((r["series"], r["L"]) for r in eq_rows))
    for ser, L in eq_series_Ls:
        key = f"{ser}_L{L}"
        pts_1x = agg_series_L(eq_rows, ser, L, burnin_mult=1)
        pts_2x = agg_series_L(eq_rows, ser, L, burnin_mult=2)

        if pts_1x:
            existing = summary["series"].get(key, [])
            by_T = {round(x["T"], 6): x for x in existing}
            for x in pts_1x:
                x["equilibrated_revision"] = True
                by_T[round(x["T"], 6)] = x
            merged = [by_T[k] for k in sorted(by_T.keys(), reverse=True)]
            summary["series"][key] = merged
            summary["fits"][key] = series_fit(merged)
            # Also store strictly equilibrated-subset fit if extra legacy T points remain
            if len(merged) > len(pts_1x):
                summary["fits"][key + "_eq_only"] = series_fit(pts_1x)

        if pts_2x:
            summary["burnin_2x"][key] = pts_2x
            if len(pts_2x) >= 2:
                summary["fits"][key + "_2x"] = series_fit(pts_2x)

        # Build point-by-point 1x vs 2x burn-in doubling table
        map1 = {round(x["T"], 6): x for x in pts_1x}
        map2 = {round(x["T"], 6): x for x in pts_2x}
        comp = []
        for Tk in sorted(set(map1.keys()) & set(map2.keys()), reverse=True):
            r1, r2 = map1[Tk], map2[Tk]
            comp.append({
                "T": r1["T"],
                "eq_1x": r1["eq_events"], "eq_2x": r2["eq_events"],
                "n_seeds_1x": r1["n_seeds"], "n_seeds_2x": r2["n_seeds"],
                "tau_1x": r1["tau_alpha"], "tau_1x_se": r1["tau_alpha_se"],
                "tau_2x": r2["tau_alpha"], "tau_2x_se": r2["tau_alpha_se"],
                "tau_rel_diff": (r2["tau_alpha"] - r1["tau_alpha"]) / r1["tau_alpha"],
                "beta_1x": r1["beta_10_90"], "beta_1x_se": r1["beta_10_90_se"],
                "beta_2x": r2["beta_10_90"], "beta_2x_se": r2["beta_10_90_se"],
                "D_hop_tau_1x": r1["D_hop_tau"], "D_hop_tau_2x": r2["D_hop_tau"],
                "D_onsite_tau_1x": r1["D_onsite_tau"], "D_onsite_tau_2x": r2["D_onsite_tau"],
                "D_tot_tau_1x": r1["D_tot_tau"], "D_tot_tau_2x": r2["D_tot_tau"],
                "slope_hop_1x": r1["slope_hop"], "slope_hop_2x": r2["slope_hop"],
                "std_sig_1x": r1["std_sig"], "std_sig_2x": r2["std_sig"],
            })
        if comp:
            summary["burnin_doubling_comparison"][key] = comp

    # Restricted-range fit for S2_wsig05_z1_esh (T >= 0.05, equilibrated L=64 window)
    if "S2_wsig05_z1_esh_L64" in summary["series"]:
        summary["fits"]["S2_wsig05_z1_esh_L64_Tge005"] = series_fit(
            summary["series"]["S2_wsig05_z1_esh_L64"], T_min=0.05
        )
    if "S2_wsig05_z1_mf_L64" in summary["series"]:
        summary["fits"]["S2_wsig05_z1_mf_L64_Tge005"] = series_fit(
            summary["series"]["S2_wsig05_z1_mf_L64"], T_min=0.05
        )

    summary["endpoint_msd"] = compute_endpoint_msd(eq_rows)
    summary["equilibration_status_L64"] = {
        "S1_unif_esh_L64": "baseline_half_split_checked",
        "S1_unif_mf_L64": "baseline_half_split_checked",
        "S7_tens_unif_L64": "baseline_half_split_checked",
        "S2_wsig05_z1_esh_L64_Tge005": "equilibrated_burnin_doubling_verified",
        "S2_wsig05_z1_mf_L64_Tge005": "equilibrated_burnin_doubling_verified_endpoints",
        "S4_expE0c_esh_L64": "equilibrated_burnin_doubling_verified",
        "S4_expE0c_mf_L64": "equilibrated_burnin_doubling_verified_endpoints",
        "S2_wsig05_z1_esh_L64_Tle0032": "not_shown_equilibrated_finite_size_burst",
        "S3_wsig05_z05_esh_L64": "not_shown_equilibrated_at_L64",
        "S3_wsig05_z05_mf_L64": "not_shown_equilibrated_at_L64",
        "S5_gE0c_esh_L64": "not_shown_equilibrated_at_L64_full_series",
        "S5_gE0c_mf_L64": "not_shown_equilibrated_at_L64",
        "S6_gsig07_esh_L64": "not_shown_equilibrated_at_L64",
        "S6_lnK10_esh_L64": "not_shown_equilibrated_at_L64",
        "S7_tens_gE0c_L64": "not_equilibrated_at_L64_T005_still_drifting_at_1M",
    }

    # Format text summary report
    lines = []
    lines.append(f"Base runs: {summary.get('total_runs', 0)} | New equilibrated/doubling runs: {len(eq_rows)}\n")

    lines.append("=== BURN-IN DOUBLING CHECKS (1x vs 2x at L=64) ===")
    for key, comp in sorted(summary["burnin_doubling_comparison"].items()):
        lines.append(f"\n--- {key} ---")
        for c in comp:
            lines.append(
                f"  T={c['T']:.3f} eq={c['eq_1x']:7d}->{c['eq_2x']:7d} "
                f"tau: {c['tau_1x']:.3e}±{c['tau_1x_se']:.1e} vs {c['tau_2x']:.3e}±{c['tau_2x_se']:.1e} ({c['tau_rel_diff']*100:+.1f}%) | "
                f"b: {c['beta_1x']:.3f} vs {c['beta_2x']:.3f} | "
                f"Dh*t: {c['D_hop_tau_1x']:.3f} vs {c['D_hop_tau_2x']:.3f} | "
                f"Do*t: {c['D_onsite_tau_1x']:.3f} vs {c['D_onsite_tau_2x']:.3f} | "
                f"sl_h: {c['slope_hop_1x']:.2f} vs {c['slope_hop_2x']:.2f}"
            )
        f1 = summary["fits"].get(key + "_Tge005") or summary["fits"].get(key)
        f2 = summary["fits"].get(key + "_2x")
        if f1 and f2:
            for lbl, ft in [("FIT 1x", f1), ("FIT 2x", f2)]:
                lines.append(f"  {lbl}: " + str({
                    k: round(v, 4) if isinstance(v, float) else v
                    for k, v in ft.items()
                    if k in ("decades_tau", "beta_hi", "beta_lo", "Ea_eff", "Ea_ratio",
                             "D_hop_tau_growth", "D_hop_tau_growth_se", "xi_D_hop", "h_D_hop",
                             "D_onsite_tau_growth", "D_onsite_tau_growth_se", "xi_D_onsite", "h_D_onsite",
                             "D_tot_tau_growth", "D_tot_tau_growth_se", "xi_D_tot")
                }))

    lines.append("\n=== ENDPOINT MSD/(4t)*tau_alpha (seed 1) ===")
    for k, v in sorted(summary["endpoint_msd"].items()):
        lines.append(f"  {k}: ep_Dh*t growth = {v['ep_D_hop_tau_growth']:.3f}x, ep_Dt*t growth = {v['ep_D_tot_tau_growth']:.3f}x")
        for p in v["points"]:
            lines.append(f"    T={p['T']:.3f} tmax/tau={p['tmax_over_tau']:.1f} sl_h={p['slope_hop_s1']:.2f} ep_Dh*t={p['ep_D_hop_tau']:.4f} ep_Dt*t={p['ep_D_tot_tau']:.4f}")

    lines.append("\n=== ALL SERIES (MERGED) ===")
    for key in sorted(summary["series"].keys()):
        pts = summary["series"][key]
        lines.append(f"=== {key} ===")
        for r in pts:
            dP = f"{r['max_dP_halves']:.3f}" if r.get("max_dP_halves") is not None else "  n/a"
            tag = " [EQ]" if r.get("equilibrated_revision") else ""
            lines.append(
                f"  T={r['T']:.3f} n={r['n_seeds']} tau={r['tau_alpha']:.3e} "
                f"b={r['beta_10_90']:.3f}±{r['beta_10_90_se']:.3f} "
                f"[05-95:{r['beta_05_95']:.3f} fr:{r['beta_free']:.3f} rm:{r['rmse_10_90']:.4f}] "
                f"chi4={r['chi4_peak']:.1f} Dh*t={r['D_hop_tau']:.3f}±{r['D_hop_tau_se']:.3f} "
                f"Do*t={r['D_onsite_tau']:.3f}±{r['D_onsite_tau_se']:.3f} "
                f"Dt*t={r['D_tot_tau']:.3f} sl={r['slope_hop']:.2f} stdS={r['std_sig']:.2f} dP={dP}{tag}"
            )
        fit = summary["fits"].get(key)
        if fit:
            lines.append("  FIT: " + str({
                k: round(v, 4) if isinstance(v, float) else v
                for k, v in fit.items()
                if k in ("decades_tau", "beta_hi", "beta_lo", "Ea_eff", "Ea_ratio",
                         "D_hop_tau_growth", "xi_D_hop", "D_onsite_tau_growth", "xi_D_onsite",
                         "D_tot_tau_growth", "xi_D_tot", "h_D_hop", "h_D_onsite")
            }))

    for extra_key in ("S2_wsig05_z1_esh_L64_Tge005", "S2_wsig05_z1_mf_L64_Tge005"):
        if extra_key in summary["fits"]:
            lines.append(f"\n=== {extra_key} ===")
            lines.append(str({k: round(v, 4) if isinstance(v, float) else v for k, v in summary["fits"][extra_key].items()}))

    out_json = os.path.join(DATA_DIR, "summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    out_txt = os.path.join(DATA_DIR, "summary_tables.txt")
    txt = "\n".join(lines) + "\n"
    with open(out_txt, "w") as f:
        f.write(txt)
    print(txt)
    print(f"Wrote {out_json} and {out_txt}")


if __name__ == "__main__":
    main()
