#!/usr/bin/env python3
"""Programmatically aggregate PC-004967 corrected ob_avg L=64 production &
burn-in doubling JSONL outputs (plus ob_sym diagnostics and clearly separated
legacy ob_sample / tensor records) into data/summary.json and data/summary_tables.txt.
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
            "kmode": rs[0].get("kmode"), "z0": rs[0].get("z0"),
            "coupling": rs[0].get("coupling"), "disorder": rs[0].get("disorder"),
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


def series_fit(pts, T_min=None, T_max=None):
    rs = [x for x in pts if x.get("tau_alpha") is not None and x["tau_alpha"] > 0]
    if T_min is not None:
        rs = [x for x in rs if x["T"] >= T_min - 1e-12]
    if T_max is not None:
        rs = [x for x in rs if x["T"] <= T_max + 1e-12]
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
            if abs(lt[-1] - lt[0]) > 1e-6:
                xi = -float(np.polyfit(lt, np.log(D), 1)[0])
            else:
                xi = None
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


def compute_endpoint_msd(rows):
    """Compute direct endpoint MSD/(4t)*tau_alpha from curves/*_MSD.csv for seed 1."""
    by_ser_mult = defaultdict(list)
    for r in rows:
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
            # Also add original-window T >= 0.055 endpoint growth for S4_avg_z1_esh
            if ser == "S4_avg_z1_esh":
                sub = [p for p in pts if p["T"] >= 0.055 - 1e-9]
                if len(sub) >= 2:
                    out[key + "_Tge0055"] = {
                        "points": sub,
                        "ep_D_hop_tau_growth": sub[-1]["ep_D_hop_tau"] / sub[0]["ep_D_hop_tau"],
                        "ep_D_tot_tau_growth": sub[-1]["ep_D_tot_tau"] / sub[0]["ep_D_tot_tau"],
                    }
    return out


def main():
    avg_rows = load_jsonl_glob("ob_avg_*.jsonl")
    legacy_eq_rows = load_jsonl_glob("equilibrated_*.jsonl")

    summary = {
        "primary_kernel": "ob_avg (Ozawa & Biroli PRL 2023 App. B four-site average)",
        "ob_avg_runs_count": len(avg_rows),
        "series": {},
        "fits": {},
        "burnin_2x": {},
        "burnin_doubling_comparison": {},
        "endpoint_msd": {},
        "tensor_reference": {},
        "legacy_ob_sample_reference": {},
    }

    # Aggregate primary ob_avg + ob_sym diagnostic series
    ser_Ls = sorted(set((r["series"], r["L"]) for r in avg_rows))
    for ser, L in ser_Ls:
        key = f"{ser}_L{L}"
        pts_1x = agg_series_L(avg_rows, ser, L, burnin_mult=1)
        pts_2x = agg_series_L(avg_rows, ser, L, burnin_mult=2)
        if pts_1x:
            summary["series"][key] = pts_1x
            summary["fits"][key] = series_fit(pts_1x)
            # Restricted original-window fits for S4_avg_z1 (T >= 0.055)
            if ser in ("S4_avg_z1_esh", "S4_avg_z1_mf"):
                summary["fits"][key + "_Tge0055"] = series_fit(pts_1x, T_min=0.055)
        if pts_2x:
            summary["burnin_2x"][key] = pts_2x
            if len(pts_2x) >= 2:
                summary["fits"][key + "_2x"] = series_fit(pts_2x)
                if ser in ("S4_avg_z1_esh", "S4_avg_z1_mf"):
                    f2_sub = series_fit(pts_2x, T_min=0.055)
                    if f2_sub:
                        summary["fits"][key + "_2x_Tge0055"] = f2_sub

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

    summary["endpoint_msd"] = compute_endpoint_msd(avg_rows)

    # Preserve exact tensorial baseline (unaffected by scalar kernel bug) from summary_original.json
    orig_path = os.path.join(DATA_DIR, "summary_original.json")
    if os.path.exists(orig_path):
        with open(orig_path) as f:
            orig = json.load(f)
        for tk in ("S7_tens_unif_L64", "S7_tens_gE0c_L64", "LONG_S7_tens_gE0c_L32"):
            if tk in orig.get("series", {}):
                summary["tensor_reference"][tk] = {
                    "points": orig["series"][tk],
                    "fit": orig.get("fits", {}).get(tk, {}),
                }
        for lk in ("S1_unif_esh_L64", "S1_unif_mf_L64", "AGING_gE0h_eq20k_L32", "AGING_gE0h_eq200k_L32",
                   "AGING_gE0h_eq1200k_L32", "CAP_gE0c_eq20k_L32", "CAP_gE0c_eq200k_L32", "CAP_gE0c_eq1200k_L32"):
            if lk in orig.get("series", {}):
                summary["legacy_ob_sample_reference"][lk] = {
                    "points": orig["series"][lk],
                    "fit": orig.get("fits", {}).get(lk, {}),
                }

    # Also summarize legacy equilibrated ob_sample runs for direct kernel-comparison table
    for ser, L in sorted(set((r["series"], r["L"]) for r in legacy_eq_rows)):
        pts1 = agg_series_L(legacy_eq_rows, ser, L, burnin_mult=1)
        if pts1:
            summary["legacy_ob_sample_reference"][f"{ser}_L{L}"] = {
                "points": pts1,
                "fit": series_fit(pts1, T_min=0.05 if "S2" in ser else None),
            }

    # Format readable text summary tables
    lines = []
    lines.append(f"Primary corrected ob_avg/ob_sym runs: {len(avg_rows)} | Legacy ob_sample eq runs kept for comparison: {len(legacy_eq_rows)}\n")

    lines.append("=== BURN-IN DOUBLING CHECKS (1x vs 2x at L=64, kmode=ob_avg) ===")
    for key, comp in sorted(summary["burnin_doubling_comparison"].items()):
        lines.append(f"\n--- {key} ---")
        for c in comp:
            lines.append(
                f"  T={c['T']:.3f} eq={c['eq_1x']:7d}->{c['eq_2x']:7d} n={c['n_seeds_1x']}/{c['n_seeds_2x']} "
                f"tau: {c['tau_1x']:.3e}±{c['tau_1x_se']:.1e} vs {c['tau_2x']:.3e}±{c['tau_2x_se']:.1e} ({c['tau_rel_diff']*100:+.1f}%) | "
                f"b: {c['beta_1x']:.3f} vs {c['beta_2x']:.3f} | "
                f"Dh*t: {c['D_hop_tau_1x']:.3f} vs {c['D_hop_tau_2x']:.3f} | "
                f"Do*t: {c['D_onsite_tau_1x']:.3f} vs {c['D_onsite_tau_2x']:.3f} | "
                f"sl_h: {c['slope_hop_1x']:.2f} vs {c['slope_hop_2x']:.2f} | stdS: {c['std_sig_1x']:.3f}/{c['std_sig_2x']:.3f}"
            )

    lines.append("\n=== ENDPOINT MSD/(4t)*tau_alpha (seed 1, ob_avg) ===")
    for k, v in sorted(summary["endpoint_msd"].items()):
        lines.append(f"  {k}: ep_Dh*t growth = {v['ep_D_hop_tau_growth']:.3f}x, ep_Dt*t growth = {v['ep_D_tot_tau_growth']:.3f}x")
        for p in v["points"]:
            lines.append(f"    T={p['T']:.3f} tmax/tau={p['tmax_over_tau']:.1f} sl_h={p['slope_hop_s1']:.2f} ep_Dh*t={p['ep_D_hop_tau']:.4f} ep_Dt*t={p['ep_D_tot_tau']:.4f}")

    lines.append("\n=== ALL PRIMARY ob_avg & ob_sym SERIES (L=64) ===")
    for key in sorted(summary["series"].keys()):
        pts = summary["series"][key]
        lines.append(f"\n=== {key} ===")
        for r in pts:
            dP = f"{r['max_dP_halves']:.3f}" if r.get("max_dP_halves") is not None else "  n/a"
            lines.append(
                f"  T={r['T']:.3f} n={r['n_seeds']} tau={r['tau_alpha']:.3e}±{r['tau_alpha_se']:.1e} "
                f"b={r['beta_10_90']:.3f}±{r['beta_10_90_se']:.3f} "
                f"[05-95:{r['beta_05_95']:.3f} fr:{r['beta_free']:.3f} rm:{r['rmse_10_90']:.4f}] "
                f"chi4={r['chi4_peak']:.1f} Dh*t={r['D_hop_tau']:.3f}±{r['D_hop_tau_se']:.3f} "
                f"Do*t={r['D_onsite_tau']:.3f}±{r['D_onsite_tau_se']:.3f} "
                f"Dt*t={r['D_tot_tau']:.3f} sl={r['slope_hop']:.2f} stdS={r['std_sig']:.3f} dP={dP}"
            )
        for fkey in [key, key + "_Tge0055"]:
            fit = summary["fits"].get(fkey)
            if fit:
                tag = "FIT (T>=0.055)" if fkey.endswith("_Tge0055") else "FIT"
                lines.append(f"  {tag}: " + str({
                    k: round(v, 4) if isinstance(v, float) else v
                    for k, v in fit.items()
                    if k in ("decades_tau", "beta_hi", "beta_lo", "beta_min", "beta_max", "Ea_eff", "Ea_ratio",
                             "D_hop_tau_growth", "D_hop_tau_growth_se", "xi_D_hop", "h_D_hop",
                             "D_onsite_tau_growth", "D_onsite_tau_growth_se", "xi_D_onsite", "h_D_onsite",
                             "D_tot_tau_growth", "D_tot_tau_growth_se", "xi_D_tot")
                }))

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
