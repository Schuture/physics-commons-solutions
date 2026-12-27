#!/usr/bin/env python3
"""Reproduce headline 2D Debye-Porod (p=1.5, +Var(b)) four-point correlation lengths
from data/s4_profiles.json (and optional multi-seed N=16384 profiles) and quantify
sensitivity to fit exponent (p=1.5 vs p=1.0), fit space (log vs linear least squares),
baseline offset (+Var(b) vs 0), q_max cutoff, low-q single-shell omission, and
cage-relative S4^CR.

Outputs:
  data/s4_fit_sensitivity.csv
  data/s4_fit_sensitivity.json
"""
import csv
import json
import math
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as an

DATA_DIR = os.path.join(HERE, "data")


def interp_eq_val(eq_fits, T_h, key):
    """Linearly interpolate an equilibrium fit metric to T_h (or return exact match)."""
    Ts = sorted(eq_fits.keys())
    for T in Ts:
        if abs(T - T_h) < 1e-6:
            return eq_fits[T][key]["xi4"]
    # bracket
    for i in range(1, len(Ts)):
        if Ts[i - 1] <= T_h <= Ts[i]:
            w = (T_h - Ts[i - 1]) / (Ts[i] - Ts[i - 1])
            return (1.0 - w) * eq_fits[Ts[i - 1]][key]["xi4"] + w * eq_fits[Ts[i]][key]["xi4"]
    return float("nan")


def analyze_profile(entry, q_max=1.5):
    qs = np.asarray(entry["s4_q"], dtype=float)
    sb = np.asarray(entry["s4_bin_mean"], dtype=float)
    scr = np.asarray(entry["s4_cr_mean"], dtype=float)
    vb = float(entry["var_b"])
    if "nvec" in entry and len(entry["nvec"]) == len(qs):
        nv = np.asarray(entry["nvec"], dtype=float)
    else:
        _, nv_r = an.reconstruct_nvec(float(qs[0]))
        nv = nv_r[:len(qs)] if len(nv_r) >= len(qs) else None

    res = {
        "q_min": float(qs[0]),
        "nvec_q0": int(nv[0]) if nv is not None else 0,
        "s4_q0": float(sb[0]),
        "s4_peak": float(np.max(sb)),
        "q_peak": float(qs[int(np.argmax(sb))]),
        "s4_cr_q0": float(scr[0]),
        "var_b": vb,
        # Primary 4 unweighted variants with +Var(b) offset
        "log_dp_sub": an.fit_dp(qs, sb, q_max=q_max, s4_inf=vb, space="log", max_xi=200.0),
        "lin_dp_sub": an.fit_dp(qs, sb, q_max=q_max, s4_inf=vb, space="lin", max_xi=500.0),
        "log_oz_sub": an.fit_oz(qs, sb, q_max=q_max, s4_inf=vb, space="log", max_xi=500.0),
        "lin_oz_sub": an.fit_oz(qs, sb, q_max=q_max, s4_inf=vb, space="lin", max_xi=500.0),
        # Mode-count (nvec) variance-weighted variants with +Var(b) offset
        "wlog_dp_sub": an.fit_dp(qs, sb, q_max=q_max, s4_inf=vb, space="log", max_xi=200.0, nvec=nv),
        "wlin_dp_sub": an.fit_dp(qs, sb, q_max=q_max, s4_inf=vb, space="lin", max_xi=500.0, nvec=nv),
        "wlog_oz_sub": an.fit_oz(qs, sb, q_max=q_max, s4_inf=vb, space="log", max_xi=500.0, nvec=nv),
        "wlin_oz_sub": an.fit_oz(qs, sb, q_max=q_max, s4_inf=vb, space="lin", max_xi=500.0, nvec=nv),
        # Unsubtracted (s4_inf = 0)
        "log_dp_s0": an.fit_dp(qs, sb, q_max=q_max, s4_inf=0.0, space="log", max_xi=500.0),
        "lin_dp_s0": an.fit_dp(qs, sb, q_max=q_max, s4_inf=0.0, space="lin", max_xi=500.0),
        "log_oz_s0": an.fit_oz(qs, sb, q_max=q_max, s4_inf=0.0, space="log", max_xi=500.0),
        "lin_oz_s0": an.fit_oz(qs, sb, q_max=q_max, s4_inf=0.0, space="lin", max_xi=500.0),
        # Cage-relative (s4_inf = 0)
        "cr_log_dp_s0": an.fit_dp(qs, scr, q_max=q_max, s4_inf=0.0, space="log", max_xi=500.0),
        "cr_lin_dp_s0": an.fit_dp(qs, scr, q_max=q_max, s4_inf=0.0, space="lin", max_xi=500.0),
        "cr_lin_oz_s0": an.fit_oz(qs, scr, q_max=q_max, s4_inf=0.0, space="lin", max_xi=500.0),
        # Dropping lowest 4-mode shell q0 (nvec[0]=4: {(1,0),(0,1),(1,1),(-1,1)})
        "dropq0_log_dp_sub": an.fit_dp(qs[1:], sb[1:], q_max=q_max, s4_inf=vb, space="log", max_xi=200.0),
        "dropq0_lin_dp_sub": an.fit_dp(qs[1:], sb[1:], q_max=q_max, s4_inf=vb, space="lin", max_xi=500.0),
        "dropq0_lin_oz_sub": an.fit_oz(qs[1:], sb[1:], q_max=q_max, s4_inf=vb, space="lin", max_xi=500.0),
        # q_max sweep for headline log_dp_sub and lin_dp_sub
        "qmax_sweep_log_dp": {
            str(qm): an.fit_dp(qs, sb, q_max=qm, s4_inf=vb, space="log", max_xi=200.0)["xi4"]
            for qm in (0.4, 0.6, 0.7, 1.0, 1.5, 2.0)
        },
        "qmax_sweep_lin_dp": {
            str(qm): an.fit_dp(qs, sb, q_max=qm, s4_inf=vb, space="lin", max_xi=500.0)["xi4"]
            for qm in (0.4, 0.6, 0.7, 1.0, 1.5, 2.0)
        },
    }
    return res


def parse_Th(sec, key):
    if sec == "eq":
        return float(key.replace("T", ""))
    if "Th" in key:
        s = key.split("Th")[1].split("_")[0]
        return float(s)
    return float("nan")


def main():
    s4_path = os.path.join(DATA_DIR, "s4_profiles.json")
    with open(s4_path) as f:
        s4d = json.load(f)

    # Optionally also load multi-seed N=16384 profiles if present
    ms_path = os.path.join(DATA_DIR, "n16384_multiseed_s4.json")
    ms_data = json.load(open(ms_path)) if os.path.exists(ms_path) else {}

    eq_fits = {}
    all_out = {}
    csv_rows = []

    # 1. Equilibrium profiles first
    for k, entry in s4d["eq"].items():
        T = parse_Th("eq", k)
        res = analyze_profile(entry, q_max=1.5)
        eq_fits[T] = res
        all_out[f"eq/{k}"] = res

    def add_row(dataset, label, T_h, res, eq_ref_dict=None):
        def fv(name, field="xi4"):
            d = res[name]
            v = d.get(field, float("nan"))
            return v

        row = dict(
            dataset=dataset,
            label=label,
            T_h=T_h,
            q_min=res["q_min"],
            s4_q0=res["s4_q0"],
            s4_peak=res["s4_peak"],
            q_peak=res["q_peak"],
            s4_cr_q0=res["s4_cr_q0"],
            var_b=res["var_b"],
        )
        for m in ("log_dp_sub", "lin_dp_sub", "log_oz_sub", "lin_oz_sub",
                  "wlog_dp_sub", "wlin_dp_sub", "wlog_oz_sub", "wlin_oz_sub",
                  "log_dp_s0", "lin_dp_s0", "log_oz_s0", "lin_oz_s0",
                  "cr_log_dp_s0", "cr_lin_dp_s0", "cr_lin_oz_s0",
                  "dropq0_log_dp_sub", "dropq0_lin_dp_sub", "dropq0_lin_oz_sub"):
            row[f"{m}_xi"] = fv(m, "xi4")
            row[f"{m}_se"] = fv(m, "xi4_se")
            row[f"{m}_r2"] = fv(m, "r2")
            row[f"{m}_cap"] = int(res[m].get("capped", False))
        if eq_ref_dict is not None and math.isfinite(T_h):
            for m in ("log_dp_sub", "lin_dp_sub", "log_oz_sub", "lin_oz_sub",
                      "wlog_dp_sub", "wlin_dp_sub", "wlin_oz_sub",
                      "log_dp_s0", "cr_log_dp_s0", "cr_lin_dp_s0", "cr_lin_oz_s0"):
                eqv = interp_eq_val(eq_ref_dict, T_h, m)
                row[f"ratio_{m}_eq"] = row[f"{m}_xi"] / eqv if (math.isfinite(eqv) and eqv > 0 and not row[f"{m}_cap"]) else float("nan")
        else:
            for m in ("log_dp_sub", "lin_dp_sub", "log_oz_sub", "lin_oz_sub",
                      "wlog_dp_sub", "wlin_dp_sub", "wlin_oz_sub",
                      "log_dp_s0", "cr_log_dp_s0", "cr_lin_dp_s0", "cr_lin_oz_s0"):
                row[f"ratio_{m}_eq"] = 1.0 if dataset == "eq" else float("nan")
        csv_rows.append(row)

    for k in sorted(s4d["eq"].keys(), key=lambda x: -parse_Th("eq", x)):
        T = parse_Th("eq", k)
        add_row("eq", k, T, eq_fits[T], eq_fits)

    for sec in ("conv", "bridge"):
        for k, entry in s4d[sec].items():
            T_h = parse_Th(sec, k)
            res = analyze_profile(entry, q_max=1.5)
            all_out[f"{sec}/{k}"] = res
            add_row(sec, k, T_h, res, eq_fits)

    if ms_data:
        ms_eq_fits = {}
        for k, entry in ms_data.items():
            if k.startswith("eq_N16384_T"):
                T = float(k.split("_T")[1])
                res = analyze_profile(entry, q_max=1.5)
                ms_eq_fits[T] = res
                all_out[f"n16384_ms/{k}"] = res
        # For T outside ms_eq_fits (e.g. T=0.17), fall back to N=4096 eq interpolation
        merged_eq_fits = dict(eq_fits)
        merged_eq_fits.update(ms_eq_fits)
        for k, entry in ms_data.items():
            if k.startswith("eq_N16384_T"):
                T = float(k.split("_T")[1])
                add_row("n16384_ms_eq", k, T, ms_eq_fits[T], ms_eq_fits)
            else:
                T_h = parse_Th("conv", k)
                res = analyze_profile(entry, q_max=1.5)
                all_out[f"n16384_ms/{k}"] = res
                add_row("n16384_ms", k, T_h, res, merged_eq_fits)

    csv_path = os.path.join(DATA_DIR, "s4_fit_sensitivity.csv")
    fieldnames = list(csv_rows[0].keys())
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in csv_rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})

    json_path = os.path.join(DATA_DIR, "s4_fit_sensitivity.json")
    with open(json_path, "w") as f:
        json.dump(all_out, f, indent=2)

    print(f"Wrote {csv_path} ({len(csv_rows)} rows) and {json_path}\n")
    print(f"{'Dataset/Label':36s} {'logDP+Vb':>13s} {'linDP+Vb':>13s} {'wLogDP+Vb':>13s} {'wLinDP+Vb':>13s} {'linOZ+Vb':>13s} | {'xEq(logDP)':>10s} {'xEq(linDP)':>10s} {'xEq(wLinDP)':>11s}")
    for r in csv_rows:
        def fmt_v(m, with_se=True):
            if r[f"{m}_cap"]:
                return "capped"
            x = r[f"{m}_xi"]
            se = r[f"{m}_se"]
            if not math.isfinite(x):
                return "nan"
            return f"{x:5.2f}+-{se:4.2f}" if with_se else f"{x:6.2f}"
        def fmt_r(m):
            v = r.get(f"ratio_{m}_eq", float("nan"))
            return f"{v:6.2f}x" if math.isfinite(v) else "   --  "
        tag = f"{r['dataset']}/{r['label']}"
        print(f"{tag:36s} {fmt_v('log_dp_sub'):>13s} {fmt_v('lin_dp_sub'):>13s} {fmt_v('wlog_dp_sub'):>13s} "
              f"{fmt_v('wlin_dp_sub'):>13s} {fmt_v('lin_oz_sub'):>13s} | "
              f"{fmt_r('log_dp_sub'):>10s} {fmt_r('lin_dp_sub'):>10s} {fmt_r('wlin_dp_sub'):>11s}")


if __name__ == "__main__":
    main()
