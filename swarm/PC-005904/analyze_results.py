#!/usr/bin/env python3
"""
Post-processing and quantitative analysis script for PC-005904.
Reads exp1_validation.json, exp2_acp2026_audit.csv, exp3a_bin_maps.csv, and exp3b_sdm1d_maps.csv,
computes exact convergence metrics, ACP 2026 7-level audit tables, 2x2 factorial interaction
decompositions, and regime-crossover curves eps_*(M_gccn, Na, LWP), and saves summary_metrics.json.
"""

import os
import sys
import json
import math
import numpy as np
import pandas as pd
from scipy import stats

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)
from solvers import gccn_retained_mass_fraction


def _capped_tq1_mean_from_row(row, horizon_s=3600.0):
    """Exact 1-hour-restricted mean min(t_q1, horizon_s) from ensemble crossing stats."""
    n = int(row["n_ens"])
    k = int(row["t_q1_n"])
    if k <= 0:
        return float(horizon_s)
    if k >= n:
        return float(row["t_q1_mean"])
    return float((k * float(row["t_q1_mean"]) + (n - k) * horizon_s) / n)


def _capped_val(val, horizon_s=3600.0):
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return float(horizon_s)
    return float(min(val, horizon_s))


def interp_crossover_eps(df_sub, metric, target_val, decreasing=True):
    """
    Find dissipation rate eps_* (cm^2/s^3) where Y(eps, Mg=0) == target_val
    using monotone log(1+eps) interpolation along the eps grid.
    Returns (eps_star, status_str).
    """
    d0 = df_sub[df_sub["M_gccn"] == 0.0].sort_values("eps_cgs")
    eps_arr = d0["eps_cgs"].to_numpy(dtype=np.float64)
    y_arr = d0[metric].to_numpy(dtype=np.float64)
    if math.isnan(target_val):
        return float("nan"), "target_nan"
    # Replace NaN onset times (never reached within 3600s) with sentinel 4000s for crossing check
    y_eff = np.where(np.isnan(y_arr), 4000.0 if decreasing else 0.0, y_arr)

    if decreasing:
        if y_eff[0] <= target_val:
            return 0.0, "below_min"
        if np.min(y_eff) > target_val:
            return float("nan"), ">400"
        for i in range(len(eps_arr) - 1):
            y0, y1 = y_eff[i], y_eff[i + 1]
            if y0 >= target_val >= y1 and y0 > y1:
                # If y0 is censored (>3600), interpolate only if both finite else report bracket
                if math.isnan(y_arr[i]) and not math.isnan(y_arr[i + 1]):
                    return float(eps_arr[i + 1]), f"bracket({eps_arr[i]:.0f}-{eps_arr[i+1]:.0f})"
                frac = (y0 - target_val) / (y0 - y1)
                # Interpolate in log(1 + eps) space for smooth positive spacing
                le = math.log(1.0 + eps_arr[i]) + frac * (math.log(1.0 + eps_arr[i + 1]) - math.log(1.0 + eps_arr[i]))
                return float(math.exp(le) - 1.0), "ok"
    else:
        if y_eff[0] >= target_val:
            return 0.0, "below_min"
        if np.max(y_eff) < target_val:
            return float("nan"), ">400"
        for i in range(len(eps_arr) - 1):
            y0, y1 = y_eff[i], y_eff[i + 1]
            if y0 <= target_val <= y1 and y1 > y0:
                frac = (target_val - y0) / (y1 - y0)
                le = math.log(1.0 + eps_arr[i]) + frac * (math.log(1.0 + eps_arr[i + 1]) - math.log(1.0 + eps_arr[i]))
                return float(math.exp(le) - 1.0), "ok"
    return float("nan"), "no_crossing"


def factorial_decomp(y00, y10, y01, y11):
    """Exact 2x2 factorial decomposition: (0,0)=ctrl, (1,0)=turb, (0,1)=gccn, (1,1)=both."""
    if any(v is None or (isinstance(v, float) and math.isnan(v)) for v in (y00, y10, y01, y11)):
        return {"y00": y00, "y10": y10, "y01": y01, "y11": y11,
                "d_turb": None, "d_gccn": None, "d_both": None, "d_int": None, "I_ratio": None}
    dt = y10 - y00
    dg = y01 - y00
    db = y11 - y00
    di = db - dt - dg
    denom = abs(dt) + abs(dg)
    ir = di / denom if denom > 1e-15 else 0.0
    return {
        "y00": float(y00), "y10": float(y10), "y01": float(y01), "y11": float(y11),
        "d_turb": float(dt), "d_gccn": float(dg), "d_both": float(db),
        "d_int": float(di), "I_ratio": float(ir),
    }


def main():
    summary = {}

    # 1. Validation & Convergence Summary
    with open(os.path.join(DIR, "exp1_validation.json")) as f:
        exp1 = json.load(f)
    summary["exp1_validation"] = exp1

    print("=" * 80)
    print("1. VALIDATION & CONVERGENCE SUMMARY")
    print("=" * 80)
    print("Golovin Bin-SCE:")
    for r in exp1["golovin_bin"]:
        print(f"  N={r['n_bins']:3d}: dM/M={r['mass_rel_err']:.2e}, dN/N={r['number_rel_err']:.4f}, L2={r['spectrum_L2_err']:.4f}")
    print("Golovin SDM:")
    for r in exp1["golovin_sdm"]:
        print(f"  N_sd={r['N_sd']:5d}: dM/M={r['mass_rel_err_max']:.2e}, dN/N={r['number_rel_err_mean']:.4f}, L2={r['spectrum_L2_err_mean']:.4f}")
    print("eps->0 limit:", exp1["eps_zero_limit"])

    print("\nBin-SCE Convergence (Na=100, Mg=1, eps=50):")
    for r in exp1["bin_convergence"]:
        print(f"  {r['sweep']:6s} N={r['n_bins']:3d} dt={r['dt']:.2f}: t_q1={r['t_q1']} t_q40={r['t_q40']} t_Z={r['t_Zdrz']} N25(1200)={r['N25_at_1200s_L']:.2f}/L qf={r['q_frac_final']:.4f}")

    print("\n1D-SDM Convergence (Na=50, Mg=3, eps=50):")
    for r in exp1["sdm_convergence"]:
        print(f"  {r['sweep']:5s}={str(r['param']):6s} (n={r['n_ens']}): t_q1={r['t_q1_mean']:.1f}+/-{r['t_q1_sem']:.1f}s | N25(1200)={r['N25_at_1200s_L_mean']:.1f}+/-{r['N25_at_1200s_L_sem']:.1f}/L | rain={r['rain_final_mm_mean']:.4f}+/-{r['rain_final_mm_sem']:.4f}mm")

    print("\n0D Bin-SCE vs 0D SDM Cross-Solver Agreement:")
    sdm_map = {r["case"]: r for r in exp1["cross_solver_sdm0d"]}
    cross_diffs = []
    for rb in exp1["cross_solver_bin"]:
        rs = sdm_map[rb["case"]]
        tq1_b = f"{rb['t_q1']:.1f}" if rb["t_q1"] is not None else "None"
        tq1_s = f"{rs['t_q1_mean']:.1f}+/-{rs['t_q1_sem']:.1f}" if not math.isnan(rs["t_q1_mean"]) else "None"
        dt_pct_bin = abs(rb["t_q1"] - rs["t_q1_mean"]) / rb["t_q1"] * 100.0
        dt_pct_sdm = abs(rb["t_q1"] - rs["t_q1_mean"]) / rs["t_q1_mean"] * 100.0
        dq_pct_bin = abs(rb["q_frac_final"] - rs["q_frac_final_mean"]) / rb["q_frac_final"] * 100.0
        dq_pct_sdm = abs(rb["q_frac_final"] - rs["q_frac_final_mean"]) / rs["q_frac_final_mean"] * 100.0
        cross_diffs.append({
            "case": rb["case"],
            "bin_t_q1": float(rb["t_q1"]), "sdm_t_q1_mean": float(rs["t_q1_mean"]),
            "rel_diff_t_q1_pct_bin": float(dt_pct_bin), "rel_diff_t_q1_pct_sdm": float(dt_pct_sdm),
            "bin_q_frac_final": float(rb["q_frac_final"]), "sdm_q_frac_final_mean": float(rs["q_frac_final_mean"]),
            "rel_diff_qf_pct_bin": float(dq_pct_bin), "rel_diff_qf_pct_sdm": float(dq_pct_sdm),
        })
        print(f"  {rb['case']:15s}: BIN t_q1={tq1_b:>7s} (diff={dt_pct_bin:4.2f}%) N25(1200)={rb['N25_at_1200s_L']:6.1f}/L qf={rb['q_frac_final']:.3f} (diff={dq_pct_bin:5.2f}%) | SDM t_q1={tq1_s:>12s} N25(1200)={rs['N25_at_1200s_L_mean']:6.1f}+/-{rs['N25_at_1200s_L_sem']:4.1f}/L qf={rs['q_frac_final_mean']:.3f}")
    summary["cross_solver_discrepancies"] = cross_diffs

    # 2. ACP 2026 Audit Summary
    df2 = pd.read_csv(os.path.join(DIR, "exp2_acp2026_audit.csv"))
    print("\n" + "=" * 80)
    print("2. ACP 2026 (MIFSUD ET AL.) 7-LEVEL KERNEL AUDIT IN 1D COLUMN SDM")
    print("=" * 80)
    for (reg, Mg), grp in df2.groupby(["regime", "M_gccn"]):
        print(f"\n  Regime={reg}, M_gccn={Mg} ug/m^3:")
        for _, r in grp.sort_values("kernel").iterrows():
            tq1 = f"{r['t_q1_mean']:.0f}+/-{r['t_q1_sem']:.0f}" if not math.isnan(r["t_q1_mean"]) else ">3600"
            print(f"    {r['kernel']:22s} (eps={r['eps_cgs']:3.0f}): rain={r['rain_final_mm_mean']:.4f}+/-{r['rain_final_mm_sem']:.4f}mm | t_q1={tq1:>10s}s | N25(1200)={r['N25_at_1200s_L_mean']:6.1f}+/-{r['N25_at_1200s_L_sem']:4.1f}/L | qf={r['q_frac_final_mean']:.3f}")

    # 3A. Bin-SCE Crossover Boundaries & Factorial Interactions
    df3a = pd.read_csv(os.path.join(DIR, "exp3a_bin_maps.csv"))
    core = df3a[df3a["study"] == "core_map"]
    print("\n" + "=" * 80)
    print("3A. BIN-SCE REGIME CROSSOVER BOUNDARIES eps_*(M_gccn) [cm^2/s^3]")
    print("=" * 80)
    crossovers = []
    for reg in ["Clean_Thick_Sc", "Moderate_Thick_Sc", "Polluted_Thick_Sc", "Thin_LowLWP_Sc"]:
        sub = core[core["regime"] == reg]
        print(f"\n  Regime: {reg} (LWC_peak={sub['lwc_peak_gm3'].mean():.3f} g/m^3)")
        for Mg in [0.1, 0.5, 1.0, 3.0, 10.0, 30.0]:
            row_g = sub[(sub["eps_cgs"] == 0.0) & (sub["M_gccn"] == Mg)].iloc[0]
            e_q1, s_q1 = interp_crossover_eps(sub, "t_q1", row_g["t_q1"], decreasing=True)
            e_q40, s_q40 = interp_crossover_eps(sub, "t_q40", row_g["t_q40"], decreasing=True)
            e_n25, s_n25 = interp_crossover_eps(sub, "N25_at_1200s_L", row_g["N25_at_1200s_L"], decreasing=False)
            e_n25p, s_n25p = interp_crossover_eps(sub, "N25_peak_L", row_g["N25_peak_L"], decreasing=False)
            e_qf, s_qf = interp_crossover_eps(sub, "q_frac_final", row_g["q_frac_final"], decreasing=False)
            crossovers.append({
                "regime": reg, "kernel": "Turb_Full_WG", "M_gccn": Mg,
                "gccn_t_q1": None if math.isnan(row_g["t_q1"]) else float(row_g["t_q1"]),
                "gccn_N25_1200": float(row_g["N25_at_1200s_L"]),
                "gccn_qf": float(row_g["q_frac_final"]),
                "eps_star_tq1": None if math.isnan(e_q1) else float(e_q1), "status_tq1": s_q1,
                "eps_star_tq40": None if math.isnan(e_q40) else float(e_q40), "status_tq40": s_q40,
                "eps_star_N25_1200": None if math.isnan(e_n25) else float(e_n25), "status_N25_1200": s_n25,
                "eps_star_N25_peak": None if math.isnan(e_n25p) else float(e_n25p), "status_N25_peak": s_n25p,
                "eps_star_qf": None if math.isnan(e_qf) else float(e_qf), "status_qf": s_qf,
            })
            fmt = lambda v, s: f"{v:6.1f}" if not math.isnan(v) else f"{s:>6s}"
            print(f"    Mg={Mg:4.1f}: GCCN t_q1={str(round(row_g['t_q1'],1)) if not math.isnan(row_g['t_q1']) else '>3600':>6s}s, N25(1200)={row_g['N25_at_1200s_L']:5.1f}/L -> eps*(t_q1)={fmt(e_q1,s_q1)} | eps*(t_q40)={fmt(e_q40,s_q40)} | eps*(N25_1200)={fmt(e_n25,s_n25)} | eps*(qf)={fmt(e_qf,s_qf)}")

    # Bracket crossovers for Turb_Geom_Only and Turb_Full_WG_Sqrt
    print("\n  Collision-Efficiency Parameterization Bracket on eps_*(t_q1) & eps_*(N25_1200):")
    br_df = df3a[df3a["study"] == "eff_bracket"]
    for reg in ["Clean_Thick_Sc", "Moderate_Thick_Sc"]:
        sub_core = core[core["regime"] == reg]
        for kname in ["Turb_Geom_Only", "Turb_Full_WG_Sqrt"]:
            sub_k = pd.concat([sub_core[sub_core["eps_cgs"] == 0.0], br_df[(br_df["regime"] == reg) & (br_df["kernel"] == kname)]], ignore_index=True)
            for Mg in [0.5, 3.0, 10.0]:
                row_g = sub_core[(sub_core["eps_cgs"] == 0.0) & (sub_core["M_gccn"] == Mg)].iloc[0]
                e_q1, s_q1 = interp_crossover_eps(sub_k, "t_q1", row_g["t_q1"], decreasing=True)
                e_n25, s_n25 = interp_crossover_eps(sub_k, "N25_at_1200s_L", row_g["N25_at_1200s_L"], decreasing=False)
                crossovers.append({
                    "regime": reg, "kernel": kname, "M_gccn": Mg,
                    "eps_star_tq1": None if math.isnan(e_q1) else float(e_q1), "status_tq1": s_q1,
                    "eps_star_N25_1200": None if math.isnan(e_n25) else float(e_n25), "status_N25_1200": s_n25,
                })
                fmt = lambda v, s: f"{v:6.1f}" if not math.isnan(v) else f"{s:>6s}"
                print(f"    {reg:18s} {kname:18s} Mg={Mg:4.1f}: eps*(t_q1)={fmt(e_q1,s_q1)} | eps*(N25_1200)={fmt(e_n25,s_n25)}")
    summary["crossovers"] = crossovers

    # Factorial Decompositions in Bin-SCE & 1D-SDM
    print("\n" + "=" * 80)
    print("3B. EXACT 2x2 FACTORIAL INTERACTION DECOMPOSITIONS")
    print("=" * 80)
    fact_bin = []
    neg_bin_uncensored = []
    for reg in ["Clean_Thick_Sc", "Moderate_Thick_Sc", "Polluted_Thick_Sc", "Thin_LowLWP_Sc"]:
        sub = core[core["regime"] == reg]
        eps_vals = sorted([float(e) for e in sub["eps_cgs"].unique() if e > 0.0])
        mg_vals = sorted([float(m) for m in sub["M_gccn"].unique() if m > 0.0])
        r00 = sub[(sub["eps_cgs"] == 0.0) & (sub["M_gccn"] == 0.0)].iloc[0]
        for eps_cgs in eps_vals:
            for Mg in mg_vals:
                r10 = sub[(sub["eps_cgs"] == eps_cgs) & (sub["M_gccn"] == 0.0)].iloc[0]
                r01 = sub[(sub["eps_cgs"] == 0.0) & (sub["M_gccn"] == Mg)].iloc[0]
                r11 = sub[(sub["eps_cgs"] == eps_cgs) & (sub["M_gccn"] == Mg)].iloc[0]
                f_tq1 = factorial_decomp(r00["t_q1"], r10["t_q1"], r01["t_q1"], r11["t_q1"])
                f_tq1_cap = factorial_decomp(
                    _capped_val(r00["t_q1"]), _capped_val(r10["t_q1"]),
                    _capped_val(r01["t_q1"]), _capped_val(r11["t_q1"])
                )
                f_n25 = factorial_decomp(r00["N25_at_1200s_L"], r10["N25_at_1200s_L"], r01["N25_at_1200s_L"], r11["N25_at_1200s_L"])
                f_qf = factorial_decomp(r00["q_frac_final"], r10["q_frac_final"], r01["q_frac_final"], r11["q_frac_final"])
                any_nc = any(pd.isna(r["t_q1"]) for r in (r00, r10, r01, r11))
                entry = {
                    "regime": reg, "eps_cgs": eps_cgs, "M_gccn": Mg,
                    "any_noncrossing": any_nc,
                    "t_q1": f_tq1, "t_q1_cap3600": f_tq1_cap,
                    "N25_1200": f_n25, "q_final": f_qf,
                }
                fact_bin.append(entry)
                if f_tq1["d_int"] is not None and f_tq1["d_int"] < 0.0:
                    neg_bin_uncensored.append({
                        "regime": reg, "eps_cgs": eps_cgs, "M_gccn": Mg,
                        "d_int_s": f_tq1["d_int"], "I_ratio": f_tq1["I_ratio"],
                    })
                if (eps_cgs in (50.0, 400.0) and Mg in (0.5, 3.0, 10.0)) or (reg == "Polluted_Thick_Sc" and eps_cgs == 100.0 and Mg == 0.1):
                    tstr = f"dt={f_tq1['d_turb']:+6.0f} dg={f_tq1['d_gccn']:+6.0f} dint={f_tq1['d_int']:+6.1f} (I={f_tq1['I_ratio']:+.2f})" if f_tq1["d_int"] is not None else f"cap3600: dt={f_tq1_cap['d_turb']:+5.0f} dg={f_tq1_cap['d_gccn']:+5.0f} dint={f_tq1_cap['d_int']:+5.0f}"
                    print(f"  BIN {reg:17s} eps={eps_cgs:3.0f} Mg={Mg:4.1f} | t_q1: {tstr:44s} | N25: dt={f_n25['d_turb']:+6.1f} dg={f_n25['d_gccn']:+5.1f} dint={f_n25['d_int']:+6.1f} | qf: dint={f_qf['d_int']:+.3f}")
    summary["factorial_bin"] = fact_bin
    summary["factorial_bin_uncensored_negative_tq1"] = neg_bin_uncensored
    print(f"  Uncensored 0D Bin-SCE negative t_q1 interactions ({len(neg_bin_uncensored)} of {sum(1 for x in fact_bin if not x['any_noncrossing'])}):",
          [(x["regime"], x["eps_cgs"], x["M_gccn"], round(x["d_int_s"], 2)) for x in neg_bin_uncensored])

    # 1D-SDM Interaction Maps & Rainfall Crossovers
    df3b = pd.read_csv(os.path.join(DIR, "exp3b_sdm1d_maps.csv"))
    print("\n--- 1D Column SDM (with Sedimentation) Factorial & Rain Crossovers ---")
    fact_sdm = []
    for reg in ["Clean_Thick_Sc", "Moderate_Thick_Sc", "Polluted_Thick_Sc", "Thin_LowLWP_Sc"]:
        sub = df3b[df3b["regime"] == reg]
        eps_avail = sorted(sub["eps_cgs"].unique())
        mg_avail = sorted(sub["M_gccn"].unique())
        for eps_cgs in [e for e in eps_avail if e > 0]:
            for Mg in [m for m in mg_avail if m > 0]:
                r00 = sub[(sub["eps_cgs"] == 0.0) & (sub["M_gccn"] == 0.0)].iloc[0]
                r10 = sub[(sub["eps_cgs"] == eps_cgs) & (sub["M_gccn"] == 0.0)].iloc[0]
                r01 = sub[(sub["eps_cgs"] == 0.0) & (sub["M_gccn"] == Mg)].iloc[0]
                r11 = sub[(sub["eps_cgs"] == eps_cgs) & (sub["M_gccn"] == Mg)].iloc[0]
                cross_counts = [f"{int(r['t_q1_n'])}/{int(r['n_ens'])}" for r in (r00, r10, r01, r11)]
                any_nc = any(int(r["t_q1_n"]) < int(r["n_ens"]) for r in (r00, r10, r01, r11))
                f_tq1 = factorial_decomp(r00["t_q1_mean"], r10["t_q1_mean"], r01["t_q1_mean"], r11["t_q1_mean"])
                f_tq1_cap = factorial_decomp(
                    _capped_tq1_mean_from_row(r00), _capped_tq1_mean_from_row(r10),
                    _capped_tq1_mean_from_row(r01), _capped_tq1_mean_from_row(r11)
                )
                f_n25 = factorial_decomp(r00["N25_at_1200s_L_mean"], r10["N25_at_1200s_L_mean"], r01["N25_at_1200s_L_mean"], r11["N25_at_1200s_L_mean"])
                f_rain = factorial_decomp(r00["rain_final_mm_mean"], r10["rain_final_mm_mean"], r01["rain_final_mm_mean"], r11["rain_final_mm_mean"])
                fact_sdm.append({
                    "regime": reg, "eps_cgs": eps_cgs, "M_gccn": Mg,
                    "t_q1_cross_counts": cross_counts, "any_noncrossing": any_nc,
                    "t_q1": f_tq1, "t_q1_cap3600": f_tq1_cap,
                    "N25_1200": f_n25, "rain_mm": f_rain,
                })
                if eps_cgs in (50.0, 100.0, 400.0) and Mg in (0.5, 3.0, 10.0):
                    flag = f"[cross={','.join(cross_counts)}]" if any_nc else "[all 5/5]"
                    tstr = f"cap3600 dt={f_tq1_cap['d_turb']:+6.0f} dg={f_tq1_cap['d_gccn']:+6.0f} dint={f_tq1_cap['d_int']:+6.0f}"
                    print(f"  SDM {reg:17s} eps={eps_cgs:3.0f} Mg={Mg:4.1f} {flag:22s} | {tstr} | rain dint={f_rain['d_int']:+.4f}")
    summary["factorial_sdm1d"] = fact_sdm

    # Pinsky, De_dry, and R_lambda summaries
    print("\n" + "=" * 80)
    print("3C. SENSITIVITY SUMMARIES (Pinsky Sc/Cb, De_dry, R_lambda)")
    print("=" * 80)
    print("Pinsky-Khain-Shapiro discrete regime bracket (Bin-SCE):")
    for _, r in df3a[df3a["study"] == "pinsky_bracket"].iterrows():
        tq1 = f"{r['t_q1']:.1f}" if not math.isnan(r["t_q1"]) else ">3600"
        print(f"  {r['regime']:18s} {r['kernel']:17s} Mg={r['M_gccn']:4.1f}: t_q1={tq1:>6s}s N25(1200)={r['N25_at_1200s_L']:6.1f}/L qf={r['q_frac_final']:.3f}")

    print("\nDe_dry sensitivity at fixed nominal input M_gccn (Moderate_Thick_Sc, Bin-SCE, D_d <= 40 um):")
    de_ret_summary = []
    for _, r in df3a[(df3a["study"] == "De_dry_sweep") & (df3a["eps_cgs"].isin([0.0, 50.0, 400.0]))].iterrows():
        tq1 = f"{r['t_q1']:.1f}" if not math.isnan(r["t_q1"]) else ">3600"
        f_ret = gccn_retained_mass_fraction(float(r["De_dry_um"]), 2.0, 40.0)
        m_ret = float(r["M_gccn"]) * f_ret
        if r["eps_cgs"] == 0.0:
            de_ret_summary.append({
                "M_nominal_ug_m3": float(r["M_gccn"]), "De_dry_um": float(r["De_dry_um"]),
                "retained_frac_below_40um": float(f_ret), "M_retained_below_40um_ug_m3": float(m_ret),
                "t_q1_s": None if math.isnan(r["t_q1"]) else float(r["t_q1"]),
                "N25_1200_L": float(r["N25_at_1200s_L"]), "q_frac_final": float(r["q_frac_final"]),
            })
        print(f"  Mg_nom={r['M_gccn']:3.1f} (M_ret={m_ret:4.2f}, {f_ret*100:5.1f}%) De={r['De_dry_um']:3.1f}um eps={r['eps_cgs']:3.0f}: t_q1={tq1:>6s}s N25(1200)={r['N25_at_1200s_L']:6.1f}/L qf={r['q_frac_final']:.3f}")
    summary["de_dry_retained_mass_eps0"] = de_ret_summary

    print("\nR_lambda sensitivity (Moderate_Thick_Sc, Bin-SCE):")
    for _, r in df3a[df3a["study"] == "R_lambda_sweep"].iterrows():
        tq1 = f"{r['t_q1']:.1f}" if not math.isnan(r["t_q1"]) else ">3600"
        print(f"  R_l={r['R_l']:6.1f} eps={r['eps_cgs']:3.0f} Mg={r['M_gccn']:3.1f}: t_q1={tq1:>6s}s N25(1200)={r['N25_at_1200s_L']:6.1f}/L qf={r['q_frac_final']:.3f}")

    # 4. Experiment 4: Equal-Size (a2/a1 in (0.9, 1.0]) Sensitivity, 1D Pinsky, n=15 Precision & Pair-Ratio Audit
    exp4a_path = os.path.join(DIR, "exp4_eqsize_and_1d_schemes.csv")
    exp4b_raw_path = os.path.join(DIR, "exp4_headline_n15_raw.csv")
    exp4b_sum_path = os.path.join(DIR, "exp4_headline_n15_summary.csv")
    exp4c_path = os.path.join(DIR, "exp4_bin_eqsize_maps.csv")
    exp4d_path = os.path.join(DIR, "exp4_diagnostics.json")

    if os.path.isfile(exp4a_path):
        print("\n" + "=" * 80)
        print("4. EQUAL-SIZE (a2/a1 in (0.9, 1.0]) SENSITIVITY, 1D PINSKY & n=15 PRECISION CHECK")
        print("=" * 80)
        df4a = pd.read_csv(exp4a_path)
        df4b_raw = pd.read_csv(exp4b_raw_path)
        df4b_sum = pd.read_csv(exp4b_sum_path)
        df4c = pd.read_csv(exp4c_path)
        with open(exp4d_path) as f:
            diag4 = json.load(f)

        # 4A: 1D scheme comparison at eps=50 (plus Pinsky_Sc_eps10 and Pinsky_Cb_eps100)
        exp4_1d_table = []
        for reg in ["Clean_Thick_Sc", "Moderate_Thick_Sc"]:
            print(f"\n  1D SDM Scheme Sensitivity — {reg} (seeds 2000..2004, n=5):")
            sub4 = df4a[(df4a["regime"] == reg) & (df4a["M_gccn"] == 0.0)].sort_values(["eps_cgs", "kernel"])
            for _, r in sub4.iterrows():
                tq1 = f"{r['t_q1_mean']:.0f}+/-{r['t_q1_sem']:.0f}" if not math.isnan(r["t_q1_mean"]) else ">3600"
                print(f"    {r['kernel']:18s} eps={r['eps_cgs']:3.0f} (lut{int(r['n_lut']):4d}): rain={r['rain_final_mm_mean']:.4f}+/-{r['rain_final_mm_sem']:.4f}mm | t_q1={tq1:>10s}s | N25(1200)={r['N25_at_1200s_L_mean']:5.1f} | N25_pk={r['N25_peak_L_mean']:5.1f}/L")
                exp4_1d_table.append({
                    "regime": reg, "M_gccn": float(r["M_gccn"]), "kernel": r["kernel"],
                    "eps_cgs": float(r["eps_cgs"]), "n_lut": int(r["n_lut"]), "n_ens": int(r["n_ens"]),
                    "rain_mean_mm": float(r["rain_final_mm_mean"]), "rain_sem_mm": float(r["rain_final_mm_sem"]),
                    "t_q1_mean_s": None if math.isnan(r["t_q1_mean"]) else float(r["t_q1_mean"]),
                    "t_q1_sem_s": None if math.isnan(r["t_q1_sem"]) else float(r["t_q1_sem"]),
                    "N25_1200_mean_L": float(r["N25_at_1200s_L_mean"]), "N25_1200_sem_L": float(r["N25_at_1200s_L_sem"]),
                    "N25_peak_mean_L": float(r["N25_peak_L_mean"]), "N25_peak_sem_L": float(r["N25_peak_L_sem"]),
                    "q_frac_final_mean": float(r["q_frac_final_mean"]),
                })

        # 4B: Extended ensemble (n=15) & Welch t-tests
        welch_tests = []
        print("\n  Headline Welch t-tests (n=5 seeds 2000..2004 vs n=15 seeds 2000..2014):")
        for reg in ["Clean_Thick_Sc", "Moderate_Thick_Sc"]:
            for label, sub in [
                ("n5_2000_2004", df4b_raw[(df4b_raw["regime"] == reg) & (df4b_raw["seed"] < 2005)]),
                ("n15_2000_2014", df4b_raw[df4b_raw["regime"] == reg]),
            ]:
                def _arr(k, mg):
                    return sub[(sub["kernel"] == k) & (sub["M_gccn"] == mg)]["rain_final_mm"].to_numpy(dtype=np.float64)
                g0 = _arr("4_Grav_Hall", 0.0)
                g10 = _arr("4_Grav_Hall", 10.0)
                ay = _arr("5_Turb_Ayala_Hall50", 0.0)
                c09 = _arr("WG_cap09", 0.0)
                fwg = _arr("6_Turb_FullWG", 0.0)
                psc = _arr("Pinsky_Sc_eps50", 0.0)
                comp_list = [
                    ("GCCN10_vs_Ctrl", g10, g0),
                    ("Ayala50_vs_Ctrl", ay, g0),
                    ("Ayala50_vs_GCCN10", ay, g10),
                    ("WG_cap09_vs_Ctrl", c09, g0),
                    ("WG_cap09_vs_GCCN10", c09, g10),
                    ("FullWG_vs_GCCN10", fwg, g10),
                    ("FullWG_vs_WG_cap09", fwg, c09),
                ]
                if len(psc) >= 2:
                    comp_list.extend([
                        ("PinskySc50_vs_Ctrl", psc, g0),
                        ("PinskySc50_vs_GCCN10", psc, g10),
                    ])
                for pname, a, b in comp_list:
                    t_stat, p_val = stats.ttest_ind(a, b, equal_var=False)
                    diff = float(np.mean(a) - np.mean(b))
                    se = float(math.sqrt(np.var(a, ddof=1) / len(a) + np.var(b, ddof=1) / len(b)))
                    welch_tests.append({
                        "regime": reg, "ensemble": label, "comparison": pname,
                        "mean_a_mm": float(np.mean(a)), "sem_a_mm": float(np.std(a, ddof=1) / math.sqrt(len(a))),
                        "mean_b_mm": float(np.mean(b)), "sem_b_mm": float(np.std(b, ddof=1) / math.sqrt(len(b))),
                        "diff_mm": diff, "diff_sem_mm": se,
                        "ratio_a_over_b": float(np.mean(a) / np.mean(b)),
                        "welch_t": float(t_stat), "welch_p": float(p_val),
                    })
                    print(f"    {reg:17s} {label:13s} {pname:20s}: {np.mean(a):.4f} vs {np.mean(b):.4f} ({np.mean(a)/np.mean(b):.2f}x, t={t_stat:+.2f}, p={p_val:.4g})")

        # 4C: 0D Bin-SCE equal-size crossovers & 1D SDM crossovers across schemes
        eq_bin_crossovers = []
        for reg in ["Clean_Thick_Sc", "Moderate_Thick_Sc"]:
            sub0 = core[(core["regime"] == reg) & (core["eps_cgs"] == 0.0)]
            for kname in ["WG_log_09_10", "WG_narrow95", "WG_narrow98", "WG_cap09", "WG_sqrt_cap09"]:
                sub_k = pd.concat([sub0, df4c[(df4c["regime"] == reg) & (df4c["kernel"] == kname)]], ignore_index=True)
                for Mg in [0.5, 3.0, 10.0]:
                    rg = sub0[sub0["M_gccn"] == Mg].iloc[0]
                    e_q1, s_q1 = interp_crossover_eps(sub_k, "t_q1", rg["t_q1"], decreasing=True)
                    e_n25, s_n25 = interp_crossover_eps(sub_k, "N25_at_1200s_L", rg["N25_at_1200s_L"], decreasing=False)
                    e_qf, s_qf = interp_crossover_eps(sub_k, "q_frac_final", rg["q_frac_final"], decreasing=False)
                    eq_bin_crossovers.append({
                        "regime": reg, "kernel": kname, "M_gccn": Mg,
                        "eps_star_tq1": None if math.isnan(e_q1) else float(e_q1), "status_tq1": s_q1,
                        "eps_star_N25_1200": None if math.isnan(e_n25) else float(e_n25), "status_N25_1200": s_n25,
                        "eps_star_qf": None if math.isnan(e_qf) else float(e_qf), "status_qf": s_qf,
                    })

        sdm1d_crossovers = []
        for reg in ["Clean_Thick_Sc", "Moderate_Thick_Sc"]:
            r0_all = df3b[(df3b["regime"] == reg) & (df3b["eps_cgs"] == 0.0)]
            s_fwg = pd.concat([r0_all[r0_all["M_gccn"] == 0.0], df3b[(df3b["regime"] == reg) & (df3b["M_gccn"] == 0.0) & (df3b["eps_cgs"] > 0)]], ignore_index=True)
            s_c09 = pd.concat([r0_all[r0_all["M_gccn"] == 0.0], df4a[(df4a["regime"] == reg) & (df4a["M_gccn"] == 0.0) & (df4a["kernel"] == "WG_cap09")]], ignore_index=True)
            ay50 = df2[(df2["regime"] == reg) & (df2["M_gccn"] == 0.0) & (df2["kernel"] == "5_Turb_Ayala_Hall50")]
            s_ay = pd.concat([r0_all[r0_all["M_gccn"] == 0.0], ay50, df4a[(df4a["regime"] == reg) & (df4a["M_gccn"] == 0.0) & (df4a["kernel"] == "5_Turb_Ayala_Hall")]], ignore_index=True)
            for Mg in [0.5, 3.0, 10.0]:
                rg = r0_all[r0_all["M_gccn"] == Mg].iloc[0]
                for sname, sdf in [("Turb_Full_WG", s_fwg), ("WG_cap09", s_c09), ("Turb_Ayala_Hall", s_ay)]:
                    er, sr = interp_crossover_eps(sdf, "rain_final_mm_mean", rg["rain_final_mm_mean"], decreasing=False)
                    et, st = interp_crossover_eps(sdf, "t_q1_mean", rg["t_q1_mean"], decreasing=True)
                    en, sn = interp_crossover_eps(sdf, "N25_at_1200s_L_mean", rg["N25_at_1200s_L_mean"], decreasing=False)
                    sdm1d_crossovers.append({
                        "regime": reg, "kernel": sname, "M_gccn": Mg,
                        "eps_star_rain": None if math.isnan(er) else float(er), "status_rain": sr,
                        "eps_star_tq1": None if math.isnan(et) else float(et), "status_tq1": st,
                        "eps_star_N25_1200": None if math.isnan(en) else float(en), "status_N25_1200": sn,
                    })

        # 1D WG_cap09 factorial interactions (with non-crossing flags & common 1-h restriction)
        fact_sdm_cap09 = []
        ext_path = os.path.join(DIR, "exp4_extended_checks.csv")
        df4_ext = pd.read_csv(ext_path) if os.path.isfile(ext_path) else pd.DataFrame()
        for reg, eps_list, mg_list, src_df in [
            ("Clean_Thick_Sc", [50.0], [3.0, 10.0], df4a),
            ("Moderate_Thick_Sc", [50.0, 100.0], [0.5, 3.0, 10.0], df4a),
            ("Thin_LowLWP_Sc", [400.0], [10.0], df4_ext),
        ]:
            if len(src_df) == 0:
                continue
            r0_all = df3b[(df3b["regime"] == reg) & (df3b["eps_cgs"] == 0.0)]
            for eps_cgs in eps_list:
                for Mg in mg_list:
                    sub11 = src_df[(src_df["regime"] == reg) & (src_df["kernel"] == "WG_cap09") & (src_df["eps_cgs"] == eps_cgs) & (src_df["M_gccn"] == Mg)]
                    if len(sub11) == 0:
                        continue
                    r00 = r0_all[r0_all["M_gccn"] == 0.0].iloc[0]
                    r01 = r0_all[r0_all["M_gccn"] == Mg].iloc[0]
                    r10 = src_df[(src_df["regime"] == reg) & (src_df["kernel"] == "WG_cap09") & (src_df["eps_cgs"] == eps_cgs) & (src_df["M_gccn"] == 0.0)].iloc[0]
                    r11 = sub11.iloc[0]
                    cross_counts = [f"{int(r['t_q1_n'])}/{int(r['n_ens'])}" for r in (r00, r10, r01, r11)]
                    any_nc = any(int(r["t_q1_n"]) < int(r["n_ens"]) for r in (r00, r10, r01, r11))
                    fact_sdm_cap09.append({
                        "regime": reg, "kernel": "WG_cap09", "eps_cgs": eps_cgs, "M_gccn": Mg,
                        "t_q1_cross_counts": cross_counts, "any_noncrossing": any_nc,
                        "t_q1": factorial_decomp(r00["t_q1_mean"], r10["t_q1_mean"], r01["t_q1_mean"], r11["t_q1_mean"]),
                        "t_q1_cap3600": factorial_decomp(
                            _capped_tq1_mean_from_row(r00), _capped_tq1_mean_from_row(r10),
                            _capped_tq1_mean_from_row(r01), _capped_tq1_mean_from_row(r11)
                        ),
                        "N25_1200": factorial_decomp(r00["N25_at_1200s_L_mean"], r10["N25_at_1200s_L_mean"], r01["N25_at_1200s_L_mean"], r11["N25_at_1200s_L_mean"]),
                        "rain_mm": factorial_decomp(r00["rain_final_mm_mean"], r10["rain_final_mm_mean"], r01["rain_final_mm_mean"], r11["rain_final_mm_mean"]),
                    })

        summary["exp4_sensitivity"] = {
            "sdm1d_scheme_table": exp4_1d_table,
            "headline_n15_summary": df4b_sum.to_dict(orient="records"),
            "headline_welch_tests": welch_tests,
            "bin_eqsize_crossovers": eq_bin_crossovers,
            "sdm1d_crossovers": sdm1d_crossovers,
            "factorial_sdm1d_cap09": fact_sdm_cap09,
            "spectrum_pair_breakdown_t860": [e for e in diag4["spectrum_pair_breakdown"] if e["t_s"] == 860.0],
        }
        blend_path = os.path.join(DIR, "exp4_eqsize_blend_curve.csv")
        if os.path.isfile(blend_path):
            summary["exp4_sensitivity"]["eqsize_blend_curve"] = pd.read_csv(blend_path).to_dict(orient="records")
        if os.path.isfile(ext_path):
            summary["exp4_sensitivity"]["extended_checks"] = df4_ext.to_dict(orient="records")

    exp5_path = os.path.join(DIR, "exp5_revision_checks.json")
    if os.path.isfile(exp5_path):
        with open(exp5_path) as f:
            summary["exp5_revision_checks"] = json.load(f)

    with open(os.path.join(DIR, "summary_metrics.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved summary_metrics.json cleanly.")


if __name__ == "__main__":
    main()
