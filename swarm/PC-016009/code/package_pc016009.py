#!/usr/bin/env python3
"""Extract compact CSV time series, summary stats, and 5 publication-grade figures for PC-016009.

Can run in two modes:
  1. With --runs-dir pointing to raw cGENIE run directories: extracts/updates CSVs
     from any completed runs present, then rebuilds summary.json and all figures.
  2. Offline (no raw runs present): rebuilds summary.json and all figures directly
     from the CSV files already stored in <out-dir>/data/.
"""
import argparse
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, THIS_DIR)
import cgenie_runner as cg


CSV_HEADER = (
    "yr,pac_min_Sv,pac_max_Sv,atl_min_Sv,atl_max_Sv,j_max,k_max,"
    "T_NH_C,T_SH_C,GMST_C,NH_ice_vol_m3,NH_ice_area_m2,"
    "fw_glob_Sv,fw_atl_Sv,fx_glob_PW,fx_atl_PW"
)


def load_bundle(runs_dir, name):
    d = os.path.join(runs_dir, name)
    if not os.path.isdir(d) or not os.path.exists(os.path.join(d, "goldstein", "rst.opsit")):
        return None
    ops = cg.load_opsit(d)
    air = cg.load_airt(d)
    sic = cg.load_sic(d)
    areas, flx = cg.load_flux(d)
    if len(ops) < 2 or len(air) < 2 or len(sic) < 2 or len(flx) < 2:
        return None
    t = ops[:, 0]

    def align(arr):
        out = np.empty((len(t), arr.shape[1]))
        out[:, 0] = t
        for c in range(1, arr.shape[1]):
            out[:, c] = np.interp(t, arr[:, 0], arr[:, c])
        return out

    return dict(name=name, ops=ops, air=align(air), sic=align(sic), flx=align(flx), areas=areas)


def concat_bundles(*bundles):
    valid = [b for b in bundles if b is not None]
    if not valid:
        return None
    acc = {k: valid[0][k].copy() for k in ("ops", "air", "sic", "flx")}
    acc["areas"] = valid[0]["areas"]
    acc["name"] = valid[0]["name"]
    for b in valid[1:]:
        offset = acc["ops"][-1, 0]
        for k in ("ops", "air", "sic", "flx"):
            part = b[k].copy()
            part[:, 0] += offset
            acc[k] = np.vstack([acc[k], part])
        acc["name"] += "+" + b["name"]
    return acc


def save_csv(b, path):
    if b is None:
        return
    gmst = 0.5 * (b["air"][:, 1] + b["air"][:, 2])
    mat = np.column_stack([
        b["ops"][:, 0], b["ops"][:, 1], b["ops"][:, 2], b["ops"][:, 3], b["ops"][:, 4],
        b["ops"][:, 5], b["ops"][:, 6],
        b["air"][:, 1], b["air"][:, 2], gmst,
        b["sic"][:, 1], b["sic"][:, 3],
        b["flx"][:, 1], b["flx"][:, 2], b["flx"][:, 6], b["flx"][:, 7],
    ])
    np.savetxt(path, mat, delimiter=",", header=CSV_HEADER, comments="", fmt="%.6g")


def load_csv(path):
    arr = np.loadtxt(path, delimiter=",", skiprows=1)
    if arr.ndim == 1:
        arr = arr[None, :]
    return arr


def summarize_csv(arr):
    yr = arr[:, 0]
    amoc = arr[:, 4]
    amin = arr[:, 3]

    def cross_yr(thr):
        idx = np.where(amoc <= thr)[0]
        if len(idx) == 0:
            return None
        i = idx[0]
        if i == 0:
            return float(yr[0])
        f = (thr - amoc[i - 1]) / (amoc[i] - amoc[i - 1])
        return float(yr[i - 1] + f * (yr[i] - yr[i - 1]))

    return {
        "n_pts": int(len(yr)),
        "yr_start": float(yr[0]),
        "yr_end": float(yr[-1]),
        "amoc_first_Sv": float(amoc[0]),
        "amoc_min_Sv": float(np.min(amoc)),
        "amoc_end_Sv": float(amoc[-1]),
        "atl_min_end_Sv": float(amin[-1]),
        "j_end": int(round(arr[-1, 5])),
        "k_end": int(round(arr[-1, 6])),
        "T_NH_end_C": float(arr[-1, 7]),
        "T_SH_end_C": float(arr[-1, 8]),
        "GMST_end_C": float(arr[-1, 9]),
        "NH_ice_vol_end_1e12m3": float(arr[-1, 10] / 1e12),
        "NH_ice_area_end_1e12m2": float(arr[-1, 11] / 1e12),
        "fw_atl_end_Sv": float(arr[-1, 13]),
        "fx_atl_end_PW": float(arr[-1, 15]),
        "t_cross_10Sv": cross_yr(10.0),
        "t_cross_8Sv": cross_yr(8.0),
        "t_cross_6Sv": cross_yr(6.0),
        "t_cross_4Sv": cross_yr(4.0),
    }


def main():
    ap = argparse.ArgumentParser(description="Package PC-016009 CSVs, summary.json, and figures.")
    ap.add_argument("--runs-dir", default=os.path.abspath("runs"))
    ap.add_argument("--out-dir", default=os.path.abspath(os.path.join(THIS_DIR, "..")))
    args = ap.parse_args()

    data_out = os.path.join(args.out_dir, "data")
    fig_out = os.path.join(args.out_dir, "figures")
    os.makedirs(data_out, exist_ok=True)
    os.makedirs(fig_out, exist_ok=True)

    # 1. Extract any available raw cGENIE runs into data/*.csv
    raw_names = [
        "spin_pi", "spin_off",
        "co2_8x_fwf1", "co2_16x_fwf1", "co2_4x_fwf1_off",
        "test_4xco2", "test_4xco2_srm",
        "fwf_0p7_on", "fwf_0p7_on_long", "fwf_0p7_off", "fwf_0p7_off_ext", "fwf_0p7_4x",
        "fwf_0p65_on", "ctrl_0p65_on_ext", "ctrl_0p65_on_ext_3400", "ctrl_0p65_on_ext_5600",
        "fwf_0p65_off", "ctrl_0p65_off_ext",
        "fwf_0p65_2x", "ctrl_0p65_2x_ext", "fwf_0p65_3x",
        "fwf_0p65_4x", "ctrl_0p65_4x_ext",
        "fwf_0p4_on", "fwf_0p4_off",
        "srm_0p65_4x_eq", "srm_0p65_4x_eq_ext",
        "pc09_0p65_4x_tau0", "pc09_0p65_4x_co2step", "pc09_0p65_4x_tau500",
        "conv_0p65_4x_tau0_dt2", "conv_0p65_4x_tau0_dt2_ext",
        "diag_dt_atm_only", "diag_dt2_matchfwf", "diag_dt2_matchfwf_ext",
        "ramp_0p65_co2_slow_2x", "eq_0p65_2x_from_on",
    ]
    R = {k: load_bundle(args.runs_dir, k) for k in raw_names} if os.path.isdir(args.runs_dir) else {}

    extracted = {
        "spin_pi": R.get("spin_pi"),
        "spin_off": R.get("spin_off"),
        "fwf1_co2_4x": R.get("test_4xco2"),
        "fwf1_co2_4x_srm": R.get("test_4xco2_srm"),
        "fwf1_co2_8x": R.get("co2_8x_fwf1"),
        "fwf1_co2_16x": R.get("co2_16x_fwf1"),
        "fwf1_co2_4x_hosed": R.get("co2_4x_fwf1_off"),
        "fwf0p7_on": R.get("fwf_0p7_on"),
        "fwf0p7_on_long": R.get("fwf_0p7_on_long"),
        "fwf0p7_off": concat_bundles(R.get("fwf_0p7_off"), R.get("fwf_0p7_off_ext")),
        "fwf0p7_4x": R.get("fwf_0p7_4x"),
        "fwf0p65_on": concat_bundles(R.get("fwf_0p65_on"), R.get("ctrl_0p65_on_ext"))
        if R.get("ctrl_0p65_on_ext") is not None else None,
        "fwf0p65_on_long": concat_bundles(
            R.get("fwf_0p65_on"), R.get("ctrl_0p65_on_ext_3400"), R.get("ctrl_0p65_on_ext_5600")
        ) if R.get("ctrl_0p65_on_ext_3400") is not None else None,
        "fwf0p65_off": concat_bundles(R.get("fwf_0p65_off"), R.get("ctrl_0p65_off_ext"))
        if R.get("ctrl_0p65_off_ext") is not None else None,
        "fwf0p65_2x": concat_bundles(R.get("fwf_0p65_2x"), R.get("ctrl_0p65_2x_ext"))
        if R.get("ctrl_0p65_2x_ext") is not None else None,
        "fwf0p65_3x": R.get("fwf_0p65_3x"),
        "fwf0p65_4x_from_spinpi": concat_bundles(R.get("fwf_0p65_4x"), R.get("ctrl_0p65_4x_ext"))
        if R.get("ctrl_0p65_4x_ext") is not None else None,
        "fwf0p4_on": R.get("fwf_0p4_on"),
        "fwf0p4_off": R.get("fwf_0p4_off"),
        "srm_0p65_4x_eq": R.get("srm_0p65_4x_eq"),
        "srm_0p65_4x_eq_long": concat_bundles(R.get("srm_0p65_4x_eq"), R.get("srm_0p65_4x_eq_ext"))
        if R.get("srm_0p65_4x_eq_ext") is not None else None,
        "pc09_0p65_4x_tau0": R.get("pc09_0p65_4x_tau0"),
        "pc09_0p65_4x_co2step": R.get("pc09_0p65_4x_co2step"),
        "pc09_0p65_4x_tau500": R.get("pc09_0p65_4x_tau500"),
        "conv_0p65_4x_tau0_dt2": concat_bundles(
            R.get("conv_0p65_4x_tau0_dt2"), R.get("conv_0p65_4x_tau0_dt2_ext")
        ) if R.get("conv_0p65_4x_tau0_dt2") is not None else None,
        "diag_dt_atm_only": R.get("diag_dt_atm_only"),
        "diag_dt2_matchfwf": concat_bundles(
            R.get("diag_dt2_matchfwf"), R.get("diag_dt2_matchfwf_ext")
        ) if R.get("diag_dt2_matchfwf") is not None else None,
        "ramp_0p65_co2_slow_2x": R.get("ramp_0p65_co2_slow_2x"),
        "eq_0p65_2x_from_on": R.get("eq_0p65_2x_from_on"),
    }

    for k, b in extracted.items():
        if b is not None:
            save_csv(b, os.path.join(data_out, f"{k}.csv"))

    # 2. Load ALL CSVs in data_out (preserving original CSVs if not rerun) and build summary.json
    ordered_keys = [
        "spin_pi", "spin_off",
        "fwf1_co2_4x", "fwf1_co2_4x_srm", "fwf1_co2_8x", "fwf1_co2_16x", "fwf1_co2_4x_hosed",
        "fwf0p7_on", "fwf0p7_on_long", "fwf0p7_off", "fwf0p7_4x",
        "fwf0p65_on", "fwf0p65_on_long", "fwf0p65_off",
        "fwf0p4_on", "fwf0p4_off",
        "fwf0p65_2x", "fwf0p65_3x", "fwf0p65_4x_from_spinpi",
        "srm_0p65_4x_eq", "srm_0p65_4x_eq_long", "pc09_0p65_4x_tau0", "pc09_0p65_4x_co2step", "pc09_0p65_4x_tau500",
        "conv_0p65_4x_tau0_dt2", "diag_dt_atm_only", "diag_dt2_matchfwf",
        "ramp_0p65_co2_slow_2x", "eq_0p65_2x_from_on",
    ]
    # Add any extra CSVs in data_out
    for fn in sorted(os.listdir(data_out)):
        if fn.endswith(".csv"):
            k = fn[:-4]
            if k not in ordered_keys:
                ordered_keys.append(k)

    D = {}
    summary = {}
    for k in ordered_keys:
        p = os.path.join(data_out, f"{k}.csv")
        if os.path.exists(p):
            D[k] = load_csv(p)
            summary[k] = summarize_csv(D[k])

    with open(os.path.join(data_out, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # 3. Figures
    plt.rcParams.update({
        "font.size": 10, "axes.grid": True, "grid.alpha": 0.28,
        "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 160,
    })

    # FIG 1: scl_fwf regime map & multi-millennial ON/OFF trajectories at 278 ppm
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.5))
    ax = axes[0]
    on070_key = "fwf0p7_on_long" if "fwf0p7_on_long" in D else "fwf0p7_on"
    on065_key = "fwf0p65_on_long" if "fwf0p65_on_long" in D else "fwf0p65_on"
    lbl070 = f"scl_fwf=0.70 ON ({int(D[on070_key][-1,0]):,} yr)" if on070_key in D else "scl_fwf=0.70 ON"
    lbl065 = f"scl_fwf=0.65 ON ({int(D[on065_key][-1,0]):,} yr)" if on065_key in D else "scl_fwf=0.65 ON"
    for key, lbl, col, ls in [
        ("spin_pi", "scl_fwf=1.00 ON", "#1f77b4", "-"),
        ("spin_off", "scl_fwf=1.00 hosed→recovers", "#1f77b4", "--"),
        (on070_key, lbl070, "#2ca02c", "-"),
        ("fwf0p7_off", "scl_fwf=0.70 OFF (1,500 yr)", "#2ca02c", "--"),
        (on065_key, lbl065, "#d62728", "-"),
        ("fwf0p65_off", "scl_fwf=0.65 OFF (1,200 yr)", "#d62728", "--"),
        ("fwf0p4_on", "scl_fwf=0.40 ON (unstable)", "#9467bd", "-"),
        ("fwf0p4_off", "scl_fwf=0.40 OFF", "#9467bd", "--"),
    ]:
        if key in D:
            ax.plot(D[key][:, 0], D[key][:, 4], color=col, ls=ls, lw=1.9, label=lbl)
    ax.set_xlabel("Model year")
    ax.set_ylabel("AMOC max [Sv] (Atl_max)")
    ax.set_title("A. Pre-industrial (278 ppm) trajectories by scl_fwf")
    ax.set_ylim(-0.5, 17.5)
    ax.legend(fontsize=7.4, loc="lower right", framealpha=0.92)

    ax = axes[1]
    on_pts = [(v, D[k][-1, 4]) for v, k in [(0.40, "fwf0p4_on"), (0.65, on065_key), (0.70, on070_key), (1.00, "spin_pi")] if k in D]
    off_pts = [(v, D[k][-1, 4]) for v, k in [(0.40, "fwf0p4_off"), (0.65, "fwf0p65_off"), (0.70, "fwf0p7_off"), (1.00, "spin_off")] if k in D]
    ax.axvspan(0.62, 0.75, color="#ffebcc", alpha=0.7, label="Tested bistable / slow-drift band")
    if on_pts:
        ax.plot([p[0] for p in on_pts], [p[1] for p in on_pts], "o-", color="#1f77b4", lw=2, ms=7, label="Unforced ON-start end state")
    if off_pts:
        ax.plot([p[0] for p in off_pts], [p[1] for p in off_pts], "s--", color="#d62728", lw=2, ms=7, label="Post-hosing (OFF) end state")
    if "fwf0p4_on" in D:
        ax.annotate("unstable ON\n(drifting down)", xy=(0.40, D["fwf0p4_on"][-1, 4]), xytext=(0.43, 8.8),
                    arrowprops=dict(arrowstyle="->", lw=1), fontsize=8)
    if "spin_off" in D:
        ax.annotate("monostable\n(recovers in ~1,200 yr)", xy=(1.00, D["spin_off"][-1, 4]), xytext=(0.74, 12.2),
                    arrowprops=dict(arrowstyle="->", lw=1), fontsize=8)
    ax.set_xlabel("Freshwater-adjustment scale scl_fwf")
    ax.set_ylabel("AMOC max [Sv]")
    ax.set_title("B. Bistability regime in cGENIE worbe2 (278 ppm)")
    ax.set_xlim(0.35, 1.06)
    ax.set_ylim(0, 18)
    ax.legend(fontsize=7.8, loc="lower right", framealpha=0.9)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_out, "fig1_bistability_fwf.png"), bbox_inches="tight")
    plt.close(fig)

    # FIG 2: CO2 forcing response (including slow ramp & constant 2xCO2 from drifting 278 ppm control) + SRM balance
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.6))
    ax = axes[0]
    for key, lbl, col, ls in [
        ("fwf0p65_on", "0.65 | 1×CO2 (278 ppm) ON (drifting)", "#1f77b4", "-"),
        ("fwf0p65_off", "0.65 | 1×CO2 (278 ppm) OFF", "#1f77b4", ":"),
        ("srm_0p65_4x_eq", "0.65 | 4×CO2 + SRM (S=1322.3)", "#2ca02c", "-"),
        ("fwf0p65_2x", "0.65 | 2×CO2 step (from spin_pi)", "#ff7f0e", ":"),
        ("eq_0p65_2x_from_on", "0.65 | 2×CO2 const. (from drifting yr-4000 ON)", "#ff7f0e", "-"),
        ("ramp_0p65_co2_slow_2x", "0.65 | Slow CO2 ramp 1×→2× (from drifting ON)", "#e377c2", "-"),
        ("fwf0p65_4x_from_spinpi", "0.65 | 4×CO2 step (from spin_pi)", "#7f0000", "--"),
        ("fwf1_co2_4x", "1.00 | 4×CO2 (monostable)", "#7f7f7f", "--"),
    ]:
        if key in D:
            ax.plot(D[key][:, 0], D[key][:, 4], color=col, ls=ls, lw=1.9, label=lbl)
    ax.set_xlabel("Model year (from run start)")
    ax.set_ylabel("AMOC max [Sv]")
    ax.set_title("A. Tested CO2 step, ramp & constant paths (scl_fwf=0.65 vs 1.00)")
    ax.set_xlim(0, 1850)
    ax.set_ylim(1.5, 16.5)
    ax.legend(fontsize=7.0, loc="upper right", framealpha=0.92)

    ax = axes[1]
    for key, lbl, col, ls in [
        ("fwf0p65_on", "0.65 | 1×CO2 (278 ppm) ON (drifting)", "#1f77b4", "-"),
        ("srm_0p65_4x_eq", "0.65 | 4×CO2 + SRM (S=1322.3)", "#2ca02c", "-"),
        ("eq_0p65_2x_from_on", "0.65 | 2×CO2 const. (from drifting ON)", "#ff7f0e", "-"),
        ("ramp_0p65_co2_slow_2x", "0.65 | Slow CO2 ramp 1×→2× (from drifting ON)", "#e377c2", "-"),
        ("fwf0p65_4x_from_spinpi", "0.65 | 4×CO2 (1112 ppm)", "#7f0000", "-"),
        ("fwf1_co2_4x_srm", "1.00 | 4×CO2 + SRM (S=1322.3)", "#17becf", "--"),
    ]:
        if key in D:
            ax.plot(D[key][:, 0], D[key][:, 9], color=col, ls=ls, lw=1.9, label=lbl)
    ax.set_xlabel("Model year (from run start)")
    ax.set_ylabel("Mean air temperature 0.5*(T_NH + T_SH) [°C]")
    ax.set_title("B. Radiative balance & SRM cancellation (ΔF_CO2=8.0 W/m²)")
    ax.set_xlim(0, 1850)
    ax.legend(fontsize=7.2, loc="lower right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_out, "fig2_co2_collapse_and_srm_eq.png"), bbox_inches="tight")
    plt.close(fig)

    # FIG 3: Core PC-016009 — Abrupt termination vs gradual τ=500 phase-out vs matched CO2 step vs dt/2
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 7.8), sharex=True)
    srm_key = "srm_0p65_4x_eq_long" if "srm_0p65_4x_eq_long" in D else "srm_0p65_4x_eq"
    curves = [
        ("pc09_0p65_4x_tau0", "Abrupt SRM term. (τ=0 yr, nyear=96)", "#d62728", "-"),
        ("pc09_0p65_4x_tau500", "Gradual SRM phase-out (τ=500 yr, nyear=96)", "#9467bd", "-"),
        ("pc09_0p65_4x_co2step", "Matched 4×CO2 step (S=1368 const.)", "#1f77b4", "--"),
        ("conv_0p65_4x_tau0_dt2", "Abrupt SRM term. dt/2 (nyear=192, 2,600 yr)", "#000000", "-."),
        (srm_key, "SRM maintained (4×CO2, S=1322.3)", "#2ca02c", "-"),
    ]
    for key, lbl, col, ls in curves:
        if key not in D:
            continue
        arr = D[key]
        yr = arr[:, 0]
        axes[0, 0].plot(yr, arr[:, 4], color=col, ls=ls, lw=2.0, label=lbl)
        axes[0, 1].plot(yr, arr[:, 9], color=col, ls=ls, lw=2.0)
        axes[1, 0].plot(yr, arr[:, 10] / 1e12, color=col, ls=ls, lw=2.0)
        axes[1, 1].plot(yr, arr[:, 15], color=col, ls=ls, lw=2.0)
    axes[0, 0].axhline(3.71, color="#555555", ls=":", lw=1.0, label="278 ppm OFF (3.71 Sv)")
    axes[0, 0].set_ylabel("AMOC max [Sv]")
    axes[0, 0].set_title("A. Atlantic overturning (AMOC)")
    axes[0, 0].set_ylim(1.8, 14.0)
    axes[0, 0].legend(fontsize=7.2, loc="upper right", framealpha=0.92)

    axes[0, 1].set_ylabel("0.5*(T_NH + T_SH) [°C]")
    axes[0, 1].set_title("B. Global-mean surface air temperature")

    axes[1, 0].set_xlabel("Years after forcing change")
    axes[1, 0].set_ylabel("NH sea-ice volume [10¹² m³]")
    axes[1, 0].set_title("C. Northern Hemisphere sea-ice volume")

    axes[1, 1].set_xlabel("Years after forcing change")
    axes[1, 1].set_ylabel("Atlantic net heat flux [PW] (+ into ocean)")
    axes[1, 1].set_title("D. Atlantic surface heat flux (fx_atl)")

    fig.suptitle(
        "PC-016009: Abrupt & gradual SRM termination vs unmodified 4×CO2 step (cGENIE worbe2, scl_fwf=0.65)",
        y=1.01, fontsize=11.3,
    )
    fig.tight_layout()
    fig.savefig(os.path.join(fig_out, "fig3_termination_vs_co2step.png"), bbox_inches="tight")
    plt.close(fig)

    # FIG 4: Reversed deep cell (Atl_min) & interhemispheric contrast (T_NH - T_SH)
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    for key, lbl, col, ls in curves:
        if key not in D:
            continue
        arr = D[key]
        yr = arr[:, 0]
        axes[0].plot(yr, arr[:, 3], color=col, ls=ls, lw=2.0, label=lbl)
        axes[1].plot(yr, arr[:, 7] - arr[:, 8], color=col, ls=ls, lw=2.0, label=lbl)
    axes[0].set_xlabel("Years after forcing change")
    axes[0].set_ylabel("Atl_min [Sv] (deep reversed cell)")
    axes[0].set_title("A. Deep Antarctic Bottom Water intrusion into Atlantic")
    axes[0].legend(fontsize=7.2, loc="lower left", framealpha=0.92)

    axes[1].set_xlabel("Years after forcing change")
    axes[1].set_ylabel("T_NH − T_SH [°C]")
    axes[1].set_title("B. Interhemispheric temperature contrast (bipolar seesaw)")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_out, "fig4_deep_reversal_and_seesaw.png"), bbox_inches="tight")
    plt.close(fig)

    # FIG 5: Timestep sensitivity (2,600 yr) & freshwater-flux shift diagnostics
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    dt_curves = [
        ("pc09_0p65_4x_tau0", "Base: nyear=96, ndta=5, scl_fwf=0.65", "#d62728", "-"),
        ("diag_dt_atm_only", "dt_atm/2 only: nyear=96, ndta=10, scl_fwf=0.65", "#1f77b4", "--"),
        ("conv_0p65_4x_tau0_dt2", "dt/2: nyear=192, ndta=5, scl_fwf=0.65 (2,600 yr)", "#000000", "-"),
        ("diag_dt2_matchfwf", "dt/2 FWF-matched: nyear=192, scl_fwf=0.53", "#2ca02c", ":"),
    ]
    for key, lbl, col, ls in dt_curves:
        if key not in D:
            continue
        arr = D[key]
        axes[0].plot(arr[:, 0], arr[:, 4], color=col, ls=ls, lw=2.0, label=lbl)
        axes[1].plot(arr[:, 0], arr[:, 13], color=col, ls=ls, lw=2.0, label=lbl)
    axes[0].set_xlabel("Years after abrupt SRM termination")
    axes[0].set_ylabel("AMOC max [Sv]")
    axes[0].set_title("A. Half-timestep trajectory & FWF-compensation check")
    axes[0].set_ylim(2.0, 11.5)
    axes[0].legend(fontsize=7.3, loc="upper right", framealpha=0.92)

    axes[1].set_xlabel("Years after abrupt SRM termination")
    axes[1].set_ylabel("Atlantic net freshwater flux fw_atl [Sv]")
    axes[1].set_title("B. Atlantic freshwater-flux shift under nyear=192 vs 96")
    axes[1].legend(fontsize=7.3, loc="lower right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_out, "fig5_dt2_convergence_and_mechanism.png"), bbox_inches="tight")
    plt.close(fig)

    print(f"Packaged {len(summary)} CSVs & 5 figures into {args.out_dir}.")
    for k in ordered_keys:
        if k in summary:
            s = summary[k]
            print(
                f"  {k:24s} yr={s['yr_end']:6.0f} AMOC={s['amoc_first_Sv']:5.2f}->{s['amoc_end_Sv']:5.2f} "
                f"amin={s['atl_min_end_Sv']:6.2f} fw_atl={s['fw_atl_end_Sv']:+.4f} "
                f"t8={s['t_cross_8Sv']} t6={s['t_cross_6Sv']} t4={s['t_cross_4Sv']}"
            )


if __name__ == "__main__":
    main()
