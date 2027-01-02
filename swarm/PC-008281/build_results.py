#!/usr/bin/env python3
"""
build_results.py — Offline reproducible analysis, broadened wave-kinetic (EDQNM)
theory evaluation, convergence & sensitivity tables, and transient ensemble
analysis for PC-008281.

Usage:
  # Package compact CSVs from a simulation output directory into data/ and compute all results:
  OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 build_results.py --sync-from <prod_dir>

  # Offline reproduction from packaged data/ only (~2 min on 2 cores):
  OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 build_results.py
"""

import os
import sys
import json
import math
import shutil
import argparse
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from analyze_runs import analyze_single_run, block_stderr, ratio_block_stderr

# Complete catalogue of all production, convergence, damping, viscosity, kf, transient, and condensate runs
RUN_SPECS = [
    # --- Non-rotating DNS baseline (Omega=1e-5, Ro_eps=1.45e5, identical 3D forcing & uniform Ekman drag) ---
    dict(name="om0_ekman_N64",    group="baseline", N=64,  Omega=1e-5, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.004),

    # --- Primary Rossby-number sweep: uniform linear Ekman drag (gamma=0.15, kf=7, nu4=1.5e-9) ---
    dict(name="om5_ekman_N64",    group="ekman_Ro", N=64,  Omega=5.0,  nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.004),
    dict(name="om10_ekman_N64_ss",group="ekman_Ro", N=64,  Omega=10.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.004),
    dict(name="om20_ekman_N64",   group="ekman_Ro", N=64,  Omega=20.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.0025),
    dict(name="om40_ekman_N64",   group="ekman_Ro", N=64,  Omega=40.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.0015),
    dict(name="om40_ekman_N64_ss",group="ekman_Ro", N=64,  Omega=40.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.0015),
    dict(name="om40_ekman_N64_stat",group="ekman_Ro_stat", N=64, Omega=40.0, nu=0.0, nu4=1.5e-9, kf=7.0, damp="ekman", alpha=0.15, hypo_p=2, kd=2.5, dt=0.0015),
    dict(name="om80_ekman_N64_ss",group="ekman_Ro", N=64,  Omega=80.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.00075),
    dict(name="om80_ekman_N64_stat",group="ekman_Ro_stat", N=64, Omega=80.0, nu=0.0, nu4=1.5e-9, kf=7.0, damp="ekman", alpha=0.15, hypo_p=2, kd=2.5, dt=0.00075),

    # --- Resolution & timestep convergence table at reference Omega=10 (Ro_eps=0.1452, Ekman gamma=0.15) ---
    dict(name="om10_ekman_N64_dt2", group="conv",   N=64,  Omega=10.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.002),
    dict(name="om10_ekman_N96",     group="conv",   N=96,  Omega=10.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.004),
    dict(name="om10_ekman_N128",    group="conv",   N=128, Omega=10.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.004),

    # --- Hypoviscosity k_perp^(-4) (alpha=4.0) Rossby-number sweep (stronger distributed 2D inverse cascade) ---
    dict(name="om5_hypo_N64_ss",  group="hypo_Ro",  N=64,  Omega=5.0,  nu=0.0,   nu4=1.5e-9, kf=7.0, damp="hypo",       alpha=4.0,  hypo_p=2, kd=2.5, dt=0.004),
    dict(name="om10_hypo_N64_ss", group="hypo_Ro",  N=64,  Omega=10.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="hypo",       alpha=4.0,  hypo_p=2, kd=2.5, dt=0.004),
    dict(name="om20_hypo_N64_ss", group="hypo_Ro",  N=64,  Omega=20.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="hypo",       alpha=4.0,  hypo_p=2, kd=2.5, dt=0.0025),
    dict(name="om40_hypo_N64_ss", group="hypo_Ro",  N=64,  Omega=40.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="hypo",       alpha=4.0,  hypo_p=2, kd=2.5, dt=0.0015),

    # --- Damping, viscosity, forcing-scale, and condensate controls ---
    dict(name="om10_eklow_N64",   group="control",  N=64,  Omega=10.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="ekman_lowk", alpha=2.0,  hypo_p=2, kd=2.5, dt=0.004),
    dict(name="om10_lapl_N64",    group="control",  N=64,  Omega=10.0, nu=0.005, nu4=0.0,    kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.004),
    dict(name="om40_lapl_N64",    group="control",  N=64,  Omega=40.0, nu=0.005, nu4=0.0,    kf=7.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.0015),
    dict(name="om10_kf9_N64",     group="control",  N=64,  Omega=10.0, nu=0.0,   nu4=1.5e-9, kf=9.0, damp="ekman",      alpha=0.15, hypo_p=2, kd=2.5, dt=0.003),
    dict(name="om10_cond_N64",    group="control",  N=64,  Omega=10.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="none",       alpha=0.0,  hypo_p=2, kd=2.5, dt=0.004),

    # --- Undamped pre-condensate transient ensemble (zero large-scale damping, pure 3D spinup then release kz=0) ---
    dict(name="trans_om10_s1",    group="transient",N=64,  Omega=10.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="none",       alpha=0.0,  hypo_p=2, kd=2.5, dt=0.004),
    dict(name="trans_om10_s2",    group="transient",N=64,  Omega=10.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="none",       alpha=0.0,  hypo_p=2, kd=2.5, dt=0.004),
    dict(name="trans_om20_s1",    group="transient",N=64,  Omega=20.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="none",       alpha=0.0,  hypo_p=2, kd=2.5, dt=0.0025),
    dict(name="trans_om20_s2",    group="transient",N=64,  Omega=20.0, nu=0.0,   nu4=1.5e-9, kf=7.0, damp="none",       alpha=0.0,  hypo_p=2, kd=2.5, dt=0.0025),
]

COMPACT_FILES = [
    "spectra_budget.csv",
    "triads_detuning.csv",
    "triad_snapshots.csv",
    "spec3d_kpkz.csv",
    "autocorr.csv",
    "timeseries.csv",
]


def sync_compact_data(src_root, dst_root):
    os.makedirs(dst_root, exist_ok=True)
    for spec in RUN_SPECS:
        src = os.path.join(src_root, spec["name"])
        dst = os.path.join(dst_root, spec["name"])
        if not os.path.isdir(src):
            print(f"[WARN] Missing source dir: {src}")
            continue
        os.makedirs(dst, exist_ok=True)
        for fn in COMPACT_FILES:
            p = os.path.join(src, fn)
            if os.path.exists(p):
                shutil.copy2(p, os.path.join(dst, fn))


def analyze_transient_stages(data_root, run_names, Omega):
    """Aggregate early/mid/late pre-condensate stages across independent ensemble seeds."""
    stages = {k: [] for k in ["early", "mid", "late"]}
    for name in run_names:
        sn = pd.read_csv(os.path.join(data_root, name, "triad_snapshots.csv"))
        n = len(sn)
        splits = {
            "early": sn.iloc[:n // 3],
            "mid":   sn.iloc[n // 3:2 * n // 3],
            "late":  sn.iloc[2 * n // 3:],
        }
        for k, df in splits.items():
            stages[k].append(df)

    out = {}
    for k in ["early", "mid", "late"]:
        cat = pd.concat(stages[k], ignore_index=True)
        T = float(cat["T_3D2D_tot"].mean())
        out[k] = {
            "n_snaps": int(len(cat)),
            "E_2Dh": float(cat["E_2Dh"].mean()),
            "E_3D": float(cat["E_3D"].mean()),
            "Ek1_over_E2Dh": float((cat["E_k1"] / (cat["E_2Dh"] + 1e-30)).mean()),
            "T_3D2D": T,
            "T_3D2D_se": block_stderr(cat["T_3D2D_tot"].values),
            "f_hom": float(cat["T_hom_tot"].mean() / T),
            "f_hom_se": ratio_block_stderr(cat["T_hom_tot"].values, cat["T_3D2D_tot"].values),
            "f_het": float(cat["T_het_tot"].mean() / T),
            "f_nonloc": float(cat["T_nonloc_tot"].mean() / T),
            "f_nr_005": float(cat["T_nr_005"].mean() / T),
            "f_nr_010": float(cat["T_nr_010"].mean() / T),
            "f_nr_010_se": ratio_block_stderr(cat["T_nr_010"].values, cat["T_3D2D_tot"].values),
            "f_nr_020": float(cat["T_nr_020"].mean() / T),
        }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sync-from", default=None, help="Copy compact CSVs from prod dir into data/")
    args = ap.parse_args()

    data_root = os.path.join(SCRIPT_DIR, "data")
    if args.sync_from:
        sync_compact_data(args.sync_from, data_root)

    results = {}
    summary_rows = []
    for spec in RUN_SPECS:
        name = spec["name"]
        d = os.path.join(data_root, name)
        if not os.path.exists(os.path.join(d, "spectra_budget.csv")):
            print(f"[SKIP] {name}: no data")
            continue
        # Evaluate full EDQNM theory on all runs (fast with Numba; ~0.4s for N=64, ~2s for N=96, ~5s for N=128)
        r = analyze_single_run(
            d, Omega=spec["Omega"], nu=spec["nu"], nu4=spec["nu4"],
            eps_f=0.5, kf=spec["kf"], damp_type=spec["damp"],
            alpha_ls=spec["alpha"], hypo_p=spec["hypo_p"], kd_ls=spec["kd"],
            run_theory=True,
        )
        sb = pd.read_csv(os.path.join(d, "spectra_budget.csv"))
        r["outdir"] = os.path.join("data", name)
        r["N"] = spec["N"]
        r["dt"] = spec["dt"]
        r["kf"] = spec["kf"]
        r["group"] = spec["group"]
        r["E3D_drop_ratio"] = float(sb["E3D"].iloc[-1] / (sb["E3D"].max() + 1e-30))
        # Save compact shell profile for key k_perp=1..12
        r["shell_k1_12"] = sb.head(12)[
            ["k", "E3D", "E2Dh", "T3D2D_dir", "T2D2D_h", "Pi2D2D_h", "T_hom", "T_het", "Dvisc_2Dh", "Dls_2Dh"]
        ].to_dict(orient="records")
        # Save compact cumulative detuning curve (every 2nd bin)
        td = pd.read_csv(os.path.join(d, "triads_detuning.csv"))
        cum_tot = np.cumsum(td["T_tot"].values) / (r["T_3D2D_tot"] + 1e-30)
        cum_hom = np.cumsum(td["T_hom"].values) / (r["T_3D2D_tot"] + 1e-30)
        cum_het = np.cumsum(td["T_het"].values) / (r["T_3D2D_tot"] + 1e-30)
        r["detuning_curve"] = {
            "dw_over_2Omega": td["dw_over_2Omega"].values.tolist(),
            "cum_tot_frac": cum_tot.tolist(),
            "cum_hom_frac": cum_hom.tolist(),
            "cum_het_frac": cum_het.tolist(),
        }
        results[name] = r

        th = r["theory_EDQNM_036"]
        th_g = r["theory_GammaDNS"]
        nrc = r["baseline_nores_const"]
        nr1 = r["baseline_nores_invG"]
        summary_rows.append({
            "run": name, "group": spec["group"], "N": spec["N"], "dt": spec["dt"],
            "Omega": spec["Omega"], "Ro_eps": r["Ro_eps"], "kf": spec["kf"],
            "damp": f"{spec['damp']}({spec['alpha']})",
            "E3D": r["E_3D"], "E2Dh": r["E_2Dh"], "Ek1_frac": r["E_k1_over_E2Dh"],
            "T3D2D": r["T_3D2D_tot"], "T3D2D_se": r["T_3D2D_se"], "T_over_eps": r["T_3D2D_over_eps"],
            "D2Dh": r["D_2Dh_spec"], "ss_res": r["budget_rel_res"], "win_res": r["budget_rel_res_exact"],
            "Pi_inv_peak": r["Pi_2D2D_inv_peak"], "Pi_inv_frac": r["Pi_inv_over_T3D2D"],
            "T_k_lt_kf": r["T3D2D_frac_k_lt_kf"],
            "f_hom": r["f_hom"], "f_hom_se": r["f_hom_se"], "f_het": r["f_het"],
            "T_het_over_hom": r["T_het_over_hom"],
            "f_nonloc": r["f_nonloc"], "f_nonloc_se": r["f_nonloc_se"],
            "Gamma_DNS": r["Gamma_DNS_kf_fast"],
            "dw50": r["dw_50"], "dw50_2Om": r["dw_50_over_2Om"],
            "dw80": r["dw_80"], "dw80_2Om": r["dw_80_over_2Om"],
            "dw50_hom_2Om": r["dw_50_hom_over_2Om"], "dw50_het_2Om": r["dw_50_het_over_2Om"],
            "f_nr_005": r["f_nr_dw_005_2Om"], "f_nr_010": r["f_nr_dw_010_2Om"], "f_nr_010_se": r["f_nr_dw_010_se"],
            "f_nr_020": r["f_nr_dw_020_2Om"],
            "f_nr_1G": r["f_nr_1GammaDNS"], "f_nr_2G": r["f_nr_2GammaDNS"], "f_nr_3G": r["f_nr_3GammaDNS"],
            "f_nr_1wnl": r["f_nr_1wnlf"], "f_nr_2wnl": r["f_nr_2wnlf"],
            "f_hom_005": r["f_hom_dw_005_2Om"], "f_hom_010": r["f_hom_dw_010_2Om"],
            "f_het_025": r["f_het_dw_025_2Om"],
            "f_hom_1G": r["f_hom_1GammaDNS"], "f_hom_2G": r["f_hom_2GammaDNS"], "f_hom_3G": r["f_hom_3GammaDNS"],
            "EDQNM_ratio": th["T_th_over_DNS"],
            "EDQNM_hom_ratio": th["T_th_hom"] / (r["T_3D2D_tot"] * r["f_hom"] + 1e-30),
            "EDQNM_f_hom": th["f_th_hom"], "EDQNM_f_spont": th["f_th_spont"],
            "EDQNM_dw50": th["dw_50_th"],
            "EDQNM_hom_005": th["f_hom_dw_005_2Om"], "EDQNM_hom_010": th["f_hom_dw_010_2Om"],
            "EDQNM_het_025": th["f_het_dw_025_2Om"], "EDQNM_het_over_hom": th["T_het_over_hom"],
            "EDQNM_dw50_hom_2Om": th["dw_50_hom_over_2Om"], "EDQNM_dw50_het_2Om": th["dw_50_het_over_2Om"],
            "NRc_hom_005": nrc["f_hom_dw_005_2Om"], "NRc_hom_010": nrc["f_hom_dw_010_2Om"],
            "NRc_het_025": nrc["f_het_dw_025_2Om"], "NRc_het_over_hom": nrc["T_het_over_hom"],
            "NRc_dw50_hom_2Om": nrc["dw_50_hom_over_2Om"], "NRc_dw50_het_2Om": nrc["dw_50_het_over_2Om"],
            "NR1_hom_005": nr1["f_hom_dw_005_2Om"], "NR1_hom_010": nr1["f_hom_dw_010_2Om"],
            "NR1_het_025": nr1["f_het_dw_025_2Om"], "NR1_het_over_hom": nr1["T_het_over_hom"],
            "NR1_T_tot": nr1["T_tot"],
            "GDNS_ratio": th_g["T_th_over_DNS"],
            "max_exact_res": r["max_exact_res"], "max_shell_err": r["max_shell_err"],
            "E3D_drop": r["E3D_drop_ratio"],
        })

    # Transient ensemble early/mid/late breakdown
    trans_summary = {
        "Omega10": analyze_transient_stages(data_root, ["trans_om10_s1", "trans_om10_s2"], 10.0),
        "Omega20": analyze_transient_stages(data_root, ["trans_om20_s1", "trans_om20_s2"], 20.0),
    }

    # Scaling fits across Ro_eps for Ekman (Omega=5..40 original and Omega=5..80 extended) and Hypo sweeps
    scaling = {}
    for grp, names in [
        ("ekman_Ro_5_40",    ["om5_ekman_N64", "om10_ekman_N64_ss", "om20_ekman_N64", "om40_ekman_N64"]),
        ("ekman_Ro_5_80",    ["om5_ekman_N64", "om10_ekman_N64_ss", "om20_ekman_N64", "om40_ekman_N64", "om80_ekman_N64_ss"]),
        ("ekman_Ro_5_80_ss",   ["om5_ekman_N64", "om10_ekman_N64_ss", "om20_ekman_N64", "om40_ekman_N64_ss", "om80_ekman_N64_ss"]),
        ("ekman_Ro_5_80_stat", ["om5_ekman_N64", "om10_ekman_N64_ss", "om20_ekman_N64", "om40_ekman_N64_stat", "om80_ekman_N64_stat"]),
        ("hypo_Ro",          ["om5_hypo_N64_ss", "om10_hypo_N64_ss", "om20_hypo_N64_ss", "om40_hypo_N64_ss"]),
    ]:
        oms = np.array([results[n]["Omega"] for n in names])
        ros = np.array([results[n]["Ro_eps"] for n in names])
        dw50 = np.array([results[n]["dw_50"] for n in names])
        dw80 = np.array([results[n]["dw_80"] for n in names])
        dw50_r = np.array([results[n]["dw_50_over_2Om"] for n in names])
        f_het_abs = np.array([abs(results[n]["f_het"]) for n in names])
        # Power-law fits: dw50 ~ Omega^a, |f_het| ~ Ro^b
        a_dw50 = float(np.polyfit(np.log(oms), np.log(dw50), 1)[0])
        a_dw80 = float(np.polyfit(np.log(oms), np.log(dw80), 1)[0])
        b_het  = float(np.polyfit(np.log(ros), np.log(f_het_abs), 1)[0])
        scaling[grp] = {
            "dw50_vs_Omega_exp": a_dw50,
            "dw80_vs_Omega_exp": a_dw80,
            "dw50_over_2Om_mean": float(np.mean(dw50_r)),
            "dw50_over_2Om_std": float(np.std(dw50_r, ddof=1)),
            "abs_f_het_vs_Ro_exp": b_het,
        }

    # Save compact CSV table and full JSON summary
    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(os.path.join(SCRIPT_DIR, "summary_table.csv"), index=False)

    out_json = {
        "summary_table": summary_rows,
        "transient_ensemble": trans_summary,
        "scaling_laws": scaling,
        "runs": results,
    }
    with open(os.path.join(SCRIPT_DIR, "results_summary.json"), "w") as f:
        json.dump(out_json, f, indent=2)

    # Pretty-print master summary tables
    pd.set_option("display.max_columns", 30)
    pd.set_option("display.width", 220)
    print("\n================ MASTER SUMMARY TABLE ================")
    cols = ["run", "N", "dt", "Ro_eps", "E3D", "E2Dh", "Ek1_frac", "T_over_eps", "ss_res", "win_res",
            "Pi_inv_frac", "f_hom", "f_het", "f_nonloc", "dw50_2Om", "f_nr_005", "f_nr_010", "f_nr_1G", "f_nr_2G", "f_nr_3G", "EDQNM_ratio"]
    print(df_sum[cols].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    print("\n================ NO-RESONANCE BASELINE COMPARISON ================")
    bcols = ["run", "Omega", "f_hom_010", "EDQNM_hom_010", "NRc_hom_010", "f_hom_005", "EDQNM_hom_005", "NRc_hom_005",
             "dw50_hom_2Om", "NRc_dw50_hom_2Om", "T_het_over_hom", "EDQNM_het_over_hom", "NRc_het_over_hom", "NR1_het_over_hom", "f_het_025", "NRc_het_025"]
    print(df_sum[bcols].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    print("\n================ EMPIRICAL DETUNING FILTER R_hom(x) (Ekman Sweep) ================")
    for nm in ["om5_ekman_N64", "om10_ekman_N64_ss", "om20_ekman_N64", "om40_ekman_N64", "om40_ekman_N64_ss", "om40_ekman_N64_stat", "om80_ekman_N64_ss", "om80_ekman_N64_stat", "om40_lapl_N64"]:
        if nm in results:
            fvals = results[nm]["empirical_detuning_filter"]
            row_str = " | ".join(
                f"[{b['x_lo']:.2f},{b['x_hi']:.2f}]: {b['R_hom_DNS']:.3f}" if b["R_hom_DNS"] is not None else f"[{b['x_lo']:.2f},{b['x_hi']:.2f}]: nan"
                for b in fvals[:4]
            )
            het_hi = fvals[5]["R_het_DNS"]
            het_mid = fvals[4]["R_het_DNS"]
            print(f"  {nm:20s}: {row_str} || HET [0.20,0.50]: {het_mid:.3f} | [0.50,2.50]: {het_hi:.3f}")

    print("\n================ SCALING LAWS ================")
    print(json.dumps(scaling, indent=2))

    print("\n================ TRANSIENT ENSEMBLE (EARLY -> MID -> LATE) ================")
    print(json.dumps(trans_summary, indent=2))

    print("\n================ SHELL-BY-SHELL CHECK: om10_ekman_N96 & om10_ekman_N128 ================")
    for nm in ["om10_ekman_N96", "om10_ekman_N128", "om10_cond_N64", "om10_lapl_N64"]:
        if nm in results:
            print(f"\n--- {nm} ---")
            print(pd.DataFrame(results[nm]["shell_k1_12"]).to_string(index=False, float_format=lambda x: f"{x:.4e}"))


if __name__ == "__main__":
    main()
