#!/usr/bin/env python3
"""
master_analysis.py — Complete End-to-End Post-Processing & Reconciliation Pipeline for PC-001343.

Performs:
  1. Parses all EDMD trajectories (Queues 1, 2, 3) and computes fluid D_L(eta), tau_L(eta),
     radial growth velocity c(eta) [sigma/dt] and c*(eta) [sigma/tau_L].
  2. Runs exact rhcp-triplet (100)+(002)/(111)+(101) shared-width Gaussian deconvolution on every
     snapshot's exact Debye S_crys(q) to cleanly separate:
       - M_raw(R, eta)  : naive single-peak FWHM overcounting (contaminated by (10l) stacking-fault rod)
       - M_fit(R, eta)  : triplet-deconvolved central (002)/(111) Scherrer overcounting
       - M_220(R, eta)  : stacking-fault-immune (220)/(110)_hex Scherrer overcounting
       - N_dom_3d, N_eff_3d, N_dom_rhcp, N_eff_rhcp : exact real-space 3D grain counts
  3. Fits scaling exponents alpha_fit, alpha_3d, alpha_rhcp vs R_eq and extracts
     supersaturation-dependent kappa_domain(eta) and p_twin(eta) = kappa_domain / c*.
  4. Generates complete convergence tables:
       - System size N in {16384, 32768, 65536, 131072} at matched t=20, 40
       - Reciprocal-space sampling (N_dir, dq, dr) and order-parameter cutoffs (d6, n_conn, theta_c)
       - Full-box liquid-background subtraction check S_tot(q) - (1-X)*S_liq(q)
  5. Integrates EDMD-measured (c*, kappa_domain, alpha, L_dom) with exact JMAK / Harland-van Megen
     population balance and physical upper bounds (finite-Pe_g Stokes sedimentation, whole-crystal
     cell-size geometry, and primary-nucleus sparsity diagnostics) to tabulate the exact
     matched-conditions bias B(eta) and joint (delta_phi, B(eta)) reconciliation against all 7
     published experimental Bragg/light-scattering datasets.
"""
import argparse
import json
import math
import os
import subprocess
import sys
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))
sys.path.insert(0, SCRIPT_DIR)
from jmak_bragg_bounds import (
    load_published_data,
    build_consensus_sim_curves,
    jmak_exact_observables,
    physical_upper_bounds,
)

K_SPH = 0.8920  # Calibrated sphere-volume FWHM Scherrer constant (M_cal111 == 1.000 on ideal FCC sphere)
K_G_CON = 0.84612  # Calibrated sphere-volume FWHM constant for tight shared-width (dw_sf=0, ratio=0.21354) rhcp-triplet fit
K_HVM = 1.1550  # Cubic Scherrer constant (Langford & Wilson 1978; Royall et al. RMP 2024 Eq. 45 / eqLNucleation)
C_GAUSS = 4.0 * math.log(2.0)


def rhcp_constrained(q, a0, a_main, q0, w0, a_sf):
    """
    Crystallographically constrained shared-width rhcp triplet around (111)/(002):
      - Central (111)/(002) peak at q0 with FWHM w0
      - Stacking-fault (100)_hcp & (101)_hcp doublet locked to exact hexagonal positions
        q100 = sqrt(8/9)*q0, q101 = sqrt(41/36)*q0, exact ideal HCP Debye powder intensity ratio
        I_100/I_101 = (6*1/(8/9))/(12*3/(41/36)) = 0.21354, and shared domain FWHM w_sf == w0
        (zero free broadening parameter -> prevents baseline-absorption artifacts!).
    Calibrated on ideal FCC sphere (N=4000) so M_fit(fcc) == 1.000 exactly (a_sf/a_main = 0.009).
    """
    q100 = 0.942809 * q0
    q101 = 1.067187 * q0
    return (
        a0
        + a_main * np.exp(-C_GAUSS * ((q - q0) / w0) ** 2)
        + 0.21354 * a_sf * np.exp(-C_GAUSS * ((q - q100) / w0) ** 2)
        + 1.00000 * a_sf * np.exp(-C_GAUSS * ((q - q101) / w0) ** 2)
    )


def deconvolve_sq_file(sq_path, V_cl):
    d = np.loadtxt(sq_path, delimiter=",", skiprows=1)
    q, S = d[:, 0], d[:, 1]
    mask = (q >= 6.0) & (q <= 7.9)
    qm, Sm = q[mask], S[mask]
    win = (qm > 6.85) & (qm < 7.25)
    q_pk = qm[np.argmax(Sm * win)]
    s_pk = float(np.max(Sm[win]))
    p0 = [0.2, max(0.5, s_pk - 0.2), q_pk, 0.38, 0.3]
    lb = [0.0, 0.1, q_pk - 0.12, 0.06, 0.0]
    ub = [2.5, 80.0, q_pk + 0.12, 1.50, 40.0]
    try:
        popt, _ = curve_fit(rhcp_constrained, qm, Sm, p0=p0, bounds=(lb, ub), maxfev=15000)
        w_fit = float(popt[3])
        q_fit = float(popt[2])
    except Exception:
        w_fit, q_fit = np.nan, q_pk
    L_fit = 2.0 * math.pi * K_G_CON / w_fit if (w_fit and w_fit > 0) else np.nan
    M_fit = V_cl / (L_fit ** 3) if (L_fit and L_fit > 0) else np.nan
    L_fit_HvM = 2.0 * math.pi * K_HVM / w_fit if (w_fit and w_fit > 0) else np.nan
    M_fit_HvM = V_cl / (L_fit_HvM ** 3) if (L_fit_HvM and L_fit_HvM > 0) else np.nan
    return {
        "q111_fit": q_fit,
        "w111_fit": w_fit,
        "L_fit": L_fit,
        "M_fit": M_fit,
        "M_fit_HvM": M_fit_HvM,
        "S_100": float(np.interp(q_pk - 0.42, q, S)),
        "S_002": s_pk,
        "S_101": float(np.interp(q_pk + 0.42, q, S)),
    }


def parse_queues(paths):
    rows = []
    meta = {}
    for p in paths:
        if not os.path.exists(p):
            continue
        cur_tag = None
        with open(p) as f:
            for line in f:
                line = line.strip()
                if line.startswith("=== START "):
                    cur_tag = line.split()[2]
                elif line.startswith("# EDMD_HS ") and cur_tag:
                    d = {"tag": cur_tag}
                    for tok in line.split()[2:]:
                        if "=" in tok:
                            k, v = tok.split("=", 1)
                            try:
                                d[k] = float(v)
                            except ValueError:
                                d[k] = v
                    meta[cur_tag] = d
                elif line.startswith("# DONE ") and cur_tag and cur_tag in meta:
                    for tok in line.split()[2:]:
                        if "=" in tok:
                            k, v = tok.split("=", 1)
                            try:
                                meta[cur_tag]["done_" + k] = float(v)
                            except ValueError:
                                meta[cur_tag]["done_" + k] = v
                elif line.startswith("SNAP "):
                    parts = line.split()
                    tag, snap = parts[1], parts[2]
                    d = {"tag": tag, "snap": snap}
                    for tok in parts[4:]:
                        if "=" in tok:
                            k, v = tok.split("=", 1)
                            try:
                                d[k] = float(v)
                            except ValueError:
                                d[k] = v
                    rows.append(d)
    return meta, pd.DataFrame(rows)


def read_log_DL(runs_dir, tag):
    p = os.path.join(runs_dir, f"{tag}_log.csv")
    if not os.path.exists(p):
        return np.nan, np.nan, np.nan
    df = pd.read_csv(p)
    if len(df) < 2:
        return np.nan, np.nan, np.nan
    sub = df[df["time"] >= 20.0] if (df["time"] >= 20.0).sum() >= 2 else df
    slope, _ = np.polyfit(sub["time"].values, sub["msd_fluid"].values, 1)
    DL = slope / 6.0
    tauL = 1.0 / (6.0 * DL) if DL > 0 else np.nan
    Z0 = float(df["Z_inst"].iloc[0])
    return DL, tauL, Z0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs_dir", default=None)
    ap.add_argument("--ana_bin", default=None)
    ap.add_argument("--fb_bin", default=None)
    ap.add_argument("--from_saved", action="store_true",
                    help="Recompute derived per-grown-particle metrics, matched-size table, and master bias JSON from saved CSVs.")
    args = ap.parse_args()

    os.makedirs(DATA_DIR, exist_ok=True)
    snap_csv = os.path.join(DATA_DIR, "edmd_snapshots_full.csv")
    traj_csv = os.path.join(DATA_DIR, "edmd_trajectory_master.csv")
    match_csv = os.path.join(DATA_DIR, "edmd_matched_size.csv")
    bias_json = os.path.join(DATA_DIR, "master_bias_table.json")

    if args.from_saved or args.runs_dir is None:
        df = pd.read_csv(snap_csv)
        tdf = pd.read_csv(traj_csv)
        # Recompute / ensure bias-governing per-grown-particle and per-grown-volume columns exist
        dN_arr = np.maximum(1.0, tdf["N_cl_end"].values - tdf["N_seed"].values)
        rho_end = []
        for _, tr in tdf.iterrows():
            sub = df[(df["tag"] == tr["tag"]) & np.isclose(df["time"], tr["t_end"])]
            rho_end.append(float(sub["rho_cl"].iloc[0]) if not sub.empty else np.nan)
        rho_end = np.array(rho_end)
        tdf["dN_grown"] = dN_arr.astype(int)
        tdf["fit_per_dN"] = np.where(~np.isnan(tdf["M_fit"]), np.maximum(0.0, tdf["M_fit"] - 1.0) / dN_arr, np.nan)
        tdf["raw_per_dN"] = np.maximum(0.0, tdf["M_raw111"] - 1.0) / dN_arr
        tdf["eff3d_per_dN"] = np.maximum(0.0, tdf["N_eff_3d"] - 1.0) / dN_arr
        tdf["m220_per_dN"] = np.maximum(0.0, tdf["M_220"] - 1.0) / dN_arr
        tdf["kd_fit_over_c"] = rho_end * tdf["fit_per_dN"]
        tdf["L_dom_fit"] = np.where(tdf["kd_fit_over_c"] > 1e-12, (1.0 / tdf["kd_fit_over_c"]) ** (1.0 / 3.0), np.nan)
        tdf.to_csv(traj_csv, index=False)
        runs_dir = None
        fb_bin = None
    else:
        runs_dir = args.runs_dir
        sq_dir = os.path.join(os.path.dirname(runs_dir), "sq_all")
        os.makedirs(sq_dir, exist_ok=True)
        ana_bin = args.ana_bin
        fb_bin = args.fb_bin

        # Load all queue logs present in runs_dir
        log_files = [os.path.join(runs_dir, fn) for fn in ["queue1_analysis.txt", "queue2_analysis.txt", "queue3_extra.txt", "repro_analysis.txt"] if os.path.exists(os.path.join(runs_dir, fn))]
        meta, df = parse_queues(log_files)

        # Run triplet deconvolution on every snapshot with N_cl >= 200
        deconv_cols = {k: [] for k in ["q111_fit", "w111_fit", "L_fit", "M_fit", "M_fit_HvM", "S_100", "S_002", "S_101"]}
        for idx, row in df.iterrows():
            if row["N_cl"] >= 200 and "liq" not in row["tag"]:
                snap_path = os.path.join(runs_dir, row["snap"])
                sq_path = os.path.join(sq_dir, row["snap"].replace(".bin", ".csv"))
                if not os.path.exists(sq_path):
                    subprocess.run(
                        [ana_bin, "--snap", snap_path, "--dq", "0.005", "--dr", "0.002", "--save_sq", sq_path],
                        stdout=subprocess.DEVNULL, check=True, env={**os.environ, "OMP_NUM_THREADS": "1"}
                    )
                V_cl = row["N_cl"] / row["rho_cl"]
                res = deconvolve_sq_file(sq_path, V_cl)
                for k in deconv_cols:
                    deconv_cols[k].append(res[k])
            else:
                for k in deconv_cols:
                    deconv_cols[k].append(np.nan)
        for k, v in deconv_cols.items():
            df[k] = v

        df.to_csv(snap_csv, index=False)

        # Summarize all trajectories
        traj_rows = []
        for tag, g in df.groupby("tag"):
            if "liq" in tag:
                continue
            g = g.sort_values("time")
            m = meta.get(tag, {})
            DL, tauL, Z0 = read_log_DL(runs_dir, tag)
            gg = g[g["N_cl"] >= 200]
            if len(gg) < 2:
                gg = g[g["N_cl"] >= 50]
            if len(gg) < 1:
                continue
            gg_grow = gg[gg["time"] >= 20.0] if (gg["time"] >= 20.0).sum() >= 2 else gg
            c_edmd = float(np.polyfit(gg_grow["time"].values, gg_grow["R_eq"].values, 1)[0]) if len(gg_grow) >= 2 else np.nan
            c_star = c_edmd * tauL if (not np.isnan(c_edmd) and not np.isnan(tauL)) else np.nan

            last = gg.iloc[-1]
            rho_cl = float(last["rho_cl"])
            N_cl_end = float(last["N_cl"])
            N_seed_i = int(m.get("N_seed", 0))
            dN_grown = max(1.0, N_cl_end - N_seed_i)  # Newly grown crystal volume (removes seed-size confounding!)
            V_cl_end = N_cl_end / rho_cl

            fit_per_dN = max(0.0, float(last["M_fit"]) - 1.0) / dN_grown if not np.isnan(last["M_fit"]) else np.nan
            raw_per_dN = max(0.0, float(last["M_cal111"]) - 1.0) / dN_grown
            eff3d_per_dN = max(0.0, float(last["N_eff_3d"]) - 1.0) / dN_grown
            m220_per_dN = max(0.0, float(last["M_cal220"]) - 1.0) / dN_grown
            kd_fit_over_c = rho_cl * fit_per_dN if not np.isnan(fit_per_dN) else np.nan
            L_dom_fit = (1.0 / kd_fit_over_c) ** (1.0 / 3.0) if (not np.isnan(kd_fit_over_c) and kd_fit_over_c > 1e-12) else np.nan

            kd_3d = rho_cl * c_star * (float(last["N_dom_3d"]) / N_cl_end) if (c_star and c_star > 0) else np.nan
            kd_eff3d_dN = rho_cl * c_star * eff3d_per_dN if (c_star and c_star > 0) else np.nan
            kd_raw_dN = rho_cl * c_star * raw_per_dN if (c_star and c_star > 0) else np.nan
            kd_220_dN = rho_cl * c_star * m220_per_dN if (c_star and c_star > 0) else np.nan
            kd_fit = rho_cl * c_star * (float(last["M_fit"]) / N_cl_end) if (c_star and c_star > 0 and not np.isnan(last["M_fit"])) else np.nan
            kd_fit_dN = rho_cl * c_star * fit_per_dN if (c_star and c_star > 0 and not np.isnan(fit_per_dN)) else np.nan
            kd_rhcp = rho_cl * c_star * (float(last["N_dom_rhcp"]) / N_cl_end) if (c_star and c_star > 0) else np.nan

            # Power-law exponents M ~ R^alpha over steady-state growing window (t >= 40, N_cl >= 1000) and full window (t >= 20)
            gfit = gg[(gg["time"] >= 40.0) & (gg["N_cl"] >= 1000) & (~gg["M_fit"].isna())]
            if len(gfit) < 3:
                gfit = gg[(gg["time"] >= 20.0) & (gg["N_cl"] >= 400) & (~gg["M_fit"].isna())]
            alpha_fit, alpha_raw, alpha_3d, alpha_rhcp, alpha_eff3d = [np.nan] * 5
            if len(gfit) >= 3 and (gfit["R_eq"].max() / gfit["R_eq"].min() > 1.08):
                lr = np.log(gfit["R_eq"].values)
                alpha_fit = float(np.polyfit(lr, np.log(np.maximum(0.2, gfit["M_fit"].values)), 1)[0])
                alpha_raw = float(np.polyfit(lr, np.log(np.maximum(0.2, gfit["M_cal111"].values)), 1)[0])
                alpha_3d = float(np.polyfit(lr, np.log(np.maximum(1.0, gfit["N_dom_3d"].values)), 1)[0])
                alpha_eff3d = float(np.polyfit(lr, np.log(np.maximum(1.0, gfit["N_eff_3d"].values)), 1)[0])
                alpha_rhcp = float(np.polyfit(lr, np.log(np.maximum(1.0, gfit["N_dom_rhcp"].values)), 1)[0])

            traj_rows.append({
                "tag": tag,
                "N": int(m.get("N", last["N_tot"])),
                "eta_target": float(m.get("eta_target", np.nan)),
                "eta_fl_end": float(last["eta_fl"]),
                "eta_fl_mid": float(gg_grow["eta_fl"].mean()),
                "poly": float(m.get("poly", 0.0)),
                "seed_type": m.get("seed_type", "?"),
                "N_seed": int(m.get("N_seed", 0)),
                "t_end": float(last["time"]),
                "DL_edmd": DL,
                "tauL_edmd": tauL,
                "c_edmd": c_edmd,
                "c_star": c_star,
                "N_cl_end": int(N_cl_end),
                "R_eq_end": float(last["R_eq"]),
                "f_fcc": float(last["f_fcc"]),
                "f_hcp": float(last["f_hcp"]),
                "N_dom_3d": int(last["N_dom_3d"]),
                "N_eff_3d": float(last["N_eff_3d"]),
                "N_dom_rhcp": int(last["N_dom_rhcp"]),
                "N_eff_rhcp": float(last["N_eff_rhcp"]),
                "L_fit": float(last["L_fit"]),
                "M_fit": float(last["M_fit"]),
                "M_fit_HvM": float(last["M_fit_HvM"]),
                "M_raw111": float(last["M_cal111"]),
                "M_220": float(last["M_cal220"]),
                "kd_fit": kd_fit,
                "kd_fit_dN": kd_fit_dN,
                "kd_raw_dN": kd_raw_dN,
                "kd_eff3d_dN": kd_eff3d_dN,
                "kd_220_dN": kd_220_dN,
                "kd_3d": kd_3d,
                "kd_rhcp": kd_rhcp,
                "p_twin_fit": float(last["M_fit"]) / V_cl_end if not np.isnan(last["M_fit"]) else np.nan,
                "alpha_fit": alpha_fit,
                "alpha_raw": alpha_raw,
                "alpha_3d": alpha_3d,
                "alpha_eff3d": alpha_eff3d,
                "alpha_rhcp": alpha_rhcp,
                "dT_rel": float(m.get("done_dT/T", np.nan)),
                "min_gap_end": float(m.get("done_min_gap", np.nan)),
                "dN_grown": int(dN_grown),
                "fit_per_dN": fit_per_dN,
                "raw_per_dN": raw_per_dN,
                "eff3d_per_dN": eff3d_per_dN,
                "m220_per_dN": m220_per_dN,
                "kd_fit_over_c": kd_fit_over_c,
                "L_dom_fit": L_dom_fit,
            })

        tdf = pd.DataFrame(traj_rows).sort_values(["poly", "seed_type", "N", "eta_target", "tag"])
        tdf.to_csv(traj_csv, index=False)

    print("=" * 135)
    print("MASTER EDMD + DECONVOLVED BRAGG SUMMARY (ALL TRAJECTORIES)")
    print("=" * 135)
    cols = ["tag", "N", "eta_target", "eta_fl_end", "c_star", "N_cl_end", "R_eq_end", "f_hcp",
            "N_eff_3d", "M_fit", "M_raw111", "M_220", "fit_per_dN", "m220_per_dN", "eff3d_per_dN", "kd_fit_dN", "L_dom_fit"]
    print(tdf[cols].to_string(index=False, float_format=lambda x: f"{x:.3f}" if abs(x) >= 0.01 else f"{x:.2e}"))

    # Matched-cluster-size comparison table (N_cl in [2300, 4150]) removing seed/size confounding!
    print("\n" + "=" * 135)
    print("MATCHED-CLUSTER-SIZE COMPARISON ACROSS SUPERSATURATION (fcc seeds, N_cl in [2300, 4150])")
    print("=" * 135)
    m_rows = []
    for tag in ["m16k_e515_fcc_s1", "m16k_e515_fcc_s2", "m16k_e515_fcc_s3", "m32k_e515_fcc_s1",
                "m16k_e520_fcc_s1", "m16k_e520_fcc_s2", "m32k_e520_fcc_s1", "m16k_e525_fcc_s1",
                "m16k_e530_fcc_s1", "m16k_e530_fcc_s2", "m16k_e535_fcc_s1", "m16k_e535_fcc_s2",
                "m32k_e535_fcc_s1", "m65k_e535_fcc_s1", "m131k_e535_fcc_s1",
                "m16k_e535_n900_s1", "m16k_e535_n900_s2", "m16k_e540_fcc_s1"]:
        sub = df[(df["tag"] == tag) & (df["N_cl"] >= 2300) & (df["N_cl"] <= 4150)]
        if sub.empty:
            continue
        # Pick snapshot closest to N_cl = 3200
        r = sub.iloc[(sub["N_cl"] - 3200).abs().argsort().iloc[0]]
        tm = tdf[tdf["tag"] == tag].iloc[0]
        dN = max(1.0, float(r["N_cl"]) - float(tm["N_seed"]))
        cs = float(tm["c_star"])
        rc = float(r["rho_cl"])
        fit_pdN = max(0.0, float(r["M_fit"]) - 1.0) / dN
        raw_pdN = max(0.0, float(r["M_cal111"]) - 1.0) / dN
        eff_pdN = max(0.0, float(r["N_eff_3d"]) - 1.0) / dN
        m220_pdN = max(0.0, float(r["M_cal220"]) - 1.0) / dN
        kd_oc = rc * fit_pdN
        m_rows.append({
            "tag": tag, "eta": tm["eta_target"], "time": r["time"], "N_cl": int(r["N_cl"]),
            "dN": int(dN), "c_star": cs, "f_hcp": r["f_hcp"], "N_eff_3d": r["N_eff_3d"], "N_rhcp": int(r["N_dom_rhcp"]),
            "M_fit": r["M_fit"], "M_raw111": r["M_cal111"], "M_220": r["M_cal220"],
            "fit_per_dN": fit_pdN, "raw_per_dN": raw_pdN, "eff3d_per_dN": eff_pdN, "m220_per_dN": m220_pdN,
            "kd_fit_over_c": kd_oc,
            "L_dom_fit": (1.0 / kd_oc) ** (1.0 / 3.0) if kd_oc > 1e-12 else np.nan,
            "kd_fit_dN": rc * cs * fit_pdN,
            "kd_raw_dN": rc * cs * raw_pdN,
            "kd_eff3d_dN": rc * cs * eff_pdN,
            "kd_220_dN": rc * cs * m220_pdN,
        })
    mdf = pd.DataFrame(m_rows)
    mdf.to_csv(match_csv, index=False)
    mcols = ["tag", "eta", "time", "N_cl", "dN", "c_star", "f_hcp", "N_eff_3d", "M_fit", "M_220",
             "fit_per_dN", "m220_per_dN", "eff3d_per_dN", "kd_fit_dN", "L_dom_fit"]
    print(mdf[mcols].to_string(index=False, float_format=lambda x: f"{x:.3f}" if abs(x) >= 0.01 else f"{x:.2e}"))

    # Seed-independent outer-shell incremental domain formation (N_cl ~ 3000 -> end, eliminating seed core completely)
    print("\n" + "=" * 135)
    print("SEED-INDEPENDENT OUTER-SHELL INCREMENTAL DOMAIN FORMATION (N_cl ~ 3000 -> END)")
    print("=" * 135)
    sh_rows = []
    for _, mr in mdf.iterrows():
        tag = mr["tag"]
        sub = df[(df["tag"] == tag) & (df["time"] > mr["time"]) & (~df["M_fit"].isna())].sort_values("time")
        if sub.empty:
            continue
        r2 = sub.iloc[-1]
        dN_sh = float(r2["N_cl"]) - float(mr["N_cl"])
        if dN_sh < 1500.0:
            continue
        dM_fit = float(r2["M_fit"]) - float(mr["M_fit"])
        dNeff = float(r2["N_eff_3d"]) - float(mr["N_eff_3d"])
        rho_sh = float(r2["rho_cl"])
        L_sh = (1.0 / (rho_sh * dM_fit / dN_sh)) ** (1.0 / 3.0) if dM_fit > 0 else np.nan
        sh_rows.append({
            "tag": tag, "eta": mr["eta"], "N1": int(mr["N_cl"]), "N2": int(r2["N_cl"]),
            "M1": mr["M_fit"], "M2": float(r2["M_fit"]),
            "dM_fit_dNsh": dM_fit / dN_sh, "dNeff_dNsh": dNeff / dN_sh, "L_dom_sh": L_sh,
        })
    if sh_rows:
        shdf = pd.DataFrame(sh_rows)
        print(shdf.to_string(index=False, float_format=lambda x: f"{x:.3f}" if abs(x) >= 0.01 else f"{x:.2e}"))

    # Power-law scaling test kappa_domain ~ (c*)^gamma (gamma=1: constant per-grown-volume domain density; gamma=0: WS)
    def _fit_gamma(c_arr, kd_arr, lbl):
        x, y = np.log(c_arr), np.log(kd_arr)
        sl, _ = np.polyfit(x, y, 1)
        n = len(x)
        s2 = np.sum((y - (sl * x + np.mean(y - sl * x))) ** 2) / max(1, n - 2)
        se = math.sqrt(s2 / np.sum((x - x.mean()) ** 2))
        print(f"  Scaling kappa_dom ~ (c*)^gamma [{lbl}, n={n}]: gamma = {sl:.2f} +/- {se:.2f}")

    m_400_600 = mdf[(~mdf["tag"].str.contains("_n900_")) & (mdf["eta"] >= 0.520)]
    m_900 = mdf[(mdf["eta"] == 0.515) | (mdf["tag"].str.contains("_n900_"))]
    if len(m_400_600) >= 3:
        _fit_gamma(m_400_600["c_star"].values, m_400_600["kd_fit_dN"].values, "matched eta>=0.520 N_seed=400-600")
    if len(m_900) >= 3:
        _fit_gamma(m_900["c_star"].values, m_900["kd_fit_dN"].values, "matched N_seed=900 (eta=0.515 & 0.535)")
    if len(sh_rows) >= 3:
        sh_c = np.array([float(mdf[mdf["tag"] == r["tag"]]["c_star"].iloc[0]) for r in sh_rows])
        sh_rho = np.array([float(df[(df["tag"] == r["tag"]) & (df["N_cl"] == r["N2"])]["rho_cl"].iloc[0]) for r in sh_rows])
        sh_kd = sh_rho * sh_c * np.array([r["dM_fit_dNsh"] for r in sh_rows])
        _fit_gamma(sh_c, sh_kd, "seed-independent outer shell")

    # 4-size finite-size convergence table at eta=0.535
    print("\n" + "=" * 135)
    print("4-SIZE FINITE-SIZE CONVERGENCE TABLE AT eta=0.535 (fcc, N_seed=400; N=16k, 32k, 65k, 131k)")
    print("=" * 135)
    fs_tags = ["m16k_e535_fcc_s1", "m16k_e535_fcc_s2", "m32k_e535_fcc_s1", "m65k_e535_fcc_s1", "m131k_e535_fcc_s1"]
    fs = df[(df["tag"].isin(fs_tags)) & (df["time"].isin([20.0, 40.0]))].sort_values(["time", "N_tot", "tag"])
    print(fs[["time", "tag", "N_tot", "eta_fl", "N_cl", "R_eq", "f_hcp", "N_dom_3d", "N_eff_3d", "N_dom_rhcp", "L_fit", "M_fit", "M_cal111", "M_cal220"]].to_string(index=False))

    # Full-box liquid-background subtraction check using matched pure fluid
    if fb_bin and runs_dir and os.path.exists(fb_bin):
        sq_dir = os.path.join(os.path.dirname(runs_dir), "sq_all")
        print("\n" + "=" * 135)
        print("FULL-BOX LIQUID-BACKGROUND SUBTRACTION CHECK S_sub(q) = S_tot(q) - (1-X)*S_liq(q)")
        print("=" * 135)
        for snap_tag, tval, liq_tag in [
            ("m16k_e520_fcc_s1", 120.0, "m16k_liq520"),
            ("m16k_e535_fcc_s1", 40.0, "m16k_liq530"),
            ("m16k_e535_fcc_s1", 100.0, "m16k_liq520"),
            ("m16k_e535_deca5_s1", 100.0, "m16k_liq520"),
        ]:
            sub = df[(df["tag"] == snap_tag) & (df["time"] == tval)]
            if sub.empty:
                continue
            r0 = sub.iloc[0]
            X_c = r0["N_crys"] / r0["N_tot"]
            crys_f = os.path.join(runs_dir, r0["snap"])
            liq_f = os.path.join(runs_dir, f"{liq_tag}_t0010.0.bin")
            if os.path.exists(crys_f) and os.path.exists(liq_f):
                out_csv = os.path.join(sq_dir, f"fullbox_{snap_tag}_t{int(tval)}.csv")
                out = subprocess.check_output(
                    [fb_bin, crys_f, liq_f, f"{X_c:.5f}", out_csv],
                    env={**os.environ, "OMP_NUM_THREADS": "1"}, text=True
                ).strip()
                fb_df = pd.read_csv(out_csv)
                tmp_sq = out_csv.replace(".csv", "_sub.csv")
                fb_df[["q", "S_sub"]].to_csv(tmp_sq, index=False)
                V_cl = r0["N_cl"] / r0["rho_cl"]
                dec_fb = deconvolve_sq_file(tmp_sq, V_cl)
                print(f"  {snap_tag} t={int(tval)} (X={X_c:.3f}, eta_fl={r0['eta_fl']:.3f} vs {liq_tag}):")
                print(f"    {out}")
                print(f"    Isolated-cluster Debye: w111_raw={r0['w111']:.4f}, w111_fit={r0['w111_fit']:.4f}, M_fit={r0['M_fit']:.2f}")
                print(f"    Full-box subtracted   : w111_fit={dec_fb['w111_fit']:.4f}, M_fit={dec_fb['M_fit']:.2f}")

    # Save master JSON combining EDMD scaling + JMAK/Stokes/cell-size decomposition
    pub = load_published_data()
    logk_hom, c_ws = build_consensus_sim_curves(pub)

    print("\n" + "=" * 135)
    print("EDMD-CALIBRATED MATCHED-CONDITIONS BRAGG BIAS log10(B_HvM_norm) vs PHYSICAL UPPER BOUNDS")
    print("=" * 135)
    fcc_sub = tdf[(tdf["seed_type"] == "fcc") & (tdf["poly"] == 0.0) & (tdf["N"] == 16384) & (~tdf["tag"].str.contains("_n900_"))]
    print(f"{'eta':>6} {'log10_kh':>8} {'c*_EDMD':>8} {'M_fit':>6} {'fit/dN':>10} {'kd_fit_dN':>10} | {'B_a1(norm)':>10} {'B_a3(kd_dN)':>11} {'B_WS':>6} | {'Pe=.01(x1/3)':>12} {'Pe=.3(x1/3)':>11} {'Cell(R=H/2)':>11}")
    bias_table = []
    for eta in [0.515, 0.520, 0.525, 0.530, 0.535, 0.540]:
        lk = float(logk_hom(eta))
        kh = 10.0 ** lk
        e_rows = fcc_sub[np.isclose(fcc_sub["eta_target"], eta)]
        c_ed = float(e_rows["c_star"].mean()) if not e_rows.empty else float(c_ws(eta))
        m_ed = float(e_rows["M_fit"].mean()) if not e_rows.empty else 1.5
        fit_pdN = float(e_rows["fit_per_dN"].mean()) if not e_rows.empty else 2e-4
        kd_oc = float(e_rows["kd_fit_over_c"].mean()) if not e_rows.empty else 2e-4
        kd_fd = float(e_rows["kd_fit_dN"].mean()) if not e_rows.empty else 2e-4
        kd_3d = float(e_rows["kd_eff3d_dN"].mean()) if not e_rows.empty else 3e-4
        R_ed = float(e_rows["R_eq_end"].mean()) if not e_rows.empty else 10.0
        if m_ed > 1.01:
            L_eff_a1 = ((4.0 * math.pi / 3.0) ** (1.0 / 3.0)) * R_ed / (m_ed - 1.0)
            r_a1 = jmak_exact_observables(kh, c_ed, alpha=1.0, M0=1.0, L_dom=L_eff_a1)
            b_a1_norm = r_a1["B_HvM_norm"]
        else:
            b_a1_norm = 1.0
        if kd_fd > 1e-12:
            L_dom_kd = (c_ed / kd_fd) ** (1.0 / 3.0)
            r_kd = jmak_exact_observables(kh, c_ed, alpha=3.0, M0=1.0, L_dom=L_dom_kd)
            b_a3_norm = r_kd["B_HvM_norm"]
        else:
            L_dom_kd = float("inf")
            b_a3_norm = 1.0
        c_w = float(c_ws(eta))
        km_ws = kh + (4.0 * math.pi / 3.0) * ((kh / c_w) ** 0.25) * 5e-4
        b_ws = km_ws / kh
        b01_1 = physical_upper_bounds(eta, kh, c_ed, L_exp=20.0, Pe_g=1e-2, xi_SE=1.0)
        b01_3 = physical_upper_bounds(eta, kh, c_ed, L_exp=20.0, Pe_g=1e-2, xi_SE=3.0)
        b30_1 = physical_upper_bounds(eta, kh, c_ed, L_exp=20.0, Pe_g=0.30, xi_SE=1.0)
        b30_3 = physical_upper_bounds(eta, kh, c_ed, L_exp=20.0, Pe_g=0.30, xi_SE=3.0)
        b_c0  = physical_upper_bounds(eta, kh, c_ed, L_exp=20.0, Pe_g=0.0,  xi_SE=1.0)

        print(f"{eta:6.3f} {lk:8.2f} {c_ed:8.3f} {m_ed:6.2f} {fit_pdN:10.2e} {kd_fd:10.2e} | {math.log10(b_a1_norm):10.2f} {math.log10(b_a3_norm):11.2f} {math.log10(b_ws):6.2f} | "
              f"{b01_1['log10_B_phys_max']:5.2f} / {b01_3['log10_B_phys_max']:4.2f} {b30_1['log10_B_phys_max']:5.2f} / {b30_3['log10_B_phys_max']:4.2f} {b_c0['log10_B_phys_max']:11.2f}")
        bias_table.append({
            "eta": eta, "log10_kh": lk, "c_star_edmd": c_ed, "M_fit_edmd": m_ed,
            "fit_per_dN_edmd": fit_pdN, "kd_fit_over_c_edmd": kd_oc,
            "kd_fit_dN_edmd": kd_fd, "kd_eff3d_dN_edmd": kd_3d,
            "L_dom_kd_edmd": L_dom_kd if math.isfinite(L_dom_kd) else None,
            "log10_B_edmd_a1_norm": math.log10(b_a1_norm),
            "log10_B_edmd_a3_norm": math.log10(b_a3_norm),
            "log10_B_WS": math.log10(b_ws),
            "log10_B_phys_Pe001_xi1": b01_1["log10_B_phys_max"],
            "log10_B_phys_Pe001_xi3": b01_3["log10_B_phys_max"],
            "log10_B_phys_Pe03_xi1": b30_1["log10_B_phys_max"],
            "log10_B_phys_Pe03_xi3": b30_3["log10_B_phys_max"],
            "log10_B_cell_Pe0": b_c0["log10_B_phys_max"],
            "R_star_sig": b01_1["R_star_sig"],
            "R_sed_Pe001_xi1_sig": b01_1["R_sed_sig"],
            "R_sed_Pe03_xi1_sig": b30_1["R_sed_sig"],
            "N_nuc_Vscat": b01_1["N_nuc_Vscat"],
            "N_nuc_1cm3": b01_1["N_nuc_1cm3"],
        })

    with open(bias_json, "w") as f:
        json.dump(bias_table, f, indent=2)


if __name__ == "__main__":
    main()
