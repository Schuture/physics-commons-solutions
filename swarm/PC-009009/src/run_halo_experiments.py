#!/usr/bin/env python3
"""Runs all Module-3 halo_mc experiments (Mode A: Stasenko 2025 sharp j_cut vs continuous FP/MC;
Mode B: Aljaf & Cholis 2026 naive f_PBH^2 vs mixed PBH+CDM ODE & continuous MC + minihalos)
and writes compact CSV/JSON summaries into submission/PC-009009/data/.
Respects <= 2 CPU cores (halo_mc itself uses <=2 threads, invoked sequentially).
"""
import argparse
import csv
import json
import os
import subprocess
import numpy as np

BIN = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "halo_mc"))
TMP_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".tmp", "pc009009"))


def read_stasenko_csv(path):
    meta = {}
    rows = []
    with open(path) as f:
        hdr = f.readline().strip()
        if hdr.startswith("#"):
            for tok in hdr[1:].strip().split():
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    try:
                        meta[k] = float(v)
                    except ValueError:
                        meta[k] = v
        for r in csv.DictReader(f):
            rows.append({k: float(v) for k, v in r.items()})
    return meta, rows


def fit_log_slope(rows, col, t_lo_yr, t_hi_yr):
    xs, ys = [], []
    for r in rows:
        t = r["t_mid_yr"]
        y = r[col]
        if t_lo_yr <= t <= t_hi_yr and y > 0:
            xs.append(np.log(t))
            ys.append(np.log(y))
    if len(xs) < 3:
        return np.nan
    return float(np.polyfit(xs, ys, 1)[0])


def run_cmd(cmd):
    print("[halo_exp]", " ".join(cmd), flush=True)
    subprocess.check_call(cmd)


def main(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(TMP_DIR, exist_ok=True)

    # ---------- MODE A: Stasenko (2025, arXiv:2506.11290) tests ----------
    st_cases = [
        # (tag, m, delta, sigma, f, rho_scale, mode, gamma, c_tide, n_bin, n_steps)
        ("sharp_d1_s10", 10.0, 1.0, 10.0, 0.01, 1.0, 0, 1.578, 2.33, 200000, 120),
        ("sharp_d2_s10", 10.0, 2.0, 10.0, 0.01, 1.0, 0, 1.578, 2.33, 200000, 120),
        ("sharp_d01_s1000", 10.0, 0.1, 1000.0, 0.01, 1.0, 0, 1.578, 2.33, 200000, 120),
        ("mc_d1_s10", 10.0, 1.0, 10.0, 0.01, 1.0, 1, 1.578, 2.33, 250000, 120),
        ("mc_d2_s10", 10.0, 2.0, 10.0, 0.01, 1.0, 1, 1.578, 2.33, 250000, 120),
        ("mc_d01_s1000", 10.0, 0.1, 1000.0, 0.01, 1.0, 1, 1.578, 2.33, 250000, 120),
        # Ablations on d=1, s=10
        ("mc_d1_s10_noHardJmix", 10.0, 1.0, 10.0, 0.01, 1.0, 2, 1.578, 2.33, 200000, 120),
        ("mc_d1_s10_noTide", 10.0, 1.0, 10.0, 0.01, 1.0, 3, 1.578, 0.0, 200000, 120),
        ("mc_d1_s10_noRecoil", 10.0, 1.0, 10.0, 0.01, 1.0, 4, 1.578, 2.33, 200000, 120),
        ("mc_d1_s10_gam1", 10.0, 1.0, 10.0, 0.01, 1.0, 1, 1.0, 2.33, 200000, 120),
        ("mc_d1_s10_gam2", 10.0, 1.0, 10.0, 0.01, 1.0, 1, 2.0, 2.33, 200000, 120),
        # CDM dilution tests on d=1, s=10 (rho_PBH = rho_scale * Stasenko rho_PBH)
        ("mc_d1_s10_cdm_0p1", 10.0, 1.0, 10.0, 0.01, 0.1, 1, 1.578, 2.33, 250000, 120),
        ("mc_d1_s10_cdm_0p01", 10.0, 1.0, 10.0, 0.01, 0.01, 1, 1.578, 2.33, 250000, 120),
        ("mc_d1_s10_cdm_0p001", 10.0, 1.0, 10.0, 0.01, 0.001, 1, 1.578, 2.33, 250000, 120),
        # Convergence (coarse / prod / refined)
        ("conv_mc_d1_s10_coarse", 10.0, 1.0, 10.0, 0.01, 1.0, 1, 1.578, 2.33, 50000, 60),
        ("conv_mc_d1_s10_fine", 10.0, 1.0, 10.0, 0.01, 1.0, 1, 1.578, 2.33, 800000, 240),
    ]
    all_st = []
    st_summary = {}
    for tag, m, d, sig, f, rsc, mode, gam, ct, nbin, nst in st_cases:
        out_csv = os.path.join(TMP_DIR, f"st_{tag}.csv")
        run_cmd([
            BIN, "stasenko",
            "--m", str(m), "--delta", str(d), "--sigma", str(sig),
            "--f", str(f), "--rho_scale", str(rsc), "--mode", str(mode),
            "--gamma", str(gam), "--c_tide", str(ct),
            "--n_bin", str(nbin), "--n_steps", str(nst), "--n_bins", "42",
            "--out", out_csv,
        ])
        meta, rows = read_stasenko_csv(out_csv)
        col = "R_sharp" if mode == 0 else "R_mc"
        st_summary[tag] = {
            "meta": meta,
            "slope_early_1e4_1e6": fit_log_slope(rows, col, 1e4, 1e6),
            "slope_mid_5e6_2e8": fit_log_slope(rows, col, 5e6, 2e8),
            "slope_late_1e9_1.3e10": fit_log_slope(rows, col, 1e9, 1.3e10),
            "R_t0": rows[-1][col],
            "R_100Myr": min(rows, key=lambda r: abs(r["t_mid_yr"] - 1e8))[col],
            "R_1Myr": min(rows, key=lambda r: abs(r["t_mid_yr"] - 1e6))[col],
        }
        for r in rows:
            all_st.append({"case": tag, **r})
    with open(os.path.join(out_dir, "stasenko_vs_contmc.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(all_st[0].keys()))
        w.writeheader(); w.writerows(all_st)
    with open(os.path.join(out_dir, "stasenko_summary.json"), "w") as fp:
        json.dump(st_summary, fp, indent=2)
    print("[halo_exp] Stasenko summary:")
    for k, v in st_summary.items():
        print(f"  {k:24s}: early={v['slope_early_1e4_1e6']:+.2f} mid={v['slope_mid_5e6_2e8']:+.2f} late={v['slope_late_1e9_1.3e10']:+.2f} R(t0)={v['R_t0']:.2e}")

    # ---------- MODE B: Aljaf & Cholis (2026, arXiv:2512.12227) tests ----------
    cosmo_cases = [
        # (tag, grid_file, f_pbh, dyn_mode, n_bin)
        # 1. Pure-PBH Aljaf+Cholis baseline (PS and ST)
        ("aljaf_pure_PS", "halo_ad_z12_PS.txt", 1.0, 1, 8000),
        ("aljaf_pure_ST", "halo_ad_z12_ST.txt", 1.0, 1, 8000),
        # 2. Mixed PBH+CDM ODE (Eqs. 6-9 with rho_int = f_eff * rho_env!)
        ("mixed_ode_f1", "halo_ad_z12_PS.txt", 1.0, 2, 8000),
        ("mixed_ode_f01", "halo_ad_z12_PS.txt", 0.1, 2, 8000),
        ("mixed_ode_f001", "halo_ad_z12_PS.txt", 0.01, 2, 8000),
        ("mixed_ode_f0001", "halo_ad_z12_PS.txt", 0.001, 2, 8000),
        # 3. Continuous MC (PC-012772 Suite-2 kernels) in mixed PBH+CDM adiabatic halos (z<=12)
        ("mixed_mc_f1", "halo_ad_z12_PS.txt", 1.0, 3, 8000),
        ("mixed_mc_f01", "halo_ad_z12_PS.txt", 0.1, 3, 8000),
        ("mixed_mc_f001", "halo_ad_z12_PS.txt", 0.01, 3, 8000),
        ("mixed_mc_f0001", "halo_ad_z12_PS.txt", 0.001, 3, 8000),
        # 4. Extended z=30->0 with PBH isocurvature (+ clustering) minihalos
        ("iso_mc_f1_xi0", "halo_iso_z30_f1_xi0.txt", 1.0, 3, 6000),
        ("iso_mc_f01_xi0", "halo_iso_z30_f01_xi0.txt", 0.1, 3, 6000),
        ("iso_mc_f001_xi0", "halo_iso_z30_f001_xi0.txt", 0.01, 3, 6000),
        ("iso_mc_f01_xi1", "halo_iso_z30_f01_xi1.txt", 0.1, 3, 6000),
        ("iso_mc_f001_xi1", "halo_iso_z30_f001_xi1.txt", 0.01, 3, 6000),
        # 5. Convergence check (fine grid: 48t x 24h x 20sh, n_bin=20000)
        ("conv_mixed_mc_f1_fine", "halo_ad_z12_PS_fine.txt", 1.0, 3, 20000),
    ]
    all_cosmo = []
    cosmo_summary = {}
    for tag, gfile, f, dm, nb in cosmo_cases:
        gpath = os.path.join(TMP_DIR, gfile)
        out_csv = os.path.join(TMP_DIR, f"cosmo_{tag}.csv")
        run_cmd([
            BIN, "cosmo_halo",
            "--grid", gpath, "--out", out_csv,
            "--m", "30.0", "--f", str(f), "--dyn_mode", str(dm), "--n_bin", str(nb),
        ])
        with open(out_csv) as fp:
            rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fp)]
        # Compute mean total_ratio_to_iso for z <= 2 (t >= 3.3 Gyr) and at z ~ 0
        z2_vals = [r["total_ratio_to_iso"] for r in rows if r["t_mid_Gyr"] >= 3.3]
        cosmo_summary[tag] = {
            "mean_total_ratio_z_lt_2": float(np.mean(z2_vals)) if z2_vals else np.nan,
            "total_ratio_z0": rows[-1]["total_ratio_to_iso"],
            "halo_ratio_z0": rows[-1]["ratio_halo_to_iso"],
            "f_in_z0": rows[-1]["f_in_hmf"],
            "hard_share_z0": rows[-1]["hard_mer_share"],
            "soft_share_z0": rows[-1]["soft_mer_share"],
            "ion_cum_approx": float(np.sum([r["ion_frac_step"] for r in rows])),
        }
        for r in rows:
            all_cosmo.append({"case": tag, "f_pbh": f, "dyn_mode": dm, **r})
    with open(os.path.join(out_dir, "cosmo_halo_processing.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(all_cosmo[0].keys()))
        w.writeheader(); w.writerows(all_cosmo)
    with open(os.path.join(out_dir, "cosmo_halo_summary.json"), "w") as fp:
        json.dump(cosmo_summary, fp, indent=2)
    print("[halo_exp] Cosmo halo summary (testing Aljaf+Cholis ~1.5x boost at z<=2):")
    for k, v in cosmo_summary.items():
        print(f"  {k:24s}: <ratio(z<=2)>={v['mean_total_ratio_z_lt_2']:.3f}  z0={v['total_ratio_z0']:.3f}  halo_z0={v['halo_ratio_z0']:.3f}  f_in={v['f_in_z0']:.3f}  ion={v['ion_cum_approx']:.3f}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "..", "data"))
    args = p.parse_args()
    main(args.out)
