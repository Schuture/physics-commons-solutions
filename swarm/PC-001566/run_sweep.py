#!/usr/bin/env python3
"""
run_sweep.py

Master reproducible driver for PC-001566 (Multiscale 3D axisymmetric
bidirectional Maxwell-SBE simulation of solid-state HHG in bulk Si).

Runs single-threaded (OMP_NUM_THREADS=1 etc.) and saves compact JSON
summaries (energies, harmonic yields, spectral centroids, divergence angles,
angularly resolved profiles, convergence errors, wall-clock & peak RSS scaling)
to submission/PC-001566/data/.

Usage:
  python3 submission/PC-001566/run_sweep.py stage1   # benchmarks + overlap + convergence
  python3 submission/PC-001566/run_sweep.py stage2   # thick crystals L=20..50 um + w0=2.5 um + FP echo
  python3 submission/PC-001566/run_sweep.py stage3   # naive vs multiscale scaling + Model B + extra fine
  python3 submission/PC-001566/run_sweep.py summarize
"""

import json
import os
import subprocess
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_spectra as A

BIN = ".tmp/pc1566/maxwell_sbe_bor"
TMP = ".tmp/pc1566"
DATA_DIR = "submission/PC-001566/data"
os.makedirs(TMP, exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)

ENV = os.environ.copy()
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    ENV[k] = "1"


def ensure_compiled():
    src = "submission/PC-001566/maxwell_sbe_bor.c"
    if not os.path.exists(BIN) or os.path.getmtime(src) > os.path.getmtime(BIN):
        cmd = ["gcc", "-O3", "-march=native", "-Wall", "-Wextra", "-o", BIN, src, "-lm"]
        subprocess.check_call(cmd, env=ENV)


def run_case(name, args, save_planes=True, force=False):
    prefix = os.path.join(TMP, name)
    meta_path = prefix + "_meta.json"
    if os.path.exists(meta_path) and not force:
        with open(meta_path) as f:
            meta = json.load(f)
        print(f"[SKIP] {name}: wall={meta['wall_s']:.1f}s rss={meta['peak_rss_mb']:.1f}MB", flush=True)
        return prefix
    cmd = [BIN] + [str(a) for a in args] + ["--save-planes", "1" if save_planes else "0", "--out", prefix]
    print(f"[RUN]  {name}: {' '.join(cmd)}", flush=True)
    subprocess.check_call(cmd, env=ENV)
    with open(meta_path) as f:
        meta = json.load(f)
    print(f"[DONE] {name}: wall={meta['wall_s']:.1f}s sbe={meta['sbe_wall_s']:.1f}s "
          f"rss={meta['peak_rss_mb']:.1f}MB shifts={meta['n_shifts_fwd']}/{meta['n_shifts_bwd']} "
          f"R={meta['R_frac']:.5f} T={meta['T_frac']:.5f} AbsRem={meta['AbsRem_frac']:.5f}", flush=True)
    return prefix


def summarize_case(name, theta_max=45.0, n_theta=91, save_full_ang=False):
    prefix = os.path.join(TMP, name)
    with open(prefix + "_meta.json") as f:
        meta = json.load(f)
    obsR = prefix + "_obsR.bin"
    out = {"name": name, "meta": meta}
    if os.path.exists(obsR):
        # Compute clean far-field spectra with Tukey window suppressing tail edge
        meta, ffR, ffT, hR, hT = A.analyze_run(prefix, theta_max_deg=theta_max, n_theta=n_theta, q_max=13.0)
        out["hR"] = hR
        out["hT"] = hT
        out["Parseval_R_ang"] = ffR["U_ang_J"]
        out["Parseval_R_nf"] = ffR["U_nf_J"]
        out["Parseval_T_ang"] = ffT["U_ang_J"]
        out["Parseval_T_nf"] = ffT["U_nf_J"]
        if save_full_ang:
            # Save compact angular-spectral profile (downsample q to ~260 pts for compact JSON/NPZ)
            np.savez_compressed(
                os.path.join(DATA_DIR, f"{name}_ff.npz"),
                q=ffT["q"], theta_deg=ffT["theta_deg"],
                SR_avg=ffR["S_avg"].astype(np.float32),
                SR_H=ffR["S_H"].astype(np.float32),
                SR_E=ffR["S_E"].astype(np.float32),
                SR_on=ffR["S_onaxis"].astype(np.float32),
                ST_avg=ffT["S_avg"].astype(np.float32),
                ST_H=ffT["S_H"].astype(np.float32),
                ST_E=ffT["S_E"].astype(np.float32),
                ST_on=ffT["S_onaxis"].astype(np.float32),
            )
    # Save compact axial peak profile if present
    ax_path = prefix + "_axial.bin"
    if os.path.exists(ax_path) and save_full_ang:
        peak_ax, jf, jb, dz, peak_r, dr = A.read_axial(ax_path)
        stride = max(1, len(peak_ax) // 400)
        np.savez_compressed(
            os.path.join(DATA_DIR, f"{name}_axial.npz"),
            z_um=((np.arange(0, len(peak_ax), stride) - jf) * dz * 1e6).astype(np.float32),
            peak_Ex=peak_ax[::stride].astype(np.float32),
            r_um=((np.arange(len(peak_r)) + 0.5) * dr * 1e6).astype(np.float32),
            peak_Ex_r_back=peak_r.astype(np.float32),
        )
    return out


# Base strong-field pulse parameters (Si Gamma-X, E_in_Si ~ 1.94e9 V/m matching 2608.20306 Fig. 3)
BASE_W5 = ["--model", "A", "--w0", "5.0", "--Rmax", "14.0", "--E0", "4.32e9",
           "--lam0", "2.0", "--fwhm", "24.0", "--t0", "85.0", "--T2", "8.0", "--T-extra", "95.0"]
BASE_W25 = ["--model", "A", "--w0", "2.5", "--Rmax", "10.0", "--E0", "4.32e9",
            "--lam0", "2.0", "--fwhm", "24.0", "--t0", "85.0", "--T2", "8.0", "--T-extra", "95.0"]


def stage1():
    ensure_compiled()
    # 1. Model B linear Airy benchmark (verify full-loss E2-matched Si)
    run_case("bench_linB", ["--model", "B", "--use-sbe", "0", "--use-mw", "0", "--L", "1.0",
                            "--w0", "5.0", "--Rmax", "14.0", "--dr", "100", "--dz", "10", "--T-extra", "110"])
    # 2. Moving-window validation & multiscale ablation at L=5.0 um (w0=2.5 um for speed!)
    #    Reference: static full grid (use-mw=0, eps_act=0, eps_ret=0, sr=1, Nk=32, M_lin=16, dr=100, dz=10)
    common_c = BASE_W25 + ["--L", "5.0", "--use-sbe", "1"]
    run_case("conv_ref_L5", common_c + ["--use-mw", "0", "--eps-act", "0.0", "--eps-ret", "0.0",
                                        "--sr", "1", "--Nk", "32", "--M-lin", "16", "--dr", "100", "--dz", "10"])
    # Moving window width convergence on L=10.0 um (total z_glob = 15.5 um; W_mw=11.0, 12.5, 14.0 all shift!)
    common_mw = BASE_W25 + ["--L", "10.0", "--use-sbe", "1"]
    run_case("conv_mw_ref_L10", common_mw + ["--use-mw", "0", "--eps-act", "1e-3", "--eps-ret", "5e-4",
                                             "--sr", "2", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10"])
    for wmw in ["11.0", "12.5", "14.0"]:
        run_case(f"conv_wmw_{wmw}", common_mw + ["--use-mw", "1", "--W-mw", wmw, "--margin", "2.2",
                                                 "--eps-act", "1e-3", "--eps-ret", "5e-4",
                                                 "--sr", "2", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10"])
    # Active-cell tolerance convergence (eps_act, eps_ret)
    for tag, ea, er in [("1e-2", "1e-2", "5e-3"), ("1e-3", "1e-3", "5e-4"), ("1e-4", "1e-4", "5e-5")]:
        run_case(f"conv_eps_{tag}", common_c + ["--use-mw", "0", "--eps-act", ea, "--eps-ret", er,
                                                "--sr", "1", "--Nk", "32", "--M-lin", "16", "--dr", "100", "--dz", "10"])
    # Sparse-in-r SBE stride convergence (sr = 1, 2, 4, 8)
    for sr in ["2", "4", "8"]:
        run_case(f"conv_sr_{sr}", common_c + ["--use-mw", "0", "--eps-act", "1e-3", "--eps-ret", "5e-4",
                                              "--sr", sr, "--Nk", "32", "--M-lin", "16", "--dr", "100", "--dz", "10"])
    # Nk convergence (16, 32, 64)
    for nk in ["16", "64"]:
        run_case(f"conv_Nk_{nk}", common_c + ["--use-mw", "0", "--eps-act", "1e-3", "--eps-ret", "5e-4",
                                              "--sr", "2", "--Nk", nk, "--M-lin", "16", "--dr", "100", "--dz", "10"])
    # M_lin convergence (8, 12, 16, 24)
    for ml in ["8", "12", "24"]:
        run_case(f"conv_M_{ml}", common_c + ["--use-mw", "0", "--eps-act", "1e-3", "--eps-ret", "5e-4",
                                             "--sr", "2", "--Nk", "32", "--M-lin", ml, "--dr", "100", "--dz", "10"])


def stage1b():
    """Spatial/temporal/domain convergence (dr, dz, dt, Rmax) including one resolution beyond relied-on!"""
    ensure_compiled()
    common_c = BASE_W25 + ["--L", "5.0", "--use-sbe", "1", "--use-mw", "0",
                           "--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12"]
    # Baseline for spatial/temporal convergence: dr=100, dz=10, cfl=0.78 (dt=22 as), Rmax=10
    run_case("conv_base_dr100_dz10", common_c + ["--dr", "100", "--dz", "10", "--cfl", "0.78"])
    # dr: 200, 100 (base), 50 (one finer beyond relied-on!)
    run_case("conv_dr_200", common_c + ["--dr", "200", "--dz", "10", "--cfl", "0.78"])
    run_case("conv_dr_50",  common_c + ["--dr", "50",  "--dz", "10", "--cfl", "0.78"])
    # dz: 20, 10 (base), 5 (one finer beyond relied-on!)
    run_case("conv_dz_20",  common_c + ["--dr", "100", "--dz", "20", "--cfl", "0.78"])
    run_case("conv_dz_5",   common_c + ["--dr", "100", "--dz", "5",  "--cfl", "0.78"])
    # dt at fixed dz=10: 25 as, 22 as (base), 14 as, 10 as (one finer beyond relied-on!)
    run_case("conv_dt_24",  common_c + ["--dr", "100", "--dz", "10", "--dt", "24.0"])
    run_case("conv_dt_14",  common_c + ["--dr", "100", "--dz", "10", "--dt", "14.0"])
    run_case("conv_dt_10",  common_c + ["--dr", "100", "--dz", "10", "--dt", "10.0"])
    # Rmax domain size: 8, 10 (base), 14 um
    for rm in ["8.0", "14.0"]:
        args = [a for a in common_c]
        args[args.index("--Rmax") + 1] = rm
        run_case(f"conv_Rmax_{rm}", args + ["--dr", "100", "--dz", "10", "--cfl", "0.78"])


def stage2():
    """Thickness progression (overlap with 2608.20306 L=0.05..5 um + thick bulk L=10..50 um!)"""
    ensure_compiled()
    ms_opts = ["--use-sbe", "1", "--use-mw", "1", "--W-mw", "14.0", "--margin", "2.2",
               "--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12",
               "--dr", "100", "--dz", "10", "--cfl", "0.78"]
    # Beam A (w0 = 5.0 um, direct overlap with 2608.20306!)
    for L in ["0.05", "0.20", "1.0", "5.0", "10.0", "20.0", "30.0"]:
        run_case(f"siA_w5_L{L}", BASE_W5 + ["--L", L] + ms_opts)
    # Beam A Table-3 intensity (E0 = 2.74e9 V/m = 1.0 TW/cm^2 vacuum) at L=5.0 um
    b5_t3 = [a for a in BASE_W5]
    b5_t3[b5_t3.index("--E0") + 1] = "2.74e9"
    run_case("siA_w5_L5.0_1TW", b5_t3 + ["--L", "5.0"] + ms_opts)
    # Beam B (w0 = 2.5 um, tightly focused z_R_Si = 33.9 um! Up to L = 50 um = 1.48 z_R_Si = 86 crystal wavelengths!)
    for L in ["5.0", "10.0", "20.0", "35.0", "50.0"]:
        run_case(f"siA_w25_L{L}", BASE_W25 + ["--L", L] + ms_opts)
    # Fabry-Perot back-reflected echo test at L = 20 um (w0 = 2.5 um)
    run_case("siA_w25_L20_fp", BASE_W25 + ["--L", "20.0", "--fp-echo", "1"] + ms_opts)


def stage3():
    """Model B full-loss E2-matched Si + exact naive vs multiscale scaling vs L"""
    ensure_compiled()
    ms_opts = ["--use-sbe", "1", "--use-mw", "1", "--W-mw", "14.0", "--margin", "2.2",
               "--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12",
               "--dr", "100", "--dz", "10", "--cfl", "0.78"]
    # Model B (full-loss E2-matched real Si) at L = 1.0, 5.0, 20.0 um (w0 = 5.0 um)
    bB = [a for a in BASE_W5]
    bB[bB.index("--model") + 1] = "B"
    for L in ["1.0", "5.0", "20.0"]:
        run_case(f"siB_w5_L{L}", bB + ["--L", L] + ms_opts)

    # Exact scaling benchmark: Naive static full-grid (use-mw=0, eps_act=0, eps_ret=0, sr=1, Nk=32, M_lin=12)
    # vs Multiscale MW-IS-BM-SBE (W_mw=14.0, eps_act=1e-3, eps_ret=5e-4, sr=2) at w0=2.5 um
    naive_opts = ["--use-sbe", "1", "--use-mw", "0", "--eps-act", "0.0", "--eps-ret", "0.0",
                  "--sr", "1", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10", "--cfl", "0.78"]
    for L in ["1.0", "2.0", "5.0", "10.0"]:
        run_case(f"scale_naive_L{L}", BASE_W25 + ["--L", L] + naive_opts, save_planes=False)
    for L in ["1.0", "2.0", "5.0", "10.0", "20.0", "30.0", "50.0"]:
        run_case(f"scale_ms_L{L}", BASE_W25 + ["--L", L, "--use-sbe", "1", "--use-mw", "1", "--W-mw", "14.0",
                 "--margin", "2.2", "--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32",
                 "--M-lin", "12", "--dr", "100", "--dz", "10", "--cfl", "0.78"], save_planes=False)


def summarize():
    all_cases = [
        "bench_vac2", "bench_linL2", "bench_linA3", "bench_linB", "lowfield_sbe",
        "conv_ref_L5", "conv_mw_ref_L10", "conv_wmw_11.0", "conv_wmw_12.5", "conv_wmw_14.0",
        "conv_eps_1e-2", "conv_eps_1e-3", "conv_eps_1e-4",
        "conv_sr_2", "conv_sr_4", "conv_sr_8",
        "conv_Nk_16", "conv_Nk_64", "conv_M_8", "conv_M_12", "conv_M_24",
        "conv_base_dr100_dz10", "conv_dr_200", "conv_dr_50", "conv_dz_20", "conv_dz_5",
        "conv_dt_24", "conv_dt_14", "conv_dt_10", "conv_Rmax_8.0", "conv_Rmax_14.0",
        "siA_w5_L0.05", "siA_w5_L0.20", "siA_w5_L1.0", "siA_w5_L5.0", "siA_w5_L10.0",
        "siA_w5_L20.0", "siA_w5_L30.0", "siA_w5_L5.0_1TW",
        "siA_w25_L5.0", "siA_w25_L10.0", "siA_w25_L20.0", "siA_w25_L35.0", "siA_w25_L50.0",
        "siA_w25_L20_fp",
        "siB_w5_L1.0", "siB_w5_L5.0", "siB_w5_L20.0",
        "scale_naive_L1.0", "scale_naive_L2.0", "scale_naive_L5.0", "scale_naive_L10.0",
        "scale_ms_L1.0", "scale_ms_L2.0", "scale_ms_L5.0", "scale_ms_L10.0",
        "scale_ms_L20.0", "scale_ms_L30.0", "scale_ms_L50.0",
    ]
    save_ang_set = {
        "siA_w5_L0.05", "siA_w5_L1.0", "siA_w5_L5.0", "siA_w5_L20.0", "siA_w5_L30.0",
        "siA_w25_L5.0", "siA_w25_L20.0", "siA_w25_L35.0", "siA_w25_L50.0", "siA_w25_L20_fp",
        "siB_w5_L1.0", "siB_w5_L5.0", "siB_w5_L20.0", "conv_ref_L5",
    }
    summary = {}
    for name in all_cases:
        mp = os.path.join(TMP, name + "_meta.json")
        if not os.path.exists(mp):
            continue
        print(f"Summarizing {name}...", flush=True)
        summary[name] = summarize_case(name, theta_max=45.0, n_theta=91, save_full_ang=(name in save_ang_set))
    with open(os.path.join(DATA_DIR, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved {len(summary)} cases to {DATA_DIR}/summary.json")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "stage1":
        stage1()
    elif cmd == "stage1b":
        stage1b()
    elif cmd == "stage2":
        stage2()
    elif cmd == "stage3":
        stage3()
    elif cmd == "summarize":
        summarize()
    elif cmd == "all":
        stage1(); stage1b(); stage2(); stage3(); summarize()
    else:
        raise SystemExit(f"Unknown stage: {cmd}")
