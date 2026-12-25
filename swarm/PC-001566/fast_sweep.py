#!/usr/bin/env python3
"""
fast_sweep.py

Streamlined, complete convergence + overlap + thick-crystal + scaling suite
for PC-001566 (single-threaded, resumable, < 500 MB RAM).
"""

import json
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_spectra as A
import numpy as np

BIN = ".tmp/pc1566/maxwell_sbe_bor"
TMP = ".tmp/pc1566"
DATA_DIR = "submission/PC-001566/data"
os.makedirs(TMP, exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)

ENV = os.environ.copy()
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    ENV[k] = "1"

BASE_W25 = ["--model", "A", "--w0", "2.5", "--Rmax", "10.0", "--E0", "4.32e9",
            "--lam0", "2.0", "--fwhm", "24.0", "--t0", "85.0", "--T2", "8.0", "--T-extra", "95.0"]
BASE_W5 = ["--model", "A", "--w0", "5.0", "--Rmax", "14.0", "--E0", "4.32e9",
           "--lam0", "2.0", "--fwhm", "24.0", "--t0", "85.0", "--T2", "8.0", "--T-extra", "95.0"]


def run_case(name, args, save_planes=True):
    prefix = os.path.join(TMP, name)
    meta_path = prefix + "_meta.json"
    if os.path.exists(meta_path):
        with open(meta_path) as f:
            m = json.load(f)
        print(f"[SKIP] {name}: wall={m['wall_s']:.1f}s rss={m['peak_rss_mb']:.1f}MB", flush=True)
        return
    cmd = [BIN] + [str(a) for a in args] + ["--save-planes", "1" if save_planes else "0", "--out", prefix]
    print(f"[RUN]  {name}", flush=True)
    subprocess.check_call(cmd, env=ENV)
    with open(meta_path) as f:
        m = json.load(f)
    print(f"[DONE] {name}: wall={m['wall_s']:.1f}s sbe={m['sbe_wall_s']:.1f}s rss={m['peak_rss_mb']:.1f}MB "
          f"sh={m['n_shifts_fwd']}/{m['n_shifts_bwd']} R={m['R_frac']:.5f} T={m['T_frac']:.5f} Abs={m['AbsRem_frac']:.5f}", flush=True)


def partA():
    # Complete convergence suite at L = 1.0 um, w0 = 2.5 um, Model A, E0 = 4.32e9 V/m
    c = BASE_W25 + ["--L", "1.0", "--use-sbe", "1", "--use-mw", "0"]
    # Exact static full-SBE reference
    run_case("c1_ref",     c + ["--eps-act", "0.0",  "--eps-ret", "0.0",  "--sr", "1", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10"])
    # Active-cell gating tolerance
    run_case("c1_eps1e-2", c + ["--eps-act", "1e-2", "--eps-ret", "5e-3", "--sr", "1", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10"])
    run_case("c1_eps1e-3", c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "1", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10"])
    run_case("c1_eps1e-4", c + ["--eps-act", "1e-4", "--eps-ret", "5e-5", "--sr", "1", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10"])
    # Sparse-in-r SBE stride
    run_case("c1_sr2",     c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10"])
    run_case("c1_sr4",     c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "4", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10"])
    # Nk convergence (+ one finer beyond relied-on 32)
    run_case("c1_Nk16",    c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "16", "--M-lin", "12", "--dr", "100", "--dz", "10"])
    run_case("c1_Nk64",    c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "64", "--M-lin", "12", "--dr", "100", "--dz", "10"])
    # M_lin linear surrogate poles (+ finer beyond relied-on 12)
    run_case("c1_M8",      c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "8",  "--dr", "100", "--dz", "10"])
    run_case("c1_M16",     c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "16", "--dr", "100", "--dz", "10"])
    run_case("c1_M24",     c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "24", "--dr", "100", "--dz", "10"])
    # dr convergence (+ one finer beyond relied-on 100 nm)
    run_case("c1_dr200",   c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "1", "--Nk", "32", "--M-lin", "12", "--dr", "200", "--dz", "10"])
    run_case("c1_dr50",    c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12", "--dr", "50",  "--dz", "10"])
    # dz convergence (+ one finer beyond relied-on 10 nm)
    run_case("c1_dz20",    c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "20"])
    run_case("c1_dz5",     c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "5"])
    # dt convergence (+ one finer beyond relied-on 22 as)
    run_case("c1_dt14",    c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10", "--dt", "14.0"])
    run_case("c1_dt10",    c + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10", "--dt", "10.0"])
    # Rmax convergence
    b14 = list(c)
    b14[b14.index("--Rmax") + 1] = "14.0"
    run_case("c1_Rmax14",  b14 + ["--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10"])


def partB():
    ms2 = ["--use-sbe", "1", "--use-mw", "1", "--W-mw", "11.0", "--margin", "2.2",
           "--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "2", "--Nk", "32", "--M-lin", "12",
           "--dr", "100", "--dz", "10", "--cfl", "0.78"]
    ms4 = ["--use-sbe", "1", "--use-mw", "1", "--W-mw", "11.0", "--margin", "2.2",
           "--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "4", "--Nk", "32", "--M-lin", "12",
           "--dr", "100", "--dz", "10", "--cfl", "0.78"]
    # Thin-sample overlap with 2608.20306 (w0 = 5.0 um, Model A & B)
    run_case("siA_w5_L0.05", BASE_W5 + ["--L", "0.05"] + ms2)
    run_case("siA_w5_L5.0",  BASE_W5 + ["--L", "5.0"] + ms2)
    bB = list(BASE_W5); bB[bB.index("--model") + 1] = "B"
    run_case("siB_w5_L1.0",  bB + ["--L", "1.0"] + ms2)
    run_case("siB_w5_L5.0",  bB + ["--L", "5.0"] + ms2)
    # Thick bulk crystal focused beam (w0 = 2.5 um, z_R_Si = 33.9 um, up to L = 50 um = 86 crystal wavelengths!)
    run_case("siA_w25_L20.0", BASE_W25 + ["--L", "20.0"] + ms4)
    run_case("siA_w25_L50.0", BASE_W25 + ["--L", "50.0"] + ms4)
    # Reversed moving-window Fabry-Perot echo recovery vs static conv_mw_ref_L10
    run_case("siA_w25_L10_fp", BASE_W25 + ["--L", "10.0", "--fp-echo", "1"] + ms4)


def partC():
    # Exact apples-to-apples scaling benchmark (M_lin=12, Nk=32, dr=100, dz=10, w0=2.5 um)
    naive = ["--use-sbe", "1", "--use-mw", "0", "--eps-act", "0.0", "--eps-ret", "0.0",
             "--sr", "1", "--Nk", "32", "--M-lin", "12", "--dr", "100", "--dz", "10", "--cfl", "0.78"]
    ms4 = ["--use-sbe", "1", "--use-mw", "1", "--W-mw", "11.0", "--margin", "2.2",
           "--eps-act", "1e-3", "--eps-ret", "5e-4", "--sr", "4", "--Nk", "32", "--M-lin", "12",
           "--dr", "100", "--dz", "10", "--cfl", "0.78"]
    run_case("scale_naive_L2.0", BASE_W25 + ["--L", "2.0"] + naive, save_planes=False)
    for L in ["1.0", "2.0", "5.0"]:
        run_case(f"scale_ms4_L{L}", BASE_W25 + ["--L", L] + ms4, save_planes=False)


def summarize():
    cases = [
        "bench_vac2", "bench_linL2", "bench_linA3", "bench_linB", "lowfield_sbe",
        "nl_L1_fix", "nl_L1_strong",
        "conv_ref_L5", "conv_mw_ref_L10", "conv_wmw_11.0",
        "c1_ref", "c1_eps1e-2", "c1_eps1e-3", "c1_eps1e-4",
        "c1_sr2", "c1_sr4", "c1_Nk16", "c1_Nk64",
        "c1_M8", "c1_M16", "c1_M24",
        "c1_dr200", "c1_dr50", "c1_dz20", "c1_dz5", "c1_dt14", "c1_dt10", "c1_Rmax14",
        "siA_w5_L0.05", "siA_w5_L5.0", "siB_w5_L1.0", "siB_w5_L5.0",
        "siA_w25_L20.0", "siA_w25_L50.0", "siA_w25_L10_fp",
        "scale_naive_L2.0", "scale_naive_L4.0",
        "scale_ms4_L1.0", "scale_ms4_L2.0", "scale_ms4_L5.0", "scale_ms4_L10.0",
    ]
    save_ang = {
        "nl_L1_strong", "conv_ref_L5", "conv_mw_ref_L10", "conv_wmw_11.0",
        "siA_w5_L0.05", "siA_w5_L5.0", "siB_w5_L1.0", "siB_w5_L5.0",
        "siA_w25_L20.0", "siA_w25_L50.0", "siA_w25_L10_fp",
    }
    summary = {}
    for name in cases:
        mp = os.path.join(TMP, name + "_meta.json")
        if not os.path.exists(mp):
            continue
        print(f"Summarizing {name}...", flush=True)
        with open(mp) as f:
            meta = json.load(f)
        out = {"name": name, "meta": meta}
        if os.path.exists(os.path.join(TMP, name + "_obsR.bin")):
            # Set Rmax cut appropriately
            meta2, ffR, ffT, hR, hT = A.analyze_run(os.path.join(TMP, name), theta_max_deg=45.0, n_theta=91, q_max=13.0)
            out["hR"] = hR
            out["hT"] = hT
            out["Parseval_R_ang"] = ffR["U_ang_J"]
            out["Parseval_R_nf"] = ffR["U_nf_J"]
            out["Parseval_T_ang"] = ffT["U_ang_J"]
            out["Parseval_T_nf"] = ffT["U_nf_J"]
            if name in save_ang:
                np.savez_compressed(
                    os.path.join(DATA_DIR, f"{name}_ff.npz"),
                    q=ffT["q"].astype(np.float32),
                    theta_deg=ffT["theta_deg"].astype(np.float32),
                    SR_avg=ffR["S_avg"].astype(np.float32),
                    SR_H=ffR["S_H"].astype(np.float32),
                    SR_E=ffR["S_E"].astype(np.float32),
                    SR_on=ffR["S_onaxis"].astype(np.float32),
                    ST_avg=ffT["S_avg"].astype(np.float32),
                    ST_H=ffT["S_H"].astype(np.float32),
                    ST_E=ffT["S_E"].astype(np.float32),
                    ST_on=ffT["S_onaxis"].astype(np.float32),
                )
        ax_path = os.path.join(TMP, name + "_axial.bin")
        if os.path.exists(ax_path) and name in save_ang:
            peak_ax, jf, jb, dz, peak_r, dr = A.read_axial(ax_path)
            stride = max(1, len(peak_ax) // 400)
            np.savez_compressed(
                os.path.join(DATA_DIR, f"{name}_axial.npz"),
                z_um=((np.arange(0, len(peak_ax), stride) - jf) * dz * 1e6).astype(np.float32),
                peak_Ex=peak_ax[::stride].astype(np.float32),
                r_um=((np.arange(len(peak_r)) + 0.5) * dr * 1e6).astype(np.float32),
                peak_Ex_r_back=peak_r.astype(np.float32),
            )
        summary[name] = out
    with open(os.path.join(DATA_DIR, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved {len(summary)} cases to {DATA_DIR}/summary.json")


if __name__ == "__main__":
    stage = sys.argv[1]
    if stage == "partA": partA()
    elif stage == "partB": partB()
    elif stage == "partC": partC()
    elif stage == "summarize": summarize()
    elif stage == "all": partA(); partB(); partC(); summarize()
    else: raise SystemExit(f"Unknown: {stage}")
