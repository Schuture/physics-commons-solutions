#!/usr/bin/env python3
"""
Waiting-time equilibration verification across d = 3, 4, 5, 6 for both dense WCA-18 (Series H)
and exact Brownian hard spheres (N = 512).

For every dimension d = 3..6 and both interaction models (WCA-18 and exact HS), compares:
  1. old_BD: original short pure-BD equilibration (showing non-equilibrium drift in d = 4, 5, 6)
  2. eq_1x: production canonical pre-equilibration (BAOAB MD for WCA-18 / exact EDMD for HS) + BD thermalization
  3. eq_2x_longBD: 2x longer pre-equilibration + 5x longer BD waiting time (proving waiting-time independence)
  4. pure_BD_long (in d = 5, 6 WCA-18 and d = 6 HS): pure BD from scratch for t_w = 1.0-1.2 (200k WCA / 120k HS steps),
     confirming convergence of pure BD to the exact same stationary equilibrium state.

Saves full table to data/equilibration_check.{csv,json}.
"""
import argparse, concurrent.futures, json, os, subprocess, sys, time
import numpy as np

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(SUB_DIR, "data")
EQ_DIR = os.path.join(os.environ.get("TMPDIR", os.path.join(SUB_DIR, ".build")), "eq_check_runs")
BUILD_DIR = os.path.join(os.environ.get("TMPDIR", os.path.join(SUB_DIR, ".build")), "build_eq")

sys.path.insert(0, CODE_DIR)
import analyze_nd_anatomy as ana

WCA18_PHI = {3: 0.4683, 4: 0.3242, 5: 0.2208, 6: 0.1476}
HS_PHI    = {3: 0.4754, 4: 0.3308, 5: 0.2264, 6: 0.1521}

WCA_OLD_EQ = {3: 18000, 4: 14000, 5: 12000, 6: 10000}
WCA_PRE    = {3: 12000, 4: 16000, 5: 20000, 6: 25000}
WCA_LAG    = {3: 16500, 4: 9500,  5: 6000,  6: 4500}
WCA_STRIDE = {3: 400,   4: 250,   5: 180,   6: 150}

HS_OLD_EQ  = {3: 12000, 4: 10000, 5: 9000,  6: 8000}
HS_PRE     = {3: 1000,  4: 2000,  5: 4000,  6: 8000}
HS_LAG     = {3: 8250,  4: 4750,  5: 3000,  6: 2250}
HS_STRIDE  = {3: 200,   4: 140,   5: 100,   6: 80}

def build_jobs():
    jobs = []
    # WCA-18 d = 3, 4, 5, 6 (N = 512)
    for d in [3, 4, 5, 6]:
        seed = 3000 + 100 * d + 1
        phi = WCA18_PHI[d]
        common = dict(d=d, N=512, phi=phi, mode="wca", n_exp=18, dt=5e-6,
                      n_stat=100, stat_stride=60, n_origins=40, max_lag=WCA_LAG[d],
                      stride=WCA_STRIDE[d], kvecs=64, seed=seed)
        jobs.append(dict(stage="old_BD", n_pre_eq=0, n_eq=WCA_OLD_EQ[d],
                         name=f"eq_wca_d{d}_oldBD", **common))
        jobs.append(dict(stage="eq_1x", n_pre_eq=WCA_PRE[d], n_eq=10000,
                         name=f"eq_wca_d{d}_1x", **common))
        jobs.append(dict(stage="eq_2x_longBD", n_pre_eq=2 * WCA_PRE[d], n_eq=50000,
                         name=f"eq_wca_d{d}_2x_longBD", **common))
        if d in (5, 6):
            jobs.append(dict(stage="pure_BD_200k", n_pre_eq=0, n_eq=200000,
                             name=f"eq_wca_d{d}_pureBD200k", **common))
    # Exact HS d = 3, 4, 5, 6 (N = 512)
    for d in [3, 4, 5, 6]:
        seed = 5000 + 100 * d + 1
        phi = HS_PHI[d]
        common = dict(d=d, N=512, phi=phi, mode="hs", n_exp=0, dt=1e-5,
                      n_stat=100, stat_stride=60, n_origins=40, max_lag=HS_LAG[d],
                      stride=HS_STRIDE[d], kvecs=64, seed=seed)
        jobs.append(dict(stage="old_BD", n_pre_eq=0, n_eq=HS_OLD_EQ[d],
                         name=f"eq_hs_d{d}_oldBD", **common))
        jobs.append(dict(stage="eq_1x", n_pre_eq=HS_PRE[d], n_eq=8000,
                         name=f"eq_hs_d{d}_1x", **common))
        jobs.append(dict(stage="eq_2x_longBD", n_pre_eq=2 * HS_PRE[d], n_eq=40000,
                         name=f"eq_hs_d{d}_2x_longBD", **common))
        if d == 6:
            jobs.append(dict(stage="pure_BD_120k", n_pre_eq=0, n_eq=120000,
                             name=f"eq_hs_d{d}_pureBD120k", **common))
    return jobs

def run_one(args):
    exe, job = args
    prefix = os.path.join(EQ_DIR, job["name"])
    t0 = time.time()
    cmd = [
        exe,
        str(job["d"]), str(job["N"]), f"{job['phi']:.6f}", "1.0", f"{job['dt']:.2e}",
        job["mode"], str(job["n_exp"]),
        str(job["n_eq"]), str(job["n_stat"]), str(job["stat_stride"]),
        str(job["n_origins"]), str(job["max_lag"]), str(job["seed"]),
        prefix, str(job["stride"]), str(job["kvecs"]), str(job["n_pre_eq"]),
    ]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, env=env)
    info = ana.analyze_prefix(prefix)
    dt_s = time.time() - t0
    w144 = info["win_that"]["1.44"]
    rec = {
        "mode": job["mode"], "d": job["d"], "N": job["N"], "seed": job["seed"],
        "stage": job["stage"], "n_pre_eq": job["n_pre_eq"], "n_eq": job["n_eq"],
        "t_eq_BD": job["n_eq"] * job["dt"],
        "MSD_pre": info["MSD_pre"], "MSD_eq": info["MSD_eq"], "aux_pre": info["aux_pre"],
        "U_per_N": info["U_per_N"], "Z": info["Z"], "g_max": info["g_max"], "S_k1": info["S_k1"],
        "K0_orth_over_Om": info["K0_orth_over_Om"],
        "th144_Om_ex": w144["Om_over_ex"], "th144_orth_Om": w144["orth_over_Om"],
        "th144_mct_orth": w144["mct_over_orth"], "th144_mct_ex": w144["mct_over_ex"],
        "R_par_th144": info["R_par_th144"], "GLE_err": info["GLE_rec_err"],
        "wall_s": round(dt_s, 1),
    }
    print(f"[eq] {job['name']:24s} ({dt_s:5.1f}s) MSD_pre={rec['MSD_pre']:.2f} MSD_eq={rec['MSD_eq']:.2f} "
          f"U/N={rec['U_per_N']:.3f} Z={rec['Z']:.2f} gmax={rec['g_max']:.3f} "
          f"K0={rec['K0_orth_over_Om']:.2f} mct/orth={rec['th144_mct_orth']:.2f} mct/ex={rec['th144_mct_ex']:.2f}",
          flush=True)
    return rec

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    os.makedirs(EQ_DIR, exist_ok=True)
    os.makedirs(BUILD_DIR, exist_ok=True)
    exe = os.path.join(BUILD_DIR, "bd_anatomy_nd")
    subprocess.run(["g++", "-O3", "-fno-math-errno", "-fno-trapping-math", "-std=c++17",
                    os.path.join(CODE_DIR, "bd_anatomy_nd.cpp"), "-o", exe], check=True)
    jobs = build_jobs()
    print(f"Running {len(jobs)} waiting-time equilibration checks on {args.workers} workers...", flush=True)
    t0 = time.time()
    rows = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
        for r in ex.map(run_one, [(exe, j) for j in jobs]):
            rows.append(r)
    out_json = os.path.join(DATA_DIR, "equilibration_check.json")
    with open(out_json, "w") as f:
        json.dump(rows, f, indent=2)
    out_csv = os.path.join(DATA_DIR, "equilibration_check.csv")
    keys = list(rows[0].keys())
    with open(out_csv, "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(str(r[k]) for k in keys) + "\n")
    print(f"Completed all {len(rows)} waiting-time checks in {(time.time()-t0)/60.0:.2f} min.", flush=True)
    print(f"Saved {out_csv} and {out_json}", flush=True)

if __name__ == "__main__":
    main()
