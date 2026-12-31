#!/usr/bin/env python3
"""
Multi-seed, overlapping-origin Brownian dynamics replicate ensemble for PC-003247.
Quantifies run-to-run scatter (independent seeds), system-size scatter (N = 256, 512, 1024),
and matched scaled-time windows t_hat = 2 d^2 t in [0, 0.36], [0, 0.50], [0, 1.00], [0, 1.44]
as well as fixed t <= 0.02 across d = 3, 4, 5, 6 for dense WCA-18 (Series H) and exact HS.

Usage:
  python3 code/run_replicates.py [--batch batch1|batch2|all|aggregate] [--workers 2]
"""
import argparse, concurrent.futures, json, math, os, subprocess, sys, time
import numpy as np

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(SUB_DIR, "data")
REP_DIR = os.path.join(DATA_DIR, "replicates")
BUILD_DIR = os.path.join(os.environ.get("TMPDIR", os.path.join(SUB_DIR, ".build")), "build_rep")

sys.path.insert(0, CODE_DIR)
import analyze_nd_anatomy as ana

# Matched high-density Series H parameters (phi_eff / phi_mct(d) ~ 0.90)
WCA18_PHI = {3: 0.4683, 4: 0.3242, 5: 0.2208, 6: 0.1476}
HS_PHI    = {3: 0.4754, 4: 0.3308, 5: 0.2264, 6: 0.1521}

# Equilibrated configurations: canonical BAOAB Langevin MD pre-equilibration for WCA-18
# and exact asynchronous Event-Driven MD pre-equilibration for HS (MSD_pre ~ 1-4 sigma^2),
# followed by Brownian dynamics thermalization n_eq steps (verified stationary in check_equilibration.py).
# Parameters matched to cover t_hat = 2 d^2 t >= 1.48 and t >= 0.02 in every dimension.
WCA_CFG = {
    3: dict(dt=5e-6, n_pre_eq=12000, n_eq=10000, n_stat=100, stat_stride=80, max_lag=16500, stride=400),
    4: dict(dt=5e-6, n_pre_eq=16000, n_eq=10000, n_stat=100, stat_stride=80, max_lag=9500,  stride=250),
    5: dict(dt=5e-6, n_pre_eq=20000, n_eq=10000, n_stat=100, stat_stride=60, max_lag=6000,  stride=180),
    6: dict(dt=5e-6, n_pre_eq=25000, n_eq=10000, n_stat=100, stat_stride=60, max_lag=4500,  stride=150),
}
HS_CFG = {
    3: dict(dt=1e-5, n_pre_eq=1000, n_eq=8000, n_stat=100, stat_stride=80, max_lag=8250, stride=200),
    4: dict(dt=1e-5, n_pre_eq=2000, n_eq=8000, n_stat=100, stat_stride=80, max_lag=4750, stride=140),
    5: dict(dt=1e-5, n_pre_eq=4000, n_eq=8000, n_stat=100, stat_stride=60, max_lag=3000, stride=100),
    6: dict(dt=1e-5, n_pre_eq=8000, n_eq=8000, n_stat=100, stat_stride=60, max_lag=2250, stride=80),
}

def build_jobs(batch):
    jobs = []
    if batch in ("batch1", "all"):
        # WCA-18 H N=256 in d=3 (5 independent seeds) - checks Reviewer 2's N=256 point
        for s_idx, seed in enumerate([2301, 2302, 2303, 2304, 2305], 1):
            c = WCA_CFG[3]
            jobs.append(dict(group="WCA18_H_N256", d=3, N=256, phi=WCA18_PHI[3], mode="wca", n_exp=18,
                             n_origins=80, kvecs=64, seed=seed, name=f"H3_wca18_N256_s{s_idx}", **c))
        # WCA-18 H N=512 in d=3,4,5,6 (5 independent seeds each)
        for d in [3, 4, 5, 6]:
            c = WCA_CFG[d]
            for s_idx in range(1, 6):
                seed = 3000 + 100 * d + s_idx
                jobs.append(dict(group="WCA18_H_N512", d=d, N=512, phi=WCA18_PHI[d], mode="wca", n_exp=18,
                                 n_origins=80, kvecs=64, seed=seed, name=f"H{d}_wca18_N512_s{s_idx}", **c))
        # Exact HS N=512 in d=3,4,5,6 (4 independent seeds each)
        for d in [3, 4, 5, 6]:
            c = HS_CFG[d]
            for s_idx in range(1, 5):
                seed = 5000 + 100 * d + s_idx
                jobs.append(dict(group="HS_N512", d=d, N=512, phi=HS_PHI[d], mode="hs", n_exp=0,
                                 n_origins=80, kvecs=64, seed=seed, name=f"HS{d}_N512_s{s_idx}", **c))
    if batch in ("batch2", "all"):
        # WCA-18 H N=1024 in d=3,4 (3 seeds) and d=5,6 (5 seeds to tighten high-d scatter!)
        for d in [3, 4, 5, 6]:
            c = WCA_CFG[d]
            n_seeds = 5 if d in (5, 6) else 3
            for s_idx in range(1, n_seeds + 1):
                seed = 4000 + 100 * d + s_idx
                jobs.append(dict(group="WCA18_H_N1024", d=d, N=1024, phi=WCA18_PHI[d], mode="wca", n_exp=18,
                                 n_origins=60, kvecs=64, seed=seed, name=f"H{d}_wca18_N1024_s{s_idx}", **c))
    return jobs

def run_one(args):
    exe, job = args
    prefix = os.path.join(REP_DIR, job["name"])
    json_path = prefix + "_anatomy.json"
    if os.path.exists(json_path):
        print(f"[skip] {job['name']} already done", flush=True)
        return job["name"], 0.0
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
    ana.analyze_prefix(prefix)
    dt_s = time.time() - t0
    print(f"[done] {job['name']} in {dt_s:.1f}s", flush=True)
    return job["name"], dt_s

def aggregate():
    all_jobs = build_jobs("all")
    grouped = {}
    rows = []
    for j in all_jobs:
        jp = os.path.join(REP_DIR, j["name"] + "_anatomy.json")
        if not os.path.exists(jp):
            continue
        info = json.load(open(jp))
        key = (j["group"], j["d"], j["N"])
        grouped.setdefault(key, []).append(info)

    summary = []
    for key in sorted(grouped.keys()):
        group, d, N = key
        items = grouped[key]
        n = len(items)
        def stats(vals):
            arr = np.array([v for v in vals if v is not None and not math.isnan(v)], dtype=float)
            if len(arr) == 0:
                return float('nan'), float('nan'), float('nan')
            mean = float(np.mean(arr))
            sd = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
            sem = sd / math.sqrt(len(arr))
            return mean, sd, sem

        rec = {
            "group": group, "d": d, "N": N, "n_seeds": n,
            "phi_eff": float(np.mean([x["phi_eff"] for x in items])),
        }
        for field, fn in [
            ("Z", lambda x: x.get("Z", float('nan'))),
            ("U_per_N", lambda x: x.get("U_per_N", float('nan'))),
            ("MSD_pre", lambda x: x.get("MSD_pre", float('nan'))),
            ("g_max", lambda x: x["g_max"]),
            ("S_k1", lambda x: x["S_k1"]),
            ("GLE_err", lambda x: x["GLE_rec_err"]),
            ("K0_orth_over_Om", lambda x: x.get("K0_orth_over_Om", float('nan'))),
            ("R_par_th144", lambda x: x.get("R_par_th144", float('nan'))),
            ("R_perp_th144", lambda x: x.get("R_perp_th144", float('nan'))),
            ("t002_Om_ex", lambda x: x["win_t002"]["Om_over_ex"]),
            ("t002_orth_Om", lambda x: x["win_t002"]["orth_over_Om"]),
            ("t002_mct_orth", lambda x: x["win_t002"]["mct_over_orth"]),
            ("t002_mct_ex", lambda x: x["win_t002"]["mct_over_ex"]),
            ("th036_Om_ex", lambda x: x["win_that"]["0.36"]["Om_over_ex"]),
            ("th036_orth_Om", lambda x: x["win_that"]["0.36"]["orth_over_Om"]),
            ("th036_mct_orth", lambda x: x["win_that"]["0.36"]["mct_over_orth"]),
            ("th036_mct_ex", lambda x: x["win_that"]["0.36"]["mct_over_ex"]),
            ("th050_mct_ex", lambda x: x["win_that"]["0.50"]["mct_over_ex"]),
            ("th100_Om_ex", lambda x: x["win_that"]["1.00"]["Om_over_ex"]),
            ("th100_orth_Om", lambda x: x["win_that"]["1.00"]["orth_over_Om"]),
            ("th100_mct_orth", lambda x: x["win_that"]["1.00"]["mct_over_orth"]),
            ("th100_mct_ex", lambda x: x["win_that"]["1.00"]["mct_over_ex"]),
            ("th144_Om_ex", lambda x: x["win_that"]["1.44"]["Om_over_ex"]),
            ("th144_orth_Om", lambda x: x["win_that"]["1.44"]["orth_over_Om"]),
            ("th144_mct_orth", lambda x: x["win_that"]["1.44"]["mct_over_orth"]),
            ("th144_mct_ex", lambda x: x["win_that"]["1.44"]["mct_over_ex"]),
        ]:
            m, sd, sem = stats([fn(x) for x in items])
            rec[field + "_mean"] = m
            rec[field + "_sd"] = sd
            rec[field + "_sem"] = sem
        summary.append(rec)

    out_json = os.path.join(DATA_DIR, "replicates_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)

    out_csv = os.path.join(DATA_DIR, "replicates_summary.csv")
    if summary:
        keys = list(summary[0].keys())
        with open(out_csv, "w") as f:
            f.write(",".join(keys) + "\n")
            for r in summary:
                f.write(",".join(str(r[k]) for k in keys) + "\n")

    print("\n=== AGGREGATED REPLICATE SUMMARY (mean +/- SEM across independent seeds) ===")
    for r in summary:
        print(f"{r['group']:14s} d={r['d']} N={r['N']:4d} (n={r['n_seeds']}) "
              f"GLE={r['GLE_err_mean']:.4f} | K0={r['K0_orth_over_Om_mean']:.2f}+/-{r['K0_orth_over_Om_sem']:.2f} | "
              f"t<=0.02 mct/ex={r['t002_mct_ex_mean']:.3f}+/-{r['t002_mct_ex_sem']:.3f} | "
              f"th<=0.36 mct/ex={r['th036_mct_ex_mean']:.3f}+/-{r['th036_mct_ex_sem']:.3f} | "
              f"th<=1.00 mct/ex={r['th100_mct_ex_mean']:.3f}+/-{r['th100_mct_ex_sem']:.3f} | "
              f"th<=1.44 mct/ex={r['th144_mct_ex_mean']:.3f}+/-{r['th144_mct_ex_sem']:.3f} | "
              f"th<=1.44 mct/orth={r['th144_mct_orth_mean']:.2f}+/-{r['th144_mct_orth_sem']:.2f}")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch", choices=["batch1", "batch2", "all", "aggregate"], default="all")
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    os.makedirs(REP_DIR, exist_ok=True)
    os.makedirs(BUILD_DIR, exist_ok=True)

    if args.batch == "aggregate":
        aggregate()
        return

    exe = os.path.join(BUILD_DIR, "bd_anatomy_nd")
    subprocess.run(["g++", "-O3", "-fno-math-errno", "-fno-trapping-math", "-std=c++17",
                    os.path.join(CODE_DIR, "bd_anatomy_nd.cpp"), "-o", exe], check=True)
    jobs = build_jobs(args.batch)
    print(f"Launching {len(jobs)} jobs ({args.batch}) on {args.workers} workers...", flush=True)
    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
        for nm, dt_s in ex.map(run_one, [(exe, j) for j in jobs]):
            pass
    print(f"Finished {args.batch} in {(time.time() - t0)/60.0:.2f} min.", flush=True)
    aggregate()

if __name__ == "__main__":
    main()
