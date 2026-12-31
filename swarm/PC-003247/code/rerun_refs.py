#!/usr/bin/env python3
"""
Rerun equilibrated moderate-density Series L (L3..L6_wca18_N512) and sync equilibrated
d >= 4 representative prefixes in data/ from seed-1 replicates so no under-equilibrated
d >= 4 files remain in data/.
"""
import concurrent.futures, os, shutil, subprocess, sys, time

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(SUB_DIR, "data")
REP_DIR = os.path.join(DATA_DIR, "replicates")
BUILD_DIR = os.path.join(os.environ.get("TMPDIR", os.path.join(SUB_DIR, ".build")), "build_refs")

sys.path.insert(0, CODE_DIR)
import analyze_nd_anatomy as ana

JOBS = [
    dict(name="L3_wca18_N512", d=3, N=512, phi=0.3903, dt=5e-6, mode="wca", n_exp=18, n_pre_eq=12000, n_eq=10000, n_stat=100, stat_stride=60, n_origins=40, max_lag=16500, stride=400, kvecs=48, seed=7301),
    dict(name="L4_wca18_N512", d=4, N=512, phi=0.2710, dt=5e-6, mode="wca", n_exp=18, n_pre_eq=16000, n_eq=10000, n_stat=100, stat_stride=60, n_origins=40, max_lag=10000, stride=250, kvecs=48, seed=7401),
    dict(name="L5_wca18_N512", d=5, N=512, phi=0.1824, dt=5e-6, mode="wca", n_exp=18, n_pre_eq=20000, n_eq=10000, n_stat=100, stat_stride=60, n_origins=40, max_lag=6500,  stride=180, kvecs=48, seed=7501),
    dict(name="L6_wca18_N512", d=6, N=512, phi=0.1190, dt=5e-6, mode="wca", n_exp=18, n_pre_eq=25000, n_eq=10000, n_stat=100, stat_stride=60, n_origins=40, max_lag=5000,  stride=150, kvecs=48, seed=7601),
]

def run_one(args):
    exe, job = args
    prefix = os.path.join(DATA_DIR, job["name"])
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
    w = info["win_that"]["1.44"]
    print(f"[ref] {job['name']:14s} ({dt_s:5.1f}s) Z={info['Z']:.2f} U/N={info['U_per_N']:.3f} "
          f"gmax={info['g_max']:.3f} S={info['S_k1']:.2f} K0={info['K0_orth_over_Om']:.2f} "
          f"th144: Om/ex={w['Om_over_ex']:.2f} orth/Om={w['orth_over_Om']:.2f} mct/orth={w['mct_over_orth']:.2f} mct/ex={w['mct_over_ex']:.2f} "
          f"Rpar={info['R_par_th144']:.2f} Rperp={info['R_perp_th144']:.3f}", flush=True)
    return job["name"], dt_s

def sync_d4_d6_refs():
    suffixes = ["_summary.txt", "_Sk.csv", "_gr_cr.csv", "_kernels.csv", "_Fqt.csv", "_anatomy.csv", "_anatomy.json"]
    for base in ["H4_wca18_N512", "H5_wca18_N512", "H6_wca18_N512",
                 "H4_wca18_N1024", "H5_wca18_N1024", "H6_wca18_N1024",
                 "HS4_N512", "HS5_N512", "HS6_N512"]:
        for suf in suffixes:
            src = os.path.join(REP_DIR, base + "_s1" + suf)
            dst = os.path.join(DATA_DIR, base + suf)
            if os.path.exists(src):
                shutil.copy2(src, dst)
        # Re-analyze dst so prefix field in _anatomy.json matches base
        ana.analyze_prefix(os.path.join(DATA_DIR, base))
    # Remove stale unused under-equilibrated H4_wca18_N256 single-seed files
    for suf in suffixes:
        p = os.path.join(DATA_DIR, "H4_wca18_N256" + suf)
        if os.path.exists(p):
            os.remove(p)

def main():
    os.makedirs(BUILD_DIR, exist_ok=True)
    exe = os.path.join(BUILD_DIR, "bd_anatomy_nd")
    subprocess.run(["g++", "-O3", "-fno-math-errno", "-fno-trapping-math", "-std=c++17",
                    os.path.join(CODE_DIR, "bd_anatomy_nd.cpp"), "-o", exe], check=True)
    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as ex:
        for _ in ex.map(run_one, [(exe, j) for j in JOBS]):
            pass
    sync_d4_d6_refs()
    print(f"Finished Series L + d>=4 ref sync in {(time.time()-t0)/60.0:.2f} min.", flush=True)

if __name__ == "__main__":
    main()
