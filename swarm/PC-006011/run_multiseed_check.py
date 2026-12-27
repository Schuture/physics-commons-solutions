#!/usr/bin/env python3
"""
Deterministic multi-seed check quantifying seed-to-seed variance from the
2L-2 conserved qx=0 / qy=0 Eshelby zero modes initialized in epm_dynamic.cpp:init_state().

Runs full diff_u + inst_u L in {32, 64} D_T sweeps for 3 independent seeds (1, 2, 3)
at N=4000 (L=32) and N=3000 (L=64) -- alongside the primary seed=12345 sweep in
data/qs_summary.tsv -- writing data/qs_multiseed_check.tsv.
"""
import argparse
import concurrent.futures
import os
import subprocess
import time
import numpy as np
from run_qs_sweep import compute_qs_metrics

SEEDS = [1, 2, 3]
SPECS = []
for s in SEEDS:
    SPECS.append(("inst", 32, 0.0, 4.0, 4000, s))
    SPECS.append(("inst", 64, 0.0, 4.0, 3000, s))
    for DT in [64.0, 16.0, 4.0, 1.0, 0.25]:
        SPECS.append(("diff", 32, 0.0, DT, 4000, s))
    for DT in [64.0, 16.0, 4.0, 1.0]:
        SPECS.append(("diff", 64, 0.0, DT, 3000, s))


def compile_if_needed(binary, cpp):
    if os.path.exists(binary):
        return
    os.makedirs(os.path.dirname(os.path.abspath(binary)), exist_ok=True)
    for lib_arg in ["-lfftw3", "/lib/x86_64-linux-gnu/libfftw3.so.3"]:
        cmd = ["g++", "-O3", "-std=c++20", "-march=native", cpp, lib_arg, "-lm", "-o", binary]
        if subprocess.run(cmd, stderr=subprocess.DEVNULL).returncode == 0:
            return
    raise RuntimeError("Failed to compile epm_dynamic.cpp with libfftw3")


def run_one(args):
    binp, workdir, spec, force = args
    prop, L, eta, DT, n_aval, seed = spec
    tag = f"ms_{prop}_L{L}_DT{DT:g}_s{seed}"
    outp = os.path.join(workdir, tag)
    aval_fn = outp + "_aval.tsv"
    if force or not os.path.exists(aval_fn):
        subprocess.run([
            binp, "--mode", "qs", "--prop", prop, "--L", str(L),
            "--nu2", "0.70", "--DT", f"{DT:g}", "--dt", "0.2",
            "--eta", f"{eta:g}", "--warm_strain", "12.0",
            "--n_aval", str(n_aval), "--seed", str(seed), "--out", outp,
        ], check=True)
    m = compute_qs_metrics(aval_fn, L)
    m.update(dict(prop=prop, L=L, eta=eta, DT=DT, seed=seed))
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default="./epm_dynamic")
    ap.add_argument("--cpp", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "epm_dynamic.cpp"))
    ap.add_argument("--workdir", default="./_multiseed_raw")
    ap.add_argument("--data-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    compile_if_needed(args.binary, args.cpp)
    os.makedirs(args.workdir, exist_ok=True)
    os.makedirs(args.data_dir, exist_ok=True)

    # Heaviest first
    ordered = sorted(SPECS, key=lambda x: (x[1]**2 * x[4] * (3 if x[0] == "diff" else 1) / x[3]), reverse=True)
    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
        rows = list(ex.map(run_one, [(args.binary, args.workdir, s, args.force) for s in ordered]))
    rows.sort(key=lambda r: (r["seed"], r["prop"], r["L"], r["DT"]))
    outp = os.path.join(args.data_dir, "qs_multiseed_check.tsv")
    cols = ["prop", "L", "eta", "DT", "N", "seed", "mean_sig", "S2_S1", "S2_S1_se", "T2_T1", "T2_T1_se", "T95", "T95_se"]
    with open(outp, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            vals = [str(r[c]) if isinstance(r[c], (str, int, np.integer)) else f"{float(r[c]):.6g}" for c in cols]
            f.write("\t".join(vals) + "\n")
    print(f"Wrote {outp} ({len(rows)} rows) in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
