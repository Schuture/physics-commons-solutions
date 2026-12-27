#!/usr/bin/env python3
"""Run targeted revision simulations for PC-016136:
  1. Matched common-x_l (0.05, 0.10, 0.20) pocket-spacing & cluster-size suite across
     equilibrium, liquid-cooled (isothermal + ramps), and swap-equilibrated deep glasses
     (N=4096 and N=16384), including spatially shuffled null controls.
  2. Multi-seed N=16384 S_4(q) verification at x_l ~ 0.50 for equilibrium (T=0.14, 0.16),
     liquid-cooled (gamma_c=1e-3, T_h=0.14), and deep swap-equilibrated glass
     (T_f=0.035, T_h=0.16 and 0.17).

Outputs written to data/:
  - pocket_spacing_matched.csv
  - n16384_multiseed_s4.json
  - n16384_multiseed_summary.csv

Uses up to 2 worker processes (set GLASS_HEAT_WORKERS to override).
"""
import concurrent.futures
import csv
import glob
import json
import math
import os
import subprocess
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
ROOT = os.path.abspath(os.path.join(HERE, ".."))
TMP_DIR = os.environ.get("GLASS_HEAT_TMP", os.path.join(ROOT, ".tmp", "rev_runs"))
BIN_PATH = os.path.join(TMP_DIR, "glass_heat")
MAX_WORKERS = int(os.environ.get("GLASS_HEAT_WORKERS", "2"))

sys.path.insert(0, HERE)
import analyze as an

os.makedirs(TMP_DIR, exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)


def run_cmd(cmd, tag=""):
    t0 = time.time()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    dt = time.time() - t0
    if p.returncode != 0:
        raise RuntimeError(f"[{tag}] failed ({p.returncode}):\n{p.stdout}")
    last = [ln for ln in p.stdout.strip().splitlines() if ln.strip()][-1] if p.stdout.strip() else ""
    print(f"[DONE {dt:5.1f}s] {tag}: {last}", flush=True)
    return p.stdout


def compile_binary():
    src = os.path.join(HERE, "glass_heat.cpp")
    run_cmd(["g++", "-O3", "-march=native", "-std=c++17", "-Wall", "-Wextra", src, "-o", BIN_PATH, "-lm"], "compile")


def run_batch(jobs):
    """jobs: list of (tag, cmd_list)"""
    with concurrent.futures.ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = [ex.submit(run_cmd, cmd, tag) for tag, cmd in jobs]
        for f in concurrent.futures.as_completed(futs):
            f.result()


def load_diag_milestones(pfx, targets=(0.05, 0.10, 0.20, 0.50)):
    path = f"{pfx}_diag.csv"
    if not os.path.exists(path):
        return {}
    rows = list(csv.DictReader(open(path)))
    if not rows:
        return {}
    out = {}
    for tgt in targets:
        best = min(rows, key=lambda r: abs(float(r["xl"]) - tgt))
        if abs(float(best["xl"]) - tgt) <= 0.03:
            out[tgt] = best
    return out


def mean_sd(vals):
    v = [float(x) for x in vals if x is not None and math.isfinite(float(x))]
    if not v:
        return float("nan"), float("nan"), 0
    return float(np.mean(v)), (float(np.std(v, ddof=1)) if len(v) > 1 else 0.0), len(v)


def aggregate_s4_group(pfxs):
    q0 = None
    nvec0 = None
    sbs, scs, srs, vbs = [], [], [], []
    xies, xiints, ltrs, xl50s = [], [], [], []
    for pfx in pfxs:
        s4fs = sorted(glob.glob(f"{pfx}_s4_xl*.csv"))
        if not s4fs:
            continue
        best = min(s4fs, key=lambda p: abs(float(p.split("_xl")[1].replace(".csv", "")) - 0.50))
        meta, sr = an.read_csv_comment(best)
        qs = np.array([float(r["q"]) for r in sr])
        sb = np.array([float(r["S4_bin"]) for r in sr])
        sc = np.array([float(r["S4_cb"]) for r in sr])
        srr = np.array([float(r["S4_cr"]) for r in sr])
        nv = np.array([int(r["nvec"]) for r in sr])
        if q0 is None:
            q0 = qs
            nvec0 = nv
            sbs.append(sb); scs.append(sc); srs.append(srr)
        else:
            sbs.append(np.interp(q0, qs, sb))
            scs.append(np.interp(q0, qs, sc))
            srs.append(np.interp(q0, qs, srr))
        vbs.append(float(meta.get("var_b", 0.25)))
        g4f = best.replace("_s4_", "_g4_")
        if os.path.exists(g4f):
            _, gr = an.read_csv_comment(g4f)
            if gr:
                gl = an.g4_lengths([float(r["r"]) for r in gr], [float(r["g4_bin_norm"]) for r in gr])
                xies.append(gl["xi_e"]); xiints.append(gl["xi_int"])
        ms = load_diag_milestones(pfx, targets=(0.50,))
        if 0.50 in ms:
            ltrs.append(0.5 * (float(ms[0.50]["l_liq"]) + float(ms[0.50]["l_gla"])))
            xl50s.append(float(ms[0.50]["xl"]))
    if q0 is None:
        return None, None
    sbm = np.mean(sbs, axis=0)
    scm = np.mean(scs, axis=0)
    srm = np.mean(srs, axis=0)
    vbm = float(np.mean(vbs))
    profile = dict(
        n_seeds=len(sbs),
        q_min=float(q0[0]),
        s4_q=q0.tolist(),
        nvec=nvec0.tolist(),
        s4_bin_mean=sbm.tolist(),
        s4_cb_mean=scm.tolist(),
        s4_cr_mean=srm.tolist(),
        var_b=vbm,
    )
    summary = dict(
        n_seeds=len(sbs),
        q_min=float(q0[0]),
        s4_q0=float(sbm[0]),
        s4_peak=float(np.max(sbm)),
        q_peak=float(q0[int(np.argmax(sbm))]),
        s4_cr_q0=float(srm[0]),
        xl50_mean=mean_sd(xl50s)[0],
        l_tr_mean=mean_sd(ltrs)[0],
        l_tr_sd=mean_sd(ltrs)[1],
        xi_e_mean=mean_sd(xies)[0],
        xi_int_mean=mean_sd(xiints)[0],
    )
    return profile, summary


def main():
    t_start = time.time()
    compile_binary()

    # =========================================================================
    # PART A: Prepare N=4096 base configurations (liquid-cooled & swap-eq)
    # =========================================================================
    print("\n=== PART A: Preparing N=4096 cooled & swap-eq configs ===", flush=True)
    prep_4k = []
    for gc_str in ["1e-02", "1e-03"]:
        for sd in [1, 2, 3]:
            out = os.path.join(TMP_DIR, f"cfg4k_lc_gc{gc_str}_s{sd}.bin")
            if not os.path.exists(out):
                prep_4k.append((f"cool4k_{gc_str}_s{sd}", [
                    BIN_PATH, "cool", "--N", "4096", "--T_start", "0.35", "--T_end", "0.035",
                    "--gamma", gc_str, "--P", "2.31", "--seed", str(2000 + sd), "--out", out,
                ]))
    for sd in [1, 2]:
        out = os.path.join(TMP_DIR, f"cfg4k_lc_gc1e-04_s{sd}.bin")
        if not os.path.exists(out):
            prep_4k.append((f"cool4k_1e-04_s{sd}", [
                BIN_PATH, "cool", "--N", "4096", "--T_start", "0.35", "--T_end", "0.035",
                "--gamma", "1e-4", "--P", "2.31", "--seed", str(2100 + sd), "--out", out,
            ]))
    for Tf_str, teq in [("0.100", "150"), ("0.085", "200"), ("0.070", "250"), ("0.055", "300"), ("0.035", "400")]:
        for sd in [1, 2]:
            out = os.path.join(TMP_DIR, f"cfg4k_swap_Tf{Tf_str}_s{sd}.bin")
            if not os.path.exists(out):
                prep_4k.append((f"eq4k_Tf{Tf_str}_s{sd}", [
                    BIN_PATH, "eq", "--N", "4096", "--T", Tf_str, "--P", "2.31",
                    "--t_eq", teq, "--nswap", "2.0", "--seed", str(3000 + int(float(Tf_str)*1000) + sd),
                    "--out", out,
                ]))
    run_batch(prep_4k)

    # =========================================================================
    # PART B: N=4096 exact-milestone pocket-spacing runs (x_l = 0.05, 0.10, 0.20)
    # =========================================================================
    print("\n=== PART B: N=4096 matched-xl pocket-spacing suite ===", flush=True)
    jobs_4k = []
    groups = []  # (category, label, N, T_h_ref, pfxs)

    # B1. Equilibrium N=4096 (3 seeds each)
    eq_specs = [("0.250", "80", "100"), ("0.200", "80", "150"), ("0.160", "100", "200"),
                ("0.140", "100", "350"), ("0.120", "120", "800"), ("0.110", "150", "2000")]
    for T_str, teq, tdyn in eq_specs:
        pfxs = []
        for sd in [1, 2, 3]:
            pfx = os.path.join(TMP_DIR, f"ps4k_eq_T{T_str}_s{sd}")
            pfxs.append(pfx)
            if not os.path.exists(f"{pfx}_diag.csv"):
                jobs_4k.append((f"ps4k_eq_T{T_str}_s{sd}", [
                    BIN_PATH, "eq", "--N", "4096", "--T", T_str, "--P", "2.31",
                    "--t_eq", teq, "--t_dyn", tdyn, "--diag", "--s4_at_50_only", "--xl_stop", "0.25",
                    "--seed", str(4000 + int(float(T_str)*1000) + sd), "--prefix", pfx,
                ]))
        groups.append(("eq", f"eq_T{T_str}", 4096, float(T_str), pfxs))

    # B2. Liquid-cooled isothermal N=4096
    lc_specs = [
        ("1e-02", [1, 2, 3], [("0.14", "500"), ("0.12", "1200")]),
        ("1e-03", [1, 2, 3], [("0.16", "300"), ("0.14", "500"), ("0.12", "1500")]),
        ("1e-04", [1, 2],    [("0.20", "150"), ("0.16", "300"), ("0.14", "600"), ("0.12", "1800")]),
    ]
    for gc_str, sds, th_list in lc_specs:
        for Th_str, tmax in th_list:
            pfxs = []
            for sd in sds:
                cfg = os.path.join(TMP_DIR, f"cfg4k_lc_gc{gc_str}_s{sd}.bin")
                pfx = os.path.join(TMP_DIR, f"ps4k_lc_gc{gc_str}_Th{Th_str}_s{sd}")
                pfxs.append(pfx)
                if not os.path.exists(f"{pfx}_diag.csv"):
                    jobs_4k.append((f"ps4k_lc_{gc_str}_Th{Th_str}_s{sd}", [
                        BIN_PATH, "heat", "--in", cfg, "--T_h", Th_str, "--P", "2.31",
                        "--t_max", tmax, "--s4_at_50_only", "--xl_stop", "0.25",
                        "--seed", str(5000 + sd), "--prefix", pfx,
                    ]))
            groups.append(("lc_iso", f"lc_gc{gc_str}_Th{Th_str}", 4096, float(Th_str), pfxs))

    # B3. Liquid-cooled ramps N=4096 (2 seeds each)
    ramp_specs = [
        ("1e-03", "1e-02", 0.25, "100"),
        ("1e-03", "1e-03", 0.20, "400"),
        ("1e-03", "1e-04", 0.14, "2000"),
        ("1e-04", "1e-02", 0.25, "100"),
        ("1e-04", "1e-03", 0.20, "400"),
        ("1e-04", "1e-04", 0.14, "2000"),
    ]
    for gc_str, gh_str, Teq_ref, tmax in ramp_specs:
        pfxs = []
        for sd in [1, 2]:
            cfg = os.path.join(TMP_DIR, f"cfg4k_lc_gc{gc_str}_s{sd}.bin")
            pfx = os.path.join(TMP_DIR, f"ps4k_ramp_gc{gc_str}_gh{gh_str}_s{sd}")
            pfxs.append(pfx)
            if not os.path.exists(f"{pfx}_diag.csv"):
                jobs_4k.append((f"ps4k_ramp_{gc_str}_{gh_str}_s{sd}", [
                    BIN_PATH, "heat", "--in", cfg, "--T_start", "0.035", "--gamma_h", gh_str,
                    "--P", "2.31", "--t_max", tmax, "--s4_at_50_only", "--xl_stop", "0.25",
                    "--seed", str(6000 + sd), "--prefix", pfx,
                ]))
        groups.append(("lc_ramp", f"ramp_gc{gc_str}_gh{gh_str}", 4096, Teq_ref, pfxs))

    # B4. Swap-equilibrated deep glass bridge N=4096
    bridge_specs = [
        ("0.100", "0.14", [1, 2], "800"),
        ("0.085", "0.16", [1, 2], "400"),
        ("0.085", "0.14", [1, 2], "900"),
        ("0.070", "0.20", [1, 2], "150"),
        ("0.070", "0.16", [1, 2], "500"),
        ("0.070", "0.14", [1, 2], "2000"),
        ("0.055", "0.20", [1, 2], "150"),
        ("0.055", "0.16", [1, 2], "1500"),
        ("0.055", "0.14", [1],    "4500"),
        ("0.035", "0.20", [1, 2], "200"),
        ("0.035", "0.18", [1, 2], "800"),
        ("0.035", "0.17", [1, 2], "1500"),
        ("0.035", "0.16", [1, 2], "3000"),
    ]
    for Tf_str, Th_str, sds, tmax in bridge_specs:
        pfxs = []
        for sd in sds:
            cfg = os.path.join(TMP_DIR, f"cfg4k_swap_Tf{Tf_str}_s{sd}.bin")
            pfx = os.path.join(TMP_DIR, f"ps4k_swap_Tf{Tf_str}_Th{Th_str}_s{sd}")
            pfxs.append(pfx)
            if not os.path.exists(f"{pfx}_diag.csv"):
                jobs_4k.append((f"ps4k_swap_Tf{Tf_str}_Th{Th_str}_s{sd}", [
                    BIN_PATH, "heat", "--in", cfg, "--T_h", Th_str, "--P", "2.31",
                    "--t_max", tmax, "--s4_at_50_only", "--xl_stop", "0.25",
                    "--seed", str(7000 + sd), "--prefix", pfx,
                ]))
        groups.append(("swap_bridge", f"swap_Tf{Tf_str}_Th{Th_str}", 4096, float(Th_str), pfxs))

    run_batch(jobs_4k)

    # =========================================================================
    # PART C: Multi-seed N=16384 runs (BOTH matched-xl Lp AND S4(q, t_1/2)!)
    # =========================================================================
    print("\n=== PART C: Multi-seed N=16384 S4(q) + matched-xl pocket spacing ===", flush=True)
    prep_16k = []
    for sd in [1, 2, 3]:
        out = os.path.join(TMP_DIR, f"cfg16k_lc_gc1e-03_s{sd}.bin")
        if not os.path.exists(out):
            prep_16k.append((f"cool16k_1e-03_s{sd}", [
                BIN_PATH, "cool", "--N", "16384", "--T_start", "0.35", "--T_end", "0.035",
                "--gamma", "1e-3", "--P", "2.31", "--seed", str(8000 + sd), "--out", out,
            ]))
    for sd in [1, 2]:
        out = os.path.join(TMP_DIR, f"cfg16k_lc_gc1e-04_s{sd}.bin")
        if not os.path.exists(out):
            prep_16k.append((f"cool16k_1e-04_s{sd}", [
                BIN_PATH, "cool", "--N", "16384", "--T_start", "0.35", "--T_end", "0.035",
                "--gamma", "1e-4", "--P", "2.31", "--seed", str(8050 + sd), "--out", out,
            ]))
    for Tf_str, teq, sds, sbase in [
        ("0.035", "350", [1, 2, 3], 8100),
        ("0.055", "250", [1, 2],    8120),
        ("0.070", "200", [1, 2],    8140),
    ]:
        for sd in sds:
            out = os.path.join(TMP_DIR, f"cfg16k_swap_Tf{Tf_str}_s{sd}.bin")
            if not os.path.exists(out):
                prep_16k.append((f"eq16k_Tf{Tf_str}_s{sd}", [
                    BIN_PATH, "eq", "--N", "16384", "--T", Tf_str, "--P", "2.31",
                    "--t_eq", teq, "--nswap", "2.0", "--seed", str(sbase + sd), "--out", out,
                ]))
    run_batch(prep_16k)

    jobs_16k = []
    n16k_groups = []  # (key, category, T_h_ref, pfxs)

    # C1. Equilibrium N=16384 at T=0.140 and T=0.160 (3 seeds each, to xl=0.52)
    for T_str, tdyn in [("0.140", "400"), ("0.160", "250")]:
        pfxs = []
        for sd in [1, 2, 3]:
            pfx = os.path.join(TMP_DIR, f"ms16k_eq_T{T_str}_s{sd}")
            pfxs.append(pfx)
            if not os.path.exists(f"{pfx}_diag.csv"):
                jobs_16k.append((f"ms16k_eq_T{T_str}_s{sd}", [
                    BIN_PATH, "eq", "--N", "16384", "--T", T_str, "--P", "2.31",
                    "--t_eq", "120", "--t_dyn", tdyn, "--diag", "--s4_at_50_only", "--xl_stop", "0.52",
                    "--seed", str(8200 + int(float(T_str)*1000) + sd), "--prefix", pfx,
                ]))
        groups.append(("eq_16k", f"eq_N16384_T{T_str}", 16384, float(T_str), pfxs))
        n16k_groups.append((f"eq_N16384_T{T_str}", "eq_16k", float(T_str), pfxs))

    # C2. Liquid-cooled N=16384 (gamma_c=1e-3 [3 seeds] and 1e-4 [2 seeds], T_h=0.14, to xl=0.52)
    for gc_str, sds, sbase in [("1e-03", [1, 2, 3], 8300), ("1e-04", [1, 2], 8350)]:
        pfxs_lc16 = []
        for sd in sds:
            cfg = os.path.join(TMP_DIR, f"cfg16k_lc_gc{gc_str}_s{sd}.bin")
            pfx = os.path.join(TMP_DIR, f"ms16k_lc_gc{gc_str}_Th0.14_s{sd}")
            pfxs_lc16.append(pfx)
            if not os.path.exists(f"{pfx}_diag.csv"):
                jobs_16k.append((f"ms16k_lc_{gc_str}_Th0.14_s{sd}", [
                    BIN_PATH, "heat", "--in", cfg, "--T_h", "0.14", "--P", "2.31",
                    "--t_max", "600", "--s4_at_50_only", "--xl_stop", "0.52",
                    "--seed", str(sbase + sd), "--prefix", pfx,
                ]))
        groups.append(("lc_16k", f"lc_N16384_gc{gc_str}_Th0.14", 16384, 0.14, pfxs_lc16))
        n16k_groups.append((f"lc_N16384_gc{gc_str}_Th0.14", "lc_16k", 0.14, pfxs_lc16))

    # C3. Deep & crossover swap-eq glass N=16384 (to xl=0.52)
    swap16_specs = [
        ("0.070", "0.14", [1, 2],    "2000", 8460),
        ("0.055", "0.16", [1, 2],    "1500", 8440),
        ("0.035", "0.18", [1, 2, 3], "800",  8420),
        ("0.035", "0.17", [1, 2, 3], "1500", 8400),
        ("0.035", "0.16", [1, 2, 3], "2500", 8400),
    ]
    for Tf_str, Th_str, sds, tmax, sbase in swap16_specs:
        pfxs_sw16 = []
        for sd in sds:
            cfg = os.path.join(TMP_DIR, f"cfg16k_swap_Tf{Tf_str}_s{sd}.bin")
            pfx = os.path.join(TMP_DIR, f"ms16k_swap_Tf{Tf_str}_Th{Th_str}_s{sd}")
            pfxs_sw16.append(pfx)
            if not os.path.exists(f"{pfx}_diag.csv"):
                jobs_16k.append((f"ms16k_swap_Tf{Tf_str}_Th{Th_str}_s{sd}", [
                    BIN_PATH, "heat", "--in", cfg, "--T_h", Th_str, "--P", "2.31",
                    "--t_max", tmax, "--s4_at_50_only", "--xl_stop", "0.52",
                    "--seed", str(sbase + sd), "--prefix", pfx,
                ]))
        groups.append(("swap_16k", f"swap_N16384_Tf{Tf_str}_Th{Th_str}", 16384, float(Th_str), pfxs_sw16))
        n16k_groups.append((f"swap_N16384_Tf{Tf_str}_Th{Th_str}", "swap_16k", float(Th_str), pfxs_sw16))

    run_batch(jobs_16k)

    # =========================================================================
    # AGGREGATE PART 1: Matched common-x_l pocket spacing table
    # =========================================================================
    print("\n=== AGGREGATING MATCHED-x_l POCKET SPACING TABLE ===", flush=True)
    # First collect eq reference Lp(T, xl_target) for N=4096 and N=16384
    eq_lp_map = {}  # (N, T, tgt) -> Lp_mean
    raw_rows = []
    for cat, label, N_val, Th_ref, pfxs in groups:
        ms_list = [load_diag_milestones(p, targets=(0.05, 0.10, 0.20)) for p in pfxs]
        row = dict(category=cat, label=label, N=N_val, T_h_ref=Th_ref, n_runs=len(pfxs))
        for tgt, tag in [(0.05, "05"), (0.10, "10"), (0.20, "20")]:
            hits = [m[tgt] for m in ms_list if tgt in m]
            row[f"xl_{tag}_mean"] = mean_sd([h["xl"] for h in hits])[0]
            row[f"xl_grid_{tag}"] = mean_sd([h["xl_grid"] for h in hits])[0]
            row[f"nc_{tag}"] = mean_sd([h["n_clus"] for h in hits])[0]
            row[f"Lp_{tag}_mean"], row[f"Lp_{tag}_sd"], _ = mean_sd([h["Lp"] for h in hits])
            row[f"Lp_ge2_{tag}"] = mean_sd([h["Lp_ge2"] for h in hits])[0]
            row[f"msz_{tag}"] = mean_sd([h["mean_clus_sz"] for h in hits])[0]
            row[f"max_clus_{tag}"] = mean_sd([h["max_clus"] for h in hits])[0]
            row[f"Lp_shuf_{tag}"] = mean_sd([h["Lp_shuf"] for h in hits])[0]
            row[f"msz_shuf_{tag}"] = mean_sd([h["mean_sz_shuf"] for h in hits])[0]
            row[f"ratio_shuf_{tag}"] = (
                row[f"Lp_{tag}_mean"] / row[f"Lp_shuf_{tag}"]
                if math.isfinite(row[f"Lp_{tag}_mean"]) and math.isfinite(row[f"Lp_shuf_{tag}"]) and row[f"Lp_shuf_{tag}"] > 0
                else float("nan")
            )
            if cat in ("eq", "eq_16k"):
                eq_lp_map[(N_val, round(Th_ref, 3), tgt)] = row[f"Lp_{tag}_mean"]
        raw_rows.append(row)

    def lookup_eq_lp(N_val, T_h, tgt):
        # Use exact N if available, else fallback to 4096 eq interpolation
        avail_Ts = sorted(set(T for (n, T, tg) in eq_lp_map if n == N_val and tg == tgt))
        if not avail_Ts or T_h < avail_Ts[0] - 1e-6 or T_h > avail_Ts[-1] + 1e-6:
            avail_Ts = sorted(set(T for (n, T, tg) in eq_lp_map if n == 4096 and tg == tgt))
            N_use = 4096
        else:
            N_use = N_val
        for T in avail_Ts:
            if abs(T - T_h) < 1e-4:
                return eq_lp_map[(N_use, T, tgt)]
        for i in range(1, len(avail_Ts)):
            if avail_Ts[i - 1] <= T_h <= avail_Ts[i]:
                w = (T_h - avail_Ts[i - 1]) / (avail_Ts[i] - avail_Ts[i - 1])
                return (1.0 - w) * eq_lp_map[(N_use, avail_Ts[i - 1], tgt)] + w * eq_lp_map[(N_use, avail_Ts[i], tgt)]
        return float("nan")

    for r in raw_rows:
        for tgt, tag in [(0.05, "05"), (0.10, "10"), (0.20, "20")]:
            eq_v = lookup_eq_lp(r["N"], r["T_h_ref"], tgt)
            r[f"Lp_eq_ref_{tag}"] = eq_v
            r[f"ratio_eq_{tag}"] = (
                r[f"Lp_{tag}_mean"] / eq_v
                if math.isfinite(r[f"Lp_{tag}_mean"]) and math.isfinite(eq_v) and eq_v > 0
                else float("nan")
            )

    ps_csv = os.path.join(DATA_DIR, "pocket_spacing_matched.csv")
    fnames = list(raw_rows[0].keys())
    with open(ps_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fnames)
        w.writeheader()
        for r in raw_rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"Wrote {ps_csv} ({len(raw_rows)} rows)")

    # Print clean summary
    print(f"\n{'Label':28s} {'N':>5s} | {'xl05':>5s} {'Lp05':>6s} {'shuf':>5s} {'xEq':>5s} {'<sz>':>5s} | {'xl10':>5s} {'Lp10':>6s} {'xEq':>5s} {'<sz>':>5s} | {'xl20':>5s} {'Lp20':>6s} {'xEq':>5s} {'<sz>':>5s}")
    for r in raw_rows:
        print(f"{r['label']:28s} {r['N']:5d} | "
              f"{r['xl_05_mean']:5.3f} {r['Lp_05_mean']:6.2f} {r['Lp_shuf_05']:5.2f} {r['ratio_eq_05']:5.2f} {r['msz_05']:5.2f} | "
              f"{r['xl_10_mean']:5.3f} {r['Lp_10_mean']:6.2f} {r['ratio_eq_10']:5.2f} {r['msz_10']:5.2f} | "
              f"{r['xl_20_mean']:5.3f} {r['Lp_20_mean']:6.2f} {r['ratio_eq_20']:5.2f} {r['msz_20']:5.2f}")

    # =========================================================================
    # AGGREGATE PART 2: Multi-seed N=16384 S4(q) profiles & summary
    # =========================================================================
    print("\n=== AGGREGATING MULTI-SEED N=16384 S4(q) PROFILES ===", flush=True)
    ms_profiles = {}
    ms_summary = []
    for key, cat, Th_ref, pfxs in n16k_groups:
        prof, summ = aggregate_s4_group(pfxs)
        if prof is not None:
            ms_profiles[key] = prof
            summ["label"] = key
            summ["category"] = cat
            summ["T_h_ref"] = Th_ref
            ms_summary.append(summ)

    ms_json = os.path.join(DATA_DIR, "n16384_multiseed_s4.json")
    with open(ms_json, "w") as f:
        json.dump(ms_profiles, f, indent=2)
    ms_csv = os.path.join(DATA_DIR, "n16384_multiseed_summary.csv")
    with open(ms_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ms_summary[0].keys()))
        w.writeheader()
        for r in ms_summary:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"Wrote {ms_json} and {ms_csv}")

    # Run fit_s4_sensitivity.py automatically so s4_fit_sensitivity.csv includes N=16384 multi-seed!
    run_cmd([sys.executable, os.path.join(HERE, "fit_s4_sensitivity.py")], "fit_s4_sensitivity")
    print(f"\nALL REVISION SIMULATIONS COMPLETE in {(time.time() - t_start)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()
