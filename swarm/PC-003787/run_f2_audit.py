#!/usr/bin/env python3
"""Focused F2 smoothing comparison & standing-wave phase audit for PC-003787.

Produces f2_smoothing_audit.csv covering:
  A1_F2_matched_conv : Exact matched k1/|H0| runs for ekpx (N_ekp~1.54) and xue (w=0, N_ekp=0)
                       at N=512 across all 14 bouncing F2 wavenumbers (1.0..50.6), plus
                       3-resolution N=256, 512, 1024 verification at all 7 key modes
                       k1/|H0| in {1.0, 3.2, 6.3, 11.1, 15.8, 44.0, 50.6} (both endpoints of
                       [1.0, 3.2] and [11.1, 44.0], the 15.8 peak, and both reversals 6.3, 50.6).
  A2_F2_phase_scan   : Fine N=256 matched k1/|H0| scan around 6.3 (5.5..7.5) and 50.6 (47.0..52.5)
                       plus pre-bounce standing-wave oscillation diagnostics (last node/antinode
                       before bounce and gradient fraction at first bounce).
  A3_sync_xue_cutoff : Synchronous-gauge (sync1d_bounce.cpp) upper bounce wavenumber cutoff for
                       the matched w=0 xue control at k1/|H0| in {50.6, 52.0, 53.2, 53.5, 53.8, 57.0}
                       (N=256, 512, H_crunch_stop=50000), providing an apples-to-apples synchronous
                       comparison against S6_C8_sync for ekpx.
  A4_F2_quadrature_ko: (i) Dissipation (eps_ko in {0.05, 0.10}) and timestep (c_dyn=0.01) sensitivity
                       at N=512 for both control-favored reversals (6.3, 50.6), and
                       (ii) 6-quadrature initial standing-wave phase rotation
                       (f1 = 0.03 cos(theta), f0 = k1*0.03 sin(theta), theta in {30,60,90,120,150} deg,
                       paired with theta=0 in A1) across all 7 key wavenumbers
                       {1.0, 3.2, 6.3, 11.1, 15.8, 44.0, 50.6} at N=256.

Uses at most 2 parallel workers.
Usage: OMP_NUM_THREADS=1 python3 run_f2_audit.py [--resume]
"""
import argparse
import concurrent.futures
import csv
import json
import math
import os
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
WORK = Path(os.environ.get("TMPDIR", str(Path.cwd() / ".tmp"))) / "pc003787"
WORK.mkdir(parents=True, exist_ok=True)
SRC = ROOT / "gh1d_bounce.cpp"
BIN = Path(os.environ.get("GH1D_BIN", str(WORK / "gh1d_bounce")))
SSRC = ROOT / "sync1d_bounce.cpp"
SBIN = Path(os.environ.get("SYNC1D_BIN", str(WORK / "sync1d_bounce")))
MAX_WORKERS = 2
LAM = -0.3


def compile_if_needed():
    for src, b in [(SRC, BIN), (SSRC, SBIN)]:
        if not b.exists() or b.stat().st_mtime < src.stat().st_mtime:
            b.parent.mkdir(parents=True, exist_ok=True)
            cmd = ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-o", str(b), str(src), "-lm"]
            print("Compiling:", " ".join(cmd), flush=True)
            subprocess.check_call(cmd)


def ekpx_H0():
    s0 = 0.5 * (1.0 + math.tanh(0.8 / 0.5))
    V0p = -0.1 * math.exp(-3.2) * s0 + 0.51 * 0.1 * math.exp(-math.sqrt(3.0) * 0.8) * (1.0 - s0)
    pd0 = -math.sqrt(2.0 * 0.1 * math.exp(-3.2) * 16.0 / 10.0)
    rhop0 = 0.5 * pd0 * pd0 + V0p
    return math.sqrt((rhop0 - rhop0 / 30.0) / 3.0)


def xue_H0():
    V = 0.1
    pd0 = -math.sqrt(2.0 * 3.0 * V / 3.0)
    rhop0 = 0.5 * pd0 * pd0 + V
    return math.sqrt((rhop0 - rhop0 / 30.0) / 3.0)


def run_one(tag, model, kr, N, H_bg, record_ts=False, meta=None, timeout=300,
            eps_ko=0.025, c_dyn=0.02, f0=0.0, f1=0.03):
    k1 = kr * H_bg
    oj = WORK / f"_f2a_{tag}.json"
    ts = WORK / f"_f2a_{tag}_ts.csv"
    if model == "ekpx":
        args = [
            "--model", "ekpx", "--c", "4.0", "--V0", "0.1", "--phib", "0.0", "--D", "0.5", "--fm", "0.51",
            "--phi0", "0.8", "--r0", "30.0", "--k1", f"{k1:.6f}", "--f0", f"{f0:.8f}", "--f1", f"{f1:.8f}", "--lam", str(LAM),
            "--N", str(N), "--cfl", "0.35", "--c_dyn", str(c_dyn), "--eps_ko", str(eps_ko),
            "--dt_max", "0.5", "--t_max", "1200", "--rel_expand_stop", "0.8", "--H_crunch_stop", "500",
            "--max_steps", "400000", "--summary_json", str(oj), "--quiet",
        ]
    else:
        args = [
            "--model", "xue", "--c", f"{math.sqrt(3.0):.15g}", "--V0", "0.1", "--phi0", "0.0", "--r0", "30.0",
            "--k1", f"{k1:.6f}", "--f0", f"{f0:.8f}", "--f1", f"{f1:.8f}", "--lam", str(LAM),
            "--N", str(N), "--cfl", "0.35", "--c_dyn", str(c_dyn), "--eps_ko", str(eps_ko),
            "--dt_max", "0.5", "--t_max", "500", "--rel_expand_stop", "0.8", "--H_crunch_stop", "500",
            "--max_steps", "400000", "--summary_json", str(oj), "--quiet",
        ]
    if record_ts:
        args += ["--ts_csv", str(ts), "--out_every", "1"]
    t0 = time.time()
    try:
        subprocess.run([str(BIN)] + args, check=True, timeout=timeout, capture_output=True)
        d = json.load(open(oj))
        oj.unlink(missing_ok=True)
    except subprocess.TimeoutExpired:
        d = {"status": "timeout", "outcome": "timeout", "stop_reason": "timeout"}
    except subprocess.CalledProcessError as e:
        d = {"status": "error", "outcome": "error", "stop_reason": e.stderr.decode(errors="replace")[:200]}

    # Extract standing-wave oscillation diagnostics if time-series was requested
    if record_ts and ts.exists() and d.get("status") == "ok":
        rows = list(csv.DictReader(open(ts)))
        ts.unlink(missing_ok=True)
        tb = float(d.get("first_tb", -1.0))
        pre = [r for r in rows if float(r["t"]) <= tb] if tb > 0 else rows
        gps = [float(r["gphi_Echi_max"]) for r in pre]
        tts = [float(r["t"]) for r in pre]
        maxima = [(tts[j], gps[j]) for j in range(1, len(gps) - 1) if gps[j] > gps[j - 1] and gps[j] > gps[j + 1]]
        minima = [(tts[j], gps[j]) for j in range(1, len(gps) - 1) if gps[j] < gps[j - 1] and gps[j] < gps[j + 1]]
        d["gp_at_first_tb"] = gps[-1] if gps else ""
        d["n_prebounce_nodes"] = len(minima)
        d["last_node_t"] = minima[-1][0] if minima else ""
        d["last_node_gp"] = minima[-1][1] if minima else ""
        d["last_antinode_t"] = maxima[-1][0] if maxima else ""
        d["last_antinode_gp"] = maxima[-1][1] if maxima else ""
    elif ts.exists():
        ts.unlink(missing_ok=True)

    d["tag"] = tag
    d["wall_s"] = round(time.time() - t0, 3)
    if meta:
        d.update(meta)
    return d


def run_sync_xue(tag, kr, N, H_bg, meta=None, timeout=300):
    k1 = kr * H_bg
    oj = WORK / f"_f2s_{tag}.json"
    args = [
        "--model", "xue", "--c", f"{math.sqrt(3.0):.15g}", "--V0", "0.1", "--phi0", "0.0", "--r0", "30.0",
        "--k1", f"{k1:.6f}", "--f1", "0.03", "--lam", str(LAM),
        "--N", str(N), "--cfl", "0.35", "--c_dyn", "0.01", "--eps_ko", "0.025",
        "--dt_max", "0.02", "--tau_max", "100.0", "--rel_expand_stop", "0.8", "--H_crunch_stop", "50000",
        "--summary_json", str(oj), "--quiet",
    ]
    t0 = time.time()
    try:
        subprocess.run([str(SBIN)] + args, check=True, timeout=timeout, capture_output=True)
        d = json.load(open(oj))
        oj.unlink(missing_ok=True)
    except subprocess.TimeoutExpired:
        d = {"status": "timeout", "outcome": "timeout", "stop_reason": "timeout"}
    except subprocess.CalledProcessError as e:
        d = {"status": "error", "outcome": "error", "stop_reason": e.stderr.decode(errors="replace")[:200]}
    d["tag"] = tag
    d["wall_s"] = round(time.time() - t0, 3)
    if meta:
        d.update(meta)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resume", action="store_true")
    cli = ap.parse_args()
    compile_if_needed()
    H_ek, H_xu = ekpx_H0(), xue_H0()

    jobs = []
    # A1: Matched N=512 across all 14 bouncing F2 wavenumbers + N=256/1024 at all 7 key points
    f2_krs = [1.0, 1.6, 2.4, 3.2, 4.8, 6.3, 8.5, 9.5, 11.1, 15.8, 25.3, 38.0, 44.0, 50.6]
    conv3_krs = [1.0, 3.2, 6.3, 11.1, 15.8, 44.0, 50.6]
    for kr in f2_krs:
        nlist = [256, 512, 1024] if kr in conv3_krs else [512]
        for N in nlist:
            for mod, Hbg in [("ekpx", H_ek), ("xue", H_xu)]:
                tag = f"A1_{mod}_kH{kr:04.1f}_N{N}"
                rec_ts = (N == 256 and kr in conv3_krs)
                jobs.append(("gh", (
                    tag, mod, kr, N, Hbg, rec_ts,
                    {"suite": "A1_F2_matched_conv", "series": mod, "k_over_H0": kr, "N_res": N, "eps_ko": 0.025},
                )))

    # A2: Fine phase scan around 6.3 and 50.6 at N=256 with standing-wave diagnostics
    phase_krs = [3.2, 4.8, 5.5, 6.0, 6.6, 7.0, 7.5, 8.5, 11.1, 25.3, 38.0, 44.0, 47.0, 49.0, 50.0, 51.5, 52.5]
    for kr in phase_krs:
        for mod, Hbg in [("ekpx", H_ek), ("xue", H_xu)]:
            tag = f"A2_{mod}_kH{kr:04.1f}_N256"
            jobs.append(("gh", (
                tag, mod, kr, 256, Hbg, True,
                {"suite": "A2_F2_phase_scan", "series": mod, "k_over_H0": kr, "N_res": 256, "eps_ko": 0.025},
            )))

    # A3: Synchronous-gauge xue upper bounce wavenumber cutoff (matching S6_C8_sync)
    for kr in [50.6, 52.0, 53.2, 53.5, 53.8, 57.0]:
        for N in [256, 512]:
            tag = f"A3_sync_xue_kH{kr:04.1f}_N{N}"
            jobs.append(("sync", (
                tag, kr, N, H_xu,
                {"suite": "A3_sync_xue_cutoff", "series": "xue_sync", "k_over_H0": kr, "N_res": N, "eps_ko": 0.025},
            )))

    # A4a: Dissipation (eps_ko) and timestep (c_dyn) sensitivity at N=512 for 6.3 and 50.6
    for kr in [6.3, 50.6]:
        for eps_ko, c_dyn, lbl in [(0.05, 0.02, "ko0.05"), (0.10, 0.02, "ko0.10"), (0.025, 0.01, "cd0.01")]:
            for mod, Hbg in [("ekpx", H_ek), ("xue", H_xu)]:
                tag = f"A4_{mod}_kH{kr:04.1f}_N512_{lbl}"
                jobs.append(("gh_kw", (
                    tag, mod, kr, 512, Hbg, False,
                    {"suite": "A4_F2_quadrature_ko", "series": mod, "k_over_H0": kr, "N_res": 512,
                     "eps_ko": eps_ko, "c_dyn_val": c_dyn, "phase_deg": 0},
                    300, eps_ko, c_dyn, 0.0, 0.03,
                )))

    # A4b: 6-quadrature initial phase rotation across all 7 key F2 wavenumbers (N=256)
    for kr in conv3_krs:
        for th_deg in [30, 60, 90, 120, 150]:
            th = math.radians(th_deg)
            f1_v = 0.03 * math.cos(th)
            for mod, Hbg in [("ekpx", H_ek), ("xue", H_xu)]:
                f0_v = (kr * Hbg) * 0.03 * math.sin(th)
                tag = f"A4_{mod}_kH{kr:04.1f}_N256_th{th_deg:03d}"
                jobs.append(("gh_kw", (
                    tag, mod, kr, 256, Hbg, False,
                    {"suite": "A4_F2_quadrature_ko", "series": mod, "k_over_H0": kr, "N_res": 256,
                     "eps_ko": 0.025, "c_dyn_val": 0.02, "phase_deg": th_deg},
                    300, 0.025, 0.02, f0_v, f1_v,
                )))

    out_csv = ROOT / "f2_smoothing_audit.csv"
    existing = {}
    if cli.resume and out_csv.exists():
        with open(out_csv, newline="") as f:
            for r in csv.DictReader(f):
                if r.get("status") == "ok":
                    existing[r["tag"]] = r

    todo = [j for j in jobs if j[1][0] not in existing]
    print(f"Launching {len(todo)}/{len(jobs)} F2 audit runs with MAX_WORKERS={MAX_WORKERS}...", flush=True)
    rows = [existing[j[1][0]] for j in jobs if j[1][0] in existing]
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {}
        for kind, params in todo:
            fn = run_one if kind in ("gh", "gh_kw") else run_sync_xue
            futs[ex.submit(fn, *params)] = params[0]
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            d = fut.result()
            rows.append(d)
            done += 1
            if done % 10 == 0 or done == len(todo):
                print(f"  [{done:2d}/{len(todo)}] ({time.time()-t0:.1f}s) last={d['tag']} "
                      f"out={d.get('outcome')} pk_gp={d.get('b_pk_gphi_max', '')} Hn={d.get('max_H_adm_norm',-1):.2e}",
                      flush=True)

    omap = {j[1][0]: idx for idx, j in enumerate(jobs)}
    rows.sort(key=lambda r: omap[r["tag"]])
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} rows -> {out_csv} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
