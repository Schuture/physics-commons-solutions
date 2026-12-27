#!/usr/bin/env python3
"""Independent synchronous-gauge (alpha=1, beta^1=0) cross-check and large-f3 shift audit for PC-003787.

Generates sync_crosscheck.csv covering:
  S1_sync_bianchi   : Homogeneous Bianchi-I cross-check vs DOP853 and harmonic gh1d_bounce.
  S2_F1m_stop_sens  : F1 sgn=-1 stop-length check (rel=1.0, 2.0, 4.0) confirming physical late turnaround.
  S3_F1m_first_bnc  : F1 sgn=-1 sharp reflection-kination first-bounce threshold [0.654, 0.658]
                      and asymptotic collapse certificate (sr=0.99, 1.00) at N=256..1024 and H_lim=500, 50000.
  S4_sync_caustics  : Geodesic shell-crossing caustic diagnostics for F1 sgn=+1 (sr=0.30) and f3=0.522..0.750.
  S5_f3_shift_audit : Harmonic pre-bounce coordinate fraction frac(sig^2/|E_chi| < 1) vs F_loc(f3) at f3=1.50, 2.50.
  S6_C8_sync        : Synchronous proper-time cross-check of the C8 upper wavenumber cutoff (k1=1.90..2.10).

Uses at most 2 parallel workers.
Usage: OMP_NUM_THREADS=1 python3 run_sync_crosscheck.py [--resume]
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
SSRC = ROOT / "sync1d_bounce.cpp"
SBIN = Path(os.environ.get("SYNC1D_BIN", str(WORK / "sync1d_bounce")))
HSRC = ROOT / "gh1d_bounce.cpp"
HBIN = Path(os.environ.get("GH1D_BIN", str(WORK / "gh1d_bounce")))
MAX_WORKERS = 2

LAM = -0.3
LAM_FAC = 1.0 + LAM * LAM + (1.0 + LAM) ** 2


def compile_bins():
    for src, binp in [(SSRC, SBIN), (HSRC, HBIN)]:
        if not binp.exists() or binp.stat().st_mtime < src.stat().st_mtime:
            binp.parent.mkdir(parents=True, exist_ok=True)
            cmd = ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-o", str(binp), str(src), "-lm"]
            print("Compiling:", " ".join(cmd), flush=True)
            subprocess.check_call(cmd)


def ekpx_Ec0():
    s0 = 0.5 * (1.0 + math.tanh(0.8 / 0.5))
    V0p = -0.1 * math.exp(-3.2) * s0 + 0.51 * 0.1 * math.exp(-math.sqrt(3.0) * 0.8) * (1.0 - s0)
    pd0 = -math.sqrt(2.0 * 0.1 * math.exp(-3.2) * 16.0 / 10.0)
    return (0.5 * pd0 * pd0 + V0p) / 30.0


SBASE = [
    "--model", "ekpx", "--c", "4.0", "--V0", "0.1", "--phib", "0.0", "--D", "0.5", "--fm", "0.51",
    "--phi0", "0.8", "--r0", "30.0", "--lam", str(LAM),
    "--cfl", "0.35", "--c_dyn", "0.01", "--eps_ko", "0.025", "--dt_max", "0.02",
    "--tau_max", "200.0", "--max_steps", "400000",
]

HBASE = [
    "--model", "ekpx", "--c", "4.0", "--V0", "0.1", "--phib", "0.0", "--D", "0.5", "--fm", "0.51",
    "--phi0", "0.8", "--r0", "30.0", "--lam", str(LAM),
    "--cfl", "0.35", "--c_dyn", "0.02", "--eps_ko", "0.1", "--dt_max", "0.5", "--max_steps", "300000",
]


def run_sync(tag, extra, meta, timeout=180):
    oj = WORK / f"_sc_{tag}.json"
    t0 = time.time()
    subprocess.run([str(SBIN)] + SBASE + [str(x) for x in extra] + ["--summary_json", str(oj), "--quiet"],
                   check=True, timeout=timeout, capture_output=True)
    d = json.load(open(oj))
    oj.unlink(missing_ok=True)
    d["tag"] = tag
    d["wall_s"] = round(time.time() - t0, 3)
    d.update(meta)
    return d


def run_harm_profile(tag, f3, tmax, meta):
    oj = WORK / f"_sh_{tag}.json"
    pf = WORK / f"_sh_{tag}_p.csv"
    t0 = time.time()
    subprocess.run(
        [str(HBIN)] + HBASE + ["--N", "256", "--k1", "0.0316", "--f3", str(f3),
                               "--t_max", str(tmax), "--rel_expand_stop", "10.0", "--H_crunch_stop", "10000",
                               "--summary_json", str(oj), "--profile_csv", str(pf), "--quiet"],
        check=True, timeout=120, capture_output=True,
    )
    d = json.load(open(oj))
    oj.unlink(missing_ok=True)
    rows = list(csv.DictReader(open(pf)))
    pf.unlink(missing_ok=True)
    subcrit = sum(1 for r in rows if float(r["sig_Echi"]) < 1.0) / len(rows)
    arg = 1.0 / (f3 * math.sqrt(LAM_FAC))
    floc = (2.0 / math.pi) * math.asin(arg) if arg < 1.0 else 1.0
    out = {
        "tag": tag, "status": d["status"], "gauge": "harmonic", "model": "ekpx",
        "outcome": d["outcome"], "stop_reason": d["stop_reason"], "N": d["N"],
        "k1": d["k1"], "f1": 0.0, "f3": f3, "s_shear": 0.0,
        "tau_end": d["t_end"], "max_ko_cfl": d["max_ko_cfl"],
        "n_bounced_now": d["n_bounced_now"], "n_ever_bounced": d["n_ever_bounced"],
        "n_ever_turnaround": d["n_ever_turnaround"], "bounced_frac": d["bounced_frac"],
        "max_H_adm_norm": d["max_H_adm_norm"],
        "frac_sig_lt_1": round(subcrit, 6), "analytic_local_frac": round(floc, 6),
        "wall_s": round(time.time() - t0, 3),
    }
    out.update(meta)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    compile_bins()
    Ec0 = ekpx_Ec0()
    sync_jobs = []

    # S1: Bianchi-I proper-time benchmark
    for sr in [0.00, 0.50]:
        s_sh = math.sqrt(2.0 * sr * Ec0 / LAM_FAC)
        sync_jobs.append((
            f"S1_B2_sr{sr:.2f}",
            ["--N", 16, "--k1", "0.05", "--s_shear", f"{s_sh:.14g}", "--rel_expand_stop", "1.0", "--H_crunch_stop", "500"],
            {"suite": "S1_sync_bianchi", "sig_r_bg": sr, "shear_sgn": 1, "N_res": 16, "rel_stop": 1.0, "H_lim": 500},
        ))

    # S2: F1 sgn=-1 stop-length check confirming physical late turnaround at rel=4.0
    for sr in [0.30, 0.53, 0.65]:
        s_sh = -math.sqrt(2.0 * sr * Ec0 / LAM_FAC)
        for rel in [1.0, 2.0, 4.0]:
            sync_jobs.append((
                f"S2_F1m_sr{sr:.2f}_r{rel}",
                ["--N", 256, "--k1", "0.80", "--f1", "0.03", "--s_shear", f"{s_sh:.14g}",
                 "--rel_expand_stop", rel, "--H_crunch_stop", "50000"],
                {"suite": "S2_F1m_stop_sens", "sig_r_bg": sr, "shear_sgn": -1, "N_res": 256, "rel_stop": rel, "H_lim": 50000},
            ))

    # S3: F1 sgn=-1 sharp reflection-kination first-bounce threshold [0.654, 0.658] & collapse at 0.99, 1.00
    for sr in [0.650, 0.652, 0.654, 0.658, 0.660, 0.680, 0.990, 1.000]:
        s_sh = -math.sqrt(2.0 * sr * Ec0 / LAM_FAC)
        for N, Hlim in [(256, 500), (256, 50000), (512, 50000)]:
            if sr in (0.680, 0.990, 1.000) and Hlim == 500:
                continue
            sync_jobs.append((
                f"S3_F1m_sr{sr:.3f}_N{N}_H{Hlim}",
                ["--N", N, "--k1", "0.80", "--f1", "0.03", "--s_shear", f"{s_sh:.14g}",
                 "--rel_expand_stop", "2.0", "--H_crunch_stop", Hlim],
                {"suite": "S3_F1m_first_bnc", "sig_r_bg": sr, "shear_sgn": -1, "N_res": N, "rel_stop": 2.0, "H_lim": Hlim},
            ))
    for sr, N, Hlim in [(0.654, 1024, 50000), (0.658, 512, 500), (0.658, 1024, 500)]:
        s_sh = -math.sqrt(2.0 * sr * Ec0 / LAM_FAC)
        sync_jobs.append((
            f"S3_F1m_sr{sr:.3f}_N{N}_H{Hlim}",
            ["--N", N, "--k1", "0.80", "--f1", "0.03", "--s_shear", f"{s_sh:.14g}",
             "--rel_expand_stop", "2.0", "--H_crunch_stop", Hlim],
            {"suite": "S3_F1m_first_bnc", "sig_r_bg": sr, "shear_sgn": -1, "N_res": N, "rel_stop": 2.0, "H_lim": Hlim},
        ))

    # S6: Synchronous proper-time cross-check of C8 upper wavenumber cutoff (k1=1.90..2.10, f1=0.03, H_lim=50000)
    for k1 in [1.90, 1.95, 2.00, 2.05, 2.10]:
        for N in [256, 512]:
            sync_jobs.append((
                f"S6_C8_k{k1:.2f}_N{N}_H50000",
                ["--N", N, "--k1", k1, "--f1", "0.03", "--rel_expand_stop", "0.8", "--H_crunch_stop", "50000"],
                {"suite": "S6_C8_sync", "N_res": N, "rel_stop": 0.8, "H_lim": 50000},
            ))

    # S4: Synchronous geodesic shell-crossing caustics for K^1_1 > K/3 (F1 sgn=+1 & f3)
    s030 = math.sqrt(2.0 * 0.30 * Ec0 / LAM_FAC)
    for N in [256, 512]:
        sync_jobs.append((
            f"S4_F1p_sr0.30_N{N}",
            ["--N", N, "--k1", "0.80", "--f1", "0.03", "--s_shear", f"{s030:.14g}",
             "--rel_expand_stop", "2.0", "--H_crunch_stop", "500"],
            {"suite": "S4_sync_caustics", "sig_r_bg": 0.30, "shear_sgn": 1, "N_res": N, "rel_stop": 2.0, "H_lim": 500},
        ))
    for f3 in [0.522, 0.600, 0.750]:
        for N in [256, 512]:
            sync_jobs.append((
                f"S4_f3_{f3:.3f}_N{N}",
                ["--N", N, "--k1", "0.0316", "--f3", f3, "--rel_expand_stop", "2.0", "--H_crunch_stop", "500"],
                {"suite": "S4_sync_caustics", "f3_val": f3, "N_res": N, "rel_stop": 2.0, "H_lim": 500},
            ))

    # S5: Harmonic pre-bounce coordinate fraction frac(sig^2/|E_chi| < 1) vs F_loc(f3)
    harm_jobs = [
        ("S5_f3_1.50_t60", 1.50, 60.0, {"suite": "S5_f3_shift_audit", "f3_val": 1.50, "N_res": 256}),
        ("S5_f3_1.50_t140", 1.50, 140.0, {"suite": "S5_f3_shift_audit", "f3_val": 1.50, "N_res": 256}),
        ("S5_f3_1.50_t180", 1.50, 180.0, {"suite": "S5_f3_shift_audit", "f3_val": 1.50, "N_res": 256}),
        ("S5_f3_2.50_t40", 2.50, 40.0, {"suite": "S5_f3_shift_audit", "f3_val": 2.50, "N_res": 256}),
        ("S5_f3_2.50_t100", 2.50, 100.0, {"suite": "S5_f3_shift_audit", "f3_val": 2.50, "N_res": 256}),
        ("S5_f3_2.50_t130", 2.50, 130.0, {"suite": "S5_f3_shift_audit", "f3_val": 2.50, "N_res": 256}),
    ]

    out_csv = ROOT / "sync_crosscheck.csv"
    existing = {}
    if args.resume and out_csv.exists():
        with open(out_csv) as f:
            for r in csv.DictReader(f):
                existing[r["tag"]] = r
    order_tags = [t for t, _, _ in sync_jobs] + [t for t, _, _, _ in harm_jobs]
    sync_todo = [(t, a, m) for t, a, m in sync_jobs if t not in existing]
    harm_todo = [(t, f3, tm, m) for t, f3, tm, m in harm_jobs if t not in existing]
    total = len(sync_todo) + len(harm_todo)
    print(f"Launching {total} new synchronous cross-check runs ({len(existing)} cached, MAX_WORKERS={MAX_WORKERS})...", flush=True)
    rows = [existing[t] for t in order_tags if t in existing]
    t_start = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = [ex.submit(run_sync, t, a, m) for t, a, m in sync_todo]
        futs += [ex.submit(run_harm_profile, t, f3, tm, m) for t, f3, tm, m in harm_todo]
        for idx, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            d = fut.result()
            rows.append(d)
            if idx % 5 == 0 or idx == total:
                print(f"  [{idx:2d}/{total}] ({time.time()-t_start:.1f}s) last={d['tag']} {d['outcome']} "
                      f"ne={d['n_ever_bounced']}/{d['N']} Hn={d['max_H_adm_norm']:.2e}", flush=True)

    omap = {t: i for i, t in enumerate(order_tags)}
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
    print(f"Wrote {len(rows)} rows -> {out_csv} in {time.time()-t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
