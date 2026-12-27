#!/usr/bin/env python3
"""Revision verification suite for PC-003787 (stop-criterion & turnaround audit).

Generates revision_checks.csv covering:
  R1_f3_stop_sens       : Ghost-gradient f3 in [0.522, 0.60] vs rel_expand_stop, eps_ko, N=256..1024.
  R2_f3_large_sens      : Large f3 in [1.00, 4.00] vs rel_expand_stop & H_crunch_stop (N=256, 512).
  R3_F1_stop_turnaround : F1 (k1=0.80, f1=0.03, sgn=+1) stop-value dependence & turnaround times (sr=0.00..0.53).
  R4_F1_first_bounce_pos: F1 sgn=+1 first-bounce (n_ever_bounced) vs rel_expand_stop & H_crunch_stop (sr=1.00..2.00).
  R5_F1_neg_ultralocal  : F1 sgn=-1 pre-bounce ultralocal freeze-out (t=150, 250; N=256..1024) & collapse checks.
  R6_secondary_audits   : Stop & H_crunch_stop stability checks on C8 (k1=1.90..2.00), probe_A, probe_B, phoenix.

Uses at most 2 parallel workers.
Usage: OMP_NUM_THREADS=1 python3 run_revision_checks.py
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
MAX_WORKERS = 2

LAM = -0.3
LAM_FAC = 1.0 + LAM * LAM + (1.0 + LAM) ** 2


def compile_if_needed():
    if not BIN.exists() or BIN.stat().st_mtime < SRC.stat().st_mtime:
        BIN.parent.mkdir(parents=True, exist_ok=True)
        cmd = ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-o", str(BIN), str(SRC), "-lm"]
        print("Compiling:", " ".join(cmd), flush=True)
        subprocess.check_call(cmd)


def ekpx_Ec0():
    s0 = 0.5 * (1.0 + math.tanh(0.8 / 0.5))
    V0p = -0.1 * math.exp(-3.2) * s0 + 0.51 * 0.1 * math.exp(-math.sqrt(3.0) * 0.8) * (1.0 - s0)
    pd0 = -math.sqrt(2.0 * 0.1 * math.exp(-3.2) * 16.0 / 10.0)
    return (0.5 * pd0 * pd0 + V0p) / 30.0


BASE = [
    "--model", "ekpx", "--c", "4.0", "--V0", "0.1", "--phib", "0.0", "--D", "0.5", "--fm", "0.51",
    "--phi0", "0.8", "--r0", "30.0", "--lam", str(LAM),
    "--cfl", "0.35", "--c_dyn", "0.02", "--dt_max", "0.5", "--t_max", "2500", "--max_steps", "400000",
]


def run_one(tag, extra_args, meta, timeout=240):
    oj = WORK / f"_rev_{tag}.json"
    cmd = [str(BIN)] + BASE + [str(x) for x in extra_args] + ["--summary_json", str(oj), "--quiet"]
    t0 = time.time()
    try:
        subprocess.run(cmd, check=True, timeout=timeout, capture_output=True)
        d = json.load(open(oj))
        oj.unlink(missing_ok=True)
    except subprocess.TimeoutExpired:
        d = {"status": "timeout", "outcome": "timeout", "stop_reason": "timeout"}
    except subprocess.CalledProcessError as e:
        d = {"status": "error", "outcome": "error", "stop_reason": e.stderr.decode(errors="replace")[:200]}
    d["tag"] = tag
    d["wall_s"] = round(time.time() - t0, 3)
    d.update(meta)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resume", action="store_true", help="Reuse existing rows in revision_checks.csv and run only missing tags.")
    cli = ap.parse_args()
    compile_if_needed()
    Ec0 = ekpx_Ec0()
    jobs = []

    # ------------------------------------------------------------------
    # R1: Ghost-gradient f3 near 0.522..0.60 vs rel_expand_stop, ko, N
    # ------------------------------------------------------------------
    r1_cases = [
        (0.522, 256, 1.5, 0.1), (0.522, 512, 1.5, 0.1), (0.522, 1024, 1.5, 0.1),
        (0.522, 256, 1.7, 0.1), (0.522, 512, 1.7, 0.1), (0.522, 1024, 1.7, 0.1),
        (0.530, 256, 1.5, 0.1), (0.530, 512, 1.5, 0.1),
        (0.530, 256, 1.7, 0.1), (0.530, 512, 1.7, 0.1), (0.530, 1024, 1.7, 0.1),
        (0.540, 256, 1.9, 0.1), (0.540, 512, 1.9, 0.1), (0.540, 1024, 1.9, 0.1),
        (0.540, 512, 2.0, 0.1),
        (0.545, 512, 10.0, 0.1), (0.545, 512, 10.0, 0.025),
        (0.550, 256, 10.0, 0.1), (0.550, 512, 10.0, 0.1), (0.550, 512, 10.0, 0.025),
        (0.600, 256, 10.0, 0.1), (0.600, 512, 10.0, 0.1),
    ]
    for f3, N, rel, ko in r1_cases:
        tag = f"R1_f3_{f3:.3f}_N{N}_r{rel}_ko{ko}"
        jobs.append((
            tag,
            ["--N", N, "--k1", "0.0316", "--f3", f3, "--eps_ko", ko,
             "--rel_expand_stop", rel, "--H_crunch_stop", "500"],
            {"suite": "R1_f3_stop_sens", "f3_val": f3, "N_res": N,
             "rel_stop": rel, "H_lim": 500, "eps_ko": ko},
        ))

    # ------------------------------------------------------------------
    # R2: Large f3 in [1.00, 4.00] vs rel_expand_stop & H_crunch_stop
    # ------------------------------------------------------------------
    r2_cases = [
        # f3=1.00: N=256 and N=512 across rel and Hlim
        (1.00, 256, 0.8, 500), (1.00, 256, 1.5, 500), (1.00, 256, 3.0, 500),
        (1.00, 256, 10.0, 500), (1.00, 256, 10.0, 2000), (1.00, 256, 10.0, 10000),
        (1.00, 512, 0.8, 500), (1.00, 512, 1.5, 500), (1.00, 512, 10.0, 500),
        # f3=1.25
        (1.25, 256, 0.8, 500), (1.25, 256, 1.5, 500), (1.25, 256, 10.0, 500),
        (1.25, 256, 10.0, 2000), (1.25, 256, 10.0, 10000),
        # f3=1.50
        (1.50, 256, 0.8, 500), (1.50, 256, 10.0, 500), (1.50, 256, 10.0, 2000), (1.50, 256, 10.0, 10000),
        (1.50, 512, 0.8, 500), (1.50, 512, 10.0, 500), (1.50, 512, 10.0, 2000),
        # f3=2.00
        (2.00, 256, 0.8, 500), (2.00, 256, 10.0, 2000), (2.00, 256, 10.0, 10000),
        (2.00, 512, 0.8, 500), (2.00, 512, 10.0, 2000),
        # f3=2.50
        (2.50, 256, 0.8, 500), (2.50, 256, 10.0, 2000), (2.50, 256, 10.0, 10000),
        # f3=4.00
        (4.00, 256, 0.8, 500), (4.00, 256, 10.0, 2000), (4.00, 256, 10.0, 10000),
        (4.00, 512, 0.8, 500), (4.00, 512, 10.0, 2000),
    ]
    for f3, N, rel, Hlim in r2_cases:
        arg = 1.0 / (f3 * math.sqrt(LAM_FAC))
        floc = 1.0 if arg >= 1.0 else (2.0 / math.pi) * math.asin(arg)
        tag = f"R2_f3_{f3:.2f}_N{N}_r{rel}_H{Hlim}"
        jobs.append((
            tag,
            ["--N", N, "--k1", "0.0316", "--f3", f3, "--eps_ko", "0.1",
             "--rel_expand_stop", rel, "--H_crunch_stop", Hlim],
            {"suite": "R2_f3_large_sens", "f3_val": f3, "N_res": N,
             "rel_stop": rel, "H_lim": Hlim, "eps_ko": 0.1, "analytic_local_frac": round(floc, 6)},
        ))

    # ------------------------------------------------------------------
    # R3: F1 (k1=0.80, f1=0.03, sgn=+1) stop dependence & turnaround
    # ------------------------------------------------------------------
    r3_cases = [
        (0.00, 256, 0.8), (0.00, 256, 1.5), (0.00, 256, 4.0),
        (0.10, 256, 0.8), (0.10, 256, 4.0),
        (0.20, 256, 0.8), (0.20, 256, 1.5), (0.20, 256, 4.0),
        (0.30, 256, 0.4), (0.30, 256, 0.8), (0.30, 256, 1.5),
        (0.30, 512, 0.8), (0.30, 512, 1.5), (0.30, 1024, 1.5),
        (0.40, 256, 0.4), (0.40, 256, 0.8), (0.40, 256, 1.5),
        (0.50, 256, 0.4), (0.50, 256, 0.8), (0.50, 256, 1.5),
        (0.53, 256, 0.4), (0.53, 512, 0.4), (0.53, 256, 0.8), (0.53, 512, 0.8),
    ]
    for sr, N, rel in r3_cases:
        s_sh = math.sqrt(2.0 * sr * Ec0 / LAM_FAC)
        tag = f"R3_F1_sr{sr:.2f}_N{N}_r{rel}"
        jobs.append((
            tag,
            ["--N", N, "--k1", "0.80", "--f1", "0.03", "--s_shear", f"{s_sh:.14g}",
             "--eps_ko", "0.1", "--rel_expand_stop", rel, "--H_crunch_stop", "500"],
            {"suite": "R3_F1_stop_turnaround", "sig_r_bg": sr, "shear_sgn": 1,
             "N_res": N, "rel_stop": rel, "H_lim": 500, "eps_ko": 0.1},
        ))

    # ------------------------------------------------------------------
    # R4: F1 sgn=+1 first-bounce (n_ever_bounced) vs rel & H_crunch_stop
    # ------------------------------------------------------------------
    r4_cases = [
        # rel_expand_stop invariance at sr=1.25 (N=256, 512)
        (1.25, 256, 0.4, 500, 0.1), (1.25, 256, 0.8, 500, 0.1), (1.25, 256, 10.0, 500, 0.1),
        (1.25, 512, 0.8, 500, 0.1), (1.25, 512, 10.0, 500, 0.1),
        # H_crunch_stop scaling across sr=1.20..2.00 (eps_ko=0.025)
        (1.20, 256, 10.0, 500, 0.025), (1.20, 256, 10.0, 5000, 0.025),
        (1.25, 256, 10.0, 500, 0.025), (1.25, 256, 10.0, 5000, 0.025),
        (1.30, 256, 10.0, 500, 0.025), (1.30, 256, 10.0, 5000, 0.025),
        (1.40, 256, 10.0, 500, 0.025), (1.40, 256, 10.0, 5000, 0.025), (1.40, 256, 10.0, 50000, 0.025),
        (1.40, 512, 10.0, 50000, 0.025),
        (1.50, 256, 10.0, 500, 0.025), (1.50, 256, 10.0, 5000, 0.025), (1.50, 256, 10.0, 50000, 0.025),
        (1.50, 512, 10.0, 500, 0.025), (1.50, 512, 10.0, 50000, 0.025),
        (1.60, 256, 10.0, 500, 0.025), (1.60, 256, 10.0, 5000, 0.025), (1.60, 256, 10.0, 50000, 0.025),
        (1.75, 256, 10.0, 500, 0.025), (1.75, 256, 10.0, 5000, 0.025), (1.75, 256, 10.0, 50000, 0.025),
        (1.80, 256, 10.0, 500, 0.025), (1.80, 256, 10.0, 50000, 0.025),
        (2.00, 256, 10.0, 500, 0.025), (2.00, 256, 10.0, 50000, 0.025),
    ]
    for sr, N, rel, Hlim, ko in r4_cases:
        s_sh = math.sqrt(2.0 * sr * Ec0 / LAM_FAC)
        tag = f"R4_F1p_sr{sr:.2f}_N{N}_r{rel}_H{Hlim}_ko{ko}"
        jobs.append((
            tag,
            ["--N", N, "--k1", "0.80", "--f1", "0.03", "--s_shear", f"{s_sh:.14g}",
             "--eps_ko", ko, "--rel_expand_stop", rel, "--H_crunch_stop", Hlim],
            {"suite": "R4_F1_first_bounce_pos", "sig_r_bg": sr, "shear_sgn": 1,
             "N_res": N, "rel_stop": rel, "H_lim": Hlim, "eps_ko": ko},
        ))

    # ------------------------------------------------------------------
    # R5: F1 sgn=-1 ultralocal freeze-out (t_max=150, 250) & collapse
    # ------------------------------------------------------------------
    for sr in [0.50, 0.60, 0.65, 0.68, 0.70, 0.85, 0.90, 0.95, 0.98, 0.99, 1.00, 1.05]:
        s_sh = -math.sqrt(2.0 * sr * Ec0 / LAM_FAC)
        nlist = [256, 512, 1024] if sr in (0.65, 0.68, 0.98, 1.00) else [256, 512]
        for N in nlist:
            tmax = 150.0 if sr <= 0.60 else 250.0
            tag = f"R5_F1m_fr_sr{sr:.2f}_N{N}_t{int(tmax)}"
            jobs.append((
                tag,
                ["--N", N, "--k1", "0.80", "--f1", "0.03", "--s_shear", f"{s_sh:.14g}",
                 "--eps_ko", "0.025", "--t_max", tmax, "--rel_expand_stop", "10.0", "--H_crunch_stop", "50000"],
                {"suite": "R5_F1_neg_ultralocal", "kind": "freeze_check", "sig_r_bg": sr, "shear_sgn": -1,
                 "N_res": N, "rel_stop": 10.0, "H_lim": 50000, "eps_ko": 0.025},
            ))
    # Full collapse check at sr=0.86, 0.90, 0.99, 1.00, 1.05 across Hlim=500, 50000
    for sr in [0.86, 0.90, 0.99, 1.00, 1.05]:
        s_sh = -math.sqrt(2.0 * sr * Ec0 / LAM_FAC)
        for N, Hlim in [(256, 500), (256, 50000), (512, 500), (512, 50000)]:
            if sr in (0.86, 1.05) and N == 512 and Hlim == 50000:
                continue
            if sr == 0.99 and Hlim == 500:
                continue
            tag = f"R5_F1m_col_sr{sr:.2f}_N{N}_H{Hlim}"
            jobs.append((
                tag,
                ["--N", N, "--k1", "0.80", "--f1", "0.03", "--s_shear", f"{s_sh:.14g}",
                 "--eps_ko", "0.025", "--rel_expand_stop", "10.0", "--H_crunch_stop", Hlim],
                {"suite": "R5_F1_neg_ultralocal", "kind": "collapse_check", "sig_r_bg": sr, "shear_sgn": -1,
                 "N_res": N, "rel_stop": 10.0, "H_lim": Hlim, "eps_ko": 0.025},
            ))

    # ------------------------------------------------------------------
    # R6: Secondary stop & H_crunch_stop audits (C8, probe_A, probe_B, phoenix)
    # ------------------------------------------------------------------
    for k1 in [1.90, 1.95, 2.00]:
        for rel, Hlim in [(0.4, 500), (0.8, 500), (1.5, 500), (0.8, 5000), (0.8, 50000)]:
            tag = f"R6_C8_k{k1:.2f}_r{rel}_H{Hlim}"
            jobs.append((
                tag,
                ["--N", 256, "--k1", k1, "--f1", "0.03", "--eps_ko", "0.025",
                 "--rel_expand_stop", rel, "--H_crunch_stop", Hlim],
                {"suite": "R6_secondary_audits", "kind": "C8_k1hi", "k1_val": k1,
                 "N_res": 256, "rel_stop": rel, "H_lim": Hlim, "eps_ko": 0.025},
            ))
    for k1, rel, Hlim in [(1.90, 0.4, 500), (1.90, 1.5, 500), (1.95, 0.4, 500),
                          (1.95, 1.5, 500), (1.95, 0.8, 5000), (2.00, 0.4, 500), (2.00, 0.8, 50000)]:
        tag = f"R6_C8_k{k1:.2f}_N512_r{rel}_H{Hlim}"
        jobs.append((
            tag,
            ["--N", 512, "--k1", k1, "--f1", "0.03", "--eps_ko", "0.025",
             "--rel_expand_stop", rel, "--H_crunch_stop", Hlim],
            {"suite": "R6_secondary_audits", "kind": "C8_k1hi", "k1_val": k1,
             "N_res": 512, "rel_stop": rel, "H_lim": Hlim, "eps_ko": 0.025},
        ))
    for sr in [1.20, 1.50]:
        for sgn in [1, -1]:
            s_sh = sgn * math.sqrt(2.0 * sr * Ec0 / LAM_FAC)
            for Hlim in [500, 5000]:
                tag = f"R6_pA_sr{sr:.2f}_s{sgn:+d}_H{Hlim}"
                jobs.append((
                    tag,
                    ["--N", 256, "--k1", "0.0316", "--s_shear", f"{s_sh:.14g}",
                     "--f0", "-0.002", "--f1", "0.08", "--f2", "0.001", "--f3", "0.02",
                     "--eps_ko", "0.1", "--rel_expand_stop", "10.0", "--H_crunch_stop", Hlim],
                    {"suite": "R6_secondary_audits", "kind": "probe_A", "sig_r_bg": sr, "shear_sgn": sgn,
                     "N_res": 256, "rel_stop": 10.0, "H_lim": Hlim, "eps_ko": 0.1},
                ))
    for f1 in [0.15, 0.25]:
        for Hlim in [500, 5000]:
            tag = f"R6_pB_f1_{f1:.2f}_H{Hlim}"
            jobs.append((
                tag,
                ["--N", 256, "--k1", "0.01", "--f1", f1, "--eps_ko", "0.1",
                 "--rel_expand_stop", "10.0", "--H_crunch_stop", Hlim],
                {"suite": "R6_secondary_audits", "kind": "probe_B", "f1_val": f1,
                 "N_res": 256, "rel_stop": 10.0, "H_lim": Hlim, "eps_ko": 0.1},
            ))
    s025 = math.sqrt(2.0 * 0.25 * Ec0 / LAM_FAC)
    for rel, Hlim in [(0.8, 500), (1.5, 500), (4.0, 500), (4.0, 5000)]:
        tag = f"R6_ph_r{rel}_H{Hlim}"
        jobs.append((
            tag,
            ["--N", 256, "--k1", "0.0316", "--s_shear", f"{s025:.14g}", "--f2", "0.008",
             "--eps_ko", "0.1", "--rel_expand_stop", rel, "--H_crunch_stop", Hlim],
            {"suite": "R6_secondary_audits", "kind": "flagship_phoenix", "sig_r_bg": 0.25,
             "N_res": 256, "rel_stop": rel, "H_lim": Hlim, "eps_ko": 0.1},
        ))

    out_csv = ROOT / "revision_checks.csv"
    existing = {}
    if cli.resume and out_csv.exists():
        with open(out_csv, newline="") as f:
            for r in csv.DictReader(f):
                if r.get("status") == "ok":
                    existing[r["tag"]] = r
    todo = [j for j in jobs if j[0] not in existing]
    print(f"Launching {len(todo)}/{len(jobs)} revision checks with MAX_WORKERS={MAX_WORKERS}...", flush=True)
    rows = [existing[tag] for tag, _, _ in jobs if tag in existing]
    t_start = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {ex.submit(run_one, tag, args, meta): tag for tag, args, meta in todo}
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            d = fut.result()
            rows.append(d)
            done += 1
            if done % 10 == 0 or done == len(todo):
                print(f"  [{done:3d}/{len(todo)}] ({time.time()-t_start:.1f}s) last={d['tag']} "
                      f"out={d.get('outcome')} ne={d.get('n_ever_bounced')}/{d.get('N')} "
                      f"nt={d.get('n_ever_turnaround')} Hn={d.get('max_H_adm_norm',-1):.2e}", flush=True)

    order_map = {tag: idx for idx, (tag, _, _) in enumerate(jobs)}
    rows.sort(key=lambda r: order_map[r["tag"]])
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
